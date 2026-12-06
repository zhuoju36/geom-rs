//! 平面体布尔（M4.3）：union / intersection / difference。
//!
//! # 算法
//!
//! 1. **面-面交线（S-S）**：把两个实体的所有平面按平面分组，两两调用
//!    `geom_nurbs::intersect_surface_surface`（plane-plane → 直线），得到全局
//!    切割线；同时用 S-S 的 warning 识别共面面对。
//! 2. **面片切分**：每个面在自身参数平面里耳切三角形，再用所有切割线逐一切
//!    成凸碎片（`Sutherland-Hodgman`）；这一步等价于“复用 M4.1 的 UV 多边形 +
//!    trim”，但避免了 2D 多边形求交的复杂度，且所有面用同一组切割线，天然
//!    消除 T 顶点。
//! 3. **分类**：每个碎片的质心沿外法向两侧各偏移一个小量，对另一实体做
//!    ray casting 点在体内判定；得到 `(外侧是否在体内, 内侧是否在体内)` 两种
//!    状态。共面/相切碎片由“两侧状态”直接区分（同向共面 = 外侧外、内侧内；
//!    反向共面 = 外侧内、内侧外）。
//! 4. **选择**（`out` = 外侧是否在另一实体内，`in` = 内侧是否在另一实体内）：
//!    - 并：`!out`（两侧都在外）+ 同向共面的一侧，保留一份；
//!    - 交：`in`；
//!    - 差 A-B：A 侧 `!in`；B 侧 `out && in`（B 在 A 内部的表面）并**翻转法向**；
//!    - 并/交时，B 的共面同向碎片若落在 A 的某个面内，丢弃（保留 A 的副本）。
//! 5. **组装**：碎片焊接顶点 → 共享边 → Brep（surfaces/curves/trims/loops/
//!    faces/edges/vertices/shells），检查每条边恰好被两个面反向使用；
//!    `naked_edges != 0` 直接返回 `boolean.non-manifold`，不伪造闭合实体。
//!
//! # 已知限制
//!
//! - 只支持**平面面片**实体（没有 NURBS/解析曲面面）；内环（带孔面）显式
//!   `planar.unsupported`；
//! - 只支持盒式/凸凹多面体的布尔，不支持自交输入、非流形输入；
//! - 分类偏移默认 `10 × tolerance`，比它更薄的特征可能被误分类（可调
//!   `classification_offset`，或先放大模型单位）；
//! - 零厚度接触（共边/共点接触）会让边被 4 个面使用，按非流形返回可读错误；
//!   共面接触（贴合的面）由两侧状态规则处理；
//! - 不合并共面碎片（输出面片数会多于“最少面数”），但保证水密与
//!   `naked_edges = 0`；
//! - 失败/退化不伪造：空结果返回空 Brep + `empty=true`，其余返回可读错误。

use geom_core::brep::Brep;
use geom_core::math::{Box3, Point3, Vec3};
use geom_core::surface::Surface;

use geom_nurbs::{intersect_surface_surface, SsAnalytic, SsOptions};
use geom_ops::uv::{distance_point_segment, point_in_polygon, signed_area, triangulate, Uv};

use crate::error::{AdvError, AdvResult};
use crate::planar::{PlanarSolid, PlaneFrame, TopologyBuilder};

/// 布尔运算类型。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BooleanOp {
    /// 并集。
    Union,
    /// 交集。
    Intersection,
    /// 差集（第一个实体减去第二个）。
    Difference,
}

impl BooleanOp {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Union => "union",
            Self::Intersection => "intersection",
            Self::Difference => "difference",
        }
    }
}

/// 布尔选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BooleanOptions {
    /// 建模/焊接容差（模型单位）。
    pub tolerance: f64,
    /// 分类时沿碎片法向的偏移量；必须显著大于数值噪声、明显小于最小特征。
    pub classification_offset: f64,
    /// 是否要求结果水密；`false` 时非流形结果会带 warning 返回（诊断用）。
    pub strict: bool,
}

impl Default for BooleanOptions {
    fn default() -> Self {
        Self {
            tolerance: crate::planar::PLANAR_TOLERANCE,
            classification_offset: crate::planar::PLANAR_TOLERANCE * 10.0,
            strict: true,
        }
    }
}

/// 布尔结果报告。
#[derive(Clone, Debug, PartialEq)]
pub struct BooleanReport {
    /// 运算类型。
    pub op: BooleanOp,
    /// 输出面数。
    pub face_count: usize,
    /// 输出边数。
    pub edge_count: usize,
    /// 输出顶点数。
    pub vertex_count: usize,
    /// 输出壳数（互不连通的分量/空腔）。
    pub shell_count: usize,
    /// 裸边数（成功结果恒为 0）。
    pub naked_edges: usize,
    /// 体积（散度定理；外法向为正，空腔为负贡献）。
    pub volume: f64,
    /// 表面积（含空腔壁）。
    pub area: f64,
    /// 结果是否为空。
    pub empty: bool,
    /// 两实体面-面 S-S 交线数（bbox 相交的面对）。
    pub face_pair_intersections: usize,
    /// 参与切分的平面-平面 S-S 交线数。
    pub cut_lines: usize,
    /// 可读 warning（共面面对、非严格模式下的拓扑问题等）。
    pub warnings: Vec<String>,
}

/// 布尔结果。
#[derive(Clone, Debug, PartialEq)]
pub struct BooleanResult {
    /// 装配出的 Brep。
    pub brep: Brep,
    /// 运行报告。
    pub report: BooleanReport,
}

/// 平面体布尔。
pub fn boolean(
    first: &PlanarSolid,
    second: &PlanarSolid,
    op: BooleanOp,
    options: &BooleanOptions,
) -> AdvResult<BooleanResult> {
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(AdvError::new(
            "boolean.tolerance",
            format!("tolerance 必须是有限正数，实际 {}", options.tolerance),
        ));
    }
    if !options.classification_offset.is_finite() || options.classification_offset <= 0.0 {
        return Err(AdvError::new(
            "boolean.offset",
            format!(
                "classification_offset 必须是有限正数，实际 {}",
                options.classification_offset
            ),
        ));
    }
    let tolerance = options.tolerance;
    let offset = options.classification_offset;
    let ss_options = SsOptions {
        tolerance,
        ..SsOptions::default()
    };

    // 1) 面片预处理 + 面-面 S-S 统计/共面识别。
    let prepared_first = prepare_faces(first, Source::First)?;
    let prepared_second = prepare_faces(second, Source::Second)?;
    let mut faces = prepared_first.clone();
    faces.extend(prepared_second.iter().cloned());

    let mut face_pair_intersections = 0usize;
    let mut warnings: Vec<String> = Vec::new();
    let mut coplanar_pair = false;
    for first_face in &prepared_first {
        for second_face in &prepared_second {
            if !boxes_overlap(first_face.bbox, second_face.bbox, tolerance) {
                continue;
            }
            let result = intersect_surface_surface(
                &Surface::Plane(first_face.frame.plane_surface()),
                &Surface::Plane(second_face.frame.plane_surface()),
                &ss_options,
            );
            if !result.supported {
                return Err(AdvError::new(
                    "boolean.unsupported",
                    format!("平面-平面 S-S 求交不受支持：{:?}", result.warnings),
                ));
            }
            if result
                .warnings
                .iter()
                .any(|warning| warning.starts_with("coincident"))
            {
                coplanar_pair = true;
            }
            if !result.curves.is_empty() {
                face_pair_intersections += 1;
            }
        }
    }
    if coplanar_pair {
        warnings.push(
            "coincident: 存在共面面对，按两侧状态 + 同向副本去重规则处理（不重复输出面）"
                .to_string(),
        );
    }

    // 2) 平面分组 + 所有平面两两 S-S 交线 → 每个面的局部切割线。
    let groups = group_planes(&faces, tolerance);
    let mut cuts: Vec<Vec<CutLine>> = vec![Vec::new(); faces.len()];
    let mut cut_lines = 0usize;
    for left in 0..groups.len() {
        for right in (left + 1)..groups.len() {
            let Some((origin, direction)) =
                plane_plane_line(&groups[left].frame, &groups[right].frame, &ss_options)?
            else {
                continue;
            };
            cut_lines += 1;
            for &face_index in groups[left].faces.iter().chain(groups[right].faces.iter()) {
                let frame = faces[face_index].frame;
                // 投影到该面自己的坐标原点附近，避免远端直线原点的精度损失。
                let local_origin = origin + direction * ((frame.origin - origin).dot(direction));
                let origin_uv = frame.uv(local_origin);
                let du = direction.dot(frame.x);
                let dv = direction.dot(frame.y);
                let length = (du * du + dv * dv).sqrt();
                if length <= 1e-12 {
                    continue;
                }
                cuts[face_index].push(CutLine {
                    origin: origin_uv,
                    direction: [du / length, dv / length],
                });
            }
        }
    }

    // 3) 逐个面切分成凸碎片并分类。
    let classifier_first = Classifier::new(&prepared_first)?;
    let classifier_second = Classifier::new(&prepared_second)?;
    let mut fragments: Vec<Fragment> = Vec::new();
    for (index, face) in faces.iter().enumerate() {
        let other = match face.source {
            Source::First => &classifier_second,
            Source::Second => &classifier_first,
        };
        let pieces = split_face(face, &cuts[index], tolerance)?;
        for piece in pieces {
            let points: Vec<Point3> = piece.iter().map(|uv| face.frame.point_at(*uv)).collect();
            let centroid = average_point(&points);
            let outside = other.contains(centroid + face.frame.normal * offset, tolerance);
            let inside = other.contains(centroid - face.frame.normal * offset, tolerance);
            let (Some(outside), Some(inside)) = (outside, inside) else {
                return Err(AdvError::new(
                    "boolean.classify",
                    format!(
                        "碎片分类失败（质心 {centroid} 两侧的射线都落在面/边附近）；\
                         可尝试调小 classification_offset 或放大 tolerance"
                    ),
                ));
            };
            fragments.push(Fragment {
                source: face.source,
                frame: face.frame,
                points,
                inside_out: outside,
                inside_in: inside,
            });
        }
    }
    // 3.5) 修复 T 顶点：每个面独立耳切会在 S-S 交线上引入不同的细分顶点，
    // 这里把所有落在其他碎片边内部的顶点插入到该边上，使两侧共享边一致。
    heal_t_junctions(&mut fragments, tolerance);

    // 4) 选择 + 共面副本去重 + B 侧差集翻面。
    let mut kept: Vec<(PlaneFrame, Vec<Point3>)> = Vec::new();
    for fragment in &fragments {
        let keep = match (fragment.source, op) {
            (Source::First, BooleanOp::Union) => !fragment.inside_out,
            (Source::First, BooleanOp::Intersection) => fragment.inside_in,
            (Source::First, BooleanOp::Difference) => !fragment.inside_in,
            (Source::Second, BooleanOp::Union) => !fragment.inside_out,
            (Source::Second, BooleanOp::Intersection) => fragment.inside_in,
            (Source::Second, BooleanOp::Difference) => fragment.inside_out && fragment.inside_in,
        };
        if !keep {
            continue;
        }
        if matches!(op, BooleanOp::Union | BooleanOp::Intersection)
            && fragment.source == Source::Second
            && is_coplanar_duplicate(fragment, &prepared_first, tolerance)
        {
            continue;
        }
        let (normal, points) = if fragment.source == Source::Second && op == BooleanOp::Difference {
            (
                -fragment.frame.normal,
                fragment.points.iter().rev().copied().collect::<Vec<_>>(),
            )
        } else {
            (fragment.frame.normal, fragment.points.clone())
        };
        let frame = PlaneFrame::new(fragment.frame.origin, normal, fragment.frame.x)
            .ok_or_else(|| AdvError::new("boolean.face-frame", "输出碎片平面基退化"))?;
        kept.push((frame, points));
    }

    // 5) 装配 + 质量属性。
    let reference = kept
        .iter()
        .flat_map(|(_, points)| points.iter().copied())
        .collect::<Vec<_>>();
    let reference = Box3::from_points(&reference)
        .or_else(|| first.bounds())
        .or_else(|| second.bounds())
        .map(Box3::center)
        .ok_or_else(|| AdvError::new("boolean.reference", "无法确定装配参考点"))?;
    let mut builder = TopologyBuilder::new(tolerance, reference);
    for (frame, points) in &kept {
        builder.add_face(*frame, points);
    }
    let build = builder.finish(options.strict)?;
    if !build.warnings.is_empty() {
        warnings.extend(build.warnings.iter().cloned());
    }
    let empty = build.face_count == 0;
    let volume = build.volume;
    if !empty && volume < -tolerance * tolerance * tolerance {
        return Err(AdvError::new(
            "boolean.orientation",
            format!("结果体积为负（{volume}），装配定向失败"),
        ));
    }
    let report = BooleanReport {
        op,
        face_count: build.face_count,
        edge_count: build.edge_count,
        vertex_count: build.vertex_count,
        shell_count: build.shell_count,
        naked_edges: build.naked_edges,
        volume,
        area: build.area,
        empty,
        face_pair_intersections,
        cut_lines,
        warnings,
    };
    Ok(BooleanResult {
        brep: build.brep,
        report,
    })
}

/// 并集。
pub fn union(
    first: &PlanarSolid,
    second: &PlanarSolid,
    options: &BooleanOptions,
) -> AdvResult<BooleanResult> {
    boolean(first, second, BooleanOp::Union, options)
}

/// 交集。
pub fn intersection(
    first: &PlanarSolid,
    second: &PlanarSolid,
    options: &BooleanOptions,
) -> AdvResult<BooleanResult> {
    boolean(first, second, BooleanOp::Intersection, options)
}

/// 差集（`first - second`）。
pub fn difference(
    first: &PlanarSolid,
    second: &PlanarSolid,
    options: &BooleanOptions,
) -> AdvResult<BooleanResult> {
    boolean(first, second, BooleanOp::Difference, options)
}

/* ───────────────────────── 内部类型 ───────────────────────── */

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Source {
    First,
    Second,
}

#[derive(Clone, Debug)]
struct PreparedFace {
    source: Source,
    frame: PlaneFrame,
    polygon_uv: Vec<Uv>,
    polygon_3d: Vec<Point3>,
    bbox: Box3,
}

#[derive(Clone, Copy, Debug)]
struct CutLine {
    origin: Uv,
    direction: Uv,
}

#[derive(Clone, Debug)]
struct Fragment {
    source: Source,
    frame: PlaneFrame,
    points: Vec<Point3>,
    inside_out: bool,
    inside_in: bool,
}

/* ───────────────────────── 预处理 ───────────────────────── */

fn prepare_faces(solid: &PlanarSolid, source: Source) -> AdvResult<Vec<PreparedFace>> {
    let mut faces = Vec::with_capacity(solid.faces().len());
    for (index, face) in solid.faces().iter().enumerate() {
        let frame = face.frame().map_err(|error| {
            AdvError::new(
                error.code,
                format!(
                    "faces[{index}]（{}）：{}",
                    source_name(source),
                    error.message
                ),
            )
        })?;
        let polygon_uv: Vec<Uv> = face.outer.iter().map(|point| frame.uv(*point)).collect();
        let bbox = Box3::from_points(&face.outer).ok_or_else(|| {
            AdvError::new(
                "boolean.face-bounds",
                format!("faces[{index}]（{}）没有可用的包围盒", source_name(source)),
            )
        })?;
        faces.push(PreparedFace {
            source,
            frame,
            polygon_uv,
            polygon_3d: face.outer.clone(),
            bbox,
        });
    }
    Ok(faces)
}

fn source_name(source: Source) -> &'static str {
    match source {
        Source::First => "A",
        Source::Second => "B",
    }
}

/// 按平面分组；法向符号规范化（同一平面 + / − 法向视为一组）。
fn group_planes(faces: &[PreparedFace], tolerance: f64) -> Vec<PlaneGroupWithFaces> {
    let mut groups: Vec<PlaneGroupWithFaces> = Vec::new();
    for (index, face) in faces.iter().enumerate() {
        let mut normal = face.frame.normal;
        let mut offset = normal.dot(face.frame.origin.to_vec3());
        // 规范化符号：取第一个非零分量 > 0 的方向。
        let flip = if normal.x.abs() > 1e-12 {
            normal.x < 0.0
        } else if normal.y.abs() > 1e-12 {
            normal.y < 0.0
        } else {
            normal.z < 0.0
        };
        if flip {
            normal = -normal;
            offset = -offset;
        }
        let mut found = false;
        for group in &mut groups {
            if (group.normal - normal).length() <= 1e-9
                && (group.offset - offset).abs() <= tolerance
            {
                group.faces.push(index);
                found = true;
                break;
            }
        }
        if !found {
            let origin = Point3::from_array((normal * offset).to_array());
            let frame = PlaneFrame::new(origin, normal, crate::planar::arbitrary_tangent(normal))
                .expect("规范平面基不应退化");
            groups.push(PlaneGroupWithFaces {
                normal,
                offset,
                frame,
                faces: vec![index],
            });
        }
    }
    groups
}

struct PlaneGroupWithFaces {
    normal: Vec3,
    offset: f64,
    frame: PlaneFrame,
    faces: Vec<usize>,
}

fn boxes_overlap(a: Box3, b: Box3, margin: f64) -> bool {
    a.min.x <= b.max.x + margin
        && a.max.x + margin >= b.min.x
        && a.min.y <= b.max.y + margin
        && a.max.y + margin >= b.min.y
        && a.min.z <= b.max.z + margin
        && a.max.z + margin >= b.min.z
}

/// 平面-平面 S-S 直线；平行/共面返回 `None`。
fn plane_plane_line(
    first: &PlaneFrame,
    second: &PlaneFrame,
    options: &SsOptions,
) -> AdvResult<Option<(Point3, Vec3)>> {
    let result = intersect_surface_surface(
        &Surface::Plane(first.plane_surface()),
        &Surface::Plane(second.plane_surface()),
        options,
    );
    if !result.supported {
        return Err(AdvError::new(
            "boolean.unsupported",
            format!("平面-平面 S-S 求交不受支持：{:?}", result.warnings),
        ));
    }
    for curve in &result.curves {
        if let Some(SsAnalytic::Line { origin, direction }) = curve.analytic {
            return Ok(Some((origin, direction)));
        }
    }
    Ok(None)
}

/* ───────────────────────── 切分 ───────────────────────── */

fn split_face(face: &PreparedFace, cuts: &[CutLine], tolerance: f64) -> AdvResult<Vec<Vec<Uv>>> {
    let uv_tolerance = (tolerance * 1e-3).max(1e-12);
    let triangles = triangulate(&face.polygon_uv, uv_tolerance);
    if triangles.is_empty() {
        return Err(AdvError::new(
            "boolean.triangulation",
            "面片耳切失败（环自交或数值退化），无法切分",
        ));
    }
    let area_epsilon = (tolerance * tolerance).max(1e-18);
    let mut pieces: Vec<Vec<Uv>> = Vec::new();
    for triangle in triangles {
        let mut current: Vec<Vec<Uv>> = vec![triangle.to_vec()];
        for cut in cuts {
            let mut next: Vec<Vec<Uv>> = Vec::new();
            for piece in current.drain(..) {
                let (negative, positive) = clip_convex_by_line(&piece, *cut, tolerance);
                if polygon_area(&negative) > area_epsilon {
                    next.push(negative);
                }
                if polygon_area(&positive) > area_epsilon {
                    next.push(positive);
                }
            }
            current = next;
            if current.is_empty() {
                break;
            }
        }
        pieces.extend(current);
    }
    Ok(pieces)
}

/// 用有向直线把凸多边形一分为二：返回（负侧 `cross(dir, p-o) <= 0`，正侧 `>= 0`）。
///
/// 两侧的交点用同一个插值公式计算，保证共享边上的点完全一致（利于焊接）。
fn clip_convex_by_line(polygon: &[Uv], cut: CutLine, tolerance: f64) -> (Vec<Uv>, Vec<Uv>) {
    if polygon.len() < 3 {
        return (Vec::new(), Vec::new());
    }
    let signed = |point: Uv| -> f64 {
        let dx = point[0] - cut.origin[0];
        let dy = point[1] - cut.origin[1];
        cut.direction[0] * dy - cut.direction[1] * dx
    };
    let distances: Vec<f64> = polygon.iter().map(|point| signed(*point)).collect();
    let maximum = distances.iter().fold(f64::NEG_INFINITY, |a, b| a.max(*b));
    let minimum = distances.iter().fold(f64::INFINITY, |a, b| a.min(*b));
    if maximum <= tolerance {
        return (polygon.to_vec(), Vec::new());
    }
    if minimum >= -tolerance {
        return (Vec::new(), polygon.to_vec());
    }
    let negative = clip_half(polygon, &distances, true, tolerance);
    let positive = clip_half(polygon, &distances, false, tolerance);
    (negative, positive)
}

fn clip_half(polygon: &[Uv], distances: &[f64], keep_negative: bool, tolerance: f64) -> Vec<Uv> {
    let count = polygon.len();
    let mut output: Vec<Uv> = Vec::with_capacity(count + 2);
    for index in 0..count {
        let next = (index + 1) % count;
        let current = polygon[index];
        let following = polygon[next];
        let current_distance = distances[index];
        let following_distance = distances[next];
        let current_inside = if keep_negative {
            current_distance <= tolerance
        } else {
            current_distance >= -tolerance
        };
        let following_inside = if keep_negative {
            following_distance <= tolerance
        } else {
            following_distance >= -tolerance
        };
        if current_inside {
            output.push(current);
        }
        if current_inside != following_inside {
            let denominator = current_distance - following_distance;
            if denominator.abs() > 0.0 {
                let t = current_distance / denominator;
                let point = [
                    current[0] + (following[0] - current[0]) * t,
                    current[1] + (following[1] - current[1]) * t,
                ];
                if point[0].is_finite() && point[1].is_finite() {
                    output.push(point);
                }
            }
        }
    }
    output
}

fn polygon_area(polygon: &[Uv]) -> f64 {
    signed_area(polygon).abs()
}

/* ───────────────────────── 点在体内判定 ───────────────────────── */

struct ClassifierFace {
    origin: Point3,
    normal: Vec3,
    axis: usize,
    polygon_2d: Vec<Uv>,
}

/// 点分类器：包围盒粗筛 + 多方向 ray casting（边界歧义换方向）。
struct Classifier {
    bbox: Box3,
    faces: Vec<ClassifierFace>,
}

const RAY_DIRECTIONS: [[f64; 3]; 3] = [
    [
        0.267_261_241_912_424_4,
        0.534_522_483_824_848_8,
        0.801_783_725_737_273_2,
    ],
    [
        0.534_522_483_824_848_8,
        -0.267_261_241_912_424_4,
        0.801_783_725_737_273_2,
    ],
    [
        0.801_783_725_737_273_2,
        0.267_261_241_912_424_4,
        -0.534_522_483_824_848_8,
    ],
];

impl Classifier {
    fn new(faces: &[PreparedFace]) -> AdvResult<Self> {
        let mut points = Vec::new();
        for face in faces {
            points.extend(face.polygon_3d.iter().copied());
        }
        let bbox = Box3::from_points(&points)
            .ok_or_else(|| AdvError::new("boolean.classifier", "分类器没有可用包围盒"))?;
        let faces = faces
            .iter()
            .map(|face| {
                let normal = face.frame.normal;
                let axis = dominant_axis(normal);
                let polygon_2d = face
                    .polygon_3d
                    .iter()
                    .map(|point| project_point(*point, axis))
                    .collect();
                ClassifierFace {
                    origin: face.frame.origin,
                    normal,
                    axis,
                    polygon_2d,
                }
            })
            .collect();
        Ok(Self { bbox, faces })
    }

    /// 点是否在体内；`None` 表示三条射线都遇到边界歧义（不猜）。
    fn contains(&self, point: Point3, tolerance: f64) -> Option<bool> {
        if point.x < self.bbox.min.x - tolerance
            || point.x > self.bbox.max.x + tolerance
            || point.y < self.bbox.min.y - tolerance
            || point.y > self.bbox.max.y + tolerance
            || point.z < self.bbox.min.z - tolerance
            || point.z > self.bbox.max.z + tolerance
        {
            return Some(false);
        }
        for raw in RAY_DIRECTIONS {
            let direction = Vec3::new(raw[0], raw[1], raw[2])
                .normalized()
                .expect("射线方向非零");
            if let Some(inside) = self.ray_parity(point, direction, tolerance) {
                return Some(inside);
            }
        }
        None
    }

    fn ray_parity(&self, point: Point3, direction: Vec3, tolerance: f64) -> Option<bool> {
        let mut crossings = 0usize;
        for face in &self.faces {
            let denominator = direction.dot(face.normal);
            if denominator.abs() <= 1e-12 {
                continue;
            }
            let t = (face.origin - point).dot(face.normal) / denominator;
            if t <= 0.0 {
                continue;
            }
            let hit = point + direction * t;
            let hit_2d = project_point(hit, face.axis);
            match point_inside_face(&face.polygon_2d, hit_2d, tolerance) {
                Some(true) => crossings += 1,
                Some(false) => {}
                None => return None,
            }
        }
        Some(crossings % 2 == 1)
    }
}

fn dominant_axis(normal: Vec3) -> usize {
    let (x, y, z) = (normal.x.abs(), normal.y.abs(), normal.z.abs());
    if x >= y && x >= z {
        0
    } else if y >= z {
        1
    } else {
        2
    }
}

fn project_point(point: Point3, axis: usize) -> Uv {
    match axis {
        0 => [point.y, point.z],
        1 => [point.x, point.z],
        _ => [point.x, point.y],
    }
}

/// 2D 点是否在多边形内；靠近边界返回 `None`（歧义，不猜）。
fn point_inside_face(polygon: &[Uv], point: Uv, tolerance: f64) -> Option<bool> {
    if polygon.len() < 3 {
        return Some(false);
    }
    for index in 0..polygon.len() {
        let next = (index + 1) % polygon.len();
        if distance_point_segment(point, polygon[index], polygon[next]) <= tolerance {
            return None;
        }
    }
    Some(point_in_polygon(point, polygon))
}

/* ───────────────────────── 共面去重 ───────────────────────── */

/// 第二实体的碎片是否与第一实体的某个面共面同向、且完全落在该面内。
///
/// 满足时该碎片是第一实体共面副本的重复，丢弃它（保留 A 的副本），避免输出
/// 重叠面。前提：A 面已被所有切割线细分，落在 A 面内的 B 碎片一定被 A 的碎片
/// 覆盖（算法推导见模块文档）。
fn is_coplanar_duplicate(
    fragment: &Fragment,
    first_faces: &[PreparedFace],
    tolerance: f64,
) -> bool {
    for face in first_faces {
        if face.source != Source::First {
            continue;
        }
        if fragment.frame.normal.dot(face.frame.normal) < 1.0 - 1e-9 {
            continue;
        }
        if (fragment.frame.origin - face.frame.origin)
            .dot(fragment.frame.normal)
            .abs()
            > tolerance
        {
            continue;
        }
        let all_inside = fragment.points.iter().all(|point| {
            point_in_or_on_polygon(face.frame.uv(*point), &face.polygon_uv, tolerance)
        });
        if all_inside {
            return true;
        }
    }
    false
}

fn point_in_or_on_polygon(point: Uv, polygon: &[Uv], tolerance: f64) -> bool {
    if polygon.len() < 3 {
        return false;
    }
    for index in 0..polygon.len() {
        let next = (index + 1) % polygon.len();
        if distance_point_segment(point, polygon[index], polygon[next]) <= tolerance {
            return true;
        }
    }
    point_in_polygon(point, polygon)
}

/* ───────────────────────── T 顶点修复 ───────────────────────── */

/// 把所有落在碎片边内部的顶点插入到边上（T-junction healing）。
///
/// 每个面独立耳切后，S-S 交线会被各自的对角线在不同位置细分，跨面共享边的
/// 顶点集合不一致，装配时会出现“裸边”。这里用全局顶点集把边细分到一致的
/// 顶点序列：只要几何上重合，两侧最终得到同一组边。插入精度用几何容差的
/// 千分之一（T 顶点误差在 1e-15 量级），不会把“近似共线”的点误插进来。
fn heal_t_junctions(fragments: &mut [Fragment], tolerance: f64) {
    let heal_tolerance = (tolerance * 1e-3).max(1e-12);
    let mut vertices: Vec<Point3> = Vec::new();
    for fragment in fragments.iter() {
        for point in &fragment.points {
            if vertices
                .iter()
                .all(|existing| existing.distance_to(*point) > heal_tolerance)
            {
                vertices.push(*point);
            }
        }
    }
    for fragment in fragments.iter_mut() {
        let points = std::mem::take(&mut fragment.points);
        let count = points.len();
        if count < 3 {
            fragment.points = points;
            continue;
        }
        let mut healed: Vec<Point3> = Vec::with_capacity(count + 4);
        for index in 0..count {
            let start = points[index];
            let end = points[(index + 1) % count];
            healed.push(start);
            let direction = end - start;
            let length_squared = direction.length_squared();
            if length_squared <= 0.0 {
                continue;
            }
            let mut inserts: Vec<(f64, Point3)> = Vec::new();
            for vertex in &vertices {
                if vertex.distance_to(start) <= heal_tolerance
                    || vertex.distance_to(end) <= heal_tolerance
                {
                    continue;
                }
                let t = (*vertex - start).dot(direction) / length_squared;
                if !(1e-9..=1.0 - 1e-9).contains(&t) {
                    continue;
                }
                let closest = start + direction * t;
                if closest.distance_to(*vertex) <= heal_tolerance {
                    inserts.push((t, *vertex));
                }
            }
            inserts.sort_by(|left, right| left.0.total_cmp(&right.0));
            let mut last_parameter = 0.0_f64;
            for (parameter, point) in inserts {
                if parameter - last_parameter > 1e-9 {
                    healed.push(point);
                    last_parameter = parameter;
                }
            }
        }
        // 去掉连续重复点（焊接前的数值保护）。
        let mut deduped: Vec<Point3> = Vec::with_capacity(healed.len());
        for point in healed {
            if deduped
                .last()
                .map_or(true, |last| last.distance_to(point) > heal_tolerance)
            {
                deduped.push(point);
            }
        }
        while deduped.len() > 1
            && deduped[0].distance_to(*deduped.last().unwrap()) <= heal_tolerance
        {
            deduped.pop();
        }
        if deduped.len() >= 3 {
            fragment.points = deduped;
        } else {
            fragment.points = points;
        }
    }
}

/* ───────────────────────── 小工具 ───────────────────────── */

fn average_point(points: &[Point3]) -> Point3 {
    if points.is_empty() {
        return Point3::ORIGIN;
    }
    let mut sum = Vec3::ZERO;
    for point in points {
        sum += point.to_vec3();
    }
    let count = points.len() as f64;
    Point3::new(sum.x / count, sum.y / count, sum.z / count)
}

/// 统计 Brep 的裸边数（使用次数 != 2），用于交叉校验。
pub fn naked_edge_count(brep: &Brep) -> usize {
    let mut counts = vec![0usize; brep.edges.len()];
    for trim in &brep.trims {
        if let Some(edge) = trim.edge {
            if let Some(slot) = counts.get_mut(edge) {
                *slot += 1;
            }
        }
    }
    counts.into_iter().filter(|count| *count != 2).count()
}

/// 由面片集合估算内部参考点（测试/诊断）。
pub fn solid_reference(solid: &PlanarSolid) -> Option<Point3> {
    let mut points = Vec::new();
    for face in solid.faces() {
        points.extend(face.outer.iter().copied());
    }
    Box3::from_points(&points).map(Box3::center)
}

/// 面-面交线统计（不做切分，只诊断）：返回 bbox 相交且 S-S 有直线的面对数。
pub fn count_face_pair_lines(
    first: &PlanarSolid,
    second: &PlanarSolid,
    tolerance: f64,
) -> AdvResult<usize> {
    let prepared_first = prepare_faces(first, Source::First)?;
    let prepared_second = prepare_faces(second, Source::Second)?;
    let ss_options = SsOptions {
        tolerance,
        ..SsOptions::default()
    };
    let mut count = 0;
    for a in &prepared_first {
        for b in &prepared_second {
            if !boxes_overlap(a.bbox, b.bbox, tolerance) {
                continue;
            }
            let result = intersect_surface_surface(
                &Surface::Plane(a.frame.plane_surface()),
                &Surface::Plane(b.frame.plane_surface()),
                &ss_options,
            );
            if !result.curves.is_empty() {
                count += 1;
            }
        }
    }
    Ok(count)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{assert_close, point, unit_box_solid};

    fn box_solid(min: Point3, max: Point3) -> PlanarSolid {
        PlanarSolid::box_from_corners(min, max).expect("盒子平面体")
    }

    fn prepared_square(origin: Point3, normal: Vec3) -> PreparedFace {
        let frame = PlaneFrame::new(origin, normal, crate::planar::arbitrary_tangent(normal))
            .expect("平面基");
        let polygon_3d = vec![
            origin,
            origin + frame.x,
            origin + frame.x + frame.y,
            origin + frame.y,
        ];
        let polygon_uv: Vec<Uv> = polygon_3d.iter().map(|point| frame.uv(*point)).collect();
        let bbox = Box3::from_points(&polygon_3d).expect("多边形包围盒");
        PreparedFace {
            source: Source::First,
            frame,
            polygon_uv,
            polygon_3d,
            bbox,
        }
    }

    #[test]
    fn boolean_op_names_and_default_options_are_stable() {
        assert_eq!(BooleanOp::Union.as_str(), "union");
        assert_eq!(BooleanOp::Intersection.as_str(), "intersection");
        assert_eq!(BooleanOp::Difference.as_str(), "difference");
        let options = BooleanOptions::default();
        assert_close(
            options.tolerance,
            crate::planar::PLANAR_TOLERANCE,
            0.0,
            "默认容差",
        );
        assert_close(
            options.classification_offset,
            crate::planar::PLANAR_TOLERANCE * 10.0,
            0.0,
            "默认分类偏移",
        );
        assert!(options.strict);
    }

    #[test]
    fn rejects_non_positive_or_non_finite_options() {
        let first = unit_box_solid();
        let second = box_solid(point(0.5, 0.5, 0.5), point(1.5, 1.5, 1.5));
        for tolerance in [0.0, -1e-7, f64::NAN, f64::INFINITY] {
            let options = BooleanOptions {
                tolerance,
                ..BooleanOptions::default()
            };
            assert_eq!(
                boolean(&first, &second, BooleanOp::Union, &options)
                    .unwrap_err()
                    .code,
                "boolean.tolerance"
            );
        }
        for offset in [0.0, -1e-7, f64::NAN, f64::INFINITY] {
            let options = BooleanOptions {
                classification_offset: offset,
                ..BooleanOptions::default()
            };
            assert_eq!(
                boolean(&first, &second, BooleanOp::Union, &options)
                    .unwrap_err()
                    .code,
                "boolean.offset"
            );
        }
    }

    #[test]
    fn point_contact_union_keeps_two_shells_and_empty_intersection() {
        let first = box_solid(point(0.0, 0.0, 0.0), point(1.0, 1.0, 1.0));
        let second = box_solid(point(1.0, 1.0, 1.0), point(2.0, 2.0, 2.0));
        let options = BooleanOptions::default();
        let joined = union(&first, &second, &options).expect("共点接触并集应成功");
        assert_close(joined.report.volume, 2.0, 1e-12, "共点并集体积");
        assert_eq!(joined.report.shell_count, 2, "共点接触不共享边，应为两个壳");
        assert_eq!(joined.report.naked_edges, 0);
        joined.brep.validate().expect("共点并集 Brep 应通过校验");

        let common = intersection(&first, &second, &options).expect("共点交集应为空");
        assert!(common.report.empty);
        assert_eq!(common.report.volume, 0.0);
        assert_eq!(common.report.face_count, 0);
    }

    #[test]
    fn identical_boxes_union_intersection_difference() {
        let first = unit_box_solid();
        let second = box_solid(point(0.0, 0.0, 0.0), point(1.0, 1.0, 1.0));
        let options = BooleanOptions::default();
        let joined = union(&first, &second, &options).expect("重合并集");
        assert_close(joined.report.volume, 1.0, 1e-12, "重合并集体积");
        assert_close(joined.report.area, 6.0, 1e-12, "重合并集面积");
        let common = intersection(&first, &second, &options).expect("重合交集");
        assert_close(common.report.volume, 1.0, 1e-12, "重合交集体积");
        let cut = difference(&first, &second, &options).expect("重合差集");
        assert!(cut.report.empty, "完全重合差集应为空");
    }

    #[test]
    fn count_face_pair_lines_matches_geometry() {
        let first = unit_box_solid();
        let second = box_solid(point(0.5, 0.5, 0.5), point(1.5, 1.5, 1.5));
        assert!(
            count_face_pair_lines(&first, &second, 1e-7).expect("统计") > 0,
            "相交盒子之间必有面-面交线"
        );
        let far = box_solid(point(5.0, 5.0, 5.0), point(6.0, 6.0, 6.0));
        assert_eq!(
            count_face_pair_lines(&first, &far, 1e-7).expect("统计"),
            0,
            "相离盒子没有面-面交线"
        );
    }

    #[test]
    fn clip_convex_by_line_handles_crossing_and_one_sided_polygons() {
        let square = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let cut = CutLine {
            origin: [0.0, 0.5],
            direction: [1.0, 0.0],
        };
        let (negative, positive) = clip_convex_by_line(&square, cut, 1e-12);
        assert_close(polygon_area(&negative), 0.5, 1e-12, "负侧面积");
        assert_close(polygon_area(&positive), 0.5, 1e-12, "正侧面积");
        assert_close(
            polygon_area(&negative) + polygon_area(&positive),
            polygon_area(&square),
            1e-12,
            "切分前后面积守恒",
        );

        let below = CutLine {
            origin: [0.0, -1.0],
            direction: [1.0, 0.0],
        };
        let (negative, positive) = clip_convex_by_line(&square, below, 1e-12);
        assert!(negative.is_empty());
        assert_eq!(positive.len(), 4);

        let above = CutLine {
            origin: [0.0, 2.0],
            direction: [1.0, 0.0],
        };
        let (negative, positive) = clip_convex_by_line(&square, above, 1e-12);
        assert_eq!(negative.len(), 4);
        assert!(positive.is_empty());

        assert_eq!(
            clip_convex_by_line(&square[..2], cut, 1e-12),
            (Vec::new(), Vec::new())
        );
    }

    #[test]
    fn split_face_reports_triangulation_failure() {
        let frame = PlaneFrame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).expect("平面基");
        let face = PreparedFace {
            source: Source::First,
            frame,
            polygon_uv: Vec::new(),
            polygon_3d: Vec::new(),
            bbox: Box3::new(Point3::ORIGIN, Point3::ORIGIN),
        };
        let error = split_face(&face, &[], 1e-7).unwrap_err();
        assert_eq!(error.code, "boolean.triangulation", "{error}");

        // 合法三角形 + 一条切割线：应切成两块面积之和等于原面积。
        let polygon_uv = vec![[0.0, 0.0], [2.0, 0.0], [0.0, 2.0]];
        let face = PreparedFace {
            source: Source::First,
            frame,
            polygon_uv: polygon_uv.clone(),
            polygon_3d: Vec::new(),
            bbox: Box3::new(Point3::ORIGIN, Point3::ORIGIN),
        };
        let pieces = split_face(
            &face,
            &[CutLine {
                origin: [1.0, 0.0],
                direction: [0.0, 1.0],
            }],
            1e-7,
        )
        .expect("切分三角形");
        let total: f64 = pieces.iter().map(|piece| polygon_area(piece)).sum();
        assert_close(total, polygon_area(&polygon_uv), 1e-12, "切分面积守恒");
    }

    #[test]
    fn classifier_detects_inside_outside_and_requires_bounds() {
        let prepared = prepare_faces(&unit_box_solid(), Source::First).expect("预处理");
        let classifier = Classifier::new(&prepared).expect("分类器");
        assert_eq!(
            classifier.contains(point(0.5, 0.5, 0.5), 1e-9),
            Some(true),
            "盒内点应判为体内"
        );
        assert_eq!(
            classifier.contains(point(2.0, 0.5, 0.5), 1e-9),
            Some(false),
            "包围盒外的点应判为体外"
        );
        let error = match Classifier::new(&[]) {
            Ok(_) => panic!("空面表不能构造分类器"),
            Err(error) => error,
        };
        assert_eq!(error.code, "boolean.classifier", "{error}");
    }

    #[test]
    fn dominant_axis_and_projection_cover_all_branches() {
        assert_eq!(dominant_axis(Vec3::new(1.0, 0.1, 0.1)), 0);
        assert_eq!(dominant_axis(Vec3::new(0.1, 1.0, 0.1)), 1);
        assert_eq!(dominant_axis(Vec3::new(0.1, 0.1, 1.0)), 2);
        let point = point(1.0, 2.0, 3.0);
        assert_eq!(project_point(point, 0), [2.0, 3.0]);
        assert_eq!(project_point(point, 1), [1.0, 3.0]);
        assert_eq!(project_point(point, 2), [1.0, 2.0]);
    }

    #[test]
    fn point_inside_face_handles_short_boundary_inside_and_outside() {
        let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        assert_eq!(
            point_inside_face(&square[..2], [0.5, 0.5], 1e-9),
            Some(false)
        );
        assert_eq!(point_inside_face(&square, [0.5, 0.0], 1e-9), None);
        assert_eq!(point_inside_face(&square, [0.5, 0.5], 1e-9), Some(true));
        assert_eq!(point_inside_face(&square, [2.0, 0.5], 1e-9), Some(false));
    }

    #[test]
    fn point_in_or_on_polygon_handles_short_boundary_and_interior() {
        let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        assert!(!point_in_or_on_polygon([0.5, 0.5], &square[..2], 1e-9));
        assert!(
            point_in_or_on_polygon([0.5, 0.0], &square, 1e-9),
            "边上算在内"
        );
        assert!(point_in_or_on_polygon([0.5, 0.5], &square, 1e-9));
        assert!(!point_in_or_on_polygon([2.0, 0.5], &square, 1e-9));
    }

    #[test]
    fn is_coplanar_duplicate_checks_normal_offset_and_containment() {
        let first = prepare_faces(&unit_box_solid(), Source::First).expect("预处理");
        let face = first[0].clone();
        let fragment = |frame: PlaneFrame, points: Vec<Point3>| Fragment {
            source: Source::Second,
            frame,
            points,
            inside_out: false,
            inside_in: false,
        };
        let inside_points: Vec<Point3> = face.polygon_3d.clone();
        assert!(is_coplanar_duplicate(
            &fragment(face.frame, inside_points.clone()),
            &first,
            1e-7
        ));

        let opposite = PlaneFrame::new(face.frame.origin, -face.frame.normal, face.frame.x)
            .expect("反向平面基");
        assert!(!is_coplanar_duplicate(
            &fragment(opposite, inside_points.clone()),
            &first,
            1e-7
        ));

        let offset = PlaneFrame::new(
            face.frame.origin + face.frame.normal * 0.5,
            face.frame.normal,
            face.frame.x,
        )
        .expect("偏移平面基");
        assert!(!is_coplanar_duplicate(
            &fragment(offset, inside_points),
            &first,
            1e-7
        ));

        let outside = face
            .polygon_3d
            .iter()
            .map(|point| *point + face.frame.x * 10.0)
            .collect();
        assert!(!is_coplanar_duplicate(
            &fragment(face.frame, outside),
            &first,
            1e-7
        ));

        // 第一实体面表里没有 First 来源时直接为 false。
        let second_only = prepare_faces(&unit_box_solid(), Source::Second).expect("预处理");
        assert!(!is_coplanar_duplicate(
            &fragment(face.frame, face.polygon_3d.clone()),
            &second_only,
            1e-7
        ));
    }

    #[test]
    fn group_planes_merges_sign_flipped_planes_and_covers_axis_branches() {
        let plus = prepared_square(point(0.0, 0.0, 1.0), Vec3::Z);
        let minus = prepared_square(point(0.0, 0.0, 1.0), -Vec3::Z);
        let far = prepared_square(point(0.0, 0.0, 2.0), Vec3::Z);
        let groups = group_planes(&[plus, minus, far], 1e-7);
        assert_eq!(groups.len(), 2, "同平面正反法向合并，不同偏移分组");
        assert_eq!(groups[0].faces.len(), 2);

        // 分别覆盖 x/y/z 主导分量的符号规范化分支。
        for normal in [-Vec3::X, -Vec3::Y, -Vec3::Z, Vec3::X] {
            let face = prepared_square(Point3::ORIGIN, normal);
            let groups = group_planes(&[face], 1e-7);
            assert_eq!(groups.len(), 1);
            assert!((groups[0].normal.length() - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn heal_t_junctions_inserts_shared_vertices_and_guards_degenerate_loops() {
        let frame = PlaneFrame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).expect("平面基");
        let mut fragments = vec![
            Fragment {
                source: Source::First,
                frame,
                points: vec![
                    point(0.0, 0.0, 0.0),
                    point(2.0, 0.0, 0.0),
                    point(2.0, 2.0, 0.0),
                    point(0.0, 2.0, 0.0),
                ],
                inside_out: false,
                inside_in: false,
            },
            Fragment {
                source: Source::Second,
                frame,
                points: vec![
                    point(2.0, 1.0, 0.0),
                    point(3.0, 0.0, 0.0),
                    point(3.0, 2.0, 0.0),
                ],
                inside_out: false,
                inside_in: false,
            },
        ];
        heal_t_junctions(&mut fragments, 1e-7);
        assert_eq!(fragments[0].points.len(), 5, "右边中点应被插入");
        assert!(fragments[0]
            .points
            .iter()
            .any(|point| point.approx_eq(Point3::new(2.0, 1.0, 0.0), 1e-12)));

        // 少于 3 点的碎片原样保留。
        let mut short = vec![Fragment {
            source: Source::First,
            frame,
            points: vec![Point3::ORIGIN, point(1.0, 0.0, 0.0)],
            inside_out: false,
            inside_in: false,
        }];
        heal_t_junctions(&mut short, 1e-7);
        assert_eq!(short[0].points.len(), 2);

        // 退化碎片修复后不足 3 点：回退到原始点列。
        let mut degenerate = vec![Fragment {
            source: Source::First,
            frame,
            points: vec![Point3::ORIGIN, Point3::ORIGIN, point(1.0, 0.0, 0.0)],
            inside_out: false,
            inside_in: false,
        }];
        heal_t_junctions(&mut degenerate, 1e-7);
        assert_eq!(degenerate[0].points.len(), 3);

        // 首尾重复点：收尾时裁掉重复点。
        let mut closing = vec![Fragment {
            source: Source::First,
            frame,
            points: vec![
                Point3::ORIGIN,
                point(1.0, 0.0, 0.0),
                point(1.0, 1.0, 0.0),
                Point3::ORIGIN,
            ],
            inside_out: false,
            inside_in: false,
        }];
        heal_t_junctions(&mut closing, 1e-7);
        assert_eq!(closing[0].points.len(), 3);
        assert!(!closing[0]
            .points
            .first()
            .expect("非空")
            .approx_eq(*closing[0].points.last().expect("非空"), 1e-12));
    }

    #[test]
    fn average_point_handles_empty_and_non_empty_slices() {
        assert_eq!(average_point(&[]), Point3::ORIGIN);
        let average = average_point(&[
            point(0.0, 0.0, 0.0),
            point(2.0, 4.0, 6.0),
            point(1.0, 2.0, 3.0),
        ]);
        assert_close(average.x, 1.0, 1e-12, "平均 x");
        assert_close(average.y, 2.0, 1e-12, "平均 y");
        assert_close(average.z, 3.0, 1e-12, "平均 z");
    }

    #[test]
    fn naked_edge_count_ignores_missing_trim_edges() {
        let mut brep = Brep::new(1e-7);
        brep.edges.push(geom_core::brep::Edge {
            curve: 0,
            vertex_start: None,
            vertex_end: None,
            tolerance: 1e-7,
            domain: None,
        });
        assert_eq!(naked_edge_count(&brep), 1, "无 trim 的边计为裸边");

        let trim = geom_core::brep::Trim {
            curve_2d: None,
            curve_3d: None,
            edge: None,
            reversed: false,
            tolerance: 1e-7,
            start: None,
            end: None,
        };
        brep.trims.push(trim);
        assert_eq!(naked_edge_count(&brep), 1, "trim 没 edge 引用时不计入");
    }

    #[test]
    fn solid_reference_is_bounding_box_center() {
        let solid = box_solid(point(-1.0, 2.0, 3.0), point(1.0, 4.0, 9.0));
        let reference = solid_reference(&solid).expect("盒子有参考点");
        assert_close(reference.x, 0.0, 1e-12, "参考点 x");
        assert_close(reference.y, 3.0, 1e-12, "参考点 y");
        assert_close(reference.z, 6.0, 1e-12, "参考点 z");
    }
}
