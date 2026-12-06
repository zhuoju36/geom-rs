//! 平面体（planar-faced solid）数据模型、校验与 B-Rep 装配。
//!
//! 这里是 M4.3 平面体布尔的公共底座：
//!
//! - [`PlanarFace`] / [`PlanarSolid`]：只用平面面片 + 3D 外环表示实体，面法向
//!   **统一为实体外法向**，环按外法向逆时针；
//! - 构造时做完整校验：点在平面上、环非退化/不自交、边恰好被两个面反向使用
//!   （水密 + 定向一致）；定向错误会按有符号体积自动整体翻面，体积为 0 报错；
//! - [`PlanarSolid::to_brep`]：把面片装配成 `geom-core` 的 Brep（surfaces /
//!   curves / trims / loops / faces / edges / vertices / shells），每个碎片是
//!   一个平面面 + 一个 outer 环，2D pcurve 是参数平面上的直线段，并写入自然
//!   参数域，保证 M4.1/M4.2 的面积/体积/校验工具可以直接消费；
//! - [`PlanarSolid::from_brep`]：只接受**所有面都是平面**且没有内环的 Brep；
//!   其余显式 `unsupported`（NURBS/圆柱面布尔留给 M5 + OCCT 兜底）。
//!
//! 限制（M4.3）：
//! - 面片环只支持 outer 环（带孔平面面的布尔没有实现，显式报错）；
//! - `to_brep` 的输出是“每个碎片一张面”，不做共面合并；`naked_edges=0` 与
//!   定向一致性由装配器检查，检查不过直接报错，不伪造拓扑。

use std::collections::HashMap;

use geom_core::brep::{
    Brep, BrepFlags, Edge, Face, FaceAttributes, Loop, LoopKind, NaturalDomain, Shell, Trim, Vertex,
};
use geom_core::curve::{Curve, LineCurve};
use geom_core::math::{Box3, Point3, Vec3};
use geom_core::surface::{PlaneSurface, Surface};

use geom_ops::face_uv_loops;
use geom_ops::uv::{bounding_box, signed_area, triangulate, Uv};

use crate::error::{AdvError, AdvResult};

/// 默认建模容差（平面体）。
pub const PLANAR_TOLERANCE: f64 = 1e-7;

/// 平面面片：一张平面 + 一个外环（3D 点，按外法向逆时针，不重复首点）。
#[derive(Clone, Debug, PartialEq)]
pub struct PlanarFace {
    /// 平面（`normal` 为实体**外**法向，`x_axis` 与法向正交）。
    pub plane: PlaneSurface,
    /// 外环点列。
    pub outer: Vec<Point3>,
}

impl PlanarFace {
    /// 从平面 + 点列构造面：投影到平面、去重、规整为相对 `normal` 的逆时针。
    pub fn new(plane: PlaneSurface, outer: Vec<Point3>) -> AdvResult<Self> {
        normalize_face(&plane, outer, PLANAR_TOLERANCE)
    }

    /// 面所在平面的正交基。
    pub(crate) fn frame(&self) -> AdvResult<PlaneFrame> {
        PlaneFrame::from_plane(&self.plane).ok_or_else(|| {
            AdvError::new("planar.face-frame", "面的平面基退化（法向/x 轴为零或平行）")
        })
    }

    /// 面面积（多边形 shoelace）。
    pub fn area(&self) -> f64 {
        match self.frame() {
            Ok(frame) => {
                let uv: Vec<Uv> = self.outer.iter().map(|point| frame.uv(*point)).collect();
                signed_area(&uv).abs()
            }
            Err(_) => 0.0,
        }
    }
}

/// 平面体：一组外法向一致、水密的平面面片。
#[derive(Clone, Debug, PartialEq)]
pub struct PlanarSolid {
    faces: Vec<PlanarFace>,
    tolerance: f64,
}

impl PlanarSolid {
    /// 从面片构造实体（默认容差 [`PLANAR_TOLERANCE`]）。
    pub fn new(faces: Vec<PlanarFace>) -> AdvResult<Self> {
        Self::new_with_tolerance(faces, PLANAR_TOLERANCE)
    }

    /// 从面片构造实体（显式容差，用于与上游 Brep 容差对齐）。
    ///
    /// 校验顺序：面片自身 → 边使用次数/方向（水密 + 定向一致）→ 有符号体积
    /// （为负则整体翻面；为 0 报 `solid.degenerate`）。
    pub fn new_with_tolerance(faces: Vec<PlanarFace>, tolerance: f64) -> AdvResult<Self> {
        if !tolerance.is_finite() || tolerance <= 0.0 {
            return Err(AdvError::new(
                "planar.tolerance",
                format!("容差必须是有限正数，实际 {tolerance}"),
            ));
        }
        if faces.is_empty() {
            return Err(AdvError::new("solid.empty", "平面体至少需要 1 个面"));
        }
        let mut normalized = Vec::with_capacity(faces.len());
        for (index, face) in faces.into_iter().enumerate() {
            let face = normalize_face(&face.plane, face.outer, tolerance).map_err(|error| {
                AdvError::new(
                    error.code,
                    format!("faces[{index}] 非法：{}", error.message),
                )
            })?;
            normalized.push(face);
        }
        check_closed_and_oriented(&normalized, tolerance)?;

        let reference = reference_point(&normalized)
            .ok_or_else(|| AdvError::new("solid.degenerate", "平面体没有可用的包围盒参考点"))?;
        let scale = scale_of_faces(&normalized);
        let signed_volume = signed_volume_of(&normalized, reference);
        if !signed_volume.is_finite() || signed_volume.abs() <= 1e-12 * scale * scale * scale {
            return Err(AdvError::new(
                "solid.degenerate",
                format!("平面体体积为 {signed_volume}（零体积/退化），不能作为实体"),
            ));
        }
        if signed_volume < 0.0 {
            // 整体法向朝内：翻面（法向取反、环反向），保持边方向仍然成对相反。
            for face in &mut normalized {
                face.plane.normal = -face.plane.normal;
                face.outer.reverse();
            }
        }
        let solid = Self {
            faces: normalized,
            tolerance,
        };
        if solid.volume() <= 0.0 {
            return Err(AdvError::new(
                "solid.orientation",
                "平面体定向失败（翻面后体积仍非正）",
            ));
        }
        Ok(solid)
    }

    /// 轴对齐盒子（`min`/`max` 分量必须严格递增）。
    pub fn box_from_corners(min: Point3, max: Point3) -> AdvResult<Self> {
        if !min.is_finite() || !max.is_finite() {
            return Err(AdvError::new("box.coordinates", "盒子端点必须是有限点"));
        }
        if min.x >= max.x || min.y >= max.y || min.z >= max.z {
            return Err(AdvError::new(
                "box.degenerate",
                format!("盒子端点必须严格递增：min={min} max={max}"),
            ));
        }
        let corners = [
            Point3::new(min.x, min.y, min.z),
            Point3::new(max.x, min.y, min.z),
            Point3::new(max.x, max.y, min.z),
            Point3::new(min.x, max.y, min.z),
            Point3::new(min.x, min.y, max.z),
            Point3::new(max.x, min.y, max.z),
            Point3::new(max.x, max.y, max.z),
            Point3::new(min.x, max.y, max.z),
        ];
        // 每个面给出环顺序；`normalize_face` 会按法向把绕向调成逆时针。
        let indexed = [
            (0usize, 3usize, 2usize, 1usize, Vec3::new(0.0, 0.0, -1.0)),
            (4usize, 5usize, 6usize, 7usize, Vec3::new(0.0, 0.0, 1.0)),
            (0usize, 1usize, 5usize, 4usize, Vec3::new(0.0, -1.0, 0.0)),
            (2usize, 3usize, 7usize, 6usize, Vec3::new(0.0, 1.0, 0.0)),
            (1usize, 2usize, 6usize, 5usize, Vec3::new(1.0, 0.0, 0.0)),
            (0usize, 4usize, 7usize, 3usize, Vec3::new(-1.0, 0.0, 0.0)),
        ];
        let mut faces = Vec::with_capacity(6);
        for (a, b, c, d, normal) in indexed {
            let outer = vec![corners[a], corners[b], corners[c], corners[d]];
            let origin = outer[0];
            faces.push(PlanarFace {
                plane: PlaneSurface {
                    origin,
                    normal,
                    x_axis: arbitrary_tangent(normal),
                },
                outer,
            });
        }
        Self::new(faces)
    }

    /// 面片（只读）。
    pub fn faces(&self) -> &[PlanarFace] {
        &self.faces
    }

    /// 消费并取出面片。
    pub fn into_faces(self) -> Vec<PlanarFace> {
        self.faces
    }

    /// 构造容差。
    pub fn tolerance(&self) -> f64 {
        self.tolerance
    }

    /// 有符号体积（散度定理，已按外法向定向，应恒正）。
    pub fn signed_volume(&self) -> f64 {
        match reference_point(&self.faces) {
            Some(reference) => signed_volume_of(&self.faces, reference),
            None => 0.0,
        }
    }

    /// 体积（应恒正；零体积输入在构造期已被拒绝）。
    pub fn volume(&self) -> f64 {
        self.signed_volume()
    }

    /// 表面积。
    pub fn area(&self) -> f64 {
        self.faces.iter().map(PlanarFace::area).sum()
    }

    /// 包围盒。
    pub fn bounds(&self) -> Option<Box3> {
        let mut points = Vec::new();
        for face in &self.faces {
            points.extend(face.outer.iter().copied());
        }
        Box3::from_points(&points)
    }

    /// 边是否恰好被两个面反向使用（水密 + 定向一致）。
    pub fn is_watertight(&self) -> bool {
        check_closed_and_oriented(&self.faces, self.tolerance).is_ok()
    }

    /// 装配为 `geom-core` Brep；拓扑不水密/定向冲突时报错（不伪造）。
    pub fn to_brep(&self) -> AdvResult<Brep> {
        self.to_brep_with_tolerance(self.tolerance)
    }

    /// 用指定装配容差装配 Brep。
    pub fn to_brep_with_tolerance(&self, tolerance: f64) -> AdvResult<Brep> {
        if !tolerance.is_finite() || tolerance <= 0.0 {
            return Err(AdvError::new(
                "planar.tolerance",
                format!("容差必须是有限正数，实际 {tolerance}"),
            ));
        }
        let reference = reference_point(&self.faces)
            .ok_or_else(|| AdvError::new("solid.degenerate", "平面体没有可用的包围盒参考点"))?;
        let mut builder = TopologyBuilder::new(tolerance, reference);
        for (index, face) in self.faces.iter().enumerate() {
            let frame = face.frame().map_err(|error| {
                AdvError::new(error.code, format!("faces[{index}]：{}", error.message))
            })?;
            builder.add_face(frame, &face.outer);
        }
        let result = builder.finish(true)?;
        Ok(result.brep)
    }

    /// 从只含平面面的 Brep 提取平面体。
    ///
    /// 只支持每个面恰好一个 outer 环；内环（带孔面）与 NURBS/解析曲面显式
    /// `unsupported`（M5）。定向由有符号体积统一处理（`face.reversed` 参与）。
    pub fn from_brep(brep: &Brep) -> AdvResult<Self> {
        if brep.faces.is_empty() {
            return Err(AdvError::new("solid.empty", "Brep 没有面，不能构造平面体"));
        }
        let chord_tolerance = (brep.tolerance * 1e-3).max(1e-9);
        let mut faces = Vec::with_capacity(brep.faces.len());
        for (index, face) in brep.faces.iter().enumerate() {
            let surface = brep.surfaces.get(face.surface).ok_or_else(|| {
                AdvError::new(
                    "brep.surface-index",
                    format!("faces[{index}].surface={} 越界", face.surface),
                )
            })?;
            let Surface::Plane(plane) = surface else {
                return Err(AdvError::new(
                    "planar.unsupported",
                    format!(
                        "faces[{index}] 是 {} 曲面；M4.3 平面体布尔只接受平面面（NURBS/曲面布尔留给 M5 + OCCT）",
                        surface.kind()
                    ),
                ));
            };
            let loops = face_uv_loops(brep, index, chord_tolerance).map_err(AdvError::from)?;
            let outer = loops
                .iter()
                .find(|loop_| loop_.kind == LoopKind::Outer)
                .ok_or_else(|| {
                    AdvError::new("planar.outer-loop", format!("faces[{index}] 没有 outer 环"))
                })?;
            if loops.len() != 1 {
                return Err(AdvError::new(
                    "planar.unsupported",
                    format!(
                        "faces[{index}] 有 {} 个环（含内环）；M4.3 平面体布尔暂不支持带孔面",
                        loops.len()
                    ),
                ));
            }
            // 用曲面自身参数化映射回 3D（与 face_uv_loops 采样口径一致）。
            let outer_points: Vec<Point3> = outer
                .points
                .iter()
                .map(|uv| plane.point_at(uv[0], uv[1]))
                .collect();
            let mut normal = plane.normal;
            if face.reversed {
                normal = -normal;
            }
            faces.push(PlanarFace {
                plane: PlaneSurface {
                    origin: plane.origin,
                    normal,
                    x_axis: plane.x_axis,
                },
                outer: outer_points,
            });
        }
        Self::new_with_tolerance(faces, brep.tolerance)
    }
}

/* ───────────────────────── 平面基 ───────────────────────── */

/// 平面的正交参数基：`p = origin + x·u + y·v`，`y = normal × x`。
#[derive(Clone, Copy, Debug)]
pub(crate) struct PlaneFrame {
    pub origin: Point3,
    pub normal: Vec3,
    pub x: Vec3,
    pub y: Vec3,
}

impl PlaneFrame {
    pub(crate) fn new(origin: Point3, normal: Vec3, x_axis: Vec3) -> Option<Self> {
        let normal = normal.normalized()?;
        let x = (x_axis - normal * normal.dot(x_axis)).normalized()?;
        let y = normal.cross(x);
        Some(Self {
            origin,
            normal,
            x,
            y,
        })
    }

    pub(crate) fn from_plane(plane: &PlaneSurface) -> Option<Self> {
        Self::new(plane.origin, plane.normal, plane.x_axis)
    }

    pub(crate) fn uv(&self, point: Point3) -> Uv {
        let local = point - self.origin;
        [local.dot(self.x), local.dot(self.y)]
    }

    pub(crate) fn point_at(&self, uv: Uv) -> Point3 {
        self.origin + self.x * uv[0] + self.y * uv[1]
    }

    pub(crate) fn plane_surface(&self) -> PlaneSurface {
        PlaneSurface {
            origin: self.origin,
            normal: self.normal,
            x_axis: self.x,
        }
    }
}

/// 与法向正交的任意切向（用于盒子面的参数轴）。
pub(crate) fn arbitrary_tangent(normal: Vec3) -> Vec3 {
    let normal = normal.normalized().unwrap_or(Vec3::Z);
    let helper = if normal.x.abs() <= normal.y.abs() && normal.x.abs() <= normal.z.abs() {
        Vec3::X
    } else if normal.y.abs() <= normal.z.abs() {
        Vec3::Y
    } else {
        Vec3::Z
    };
    (helper - normal * normal.dot(helper))
        .normalized()
        .unwrap_or(Vec3::X)
}

/* ───────────────────────── 面片规整 ───────────────────────── */

fn scale_of_points(points: &[Point3]) -> f64 {
    let mut scale: f64 = 1.0;
    for point in points {
        scale = scale
            .max(point.x.abs())
            .max(point.y.abs())
            .max(point.z.abs());
    }
    scale
}

fn scale_of_faces(faces: &[PlanarFace]) -> f64 {
    let mut scale: f64 = 1.0;
    for face in faces {
        scale = scale.max(scale_of_points(&face.outer));
    }
    scale
}

fn normalize_face(
    plane: &PlaneSurface,
    outer: Vec<Point3>,
    tolerance: f64,
) -> AdvResult<PlanarFace> {
    if outer.len() < 3 {
        return Err(AdvError::new(
            "planar.loop",
            format!("外环至少需要 3 个点，实际 {}", outer.len()),
        ));
    }
    for point in &outer {
        if !point.is_finite() {
            return Err(AdvError::new("planar.non-finite", "外环存在非有限点"));
        }
    }
    let scale = scale_of_points(&outer);
    let planarity_tolerance = tolerance.max(1e-9 * scale);
    let frame = PlaneFrame::new(plane.origin, plane.normal, plane.x_axis).ok_or_else(|| {
        AdvError::new(
            "planar.plane-basis",
            "平面基退化（normal/xAxis 为零或平行）",
        )
    })?;

    // 投影到平面 + 连续去重（容差取数值噪声量级，避免吃掉真实近点）。
    let dedupe_tolerance = (tolerance * 1e-3).max(1e-12 * scale);
    let mut projected: Vec<Point3> = Vec::with_capacity(outer.len());
    for point in outer {
        let offset = (point - frame.origin).dot(frame.normal);
        if offset.abs() > planarity_tolerance {
            return Err(AdvError::new(
                "planar.off-plane",
                format!("点 {point} 到平面距离 {offset} 超过平面性容差 {planarity_tolerance}"),
            ));
        }
        let projected_point = point - frame.normal * offset;
        if projected.last().map_or(true, |last| {
            last.distance_to(projected_point) > dedupe_tolerance
        }) {
            projected.push(projected_point);
        }
    }
    while projected.len() > 1
        && projected[0].distance_to(*projected.last().unwrap()) <= dedupe_tolerance
    {
        projected.pop();
    }
    if projected.len() < 3 {
        return Err(AdvError::new(
            "planar.loop",
            format!("外环去重后不足 3 个点（实际 {}）", projected.len()),
        ));
    }

    let mut uv: Vec<Uv> = projected.iter().map(|point| frame.uv(*point)).collect();
    let mut area = signed_area(&uv);
    let area_tolerance = (1e-12 * scale * scale).max(1e-24);
    if area.abs() <= area_tolerance {
        return Err(AdvError::new(
            "planar.degenerate-face",
            format!("外环面积 {area} 退化，不能作为平面面"),
        ));
    }
    if area < 0.0 {
        uv.reverse();
        projected.reverse();
        area = -area;
    }
    // 自交/退化检查：耳切面积和应与多边形面积一致。
    let uv_tolerance = (tolerance * 1e-3).max(1e-12 * scale);
    let triangles = triangulate(&uv, uv_tolerance);
    if triangles.is_empty() {
        return Err(AdvError::new(
            "planar.triangulation",
            "外环耳切失败（自交或数值退化）",
        ));
    }
    let triangle_area: f64 = triangles
        .iter()
        .map(|triangle| signed_area(triangle).abs())
        .sum();
    if (triangle_area - area).abs() > 1e-6 * area.max(1.0) {
        return Err(AdvError::new(
            "planar.self-intersection",
            format!("外环可能自交：多边形面积 {area}，耳切三角形面积和 {triangle_area}"),
        ));
    }
    let _ = area;
    Ok(PlanarFace {
        plane: PlaneSurface {
            origin: frame.origin,
            normal: frame.normal,
            x_axis: frame.x,
        },
        outer: projected,
    })
}

/* ───────────────────────── 水密/定向校验 ───────────────────────── */

/// 焊接所有面的顶点；返回（唯一点表，每面的顶点下标）。
fn weld_all(faces: &[PlanarFace], tolerance: f64) -> (Vec<Point3>, Vec<Vec<usize>>) {
    let mut points: Vec<Point3> = Vec::new();
    let mut indices = Vec::with_capacity(faces.len());
    for face in faces {
        let mut face_indices = Vec::with_capacity(face.outer.len());
        for point in &face.outer {
            let mut found = None;
            for (index, existing) in points.iter().enumerate() {
                if existing.distance_to(*point) <= tolerance {
                    found = Some(index);
                    break;
                }
            }
            let index = match found {
                Some(index) => index,
                None => {
                    points.push(*point);
                    points.len() - 1
                }
            };
            face_indices.push(index);
        }
        indices.push(face_indices);
    }
    (points, indices)
}

#[derive(Clone, Copy)]
struct EdgeAudit {
    count: usize,
    first_start: usize,
    orientation_conflict: bool,
}

fn check_closed_and_oriented(faces: &[PlanarFace], tolerance: f64) -> AdvResult<()> {
    let (_, indices) = weld_all(faces, tolerance);
    let mut edges: HashMap<(usize, usize), EdgeAudit> = HashMap::new();
    for face_indices in &indices {
        if face_indices.len() < 3 {
            continue;
        }
        for index in 0..face_indices.len() {
            let start = face_indices[index];
            let end = face_indices[(index + 1) % face_indices.len()];
            if start == end {
                continue;
            }
            let key = (start.min(end), start.max(end));
            match edges.get_mut(&key) {
                Some(audit) => {
                    if audit.first_start == start {
                        audit.orientation_conflict = true;
                    }
                    audit.count += 1;
                }
                None => {
                    edges.insert(
                        key,
                        EdgeAudit {
                            count: 1,
                            first_start: start,
                            orientation_conflict: false,
                        },
                    );
                }
            }
        }
    }
    let mut not_closed = 0usize;
    let mut non_manifold = 0usize;
    let mut wrong_orientation = 0usize;
    for audit in edges.values() {
        if audit.count > 2 {
            non_manifold += 1;
        } else if audit.count != 2 {
            not_closed += 1;
        }
        if audit.count >= 2 && audit.orientation_conflict {
            wrong_orientation += 1;
        }
    }
    if non_manifold > 0 {
        return Err(AdvError::new(
            "solid.non-manifold",
            format!("有 {non_manifold} 条边被 3 个以上面使用（非流形）"),
        ));
    }
    if not_closed > 0 {
        return Err(AdvError::new(
            "solid.not-closed",
            format!("有 {not_closed} 条边只被 1 个面使用（实体不闭合）"),
        ));
    }
    if wrong_orientation > 0 {
        return Err(AdvError::new(
            "solid.orientation",
            format!("有 {wrong_orientation} 条边被两个面同向使用（定向冲突）"),
        ));
    }
    Ok(())
}

fn reference_point(faces: &[PlanarFace]) -> Option<Point3> {
    let mut points = Vec::new();
    for face in faces {
        points.extend(face.outer.iter().copied());
    }
    Box3::from_points(&points).map(Box3::center)
}

fn signed_volume_of(faces: &[PlanarFace], reference: Point3) -> f64 {
    let mut total = 0.0;
    for face in faces {
        let Ok(frame) = face.frame() else {
            continue;
        };
        let uv: Vec<Uv> = face.outer.iter().map(|point| frame.uv(*point)).collect();
        let area = signed_area(&uv).abs();
        // 以包围盒中心为参考点，减小大坐标下的消减误差（闭合曲面平移不变）。
        let height = (frame.origin - reference).dot(frame.normal);
        total += area * height / 3.0;
    }
    total
}

/* ───────────────────────── Brep 装配 ───────────────────────── */

/// 装配结果统计。
pub(crate) struct TopologyBuildResult {
    pub brep: Brep,
    pub face_count: usize,
    pub edge_count: usize,
    pub vertex_count: usize,
    pub naked_edges: usize,
    pub shell_count: usize,
    pub volume: f64,
    pub area: f64,
    pub warnings: Vec<String>,
}

struct EdgeTemplate {
    curve: usize,
    start: usize,
    end: usize,
}

/// 平面碎片 → Brep 的装配器。
///
/// 每个碎片一张面 + 一个 outer 环；共享边焊接成同一条 `Edge`，被两个面反向
/// 使用；2D pcurve 是参数平面上的直线段（与 M4.1 的 UV 环口径一致）。
pub(crate) struct TopologyBuilder {
    tolerance: f64,
    reference: Point3,
    vertices: Vec<Point3>,
    curves: Vec<Curve>,
    surfaces: Vec<Surface>,
    edges: Vec<EdgeTemplate>,
    trims: Vec<Trim>,
    loops: Vec<Loop>,
    faces: Vec<Face>,
    attributes: Vec<FaceAttributes>,
    edge_map: HashMap<(usize, usize), usize>,
    edge_uses: Vec<usize>,
    edge_orientation_conflict: Vec<bool>,
    edge_faces: Vec<Vec<usize>>,
    volume: f64,
    area: f64,
}

impl TopologyBuilder {
    pub(crate) fn new(tolerance: f64, reference: Point3) -> Self {
        Self {
            tolerance,
            reference,
            vertices: Vec::new(),
            curves: Vec::new(),
            surfaces: Vec::new(),
            edges: Vec::new(),
            trims: Vec::new(),
            loops: Vec::new(),
            faces: Vec::new(),
            attributes: Vec::new(),
            edge_map: HashMap::new(),
            edge_uses: Vec::new(),
            edge_orientation_conflict: Vec::new(),
            edge_faces: Vec::new(),
            volume: 0.0,
            area: 0.0,
        }
    }

    fn weld_vertex(&mut self, point: Point3) -> usize {
        for (index, existing) in self.vertices.iter().enumerate() {
            if existing.distance_to(point) <= self.tolerance {
                return index;
            }
        }
        self.vertices.push(point);
        self.vertices.len() - 1
    }

    /// 加入一个平面碎片；退化（面积过小/点太少）时返回 `None`。
    pub(crate) fn add_face(&mut self, frame: PlaneFrame, polygon: &[Point3]) -> Option<usize> {
        if polygon.len() < 3 {
            return None;
        }
        let mut indices: Vec<usize> = Vec::with_capacity(polygon.len());
        for point in polygon {
            if !point.is_finite() {
                return None;
            }
            let index = self.weld_vertex(*point);
            if indices.last() != Some(&index) {
                indices.push(index);
            }
        }
        while indices.len() > 1 && indices[0] == indices.last().copied().unwrap() {
            indices.pop();
        }
        if indices.len() < 3 {
            return None;
        }
        let mut uv: Vec<Uv> = indices
            .iter()
            .map(|index| frame.uv(self.vertices[*index]))
            .collect();
        let mut area = signed_area(&uv);
        if area.abs() <= self.tolerance * self.tolerance {
            return None;
        }
        if area < 0.0 {
            uv.reverse();
            indices.reverse();
            area = -area;
        }

        let face_index = self.faces.len();
        let surface_index = self.surfaces.len();
        self.surfaces.push(Surface::Plane(frame.plane_surface()));

        let mut loop_trims = Vec::with_capacity(indices.len());
        for position in 0..indices.len() {
            let next = (position + 1) % indices.len();
            let start = indices[position];
            let end = indices[next];
            let key = (start.min(end), start.max(end));
            let edge_index = match self.edge_map.get(&key).copied() {
                Some(edge_index) => {
                    self.edge_uses[edge_index] += 1;
                    if self.edges[edge_index].start == start {
                        self.edge_orientation_conflict[edge_index] = true;
                    }
                    self.edge_faces[edge_index].push(face_index);
                    edge_index
                }
                None => {
                    let curve_index = self.curves.len();
                    self.curves.push(Curve::Line(LineCurve {
                        reversed: false,
                        start: self.vertices[start],
                        end: self.vertices[end],
                    }));
                    let edge_index = self.edges.len();
                    self.edges.push(EdgeTemplate {
                        curve: curve_index,
                        start,
                        end,
                    });
                    self.edge_map.insert(key, edge_index);
                    self.edge_uses.push(1);
                    self.edge_orientation_conflict.push(false);
                    self.edge_faces.push(vec![face_index]);
                    edge_index
                }
            };
            let curve_2d = self.curves.len();
            self.curves.push(Curve::Line(LineCurve {
                reversed: false,
                start: Point3::new(uv[position][0], uv[position][1], 0.0),
                end: Point3::new(uv[next][0], uv[next][1], 0.0),
            }));
            let edge = &self.edges[edge_index];
            let reversed = edge.start != start;
            let edge_curve = edge.curve;
            self.trims.push(Trim {
                curve_2d: Some(curve_2d),
                curve_3d: Some(edge_curve),
                edge: Some(edge_index),
                reversed,
                tolerance: self.tolerance,
                start: None,
                end: None,
            });
            loop_trims.push(self.trims.len() - 1);
        }
        let loop_index = self.loops.len();
        self.loops.push(Loop {
            kind: LoopKind::Outer,
            trims: loop_trims,
        });
        self.faces.push(Face {
            surface: surface_index,
            loops: vec![loop_index],
            reversed: false,
        });
        // 自然参数域（供 M4.2 面积/体积工具采样）。
        let (minimum, maximum) = bounding_box(&uv).unwrap_or(([0.0, 0.0], [0.0, 0.0]));
        let domain = NaturalDomain::new([minimum[0], maximum[0]], [minimum[1], maximum[1]]);
        self.attributes.push(FaceAttributes {
            natural_domain: domain.is_valid().then_some(domain),
            trim_history: None,
        });
        let height = (frame.origin - self.reference).dot(frame.normal);
        self.volume += area * height / 3.0;
        self.area += area;
        Some(face_index)
    }

    /// 收尾：构造 shells/flags，做裸边/定向检查并 `validate`。
    ///
    /// `strict=true` 时裸边/定向冲突直接报错（不伪造拓扑）；`false` 时保留为
    /// 非闭合结果（报告 `naked_edges`），仅供诊断。
    pub(crate) fn finish(self, strict: bool) -> AdvResult<TopologyBuildResult> {
        let naked_edges = self.edge_uses.iter().filter(|uses| **uses != 2).count();
        let orientation_conflicts = self
            .edge_orientation_conflict
            .iter()
            .filter(|conflict| **conflict)
            .count();
        let mut warnings = Vec::new();
        if naked_edges > 0 || orientation_conflicts > 0 {
            let message = format!(
                "装配结果不水密：{} 条裸边（使用次数 != 2），{} 条边方向冲突（不伪造闭合实体）",
                naked_edges, orientation_conflicts
            );
            if strict {
                return Err(AdvError::new("boolean.non-manifold", message));
            }
            warnings.push(message);
        }
        let face_count = self.faces.len();
        let edge_count = self.edges.len();
        let vertex_count = self.vertices.len();
        if face_count == 0 {
            let mut brep = Brep::new(self.tolerance);
            brep.flags = BrepFlags {
                solid: false,
                closed: false,
                topology_complete: true,
                periodic_u: None,
                periodic_v: None,
            };
            return Ok(TopologyBuildResult {
                brep,
                face_count: 0,
                edge_count: 0,
                vertex_count: 0,
                naked_edges: 0,
                shell_count: 0,
                volume: 0.0,
                area: 0.0,
                warnings,
            });
        }

        let watertight = naked_edges == 0 && orientation_conflicts == 0;
        // 面连通分量（按共享边）→ shells。
        let mut parent: Vec<usize> = (0..face_count).collect();
        fn find(parent: &mut [usize], mut index: usize) -> usize {
            while parent[index] != index {
                parent[index] = parent[parent[index]];
                index = parent[index];
            }
            index
        }
        fn union(parent: &mut [usize], a: usize, b: usize) {
            let root_a = find(parent, a);
            let root_b = find(parent, b);
            if root_a != root_b {
                parent[root_b] = root_a;
            }
        }
        for faces_using_edge in &self.edge_faces {
            if let Some(first) = faces_using_edge.first().copied() {
                for other in faces_using_edge.iter().skip(1) {
                    union(&mut parent, first, *other);
                }
            }
        }
        let mut shells: Vec<Shell> = Vec::new();
        let mut shell_of_root: HashMap<usize, usize> = HashMap::new();
        for face_index in 0..face_count {
            let root = find(&mut parent, face_index);
            let shell_index = *shell_of_root.entry(root).or_insert_with(|| {
                shells.push(Shell {
                    faces: Vec::new(),
                    closed: watertight,
                });
                shells.len() - 1
            });
            shells[shell_index].faces.push(face_index);
        }
        let shell_count = shells.len();
        let volume = self.volume;
        let area = self.area;

        let mut brep = Brep::new(self.tolerance);
        brep.surfaces = self.surfaces;
        brep.curves = self.curves;
        brep.trims = self.trims;
        brep.loops = self.loops;
        brep.faces = self.faces;
        brep.vertices = self
            .vertices
            .iter()
            .map(|point| Vertex {
                point: *point,
                tolerance: self.tolerance,
            })
            .collect();
        brep.edges = self
            .edges
            .iter()
            .map(|edge| Edge {
                curve: edge.curve,
                vertex_start: Some(edge.start),
                vertex_end: Some(edge.end),
                tolerance: self.tolerance,
                domain: None,
            })
            .collect();
        brep.shells = shells;
        brep.face_attributes = self.attributes;
        brep.flags = BrepFlags {
            solid: watertight,
            closed: watertight,
            topology_complete: true,
            periodic_u: None,
            periodic_v: None,
        };
        if let Err(errors) = brep.validate() {
            return Err(AdvError::new(
                "boolean.invalid-brep",
                format!("装配出的 Brep 未通过 geom-core 校验：{errors}"),
            ));
        }
        Ok(TopologyBuildResult {
            brep,
            face_count,
            edge_count,
            vertex_count,
            naked_edges,
            shell_count,
            volume,
            area,
            warnings,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{assert_close, point, unit_box_brep, unit_box_solid};
    use geom_core::surface::CylinderSurface;

    fn square_face(normal: Vec3, reverse: bool) -> PlanarFace {
        let plane = PlaneSurface {
            origin: Point3::ORIGIN,
            normal,
            x_axis: Vec3::X,
        };
        let mut outer = vec![
            point(0.0, 0.0, 0.0),
            point(1.0, 0.0, 0.0),
            point(1.0, 1.0, 0.0),
            point(0.0, 1.0, 0.0),
        ];
        if reverse {
            outer.reverse();
        }
        PlanarFace::new(plane, outer).expect("正方形面应可构造")
    }

    #[test]
    fn face_new_rejects_short_non_finite_and_off_plane_loops() {
        let plane = PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        };
        assert_eq!(
            PlanarFace::new(plane.clone(), vec![Point3::ORIGIN, point(1.0, 0.0, 0.0)])
                .unwrap_err()
                .code,
            "planar.loop"
        );
        assert_eq!(
            PlanarFace::new(
                plane.clone(),
                vec![
                    Point3::ORIGIN,
                    point(1.0, 0.0, 0.0),
                    Point3::new(f64::NAN, 1.0, 0.0),
                ]
            )
            .unwrap_err()
            .code,
            "planar.non-finite"
        );
        let off_plane = PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        };
        let error = PlanarFace::new(
            off_plane,
            vec![Point3::ORIGIN, point(1.0, 0.0, 0.0), point(1.0, 1.0, 0.5)],
        )
        .unwrap_err();
        assert_eq!(error.code, "planar.off-plane", "{error}");
    }

    #[test]
    fn face_new_rejects_degenerate_plane_basis() {
        let plane = PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::ZERO,
            x_axis: Vec3::X,
        };
        let error = PlanarFace::new(
            plane,
            vec![Point3::ORIGIN, point(1.0, 0.0, 0.0), point(1.0, 1.0, 0.0)],
        )
        .unwrap_err();
        assert_eq!(error.code, "planar.plane-basis", "{error}");
    }

    #[test]
    fn face_new_dedupes_repeated_and_closing_points() {
        let plane = PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        };
        let face = PlanarFace::new(
            plane,
            vec![
                Point3::ORIGIN,
                point(1.0, 0.0, 0.0),
                point(1.0, 0.0, 0.0),
                point(1.0, 1.0, 0.0),
                point(0.0, 1.0, 0.0),
                Point3::ORIGIN,
            ],
        )
        .expect("重复点/闭合点应被去重");
        assert_eq!(face.outer.len(), 4);
        assert_close(face.area(), 1.0, 1e-12, "去重后面积");

        // 只有两个不同点：连续去重后不足 3 个点。
        let plane = PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        };
        let error = PlanarFace::new(
            plane,
            vec![Point3::ORIGIN, Point3::ORIGIN, point(1.0, 0.0, 0.0)],
        )
        .unwrap_err();
        assert_eq!(error.code, "planar.loop", "{error}");
    }

    #[test]
    fn face_new_rejects_collinear_and_self_intersecting_loops() {
        let plane = PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        };
        let error = PlanarFace::new(
            plane,
            vec![Point3::ORIGIN, point(1.0, 0.0, 0.0), point(2.0, 0.0, 0.0)],
        )
        .unwrap_err();
        assert_eq!(error.code, "planar.degenerate-face", "{error}");

        // 自交「8 字」：边 (4,0)→(0,1) 与 (2,1)→(0,0) 相交，有符号面积非零。
        let plane = PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        };
        let error = PlanarFace::new(
            plane,
            vec![
                Point3::ORIGIN,
                point(4.0, 0.0, 0.0),
                point(0.0, 1.0, 0.0),
                point(2.0, 1.0, 0.0),
            ],
        )
        .unwrap_err();
        assert!(
            error.code == "planar.self-intersection" || error.code == "planar.triangulation",
            "自交环必须以可读错误拒绝，实际 {error}"
        );
    }

    #[test]
    fn face_new_reorients_clockwise_loop_to_outward() {
        let plane = PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        };
        let face = PlanarFace::new(
            plane,
            vec![
                Point3::ORIGIN,
                point(0.0, 1.0, 0.0),
                point(1.0, 1.0, 0.0),
                point(1.0, 0.0, 0.0),
            ],
        )
        .expect("顺时针环应被规整为逆时针");
        let frame = face.frame().expect("平面基有效");
        let uv: Vec<Uv> = face.outer.iter().map(|p| frame.uv(*p)).collect();
        assert!(signed_area(&uv) > 0.0, "规整后环应相对外法向逆时针");
        assert_close(face.area(), 1.0, 1e-12, "规整后面积");
    }

    #[test]
    fn face_helpers_tolerate_degenerate_frames() {
        let face = PlanarFace {
            plane: PlaneSurface {
                origin: Point3::ORIGIN,
                normal: Vec3::ZERO,
                x_axis: Vec3::X,
            },
            outer: vec![Point3::ORIGIN, point(1.0, 0.0, 0.0), point(1.0, 1.0, 0.0)],
        };
        assert_eq!(face.frame().unwrap_err().code, "planar.face-frame");
        assert_eq!(face.area(), 0.0, "退化平面基的面积按 0 处理");
    }

    #[test]
    fn solid_new_validates_tolerance_and_non_empty_faces() {
        assert_eq!(
            PlanarSolid::new_with_tolerance(Vec::new(), 0.0)
                .unwrap_err()
                .code,
            "planar.tolerance"
        );
        assert_eq!(
            PlanarSolid::new_with_tolerance(Vec::new(), f64::NAN)
                .unwrap_err()
                .code,
            "planar.tolerance"
        );
        assert_eq!(
            PlanarSolid::new_with_tolerance(Vec::new(), -1e-7)
                .unwrap_err()
                .code,
            "planar.tolerance"
        );
        assert_eq!(
            PlanarSolid::new(Vec::new()).unwrap_err().code,
            "solid.empty"
        );
    }

    #[test]
    fn solid_new_rejects_not_closed_non_manifold_and_orientation() {
        let faces = unit_box_solid().into_faces();

        // 少一个面：不闭合。
        let error = PlanarSolid::new(faces[..5].to_vec()).unwrap_err();
        assert_eq!(error.code, "solid.not-closed", "{error}");

        // 重复面：同一条边被 3 个面使用。
        let mut duplicated = unit_box_solid().into_faces();
        duplicated.push(duplicated[0].clone());
        let error = PlanarSolid::new(duplicated).unwrap_err();
        assert_eq!(error.code, "solid.non-manifold", "{error}");

        // 把单个面的法向取反（环仍按原方向）：规整后该面绕向反转，形成定向冲突。
        let mut flipped = unit_box_solid().into_faces();
        flipped[0].plane.normal = -flipped[0].plane.normal;
        let error = PlanarSolid::new(flipped).unwrap_err();
        assert_eq!(error.code, "solid.orientation", "{error}");
    }

    #[test]
    fn solid_new_rejects_zero_volume_flat_input() {
        // 两个重合、法向相反的正方形：边成对反向但体积为 0。
        let top = PlanarFace::new(
            PlaneSurface {
                origin: Point3::ORIGIN,
                normal: Vec3::Z,
                x_axis: Vec3::X,
            },
            vec![
                Point3::ORIGIN,
                point(1.0, 0.0, 0.0),
                point(1.0, 1.0, 0.0),
                point(0.0, 1.0, 0.0),
            ],
        )
        .expect("顶面");
        let bottom = PlanarFace::new(
            PlaneSurface {
                origin: Point3::ORIGIN,
                normal: -Vec3::Z,
                x_axis: Vec3::X,
            },
            vec![
                Point3::ORIGIN,
                point(0.0, 1.0, 0.0),
                point(1.0, 1.0, 0.0),
                point(1.0, 0.0, 0.0),
            ],
        )
        .expect("底面");
        let error = PlanarSolid::new(vec![top, bottom]).unwrap_err();
        assert_eq!(error.code, "solid.degenerate", "{error}");
    }

    #[test]
    fn solid_accepts_multiple_disjoint_shells() {
        let mut faces = unit_box_solid().into_faces();
        let second = PlanarSolid::box_from_corners(point(3.0, 0.0, 0.0), point(4.0, 1.0, 1.0))
            .expect("第二个盒子")
            .into_faces();
        faces.extend(second);
        let solid = PlanarSolid::new(faces).expect("多壳平面体应可构造");
        assert_close(solid.volume(), 2.0, 1e-12, "多壳体积");
        assert_close(solid.area(), 12.0, 1e-12, "多壳面积");
        assert!(solid.is_watertight());
        let brep = solid.to_brep().expect("多壳装配应成功");
        assert_eq!(brep.shells.len(), 2, "按共享边连通分量应得到两个壳");
        assert!(brep.flags.solid && brep.flags.closed);
    }

    #[test]
    fn box_from_corners_validates_coordinates() {
        let error =
            PlanarSolid::box_from_corners(Point3::new(f64::NAN, 0.0, 0.0), point(1.0, 1.0, 1.0))
                .unwrap_err();
        assert_eq!(error.code, "box.coordinates", "{error}");

        for (min, max) in [
            (Point3::ORIGIN, Point3::ORIGIN),
            (point(1.0, 0.0, 0.0), point(1.0, 1.0, 1.0)),
            (point(0.0, 2.0, 0.0), point(1.0, 1.0, 1.0)),
            (point(0.0, 0.0, 2.0), point(1.0, 1.0, 1.0)),
        ] {
            let error = PlanarSolid::box_from_corners(min, max).unwrap_err();
            assert_eq!(error.code, "box.degenerate", "{error}");
        }
    }

    #[test]
    fn manually_built_solids_support_diagnostic_queries() {
        // 空面表（绕过构造器）：signed_volume/bounds 走防御分支。
        let empty = PlanarSolid {
            faces: Vec::new(),
            tolerance: PLANAR_TOLERANCE,
        };
        assert_eq!(empty.signed_volume(), 0.0);
        assert_eq!(empty.volume(), 0.0);
        assert_eq!(empty.area(), 0.0);
        assert!(empty.bounds().is_none());

        // 单面开放实体：is_watertight=false。
        let open = PlanarSolid {
            faces: vec![square_face(Vec3::Z, false)],
            tolerance: PLANAR_TOLERANCE,
        };
        assert!(!open.is_watertight());
        assert!(open.bounds().is_some());
        assert_close(open.area(), 1.0, 1e-12, "单面面积");
    }

    #[test]
    fn to_brep_rejects_bad_tolerance_and_degenerate_inputs() {
        let solid = unit_box_solid();
        assert_eq!(
            solid.to_brep_with_tolerance(0.0).unwrap_err().code,
            "planar.tolerance"
        );
        assert_eq!(
            solid.to_brep_with_tolerance(f64::NAN).unwrap_err().code,
            "planar.tolerance"
        );

        let empty = PlanarSolid {
            faces: Vec::new(),
            tolerance: PLANAR_TOLERANCE,
        };
        assert_eq!(empty.to_brep().unwrap_err().code, "solid.degenerate");

        let bad_frame = PlanarSolid {
            faces: vec![PlanarFace {
                plane: PlaneSurface {
                    origin: Point3::ORIGIN,
                    normal: Vec3::ZERO,
                    x_axis: Vec3::X,
                },
                outer: vec![Point3::ORIGIN, point(1.0, 0.0, 0.0), point(1.0, 1.0, 0.0)],
            }],
            tolerance: PLANAR_TOLERANCE,
        };
        assert_eq!(bad_frame.to_brep().unwrap_err().code, "planar.face-frame");
    }

    #[test]
    fn to_brep_rejects_open_solid() {
        let faces = unit_box_solid().into_faces();
        let open = PlanarSolid {
            faces: faces[..5].to_vec(),
            tolerance: PLANAR_TOLERANCE,
        };
        let error = open.to_brep().unwrap_err();
        assert_eq!(error.code, "boolean.non-manifold", "{error}");
        assert!(error.message.contains("裸边"), "{error}");
    }

    #[test]
    fn builder_add_face_rejects_degenerate_polygons() {
        let frame = PlaneFrame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).expect("平面基");
        let mut builder = TopologyBuilder::new(1e-7, Point3::ORIGIN);
        assert!(builder.add_face(frame, &[]).is_none());
        assert!(builder
            .add_face(frame, &[Point3::ORIGIN, point(1.0, 0.0, 0.0)])
            .is_none());

        let mut builder = TopologyBuilder::new(1e-7, Point3::ORIGIN);
        assert!(builder
            .add_face(
                frame,
                &[
                    Point3::ORIGIN,
                    point(1.0, 0.0, 0.0),
                    Point3::new(f64::NAN, 1.0, 0.0),
                ],
            )
            .is_none());

        let mut builder = TopologyBuilder::new(1e-7, Point3::ORIGIN);
        assert!(builder
            .add_face(
                frame,
                &[Point3::ORIGIN, point(1.0, 0.0, 0.0), Point3::ORIGIN]
            )
            .is_none());

        let mut builder = TopologyBuilder::new(1e-7, Point3::ORIGIN);
        assert!(builder
            .add_face(
                frame,
                &[Point3::ORIGIN, point(1.0, 0.0, 0.0), point(2.0, 0.0, 0.0),],
            )
            .is_none());
    }

    #[test]
    fn builder_add_face_normalizes_clockwise_and_counts_shells() {
        let frame = PlaneFrame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).expect("平面基");
        let clockwise = [
            Point3::ORIGIN,
            point(0.0, 1.0, 0.0),
            point(1.0, 1.0, 0.0),
            point(1.0, 0.0, 0.0),
        ];
        let shifted = clockwise.map(|point| point + Vec3::X * 3.0);
        let mut builder = TopologyBuilder::new(1e-7, Point3::ORIGIN);
        assert_eq!(builder.add_face(frame, &clockwise), Some(0));
        assert_eq!(builder.add_face(frame, &shifted), Some(1));
        let result = builder.finish(false).expect("非严格诊断模式应返回结果");
        assert_eq!(result.face_count, 2);
        assert_eq!(result.shell_count, 2, "两张不共边的面应形成两个壳");
        assert!(result.naked_edges > 0);
        assert!(!result.warnings.is_empty());
        assert!(!result.brep.flags.solid && !result.brep.flags.closed);
        result
            .brep
            .validate()
            .expect("非严格诊断结果仍应通过核心校验");
    }

    #[test]
    fn builder_finish_handles_empty_and_strict_non_manifold() {
        let empty = TopologyBuilder::new(1e-7, Point3::ORIGIN);
        let result = empty.finish(true).expect("空装配器应返回空结果");
        assert_eq!(result.face_count, 0);
        assert_eq!(result.shell_count, 0);
        assert_eq!(result.naked_edges, 0);
        assert!(result.brep.faces.is_empty());
        assert!(result.brep.flags.topology_complete);
        assert!(!result.brep.flags.solid);
        result.brep.validate().expect("空 Brep 应通过校验");

        let frame = PlaneFrame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).expect("平面基");
        let square = [
            Point3::ORIGIN,
            point(1.0, 0.0, 0.0),
            point(1.0, 1.0, 0.0),
            point(0.0, 1.0, 0.0),
        ];
        let mut builder = TopologyBuilder::new(1e-7, Point3::ORIGIN);
        assert_eq!(builder.add_face(frame, &square), Some(0));
        let error = match builder.finish(true) {
            Ok(_) => panic!("开放单面实体必须被拒绝"),
            Err(error) => error,
        };
        assert_eq!(error.code, "boolean.non-manifold", "{error}");
        assert!(error.message.contains("裸边"), "{error}");
    }

    #[test]
    fn from_brep_rejects_empty_bad_surface_and_non_plane() {
        assert_eq!(
            PlanarSolid::from_brep(&Brep::new(1e-7)).unwrap_err().code,
            "solid.empty"
        );

        let mut brep = unit_box_brep();
        brep.faces[0].surface = brep.surfaces.len();
        assert_eq!(
            PlanarSolid::from_brep(&brep).unwrap_err().code,
            "brep.surface-index"
        );

        let mut brep = unit_box_brep();
        let surface = brep.faces[0].surface;
        brep.surfaces[surface] = Surface::Cylinder(CylinderSurface {
            origin: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::X,
            radius: 1.0,
        });
        assert_eq!(
            PlanarSolid::from_brep(&brep).unwrap_err().code,
            "planar.unsupported"
        );
    }

    #[test]
    fn from_brep_rejects_missing_outer_loop_and_holes() {
        // 单环但标成内环：找不到 outer。
        let mut brep = unit_box_brep();
        let loop_index = brep.faces[0].loops[0];
        brep.loops[loop_index].kind = LoopKind::Inner;
        assert_eq!(
            PlanarSolid::from_brep(&brep).unwrap_err().code,
            "planar.outer-loop"
        );

        // 附加一个内环：带孔面显式 unsupported。
        let mut brep = unit_box_brep();
        let loop_index = brep.faces[0].loops[0];
        brep.faces[0].loops.push(loop_index);
        assert_eq!(
            PlanarSolid::from_brep(&brep).unwrap_err().code,
            "planar.unsupported"
        );
    }

    #[test]
    fn from_brep_honours_reversed_face_flag_and_rejects_inconsistency() {
        // face.reversed 会把面法向取反；若环方向没有同步，必须显式报定向冲突，
        // 而不是悄悄输出一个法向错误的实体。
        let mut brep = unit_box_brep();
        brep.faces[0].reversed = true;
        let error = PlanarSolid::from_brep(&brep).unwrap_err();
        assert_eq!(error.code, "solid.orientation", "{error}");
        assert!(error.message.contains("定向冲突"), "{error}");
    }

    #[test]
    fn round_trip_preserves_volume_area_and_topology() {
        let solid = PlanarSolid::box_from_corners(point(-1.0, 0.5, 2.0), point(1.0, 2.5, 3.0))
            .expect("偏移盒子");
        let brep = solid.to_brep().expect("装配");
        let parsed = PlanarSolid::from_brep(&brep).expect("提取");
        assert_close(parsed.volume(), solid.volume(), 1e-12, "往返体积");
        assert_close(parsed.area(), solid.area(), 1e-12, "往返面积");
        assert_eq!(parsed.faces().len(), solid.faces().len());
        assert_eq!(parsed.tolerance(), solid.tolerance());
    }
}
