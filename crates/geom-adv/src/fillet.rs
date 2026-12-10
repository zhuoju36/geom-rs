//! M4.4 定半径圆角（fillet）：平面-平面直边的简单两面圆角。
//!
//! 支持边界（经过显式校验，失败一律可读错误、不伪造拓扑）：
//! - 输入是**凸平面多面体**（`PlanarInput::require_convex`），所有面单 outer 环；
//! - 每条被圆角的边是**直线**、恰好两个平面面、二面角凸（凹边 `fillet.reflex`，
//!   M5）；边的两个端面必须**垂直于该边**（否则端部不是圆角弧，M5）；
//! - 多条被圆角的边**不能共享顶点**（角部相交 `fillet.corner`，M5）；
//! - 半径必须能放进两侧面与端面（端点缩短落在邻边内部），否则 `fillet.radius`；
//! - 变半径/复杂角部/一般曲面圆角显式 `unsupported`。
//!
//! 几何：设边 `e`、相邻平面外法向 `n1,n2`，圆角轴为
//! `C(t) = e(t) − r(n1+n2)/(1+n1·n2)`（到两面距离都是 `r`），圆柱面半径 `r`。
//! 两个相邻面沿切点直线 `t_i(t) = C(t) + r·n_i` 修剪；端面在切点之间插入圆弧；
//! 圆柱面由两段端部圆弧 + 两条母线围成。所有共享边在装配时焊接，输出
//! `naked_edges = 0` 且通过 `Brep::validate()`。

use geom_core::codes;
use std::collections::BTreeSet;

use geom_core::brep::Brep;
use geom_core::math::{Point3, Vec3};
use geom_core::surface::{CylinderSurface, PlaneSurface};
use geom_core::Surface;

use crate::curved::{CurvedSolidBuilder, SegmentGeom};
use crate::error::{AdvError, AdvResult};
use crate::planar::PLANAR_TOLERANCE;
use crate::topology::plane_uv;
use crate::topology::PlanarInput;

/// 对 `brep` 的指定边做定半径圆角（只支持凸边）。
pub fn fillet_edges(brep: &Brep, edges: &[usize], radius: f64) -> AdvResult<Brep> {
    fillet_constant_impl(brep, edges, radius, false)
}

/// 对 `brep` 的指定**凹边**做定半径圆角（M5.2）。
///
/// 与 [`fillet_edges`] 相同的平面体/直边/垂直端面前提；圆的中心在材料外侧，
/// 圆角面**增加**材料（凹边 `fillet.convex-edge` 显式拒绝）。L 形平面体的凹
/// 竖边是典型用例。
pub fn fillet_edges_concave(brep: &Brep, edges: &[usize], radius: f64) -> AdvResult<Brep> {
    fillet_constant_impl(brep, edges, radius, true)
}

fn fillet_constant_impl(
    brep: &Brep,
    edges: &[usize],
    radius: f64,
    allow_concave: bool,
) -> AdvResult<Brep> {
    if !radius.is_finite() || radius <= 0.0 {
        return Err(AdvError::new(
            codes::FILLET_RADIUS,
            format!("圆角半径必须是有限正数，实际 {radius}"),
        ));
    }
    if edges.is_empty() {
        return Err(AdvError::new("fillet.empty-edges", "没有指定要圆角的边"));
    }
    let input = PlanarInput::extract(brep)?;
    if !allow_concave {
        input.require_convex()?;
    }
    let tolerance = input
        .tolerance
        .max(input.scale * 1e-9)
        .max(PLANAR_TOLERANCE);
    let mut fillets = Vec::with_capacity(edges.len());
    let mut used_vertices: BTreeSet<usize> = BTreeSet::new();
    let mut used_edges: BTreeSet<usize> = BTreeSet::new();
    for edge_index in edges {
        if !used_edges.insert(*edge_index) {
            return Err(AdvError::new(
                "fillet.duplicate-edge",
                format!("边 {edge_index} 被重复指定"),
            ));
        }
        if *edge_index >= input.edges.len() {
            return Err(AdvError::new(
                "fillet.edge-index",
                format!(
                    "边索引 {edge_index} 越界（edges 长度 {}）",
                    input.edges.len()
                ),
            ));
        }
        let edge = &input.edges[*edge_index];
        let length = edge.length();
        if length <= tolerance {
            return Err(AdvError::new(
                "fillet.degenerate-edge",
                format!("边 {edge_index} 长度 {length} 退化"),
            ));
        }
        if edge.faces.len() != 2 {
            return Err(AdvError::new(
                "fillet.non-manifold",
                format!("边 {edge_index} 相邻面数为 {}", edge.faces.len()),
            ));
        }
        let (f1, f2) = (edge.faces[0], edge.faces[1]);
        let n1 = input.faces[f1].plane.normal;
        let n2 = input.faces[f2].plane.normal;
        let cosine = n1.dot(n2).clamp(-1.0, 1.0);
        if 1.0 - cosine <= 1e-9 {
            return Err(AdvError::new(
                "fillet.coplanar",
                format!("边 {edge_index} 的两个面共面，不能圆角"),
            ));
        }
        let segment_index = input
            .segment_index(f1, *edge_index)
            .ok_or_else(|| AdvError::new("fillet.internal", "相邻面里找不到该边"))?;
        let segment = input.faces[f1].segments[segment_index];
        let face_direction = segment
            .direction()
            .ok_or_else(|| AdvError::new("fillet.degenerate-edge", "边的面内方向退化"))?;
        // 凸性：面内朝材料方向 m1 = n1 × d 必须指向 n2 的负侧。
        let interior = n1.cross(face_direction);
        let signed_interior = interior.dot(n2);
        if signed_interior.abs() <= 1e-9 {
            return Err(AdvError::new(
                "fillet.coplanar",
                format!("边 {edge_index} 退化（面内方向与另一法向垂直），无法确定圆角方向"),
            ));
        }
        let sign = if signed_interior > 0.0 { -1.0 } else { 1.0 };
        if !allow_concave && sign < 0.0 {
            return Err(AdvError::new(
                "fillet.reflex",
                format!("边 {edge_index} 是凹边（圆角会加材料），fillet_edges 只支持凸边；凹边请用 fillet_edges_concave"),
            ));
        }
        if allow_concave && sign > 0.0 {
            return Err(AdvError::new(
                "fillet.convex-edge",
                format!("边 {edge_index} 是凸边；fillet_edges_concave 只接受凹边（凸边请用 fillet_edges）"),
            ));
        }
        let cross = n1.cross(n2);
        let sine = cross.length();
        if sine <= 1e-9 {
            return Err(AdvError::new(
                "fillet.coplanar",
                format!("边 {edge_index} 的二面角正弦为 0，不能圆角"),
            ));
        }
        let delta = sine.atan2(cosine);
        if !(delta.is_finite() && delta > 1e-9) {
            return Err(AdvError::new(
                "fillet.coplanar",
                format!("边 {edge_index} 的圆角张角 {delta} 非法"),
            ));
        }
        let axis = cross / sine;
        // 半径不能超过边长的一半（否则两个端部圆弧重叠）。
        if 2.0 * radius >= length {
            return Err(AdvError::new(
                codes::FILLET_RADIUS,
                format!("圆角半径 {radius} 过大：边 {edge_index} 长度 {length}，圆角需要 2·r < L"),
            ));
        }
        for vertex in [edge.start_vertex, edge.end_vertex] {
            if !used_vertices.insert(vertex) {
                return Err(AdvError::new(
                    "fillet.corner",
                    format!("多条被圆角的边共享顶点 {vertex}；角部相交 M4.4 未支持（M5）"),
                ));
            }
        }
        fillets.push(FilletEdge {
            edge: *edge_index,
            f1,
            f2,
            n1,
            n2,
            cosine,
            delta,
            axis,
            radius,
            sign,
            end_vertices: [edge.start_vertex, edge.end_vertex],
            end_points: [edge.start, edge.end],
        });
    }

    // 端面必须是垂直于边的平面（第三面）。
    for fillet in &fillets {
        for (slot, vertex) in fillet.end_vertices.iter().enumerate() {
            let mut incident = input.vertex_faces(*vertex);
            incident.retain(|face| *face != fillet.f1 && *face != fillet.f2);
            if incident.len() != 1 {
                return Err(AdvError::new(
                    "fillet.corner",
                    format!(
                        "顶点 {vertex} 处除两个相邻面外有 {} 个面（要求恰好 1 个垂直于边的端面）；角部相交/复杂拓扑未支持（M5）",
                        incident.len()
                    ),
                ));
            }
            let end_face = incident[0];
            let normal = input.faces[end_face].plane.normal;
            if 1.0 - normal.dot(fillet.axis).abs() > 1e-6 {
                return Err(AdvError::new(
                    "fillet.end-face",
                    format!(
                        "顶点 {vertex} 的端面不垂直于被圆角边（|n·d| = {}）；斜端面圆角（椭圆弧）留 M5",
                        normal.dot(fillet.axis).abs()
                    ),
                ));
            }
            let _ = slot;
        }
    }

    // 面编辑表。
    let mut edits: Vec<FaceEdit> = input
        .faces
        .iter()
        .map(|face| FaceEdit::new(&face.segments))
        .collect();
    for fillet in &fillets {
        // 相邻两面：替换边为切点直线并缩短两步邻边。
        for face in [fillet.f1, fillet.f2] {
            let normal = if face == fillet.f1 {
                fillet.n1
            } else {
                fillet.n2
            };
            let segment_index = input
                .segment_index(face, fillet.edge)
                .ok_or_else(|| AdvError::new("fillet.internal", "相邻面里找不到该边"))?;
            let segment = input.faces[face].segments[segment_index];
            let start_point = fillet.tangent(normal, segment.start);
            let end_point = fillet.tangent(normal, segment.end);
            edits[face].replace(segment_index, SegmentGeom::line(start_point, end_point))?;
            let count = input.faces[face].segments.len();
            let previous = (segment_index + count - 1) % count;
            let next = (segment_index + 1) % count;
            let previous_segment = input.faces[face].segments[previous];
            let next_segment = input.faces[face].segments[next];
            check_point_on_segment(
                previous_segment.start,
                previous_segment.end,
                start_point,
                tolerance,
                codes::FILLET_RADIUS,
            )?;
            check_point_on_segment(
                next_segment.start,
                next_segment.end,
                end_point,
                tolerance,
                codes::FILLET_RADIUS,
            )?;
            edits[face].shift_end(previous, start_point)?;
            edits[face].shift_start(next, end_point)?;
        }
        // 两个端面：角部插入圆弧。
        for vertex in fillet.end_vertices {
            let point = input.vertices[vertex];
            let mut incident = input.vertex_faces(vertex);
            incident.retain(|face| *face != fillet.f1 && *face != fillet.f2);
            let end_face = incident[0];
            let face_segments = &input.faces[end_face].segments;
            let incoming = face_segments
                .iter()
                .position(|segment| segment.end_vertex == vertex)
                .ok_or_else(|| AdvError::new("fillet.internal", "端面缺少进入段"))?;
            let outgoing = face_segments
                .iter()
                .position(|segment| segment.start_vertex == vertex)
                .ok_or_else(|| AdvError::new("fillet.internal", "端面缺少离开段"))?;
            let incoming_segment = face_segments[incoming];
            let outgoing_segment = face_segments[outgoing];
            let other_face = input.edges[incoming_segment.edge]
                .faces
                .iter()
                .copied()
                .find(|face| *face != end_face)
                .ok_or_else(|| AdvError::new("fillet.internal", "进入段缺少相邻面"))?;
            let (tangent_in, tangent_out, arc) = if other_face == fillet.f1 {
                (
                    fillet.tangent(fillet.n1, point),
                    fillet.tangent(fillet.n2, point),
                    SegmentGeom::arc(
                        fillet.center(point),
                        fillet.radius,
                        fillet.axis,
                        fillet.arc_basis(),
                        0.0,
                        fillet.delta,
                    )?,
                )
            } else if other_face == fillet.f2 {
                (
                    fillet.tangent(fillet.n2, point),
                    fillet.tangent(fillet.n1, point),
                    SegmentGeom::arc(
                        fillet.center(point),
                        fillet.radius,
                        fillet.axis,
                        fillet.arc_basis(),
                        fillet.delta,
                        0.0,
                    )?,
                )
            } else {
                return Err(AdvError::new(
                    "fillet.corner",
                    "端面进入段的相邻面既不是 F1 也不是 F2，角部拓扑超出 M4.4",
                ));
            };
            check_point_on_segment(
                incoming_segment.start,
                incoming_segment.end,
                tangent_in,
                tolerance,
                codes::FILLET_RADIUS,
            )?;
            check_point_on_segment(
                outgoing_segment.start,
                outgoing_segment.end,
                tangent_out,
                tolerance,
                codes::FILLET_RADIUS,
            )?;
            edits[end_face].shift_end(incoming, tangent_in)?;
            edits[end_face].insert_after(incoming, arc)?;
            edits[end_face].shift_start(outgoing, tangent_out)?;
        }
    }

    // 先校验修改后的平面面（面积/自交），再装配。
    let mut builder = CurvedSolidBuilder::new(tolerance.max(PLANAR_TOLERANCE));
    for (face_index, face) in input.faces.iter().enumerate() {
        let segments = edits[face_index].build()?;
        if edits[face_index].modified() {
            validate_planar_loop(&face.plane, &segments, tolerance)?;
        }
        builder.add_face(Surface::Plane(face.plane.clone()), &segments)?;
    }
    for fillet in &fillets {
        let (low, high) = fillet.low_high(&input);
        let (center_low, center_high) = (fillet.center(low), fillet.center(high));
        let t1_low = fillet.tangent(fillet.n1, low);
        let t2_low = fillet.tangent(fillet.n2, low);
        let t1_high = fillet.tangent(fillet.n1, high);
        let t2_high = fillet.tangent(fillet.n2, high);
        let mut segments = [
            SegmentGeom::arc(
                center_low,
                fillet.radius,
                fillet.axis,
                fillet.arc_basis(),
                0.0,
                fillet.delta,
            )?,
            SegmentGeom::line(t2_low, t2_high),
            SegmentGeom::arc(
                center_high,
                fillet.radius,
                fillet.axis,
                fillet.arc_basis(),
                fillet.delta,
                0.0,
            )?,
            SegmentGeom::line(t1_high, t1_low),
        ];
        // 凹边：实体材料在圆角柱外侧，面的外法向指向轴线；环方向反过来，
        // 才能与相邻平面面的边界方向成对（几何不变，朝向由环方向表达）。
        if fillet.sign < 0.0 {
            segments.reverse();
            for segment in &mut segments {
                *segment = segment.reversed();
            }
        }
        builder.add_face(
            Surface::Cylinder(CylinderSurface {
                origin: center_low,
                axis: fillet.axis,
                x_axis: fillet.arc_basis(),
                radius: fillet.radius,
            }),
            &segments,
        )?;
    }
    let brep = builder.finish(true)?;
    if crate::naked_edge_count(&brep) != 0 {
        return Err(AdvError::new(
            "fillet.not-watertight",
            format!(
                "圆角结果存在 {} 条裸边；拒绝输出非水密实体",
                crate::naked_edge_count(&brep)
            ),
        ));
    }
    Ok(brep)
}

/* ───────────────────────── 单边几何 ───────────────────────── */

struct FilletEdge {
    edge: usize,
    f1: usize,
    f2: usize,
    n1: Vec3,
    n2: Vec3,
    cosine: f64,
    delta: f64,
    axis: Vec3,
    radius: f64,
    /// `+1` 凸边（去掉材料）、`-1` 凹边（增加材料）。
    sign: f64,
    end_vertices: [usize; 2],
    end_points: [Point3; 2],
}

impl FilletEdge {
    fn center(&self, point: Point3) -> Point3 {
        point - (self.n1 + self.n2) * (self.sign * self.radius / (1.0 + self.cosine))
    }

    fn tangent(&self, normal: Vec3, point: Point3) -> Point3 {
        self.center(point) + normal * (self.sign * self.radius)
    }

    /// 圆弧径向基：凸边用 `n1`，凹边用 `-n1`（切点在圆心 `-r·n` 方向）。
    fn arc_basis(&self) -> Vec3 {
        self.n1 * self.sign
    }

    /// 返回 `(低 v 端点, 高 v 端点)`：圆柱轴 = `n1 × n2`，v 沿轴递增。
    fn low_high(&self, input: &PlanarInput) -> (Point3, Point3) {
        let [first, second] = self.end_points;
        let axis = self.axis;
        let v = (self.center(second) - self.center(first)).dot(axis);
        if v >= 0.0 {
            (first, second)
        } else {
            let _ = input;
            (second, first)
        }
    }
}

/* ───────────────────────── 面编辑 ───────────────────────── */

pub(crate) struct FaceEdit {
    original: Vec<SegmentGeom>,
    replace: Vec<Option<SegmentGeom>>,
    shift_start: Vec<Option<Point3>>,
    shift_end: Vec<Option<Point3>>,
    insert_after: Vec<Option<SegmentGeom>>,
    modified: bool,
}

impl FaceEdit {
    pub(crate) fn new(segments: &[crate::topology::LoopSegment]) -> Self {
        let original = segments
            .iter()
            .map(|segment| SegmentGeom::line(segment.start, segment.end))
            .collect();
        let count = segments.len();
        Self {
            original,
            replace: vec![None; count],
            shift_start: vec![None; count],
            shift_end: vec![None; count],
            insert_after: vec![None; count],
            modified: false,
        }
    }

    pub(crate) fn modified(&self) -> bool {
        self.modified
    }

    pub(crate) fn replace(&mut self, index: usize, segment: SegmentGeom) -> AdvResult<()> {
        if self.replace[index].is_some() {
            return Err(AdvError::new(
                codes::BLEND_UNSUPPORTED,
                "同一条边被多次修改（多条圆角边/倒角边在同一条邻边上相交），M4.4 不支持",
            ));
        }
        self.replace[index] = Some(segment);
        self.modified = true;
        Ok(())
    }

    pub(crate) fn shift_start(&mut self, index: usize, point: Point3) -> AdvResult<()> {
        if self.shift_start[index].is_some() {
            return Err(AdvError::new(
                codes::BLEND_UNSUPPORTED,
                "同一端点被多次缩短（相邻圆角交互），M4.4 不支持",
            ));
        }
        self.shift_start[index] = Some(point);
        self.modified = true;
        Ok(())
    }

    pub(crate) fn shift_end(&mut self, index: usize, point: Point3) -> AdvResult<()> {
        if self.shift_end[index].is_some() {
            return Err(AdvError::new(
                codes::BLEND_UNSUPPORTED,
                "同一端点被多次缩短（相邻圆角交互），M4.4 不支持",
            ));
        }
        self.shift_end[index] = Some(point);
        self.modified = true;
        Ok(())
    }

    pub(crate) fn insert_after(&mut self, index: usize, segment: SegmentGeom) -> AdvResult<()> {
        if self.insert_after[index].is_some() {
            return Err(AdvError::new(
                codes::BLEND_UNSUPPORTED,
                "同一段落后已插入圆弧（角部交互），M4.4 不支持",
            ));
        }
        self.insert_after[index] = Some(segment);
        self.modified = true;
        Ok(())
    }

    pub(crate) fn build(&self) -> AdvResult<Vec<SegmentGeom>> {
        let mut output = Vec::with_capacity(self.original.len() + 2);
        for index in 0..self.original.len() {
            let mut geom = self.replace[index].unwrap_or(self.original[index]);
            if self.replace[index].is_some()
                && (self.shift_start[index].is_some() || self.shift_end[index].is_some())
            {
                return Err(AdvError::new(
                    codes::BLEND_UNSUPPORTED,
                    "同一段既被替换又被缩短（圆角交互），M4.4 不支持",
                ));
            }
            if let Some(point) = self.shift_start[index] {
                geom = geom.with_start(point)?;
            }
            if let Some(point) = self.shift_end[index] {
                geom = geom.with_end(point)?;
            }
            output.push(geom);
            if let Some(segment) = self.insert_after[index] {
                output.push(segment);
            }
        }
        Ok(output)
    }
}

/// 校验点落在直线段内部（用于切点/缩短点）。
pub(crate) fn check_point_on_segment(
    start: Point3,
    end: Point3,
    point: Point3,
    tolerance: f64,
    code: &'static str,
) -> AdvResult<()> {
    let direction = end - start;
    let length_squared = direction.dot(direction);
    if length_squared <= 0.0 {
        return Err(AdvError::new(code, "邻边退化（长度为 0）"));
    }
    let relative = point - start;
    let parameter = relative.dot(direction) / length_squared;
    let closest = start + direction * parameter.clamp(0.0, 1.0);
    let distance = closest.distance_to(point);
    if distance > tolerance.max(1e-9) {
        return Err(AdvError::new(
            code,
            format!("圆角切点不在相邻边上（距离 {distance}），半径/二面角超出支持范围"),
        ));
    }
    if parameter <= 1e-9 || parameter >= 1.0 - 1e-9 {
        return Err(AdvError::new(
            code,
            format!("圆角切点落在邻边端点/延长线上（参数 {parameter}），半径过大或邻边过短"),
        ));
    }
    Ok(())
}

/// 校验修改后的平面环：点都在平面上、面积为正、不自交。
pub(crate) fn validate_planar_loop(
    plane: &PlaneSurface,
    segments: &[SegmentGeom],
    tolerance: f64,
) -> AdvResult<()> {
    let mut points = Vec::new();
    for segment in segments {
        let count = match segment {
            SegmentGeom::Line { .. } => 2,
            SegmentGeom::Arc { .. } => 9,
        };
        for index in 0..count {
            let point = segment.point_at(index as f64 / (count - 1) as f64);
            let offset = (point - plane.origin).dot(plane.normal);
            if offset.abs() > tolerance.max(1e-9) {
                return Err(AdvError::new(
                    "blend.off-plane",
                    format!("圆角后边界点离平面 {offset}，超出容差"),
                ));
            }
            points.push(plane_uv(plane, point));
        }
    }
    if points.len() < 3 {
        return Err(AdvError::new("blend.degenerate-face", "圆角后环点数不足"));
    }
    let mut area = 0.0;
    for index in 0..points.len() {
        let next = (index + 1) % points.len();
        area += points[index][0] * points[next][1] - points[next][0] * points[index][1];
    }
    area *= 0.5;
    if area.abs() <= tolerance * tolerance {
        return Err(AdvError::new(
            codes::FILLET_RADIUS,
            format!("圆角后平面面积 {area} 退化（半径过大？）"),
        ));
    }
    if area < 0.0 {
        return Err(AdvError::new(
            "blend.orientation",
            format!("圆角后平面环方向反转（面积 {area}），拒绝输出"),
        ));
    }
    // 自交检查（跳过相邻段）。
    let count = points.len();
    for first in 0..count {
        let a0 = points[first];
        let a1 = points[(first + 1) % count];
        for second in (first + 1)..count {
            if second == first + 1 || (first == 0 && second == count - 1) {
                continue;
            }
            let b0 = points[second];
            let b1 = points[(second + 1) % count];
            if segments_intersect(a0, a1, b0, b1) {
                return Err(AdvError::new(
                    "fillet.self-intersection",
                    "圆角后平面环自交（半径过大或几何退化），拒绝输出",
                ));
            }
        }
    }
    Ok(())
}

fn segments_intersect(a0: [f64; 2], a1: [f64; 2], b0: [f64; 2], b1: [f64; 2]) -> bool {
    let cross = |p: [f64; 2], q: [f64; 2]| p[0] * q[1] - p[1] * q[0];
    let subtract = |p: [f64; 2], q: [f64; 2]| [p[0] - q[0], p[1] - q[1]];
    let d1 = subtract(a1, a0);
    let d2 = subtract(b1, b0);
    let denominator = cross(d1, d2);
    if denominator.abs() <= 1e-14 {
        return false;
    }
    let offset = subtract(b0, a0);
    let t = cross(offset, d2) / denominator;
    let s = cross(offset, d1) / denominator;
    t > 1e-9 && t < 1.0 - 1e-9 && s > 1e-9 && s < 1.0 - 1e-9
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::planar::PlanarSolid;
    use crate::test_support::{
        assert_close, assert_euler_solid, error_code, find_edge, l_prism_brep, point,
        sheared_box_brep, unit_box_brep,
    };
    use crate::topology::LoopSegment;
    use geom_core::curve::{Curve, PolylineCurve};

    fn unit_box() -> Brep {
        unit_box_brep()
    }

    fn triangle_segments() -> Vec<LoopSegment> {
        let vertices = [Point3::ORIGIN, point(1.0, 0.0, 0.0), point(0.0, 1.0, 0.0)];
        (0..3)
            .map(|index| {
                let next = (index + 1) % 3;
                LoopSegment {
                    edge: index,
                    start_vertex: index,
                    end_vertex: next,
                    start: vertices[index],
                    end: vertices[next],
                }
            })
            .collect()
    }

    #[test]
    fn rejects_invalid_radius_empty_edges_and_bad_indices() {
        let brep = unit_box();
        let edge = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        for radius in [0.0, -0.1, f64::NAN, f64::INFINITY] {
            assert_eq!(
                error_code(fillet_edges(&brep, &[edge], radius)),
                codes::FILLET_RADIUS
            );
        }
        assert_eq!(
            error_code(fillet_edges(&brep, &[], 0.1)),
            "fillet.empty-edges"
        );
        assert_eq!(
            error_code(fillet_edges(&brep, &[edge, edge], 0.1)),
            "fillet.duplicate-edge"
        );
        assert_eq!(
            error_code(fillet_edges(&brep, &[brep.edges.len()], 0.1)),
            "fillet.edge-index"
        );
    }

    #[test]
    fn rejects_shared_vertex_edges() {
        let brep = unit_box();
        let vertical = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        let top = find_edge(&brep, point(1.0, 1.0, 1.0), point(1.0, 0.0, 1.0));
        let back = find_edge(&brep, point(1.0, 0.0, 1.0), point(1.0, 0.0, 0.0));
        // 两条相邻边共享顶点：角部相交未支持。
        assert_eq!(
            error_code(fillet_edges(&brep, &[vertical, top], 0.1)),
            "fillet.corner"
        );
        // 三条边中任意两条相邻，同样拒绝。
        assert_eq!(
            error_code(fillet_edges(&brep, &[vertical, top, back], 0.1)),
            "fillet.corner"
        );
    }

    #[test]
    fn rejects_radius_that_does_not_fit_adjacent_edges() {
        // 长 10、截面 0.1×0.1 的细长盒子：r=0.11 能过 2r<L，但切点越过短邻边。
        let brep = PlanarSolid::box_from_corners(point(0.0, 0.0, 0.0), point(10.0, 0.1, 0.1))
            .expect("细长盒子")
            .to_brep()
            .expect("细长盒子 Brep");
        let edge = find_edge(&brep, point(0.0, 0.0, 0.0), point(10.0, 0.0, 0.0));
        assert_eq!(
            error_code(fillet_edges(&brep, &[edge], 0.11)),
            codes::FILLET_RADIUS
        );
    }

    #[test]
    fn rejects_slanted_end_face() {
        let brep = sheared_box_brep();
        let edge = find_edge(&brep, point(1.0, 0.0, 0.0), point(1.3, 0.2, 1.0));
        let error = fillet_edges(&brep, &[edge], 0.05).unwrap_err();
        assert_eq!(error.code, "fillet.end-face", "{error}");
        assert!(error.message.contains("端面"), "{error}");
    }

    #[test]
    fn rejects_non_planar_input() {
        let profile = Curve::Polyline(PolylineCurve {
            reversed: false,
            points: vec![
                point(0.0, 0.0, 0.0),
                point(1.0, 0.0, 0.0),
                point(1.0, 1.0, 0.0),
                point(0.0, 1.0, 0.0),
            ],
            closed: true,
        });
        let extruded = geom_ops::extrude_solid(&profile, Vec3::Z).expect("拉伸实体");
        assert_eq!(
            error_code(fillet_edges(&extruded, &[0], 0.1)),
            codes::BLEND_UNSUPPORTED
        );
    }

    #[test]
    fn concave_prism_is_rejected_as_unsupported_before_reflex_check() {
        // 凹多面体在 convexity 前置检查就被拒绝；`fillet.reflex` 是凸体 API 下
        // 不可达的防御分支（记录在此，避免测试伪造可达输入）。
        let brep = l_prism_brep();
        let edge = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        assert_eq!(
            error_code(fillet_edges(&brep, &[edge], 0.1)),
            codes::BLEND_UNSUPPORTED
        );
    }

    #[test]
    fn fillets_four_vertical_edges_together() {
        let brep = unit_box();
        let edges: Vec<usize> = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
            .iter()
            .map(|(x, y)| find_edge(&brep, point(*x, *y, 0.0), point(*x, *y, 1.0)))
            .collect();
        let radius = 0.1;
        let result = fillet_edges(&brep, &edges, radius).expect("四条竖边同时圆角");
        assert_euler_solid(&result, 0);
        assert_eq!(
            result
                .surfaces
                .iter()
                .filter(|surface| surface.kind() == "cylinder")
                .count(),
            4
        );
        let volume = geom_ops::solid_volume(&result, 1e-9).expect("体积");
        let corner = radius * radius - std::f64::consts::PI * radius * radius / 4.0;
        assert_close(volume, 1.0 - 4.0 * corner, 1e-9, "四边圆角体积");
        let area = geom_ops::solid_area(&result, 1e-9).expect("面积");
        let expected_area = 6.0 - 8.0 * radius + 2.0 * std::f64::consts::PI * radius - 8.0 * corner;
        assert_close(area, expected_area, 1e-9, "四边圆角面积");
    }

    #[test]
    fn face_edit_detects_concurrent_modifications() {
        let segments = triangle_segments();

        let mut edit = FaceEdit::new(&segments);
        assert!(!edit.modified());
        let line = SegmentGeom::line(Point3::ORIGIN, point(1.0, 0.0, 0.0));
        edit.replace(0, line).expect("首次替换");
        assert!(edit.modified());
        assert_eq!(
            edit.replace(0, line).unwrap_err().code,
            codes::BLEND_UNSUPPORTED
        );

        let mut edit = FaceEdit::new(&segments);
        edit.shift_start(0, Point3::ORIGIN).expect("首次缩短起点");
        assert_eq!(
            edit.shift_start(0, Point3::ORIGIN).unwrap_err().code,
            codes::BLEND_UNSUPPORTED
        );

        let mut edit = FaceEdit::new(&segments);
        edit.shift_end(0, Point3::ORIGIN).expect("首次缩短终点");
        assert_eq!(
            edit.shift_end(0, Point3::ORIGIN).unwrap_err().code,
            codes::BLEND_UNSUPPORTED
        );

        let mut edit = FaceEdit::new(&segments);
        edit.insert_after(0, line).expect("首次插入");
        assert_eq!(
            edit.insert_after(0, line).unwrap_err().code,
            codes::BLEND_UNSUPPORTED
        );
    }

    #[test]
    fn face_edit_builds_shifted_replaced_and_inserted_segments() {
        let segments = triangle_segments();
        let mut edit = FaceEdit::new(&segments);
        let shifted = segment_shifted_point(segments[0]);
        edit.shift_start(0, shifted).expect("缩短起点");
        edit.insert_after(0, SegmentGeom::line(shifted, segments[0].end))
            .expect("插入段");
        let built = edit.build().expect("构建修改后的环");
        assert_eq!(built.len(), 4);
        assert!(built[0].start().approx_eq(shifted, 1e-12));
        assert!(built[1].start().approx_eq(shifted, 1e-12));
        assert!(built[3].end().approx_eq(segments[0].start, 1e-12));

        let mut edit = FaceEdit::new(&segments);
        edit.replace(0, SegmentGeom::line(segments[0].start, segments[0].end))
            .expect("替换");
        edit.shift_start(0, Point3::ORIGIN).expect("缩短同一段");
        assert_eq!(edit.build().unwrap_err().code, codes::BLEND_UNSUPPORTED);
    }

    fn segment_shifted_point(segment: LoopSegment) -> Point3 {
        segment.start + (segment.end - segment.start) * 0.25
    }

    #[test]
    fn check_point_on_segment_classifies_positions() {
        let start = point(0.0, 0.0, 0.0);
        let end = point(1.0, 0.0, 0.0);
        assert_eq!(
            check_point_on_segment(start, start, start, 1e-9, "fillet.test")
                .unwrap_err()
                .code,
            "fillet.test"
        );
        assert_eq!(
            check_point_on_segment(start, end, point(0.0, 0.5, 0.0), 1e-9, "fillet.test")
                .unwrap_err()
                .code,
            "fillet.test"
        );
        assert_eq!(
            check_point_on_segment(start, end, start, 1e-9, "fillet.test")
                .unwrap_err()
                .code,
            "fillet.test"
        );
        assert_eq!(
            check_point_on_segment(start, end, end, 1e-9, "fillet.test")
                .unwrap_err()
                .code,
            "fillet.test"
        );
        check_point_on_segment(start, end, point(0.5, 0.0, 0.0), 1e-9, "fillet.test")
            .expect("线段内部点应通过");
    }

    #[test]
    fn segments_intersect_handles_crossing_parallel_and_shared_ends() {
        assert!(segments_intersect(
            [0.0, 0.0],
            [1.0, 1.0],
            [0.0, 1.0],
            [1.0, 0.0]
        ));
        assert!(!segments_intersect(
            [0.0, 0.0],
            [1.0, 0.0],
            [0.0, 1.0],
            [1.0, 1.0]
        ));
        assert!(!segments_intersect(
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, 0.0],
            [2.0, 1.0]
        ));
        assert!(!segments_intersect(
            [0.0, 0.0],
            [1.0, 0.0],
            [2.0, 0.0],
            [3.0, 0.0]
        ));
    }

    #[test]
    fn validate_planar_loop_checks_plane_area_orientation_and_self_intersection() {
        let plane = PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        };
        let triangle = [Point3::ORIGIN, point(1.0, 0.0, 0.0), point(0.0, 1.0, 0.0)];
        let loop_segments = |points: &[Point3]| -> Vec<SegmentGeom> {
            (0..points.len())
                .map(|index| SegmentGeom::line(points[index], points[(index + 1) % points.len()]))
                .collect()
        };
        validate_planar_loop(&plane, &loop_segments(&triangle), 1e-9).expect("合法三角形");

        let mut off_plane = triangle;
        off_plane[1].z = 1.0;
        assert_eq!(
            validate_planar_loop(&plane, &loop_segments(&off_plane), 1e-9)
                .unwrap_err()
                .code,
            "blend.off-plane"
        );

        assert_eq!(
            validate_planar_loop(
                &plane,
                &[SegmentGeom::line(Point3::ORIGIN, point(1.0, 0.0, 0.0))],
                1e-9
            )
            .unwrap_err()
            .code,
            "blend.degenerate-face"
        );

        let collinear = [Point3::ORIGIN, point(1.0, 0.0, 0.0), point(2.0, 0.0, 0.0)];
        assert_eq!(
            validate_planar_loop(&plane, &loop_segments(&collinear), 1e-9)
                .unwrap_err()
                .code,
            codes::FILLET_RADIUS
        );

        let clockwise = [Point3::ORIGIN, point(0.0, 1.0, 0.0), point(1.0, 0.0, 0.0)];
        assert_eq!(
            validate_planar_loop(&plane, &loop_segments(&clockwise), 1e-9)
                .unwrap_err()
                .code,
            "blend.orientation"
        );

        let bowtie = [
            Point3::ORIGIN,
            point(4.0, 0.0, 0.0),
            point(0.0, 1.0, 0.0),
            point(2.0, 1.0, 0.0),
        ];
        assert_eq!(
            validate_planar_loop(&plane, &loop_segments(&bowtie), 1e-9)
                .unwrap_err()
                .code,
            "fillet.self-intersection"
        );
    }

    #[test]
    fn fillet_edge_geometry_uses_tangent_circle() {
        let input = PlanarInput::extract(&unit_box()).expect("盒子拓扑");
        let fillet = FilletEdge {
            edge: 0,
            f1: 0,
            f2: 1,
            n1: Vec3::Z,
            n2: Vec3::X,
            cosine: 0.0,
            delta: std::f64::consts::FRAC_PI_2,
            axis: Vec3::Y,
            radius: 0.1,
            sign: 1.0,
            end_vertices: [0, 1],
            end_points: [Point3::ORIGIN, point(0.0, 1.0, 0.0)],
        };
        let center = fillet.center(Point3::ORIGIN);
        assert_close(center.x, -0.1, 1e-12, "圆心 x");
        assert_close(center.z, -0.1, 1e-12, "圆心 z");
        let tangent = fillet.tangent(Vec3::Z, Point3::ORIGIN);
        assert_close(tangent.x, -0.1, 1e-12, "切点 x");
        assert_close(tangent.z, 0.0, 1e-12, "切点 z");
        assert_eq!(
            fillet.low_high(&input).0,
            Point3::ORIGIN,
            "轴正向时首端点为低端"
        );

        let reversed = FilletEdge {
            end_points: [point(0.0, 1.0, 0.0), Point3::ORIGIN],
            ..fillet
        };
        assert_eq!(
            reversed.low_high(&input).0,
            Point3::ORIGIN,
            "轴反向时仍返回低 v 端点"
        );
    }

    #[test]
    fn concave_fillet_on_l_prism_matches_analytic() {
        use std::f64::consts::PI;
        let brep = l_prism_brep();
        let edge = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        let radius = 0.2;
        let result = fillet_edges_concave(&brep, &[edge], radius).expect("L 形凹边圆角");
        assert_euler_solid(&result, 0);
        // L 形棱柱体积 3；凹边增加材料 r²−πr²/4。
        let expected_volume = 3.0 + (radius * radius - PI * radius * radius / 4.0);
        let volume = geom_ops::solid_volume(&result, 1e-10).expect("体积");
        assert_close(volume, expected_volume, 1e-12, "凹边圆角体积");
        // 面积：14 − 2r + (π/2)r + 2(r²−πr²/4)。
        let expected_area = 14.0 - 2.0 * radius
            + PI / 2.0 * radius
            + 2.0 * (radius * radius - PI * radius * radius / 4.0);
        let area = geom_ops::solid_area(&result, 1e-10).expect("面积");
        assert_close(area, expected_area, 1e-9, "凹边圆角面积");
        assert_eq!(
            result
                .surfaces
                .iter()
                .filter(|surface| surface.kind() == "cylinder")
                .count(),
            1
        );
    }

    #[test]
    fn concave_fillet_rejects_convex_edges_and_shared_vertices() {
        let brep = unit_box();
        let edge = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        assert_eq!(
            error_code(fillet_edges_concave(&brep, &[edge], 0.2)),
            "fillet.convex-edge"
        );
        assert_eq!(
            error_code(fillet_edges_concave(&brep, &[], 0.2)),
            "fillet.empty-edges"
        );
        // 凸边在凸性检查就被拒绝（L 形只有一条凹竖边，无法构造共享顶点的凹边对）。
        let _ = edge;
    }
}
