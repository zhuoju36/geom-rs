//! M5.2 变半径圆角（平面体直边）：沿边线性半径。
//!
//! 与定半径 [`crate::fillet::fillet_edges`] 相同的前置条件（凸平面体、直边、端面
//! 垂直于边、不共享顶点），但两端半径可以不同：`r(t) = r_start + (r_end−r_start)·t/L`。
//!
//! 几何：设边方向 `d`、相邻外法向 `n1,n2`、`c = n1·n2`，圆角轴
//! `C(t) = e(t) − r(t)(n1+n2)/(1+c)`，切点 `t_i(t) = C(t) + r(t)·n_i`。由于
//! `C(t)` 与 `r(t)` 都线性，过渡面是以 `d` 为母线的**斜圆锥**，用一张精确的
//! 有理双二次 NURBS 表示：
//!
//! ```text
//! S(u,v) = C(v) + r(v)·A(u),  A(u) 为 n1→n2 的圆弧
//! ```
//!
//! 控制网 3×2：`P_{i,0} = C(0)+r(0)·q_i`、`P_{i,1} = C(L)+r(L)·q_i`，
//! `q = [n1, (n1+n2)/(1+c), n2]`，权重 `[1, cos(δ/2), 1]`（与 v 无关）。
//! 两张相邻平面被切点直线修剪；端面插入半径 `r(0)` / `r(L)` 的圆角弧；
//! 圆角面环 = 两条端弧 + 两条母线，pcurve 是参数域 `[0,1]²` 的 4 条直线。
//!
//! 不做：凹边变半径、共享顶点（角部）、非垂直端面；显式报错。

use geom_core::codes;
use std::collections::BTreeSet;

use geom_core::brep::{Brep, NaturalDomain};
use geom_core::math::{Point3, Vec3};
use geom_core::surface::NurbsSurface;
use geom_core::Surface;

use crate::curved::{CurvedSolidBuilder, SegmentGeom};
use crate::error::{AdvError, AdvResult};
use crate::fillet::{check_point_on_segment, validate_planar_loop, FaceEdit};
use crate::planar::PLANAR_TOLERANCE;
use crate::topology::PlanarInput;

/// 变半径圆角选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VariableFilletOptions {
    /// 两端半径相对差低于该阈值时按定半径（圆柱）输出，默认 `1e-9`。
    pub constant_radius_tolerance: f64,
}

impl Default for VariableFilletOptions {
    fn default() -> Self {
        Self {
            constant_radius_tolerance: 1e-9,
        }
    }
}

/// 沿 `edges` 做线性变半径圆角。
///
/// 半径方向约定：`radius_at_start` 作用在**输入 Brep** 每条边
/// `edge.vertex_start` 处，`radius_at_end` 作用在 `edge.vertex_end` 处。
/// 所有被选边共用同一对端半径；不共享顶点。
pub fn fillet_edges_variable(
    brep: &Brep,
    edges: &[usize],
    radius_at_start: f64,
    radius_at_end: f64,
    options: &VariableFilletOptions,
) -> AdvResult<Brep> {
    if !radius_at_start.is_finite()
        || !radius_at_end.is_finite()
        || radius_at_start <= 0.0
        || radius_at_end <= 0.0
    {
        return Err(AdvError::new(
            codes::FILLET_RADIUS,
            format!(
                "变半径圆角的两端半径必须是有限正数，实际 start={radius_at_start}, end={radius_at_end}"
            ),
        ));
    }
    let difference = (radius_at_end - radius_at_start).abs();
    let scale = radius_at_start.abs().max(radius_at_end.abs()).max(1e-300);
    if difference <= options.constant_radius_tolerance * scale {
        return crate::fillet::fillet_edges(brep, edges, 0.5 * (radius_at_start + radius_at_end));
    }
    if edges.is_empty() {
        return Err(AdvError::new("fillet.empty-edges", "没有指定要圆角的边"));
    }

    let input = PlanarInput::extract(brep)?;
    // 不整体要求凸多面体：这样凹边能返回 `fillet.concave-unsupported` 而不是
    // 笼统的 `blend.unsupported`；凸性逐边检查。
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
        let interior = n1.cross(face_direction);
        if interior.dot(n2) > 1e-9 {
            return Err(AdvError::new(
                "fillet.concave-unsupported",
                format!(
                    "边 {edge_index} 是凹边；变半径圆角只支持凸边（凹边变半径显式 unsupported）"
                ),
            ));
        }
        if interior.dot(n2).abs() <= 1e-9 {
            return Err(AdvError::new(
                "fillet.coplanar",
                format!("边 {edge_index} 退化（面内方向与另一法向垂直），无法确定圆角方向"),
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
        let axis = cross / sine;
        // 半径方向与输入 Brep 的 edge.vertex_start/end 对齐：把端半径映射到
        // PlanarInput 提取出的边方向（起止顶点可能相反）。
        let input_start_point = brep
            .edges
            .get(*edge_index)
            .and_then(|edge| edge.vertex_start)
            .and_then(|vertex| brep.vertices.get(vertex))
            .map(|vertex| vertex.point);
        let (r_start, r_end) = match input_start_point {
            Some(point) if point.distance_to(edge.end) <= point.distance_to(edge.start) => {
                (radius_at_end, radius_at_start)
            }
            _ => (radius_at_start, radius_at_end),
        };
        if 2.0 * r_start.max(r_end) >= length {
            return Err(AdvError::new(
                codes::FILLET_RADIUS,
                format!(
                    "变半径过大：边 {edge_index} 长度 {length}，端半径 ({r_start}, {r_end}) 需要 2·max(r) < L"
                ),
            ));
        }
        for vertex in [edge.start_vertex, edge.end_vertex] {
            if !used_vertices.insert(vertex) {
                return Err(AdvError::new(
                    "fillet.corner",
                    format!("多条被圆角的边共享顶点 {vertex}；变半径圆角暂不支持角部"),
                ));
            }
        }
        fillets.push(VariableFilletEdge {
            edge: *edge_index,
            f1,
            f2,
            n1,
            n2,
            cosine,
            delta,
            axis,
            r_start,
            r_end,
            start: edge.start,
            end: edge.end,
            length,
            end_vertices: [edge.start_vertex, edge.end_vertex],
        });
    }

    // 端面必须是垂直于边的平面（与定半径一致）。
    for fillet in &fillets {
        for vertex in fillet.end_vertices {
            let mut incident = input.vertex_faces(vertex);
            incident.retain(|face| *face != fillet.f1 && *face != fillet.f2);
            if incident.len() != 1 {
                return Err(AdvError::new(
                    "fillet.corner",
                    format!(
                        "顶点 {vertex} 处除两个相邻面外有 {} 个面（要求恰好 1 个垂直于边的端面）",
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
                        "顶点 {vertex} 的端面不垂直于被圆角边（|n·d| = {}）；变半径圆角要求垂直端面",
                        normal.dot(fillet.axis).abs()
                    ),
                ));
            }
        }
    }

    let mut edits: Vec<FaceEdit> = input
        .faces
        .iter()
        .map(|face| FaceEdit::new(&face.segments))
        .collect();
    for fillet in &fillets {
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
            check_point_on_segment(
                input.faces[face].segments[previous].start,
                input.faces[face].segments[previous].end,
                start_point,
                tolerance,
                codes::FILLET_RADIUS,
            )?;
            check_point_on_segment(
                input.faces[face].segments[next].start,
                input.faces[face].segments[next].end,
                end_point,
                tolerance,
                codes::FILLET_RADIUS,
            )?;
            edits[face].shift_end(previous, start_point)?;
            edits[face].shift_start(next, end_point)?;
        }
        for vertex in fillet.end_vertices {
            let point = input.vertices[vertex];
            let radius = fillet.radius_at(point);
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
                let tangent_in = fillet.tangent(fillet.n1, point);
                let tangent_out = fillet.tangent(fillet.n2, point);
                let arc = SegmentGeom::arc(
                    fillet.center(point),
                    radius,
                    fillet.axis,
                    fillet.n1,
                    0.0,
                    fillet.delta,
                )?;
                (tangent_in, tangent_out, arc)
            } else if other_face == fillet.f2 {
                let tangent_in = fillet.tangent(fillet.n2, point);
                let tangent_out = fillet.tangent(fillet.n1, point);
                let arc = SegmentGeom::arc(
                    fillet.center(point),
                    radius,
                    fillet.axis,
                    fillet.n1,
                    fillet.delta,
                    0.0,
                )?;
                (tangent_in, tangent_out, arc)
            } else {
                return Err(AdvError::new(
                    "fillet.corner",
                    "端面进入段的相邻面既不是 F1 也不是 F2，角部拓扑超出变半径圆角",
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

    let mut builder = CurvedSolidBuilder::new(tolerance.max(PLANAR_TOLERANCE));
    for (face_index, face) in input.faces.iter().enumerate() {
        let segments = edits[face_index].build()?;
        if edits[face_index].modified() {
            validate_planar_loop(&face.plane, &segments, tolerance)?;
        }
        builder.add_face(Surface::Plane(face.plane.clone()), &segments)?;
    }
    for fillet in &fillets {
        let nurbs = fillet.nurbs()?;
        let pcurves = vec![
            uv_line(0.0, 0.0, 1.0, 0.0),
            uv_line(1.0, 0.0, 1.0, 1.0),
            uv_line(1.0, 1.0, 0.0, 1.0),
            uv_line(0.0, 1.0, 0.0, 0.0),
        ];
        let segments = fillet.segments()?;
        builder.add_face_with(
            Surface::Nurbs(nurbs),
            &segments,
            Some(&pcurves),
            false,
            Some(NaturalDomain::new([0.0, 1.0], [0.0, 1.0])),
        )?;
    }
    let brep = builder.finish(true)?;
    if crate::naked_edge_count(&brep) != 0 {
        return Err(AdvError::new(
            "fillet.not-watertight",
            format!(
                "变半径圆角结果存在 {} 条裸边；拒绝输出非水密实体",
                crate::naked_edge_count(&brep)
            ),
        ));
    }
    Ok(brep)
}

struct VariableFilletEdge {
    edge: usize,
    f1: usize,
    f2: usize,
    n1: Vec3,
    n2: Vec3,
    cosine: f64,
    delta: f64,
    axis: Vec3,
    r_start: f64,
    r_end: f64,
    start: Point3,
    end: Point3,
    length: f64,
    end_vertices: [usize; 2],
}

impl VariableFilletEdge {
    fn parameter(&self, point: Point3) -> f64 {
        if self.end.distance_to(self.start) <= 1e-15 {
            return 0.0;
        }
        let direction = (self.end - self.start) / self.length;
        ((point - self.start).dot(direction) / self.length).clamp(0.0, 1.0)
    }

    fn radius_at(&self, point: Point3) -> f64 {
        let fraction = self.parameter(point);
        self.r_start + (self.r_end - self.r_start) * fraction
    }

    fn center(&self, point: Point3) -> Point3 {
        let radius = self.radius_at(point);
        point - (self.n1 + self.n2) * (radius / (1.0 + self.cosine))
    }

    fn tangent(&self, normal: Vec3, point: Point3) -> Point3 {
        self.center(point) + normal * self.radius_at(point)
    }

    /// 3×2 有理 NURBS 控制网/权重：`u` 沿圆弧、`v` 沿边。
    fn nurbs(&self) -> AdvResult<NurbsSurface> {
        if self.r_start <= 0.0 || self.r_end <= 0.0 {
            return Err(AdvError::new(
                codes::FILLET_RADIUS,
                "变半径圆角的端半径必须为正",
            ));
        }
        let half_cosine = ((1.0 + self.cosine) * 0.5).max(0.0).sqrt();
        let q = [self.n1, (self.n1 + self.n2) / (1.0 + self.cosine), self.n2];
        let center_start = self.center(self.start);
        let center_end = self.center(self.end);
        let mut control_points = Vec::with_capacity(3);
        let mut weights = Vec::with_capacity(3);
        for (index, direction) in q.iter().enumerate() {
            let weight = if index == 1 { half_cosine } else { 1.0 };
            control_points.push(vec![
                center_start + *direction * self.r_start,
                center_end + *direction * self.r_end,
            ]);
            weights.push(vec![weight, weight]);
        }
        let nurbs = NurbsSurface {
            degree_u: 2,
            degree_v: 1,
            knots_u: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            knots_v: vec![0.0, 0.0, 1.0, 1.0],
            control_points,
            weights,
            rational: true,
            periodic_u: false,
            periodic_v: false,
        };
        Ok(nurbs)
    }

    /// 圆角面边界：端弧（v=0）→ 母线（u=1）→ 端弧（v=1）→ 母线（u=0）。
    fn segments(&self) -> AdvResult<[SegmentGeom; 4]> {
        let center_start = self.center(self.start);
        let center_end = self.center(self.end);
        let t1_start = self.tangent(self.n1, self.start);
        let t2_start = self.tangent(self.n2, self.start);
        let t1_end = self.tangent(self.n1, self.end);
        let t2_end = self.tangent(self.n2, self.end);
        Ok([
            SegmentGeom::arc(
                center_start,
                self.r_start,
                self.axis,
                self.n1,
                0.0,
                self.delta,
            )?,
            SegmentGeom::line(t2_start, t2_end),
            SegmentGeom::arc(center_end, self.r_end, self.axis, self.n1, self.delta, 0.0)?,
            SegmentGeom::line(t1_end, t1_start),
        ])
    }
}

fn uv_line(u0: f64, v0: f64, u1: f64, v1: f64) -> geom_core::curve::Curve {
    geom_core::curve::Curve::Line(geom_core::curve::LineCurve {
        reversed: false,
        start: Point3::new(u0, v0, 0.0),
        end: Point3::new(u1, v1, 0.0),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{
        assert_close, assert_euler_solid, error_code, find_edge, point, unit_box_brep,
    };

    #[test]
    fn variable_fillet_rejects_bad_arguments() {
        let brep = unit_box_brep();
        let edge = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        for (start, end) in [
            (0.0, 0.1),
            (-0.1, 0.1),
            (f64::NAN, 0.1),
            (0.1, f64::INFINITY),
        ] {
            assert_eq!(
                error_code(fillet_edges_variable(
                    &brep,
                    &[edge],
                    start,
                    end,
                    &VariableFilletOptions::default()
                )),
                codes::FILLET_RADIUS
            );
        }
        assert_eq!(
            error_code(fillet_edges_variable(
                &brep,
                &[],
                0.1,
                0.2,
                &VariableFilletOptions::default()
            )),
            "fillet.empty-edges"
        );
    }

    #[test]
    fn variable_fillet_detects_shared_vertices_and_bad_end_faces() {
        let brep = unit_box_brep();
        let vertical = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        let top = find_edge(&brep, point(1.0, 1.0, 1.0), point(1.0, 0.0, 1.0));
        assert_eq!(
            error_code(fillet_edges_variable(
                &brep,
                &[vertical, top],
                0.1,
                0.2,
                &VariableFilletOptions::default()
            )),
            "fillet.corner"
        );
        let sheared = crate::test_support::sheared_box_brep();
        let edge = find_edge(&sheared, point(1.0, 0.0, 0.0), point(1.3, 0.2, 1.0));
        assert_eq!(
            error_code(fillet_edges_variable(
                &sheared,
                &[edge],
                0.02,
                0.04,
                &VariableFilletOptions::default()
            )),
            "fillet.end-face"
        );
    }

    #[test]
    fn variable_fillet_radius_at_fraction_is_linear_and_radius_at_end_is_distinct() {
        let brep = unit_box_brep();
        let edge = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        let input = PlanarInput::extract(&brep).expect("盒子拓扑");
        let extracted = &input.edges[edge];
        let fillet = VariableFilletEdge {
            edge,
            f1: extracted.faces[0],
            f2: extracted.faces[1],
            n1: input.faces[extracted.faces[0]].plane.normal,
            n2: input.faces[extracted.faces[1]].plane.normal,
            cosine: 0.0,
            delta: std::f64::consts::FRAC_PI_2,
            axis: Vec3::Z,
            r_start: 0.1,
            r_end: 0.3,
            start: extracted.start,
            end: extracted.end,
            length: extracted.length(),
            end_vertices: [extracted.start_vertex, extracted.end_vertex],
        };
        let midpoint = fillet.start.lerp(fillet.end, 0.5);
        assert_close(fillet.radius_at(fillet.start), 0.1, 1e-12, "起点半径");
        assert_close(fillet.radius_at(fillet.end), 0.3, 1e-12, "终点半径");
        assert_close(fillet.radius_at(midpoint), 0.2, 1e-12, "中点半径");
        let nurbs = fillet.nurbs().expect("NURBS");
        assert_eq!(nurbs.control_points.len(), 3);
        assert_eq!(nurbs.control_points[0].len(), 2);
        assert!(nurbs.rational);
        // 母线长度 = 棱长；两端圆弧半径分别等于 r_start / r_end。
        let segments = fillet.segments().expect("边界段");
        assert_close(
            segments[1].start().distance_to(segments[1].end()),
            (fillet.length * fillet.length + (0.3 - 0.1f64).powi(2)).sqrt(),
            1e-12,
            "母线长度",
        );
        assert_close(
            segments[0]
                .midpoint()
                .distance_to(fillet.center(fillet.start)),
            0.1,
            1e-12,
            "起点圆弧半径",
        );
        assert_close(
            segments[2]
                .midpoint()
                .distance_to(fillet.center(fillet.end)),
            0.3,
            1e-12,
            "终点圆弧半径",
        );
    }

    #[test]
    fn variable_fillet_single_edge_matches_analytic() {
        use std::f64::consts::PI;
        let brep = unit_box_brep();
        let edge = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        let (r0, r1) = (0.1f64, 0.3f64);
        let result =
            fillet_edges_variable(&brep, &[edge], r0, r1, &VariableFilletOptions::default())
                .expect("单边变半径圆角");
        assert_euler_solid(&result, 0);
        assert_eq!(
            result
                .surfaces
                .iter()
                .filter(|surface| surface.kind() == "nurbs")
                .count(),
            1
        );
        // 体积：1 − (1−π/4)·∫r² dt。
        let integral_r2 = (r0 * r0 + r0 * r1 + r1 * r1) / 3.0;
        let expected_volume = 1.0 - (1.0 - PI / 4.0) * integral_r2;
        let volume = geom_ops::solid_volume(&result, 1e-10).expect("体积");
        assert_close(volume, expected_volume, 1e-9, "变半径圆角体积");
        // 面积：平面面片损失解析，过渡面用高密参数积分参考
        //   A_fillet = ∫ r(v)·√(|S_v|²−(S_v·Âu)²) dθ dv
        // （斜圆锥的母线不垂直于圆弧切向，不能简化成 r√(1+r'²)）。
        let slope = r1 - r0;
        let samples = 400;
        let delta = PI / 2.0;
        let mut fillet_area = 0.0;
        for i in 0..samples {
            let theta = (i as f64 + 0.5) / samples as f64 * delta;
            let sv2 = 1.0 + slope * slope * (3.0 - 2.0 * 2.0_f64.sqrt() * (theta - PI / 4.0).cos());
            let component = slope * (theta.sin() - theta.cos());
            let density = (sv2 - component * component).max(0.0).sqrt();
            for j in 0..samples {
                let v = (j as f64 + 0.5) / samples as f64;
                let radius = r0 + slope * v;
                fillet_area += radius * density * (delta / samples as f64) / samples as f64;
            }
        }
        let expected_area = 6.0 - (r0 + r1) - (r0 * r0 + r1 * r1) * (1.0 - PI / 4.0) + fillet_area;
        let area = geom_ops::solid_area(&result, 1e-9).expect("面积");
        assert_close(area, expected_area, 1e-6, "变半径圆角面积");
    }

    #[test]
    fn variable_fillet_end_radii_follow_input_oriented_endpoints() {
        let brep = unit_box_brep();
        let edge = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        let result =
            fillet_edges_variable(&brep, &[edge], 0.1, 0.3, &VariableFilletOptions::default())
                .expect("变半径圆角");
        assert_euler_solid(&result, 0);
        let input_start = brep.vertices[brep.edges[edge].vertex_start.expect("起点")].point;
        let input_end = brep.vertices[brep.edges[edge].vertex_end.expect("终点")].point;
        // 输入边方向可能相反：radius_at_start 作用在 vertex_start 的几何端。
        let (radius_at_z0, radius_at_z1) = if input_start.z < 0.5 {
            (0.1, 0.3)
        } else {
            (0.3, 0.1)
        };
        let mut found_start = false;
        let mut found_end = false;
        for edge in &result.edges {
            let Some(curve) = result.curves.get(edge.curve) else {
                continue;
            };
            if let geom_core::curve::Curve::Arc(arc) = curve {
                if arc.center.z.abs() <= 1e-9 {
                    assert_close(arc.radius, radius_at_z0, 1e-12, "z=0 端半径");
                    found_start = true;
                }
                if (arc.center.z - 1.0).abs() <= 1e-9 {
                    assert_close(arc.radius, radius_at_z1, 1e-12, "z=1 端半径");
                    found_end = true;
                }
            }
        }
        assert!(found_start && found_end, "两端圆角弧都应存在");
        let _ = (input_start, input_end);
    }

    #[test]
    fn variable_fillet_constant_radii_match_fixed_fillet() {
        use std::f64::consts::PI;
        let brep = unit_box_brep();
        let edge = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        let radius = 0.2;
        let variable = fillet_edges_variable(
            &brep,
            &[edge],
            radius,
            radius,
            &VariableFilletOptions::default(),
        )
        .expect("定半径走变半径入口");
        let fixed = crate::fillet::fillet_edges(&brep, &[edge], radius).expect("定半径");
        assert_euler_solid(&variable, 0);
        assert_euler_solid(&fixed, 0);
        let variable_volume = geom_ops::solid_volume(&variable, 1e-10).expect("体积");
        let fixed_volume = geom_ops::solid_volume(&fixed, 1e-10).expect("体积");
        assert_close(variable_volume, fixed_volume, 1e-9, "定半径等价体积");
        let expected = 1.0 - (radius * radius - PI * radius * radius / 4.0);
        assert_close(variable_volume, expected, 1e-9, "解析体积");
        let variable_area = geom_ops::solid_area(&variable, 1e-10).expect("面积");
        let fixed_area = geom_ops::solid_area(&fixed, 1e-10).expect("面积");
        assert_close(variable_area, fixed_area, 1e-9, "定半径等价面积");
    }

    #[test]
    fn variable_fillet_rejects_radius_too_large_and_reflex() {
        let brep = unit_box_brep();
        let edge = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        assert_eq!(
            error_code(fillet_edges_variable(
                &brep,
                &[edge],
                0.1,
                0.7,
                &VariableFilletOptions::default()
            )),
            codes::FILLET_RADIUS
        );
        let l_shape = crate::test_support::l_prism_brep();
        let concave = find_edge(&l_shape, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        assert_eq!(
            error_code(fillet_edges_variable(
                &l_shape,
                &[concave],
                0.1,
                0.2,
                &VariableFilletOptions::default()
            )),
            "fillet.concave-unsupported"
        );
    }

    #[test]
    fn variable_fillet_rejects_duplicate_oob_and_coplanar_edges() {
        use crate::planar::{PlanarFace, PlanarSolid};
        use geom_core::surface::PlaneSurface;

        let brep = unit_box_brep();
        let edge = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        assert_eq!(
            error_code(fillet_edges_variable(
                &brep,
                &[edge, edge],
                0.1,
                0.2,
                &VariableFilletOptions::default()
            )),
            "fillet.duplicate-edge"
        );
        assert_eq!(
            error_code(fillet_edges_variable(
                &brep,
                &[brep.edges.len()],
                0.1,
                0.2,
                &VariableFilletOptions::default()
            )),
            "fillet.edge-index"
        );

        // 构造一个把 x=1 侧面从 z=0.5 切成两张共面矩形的闭合盒子，测试 fillet.coplanar。
        let face = |normal: Vec3, points: Vec<Point3>| {
            PlanarFace::new(
                PlaneSurface {
                    origin: points[0],
                    normal,
                    x_axis: if normal.z.abs() < 0.9 {
                        Vec3::Z
                    } else {
                        Vec3::X
                    },
                },
                points,
            )
            .expect("共面盒面片")
        };
        let split_box = PlanarSolid::new(vec![
            face(
                -Vec3::Z,
                vec![
                    point(0.0, 0.0, 0.0),
                    point(0.0, 1.0, 0.0),
                    point(1.0, 1.0, 0.0),
                    point(1.0, 0.0, 0.0),
                ],
            ),
            face(
                Vec3::Z,
                vec![
                    point(0.0, 0.0, 1.0),
                    point(1.0, 0.0, 1.0),
                    point(1.0, 1.0, 1.0),
                    point(0.0, 1.0, 1.0),
                ],
            ),
            face(
                -Vec3::X,
                vec![
                    point(0.0, 0.0, 0.0),
                    point(0.0, 0.0, 1.0),
                    point(0.0, 1.0, 1.0),
                    point(0.0, 1.0, 0.0),
                ],
            ),
            face(
                -Vec3::Y,
                vec![
                    point(0.0, 0.0, 0.0),
                    point(1.0, 0.0, 0.0),
                    point(1.0, 0.0, 0.5),
                    point(1.0, 0.0, 1.0),
                    point(0.0, 0.0, 1.0),
                ],
            ),
            face(
                Vec3::Y,
                vec![
                    point(0.0, 1.0, 0.0),
                    point(0.0, 1.0, 1.0),
                    point(1.0, 1.0, 1.0),
                    point(1.0, 1.0, 0.5),
                    point(1.0, 1.0, 0.0),
                ],
            ),
            face(
                Vec3::X,
                vec![
                    point(1.0, 0.0, 0.0),
                    point(1.0, 1.0, 0.0),
                    point(1.0, 1.0, 0.5),
                    point(1.0, 0.0, 0.5),
                ],
            ),
            face(
                Vec3::X,
                vec![
                    point(1.0, 0.0, 0.5),
                    point(1.0, 1.0, 0.5),
                    point(1.0, 1.0, 1.0),
                    point(1.0, 0.0, 1.0),
                ],
            ),
        ])
        .expect("共面分段盒子")
        .to_brep()
        .expect("共面分段盒子 Brep");
        let coplanar_edge = find_edge(&split_box, point(1.0, 0.0, 0.5), point(1.0, 1.0, 0.5));
        assert_eq!(
            error_code(fillet_edges_variable(
                &split_box,
                &[coplanar_edge],
                0.05,
                0.15,
                &VariableFilletOptions::default()
            )),
            "fillet.coplanar"
        );
    }

    #[test]
    fn variable_fillet_multi_edge_matches_analytic() {
        use std::f64::consts::PI;
        let brep = unit_box_brep();
        let e0 = find_edge(&brep, point(0.0, 0.0, 0.0), point(0.0, 0.0, 1.0));
        let e1 = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        let (r0, r1) = (0.1_f64, 0.25_f64);
        let result =
            fillet_edges_variable(&brep, &[e0, e1], r0, r1, &VariableFilletOptions::default())
                .expect("两条对边变半径圆角");
        assert_euler_solid(&result, 0);
        assert_eq!(
            result
                .surfaces
                .iter()
                .filter(|surface| surface.kind() == "nurbs")
                .count(),
            2
        );
        let integral_r2 = (r0 * r0 + r0 * r1 + r1 * r1) / 3.0;
        let expected_volume = 1.0 - 2.0 * (1.0 - PI / 4.0) * integral_r2;
        let volume = geom_ops::solid_volume(&result, 1e-10).expect("体积");
        assert_close(volume, expected_volume, 1e-9, "多边变半径体积");
    }
}
