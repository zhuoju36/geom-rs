//! 弓形边界（直线 + 圆弧）与曲面壳装配。
//!
//! 圆角需要「平面面片 + 圆柱面片」混合的闭合实体：平面面片的环可能含圆弧
//! （端面被圆角切成圆角弧），圆柱面片的环由两条直母线和两段端部圆弧组成。
//! 这里提供最小但严格的装配器：
//!
//! - 每条边界段是 [`SegmentGeom`]（直线或圆弧），按面的环方向给出；
//! - 相邻面共享的边按「焊接后的起/止顶点 + 中点键」做几何键匹配（圆弧用中点
//!   区分优弧/劣弧）。中点只参与匹配、**不写进 `vertices` 表**；收尾时再压缩
//!   所有未被 edge 引用的顶点并重映射 `edge.vertex_start/end`，保证
//!   `counts().vertices` 等于被引用的顶点数（M4.5 的 F2：单边圆角曾有 15 个
//!   死顶点，25 vs 有效 10）；
//! - 2D pcurve 按曲面类型精确构造：平面上的直线/圆弧保持类型（Green 积分
//!   精确）；圆柱上的等 v 圆弧与母线投影成 UV 直线；
//! - 收尾时检查每条边恰好两条 trim、方向相反，并调用 `Brep::validate`。

use std::collections::HashMap;

use geom_core::brep::{
    Brep, BrepFlags, Edge, Face, FaceAttributes, Loop, LoopKind, NaturalDomain, Shell, Trim, Vertex,
};
use geom_core::curve::{ArcCurve, Curve, LineCurve};
use geom_core::math::{Point3, Vec3};
use geom_core::surface::{CylinderSurface, PlaneSurface};
use geom_core::Surface;

use crate::error::{AdvError, AdvResult};

/// 一段 3D 边界几何。
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum SegmentGeom {
    Line {
        start: Point3,
        end: Point3,
    },
    Arc {
        center: Point3,
        radius: f64,
        normal: Vec3,
        x_axis: Vec3,
        start_angle: f64,
        end_angle: f64,
    },
}

impl SegmentGeom {
    pub(crate) fn line(start: Point3, end: Point3) -> Self {
        Self::Line { start, end }
    }

    /// 圆弧：`normal`/`x_axis` 必须单位正交。
    pub(crate) fn arc(
        center: Point3,
        radius: f64,
        normal: Vec3,
        x_axis: Vec3,
        start_angle: f64,
        end_angle: f64,
    ) -> AdvResult<Self> {
        if !radius.is_finite() || radius <= 0.0 {
            return Err(AdvError::new(
                "blend.arc",
                format!("圆弧半径必须是有限正数，实际 {radius}"),
            ));
        }
        let normal = normal
            .normalized()
            .ok_or_else(|| AdvError::new("blend.arc", "圆弧平面法向退化（零向量）"))?;
        let x_axis = x_axis
            .normalized()
            .ok_or_else(|| AdvError::new("blend.arc", "圆弧 x 轴退化（零向量）"))?;
        if x_axis.dot(normal).abs() > 1e-9 {
            return Err(AdvError::new("blend.arc", "圆弧 x 轴与法向不垂直"));
        }
        if (end_angle - start_angle).abs() <= 1e-12 {
            return Err(AdvError::new("blend.arc", "圆弧扫掠角为零（退化）"));
        }
        Ok(Self::Arc {
            center,
            radius,
            normal,
            x_axis,
            start_angle,
            end_angle,
        })
    }

    pub(crate) fn start(&self) -> Point3 {
        match self {
            Self::Line { start, .. } => *start,
            Self::Arc {
                center,
                radius,
                normal,
                x_axis,
                start_angle,
                ..
            } => arc_point(*center, *radius, *normal, *x_axis, *start_angle),
        }
    }

    pub(crate) fn end(&self) -> Point3 {
        match self {
            Self::Line { end, .. } => *end,
            Self::Arc {
                center,
                radius,
                normal,
                x_axis,
                end_angle,
                ..
            } => arc_point(*center, *radius, *normal, *x_axis, *end_angle),
        }
    }

    pub(crate) fn point_at(&self, fraction: f64) -> Point3 {
        match self {
            Self::Line { start, end } => start.lerp(*end, fraction.clamp(0.0, 1.0)),
            Self::Arc {
                center,
                radius,
                normal,
                x_axis,
                start_angle,
                end_angle,
            } => {
                let angle = start_angle + (end_angle - start_angle) * fraction;
                arc_point(*center, *radius, *normal, *x_axis, angle)
            }
        }
    }

    pub(crate) fn midpoint(&self) -> Point3 {
        self.point_at(0.5)
    }

    pub(crate) fn with_start(&self, point: Point3) -> AdvResult<Self> {
        match self {
            Self::Line { end, .. } => Ok(Self::Line {
                start: point,
                end: *end,
            }),
            Self::Arc { .. } => Err(AdvError::new(
                "blend.unsupported",
                "输入边不是直线，无法按端点缩短（圆角/倒角只支持直边）",
            )),
        }
    }

    pub(crate) fn with_end(&self, point: Point3) -> AdvResult<Self> {
        match self {
            Self::Line { start, .. } => Ok(Self::Line {
                start: *start,
                end: point,
            }),
            Self::Arc { .. } => Err(AdvError::new(
                "blend.unsupported",
                "输入边不是直线，无法按端点缩短（圆角/倒角只支持直边）",
            )),
        }
    }

    #[allow(clippy::wrong_self_convention)]
    pub(crate) fn to_curve(&self) -> Curve {
        match self {
            Self::Line { start, end } => Curve::Line(LineCurve {
                reversed: false,
                start: *start,
                end: *end,
            }),
            Self::Arc {
                center,
                radius,
                normal,
                x_axis,
                start_angle,
                end_angle,
            } => Curve::Arc(ArcCurve {
                reversed: false,
                center: *center,
                radius: *radius,
                normal: *normal,
                x_axis: *x_axis,
                start_angle: *start_angle,
                end_angle: *end_angle,
            }),
        }
    }
}

fn arc_point(center: Point3, radius: f64, normal: Vec3, x_axis: Vec3, angle: f64) -> Point3 {
    let y_axis = normal.cross(x_axis);
    center + x_axis * (radius * angle.cos()) + y_axis * (radius * angle.sin())
}

/* ───────────────────────── 装配器 ───────────────────────── */

struct EdgeTemplate {
    curve: usize,
    start: usize,
    end: usize,
}

/// 由「曲面 + 弓形环」装配 Brep。
pub(crate) struct CurvedSolidBuilder {
    tolerance: f64,
    vertices: Vec<Point3>,
    /// 只用于边匹配的中点键（不进入 `vertices` 表）。
    key_points: Vec<Point3>,
    curves: Vec<Curve>,
    surfaces: Vec<Surface>,
    edges: Vec<EdgeTemplate>,
    edge_map: HashMap<(usize, usize, usize), usize>,
    trims: Vec<Trim>,
    loops: Vec<Loop>,
    faces: Vec<Face>,
    attributes: Vec<FaceAttributes>,
    uses: Vec<Vec<(usize, usize)>>,
}

impl CurvedSolidBuilder {
    pub(crate) fn new(tolerance: f64) -> Self {
        Self {
            tolerance,
            vertices: Vec::new(),
            key_points: Vec::new(),
            curves: Vec::new(),
            surfaces: Vec::new(),
            edges: Vec::new(),
            edge_map: HashMap::new(),
            trims: Vec::new(),
            loops: Vec::new(),
            faces: Vec::new(),
            attributes: Vec::new(),
            uses: Vec::new(),
        }
    }

    fn weld(&mut self, point: Point3) -> AdvResult<usize> {
        if !point.is_finite() {
            return Err(AdvError::new("blend.non-finite", "装配中出现非有限点"));
        }
        for (index, existing) in self.vertices.iter().enumerate() {
            if existing.distance_to(point) <= self.tolerance {
                return Ok(index);
            }
        }
        self.vertices.push(point);
        Ok(self.vertices.len() - 1)
    }

    /// 边匹配用的中点键：只做几何去重，不写入 `vertices` 表。
    fn weld_key_point(&mut self, point: Point3) -> AdvResult<usize> {
        if !point.is_finite() {
            return Err(AdvError::new("blend.non-finite", "装配中出现非有限点"));
        }
        for (index, existing) in self.key_points.iter().enumerate() {
            if existing.distance_to(point) <= self.tolerance {
                return Ok(index);
            }
        }
        self.key_points.push(point);
        Ok(self.key_points.len() - 1)
    }

    /// 加入一张面；`segments` 按环方向，必须闭合。
    pub(crate) fn add_face(
        &mut self,
        surface: Surface,
        segments: &[SegmentGeom],
    ) -> AdvResult<usize> {
        if segments.len() < 3 {
            return Err(AdvError::new(
                "blend.loop",
                format!("面至少需要 3 段边界，实际 {}", segments.len()),
            ));
        }
        for index in 0..segments.len() {
            let current = segments[index];
            let next = segments[(index + 1) % segments.len()];
            let gap = current.end().distance_to(next.start());
            if gap > self.tolerance.max(1e-9) {
                return Err(AdvError::new(
                    "blend.loop-not-closed",
                    format!("环在段 {index} 处不闭合（间隙 {gap}）"),
                ));
            }
        }
        let surface_index = self.surfaces.len();
        self.surfaces.push(surface.clone());
        let mut trim_indices = Vec::with_capacity(segments.len());
        for segment in segments {
            let start_vertex = self.weld(segment.start())?;
            let end_vertex = self.weld(segment.end())?;
            // 中点键只用于区分优弧/劣弧，不进入 vertices 表（否则会留下死顶点）。
            let mid_key = self.weld_key_point(segment.midpoint())?;
            if start_vertex == end_vertex {
                return Err(AdvError::new(
                    "blend.degenerate-edge",
                    "边界段起止点重合（退化段）",
                ));
            }
            let key = (
                start_vertex.min(end_vertex),
                start_vertex.max(end_vertex),
                mid_key,
            );
            let edge_index = match self.edge_map.get(&key).copied() {
                Some(edge_index) => edge_index,
                None => {
                    let curve = self.curves.len();
                    self.curves.push(segment.to_curve());
                    let edge_index = self.edges.len();
                    self.edges.push(EdgeTemplate {
                        curve,
                        start: start_vertex,
                        end: end_vertex,
                    });
                    self.edge_map.insert(key, edge_index);
                    self.uses.push(Vec::new());
                    edge_index
                }
            };
            let reversed = self.edges[edge_index].start != start_vertex;
            let curve_3d = self.edges[edge_index].curve;
            let curve_2d = self.curve_to_uv(&surface, segment)?;
            let curve_2d_index = self.curves.len();
            self.curves.push(curve_2d);
            let trim = self.trims.len();
            self.trims.push(Trim {
                curve_2d: Some(curve_2d_index),
                curve_3d: Some(curve_3d),
                edge: Some(edge_index),
                reversed,
                tolerance: self.tolerance,
                start: None,
                end: None,
            });
            self.uses[edge_index].push((self.faces.len(), if reversed { 1 } else { 0 }));
            trim_indices.push(trim);
        }
        let loop_index = self.loops.len();
        self.loops.push(Loop {
            kind: LoopKind::Outer,
            trims: trim_indices,
        });
        let face_index = self.faces.len();
        self.faces.push(Face {
            surface: surface_index,
            loops: vec![loop_index],
            reversed: false,
        });
        self.attributes.push(FaceAttributes {
            natural_domain: self.natural_domain(&surface, segments),
            trim_history: None,
        });
        Ok(face_index)
    }

    /// 面的 2D pcurve：平面精确映射，圆柱上的等 v 弧/母线映射成 UV 直线。
    fn curve_to_uv(&self, surface: &Surface, segment: &SegmentGeom) -> AdvResult<Curve> {
        match surface {
            Surface::Plane(plane) => segment_to_plane_uv(plane, segment),
            Surface::Cylinder(cylinder) => segment_to_cylinder_uv(cylinder, segment),
            other => Err(AdvError::new(
                "blend.unsupported",
                format!(
                    "圆角/倒角 MVP 只支持平面/圆柱面片，实际 {} 曲面",
                    other.kind()
                ),
            )),
        }
    }

    fn natural_domain(&self, surface: &Surface, segments: &[SegmentGeom]) -> Option<NaturalDomain> {
        let mut minimum = [f64::INFINITY; 2];
        let mut maximum = [f64::NEG_INFINITY; 2];
        for segment in segments {
            for sample in 0..=8 {
                let point = segment.point_at(sample as f64 / 8.0);
                let uv = match surface {
                    Surface::Plane(plane) => crate::topology::plane_uv(plane, point),
                    Surface::Cylinder(cylinder) => cylinder_uv(cylinder, point).ok()?,
                    _ => return None,
                };
                minimum[0] = minimum[0].min(uv[0]);
                minimum[1] = minimum[1].min(uv[1]);
                maximum[0] = maximum[0].max(uv[0]);
                maximum[1] = maximum[1].max(uv[1]);
            }
        }
        let domain = NaturalDomain::new([minimum[0], maximum[0]], [minimum[1], maximum[1]]);
        domain.is_valid().then_some(domain)
    }

    /// 收尾：构造 Brep、shells/flags，并校验水密与 `Brep::validate`。
    pub(crate) fn finish(self, closed: bool) -> AdvResult<Brep> {
        if self.faces.is_empty() {
            return Err(AdvError::new("blend.empty-result", "装配结果没有面"));
        }
        let mut naked = 0usize;
        let mut orientation_conflicts = 0usize;
        for (edge_index, uses) in self.uses.iter().enumerate() {
            if uses.len() != 2 {
                naked += 1;
                continue;
            }
            if uses[0].1 == uses[1].1 {
                orientation_conflicts += 1;
                let _ = edge_index;
            }
        }
        if closed && (naked > 0 || orientation_conflicts > 0) {
            return Err(AdvError::new(
                "blend.not-watertight",
                format!(
                    "装配结果不水密：{naked} 条裸边、{orientation_conflicts} 条边方向冲突；拒绝伪造闭合实体"
                ),
            ));
        }
        let face_count = self.faces.len();
        // 压缩未被任何 edge 引用的顶点，并重映射 edge 的起止顶点：
        // `counts().vertices` 必须等于“被引用顶点数”（F2）。
        let mut remap = vec![None; self.vertices.len()];
        let mut used = Vec::with_capacity(self.vertices.len());
        for edge in &self.edges {
            for vertex in [edge.start, edge.end] {
                if remap[vertex].is_none() {
                    remap[vertex] = Some(used.len());
                    used.push(vertex);
                }
            }
        }
        let mut brep = Brep::new(self.tolerance);
        brep.surfaces = self.surfaces;
        brep.curves = self.curves;
        brep.trims = self.trims;
        brep.loops = self.loops;
        brep.faces = self.faces;
        brep.vertices = used
            .iter()
            .map(|index| Vertex {
                point: self.vertices[*index],
                tolerance: self.tolerance,
            })
            .collect();
        brep.edges = self
            .edges
            .iter()
            .map(|edge| Edge {
                curve: edge.curve,
                vertex_start: remap[edge.start],
                vertex_end: remap[edge.end],
                tolerance: self.tolerance,
                domain: None,
            })
            .collect();
        brep.face_attributes = self.attributes;
        brep.shells.push(Shell {
            faces: (0..face_count).collect(),
            closed,
        });
        brep.flags = BrepFlags {
            solid: closed,
            closed,
            topology_complete: true,
            periodic_u: None,
            periodic_v: None,
        };
        brep.validate().map_err(|errors| {
            AdvError::new(
                "blend.invalid-brep",
                format!("装配出的 Brep 未通过 geom-core 校验：\n{errors}"),
            )
        })?;
        Ok(brep)
    }
}

/* ───────────────────────── UV 映射 ───────────────────────── */

fn segment_to_plane_uv(plane: &PlaneSurface, segment: &SegmentGeom) -> AdvResult<Curve> {
    match segment {
        SegmentGeom::Line { start, end } => {
            let start = crate::topology::plane_uv(plane, *start);
            let end = crate::topology::plane_uv(plane, *end);
            Ok(Curve::Line(LineCurve {
                reversed: false,
                start: Point3::new(start[0], start[1], 0.0),
                end: Point3::new(end[0], end[1], 0.0),
            }))
        }
        SegmentGeom::Arc {
            center,
            radius,
            normal,
            x_axis,
            start_angle,
            end_angle,
        } => {
            let center_uv = crate::topology::plane_uv(plane, *center);
            let at = |angle: f64| {
                crate::topology::plane_uv(
                    plane,
                    arc_point(*center, *radius, *normal, *x_axis, angle),
                )
            };
            let start_uv = at(*start_angle);
            let middle_uv = at(0.5 * (start_angle + end_angle));
            let end_uv = at(*end_angle);
            let radial = |uv: [f64; 2]| [uv[0] - center_uv[0], uv[1] - center_uv[1]];
            let start_vec = radial(start_uv);
            let middle_vec = radial(middle_uv);
            let end_vec = radial(end_uv);
            let cross = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
            let dot = |a: [f64; 2], b: [f64; 2]| a[0] * b[0] + a[1] * b[1];
            let start_angle_uv = start_vec[1].atan2(start_vec[0]);
            let middle_delta = cross(start_vec, middle_vec).atan2(dot(start_vec, middle_vec));
            let mut end_delta = cross(start_vec, end_vec).atan2(dot(start_vec, end_vec));
            if middle_delta >= 0.0 && end_delta < 0.0 {
                end_delta += std::f64::consts::TAU;
            } else if middle_delta < 0.0 && end_delta > 0.0 {
                end_delta -= std::f64::consts::TAU;
            }
            Ok(Curve::Arc(ArcCurve {
                reversed: false,
                center: Point3::new(center_uv[0], center_uv[1], 0.0),
                radius: *radius,
                normal: Vec3::Z,
                x_axis: Vec3::X,
                start_angle: start_angle_uv,
                end_angle: start_angle_uv + end_delta,
            }))
        }
    }
}

/// 圆柱面的解析反解：`u` 为绕轴角（`[0, 2π)`），`v` 为轴向坐标。
fn cylinder_uv(cylinder: &CylinderSurface, point: Point3) -> AdvResult<[f64; 2]> {
    let axis = cylinder
        .axis
        .normalized()
        .ok_or_else(|| AdvError::new("blend.cylinder-axis", "圆柱轴退化（零向量）"))?;
    let x_axis = cylinder
        .x_axis
        .normalized()
        .ok_or_else(|| AdvError::new("blend.cylinder-axis", "圆柱 x 轴退化（零向量）"))?;
    let y_axis = axis.cross(x_axis);
    let relative = point - cylinder.origin;
    let v = relative.dot(axis);
    let radial = relative - axis * v;
    if radial.length() <= 1e-14 {
        return Err(AdvError::new(
            "blend.cylinder-uv",
            "点落在圆柱轴上，无法反解 u 参数",
        ));
    }
    let u = radial.dot(y_axis).atan2(radial.dot(x_axis));
    Ok([u.rem_euclid(std::f64::consts::TAU), v])
}

fn segment_to_cylinder_uv(cylinder: &CylinderSurface, segment: &SegmentGeom) -> AdvResult<Curve> {
    let start = cylinder_uv(cylinder, segment.start())?;
    let middle = cylinder_uv(cylinder, segment.midpoint())?;
    let end = cylinder_uv(cylinder, segment.end())?;
    match segment {
        SegmentGeom::Line { .. } => {
            // 母线：u 恒定、v 变化。
            if (start[0] - end[0]).abs() > 1e-6 || (start[0] - middle[0]).abs() > 1e-6 {
                return Err(AdvError::new(
                    "blend.pcurve",
                    "圆柱面片上的直线段不是母线（u 不恒定），无法构造 pcurve",
                ));
            }
            Ok(uv_line([start[0], start[1]], [end[0], end[1]]))
        }
        SegmentGeom::Arc { .. } => {
            // 端部圆弧：v 恒定、u 变化。
            if (start[1] - end[1]).abs() > 1e-6 || (start[1] - middle[1]).abs() > 1e-6 {
                return Err(AdvError::new(
                    "blend.pcurve",
                    "圆柱面片上的圆弧不是等 v 圆弧（端面不垂直于轴），无法构造 pcurve",
                ));
            }
            let end_u = unwrap_pair(middle[0], end[0], start[0])?;
            Ok(uv_line([start[0], start[1]], [end_u, end[1]]))
        }
    }
}

/// 把角度 `end`/`middle` 平移到与 `start` 相邻的分支（圆弧跨度 < π）。
fn unwrap_pair(middle: f64, end: f64, start: f64) -> AdvResult<f64> {
    let mut mid = middle;
    while mid - start > std::f64::consts::PI {
        mid -= std::f64::consts::TAU;
    }
    while mid - start < -std::f64::consts::PI {
        mid += std::f64::consts::TAU;
    }
    let mut value = end;
    while value - mid > std::f64::consts::PI {
        value -= std::f64::consts::TAU;
    }
    while value - mid < -std::f64::consts::PI {
        value += std::f64::consts::TAU;
    }
    Ok(value)
}

fn uv_line(from: [f64; 2], to: [f64; 2]) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start: Point3::new(from[0], from[1], 0.0),
        end: Point3::new(to[0], to[1], 0.0),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{assert_close, point};
    use geom_core::surface::ConeSurface;

    fn plane() -> PlaneSurface {
        PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        }
    }

    fn triangle() -> Vec<SegmentGeom> {
        vec![
            SegmentGeom::line(Point3::ORIGIN, point(1.0, 0.0, 0.0)),
            SegmentGeom::line(point(1.0, 0.0, 0.0), point(0.0, 1.0, 0.0)),
            SegmentGeom::line(point(0.0, 1.0, 0.0), Point3::ORIGIN),
        ]
    }

    #[test]
    fn segment_arc_rejects_invalid_radius_basis_and_sweep() {
        for radius in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert_eq!(
                SegmentGeom::arc(Point3::ORIGIN, radius, Vec3::Z, Vec3::X, 0.0, 1.0)
                    .unwrap_err()
                    .code,
                "blend.arc"
            );
        }
        assert_eq!(
            SegmentGeom::arc(Point3::ORIGIN, 1.0, Vec3::ZERO, Vec3::X, 0.0, 1.0)
                .unwrap_err()
                .code,
            "blend.arc"
        );
        assert_eq!(
            SegmentGeom::arc(Point3::ORIGIN, 1.0, Vec3::Z, Vec3::ZERO, 0.0, 1.0)
                .unwrap_err()
                .code,
            "blend.arc"
        );
        assert_eq!(
            SegmentGeom::arc(
                Point3::ORIGIN,
                1.0,
                Vec3::Z,
                Vec3::new(1.0, 0.0, 1.0),
                0.0,
                1.0
            )
            .unwrap_err()
            .code,
            "blend.arc"
        );
        assert_eq!(
            SegmentGeom::arc(Point3::ORIGIN, 1.0, Vec3::Z, Vec3::X, 0.0, 0.0)
                .unwrap_err()
                .code,
            "blend.arc"
        );
    }

    #[test]
    fn segment_geometry_samples_start_end_midpoint_and_clamped_fraction() {
        let line = SegmentGeom::line(Point3::ORIGIN, point(2.0, 0.0, 0.0));
        assert!(line.start().approx_eq(Point3::ORIGIN, 1e-12));
        assert!(line.end().approx_eq(point(2.0, 0.0, 0.0), 1e-12));
        assert!(line.midpoint().approx_eq(point(1.0, 0.0, 0.0), 1e-12));
        assert!(
            line.point_at(2.0).approx_eq(point(2.0, 0.0, 0.0), 1e-12),
            "分数应被 clamp"
        );
        assert!(matches!(line.to_curve(), Curve::Line(_)));

        let arc = SegmentGeom::arc(
            Point3::ORIGIN,
            1.0,
            Vec3::Z,
            Vec3::X,
            0.0,
            std::f64::consts::FRAC_PI_2,
        )
        .expect("合法圆弧");
        assert!(arc.start().approx_eq(point(1.0, 0.0, 0.0), 1e-12));
        assert!(arc.end().approx_eq(point(0.0, 1.0, 0.0), 1e-12));
        assert!(arc
            .midpoint()
            .approx_eq(point(0.5_f64.sqrt(), 0.5_f64.sqrt(), 0.0), 1e-12));
        assert!(matches!(arc.to_curve(), Curve::Arc(_)));
    }

    #[test]
    fn segment_with_start_end_rejects_arcs_and_updates_lines() {
        let line = SegmentGeom::line(Point3::ORIGIN, point(1.0, 0.0, 0.0));
        let moved = line.with_start(point(0.0, 0.5, 0.0)).expect("直线可缩短");
        assert!(moved.start().approx_eq(point(0.0, 0.5, 0.0), 1e-12));
        assert!(moved.end().approx_eq(point(1.0, 0.0, 0.0), 1e-12));
        let moved = line.with_end(point(1.0, 1.0, 0.0)).expect("直线可缩短");
        assert!(moved.end().approx_eq(point(1.0, 1.0, 0.0), 1e-12));

        let arc = SegmentGeom::arc(Point3::ORIGIN, 1.0, Vec3::Z, Vec3::X, 0.0, 1.0).expect("圆弧");
        assert_eq!(
            arc.with_start(Point3::ORIGIN).unwrap_err().code,
            "blend.unsupported"
        );
        assert_eq!(
            arc.with_end(Point3::ORIGIN).unwrap_err().code,
            "blend.unsupported"
        );
    }

    #[test]
    fn builder_rejects_short_open_and_degenerate_loops() {
        let mut builder = CurvedSolidBuilder::new(1e-7);
        assert_eq!(
            builder
                .add_face(Surface::Plane(plane()), &triangle()[..2])
                .unwrap_err()
                .code,
            "blend.loop"
        );

        let mut builder = CurvedSolidBuilder::new(1e-7);
        let open = vec![
            SegmentGeom::line(Point3::ORIGIN, point(1.0, 0.0, 0.0)),
            SegmentGeom::line(point(1.0, 0.0, 0.0), point(0.0, 1.0, 0.0)),
            SegmentGeom::line(point(0.0, 1.0, 0.0), point(0.0, 0.0, 0.5)),
        ];
        assert_eq!(
            builder
                .add_face(Surface::Plane(plane()), &open)
                .unwrap_err()
                .code,
            "blend.loop-not-closed"
        );

        let mut builder = CurvedSolidBuilder::new(1e-7);
        let degenerate = vec![
            SegmentGeom::line(Point3::ORIGIN, point(1.0, 0.0, 0.0)),
            SegmentGeom::line(point(1.0, 0.0, 0.0), Point3::ORIGIN),
            SegmentGeom::line(Point3::ORIGIN, Point3::ORIGIN),
        ];
        assert_eq!(
            builder
                .add_face(Surface::Plane(plane()), &degenerate)
                .unwrap_err()
                .code,
            "blend.degenerate-edge"
        );
    }

    #[test]
    fn builder_rejects_unsupported_surfaces_and_non_finite_points() {
        let mut builder = CurvedSolidBuilder::new(1e-7);
        let cone = Surface::Cone(ConeSurface {
            apex: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::X,
            half_angle: std::f64::consts::FRAC_PI_4,
        });
        assert_eq!(
            builder.add_face(cone, &triangle()).unwrap_err().code,
            "blend.unsupported"
        );

        // 非有限点：环闭合检查用 NaN 距离会失败，先看是否被 finish 前拒绝。
        let mut builder = CurvedSolidBuilder::new(1e-7);
        let non_finite = vec![
            SegmentGeom::line(Point3::ORIGIN, point(1.0, 0.0, 0.0)),
            SegmentGeom::line(point(1.0, 0.0, 0.0), Point3::new(f64::NAN, 0.0, 0.0)),
            SegmentGeom::line(Point3::new(f64::NAN, 0.0, 0.0), Point3::ORIGIN),
        ];
        let error = match builder.add_face(Surface::Plane(plane()), &non_finite) {
            Ok(_) => panic!("非有限点必须被拒绝"),
            Err(error) => error,
        };
        assert_eq!(error.code, "blend.non-finite", "{error}");
    }

    #[test]
    fn builder_finish_checks_empty_and_watertight() {
        let builder = CurvedSolidBuilder::new(1e-7);
        assert_eq!(
            match builder.finish(true) {
                Ok(_) => panic!("空装配器应报错"),
                Err(error) => error,
            }
            .code,
            "blend.empty-result"
        );

        let mut builder = CurvedSolidBuilder::new(1e-7);
        builder
            .add_face(Surface::Plane(plane()), &triangle())
            .expect("单面三角形");
        let error = match builder.finish(true) {
            Ok(_) => panic!("开放单面应报非水密"),
            Err(error) => error,
        };
        assert_eq!(error.code, "blend.not-watertight", "{error}");

        let mut builder = CurvedSolidBuilder::new(1e-7);
        builder
            .add_face(Surface::Plane(plane()), &triangle())
            .expect("单面三角形");
        let brep = builder.finish(false).expect("非闭合模式应返回结果");
        assert!(!brep.flags.closed);
        assert_eq!(brep.faces.len(), 1);
        assert_eq!(brep.edges.len(), 3);
        brep.validate().expect("非闭合结果仍应通过核心校验");
    }

    #[test]
    fn builder_detects_same_direction_edge_use() {
        let mut builder = CurvedSolidBuilder::new(1e-7);
        builder
            .add_face(Surface::Plane(plane()), &triangle())
            .expect("第一个面");
        builder
            .add_face(Surface::Plane(plane()), &triangle())
            .expect("第二个同向面");
        let error = match builder.finish(true) {
            Ok(_) => panic!("同向共享边应报错"),
            Err(error) => error,
        };
        assert_eq!(error.code, "blend.not-watertight", "{error}");
        assert!(error.message.contains("方向冲突"), "{error}");
    }

    #[test]
    fn cylinder_uv_handles_axes_axis_points_and_valid_surfaces() {
        let cylinder = CylinderSurface {
            origin: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::X,
            radius: 1.0,
        };
        let uv = cylinder_uv(&cylinder, point(1.0, 0.0, 2.0)).expect("圆柱反解");
        assert_close(uv[0], 0.0, 1e-12, "绕轴角");
        assert_close(uv[1], 2.0, 1e-12, "轴向坐标");

        let uv = cylinder_uv(&cylinder, point(0.0, 1.0, 3.0)).expect("圆柱反解");
        assert_close(uv[0], std::f64::consts::FRAC_PI_2, 1e-12, "绕轴角");
        assert_close(uv[1], 3.0, 1e-12, "轴向坐标");

        let bad_axis = CylinderSurface {
            axis: Vec3::ZERO,
            ..cylinder.clone()
        };
        assert_eq!(
            cylinder_uv(&bad_axis, point(1.0, 0.0, 0.0))
                .unwrap_err()
                .code,
            "blend.cylinder-axis"
        );
        let bad_x = CylinderSurface {
            x_axis: Vec3::ZERO,
            ..cylinder.clone()
        };
        assert_eq!(
            cylinder_uv(&bad_x, point(1.0, 0.0, 0.0)).unwrap_err().code,
            "blend.cylinder-axis"
        );
        assert_eq!(
            cylinder_uv(&cylinder, point(0.0, 0.0, 1.0))
                .unwrap_err()
                .code,
            "blend.cylinder-uv"
        );
    }

    #[test]
    fn cylinder_pcurves_accept_generators_and_equal_v_arcs() {
        let cylinder = CylinderSurface {
            origin: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::X,
            radius: 1.0,
        };
        let generator = SegmentGeom::line(point(1.0, 0.0, 0.0), point(1.0, 0.0, 1.0));
        assert!(matches!(
            segment_to_cylinder_uv(&cylinder, &generator).expect("母线 pcurve"),
            Curve::Line(_)
        ));
        let arc = SegmentGeom::arc(
            Point3::ORIGIN,
            1.0,
            Vec3::Z,
            Vec3::X,
            0.0,
            std::f64::consts::FRAC_PI_2,
        )
        .expect("等 v 圆弧");
        assert!(matches!(
            segment_to_cylinder_uv(&cylinder, &arc).expect("圆弧 pcurve"),
            Curve::Line(_)
        ));

        let not_generator = SegmentGeom::line(point(1.0, 0.0, 0.0), point(0.0, 1.0, 0.0));
        assert_eq!(
            segment_to_cylinder_uv(&cylinder, &not_generator)
                .unwrap_err()
                .code,
            "blend.pcurve"
        );
        let tilted_arc = SegmentGeom::arc(
            Point3::ORIGIN,
            1.0,
            Vec3::X,
            Vec3::Y,
            0.0,
            std::f64::consts::FRAC_PI_4,
        )
        .expect("倾斜圆弧");
        assert_eq!(
            segment_to_cylinder_uv(&cylinder, &tilted_arc)
                .unwrap_err()
                .code,
            "blend.pcurve"
        );
    }

    #[test]
    fn plane_pcurves_keep_line_and_arc_types() {
        let plane = plane();
        let line = SegmentGeom::line(Point3::ORIGIN, point(2.0, 3.0, 0.0));
        assert!(matches!(
            segment_to_plane_uv(&plane, &line).expect("平面直线 pcurve"),
            Curve::Line(_)
        ));

        // 跨 3π/2 的正向圆弧：在 UV 平面应收成等半径正向弧。
        let arc = SegmentGeom::arc(
            point(1.0, 1.0, 0.0),
            1.0,
            Vec3::Z,
            Vec3::X,
            0.0,
            3.0 * std::f64::consts::FRAC_PI_2,
        )
        .expect("大圆弧");
        let curve = segment_to_plane_uv(&plane, &arc).expect("平面圆弧 pcurve");
        let Curve::Arc(arc_curve) = curve else {
            panic!("应保持 Arc 类型");
        };
        assert_close(arc_curve.radius, 1.0, 1e-12, "pcurve 半径");
        assert_close(
            arc_curve.end_angle - arc_curve.start_angle,
            3.0 * std::f64::consts::FRAC_PI_2,
            1e-9,
            "pcurve 扫掠角",
        );

        // 负向大圆弧：中间角为负、终点角经 unwrap 后为正。
        let arc = SegmentGeom::arc(
            point(1.0, 1.0, 0.0),
            1.0,
            Vec3::Z,
            Vec3::X,
            0.0,
            -3.0 * std::f64::consts::FRAC_PI_2,
        )
        .expect("负向大圆弧");
        let curve = segment_to_plane_uv(&plane, &arc).expect("平面圆弧 pcurve");
        let Curve::Arc(arc_curve) = curve else {
            panic!("应保持 Arc 类型");
        };
        assert_close(
            arc_curve.end_angle - arc_curve.start_angle,
            -3.0 * std::f64::consts::FRAC_PI_2,
            1e-9,
            "负向 pcurve 扫掠角",
        );
    }

    #[test]
    fn unwrap_pair_removes_full_turn_discontinuities() {
        let two_pi = std::f64::consts::TAU;
        // middle 比 start 多一整圈：先减回相邻分支。
        let value = unwrap_pair(two_pi + 0.5, 1.0, 0.0).expect("unwrap");
        assert_close(value, 1.0, 1e-12, "跨整圈");

        // middle 比 start 少一整圈：加回相邻分支。
        let value = unwrap_pair(-two_pi + 0.5, 1.0, 0.0).expect("unwrap");
        assert_close(value, 1.0, 1e-12, "反向跨整圈");

        // end 比 middle 多/少整圈：分别平移。
        let value = unwrap_pair(0.0, two_pi + 0.5, 0.0).expect("unwrap");
        assert_close(value, 0.5, 1e-12, "终点超前整圈");
        let value = unwrap_pair(0.0, -two_pi + 0.5, 0.0).expect("unwrap");
        assert_close(value, 0.5, 1e-12, "终点落后整圈");
    }

    #[test]
    fn builder_records_natural_domain_for_plane_faces() {
        let mut builder = CurvedSolidBuilder::new(1e-7);
        builder
            .add_face(Surface::Plane(plane()), &triangle())
            .expect("三角形面");
        let brep = builder.finish(false).expect("非闭合结果");
        let domain = brep.face_natural_domain(0).expect("平面面应记录自然参数域");
        assert_close(domain.u[0], 0.0, 1e-12, "域下界 u");
        assert_close(domain.u[1], 1.0, 1e-12, "域上界 u");
        assert_close(domain.v[0], 0.0, 1e-12, "域下界 v");
        assert_close(domain.v[1], 1.0, 1e-12, "域上界 v");
    }
}
