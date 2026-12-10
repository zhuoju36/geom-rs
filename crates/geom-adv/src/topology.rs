//! M4.4 圆角/倒角/抽壳的公共平面体拓扑提取。
//!
//! 圆角/倒角要求输入是**平面面片**的闭合水密实体（M4.3 `PlanarSolid` 口径）：
//! - 每个面恰好一个 outer 环、内环显式 `unsupported`；
//! - 每条边恰好被两个面使用且方向相反（水密 + 定向一致）；
//! - 边界边必须是直线（圆角/倒角的 MVP 只支持平面-平面直边）。
//!
//! 提取时焊接 `brep.vertices` 与 trim 端点，得到稳定的顶点/边/面索引，供
//! 圆角（[`crate::fillet`]）、倒角（[`crate::chamfer`]）和抽壳（[`crate::shell`]）
//! 共享；失败一律返回可读错误，不猜测拓扑。

use geom_core::codes;
use std::collections::BTreeSet;

use geom_core::brep::{Brep, LoopKind};
use geom_core::curve::Curve;
use geom_core::math::{Point3, Vec3};
use geom_core::surface::PlaneSurface;
use geom_core::Surface;

use crate::error::{AdvError, AdvResult};

/// 输入面。
#[derive(Clone, Debug)]
pub(crate) struct InputFace {
    /// 外法向平面（`face.reversed` 已并入 `normal`，`x_axis` 单位正交）。
    pub plane: PlaneSurface,
    /// 按环遍历方向的边界段。
    pub segments: Vec<LoopSegment>,
}

/// 一段边界（3D 直线）。
#[derive(Clone, Copy, Debug)]
pub(crate) struct LoopSegment {
    pub edge: usize,
    pub start_vertex: usize,
    pub end_vertex: usize,
    pub start: Point3,
    pub end: Point3,
}

impl LoopSegment {
    pub(crate) fn direction(&self) -> Option<Vec3> {
        (self.end - self.start).normalized()
    }
}

/// 输入边。
#[derive(Clone, Debug)]
pub(crate) struct InputEdge {
    pub start_vertex: usize,
    pub end_vertex: usize,
    pub start: Point3,
    pub end: Point3,
    /// 相邻面（水密实体应为 2 个）。
    pub faces: Vec<usize>,
}

impl InputEdge {
    pub(crate) fn length(&self) -> f64 {
        self.start.distance_to(self.end)
    }
}

/// 平面体拓扑。
#[derive(Clone, Debug)]
pub(crate) struct PlanarInput {
    pub tolerance: f64,
    pub scale: f64,
    pub vertices: Vec<Point3>,
    pub faces: Vec<InputFace>,
    pub edges: Vec<InputEdge>,
}

impl PlanarInput {
    /// 从 Brep 提取平面体拓扑。
    pub(crate) fn extract(brep: &Brep) -> AdvResult<Self> {
        if brep.faces.is_empty() {
            return Err(AdvError::new(
                "blend.empty-input",
                "输入 Brep 没有面，不能做圆角/倒角/抽壳",
            ));
        }
        let tolerance = brep.tolerance.max(1e-9);
        let mut vertices: Vec<Point3> = Vec::new();
        let weld = |point: Point3, vertices: &mut Vec<Point3>| -> AdvResult<usize> {
            if !point.is_finite() {
                return Err(AdvError::new("blend.non-finite", "输入拓扑存在非有限点"));
            }
            for (index, existing) in vertices.iter().enumerate() {
                if existing.distance_to(point) <= tolerance {
                    return Ok(index);
                }
            }
            vertices.push(point);
            Ok(vertices.len() - 1)
        };

        // 1) 面：只接受单 outer 环的平面面。
        let mut faces = Vec::with_capacity(brep.faces.len());
        let mut edge_uses: std::collections::HashMap<usize, Vec<(usize, usize, usize)>> =
            std::collections::HashMap::new();
        for (face_index, face) in brep.faces.iter().enumerate() {
            let surface = brep.surfaces.get(face.surface).ok_or_else(|| {
                AdvError::new(
                    "blend.surface-index",
                    format!("faces[{face_index}].surface={} 越界", face.surface),
                )
            })?;
            let Surface::Plane(plane) = surface else {
                return Err(AdvError::new(
                    codes::BLEND_UNSUPPORTED,
                    format!(
                        "faces[{face_index}] 是 {} 曲面；圆角/倒角/抽壳 MVP 只接受平面面片（一般曲面留 M5）",
                        surface.kind()
                    ),
                ));
            };
            if face.loops.len() != 1 {
                return Err(AdvError::new(
                    codes::BLEND_UNSUPPORTED,
                    format!(
                        "faces[{face_index}] 有 {} 个环；带内环的面（孔）留给 M5",
                        face.loops.len()
                    ),
                ));
            }
            let loop_index = face.loops[0];
            let loop_object = brep.loops.get(loop_index).ok_or_else(|| {
                AdvError::new(
                    "blend.loop-index",
                    format!("faces[{face_index}].loops[0]={loop_index} 越界"),
                )
            })?;
            if loop_object.kind != LoopKind::Outer {
                return Err(AdvError::new(
                    codes::BLEND_UNSUPPORTED,
                    format!("faces[{face_index}] 的第一个环不是 outer 环"),
                ));
            }
            let mut normal = plane.normal.normalized().ok_or_else(|| {
                AdvError::new(
                    "blend.plane-basis",
                    format!("faces[{face_index}] 的平面法向退化"),
                )
            })?;
            if face.reversed {
                normal = -normal;
            }
            let x_axis = plane.x_axis.normalized().ok_or_else(|| {
                AdvError::new(
                    "blend.plane-basis",
                    format!("faces[{face_index}] 的平面 x 轴退化"),
                )
            })?;
            let y_axis = normal.cross(x_axis);
            if (x_axis.length() - 1.0).abs() > 1e-9
                || (y_axis.length() - 1.0).abs() > 1e-9
                || x_axis.dot(normal).abs() > 1e-9
            {
                return Err(AdvError::new(
                    "blend.plane-basis",
                    format!("faces[{face_index}] 的平面基不是单位正交，无法做圆角/倒角"),
                ));
            }
            let mut segments = Vec::with_capacity(loop_object.trims.len());
            for trim_index in &loop_object.trims {
                let trim = brep.trims.get(*trim_index).ok_or_else(|| {
                    AdvError::new(
                        "blend.trim-index",
                        format!("faces[{face_index}] 引用的 trim {trim_index} 越界"),
                    )
                })?;
                let edge_index = trim.edge.ok_or_else(|| {
                    AdvError::new(
                        codes::BLEND_UNSUPPORTED,
                        format!(
                            "trims[{trim_index}] 没有 edge 引用；圆角/倒角要求完整拓扑（edges）"
                        ),
                    )
                })?;
                let edge = brep.edges.get(edge_index).ok_or_else(|| {
                    AdvError::new(
                        "blend.edge-index",
                        format!("trims[{trim_index}].edge={edge_index} 越界"),
                    )
                })?;
                let curve = brep.curves.get(edge.curve).ok_or_else(|| {
                    AdvError::new(
                        "blend.curve-index",
                        format!("edges[{edge_index}].curve={} 越界", edge.curve),
                    )
                })?;
                if !is_straight(curve) {
                    return Err(AdvError::new(
                        codes::BLEND_UNSUPPORTED,
                        format!(
                            "edges[{edge_index}] 不是直线（{}）；圆角/倒角 MVP 只支持平面-平面直边",
                            curve.kind()
                        ),
                    ));
                }
                let start = brep.trim_start_point(*trim_index).ok_or_else(|| {
                    AdvError::new(
                        "blend.trim-endpoint",
                        format!("trims[{trim_index}] 无法确定起点"),
                    )
                })?;
                let end = brep.trim_end_point(*trim_index).ok_or_else(|| {
                    AdvError::new(
                        "blend.trim-endpoint",
                        format!("trims[{trim_index}] 无法确定终点"),
                    )
                })?;
                let start_vertex = weld(start, &mut vertices)?;
                let end_vertex = weld(end, &mut vertices)?;
                if start_vertex == end_vertex {
                    return Err(AdvError::new(
                        "blend.degenerate-edge",
                        format!("trims[{trim_index}] 的起止点重合（退化边）"),
                    ));
                }
                segments.push(LoopSegment {
                    edge: edge_index,
                    start_vertex,
                    end_vertex,
                    start,
                    end,
                });
                edge_uses.entry(edge_index).or_default().push((
                    face_index,
                    start_vertex,
                    end_vertex,
                ));
            }
            if segments.len() < 3 {
                return Err(AdvError::new(
                    "blend.loop",
                    format!("faces[{face_index}] 的 outer 环少于 3 条边"),
                ));
            }
            // 环闭合检查。
            for index in 0..segments.len() {
                let current = segments[index];
                let next = segments[(index + 1) % segments.len()];
                if current.end_vertex != next.start_vertex {
                    return Err(AdvError::new(
                        "blend.loop-not-closed",
                        format!(
                            "faces[{face_index}] 的环不闭合：段 {index} 终点与下一段起点不是同一顶点"
                        ),
                    ));
                }
            }
            // 平面性检查（顶点都在面平面上）。
            for segment in &segments {
                for point in [segment.start, segment.end] {
                    let offset = (point - plane.origin).dot(normal);
                    if offset.abs() > tolerance.max(1e-9 * scale_hint(&vertices)) {
                        return Err(AdvError::new(
                            "blend.off-plane",
                            format!(
                                "faces[{face_index}] 的边界点离平面 {offset} 超过容差（面片不共面）"
                            ),
                        ));
                    }
                }
            }
            let plane = PlaneSurface {
                origin: plane.origin,
                normal,
                x_axis,
            };
            faces.push(InputFace { plane, segments });
        }

        // 2) 边：恰好两个面、方向相反。
        let mut edges = vec![
            InputEdge {
                start_vertex: 0,
                end_vertex: 0,
                start: Point3::ORIGIN,
                end: Point3::ORIGIN,
                faces: Vec::new(),
            };
            brep.edges.len()
        ];
        let mut seen = vec![false; brep.edges.len()];
        for (edge_index, uses) in &edge_uses {
            let mut face_ids: Vec<usize> = uses.iter().map(|(face, _, _)| *face).collect();
            face_ids.sort_unstable();
            if uses.len() != 2 || face_ids[0] == face_ids[1] {
                return Err(AdvError::new(
                    "blend.non-manifold",
                    format!(
                        "edges[{edge_index}] 被 {} 条 trim 使用（要求恰好 2 个不同面）",
                        uses.len()
                    ),
                ));
            }
            if uses[0].1 == uses[1].1 && uses[0].2 == uses[1].2 {
                return Err(AdvError::new(
                    "blend.orientation",
                    format!("edges[{edge_index}] 被两个面同向使用（定向冲突）"),
                ));
            }
            if uses[0].1 != uses[1].2 || uses[0].2 != uses[1].1 {
                return Err(AdvError::new(
                    "blend.orientation",
                    format!("edges[{edge_index}] 的两个面没有反向共同端点"),
                ));
            }
            if !seen[*edge_index] {
                seen[*edge_index] = true;
                edges[*edge_index] = InputEdge {
                    start_vertex: uses[0].1,
                    end_vertex: uses[0].2,
                    start: vertices[uses[0].1],
                    end: vertices[uses[0].2],
                    faces: face_ids,
                };
            }
        }
        for (edge_index, used) in seen.iter().enumerate() {
            if !used {
                return Err(AdvError::new(
                    "blend.unused-edge",
                    format!("edges[{edge_index}] 没有被任何面使用（拓扑不完整）"),
                ));
            }
        }

        let scale = bbox_diagonal(&vertices).max(1.0);
        Ok(Self {
            tolerance,
            scale,
            vertices,
            faces,
            edges,
        })
    }

    /// 某顶点关联的面（升序去重）。
    pub(crate) fn vertex_faces(&self, vertex: usize) -> Vec<usize> {
        let mut set = BTreeSet::new();
        for edge in &self.edges {
            if edge.start_vertex == vertex || edge.end_vertex == vertex {
                for face in &edge.faces {
                    set.insert(*face);
                }
            }
        }
        set.into_iter().collect()
    }

    /// 某面里引用 `edge` 的段索引。
    pub(crate) fn segment_index(&self, face: usize, edge: usize) -> Option<usize> {
        self.faces
            .get(face)?
            .segments
            .iter()
            .position(|segment| segment.edge == edge)
    }

    /// 检查是否为凸多面体（每个顶点都在每个面的内侧或面上）。
    pub(crate) fn require_convex(&self) -> AdvResult<()> {
        let tolerance = self.tolerance.max(1e-9 * self.scale);
        for (face_index, face) in self.faces.iter().enumerate() {
            for (vertex_index, point) in self.vertices.iter().enumerate() {
                let offset = (*point - face.plane.origin).dot(face.plane.normal);
                if offset > tolerance {
                    return Err(AdvError::new(
                        codes::BLEND_UNSUPPORTED,
                        format!(
                            "输入不是凸多面体：顶点 {vertex_index} 在 faces[{face_index}] 外侧 {offset}；圆角/倒角/抽壳 MVP 只支持凸平面体（M5）"
                        ),
                    ));
                }
            }
        }
        Ok(())
    }
}

/// 曲线是否可以当作一条 3D 直线（`Line` 或 2 点折线）。
pub(crate) fn is_straight(curve: &Curve) -> bool {
    match curve {
        Curve::Line(_) => true,
        Curve::Polyline(polyline) => polyline.points.len() == 2,
        _ => false,
    }
}

fn bbox_diagonal(points: &[Point3]) -> f64 {
    let mut minimum = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut maximum = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for point in points {
        minimum = Point3::new(
            minimum.x.min(point.x),
            minimum.y.min(point.y),
            minimum.z.min(point.z),
        );
        maximum = Point3::new(
            maximum.x.max(point.x),
            maximum.y.max(point.y),
            maximum.z.max(point.z),
        );
    }
    (maximum - minimum).length()
}

fn scale_hint(vertices: &[Point3]) -> f64 {
    bbox_diagonal(vertices).max(1.0)
}

/// 顶点在平面上的二维坐标。
pub(crate) fn plane_uv(plane: &PlaneSurface, point: Point3) -> [f64; 2] {
    let relative = point - plane.origin;
    [relative.dot(plane.x_axis), relative.dot(plane.y_axis())]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{
        assert_close, error_code, l_prism_brep, point, reverse_face_loop, unit_box_brep,
    };
    use geom_core::brep::{Edge, Face};
    use geom_core::curve::{ArcCurve, LineCurve, PolylineCurve};
    use geom_core::surface::CylinderSurface;

    fn face_loop(brep: &Brep, face: usize) -> usize {
        brep.faces[face].loops[0]
    }

    fn face_trim(brep: &Brep, face: usize, slot: usize) -> usize {
        brep.loops[face_loop(brep, face)].trims[slot]
    }

    fn face_plane(brep: &Brep, face: usize) -> PlaneSurface {
        let surface = brep.faces[face].surface;
        match &brep.surfaces[surface] {
            Surface::Plane(plane) => plane.clone(),
            other => panic!("测试输入面应为平面，实际 {}", other.kind()),
        }
    }

    fn set_surface_plane(brep: &mut Brep, face: usize, plane: PlaneSurface) {
        let surface = brep.faces[face].surface;
        brep.surfaces[surface] = Surface::Plane(plane);
    }

    #[test]
    fn straightness_check() {
        let line = Curve::Line(LineCurve {
            reversed: false,
            start: Point3::ORIGIN,
            end: point(1.0, 0.0, 0.0),
        });
        assert!(is_straight(&line));
        let arc = Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius: 1.0,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: 1.0,
        });
        assert!(!is_straight(&arc));
        // 两点折线等价于直线段；三点折线不是「直线边」。
        let two = Curve::Polyline(PolylineCurve {
            reversed: false,
            points: vec![Point3::ORIGIN, point(1.0, 0.0, 0.0)],
            closed: false,
        });
        assert!(is_straight(&two));
        let three = Curve::Polyline(PolylineCurve {
            reversed: false,
            points: vec![Point3::ORIGIN, point(1.0, 0.0, 0.0), point(1.0, 1.0, 0.0)],
            closed: false,
        });
        assert!(!is_straight(&three));
    }

    #[test]
    fn extract_unit_box_yields_stable_topology() {
        let brep = unit_box_brep();
        let input = PlanarInput::extract(&brep).expect("单位盒子拓扑应可提取");
        assert_eq!(input.faces.len(), 6);
        assert_eq!(input.edges.len(), 12);
        assert_eq!(input.vertices.len(), 8);
        assert_close(input.tolerance, brep.tolerance, 0.0, "提取容差");
        assert_close(input.scale, 3.0_f64.sqrt(), 1e-12, "包围盒对角线尺度");

        for (face_index, face) in input.faces.iter().enumerate() {
            assert_eq!(face.segments.len(), 4, "盒子每面子环应有 4 段");
            for segment in &face.segments {
                assert!(segment.direction().is_some(), "直边方向不应退化");
                let slot = input
                    .segment_index(face_index, segment.edge)
                    .expect("面里应能找到该边");
                assert_eq!(input.faces[face_index].segments[slot].edge, segment.edge);
            }
        }
        for (edge_index, edge) in input.edges.iter().enumerate() {
            assert!(edge.length() > 0.0);
            assert_eq!(edge.faces.len(), 2, "水密实体每条边恰好两个面");
            assert!(input.segment_index(edge.faces[0], edge_index).is_some());
            assert!(input.segment_index(edge.faces[1], edge_index).is_some());
        }
        // 每个盒子顶点关联 3 个面；越界顶点返回空集。
        assert_eq!(input.vertex_faces(0).len(), 3);
        assert!(input.vertex_faces(input.vertices.len()).is_empty());

        let plane = input.faces[0].plane.clone();
        let origin_uv = plane_uv(&plane, plane.origin);
        assert_close(origin_uv[0], 0.0, 1e-12, "平面原点 u");
        assert_close(origin_uv[1], 0.0, 1e-12, "平面原点 v");
        let x_uv = plane_uv(&plane, plane.origin + plane.x_axis);
        assert_close(x_uv[0], 1.0, 1e-12, "x 轴方向 u");
        assert_close(x_uv[1], 0.0, 1e-12, "x 轴方向 v");
        input.require_convex().expect("单位盒子是凸多面体");
    }

    #[test]
    fn empty_brep_is_rejected() {
        let brep = Brep::new(1e-7);
        assert_eq!(error_code(PlanarInput::extract(&brep)), "blend.empty-input");
    }

    #[test]
    fn non_finite_endpoint_is_rejected() {
        let mut brep = unit_box_brep();
        let trim = face_trim(&brep, 0, 0);
        brep.trims[trim].start = Some(Point3::new(f64::NAN, 0.0, 0.0));
        assert_eq!(error_code(PlanarInput::extract(&brep)), "blend.non-finite");
    }

    #[test]
    fn bad_surface_index_is_rejected() {
        let mut brep = unit_box_brep();
        brep.faces[0].surface = brep.surfaces.len();
        assert_eq!(
            error_code(PlanarInput::extract(&brep)),
            "blend.surface-index"
        );
    }

    #[test]
    fn curved_holey_and_inner_loop_faces_are_rejected() {
        let mut brep = unit_box_brep();
        let surface = brep.faces[0].surface;
        brep.surfaces[surface] = Surface::Cylinder(CylinderSurface {
            origin: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::X,
            radius: 1.0,
        });
        assert_eq!(
            error_code(PlanarInput::extract(&brep)),
            codes::BLEND_UNSUPPORTED
        );

        let mut brep = unit_box_brep();
        let loop_index = brep.faces[0].loops[0];
        brep.faces[0].loops.push(loop_index);
        assert_eq!(
            error_code(PlanarInput::extract(&brep)),
            codes::BLEND_UNSUPPORTED
        );

        let mut brep = unit_box_brep();
        let loop_index = face_loop(&brep, 0);
        brep.loops[loop_index].kind = LoopKind::Inner;
        assert_eq!(
            error_code(PlanarInput::extract(&brep)),
            codes::BLEND_UNSUPPORTED
        );
    }

    #[test]
    fn bad_loop_and_trim_indices_are_rejected() {
        let mut brep = unit_box_brep();
        brep.faces[0].loops[0] = brep.loops.len();
        assert_eq!(error_code(PlanarInput::extract(&brep)), "blend.loop-index");

        let mut brep = unit_box_brep();
        let loop_index = face_loop(&brep, 0);
        brep.loops[loop_index].trims[0] = brep.trims.len();
        assert_eq!(error_code(PlanarInput::extract(&brep)), "blend.trim-index");
    }

    #[test]
    fn degenerate_plane_bases_are_rejected() {
        let mut brep = unit_box_brep();
        let plane = face_plane(&brep, 0);
        set_surface_plane(
            &mut brep,
            0,
            PlaneSurface {
                origin: plane.origin,
                normal: Vec3::ZERO,
                x_axis: plane.x_axis,
            },
        );
        assert_eq!(error_code(PlanarInput::extract(&brep)), "blend.plane-basis");

        let mut brep = unit_box_brep();
        let plane = face_plane(&brep, 0);
        set_surface_plane(
            &mut brep,
            0,
            PlaneSurface {
                origin: plane.origin,
                normal: plane.normal,
                x_axis: Vec3::ZERO,
            },
        );
        assert_eq!(error_code(PlanarInput::extract(&brep)), "blend.plane-basis");

        let mut brep = unit_box_brep();
        let plane = face_plane(&brep, 0);
        set_surface_plane(
            &mut brep,
            0,
            PlaneSurface {
                origin: plane.origin,
                normal: plane.normal,
                // 与法向不垂直：单位化后点积仍非零。
                x_axis: Vec3::new(1.0, 1.0, 0.2).normalized().expect("非零"),
            },
        );
        assert_eq!(error_code(PlanarInput::extract(&brep)), "blend.plane-basis");
    }

    #[test]
    fn missing_or_dangling_references_are_rejected() {
        let mut brep = unit_box_brep();
        let trim = face_trim(&brep, 0, 0);
        brep.trims[trim].edge = None;
        assert_eq!(
            error_code(PlanarInput::extract(&brep)),
            codes::BLEND_UNSUPPORTED
        );

        let mut brep = unit_box_brep();
        let trim = face_trim(&brep, 0, 0);
        brep.trims[trim].edge = Some(brep.edges.len());
        assert_eq!(error_code(PlanarInput::extract(&brep)), "blend.edge-index");

        let mut brep = unit_box_brep();
        brep.edges[0].curve = brep.curves.len();
        assert_eq!(error_code(PlanarInput::extract(&brep)), "blend.curve-index");
    }

    #[test]
    fn non_straight_edges_are_rejected() {
        let mut brep = unit_box_brep();
        let arc_index = brep.curves.len();
        brep.curves.push(Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius: 1.0,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::FRAC_PI_2,
        }));
        brep.edges[0].curve = arc_index;
        assert_eq!(
            error_code(PlanarInput::extract(&brep)),
            codes::BLEND_UNSUPPORTED
        );
    }

    #[test]
    fn missing_trim_endpoints_are_rejected() {
        let mut brep = unit_box_brep();
        let trim = face_trim(&brep, 0, 0);
        let edge = brep.trims[trim].edge.expect("盒子 trim 有 edge");
        brep.edges[edge].vertex_start = None;
        brep.edges[edge].vertex_end = None;
        brep.trims[trim].curve_3d = None;
        brep.trims[trim].start = None;
        brep.trims[trim].end = None;
        assert_eq!(
            error_code(PlanarInput::extract(&brep)),
            "blend.trim-endpoint"
        );
    }

    #[test]
    fn missing_trim_end_endpoint_is_rejected() {
        let mut brep = unit_box_brep();
        let trim = face_trim(&brep, 0, 0);
        let edge = brep.trims[trim].edge.expect("盒子 trim 有 edge");
        // 起点仍可从 edge 起点顶点推导，终点既无顶点也无 3D 曲线。
        brep.edges[edge].vertex_end = None;
        brep.trims[trim].curve_3d = None;
        brep.trims[trim].start = None;
        brep.trims[trim].end = None;
        assert_eq!(
            error_code(PlanarInput::extract(&brep)),
            "blend.trim-endpoint"
        );
    }

    #[test]
    fn zero_length_edge_is_rejected() {
        let mut brep = unit_box_brep();
        let trim = face_trim(&brep, 0, 0);
        let endpoint = brep.trim_start_point(trim).expect("trim 有起点");
        brep.trims[trim].start = Some(endpoint);
        brep.trims[trim].end = Some(endpoint);
        assert_eq!(
            error_code(PlanarInput::extract(&brep)),
            "blend.degenerate-edge"
        );
    }

    #[test]
    fn too_few_segments_and_open_loops_are_rejected() {
        let mut brep = unit_box_brep();
        let loop_index = face_loop(&brep, 0);
        brep.loops[loop_index].trims.truncate(2);
        assert_eq!(error_code(PlanarInput::extract(&brep)), "blend.loop");

        let mut brep = unit_box_brep();
        let trim = face_trim(&brep, 0, 1);
        brep.trims[trim].start = Some(point(9.0, 9.0, 9.0));
        assert_eq!(
            error_code(PlanarInput::extract(&brep)),
            "blend.loop-not-closed"
        );
    }

    #[test]
    fn off_plane_boundary_is_rejected() {
        let mut brep = unit_box_brep();
        let plane = face_plane(&brep, 0);
        let normal = Vec3::new(0.0, 0.1, 1.0).normalized().expect("非零");
        let x_axis = (Vec3::X - normal * normal.dot(Vec3::X))
            .normalized()
            .expect("与非零法向正交的非零切向");
        set_surface_plane(
            &mut brep,
            0,
            PlaneSurface {
                origin: plane.origin,
                normal,
                x_axis,
            },
        );
        assert_eq!(error_code(PlanarInput::extract(&brep)), "blend.off-plane");
    }

    #[test]
    fn duplicate_face_is_non_manifold() {
        let mut brep = unit_box_brep();
        let duplicate = Face {
            surface: brep.faces[0].surface,
            loops: brep.faces[0].loops.clone(),
            reversed: false,
        };
        brep.faces.push(duplicate);
        assert_eq!(
            error_code(PlanarInput::extract(&brep)),
            "blend.non-manifold"
        );
    }

    #[test]
    fn same_direction_edge_use_is_orientation_conflict() {
        let mut brep = unit_box_brep();
        reverse_face_loop(&mut brep, 0);
        assert_eq!(error_code(PlanarInput::extract(&brep)), "blend.orientation");
    }

    #[test]
    fn mismatched_shared_endpoints_are_orientation_conflict() {
        let mut brep = unit_box_brep();
        let loop_index = face_loop(&brep, 0);
        let first = brep.loops[loop_index].trims[0];
        let second = brep.loops[loop_index].trims[1];
        let corner = brep.trim_end_point(first).expect("trim 有终点");
        let plane = face_plane(&brep, 0);
        // 沿面内切向移动共享角点：环仍闭合，但与邻面的共享边端点不再一致。
        let shifted = corner + plane.x_axis * 0.1;
        brep.trims[first].end = Some(shifted);
        brep.trims[second].start = Some(shifted);
        assert_eq!(error_code(PlanarInput::extract(&brep)), "blend.orientation");
    }

    #[test]
    fn unused_edge_is_rejected() {
        let mut brep = unit_box_brep();
        brep.edges.push(Edge {
            curve: 0,
            vertex_start: Some(0),
            vertex_end: Some(1),
            tolerance: brep.tolerance,
            domain: None,
        });
        assert_eq!(error_code(PlanarInput::extract(&brep)), "blend.unused-edge");
    }

    #[test]
    fn reversed_face_flag_flips_extracted_normal() {
        let mut brep = unit_box_brep();
        let original = face_plane(&brep, 0)
            .normal
            .normalized()
            .expect("原法向非零");
        brep.faces[0].reversed = true;
        let input = PlanarInput::extract(&brep).expect("翻面后拓扑仍可提取");
        let normal = input.faces[0].plane.normal;
        assert!(
            (normal + original).length() < 1e-12,
            "face.reversed 应把外法向取反：{normal} vs {original}"
        );
    }

    #[test]
    fn convexity_check_rejects_concave_prism() {
        let input = PlanarInput::extract(&l_prism_brep()).expect("L 形棱柱拓扑可提取");
        let error = input
            .require_convex()
            .expect_err("凹多面体必须被 convexity 检查拒绝");
        assert_eq!(error.code, codes::BLEND_UNSUPPORTED, "{error}");
        assert!(error.message.contains("凸多面体"), "{error}");
    }
}
