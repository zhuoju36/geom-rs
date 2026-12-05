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
                    "blend.unsupported",
                    format!(
                        "faces[{face_index}] 是 {} 曲面；圆角/倒角/抽壳 MVP 只接受平面面片（一般曲面留 M5）",
                        surface.kind()
                    ),
                ));
            };
            if face.loops.len() != 1 {
                return Err(AdvError::new(
                    "blend.unsupported",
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
                    "blend.unsupported",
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
                        "blend.unsupported",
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
                        "blend.unsupported",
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
                        "blend.unsupported",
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

    #[test]
    fn straightness_check() {
        let line = Curve::Line(geom_core::LineCurve {
            reversed: false,
            start: Point3::ORIGIN,
            end: Point3::new(1.0, 0.0, 0.0),
        });
        assert!(is_straight(&line));
        let arc = Curve::Arc(geom_core::ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius: 1.0,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: 1.0,
        });
        assert!(!is_straight(&arc));
    }
}
