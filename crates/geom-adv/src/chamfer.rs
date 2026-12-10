//! M4.4 定距倒角（chamfer）：平面-平面直边的简单两面倒角。
//!
//! 支持边界：
//! - 输入是**凸平面多面体**（`PlanarInput::require_convex`），单 outer 环；
//! - 被倒角的边是直线、恰好两个平面面、二面角凸（凹边 `chamfer.reflex`，M5）；
//! - 多条被倒角的边不能共享顶点（角部 `chamfer.corner`，M5）；
//! - `distance` 是从边沿**两侧面内**的退让距离，必须能放进两侧邻边，且倒角
//!   平面不能切到其它顶点（过大时 `chamfer.distance`）。
//!
//! 算法（纯多边形裁剪，输出仍为平面体）：
//! 倒角平面 `normal = normalize(n1+n2)`、过两侧面上的退让点；用
//! `Sutherland–Hodgman` 把每个原面裁剪到该半空间，再补上四边形的倒角面，
//! 最后交给 `PlanarSolid::new` 校验水密/定向并装配成 Brep。因此每条边恰好
//! 被两个面反向使用，`naked_edges = 0`。

use std::collections::BTreeSet;

use geom_core::brep::Brep;
use geom_core::math::{Point3, Vec3};
use geom_core::surface::PlaneSurface;

use crate::error::{AdvError, AdvResult};
use crate::planar::{PlanarFace, PlanarSolid, PLANAR_TOLERANCE};
use crate::topology::PlanarInput;

/// 对 `brep` 的指定边做定距倒角。
pub fn chamfer_edges(brep: &Brep, edges: &[usize], distance: f64) -> AdvResult<Brep> {
    if !distance.is_finite() || distance <= 0.0 {
        return Err(AdvError::new(
            "chamfer.distance",
            format!("倒角距离必须是有限正数，实际 {distance}"),
        ));
    }
    if edges.is_empty() {
        return Err(AdvError::new("chamfer.empty-edges", "没有指定要倒角的边"));
    }
    let input = PlanarInput::extract(brep)?;
    input.require_convex()?;
    let tolerance = input
        .tolerance
        .max(input.scale * 1e-9)
        .max(PLANAR_TOLERANCE);

    struct ChamferEdge {
        edge: usize,
        f1: usize,
        f2: usize,
        n1: Vec3,
        n2: Vec3,
        plane_point: Point3,
        plane_normal: Vec3,
        tangents: [Point3; 2],
        second_tangents: [Point3; 2],
    }

    let mut chamfers = Vec::with_capacity(edges.len());
    let mut used_vertices: BTreeSet<usize> = BTreeSet::new();
    let mut used_edges: BTreeSet<usize> = BTreeSet::new();
    for edge_index in edges {
        if !used_edges.insert(*edge_index) {
            return Err(AdvError::new(
                "chamfer.duplicate-edge",
                format!("边 {edge_index} 被重复指定"),
            ));
        }
        if *edge_index >= input.edges.len() {
            return Err(AdvError::new(
                "chamfer.edge-index",
                format!(
                    "边索引 {edge_index} 越界（edges 长度 {}）",
                    input.edges.len()
                ),
            ));
        }
        let edge = &input.edges[*edge_index];
        if edge.length() <= tolerance {
            return Err(AdvError::new(
                "chamfer.degenerate-edge",
                format!("边 {edge_index} 长度退化"),
            ));
        }
        if edge.faces.len() != 2 {
            return Err(AdvError::new(
                "chamfer.non-manifold",
                format!("边 {edge_index} 相邻面数为 {}", edge.faces.len()),
            ));
        }
        let (f1, f2) = (edge.faces[0], edge.faces[1]);
        let n1 = input.faces[f1].plane.normal;
        let n2 = input.faces[f2].plane.normal;
        let cosine = n1.dot(n2).clamp(-1.0, 1.0);
        if 1.0 - cosine <= 1e-9 {
            return Err(AdvError::new(
                "chamfer.coplanar",
                format!("边 {edge_index} 的两个面共面，不能倒角"),
            ));
        }
        let segment_index = input
            .segment_index(f1, *edge_index)
            .ok_or_else(|| AdvError::new("chamfer.internal", "相邻面里找不到该边"))?;
        let segment = input.faces[f1].segments[segment_index];
        let face_direction = segment
            .direction()
            .ok_or_else(|| AdvError::new("chamfer.degenerate-edge", "边方向退化"))?;
        let interior = n1.cross(face_direction);
        if interior.dot(n2) > 1e-9 {
            return Err(AdvError::new(
                "chamfer.reflex",
                format!("边 {edge_index} 是凹边，M4.4 只支持凸边倒角（M5）"),
            ));
        }
        if interior.dot(n2).abs() <= 1e-9 {
            return Err(AdvError::new(
                "chamfer.coplanar",
                format!("边 {edge_index} 退化（无法确定倒角方向）"),
            ));
        }
        for vertex in [edge.start_vertex, edge.end_vertex] {
            if !used_vertices.insert(vertex) {
                return Err(AdvError::new(
                    "chamfer.corner",
                    format!("多条倒角边共享顶点 {vertex}；角部相交 M4.4 未支持（M5）"),
                ));
            }
        }
        // 两侧面内的退让方向与退让点。
        let sine = (1.0 - cosine * cosine).sqrt();
        if sine <= 1e-9 {
            return Err(AdvError::new(
                "chamfer.coplanar",
                "二面角正弦为 0，无法倒角",
            ));
        }
        let u1 = -((n2 - n1 * cosine) / sine);
        let u2 = -((n1 - n2 * cosine) / sine);
        let mut tangents = [Point3::ORIGIN; 2];
        let mut second_tangents = [Point3::ORIGIN; 2];
        for (slot, point) in [edge.start, edge.end].into_iter().enumerate() {
            tangents[slot] = point + u1 * distance;
            second_tangents[slot] = point + u2 * distance;
        }
        let plane_normal = (n1 + n2)
            .normalized()
            .ok_or_else(|| AdvError::new("chamfer.plane", "倒角平面法向退化"))?;
        let plane_point = tangents[0];
        // 两个退让点必须同在一个倒角平面上。
        let residual = (tangents[1] - second_tangents[1]).dot(plane_normal);
        if residual.abs() > tolerance.max(1e-9) {
            return Err(AdvError::new(
                "chamfer.distance",
                format!("倒角平面不一致（残差 {residual}）"),
            ));
        }
        // 倒角平面不能切到该边之外的任何顶点。
        for (vertex_index, point) in input.vertices.iter().enumerate() {
            if vertex_index == edge.start_vertex || vertex_index == edge.end_vertex {
                continue;
            }
            let offset = (*point - plane_point).dot(plane_normal);
            if offset > tolerance {
                return Err(AdvError::new(
                    "chamfer.distance",
                    format!(
                        "倒角距离 {distance} 过大：顶点 {vertex_index} 在倒角平面外侧 {offset}"
                    ),
                ));
            }
        }
        chamfers.push(ChamferEdge {
            edge: *edge_index,
            f1,
            f2,
            n1,
            n2,
            plane_point,
            plane_normal,
            tangents,
            second_tangents,
        });
    }

    // 退让点必须落在两侧面的邻边上（距离过大/邻边过短）。
    for chamfer in &chamfers {
        let edge_index = chamfer.edge;
        for face in [chamfer.f1, chamfer.f2] {
            let setback = if face == chamfer.f1 {
                -((chamfer.n2 - chamfer.n1 * chamfer.n1.dot(chamfer.n2))
                    / (1.0 - chamfer.n1.dot(chamfer.n2).powi(2)).sqrt())
            } else {
                -((chamfer.n1 - chamfer.n2 * chamfer.n1.dot(chamfer.n2))
                    / (1.0 - chamfer.n1.dot(chamfer.n2).powi(2)).sqrt())
            } * distance;
            let segment_index = input
                .segment_index(face, edge_index)
                .ok_or_else(|| AdvError::new("chamfer.internal", "相邻面里找不到该边"))?;
            let segment = input.faces[face].segments[segment_index];
            let count = input.faces[face].segments.len();
            let previous = (segment_index + count - 1) % count;
            let next = (segment_index + 1) % count;
            let previous_segment = input.faces[face].segments[previous];
            let next_segment = input.faces[face].segments[next];
            check_on_segment(
                previous_segment.start,
                previous_segment.end,
                segment.start + setback,
                tolerance,
            )?;
            check_on_segment(
                next_segment.start,
                next_segment.end,
                segment.end + setback,
                tolerance,
            )?;
        }
    }

    // 裁剪所有面 + 添加倒角面。
    let planes: Vec<(Point3, Vec3)> = chamfers
        .iter()
        .map(|chamfer| (chamfer.plane_point, chamfer.plane_normal))
        .collect();
    let mut faces = Vec::with_capacity(input.faces.len() + chamfers.len());
    for face in &input.faces {
        let mut polygon: Vec<Point3> = face.segments.iter().map(|segment| segment.start).collect();
        for (plane_point, plane_normal) in &planes {
            polygon = clip_polygon(&polygon, *plane_point, *plane_normal, tolerance);
            if polygon.len() < 3 {
                return Err(AdvError::new(
                    "chamfer.distance",
                    "倒角把某个面整体切掉（距离过大），拒绝输出",
                ));
            }
        }
        faces.push(PlanarFace::new(face.plane.clone(), polygon)?);
    }
    for chamfer in &chamfers {
        let [t1_start, t1_end] = chamfer.tangents;
        let [t2_start, t2_end] = chamfer.second_tangents;
        let polygon = vec![t1_start, t1_end, t2_end, t2_start];
        let plane = PlaneSurface {
            origin: chamfer.plane_point,
            normal: chamfer.plane_normal,
            x_axis: arbitrary_tangent(chamfer.plane_normal),
        };
        faces.push(PlanarFace::new(plane, polygon)?);
    }
    let solid = PlanarSolid::new_with_tolerance(faces, tolerance)?;
    let brep = solid.to_brep_with_tolerance(tolerance)?;
    brep.validate().map_err(|errors| {
        AdvError::new(
            "chamfer.invalid-brep",
            format!("倒角结果未通过 geom-core 校验：{errors}"),
        )
    })?;
    Ok(brep)
}

/// 与法向正交的任意单位切向。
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

/// 3D 凸多边形按半空间 `(x − origin)·normal ≤ 0` 裁剪（Sutherland–Hodgman）。
fn clip_polygon(polygon: &[Point3], origin: Point3, normal: Vec3, tolerance: f64) -> Vec<Point3> {
    let mut output: Vec<Point3> = Vec::with_capacity(polygon.len() + 1);
    for index in 0..polygon.len() {
        let current = polygon[index];
        let next = polygon[(index + 1) % polygon.len()];
        let current_offset = (current - origin).dot(normal);
        let next_offset = (next - origin).dot(normal);
        let current_inside = current_offset <= tolerance;
        let next_inside = next_offset <= tolerance;
        if current_inside {
            output.push(current);
        }
        if current_inside != next_inside {
            let denominator = current_offset - next_offset;
            if denominator.abs() > 1e-300 {
                let t = current_offset / denominator;
                let point = current.lerp(next, t.clamp(0.0, 1.0));
                output.push(point);
            }
        }
    }
    // 去掉连续重复点。
    let mut deduped: Vec<Point3> = Vec::with_capacity(output.len());
    for point in output {
        if deduped
            .last()
            .map_or(true, |last| last.distance_to(point) > tolerance * 1e-3)
        {
            deduped.push(point);
        }
    }
    while deduped.len() > 2 && deduped[0].distance_to(*deduped.last().unwrap()) <= tolerance * 1e-3
    {
        deduped.pop();
    }
    deduped
}

fn check_on_segment(start: Point3, end: Point3, point: Point3, tolerance: f64) -> AdvResult<()> {
    let direction = end - start;
    let length_squared = direction.dot(direction);
    if length_squared <= 0.0 {
        return Err(AdvError::new("chamfer.distance", "邻边退化（长度为 0）"));
    }
    let parameter = (point - start).dot(direction) / length_squared;
    let closest = start + direction * parameter.clamp(0.0, 1.0);
    let distance = closest.distance_to(point);
    if distance > tolerance.max(1e-9) {
        return Err(AdvError::new(
            "chamfer.distance",
            format!("倒角退让点不在相邻边上（距离 {distance}）"),
        ));
    }
    if parameter <= 1e-9 || parameter >= 1.0 - 1e-9 {
        return Err(AdvError::new(
            "chamfer.distance",
            format!("倒角退让点落在邻边端点/延长线上（参数 {parameter}），距离过大"),
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{
        assert_close, assert_euler_solid, error_code, find_edge, l_prism_brep, point, unit_box_brep,
    };
    use geom_core::curve::{Curve, PolylineCurve};

    fn unit_box() -> Brep {
        unit_box_brep()
    }

    #[test]
    fn rejects_invalid_distance_empty_edges_and_bad_indices() {
        let brep = unit_box();
        let edge = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        for distance in [0.0, -0.1, f64::NAN, f64::INFINITY] {
            assert_eq!(
                error_code(chamfer_edges(&brep, &[edge], distance)),
                "chamfer.distance"
            );
        }
        assert_eq!(
            error_code(chamfer_edges(&brep, &[], 0.1)),
            "chamfer.empty-edges"
        );
        assert_eq!(
            error_code(chamfer_edges(&brep, &[edge, edge], 0.1)),
            "chamfer.duplicate-edge"
        );
        assert_eq!(
            error_code(chamfer_edges(&brep, &[brep.edges.len()], 0.1)),
            "chamfer.edge-index"
        );
    }

    #[test]
    fn rejects_shared_vertex_and_oversized_distance() {
        let brep = unit_box();
        let vertical = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        let top = find_edge(&brep, point(1.0, 1.0, 1.0), point(1.0, 0.0, 1.0));
        assert_eq!(
            error_code(chamfer_edges(&brep, &[vertical, top], 0.1)),
            "chamfer.corner"
        );
        // 退让距离超过边长：倒角平面/退让点越界。
        assert_eq!(
            error_code(chamfer_edges(&brep, &[vertical], 1.2)),
            "chamfer.distance"
        );
    }

    #[test]
    fn rejects_non_planar_and_concave_inputs() {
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
            error_code(chamfer_edges(&extruded, &[0], 0.1)),
            geom_core::codes::BLEND_UNSUPPORTED
        );

        let concave = l_prism_brep();
        let edge = find_edge(&concave, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        assert_eq!(
            error_code(chamfer_edges(&concave, &[edge], 0.1)),
            geom_core::codes::BLEND_UNSUPPORTED
        );
    }

    #[test]
    fn chamfers_four_vertical_edges_together() {
        let brep = unit_box();
        let edges: Vec<usize> = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
            .iter()
            .map(|(x, y)| find_edge(&brep, point(*x, *y, 0.0), point(*x, *y, 1.0)))
            .collect();
        let distance = 0.1;
        let result = chamfer_edges(&brep, &edges, distance).expect("四条竖边同时倒角");
        assert_euler_solid(&result, 0);
        assert_eq!(result.counts().faces, 10);
        let volume = geom_ops::solid_volume(&result, 1e-9).expect("体积");
        assert_close(
            volume,
            1.0 - 4.0 * distance * distance / 2.0,
            1e-9,
            "四边倒角体积",
        );
        let area = geom_ops::solid_area(&result, 1e-9).expect("面积");
        let expected_area = 6.0 - 8.0 * distance + 4.0 * std::f64::consts::SQRT_2 * distance
            - 4.0 * distance * distance;
        assert_close(area, expected_area, 1e-9, "四边倒角面积");
    }

    #[test]
    fn clip_polygon_handles_inside_outside_crossing_and_duplicates() {
        let origin = Point3::ORIGIN;
        let normal = Vec3::X;
        let square = vec![
            point(-1.0, 0.0, 0.0),
            point(-1.0, 1.0, 0.0),
            point(-1.0, 1.0, 1.0),
            point(-1.0, 0.0, 1.0),
        ];
        let kept = clip_polygon(&square, origin, normal, 1e-9);
        assert_eq!(kept.len(), 4, "半空间内的多边形应完整保留");

        let outside = vec![
            point(1.0, 0.0, 0.0),
            point(1.0, 1.0, 0.0),
            point(1.0, 1.0, 1.0),
        ];
        assert!(clip_polygon(&outside, origin, normal, 1e-9).is_empty());

        let crossing = vec![
            point(-1.0, 0.0, 0.0),
            point(1.0, 0.0, 0.0),
            point(1.0, 1.0, 0.0),
            point(-1.0, 1.0, 0.0),
        ];
        let clipped = clip_polygon(&crossing, origin, normal, 1e-9);
        assert_eq!(clipped.len(), 4, "跨半空间的正方形应被裁成两个新顶点");
        assert!(clipped.iter().all(|point| point.x <= 1e-9));
        // 连续重复点在裁剪后应被去掉。
        let duplicate = vec![
            point(-1.0, 0.0, 0.0),
            point(-1.0, 0.0, 0.0),
            point(-1.0, 1.0, 0.0),
            point(-1.0, 1.0, 1.0),
        ];
        assert_eq!(clip_polygon(&duplicate, origin, normal, 1e-9).len(), 3);
    }

    #[test]
    fn check_on_segment_classifies_positions() {
        let start = point(0.0, 0.0, 0.0);
        let end = point(1.0, 0.0, 0.0);
        assert_eq!(
            check_on_segment(start, start, start, 1e-9)
                .unwrap_err()
                .code,
            "chamfer.distance"
        );
        assert_eq!(
            check_on_segment(start, end, point(0.0, 0.5, 0.0), 1e-9)
                .unwrap_err()
                .code,
            "chamfer.distance"
        );
        assert_eq!(
            check_on_segment(start, end, start, 1e-9).unwrap_err().code,
            "chamfer.distance"
        );
        assert_eq!(
            check_on_segment(start, end, end, 1e-9).unwrap_err().code,
            "chamfer.distance"
        );
        check_on_segment(start, end, point(0.5, 0.0, 0.0), 1e-9).expect("线段内部点应通过");
    }

    #[test]
    fn arbitrary_tangent_is_unit_orthogonal_for_axes_and_zero() {
        for normal in [Vec3::X, Vec3::Y, Vec3::Z, Vec3::ZERO] {
            let tangent = arbitrary_tangent(normal);
            assert_close(tangent.length(), 1.0, 1e-12, "切向长度");
            if normal.length() > 0.0 {
                assert!(
                    tangent.dot(normal.normalized().expect("非零法向")).abs() < 1e-12,
                    "切向应与法向正交"
                );
            }
        }
    }
}
