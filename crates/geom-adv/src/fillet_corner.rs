//! M5.2 角部混合：三条凸边共享顶点时的球面角部（MVP：正交盒子角）。
//!
//! 输入是凸平面体（`PlanarInput`），被选中的 **3 条边恰好共享一个顶点 V**，
//! 且 V 处 3 个面两两正交、三条棱两两正交、三个端面垂直于各自棱。只支持
//! 「轴对齐盒子角」：V 处 3 个面的外法向必须各平行于一根世界坐标轴，否则报
//! `fillet.corner-unsupported`（球面参数化要求大圆弧落在等 u/等 v 线上）。
//!
//! 几何（局部记号：V 处 3 个外法向 a,b,c，球心 S = V − r(a+b+c)）：
//!
//! - 三条棱各生成一张**圆柱**过渡面：以 S 为轴点、`−a_e` 为轴、半径 r；圆角
//!   柱从球面弧（v=0）延伸到端面（v=L−r）；
//! - 角部是一张**球面八分片**（`Sphere{center:S,radius:r}`），三条边界弧分别是
//!   三个过 S 且垂直 a/b/c 的大圆弧，与三张圆柱的端弧一一共享；
//! - 6 个平面面片按切点重写边界：与角部相邻的 3 个面各被两条切点直线切成一个
//!   角点 `S+r·n`；另外 3 个端面在远端插入一条四分之一圆角弧。
//!
//! 体积/面积解析（轴对齐、棱长 L_i、δ=90°）：
//! `V = 1 − Σ(L_i−r)(r²−πr²/4) − r³(1−π/6)`；
//! `A = 6 − (2−π/2)·r·ΣL_i − (π/4)·r²`。测试见 `tests/m52_advanced.rs`。

use geom_core::brep::Brep;
use geom_core::codes;
use geom_core::math::{Point3, Vec3};
use geom_core::surface::{CylinderSurface, SphereSurface};
use geom_core::Surface;

use crate::curved::{CurvedSolidBuilder, SegmentGeom};
use crate::error::{AdvError, AdvResult};
use crate::fillet::{check_point_on_segment, validate_planar_loop};
use crate::planar::PLANAR_TOLERANCE;
use crate::topology::PlanarInput;

/// 三边共享顶点的角部圆角（三条棱同半径）。
pub fn fillet_edges_corner(brep: &Brep, edges: &[usize], radius: f64) -> AdvResult<Brep> {
    if !radius.is_finite() || radius <= 0.0 {
        return Err(AdvError::new(
            codes::FILLET_RADIUS,
            format!("角部圆角半径必须是有限正数，实际 {radius}"),
        ));
    }
    if edges.len() != 3 {
        return Err(AdvError::new(
            "fillet.corner",
            format!("角部混合要求恰好 3 条共享顶点的边，实际 {}", edges.len()),
        ));
    }
    let input = PlanarInput::extract(brep)?;
    input.require_convex()?;
    let tolerance = input
        .tolerance
        .max(input.scale * 1e-9)
        .max(PLANAR_TOLERANCE);

    // 1) 求三条边的公共顶点与远端顶点。
    let mut counts: std::collections::BTreeMap<usize, usize> = std::collections::BTreeMap::new();
    for edge_index in edges {
        let edge = input.edges.get(*edge_index).ok_or_else(|| {
            AdvError::new(
                "fillet.edge-index",
                format!(
                    "边索引 {edge_index} 越界（edges 长度 {}）",
                    input.edges.len()
                ),
            )
        })?;
        if edge.faces.len() != 2 {
            return Err(AdvError::new(
                "fillet.non-manifold",
                format!("边 {edge_index} 相邻面数为 {}", edge.faces.len()),
            ));
        }
        *counts.entry(edge.start_vertex).or_insert(0) += 1;
        *counts.entry(edge.end_vertex).or_insert(0) += 1;
    }
    let common: Vec<usize> = counts
        .iter()
        .filter(|(_, count)| **count == 3)
        .map(|(vertex, _)| *vertex)
        .collect();
    if common.len() != 1 {
        return Err(AdvError::new(
            "fillet.corner",
            format!(
                "三条边必须恰好共享一个顶点；实际公共顶点数 {}（像 2 条相邻边或 4 边角部都未支持）",
                common.len()
            ),
        ));
    }
    let corner_vertex = common[0];
    let corner = input.vertices[corner_vertex];

    // 2) V 处 3 个面两两正交，且法向平行世界坐标轴（轴对齐盒子角）。
    let vertex_faces = input.vertex_faces(corner_vertex);
    if vertex_faces.len() != 3 {
        return Err(AdvError::new(
            "fillet.corner",
            format!(
                "角点处应恰好 3 个面，实际 {}；非盒子角未支持",
                vertex_faces.len()
            ),
        ));
    }
    let normals: Vec<Vec3> = vertex_faces
        .iter()
        .map(|face| input.faces[*face].plane.normal)
        .collect();
    for first in 0..3 {
        for second in (first + 1)..3 {
            if normals[first].dot(normals[second]).abs() > 1e-7 {
                return Err(AdvError::new(
                    "fillet.corner-unsupported",
                    format!(
                        "角点两个面不垂直（法向点积 {}）；MVP 只支持三边正交盒子角",
                        normals[first].dot(normals[second])
                    ),
                ));
            }
        }
    }
    let axes = [Vec3::X, Vec3::Y, Vec3::Z];
    for normal in &normals {
        if !axes
            .iter()
            .any(|axis| 1.0 - normal.dot(*axis).abs() <= 1e-9)
        {
            return Err(AdvError::new(
                "fillet.corner-unsupported",
                format!("角点面法向 {normal} 不平行世界坐标轴；MVP 只支持轴对齐盒子角"),
            ));
        }
    }
    let sphere_center = corner - (normals[0] + normals[1] + normals[2]) * radius;

    // 3) 每条边：远端、缺失面（端面）、相邻法向、方向、凸性、长度。
    let mut details = Vec::with_capacity(3);
    let mut far_vertices = Vec::with_capacity(3);
    for edge_index in edges {
        let edge = &input.edges[*edge_index];
        let far_vertex = if edge.start_vertex == corner_vertex {
            edge.end_vertex
        } else {
            edge.start_vertex
        };
        let far_point = input.vertices[far_vertex];
        let direction = (far_point - corner)
            .normalized()
            .ok_or_else(|| AdvError::new("fillet.degenerate-edge", "角部棱方向退化"))?;
        let length = corner.distance_to(far_point);
        // 远端端面：远端点处不属于该棱的两个相邻面的第三个面。
        let far_faces = input.vertex_faces(far_vertex);
        if far_faces.len() != 3 {
            return Err(AdvError::new(
                "fillet.corner",
                format!(
                    "棱 {edge_index} 远端顶点关联 {} 个面（要求 3）",
                    far_faces.len()
                ),
            ));
        }
        let end_face = far_faces
            .iter()
            .copied()
            .find(|face| !edge.faces.contains(face))
            .ok_or_else(|| {
                AdvError::new("fillet.corner", "棱的远端端面无法确定（拓扑超出盒子角）")
            })?;
        let end_normal = input.faces[end_face].plane.normal;
        if 1.0 - direction.dot(end_normal).abs() > 1e-6 {
            return Err(AdvError::new(
                "fillet.corner-unsupported",
                format!(
                    "棱 {edge_index} 的远端端面不垂直于棱（|d·n_end| = {}）",
                    direction.dot(end_normal).abs()
                ),
            ));
        }
        // 相邻两个面（按边记录的顺序），与端面法向组成 V 处三面。
        let (face1, face2) = (edge.faces[0], edge.faces[1]);
        let n1 = input.faces[face1].plane.normal;
        let n2 = input.faces[face2].plane.normal;
        // 定向法向对：绕棱方向 d 从 m1 到 m2 的有符号角为正（圆柱环才能
        // 绕参数法向逆时针，从而朝外）。
        let (m1, m2) = if n1.cross(n2).dot(direction) >= 0.0 {
            (n1, n2)
        } else {
            (n2, n1)
        };
        if 2.0 * radius >= length {
            return Err(AdvError::new(
                codes::FILLET_RADIUS,
                format!("半径 {radius} 过大：棱长 {length}，需要 r < L"),
            ));
        }
        // 凸性判定（与定半径圆角同口径）。
        let segment_index = input
            .segment_index(face1, *edge_index)
            .ok_or_else(|| AdvError::new("fillet.internal", "相邻面里找不到该边"))?;
        let segment = input.faces[face1].segments[segment_index];
        let face_direction = segment
            .direction()
            .ok_or_else(|| AdvError::new("fillet.degenerate-edge", "边的面内方向退化"))?;
        if n1.cross(face_direction).dot(n2) > 1e-9 {
            return Err(AdvError::new(
                "fillet.reflex",
                format!("棱 {edge_index} 是凹边；角部混合只支持凸边"),
            ));
        }
        // 远端两个端面边必须能容纳切点。
        let center_far = corner + direction * length - (n1 + n2) * radius;
        for (slot, face) in [face1, face2].iter().enumerate() {
            let normal = if slot == 0 { n1 } else { n2 };
            let tangent = center_far + normal * radius;
            let far_segments = &input.faces[*face].segments;
            let far_segment = far_segments
                .iter()
                .find(|segment| {
                    segment.edge != *edge_index
                        && (segment.start_vertex == far_vertex || segment.end_vertex == far_vertex)
                })
                .ok_or_else(|| AdvError::new("fillet.internal", "远端面里找不到被缩短的相邻边"))?;
            check_point_on_segment(
                far_segment.start,
                far_segment.end,
                tangent,
                tolerance,
                codes::FILLET_RADIUS,
            )?;
        }
        far_vertices.push(far_vertex);
        details.push(EdgeDetail {
            edge: *edge_index,
            face1,
            face2,
            m1,
            m2,
            end_face,
            far_vertex,
            direction,
            center_far,
        });
    }
    if far_vertices[0] == far_vertices[1]
        || far_vertices[1] == far_vertices[2]
        || far_vertices[0] == far_vertices[2]
    {
        return Err(AdvError::new(
            "fillet.corner",
            "三条棱的远端顶点应互不相同；该拓扑不是盒子角",
        ));
    }
    let far_to_edge: std::collections::BTreeMap<usize, usize> = details
        .iter()
        .enumerate()
        .map(|(index, detail)| (detail.far_vertex, index))
        .collect();

    // 4) 每个平面重写边界（所有原始边都是直线）。
    let mut builder = CurvedSolidBuilder::new(tolerance.max(PLANAR_TOLERANCE));
    for (face_index, face) in input.faces.iter().enumerate() {
        let segments = &face.segments;
        let mut new_segments: Vec<Option<SegmentGeom>> = segments.iter().map(|_| None).collect();
        for (position, segment) in segments.iter().enumerate() {
            let mut start = segment.start;
            let mut end = segment.end;
            for (slot, vertex) in [segment.start_vertex, segment.end_vertex]
                .iter()
                .enumerate()
            {
                let is_fillet_edge = details.iter().any(|detail| detail.edge == segment.edge);
                let point = if *vertex == corner_vertex {
                    if !is_fillet_edge || !vertex_faces.contains(&face_index) {
                        return Err(AdvError::new(
                            "fillet.corner",
                            "角点处存在非圆角边（盒子角应只有两条圆角棱）；超出 MVP",
                        ));
                    }
                    sphere_center + face.plane.normal * radius
                } else if let Some(detail_index) = far_to_edge.get(vertex) {
                    let detail = &details[*detail_index];
                    if detail.face1 == face_index || detail.face2 == face_index {
                        detail.center_far + face.plane.normal * radius
                    } else if detail.end_face == face_index {
                        let other_face = input.edges[segment.edge]
                            .faces
                            .iter()
                            .copied()
                            .find(|candidate| *candidate != face_index)
                            .ok_or_else(|| {
                                AdvError::new("fillet.internal", "端面边界段缺少相邻面")
                            })?;
                        detail.center_far + input.faces[other_face].plane.normal * radius
                    } else {
                        *vertex_point(&input.vertices, *vertex)
                    }
                } else {
                    *vertex_point(&input.vertices, *vertex)
                };
                if slot == 0 {
                    start = point;
                } else {
                    end = point;
                }
            }
            new_segments[position] = Some(SegmentGeom::line(start, end));
        }
        // 端面在远端插入四分之一圆角弧；角点相邻面直接替换边界。
        let mut rewritten: Vec<SegmentGeom> = new_segments
            .iter()
            .map(|segment| segment.expect("所有段已重写"))
            .collect();
        for detail in &details {
            if detail.end_face != face_index {
                continue;
            }
            let vertex = detail.far_vertex;
            let incoming = segments
                .iter()
                .position(|segment| segment.end_vertex == vertex)
                .ok_or_else(|| AdvError::new("fillet.internal", "端面缺少进入段"))?;
            let outgoing = segments
                .iter()
                .position(|segment| segment.start_vertex == vertex)
                .ok_or_else(|| AdvError::new("fillet.internal", "端面缺少离开段"))?;
            let tangent_in = rewritten[incoming].end();
            let tangent_out = rewritten[outgoing].start();
            let arc = SegmentGeom::arc_between(
                detail.center_far,
                radius,
                detail.direction,
                tangent_in,
                tangent_out,
            )?;
            let insert_at = rewritten
                .iter()
                .position(|segment| segment.end().distance_to(tangent_in) <= tolerance)
                .ok_or_else(|| AdvError::new("fillet.internal", "端面圆角弧插入点丢失"))?;
            rewritten.insert(insert_at + 1, arc);
            break;
        }
        validate_planar_loop(&face.plane, &rewritten, tolerance)?;
        builder.add_face(Surface::Plane(face.plane.clone()), &rewritten)?;
    }

    // 5) 三张圆柱过渡面。
    for detail in &details {
        let t1_corner = sphere_center + detail.m1 * radius;
        let t2_corner = sphere_center + detail.m2 * radius;
        let t1_far = detail.center_far + detail.m1 * radius;
        let t2_far = detail.center_far + detail.m2 * radius;
        let segments = [
            SegmentGeom::arc_between(
                sphere_center,
                radius,
                detail.direction,
                t1_corner,
                t2_corner,
            )?,
            SegmentGeom::line(t2_corner, t2_far),
            SegmentGeom::arc_between(detail.center_far, radius, detail.direction, t2_far, t1_far)?,
            SegmentGeom::line(t1_far, t1_corner),
        ];
        builder.add_face(
            Surface::Cylinder(CylinderSurface {
                origin: sphere_center,
                axis: detail.direction,
                x_axis: detail.m1,
                radius,
            }),
            &segments,
        )?;
    }

    // 6) 球面八分片（三条弧的方向与对应圆柱端弧相反，保证共享边方向成对）。
    let sphere_segments = sphere_octant_from_details(sphere_center, radius, &details, tolerance)?;
    builder.add_face(
        Surface::Sphere(SphereSurface {
            center: sphere_center,
            radius,
        }),
        &sphere_segments,
    )?;

    let brep = builder.finish(true)?;
    if crate::naked_edge_count(&brep) != 0 {
        return Err(AdvError::new(
            "fillet.not-watertight",
            format!(
                "角部混合结果存在 {} 条裸边；拒绝输出非水密实体",
                crate::naked_edge_count(&brep)
            ),
        ));
    }
    Ok(brep)
}

struct EdgeDetail {
    edge: usize,
    face1: usize,
    face2: usize,
    m1: Vec3,
    m2: Vec3,
    end_face: usize,
    far_vertex: usize,
    direction: Vec3,
    center_far: Point3,
}

fn vertex_point(vertices: &[Point3], vertex: usize) -> &Point3 {
    &vertices[vertex]
}

/// 由三条棱的相邻法向构造球面八分片：每条弧取对应圆柱端弧的**反向**。
///
/// 对棱 `e`（相邻法向 n1,n2），圆柱端弧是 `S+n1·r → S+n2·r`；球面弧必须
/// `S+n2·r → S+n1·r`，否则共享边在装配时会被判成同向使用。
fn sphere_octant_from_details(
    center: Point3,
    radius: f64,
    details: &[EdgeDetail],
    tolerance: f64,
) -> AdvResult<[SegmentGeom; 3]> {
    let mut remaining: Vec<SegmentGeom> = Vec::with_capacity(3);
    for detail in details {
        remaining.push(SegmentGeom::arc_between(
            center,
            radius,
            -detail.direction,
            center + detail.m2 * radius,
            center + detail.m1 * radius,
        )?);
    }
    let mut ordered = Vec::with_capacity(3);
    ordered.push(remaining.remove(0));
    while !remaining.is_empty() {
        let end = ordered.last().expect("至少一条弧").end();
        let position = remaining
            .iter()
            .position(|segment| segment.start().distance_to(end) <= tolerance)
            .ok_or_else(|| AdvError::new("fillet.corner", "球面八分片的三条边界弧无法首尾相接"))?;
        ordered.push(remaining.remove(position));
    }
    let first_start = ordered[0].start();
    let last_end = ordered[2].end();
    if first_start.distance_to(last_end) > tolerance {
        return Err(AdvError::new(
            "fillet.corner",
            "球面八分片的三条边界弧不闭合",
        ));
    }
    // 朝向校验：球面片的外法向是径向，环必须绕它逆时针。
    let orientation = (ordered[1].start() - ordered[0].start())
        .cross(ordered[2].start() - ordered[0].start())
        .dot(ordered[0].start() - center);
    if orientation < 0.0 {
        return Err(AdvError::new(
            "fillet.corner-unsupported",
            "球面角部片朝向反转（棱的相邻面顺序与盒子角约定不一致）",
        ));
    }
    Ok([ordered[0], ordered[1], ordered[2]])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{
        assert_close, assert_euler_solid, error_code, find_edge, point, sheared_box_brep,
        unit_box_brep,
    };

    fn corner_edges(brep: &Brep) -> Vec<usize> {
        vec![
            find_edge(brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0)),
            find_edge(brep, point(1.0, 0.0, 1.0), point(1.0, 1.0, 1.0)),
            find_edge(brep, point(0.0, 1.0, 1.0), point(1.0, 1.0, 1.0)),
        ]
    }

    #[test]
    fn corner_blend_matches_analytic_volume_and_area() {
        let brep = unit_box_brep();
        let edges = corner_edges(&brep);
        let radius = 0.2;
        let result = fillet_edges_corner(&brep, &edges, radius).expect("盒子角部混合");
        assert_euler_solid(&result, 0);
        assert_eq!(
            result
                .surfaces
                .iter()
                .filter(|surface| surface.kind() == "sphere")
                .count(),
            1
        );
        assert_eq!(
            result
                .surfaces
                .iter()
                .filter(|surface| surface.kind() == "cylinder")
                .count(),
            3
        );
        let volume = crate::solid_volume_analytic(&result, 1e-10).expect("体积");
        let expected = 1.0
            - 3.0
                * (1.0 - radius)
                * (radius * radius - std::f64::consts::PI * radius * radius / 4.0)
            - radius.powi(3) * (1.0 - std::f64::consts::PI / 6.0);
        assert_close(volume, expected, 1e-6, "角部混合体积");
        let area = geom_ops::solid_area(&result, 1e-9).expect("面积");
        let expected_area = 6.0
            - (2.0 - std::f64::consts::FRAC_PI_2) * radius * 3.0
            - std::f64::consts::FRAC_PI_4 * radius * radius;
        assert_close(area, expected_area, 1e-8, "角部混合面积");
    }

    #[test]
    fn corner_blend_rejects_wrong_edge_sets_and_radii() {
        let brep = unit_box_brep();
        let edges = corner_edges(&brep);
        assert_eq!(
            error_code(fillet_edges_corner(&brep, &edges[..2], 0.2)),
            "fillet.corner"
        );
        assert_eq!(
            error_code(fillet_edges_corner(&brep, &edges, 0.0)),
            codes::FILLET_RADIUS
        );
        assert_eq!(
            error_code(fillet_edges_corner(&brep, &edges, 1.2)),
            codes::FILLET_RADIUS
        );
        // 两条对边（不共享顶点）不能走角部入口。
        let opposite = vec![
            find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0)),
            find_edge(&brep, point(0.0, 0.0, 0.0), point(0.0, 0.0, 1.0)),
            find_edge(&brep, point(1.0, 0.0, 0.0), point(1.0, 0.0, 1.0)),
        ];
        assert_eq!(
            error_code(fillet_edges_corner(&brep, &opposite, 0.2)),
            "fillet.corner"
        );
        // 边索引越界。
        assert_eq!(
            error_code(fillet_edges_corner(
                &brep,
                &[edges[0], edges[1], brep.edges.len()],
                0.2
            )),
            "fillet.edge-index"
        );
        // 非流形输入（缺一个面）：PlanarInput::extract 先于 fillet.non-manifold 返回 blend.non-manifold。
        let mut open = unit_box_brep();
        open.faces.pop();
        assert_eq!(
            error_code(fillet_edges_corner(&open, &edges, 0.2)),
            "blend.non-manifold"
        );
    }

    #[test]
    fn corner_blend_rejects_non_orthogonal_and_rotated_corners() {
        use crate::planar::{PlanarFace, PlanarSolid};
        use geom_core::surface::PlaneSurface;

        // 1) 斜切盒：角点相邻面不垂直，触发 fillet.corner-unsupported。
        let sheared = sheared_box_brep();
        let corner_pt = point(1.3, 0.2, 1.0);
        let sheared_edges = vec![
            find_edge(&sheared, point(1.0, 0.0, 0.0), corner_pt),
            find_edge(&sheared, point(0.3, 0.2, 1.0), corner_pt),
            find_edge(&sheared, point(1.3, 1.2, 1.0), corner_pt),
        ];
        assert_eq!(
            error_code(fillet_edges_corner(&sheared, &sheared_edges, 0.1)),
            "fillet.corner-unsupported"
        );

        // 2) 正交但绕 Z 轴旋转 45° 的盒子：法向不平行世界坐标轴，触发 fillet.corner-unsupported。
        let angle = std::f64::consts::FRAC_PI_4;
        let (sin, cos) = angle.sin_cos();
        let rotate = |x: f64, y: f64, z: f64| point(x * cos - y * sin, x * sin + y * cos, z);
        let corners = [
            rotate(0.0, 0.0, 0.0),
            rotate(1.0, 0.0, 0.0),
            rotate(1.0, 1.0, 0.0),
            rotate(0.0, 1.0, 0.0),
            rotate(0.0, 0.0, 1.0),
            rotate(1.0, 0.0, 1.0),
            rotate(1.0, 1.0, 1.0),
            rotate(0.0, 1.0, 1.0),
        ];
        let mut faces = Vec::new();
        for (idx, normal) in [
            ([0, 3, 2, 1], -Vec3::Z),
            ([4, 5, 6, 7], Vec3::Z),
            ([0, 1, 5, 4], Vec3::new(sin, -cos, 0.0)),
            ([2, 3, 7, 6], Vec3::new(-sin, cos, 0.0)),
            ([1, 2, 6, 5], Vec3::new(cos, sin, 0.0)),
            ([0, 4, 7, 3], Vec3::new(-cos, -sin, 0.0)),
        ] {
            let outer: Vec<Point3> = idx.iter().map(|i| corners[*i]).collect();
            faces.push(
                PlanarFace::new(
                    PlaneSurface {
                        origin: outer[0],
                        normal,
                        x_axis: if normal.z.abs() < 0.9 {
                            Vec3::Z
                        } else {
                            Vec3::new(cos, sin, 0.0)
                        },
                    },
                    outer,
                )
                .expect("旋转盒面片"),
            );
        }
        let rotated = PlanarSolid::new(faces)
            .expect("旋转盒子")
            .to_brep()
            .expect("旋转盒子 Brep");
        let rotated_edges = vec![
            find_edge(&rotated, corners[2], corners[6]),
            find_edge(&rotated, corners[5], corners[6]),
            find_edge(&rotated, corners[7], corners[6]),
        ];
        assert_eq!(
            error_code(fillet_edges_corner(&rotated, &rotated_edges, 0.1)),
            "fillet.corner-unsupported"
        );
    }

    #[test]
    fn arc_between_builds_quarter_arcs() {
        let center = Point3::ORIGIN;
        let segment = SegmentGeom::arc_between(
            center,
            0.5,
            Vec3::Z,
            Point3::new(0.5, 0.0, 0.0),
            Point3::new(0.0, 0.5, 0.0),
        )
        .expect("四分之一圆弧");
        assert_close(
            segment.start().distance_to(center),
            0.5,
            1e-12,
            "起点在球上",
        );
        assert_close(segment.end().distance_to(center), 0.5, 1e-12, "终点在球上");
        assert_close(
            (segment.end() - segment.start()).length(),
            0.5 * std::f64::consts::SQRT_2,
            1e-12,
            "四分之一弦长",
        );
    }
}
