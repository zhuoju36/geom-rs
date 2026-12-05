//! B-Rep 三角化主流程：逐面参数域三角化 → 全局细分 → 3D 映射/定向 → 焊接。

use std::collections::HashMap;
use std::time::Instant;

use geom_core::math::{Box3, Point2, Point3};
use geom_core::{Brep, Surface};
use geom_nurbs::{evaluate_surface, surface_normal};

use crate::mesh::{FaceStats, Mesh, TessellationOptions, TessellationResult};
use crate::trim::{extract_face, ParamFace};

/// 三角化整个 Brep。
///
/// 不可三角化的面会被跳过并记录在 `face_stats` / `warnings`；不会为失败面伪造网格。
pub fn tessellate(brep: &Brep, options: TessellationOptions) -> TessellationResult {
    let started = Instant::now();
    let mut result = TessellationResult::default();
    result.stats.faces = brep.faces.len();
    let scale = brep_scale(brep).max(1e-12);
    let deflection = if options.deflection.is_finite() && options.deflection > 0.0 {
        options.deflection
    } else {
        1e-3 * scale
    };
    let angle = if options.angle.is_finite() && options.angle > 0.0 {
        options.angle
    } else {
        0.35
    };

    // 1) 提取每张面的参数域三角化计划。
    let mut plans: Vec<Option<ParamFace>> = Vec::with_capacity(brep.faces.len());
    for face_index in 0..brep.faces.len() {
        match extract_face(brep, face_index, deflection) {
            Ok(plan) => plans.push(Some(plan)),
            Err(reason) => {
                result.warnings.push(reason.clone());
                result.face_stats.push(FaceStats {
                    face: face_index,
                    base_triangles: 0,
                    triangles: 0,
                    skipped: true,
                    reason: Some(reason),
                });
                plans.push(None);
            }
        }
    }
    // 2) 估计全局细分级别（保证相邻面边界参数中点一致）。
    let base_total: usize = plans
        .iter()
        .flatten()
        .map(|plan| plan.triangles.len())
        .sum();
    result.stats.base_triangles = base_total;
    let mut refinement = 0u32;
    for plan in plans.iter().flatten() {
        refinement = refinement.max(required_level(plan, deflection, angle));
    }
    let budget = options.max_triangles.max(1);
    while refinement > 0 && base_total.saturating_mul(4usize.saturating_pow(refinement)) > budget {
        refinement -= 1;
    }
    if base_total.saturating_mul(4usize.saturating_pow(refinement)) > budget {
        result.warnings.push(format!(
            "基础三角形 {base_total} 已超过 maxTriangles={budget}，无法再降",
        ));
    }
    result.stats.refinement_level = refinement;

    // 3) 逐面细分、映射到 3D、定向。
    let mut face_stats: Vec<FaceStats> = Vec::with_capacity(brep.faces.len());
    let mut positions: Vec<Point3> = Vec::new();
    let mut indices: Vec<[u32; 3]> = Vec::new();
    let area_epsilon = 1e-13 * scale * scale;
    for (face_index, plan) in plans.iter().enumerate() {
        let Some(plan) = plan else {
            // 跳过的面已在上面记录。
            continue;
        };
        let mut vertices = plan.vertices.clone();
        let mut triangles = plan.triangles.clone();
        for _ in 0..refinement {
            refine_round(&mut vertices, &mut triangles);
        }
        let mut face_positions = Vec::with_capacity(vertices.len());
        let mut evaluated = true;
        for uv in &vertices {
            match evaluate_surface(&plan.surface, uv.x, uv.y) {
                Ok(point) if point.is_finite() => face_positions.push(point),
                Ok(_) => {
                    evaluated = false;
                    break;
                }
                Err(error) => {
                    result
                        .warnings
                        .push(format!("faces[{face_index}] 3D 求值失败：{error}"));
                    evaluated = false;
                    break;
                }
            }
        }
        if !evaluated {
            face_stats.push(FaceStats {
                face: face_index,
                base_triangles: plan.triangles.len(),
                triangles: 0,
                skipped: true,
                reason: Some("3D 求值失败".to_string()),
            });
            continue;
        }
        let offset = positions.len() as u32;
        let mut kept = 0usize;
        for triangle in &triangles {
            let a = face_positions[triangle[0]];
            let b = face_positions[triangle[1]];
            let c = face_positions[triangle[2]];
            let cross = (b - a).cross(c - a);
            let area = 0.5 * cross.length();
            if area <= area_epsilon {
                continue;
            }
            let Some(geometric_normal) = cross.normalized() else {
                continue;
            };
            let centroid = Point2::new(
                (vertices[triangle[0]].x + vertices[triangle[1]].x + vertices[triangle[2]].x) / 3.0,
                (vertices[triangle[0]].y + vertices[triangle[1]].y + vertices[triangle[2]].y) / 3.0,
            );
            let desired = match surface_normal(&plan.surface, centroid.x, centroid.y) {
                Ok(Some(normal)) if plan.reversed => -normal,
                Ok(Some(normal)) => normal,
                _ => geometric_normal,
            };
            let mut index = [
                offset + triangle[0] as u32,
                offset + triangle[1] as u32,
                offset + triangle[2] as u32,
            ];
            if geometric_normal.dot(desired) < 0.0 {
                index.swap(1, 2);
            }
            indices.push(index);
            kept += 1;
        }
        for point in face_positions {
            positions.push(point);
        }
        face_stats.push(FaceStats {
            face: face_index,
            base_triangles: plan.triangles.len(),
            triangles: kept,
            skipped: false,
            reason: None,
        });
        result.stats.tessellated_faces += 1;
    }

    // 4) 焊接 + 法向。
    let mut mesh = Mesh {
        positions,
        normals: Vec::new(),
        indices,
    };
    let weld_tolerance = options
        .weld_tolerance
        .unwrap_or_else(|| (brep.tolerance * 10.0).max(1e-9 * scale));
    let welded = mesh.weld(weld_tolerance);
    mesh.recompute_normals();

    result.stats.skipped_faces = face_stats.iter().filter(|stats| stats.skipped).count();
    result.stats.triangles = mesh.indices.len();
    result.stats.vertices = mesh.positions.len();
    result.stats.welded_vertices = welded;
    result.stats.elapsed = started.elapsed();
    result.face_stats.extend(face_stats);
    result.face_stats.sort_by_key(|stats| stats.face);
    result.mesh = mesh;
    result
}

/* ───────────────────────── 细分级别估计 ───────────────────────── */

fn required_level(plan: &ParamFace, deflection: f64, angle: f64) -> u32 {
    let ([umin, umax], [vmin, vmax]) = plan.bbox();
    if !(umax > umin && vmax > vmin) {
        return 0;
    }
    let mut level = 0u32;
    if plan.base_max_edge > 0.0 {
        let (second_u, second_v) = second_derivative_estimates(plan);
        let second = second_u.max(second_v);
        if second > 1e-14 {
            // 弦高 ≈ |S''| h² / 8，解 h。
            let step = 0.3 * (8.0 * deflection / second).sqrt();
            if step > 0.0 && plan.base_max_edge > step {
                level = level.max(ceil_log2(plan.base_max_edge / step));
            }
        }
        let normal_angle = max_normal_angle(plan);
        if normal_angle > angle {
            level = level.max(ceil_log2(normal_angle / angle));
        }
    }
    level.min(10)
}

fn ceil_log2(value: f64) -> u32 {
    if value <= 1.0 {
        0
    } else {
        value.log2().ceil().clamp(0.0, 10.0) as u32
    }
}

/// 用中心差商估计 `max(|S_uu|, |S_vv|)`。
fn second_derivative_estimates(plan: &ParamFace) -> (f64, f64) {
    let ([umin, umax], [vmin, vmax]) = plan.bbox();
    let h_u = 0.05 * (umax - umin);
    let h_v = 0.05 * (vmax - vmin);
    let mut max_u = 0.0_f64;
    let mut max_v = 0.0_f64;
    let samples = 5;
    // 只用内部采样点：边界上 u±h 会被夹到参数域端点，中心差商不再代表曲率。
    for i in 1..samples {
        for j in 1..samples {
            let u = umin + (umax - umin) * i as f64 / samples as f64;
            let v = vmin + (vmax - vmin) * j as f64 / samples as f64;
            let Ok(center) = evaluate_surface(&plan.surface, u, v) else {
                continue;
            };
            if h_u > 1e-12 {
                if let (Ok(left), Ok(right)) = (
                    evaluate_surface(&plan.surface, u - h_u, v),
                    evaluate_surface(&plan.surface, u + h_u, v),
                ) {
                    let second =
                        (right.to_vec3() - center.to_vec3() * 2.0 + left.to_vec3()) / (h_u * h_u);
                    max_u = max_u.max(second.length());
                }
            }
            if h_v > 1e-12 {
                if let (Ok(lower), Ok(upper)) = (
                    evaluate_surface(&plan.surface, u, v - h_v),
                    evaluate_surface(&plan.surface, u, v + h_v),
                ) {
                    let second =
                        (upper.to_vec3() - center.to_vec3() * 2.0 + lower.to_vec3()) / (h_v * h_v);
                    max_v = max_v.max(second.length());
                }
            }
        }
    }
    (max_u, max_v)
}

/// 采样网格上相邻法向的最大夹角，用于角度准则。
fn max_normal_angle(plan: &ParamFace) -> f64 {
    let ([umin, umax], [vmin, vmax]) = plan.bbox();
    let samples = 4;
    let mut normals = Vec::with_capacity((samples + 1) * (samples + 1));
    for i in 0..=samples {
        for j in 0..=samples {
            let u = umin + (umax - umin) * i as f64 / samples as f64;
            let v = vmin + (vmax - vmin) * j as f64 / samples as f64;
            normals.push(surface_normal(&plan.surface, u, v).ok().flatten());
        }
    }
    let mut max_angle = 0.0_f64;
    let stride = samples + 1;
    for i in 0..=samples {
        for j in 0..=samples {
            let index = i * stride + j;
            if let Some(current) = normals[index] {
                for (di, dj) in [(1usize, 0usize), (0, 1)] {
                    let (ni, nj) = (i + di, j + dj);
                    if ni > samples || nj > samples {
                        continue;
                    }
                    if let Some(other) = normals[ni * stride + nj] {
                        let angle = current.dot(other).clamp(-1.0, 1.0).acos();
                        max_angle = max_angle.max(angle);
                    }
                }
            }
        }
    }
    max_angle
}

/* ───────────────────────── 1→4 细分 ───────────────────────── */

fn refine_round(vertices: &mut Vec<Point2>, triangles: &mut Vec<[usize; 3]>) {
    let mut midpoints: HashMap<(usize, usize), usize> = HashMap::new();
    let mut next_vertices = vertices.clone();
    let mut next_triangles = Vec::with_capacity(triangles.len() * 4);
    for triangle in triangles.iter() {
        let ab = midpoint(
            vertices,
            &mut midpoints,
            &mut next_vertices,
            triangle[0],
            triangle[1],
        );
        let bc = midpoint(
            vertices,
            &mut midpoints,
            &mut next_vertices,
            triangle[1],
            triangle[2],
        );
        let ca = midpoint(
            vertices,
            &mut midpoints,
            &mut next_vertices,
            triangle[2],
            triangle[0],
        );
        next_triangles.push([triangle[0], ab, ca]);
        next_triangles.push([ab, triangle[1], bc]);
        next_triangles.push([ca, bc, triangle[2]]);
        next_triangles.push([ab, bc, ca]);
    }
    // 中点参数已在参数域平均；曲面求值在映射阶段统一做。
    *vertices = next_vertices;
    *triangles = next_triangles;
}

fn midpoint(
    vertices: &[Point2],
    cache: &mut HashMap<(usize, usize), usize>,
    next_vertices: &mut Vec<Point2>,
    a: usize,
    b: usize,
) -> usize {
    let key = if a < b { (a, b) } else { (b, a) };
    if let Some(index) = cache.get(&key) {
        return *index;
    }
    let point = Point2::new(
        0.5 * (vertices[a].x + vertices[b].x),
        0.5 * (vertices[a].y + vertices[b].y),
    );
    let index = next_vertices.len();
    next_vertices.push(point);
    cache.insert(key, index);
    index
}

/* ───────────────────────── 尺度 ───────────────────────── */

fn brep_scale(brep: &Brep) -> f64 {
    let mut box3 = Box3::new(Point3::ORIGIN, Point3::ORIGIN);
    let mut has_point = false;
    let mut add = |point: Point3| {
        if point.is_finite() {
            if has_point {
                box3 = box3.union_point(point);
            } else {
                box3 = Box3::new(point, point);
                has_point = true;
            }
        }
    };
    for vertex in &brep.vertices {
        add(vertex.point);
    }
    for surface in &brep.surfaces {
        match surface {
            Surface::Plane(plane) => add(plane.origin),
            Surface::Cylinder(cylinder) => add(cylinder.origin),
            Surface::Cone(cone) => add(cone.apex),
            Surface::Sphere(sphere) => add(sphere.center),
            Surface::Torus(torus) => add(torus.center),
            Surface::Nurbs(nurbs) => {
                for row in &nurbs.control_points {
                    for point in row {
                        add(*point);
                    }
                }
            }
            Surface::Revolution(revolution) => add(revolution.axis_origin),
            Surface::Extrusion(_) => {}
        }
    }
    for curve in &brep.curves {
        if let geom_core::Curve::Nurbs(nurbs) = curve {
            for point in &nurbs.control_points {
                add(*point);
            }
        }
    }
    if !has_point {
        return 1.0;
    }
    let size = box3.size();
    size.length().max(1e-9)
}
