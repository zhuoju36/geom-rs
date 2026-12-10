//! M4.4 基础抽壳（shell）：平面体/凸多面体的内/外偏移 + 开口。
//!
//! 语义（显式定义，README 同步）：
//! - `thickness > 0`：**向内**偏移，原表面是外表面，偏移面是内腔壁；
//! - `thickness < 0`：**向外**偏移，原表面是内腔壁，偏移面是外表面；
//! - `open_faces`：被移除的面（开口）。开口处没有材料，内腔在开口平面处
//!   直接与外部连通，开口边缘用「外边界—内边界」的平面环（rim）缝合。
//!
//! 算法：
//! 1. 提取凸平面体拓扑（`PlanarInput`，含凸性校验）；
//! 2. 每个顶点取关联面的偏移平面求交（≥3 个面，最小二乘 + 残差检查）：
//!    保留面用 `(x−p)·n = −t`，**开口面用原平面 `= 0`**（内腔在开口处不再收缩）；
//! 3. 每个保留面生成「外/内」两张平面面；每条「开口面—保留面」边生成 rim 四边形；
//! 4. 交给 `PlanarSolid::new` 校验水密/定向并装配；
//! 5. 用有符号体积检查厚度（内腔不能反转/吞掉全部材料）与开口体积 > 0。
//!
//! 不支持：非平面面片、带孔面、凹多面体、一般曲面抽壳（显式 `shell.unsupported`，
//! M5）；退化/自交/厚度过大一律报错，不输出伪造拓扑。

use geom_core::brep::Brep;
use geom_core::codes;
use geom_core::math::Point3;
use geom_core::surface::PlaneSurface;
use geom_core::Surface;

use crate::error::{AdvError, AdvResult};
use crate::planar::{PlanarFace, PlanarSolid, PLANAR_TOLERANCE};
use crate::topology::PlanarInput;

/// 抽壳：`thickness` 为壁厚（正 = 向内，负 = 向外），`open_faces` 为开口面。
pub fn shell_solid(brep: &Brep, thickness: f64, open_faces: &[usize]) -> AdvResult<Brep> {
    let all_planar = brep
        .faces
        .iter()
        .all(|face| matches!(brep.surfaces.get(face.surface), Some(Surface::Plane(_))));
    if !all_planar {
        return crate::shell_general::shell_solid_analytic(brep, thickness, open_faces);
    }
    if !thickness.is_finite() || thickness == 0.0 {
        return Err(AdvError::new(
            codes::SHELL_THICKNESS,
            format!("抽壳厚度必须是非零有限数，实际 {thickness}"),
        ));
    }
    let input = PlanarInput::extract(brep)?;
    input.require_convex()?;
    let tolerance = input
        .tolerance
        .max(input.scale * 1e-9)
        .max(PLANAR_TOLERANCE);
    let mut open = vec![false; input.faces.len()];
    for face in open_faces {
        if *face >= input.faces.len() {
            return Err(AdvError::new(
                "shell.open-face",
                format!("开口面索引 {face} 越界（faces 长度 {}）", input.faces.len()),
            ));
        }
        if open[*face] {
            return Err(AdvError::new(
                "shell.open-face",
                format!("开口面 {face} 被重复指定"),
            ));
        }
        open[*face] = true;
    }
    if open.iter().all(|is_open| *is_open) {
        return Err(AdvError::new(
            "shell.open-face",
            "所有面都开口，抽壳没有材料（请至少保留一个面）",
        ));
    }
    if thickness.abs() >= input.scale {
        return Err(AdvError::new(
            codes::SHELL_THICKNESS,
            format!(
                "厚度 {} 不小于模型尺度 {}，偏移必然自交",
                thickness.abs(),
                input.scale
            ),
        ));
    }

    // 1) 每个顶点的偏移点：保留面 `(x−p)·n = −t`，开口面 `= 0`。
    let mut offset_points = Vec::with_capacity(input.vertices.len());
    for vertex_index in 0..input.vertices.len() {
        let faces = input.vertex_faces(vertex_index);
        if faces.len() < 3 {
            return Err(AdvError::new(
                codes::SHELL_UNSUPPORTED,
                format!(
                    "顶点 {vertex_index} 只关联 {} 个面（偏移平面无法唯一确定）",
                    faces.len()
                ),
            ));
        }
        let mut matrix = [[0.0_f64; 3]; 3];
        let mut rhs = [0.0_f64; 3];
        for face in &faces {
            let normal = input.faces[*face].plane.normal;
            let origin = input.faces[*face].plane.origin;
            let value = if open[*face] { 0.0 } else { -thickness };
            let target = value + origin.to_vec3().dot(normal);
            let components = normal.to_array();
            for (row, slot) in matrix.iter_mut().enumerate() {
                for (column, entry) in slot.iter_mut().enumerate() {
                    *entry += components[row] * components[column];
                }
                rhs[row] += components[row] * target;
            }
        }
        let solution = solve3(matrix, rhs).ok_or_else(|| {
            AdvError::new(
                codes::SHELL_UNSUPPORTED,
                format!("顶点 {vertex_index} 的偏移平面线性相关，无法求交"),
            )
        })?;
        let solution_point = Point3::new(solution[0], solution[1], solution[2]);
        // 残差检查：>3 个面的顶点，偏移平面不一定共点。
        let mut max_residual: f64 = 0.0;
        for face in &faces {
            let normal = input.faces[*face].plane.normal;
            let origin = input.faces[*face].plane.origin;
            let value = if open[*face] { 0.0 } else { -thickness };
            let residual = ((solution_point - origin).dot(normal) - value).abs();
            max_residual = max_residual.max(residual);
        }
        let residual_tolerance = tolerance.max(input.scale * 1e-7);
        if max_residual > residual_tolerance {
            return Err(AdvError::new(
                codes::SHELL_UNSUPPORTED,
                format!(
                    "顶点 {vertex_index} 关联 {} 个面，偏移平面不共点（残差 {max_residual} 超过 {residual_tolerance}）；M4.4 只支持顶点处 3 个面相交的凸平面体",
                    faces.len()
                ),
            ));
        }
        // 2) 偏移方向检查：偏移点必须落在所有保留面偏移平面的**内侧**
        //    `(x−p)·n ≤ −t`（t>0 时是内腔，t<0 时是外扩体）。任一面不满足说明
        //    厚度过大、内腔/外扩体已经反转。
        let offset_tolerance = tolerance.max(input.scale * 1e-9);
        for face in 0..input.faces.len() {
            if open[face] {
                continue;
            }
            let normal = input.faces[face].plane.normal;
            let origin = input.faces[face].plane.origin;
            let offset = (solution_point - origin).dot(normal);
            if offset > -thickness + offset_tolerance {
                return Err(AdvError::new(
                    codes::SHELL_THICKNESS,
                    format!(
                        "厚度 {thickness} 过大：顶点 {vertex_index} 的偏移点不在面 {face} 的偏移半空间内（偏移 {offset} > {}）",
                        -thickness
                    ),
                ));
            }
        }
        offset_points.push(solution_point);
    }

    // 3) 面片：保留面的原/偏移两张 + 开口边 rim。
    let mut faces: Vec<PlanarFace> = Vec::with_capacity(input.faces.len() * 2 + input.edges.len());
    let mut original_shell: Vec<(Vec<Point3>, PlaneSurface)> = Vec::new();
    let mut offset_shell: Vec<(Vec<Point3>, PlaneSurface)> = Vec::new();
    for (face_index, face) in input.faces.iter().enumerate() {
        if open[face_index] {
            continue;
        }
        // t>0：原表面在外、偏移面在内；t<0 反之。
        let (original_normal, offset_normal) = if thickness > 0.0 {
            (face.plane.normal, -face.plane.normal)
        } else {
            (-face.plane.normal, face.plane.normal)
        };
        let original: Vec<Point3> = face.segments.iter().map(|segment| segment.start).collect();
        original_shell.push((original.clone(), face.plane.clone()));
        faces.push(PlanarFace::new(
            PlaneSurface {
                origin: face.plane.origin,
                normal: original_normal,
                x_axis: face.plane.x_axis,
            },
            original,
        )?);
        let offset_polygon: Vec<Point3> = face
            .segments
            .iter()
            .map(|segment| offset_points[segment.start_vertex])
            .collect();
        // 厚度恰好压到偏移边界退化（例如单位盒向内 0.5：所有偏移点收缩到中心）
        // 时，偏移面已经没有面积。这属于**厚度**越界，不是平面环拓扑错误；
        // 必须在 `PlanarFace` 的去重/面积校验之前显式报 `shell.thickness`。
        let offset_area = planar_polygon_area(&offset_polygon, &face.plane);
        let degenerate_area_tolerance = (tolerance * tolerance).max(1e-24);
        if offset_area <= degenerate_area_tolerance {
            return Err(AdvError::new(
                codes::SHELL_THICKNESS,
                format!(
                    "厚度 {thickness} 使面 {face_index} 的偏移边界退化（面积 {offset_area} ≤ {degenerate_area_tolerance}）；请减小厚度"
                ),
            ));
        }
        offset_shell.push((offset_polygon.clone(), face.plane.clone()));
        faces.push(PlanarFace::new(
            PlaneSurface {
                origin: offset_polygon[0],
                normal: offset_normal,
                x_axis: face.plane.x_axis,
            },
            offset_polygon,
        )?);
    }
    // rim：开口面 O 与保留面 K 的公共边 → 四边形 [A1, A2, B2, B1]（在开口平面内）。
    for edge in &input.edges {
        let (first, second) = (edge.faces[0], edge.faces[1]);
        let open_face = match (open[first], open[second]) {
            (true, false) => first,
            (false, true) => second,
            (true, true) | (false, false) => continue,
        };
        let a1 = input.vertices[edge.start_vertex];
        let a2 = input.vertices[edge.end_vertex];
        let b1 = offset_points[edge.start_vertex];
        let b2 = offset_points[edge.end_vertex];
        if a1.distance_to(b1) <= tolerance || a2.distance_to(b2) <= tolerance {
            return Err(AdvError::new(
                codes::SHELL_THICKNESS,
                format!(
                    "边 ({}, {}) 的偏移点与外边界重合（厚度退化为 0）",
                    edge.start_vertex, edge.end_vertex
                ),
            ));
        }
        let plane = input.faces[open_face].plane.clone();
        faces.push(PlanarFace::new(plane, vec![a1, a2, b2, b1])?);
    }

    // 3b) 封闭抽壳：外/内两个壳都应闭合且体积关系正确（厚度不能翻转内腔）。
    if open_faces.is_empty() {
        let reference = bounding_center(&input.vertices);
        let volume_original = shell_volume(&original_shell, reference);
        let volume_offset = shell_volume(&offset_shell, reference);
        let valid = if thickness > 0.0 {
            volume_offset > 0.0 && volume_offset < volume_original
        } else {
            volume_original > 0.0 && volume_original < volume_offset
        };
        if !valid {
            return Err(AdvError::new(
                codes::SHELL_THICKNESS,
                format!(
                    "厚度 {thickness} 使内/外壳体积非法：原体积 {volume_original}，偏移体积 {volume_offset}（厚度过大导致内腔反转）"
                ),
            ));
        }
    }

    // 4) 装配 + 校验。
    let solid = PlanarSolid::new_with_tolerance(faces, tolerance)?;
    let material_volume = solid.volume();
    if material_volume <= 0.0 || !material_volume.is_finite() {
        return Err(AdvError::new(
            codes::SHELL_THICKNESS,
            format!("抽壳结果体积 {material_volume} 非正，厚度/开口非法"),
        ));
    }
    let brep = solid.to_brep_with_tolerance(tolerance)?;
    brep.validate().map_err(|errors| {
        AdvError::new(
            "shell.invalid-brep",
            format!("抽壳结果未通过 geom-core 校验：{errors}"),
        )
    })?;
    Ok(brep)
}

/// 3×3 线性方程组（高斯消元 + 部分主元）。
fn solve3(matrix: [[f64; 3]; 3], rhs: [f64; 3]) -> Option<[f64; 3]> {
    let mut augmented = [[0.0_f64; 4]; 3];
    for row in 0..3 {
        for column in 0..3 {
            augmented[row][column] = matrix[row][column];
        }
        augmented[row][3] = rhs[row];
    }
    for pivot in 0..3 {
        let mut best = pivot;
        for row in (pivot + 1)..3 {
            if augmented[row][pivot].abs() > augmented[best][pivot].abs() {
                best = row;
            }
        }
        let pivot_value = augmented[best][pivot];
        if pivot_value.abs() <= 1e-14 {
            return None;
        }
        augmented.swap(pivot, best);
        for row in (pivot + 1)..3 {
            let factor = augmented[row][pivot] / augmented[pivot][pivot];
            for column in pivot..4 {
                augmented[row][column] -= factor * augmented[pivot][column];
            }
        }
    }
    let mut solution = [0.0_f64; 3];
    for row in (0..3).rev() {
        let mut value = augmented[row][3];
        for column in (row + 1)..3 {
            value -= augmented[row][column] * solution[column];
        }
        solution[row] = value / augmented[row][row];
    }
    if solution.iter().any(|value| !value.is_finite()) {
        return None;
    }
    Some(solution)
}

/// 采样点包围盒中心（体积公式的参考点，减小大坐标消减误差）。
fn bounding_center(points: &[Point3]) -> Point3 {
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
    minimum + (maximum - minimum) * 0.5
}

/// 平面多边形面积（投影到 `plane` 的 `(xAxis, normal×xAxis)` 基后 shoelace）。
///
/// 只用于诊断偏移边界是否退化；输入点都应在 `plane` 上（偏移面与原面平行）。
fn planar_polygon_area(points: &[Point3], plane: &PlaneSurface) -> f64 {
    if points.len() < 3 {
        return 0.0;
    }
    let x_axis = plane.x_axis;
    let y_axis = plane.y_axis();
    let mut area = 0.0;
    for index in 0..points.len() {
        let next = (index + 1) % points.len();
        let current = points[index] - plane.origin;
        let following = points[next] - plane.origin;
        area += current.dot(x_axis) * following.dot(y_axis)
            - following.dot(x_axis) * current.dot(y_axis);
    }
    (0.5 * area).abs()
}

/// 一组「多边形 + 外法向平面」围成的闭合壳体积（散度定理）。
fn shell_volume(pieces: &[(Vec<Point3>, PlaneSurface)], reference: Point3) -> f64 {
    let mut total = 0.0;
    for (polygon, plane) in pieces {
        if polygon.len() < 3 {
            continue;
        }
        let mut uv: Vec<[f64; 2]> = polygon
            .iter()
            .map(|point| {
                let relative = *point - plane.origin;
                [relative.dot(plane.x_axis), relative.dot(plane.y_axis())]
            })
            .collect();
        let mut area = 0.0;
        for index in 0..uv.len() {
            let next = (index + 1) % uv.len();
            area += uv[index][0] * uv[next][1] - uv[next][0] * uv[index][1];
        }
        area *= 0.5;
        if area < 0.0 {
            uv.reverse();
            area = -area;
        }
        let height = (plane.origin - reference).dot(plane.normal);
        total += area * height / 3.0;
    }
    total
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{
        assert_close, assert_euler_solid, error_code, l_prism_brep, point, pyramid_brep,
        unit_box_brep,
    };
    use geom_core::curve::{Curve, PolylineCurve};
    use geom_core::math::Vec3;

    #[test]
    fn rejects_invalid_thickness_and_open_face_arguments() {
        let brep = unit_box_brep();
        for thickness in [0.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(
                error_code(shell_solid(&brep, thickness, &[])),
                codes::SHELL_THICKNESS
            );
        }
        assert_eq!(
            error_code(shell_solid(&brep, 2.0, &[])),
            codes::SHELL_THICKNESS
        );
        assert_eq!(
            error_code(shell_solid(&brep, -2.0, &[])),
            codes::SHELL_THICKNESS
        );
        let all: Vec<usize> = (0..brep.faces.len()).collect();
        assert_eq!(error_code(shell_solid(&brep, 0.1, &all)), "shell.open-face");
        assert_eq!(
            error_code(shell_solid(&brep, 0.1, &[brep.faces.len()])),
            "shell.open-face"
        );
        assert_eq!(
            error_code(shell_solid(&brep, 0.1, &[1, 1])),
            "shell.open-face"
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
            error_code(shell_solid(&extruded, 0.1, &[])),
            codes::BLEND_UNSUPPORTED
        );

        let concave = l_prism_brep();
        assert_eq!(
            error_code(shell_solid(&concave, 0.1, &[])),
            codes::BLEND_UNSUPPORTED
        );
    }

    #[test]
    fn rejects_four_face_vertex_by_residual_check() {
        // 四棱锥顶点处 4 个面相交：偏移平面一般不共点。
        let pyramid = pyramid_brep();
        let error = shell_solid(&pyramid, 0.1, &[]).unwrap_err();
        assert_eq!(error.code, codes::SHELL_UNSUPPORTED, "{error}");
        assert!(error.message.contains("残差"), "{error}");
    }

    #[test]
    fn adjacent_open_faces_leave_an_l_shaped_opening() {
        // 顶面 + 前面开口：内腔 [t,1−t] × [0,1−t] × [t,1]。
        let brep = unit_box_brep();
        let thickness = 0.1;
        let open = [1usize, 2usize];
        assert!(
            brep.faces[open[0]].surface != brep.faces[open[1]].surface,
            "两个开口面应是不同平面"
        );
        let result = shell_solid(&brep, thickness, &open).expect("相邻双开口抽壳应成功");
        assert_euler_solid(&result, 0);
        let cavity = (1.0 - 2.0 * thickness) * (1.0 - thickness) * (1.0 - thickness);
        let volume = geom_ops::solid_volume(&result, 1e-9).expect("体积");
        assert_close(volume, 1.0 - cavity, 1e-9, "相邻双开口抽壳体积");
    }

    #[test]
    fn opposite_open_faces_form_a_through_tube() {
        // 顶面 + 底面开口：内腔 [t,1−t]² × [0,1]，z 方向贯通。
        let brep = unit_box_brep();
        let thickness = 0.1;
        let result = shell_solid(&brep, thickness, &[0, 1]).expect("对向双开口抽壳应成功");
        assert_euler_solid(&result, 1);
        let cavity = (1.0 - 2.0 * thickness) * (1.0 - 2.0 * thickness);
        let volume = geom_ops::solid_volume(&result, 1e-9).expect("体积");
        assert_close(volume, 1.0 - cavity, 1e-9, "对向双开口抽壳体积");
    }

    #[test]
    fn thickness_boundary_rejects_degenerate_or_inverted_cavity() {
        let brep = unit_box_brep();
        // 0.49 < 0.5：内腔 [0.49,0.51]³ 仍有正体积。
        let result = shell_solid(&brep, 0.49, &[]).expect("接近半厚的抽壳仍应成功");
        assert_euler_solid(&result, 0);
        assert_eq!(result.shells.len(), 2);
        let volume = geom_ops::solid_volume(&result, 1e-9).expect("体积");
        assert_close(volume, 1.0 - 0.02_f64.powi(3), 1e-12, "薄壁抽壳体积");
        let area = geom_ops::solid_area(&result, 1e-9).expect("面积");
        assert_close(area, 6.0 + 6.0 * 0.02_f64.powi(2), 1e-12, "薄壁抽壳面积");

        // 0.5：偏移面退化（内腔面收缩成一点/线）。这属于厚度越界，错误码
        // 必须落在 `shell.thickness` 族，而不是平面环拓扑错误 `planar.loop`。
        assert_eq!(
            error_code(shell_solid(&brep, 0.5, &[])),
            codes::SHELL_THICKNESS
        );
        // 开口抽壳同样在偏移面退化时优先报 `shell.thickness`。
        assert_eq!(
            error_code(shell_solid(&brep, 0.5, &[0])),
            codes::SHELL_THICKNESS
        );
        // 0.51：内腔反转，由厚度检查拒绝。
        assert_eq!(
            error_code(shell_solid(&brep, 0.51, &[])),
            codes::SHELL_THICKNESS
        );
    }

    #[test]
    fn negative_thickness_offsets_outward_and_has_upper_bound() {
        let brep = unit_box_brep();
        let result = shell_solid(&brep, -0.1, &[]).expect("向外抽壳应成功");
        assert_euler_solid(&result, 0);
        assert_eq!(result.shells.len(), 2);
        let volume = geom_ops::solid_volume(&result, 1e-9).expect("体积");
        assert_close(volume, 1.2_f64.powi(3) - 1.0, 1e-9, "向外抽壳体积");
        let area = geom_ops::solid_area(&result, 1e-9).expect("面积");
        assert_close(area, 6.0 + 6.0 * 1.2_f64.powi(2), 1e-9, "向外抽壳面积");
        // 向外偏到模型尺度以外：厚度检查拒绝。
        assert_eq!(
            error_code(shell_solid(&brep, -2.0, &[])),
            codes::SHELL_THICKNESS
        );
    }

    #[test]
    fn solve3_handles_pivoting_singular_and_identity_systems() {
        assert_eq!(
            solve3(
                [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                [1.0, 2.0, 3.0]
            ),
            Some([1.0, 2.0, 3.0])
        );
        // 需要部分主元：第一行主元为 0。
        assert_eq!(
            solve3(
                [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
                [2.0, 1.0, 3.0]
            ),
            Some([1.0, 2.0, 3.0])
        );
        // 线性相关：无唯一解。
        assert_eq!(
            solve3(
                [[1.0, 2.0, 3.0], [2.0, 4.0, 6.0], [3.0, 6.0, 9.0]],
                [1.0, 2.0, 3.0]
            ),
            None
        );
        assert_eq!(
            solve3(
                [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
                [0.0; 3]
            ),
            None
        );
    }

    #[test]
    fn bounding_center_and_shell_volume_are_consistent() {
        let center = bounding_center(&[
            point(0.0, 0.0, 0.0),
            point(2.0, 4.0, 6.0),
            point(1.0, 1.0, 1.0),
        ]);
        assert_close(center.x, 1.0, 1e-12, "中心 x");
        assert_close(center.y, 2.0, 1e-12, "中心 y");
        assert_close(center.z, 3.0, 1e-12, "中心 z");
        assert_eq!(shell_volume(&[], Point3::ORIGIN), 0.0);
        // 单张 z=1 的正方形（法向 +Z，参考点原点）：面积 1 × 高 1 / 3。
        let plane = PlaneSurface {
            origin: point(0.0, 0.0, 1.0),
            normal: Vec3::Z,
            x_axis: Vec3::X,
        };
        let square = vec![
            point(0.0, 0.0, 1.0),
            point(0.0, 1.0, 1.0),
            point(1.0, 1.0, 1.0),
            point(1.0, 0.0, 1.0),
        ];
        assert_close(
            shell_volume(&[(square, plane)], Point3::ORIGIN),
            1.0 / 3.0,
            1e-12,
            "单面散度体积",
        );
    }
}
