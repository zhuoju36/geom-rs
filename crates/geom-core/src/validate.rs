//! Brep 一致性校验。
//!
//! 校验不 fail-fast：收集所有可定位的问题后一次返回。每条错误同时带
//! 稳定错误码与 JSON 路径（如 `faces[2].loops[0].trims[3]`）。
//!
//! M0 校验边界：
//! - 索引范围、NURBS 结点/控制点/权重数量与单调性、容差正数、面 loop 非空、
//!   outer 环唯一、环闭合（用 trim 端点或 clamped 3D 曲线端点）；
//! - **不做**曲面/曲线求值，因此不校验 trim 是否真的落在曲面上、环是否自交。

use std::collections::BTreeSet;

use crate::brep::{Brep, Face, Loop, LoopKind, Trim};
use crate::curve::Curve;
use crate::error::{ValidationError, ValidationErrors};
use crate::math::Point3;
use crate::surface::{NurbsSurface, Surface};
use crate::tolerance::is_positive_finite;

/// 校验整个 Brep。
pub fn validate_brep(brep: &Brep) -> Result<(), ValidationErrors> {
    let mut errors = Vec::new();
    validate_brep_into(brep, &mut errors);
    if errors.is_empty() {
        Ok(())
    } else {
        Err(ValidationErrors::new(errors))
    }
}

fn validate_brep_into(brep: &Brep, errors: &mut Vec<ValidationError>) {
    if !is_positive_finite(brep.tolerance) {
        push(
            errors,
            "tolerance.non-positive",
            "tolerance",
            format!("全局容差必须是有限正数，实际为 {}", brep.tolerance),
        );
    }

    for (index, surface) in brep.surfaces.iter().enumerate() {
        validate_surface(surface, &format!("surfaces[{index}]"), errors);
    }
    for (index, curve) in brep.curves.iter().enumerate() {
        validate_curve(curve, &format!("curves[{index}]"), errors);
    }
    for (index, trim) in brep.trims.iter().enumerate() {
        validate_trim(trim, &format!("trims[{index}]"), brep, errors);
    }
    for (index, loop_) in brep.loops.iter().enumerate() {
        validate_loop(loop_, &format!("loops[{index}]"), brep, errors);
    }
    for (index, face) in brep.faces.iter().enumerate() {
        validate_face(face, &format!("faces[{index}]"), brep, errors);
    }
    for (index, edge) in brep.edges.iter().enumerate() {
        let path = format!("edges[{index}]");
        check_index(
            edge.curve,
            brep.curves.len(),
            &format!("{path}.curve"),
            "curve",
            errors,
        );
        if let Some(vertex) = edge.vertex_start {
            check_index(
                vertex,
                brep.vertices.len(),
                &format!("{path}.vertexStart"),
                "vertex",
                errors,
            );
        }
        if let Some(vertex) = edge.vertex_end {
            check_index(
                vertex,
                brep.vertices.len(),
                &format!("{path}.vertexEnd"),
                "vertex",
                errors,
            );
        }
        if !is_positive_finite(edge.tolerance) {
            push(
                errors,
                "tolerance.non-positive",
                format!("{path}.tolerance"),
                format!("边容差必须是有限正数，实际为 {}", edge.tolerance),
            );
        }
    }
    for (index, vertex) in brep.vertices.iter().enumerate() {
        let path = format!("vertices[{index}]");
        if !vertex.point.is_finite() {
            push(
                errors,
                "value.non-finite",
                format!("{path}.point"),
                "顶点坐标必须是有限数",
            );
        }
        if !is_positive_finite(vertex.tolerance) {
            push(
                errors,
                "tolerance.non-positive",
                format!("{path}.tolerance"),
                format!("顶点容差必须是有限正数，实际为 {}", vertex.tolerance),
            );
        }
    }

    validate_loops_closed(brep, errors);
}

fn push(
    errors: &mut Vec<ValidationError>,
    code: &'static str,
    path: impl Into<String>,
    message: impl Into<String>,
) {
    errors.push(ValidationError::new(code, path, message));
}

fn check_index(
    index: usize,
    length: usize,
    path: &str,
    what: &str,
    errors: &mut Vec<ValidationError>,
) -> bool {
    if index < length {
        true
    } else {
        push(
            errors,
            "index.out-of-range",
            path,
            format!("{what} 索引 {index} 越界（表长度 {length}）"),
        );
        false
    }
}

fn validate_finite_point(point: Point3, path: &str, what: &str, errors: &mut Vec<ValidationError>) {
    if !point.is_finite() {
        push(
            errors,
            "value.non-finite",
            path,
            format!("{what} 坐标必须是有限数，实际为 {point}"),
        );
    }
}

fn validate_nonzero_vector(
    vector: crate::math::Vec3,
    path: &str,
    what: &str,
    errors: &mut Vec<ValidationError>,
) {
    if !vector.is_finite() {
        push(
            errors,
            "value.non-finite",
            path,
            format!("{what} 分量必须是有限数，实际为 {vector}"),
        );
    } else if vector.length() <= 0.0 {
        push(
            errors,
            "vector.zero-length",
            path,
            format!("{what} 不能是零向量"),
        );
    }
}

fn validate_curve(curve: &Curve, path: &str, errors: &mut Vec<ValidationError>) {
    match curve {
        Curve::Line(line) => {
            validate_finite_point(line.start, &format!("{path}.start"), "起点", errors);
            validate_finite_point(line.end, &format!("{path}.end"), "终点", errors);
            if line.start.is_finite() && line.end.is_finite() && line.start == line.end {
                push(errors, "curve.degenerate", path, "直线起点与终点重合");
            }
        }
        Curve::Arc(arc) => {
            validate_finite_point(arc.center, &format!("{path}.center"), "圆心", errors);
            if !is_positive_finite(arc.radius) {
                push(
                    errors,
                    "radius.non-positive",
                    format!("{path}.radius"),
                    format!("圆弧半径必须是有限正数，实际为 {}", arc.radius),
                );
            }
            validate_nonzero_vector(arc.normal, &format!("{path}.normal"), "圆弧法向", errors);
            validate_nonzero_vector(arc.x_axis, &format!("{path}.xAxis"), "圆弧 x 轴", errors);
            if !arc.start_angle.is_finite() || !arc.end_angle.is_finite() {
                push(
                    errors,
                    "value.non-finite",
                    format!("{path}.startAngle"),
                    "圆弧角度必须是有限数",
                );
            }
        }
        Curve::Polyline(polyline) => {
            if polyline.points.len() < 2 {
                push(
                    errors,
                    "curve.control-points",
                    format!("{path}.points"),
                    format!("折线至少需要 2 个点，实际为 {}", polyline.points.len()),
                );
            }
            for (index, point) in polyline.points.iter().enumerate() {
                validate_finite_point(*point, &format!("{path}.points[{index}]"), "折线点", errors);
            }
        }
        Curve::Nurbs(nurbs) => validate_nurbs_curve(nurbs, path, errors),
    }
}

fn validate_nurbs_curve(
    nurbs: &crate::curve::NurbsCurve,
    path: &str,
    errors: &mut Vec<ValidationError>,
) {
    let control_count = nurbs.control_points.len();
    if nurbs.degree == 0 {
        push(
            errors,
            "nurbs.degree",
            format!("{path}.degree"),
            "NURBS 曲线次数必须 >= 1",
        );
    }
    if control_count < nurbs.degree + 1 {
        push(
            errors,
            "nurbs.degree",
            path,
            format!(
                "NURBS 曲线控制点数 {control_count} 小于 degree + 1 = {}",
                nurbs.degree + 1
            ),
        );
    }

    let expected = control_count.saturating_add(nurbs.degree).saturating_add(1);
    if nurbs.knots.len() != expected {
        push(
            errors,
            "nurbs.knot-count",
            format!("{path}.knots"),
            format!(
                "结点数 {} 不等于 n + p + 1 = {expected}（n = 控制点数 {control_count}，p = {}）",
                nurbs.knots.len(),
                nurbs.degree
            ),
        );
    }
    validate_knots(&nurbs.knots, &format!("{path}.knots"), errors);

    for (index, point) in nurbs.control_points.iter().enumerate() {
        validate_finite_point(
            *point,
            &format!("{path}.controlPoints[{index}]"),
            "NURBS 控制点",
            errors,
        );
    }

    if nurbs.rational {
        if nurbs.weights.len() != control_count {
            push(
                errors,
                "nurbs.weights",
                format!("{path}.weights"),
                format!(
                    "权重数 {} 与有理曲线控制点数 {control_count} 不一致",
                    nurbs.weights.len()
                ),
            );
        }
        validate_weights(&nurbs.weights, &format!("{path}.weights"), errors);
    } else if !nurbs.weights.is_empty() {
        push(
            errors,
            "nurbs.weights-unexpected",
            format!("{path}.weights"),
            "非有理曲线不应带权重（请同时把 rational 置为 true）",
        );
    }
}

fn validate_nurbs_surface(nurbs: &NurbsSurface, path: &str, errors: &mut Vec<ValidationError>) {
    let rows = nurbs.control_points.len();
    let columns = nurbs.control_points.first().map_or(0, Vec::len);
    if rows == 0 || columns == 0 {
        push(
            errors,
            "nurbs.control-points",
            format!("{path}.controlPoints"),
            "NURBS 曲面控制点网格不能为空",
        );
        return;
    }
    for (row, points) in nurbs.control_points.iter().enumerate() {
        if points.len() != columns {
            push(
                errors,
                "nurbs.control-points",
                format!("{path}.controlPoints[{row}]"),
                format!(
                    "控制点网格不是矩形：第 {row} 行有 {} 个点，期望 {columns}",
                    points.len()
                ),
            );
        }
        for (column, point) in points.iter().enumerate() {
            validate_finite_point(
                *point,
                &format!("{path}.controlPoints[{row}][{column}]"),
                "NURBS 控制点",
                errors,
            );
        }
    }

    if nurbs.degree_u == 0 || nurbs.degree_v == 0 {
        push(
            errors,
            "nurbs.degree",
            format!("{path}.degreeU"),
            "NURBS 曲面 u/v 次数都必须 >= 1",
        );
    }
    if rows < nurbs.degree_u + 1 {
        push(
            errors,
            "nurbs.degree",
            path,
            format!(
                "u 向控制点数 {rows} 小于 degreeU + 1 = {}",
                nurbs.degree_u + 1
            ),
        );
    }
    if columns < nurbs.degree_v + 1 {
        push(
            errors,
            "nurbs.degree",
            path,
            format!(
                "v 向控制点数 {columns} 小于 degreeV + 1 = {}",
                nurbs.degree_v + 1
            ),
        );
    }

    let expected_u = rows.saturating_add(nurbs.degree_u).saturating_add(1);
    if nurbs.knots_u.len() != expected_u {
        push(
            errors,
            "nurbs.knot-count",
            format!("{path}.knotsU"),
            format!(
                "u 向结点数 {} 不等于 nU + pU + 1 = {expected_u}（nU = 控制点行数 {rows}）",
                nurbs.knots_u.len()
            ),
        );
    }
    validate_knots(&nurbs.knots_u, &format!("{path}.knotsU"), errors);

    let expected_v = columns.saturating_add(nurbs.degree_v).saturating_add(1);
    if nurbs.knots_v.len() != expected_v {
        push(
            errors,
            "nurbs.knot-count",
            format!("{path}.knotsV"),
            format!(
                "v 向结点数 {} 不等于 nV + pV + 1 = {expected_v}（nV = 控制点列数 {columns}）",
                nurbs.knots_v.len()
            ),
        );
    }
    validate_knots(&nurbs.knots_v, &format!("{path}.knotsV"), errors);

    if nurbs.rational {
        if nurbs.weights.len() != rows
            || nurbs
                .weights
                .iter()
                .any(|row_weights| row_weights.len() != columns)
        {
            push(
                errors,
                "nurbs.weights",
                format!("{path}.weights"),
                format!("权重网格必须与 {rows}×{columns} 控制点网格同形"),
            );
        }
        for (row, row_weights) in nurbs.weights.iter().enumerate() {
            validate_weights(row_weights, &format!("{path}.weights[{row}]"), errors);
        }
    } else if !nurbs.weights.is_empty() {
        push(
            errors,
            "nurbs.weights-unexpected",
            format!("{path}.weights"),
            "非有理曲面不应带权重（请同时把 rational 置为 true）",
        );
    }
}

fn validate_knots(knots: &[f64], path: &str, errors: &mut Vec<ValidationError>) {
    for (index, value) in knots.iter().enumerate() {
        if !value.is_finite() {
            push(
                errors,
                "value.non-finite",
                format!("{path}[{index}]"),
                format!("结点必须是有限数，实际为 {value}"),
            );
        }
    }
    if let Some(index) = knots.windows(2).position(|pair| pair[0] > pair[1]) {
        push(
            errors,
            "nurbs.knot-order",
            format!("{path}[{index}]"),
            format!(
                "结点向量必须单调不减：U[{}] = {} > U[{}] = {}",
                index,
                knots[index],
                index + 1,
                knots[index + 1]
            ),
        );
    }
}

fn validate_weights(weights: &[f64], path: &str, errors: &mut Vec<ValidationError>) {
    for (index, weight) in weights.iter().enumerate() {
        if !is_positive_finite(*weight) {
            push(
                errors,
                "nurbs.weights",
                format!("{path}[{index}]"),
                format!("权重必须是有限正数，实际为 {weight}"),
            );
        }
    }
}

fn validate_surface(surface: &Surface, path: &str, errors: &mut Vec<ValidationError>) {
    match surface {
        Surface::Plane(plane) => {
            validate_finite_point(plane.origin, &format!("{path}.origin"), "平面原点", errors);
            validate_nonzero_vector(plane.normal, &format!("{path}.normal"), "平面法向", errors);
            validate_nonzero_vector(plane.x_axis, &format!("{path}.xAxis"), "平面 x 轴", errors);
        }
        Surface::Cylinder(cylinder) => {
            validate_finite_point(
                cylinder.origin,
                &format!("{path}.origin"),
                "圆柱轴点",
                errors,
            );
            validate_nonzero_vector(cylinder.axis, &format!("{path}.axis"), "圆柱轴", errors);
            validate_nonzero_vector(
                cylinder.x_axis,
                &format!("{path}.xAxis"),
                "圆柱 x 轴",
                errors,
            );
            if !is_positive_finite(cylinder.radius) {
                push(
                    errors,
                    "radius.non-positive",
                    format!("{path}.radius"),
                    format!("圆柱半径必须是有限正数，实际为 {}", cylinder.radius),
                );
            }
        }
        Surface::Cone(cone) => {
            validate_finite_point(cone.apex, &format!("{path}.apex"), "圆锥顶点", errors);
            validate_nonzero_vector(cone.axis, &format!("{path}.axis"), "圆锥轴", errors);
            validate_nonzero_vector(cone.x_axis, &format!("{path}.xAxis"), "圆锥 x 轴", errors);
            if !cone.half_angle.is_finite()
                || cone.half_angle <= 0.0
                || cone.half_angle >= std::f64::consts::FRAC_PI_2
            {
                push(
                    errors,
                    "angle.out-of-range",
                    format!("{path}.halfAngle"),
                    format!(
                        "圆锥半顶角必须在 (0, π/2) 弧度内，实际为 {}",
                        cone.half_angle
                    ),
                );
            }
        }
        Surface::Sphere(sphere) => {
            validate_finite_point(sphere.center, &format!("{path}.center"), "球心", errors);
            if !is_positive_finite(sphere.radius) {
                push(
                    errors,
                    "radius.non-positive",
                    format!("{path}.radius"),
                    format!("球半径必须是有限正数，实际为 {}", sphere.radius),
                );
            }
        }
        Surface::Torus(torus) => {
            validate_finite_point(torus.center, &format!("{path}.center"), "圆环中心", errors);
            validate_nonzero_vector(torus.axis, &format!("{path}.axis"), "圆环轴", errors);
            validate_nonzero_vector(torus.x_axis, &format!("{path}.xAxis"), "圆环 x 轴", errors);
            if !is_positive_finite(torus.major_radius) {
                push(
                    errors,
                    "radius.non-positive",
                    format!("{path}.majorRadius"),
                    format!("圆环主半径必须是有限正数，实际为 {}", torus.major_radius),
                );
            }
            if !is_positive_finite(torus.minor_radius) {
                push(
                    errors,
                    "radius.non-positive",
                    format!("{path}.minorRadius"),
                    format!("圆环管半径必须是有限正数，实际为 {}", torus.minor_radius),
                );
            }
        }
        Surface::Nurbs(nurbs) => validate_nurbs_surface(nurbs, path, errors),
        Surface::Revolution(revolution) => {
            validate_curve(&revolution.curve, &format!("{path}.curve"), errors);
            validate_nonzero_vector(
                revolution.axis_direction,
                &format!("{path}.axisDirection"),
                "旋转轴方向",
                errors,
            );
            validate_finite_point(
                revolution.axis_origin,
                &format!("{path}.axisOrigin"),
                "旋转轴起点",
                errors,
            );
        }
        Surface::Extrusion(extrusion) => {
            validate_curve(&extrusion.profile, &format!("{path}.profile"), errors);
            validate_nonzero_vector(
                extrusion.vector,
                &format!("{path}.vector"),
                "拉伸向量",
                errors,
            );
        }
    }
}

fn validate_trim(trim: &Trim, path: &str, brep: &Brep, errors: &mut Vec<ValidationError>) {
    let mut has_curve = false;
    if let Some(index) = trim.curve_2d {
        check_index(
            index,
            brep.curves.len(),
            &format!("{path}.curve2d"),
            "curve",
            errors,
        );
        has_curve = true;
    }
    if let Some(index) = trim.curve_3d {
        check_index(
            index,
            brep.curves.len(),
            &format!("{path}.curve3d"),
            "curve",
            errors,
        );
        has_curve = true;
    }
    if let Some(index) = trim.edge {
        check_index(
            index,
            brep.edges.len(),
            &format!("{path}.edge"),
            "edge",
            errors,
        );
        has_curve = true;
    }
    if !has_curve {
        push(
            errors,
            "trim.no-curve",
            path,
            "trim 至少需要 curve2d / curve3d / edge 之一",
        );
    }
    if !is_positive_finite(trim.tolerance) {
        push(
            errors,
            "tolerance.non-positive",
            format!("{path}.tolerance"),
            format!("trim 容差必须是有限正数，实际为 {}", trim.tolerance),
        );
    }
    if let Some(start) = trim.start {
        validate_finite_point(start, &format!("{path}.start"), "trim 起点", errors);
    }
    if let Some(end) = trim.end {
        validate_finite_point(end, &format!("{path}.end"), "trim 终点", errors);
    }
}

fn validate_loop(loop_: &Loop, path: &str, brep: &Brep, errors: &mut Vec<ValidationError>) {
    if loop_.trims.is_empty() {
        push(
            errors,
            "loop.empty",
            format!("{path}.trims"),
            "环至少需要 1 条 trim",
        );
    }
    let mut seen = BTreeSet::new();
    for (index, trim) in loop_.trims.iter().enumerate() {
        check_index(
            *trim,
            brep.trims.len(),
            &format!("{path}.trims[{index}]"),
            "trim",
            errors,
        );
        if !seen.insert(*trim) {
            push(
                errors,
                "loop.duplicate-trim",
                format!("{path}.trims[{index}]"),
                format!("同一环重复引用了 trim {trim}"),
            );
        }
    }
}

fn validate_face(face: &Face, path: &str, brep: &Brep, errors: &mut Vec<ValidationError>) {
    check_index(
        face.surface,
        brep.surfaces.len(),
        &format!("{path}.surface"),
        "surface",
        errors,
    );
    if face.loops.is_empty() {
        push(
            errors,
            "face.no-loops",
            format!("{path}.loops"),
            "面至少需要 1 个环",
        );
        return;
    }
    let mut outer_count = 0;
    for (index, loop_index) in face.loops.iter().enumerate() {
        if check_index(
            *loop_index,
            brep.loops.len(),
            &format!("{path}.loops[{index}]"),
            "loop",
            errors,
        ) && brep.loops[*loop_index].kind == LoopKind::Outer
        {
            outer_count += 1;
        }
    }
    if outer_count != 1 {
        push(
            errors,
            "face.outer-loop-count",
            format!("{path}.loops"),
            format!("面必须恰好有 1 个 outer 环，实际为 {outer_count}"),
        );
    }
}

/// 环闭合校验：上一条 trim 的终点与下一条 trim 的起点距离不得超过容差。
///
/// 端点来源：`trim.start/end`（3dm sidecar 提供）优先；否则用 clamped 3D 曲线的
/// 首末控制点。无法确定端点（非 clamped 曲线且无 sidecar 端点）时跳过该对，
/// 对应 M0 “不求值” 的边界。
fn validate_loops_closed(brep: &Brep, errors: &mut Vec<ValidationError>) {
    for (face_index, face) in brep.faces.iter().enumerate() {
        for (local_loop_index, loop_index) in face.loops.iter().enumerate() {
            let Some(loop_) = brep.loops.get(*loop_index) else {
                continue;
            };
            let trim_count = loop_.trims.len();
            if trim_count == 0 {
                continue;
            }
            for (trim_position, trim_index) in loop_.trims.iter().enumerate() {
                let Some(trim) = brep.trims.get(*trim_index) else {
                    continue;
                };
                let next_index = loop_.trims[(trim_position + 1) % trim_count];
                let Some(next_trim) = brep.trims.get(next_index) else {
                    continue;
                };
                let (Some(end), Some(start)) = (
                    brep.trim_end_point(*trim_index),
                    brep.trim_start_point(next_index),
                ) else {
                    continue;
                };
                let tolerance = brep.tolerance.max(trim.tolerance).max(next_trim.tolerance);
                let gap = end.distance_to(start);
                if gap.is_finite() && gap > tolerance {
                    push(
                        errors,
                        "loop.not-closed",
                        format!(
                            "faces[{face_index}].loops[{local_loop_index}].trims[{trim_position}]"
                        ),
                        format!(
                            "trim {trim_index} 终点与下一条 trim {next_index} 起点相距 {gap}，超过容差 {tolerance}"
                        ),
                    );
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::brep::{Face, Loop, LoopKind, Trim, Vertex};
    use crate::curve::{Curve, LineCurve};
    use crate::math::Vec3;
    use crate::surface::{PlaneSurface, Surface};

    fn plane() -> Surface {
        Surface::Plane(PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        })
    }

    fn square_brep() -> Brep {
        // 一个平面 + 一个由 4 条直线 trim 组成的闭合 loop。
        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ];
        let mut brep = Brep::new(1e-6);
        brep.surfaces.push(plane());
        for (index, corner) in corners.iter().enumerate() {
            let next = corners[(index + 1) % 4];
            brep.curves.push(Curve::Line(LineCurve {
                reversed: false,
                start: *corner,
                end: next,
            }));
            brep.trims.push(Trim {
                curve_2d: None,
                curve_3d: Some(index),
                edge: None,
                reversed: false,
                tolerance: 1e-6,
                start: Some(*corner),
                end: Some(next),
            });
        }
        brep.loops.push(Loop {
            kind: LoopKind::Outer,
            trims: vec![0, 1, 2, 3],
        });
        brep.faces.push(Face {
            surface: 0,
            loops: vec![0],
            reversed: false,
        });
        brep
    }

    #[test]
    fn valid_square_passes() {
        assert!(square_brep().validate().is_ok());
    }

    #[test]
    fn knot_count_mismatch_is_reported_with_path() {
        let mut brep = square_brep();
        brep.curves.push(Curve::Nurbs(crate::curve::NurbsCurve {
            reversed: false,
            degree: 2,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)],
            weights: Vec::new(),
            rational: false,
            closed: false,
            periodic: false,
        }));
        let errors = brep.validate().unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "nurbs.knot-count" && error.path == "curves[4].knots"));
    }

    #[test]
    fn broken_loop_reports_face_path() {
        let mut brep = square_brep();
        // 把第 2 段线的起点挪开，制造闭合缺口。
        brep.trims[2].start = Some(Point3::new(1.5, 1.0, 0.0));
        let errors = brep.validate().unwrap_err();
        let closure: Vec<_> = errors
            .as_slice()
            .iter()
            .filter(|error| error.code == "loop.not-closed")
            .collect();
        assert!(!closure.is_empty());
        assert!(closure[0].path.starts_with("faces[0].loops[0].trims["));
    }

    #[test]
    fn missing_outer_loop_is_rejected() {
        let mut brep = square_brep();
        brep.loops[0].kind = LoopKind::Inner;
        let errors = brep.validate().unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "face.outer-loop-count"));
    }

    #[test]
    fn bad_index_is_rejected() {
        let mut brep = square_brep();
        brep.faces[0].surface = 99;
        let errors = brep.validate().unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "index.out-of-range" && error.path == "faces[0].surface"));
    }

    #[test]
    fn non_positive_tolerances_are_rejected() {
        let mut brep = square_brep();
        brep.tolerance = 0.0;
        brep.vertices.push(Vertex {
            point: Point3::ORIGIN,
            tolerance: -1.0,
        });
        let errors = brep.validate().unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "tolerance.non-positive" && error.path == "tolerance"));
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "tolerance.non-positive"
                && error.path == "vertices[0].tolerance"));
    }
}
