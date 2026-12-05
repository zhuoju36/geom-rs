//! 曲面求值/偏导/法向/面积，覆盖 NURBS 与解析曲面。
//!
//! - NURBS 曲面：de Boor 张量积 + 有理商法则；u/v 周期按 `periodicU/V` 平移。
//! - 解析曲面（`plane/cylinder/cone/sphere/torus/revolution/extrusion`）：
//!   按 OpenNURBS 的参数域约定给出一致的 `(u, v)` 参数化，三角化裁剪直接用
//!   2D pcurve 的 `(u, v)`。
//! - 面积：在参数域上对 `|S_u × S_v|` 做自适应 Gauss 积分；裁剪区域由调用方
//!   给参数矩形（M2-A 不在这里做环内判定）。

use std::f64::consts::{FRAC_PI_2, TAU};

use geom_core::curve::Curve;
use geom_core::math::{Point3, Vec3};
use geom_core::surface::{NurbsSurface, Surface};

use crate::basis::{basis_derivatives, basis_functions, find_span, nonzero_spans};
use crate::curve::{curve_domain, derivatives as nurbs_curve_derivatives, evaluate};
use crate::error::{NurbsError, NurbsResult};
use crate::gauss::{gauss_legendre, integrate};

/// 曲面点及 u/v 一阶偏导。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SurfacePartials {
    pub point: Point3,
    pub du: Vec3,
    pub dv: Vec3,
}

/// 曲面的自然参数域；无界方向返回 `None`。
pub fn surface_domain(surface: &Surface) -> Option<([f64; 2], [f64; 2])> {
    match surface {
        Surface::Plane(_) => None,
        Surface::Cylinder(_) => Some(([0.0, TAU], [f64::NEG_INFINITY, f64::INFINITY])),
        Surface::Cone(_) => Some(([0.0, TAU], [f64::NEG_INFINITY, f64::INFINITY])),
        Surface::Sphere(_) => Some(([0.0, TAU], [-FRAC_PI_2, FRAC_PI_2])),
        Surface::Torus(_) => Some(([0.0, TAU], [0.0, TAU])),
        Surface::Nurbs(nurbs) => Some((
            [
                *nurbs.knots_u.get(nurbs.degree_u)?,
                *nurbs.knots_u.get(nurbs.control_points.len())?,
            ],
            [
                *nurbs.knots_v.get(nurbs.degree_v)?,
                *nurbs
                    .knots_v
                    .get(nurbs.control_points.first().map_or(0, Vec::len))?,
            ],
        )),
        Surface::Revolution(revolution) => Some((
            [0.0, TAU],
            curve_any_domain(&revolution.curve).unwrap_or([0.0, 1.0]),
        )),
        Surface::Extrusion(extrusion) => Some((
            [f64::NEG_INFINITY, f64::INFINITY],
            curve_any_domain(&extrusion.profile).unwrap_or([0.0, 1.0]),
        )),
    }
}

/// 曲面 u/v 是否周期。
pub fn is_periodic(surface: &Surface) -> (bool, bool) {
    match surface {
        Surface::Plane(_) => (false, false),
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) => (true, false),
        Surface::Torus(_) => (true, true),
        Surface::Nurbs(nurbs) => (nurbs.periodic_u, nurbs.periodic_v),
        Surface::Revolution(_) => (true, false),
        Surface::Extrusion(_) => (false, false),
    }
}

fn wrap_or_clamp(value: f64, range: [f64; 2], periodic: bool) -> f64 {
    if !range[0].is_finite() || !range[1].is_finite() {
        return value;
    }
    if periodic {
        let period = range[1] - range[0];
        if period > 0.0 {
            return range[0] + (value - range[0]).rem_euclid(period);
        }
    }
    value.clamp(range[0], range[1])
}

/// 把 `(u, v)` 规整到曲面参数域（周期方向取模、非周期方向夹取）。
pub fn normalize_parameters(surface: &Surface, u: f64, v: f64) -> (f64, f64) {
    let (periodic_u, periodic_v) = is_periodic(surface);
    let domain = surface_domain(surface);
    let u = domain.map_or(u, |range| wrap_or_clamp(u, range.0, periodic_u));
    let v = domain.map_or(v, |range| wrap_or_clamp(v, range.1, periodic_v));
    (u, v)
}

/// 曲面求值。
pub fn evaluate_surface(surface: &Surface, u: f64, v: f64) -> NurbsResult<Point3> {
    if !u.is_finite() || !v.is_finite() {
        return Err(NurbsError::new(
            "surface.parameters",
            "曲面参数必须是有限数",
        ));
    }
    let (u, v) = normalize_parameters(surface, u, v);
    match surface {
        Surface::Plane(plane) => Ok(plane.point_at(u, v)),
        Surface::Cylinder(cylinder) => {
            let axis = unit(cylinder.axis, "cylinder.axis")?;
            let x_axis = unit(cylinder.x_axis, "cylinder.xAxis")?;
            let y_axis = axis.cross(x_axis);
            Ok(cylinder.origin
                + x_axis * (cylinder.radius * u.cos())
                + y_axis * (cylinder.radius * u.sin())
                + axis * v)
        }
        Surface::Cone(cone) => {
            let axis = unit(cone.axis, "cone.axis")?;
            let x_axis = unit(cone.x_axis, "cone.xAxis")?;
            let y_axis = axis.cross(x_axis);
            let radial = x_axis * u.cos() + y_axis * u.sin();
            Ok(cone.apex + axis * v + radial * (v * cone.half_angle.tan()))
        }
        Surface::Sphere(sphere) => Ok(sphere.center
            + Vec3::new(
                sphere.radius * v.cos() * u.cos(),
                sphere.radius * v.cos() * u.sin(),
                sphere.radius * v.sin(),
            )),
        Surface::Torus(torus) => {
            let axis = unit(torus.axis, "torus.axis")?;
            let x_axis = unit(torus.x_axis, "torus.xAxis")?;
            let y_axis = axis.cross(x_axis);
            let radial = x_axis * u.cos() + y_axis * u.sin();
            Ok(torus.center
                + radial * (torus.major_radius + torus.minor_radius * v.cos())
                + axis * (torus.minor_radius * v.sin()))
        }
        Surface::Nurbs(nurbs) => nurbs_surface_evaluate(nurbs, u, v),
        Surface::Revolution(revolution) => {
            let axis = unit(revolution.axis_direction, "revolution.axisDirection")?;
            let profile = evaluate_curve_any(&revolution.curve, v)?;
            let rotated = rotate_around_axis(profile - revolution.axis_origin, axis, u);
            Ok(revolution.axis_origin + rotated)
        }
        Surface::Extrusion(extrusion) => {
            let point = evaluate_curve_any(&extrusion.profile, v)?;
            Ok(point + extrusion.vector * u)
        }
    }
}

/// 曲面一阶偏导。
pub fn surface_derivatives(surface: &Surface, u: f64, v: f64) -> NurbsResult<SurfacePartials> {
    if !u.is_finite() || !v.is_finite() {
        return Err(NurbsError::new(
            "surface.parameters",
            "曲面参数必须是有限数",
        ));
    }
    let (u, v) = normalize_parameters(surface, u, v);
    match surface {
        Surface::Plane(plane) => Ok(SurfacePartials {
            point: plane.point_at(u, v),
            du: plane.x_axis,
            dv: plane.y_axis(),
        }),
        Surface::Cylinder(cylinder) => {
            let axis = unit(cylinder.axis, "cylinder.axis")?;
            let x_axis = unit(cylinder.x_axis, "cylinder.xAxis")?;
            let y_axis = axis.cross(x_axis);
            Ok(SurfacePartials {
                point: cylinder.origin
                    + x_axis * (cylinder.radius * u.cos())
                    + y_axis * (cylinder.radius * u.sin())
                    + axis * v,
                du: (x_axis * (-u.sin()) + y_axis * u.cos()) * cylinder.radius,
                dv: axis,
            })
        }
        Surface::Cone(cone) => {
            let axis = unit(cone.axis, "cone.axis")?;
            let x_axis = unit(cone.x_axis, "cone.xAxis")?;
            let y_axis = axis.cross(x_axis);
            let radial = x_axis * u.cos() + y_axis * u.sin();
            let radial_derivative = x_axis * (-u.sin()) + y_axis * u.cos();
            let tangent = cone.half_angle.tan();
            Ok(SurfacePartials {
                point: cone.apex + axis * v + radial * (v * tangent),
                du: radial_derivative * (v * tangent),
                dv: axis + radial * tangent,
            })
        }
        Surface::Sphere(sphere) => {
            let radial = Vec3::new(u.cos(), u.sin(), 0.0);
            let radial_derivative = Vec3::new(-u.sin(), u.cos(), 0.0);
            Ok(SurfacePartials {
                point: sphere.center
                    + radial * (sphere.radius * v.cos())
                    + Vec3::Z * (sphere.radius * v.sin()),
                du: radial_derivative * (sphere.radius * v.cos()),
                dv: radial * (-sphere.radius * v.sin()) + Vec3::Z * (sphere.radius * v.cos()),
            })
        }
        Surface::Torus(torus) => {
            let axis = unit(torus.axis, "torus.axis")?;
            let x_axis = unit(torus.x_axis, "torus.xAxis")?;
            let y_axis = axis.cross(x_axis);
            let radial = x_axis * u.cos() + y_axis * u.sin();
            let radial_derivative = x_axis * (-u.sin()) + y_axis * u.cos();
            let ring = torus.major_radius + torus.minor_radius * v.cos();
            Ok(SurfacePartials {
                point: torus.center + radial * ring + axis * (torus.minor_radius * v.sin()),
                du: radial_derivative * ring,
                dv: radial * (-torus.minor_radius * v.sin())
                    + axis * (torus.minor_radius * v.cos()),
            })
        }
        Surface::Nurbs(nurbs) => nurbs_surface_partials(nurbs, u, v),
        Surface::Revolution(revolution) => {
            let axis = unit(revolution.axis_direction, "revolution.axisDirection")?;
            let profile_parameter = v;
            let profile = evaluate_curve_any(&revolution.curve, profile_parameter)?;
            let profile_derivative = derivative_curve_any(&revolution.curve, profile_parameter)?;
            let relative = profile - revolution.axis_origin;
            let rotated = rotate_around_axis(relative, axis, u);
            let rotated_derivative = rotate_around_axis(profile_derivative, axis, u);
            Ok(SurfacePartials {
                point: revolution.axis_origin + rotated,
                du: axis.cross(rotated),
                dv: rotated_derivative,
            })
        }
        Surface::Extrusion(extrusion) => {
            let profile = evaluate_curve_any(&extrusion.profile, v)?;
            Ok(SurfacePartials {
                point: profile + extrusion.vector * u,
                du: extrusion.vector,
                dv: derivative_curve_any(&extrusion.profile, v)?,
            })
        }
    }
}

/// 单位法向；参数处退化（`S_u × S_v = 0`）时返回 `None`。
pub fn surface_normal(surface: &Surface, u: f64, v: f64) -> NurbsResult<Option<Vec3>> {
    let partials = surface_derivatives(surface, u, v)?;
    Ok(partials.du.cross(partials.dv).normalized())
}

fn unit(vector: Vec3, name: &'static str) -> NurbsResult<Vec3> {
    vector
        .normalized()
        .ok_or_else(|| NurbsError::new("surface.axis", format!("{name} 不能是零向量或非有限值")))
}

fn rotate_around_axis(vector: Vec3, axis: Vec3, angle: f64) -> Vec3 {
    let cosine = angle.cos();
    let sine = angle.sin();
    vector * cosine + axis.cross(vector) * sine + axis * (axis.dot(vector) * (1.0 - cosine))
}

/* ───────────────────────── NURBS 曲面 ───────────────────────── */

fn validate_nurbs_surface(nurbs: &NurbsSurface) -> NurbsResult<()> {
    let rows = nurbs.control_points.len();
    let columns = nurbs.control_points.first().map_or(0, Vec::len);
    if rows == 0 || columns == 0 {
        return Err(NurbsError::new(
            "surface.control-points",
            "NURBS 曲面控制点网格不能为空",
        ));
    }
    if nurbs.control_points.iter().any(|row| row.len() != columns) {
        return Err(NurbsError::new(
            "surface.control-points",
            "NURBS 曲面控制点网格不是矩形",
        ));
    }
    if nurbs.degree_u == 0 || nurbs.degree_v == 0 {
        return Err(NurbsError::new(
            "surface.degree",
            "NURBS 曲面 u/v 次数必须 >= 1",
        ));
    }
    if rows < nurbs.degree_u + 1 || columns < nurbs.degree_v + 1 {
        return Err(NurbsError::new(
            "surface.degree",
            "NURBS 曲面控制点数量不足 degree + 1",
        ));
    }
    if nurbs.knots_u.len() != rows + nurbs.degree_u + 1 {
        return Err(NurbsError::new(
            "surface.knot-count",
            format!(
                "u 向结点数 {} 不等于 {} + degreeU + 1",
                nurbs.knots_u.len(),
                rows
            ),
        ));
    }
    if nurbs.knots_v.len() != columns + nurbs.degree_v + 1 {
        return Err(NurbsError::new(
            "surface.knot-count",
            format!(
                "v 向结点数 {} 不等于 {} + degreeV + 1",
                nurbs.knots_v.len(),
                columns
            ),
        ));
    }
    if nurbs.rational {
        if nurbs.weights.len() != rows || nurbs.weights.iter().any(|row| row.len() != columns) {
            return Err(NurbsError::new(
                "surface.weights",
                "NURBS 曲面权重网格必须与控制点网格同形",
            ));
        }
        for row in &nurbs.weights {
            for weight in row {
                if !weight.is_finite() || *weight <= 0.0 {
                    return Err(NurbsError::new(
                        "surface.weights",
                        "NURBS 曲面权重必须是有限正数",
                    ));
                }
            }
        }
    } else if !nurbs.weights.is_empty() {
        return Err(NurbsError::new(
            "surface.weights",
            "非有理曲面的 weights 必须为空",
        ));
    }
    for row in &nurbs.control_points {
        for point in row {
            if !point.is_finite() {
                return Err(NurbsError::new(
                    "surface.control-points",
                    "NURBS 曲面控制点必须是有限数",
                ));
            }
        }
    }
    Ok(())
}

fn nurbs_homogeneous(nurbs: &NurbsSurface) -> Vec<Vec<[f64; 4]>> {
    nurbs
        .control_points
        .iter()
        .enumerate()
        .map(|(row, points)| {
            points
                .iter()
                .enumerate()
                .map(|(column, point)| {
                    let weight = if nurbs.rational {
                        nurbs.weights[row][column]
                    } else {
                        1.0
                    };
                    [point.x * weight, point.y * weight, point.z * weight, weight]
                })
                .collect()
        })
        .collect()
}

fn nurbs_surface_evaluate(nurbs: &NurbsSurface, u: f64, v: f64) -> NurbsResult<Point3> {
    validate_nurbs_surface(nurbs)?;
    let rows = nurbs.control_points.len();
    let columns = nurbs.control_points.first().map_or(0, Vec::len);
    let span_u = find_span(rows - 1, nurbs.degree_u, u, &nurbs.knots_u);
    let span_v = find_span(columns - 1, nurbs.degree_v, v, &nurbs.knots_v);
    let mut basis_u = vec![0.0; nurbs.degree_u + 1];
    let mut basis_v = vec![0.0; nurbs.degree_v + 1];
    basis_functions(span_u, u, nurbs.degree_u, &nurbs.knots_u, &mut basis_u);
    basis_functions(span_v, v, nurbs.degree_v, &nurbs.knots_v, &mut basis_v);
    let points = nurbs_homogeneous(nurbs);
    let mut numerator = [0.0_f64; 4];
    for (i, bu) in basis_u.iter().enumerate() {
        let row = &points[span_u - nurbs.degree_u + i];
        for (j, bv) in basis_v.iter().enumerate() {
            let point = row[span_v - nurbs.degree_v + j];
            let factor = bu * bv;
            for axis in 0..4 {
                numerator[axis] += factor * point[axis];
            }
        }
    }
    if numerator[3] == 0.0 {
        return Err(NurbsError::new(
            "surface.zero-weight",
            "曲面齐次权重为 0，无法还原欧氏点",
        ));
    }
    Ok(Point3::new(
        numerator[0] / numerator[3],
        numerator[1] / numerator[3],
        numerator[2] / numerator[3],
    ))
}

fn nurbs_surface_partials(nurbs: &NurbsSurface, u: f64, v: f64) -> NurbsResult<SurfacePartials> {
    validate_nurbs_surface(nurbs)?;
    let rows = nurbs.control_points.len();
    let columns = nurbs.control_points.first().map_or(0, Vec::len);
    let span_u = find_span(rows - 1, nurbs.degree_u, u, &nurbs.knots_u);
    let span_v = find_span(columns - 1, nurbs.degree_v, v, &nurbs.knots_v);
    let basis_u = basis_derivatives(span_u, u, nurbs.degree_u, 1, &nurbs.knots_u);
    let basis_v = basis_derivatives(span_v, v, nurbs.degree_v, 1, &nurbs.knots_v);
    let points = nurbs_homogeneous(nurbs);

    let mut a00 = [0.0_f64; 4];
    let mut a10 = [0.0_f64; 4];
    let mut a01 = [0.0_f64; 4];
    for (i, value_u) in basis_u[0].iter().enumerate() {
        let row = &points[span_u - nurbs.degree_u + i];
        for (j, value_v) in basis_v[0].iter().enumerate() {
            let point = row[span_v - nurbs.degree_v + j];
            let factor = value_u * value_v;
            for axis in 0..4 {
                a00[axis] += factor * point[axis];
            }
        }
        for (j, value_v) in basis_v[1].iter().enumerate() {
            let point = row[span_v - nurbs.degree_v + j];
            let factor = value_u * value_v;
            for axis in 0..4 {
                a01[axis] += factor * point[axis];
            }
        }
    }
    for (i, value_u) in basis_u[1].iter().enumerate() {
        let row = &points[span_u - nurbs.degree_u + i];
        for (j, value_v) in basis_v[0].iter().enumerate() {
            let point = row[span_v - nurbs.degree_v + j];
            let factor = value_u * value_v;
            for axis in 0..4 {
                a10[axis] += factor * point[axis];
            }
        }
    }
    let weight = a00[3];
    if weight == 0.0 {
        return Err(NurbsError::new(
            "surface.zero-weight",
            "曲面齐次权重为 0，无法还原欧氏偏导",
        ));
    }
    let point = Point3::new(a00[0] / weight, a00[1] / weight, a00[2] / weight);
    // 有理曲面商法则：S_u = (A_u - A_w,u * S) / A_w。
    let du = Vec3::new(
        (a10[0] - a10[3] * point.x) / weight,
        (a10[1] - a10[3] * point.y) / weight,
        (a10[2] - a10[3] * point.z) / weight,
    );
    let dv = Vec3::new(
        (a01[0] - a01[3] * point.x) / weight,
        (a01[1] - a01[3] * point.y) / weight,
        (a01[2] - a01[3] * point.z) / weight,
    );
    Ok(SurfacePartials { point, du, dv })
}

/* ───────────────────────── 面积 ───────────────────────── */

/// 参数矩形上的曲面面积。
///
/// `u_range` / `v_range` 缺省时用自然参数域；解析曲面的无界方向必须显式给范围。
/// `tolerance` 是绝对面积误差目标（自适应 Gauss 的粗/细两档差）。
pub fn area(
    surface: &Surface,
    u_range: Option<[f64; 2]>,
    v_range: Option<[f64; 2]>,
    tolerance: f64,
) -> NurbsResult<f64> {
    let natural = surface_domain(surface);
    let u_range = resolve_range(u_range.or(natural.map(|domain| domain.0)), "u")?;
    let v_range = resolve_range(v_range.or(natural.map(|domain| domain.1)), "v")?;
    if u_range[0] >= u_range[1] || v_range[0] >= v_range[1] {
        return Err(NurbsError::new(
            "surface.area-domain",
            "面积积分的参数范围必须是递增区间",
        ));
    }
    let tolerance = tolerance.max(1e-15);
    let u_cells = integration_cells(surface, u_range, true);
    let v_cells = integration_cells(surface, v_range, false);
    let nodes4 = gauss_legendre(4);
    let nodes8 = gauss_legendre(8);
    let mut total = 0.0;
    for (u0, u1) in &u_cells {
        for (v0, v1) in &v_cells {
            let cell_tolerance = tolerance * (u1 - u0) * (v1 - v0)
                / ((u_range[1] - u_range[0]) * (v_range[1] - v_range[0]));
            total += integrate_area_cell(
                surface,
                &nodes4,
                &nodes8,
                *u0,
                *u1,
                *v0,
                *v1,
                cell_tolerance,
                0,
            )?;
        }
    }
    Ok(total)
}

fn resolve_range(range: Option<[f64; 2]>, direction: &str) -> NurbsResult<[f64; 2]> {
    match range {
        Some([a, b]) if a.is_finite() && b.is_finite() => Ok([a, b]),
        Some(_) => Err(NurbsError::new(
            "surface.area-domain",
            format!("{direction} 参数范围必须有限"),
        )),
        None => Err(NurbsError::new(
            "surface.area-domain",
            format!("曲面 {direction} 方向无自然参数域，面积积分需要显式范围"),
        )),
    }
}

fn integration_cells(surface: &Surface, range: [f64; 2], u_direction: bool) -> Vec<(f64, f64)> {
    if let Surface::Nurbs(nurbs) = surface {
        let (knots, degree, control_count) = if u_direction {
            (&nurbs.knots_u, nurbs.degree_u, nurbs.control_points.len())
        } else {
            (
                &nurbs.knots_v,
                nurbs.degree_v,
                nurbs.control_points.first().map_or(0, Vec::len),
            )
        };
        let mut cells: Vec<(f64, f64)> = nonzero_spans(knots, degree, control_count)
            .into_iter()
            .filter_map(|(a, b)| {
                let start = a.max(range[0]);
                let end = b.min(range[1]);
                (end > start).then_some((start, end))
            })
            .collect();
        if cells.is_empty() {
            cells.push((range[0], range[1]));
        }
        cells
    } else {
        // 解析曲面：均匀切 4 段给自适应 Gauss 一个合理起点。
        let steps = 4;
        (0..steps)
            .map(|index| {
                let start = range[0] + (range[1] - range[0]) * index as f64 / steps as f64;
                let end = range[0] + (range[1] - range[0]) * (index + 1) as f64 / steps as f64;
                (start, end)
            })
            .collect()
    }
}

fn speed_product(surface: &Surface, u: f64, v: f64) -> f64 {
    surface_derivatives(surface, u, v)
        .map(|partials| partials.du.cross(partials.dv).length())
        .unwrap_or(0.0)
}

#[allow(clippy::too_many_arguments)]
fn integrate_area_cell(
    surface: &Surface,
    nodes4: &[(f64, f64)],
    nodes8: &[(f64, f64)],
    u0: f64,
    u1: f64,
    v0: f64,
    v1: f64,
    tolerance: f64,
    depth: usize,
) -> NurbsResult<f64> {
    let tensor = |nodes: &[(f64, f64)]| {
        integrate(nodes, u0, u1, |u| {
            integrate(nodes, v0, v1, |v| speed_product(surface, u, v))
        })
    };
    let coarse = tensor(nodes4);
    let fine = tensor(nodes8);
    if depth >= 8 || (fine - coarse).abs() <= tolerance * (1.0 + fine.abs()) {
        return Ok(fine);
    }
    let um = 0.5 * (u0 + u1);
    let vm = 0.5 * (v0 + v1);
    let mut total = 0.0;
    for (ua, ub) in [(u0, um), (um, u1)] {
        for (va, vb) in [(v0, vm), (vm, v1)] {
            total += integrate_area_cell(
                surface,
                nodes4,
                nodes8,
                ua,
                ub,
                va,
                vb,
                tolerance * 0.25,
                depth + 1,
            )?;
        }
    }
    Ok(total)
}

/* ───────────────────── 任意曲线（revolution/extrusion 轮廓） ───────────────────── */

fn curve_any_domain(curve: &Curve) -> Option<[f64; 2]> {
    match curve {
        Curve::Line(_) => Some([0.0, 1.0]),
        Curve::Arc(arc) => Some([arc.start_angle, arc.end_angle]),
        Curve::Polyline(_) => Some([0.0, 1.0]),
        Curve::Nurbs(nurbs) => curve_domain(nurbs).ok(),
    }
}

fn evaluate_curve_any(curve: &Curve, parameter: f64) -> NurbsResult<Point3> {
    match curve {
        Curve::Line(line) => {
            let t = parameter.clamp(0.0, 1.0);
            Ok(line.start.lerp(line.end, t))
        }
        Curve::Arc(arc) => Ok(arc.point_at(parameter)),
        Curve::Polyline(polyline) => {
            if polyline.points.is_empty() {
                return Err(NurbsError::new("curve.empty", "折线没有点"));
            }
            if polyline.points.len() == 1 {
                return Ok(polyline.points[0]);
            }
            let segments = polyline.points.len() - 1;
            let scaled = parameter.clamp(0.0, 1.0) * segments as f64;
            let index = (scaled.floor() as usize).min(segments - 1);
            let local = scaled - index as f64;
            Ok(polyline.points[index].lerp(polyline.points[index + 1], local))
        }
        Curve::Nurbs(nurbs) => evaluate(nurbs, parameter),
    }
}

fn derivative_curve_any(curve: &Curve, parameter: f64) -> NurbsResult<Vec3> {
    match curve {
        Curve::Line(line) => Ok(line.end - line.start),
        Curve::Arc(arc) => Ok(
            arc.normal.cross(arc.x_axis) * (arc.radius * parameter.cos())
                + arc.x_axis * (-arc.radius * parameter.sin()),
        ),
        Curve::Polyline(polyline) => {
            if polyline.points.len() < 2 {
                return Ok(Vec3::ZERO);
            }
            let segments = polyline.points.len() - 1;
            let scaled = parameter.clamp(0.0, 1.0) * segments as f64;
            let index = (scaled.floor() as usize).min(segments - 1);
            Ok((polyline.points[index + 1] - polyline.points[index]) * segments as f64)
        }
        Curve::Nurbs(nurbs) => Ok(nurbs_curve_derivatives(nurbs, parameter, 1)?[1]),
    }
}
