//! 曲面求值/偏导/法向/面积，覆盖 NURBS 与解析曲面。
//!
//! - NURBS 曲面：de Boor 张量积 + 有理商法则；u/v 周期按 `periodicU/V` 平移。
//! - 解析曲面（`plane/cylinder/cone/sphere/torus/revolution/extrusion`）：
//!   按 OpenNURBS 的参数域约定给出一致的 `(u, v)` 参数化，三角化裁剪直接用
//!   2D pcurve 的 `(u, v)`。
//! - 面积：在参数域上对 `|S_u × S_v|` 做自适应 Gauss 积分；裁剪区域由调用方
//!   给参数矩形（M2-A 不在这里做环内判定）。

use std::f64::consts::TAU;

use geom_core::math::{Point3, Vec3};
use geom_core::surface::{NurbsSurface, Surface};

use crate::basis::{basis_derivatives, basis_functions, find_span, nonzero_spans};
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
///
/// R7 起委托给 [`Surface::natural_domain`]（geom-core），保证“查询/求值/3dm IO”
/// 三处只有一个域定义；旋转/拉伸曲面的显式 `uDomain`/`vDomain` 优先。
pub fn surface_domain(surface: &Surface) -> Option<([f64; 2], [f64; 2])> {
    surface.natural_domain()
}

/// 曲面 u/v 是否周期。
pub fn is_periodic(surface: &Surface) -> (bool, bool) {
    surface.periodic()
}

/// 参数仿射映射：把 `value` 从 `from` 区间线性映射到 `to` 区间。
///
/// 只用于旋转/拉伸曲面的“显式域 → 内在参数”换算；`from` 无界或长度为 0 时
/// 原样返回（调用方保持 M0 的“u 就是比例”行为）。
fn map_parameter(value: f64, from: [f64; 2], to: [f64; 2]) -> f64 {
    let span = from[1] - from[0];
    if !span.is_finite() || span <= 0.0 {
        return value;
    }
    to[0] + (value - from[0]) * (to[1] - to[0]) / span
}

/// `d(内在参数)/d(显式域参数)`；无界域返回 1。
fn map_scale(from: [f64; 2], to: [f64; 2]) -> f64 {
    let span = from[1] - from[0];
    if !span.is_finite() || span <= 0.0 {
        return 1.0;
    }
    (to[1] - to[0]) / span
}

/// 旋转曲面的 u（显式域）→ 旋转角。
fn revolution_angle(revolution: &geom_core::surface::RevolutionSurface, u: f64) -> f64 {
    map_parameter(u, revolution.u_domain.unwrap_or([0.0, TAU]), [0.0, TAU])
}

/// 旋转曲面的 v（显式域）→ 轮廓曲线参数。
fn revolution_profile_parameter(revolution: &geom_core::surface::RevolutionSurface, v: f64) -> f64 {
    let natural = crate::curve::any_domain(&revolution.curve).unwrap_or([0.0, 1.0]);
    let domain = revolution.v_domain.unwrap_or(natural);
    map_parameter(v, domain, natural)
}

/// 拉伸曲面的 u（显式域）→ 沿 `vector` 的比例。
fn extrusion_fraction(extrusion: &geom_core::surface::ExtrusionSurface, u: f64) -> f64 {
    match extrusion.u_domain {
        Some(domain) => map_parameter(u, domain, [0.0, 1.0]),
        None => u,
    }
}

/// 拉伸曲面的 v（显式域）→ 轮廓曲线参数。
fn extrusion_profile_parameter(extrusion: &geom_core::surface::ExtrusionSurface, v: f64) -> f64 {
    let natural = crate::curve::any_domain(&extrusion.profile).unwrap_or([0.0, 1.0]);
    let domain = extrusion.v_domain.unwrap_or(natural);
    map_parameter(v, domain, natural)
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
            let angle = revolution_angle(revolution, u);
            let profile_parameter = revolution_profile_parameter(revolution, v);
            let profile = crate::curve::evaluate_any(&revolution.curve, profile_parameter)?;
            let rotated = rotate_around_axis(profile - revolution.axis_origin, axis, angle);
            Ok(revolution.axis_origin + rotated)
        }
        Surface::Extrusion(extrusion) => {
            let profile_parameter = extrusion_profile_parameter(extrusion, v);
            let point = crate::curve::evaluate_any(&extrusion.profile, profile_parameter)?;
            Ok(point + extrusion.vector * extrusion_fraction(extrusion, u))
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
            let angle = revolution_angle(revolution, u);
            let profile_parameter = revolution_profile_parameter(revolution, v);
            let profile = crate::curve::evaluate_any(&revolution.curve, profile_parameter)?;
            let profile_derivative =
                crate::curve::tangent_any(&revolution.curve, profile_parameter)?;
            let relative = profile - revolution.axis_origin;
            let rotated = rotate_around_axis(relative, axis, angle);
            let rotated_derivative = rotate_around_axis(profile_derivative, axis, angle);
            // 显式 u/v 域 → 内在角/轮廓参数 的链式缩放。
            let u_scale = map_scale(revolution.u_domain.unwrap_or([0.0, TAU]), [0.0, TAU]);
            let natural = crate::curve::any_domain(&revolution.curve).unwrap_or([0.0, 1.0]);
            let v_scale = map_scale(revolution.v_domain.unwrap_or(natural), natural);
            Ok(SurfacePartials {
                point: revolution.axis_origin + rotated,
                du: axis.cross(rotated) * u_scale,
                dv: rotated_derivative * v_scale,
            })
        }
        Surface::Extrusion(extrusion) => {
            let profile_parameter = extrusion_profile_parameter(extrusion, v);
            let profile = crate::curve::evaluate_any(&extrusion.profile, profile_parameter)?;
            let natural = crate::curve::any_domain(&extrusion.profile).unwrap_or([0.0, 1.0]);
            let v_scale = map_scale(extrusion.v_domain.unwrap_or(natural), natural);
            let u_scale = match extrusion.u_domain {
                Some(domain) => map_scale(domain, [0.0, 1.0]),
                None => 1.0,
            };
            Ok(SurfacePartials {
                point: profile + extrusion.vector * extrusion_fraction(extrusion, u),
                du: extrusion.vector * u_scale,
                dv: crate::curve::tangent_any(&extrusion.profile, profile_parameter)? * v_scale,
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
    // 只展开当前 span 的 (p+1)×(q+1) 个控制点，避免每次求值构造整张齐次网格。
    let mut numerator = [0.0_f64; 4];
    for (i, bu) in basis_u.iter().enumerate() {
        let row = span_u - nurbs.degree_u + i;
        for (j, bv) in basis_v.iter().enumerate() {
            let column = span_v - nurbs.degree_v + j;
            let weight = if nurbs.rational {
                nurbs.weights[row][column]
            } else {
                1.0
            };
            let point = nurbs.control_points[row][column];
            let factor = bu * bv * weight;
            numerator[0] += factor * point.x;
            numerator[1] += factor * point.y;
            numerator[2] += factor * point.z;
            numerator[3] += factor;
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
    let mut a00 = [0.0_f64; 4];
    let mut a10 = [0.0_f64; 4];
    let mut a01 = [0.0_f64; 4];
    for (i, value_u) in basis_u[0].iter().enumerate() {
        let row = span_u - nurbs.degree_u + i;
        let derivative_u = basis_u[1][i];
        for (j, value_v) in basis_v[0].iter().enumerate() {
            let column = span_v - nurbs.degree_v + j;
            let weight = if nurbs.rational {
                nurbs.weights[row][column]
            } else {
                1.0
            };
            let point = nurbs.control_points[row][column];
            let local = [point.x * weight, point.y * weight, point.z * weight, weight];
            // local 已是齐次坐标 (w*x, w*y, w*z, w)，基函数不再乘权重。
            let base = value_u * value_v;
            let derivative_u_factor = derivative_u * value_v;
            let derivative_v_factor = value_u * basis_v[1][j];
            for axis in 0..4 {
                a00[axis] += base * local[axis];
                a10[axis] += derivative_u_factor * local[axis];
                a01[axis] += derivative_v_factor * local[axis];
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
