//! 椭圆（含椭圆弧）的解析求值、导数、弧长、最近点与精确 NURBS 转换。
//!
//! 参数化：`E(θ) = C + a·cosθ·X + b·sinθ·Y`，`Y = normal × X`。
//! - 求值/导数用解析式，不经过 NURBS 转换；
//! - 弧长是第二类椭圆积分，没有初等闭式解，用自适应 Gauss-Legendre 积分到
//!   给定绝对误差；整圆退化为 `2πa`、整椭圆可用周长公式交叉验证；
//! - 最近点先在参数域均匀采样找局部极小值，再用 Newton 解
//!   `(E(θ) - P)·E'(θ) = 0`，与 NURBS 最近点同口径；
//! - 转 NURBS：每段 ≤ 90° 的有理二次 Bézier（`w_mid = cos(Δ/2)`、
//!   `P_mid = E(θ0) + E'(θ0)·tan(Δ/2)`），仿射像精确，整圈时首末控制点重合。
//!
//! 与 `ArcCurve` 一样，`normal` / `x_axis` 假设是正交单位向量；不正交时求值
//! 仍按解析轨迹，但不再对应标准椭圆（`validate` 仍只要求非零）。

use geom_core::{EllipseCurve, NurbsCurve, Point3, Vec3};

use crate::curve::{CurveProjection, ProjectionOptions};
use crate::error::{NurbsError, NurbsResult};
use crate::gauss::{gauss_legendre, integrate};

/// 结构校验：半径有限正、法向/长轴非零、角度有限。
pub fn validate(ellipse: &EllipseCurve) -> NurbsResult<()> {
    if !ellipse.center.is_finite() {
        return Err(NurbsError::new("ellipse.center", "椭圆中心必须是有限数"));
    }
    if !ellipse.normal.is_finite() || ellipse.normal.length_squared() <= 0.0 {
        return Err(NurbsError::new(
            "ellipse.normal",
            "椭圆法向必须是有限非零向量",
        ));
    }
    if !ellipse.x_axis.is_finite() || ellipse.x_axis.length_squared() <= 0.0 {
        return Err(NurbsError::new(
            "ellipse.x-axis",
            "椭圆长轴方向必须是有限非零向量",
        ));
    }
    if !ellipse.major_radius.is_finite() || ellipse.major_radius <= 0.0 {
        return Err(NurbsError::new(
            "ellipse.major-radius",
            format!("椭圆长半轴必须是有限正数，实际为 {}", ellipse.major_radius),
        ));
    }
    if !ellipse.minor_radius.is_finite() || ellipse.minor_radius <= 0.0 {
        return Err(NurbsError::new(
            "ellipse.minor-radius",
            format!("椭圆短半轴必须是有限正数，实际为 {}", ellipse.minor_radius),
        ));
    }
    if !ellipse.start_angle.is_finite() || !ellipse.end_angle.is_finite() {
        return Err(NurbsError::new("ellipse.angle", "椭圆起止角必须是有限数"));
    }
    Ok(())
}

/// 自然参数域 `[startAngle, endAngle]`。
pub fn domain(ellipse: &EllipseCurve) -> NurbsResult<[f64; 2]> {
    validate(ellipse)?;
    Ok([ellipse.start_angle, ellipse.end_angle])
}

/// 参数角求值。
pub fn evaluate(ellipse: &EllipseCurve, angle: f64) -> NurbsResult<Point3> {
    validate(ellipse)?;
    if !angle.is_finite() {
        return Err(NurbsError::new("ellipse.parameter", "参数必须是有限数"));
    }
    Ok(ellipse.point_at(angle))
}

/// 0..=`order` 阶导数；`[0]` 是点、`[1]` 是一阶导。解析式（任意阶）。
pub fn derivatives(ellipse: &EllipseCurve, angle: f64, order: usize) -> NurbsResult<Vec<Vec3>> {
    validate(ellipse)?;
    if !angle.is_finite() {
        return Err(NurbsError::new("ellipse.parameter", "参数必须是有限数"));
    }
    let (sine, cosine) = angle.sin_cos();
    let x_axis = ellipse.x_axis;
    let y_axis = ellipse.y_axis();
    let major = ellipse.major_radius;
    let minor = ellipse.minor_radius;
    let mut result = Vec::with_capacity(order + 1);
    for k in 0..=order {
        let value = match k % 4 {
            0 => x_axis * (major * cosine) + y_axis * (minor * sine),
            1 => x_axis * (-major * sine) + y_axis * (minor * cosine),
            2 => x_axis * (-major * cosine) + y_axis * (-minor * sine),
            _ => x_axis * (major * sine) + y_axis * (-minor * cosine),
        };
        if k == 0 {
            result.push(Vec3::new(
                ellipse.center.x + value.x,
                ellipse.center.y + value.y,
                ellipse.center.z + value.z,
            ));
        } else {
            result.push(value);
        }
    }
    Ok(result)
}

/// 一阶切向量（未单位化）。
pub fn tangent(ellipse: &EllipseCurve, angle: f64) -> NurbsResult<Vec3> {
    Ok(derivatives(ellipse, angle, 1)?[1])
}

/// 参数角处的平面单位法向（曲线左侧：`normal × tangent`）。
///
/// 用于 offset / 显示等“沿曲线法向”的场合；切向退化时返回零向量。
pub fn normal(ellipse: &EllipseCurve, angle: f64) -> NurbsResult<Vec3> {
    let tangent = tangent(ellipse, angle)?;
    let unit = match tangent.normalized() {
        Some(value) => value,
        None => return Ok(Vec3::ZERO),
    };
    Ok(ellipse
        .normal
        .cross(unit)
        .normalized()
        .unwrap_or(Vec3::ZERO))
}

/// 参数角处的速率 `|E'(θ)|`。
fn speed(ellipse: &EllipseCurve, angle: f64) -> f64 {
    let (sine, cosine) = angle.sin_cos();
    let x_scale = ellipse.major_radius * sine;
    let y_scale = ellipse.minor_radius * cosine;
    // x_axis / y_axis 假设单位正交，因此速率只由半轴与角度决定。
    (x_scale * x_scale + y_scale * y_scale).sqrt()
}

/// 参数区间 `[a, b]` 上的弧长（自适应 Gauss）。
pub fn arc_length_between(
    ellipse: &EllipseCurve,
    start: f64,
    end: f64,
    tolerance: f64,
) -> NurbsResult<f64> {
    validate(ellipse)?;
    if !start.is_finite() || !end.is_finite() {
        return Err(NurbsError::new(
            "ellipse.arc-length",
            "弧长积分端点必须是有限数",
        ));
    }
    if !tolerance.is_finite() || tolerance < 0.0 {
        return Err(NurbsError::new(
            "ellipse.arc-length",
            "弧长容差必须是非负有限数",
        ));
    }
    if (end - start).abs() <= f64::EPSILON {
        return Ok(0.0);
    }
    let tolerance = tolerance.max(1e-15);
    let nodes8 = gauss_legendre(8);
    let nodes16 = gauss_legendre(16);
    adaptive_arc_length(ellipse, start, end, &nodes8, &nodes16, tolerance, 24)
}

/// 整条椭圆的弧长。
pub fn arc_length(ellipse: &EllipseCurve, tolerance: f64) -> NurbsResult<f64> {
    let domain = domain(ellipse)?;
    arc_length_between(ellipse, domain[0], domain[1], tolerance)
}

fn adaptive_arc_length(
    ellipse: &EllipseCurve,
    start: f64,
    end: f64,
    nodes8: &[(f64, f64)],
    nodes16: &[(f64, f64)],
    tolerance: f64,
    depth: usize,
) -> NurbsResult<f64> {
    let coarse = integrate(nodes8, start, end, |value| speed(ellipse, value));
    let fine = integrate(nodes16, start, end, |value| speed(ellipse, value));
    if depth == 0 || (fine - coarse).abs() <= tolerance {
        return Ok(fine);
    }
    let middle = 0.5 * (start + end);
    Ok(adaptive_arc_length(
        ellipse,
        start,
        middle,
        nodes8,
        nodes16,
        tolerance * 0.5,
        depth - 1,
    )? + adaptive_arc_length(
        ellipse,
        middle,
        end,
        nodes8,
        nodes16,
        tolerance * 0.5,
        depth - 1,
    )?)
}

fn wrap_parameter(ellipse: &EllipseCurve, value: f64) -> f64 {
    let [start, end] = [ellipse.start_angle, ellipse.end_angle];
    let period = std::f64::consts::TAU;
    if (end - start).abs() >= period - 1e-12 {
        start + (value - start).rem_euclid(period)
    } else {
        value.clamp(start.min(end), start.max(end))
    }
}

/// 求曲线上离 `target` 最近的点。
pub fn closest_point(
    ellipse: &EllipseCurve,
    target: Point3,
    options: ProjectionOptions,
) -> NurbsResult<CurveProjection> {
    let [start, end] = domain(ellipse)?;
    if !target.is_finite() {
        return Err(NurbsError::new("ellipse.target", "目标点必须是有限数"));
    }
    let samples = options.samples_per_span.max(8) * 4;
    let mut candidates = Vec::with_capacity(samples + 3);
    let mut distances = Vec::with_capacity(samples + 1);
    for step in 0..=samples {
        let angle = start + (end - start) * step as f64 / samples as f64;
        let distance = ellipse.point_at(angle).distance_to(target);
        distances.push(distance);
        candidates.push(angle);
    }
    let mut minima = Vec::new();
    for index in 0..distances.len() {
        let left = index
            .checked_sub(1)
            .map(|i| distances[i])
            .unwrap_or(f64::INFINITY);
        let right = distances.get(index + 1).copied().unwrap_or(f64::INFINITY);
        if distances[index] <= left && distances[index] <= right {
            minima.push(candidates[index]);
        }
    }
    minima.push(start);
    minima.push(end);

    let mut best: Option<CurveProjection> = None;
    for candidate_start in minima {
        let refined = refine_projection(ellipse, target, candidate_start, [start, end], &options)?;
        // 端点是合法解，Newton 可能把它拉向内部局部极小；两者都保留。
        for candidate in [candidate_start, refined] {
            let point = ellipse.point_at(candidate);
            let distance = point.distance_to(target);
            if best.map_or(true, |current| distance < current.distance) {
                best = Some(CurveProjection {
                    parameter: candidate,
                    point,
                    distance,
                });
            }
        }
    }
    best.ok_or_else(|| NurbsError::new("ellipse.projection", "椭圆没有可投影的参数"))
}

fn refine_projection(
    ellipse: &EllipseCurve,
    target: Point3,
    start: f64,
    domain: [f64; 2],
    options: &ProjectionOptions,
) -> NurbsResult<f64> {
    let scale = (domain[1] - domain[0]).abs().max(1.0);
    let mut angle = start;
    for _ in 0..options.max_iterations {
        let values = derivatives(ellipse, angle, 2)?;
        let point = values[0];
        let first = values[1];
        let second = values[2];
        let difference = point - target.to_vec3();
        let numerator = difference.dot(first);
        let denominator = first.dot(first) + difference.dot(second);
        if !denominator.is_finite() || denominator.abs() < 1e-18 {
            break;
        }
        let mut next = angle - numerator / denominator;
        if !next.is_finite() {
            break;
        }
        next = wrap_parameter(ellipse, next);
        let step = (next - angle).abs();
        angle = next;
        if step <= options.parameter_tolerance * scale {
            break;
        }
    }
    Ok(angle)
}

/// 椭圆 → 有理二次 NURBS（≤90° 分段，精确）。
pub fn to_nurbs(ellipse: &EllipseCurve) -> NurbsResult<NurbsCurve> {
    validate(ellipse)?;
    let sweep = ellipse.end_angle - ellipse.start_angle;
    if sweep.abs() <= f64::EPSILON {
        return Err(NurbsError::new(
            "ellipse.degenerate",
            "椭圆起止角相同，无法表示几何",
        ));
    }
    let y_axis = ellipse.y_axis();
    let point = |angle: f64| ellipse.point_at(angle);
    let derivative = |angle: f64| {
        let (sine, cosine) = angle.sin_cos();
        ellipse.x_axis * (-ellipse.major_radius * sine) + y_axis * (ellipse.minor_radius * cosine)
    };
    let delta_max = std::f64::consts::FRAC_PI_2 + 1e-12;
    let segment_count = ((sweep.abs() / delta_max).ceil() as usize).max(1);
    let delta = sweep / segment_count as f64;

    let mut control_points = Vec::with_capacity(2 * segment_count + 1);
    let mut weights = Vec::with_capacity(2 * segment_count + 1);
    control_points.push(point(ellipse.start_angle));
    weights.push(1.0);
    for index in 0..segment_count {
        let angle = ellipse.start_angle + delta * index as f64;
        let next = angle + delta;
        let half = 0.5 * delta;
        // 两端切线的交点：P0 + P'(θ0)·tan(Δ/2)；权 w1 = cos(Δ/2)。
        let handle = point(angle) + derivative(angle) * half.tan();
        control_points.push(handle);
        weights.push(half.cos());
        control_points.push(point(next));
        weights.push(1.0);
    }

    let mut knots = Vec::with_capacity(2 * segment_count + 4);
    knots.extend_from_slice(&[0.0, 0.0, 0.0]);
    for index in 1..segment_count {
        knots.push(index as f64);
        knots.push(index as f64);
    }
    let end = segment_count as f64;
    knots.extend_from_slice(&[end, end, end]);

    let closed = control_points[0].distance_to(*control_points.last().unwrap()) <= 1e-12;
    Ok(NurbsCurve {
        reversed: ellipse.reversed,
        degree: 2,
        knots,
        control_points,
        weights,
        rational: true,
        closed,
        periodic: false,
    })
}
