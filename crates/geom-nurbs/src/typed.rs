//! 类型识别：把 NURBS 反推成 `Line` / `Polyline` / `Arc` / `Ellipse`。
//!
//! 原则：**结构优先 + 几何验证**，不做拟合、不硬转。
//! - 直线/折线只认一次 NURBS 的规范 knot 结构（内部结点简单、端点 clamped）；
//! - 圆/圆弧/椭圆只认「每段都是独立有理二次 Bézier」的规范结构，并由第一段
//!   解析反推中心与仿射轴，再用容差验证所有采样点都落在同一圆锥上；
//! - 自由 NURBS（三次、非均匀重数、一般有理二次）返回 `None`，由调用方保留
//!   `Nurbs`，绝不返回一个“看起来像”的类型。

use geom_core::{
    ArcCurve, Curve, EllipseCurve, LineCurve, NurbsCurve, Point3, PolylineCurve, Vec3,
};

/// 从 NURBS 识别初等曲线；无法在 `tolerance` 内精确表示时返回 `None`。
///
/// `tolerance` 是模型长度容差：用于端点/全周闭合判定与圆锥几何验证。
/// 识别结果保留 `reversed`；参数化换成类型自身的自然参数（角度/`[0,1]`），
/// 因此几何一致但参数值可能与输入 NURBS 不同。
pub fn typed_from_nurbs(curve: &NurbsCurve, tolerance: f64) -> Option<Curve> {
    if !tolerance.is_finite() || tolerance < 0.0 {
        return None;
    }
    if let Some(line) = line_from(curve) {
        return Some(Curve::Line(line));
    }
    if let Some(polyline) = polyline_from(curve, tolerance) {
        return Some(Curve::Polyline(polyline));
    }
    conic_from(curve, tolerance)
}

/* ───────────────────────── 直线 / 折线 ───────────────────────── */

/// 所有控制点权重相等（含非有理）。
fn uniform_weights(curve: &NurbsCurve) -> bool {
    if !curve.rational {
        return true;
    }
    let first = match curve.weights.first() {
        Some(value) => *value,
        None => return false,
    };
    if !first.is_finite() || first <= 0.0 {
        return false;
    }
    curve
        .weights
        .iter()
        .all(|weight| weight.is_finite() && (*weight - first).abs() <= 1e-12 * first.abs().max(1.0))
}

fn line_from(curve: &NurbsCurve) -> Option<LineCurve> {
    if curve.degree != 1 || curve.periodic {
        return None;
    }
    if curve.control_points.len() != 2 || curve.knots.len() != 4 {
        return None;
    }
    if !uniform_weights(curve) {
        return None;
    }
    let start = curve.control_points[0];
    let end = curve.control_points[1];
    if start == end {
        return None;
    }
    if curve.knots[0] != curve.knots[1]
        || curve.knots[2] != curve.knots[3]
        || curve.knots[1] >= curve.knots[2]
    {
        return None;
    }
    Some(LineCurve {
        reversed: curve.reversed,
        start,
        end,
    })
}

fn polyline_from(curve: &NurbsCurve, tolerance: f64) -> Option<PolylineCurve> {
    if curve.degree != 1 || curve.periodic {
        return None;
    }
    let count = curve.control_points.len();
    if count < 3 || curve.knots.len() != count + 2 {
        return None;
    }
    if !uniform_weights(curve) {
        return None;
    }
    // clamped：首末结点各重 2；内部结点简单（严格递增）。
    if curve.knots[0] != curve.knots[1] || curve.knots[count] != curve.knots[count + 1] {
        return None;
    }
    for index in 2..count {
        if curve.knots[index] <= curve.knots[index - 1] {
            return None;
        }
    }
    let mut points = curve.control_points.clone();
    // 相邻顶点重合 → 退化段，拒绝（不做静默去重）。
    for pair in points.windows(2) {
        if pair[0].distance_to(pair[1]) <= 0.0 {
            return None;
        }
    }
    let scale = points
        .iter()
        .map(|point| point.x.abs().max(point.y.abs()).max(point.z.abs()))
        .fold(1.0_f64, f64::max);
    let closed = points.first()?.distance_to(*points.last()?) <= tolerance.max(1e-12 * scale);
    if closed {
        points.pop();
    }
    if points.len() < 2 {
        return None;
    }
    Some(PolylineCurve {
        reversed: curve.reversed,
        points,
        closed,
    })
}

/* ───────────────────────── 圆锥曲线（圆/圆弧/椭圆） ───────────────────────── */

/// 一段有理二次 Bézier（三个控制点 + 三个权）。
struct QuadraticSpan {
    p0: Point3,
    p1: Point3,
    p2: Point3,
    w0: f64,
    w1: f64,
    w2: f64,
}

fn distinct_knots(knots: &[f64]) -> Vec<(f64, usize)> {
    let mut result: Vec<(f64, usize)> = Vec::new();
    for knot in knots {
        let scale = knot.abs().max(1.0);
        match result.last_mut() {
            Some((value, count)) if (*knot - *value).abs() <= 1e-12 * scale => *count += 1,
            _ => result.push((*knot, 1)),
        }
    }
    result
}

/// 抽出「每段都是独立有理二次 Bézier」的规范 clamped 结构：
/// 首末重数 3、内部重数 2、控制点 = 2·段数 + 1。
/// 其它结构（一般二次 B 样条、非均匀重数、周期形）返回 `None`。
fn quadratic_spans(curve: &NurbsCurve) -> Option<Vec<QuadraticSpan>> {
    if curve.degree != 2 || !curve.rational {
        return None;
    }
    let control_count = curve.control_points.len();
    if curve.weights.len() != control_count || control_count < 3 {
        return None;
    }
    for weight in &curve.weights {
        if !weight.is_finite() || *weight <= 0.0 {
            return None;
        }
    }
    let distinct = distinct_knots(&curve.knots);
    if distinct.len() < 2 {
        return None;
    }
    let spans = distinct.len() - 1;
    let clamped = distinct[0].1 == 3
        && distinct[distinct.len() - 1].1 == 3
        && distinct[1..distinct.len() - 1]
            .iter()
            .all(|(_, multiplicity)| *multiplicity == 2)
        && control_count == 2 * spans + 1;
    if !clamped {
        return None;
    }
    let mut result = Vec::with_capacity(spans);
    for span in 0..spans {
        result.push(QuadraticSpan {
            p0: curve.control_points[2 * span],
            p1: curve.control_points[2 * span + 1],
            p2: curve.control_points[2 * span + 2],
            w0: curve.weights[2 * span],
            w1: curve.weights[2 * span + 1],
            w2: curve.weights[2 * span + 2],
        });
    }
    Some(result)
}

fn midpoint(first: Point3, second: Point3) -> Point3 {
    Point3::new(
        0.5 * (first.x + second.x),
        0.5 * (first.y + second.y),
        0.5 * (first.z + second.z),
    )
}

fn quadratic_point(span: &QuadraticSpan, t: f64) -> Point3 {
    let one_minus = 1.0 - t;
    let b0 = one_minus * one_minus;
    let b1 = 2.0 * t * one_minus;
    let b2 = t * t;
    let w0 = b0 * span.w0;
    let w1 = b1 * span.w1;
    let w2 = b2 * span.w2;
    let denominator = w0 + w1 + w2;
    Point3::new(
        (span.p0.x * w0 + span.p1.x * w1 + span.p2.x * w2) / denominator,
        (span.p0.y * w0 + span.p1.y * w1 + span.p2.y * w2) / denominator,
        (span.p0.z * w0 + span.p1.z * w1 + span.p2.z * w2) / denominator,
    )
}

fn quadratic_derivative(span: &QuadraticSpan, t: f64) -> Vec3 {
    let one_minus = 1.0 - t;
    let b0 = one_minus * one_minus;
    let b1 = 2.0 * t * one_minus;
    let b2 = t * t;
    let denominator = b0 * span.w0 + b1 * span.w1 + b2 * span.w2;
    let point = quadratic_point(span, t);
    let derivative_numerator = span.p0.to_vec3() * (-2.0 * one_minus * span.w0)
        + span.p1.to_vec3() * ((2.0 - 4.0 * t) * span.w1)
        + span.p2.to_vec3() * (2.0 * t * span.w2);
    let denominator_derivative =
        -2.0 * one_minus * span.w0 + (2.0 - 4.0 * t) * span.w1 + 2.0 * t * span.w2;
    let position = Vec3::new(point.x, point.y, point.z);
    // P = N/D → P' = (N' - P·D') / D。
    (derivative_numerator - position * denominator_derivative) / denominator
}

/// 点在椭圆上的**参数角**：`P = C + a·cosθ·X + b·sinθ·Y` 里的 θ。
///
/// 注意不是几何极角 `atan2(Py, Px)`——椭圆的参数角与极角不同（只有圆相等），
/// 必须按半轴归一化后再取 `atan2(py/b, px/a)`。
fn parameter_angle(
    center: Point3,
    x_axis: Vec3,
    y_axis: Vec3,
    major: f64,
    minor: f64,
    point: Point3,
) -> f64 {
    let relative = point - center;
    (relative.dot(y_axis) / minor).atan2(relative.dot(x_axis) / major)
}

/// 点到椭圆的几何残差近似（径向偏差 + 离面距离）。
fn ellipse_residual(
    center: Point3,
    normal: Vec3,
    x_axis: Vec3,
    y_axis: Vec3,
    major: f64,
    minor: f64,
    point: Point3,
) -> f64 {
    let relative = point - center;
    let px = relative.dot(x_axis);
    let py = relative.dot(y_axis);
    let pz = relative.dot(normal);
    let radial = ((px / major).powi(2) + (py / minor).powi(2)).sqrt();
    (radial - 1.0).abs() * major.max(minor) + pz.abs()
}

fn conic_from(curve: &NurbsCurve, tolerance: f64) -> Option<Curve> {
    let spans = quadratic_spans(curve)?;
    if spans.is_empty() {
        return None;
    }
    // 每段：两端权相等、w1/w0 ∈ (0,1)（圆锥弧；抛物线/双曲线在此被排除）。
    let mut total_sweep = 0.0;
    for span in &spans {
        let weight_scale = span.w0.abs().max(span.w2.abs()).max(1.0);
        if !(span.w0 > 0.0 && span.w2 > 0.0) || (span.w0 - span.w2).abs() > 1e-9 * weight_scale {
            return None;
        }
        let ratio = span.w1 / span.w0;
        if !ratio.is_finite() || ratio <= 1e-6 || ratio >= 1.0 - 1e-12 {
            return None;
        }
        total_sweep += 2.0 * ratio.acos();
    }
    if !total_sweep.is_finite() || total_sweep <= 0.0 || total_sweep > std::f64::consts::TAU + 1e-9
    {
        return None;
    }

    // 由第一段反推中心与仿射轴：E(φ) = C + u·cosφ + v·sinφ。
    let first = &spans[0];
    let alpha = (first.w1 / first.w0).acos();
    let (sine, cosine) = alpha.sin_cos();
    if sine.abs() <= 1e-9 {
        return None;
    }
    let center_line = midpoint(first.p0, first.p2);
    let half_chord = (first.p2 - first.p0) * 0.5;
    let u = (first.p1 - center_line) * (cosine / (sine * sine));
    let v = half_chord * (1.0 / sine);
    let center = center_line - u * cosine;
    if !u.is_finite() || !v.is_finite() || !center.is_finite() {
        return None;
    }

    // 主半轴 = 仿射映射的奇异值（Gram 矩阵特征值开方）。
    let uu = u.dot(u);
    let vv = v.dot(v);
    let uv = u.dot(v);
    let discriminant = ((uu - vv).powi(2) + 4.0 * uv * uv).sqrt();
    let lambda_max = 0.5 * (uu + vv + discriminant);
    let lambda_min = 0.5 * (uu + vv - discriminant);
    if !lambda_max.is_finite() || lambda_max <= 0.0 || lambda_min <= 0.0 {
        return None;
    }
    let major = lambda_max.sqrt();
    let minor = lambda_min.sqrt();
    let (e_x, e_y) = if uv.abs() <= 1e-12 * uu.max(vv) {
        if uu >= vv {
            (1.0, 0.0)
        } else {
            (0.0, 1.0)
        }
    } else {
        let candidate_a = (uv, lambda_max - uu);
        let candidate_b = (lambda_max - vv, uv);
        let length_a = (candidate_a.0 * candidate_a.0 + candidate_a.1 * candidate_a.1).sqrt();
        let length_b = (candidate_b.0 * candidate_b.0 + candidate_b.1 * candidate_b.1).sqrt();
        if length_a >= length_b {
            (candidate_a.0 / length_a, candidate_a.1 / length_a)
        } else {
            (candidate_b.0 / length_b, candidate_b.1 / length_b)
        }
    };
    let x_axis = (u * e_x + v * e_y).normalized()?;
    let normal = u.cross(v).normalized()?;
    let y_axis = normal.cross(x_axis);
    let scale = major.max(1.0);
    let tol = tolerance.max(1e-12 * scale);

    // 扫角方向：第一段中点处 (E - C) × E' 与 normal 的符号。
    let mid_point = quadratic_point(first, 0.5);
    let mid_derivative = quadratic_derivative(first, 0.5);
    let orientation = (mid_point - center).cross(mid_derivative).dot(normal);
    if orientation.abs() <= 1e-18 {
        return None;
    }
    let direction = if orientation > 0.0 { 1.0 } else { -1.0 };
    let start_angle = parameter_angle(center, x_axis, y_axis, major, minor, first.p0);
    let end_angle = start_angle + direction * total_sweep;

    // 采样验证：所有点都在这个椭圆上，首末点与角度区间一致。
    let domain = curve.knot_domain()?;
    if !domain[0].is_finite() || !domain[1].is_finite() || domain[1] <= domain[0] {
        return None;
    }
    let samples = 64;
    for step in 0..=samples {
        let parameter = domain[0] + (domain[1] - domain[0]) * step as f64 / samples as f64;
        let point = crate::curve::evaluate(curve, parameter).ok()?;
        if ellipse_residual(center, normal, x_axis, y_axis, major, minor, point) > tol {
            return None;
        }
    }
    let start_point = crate::curve::evaluate(curve, domain[0]).ok()?;
    let end_point = crate::curve::evaluate(curve, domain[1]).ok()?;
    let expected_start = Point3::new(
        center.x + x_axis.x * (major * start_angle.cos()) + y_axis.x * (minor * start_angle.sin()),
        center.y + x_axis.y * (major * start_angle.cos()) + y_axis.y * (minor * start_angle.sin()),
        center.z + x_axis.z * (major * start_angle.cos()) + y_axis.z * (minor * start_angle.sin()),
    );
    let expected_end = Point3::new(
        center.x + x_axis.x * (major * end_angle.cos()) + y_axis.x * (minor * end_angle.sin()),
        center.y + x_axis.y * (major * end_angle.cos()) + y_axis.y * (minor * end_angle.sin()),
        center.z + x_axis.z * (major * end_angle.cos()) + y_axis.z * (minor * end_angle.sin()),
    );
    if start_point.distance_to(expected_start) > tol || end_point.distance_to(expected_end) > tol {
        return None;
    }

    // 圆 vs 椭圆：短长半轴相对差 ≤ 1e-9 视为圆。
    let circular = major - minor <= major * 1e-9;
    if circular {
        let radius = 0.5 * (major + minor);
        return Some(Curve::Arc(ArcCurve {
            reversed: curve.reversed,
            center,
            radius,
            normal,
            x_axis,
            start_angle,
            end_angle,
        }));
    }
    Some(Curve::Ellipse(EllipseCurve {
        reversed: curve.reversed,
        center,
        normal,
        x_axis,
        major_radius: major,
        minor_radius: minor,
        start_angle,
        end_angle,
    }))
}
