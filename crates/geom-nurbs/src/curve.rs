//! NURBS 曲线：求值、1/2 阶导数、弧长、最近点、自适应折线化。
//!
//! 有理曲线在 `geom-core` 中是「欧氏控制点 + 权重」；本模块内部升到齐次坐标
//! `(w*x, w*y, w*z, w)` 做 de Boor，再按有理曲线的商法则还原欧氏导数：
//!
//! ```text
//! C = A_xyz / A_w
//! C^(k) = (A_xyz^(k) - Σ_{i=1..k} binom(k,i) A_w^(i) C^(k-i)) / A_w
//! ```
//!
//! 周期曲线：参数自动按一个周期取模；非周期曲线把参数夹到结点域内，便于三角化
//! 在边界上安全求值。

use std::f64::consts::FRAC_PI_2;

use geom_core::math::{Point3, Vec3};
use geom_core::{ArcCurve, Curve, LineCurve, NurbsCurve, PolylineCurve};

use crate::basis::{basis_derivatives, basis_functions, find_span, nonzero_spans};
use crate::error::{NurbsError, NurbsResult};
use crate::gauss::{gauss_legendre, integrate};

/// 曲线参数域 `[U[p], U[n+1]]`（同时做基本结构检查）。
pub fn curve_domain(curve: &NurbsCurve) -> NurbsResult<[f64; 2]> {
    validate_structure(curve)?;
    Ok([
        curve.knots[curve.degree],
        curve.knots[curve.control_points.len()],
    ])
}

fn validate_structure(curve: &NurbsCurve) -> NurbsResult<()> {
    let control_count = curve.control_points.len();
    if curve.degree == 0 {
        return Err(NurbsError::new("curve.degree", "NURBS 曲线次数必须 >= 1"));
    }
    if control_count < curve.degree + 1 {
        return Err(NurbsError::new(
            "curve.degree",
            format!(
                "控制点数 {control_count} 小于 degree + 1 = {}",
                curve.degree + 1
            ),
        ));
    }
    let expected = control_count + curve.degree + 1;
    if curve.knots.len() != expected {
        return Err(NurbsError::new(
            "curve.knot-count",
            format!(
                "结点数 {} 不等于控制点数 {control_count} + degree {} + 1 = {expected}",
                curve.knots.len(),
                curve.degree
            ),
        ));
    }
    if let Some(index) = curve.knots.iter().position(|knot| !knot.is_finite()) {
        return Err(NurbsError::new(
            "curve.knot-finite",
            format!("结点向量在 {index} 处存在非有限值"),
        ));
    }
    if let Some(index) = curve
        .knots
        .windows(2)
        .position(|window| window[0] > window[1])
    {
        return Err(NurbsError::new(
            "curve.knot-order",
            format!("结点向量在 {index} 处非单调不减"),
        ));
    }
    if curve.knots[curve.degree] >= curve.knots[control_count] {
        return Err(NurbsError::new("curve.domain", "曲线参数域长度必须为正"));
    }
    if curve.rational {
        if curve.weights.len() != control_count {
            return Err(NurbsError::new(
                "curve.weights",
                format!(
                    "有理曲线权重数 {} 与控制点数 {control_count} 不一致",
                    curve.weights.len()
                ),
            ));
        }
        for (index, weight) in curve.weights.iter().enumerate() {
            if !weight.is_finite() || *weight <= 0.0 {
                return Err(NurbsError::new(
                    "curve.weights",
                    format!("权重 [{index}] 必须是有限正数，实际为 {weight}"),
                ));
            }
        }
    } else if !curve.weights.is_empty() {
        return Err(NurbsError::new(
            "curve.weights",
            "非有理曲线的 weights 必须为空",
        ));
    }
    for (index, point) in curve.control_points.iter().enumerate() {
        if !point.is_finite() {
            return Err(NurbsError::new(
                "curve.control-points",
                format!("控制点 [{index}] 必须是有限数"),
            ));
        }
    }
    Ok(())
}

/// 把参数夹到/绕回参数域。
fn normalize_parameter(curve: &NurbsCurve, domain: [f64; 2], parameter: f64) -> f64 {
    let [start, end] = domain;
    if curve.periodic {
        let period = end - start;
        if period > 0.0 {
            return start + (parameter - start).rem_euclid(period);
        }
    }
    if parameter < start {
        start
    } else if parameter > end {
        end
    } else {
        parameter
    }
}

/// 齐次控制点 `[w*x, w*y, w*z, w]`。
pub(crate) fn homogeneous_points(curve: &NurbsCurve) -> Vec<[f64; 4]> {
    curve
        .control_points
        .iter()
        .enumerate()
        .map(|(index, point)| {
            let weight = if curve.rational {
                curve.weights[index]
            } else {
                1.0
            };
            [point.x * weight, point.y * weight, point.z * weight, weight]
        })
        .collect()
}

/// 由齐次控制点还原欧氏控制点 + 权重。
pub(crate) fn from_homogeneous_points(
    points: &[[f64; 4]],
    rational: bool,
) -> (Vec<Point3>, Vec<f64>) {
    let mut control_points = Vec::with_capacity(points.len());
    let mut weights = Vec::with_capacity(points.len());
    for point in points {
        let weight = point[3];
        if weight == 0.0 {
            control_points.push(Point3::new(point[0], point[1], point[2]));
            weights.push(1.0);
        } else {
            control_points.push(Point3::new(
                point[0] / weight,
                point[1] / weight,
                point[2] / weight,
            ));
            weights.push(weight);
        }
    }
    if !rational {
        weights.clear();
    }
    (control_points, weights)
}

/// 二项式系数 `C(n, k)`（n 很小，逐项乘除避免溢出）。
pub(crate) fn binomial(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.0;
    }
    let k = k.min(n - k);
    let mut value = 1.0;
    for i in 0..k {
        value *= (n - i) as f64 / (i + 1) as f64;
    }
    value
}

/// 曲线求值。`t` 可以是参数域外的数：周期曲线按周期取模，非周期曲线夹到端点。
pub fn evaluate(curve: &NurbsCurve, parameter: f64) -> NurbsResult<Point3> {
    let domain = curve_domain(curve)?;
    if !parameter.is_finite() {
        return Err(NurbsError::new("curve.parameter", "参数必须是有限数"));
    }
    let u = normalize_parameter(curve, domain, parameter);
    let degree = curve.degree;
    let control_count = curve.control_points.len();
    let span = find_span(control_count - 1, degree, u, &curve.knots);
    let mut basis = vec![0.0; degree + 1];
    basis_functions(span, u, degree, &curve.knots, &mut basis);
    // 只取当前 span 的 p+1 个控制点：周期曲线的控制点可能很多，
    // 每次求值都构造整条齐次控制点会带来不必要的分配。
    let mut numerator = [0.0_f64; 4];
    for (index, value) in basis.iter().enumerate() {
        let control = span - degree + index;
        let weight = if curve.rational {
            curve.weights[control]
        } else {
            1.0
        };
        let point = curve.control_points[control];
        let factor = value * weight;
        numerator[0] += factor * point.x;
        numerator[1] += factor * point.y;
        numerator[2] += factor * point.z;
        numerator[3] += factor;
    }
    if numerator[3] == 0.0 {
        return Err(NurbsError::new(
            "curve.zero-weight",
            format!("参数 {u} 处的齐次权重为 0，无法还原欧氏点"),
        ));
    }
    Ok(Point3::new(
        numerator[0] / numerator[3],
        numerator[1] / numerator[3],
        numerator[2] / numerator[3],
    ))
}

/// 曲线 0..=`order` 阶导数；返回长度 `order + 1`，`[0]` 是点、`[1]` 是一阶导数。
pub fn derivatives(curve: &NurbsCurve, parameter: f64, order: usize) -> NurbsResult<Vec<Vec3>> {
    let domain = curve_domain(curve)?;
    if !parameter.is_finite() {
        return Err(NurbsError::new("curve.parameter", "参数必须是有限数"));
    }
    let u = normalize_parameter(curve, domain, parameter);
    let degree = curve.degree;
    let control_count = curve.control_points.len();
    let span = find_span(control_count - 1, degree, u, &curve.knots);
    let basis_derivatives = basis_derivatives(span, u, degree, order, &curve.knots);

    // A^(k)（齐次）；同样只展开当前 span 的 p+1 个控制点。
    let mut homogeneous = vec![[0.0_f64; 4]; order + 1];
    for (index, _) in basis_derivatives[0].iter().enumerate() {
        let control = span - degree + index;
        let weight = if curve.rational {
            curve.weights[control]
        } else {
            1.0
        };
        let point = curve.control_points[control];
        let local = [point.x * weight, point.y * weight, point.z * weight, weight];
        for (k, row) in basis_derivatives.iter().enumerate() {
            let value = row[index];
            for axis in 0..4 {
                homogeneous[k][axis] += value * local[axis];
            }
        }
    }
    let weight = homogeneous[0][3];
    if weight == 0.0 {
        return Err(NurbsError::new(
            "curve.zero-weight",
            format!("参数 {u} 处的齐次权重为 0，无法还原欧氏导数"),
        ));
    }

    let mut result = vec![Vec3::ZERO; order + 1];
    result[0] = Vec3::new(
        homogeneous[0][0] / weight,
        homogeneous[0][1] / weight,
        homogeneous[0][2] / weight,
    );
    for k in 1..=order {
        let mut value = Vec3::new(homogeneous[k][0], homogeneous[k][1], homogeneous[k][2]);
        for i in 1..=k {
            let factor = binomial(k, i) * homogeneous[i][3];
            value -= result[k - i] * factor;
        }
        result[k] = value / weight;
    }
    Ok(result)
}

/// 一阶切向量（未单位化）。
pub fn tangent(curve: &NurbsCurve, parameter: f64) -> NurbsResult<Vec3> {
    Ok(derivatives(curve, parameter, 1)?[1])
}

/// 曲线弧长。
///
/// `tolerance` 是绝对长度误差目标；每个非零结点区间用 8/16 点 Gauss 做误差
/// 估计并自适应二分。对直线/有理圆这类低次曲线通常一次就到机器精度。
pub fn arc_length(curve: &NurbsCurve, tolerance: f64) -> NurbsResult<f64> {
    let domain = curve_domain(curve)?;
    arc_length_between(curve, domain[0], domain[1], tolerance)
}

/// `[start, end]` 区间上的弧长（不处理跨越周期的循环，调用方给同周期内区间）。
pub fn arc_length_between(
    curve: &NurbsCurve,
    start: f64,
    end: f64,
    tolerance: f64,
) -> NurbsResult<f64> {
    let domain = curve_domain(curve)?;
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(NurbsError::new(
            "curve.tolerance",
            format!("弧长容差必须是有限正数，实际为 {tolerance}"),
        ));
    }
    if !start.is_finite() || !end.is_finite() {
        return Err(NurbsError::new(
            "curve.parameter",
            "弧长积分端点必须是有限数",
        ));
    }
    if end == start {
        return Ok(0.0);
    }
    let (low, high) = if start <= end {
        (start.max(domain[0]), end.min(domain[1]))
    } else {
        (end.max(domain[0]), start.min(domain[1]))
    };
    if high <= low {
        return Ok(0.0);
    }
    let tolerance = tolerance.max(1e-15);
    let nodes8 = gauss_legendre(8);
    let nodes16 = gauss_legendre(16);
    let total_span = high - low;
    let mut total = 0.0;
    for (a, b) in nonzero_spans(&curve.knots, curve.degree, curve.control_points.len()) {
        let span_start = a.max(low);
        let span_end = b.min(high);
        if span_end <= span_start {
            continue;
        }
        let span_tolerance = tolerance * (span_end - span_start) / total_span;
        total += integrate_span(
            curve,
            &nodes8,
            &nodes16,
            span_start,
            span_end,
            span_tolerance,
            0,
        )?;
    }
    Ok(total)
}

fn speed(curve: &NurbsCurve, parameter: f64) -> f64 {
    derivatives(curve, parameter, 1)
        .map(|values| values[1].length())
        .unwrap_or(0.0)
}

#[allow(clippy::too_many_arguments)]
fn integrate_span(
    curve: &NurbsCurve,
    nodes8: &[(f64, f64)],
    nodes16: &[(f64, f64)],
    a: f64,
    b: f64,
    tolerance: f64,
    depth: usize,
) -> NurbsResult<f64> {
    let coarse = integrate(nodes8, a, b, |u| speed(curve, u));
    let fine = integrate(nodes16, a, b, |u| speed(curve, u));
    if depth >= 12 || (fine - coarse).abs() <= tolerance * (1.0 + fine.abs()) {
        return Ok(fine);
    }
    let middle = 0.5 * (a + b);
    let left = integrate_span(
        curve,
        nodes8,
        nodes16,
        a,
        middle,
        tolerance * 0.5,
        depth + 1,
    )?;
    let right = integrate_span(
        curve,
        nodes8,
        nodes16,
        middle,
        b,
        tolerance * 0.5,
        depth + 1,
    )?;
    Ok(left + right)
}

/// 最近点投影结果。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CurveProjection {
    /// 曲线参数。
    pub parameter: f64,
    /// 曲线上对应点。
    pub point: Point3,
    /// 到目标点的距离。
    pub distance: f64,
}

/// 最近点投影选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ProjectionOptions {
    /// 每个结点区间的采样数（用于找局部极小值初值）。
    pub samples_per_span: usize,
    /// 参数收敛容差（相对参数域长度）。
    pub parameter_tolerance: f64,
    /// Newton 最大迭代次数。
    pub max_iterations: usize,
}

impl Default for ProjectionOptions {
    fn default() -> Self {
        Self {
            samples_per_span: 8,
            parameter_tolerance: 1e-12,
            max_iterations: 64,
        }
    }
}

/// 求曲线上离 `target` 最近的点。
///
/// 先在每个结点区间均匀采样找局部极小值（含端点），再用 Newton 解
/// `(C(t) - P)·C'(t) = 0`；周期曲线参数按周期取模。
pub fn closest_point(
    curve: &NurbsCurve,
    target: Point3,
    options: ProjectionOptions,
) -> NurbsResult<CurveProjection> {
    let domain = curve_domain(curve)?;
    if !target.is_finite() {
        return Err(NurbsError::new("curve.target", "目标点必须是有限数"));
    }
    let spans = nonzero_spans(&curve.knots, curve.degree, curve.control_points.len());
    let samples = options.samples_per_span.max(1);
    let mut candidates: Vec<f64> = Vec::new();
    for (a, b) in &spans {
        let mut values = Vec::with_capacity(samples + 1);
        for step in 0..=samples {
            let t = a + (b - a) * step as f64 / samples as f64;
            let point = evaluate(curve, t)?;
            let distance = point.distance_to(target);
            values.push((t, distance));
        }
        for index in 0..values.len() {
            let left = index
                .checked_sub(1)
                .map(|i| values[i].1)
                .unwrap_or(f64::INFINITY);
            let right = values
                .get(index + 1)
                .map(|value| value.1)
                .unwrap_or(f64::INFINITY);
            if values[index].1 <= left && values[index].1 <= right {
                candidates.push(values[index].0);
            }
        }
    }
    candidates.push(domain[0]);
    candidates.push(domain[1]);

    let mut best: Option<CurveProjection> = None;
    for mut parameter in candidates {
        parameter = refine_projection(curve, target, parameter, domain, &options)?;
        let point = evaluate(curve, parameter)?;
        let distance = point.distance_to(target);
        if best.map_or(true, |current| distance < current.distance) {
            best = Some(CurveProjection {
                parameter,
                point,
                distance,
            });
        }
    }
    best.ok_or_else(|| NurbsError::new("curve.projection", "曲线没有可投影的参数区间"))
}

fn refine_projection(
    curve: &NurbsCurve,
    target: Point3,
    start: f64,
    domain: [f64; 2],
    options: &ProjectionOptions,
) -> NurbsResult<f64> {
    let scale = (domain[1] - domain[0]).abs().max(1.0);
    let mut parameter = start;
    for _ in 0..options.max_iterations {
        let values = derivatives(curve, parameter, 2)?;
        let point = values[0];
        let first = values[1];
        let second = values[2];
        let difference = point - target.to_vec3();
        let numerator = difference.dot(first);
        let denominator = first.dot(first) + difference.dot(second);
        if !denominator.is_finite() || denominator.abs() < 1e-18 {
            break;
        }
        let mut next = parameter - numerator / denominator;
        if !next.is_finite() {
            break;
        }
        if curve.periodic {
            let period = domain[1] - domain[0];
            next = domain[0] + (next - domain[0]).rem_euclid(period);
        } else {
            next = next.clamp(domain[0], domain[1]);
        }
        let step = (next - parameter).abs();
        parameter = next;
        if step <= options.parameter_tolerance * scale {
            break;
        }
    }
    Ok(parameter)
}

/// 自适应折线化选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PolylineOptions {
    /// 弦高误差上限（模型单位）。
    pub chord_tolerance: f64,
    /// 相邻段落切向夹角上限（弧度）。
    pub angle_tolerance: f64,
    /// 递归最大深度。
    pub max_depth: usize,
    /// 每个结点区间的最少分段数。
    pub min_segments: usize,
}

impl Default for PolylineOptions {
    fn default() -> Self {
        Self {
            chord_tolerance: 1e-3,
            angle_tolerance: 0.35,
            max_depth: 20,
            min_segments: 1,
        }
    }
}

/// 折线化结果：参数与点一一对应。
#[derive(Clone, Debug, PartialEq)]
pub struct CurvePolyline {
    pub parameters: Vec<f64>,
    pub points: Vec<Point3>,
}

impl CurvePolyline {
    pub fn len(&self) -> usize {
        self.points.len()
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    /// 折线总长（弦长和）。
    pub fn length(&self) -> f64 {
        self.points
            .windows(2)
            .map(|pair| pair[0].distance_to(pair[1]))
            .sum()
    }
}

/// 自适应折线化（弦高 + 切向角双准则）。
pub fn adaptive_polyline(
    curve: &NurbsCurve,
    options: PolylineOptions,
) -> NurbsResult<CurvePolyline> {
    let domain = curve_domain(curve)?;
    let spans = nonzero_spans(&curve.knots, curve.degree, curve.control_points.len());
    if spans.is_empty() {
        return Err(NurbsError::new("curve.domain", "曲线没有非零结点区间"));
    }
    let mut parameters = vec![domain[0]];
    let mut points = vec![evaluate(curve, domain[0])?];
    let mut last_parameter = domain[0];
    let mut last_point = points[0];
    let segments_per_span = options.min_segments.max(1);
    for (span_start, span_end) in spans {
        for index in 0..segments_per_span {
            let start =
                span_start + (span_end - span_start) * index as f64 / segments_per_span as f64;
            let end = span_start
                + (span_end - span_start) * (index + 1) as f64 / segments_per_span as f64;
            if index == 0 && (start - last_parameter).abs() < f64::EPSILON {
                // 与上一个区间的终点重合，跳过重复点。
            } else if (start - last_parameter).abs() > f64::EPSILON {
                let start_point = evaluate(curve, start)?;
                parameters.push(start);
                points.push(start_point);
                last_point = start_point;
            }
            let end_point = evaluate(curve, end)?;
            refine_segment(
                curve,
                start,
                last_point,
                end,
                end_point,
                &options,
                0,
                &mut parameters,
                &mut points,
            )?;
            last_parameter = end;
            last_point = end_point;
        }
    }
    Ok(CurvePolyline { parameters, points })
}

#[allow(clippy::too_many_arguments)]
fn refine_segment(
    curve: &NurbsCurve,
    start: f64,
    start_point: Point3,
    end: f64,
    end_point: Point3,
    options: &PolylineOptions,
    depth: usize,
    parameters: &mut Vec<f64>,
    points: &mut Vec<Point3>,
) -> NurbsResult<()> {
    let middle = 0.5 * (start + end);
    let middle_point = evaluate(curve, middle)?;
    let chord_middle = start_point.lerp(end_point, 0.5);
    let deviation = middle_point.distance_to(chord_middle);
    let start_tangent = tangent(curve, start)?;
    let end_tangent = tangent(curve, end)?;
    let angle = if start_tangent.length() > 1e-15 && end_tangent.length() > 1e-15 {
        (start_tangent
            .normalized()
            .unwrap()
            .dot(end_tangent.normalized().unwrap()))
        .clamp(-1.0, 1.0)
        .acos()
    } else {
        0.0
    };
    let acceptable = deviation <= options.chord_tolerance && angle <= options.angle_tolerance;
    if acceptable || depth >= options.max_depth || points.len() >= 2_000_000 {
        parameters.push(end);
        points.push(end_point);
        return Ok(());
    }
    refine_segment(
        curve,
        start,
        start_point,
        middle,
        middle_point,
        options,
        depth + 1,
        parameters,
        points,
    )?;
    refine_segment(
        curve,
        middle,
        middle_point,
        end,
        end_point,
        options,
        depth + 1,
        parameters,
        points,
    )
}

/// 曲线是否闭合（首末点重合，按 `scale` 的容差判断）。
pub fn is_closed(curve: &NurbsCurve, scale: f64) -> NurbsResult<bool> {
    if !scale.is_finite() || scale <= 0.0 {
        return Err(NurbsError::new(
            "curve.tolerance",
            format!("闭合判定容差必须是有限正数，实际为 {scale}"),
        ));
    }
    let domain = curve_domain(curve)?;
    let start = evaluate(curve, domain[0])?;
    let end = evaluate(curve, domain[1])?;
    Ok(start.distance_to(end) <= scale.max(1e-12))
}

/* ─────────────── 任意曲线（Line/Arc/Polyline/Nurbs）统一入口 ─────────────── */
//
// 编辑算子与曲线-曲面求交都面向 `geom_core::Curve`：这里给出统一的参数域、
// 求值/切向与「转成 NURBS」的入口，避免每个算子各自重复 match。
// 约定：`reversed` 只表示使用方向，不改变几何自然参数化；求值/求交按自然方向。

/// 折线实际参与求值的点列：`closed` 为真且首末点不重合时补上闭合点。
fn polyline_points(polyline: &PolylineCurve) -> Vec<Point3> {
    let mut points = polyline.points.clone();
    if polyline.closed {
        if let (Some(first), Some(last)) = (points.first().copied(), points.last().copied()) {
            if first.distance_to(last) > 0.0 {
                points.push(first);
            }
        }
    }
    points
}

/// 曲线的自然参数域：Line/Polyline 为 `[0,1]`，Arc/Ellipse 为角度区间，
/// PolyCurve 为总参数域，NURBS 为结点域。
///
/// 返回 `None` 表示曲线结构非法（例如结点数不足）；需要错误信息时用
/// [`to_nurbs`] 或 [`crate::curve::curve_domain`]。
pub fn any_domain(curve: &Curve) -> Option<[f64; 2]> {
    match curve {
        Curve::Line(_) => Some([0.0, 1.0]),
        Curve::Arc(arc) => Some([arc.start_angle, arc.end_angle]),
        Curve::Ellipse(ellipse) => Some([ellipse.start_angle, ellipse.end_angle]),
        Curve::Polyline(_) => Some([0.0, 1.0]),
        Curve::PolyCurve(polycurve) => crate::polycurve::domain(polycurve).ok(),
        Curve::Nurbs(nurbs) => curve_domain(nurbs).ok(),
    }
}

/// 任意曲线求值。Line/Polyline 参数夹到 `[0,1]`，Arc/Ellipse 按角度直接求值，
/// PolyCurve 按段映射。
pub fn evaluate_any(curve: &Curve, parameter: f64) -> NurbsResult<Point3> {
    if !parameter.is_finite() {
        return Err(NurbsError::new("curve.parameter", "参数必须是有限数"));
    }
    match curve {
        Curve::Line(line) => {
            let t = parameter.clamp(0.0, 1.0);
            Ok(line.start.lerp(line.end, t))
        }
        Curve::Arc(arc) => Ok(arc.point_at(parameter)),
        Curve::Ellipse(ellipse) => crate::ellipse::evaluate(ellipse, parameter),
        Curve::Polyline(polyline) => {
            let points = polyline_points(polyline);
            match points.len() {
                0 => Err(NurbsError::new("curve.empty", "折线没有点")),
                1 => Ok(points[0]),
                count => {
                    let segments = count - 1;
                    let scaled = parameter.clamp(0.0, 1.0) * segments as f64;
                    let index = (scaled.floor() as usize).min(segments - 1);
                    let local = scaled - index as f64;
                    Ok(points[index].lerp(points[index + 1], local))
                }
            }
        }
        Curve::PolyCurve(polycurve) => crate::polycurve::evaluate(polycurve, parameter),
        Curve::Nurbs(nurbs) => evaluate(nurbs, parameter),
    }
}

/// 任意曲线的一阶切向量（未单位化）。
pub fn tangent_any(curve: &Curve, parameter: f64) -> NurbsResult<Vec3> {
    Ok(derivatives_any(curve, parameter, 1)?[1])
}

/// 任意曲线 0..=`order` 阶导数（解析曲线走解析式，NURBS 走 de Boor）。
pub fn derivatives_any(curve: &Curve, parameter: f64, order: usize) -> NurbsResult<Vec<Vec3>> {
    if !parameter.is_finite() {
        return Err(NurbsError::new("curve.parameter", "参数必须是有限数"));
    }
    match curve {
        Curve::Line(line) => {
            let mut result = vec![Vec3::ZERO; order + 1];
            let t = parameter.clamp(0.0, 1.0);
            result[0] =
                Vec3::new(line.start.x, line.start.y, line.start.z) + (line.end - line.start) * t;
            if order >= 1 {
                result[1] = line.end - line.start;
            }
            Ok(result)
        }
        Curve::Arc(arc) => {
            let y_axis = arc.normal.cross(arc.x_axis);
            let (sine, cosine) = parameter.sin_cos();
            let mut result = Vec::with_capacity(order + 1);
            for k in 0..=order {
                let value = match k % 4 {
                    0 => arc.x_axis * (arc.radius * cosine) + y_axis * (arc.radius * sine),
                    1 => arc.x_axis * (-arc.radius * sine) + y_axis * (arc.radius * cosine),
                    2 => arc.x_axis * (-arc.radius * cosine) + y_axis * (-arc.radius * sine),
                    _ => arc.x_axis * (arc.radius * sine) + y_axis * (-arc.radius * cosine),
                };
                if k == 0 {
                    result.push(Vec3::new(arc.center.x, arc.center.y, arc.center.z) + value);
                } else {
                    result.push(value);
                }
            }
            Ok(result)
        }
        Curve::Ellipse(ellipse) => crate::ellipse::derivatives(ellipse, parameter, order),
        Curve::Polyline(polyline) => {
            let points = polyline_points(polyline);
            let mut result = vec![Vec3::ZERO; order + 1];
            if points.is_empty() {
                return Err(NurbsError::new("curve.empty", "折线没有点"));
            }
            if points.len() == 1 {
                result[0] = points[0].to_vec3();
                return Ok(result);
            }
            let segments = points.len() - 1;
            let scaled = parameter.clamp(0.0, 1.0) * segments as f64;
            let index = (scaled.floor() as usize).min(segments - 1);
            let local = scaled - index as f64;
            let point = points[index].lerp(points[index + 1], local);
            result[0] = Vec3::new(point.x, point.y, point.z);
            if order >= 1 {
                result[1] = (points[index + 1] - points[index]) * segments as f64;
            }
            Ok(result)
        }
        Curve::PolyCurve(polycurve) => crate::polycurve::derivatives(polycurve, parameter, order),
        Curve::Nurbs(nurbs) => derivatives(nurbs, parameter, order),
    }
}

/// 任意曲线的弧长。
pub fn arc_length_any(curve: &Curve, tolerance: f64) -> NurbsResult<f64> {
    match curve {
        Curve::Line(line) => Ok(line.start.distance_to(line.end)),
        Curve::Arc(arc) => Ok(arc.radius * (arc.end_angle - arc.start_angle).abs()),
        Curve::Ellipse(ellipse) => crate::ellipse::arc_length(ellipse, tolerance),
        Curve::Polyline(polyline) => {
            let points = polyline_points(polyline);
            Ok(points
                .windows(2)
                .map(|pair| pair[0].distance_to(pair[1]))
                .sum())
        }
        Curve::PolyCurve(polycurve) => crate::polycurve::arc_length(polycurve, tolerance),
        Curve::Nurbs(nurbs) => arc_length(nurbs, tolerance),
    }
}

/// 把任意曲线转成 NURBS：
/// - `Line`/`Polyline` → 一次 NURBS（结点域均为 `[0,1]`，折线闭合时补闭合点）；
/// - `Arc` → 有理二次 NURBS，按 ≤ 90° 分段（每段是精确圆弧，
///   `P1 = P0 + P'(θ0)·tan(Δ/2)`、权重 `cos(Δ/2)`）；
/// - `Ellipse` → 同 `Arc` 的仿射版本（有理二次精确）；
/// - `PolyCurve` → 逐段升次后拼成单条 clamped NURBS（段边界 C0，参数域保持）；
/// - `Nurbs` → 校验后原样返回。
///
/// 圆弧/椭圆转换假设 `x_axis`/`normal` 单位正交（OpenNURBS 语义）；若轴被缩放，
/// 结果仍按 `point_at` 的解析轨迹构造，但不再是有理精确表示。
pub fn to_nurbs(curve: &Curve) -> NurbsResult<NurbsCurve> {
    match curve {
        Curve::Line(line) => line_to_nurbs(line),
        Curve::Arc(arc) => arc_to_nurbs(arc),
        Curve::Ellipse(ellipse) => crate::ellipse::to_nurbs(ellipse),
        Curve::Polyline(polyline) => polyline_to_nurbs(polyline),
        Curve::PolyCurve(polycurve) => crate::polycurve::to_nurbs(polycurve),
        Curve::Nurbs(nurbs) => {
            curve_domain(nurbs)?;
            Ok(nurbs.clone())
        }
    }
}

fn line_to_nurbs(line: &LineCurve) -> NurbsResult<NurbsCurve> {
    if line.start.distance_to(line.end) <= 0.0 {
        return Err(NurbsError::new(
            "curve.degenerate",
            "直线起止点重合，无法表示几何",
        ));
    }
    Ok(NurbsCurve {
        reversed: line.reversed,
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![line.start, line.end],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    })
}

fn polyline_to_nurbs(polyline: &PolylineCurve) -> NurbsResult<NurbsCurve> {
    let points = polyline_points(polyline);
    if points.len() < 2 {
        return Err(NurbsError::new(
            "curve.degenerate",
            "折线少于 2 个点，无法表示几何",
        ));
    }
    let count = points.len();
    let mut knots = Vec::with_capacity(count + 2);
    knots.push(0.0);
    knots.push(0.0);
    for index in 1..count - 1 {
        knots.push(index as f64 / (count - 1) as f64);
    }
    knots.push(1.0);
    knots.push(1.0);
    Ok(NurbsCurve {
        reversed: polyline.reversed,
        degree: 1,
        knots,
        control_points: points,
        weights: Vec::new(),
        rational: false,
        closed: polyline.closed,
        periodic: false,
    })
}

fn arc_to_nurbs(arc: &ArcCurve) -> NurbsResult<NurbsCurve> {
    if !arc.radius.is_finite() || arc.radius <= 0.0 {
        return Err(NurbsError::new(
            "curve.arc-radius",
            format!("圆弧半径必须是有限正数，实际为 {}", arc.radius),
        ));
    }
    if !arc.start_angle.is_finite() || !arc.end_angle.is_finite() {
        return Err(NurbsError::new("curve.arc-angle", "圆弧起止角必须是有限数"));
    }
    if arc.normal.length_squared() <= 0.0 || !arc.normal.is_finite() {
        return Err(NurbsError::new(
            "curve.arc-normal",
            "圆弧 normal 必须是有限非零向量",
        ));
    }
    if arc.x_axis.length_squared() <= 0.0 || !arc.x_axis.is_finite() {
        return Err(NurbsError::new(
            "curve.arc-axis",
            "圆弧 x_axis 必须是有限非零向量",
        ));
    }
    let sweep = arc.end_angle - arc.start_angle;
    if sweep.abs() <= f64::EPSILON {
        return Err(NurbsError::new(
            "curve.degenerate",
            "圆弧起止角相同，无法表示几何",
        ));
    }
    let y_axis = arc.normal.cross(arc.x_axis);
    let point = |angle: f64| arc.point_at(angle);
    let derivative =
        |angle: f64| arc.x_axis * (-arc.radius * angle.sin()) + y_axis * (arc.radius * angle.cos());

    let segment_count = ((sweep.abs() / (FRAC_PI_2 + 1e-12)).ceil() as usize).max(1);
    let delta = sweep / segment_count as f64;
    let mut control_points = Vec::with_capacity(2 * segment_count + 1);
    let mut weights = Vec::with_capacity(2 * segment_count + 1);
    control_points.push(point(arc.start_angle));
    weights.push(1.0);
    for index in 0..segment_count {
        let angle = arc.start_angle + delta * index as f64;
        let next_angle = angle + delta;
        let middle_weight = (0.5 * delta).cos();
        // 两端切线的交点：P0 + P'(θ0)·tan(Δ/2)。
        let handle = point(angle) + derivative(angle) * (0.5 * delta).tan();
        control_points.push(handle);
        weights.push(middle_weight);
        control_points.push(point(next_angle));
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
        reversed: arc.reversed,
        degree: 2,
        knots,
        control_points,
        weights,
        rational: true,
        closed,
        periodic: false,
    })
}
