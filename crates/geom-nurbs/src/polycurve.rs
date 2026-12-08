//! 复合曲线：段参数映射、接点连续性检查、逐段弧长/最近点与拼接成单 NURBS。
//!
//! 不变量（与 `geom_core::PolyCurve` 一致）：`segmentDomains` 首尾相接、严格
//! 递增；新建时每段区间长度 = 该段自然参数域长度，trim/split 出来的子段允许
//! 比例缩放。所以“全局参数 → 段内参数”是
//! `local = naturalStart + (t - globalStart) · naturalSpan/globalSpan`；
//! 求导时按 `d(local)/d(global)` 链式缩放。
//!
//! 拼接成单 NURBS（[`to_nurbs`]）时**不丢几何**：
//! 1. 每段先转 NURBS 并拆成 Bézier 段；
//! 2. 在齐次坐标里把每段升到最大次数（升次不改变参数化）；
//! 3. 按段边界共享端点串成一条 clamped NURBS，内部结点重数 = 次数（C0）。
//!
//! 段边界在总参数域中的位置保持原值。周期段无法映射为单张量参数域，显式报错。

use geom_core::{Curve, NurbsCurve, Point3, PolyCurve, PolyCurveContinuity, Vec3};

use crate::curve::{
    any_domain, arc_length_any, derivatives_any, evaluate_any, tangent_any,
    to_nurbs as curve_to_nurbs, CurveProjection, ProjectionOptions,
};
use crate::error::{NurbsError, NurbsResult};

/// 一段 Bézier 的齐次控制点 `[x·w, y·w, z·w, w]`。
type HomogeneousSpan = Vec<[f64; 4]>;
/// Bézier 拆分结果：(结点断点, 每段齐次控制点)。
type BezierSpans = (Vec<f64>, Vec<HomogeneousSpan>);

/// 一段曲线的 Bézier 拆分结果：(结点断点, 每段齐次控制点, 该段 NURBS 参数域)。
type SegmentBezierSpans = (Vec<f64>, Vec<HomogeneousSpan>, [f64; 2]);

/// 结构校验。
pub fn validate(polycurve: &PolyCurve) -> NurbsResult<()> {
    let count = polycurve.segments.len();
    if count == 0 {
        return Err(NurbsError::new("polycurve.empty", "复合曲线至少需要 1 段"));
    }
    if polycurve.segment_domains.len() != count {
        return Err(NurbsError::new(
            "polycurve.domains",
            format!(
                "段数 {count} 与参数域数 {} 不一致",
                polycurve.segment_domains.len()
            ),
        ));
    }
    if !polycurve.continuity.is_empty() && polycurve.continuity.len() != count - 1 {
        return Err(NurbsError::new(
            "polycurve.continuity",
            format!(
                "接点数应为 {}，实际 {}",
                count - 1,
                polycurve.continuity.len()
            ),
        ));
    }
    for (index, (segment, domain)) in polycurve
        .segments
        .iter()
        .zip(polycurve.segment_domains.iter())
        .enumerate()
    {
        if !domain[0].is_finite() || !domain[1].is_finite() || domain[1] <= domain[0] {
            return Err(NurbsError::new(
                "polycurve.domain",
                format!("第 {index} 段参数域必须有限且递增，实际 {domain:?}"),
            ));
        }
        let natural = any_domain(segment).ok_or_else(|| {
            NurbsError::new(
                "polycurve.segment-domain",
                format!("第 {index} 段的自然参数域非法"),
            )
        })?;
        let natural_span = (natural[1] - natural[0]).abs();
        let span = domain[1] - domain[0];
        if !natural_span.is_finite() || natural_span <= 0.0 {
            return Err(NurbsError::new(
                "polycurve.segment-domain",
                format!("第 {index} 段自然参数域长度必须为正，实际 {natural:?}"),
            ));
        }
        if index > 0 {
            let previous = polycurve.segment_domains[index - 1];
            if (domain[0] - previous[1]).abs() > 1e-12 * span.max(1.0) {
                return Err(NurbsError::new(
                    "polycurve.domain-gap",
                    format!(
                        "第 {index} 段参数域与上一段不连续：{} vs {}",
                        previous[1], domain[0]
                    ),
                ));
            }
        }
    }
    Ok(())
}

/// 总参数域。
pub fn domain(polycurve: &PolyCurve) -> NurbsResult<[f64; 2]> {
    validate(polycurve)?;
    polycurve
        .domain()
        .ok_or_else(|| NurbsError::new("polycurve.domain", "复合曲线没有有限参数域"))
}

/// 全局参数 → `(段下标, 段内自然参数)`。
pub fn segment_at(polycurve: &PolyCurve, parameter: f64) -> NurbsResult<(usize, f64)> {
    validate(polycurve)?;
    if !parameter.is_finite() {
        return Err(NurbsError::new("polycurve.parameter", "参数必须是有限数"));
    }
    let index = polycurve.segment_index(parameter).ok_or_else(|| {
        NurbsError::new(
            "polycurve.parameter",
            format!("参数 {parameter} 超出复合曲线参数域"),
        )
    })?;
    let local = polycurve
        .segment_local_parameter(index, parameter)
        .ok_or_else(|| NurbsError::new("polycurve.parameter", "段内参数映射失败"))?;
    Ok((index, local))
}

/// 求值。
pub fn evaluate(polycurve: &PolyCurve, parameter: f64) -> NurbsResult<Point3> {
    let (index, local) = segment_at(polycurve, parameter)?;
    evaluate_any(&polycurve.segments[index], local)
}

/// 段内自然参数对全局参数的比例 `d(local)/d(global)`。
fn segment_parameter_scale(polycurve: &PolyCurve, index: usize) -> NurbsResult<f64> {
    let domain = *polycurve
        .segment_domains
        .get(index)
        .ok_or_else(|| NurbsError::new("polycurve.segment", format!("段下标 {index} 越界")))?;
    let segment = polycurve
        .segments
        .get(index)
        .ok_or_else(|| NurbsError::new("polycurve.segment", format!("段下标 {index} 越界")))?;
    let natural = any_domain(segment)
        .ok_or_else(|| NurbsError::new("polycurve.segment-domain", "段自然参数域非法"))?;
    let global_span = domain[1] - domain[0];
    let natural_span = (natural[1] - natural[0]).abs();
    if !global_span.is_finite()
        || global_span <= 0.0
        || !natural_span.is_finite()
        || natural_span <= 0.0
    {
        return Err(NurbsError::new(
            "polycurve.domain",
            format!("第 {index} 段参数域长度非正（global={global_span}, natural={natural_span}）"),
        ));
    }
    Ok(natural_span / global_span)
}

/// 一阶切向量（未单位化；对总参数域求导）。
pub fn tangent(polycurve: &PolyCurve, parameter: f64) -> NurbsResult<Vec3> {
    let (index, local) = segment_at(polycurve, parameter)?;
    let scale = segment_parameter_scale(polycurve, index)?;
    Ok(tangent_any(&polycurve.segments[index], local)? * scale)
}

/// 0..=`order` 阶导数（对总参数域求导，按 `d(local)/d(global)` 链式缩放）。
pub fn derivatives(polycurve: &PolyCurve, parameter: f64, order: usize) -> NurbsResult<Vec<Vec3>> {
    let (index, local) = segment_at(polycurve, parameter)?;
    let scale = segment_parameter_scale(polycurve, index)?;
    let mut values = derivatives_any(&polycurve.segments[index], local, order)?;
    let mut factor = 1.0;
    for value in values.iter_mut().skip(1) {
        factor *= scale;
        *value = *value * factor;
    }
    Ok(values)
}

/// 弧长：逐段精确/积分后求和。
pub fn arc_length(polycurve: &PolyCurve, tolerance: f64) -> NurbsResult<f64> {
    validate(polycurve)?;
    let mut total = 0.0;
    for segment in &polycurve.segments {
        total += arc_length_any(segment, tolerance)?;
    }
    Ok(total)
}

fn evaluate_in_segment(polycurve: &PolyCurve, index: usize, parameter: f64) -> NurbsResult<Point3> {
    let local = polycurve
        .segment_local_parameter(index, parameter)
        .ok_or_else(|| NurbsError::new("polycurve.parameter", "段内参数映射失败"))?;
    evaluate_any(&polycurve.segments[index], local)
}

/// 最近点：逐段采样 + Newton，返回总参数域中的参数。
pub fn closest_point(
    polycurve: &PolyCurve,
    target: Point3,
    options: ProjectionOptions,
) -> NurbsResult<CurveProjection> {
    let domain = domain(polycurve)?;
    if !target.is_finite() {
        return Err(NurbsError::new("polycurve.target", "目标点必须是有限数"));
    }
    let samples = options.samples_per_span.max(8);
    let mut candidates: Vec<(usize, f64)> = Vec::new();
    for (index, segment_domain) in polycurve.segment_domains.iter().enumerate() {
        let mut distances = Vec::with_capacity(samples + 1);
        let mut parameters = Vec::with_capacity(samples + 1);
        for step in 0..=samples {
            let parameter = if step == samples {
                segment_domain[1]
            } else {
                segment_domain[0]
                    + (segment_domain[1] - segment_domain[0]) * step as f64 / samples as f64
            };
            let point = evaluate_in_segment(polycurve, index, parameter)?;
            distances.push(point.distance_to(target));
            parameters.push(parameter);
        }
        for step in 0..distances.len() {
            let left = step
                .checked_sub(1)
                .map(|i| distances[i])
                .unwrap_or(f64::INFINITY);
            let right = distances.get(step + 1).copied().unwrap_or(f64::INFINITY);
            if distances[step] <= left && distances[step] <= right {
                candidates.push((index, parameters[step]));
            }
        }
        candidates.push((index, segment_domain[0]));
        candidates.push((index, segment_domain[1]));
    }

    let mut best: Option<CurveProjection> = None;
    for (index, start) in candidates {
        let refined = refine_segment_projection(polycurve, index, target, start, domain, &options)?;
        for parameter in [start, refined] {
            let point = evaluate_in_segment(polycurve, index, parameter)?;
            let distance = point.distance_to(target);
            if best.map_or(true, |current| distance < current.distance) {
                best = Some(CurveProjection {
                    parameter,
                    point,
                    distance,
                });
            }
        }
    }
    best.ok_or_else(|| NurbsError::new("polycurve.projection", "复合曲线没有可投影的参数"))
}

fn refine_segment_projection(
    polycurve: &PolyCurve,
    index: usize,
    target: Point3,
    start: f64,
    domain: [f64; 2],
    options: &ProjectionOptions,
) -> NurbsResult<f64> {
    let segment_domain = polycurve.segment_domains[index];
    let scale = (domain[1] - domain[0]).abs().max(1.0);
    let ratio = segment_parameter_scale(polycurve, index)?;
    let mut parameter = start.clamp(segment_domain[0], segment_domain[1]);
    for _ in 0..options.max_iterations {
        let local = polycurve
            .segment_local_parameter(index, parameter)
            .ok_or_else(|| NurbsError::new("polycurve.parameter", "段内参数映射失败"))?;
        let mut values = derivatives_any(&polycurve.segments[index], local, 2)?;
        // Newton 解在总参数域里做，导数按 d(local)/d(global) 链式缩放。
        values[1] = values[1] * ratio;
        values[2] = values[2] * (ratio * ratio);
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
        next = next.clamp(segment_domain[0], segment_domain[1]);
        let step = (next - parameter).abs();
        parameter = next;
        if step <= options.parameter_tolerance * scale {
            break;
        }
    }
    Ok(parameter)
}

/// 检查一个接点的连续性。端点必须相接（G0），单位切向一致时为 G1。
pub fn junction_continuity(
    first: &Curve,
    second: &Curve,
    tolerance: f64,
) -> NurbsResult<PolyCurveContinuity> {
    if !tolerance.is_finite() || tolerance < 0.0 {
        return Err(NurbsError::new(
            "polycurve.tolerance",
            "连续性检查容差必须是非负有限数",
        ));
    }
    let first_domain =
        any_domain(first).ok_or_else(|| NurbsError::new("polycurve.domain", "前一段参数域非法"))?;
    let second_domain = any_domain(second)
        .ok_or_else(|| NurbsError::new("polycurve.domain", "后一段参数域非法"))?;
    let first_end = evaluate_any(first, first_domain[1])?;
    let second_start = evaluate_any(second, second_domain[0])?;
    let gap = first_end.distance_to(second_start);
    if gap > tolerance {
        return Err(NurbsError::new(
            "polycurve.gap",
            format!(
                "接点两段端点距离 {gap} 超过容差 {tolerance}（{first_end:?} / {second_start:?}）"
            ),
        ));
    }
    let first_tangent = tangent_any(first, first_domain[1])?;
    let second_tangent = tangent_any(second, second_domain[0])?;
    let (Some(first_unit), Some(second_unit)) =
        (first_tangent.normalized(), second_tangent.normalized())
    else {
        return Ok(PolyCurveContinuity::G0);
    };
    // cos(夹角) ≥ 1 - 1e-9 视为切向连续（约 4.5e-5 rad）。
    if first_unit.dot(second_unit) >= 1.0 - 1e-9 {
        Ok(PolyCurveContinuity::G1)
    } else {
        Ok(PolyCurveContinuity::G0)
    }
}

/// 逐接点检查连续性（长度 = 段数 - 1）。
pub fn polycurve_continuity(
    polycurve: &PolyCurve,
    tolerance: f64,
) -> NurbsResult<Vec<PolyCurveContinuity>> {
    validate(polycurve)?;
    let mut continuity = Vec::with_capacity(polycurve.segments.len().saturating_sub(1));
    for index in 0..polycurve.segments.len().saturating_sub(1) {
        continuity.push(junction_continuity(
            &polycurve.segments[index],
            &polycurve.segments[index + 1],
            tolerance,
        )?);
    }
    Ok(continuity)
}

/// 由段构造复合曲线：检查所有接点 G0（超差报错），并记录 G0/G1。
pub fn make_polycurve(segments: Vec<Curve>, tolerance: f64) -> NurbsResult<PolyCurve> {
    if segments.is_empty() {
        return Err(NurbsError::new("polycurve.empty", "复合曲线至少需要 1 段"));
    }
    let mut continuity = Vec::with_capacity(segments.len().saturating_sub(1));
    for index in 0..segments.len().saturating_sub(1) {
        continuity.push(junction_continuity(
            &segments[index],
            &segments[index + 1],
            tolerance,
        )?);
    }
    let polycurve = PolyCurve::new(segments, continuity).ok_or_else(|| {
        NurbsError::new(
            "polycurve.construct",
            "复合曲线构造失败（段参数域非法或长度不匹配）",
        )
    })?;
    Ok(polycurve)
}

/* ───────────────────────── 拼接成单 NURBS ───────────────────────── */

/// 齐次控制点 `[x·w, y·w, z·w, w]`。
fn homogeneous_points(curve: &NurbsCurve) -> Vec<[f64; 4]> {
    curve
        .control_points
        .iter()
        .enumerate()
        .map(|(index, point)| {
            let weight = if curve.rational {
                curve.weights.get(index).copied().unwrap_or(1.0)
            } else {
                1.0
            };
            [point.x * weight, point.y * weight, point.z * weight, weight]
        })
        .collect()
}

/// 拆成 Bézier 段：返回 (结点断点, 每段齐次控制点)。
fn bezier_spans(curve: &NurbsCurve) -> NurbsResult<BezierSpans> {
    let degree = curve.degree;
    if degree == 0 {
        return Err(NurbsError::new("polycurve.degree", "拼接要求次数 >= 1"));
    }
    // 把内部每个不同的结点插到重数 = degree，得到独立 Bézier 段。
    let mut decomposed = curve.clone();
    let mut distinct: Vec<f64> = Vec::new();
    for knot in &curve.knots {
        if distinct
            .last()
            .map_or(true, |value| (*value - *knot).abs() > 0.0)
        {
            distinct.push(*knot);
        }
    }
    for knot in distinct
        .iter()
        .skip(1)
        .take(distinct.len().saturating_sub(2))
    {
        let existing = crate::basis::multiplicity(&decomposed.knots, *knot);
        if existing < degree {
            decomposed = crate::knot::insert_knot_times(&decomposed, *knot, degree - existing)?;
        }
    }
    let spans = distinct.len().saturating_sub(1);
    if spans == 0 {
        return Err(NurbsError::new(
            "polycurve.domain",
            "曲线结点没有正长度区间，无法拆分",
        ));
    }
    let points = homogeneous_points(&decomposed);
    let expected = spans * degree + 1;
    if points.len() != expected {
        return Err(NurbsError::new(
            "polycurve.decompose",
            format!(
                "Bézier 拆分后控制点数 {} 不等于段数 {spans} × 次数 {degree} + 1 = {expected}",
                points.len()
            ),
        ));
    }
    let mut result = Vec::with_capacity(spans);
    for span in 0..spans {
        let start = span * degree;
        result.push(points[start..=start + degree].to_vec());
    }
    Ok((distinct, result))
}

/// Bézier 升次一次（齐次坐标，精确）。
fn elevate_once(points: &[[f64; 4]]) -> Vec<[f64; 4]> {
    let degree = points.len() - 1;
    let mut result = vec![[0.0_f64; 4]; points.len() + 1];
    result[0] = points[0];
    result[degree + 1] = points[degree];
    for index in 1..=degree {
        let alpha = index as f64 / (degree + 1) as f64;
        for axis in 0..4 {
            result[index][axis] =
                alpha * points[index - 1][axis] + (1.0 - alpha) * points[index][axis];
        }
    }
    result
}

fn elevate_to(points: &[[f64; 4]], target_degree: usize) -> Vec<[f64; 4]> {
    let mut current = points.to_vec();
    while current.len() - 1 < target_degree {
        current = elevate_once(&current);
    }
    current
}

/// 复合曲线 → 单 NURBS。
///
/// 几何精确（每段升次 + 按段边界拼接，接点 C0），参数域与复合曲线一致；
/// 结点断点包含所有段边界。周期段返回显式错误。
pub fn to_nurbs(polycurve: &PolyCurve) -> NurbsResult<NurbsCurve> {
    validate(polycurve)?;
    let mut per_segment: Vec<SegmentBezierSpans> = Vec::new();
    let mut max_degree = 1;
    for (index, segment) in polycurve.segments.iter().enumerate() {
        let nurbs = curve_to_nurbs(segment)?;
        if nurbs.periodic {
            return Err(NurbsError::new(
                "polycurve.periodic-segment",
                format!("第 {index} 段是周期曲线，无法拼成单张量 NURBS（请先 split 成非周期段）"),
            ));
        }
        if !nurbs.is_clamped() {
            return Err(NurbsError::new(
                "polycurve.clamped",
                format!("第 {index} 段不是 clamped 曲线，无法拼接"),
            ));
        }
        let nurbs_domain = crate::curve::curve_domain(&nurbs)?;
        let (breaks, spans) = bezier_spans(&nurbs)?;
        max_degree = max_degree.max(nurbs.degree);
        per_segment.push((breaks, spans, nurbs_domain));
    }

    // 每段的断点按“NURBS 参数域 → 段全局参数域”线性映射，并在边界处去重。
    let mut breaks: Vec<f64> = Vec::new();
    let mut break_scale = 1.0_f64;
    for (index, (local_breaks, _, nurbs_domain)) in per_segment.iter().enumerate() {
        let global_domain = polycurve.segment_domains[index];
        let global_span = global_domain[1] - global_domain[0];
        let nurbs_span = nurbs_domain[1] - nurbs_domain[0];
        if !nurbs_span.is_finite() || nurbs_span <= 0.0 {
            return Err(NurbsError::new(
                "polycurve.domain",
                format!("第 {index} 段 NURBS 参数域长度为 0"),
            ));
        }
        // 每段参数线性缩放：几何不变（各段是独立 Bézier 链），段边界保留。
        let scale = global_span / nurbs_span;
        for local in local_breaks {
            let global = global_domain[0] + (local - nurbs_domain[0]) * scale;
            break_scale = break_scale.max(global.abs());
            let same = breaks
                .last()
                .is_some_and(|value| (global - *value).abs() <= 1e-12 * break_scale);
            if !same {
                breaks.push(global);
            }
        }
    }
    let span_count = breaks.len().saturating_sub(1);
    if span_count == 0 {
        return Err(NurbsError::new(
            "polycurve.domain",
            "复合曲线没有正长度参数区间",
        ));
    }

    let mut control_points: Vec<[f64; 4]> = Vec::new();
    let mut span_index = 0;
    for (index, (_, spans, _)) in per_segment.iter().enumerate() {
        for span in spans {
            let elevated = elevate_to(span, max_degree);
            if span_index == 0 {
                control_points.extend_from_slice(&elevated);
            } else {
                // 相邻段共享端点：校验后去掉重复首点。
                let previous = *control_points.last().unwrap();
                let scale = previous[3].abs().max(1.0);
                let gap = ((previous[0] - elevated[0][0]).powi(2)
                    + (previous[1] - elevated[0][1]).powi(2)
                    + (previous[2] - elevated[0][2]).powi(2))
                .sqrt();
                if gap > 1e-9 * scale {
                    return Err(NurbsError::new(
                        "polycurve.junction",
                        format!("第 {index} 段与上一段的 Bézier 断点不连续（齐次坐标距离 {gap}）"),
                    ));
                }
                control_points.extend_from_slice(&elevated[1..]);
            }
            span_index += 1;
        }
    }
    let expected = span_count * max_degree + 1;
    if control_points.len() != expected {
        return Err(NurbsError::new(
            "polycurve.control-points",
            format!(
                "拼接后控制点数 {} 不等于段数 {span_count} × 次数 {max_degree} + 1 = {expected}",
                control_points.len()
            ),
        ));
    }

    let mut knots = Vec::with_capacity(control_points.len() + max_degree + 1);
    knots.extend(std::iter::repeat(breaks[0]).take(max_degree + 1));
    for break_value in breaks.iter().skip(1).take(span_count.saturating_sub(1)) {
        knots.extend(std::iter::repeat(*break_value).take(max_degree));
    }
    knots.extend(std::iter::repeat(*breaks.last().unwrap()).take(max_degree + 1));

    let weights: Vec<f64> = control_points.iter().map(|point| point[3]).collect();
    let rational = weights.iter().any(|weight| (weight - 1.0).abs() > 1e-12);
    let control_points: Vec<Point3> = control_points
        .iter()
        .map(|point| {
            if rational {
                Point3::new(
                    point[0] / point[3],
                    point[1] / point[3],
                    point[2] / point[3],
                )
            } else {
                Point3::new(point[0], point[1], point[2])
            }
        })
        .collect();

    Ok(NurbsCurve {
        reversed: polycurve.reversed,
        degree: max_degree,
        knots,
        control_points,
        weights: if rational { weights } else { Vec::new() },
        rational,
        closed: polycurve.closed,
        periodic: false,
    })
}
