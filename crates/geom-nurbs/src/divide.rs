//! 曲线等分：按段数 / 按弧长间距取点。
//!
//! 两个入口都按**弧长**（不是参数）等分，先用解析/自适应 Gauss 求全曲线长度，
//! 再在每个「弧长片」内用二分求参数，最后求值。弧长片边界来自曲线自身的
//! 结构断点（折线顶点、NURBS 结点区间、复合曲线段域），因此二分不会跨过
//! 参数不连续处。
//!
//! 点列口径：
//! - [`divide_curve_by_count`]：`segments = N ≥ 2`。**开放**曲线返回 `N - 1`
//!   个内部分点（不含两个端点）；**闭合**曲线返回 `N` 个点，接缝（起点）只在
//!   第一个点出现一次，不重复首末点。
//! - [`divide_curve_by_distance`]：从起点按 `0, d, 2d, …` 取点（含起点，不包含
//!   曲线终点，除非终点恰好落在整数倍上）；返回 `(点列, 余数)`，余数是最后
//!   一段不足 `d` 的弧长（`total - floor(total/d)·d`，`∈ [0, d)`）。

use geom_core::Curve;

use crate::basis::nonzero_spans;
use crate::curve::{any_domain, arc_length_any, evaluate_any};
use crate::ellipse;
use crate::error::{NurbsError, NurbsResult};

/// 单次等分允许的最大点数（防止 `distance` 过小导致 OOM/超长循环）。
const MAX_DIVISION_POINTS: usize = 2_000_000;

/// 按段数等分曲线（弧长等分）。
///
/// - `segments >= 2`，否则 `curve.divide` 错误；
/// - `tolerance` 必须是有限正数（弧长求解的绝对误差目标，单位同模型）；
/// - 开放曲线返回 `segments - 1` 个内部分点；闭合曲线返回 `segments` 个点，
///   起点（接缝）只出现一次；
/// - 曲线弧长为 0（退化）时返回 `curve.degenerate`。
pub fn divide_curve_by_count(
    curve: &Curve,
    segments: usize,
    tolerance: f64,
) -> NurbsResult<Vec<geom_core::Point3>> {
    if segments < 2 {
        return Err(NurbsError::new(
            "curve.divide",
            format!("按段数等分要求 segments >= 2，实际 {segments}"),
        ));
    }
    validate_tolerance(tolerance)?;
    let total = arc_length_any(curve, tolerance)?;
    if !total.is_finite() || total <= 0.0 {
        return Err(NurbsError::new(
            "curve.degenerate",
            format!("曲线弧长为 {total}，无法等分"),
        ));
    }
    let closed = curve_is_closed(curve, tolerance)?;
    let mut points = Vec::with_capacity(segments);
    if closed {
        for index in 0..segments {
            let target = total * index as f64 / segments as f64;
            points.push(evaluate_any(
                curve,
                parameter_at_length(curve, target, tolerance)?,
            )?);
        }
    } else {
        for index in 1..segments {
            let target = total * index as f64 / segments as f64;
            points.push(evaluate_any(
                curve,
                parameter_at_length(curve, target, tolerance)?,
            )?);
        }
    }
    Ok(points)
}

/// 按弧长间距等分曲线。
///
/// 从起点开始按 `0, d, 2d, …` 取点（含起点）；返回值第二项是不足一个间距的
/// **余数** `total - floor(total / d) · d`，落在 `[0, d)`。不把曲线终点强行
/// 当作等分点（终点只在恰好整除时出现）。
///
/// 错误：`distance` 或 `tolerance` 非有限/非正 → `curve.divide` /
/// `curve.tolerance`；曲线弧长为 0 → `curve.degenerate`；点数超过内部上限
/// → `curve.divide`。
pub fn divide_curve_by_distance(
    curve: &Curve,
    distance: f64,
    tolerance: f64,
) -> NurbsResult<(Vec<geom_core::Point3>, f64)> {
    if !distance.is_finite() || distance <= 0.0 {
        return Err(NurbsError::new(
            "curve.divide",
            format!("按间距等分要求 distance 是有限正数，实际 {distance}"),
        ));
    }
    validate_tolerance(tolerance)?;
    let total = arc_length_any(curve, tolerance)?;
    if !total.is_finite() || total <= 0.0 {
        return Err(NurbsError::new(
            "curve.degenerate",
            format!("曲线弧长为 {total}，无法等分"),
        ));
    }
    let ratio = total / distance;
    if !ratio.is_finite() || ratio > MAX_DIVISION_POINTS as f64 {
        return Err(NurbsError::new(
            "curve.divide",
            format!(
                "间距 {distance} 会生成超过 {MAX_DIVISION_POINTS} 个点（总长 {total}），拒绝执行"
            ),
        ));
    }
    // floor 前加相对 epsilon：避免 8.000000000000002 被截成 7 这类浮点噪声。
    let full_segments = (ratio + 1e-12 * ratio.abs()).floor().max(0.0) as usize;
    let remainder = (total - full_segments as f64 * distance).clamp(0.0, distance);
    let count = full_segments + 1;
    let mut points = Vec::with_capacity(count);
    for index in 0..count {
        let target = (index as f64 * distance).min(total);
        points.push(evaluate_any(
            curve,
            parameter_at_length(curve, target, tolerance)?,
        )?);
    }
    Ok((points, remainder))
}

fn validate_tolerance(tolerance: f64) -> NurbsResult<()> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(NurbsError::new(
            "curve.tolerance",
            format!("容差必须是有限正数，实际 {tolerance}"),
        ));
    }
    Ok(())
}

/// 曲线是否闭合（周期标志，或首末求值点在容差内重合）。
pub(crate) fn curve_is_closed(curve: &Curve, tolerance: f64) -> NurbsResult<bool> {
    if curve.is_periodic() {
        return Ok(true);
    }
    let domain =
        any_domain(curve).ok_or_else(|| NurbsError::new("curve.domain", "曲线自然参数域非法"))?;
    let start = evaluate_any(curve, domain[0])?;
    let end = evaluate_any(curve, domain[1])?;
    if !start.is_finite() || !end.is_finite() {
        return Ok(false);
    }
    let total = arc_length_any(curve, tolerance)?;
    let scale = total.max(1e-12);
    Ok(start.distance_to(end) <= tolerance.max(1e-12 * scale))
}

/// 曲线结构断点（升序，含参数域两端）。
///
/// 用于二分/采样时避免跨过不连续处：折线取顶点参数、NURBS 取非零结点区间
/// 端点、复合曲线取段域端点、圆弧/椭圆按 ≤ 90° 象限细分。
pub(crate) fn curve_breaks(curve: &Curve) -> NurbsResult<Vec<f64>> {
    let domain =
        any_domain(curve).ok_or_else(|| NurbsError::new("curve.domain", "曲线自然参数域非法"))?;
    let mut interior: Vec<f64> = Vec::new();
    match curve {
        Curve::Line(_) => {}
        Curve::Polyline(polyline) => {
            let points = polyline.effective_points();
            if points.len() < 2 {
                return Err(NurbsError::new(
                    "curve.degenerate",
                    "折线少于 2 个点，无法确定参数断点",
                ));
            }
            let segments = points.len() - 1;
            for index in 1..segments {
                interior.push(index as f64 / segments as f64);
            }
        }
        Curve::Arc(_) | Curve::Ellipse(_) => {
            let span = domain[1] - domain[0];
            let count = (span.abs() / std::f64::consts::FRAC_PI_2).ceil().max(1.0) as usize;
            for index in 1..count {
                interior.push(domain[0] + span * index as f64 / count as f64);
            }
        }
        Curve::PolyCurve(polycurve) => {
            crate::polycurve::domain(polycurve)?;
            for segment_domain in polycurve.segment_domains.iter().skip(1) {
                interior.push(segment_domain[0]);
            }
        }
        Curve::Nurbs(nurbs) => {
            crate::curve::curve_domain(nurbs)?;
            let spans = nonzero_spans(&nurbs.knots, nurbs.degree, nurbs.control_points.len());
            if spans.is_empty() {
                return Err(NurbsError::new(
                    "curve.domain",
                    "NURBS 曲线没有非零结点区间",
                ));
            }
            for (start, _) in spans.iter().skip(1) {
                interior.push(*start);
            }
        }
    }

    let epsilon = 1e-14 * (domain[1] - domain[0]).abs().max(1.0);
    let mut breaks = Vec::with_capacity(interior.len() + 2);
    breaks.push(domain[0]);
    for value in interior {
        if !value.is_finite() {
            continue;
        }
        let previous = *breaks.last().expect("断点非空");
        if value > previous + epsilon && value < domain[1] - epsilon {
            breaks.push(value);
        }
    }
    if domain[1] > *breaks.last().expect("断点非空") {
        breaks.push(domain[1]);
    }
    Ok(breaks)
}

/// 参数区间 `[a, b]` 上的弧长（`a > b` 时取绝对值）。
pub(crate) fn length_between(curve: &Curve, a: f64, b: f64, tolerance: f64) -> NurbsResult<f64> {
    validate_tolerance(tolerance)?;
    if !a.is_finite() || !b.is_finite() {
        return Err(NurbsError::new(
            "curve.parameter",
            "弧长积分端点必须是有限数",
        ));
    }
    if a == b {
        return Ok(0.0);
    }
    let domain =
        any_domain(curve).ok_or_else(|| NurbsError::new("curve.domain", "曲线自然参数域非法"))?;
    let start = a.min(b).clamp(domain[0], domain[1]);
    let end = a.max(b).clamp(domain[0], domain[1]);
    if end <= start {
        return Ok(0.0);
    }
    match curve {
        Curve::Line(line) => Ok(line.start.distance_to(line.end) * (end - start)),
        Curve::Arc(arc) => Ok(arc.radius * (end - start)),
        Curve::Ellipse(ellipse) => ellipse::arc_length_between(ellipse, start, end, tolerance),
        Curve::Polyline(polyline) => {
            let points = polyline.effective_points();
            if points.len() < 2 {
                return Err(NurbsError::new(
                    "curve.degenerate",
                    "折线少于 2 个点，无法计算弧长",
                ));
            }
            let segments = points.len() - 1;
            let mut total = 0.0;
            for index in 0..segments {
                let lower = index as f64 / segments as f64;
                let upper = (index + 1) as f64 / segments as f64;
                let overlap_low = start.max(lower);
                let overlap_high = end.min(upper);
                if overlap_high > overlap_low {
                    total += (overlap_high - overlap_low) / (upper - lower)
                        * points[index].distance_to(points[index + 1]);
                }
            }
            Ok(total)
        }
        Curve::PolyCurve(polycurve) => {
            crate::polycurve::validate(polycurve)?;
            let mut total = 0.0;
            for (index, segment_domain) in polycurve.segment_domains.iter().enumerate() {
                let lower = start.max(segment_domain[0]);
                let upper = end.min(segment_domain[1]);
                if upper <= lower {
                    continue;
                }
                let local_low = polycurve
                    .segment_local_parameter(index, lower)
                    .ok_or_else(|| NurbsError::new("polycurve.parameter", "段内参数映射失败"))?;
                let local_high = polycurve
                    .segment_local_parameter(index, upper)
                    .ok_or_else(|| NurbsError::new("polycurve.parameter", "段内参数映射失败"))?;
                total +=
                    length_between(&polycurve.segments[index], local_low, local_high, tolerance)?;
            }
            Ok(total)
        }
        Curve::Nurbs(nurbs) => crate::curve::arc_length_between(nurbs, start, end, tolerance),
    }
}

/// 从曲线起点量起、弧长为 `target` 处的参数。
pub(crate) fn parameter_at_length(curve: &Curve, target: f64, tolerance: f64) -> NurbsResult<f64> {
    let domain =
        any_domain(curve).ok_or_else(|| NurbsError::new("curve.domain", "曲线自然参数域非法"))?;
    if !target.is_finite() {
        return Err(NurbsError::new("curve.parameter", "弧长目标必须是有限数"));
    }
    if target <= 0.0 {
        return Ok(domain[0]);
    }
    let total = arc_length_any(curve, tolerance)?;
    if target >= total {
        return Ok(domain[1]);
    }
    let breaks = curve_breaks(curve)?;
    let mut accumulated = 0.0;
    for window in breaks.windows(2) {
        let piece = length_between(curve, window[0], window[1], tolerance)?;
        if accumulated + piece >= target {
            return bisect_arc_length(
                curve,
                window[0],
                window[0],
                window[1],
                target - accumulated,
                tolerance,
            );
        }
        accumulated += piece;
    }
    Ok(*breaks.last().expect("断点非空"))
}

/// 在参数区间 `[lo, hi]` 内二分，使从 `span_start` 量起的弧长等于 `target`。
fn bisect_arc_length(
    curve: &Curve,
    span_start: f64,
    mut low: f64,
    mut high: f64,
    target: f64,
    tolerance: f64,
) -> NurbsResult<f64> {
    for _ in 0..100 {
        let middle = 0.5 * (low + high);
        if middle <= low || middle >= high {
            break;
        }
        let length = length_between(curve, span_start, middle, tolerance)?;
        if (length - target).abs() <= 0.25 * tolerance {
            return Ok(middle);
        }
        if length < target {
            low = middle;
        } else {
            high = middle;
        }
        if high - low <= 1e-15 * (span_start.abs() + high.abs()).max(1.0) {
            break;
        }
    }
    Ok(0.5 * (low + high))
}

#[cfg(test)]
mod tests {
    use super::*;
    use geom_core::{ArcCurve, LineCurve, Point3, PolylineCurve, Vec3};

    fn line(start: Point3, end: Point3) -> Curve {
        Curve::Line(LineCurve {
            reversed: false,
            start,
            end,
        })
    }

    fn full_circle(radius: f64) -> Curve {
        Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::TAU,
        })
    }

    #[test]
    fn count_division_of_line_returns_interior_points() {
        let points =
            divide_curve_by_count(&line(Point3::ORIGIN, Point3::new(10.0, 0.0, 0.0)), 4, 1e-9)
                .unwrap();
        assert_eq!(points.len(), 3);
        for (index, point) in points.iter().enumerate() {
            assert!(
                (point.x - 2.5 * (index + 1) as f64).abs() <= 1e-9,
                "{point:?}"
            );
            assert!(point.y.abs() <= 1e-12);
        }
    }

    #[test]
    fn count_division_of_circle_returns_n_points_with_equal_chords() {
        let radius = 2.0;
        let points = divide_curve_by_count(&full_circle(radius), 8, 1e-9).unwrap();
        assert_eq!(points.len(), 8);
        let expected = 2.0 * radius * (std::f64::consts::PI / 8.0).sin();
        for index in 0..points.len() {
            let next = points[(index + 1) % points.len()];
            let chord = points[index].distance_to(next);
            assert!(
                (chord - expected).abs() <= 1e-6,
                "chord {chord} vs {expected}"
            );
        }
        // 每个点都在圆上。
        for point in &points {
            let radius_error = (point.to_vec3().length() - radius).abs();
            assert!(radius_error <= 1e-9);
        }
    }

    #[test]
    fn distance_division_reports_remainder() {
        let (points, remainder) = divide_curve_by_distance(
            &line(Point3::ORIGIN, Point3::new(10.0, 0.0, 0.0)),
            3.0,
            1e-9,
        )
        .unwrap();
        assert_eq!(points.len(), 4);
        for (index, point) in points.iter().enumerate() {
            assert!((point.x - 3.0 * index as f64).abs() <= 1e-9, "{point:?}");
        }
        assert!((remainder - 1.0).abs() <= 1e-9, "remainder {remainder}");
    }

    #[test]
    fn invalid_arguments_are_rejected() {
        let curve = line(Point3::ORIGIN, Point3::new(10.0, 0.0, 0.0));
        assert!(divide_curve_by_count(&curve, 1, 1e-9).is_err());
        assert!(divide_curve_by_count(&curve, 2, 0.0).is_err());
        assert!(divide_curve_by_count(&curve, 2, f64::NAN).is_err());
        assert!(divide_curve_by_distance(&curve, 0.0, 1e-9).is_err());
        assert!(divide_curve_by_distance(&curve, -1.0, 1e-9).is_err());
        assert!(divide_curve_by_distance(&curve, f64::INFINITY, 1e-9).is_err());
    }

    #[test]
    fn closed_polyline_count_returns_n_points_without_duplicate_seam() {
        let polyline = Curve::Polyline(PolylineCurve {
            reversed: false,
            points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(4.0, 0.0, 0.0),
                Point3::new(4.0, 4.0, 0.0),
                Point3::new(0.0, 4.0, 0.0),
            ],
            closed: true,
        });
        let points = divide_curve_by_count(&polyline, 4, 1e-9).unwrap();
        assert_eq!(points.len(), 4);
        // 接缝只出现一次（第一个点）。
        let seam_count = points
            .iter()
            .filter(|point| point.approx_eq(Point3::ORIGIN, 1e-12))
            .count();
        assert_eq!(seam_count, 1);
    }
}
