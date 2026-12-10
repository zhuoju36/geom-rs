//! 曲线紧包围盒。
//!
//! [`curve_bounds`] 返回轴对齐 [`Box3`]（`geom-core` 已有的盒类型，构造时自动
//! 归一化 min/max）。策略按曲线类型分派：
//!
//! - `Line` / `Polyline`：直接取端点/折线点，**精确**；
//! - `Arc` / `Ellipse`：解析求极值角，坐标函数
//!   `f(θ) = center + cosθ·A + sinθ·B` 的极值只可能出现在端点或
//!   `θ = atan2(B_d, A_d) + kπ`（`d` 为坐标轴），**精确到浮点舍入**；
//! - `Nurbs`：**紧盒**——按结点区间采样找候选极值区间，再对一阶导数
//!   `C'(t)·d = 0` 做二分细化（**不使用控制点凸包**）；
//! - `PolyCurve`：逐段求紧盒后并集。
//!
//! # 误差上界与策略
//!
//! `Nurbs` 的候选隔离在每个非零结点区间内均匀采样
//! `max(16, 4·(degree + 1))` 个参数点；对次数 ≤ 3 的非有理曲线，一阶导数
//! 在每个结点区间内是次数 ≤ 2 的多项式（最多 2 个零点），16 点采样足以隔离
//! 所有极值区间。候选区间内用二分把导数零点收敛到参数宽度
//! `≈ 1e-14 × 参数域长度`，位置误差上界为 `max|C'| × 参数宽度`；对模型尺度
//! （~1e2 m）曲线实测低于 `1e-9 m`，远小于 `1e-6 m` 的对拍容差。
//!
//! 理论上，极端高频/高次曲线（一个结点区间内导数变号次数超过采样数）仍可能
//! 漏掉某个极值——本函数返回的是「按上述策略求得的紧盒」，不是数学上严格的
//! 包含盒；需要严格包含时请用控制点凸包（会明显偏大）或自行加密采样。

use geom_core::curve::{
    ArcCurve, Curve, EllipseCurve, LineCurve, NurbsCurve, PolyCurve, PolylineCurve,
};
use geom_core::{Box3, Point3};

use crate::basis::nonzero_spans;
use crate::curve::{curve_domain, derivatives, evaluate};

/// 曲线紧包围盒；结构非法/退化到无法求值（例如空折线、非法 NURBS）时返回 `None`。
///
/// 详见模块文档：`Line`/`Polyline` 精确，`Arc`/`Ellipse` 解析，`Nurbs` 紧盒
/// （采样 + 导数零点细化），`PolyCurve` 逐段并集。
pub fn curve_bounds(curve: &Curve) -> Option<Box3> {
    match curve {
        Curve::Line(line) => line_bounds(line),
        Curve::Polyline(polyline) => polyline_bounds(polyline),
        Curve::Arc(arc) => arc_bounds(arc),
        Curve::Ellipse(ellipse) => ellipse_bounds(ellipse),
        Curve::PolyCurve(polycurve) => polycurve_bounds(polycurve),
        Curve::Nurbs(nurbs) => nurbs_bounds(nurbs),
    }
}

fn line_bounds(line: &LineCurve) -> Option<Box3> {
    if !line.start.is_finite() || !line.end.is_finite() {
        return None;
    }
    Box3::from_points(&[line.start, line.end])
}

fn polyline_bounds(polyline: &PolylineCurve) -> Option<Box3> {
    let points = polyline.effective_points();
    if points.iter().any(|point| !point.is_finite()) {
        return None;
    }
    Box3::from_points(&points)
}

fn polycurve_bounds(polycurve: &PolyCurve) -> Option<Box3> {
    let mut result: Option<Box3> = None;
    for segment in &polycurve.segments {
        let segment_bounds = curve_bounds(segment)?;
        result = Some(match result {
            Some(current) => current.union(segment_bounds),
            None => segment_bounds,
        });
    }
    result
}

fn arc_bounds(arc: &ArcCurve) -> Option<Box3> {
    if !arc.center.is_finite()
        || !arc.radius.is_finite()
        || !arc.normal.is_finite()
        || !arc.x_axis.is_finite()
        || !arc.start_angle.is_finite()
        || !arc.end_angle.is_finite()
        || arc.radius < 0.0
    {
        return None;
    }
    let y_axis = arc.normal.cross(arc.x_axis);
    let along = arc.x_axis * arc.radius;
    let across = y_axis * arc.radius;
    conic_bounds(arc.center, along, across, arc.start_angle, arc.end_angle)
}

fn ellipse_bounds(ellipse: &EllipseCurve) -> Option<Box3> {
    if !ellipse.center.is_finite()
        || !ellipse.normal.is_finite()
        || !ellipse.x_axis.is_finite()
        || !ellipse.major_radius.is_finite()
        || !ellipse.minor_radius.is_finite()
        || !ellipse.start_angle.is_finite()
        || !ellipse.end_angle.is_finite()
        || ellipse.major_radius < 0.0
        || ellipse.minor_radius < 0.0
    {
        return None;
    }
    let y_axis = ellipse.y_axis();
    let along = ellipse.x_axis * ellipse.major_radius;
    let across = y_axis * ellipse.minor_radius;
    conic_bounds(
        ellipse.center,
        along,
        across,
        ellipse.start_angle,
        ellipse.end_angle,
    )
}

/// 平面曲线 `P(θ) = center + cosθ·along + sinθ·across` 在 `θ ∈ [start, end]`
/// 上的解析紧盒。
///
/// 每个坐标轴 `d` 的极值只可能出现在区间端点或 `tanθ = across_d / along_d`
/// 的临界角；把临界角（按 `kπ` 展开到区间内）与端点一起求值取并集即可。
fn conic_bounds(
    center: Point3,
    along: geom_core::Vec3,
    across: geom_core::Vec3,
    start: f64,
    end: f64,
) -> Option<Box3> {
    let low = start.min(end);
    let high = start.max(end);
    let point_at = |angle: f64| center + along * angle.cos() + across * angle.sin();
    let mut points = vec![point_at(low), point_at(high)];
    // 扫角可能超过一整圈；按半圈数展开临界角的倍数。
    let half_turns = ((high - low) / std::f64::consts::PI).abs().ceil() as i64 + 1;
    let coefficients = [
        (along.x, across.x),
        (along.y, across.y),
        (along.z, across.z),
    ];
    for (along_d, across_d) in coefficients {
        if along_d == 0.0 && across_d == 0.0 {
            // 该轴在该平面曲线上恒定，端点已经给出该坐标。
            continue;
        }
        let base = across_d.atan2(along_d);
        for multiple in -half_turns..=half_turns {
            for offset in [0.0, std::f64::consts::PI] {
                let angle = base + multiple as f64 * std::f64::consts::PI + offset;
                if angle >= low && angle <= high {
                    points.push(point_at(angle));
                }
            }
        }
    }
    if points.iter().any(|point| !point.is_finite()) {
        return None;
    }
    Box3::from_points(&points)
}

/// NURBS 紧盒：结点区间采样 + 一阶导数零点二分细化。
fn nurbs_bounds(curve: &NurbsCurve) -> Option<Box3> {
    let domain = curve_domain(curve).ok()?;
    let spans = nonzero_spans(&curve.knots, curve.degree, curve.control_points.len());
    if spans.is_empty() {
        return None;
    }
    let samples = 16.max(4 * (curve.degree + 1));
    let mut points = vec![
        evaluate(curve, domain[0]).ok()?,
        evaluate(curve, domain[1]).ok()?,
    ];
    // 每个坐标轴的候选极值区间 (lo, hi)。
    let mut brackets: [Vec<(f64, f64)>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for (span_start, span_end) in spans {
        let span_scale = (span_end - span_start).abs().max(1.0);
        let mut parameters = Vec::with_capacity(samples + 1);
        let mut values: [Vec<f64>; 3] = std::array::from_fn(|_| Vec::with_capacity(samples + 1));
        for step in 0..=samples {
            let parameter = span_start + (span_end - span_start) * step as f64 / samples as f64;
            let point = evaluate(curve, parameter).ok()?;
            parameters.push(parameter);
            values[0].push(point.x);
            values[1].push(point.y);
            values[2].push(point.z);
            points.push(point);
        }
        for axis in 0..3 {
            for index in 1..samples {
                let left = values[axis][index - 1];
                let middle = values[axis][index];
                let right = values[axis][index + 1];
                if (middle <= left && middle <= right) || (middle >= left && middle >= right) {
                    let lo = parameters[index - 1];
                    let hi = parameters[index + 1];
                    if hi - lo > 1e-15 * span_scale {
                        brackets[axis].push((lo, hi));
                    }
                }
            }
        }
    }
    // 合并重叠候选区间，避免同一极值被重复细化。
    for (axis, candidates) in brackets.iter_mut().enumerate() {
        candidates.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut merged: Vec<(f64, f64)> = Vec::with_capacity(candidates.len());
        for (lo, hi) in candidates.iter().copied() {
            match merged.last_mut() {
                Some(last) if lo <= last.1 => last.1 = last.1.max(hi),
                _ => merged.push((lo, hi)),
            }
        }
        for (lo, hi) in merged {
            if let Ok(parameter) = refine_derivative_root(curve, lo, hi, axis) {
                points.push(evaluate(curve, parameter).ok()?);
            }
        }
    }
    if points.iter().any(|point| !point.is_finite()) {
        return None;
    }
    Box3::from_points(&points)
}

/// 在 `[lo, hi]` 内二分 `g(t) = C'(t)[axis]` 的零点。
///
/// `lo`/`hi` 来自采样极值的左右邻点，正常情况下 `g(lo)·g(hi) <= 0`；若数值上
/// 不跨号（例如区间退化或导数恰好为零），返回错误，调用方保留采样点。
fn refine_derivative_root(curve: &NurbsCurve, lo: f64, hi: f64, axis: usize) -> Result<f64, ()> {
    let component = |values: Vec<geom_core::Vec3>| -> f64 {
        let vector = values[1];
        match axis {
            0 => vector.x,
            1 => vector.y,
            _ => vector.z,
        }
    };
    let evaluate_slope = |parameter: f64| -> Result<f64, ()> {
        derivatives(curve, parameter, 1)
            .map(component)
            .map_err(|_| ())
    };
    let mut left = lo;
    let mut right = hi;
    let mut slope_left = evaluate_slope(left)?;
    let slope_right = evaluate_slope(right)?;
    if !slope_left.is_finite() || !slope_right.is_finite() || slope_left * slope_right > 0.0 {
        return Err(());
    }
    for _ in 0..100 {
        let middle = 0.5 * (left + right);
        if middle <= left || middle >= right {
            break;
        }
        let slope_middle = evaluate_slope(middle)?;
        if slope_middle == 0.0 {
            return Ok(middle);
        }
        if (slope_left < 0.0) == (slope_middle < 0.0) {
            left = middle;
            slope_left = slope_middle;
        } else {
            right = middle;
        }
        if right - left <= 1e-15 * (hi - lo).max(1.0) {
            break;
        }
    }
    Ok(0.5 * (left + right))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dense_sample(curve: &Curve, samples: usize) -> Box3 {
        let domain = curve.natural_domain().unwrap();
        let points: Vec<Point3> = (0..=samples)
            .map(|step| {
                let parameter = domain[0] + (domain[1] - domain[0]) * step as f64 / samples as f64;
                crate::curve::evaluate_any(curve, parameter).unwrap()
            })
            .collect();
        Box3::from_points(&points).unwrap()
    }

    fn assert_close(actual: Box3, expected: Box3, tolerance: f64) {
        for (a, b) in [
            (actual.min.x, expected.min.x),
            (actual.min.y, expected.min.y),
            (actual.min.z, expected.min.z),
            (actual.max.x, expected.max.x),
            (actual.max.y, expected.max.y),
            (actual.max.z, expected.max.z),
        ] {
            assert!((a - b).abs() <= tolerance, "盒面 {a} vs {b}");
        }
    }

    #[test]
    fn line_and_polyline_are_exact() {
        let line = Curve::Line(LineCurve {
            reversed: false,
            start: Point3::new(-1.0, 0.0, 2.0),
            end: Point3::new(3.0, 4.0, -2.0),
        });
        let bounds = curve_bounds(&line).unwrap();
        assert_eq!(bounds.min, Point3::new(-1.0, 0.0, -2.0));
        assert_eq!(bounds.max, Point3::new(3.0, 4.0, 2.0));

        let polyline = Curve::Polyline(PolylineCurve {
            reversed: false,
            points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(2.0, 3.0, 0.0),
            ],
            closed: false,
        });
        assert_eq!(
            curve_bounds(&polyline).unwrap(),
            Box3::new(Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 3.0, 0.0))
        );
        // 空折线没有盒。
        let empty = Curve::Polyline(PolylineCurve {
            reversed: false,
            points: Vec::new(),
            closed: true,
        });
        assert_eq!(curve_bounds(&empty), None);
    }

    #[test]
    fn arc_bounds_use_analytic_extrema() {
        let arc = Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::new(1.0, 2.0, 0.0),
            radius: 2.0,
            normal: geom_core::Vec3::Z,
            x_axis: geom_core::Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::FRAC_PI_4,
        });
        let bounds = curve_bounds(&arc).unwrap();
        // 45° 弧：x ∈ [1+√2, 3]，y ∈ [2, 2+√2]。
        let sqrt2 = std::f64::consts::SQRT_2;
        assert!((bounds.min.x - (1.0 + sqrt2)).abs() <= 1e-12);
        assert!((bounds.max.x - 3.0).abs() <= 1e-12);
        assert!((bounds.min.y - 2.0).abs() <= 1e-12);
        assert!((bounds.max.y - (2.0 + sqrt2)).abs() <= 1e-12);
        assert_close(bounds, dense_sample(&arc, 100_000), 1e-9);
    }

    #[test]
    fn ellipse_bounds_cover_full_turn() {
        let ellipse = Curve::Ellipse(EllipseCurve {
            reversed: false,
            center: Point3::new(0.0, 0.0, 1.0),
            normal: geom_core::Vec3::Z,
            x_axis: geom_core::Vec3::X,
            major_radius: 3.0,
            minor_radius: 2.0,
            start_angle: 0.0,
            end_angle: std::f64::consts::TAU,
        });
        let bounds = curve_bounds(&ellipse).unwrap();
        assert_eq!(bounds.min.z, 1.0);
        assert!((bounds.min.x + 3.0).abs() <= 1e-12);
        assert!((bounds.max.x - 3.0).abs() <= 1e-12);
        assert!((bounds.min.y + 2.0).abs() <= 1e-12);
        assert!((bounds.max.y - 2.0).abs() <= 1e-12);
        assert_close(bounds, dense_sample(&ellipse, 100_000), 1e-9);
    }

    #[test]
    fn nurbs_bounds_are_tighter_than_control_hull() {
        // 控制点 y 最高 10，但三次曲线最高只到 7.5（Bezier 中点）。
        let nurbs = Curve::Nurbs(NurbsCurve {
            reversed: false,
            degree: 3,
            knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            control_points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, 10.0, 0.0),
                Point3::new(10.0, 10.0, 0.0),
                Point3::new(10.0, 0.0, 0.0),
            ],
            weights: Vec::new(),
            rational: false,
            closed: false,
            periodic: false,
        });
        let bounds = curve_bounds(&nurbs).unwrap();
        assert!(
            (bounds.max.y - 7.5).abs() <= 1e-9,
            "紧盒 y 上界 {} 必须贴住 7.5，而不是控制点凸包 10",
            bounds.max.y
        );
        assert!(bounds.max.y < 9.0, "紧盒明显小于控制点盒");
        assert_close(bounds, dense_sample(&nurbs, 100_000), 1e-9);
    }

    #[test]
    fn polycurve_bounds_are_union_of_segments() {
        let line = Curve::Line(LineCurve {
            reversed: false,
            start: Point3::ORIGIN,
            end: Point3::new(2.0, 0.0, 0.0),
        });
        let arc = Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::new(2.0, 0.0, 0.0),
            radius: 1.0,
            normal: geom_core::Vec3::Z,
            x_axis: geom_core::Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::FRAC_PI_2,
        });
        let polycurve = Curve::PolyCurve(PolyCurve::new(vec![line, arc], Vec::new()).unwrap());
        let bounds = curve_bounds(&polycurve).unwrap();
        assert!(bounds.min.x.abs() <= 1e-12);
        assert!((bounds.max.x - 3.0).abs() <= 1e-12);
        assert!((bounds.max.y - 1.0).abs() <= 1e-12);
        assert_close(bounds, dense_sample(&polycurve, 100_000), 1e-9);
    }
}
