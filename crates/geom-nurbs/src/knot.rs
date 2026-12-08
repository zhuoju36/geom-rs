//! 曲线结点插入与分裂（Boehm 算法，有理曲线在齐次空间做）。
//!
//! 结点插入不改变曲线几何，只增加控制点/结点；分裂先用插入把目标参数的重数
//! 提到 `p`，再按控制点共享点切成两段。两者都用于 M2-A 的基础编辑与
//! 三角化边界对齐（后续切割/布尔会复用）。

use geom_core::{NurbsCurve, Point3};

use crate::basis::{find_span, multiplicity};
use crate::curve::{curve_domain, from_homogeneous_points, homogeneous_points};
use crate::error::{NurbsError, NurbsResult};

/// 在参数 `u` 处插入 `times` 次结点，返回新曲线（原曲线不变）。
pub fn insert_knot_times(curve: &NurbsCurve, u: f64, times: usize) -> NurbsResult<NurbsCurve> {
    let domain = curve_domain(curve)?;
    if !u.is_finite() {
        return Err(NurbsError::new("knot.parameter", "插入参数必须是有限数"));
    }
    if u < domain[0] || u > domain[1] {
        return Err(NurbsError::new(
            "knot.domain",
            format!(
                "插入参数 {u} 不在曲线参数域 [{}, {}] 内",
                domain[0], domain[1]
            ),
        ));
    }
    let existing = multiplicity(&curve.knots, u);
    if existing + times > curve.degree {
        return Err(NurbsError::new(
            "knot.multiplicity",
            format!(
                "参数 {u} 的现有重数 {existing} + 插入次数 {times} 超过曲线次数 {}",
                curve.degree
            ),
        ));
    }
    if times == 0 {
        return Err(NurbsError::new("knot.times", "结点插入次数必须 >= 1"));
    }
    let mut points = homogeneous_points(curve);
    let mut knots = curve.knots.clone();
    for _ in 0..times {
        insert_knot_homogeneous(&mut points, &mut knots, curve.degree, u)?;
    }
    let (control_points, weights) = from_homogeneous_points(&points, curve.rational);
    Ok(NurbsCurve {
        reversed: curve.reversed,
        degree: curve.degree,
        knots,
        control_points,
        weights,
        rational: curve.rational,
        closed: curve.closed,
        periodic: false,
    })
}

/// 插入一次结点（调用方保证重数不超限）。
pub fn insert_knot(curve: &NurbsCurve, u: f64) -> NurbsResult<NurbsCurve> {
    insert_knot_times(curve, u, 1)
}

/// 在齐次控制点序列上插入一次结点（1D）。
///
/// M5.0 的曲面 Bezier patch 分解按同一 Boehm 公式（见
/// `ss_numeric::insert_net_once`）在二维齐次控制网上逐行/逐列展开；这里保留
/// 1D 原语给曲线结点插入/分裂使用。
pub(crate) fn insert_knot_homogeneous(
    points: &mut Vec<[f64; 4]>,
    knots: &mut Vec<f64>,
    degree: usize,
    u: f64,
) -> NurbsResult<()> {
    let n = points.len() - 1;
    let k = find_span(n, degree, u, knots);
    let s = multiplicity(knots, u);
    if s >= degree {
        return Err(NurbsError::new(
            "knot.multiplicity",
            format!("参数 {u} 的重数 {s} 已达到次数 {degree}"),
        ));
    }

    let mut new_points = vec![[0.0_f64; 4]; points.len() + 1];
    // 不受影响的前段。
    let front = k - degree + 1;
    new_points[..front].copy_from_slice(&points[..front]);
    // 不受影响的后段：新下标 i 对应旧下标 i - 1。
    let back_start = k - s + 1;
    new_points[back_start..=n + 1].copy_from_slice(&points[back_start - 1..=n]);
    // 受影响的中间段：Q_i = α P_i + (1-α) P_{i-1}。
    for i in (k - degree + 1)..=(k - s) {
        let denominator = knots[i + degree] - knots[i];
        let alpha = if denominator == 0.0 {
            0.0
        } else {
            (u - knots[i]) / denominator
        };
        for axis in 0..4 {
            new_points[i][axis] = alpha * points[i][axis] + (1.0 - alpha) * points[i - 1][axis];
        }
    }

    let mut new_knots = Vec::with_capacity(knots.len() + 1);
    new_knots.extend_from_slice(&knots[..=k]);
    new_knots.push(u);
    new_knots.extend_from_slice(&knots[k + 1..]);
    *points = new_points;
    *knots = new_knots;
    Ok(())
}

/// 在参数 `u` 处把曲线切成两段。
///
/// 返回 `(左段, 右段)`，两段共享分割点处的控制点；参数域分别覆盖
/// `[domain.0, u]` 和 `[u, domain.1]`。
pub fn split(curve: &NurbsCurve, u: f64) -> NurbsResult<(NurbsCurve, NurbsCurve)> {
    let domain = curve_domain(curve)?;
    let scale = (domain[1] - domain[0]).abs().max(1.0);
    let tolerance = 1e-12 * scale;
    if !u.is_finite() || u <= domain[0] + tolerance || u >= domain[1] - tolerance {
        return Err(NurbsError::new(
            "split.parameter",
            format!(
                "分裂参数 {u} 必须严格位于曲线参数域 [{}, {}] 内部",
                domain[0], domain[1]
            ),
        ));
    }
    let existing = multiplicity(&curve.knots, u);
    if existing > curve.degree {
        return Err(NurbsError::new(
            "split.multiplicity",
            format!("参数 {u} 的重数 {existing} 超过曲线次数 {}", curve.degree),
        ));
    }
    let mut points = homogeneous_points(curve);
    let mut knots = curve.knots.clone();
    for _ in existing..curve.degree {
        insert_knot_homogeneous(&mut points, &mut knots, curve.degree, u)?;
    }

    let n = points.len() - 1;
    let k = find_span(n, curve.degree, u, &knots);
    debug_assert_eq!(knots[k], u);
    let split_index = k - curve.degree;

    let left_points = &points[..=split_index];
    let right_points = &points[split_index..];
    let mut left_knots = Vec::with_capacity(k + 2);
    left_knots.extend_from_slice(&knots[..=k]);
    left_knots.push(u);
    let mut right_knots = Vec::with_capacity(n - k + 2 * curve.degree + 2);
    right_knots.push(u);
    right_knots.extend_from_slice(&knots[(split_index + 1)..]);

    let make = |points: &[[f64; 4]], knots: Vec<f64>| -> NurbsCurve {
        let (control_points, weights) = from_homogeneous_points(points, curve.rational);
        NurbsCurve {
            reversed: curve.reversed,
            degree: curve.degree,
            knots,
            control_points,
            weights,
            rational: curve.rational,
            closed: false,
            periodic: false,
        }
    };
    Ok((
        make(left_points, left_knots),
        make(right_points, right_knots),
    ))
}

/// 便捷：曲线首末点。
pub fn endpoints(curve: &NurbsCurve) -> NurbsResult<(Point3, Point3)> {
    let domain = curve_domain(curve)?;
    Ok((
        crate::curve::evaluate(curve, domain[0])?,
        crate::curve::evaluate(curve, domain[1])?,
    ))
}
