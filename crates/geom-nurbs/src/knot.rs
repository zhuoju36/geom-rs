//! 曲线结点插入与分裂（Boehm 算法，有理曲线在齐次空间做）。
//!
//! 结点插入不改变曲线几何，只增加控制点/结点；分裂先用插入把目标参数的重数
//! 提到 `p`，再按控制点共享点切成两段。两者都用于 M2-A 的基础编辑与
//! 三角化边界对齐（后续切割/布尔会复用）。

use geom_core::{NurbsCurve, Point3};

use crate::basis::{basis_functions, find_span, multiplicity};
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

/// 删除第 `index` 个 **distinct** 结点（1 基）`times` 次，返回新曲线。
///
/// 语义与 bio `removeGeoCurveKnot` 契约对齐：
/// - `index` 从 1 开始、按**不同结点值**计数；`1..=distinct_count`。首尾结点
///   （以及非 clamped 曲线位于参数域外的辅助端点结点）不能删除；
/// - `times` 必须是正整数且不超过该结点的重数；
/// - 删除必须**保持曲线几何**：在稠密采样上逐点比较原曲线与新曲线，最大偏差
///   超过容差（`1e-9 × 曲线尺度` + 浮点噪声下限）时返回错误，绝不返回近似曲线；
/// - 原曲线不被修改（参数是 `&NurbsCurve`）。
///
/// 实现采用 Piegl & Tiller A5.8 的等价做法：构造删除后的结点向量（A5.8 的
/// 目标表示），在缩减后空间的 Greville 配置点上插值原曲线，再在稠密采样上
/// 校验几何是否真的被保住（A5.8 的“可删除性”判据）。不可删除时插值解会明显
/// 偏离原曲线，校验失败并报 `solid-operation-failed`。
///
/// 非法输入返回 `knot.*` 错误码；周期曲线暂不支持（`knot.periodic`）。
pub fn remove_knot(curve: &NurbsCurve, index: usize, times: usize) -> NurbsResult<NurbsCurve> {
    let domain = curve_domain(curve)?;
    if times == 0 {
        return Err(NurbsError::new("knot.times", "结点删除次数必须 >= 1"));
    }
    if curve.periodic {
        return Err(NurbsError::new(
            "knot.periodic",
            "周期曲线的结点删除需要同时保持周期闭合，暂不支持",
        ));
    }

    // distinct 结点值 + 重数。
    let mut distinct: Vec<(f64, usize)> = Vec::new();
    for &knot in &curve.knots {
        match distinct.last_mut() {
            Some((value, count)) if *value == knot => *count += 1,
            _ => distinct.push((knot, 1)),
        }
    }
    if index == 0 || index > distinct.len() {
        return Err(NurbsError::new(
            "knot.index",
            format!("distinct 结点下标 {index} 越界（1..={}）", distinct.len()),
        ));
    }
    let (u, existing) = distinct[index - 1];
    // 首尾 distinct 结点、以及非 clamped 曲线参数域外的辅助端点结点都不可删：
    // 删除它们会改变参数域（A5.8 只处理内部结点）。
    if index == 1 || index == distinct.len() || u <= domain[0] || u >= domain[1] {
        return Err(NurbsError::new(
            "knot.endpoint",
            format!(
                "结点 {u} 是首尾/参数域端点结点（distinct 下标 {index}/{}），不能删除",
                distinct.len()
            ),
        ));
    }
    if times > existing {
        return Err(NurbsError::new(
            "knot.multiplicity",
            format!("结点 {u} 的重数为 {existing}，删除次数 {times} 超过重数"),
        ));
    }
    let old_count = curve.control_points.len();
    let new_count = old_count - times;
    if new_count < curve.degree + 1 {
        return Err(NurbsError::new(
            "knot.degree",
            format!(
                "删除 {times} 次后控制点数 {new_count} 小于 degree + 1 = {}",
                curve.degree + 1
            ),
        ));
    }

    // 删除后的结点向量：去掉该结点值的前 `times` 个副本。
    let first = curve
        .knots
        .iter()
        .position(|knot| *knot == u)
        .ok_or_else(|| NurbsError::new("knot.index", format!("结点 {u} 不在结点向量中")))?;
    let mut new_knots = curve.knots.clone();
    new_knots.drain(first..first + times);

    // 缩减后空间在 Greville 配置点上的插值矩阵（总正 ⇒ 可逆）。
    let degree = curve.degree;
    let dimension = if curve.rational { 4 } else { 3 };
    let mut matrix = vec![vec![0.0_f64; new_count]; new_count];
    let mut rhs = vec![vec![0.0_f64; dimension]; new_count];
    for row in 0..new_count {
        let greville: f64 =
            new_knots[(row + 1)..(row + 1 + degree)].iter().sum::<f64>() / degree as f64;
        let span = find_span(new_count - 1, degree, greville, &new_knots);
        let mut basis = vec![0.0_f64; degree + 1];
        basis_functions(span, greville, degree, &new_knots, &mut basis);
        for (offset, value) in basis.iter().enumerate() {
            matrix[row][span - degree + offset] = *value;
        }
        if curve.rational {
            rhs[row] = homogeneous_point(curve, greville).to_vec();
        } else {
            let point = euclidean_point(curve, greville)?;
            rhs[row] = vec![point.x, point.y, point.z];
        }
    }
    let solution = solve_dense_system(matrix, rhs).ok_or_else(|| {
        NurbsError::new(
            "solid-operation-failed",
            "结点删除的插值方程奇异（曲线可能不在缩减后的样条空间内）",
        )
    })?;

    let removed = if curve.rational {
        let points: Vec<[f64; 4]> = solution
            .iter()
            .map(|row| [row[0], row[1], row[2], row[3]])
            .collect();
        let (control_points, weights) = from_homogeneous_points(&points, true);
        NurbsCurve {
            reversed: curve.reversed,
            degree,
            knots: new_knots,
            control_points,
            weights,
            rational: true,
            closed: curve.closed,
            periodic: false,
        }
    } else {
        let control_points = solution
            .iter()
            .map(|row| Point3::new(row[0], row[1], row[2]))
            .collect();
        NurbsCurve {
            reversed: curve.reversed,
            degree,
            knots: new_knots,
            control_points,
            weights: Vec::new(),
            rational: false,
            closed: curve.closed,
            periodic: false,
        }
    };

    // A5.8 的“可删除性”判据：用稠密采样确认几何真的被保住，否则报错。
    let scale = coordinate_scale(curve);
    let tolerance = 1e-9 * scale + 64.0 * f64::EPSILON * magnitude(curve);
    let samples = ((old_count + 1) * 16).clamp(64, 4096);
    let deviation = max_deviation(curve, &removed, domain, samples)?;
    if deviation > tolerance {
        return Err(NurbsError::new(
            "solid-operation-failed",
            format!(
                "删除结点 {u}（{times} 次）会改变曲线几何：稠密采样最大偏差 {deviation:e} \
                 超过容差 {tolerance:e}；原曲线保持不变"
            ),
        ));
    }
    Ok(removed)
}

/// 齐次控制点求值 `[w*x, w*y, w*z, w]`（不做结构校验，调用方已校验）。
fn homogeneous_point(curve: &NurbsCurve, parameter: f64) -> [f64; 4] {
    let count = curve.control_points.len();
    let degree = curve.degree;
    let span = find_span(count - 1, degree, parameter, &curve.knots);
    let mut basis = vec![0.0_f64; degree + 1];
    basis_functions(span, parameter, degree, &curve.knots, &mut basis);
    let mut homogeneous = [0.0_f64; 4];
    for (offset, value) in basis.iter().enumerate() {
        let index = span - degree + offset;
        let weight = if curve.rational {
            curve.weights[index]
        } else {
            1.0
        };
        let point = curve.control_points[index];
        homogeneous[0] += value * weight * point.x;
        homogeneous[1] += value * weight * point.y;
        homogeneous[2] += value * weight * point.z;
        homogeneous[3] += value * weight;
    }
    homogeneous
}

/// 欧氏求值（内部辅助；参数必须在曲线参数域内）。
fn euclidean_point(curve: &NurbsCurve, parameter: f64) -> NurbsResult<Point3> {
    let point = homogeneous_point(curve, parameter);
    if point[3] == 0.0 {
        return Err(NurbsError::new(
            "curve.zero-weight",
            format!("参数 {parameter} 处的齐次权重为 0，无法还原欧氏点"),
        ));
    }
    Ok(Point3::new(
        point[0] / point[3],
        point[1] / point[3],
        point[2] / point[3],
    ))
}

/// 曲线包围盒对角线长度（至少取 `1e-12`，避免退化曲线除零/零容差）。
fn coordinate_scale(curve: &NurbsCurve) -> f64 {
    let mut minimum = [f64::INFINITY; 3];
    let mut maximum = [f64::NEG_INFINITY; 3];
    for point in &curve.control_points {
        for (axis, value) in [point.x, point.y, point.z].into_iter().enumerate() {
            minimum[axis] = minimum[axis].min(value);
            maximum[axis] = maximum[axis].max(value);
        }
    }
    let diagonal = ((maximum[0] - minimum[0]).powi(2)
        + (maximum[1] - minimum[1]).powi(2)
        + (maximum[2] - minimum[2]).powi(2))
    .sqrt();
    diagonal.max(1e-12)
}

/// 控制点坐标的最大绝对值（浮点噪声下限用）。
fn magnitude(curve: &NurbsCurve) -> f64 {
    curve
        .control_points
        .iter()
        .fold(0.0_f64, |accumulator, point| {
            accumulator
                .max(point.x.abs())
                .max(point.y.abs())
                .max(point.z.abs())
        })
}

/// 两条曲线在参数域内稠密采样上的最大欧氏偏差。
fn max_deviation(
    original: &NurbsCurve,
    candidate: &NurbsCurve,
    domain: [f64; 2],
    samples: usize,
) -> NurbsResult<f64> {
    let mut maximum = 0.0_f64;
    for step in 0..=samples {
        let parameter = domain[0] + (domain[1] - domain[0]) * (step as f64 / samples as f64);
        let original_point = euclidean_point(original, parameter)?;
        let candidate_point = euclidean_point(candidate, parameter)?;
        maximum = maximum.max(original_point.distance_to(candidate_point));
    }
    Ok(maximum)
}

/// 稠密高斯消元（列主元）求 `matrix * x = rhs`；奇异时返回 `None`。
///
/// 配置点矩阵带宽只有 `degree + 1`，但结点删除不是热路径，这里用稠密消元
/// 保持实现简单；矩阵规模 = 新控制点数。
fn solve_dense_system(mut matrix: Vec<Vec<f64>>, mut rhs: Vec<Vec<f64>>) -> Option<Vec<Vec<f64>>> {
    let size = matrix.len();
    let dimension = rhs.first().map_or(0, Vec::len);
    if size == 0 || matrix.iter().any(|row| row.len() != size) || rhs.len() != size {
        return None;
    }
    for column in 0..size {
        // 列主元：取当前列绝对值最大的行。
        let mut pivot = column;
        for row in (column + 1)..size {
            if matrix[row][column].abs() > matrix[pivot][column].abs() {
                pivot = row;
            }
        }
        if matrix[pivot][column].abs() <= 1e-14 {
            return None;
        }
        if pivot != column {
            matrix.swap(pivot, column);
            rhs.swap(pivot, column);
        }
        for row in (column + 1)..size {
            let factor = matrix[row][column] / matrix[column][column];
            if factor == 0.0 {
                continue;
            }
            for entry in column..size {
                matrix[row][entry] -= factor * matrix[column][entry];
            }
            for value in 0..dimension {
                rhs[row][value] -= factor * rhs[column][value];
            }
        }
    }
    let mut solution = vec![vec![0.0_f64; dimension]; size];
    for row in (0..size).rev() {
        for value in 0..dimension {
            let mut accumulator = rhs[row][value];
            for column in (row + 1)..size {
                accumulator -= matrix[row][column] * solution[column][value];
            }
            solution[row][value] = accumulator / matrix[row][row];
        }
    }
    Some(solution)
}

/// 便捷：曲线首末点。
pub fn endpoints(curve: &NurbsCurve) -> NurbsResult<(Point3, Point3)> {
    let domain = curve_domain(curve)?;
    Ok((
        crate::curve::evaluate(curve, domain[0])?,
        crate::curve::evaluate(curve, domain[1])?,
    ))
}
