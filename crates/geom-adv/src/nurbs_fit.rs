//! 曲线 NURBS 拟合（M6.0）：把折线采样压成**显式误差受控**的 NURBS。
//!
//! 用途：布尔输出的边（3D）与 trim（2D）目前用折线近似。`fit_nurbs=true`
//! 时把每条折线拟合为三次 NURBS（全局最小二乘 + 端点强制插值；点数不足时
//! 退化为低次精确插值），并在**折线采样参数**与**采样区间中点**两处检查
//! 最大偏差；偏差超过 `tolerance` 时函数返回失败，调用方回退折线并给 warning。
//!
//! # 拐角
//!
//! 布尔输出边可能含真实 C0 拐角（两条交线在角点汇合，或数值交线在分支
//! 交换处有跳变）。单个光滑 NURBS 无法在容差内表示拐角；这里按转角阈值把
//! 折线切成若干光滑段，每段拟合为 NURBS，再组装成 `Curve::PolyCurve`
//! （段间 G0、每段都是 NURBS）。这是保拓扑的：仍然是一条边、两个端点。
//!
//! # 设计口径
//!
//! - 输入点是几何采样，不是控制点；不假设任何参数化，内部用弦长参数化；
//! - 端点固定为输入首/末点（`P0 = samples[0]`、`P_{n-1} = samples[m-1]`），
//!   这样装配出的共享边顶点与折线版逐位一致，不引入缝隙；
//! - 误差定义是**点到源折线**的距离（3D 欧氏），不是参数空间误差；
//! - 任何数值失败（退化输入、线性方程奇异、误差超限）都返回显式错误，
//!   绝不返回一条“看起来像”的曲线。

use geom_core::curve::{Curve, NurbsCurve, PolyCurve};
use geom_core::math::Point3;

/// 拟合结果：曲线（单 NURBS 或 NURBS 段复合曲线）+ 实测最大偏差。
#[derive(Clone, Debug)]
pub(crate) struct FitResult {
    pub curve: Curve,
    pub max_error: f64,
    pub control_points: usize,
}

/// 拟合失败：带可读原因（调用方据此写 warning）。
#[derive(Clone, Debug)]
pub(crate) struct FitFailure {
    pub message: String,
    /// 已尝试到的最好误差（无可用拟合时为 `f64::INFINITY`）。
    pub best_error: f64,
}

impl FitFailure {
    fn new(message: impl Into<String>, best_error: f64) -> Self {
        Self {
            message: message.into(),
            best_error,
        }
    }
}

/// 单段拟合的最大控制点数。超过这个数后，NURBS 控制网对折线噪声不再
/// 敏感，继续加点只会放大病态与成本；此时若误差仍超限就显式回退。
const MAX_CONTROL_POINTS: usize = 192;

/// 最小二乘最多使用的数据行数。源折线可能上万点（细弦高），但拟合控制点
/// 只有上百个；用均匀抽样的 512 行已经足以约束形状，同时把 QR 成本从
/// `O(m·n²)` 降到常数级。误差检查仍然用**全部**采样点。
const MAX_FIT_ROWS: usize = 512;

/// 折线拐角判定阈值（相邻段夹角，弧度）。真实平滑曲线按弦高采样时相邻段
/// 夹角约 `弦高/步长` 量级（通常 < 1e-2 rad）；超过该阈值视为分段光滑接点。
const CORNER_ANGLE: f64 = 0.25;

/// 单段拟合超差后的次级尖角细分阈值（弧度）。数值交线在分支交换点附近可能
/// 紧邻主拐角残留 ~0.1–0.25 rad 的次级折转（且可能落在段首/段尾 `index=1`），
/// 仅在整段光滑拟合失败时才按该阈值做有界切分，不影响本来可单段拟合的光滑曲线。
const SECONDARY_CORNER_ANGLE: f64 = 0.08;

/// 拟合一条 3D 折线。`tolerance` 是**几何偏差上限**（模型单位）。
pub(crate) fn fit_curve(samples: &[Point3], tolerance: f64) -> Result<FitResult, FitFailure> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(FitFailure::new(
            format!("拟合容差必须是有限正数，实际 {tolerance}"),
            f64::INFINITY,
        ));
    }
    if samples.len() < 2 {
        return Err(FitFailure::new(
            format!("折线只有 {} 点，无法拟合", samples.len()),
            f64::INFINITY,
        ));
    }
    if samples.len() == 2 {
        return line_result(samples);
    }
    if let Some(result) = collinear_line(samples, tolerance) {
        return Ok(result);
    }
    let corners = corner_indices(samples);
    let mut segments: Vec<Curve> = Vec::with_capacity(corners.len() + 1);
    let mut max_error = 0.0_f64;
    let mut control_points = 0usize;
    let mut start = 0usize;
    let mut bounds: Vec<usize> = corners;
    bounds.push(samples.len() - 1);
    let had_primary_corners = bounds.len() > 1;
    for end in bounds {
        if end <= start {
            continue;
        }
        match fit_segment_with_fallback(&samples[start..=end], tolerance, 0) {
            Ok(fitted) => {
                for result in fitted {
                    max_error = max_error.max(result.max_error);
                    control_points += result.control_points;
                    segments.push(result.curve);
                }
            }
            Err(failure) => {
                if had_primary_corners {
                    return Err(FitFailure::new(
                        format!(
                            "拐角切段后第 {} 段拟合失败：{}",
                            segments.len() + 1,
                            failure.message
                        ),
                        failure.best_error,
                    ));
                }
                return Err(failure);
            }
        }
        start = end;
    }
    if segments.is_empty() {
        return Err(FitFailure::new("拐角切段后没有可拟合的段", f64::INFINITY));
    }
    if segments.len() == 1 {
        return Ok(FitResult {
            curve: segments.pop().unwrap(),
            max_error,
            control_points,
        });
    }
    let polycurve = PolyCurve::new(segments, Vec::new()).ok_or_else(|| {
        FitFailure::new("拐角切段后的 PolyCurve 构造失败（段参数域非法）", max_error)
    })?;
    Ok(FitResult {
        curve: Curve::PolyCurve(polycurve),
        max_error,
        control_points,
    })
}

/// 拟合单个候选光滑段；若整段超差且存在明显次级折转（> [`SECONDARY_CORNER_ANGLE`]），
/// 在最大折转处做有界切分（最多 2 层），逐段拟合为精确误差受控的 NURBS。
fn fit_segment_with_fallback(
    samples: &[Point3],
    tolerance: f64,
    depth: usize,
) -> Result<Vec<FitResult>, FitFailure> {
    match fit_smooth(samples, tolerance) {
        Ok(result) => Ok(vec![result]),
        Err(failure) => {
            if depth >= 2 || samples.len() < 4 {
                return Err(failure);
            }
            let Some(split_index) = sharpest_turn_index(samples, SECONDARY_CORNER_ANGLE) else {
                return Err(failure);
            };
            let mut left =
                fit_segment_with_fallback(&samples[..=split_index], tolerance, depth + 1)?;
            let right = fit_segment_with_fallback(&samples[split_index..], tolerance, depth + 1)?;
            left.extend(right);
            Ok(left)
        }
    }
}

fn sharpest_turn_index(samples: &[Point3], threshold: f64) -> Option<usize> {
    let mut best_angle = threshold;
    let mut best_index = None;
    for index in 1..samples.len().saturating_sub(1) {
        let incoming = samples[index] - samples[index - 1];
        let outgoing = samples[index + 1] - samples[index];
        let (Some(incoming), Some(outgoing)) = (incoming.normalized(), outgoing.normalized())
        else {
            continue;
        };
        let angle = incoming.dot(outgoing).clamp(-1.0, 1.0).acos();
        if angle > best_angle {
            best_angle = angle;
            best_index = Some(index);
        }
    }
    best_index
}

/// 2D（`z = 0`）曲线拟合；与 3D 共用同一数值内核。
pub(crate) fn fit_curve_2d(samples: &[[f64; 2]], tolerance: f64) -> Result<FitResult, FitFailure> {
    let points: Vec<Point3> = samples
        .iter()
        .map(|uv| Point3::new(uv[0], uv[1], 0.0))
        .collect();
    fit_curve(&points, tolerance)
}

/// 单段光滑拟合（不含拐角切分）。
fn fit_smooth(samples: &[Point3], tolerance: f64) -> Result<FitResult, FitFailure> {
    if samples.len() == 2 {
        return line_result(samples);
    }
    if let Some(result) = collinear_line(samples, tolerance) {
        return Ok(result);
    }
    let params = chord_parameters(samples).ok_or_else(|| {
        FitFailure::new(
            "折线总弦长为 0（所有采样点重合），无法参数化",
            f64::INFINITY,
        )
    })?;
    let count = samples.len();
    let degree = if count >= 4 { 3 } else { count - 1 };
    let minimum_controls = (degree + 1).max(4).min(count);
    let mut controls = minimum_controls;
    let mut best = FitFailure::new("未尝试任何拟合", f64::INFINITY);
    loop {
        match fit_with_control_count(samples, &params, degree, controls, tolerance) {
            Ok(result) => return Ok(result),
            Err(failure) => {
                if failure.best_error < best.best_error {
                    best = failure.clone();
                }
            }
        }
        if controls >= count || controls >= MAX_CONTROL_POINTS {
            break;
        }
        let next = (controls * 3 / 2)
            .max(controls + 1)
            .min(count)
            .min(MAX_CONTROL_POINTS);
        if next == controls {
            break;
        }
        controls = next;
    }
    let final_message = if count > MAX_CONTROL_POINTS {
        format!(
            "{count} 点折线在 {MAX_CONTROL_POINTS} 个控制点内达不到拟合容差（最好偏差 {:.3e} > {tolerance:.3e}）",
            best.best_error
        )
    } else {
        format!(
            "{count} 点折线在全局插值下仍达不到拟合容差（最好偏差 {:.3e} > {tolerance:.3e}）",
            best.best_error
        )
    };
    Err(FitFailure::new(final_message, best.best_error))
}

fn line_result(samples: &[Point3]) -> Result<FitResult, FitFailure> {
    let start = samples[0];
    let end = samples[samples.len() - 1];
    if start.distance_to(end) <= 0.0 {
        return Err(FitFailure::new(
            "折线首末点重合且长度为 0，无法拟合为直线",
            f64::INFINITY,
        ));
    }
    Ok(FitResult {
        curve: Curve::Nurbs(line_nurbs(start, end)),
        max_error: 0.0,
        control_points: 2,
    })
}

fn line_nurbs(start: Point3, end: Point3) -> NurbsCurve {
    NurbsCurve {
        reversed: false,
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![start, end],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    }
}

/// 折线是否整体落在首末连线的一个 `tolerance` 管子里；是则返回精确直线。
fn collinear_line(samples: &[Point3], tolerance: f64) -> Option<FitResult> {
    let start = samples[0];
    let end = samples[samples.len() - 1];
    let direction = end - start;
    let length = direction.length();
    if length <= tolerance {
        return None;
    }
    let unit = direction / length;
    let mut maximum = 0.0_f64;
    for sample in samples {
        let relative = *sample - start;
        let perpendicular = relative - unit * relative.dot(unit);
        maximum = maximum.max(perpendicular.length());
    }
    if maximum > tolerance {
        return None;
    }
    Some(FitResult {
        curve: Curve::Nurbs(line_nurbs(start, end)),
        max_error: maximum,
        control_points: 2,
    })
}

/// 弦长参数化（归一化到 `[0, 1]`）。总长为 0 或出现非有限点时返回 `None`。
fn chord_parameters(samples: &[Point3]) -> Option<Vec<f64>> {
    let mut params = Vec::with_capacity(samples.len());
    let mut total = 0.0;
    params.push(0.0);
    for window in samples.windows(2) {
        let step = window[0].distance_to(window[1]);
        if !step.is_finite() {
            return None;
        }
        total += step;
        params.push(total);
    }
    if !total.is_finite() || total <= 0.0 {
        return None;
    }
    for value in params.iter_mut() {
        *value /= total;
    }
    // 重复点会产生相等参数：给一个极小的单调推进，保证结点向量严格递增。
    let mut previous = params[0];
    for value in params.iter_mut().skip(1) {
        if *value <= previous {
            *value = previous + 1e-12;
        }
        previous = *value;
    }
    if *params.last().unwrap() > 1.0 {
        let last = *params.last().unwrap();
        for value in params.iter_mut() {
            *value /= last;
        }
    }
    *params.last_mut().unwrap() = 1.0;
    Some(params)
}

/// 找出折线上的真实拐角下标（相邻段夹角 > [`CORNER_ANGLE`]）。
///
/// 靠得太近端点（两侧不足 2 个采样）的拐角忽略：相邻段太少时无法稳定
/// 约束两侧拟合。**不合并连续拐角**：数值交线在分支交换处会出现「两连
/// 拐角」（方向 a→b→c 的两段各自急转），合并会把中间那一小段并进长段，
/// 导致长段里残留一个 45° 尖角、拟合必然超差。分开后中间段可能只有 2 个
/// 点，退化为直线 NURBS，正好精确。
fn corner_indices(samples: &[Point3]) -> Vec<usize> {
    let mut corners: Vec<usize> = Vec::new();
    for index in 2..samples.len().saturating_sub(2) {
        let incoming = samples[index] - samples[index - 1];
        let outgoing = samples[index + 1] - samples[index];
        let (Some(incoming), Some(outgoing)) = (incoming.normalized(), outgoing.normalized())
        else {
            continue;
        };
        let angle = incoming.dot(outgoing).clamp(-1.0, 1.0).acos();
        if angle > CORNER_ANGLE {
            corners.push(index);
        }
    }
    corners
}

/// 由**数据参数**构造 clamped 结点向量（averaging 法）。
///
/// `controls` 个控制点、次数 `degree`：前 `degree+1` 个 0、后 `degree+1` 个 1，
/// 内部 `controls-degree-1` 个结点取「重采样到控制点站位的参数」的相邻平均。
///
/// 注意不能直接拿全部数据参数做平均：最小二乘时数据点远多于控制点，直接
/// 平均只会用到最前面 `controls` 个参数，结点全部挤在参数域开头（实测圆拟合
/// 误差退化到 1/n）。这里先把弦长参数按 `k/(controls-1)` 重采样成
/// `controls` 个站点参数 `q_k`，再对 `q` 做 averaging；数据点与控制点同数时
/// 退化为标准全局插值结点。
fn build_knots(params: &[f64], controls: usize, degree: usize) -> Vec<f64> {
    let mut knots = vec![0.0; controls + degree + 1];
    if controls <= degree + 1 {
        for value in knots.iter_mut().skip(controls) {
            *value = 1.0;
        }
        return knots;
    }
    let count = params.len();
    let stations: Vec<f64> = (0..controls)
        .map(|index| {
            let position = index as f64 * (count - 1) as f64 / (controls - 1) as f64;
            let low = position.floor() as usize;
            let high = (low + 1).min(count - 1);
            let fraction = position - low as f64;
            params[low] * (1.0 - fraction) + params[high] * fraction
        })
        .collect();
    let interior = controls - degree - 1;
    for position in 0..interior {
        // j = position + 1；U[j + p] = average(q[j ..= j + p - 1])。
        let start = position + 1;
        let mut sum = 0.0;
        for offset in 0..degree {
            sum += stations[start + offset];
        }
        knots[degree + 1 + position] = sum / degree as f64;
    }
    for value in knots.iter_mut().skip(controls) {
        *value = 1.0;
    }
    knots
}

/// de Boor 基函数：返回 `(控制点下标, 值)`，只含 `degree + 1` 个非零项。
fn basis_row(controls: usize, degree: usize, knots: &[f64], parameter: f64) -> Vec<(usize, f64)> {
    let last_span = controls.saturating_sub(1);
    let span = if parameter >= 1.0 {
        last_span
    } else if parameter <= 0.0 {
        degree
    } else {
        // 找满足 knots[span] <= u 的**最右**区间（重结点时取右侧）。
        let position = knots[degree..=last_span].partition_point(|value| *value <= parameter);
        (degree + position.saturating_sub(1))
            .max(degree)
            .min(last_span)
    };
    let span = span.max(degree).min(last_span);
    let mut values = vec![0.0; degree + 1];
    let mut left = vec![0.0; degree + 1];
    let mut right = vec![0.0; degree + 1];
    values[0] = 1.0;
    for order in 1..=degree {
        left[order] = parameter - knots[span + 1 - order];
        right[order] = knots[span + order] - parameter;
        let mut saved = 0.0;
        for index in 0..order {
            let denominator = right[index + 1] + left[order - index];
            let value = if denominator.abs() <= f64::MIN_POSITIVE {
                0.0
            } else {
                values[index] / denominator
            };
            values[index] = saved + right[index + 1] * value;
            saved = left[order - index] * value;
        }
        values[order] = saved;
    }
    (0..=degree)
        .map(|offset| (span - degree + offset, values[offset]))
        .filter(|(_, value)| *value != 0.0)
        .collect()
}

/// 曲线上参数 `parameter` 处的点；使用与拟合一致的基函数。
fn evaluate_with(
    knots: &[f64],
    control_points: &[Point3],
    degree: usize,
    parameter: f64,
) -> Point3 {
    let controls = control_points.len();
    let row = basis_row(controls, degree, knots, parameter.clamp(0.0, 1.0));
    let mut point = Point3::ORIGIN;
    for (index, weight) in row {
        point += control_points[index].to_vec3() * weight;
    }
    point
}

/// 用固定控制点数做一次最小二乘（端点固定），并测最大偏差。
fn fit_with_control_count(
    samples: &[Point3],
    params: &[f64],
    degree: usize,
    controls: usize,
    tolerance: f64,
) -> Result<FitResult, FitFailure> {
    let count = samples.len();
    if controls < degree + 1 || controls > count {
        return Err(FitFailure::new(
            format!("控制点数 {controls} 不在 [{}, {count}] 内", degree + 1),
            f64::INFINITY,
        ));
    }
    let knots = build_knots(params, controls, degree);
    let start = samples[0];
    let end = samples[count - 1];
    let mut control_points: Vec<Point3> = Vec::with_capacity(controls);
    control_points.push(start);
    if controls == 2 {
        control_points.push(end);
    } else {
        let free = controls - 2;
        // 超定系统 A·x = b（A 为 selected × free，b 每行一个 3D 残差），
        // 用 Householder QR 求解。**不用正规方程**：AᵀA 的条件数是 A 的平方，
        // 控制点上百时会把 f64 精度吃光（实测圆拟合误差退化到 1/n）。
        let selected = fit_rows(count);
        let rows = selected.len();
        let mut matrix = vec![0.0; rows * free];
        let mut rhs = vec![0.0; rows * 3];
        for (row_index, &index) in selected.iter().enumerate() {
            let parameter = params[index];
            let row = basis_row(controls, degree, &knots, parameter);
            let residual = samples[index]
                - start.to_vec3() * weight_of(&row, 0)
                - end.to_vec3() * weight_of(&row, controls - 1);
            for &(basis_index, weight) in &row {
                if basis_index == 0 || basis_index == controls - 1 {
                    continue;
                }
                matrix[row_index * free + basis_index - 1] = weight;
            }
            rhs[row_index * 3] = residual.x;
            rhs[row_index * 3 + 1] = residual.y;
            rhs[row_index * 3 + 2] = residual.z;
        }
        if rows == 0 {
            return Err(FitFailure::new("没有可用于拟合的内部数据点", f64::INFINITY));
        }
        let solution = solve_least_squares(matrix, rhs, rows, free).ok_or_else(|| {
            FitFailure::new(
                format!("{controls} 个控制点的最小二乘 QR 分解奇异"),
                f64::INFINITY,
            )
        })?;
        for index in 0..free {
            control_points.push(Point3::new(
                solution[index * 3],
                solution[index * 3 + 1],
                solution[index * 3 + 2],
            ));
        }
        control_points.push(end);
    }
    if control_points.iter().any(|point| !point.is_finite()) {
        return Err(FitFailure::new("拟合控制点出现非有限值", f64::INFINITY));
    }
    let max_error = measure_deviation(&control_points, &knots, degree, samples, params);
    if max_error.is_finite() && max_error <= tolerance {
        Ok(FitResult {
            curve: Curve::Nurbs(NurbsCurve {
                reversed: false,
                degree,
                knots,
                control_points,
                weights: Vec::new(),
                rational: false,
                closed: false,
                periodic: false,
            }),
            max_error,
            control_points: controls,
        })
    } else {
        Err(FitFailure::new(
            format!("{controls} 个控制点拟合偏差 {max_error:.3e} 超过容差 {tolerance:.3e}"),
            max_error,
        ))
    }
}

/// 均匀抽取用于最小二乘的内部数据行（含首末点，排除端点本身）。
fn fit_rows(count: usize) -> Vec<usize> {
    if count <= 2 {
        return Vec::new();
    }
    let interior = count - 2;
    let wanted = (MAX_FIT_ROWS.saturating_sub(1)).min(interior);
    if wanted == 0 {
        return Vec::new();
    }
    if wanted == interior {
        return (1..count - 1).collect();
    }
    let mut indices = Vec::with_capacity(wanted);
    for slot in 0..wanted {
        let index = 1 + slot * interior / wanted;
        if indices.last().copied() != Some(index) {
            indices.push(index);
        }
    }
    indices
}

fn weight_of(row: &[(usize, f64)], index: usize) -> f64 {
    row.iter()
        .find(|(basis_index, _)| *basis_index == index)
        .map(|(_, weight)| *weight)
        .unwrap_or(0.0)
}

/// 拟合曲线相对源折线的**采样最大偏差**（sampled max error），**不是误差上界**。
///
/// 采样口径（每段折线只有 2 个端点采样参与）：
/// 1. 在每个采样参数 `params[index]` 处求拟合曲线的点，量到 `samples[index]`
///    的欧氏距离；
/// 2. 对每两个相邻采样参数取中点求值，量到对应折线段
///    `samples[index] → samples[index+1]` 的距离（点到线段距离）。
///
/// 两者取最大。曲线在采样点之间的真实偏差没有上界保证：曲率大或采样稀疏时，
/// 采样点之间（尤其端点附近）的偏差可能更大，**真实上界未给出**。
///
/// 该值同时是拟合的接受判据（`max_error <= tolerance` 才返回成功），所以成功
/// 结果里的误差恒不超过请求的 `tolerance`；上层把它暴露为
/// [`crate::boolean_curved::CurvedBooleanReport::fit_max_error`]（字段名保留
/// 以兼容现有 API，自指风险详见该字段的“语义”小节）。
fn measure_deviation(
    control_points: &[Point3],
    knots: &[f64],
    degree: usize,
    samples: &[Point3],
    params: &[f64],
) -> f64 {
    let mut maximum = 0.0_f64;
    for (index, sample) in samples.iter().enumerate() {
        let point = evaluate_with(knots, control_points, degree, params[index]);
        let error = point.distance_to(*sample);
        if error > maximum {
            maximum = error;
        }
    }
    for index in 0..samples.len().saturating_sub(1) {
        let parameter = 0.5 * (params[index] + params[index + 1]);
        let point = evaluate_with(knots, control_points, degree, parameter);
        let error = point_segment_distance(point, samples[index], samples[index + 1]);
        if error > maximum {
            maximum = error;
        }
    }
    maximum
}

fn point_segment_distance(point: Point3, start: Point3, end: Point3) -> f64 {
    let delta = end - start;
    let length_squared = delta.length_squared();
    if length_squared <= 0.0 {
        return point.distance_to(start);
    }
    let t = ((point - start).dot(delta) / length_squared).clamp(0.0, 1.0);
    point.distance_to(start + delta * t)
}

/// Householder QR 最小二乘：解超定系统 `A·x = b`（`a` 行主序 `rows × cols`，
/// `b` 为 `rows × 3`），返回 `cols × 3` 解。奇异时返回 `None`。
fn solve_least_squares(
    mut a: Vec<f64>,
    mut b: Vec<f64>,
    rows: usize,
    cols: usize,
) -> Option<Vec<f64>> {
    if cols == 0 {
        return Some(Vec::new());
    }
    if rows < cols || a.len() != rows * cols || b.len() != rows * 3 {
        return None;
    }
    let mut vector = vec![0.0; rows];
    for column in 0..cols {
        let mut norm = 0.0;
        for row in column..rows {
            let value = a[row * cols + column];
            norm += value * value;
        }
        norm = norm.sqrt();
        if !norm.is_finite() || norm <= 1e-14 {
            return None;
        }
        let diagonal = a[column * cols + column];
        let alpha = if diagonal >= 0.0 { -norm } else { norm };
        let length = rows - column;
        vector[0] = diagonal - alpha;
        for offset in 1..length {
            vector[offset] = a[(column + offset) * cols + column];
        }
        let vector_norm: f64 = vector[..length].iter().map(|value| value * value).sum();
        if vector_norm <= 1e-28 {
            if diagonal.abs() <= 1e-14 {
                return None;
            }
            continue;
        }
        for target in column..cols {
            let mut dot = 0.0;
            for offset in 0..length {
                dot += vector[offset] * a[(column + offset) * cols + target];
            }
            let factor = 2.0 * dot / vector_norm;
            for offset in 0..length {
                a[(column + offset) * cols + target] -= factor * vector[offset];
            }
        }
        for component in 0..3 {
            let mut dot = 0.0;
            for offset in 0..length {
                dot += vector[offset] * b[(column + offset) * 3 + component];
            }
            let factor = 2.0 * dot / vector_norm;
            for offset in 0..length {
                b[(column + offset) * 3 + component] -= factor * vector[offset];
            }
        }
    }
    let mut solution = vec![0.0; cols * 3];
    for row in (0..cols).rev() {
        let mut value = [b[row * 3], b[row * 3 + 1], b[row * 3 + 2]];
        for column in row + 1..cols {
            let coefficient = a[row * cols + column];
            for component in 0..3 {
                value[component] -= coefficient * solution[column * 3 + component];
            }
        }
        let diagonal = a[row * cols + row];
        if diagonal.abs() <= 1e-14 {
            return None;
        }
        for component in 0..3 {
            solution[row * 3 + component] = value[component] / diagonal;
        }
    }
    if solution.iter().any(|value| !value.is_finite()) {
        return None;
    }
    Some(solution)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn circle(radius: f64, count: usize) -> Vec<Point3> {
        (0..=count)
            .map(|index| {
                let angle = std::f64::consts::TAU * index as f64 / count as f64;
                Point3::new(radius * angle.cos(), radius * angle.sin(), 0.0)
            })
            .collect()
    }

    #[test]
    fn straight_polyline_fits_with_two_control_points() {
        let samples = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.5, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        ];
        let result = fit_curve(&samples, 1e-9).expect("直线拟合");
        let Curve::Nurbs(curve) = result.curve else {
            panic!("共线折线应拟合为单条 NURBS");
        };
        assert_eq!(curve.degree, 1);
        assert_eq!(result.max_error, 0.0);
    }

    #[test]
    fn circle_fit_respects_tolerance_and_endpoints() {
        // 2048 段折线的弦高约 1.2e-6；拟合容差取 2e-6（含源折线本身的
        // 弦高预算），否则“拟合到折线”在数学上不可达。
        let samples = circle(1.0, 2048);
        let result = fit_curve(&samples, 2e-6).expect("圆拟合");
        assert!(result.max_error <= 2e-6, "误差 {}", result.max_error);
        assert!(
            result.control_points > 4,
            "圆需要多于 4 个控制点才能达到 2e-6"
        );
        let Curve::Nurbs(curve) = result.curve else {
            panic!("光滑圆应拟合为单条 NURBS");
        };
        let start = curve.control_points.first().copied().unwrap();
        let end = curve.control_points.last().copied().unwrap();
        assert_eq!(start, samples[0]);
        assert_eq!(end, *samples.last().unwrap());
    }

    #[test]
    fn corner_polyline_fits_as_nurbs_segments() {
        // L 形折线：两条长直线在直角处相接。单个三次 NURBS 无法在 1e-9
        // 内表示直角，必须切段成 PolyCurve（每段都是 NURBS）。
        let mut samples = Vec::new();
        for index in 0..=50 {
            samples.push(Point3::new(index as f64 / 50.0, 0.0, 0.0));
        }
        for index in 1..=50 {
            samples.push(Point3::new(1.0, index as f64 / 50.0, 0.0));
        }
        let result = fit_curve(&samples, 1e-9).expect("L 形拟合");
        let Curve::PolyCurve(polycurve) = result.curve else {
            panic!("带直角折线应拟合为 NURBS 段复合曲线");
        };
        assert_eq!(polycurve.segments.len(), 2);
        for segment in &polycurve.segments {
            assert!(matches!(segment, Curve::Nurbs(_)), "每段必须是 NURBS");
        }
        assert!(result.max_error <= 1e-9);
    }

    #[test]
    fn impossible_tolerance_fails_explicitly() {
        let samples = circle(1.0, 32);
        let error = fit_curve(&samples, 1e-15).expect_err("粗折线不可能达到 1e-15");
        assert!(
            error.best_error.is_finite(),
            "失败时也应报告最好误差，实际 {}",
            error.best_error
        );
        assert!(error.message.contains("拟合"), "原因：{}", error.message);
    }

    #[test]
    fn fit_curve_2d_fits_arc_and_line_within_tolerance() {
        let count = 1024usize;
        let arc: Vec<[f64; 2]> = (0..=count)
            .map(|index| {
                let angle = std::f64::consts::FRAC_PI_2 * index as f64 / count as f64;
                [angle.cos(), angle.sin()]
            })
            .collect();
        let result = fit_curve_2d(&arc, 2e-6).expect("2D 圆弧拟合");
        assert!(result.max_error <= 2e-6, "2D 误差 {}", result.max_error);
        let Curve::Nurbs(curve) = result.curve else {
            panic!("光滑 2D 圆弧应拟合为单条 NURBS");
        };
        assert!(curve.control_points.iter().all(|p| p.z == 0.0));
        assert_eq!(curve.control_points[0], Point3::new(1.0, 0.0, 0.0));
        assert_eq!(
            *curve.control_points.last().unwrap(),
            Point3::new(arc[count][0], arc[count][1], 0.0)
        );

        let straight = [[0.0, 0.0], [0.5, 0.25], [1.0, 0.5]];
        let line = fit_curve_2d(&straight, 1e-9).expect("2D 直线拟合");
        assert_eq!(line.control_points, 2);
        assert_eq!(line.max_error, 0.0);
    }

    #[test]
    fn rejects_invalid_tolerance_too_few_samples_and_coincident_points() {
        let line = [Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)];
        for tolerance in [0.0, -1e-3, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let err = fit_curve(&line, tolerance).expect_err("非法容差应拒绝");
            assert!(err.best_error.is_infinite(), "非法容差应无有效拟合");
        }
        assert!(fit_curve(&[], 1e-6).is_err());
        assert!(fit_curve(&[Point3::ORIGIN], 1e-6).is_err());
        assert!(fit_curve_2d(&[[0.0, 0.0]], 1e-6).is_err());

        let coincident_two = [Point3::ORIGIN, Point3::ORIGIN];
        assert!(fit_curve(&coincident_two, 1e-6).is_err());
        let coincident_many = [Point3::new(1.0, 2.0, 3.0); 5];
        assert!(fit_curve(&coincident_many, 1e-6).is_err());
        assert!(fit_curve_2d(&[[0.5, 0.5]; 4], 1e-6).is_err());
    }
}
