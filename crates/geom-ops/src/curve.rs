//! 曲线编辑基础（M4.0）：split / trim / join / extend / reverse。
//!
//! 设计约定：
//! - 参数一律用曲线**自然参数域**：Line/Polyline 为 `[0,1]`，Arc 为角度
//!   `[startAngle, endAngle]`（要求递增），Nurbs 为结点域；
//! - `reversed` 只表示使用方向，不影响几何参数化；编辑算子按自然方向工作，
//!   `reverse` 只翻转该标志（几何/参数化不变，`directedStart/End` 互换）；
//! - 曲线类型尽量保持：Line/Arc/Polyline 的 split/trim 返回同类型，NURBS
//!   走结点插入 + 控制点切分（有理曲线在齐次空间，几何不变）；
//! - `join` 要求两条曲线**端点相接（G0）**、次数相同、clamped 非周期；
//!   返回 NURBS（接点处 C0，接点重数 = degree）；
//! - `extend` 分切线延伸与曲率延伸：切线延伸精确沿端点切向（G1）；曲率延伸
//!   用端点密切圆采样构造同次数 Bezier 段，端点 G0 精确、G1 由首个控制点
//!   保证，曲率是近似（一次曲线退化为切线延伸，文档标明）。
//!
//! 不实现：untrim（恢复被裁掉的原曲线）、2D pcurve 编辑、曲面编辑。

use geom_core::curve::{ArcCurve, Curve, LineCurve, PolylineCurve};
use geom_core::math::{Point3, Vec3};
use geom_core::NurbsCurve;
use geom_nurbs::{
    any_domain, curve_domain as nurbs_domain, derivatives, evaluate, evaluate_any, split,
    tangent_any, to_nurbs,
};

use crate::error::{OpsError, OpsResult};

/// trim 的两种语义。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TrimMode {
    /// 保留 `[start, end]` 区间。
    Keep,
    /// 删除 `[start, end]` 区间，返回剩余部分（可能 0/1/2 段）。
    Remove,
}

/// 延伸端。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CurveEnd {
    Start,
    End,
}

/// 延伸方式。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ExtendMode {
    /// 沿端点单位切向做直线延伸（精确 G1）。
    Tangent,
    /// 沿端点密切圆做基础曲率延伸（近似，端点 G1；一次曲线退化为切线）。
    Curvature,
}

/* ───────────────────────────── 基本查询 ───────────────────────────── */

/// 曲线自然参数域（同时做基本结构校验）。
pub fn curve_domain(curve: &Curve) -> OpsResult<[f64; 2]> {
    match curve {
        Curve::Line(_) | Curve::Polyline(_) => Ok([0.0, 1.0]),
        Curve::Arc(arc) => {
            if !arc.start_angle.is_finite() || !arc.end_angle.is_finite() {
                return Err(OpsError::new("curve.arc-angle", "圆弧起止角必须是有限数"));
            }
            if arc.end_angle <= arc.start_angle {
                return Err(OpsError::new(
                    "curve.arc-domain",
                    format!(
                        "圆弧参数域要求 endAngle > startAngle，实际 [{}, {}]（M4.0 限制）",
                        arc.start_angle, arc.end_angle
                    ),
                ));
            }
            Ok([arc.start_angle, arc.end_angle])
        }
        Curve::Nurbs(nurbs) => nurbs_domain(nurbs).map_err(Into::into),
    }
}

/// 曲线是否周期（只有周期 NURBS；闭合但不周期的曲线返回 `false`）。
pub fn curve_is_periodic(curve: &Curve) -> bool {
    matches!(curve, Curve::Nurbs(nurbs) if nurbs.periodic)
}

/// 曲线求值（自然方向）。
pub fn curve_evaluate(curve: &Curve, parameter: f64) -> OpsResult<Point3> {
    evaluate_any(curve, parameter).map_err(Into::into)
}

/// 曲线一阶切向量（未单位化，自然方向）。
pub fn curve_tangent(curve: &Curve, parameter: f64) -> OpsResult<Vec3> {
    tangent_any(curve, parameter).map_err(Into::into)
}

/// 曲线是否闭合（首末点距离 ≤ `tolerance`）。
pub fn curve_is_closed(curve: &Curve, tolerance: f64) -> OpsResult<bool> {
    if !tolerance.is_finite() || tolerance < 0.0 {
        return Err(OpsError::new(
            "curve.tolerance",
            format!("闭合判定容差必须是非负有限数，实际为 {tolerance}"),
        ));
    }
    let domain = curve_domain(curve)?;
    let start = curve_evaluate(curve, domain[0])?;
    let end = curve_evaluate(curve, domain[1])?;
    Ok(start.distance_to(end) <= tolerance)
}

/* ───────────────────────────── split ───────────────────────────── */

/// 按参数把曲线切成两段，返回 `(左段, 右段)`。
///
/// 参数必须严格位于参数域内部；Line/Arc/Polyline 返回同类型子曲线，
/// NURBS 用结点插入后切分控制点（几何与差分前一致）。
pub fn split_curve(curve: &Curve, parameter: f64) -> OpsResult<(Curve, Curve)> {
    let domain = curve_domain(curve)?;
    if !parameter.is_finite() {
        return Err(OpsError::new("split.parameter", "分裂参数必须是有限数"));
    }
    let span = (domain[1] - domain[0]).abs();
    let tolerance = 1e-12 * span.max(1.0);
    if parameter <= domain[0] + tolerance || parameter >= domain[1] - tolerance {
        return Err(OpsError::new(
            "split.domain",
            format!(
                "分裂参数 {parameter} 必须严格位于参数域 ({}, {}) 内部",
                domain[0], domain[1]
            ),
        ));
    }
    match curve {
        Curve::Line(line) => {
            let point = line.start.lerp(line.end, parameter);
            let left = Curve::Line(LineCurve {
                reversed: line.reversed,
                start: line.start,
                end: point,
            });
            let right = Curve::Line(LineCurve {
                reversed: line.reversed,
                start: point,
                end: line.end,
            });
            Ok((left, right))
        }
        Curve::Arc(arc) => {
            let left = Curve::Arc(ArcCurve {
                start_angle: arc.start_angle,
                end_angle: parameter,
                ..arc.clone()
            });
            let right = Curve::Arc(ArcCurve {
                start_angle: parameter,
                end_angle: arc.end_angle,
                ..arc.clone()
            });
            Ok((left, right))
        }
        Curve::Polyline(polyline) => split_polyline(polyline, parameter),
        Curve::Nurbs(nurbs) => {
            let (left, right) = split(nurbs, parameter)?;
            Ok((Curve::Nurbs(left), Curve::Nurbs(right)))
        }
    }
}

fn split_polyline(polyline: &PolylineCurve, parameter: f64) -> OpsResult<(Curve, Curve)> {
    let points = polyline_points(polyline);
    if points.len() < 2 {
        return Err(OpsError::new(
            "curve.degenerate",
            "折线少于 2 个点，无法分裂",
        ));
    }
    let segments = points.len() - 1;
    let scaled = parameter * segments as f64;
    let index = (scaled.floor() as usize).min(segments - 1);
    let local = scaled - index as f64;
    let split_point = points[index].lerp(points[index + 1], local);
    let (left_points, right_points) = if local <= 1e-12 {
        (points[..=index].to_vec(), points[index..].to_vec())
    } else {
        let mut left = points[..=index].to_vec();
        left.push(split_point);
        let mut right = vec![split_point];
        right.extend_from_slice(&points[index + 1..]);
        (left, right)
    };
    if left_points.len() < 2 || right_points.len() < 2 {
        return Err(OpsError::new(
            "split.degenerate",
            "折线分裂产生了退化片段（少于 2 个点）",
        ));
    }
    Ok((
        Curve::Polyline(PolylineCurve {
            reversed: polyline.reversed,
            points: left_points,
            closed: false,
        }),
        Curve::Polyline(PolylineCurve {
            reversed: polyline.reversed,
            points: right_points,
            closed: false,
        }),
    ))
}

/// 折线实际参与几何的点列（闭合时补闭合点）。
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

/* ───────────────────────────── trim ───────────────────────────── */

/// 按参数区间 trim。
///
/// - `TrimMode::Keep`：保留 `[start, end]`，返回 1 段；
/// - `TrimMode::Remove`：删除 `[start, end]`，返回 0..2 段；
/// - 周期曲线允许 `start > end` 表示跨周期区间（例如闭合圆上从 3.5 到 0.5）。
///
/// 参数越界返回错误；零长度区间返回错误（避免调用方误用）。
pub fn trim_curve(curve: &Curve, start: f64, end: f64, mode: TrimMode) -> OpsResult<Vec<Curve>> {
    let domain = curve_domain(curve)?;
    if !start.is_finite() || !end.is_finite() {
        return Err(OpsError::new("trim.parameter", "trim 参数必须是有限数"));
    }
    let span = (domain[1] - domain[0]).abs();
    let tolerance = 1e-12 * span.max(1.0);
    for (name, value) in [("start", start), ("end", end)] {
        if value < domain[0] - tolerance || value > domain[1] + tolerance {
            return Err(OpsError::new(
                "trim.domain",
                format!(
                    "trim {name} = {value} 超出参数域 [{}, {}]",
                    domain[0], domain[1]
                ),
            ));
        }
    }
    let start = start.clamp(domain[0], domain[1]);
    let end = end.clamp(domain[0], domain[1]);
    let periodic = curve_is_periodic(curve);
    if start > end + tolerance {
        if !periodic {
            return Err(OpsError::new(
                "trim.domain",
                format!("非周期曲线要求 start <= end，实际 [{start}, {end}]"),
            ));
        }
        // 跨周期：把区间拆成 [start, domain.1] 与 [domain.0, end]。
        return match mode {
            TrimMode::Keep => Ok(vec![
                sub_curve(curve, start, domain[1])?,
                sub_curve(curve, domain[0], end)?,
            ]),
            TrimMode::Remove => Ok(vec![sub_curve(curve, end, start)?]),
        };
    }
    if (end - start).abs() <= tolerance {
        return Err(OpsError::new(
            "trim.empty",
            format!("trim 区间长度为零：参数 {} 与 {} 重合", start, end),
        ));
    }
    match mode {
        TrimMode::Keep => Ok(vec![sub_curve(curve, start, end)?]),
        TrimMode::Remove => {
            let mut pieces = Vec::new();
            if start > domain[0] + tolerance {
                pieces.push(sub_curve(curve, domain[0], start)?);
            }
            if end < domain[1] - tolerance {
                pieces.push(sub_curve(curve, end, domain[1])?);
            }
            Ok(pieces)
        }
    }
}

/// 取参数子区间 `[a, b]`（要求 `a < b`，尽量保持曲线类型）。
fn sub_curve(curve: &Curve, a: f64, b: f64) -> OpsResult<Curve> {
    let domain = curve_domain(curve)?;
    let span = (domain[1] - domain[0]).abs();
    let tolerance = 1e-12 * span.max(1.0);
    if b <= a + tolerance {
        return Err(OpsError::new(
            "trim.empty",
            format!("子区间 [{a}, {b}] 长度为零"),
        ));
    }
    if a <= domain[0] + tolerance && b >= domain[1] - tolerance {
        return Ok(curve.clone());
    }
    match curve {
        Curve::Line(line) => Ok(Curve::Line(LineCurve {
            reversed: line.reversed,
            start: line.start.lerp(line.end, a),
            end: line.start.lerp(line.end, b),
        })),
        Curve::Arc(arc) => Ok(Curve::Arc(ArcCurve {
            start_angle: a,
            end_angle: b,
            ..arc.clone()
        })),
        Curve::Polyline(polyline) => sub_polyline(polyline, a, b),
        Curve::Nurbs(nurbs) => {
            if a <= domain[0] + tolerance {
                Ok(Curve::Nurbs(split(nurbs, b)?.0))
            } else if b >= domain[1] - tolerance {
                Ok(Curve::Nurbs(split(nurbs, a)?.1))
            } else {
                let (_, tail) = split(nurbs, a)?;
                let (middle, _) = split(&tail, b)?;
                Ok(Curve::Nurbs(middle))
            }
        }
    }
}

fn sub_polyline(polyline: &PolylineCurve, a: f64, b: f64) -> OpsResult<Curve> {
    let points = polyline_points(polyline);
    if points.len() < 2 {
        return Err(OpsError::new(
            "curve.degenerate",
            "折线少于 2 个点，无法 trim",
        ));
    }
    let segments = points.len() - 1;
    let start = a * segments as f64;
    let end = b * segments as f64;
    let sample = |value: f64| -> Point3 {
        let index = (value.floor() as usize).min(segments - 1);
        let local = value - index as f64;
        points[index].lerp(points[index + 1], local)
    };
    let mut result = vec![sample(start)];
    // 严格位于 (a, b) 内部的原始折线顶点。
    let first_vertex = start.ceil() as usize;
    let last_vertex = (end.floor() as usize).min(segments);
    for (index, point) in points
        .iter()
        .enumerate()
        .take(last_vertex + 1)
        .skip(first_vertex)
    {
        let value = index as f64;
        if value > start + 1e-12 && value < end - 1e-12 {
            result.push(*point);
        }
    }
    result.push(sample(end));
    if result.len() < 2 {
        return Err(OpsError::new("trim.degenerate", "折线 trim 产生了退化片段"));
    }
    Ok(Curve::Polyline(PolylineCurve {
        reversed: polyline.reversed,
        points: result,
        closed: false,
    }))
}

/* ───────────────────────────── join ───────────────────────────── */

/// 端点相接（G0）的两条曲线合并成一条 NURBS。
///
/// 要求：两条曲线都 clamped 且非周期、次数相同、接点距离 ≤ `tolerance`。
/// 接点处结点重数取 `degree`（C0）；有理曲线会统一权重尺度，保持几何不变。
pub fn join_curves(first: &Curve, second: &Curve, tolerance: f64) -> OpsResult<Curve> {
    if !tolerance.is_finite() || tolerance < 0.0 {
        return Err(OpsError::new(
            "join.tolerance",
            format!("join 容差必须是非负有限数，实际为 {tolerance}"),
        ));
    }
    let first_nurbs = to_nurbs(first)?;
    let second_nurbs = to_nurbs(second)?;
    if first_nurbs.periodic || second_nurbs.periodic {
        return Err(OpsError::new(
            "join.periodic",
            "join 不支持周期曲线（请先 split 成非周期段）",
        ));
    }
    if !first_nurbs.is_clamped() || !second_nurbs.is_clamped() {
        return Err(OpsError::new(
            "join.clamped",
            "join 要求两条曲线都是 clamped（首末结点重数 = degree + 1）",
        ));
    }
    if first_nurbs.degree != second_nurbs.degree {
        return Err(OpsError::new(
            "join.degree",
            format!(
                "join 要求次数相同：第一条 degree={}，第二条 degree={}",
                first_nurbs.degree, second_nurbs.degree
            ),
        ));
    }
    let first_domain = nurbs_domain(&first_nurbs)?;
    let second_domain = nurbs_domain(&second_nurbs)?;
    let first_end = evaluate(&first_nurbs, first_domain[1])?;
    let second_start = evaluate(&second_nurbs, second_domain[0])?;
    let gap = first_end.distance_to(second_start);
    if gap > tolerance {
        return Err(OpsError::new(
            "join.gap",
            format!(
                "join 端点不接：距离 {gap} 超过容差 {tolerance}（端点 {first_end:?} / {second_start:?}）"
            ),
        ));
    }

    let degree = first_nurbs.degree;
    let rational = first_nurbs.rational || second_nurbs.rational;
    let first_weights = if first_nurbs.rational {
        first_nurbs.weights.clone()
    } else {
        vec![1.0; first_nurbs.control_points.len()]
    };
    let mut second_weights = if second_nurbs.rational {
        second_nurbs.weights.clone()
    } else {
        vec![1.0; second_nurbs.control_points.len()]
    };
    let scale = if rational {
        let first_weight = *first_weights.last().unwrap_or(&1.0);
        let second_weight = *second_weights.first().unwrap_or(&1.0);
        if !first_weight.is_finite()
            || first_weight <= 0.0
            || !second_weight.is_finite()
            || second_weight <= 0.0
        {
            return Err(OpsError::new("join.weights", "join 接点权重必须是有限正数"));
        }
        // 有理 NURBS 在“所有权重乘同一正数”下几何不变：用它对齐接点权重。
        first_weight / second_weight
    } else {
        1.0
    };
    for weight in &mut second_weights {
        *weight *= scale;
    }

    let shift = first_domain[1] - second_domain[0];
    let mut knots = first_nurbs.knots[..first_nurbs.knots.len() - 1].to_vec();
    knots.extend(
        second_nurbs.knots[degree + 1..]
            .iter()
            .map(|knot| knot + shift),
    );
    let mut control_points = first_nurbs.control_points.clone();
    control_points.extend_from_slice(&second_nurbs.control_points[1..]);
    let weights = if rational {
        let mut weights = first_weights;
        weights.extend_from_slice(&second_weights[1..]);
        weights
    } else {
        Vec::new()
    };

    Ok(Curve::Nurbs(NurbsCurve {
        reversed: first_nurbs.reversed,
        degree,
        knots,
        control_points,
        weights,
        rational,
        closed: false,
        periodic: false,
    }))
}

/* ───────────────────────────── extend ───────────────────────────── */

/// 延伸曲线（默认参数步长 1.0；长度是模型单位）。
///
/// - `ExtendMode::Tangent`：沿端点单位切向做直线延伸，接点 G1；
/// - `ExtendMode::Curvature`：沿端点密切圆采样构造同次数 Bezier 段，接点 G0
///   精确、G1 由首个新增控制点保证；曲率是近似。`degree == 1` 时曲率信息
///   无法表达，退化为切线延伸。
pub fn extend_curve(
    curve: &Curve,
    length: f64,
    side: CurveEnd,
    mode: ExtendMode,
) -> OpsResult<Curve> {
    if !length.is_finite() || length <= 0.0 {
        return Err(OpsError::new(
            "extend.length",
            format!("延伸长度必须是有限正数，实际为 {length}"),
        ));
    }
    let nurbs = to_nurbs(curve)?;
    if nurbs.periodic || !nurbs.is_clamped() {
        return Err(OpsError::new(
            "extend.curve",
            "extend 要求 clamped 非周期曲线",
        ));
    }
    let degree = nurbs.degree;
    if degree == 0 {
        return Err(OpsError::new("extend.degree", "extend 要求次数 >= 1"));
    }
    let domain = nurbs_domain(&nurbs)?;
    let end_side = matches!(side, CurveEnd::End);
    let parameter = if end_side { domain[1] } else { domain[0] };
    let values = derivatives(&nurbs, parameter, 2)?;
    let point = Point3::new(values[0].x, values[0].y, values[0].z);
    let tangent = values[1];
    let unit_tangent = tangent
        .normalized()
        .ok_or_else(|| OpsError::new("extend.tangent", "端点切向量退化（长度为 0），无法延伸"))?;
    let direction = if end_side {
        unit_tangent
    } else {
        -unit_tangent
    };

    let mut added: Vec<Point3> = Vec::with_capacity(degree);
    let tangent_extension = mode == ExtendMode::Curvature && degree == 1;
    let use_tangent = matches!(mode, ExtendMode::Tangent) || tangent_extension;
    if use_tangent {
        for index in 1..=degree {
            let distance = length * index as f64 / degree as f64;
            added.push(point + direction * distance);
        }
    } else {
        let acceleration = values[2];
        let cross = tangent.cross(acceleration);
        let speed_squared = tangent.dot(tangent);
        let speed = speed_squared.max(1e-300).sqrt();
        let curvature = cross.length() / (speed_squared * speed).max(1e-300);
        let scale = length.max(1.0);
        if !curvature.is_finite() || curvature * scale < 1e-9 {
            // 近直线：曲率延伸退化为切线延伸。
            for index in 1..=degree {
                let distance = length * index as f64 / degree as f64;
                added.push(point + direction * distance);
            }
        } else {
            let curvature_vector = cross.cross(tangent) / speed_squared.powi(2);
            let principal = curvature_vector.normalized().ok_or_else(|| {
                OpsError::new("extend.curvature", "端点曲率向量退化，无法做曲率延伸")
            })?;
            let radius = 1.0 / curvature;
            for index in 1..=degree {
                let distance = length * index as f64 / degree as f64;
                let arc = distance / radius;
                if index == 1 {
                    // 精确 G1：首个新增控制点落在端点上。
                    added.push(point + direction * (length / degree as f64));
                } else {
                    added.push(
                        point
                            + direction * (radius * arc.sin())
                            + principal * (radius * (1.0 - arc.cos())),
                    );
                }
            }
        }
    }

    let joint_weight = if nurbs.rational {
        if end_side {
            *nurbs.weights.last().unwrap_or(&1.0)
        } else {
            *nurbs.weights.first().unwrap_or(&1.0)
        }
    } else {
        1.0
    };
    if !joint_weight.is_finite() || joint_weight <= 0.0 {
        return Err(OpsError::new("extend.weights", "端点权重必须是有限正数"));
    }

    let mut control_points = nurbs.control_points.clone();
    let mut weights = if nurbs.rational {
        nurbs.weights.clone()
    } else {
        Vec::new()
    };
    let mut knots;
    if end_side {
        let end = domain[1] + 1.0;
        control_points.extend(added);
        if nurbs.rational {
            weights.extend(std::iter::repeat(joint_weight).take(degree));
        }
        knots = nurbs.knots[..nurbs.knots.len() - 1].to_vec();
        knots.extend(std::iter::repeat(end).take(degree + 1));
    } else {
        // 起点侧：控制点按“远端 → 近端”前插，结点向量对称地前插 degree+1 个。
        added.reverse();
        let far = domain[0] - 1.0;
        let mut prefix = added;
        prefix.extend_from_slice(&control_points);
        control_points = prefix;
        if nurbs.rational {
            let mut new_weights = vec![joint_weight; degree];
            new_weights.extend_from_slice(&weights);
            weights = new_weights;
        }
        knots = vec![far; degree + 1];
        knots.extend_from_slice(&nurbs.knots[1..]);
    }

    Ok(Curve::Nurbs(NurbsCurve {
        reversed: nurbs.reversed,
        degree,
        knots,
        control_points,
        weights,
        rational: nurbs.rational,
        closed: false,
        periodic: false,
    }))
}

/* ───────────────────────────── reverse ───────────────────────────── */

/// 翻转曲线的**使用方向**（只改 `reversed` 标志，不改变几何/参数化）。
pub fn reverse_curve(curve: &Curve) -> OpsResult<Curve> {
    let mut result = curve.clone();
    match &mut result {
        Curve::Line(line) => line.reversed = !line.reversed,
        Curve::Arc(arc) => arc.reversed = !arc.reversed,
        Curve::Polyline(polyline) => polyline.reversed = !polyline.reversed,
        Curve::Nurbs(nurbs) => nurbs.reversed = !nurbs.reversed,
    }
    Ok(result)
}

/// 便捷：曲线参数域（若为 `None` 表示结构非法）。
pub fn safe_domain(curve: &Curve) -> Option<[f64; 2]> {
    any_domain(curve)
}
