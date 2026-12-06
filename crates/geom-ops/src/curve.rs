//! 曲线编辑基础：split / trim / join / extend / reverse（R1 类型化曲线）。
//!
//! 设计约定：
//! - 参数一律用曲线**自然参数域**：Line/Polyline 为 `[0,1]`，Arc/Ellipse 为
//!   角度 `[startAngle, endAngle]`（要求递增），PolyCurve 为段参数域累加，
//!   Nurbs 为结点域；
//! - `reversed` 只表示使用方向，不影响几何参数化；编辑算子按自然方向工作，
//!   `reverse` 只翻转该标志（几何/参数化不变，`directedStart/End` 互换）；
//! - 曲线类型尽量保持：Line/Arc/Ellipse/Polyline/PolyCurve 的 split/trim 返回
//!   同类型（PolyCurve 按段映射并保留各段类型），NURBS 走结点插入 + 控制点
//!   切分（有理曲线在齐次空间，几何不变）；
//! - `join` 要求两条曲线**端点相接（G0）**且非周期，返回 **PolyCurve**（保留
//!   两段各自类型与参数化），而不是强行拼成一条 NURBS；接点 G0/G1 由几何检查
//!   记录（`PolyCurve::continuity`）；
//! - `extend` 分切线延伸与曲率延伸：切线延伸精确沿端点切向（G1）；曲率延伸
//!   用端点密切圆采样构造同次数 Bezier 段，端点 G0 精确、G1 由首个控制点
//!   保证，曲率是近似（一次曲线退化为切线延伸，文档标明）。`extend` 的输出
//!   是 NURBS（延伸段需要新的参数化）。
//!
//! 不实现：untrim（恢复被裁掉的原曲线）、2D pcurve 编辑、曲面编辑。

use geom_core::curve::{ArcCurve, Curve, EllipseCurve, LineCurve, PolyCurve, PolylineCurve};
use geom_core::math::{Point3, Vec3};
use geom_core::NurbsCurve;
use geom_nurbs::{
    any_domain, curve_domain as nurbs_domain, derivatives, evaluate_any,
    polycurve as polycurve_ops, split, tangent_any, to_nurbs,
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
        Curve::Ellipse(ellipse) => {
            if !ellipse.start_angle.is_finite() || !ellipse.end_angle.is_finite() {
                return Err(OpsError::new(
                    "curve.ellipse-angle",
                    "椭圆起止角必须是有限数",
                ));
            }
            if ellipse.end_angle <= ellipse.start_angle {
                return Err(OpsError::new(
                    "curve.ellipse-domain",
                    format!(
                        "椭圆参数域要求 endAngle > startAngle，实际 [{}, {}]",
                        ellipse.start_angle, ellipse.end_angle
                    ),
                ));
            }
            Ok([ellipse.start_angle, ellipse.end_angle])
        }
        Curve::PolyCurve(polycurve) => polycurve_ops::domain(polycurve).map_err(Into::into),
        Curve::Nurbs(nurbs) => nurbs_domain(nurbs).map_err(Into::into),
    }
}

/// 曲线是否周期（R7 起直接复用 [`geom_core::Curve::is_periodic`]，全仓一个口径）。
///
/// 周期 NURBS 与**整圆/整椭圆**（角度参数天然按 2π 回绕）返回 `true`；闭合
/// 但不周期（例如矩形 PolyCurve）返回 `false`。PolyCurve 只要任一段周期性
/// 即视为周期。
pub fn curve_is_periodic(curve: &Curve) -> bool {
    curve.is_periodic()
}

/// 曲线编辑结果与**父曲线参数域**的仿射映射（R7 trim/split 域语义）。
///
/// `Line`/`Polyline` 等类型没有可存储的域：`split`/`trim` 后自然域回到 `[0,1]`，
/// 但它们在父曲线上的区间不能丢。该结构记录
/// `source = offset + scale · result`，调用方可以把结果参数映射回父曲线参数。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CurveDomainMap {
    /// 结果曲线在父曲线参数域中的区间（递增）。
    pub source_domain: [f64; 2],
    /// 结果曲线自身的自然参数域。
    pub result_domain: [f64; 2],
    /// `source = offset + scale · result` 的缩放。
    pub scale: f64,
    /// `source = offset + scale · result` 的平移。
    pub offset: f64,
}

impl CurveDomainMap {
    /// 由“结果曲线 + 父曲线区间”构造；结果域非法时返回 `None`。
    pub fn new(curve: &Curve, source_domain: [f64; 2]) -> Option<Self> {
        let result_domain = curve.domain()?;
        let span = result_domain[1] - result_domain[0];
        let source_span = source_domain[1] - source_domain[0];
        if !span.is_finite() || span <= 0.0 || !source_span.is_finite() || source_span <= 0.0 {
            return None;
        }
        let scale = source_span / span;
        let offset = source_domain[0] - result_domain[0] * scale;
        Some(Self {
            source_domain,
            result_domain,
            scale,
            offset,
        })
    }

    /// 结果参数 → 父曲线参数。
    pub fn to_source(&self, parameter: f64) -> f64 {
        self.offset + self.scale * parameter
    }

    /// 父曲线参数 → 结果参数。
    pub fn from_source(&self, parameter: f64) -> f64 {
        (parameter - self.offset) / self.scale
    }

    /// 结果曲线是否沿用父曲线参数（NURBS/Arc/PolyCurve 的常见情况）。
    pub fn is_identity(&self) -> bool {
        let scale = self.source_domain[0]
            .abs()
            .max(self.source_domain[1].abs())
            .max(1.0);
        (self.scale - 1.0).abs() <= 1e-12 * scale && self.offset.abs() <= 1e-12 * scale
    }
}

/// 编辑结果 + 它的源域映射。
#[derive(Clone, Debug, PartialEq)]
pub struct MappedCurve {
    pub curve: Curve,
    pub map: CurveDomainMap,
}

/// 曲线（含 PolyCurve 的所有段）是否含**周期 NURBS 段**；`join` 用。
///
/// 整圆/整椭圆虽然参数按 2π 回绕，但它们是 clamped 的解析类型，可作为
/// PolyCurve 的一段；真正不能进复合曲线的是周期 NURBS（无法映射为单张量域）。
fn curve_has_periodic_nurbs(curve: &Curve) -> bool {
    match curve {
        Curve::Nurbs(nurbs) => nurbs.periodic,
        Curve::PolyCurve(polycurve) => polycurve.segments.iter().any(curve_has_periodic_nurbs),
        _ => false,
    }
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
        Curve::Ellipse(ellipse) => {
            let left = Curve::Ellipse(EllipseCurve {
                start_angle: ellipse.start_angle,
                end_angle: parameter,
                ..ellipse.clone()
            });
            let right = Curve::Ellipse(EllipseCurve {
                start_angle: parameter,
                end_angle: ellipse.end_angle,
                ..ellipse.clone()
            });
            Ok((left, right))
        }
        Curve::Polyline(polyline) => split_polyline(polyline, parameter),
        Curve::PolyCurve(polycurve) => split_polycurve(polycurve, parameter),
        Curve::Nurbs(nurbs) => {
            let (left, right) = split(nurbs, parameter)?;
            Ok((Curve::Nurbs(left), Curve::Nurbs(right)))
        }
    }
}

/// 分裂曲线 + 两段在父曲线参数域中的区间（R7）。
///
/// `split_curve` 只返回几何；本函数额外给出每段的 [`CurveDomainMap`]，因此
/// `Line`/`Polyline` 这类“子段自然域回到 `[0,1]`”的类型也能恢复父参数区间。
pub fn split_curve_with_domains(
    curve: &Curve,
    parameter: f64,
) -> OpsResult<(MappedCurve, MappedCurve)> {
    let domain = curve_domain(curve)?;
    let (left, right) = split_curve(curve, parameter)?;
    let make = |curve: Curve, source: [f64; 2]| -> OpsResult<MappedCurve> {
        let map = CurveDomainMap::new(&curve, source).ok_or_else(|| {
            OpsError::new(
                "split.domain-map",
                "分裂结果的自然参数域非法，无法建立父曲线区间映射",
            )
        })?;
        Ok(MappedCurve { curve, map })
    };
    Ok((
        make(left, [domain[0], parameter])?,
        make(right, [parameter, domain[1]])?,
    ))
}

/* ───────────────────── PolyCurve 子曲线构造 ───────────────────── */

/// 由“段 + 全局参数域”重建复合曲线：重新检查接点连续性并判定闭合。
///
/// trim/split 出来的子段自然参数域可能与父曲线不同（例如直线子段仍是
/// `[0,1]`），所以全局参数域保留原值、段内映射按比例缩放——几何不受影响，
/// 而且分割点/区间端点在总参数域中的位置保持不变。
fn rebuild_polycurve(segments: Vec<Curve>, segment_domains: Vec<[f64; 2]>) -> OpsResult<Curve> {
    if segments.is_empty() {
        return Err(OpsError::new("polycurve.empty", "复合曲线至少需要 1 段"));
    }
    let mut polycurve =
        PolyCurve::from_segments_with_domains(segments, segment_domains, Vec::new(), false)
            .ok_or_else(|| {
                OpsError::new(
                    "polycurve.construct",
                    "复合曲线子曲线构造失败（段参数域非法或长度不匹配）",
                )
            })?;
    let scale = crate::construct::curve_scale(&Curve::PolyCurve(polycurve.clone()))
        .unwrap_or(1.0)
        .max(1.0);
    let tolerance = 1e-9 * scale;
    polycurve.continuity = polycurve_ops::polycurve_continuity(&polycurve, tolerance)?;
    let start = polycurve_ops::evaluate(&polycurve, polycurve.domain().unwrap()[0])?;
    let end = polycurve_ops::evaluate(&polycurve, polycurve.domain().unwrap()[1])?;
    polycurve.closed = start.distance_to(end) <= tolerance;
    Ok(Curve::PolyCurve(polycurve))
}

/// 分裂复合曲线。段边界处直接分段；段内部按段类型分裂，左侧/右侧各自成为
/// 复合曲线（参数域保留原值，分割点成为右侧总参数域起点）。
fn split_polycurve(polycurve: &PolyCurve, parameter: f64) -> OpsResult<(Curve, Curve)> {
    polycurve_ops::domain(polycurve)?;
    let index = polycurve
        .segment_index(parameter)
        .ok_or_else(|| OpsError::new("split.domain", "分裂参数超出复合曲线参数域"))?;
    let segment_domain = polycurve.segment_domains[index];
    let local = polycurve
        .segment_local_parameter(index, parameter)
        .ok_or_else(|| OpsError::new("split.domain", "复合曲线段内参数映射失败"))?;
    let segment = &polycurve.segments[index];
    let natural = any_domain(segment)
        .ok_or_else(|| OpsError::new("split.domain", "复合曲线段自然参数域非法"))?;
    let local_tolerance = 1e-12 * (natural[1] - natural[0]).abs().max(1.0);

    // 恰在段起点：整段分到右侧。
    if (local - natural[0]).abs() <= local_tolerance {
        let left_segments = polycurve.segments[..index].to_vec();
        let left_domains = polycurve.segment_domains[..index].to_vec();
        let right_segments = polycurve.segments[index..].to_vec();
        let right_domains = polycurve.segment_domains[index..].to_vec();
        if left_segments.is_empty() {
            // 参数在总参数域起点，不构成内部裂点。
            return Err(OpsError::new(
                "split.domain",
                "分裂参数必须严格位于复合曲线参数域内部",
            ));
        }
        let right = rebuild_polycurve(right_segments, right_domains)?;
        let left = rebuild_polycurve(left_segments, left_domains)?;
        return Ok((left, right));
    }

    let (left_piece, right_piece) = split_curve(segment, local)?;
    let mut left_segments = polycurve.segments[..index].to_vec();
    left_segments.push(left_piece);
    let mut left_domains = polycurve.segment_domains[..index].to_vec();
    left_domains.push([segment_domain[0], parameter]);

    let mut right_segments = vec![right_piece];
    right_segments.extend_from_slice(&polycurve.segments[index + 1..]);
    let mut right_domains = vec![[parameter, segment_domain[1]]];
    right_domains.extend_from_slice(&polycurve.segment_domains[index + 1..]);

    let left = rebuild_polycurve(left_segments, left_domains)?;
    let right = rebuild_polycurve(right_segments, right_domains)?;
    Ok((left, right))
}

/// 复合曲线取参数子区间 `[a, b]`。
fn sub_polycurve(polycurve: &PolyCurve, a: f64, b: f64) -> OpsResult<Curve> {
    let domain = polycurve_ops::domain(polycurve)?;
    let span = (domain[1] - domain[0]).abs();
    let tolerance = 1e-12 * span.max(1.0);
    if a <= domain[0] + tolerance && b >= domain[1] - tolerance {
        return Ok(Curve::PolyCurve(polycurve.clone()));
    }
    let mut current = polycurve.clone();
    if a > domain[0] + tolerance {
        let (_, right) = split_polycurve(&current, a)?;
        let Curve::PolyCurve(right) = right else {
            return Err(OpsError::new(
                "trim.polycurve",
                "复合曲线分裂结果不是 PolyCurve",
            ));
        };
        current = right;
    }
    if b < domain[1] - tolerance {
        let (middle, _) = split_polycurve(&current, b)?;
        return Ok(middle);
    }
    Ok(Curve::PolyCurve(current))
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

/// trim 曲线 + 每段保留区间在父曲线参数域中的映射（R7）。
///
/// 区间与 [`trim_curve`] 一一对应：`Keep` 是 `[start, end]`（跨周期时拆成两段），
/// `Remove` 是剩余区间。`Line`/`Polyline` 的输出自然域仍是 `[0,1]`，映射记录
/// 它们在父曲线上的原位置（`to_source` 可换算）。
pub fn trim_curve_with_domains(
    curve: &Curve,
    start: f64,
    end: f64,
    mode: TrimMode,
) -> OpsResult<Vec<MappedCurve>> {
    let domain = curve_domain(curve)?;
    let curves = trim_curve(curve, start, end, mode)?;
    let span = (domain[1] - domain[0]).abs();
    let tolerance = 1e-12 * span.max(1.0);
    let start = start.clamp(domain[0], domain[1]);
    let end = end.clamp(domain[0], domain[1]);
    let periodic = curve_is_periodic(curve);
    let intervals: Vec<[f64; 2]> = if start > end + tolerance {
        if !periodic {
            return Err(OpsError::new(
                "trim.domain",
                format!("非周期曲线要求 start <= end，实际 [{start}, {end}]"),
            ));
        }
        match mode {
            TrimMode::Keep => vec![[start, domain[1]], [domain[0], end]],
            TrimMode::Remove => vec![[end, start]],
        }
    } else {
        match mode {
            TrimMode::Keep => vec![[start, end]],
            TrimMode::Remove => {
                let mut intervals = Vec::new();
                if start > domain[0] + tolerance {
                    intervals.push([domain[0], start]);
                }
                if end < domain[1] - tolerance {
                    intervals.push([end, domain[1]]);
                }
                intervals
            }
        }
    };
    if intervals.len() != curves.len() {
        return Err(OpsError::new(
            "trim.domain-map",
            format!(
                "trim 区间数 {} 与结果曲线数 {} 不一致",
                intervals.len(),
                curves.len()
            ),
        ));
    }
    curves
        .into_iter()
        .zip(intervals)
        .map(|(curve, source)| {
            let map = CurveDomainMap::new(&curve, source).ok_or_else(|| {
                OpsError::new(
                    "trim.domain-map",
                    "trim 结果的自然参数域非法，无法建立父曲线区间映射",
                )
            })?;
            Ok(MappedCurve { curve, map })
        })
        .collect()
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
        Curve::Ellipse(ellipse) => Ok(Curve::Ellipse(EllipseCurve {
            start_angle: a,
            end_angle: b,
            ..ellipse.clone()
        })),
        Curve::Polyline(polyline) => sub_polyline(polyline, a, b),
        Curve::PolyCurve(polycurve) => sub_polycurve(polycurve, a, b),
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

/// 端点相接（G0）的两条曲线合并成一条 **PolyCurve**（保留段类型）。
///
/// 要求：两条曲线非周期、接点距离 ≤ `tolerance`。结果保留两段各自类型与
/// 参数化，接点连续性按几何检查记录为 G0/G1；不再强行拼成一条 NURBS。
/// 需要单一 NURBS 时再调用 `geom_nurbs::to_nurbs`（逐段升次拼接，几何精确）。
pub fn join_curves(first: &Curve, second: &Curve, tolerance: f64) -> OpsResult<Curve> {
    if !tolerance.is_finite() || tolerance < 0.0 {
        return Err(OpsError::new(
            "join.tolerance",
            format!("join 容差必须是非负有限数，实际为 {tolerance}"),
        ));
    }
    if curve_has_periodic_nurbs(first) || curve_has_periodic_nurbs(second) {
        return Err(OpsError::new(
            "join.periodic",
            "join 不支持周期曲线（请先 split 成非周期段）",
        ));
    }
    let first_domain = curve_domain(first)?;
    let second_domain = curve_domain(second)?;
    let first_end = curve_evaluate(first, first_domain[1])?;
    let second_start = curve_evaluate(second, second_domain[0])?;
    let gap = first_end.distance_to(second_start);
    if gap > tolerance {
        return Err(OpsError::new(
            "join.gap",
            format!(
                "join 端点不接：距离 {gap} 超过容差 {tolerance}（端点 {first_end:?} / {second_start:?}）"
            ),
        ));
    }
    // R7：join 摊平输入里的 PolyCurve 段，并把每段在**父参数域**中的区间长度
    // 原样记录到结果的 `segmentDomains`（整体平移到 0 起）。这样
    // “trim 过的 NURBS/PolyCurve 再 join”仍能看出每段原来占多长参数区间，
    // 而不是按几何长度重新编号。
    let mut segments: Vec<Curve> = Vec::new();
    let mut domains: Vec<[f64; 2]> = Vec::new();
    let mut cursor = 0.0_f64;
    for source in [first, second] {
        match source {
            Curve::PolyCurve(polycurve) => {
                for (segment, domain) in polycurve
                    .segments
                    .iter()
                    .zip(polycurve.segment_domains.iter())
                {
                    let span = domain[1] - domain[0];
                    if !span.is_finite() || span <= 0.0 {
                        return Err(OpsError::new(
                            "join.domain",
                            "join 输入的复合曲线段参数域非法",
                        ));
                    }
                    domains.push([cursor, cursor + span]);
                    cursor += span;
                    segments.push(segment.clone());
                }
            }
            other => {
                let domain = curve_domain(other)?;
                let span = domain[1] - domain[0];
                domains.push([cursor, cursor + span]);
                cursor += span;
                segments.push(other.clone());
            }
        }
    }
    if segments.len() < 2 {
        return Err(OpsError::new("join.empty", "join 至少需要两段非空曲线"));
    }
    let mut polycurve = PolyCurve::from_segments_with_domains(segments, domains, Vec::new(), false)
        .ok_or_else(|| {
            OpsError::new(
                "join.construct",
                "join 结果构造失败（段参数域不连续或非法）",
            )
        })?;
    let scale = crate::construct::curve_scale(&Curve::PolyCurve(polycurve.clone()))
        .unwrap_or(1.0)
        .max(1.0);
    polycurve.continuity = polycurve_ops::polycurve_continuity(&polycurve, 1e-9 * scale)?;
    let first_closed = curve_is_closed(first, tolerance)?;
    let second_closed = curve_is_closed(second, tolerance)?;
    polycurve.closed = first_closed && second_closed;
    Ok(Curve::PolyCurve(polycurve))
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
        Curve::Ellipse(ellipse) => ellipse.reversed = !ellipse.reversed,
        Curve::Polyline(polyline) => polyline.reversed = !polyline.reversed,
        Curve::PolyCurve(polycurve) => polycurve.reversed = !polycurve.reversed,
        Curve::Nurbs(nurbs) => nurbs.reversed = !nurbs.reversed,
    }
    Ok(result)
}

/// 便捷：曲线参数域（若为 `None` 表示结构非法）。
pub fn safe_domain(curve: &Curve) -> Option<[f64; 2]> {
    any_domain(curve)
}
