//! 曲线：`Line` / `Arc` / `Ellipse` / `Polyline` / `PolyCurve` / `NurbsCurve`。
//!
//! 与 Rhino/OpenNURBS 一样按**几何类型**存储曲线（而不是统一压成 NURBS +
//! 派生提示）：类型本身是编辑/trim/join/offset/3dm 往返的语义载体。
//!
//! `reversed` 表示**使用方向**与几何自然方向相反（例如 trim 在 loop 中的走向），
//! 不改变曲线自身的参数化；导出/消费方需要按该标志交换起点/终点。
//! 2D trim 曲线仍用本模块的 3D 结构表示，控制点 `z = 0`。
//!
//! 参数域约定（[`Curve::natural_domain`]）：
//! - `Line` / `Polyline`：`[0, 1]`；
//! - `Arc`：角度区间 `[startAngle, endAngle]`（弧度，绕 `normal` 逆时针为正）；
//! - `Ellipse`：主参数角区间 `[startAngle, endAngle]`（同上）；
//! - `PolyCurve`：各段全局参数域按自然域长度累加；
//! - `Nurbs`：结点域。

use serde::{Deserialize, Serialize};

use crate::math::{plane_basis, Point3, Vec3};

/// 一条曲线。以 `kind` 区分变体（`line` / `arc` / `ellipse` / `polyline` /
/// `polycurve` / `nurbs`）。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "kebab-case")]
pub enum Curve {
    Line(LineCurve),
    Arc(ArcCurve),
    Ellipse(EllipseCurve),
    Polyline(PolylineCurve),
    /// 复合曲线：段保持各自类型（join 的首选结果）。
    #[serde(rename = "polycurve")]
    PolyCurve(PolyCurve),
    Nurbs(NurbsCurve),
}

impl Curve {
    pub fn kind(&self) -> &'static str {
        match self {
            Self::Line(_) => "line",
            Self::Arc(_) => "arc",
            Self::Ellipse(_) => "ellipse",
            Self::Polyline(_) => "polyline",
            Self::PolyCurve(_) => "polycurve",
            Self::Nurbs(_) => "nurbs",
        }
    }

    /// 使用方向是否与几何自然方向相反。
    pub fn reversed(&self) -> bool {
        match self {
            Self::Line(curve) => curve.reversed,
            Self::Arc(curve) => curve.reversed,
            Self::Ellipse(curve) => curve.reversed,
            Self::Polyline(curve) => curve.reversed,
            Self::PolyCurve(curve) => curve.reversed,
            Self::Nurbs(curve) => curve.reversed,
        }
    }

    /// 几何自然方向的起点；无法在不求值的情况下确定时返回 `None`。
    pub fn natural_start(&self) -> Option<Point3> {
        match self {
            Self::Line(curve) => Some(curve.start),
            Self::Arc(curve) => Some(curve.point_at(curve.start_angle)),
            Self::Ellipse(curve) => Some(curve.point_at(curve.start_angle)),
            Self::Polyline(curve) => curve.points.first().copied(),
            Self::PolyCurve(curve) => curve.natural_start(),
            Self::Nurbs(curve) => curve.natural_start(),
        }
    }

    /// 几何自然方向的终点。
    pub fn natural_end(&self) -> Option<Point3> {
        match self {
            Self::Line(curve) => Some(curve.end),
            Self::Arc(curve) => Some(curve.point_at(curve.end_angle)),
            Self::Ellipse(curve) => Some(curve.point_at(curve.end_angle)),
            Self::Polyline(curve) => curve.points.last().copied(),
            Self::PolyCurve(curve) => curve.natural_end(),
            Self::Nurbs(curve) => curve.natural_end(),
        }
    }

    /// 自然参数域（核心层即可判定，不需要求值）。
    ///
    /// 返回 `None` 表示结构非法（NURBS 结点不足、复合曲线为空/段域非法）。
    pub fn natural_domain(&self) -> Option<[f64; 2]> {
        match self {
            Self::Line(_) | Self::Polyline(_) => Some([0.0, 1.0]),
            Self::Arc(curve) => Some([curve.start_angle, curve.end_angle]),
            Self::Ellipse(curve) => Some([curve.start_angle, curve.end_angle]),
            Self::PolyCurve(curve) => curve.domain(),
            Self::Nurbs(curve) => curve.knot_domain(),
        }
    }

    /// 参数域的**统一入口**（R7）：等价于 [`Curve::natural_domain`]。
    ///
    /// 保留两个名字是因为历史调用点读的是 `natural_domain`，而编辑/IO 层更
    /// 关心“这条曲线的参数域是什么”。两者永远返回同一个值，不引入第二套
    /// 真值；需要“规范域”语义时用 `geom_nurbs::domain_is_natural`。
    pub fn domain(&self) -> Option<[f64; 2]> {
        self.natural_domain()
    }

    /// 曲线是否**周期**（参数按周期回绕，而不是仅几何闭合）。
    ///
    /// - NURBS：`periodic` 标志；
    /// - 整圆/整椭圆：角度参数按 2π 回绕；
    /// - PolyCurve：任一段周期即视为周期（无法映射为单张量域）。
    ///
    /// 矩形/闭合折线等“闭合但非周期”的曲线返回 `false`。
    pub fn is_periodic(&self) -> bool {
        match self {
            Self::Line(_) | Self::Polyline(_) => false,
            Self::Arc(arc) => {
                (arc.end_angle - arc.start_angle).abs() >= std::f64::consts::TAU - 1e-12
            }
            Self::Ellipse(ellipse) => {
                (ellipse.end_angle - ellipse.start_angle).abs() >= std::f64::consts::TAU - 1e-12
            }
            Self::PolyCurve(polycurve) => polycurve.segments.iter().any(Curve::is_periodic),
            Self::Nurbs(nurbs) => nurbs.periodic,
        }
    }

    /// 按使用方向（`reversed`）返回起点。
    pub fn directed_start(&self) -> Option<Point3> {
        if self.reversed() {
            self.natural_end()
        } else {
            self.natural_start()
        }
    }

    /// 按使用方向（`reversed`）返回终点。
    pub fn directed_end(&self) -> Option<Point3> {
        if self.reversed() {
            self.natural_start()
        } else {
            self.natural_end()
        }
    }
}

/// 直线段。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct LineCurve {
    #[serde(default)]
    pub reversed: bool,
    pub start: Point3,
    pub end: Point3,
}

/// 圆弧。角度单位为弧度，平面由 `normal` 与 `x_axis` 确定（`y = normal × x_axis`）。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ArcCurve {
    #[serde(default)]
    pub reversed: bool,
    pub center: Point3,
    pub radius: f64,
    pub normal: Vec3,
    pub x_axis: Vec3,
    pub start_angle: f64,
    pub end_angle: f64,
}

impl ArcCurve {
    /// 圆弧上参数角（弧度）对应的点。
    pub fn point_at(&self, angle: f64) -> Point3 {
        let y_axis = self.normal.cross(self.x_axis);
        self.center
            + self.x_axis * (self.radius * angle.cos())
            + y_axis * (self.radius * angle.sin())
    }

    /// 扫角（弧度，带符号）。
    pub fn sweep(&self) -> f64 {
        self.end_angle - self.start_angle
    }
}

/// 椭圆（含椭圆弧）。平面由 `normal` 与 `x_axis` 确定。
///
/// 参数化：`P(θ) = center + xAxis·majorRadius·cosθ + yAxis·minorRadius·sinθ`，
/// 其中 `yAxis = normal × xAxis`，`θ` 从 `startAngle` 到 `endAngle`。
///
/// `xAxis` 是**长轴方向**（单位向量），也就是“绕 `normal` 的 rotation”——
/// 用向量而不是角度存，避免“角度相对哪根参考轴”的歧义（与 OpenNURBS
/// `ON_Plane` 的 xaxis 同口径）。需要角度时用 [`EllipseCurve::rotation`]，
/// 它按 [`plane_basis`] 的确定约定给出相对转角。
///
/// 全椭圆用 `[0, 2π)` 表示；椭圆弧用角度区间表示（Rhino 的 `ON_Ellipse` 只有
/// 整椭圆，椭圆弧在 Rhino 里是 NURBS；本类型是为 trim/split 保型扩展的中性
/// 表示，导出 3dm 时整椭圆映射 `ON_Ellipse`、椭圆弧转 NURBS）。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct EllipseCurve {
    #[serde(default)]
    pub reversed: bool,
    pub center: Point3,
    pub normal: Vec3,
    /// 长轴方向（单位向量）。
    pub x_axis: Vec3,
    pub major_radius: f64,
    pub minor_radius: f64,
    pub start_angle: f64,
    pub end_angle: f64,
}

impl EllipseCurve {
    /// 平面内与长轴正交的短轴方向（`y = normal × xAxis`）。
    pub fn y_axis(&self) -> Vec3 {
        self.normal.cross(self.x_axis)
    }

    /// 参数角对应的点。
    pub fn point_at(&self, angle: f64) -> Point3 {
        let y_axis = self.y_axis();
        self.center
            + self.x_axis * (self.major_radius * angle.cos())
            + y_axis * (self.minor_radius * angle.sin())
    }

    /// 扫角（弧度，带符号）。
    pub fn sweep(&self) -> f64 {
        self.end_angle - self.start_angle
    }

    /// 是否整椭圆（扫角为整整一圈）。
    pub fn is_full(&self) -> bool {
        let sweep = self.sweep().abs();
        (sweep - std::f64::consts::TAU).abs() <= 1e-12
    }

    /// 长轴相对 [`plane_basis`] 参考轴的转角（弧度，`(-π, π]`）。
    ///
    /// `normal` 退化时返回 `None`。
    pub fn rotation(&self) -> Option<f64> {
        let (u, v) = plane_basis(self.normal)?;
        Some(self.x_axis.dot(v).atan2(self.x_axis.dot(u)))
    }

    /// 用“平面内转角”构造椭圆：`xAxis = u·cos(rotation) + v·sin(rotation)`，
    /// `(u, v) = plane_basis(normal)`。`normal` 退化时返回 `None`。
    pub fn from_plane_rotation(
        center: Point3,
        normal: Vec3,
        major_radius: f64,
        minor_radius: f64,
        rotation: f64,
        start_angle: f64,
        end_angle: f64,
    ) -> Option<Self> {
        let (u, v) = plane_basis(normal)?;
        let (sine, cosine) = rotation.sin_cos();
        Some(Self {
            reversed: false,
            center,
            normal,
            x_axis: u * cosine + v * sine,
            major_radius,
            minor_radius,
            start_angle,
            end_angle,
        })
    }
}

/// 折线。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PolylineCurve {
    #[serde(default)]
    pub reversed: bool,
    pub points: Vec<Point3>,
    #[serde(default)]
    pub closed: bool,
}

impl PolylineCurve {
    /// 参与几何求值的点列：`closed` 为真且首末点不重合时，在末尾补回首点。
    ///
    /// 参数域固定 `[0, 1]`，按**线段数均分**（不是弦长比例）；`closed` 只改变
    /// 求值点列，不修改存储的 `points`。这是 pcurve/边求值的唯一折线口径，
    /// 与 `geom_nurbs::evaluate_any` / `geom_core::io::three_dm` 的闭合折线语义
    /// 一致——消费方必须用本方法取点，否则会少掉闭合段、与曲面求值错位。
    pub fn effective_points(&self) -> Vec<Point3> {
        let mut points = self.points.clone();
        if self.closed {
            if let (Some(first), Some(last)) = (points.first().copied(), points.last().copied()) {
                if first.distance_to(last) > 0.0 {
                    points.push(first);
                }
            }
        }
        points
    }
}

/// 复合曲线相邻段接点的连续性（构造时检查并记录）。
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum PolyCurveContinuity {
    /// 仅端点相接（位置连续）。
    G0,
    /// 端点相接且单位切向一致（切向连续）。
    G1,
}

impl PolyCurveContinuity {
    pub fn is_g1(self) -> bool {
        matches!(self, Self::G1)
    }
}

/// 复合曲线：按顺序拼接的多条曲线，**每段保持自身类型**。
///
/// 参数化：`segmentDomains[i]` 是该段在复合曲线总参数域中的区间，首尾相接、
/// 严格递增。新建（[`PolyCurve::new`]）时区间长度等于该段自然参数域长度；
/// trim/split 出来的子段允许比例缩放（求值按比例映射到段内参数）。总求值按
/// “全局参数 → 段 + 段内参数”映射。
///
/// `continuity` 记录相邻接点的检查结果（长度 = `segments.len() - 1`）。
/// 只表示构造时的检查事实，不改变几何；需要重新检查时用
/// `geom_nurbs::polycurve_continuity`。段为周期 NURBS 时无法映射为单张量
/// 参数域，构造会被拒绝。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PolyCurve {
    #[serde(default)]
    pub reversed: bool,
    pub segments: Vec<Curve>,
    /// 每段在总参数域中的区间（全局参数）。
    pub segment_domains: Vec<[f64; 2]>,
    /// 相邻接点连续性（长度 = `segments.len() - 1`；空表示全部按 G0 记录）。
    #[serde(default)]
    pub continuity: Vec<PolyCurveContinuity>,
    #[serde(default)]
    pub closed: bool,
}

impl PolyCurve {
    /// 由段构造：按各段自然参数域长度累加生成全局参数域。
    ///
    /// `continuity` 为空时全部按 [`PolyCurveContinuity::G0`] 记录（保守值，
    /// 调用方若要 G1 语义应显式传入或用 `geom_nurbs::make_polycurve` 检查）。
    /// 段为空、段域非法、或 `continuity` 长度不匹配时返回 `None`。
    pub fn new(segments: Vec<Curve>, continuity: Vec<PolyCurveContinuity>) -> Option<Self> {
        if segments.is_empty() {
            return None;
        }
        let count = segments.len();
        if !continuity.is_empty() && continuity.len() != count - 1 {
            return None;
        }
        let mut domains = Vec::with_capacity(count);
        let mut cursor = 0.0;
        for segment in &segments {
            let domain = segment.natural_domain()?;
            let span = domain[1] - domain[0];
            if !span.is_finite() || span <= 0.0 {
                return None;
            }
            if !domain[0].is_finite() || !domain[1].is_finite() {
                return None;
            }
            domains.push([cursor, cursor + span]);
            cursor += span;
        }
        let continuity = if continuity.is_empty() {
            vec![PolyCurveContinuity::G0; count - 1]
        } else {
            continuity
        };
        // 首末端点重合即视为闭合（结构判定，容差取模型尺度相对值）。
        let closed = match (segments.first(), segments.last()) {
            (Some(first), Some(last)) => match (first.natural_start(), last.natural_end()) {
                (Some(start), Some(end)) => {
                    let scale = start
                        .to_vec3()
                        .length()
                        .max(end.to_vec3().length())
                        .max(1.0);
                    start.distance_to(end) <= 1e-12 * scale
                }
                _ => false,
            },
            _ => false,
        };
        Some(Self {
            reversed: false,
            segments,
            segment_domains: domains,
            continuity,
            closed,
        })
    }

    /// 用显式全局参数域构造（trim/split 保留原参数时使用）。
    ///
    /// 要求：段数 = 域数、域有限且严格递增、首尾相接；`continuity` 为空或
    /// 长度 = 段数 - 1。全局区间长度与段自然域长度**可以不同**：求值时按
    /// 比例映射到段内参数（trim 后的直线子段自然域仍是 `[0,1]`，但它的全局
    /// 区间保留父曲线上的原位置）。
    pub fn from_segments_with_domains(
        segments: Vec<Curve>,
        segment_domains: Vec<[f64; 2]>,
        continuity: Vec<PolyCurveContinuity>,
        closed: bool,
    ) -> Option<Self> {
        if segments.is_empty() || segments.len() != segment_domains.len() {
            return None;
        }
        let count = segments.len();
        if !continuity.is_empty() && continuity.len() != count - 1 {
            return None;
        }
        for (index, (segment, domain)) in segments.iter().zip(segment_domains.iter()).enumerate() {
            let natural = segment.natural_domain()?;
            let span = domain[1] - domain[0];
            let natural_span = (natural[1] - natural[0]).abs();
            if !domain[0].is_finite()
                || !domain[1].is_finite()
                || !span.is_finite()
                || span <= 0.0
                || !natural_span.is_finite()
                || natural_span <= 0.0
            {
                return None;
            }
            if index > 0 {
                let previous = segment_domains[index - 1];
                if (domain[0] - previous[1]).abs() > 1e-12 * span.max(1.0) {
                    return None;
                }
            }
        }
        let continuity = if continuity.is_empty() {
            vec![PolyCurveContinuity::G0; count - 1]
        } else {
            continuity
        };
        Some(Self {
            reversed: false,
            segments,
            segment_domains,
            continuity,
            closed,
        })
    }

    /// 总参数域。
    pub fn domain(&self) -> Option<[f64; 2]> {
        if self.segments.len() != self.segment_domains.len() {
            return None;
        }
        let first = self.segment_domains.first()?;
        let last = self.segment_domains.last()?;
        if !first[0].is_finite() || !last[1].is_finite() || last[1] <= first[0] {
            return None;
        }
        Some([first[0], last[1]])
    }

    /// 全局参数落在第几段（区间左闭右开，最后一段含右端点）。
    pub fn segment_index(&self, parameter: f64) -> Option<usize> {
        let count = self.segment_domains.len();
        if count == 0 || !parameter.is_finite() {
            return None;
        }
        let first = *self.segment_domains.first()?;
        let last = *self.segment_domains.last()?;
        let scale = (last[1] - first[0]).abs().max(1.0);
        let tolerance = 1e-12 * scale;
        if parameter < first[0] - tolerance || parameter > last[1] + tolerance {
            return None;
        }
        let parameter = parameter.clamp(first[0], last[1]);
        if parameter >= last[1] - tolerance {
            return Some(count - 1);
        }
        // 段数通常很少（个位数到几十），线性扫描足够；域严格递增。
        for (index, domain) in self.segment_domains.iter().enumerate() {
            if parameter >= domain[0] - tolerance && parameter < domain[1] - tolerance {
                return Some(index);
            }
        }
        Some(count - 1)
    }

    /// 全局参数 → 段内自然参数。
    ///
    /// 按比例映射：`local = naturalStart + (t - globalStart) · naturalSpan/globalSpan`。
    /// 新建时两者长度相等（等价于平移）；trim/split 后的子段可能比例缩放。
    pub fn segment_local_parameter(&self, index: usize, parameter: f64) -> Option<f64> {
        let domain = *self.segment_domains.get(index)?;
        let segment = self.segments.get(index)?;
        let natural = segment.natural_domain()?;
        let span = domain[1] - domain[0];
        if span <= 0.0 {
            return None;
        }
        let scale = (natural[1] - natural[0]) / span;
        Some(natural[0] + (parameter - domain[0]) * scale)
    }

    pub fn natural_start(&self) -> Option<Point3> {
        self.segments.first()?.natural_start()
    }

    pub fn natural_end(&self) -> Option<Point3> {
        self.segments.last()?.natural_end()
    }
}

/// NURBS 曲线。
///
/// `knots` 为**完整**结点向量（长度 = 控制点数 + degree + 1），
/// 不是“distinct knots + multiplicities”压缩形式；3dm sidecar 的压缩形式在
/// `geom_core::io::three_dm` 中展开/压缩。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct NurbsCurve {
    #[serde(default)]
    pub reversed: bool,
    /// 次数 `p`（不是阶 `p + 1`）。
    pub degree: usize,
    /// 完整结点向量 `U`，长度 `m + 1 = n + p + 2`（`n + 1` 个控制点）。
    pub knots: Vec<f64>,
    pub control_points: Vec<Point3>,
    /// 权重；`rational == false` 时为空。
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub weights: Vec<f64>,
    #[serde(default)]
    pub rational: bool,
    #[serde(default)]
    pub closed: bool,
    #[serde(default)]
    pub periodic: bool,
}

impl NurbsCurve {
    pub fn control_count(&self) -> usize {
        self.control_points.len()
    }

    /// 曲线参数域 `[U[p], U[n + 1]]`；结点数不足时返回 `None`。
    pub fn knot_domain(&self) -> Option<[f64; 2]> {
        let last = self.control_points.len();
        let start = *self.knots.get(self.degree)?;
        let end = *self.knots.get(last)?;
        Some([start, end])
    }

    /// 两端是否均为 `p + 1` 重结点（clamped）。只有 clamped 曲线才能
    /// 在没有求值器的情况下用首末控制点作为端点。
    pub fn is_clamped(&self) -> bool {
        let degree = self.degree;
        let count = self.control_points.len();
        let expected = count + degree + 1;
        if degree == 0 || count < degree + 1 || self.knots.len() != expected {
            return false;
        }
        let first = self.knots[0];
        if !self.knots[..=degree].iter().all(|value| *value == first) {
            return false;
        }
        let last = self.knots[self.knots.len() - 1];
        let tail_start = self.knots.len() - degree - 1;
        self.knots[tail_start..].iter().all(|value| *value == last)
    }

    pub fn natural_start(&self) -> Option<Point3> {
        if self.is_clamped() {
            self.control_points.first().copied()
        } else {
            None
        }
    }

    pub fn natural_end(&self) -> Option<Point3> {
        if self.is_clamped() {
            self.control_points.last().copied()
        } else {
            None
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn line(reversed: bool) -> Curve {
        Curve::Line(LineCurve {
            reversed,
            start: Point3::new(0.0, 0.0, 0.0),
            end: Point3::new(1.0, 0.0, 0.0),
        })
    }

    fn ellipse() -> EllipseCurve {
        EllipseCurve {
            reversed: false,
            center: Point3::new(1.0, 2.0, 0.0),
            normal: Vec3::Z,
            x_axis: Vec3::X,
            major_radius: 3.0,
            minor_radius: 2.0,
            start_angle: 0.0,
            end_angle: std::f64::consts::TAU,
        }
    }

    #[test]
    fn directed_endpoints_respect_reversed() {
        let forward = line(false);
        assert_eq!(forward.directed_start(), Some(Point3::ORIGIN));
        assert_eq!(forward.directed_end(), Some(Point3::new(1.0, 0.0, 0.0)));
        let backward = line(true);
        assert_eq!(backward.directed_start(), Some(Point3::new(1.0, 0.0, 0.0)));
        assert_eq!(backward.directed_end(), Some(Point3::ORIGIN));
    }

    #[test]
    fn clamped_nurbs_detection() {
        let curve = NurbsCurve {
            reversed: false,
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            control_points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.5, 1.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
            ],
            weights: Vec::new(),
            rational: false,
            closed: false,
            periodic: false,
        };
        assert!(curve.is_clamped());
        assert_eq!(curve.knot_domain(), Some([0.0, 1.0]));
        assert_eq!(curve.natural_start(), Some(Point3::ORIGIN));
        assert_eq!(curve.natural_end(), Some(Point3::new(1.0, 0.0, 0.0)));
    }

    #[test]
    fn arc_point_uses_axes() {
        let arc = ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius: 2.0,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::FRAC_PI_2,
        };
        assert!(arc
            .point_at(0.0)
            .approx_eq(Point3::new(2.0, 0.0, 0.0), 1e-12));
        assert!(arc
            .point_at(std::f64::consts::FRAC_PI_2)
            .approx_eq(Point3::new(0.0, 2.0, 0.0), 1e-12));
    }

    #[test]
    fn ellipse_point_and_rotation_use_plane() {
        let ellipse = ellipse();
        assert!(ellipse
            .point_at(0.0)
            .approx_eq(Point3::new(4.0, 2.0, 0.0), 1e-12));
        assert!(ellipse
            .point_at(std::f64::consts::FRAC_PI_2)
            .approx_eq(Point3::new(1.0, 4.0, 0.0), 1e-12));
        assert!(ellipse.is_full());
        assert!(ellipse.rotation().unwrap().abs() < 1e-12);
        // 绕 Z 转 90°：长轴变成 +Y。
        let rotated = EllipseCurve::from_plane_rotation(
            Point3::ORIGIN,
            Vec3::Z,
            3.0,
            2.0,
            std::f64::consts::FRAC_PI_2,
            0.0,
            std::f64::consts::TAU,
        )
        .unwrap();
        assert!(rotated.x_axis.approx_eq(Vec3::new(0.0, 1.0, 0.0), 1e-12));
        assert!((rotated.rotation().unwrap() - std::f64::consts::FRAC_PI_2).abs() < 1e-12);
    }

    #[test]
    fn polycurve_accumulates_domains_and_maps_parameters() {
        let line = Curve::Line(LineCurve {
            reversed: false,
            start: Point3::ORIGIN,
            end: Point3::new(1.0, 0.0, 0.0),
        });
        let arc = Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::new(1.0, 0.0, 0.0),
            radius: 1.0,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::PI,
        });
        let polycurve = PolyCurve::new(vec![line, arc], Vec::new()).unwrap();
        assert_eq!(
            polycurve.segment_domains,
            vec![[0.0, 1.0], [1.0, 1.0 + std::f64::consts::PI]]
        );
        assert!((polycurve.domain().unwrap()[1] - (1.0 + std::f64::consts::PI)).abs() < 1e-12);
        assert_eq!(polycurve.segment_index(0.5), Some(0));
        assert_eq!(
            polycurve.segment_index(1.0 + std::f64::consts::FRAC_PI_2),
            Some(1)
        );
        assert!(polycurve.segment_local_parameter(1, 1.0).unwrap().abs() < 1e-12);
        assert_eq!(polycurve.continuity, vec![PolyCurveContinuity::G0]);
    }

    #[test]
    fn polycurve_json_roundtrip() {
        let ellipse = Curve::Ellipse(ellipse());
        let line = line(false);
        let polycurve = Curve::PolyCurve(PolyCurve::new(vec![line, ellipse], Vec::new()).unwrap());
        let text = serde_json::to_string(&polycurve).unwrap();
        assert!(text.contains("\"kind\":\"polycurve\""));
        assert!(text.contains("\"kind\":\"ellipse\""));
        let parsed: Curve = serde_json::from_str(&text).unwrap();
        assert_eq!(parsed, polycurve);
        assert_eq!(parsed.kind(), "polycurve");
    }

    #[test]
    fn polyline_effective_points_handles_open_closed_and_duplicate_endpoint() {
        let p0 = Point3::ORIGIN;
        let p1 = Point3::new(1.0, 0.0, 0.0);
        let p2 = Point3::new(1.0, 1.0, 0.0);

        let open = PolylineCurve {
            reversed: false,
            points: vec![p0, p1, p2],
            closed: false,
        };
        assert_eq!(open.effective_points(), vec![p0, p1, p2]);

        let closed_distinct = PolylineCurve {
            reversed: false,
            points: vec![p0, p1, p2],
            closed: true,
        };
        assert_eq!(closed_distinct.effective_points(), vec![p0, p1, p2, p0]);

        let closed_already = PolylineCurve {
            reversed: false,
            points: vec![p0, p1, p2, p0],
            closed: true,
        };
        assert_eq!(closed_already.effective_points(), vec![p0, p1, p2, p0]);

        let empty = PolylineCurve {
            reversed: false,
            points: Vec::new(),
            closed: true,
        };
        assert!(empty.effective_points().is_empty());
    }

    #[test]
    fn polycurve_continuity_is_g1_and_curve_is_periodic() {
        assert!(!PolyCurveContinuity::G0.is_g1());
        assert!(PolyCurveContinuity::G1.is_g1());

        assert!(!line(false).is_periodic());

        let closed_polyline = Curve::Polyline(PolylineCurve {
            reversed: false,
            points: vec![
                Point3::ORIGIN,
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
            closed: true,
        });
        assert!(!closed_polyline.is_periodic());

        let partial_arc = Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius: 1.0,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::PI,
        });
        assert!(!partial_arc.is_periodic());

        let full_arc = Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius: 1.0,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::TAU,
        });
        assert!(full_arc.is_periodic());

        let mut partial_ellipse = ellipse();
        partial_ellipse.end_angle = std::f64::consts::PI;
        assert!(!Curve::Ellipse(partial_ellipse).is_periodic());
        assert!(Curve::Ellipse(ellipse()).is_periodic());

        let non_periodic_nurbs = NurbsCurve {
            reversed: false,
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)],
            weights: Vec::new(),
            rational: false,
            closed: false,
            periodic: false,
        };
        assert!(!Curve::Nurbs(non_periodic_nurbs.clone()).is_periodic());

        let mut periodic_nurbs = non_periodic_nurbs;
        periodic_nurbs.periodic = true;
        assert!(Curve::Nurbs(periodic_nurbs.clone()).is_periodic());

        let open_poly = PolyCurve::new(vec![line(false), partial_arc], Vec::new()).unwrap();
        assert!(!Curve::PolyCurve(open_poly).is_periodic());

        let periodic_poly =
            PolyCurve::new(vec![line(false), Curve::Nurbs(periodic_nurbs)], Vec::new()).unwrap();
        assert!(Curve::PolyCurve(periodic_poly).is_periodic());
    }
}
