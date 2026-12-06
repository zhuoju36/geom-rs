//! M5.4 圆截面管道：`pipe_curve`。
//!
//! 语义：沿 rail 的每一站构造**圆截面**（截面平面垂直 rail 切向，标架由 RMF /
//! 用户 `up` 决定），把截面圆心沿 rail 移动；截面半径按 rail 参数线性插值
//! （`radius` → `options.radius_end`）。
//!
//! ## 实现分层
//!
//! 圆截面绕切向旋转对称，因此管道的**几何**只由中心线与半径决定，与截面标架
//! 的扭转无关。据此本模块优先走两条**精确**构造（复用 M4.2 `revolve_solid` /
//! `revolve_surface` 的解析 `RevolutionSurface`）：
//!
//! - rail 是直线 / 共线折线 / 共线 NURBS → 管道是圆柱（等半径）或圆台（渐变），
//!   体积/面积可解析到 `<1e-9`；
//! - rail 是圆（`Curve::Arc`，或数值检测为圆的一般曲线）→ 管道是环面 / 环面扇段，
//!   等半径时同样解析。
//!
//! 其余 rail（NURBS/椭圆/复合曲线/渐变圆轨）走**采样站**构造：每站一个圆截面，
//! 用与 M4.4 sweep 相同的 `u` 一次张量积 NURBS + 4 条 trim 拓扑（闭合轨道用
//! seam-identical 单面环面拓扑，开放轨道可选平面端盖）。采样密度由弦高
//! `scale·1e-5`（不小于 `tolerance`）自适应控制。
//!
//! ## 约束（显式错误，不伪造几何）
//!
//! - `radius <= 0` / 非有限 → `pipe.radius`；`radius_end <= 0` → `pipe.radius-end`；
//! - rail 退化 / 长度为 0 / 切向为零 → `pipe.rail-degenerate` / `pipe.degenerate-frame`；
//! - 尖角（折线非共线拐点、相邻站切向转折 > 45°）→ `pipe.sharp-corner`；
//!   本模块不做 miter 接头（M5.4 明确“miter 或显式拒绝”，这里选择显式拒绝）；
//! - 弯得太急：局部曲率半径 ≤ 管道半径 → `pipe.self-intersection`；
//! - 闭合轨道首末半径不一致 → `pipe.seam-radius`；
//! - 闭合轨道没有端盖；`options.caps` 对闭合轨道无影响（闭合管理论上无端盖）。
//!
//! ## 限制
//!
//! - 只检测**局部**曲率型自交；中心线自身打结/远处自交不检测（与 sweep 一致）；
//! - 一般曲线用折线站近似，体积/面积随站数收敛；线/圆/圆台走精确路径；
//! - [`pipe_curve`] 默认不做 miter：非共线折线显式 `pipe.sharp-corner`；
//!   [`pipe_curve_mitered`] 则对开放、等半径 Polyline 用斜接（每段精确有理 NURBS
//!   柱面片 + 平面端盖，体积/面积解析对拍），闭合折线/渐变半径显式拒绝；
//! - `up` 只影响采样路径的截面标架；圆截面几何与标架扭转无关，线/圆精确路径
//!   不读取 `up` 取向（但仍校验其合法性）。

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use geom_core::brep::{Brep, LoopKind, NaturalDomain, Shell};
use geom_core::curve::{ArcCurve, Curve, LineCurve, NurbsCurve, PolylineCurve};
use geom_core::math::{plane_basis, Point3, Vec3};
use geom_core::surface::{NurbsSurface, PlaneSurface};
use geom_core::Surface;
use geom_nurbs::{any_domain, evaluate_any, tangent_any, to_nurbs};

use crate::construct::{
    add_planar_cap, curve_endpoints, naked_edges, polyline_curve, uv_line, validate_constructed,
    validate_solid, Builder, CONSTRUCT_TOLERANCE,
};
use crate::error::{OpsError, OpsResult};

/// 采样站的硬上限（NURBS 控制行数），避免恶意/超长 rail 生成不可用的大曲面。
const MAX_STATIONS: usize = 2048;
/// 相邻站切向转折上限：超过视为尖角（不做 miter）。
const MAX_TURN: f64 = FRAC_PI_4;

/// 轨道闭合模式。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ClosedMode {
    /// 首末点重合（且在 `tolerance` 内）即按闭合轨道处理，否则开放。
    Auto,
    /// 强制开放；若首末点重合报 `pipe.closed-rail`（避免把闭合轨道当开放）。
    Open,
    /// 强制闭合；若首末点不重合报 `pipe.open-rail`。
    Closed,
}

/// `pipe_curve` 选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PipeOptions {
    /// 开放轨道是否加平面端盖；闭合轨道无端盖（该字段被忽略）。
    pub caps: bool,
    /// 终点半径；`None` 表示等半径。半径沿 rail 参数线性插值。
    pub radius_end: Option<f64>,
    /// 采样路径的参考 up 向量；`None` 用平行传输（RMF，最小扭转）。
    pub up: Option<Vec3>,
    /// 构造/匹配容差（模型单位）。
    pub tolerance: f64,
    /// 轨道闭合模式。
    pub closed: ClosedMode,
}

impl Default for PipeOptions {
    fn default() -> Self {
        Self {
            caps: true,
            radius_end: None,
            up: None,
            tolerance: CONSTRUCT_TOLERANCE,
            closed: ClosedMode::Auto,
        }
    }
}

impl PipeOptions {
    /// 等半径、带端盖、自动判断闭合的默认选项。
    pub fn new() -> Self {
        Self::default()
    }

    /// 构造一个指定端盖/渐变半径的选项（其余默认）。
    pub fn with_caps(mut self, caps: bool) -> Self {
        self.caps = caps;
        self
    }

    /// 设置终点半径（线性渐变）。
    pub fn with_radius_end(mut self, radius_end: Option<f64>) -> Self {
        self.radius_end = radius_end;
        self
    }

    /// 设置闭合模式。
    pub fn with_closed(mut self, closed: ClosedMode) -> Self {
        self.closed = closed;
        self
    }
}

/* ───────────────────────── 内部数据结构 ───────────────────────── */

/// 采样站：截面圆心 + 正交标架 + 截面半径。
#[derive(Clone, Copy, Debug)]
struct Station {
    origin: Point3,
    tangent: Vec3,
    normal: Vec3,
    binormal: Vec3,
    radius: f64,
}

/// 直线 rail（Line / 共线折线 / 共线 NURBS 的精确等价物）。
#[derive(Clone, Copy, Debug)]
struct StraightRail {
    start: Point3,
    end: Point3,
    length: f64,
    axis: Vec3,
}

/// 圆 rail（Arc 直接给出，或一般曲线数值检测得到）。
#[derive(Clone, Copy, Debug)]
struct CircularRail {
    center: Point3,
    /// 单位轴；方向与 rail 的旋转方向一致（正扫角绕 axis）。
    axis: Vec3,
    /// 中心线圆半径。
    radius: f64,
    /// 正扫角（弧度，`(0, 2π]`）。
    sweep: f64,
    /// rail 起点（在拟合圆上）。
    start_point: Point3,
}

/* ───────────────────────── 公共 API ───────────────────────── */

/// 圆截面沿 rail 扫掠成管道。
///
/// - 开放 rail + `caps=true` → 侧面 + 2 个平面端盖的闭合实体；
/// - 开放 rail + `caps=false` → 只有侧面的开放曲面；
/// - 闭合 rail → 无端盖的闭合管（单面环面拓扑）。
///
/// 半径渐变按 rail 自然参数线性插值。错误码见模块文档。
pub fn pipe_curve(rail: &Curve, radius: f64, options: &PipeOptions) -> OpsResult<Brep> {
    validate_options(rail, radius, options)?;
    validate_rail_structure(rail)?;

    let domain = any_domain(rail).ok_or_else(|| {
        OpsError::new(
            "pipe.rail-domain",
            "rail 曲线参数域非法（NURBS 结点/控制点数量不足）",
        )
    })?;
    if !domain[0].is_finite() || !domain[1].is_finite() || domain[1] <= domain[0] {
        return Err(OpsError::new(
            "pipe.rail-domain",
            format!("rail 参数域必须有限且递增，实际 {domain:?}"),
        ));
    }

    // 采样用于尺度/退化检测与数值圆检测。至少 17 点能识别“整体退化成一个点”。
    let probe = probe_points(rail, domain, 17)?;
    let extent = bbox_extent(&probe);
    let scale = extent.max(radius).max(1e-12);
    let tolerance = options.tolerance.max(scale * 1e-9);
    if !extent.is_finite() || extent <= tolerance {
        return Err(OpsError::new(
            "pipe.rail-degenerate",
            format!("rail 退化（采样点包围盒尺寸 {extent} ≤ 容差 {tolerance}）"),
        ));
    }

    let (start, end) = curve_endpoints(rail)?;
    let start_tangent = unit_tangent(rail, domain[0])?;
    let end_tangent = unit_tangent(rail, domain[1])?;
    let closure_tolerance = tolerance.max(scale * 1e-9);
    let geometric_closed = start.distance_to(end) <= closure_tolerance;

    let closed_rail = match options.closed {
        ClosedMode::Auto => geometric_closed,
        ClosedMode::Open => {
            if geometric_closed {
                return Err(OpsError::new(
                    "pipe.closed-rail",
                    "rail 首末点重合但 ClosedMode::Open 要求开放轨道；请改用 ClosedMode::Auto/Closed",
                ));
            }
            false
        }
        ClosedMode::Closed => {
            if !geometric_closed {
                return Err(OpsError::new(
                    "pipe.open-rail",
                    format!(
                        "ClosedMode::Closed 要求 rail 首末点重合（实际间距 {}，容差 {closure_tolerance}）",
                        start.distance_to(end)
                    ),
                ));
            }
            true
        }
    };

    if closed_rail {
        // 首末切向必须连续，否则接缝处是折角，圆管会撕裂（不做 miter）。
        let seam_turn = angle_between(start_tangent, end_tangent);
        if seam_turn > 1e-2 {
            return Err(OpsError::new(
                "pipe.sharp-corner",
                format!(
                    "闭合 rail 首末切向不连续（接缝转折 {:.3}°）；圆管需要 G1 rail（不做 miter）",
                    seam_turn.to_degrees()
                ),
            ));
        }
        let start_radius = radius;
        let end_radius = options.radius_end.unwrap_or(radius);
        if (end_radius - start_radius).abs() > tolerance {
            return Err(OpsError::new(
                "pipe.seam-radius",
                format!(
                    "闭合 rail 要求首末截面半径一致（{start_radius} vs {end_radius}），否则接缝不闭合"
                ),
            ));
        }
    }

    // up 只用于采样标架；但它必须在起点切向的法平面内有非零投影（显式校验）。
    if let Some(up) = options.up {
        let projected = up - start_tangent * start_tangent.dot(up);
        if projected.normalized().is_none() {
            return Err(OpsError::new(
                "pipe.up",
                "up 向量与 rail 起点切向平行，无法确定截面标架",
            ));
        }
    }

    let end_radius = options.radius_end.unwrap_or(radius);
    let constant_radius = (end_radius - radius).abs() <= tolerance;

    if let Some(straight) = detect_straight(rail, domain, &probe, tolerance, scale) {
        return build_straight_pipe(&straight, radius, end_radius, options.caps && !closed_rail);
    }
    if matches!(rail, Curve::Polyline(_)) {
        // 非共线折线一定有 G0 拐点；圆管需要 miter/圆角，M5.4 显式拒绝。
        return Err(OpsError::new(
            "pipe.sharp-corner",
            "折线 rail 存在非共线拐点（G0），圆管需要 miter/圆角；请改用 Arc/NURBS 曲线",
        ));
    }

    if !closed_rail {
        if let Some(circle) = detect_circle(rail, domain, &probe, false, tolerance, scale) {
            if constant_radius {
                return build_circular_pipe(&circle, radius, options.caps, false, tolerance);
            }
            // 渐变圆轨没有单张解析旋转面，退回采样。
        }
    } else if let Some(circle) = detect_circle(rail, domain, &probe, true, tolerance, scale) {
        if constant_radius {
            return build_circular_pipe(&circle, radius, options.caps, true, tolerance);
        }
    }

    build_sampled_pipe(
        rail,
        domain,
        radius,
        end_radius,
        options,
        closed_rail,
        tolerance,
        scale,
    )
}

/* ───────────────────────── M6.1 miter（Polyline 斜接） ───────────────────────── */

/// 带 miter（斜接）的管道：Polyline 尖角处用两个柱面片共享斜接椭圆截面，
/// 不把尖角圆滑掉、也不再用 `pipe.sharp-corner` 显式拒绝。
///
/// - 只支持**开放、等半径**的 Polyline；闭合折线/渐变半径显式错误
///   （`pipe.miter-closed` / `pipe.miter-radius`）；
/// - 每个直段用**精确有理 NURBS 曲面**表示（矩形参数域 `[0,4]×[0,1]`），
///   u 方向是精确圆的二次有理参数、v（t）方向线性插值两端斜接高度；因此
///   体/面积可用 `solid_volume` / `solid_area` 对矩形域正确积分；
/// - 相邻段共享同一条斜接椭圆 edge；端部为平面圆盖；
/// - 段太短（斜接面互相穿过）→ `pipe.miter-short`；接近反向/退化 →
///   `pipe.miter-degenerate`；
/// - 其它 rail（Line/Arc/NURBS…）直接委托 [`pipe_curve`]，行为完全不变。
pub fn pipe_curve_mitered(rail: &Curve, radius: f64, options: &PipeOptions) -> OpsResult<Brep> {
    if !matches!(rail, Curve::Polyline(_)) {
        return pipe_curve(rail, radius, options);
    }
    match pipe_curve(rail, radius, options) {
        Ok(brep) => Ok(brep),
        Err(error) if error.code == "pipe.sharp-corner" => {
            build_mitered_pipe(rail, radius, options)
        }
        Err(error) => Err(error),
    }
}

/// 一段直管：轴、径向基、半径/长度，以及两端斜接平面在 `(cos u, sin u)` 上的系数。
#[derive(Clone, Debug)]
struct MiterSegment {
    origin: Point3,
    axis: Vec3,
    x_axis: Vec3,
    y_axis: Vec3,
    radius: f64,
    length: f64,
    /// 起点斜接 `v_start(u) = start_cos·cos u + start_sin·sin u`。
    start_cos: f64,
    start_sin: f64,
    /// 终点斜接 `v_end(u) = length + end_cos·cos u + end_sin·sin u`。
    end_cos: f64,
    end_sin: f64,
}

impl MiterSegment {
    fn start_point(&self, u: f64) -> Point3 {
        self.origin
            + self.x_axis * (self.radius * u.cos())
            + self.y_axis * (self.radius * u.sin())
            + self.axis * (self.start_cos * u.cos() + self.start_sin * u.sin())
    }

    fn end_point(&self, u: f64) -> Point3 {
        self.origin
            + self.x_axis * (self.radius * u.cos())
            + self.y_axis * (self.radius * u.sin())
            + self.axis * (self.length + self.end_cos * u.cos() + self.end_sin * u.sin())
    }

    /// 参数 `(cos 系数, sin 系数, 常数)`；t=0 起点、t=1 终点。
    fn coefficients(&self, t: f64) -> (f64, f64, f64) {
        (
            self.start_cos * (1.0 - t) + self.end_cos * t,
            self.start_sin * (1.0 - t) + self.end_sin * t,
            self.length * t,
        )
    }

    fn control_point(&self, cos_weight: f64, sin_weight: f64, t: f64) -> Point3 {
        let (cos_coefficient, sin_coefficient, constant) = self.coefficients(t);
        self.origin
            + self.axis * constant
            + (self.x_axis * self.radius + self.axis * cos_coefficient) * cos_weight
            + (self.y_axis * self.radius + self.axis * sin_coefficient) * sin_weight
    }

    fn surface(&self) -> NurbsSurface {
        let mut control_points = Vec::with_capacity(MITER_CIRCLE_POINTS.len());
        let mut weights = Vec::with_capacity(MITER_CIRCLE_POINTS.len());
        for (index, (cos_weight, sin_weight)) in MITER_CIRCLE_POINTS.iter().enumerate() {
            control_points.push(vec![
                self.control_point(*cos_weight, *sin_weight, 0.0),
                self.control_point(*cos_weight, *sin_weight, 1.0),
            ]);
            weights.push(vec![
                MITER_CIRCLE_WEIGHTS[index],
                MITER_CIRCLE_WEIGHTS[index],
            ]);
        }
        NurbsSurface {
            degree_u: 2,
            degree_v: 1,
            knots_u: MITER_CIRCLE_KNOTS.to_vec(),
            knots_v: vec![0.0, 0.0, 1.0, 1.0],
            control_points,
            weights,
            rational: true,
            periodic_u: true,
            periodic_v: false,
        }
    }

    fn boundary_curve(&self, t: f64) -> NurbsCurve {
        let control_points: Vec<Point3> = MITER_CIRCLE_POINTS
            .iter()
            .map(|(cos_weight, sin_weight)| self.control_point(*cos_weight, *sin_weight, t))
            .collect();
        NurbsCurve {
            reversed: false,
            degree: 2,
            knots: MITER_CIRCLE_KNOTS.to_vec(),
            control_points,
            weights: MITER_CIRCLE_WEIGHTS.to_vec(),
            rational: true,
            closed: true,
            periodic: false,
        }
    }
}

/// 精确整圆的标准二次有理 NURBS 控制点/权重/结点（参数域 `[0,4]`）。
const MITER_CIRCLE_POINTS: [(f64, f64); 9] = [
    (1.0, 0.0),
    (1.0, 1.0),
    (0.0, 1.0),
    (-1.0, 1.0),
    (-1.0, 0.0),
    (-1.0, -1.0),
    (0.0, -1.0),
    (1.0, -1.0),
    (1.0, 0.0),
];
const MITER_CIRCLE_WEIGHTS: [f64; 9] = [
    1.0,
    std::f64::consts::FRAC_1_SQRT_2,
    1.0,
    std::f64::consts::FRAC_1_SQRT_2,
    1.0,
    std::f64::consts::FRAC_1_SQRT_2,
    1.0,
    std::f64::consts::FRAC_1_SQRT_2,
    1.0,
];
const MITER_CIRCLE_KNOTS: [f64; 12] = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];

fn build_mitered_pipe(rail: &Curve, radius: f64, options: &PipeOptions) -> OpsResult<Brep> {
    let Curve::Polyline(polyline) = rail else {
        return Err(OpsError::new("pipe.miter", "miter 只支持 Polyline rail"));
    };
    if !radius.is_finite() || radius <= 0.0 {
        return Err(OpsError::new(
            "pipe.radius",
            format!("管道半径必须是有限正数，实际 {radius}"),
        ));
    }
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(OpsError::new(
            "pipe.tolerance",
            format!("管道容差必须是有限正数，实际 {}", options.tolerance),
        ));
    }
    let end_radius = options.radius_end.unwrap_or(radius);
    let scale = crate::construct::curve_scale(rail)?.max(radius).max(1.0);
    let tolerance = options.tolerance.max(scale * 1e-9);
    if (end_radius - radius).abs() > tolerance {
        return Err(OpsError::new(
            "pipe.miter-radius",
            format!(
                "miter 折线管道只支持等半径（radius {radius} vs radius_end {end_radius}）；渐变半径请拆成多段"
            ),
        ));
    }

    let mut points = Vec::with_capacity(polyline.points.len());
    for point in crate::construct::polyline_points(polyline) {
        if points
            .last()
            .map_or(true, |last: &Point3| last.distance_to(point) > tolerance)
        {
            points.push(point);
        }
    }
    if polyline.closed
        || points
            .first()
            .zip(points.last())
            .is_some_and(|(first, last)| first.distance_to(*last) <= tolerance)
    {
        return Err(OpsError::new(
            "pipe.miter-closed",
            "miter 管道只支持开放折线；闭合折线请在接缝处显式断开或改用 NURBS/Arc rail",
        ));
    }
    if points.len() < 3 {
        return Err(OpsError::new(
            "pipe.miter-short",
            format!(
                "miter 管道至少需要 3 个折点（2 段）；实际去重后 {} 个点",
                points.len()
            ),
        ));
    }
    let segment_count = points.len() - 1;
    let mut directions = Vec::with_capacity(segment_count);
    let mut lengths = Vec::with_capacity(segment_count);
    for pair in points.windows(2) {
        let vector = pair[1] - pair[0];
        let length = vector.length();
        if length <= tolerance {
            return Err(OpsError::new(
                "pipe.rail-degenerate",
                "折线存在长度为零的段，无法构造 miter 管道",
            ));
        }
        lengths.push(length);
        directions.push(vector / length);
    }

    // 内折点的斜接平面：法向 = 两段方向的角平分线；b = cos(转角/2)。
    let mut joint_normals = Vec::with_capacity(segment_count.saturating_sub(1));
    let mut joint_cosines = Vec::with_capacity(segment_count.saturating_sub(1));
    for index in 1..segment_count {
        let sum = directions[index - 1] + directions[index];
        let sum_length = sum.length();
        if sum_length <= 1e-9 {
            return Err(OpsError::new(
                "pipe.miter-degenerate",
                format!("折点 {index} 处两段接近反向（角平分线退化），无法构造斜接平面"),
            ));
        }
        let normal = sum / sum_length;
        let cosine = directions[index - 1].dot(normal);
        if cosine <= 1e-9 {
            return Err(OpsError::new(
                "pipe.miter-degenerate",
                format!("折点 {index} 处斜接平面与管轴夹角过于接近 90°，斜接退化"),
            ));
        }
        joint_normals.push(normal);
        joint_cosines.push(cosine);
    }

    // 逐段构造。x_axis 由上一折点的斜接椭圆接缝点决定，保证相邻面共享 seam 顶点。
    let mut segments: Vec<MiterSegment> = Vec::with_capacity(segment_count);
    let mut start_vertices: Vec<Point3> = Vec::with_capacity(segment_count);
    let mut end_vertices: Vec<Point3> = Vec::with_capacity(segment_count);
    let mut x_axis = arbitrary_perpendicular(directions[0]);
    for index in 0..segment_count {
        let origin = points[index];
        let axis = directions[index];
        let y_axis = axis
            .cross(x_axis)
            .normalized()
            .ok_or_else(|| OpsError::new("pipe.miter", "miter 段径向基退化（x 轴与管轴平行）"))?;
        let (start_cos, start_sin) = if index == 0 {
            (0.0, 0.0)
        } else {
            let normal = joint_normals[index - 1];
            let cosine = joint_cosines[index - 1];
            (
                -radius * x_axis.dot(normal) / cosine,
                -radius * y_axis.dot(normal) / cosine,
            )
        };
        let (end_cos, end_sin) = if index + 1 < segment_count {
            let normal = joint_normals[index];
            let cosine = joint_cosines[index];
            (
                -radius * x_axis.dot(normal) / cosine,
                -radius * y_axis.dot(normal) / cosine,
            )
        } else {
            (0.0, 0.0)
        };
        let segment = MiterSegment {
            origin,
            axis,
            x_axis,
            y_axis,
            radius,
            length: lengths[index],
            start_cos,
            start_sin,
            end_cos,
            end_sin,
        };
        // 斜接过短：两端平面在某个 u 上相交（v_end <= v_start）。
        for sample in 0..=64 {
            let u = TAU * sample as f64 / 64.0;
            let start = segment.start_cos * u.cos() + segment.start_sin * u.sin();
            let end = segment.length + segment.end_cos * u.cos() + segment.end_sin * u.sin();
            if !start.is_finite() || !end.is_finite() || end - start <= tolerance * 10.0 {
                return Err(OpsError::new(
                    "pipe.miter-short",
                    format!(
                        "miter 段 {index} 过短：斜接面在 u={u:.4} 处相交（v_end - v_start = {}）",
                        end - start
                    ),
                ));
            }
        }
        let start_vertex = segment.start_point(0.0);
        let end_vertex = segment.end_point(0.0);
        if let Some(previous) = end_vertices.last() {
            if previous.distance_to(start_vertex) > tolerance * 10.0 {
                return Err(OpsError::new(
                    "pipe.miter",
                    format!(
                        "miter 段 {index} 的接缝点与前一段终点不一致（{} vs {}）",
                        previous, start_vertex
                    ),
                ));
            }
        }
        start_vertices.push(start_vertex);
        end_vertices.push(end_vertex);
        segments.push(segment);

        if index + 1 < segment_count {
            let next_origin = points[index + 1];
            let relative = end_vertex - next_origin;
            let next_axis = directions[index + 1];
            let radial = relative - next_axis * relative.dot(next_axis);
            let radial_length = radial.length();
            if (radial_length - radius).abs() > tolerance * 10.0 || radial_length <= tolerance {
                return Err(OpsError::new(
                    "pipe.miter",
                    format!(
                        "折点 {} 的斜接椭圆接缝点径向长度 {radial_length} 与管半径 {radius} 不一致",
                        index + 1
                    ),
                ));
            }
            x_axis = radial / radial_length;
        }
    }

    // 组装拓扑。曲面/边/顶点。
    let mut builder = Builder::new();
    let mut surface_indices = Vec::with_capacity(segment_count);
    for segment in &segments {
        surface_indices.push(builder.add_surface(Surface::Nurbs(segment.surface())));
    }
    let start_curve = {
        let curve = Curve::Nurbs(segments[0].boundary_curve(0.0));
        builder.add_curve(curve)
    };
    let end_curve = {
        let curve = Curve::Nurbs(segments[segment_count - 1].boundary_curve(1.0));
        builder.add_curve(curve)
    };
    let mut joint_curves = Vec::with_capacity(segment_count.saturating_sub(1));
    for segment in segments.iter().take(segment_count.saturating_sub(1)) {
        let curve = Curve::Nurbs(segment.boundary_curve(1.0));
        joint_curves.push(builder.add_curve(curve));
    }
    let start_circle_vertex = builder.add_vertex(start_vertices[0]);
    let end_circle_vertex = builder.add_vertex(end_vertices[segment_count - 1]);
    let mut joint_vertices = Vec::with_capacity(joint_curves.len());
    for segment in segments.iter().take(segment_count.saturating_sub(1)) {
        joint_vertices.push(builder.add_vertex(segment.end_point(0.0)));
    }
    let start_edge = builder.add_edge(start_curve, start_circle_vertex, start_circle_vertex);
    let end_edge = builder.add_edge(end_curve, end_circle_vertex, end_circle_vertex);
    let mut joint_edges = Vec::with_capacity(joint_curves.len());
    for (index, curve) in joint_curves.iter().enumerate() {
        let vertex = joint_vertices[index];
        joint_edges.push(builder.add_edge(*curve, vertex, vertex));
    }

    // 每个直段的 4 条 trim：起点截面、u=4 seam、终点截面、u=0 seam。
    let mut face_indices = Vec::with_capacity(segment_count + 2);
    for index in 0..segment_count {
        let start_edge_index = if index == 0 {
            start_edge
        } else {
            joint_edges[index - 1]
        };
        let end_edge_index = if index + 1 < segment_count {
            joint_edges[index]
        } else {
            end_edge
        };
        let seam_start_vertex = if index == 0 {
            start_circle_vertex
        } else {
            joint_vertices[index - 1]
        };
        let seam_end_vertex = if index + 1 < segment_count {
            joint_vertices[index]
        } else {
            end_circle_vertex
        };
        let seam_curve = builder.add_curve(Curve::Line(LineCurve {
            reversed: false,
            start: start_vertices[index],
            end: end_vertices[index],
        }));
        let seam_edge = builder.add_edge(seam_curve, seam_start_vertex, seam_end_vertex);

        let start_uv = builder.add_curve(uv_line([0.0, 0.0], [4.0, 0.0]));
        let top_uv = builder.add_curve(uv_line([4.0, 0.0], [4.0, 1.0]));
        let end_uv = builder.add_curve(uv_line([4.0, 1.0], [0.0, 1.0]));
        let bottom_uv = builder.add_curve(uv_line([0.0, 1.0], [0.0, 0.0]));
        let trims = vec![
            builder.add_trim(start_uv, start_edge_index, false),
            builder.add_trim(top_uv, seam_edge, false),
            builder.add_trim(end_uv, end_edge_index, true),
            builder.add_trim(bottom_uv, seam_edge, true),
        ];
        let loop_index = builder.add_loop(LoopKind::Outer, trims);
        let face = builder.add_face(surface_indices[index], vec![loop_index]);
        builder.set_natural_domain(face, NaturalDomain::new([0.0, 4.0], [0.0, 1.0]));
        face_indices.push(face);
    }

    if options.caps {
        // 起点平面盖：法向 -axis、x 轴取该段径向基；pcurve 圆弧逆时针。
        let start_plane = PlaneSurface {
            origin: points[0],
            normal: -directions[0],
            x_axis: segments[0].x_axis,
        };
        let start_plane_index = builder.add_surface(Surface::Plane(start_plane));
        let start_arc = builder.add_curve(Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: TAU,
        }));
        let start_trim = builder.add_trim(start_arc, start_edge, true);
        let start_loop = builder.add_loop(LoopKind::Outer, vec![start_trim]);
        let start_face = builder.add_face(start_plane_index, vec![start_loop]);
        builder.set_natural_domain(
            start_face,
            NaturalDomain::new([-radius, radius], [-radius, radius]),
        );
        face_indices.push(start_face);

        let last = segment_count - 1;
        let end_plane = PlaneSurface {
            origin: points[segment_count],
            normal: directions[last],
            x_axis: segments[last].x_axis,
        };
        let end_plane_index = builder.add_surface(Surface::Plane(end_plane));
        let end_arc = builder.add_curve(Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: TAU,
        }));
        let end_trim = builder.add_trim(end_arc, end_edge, false);
        let end_loop = builder.add_loop(LoopKind::Outer, vec![end_trim]);
        let end_face = builder.add_face(end_plane_index, vec![end_loop]);
        builder.set_natural_domain(
            end_face,
            NaturalDomain::new([-radius, radius], [-radius, radius]),
        );
        face_indices.push(end_face);
    }

    let mut brep = builder.finish();
    if options.caps {
        brep.shells.push(Shell {
            faces: face_indices,
            closed: true,
        });
        brep.flags.closed = true;
        brep.flags.solid = true;
        validate_solid(&brep, "pipe")?;
    } else {
        validate_constructed(&brep, "pipe")?;
    }
    Ok(brep)
}

/// 曲线类型级退化检查（不替代求值；只拦结构上不可能构造的 rail）。
fn validate_rail_structure(rail: &Curve) -> OpsResult<()> {
    match rail {
        Curve::Arc(arc) => {
            let valid = arc.radius.is_finite()
                && arc.radius > 0.0
                && arc.start_angle.is_finite()
                && arc.end_angle.is_finite()
                && arc.normal.is_finite()
                && arc.normal.length_squared() > 0.0
                && arc.x_axis.is_finite()
                && arc.x_axis.length_squared() > 0.0;
            if !valid {
                return Err(OpsError::new(
                    "pipe.rail-degenerate",
                    "Arc rail 结构非法（半径/角度/轴向量必须有限且非退化）",
                ));
            }
        }
        Curve::Line(line) => {
            if !line.start.is_finite() || !line.end.is_finite() {
                return Err(OpsError::new(
                    "pipe.rail-degenerate",
                    "Line rail 端点含非有限坐标",
                ));
            }
        }
        Curve::Polyline(polyline)
            if polyline.points.len() < 2
                || polyline.points.iter().any(|point| !point.is_finite()) =>
        {
            return Err(OpsError::new(
                "pipe.rail-degenerate",
                "Polyline rail 少于 2 个点或含非有限坐标",
            ));
        }
        _ => {}
    }
    Ok(())
}

/* ───────────────────────── 选项/输入校验 ───────────────────────── */

fn validate_options(rail: &Curve, radius: f64, options: &PipeOptions) -> OpsResult<()> {
    if !radius.is_finite() || radius <= 0.0 {
        return Err(OpsError::new(
            "pipe.radius",
            format!("管道半径必须是有限正数，实际 {radius}"),
        ));
    }
    if let Some(end) = options.radius_end {
        if !end.is_finite() || end <= 0.0 {
            return Err(OpsError::new(
                "pipe.radius-end",
                format!("终点半径必须是有限正数，实际 {end}"),
            ));
        }
    }
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(OpsError::new(
            "pipe.tolerance",
            format!("管道容差必须是有限正数，实际 {}", options.tolerance),
        ));
    }
    if let Some(up) = options.up {
        if !up.is_finite() || up.length() <= 0.0 {
            return Err(OpsError::new("pipe.up", "up 向量必须是有限非零向量"));
        }
    }
    // 参数域非法时这里先给稳定错误码；后续 any_domain 会再查一次。
    if any_domain(rail).is_none() {
        return Err(OpsError::new(
            "pipe.rail-domain",
            "rail 曲线参数域非法（NURBS 结点/控制点数量不足）",
        ));
    }
    Ok(())
}

/* ───────────────────────── 采样/几何小工具 ───────────────────────── */

fn probe_points(curve: &Curve, domain: [f64; 2], count: usize) -> OpsResult<Vec<Point3>> {
    let count = count.max(2);
    let mut points = Vec::with_capacity(count);
    for index in 0..count {
        let fraction = index as f64 / (count - 1) as f64;
        let parameter = domain[0] + (domain[1] - domain[0]) * fraction;
        points.push(evaluate_any(curve, parameter)?);
    }
    Ok(points)
}

fn bbox_extent(points: &[Point3]) -> f64 {
    let mut minimum = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut maximum = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for point in points {
        minimum = Point3::new(
            minimum.x.min(point.x),
            minimum.y.min(point.y),
            minimum.z.min(point.z),
        );
        maximum = Point3::new(
            maximum.x.max(point.x),
            maximum.y.max(point.y),
            maximum.z.max(point.z),
        );
    }
    if points.is_empty() {
        0.0
    } else {
        (maximum - minimum).length()
    }
}

fn unit_tangent(curve: &Curve, parameter: f64) -> OpsResult<Vec3> {
    tangent_any(curve, parameter)?.normalized().ok_or_else(|| {
        OpsError::new(
            "pipe.degenerate-frame",
            format!("rail 在参数 {parameter} 处切向为零（退化标架）"),
        )
    })
}

fn angle_between(first: Vec3, second: Vec3) -> f64 {
    first.dot(second).clamp(-1.0, 1.0).acos()
}

fn arbitrary_perpendicular(tangent: Vec3) -> Vec3 {
    let helper = if tangent.x.abs() <= tangent.y.abs() && tangent.x.abs() <= tangent.z.abs() {
        Vec3::X
    } else if tangent.y.abs() <= tangent.z.abs() {
        Vec3::Y
    } else {
        Vec3::Z
    };
    let perpendicular = helper - tangent * tangent.dot(helper);
    perpendicular.normalized().unwrap_or(Vec3::X)
}

fn rotate_about_axis(vector: Vec3, axis: Vec3, angle: f64) -> Vec3 {
    let (sine, cosine) = angle.sin_cos();
    vector * cosine + axis.cross(vector) * sine + axis * (axis.dot(vector) * (1.0 - cosine))
}

/// 由切向构造正交标架（`up` 模式或平行传输/RMF）。
fn build_frame_normals(tangents: &[Vec3], up: Option<Vec3>) -> OpsResult<Vec<Vec3>> {
    if tangents.is_empty() {
        return Err(OpsError::new("pipe.stations", "管道至少需要 1 个采样站"));
    }
    let mut normals = Vec::with_capacity(tangents.len());
    match up {
        Some(up) => {
            for tangent in tangents {
                let projected = up - *tangent * tangent.dot(up);
                let normal = projected.normalized().ok_or_else(|| {
                    OpsError::new("pipe.up", "up 向量与某站切向平行，无法确定截面法向")
                })?;
                if normals
                    .last()
                    .is_some_and(|previous: &Vec3| previous.dot(normal) < 0.0)
                {
                    return Err(OpsError::new(
                        "pipe.up",
                        "up 模式下标架翻转（rail 转向超过 90°），请改用平行传输",
                    ));
                }
                normals.push(normal);
            }
        }
        None => {
            let mut normal = arbitrary_perpendicular(tangents[0]);
            normals.push(normal);
            for pair in tangents.windows(2) {
                let cross = pair[0].cross(pair[1]);
                let sine = cross.length();
                if sine > 1e-12 {
                    let axis = cross / sine;
                    let cosine = pair[0].dot(pair[1]).clamp(-1.0, 1.0);
                    normal = rotate_about_axis(normal, axis, cosine.acos());
                }
                let projected = normal - pair[1] * pair[1].dot(normal);
                normal = projected
                    .normalized()
                    .ok_or_else(|| OpsError::new("pipe.degenerate-frame", "平行传输标架退化"))?;
                if normals
                    .last()
                    .is_some_and(|previous| previous.dot(normal) < 0.0)
                {
                    return Err(OpsError::new(
                        "pipe.degenerate-frame",
                        "平行传输标架翻转，rail 可能退化",
                    ));
                }
                normals.push(normal);
            }
        }
    }
    Ok(normals)
}

/* ───────────────────────── 直线 rail 精确构造 ───────────────────────── */

/// 检测共线直线 rail，并验证采样点单调投影在线段上。
fn detect_straight(
    rail: &Curve,
    domain: [f64; 2],
    probe: &[Point3],
    tolerance: f64,
    scale: f64,
) -> Option<StraightRail> {
    if matches!(rail, Curve::Arc(_) | Curve::Ellipse(_)) {
        // Arc/Ellipse 是本质弯曲曲线（即使很平也不当直线），交给圆检测/采样。
        return None;
    }
    if let Curve::Line(line) = rail {
        let length = line.start.distance_to(line.end);
        if length <= tolerance.max(scale * 1e-9) {
            return None;
        }
        return Some(StraightRail {
            start: line.start,
            end: line.end,
            length,
            axis: (line.end - line.start) / length,
        });
    }
    let start = *probe.first()?;
    let end = *probe.last()?;
    let length = start.distance_to(end);
    if length <= tolerance.max(scale * 1e-9) {
        return None;
    }
    let axis = (end - start) / length;
    let mut previous = f64::NEG_INFINITY;
    for point in probe {
        let relative = *point - start;
        let along = relative.dot(axis);
        let perpendicular = (relative - axis * along).length();
        if perpendicular > tolerance.max(scale * 1e-9) {
            return None;
        }
        if along < previous - tolerance {
            return None; // 非单调（来回走），不能当直线 rail
        }
        previous = along;
    }
    // 端点必须与探测首末一致（probe 是 domain 均匀采样，首末就是端点；此处冗余防护）。
    let _ = domain;
    Some(StraightRail {
        start,
        end,
        length,
        axis,
    })
}

fn build_straight_pipe(
    straight: &StraightRail,
    radius_start: f64,
    radius_end: f64,
    caps: bool,
) -> OpsResult<Brep> {
    let radial = arbitrary_perpendicular(straight.axis);
    let start_offset = straight.start + radial * radius_start;
    let end_offset = straight.start + straight.axis * straight.length + radial * radius_end;
    if caps {
        // 闭合梯形/矩形轮廓：绕轴整周旋转 = 圆柱/圆台实体（解析 RevolutionSurface）。
        let profile = Curve::Polyline(PolylineCurve {
            reversed: false,
            points: vec![straight.start, start_offset, end_offset, straight.end],
            closed: true,
        });
        crate::construct::revolve_solid(&profile, straight.start, straight.axis, TAU).map_err(
            |error| {
                OpsError::new(
                    "pipe.construction",
                    format!("直线管道解析旋转失败（{}: {}）", error.code, error.message),
                )
            },
        )
    } else {
        // 开放母线绕轴整周旋转 = 圆柱/圆台侧面（无端盖）。
        let profile = Curve::Line(LineCurve {
            reversed: false,
            start: start_offset,
            end: end_offset,
        });
        crate::construct::revolve_surface(&profile, straight.start, straight.axis, TAU).map_err(
            |error| {
                OpsError::new(
                    "pipe.construction",
                    format!("直线管道解析旋转失败（{}: {}）", error.code, error.message),
                )
            },
        )
    }
}

/* ───────────────────────── 圆 rail 精确构造 ───────────────────────── */

/// 直接读取 `Curve::Arc` 作为圆轨道；一般曲线交给数值检测。
fn detect_circle(
    rail: &Curve,
    domain: [f64; 2],
    probe: &[Point3],
    closed: bool,
    tolerance: f64,
    scale: f64,
) -> Option<CircularRail> {
    if let Curve::Arc(arc) = rail {
        let normal = arc.normal.normalized()?;
        let sweep = arc.end_angle - arc.start_angle;
        if !sweep.is_finite() || sweep.abs() <= 1e-12 || sweep.abs() > TAU + 1e-9 {
            return None;
        }
        let (axis, sweep) = if sweep > 0.0 {
            (normal, sweep)
        } else {
            (-normal, -sweep)
        };
        let start_point = arc.point_at(arc.start_angle);
        return Some(CircularRail {
            center: arc.center,
            axis,
            radius: arc.radius,
            sweep,
            start_point,
        });
    }
    let _ = domain;
    detect_circle_numeric(probe, closed, tolerance, scale)
}

/// 数值圆检测：共面 + Kasa 最小二乘圆 + 采样残差/绕向校验。
///
/// 只有整条采样点都落在同一圆上（`tolerance` 内）才返回 `Some`；不做“近似拟合后
/// 当圆用”的静默降级。
fn detect_circle_numeric(
    probe: &[Point3],
    closed: bool,
    tolerance: f64,
    scale: f64,
) -> Option<CircularRail> {
    if probe.len() < 5 {
        return None;
    }
    let (origin, normal, _) = crate::construct::fit_plane(probe).ok()?;
    let normal = normal.normalized()?;
    let (basis_u, basis_v) = plane_basis(normal)?;
    let projected: Vec<[f64; 2]> = probe
        .iter()
        .map(|point| {
            let relative = *point - origin;
            [relative.dot(basis_u), relative.dot(basis_v)]
        })
        .collect();
    let fit_tolerance = tolerance.max(scale * 1e-8);

    // 共面性。
    for point in probe {
        if ((*point - origin).dot(normal)).abs() > fit_tolerance {
            return None;
        }
    }

    let (center_2d, radius) = fit_circle_2d(&projected)?;
    if !radius.is_finite() || radius <= 0.0 {
        return None;
    }
    for point in &projected {
        let distance =
            ((point[0] - center_2d[0]).powi(2) + (point[1] - center_2d[1]).powi(2)).sqrt();
        if (distance - radius).abs() > fit_tolerance {
            return None;
        }
    }

    // 绕向/扫角：逐段有符号夹角之和。
    let mut total = 0.0;
    let mut previous = signed_angle(projected[0], center_2d);
    let mut first_sign = 0.0;
    for point in projected.iter().skip(1) {
        let current = signed_angle(*point, center_2d);
        let mut delta = current - previous;
        while delta > PI {
            delta -= TAU;
        }
        while delta < -PI {
            delta += TAU;
        }
        if delta.abs() > 1e-12 {
            if first_sign == 0.0 {
                first_sign = delta.signum();
            } else if delta.signum() != first_sign {
                return None; // 非单调绕圆
            }
        }
        total += delta;
        previous = current;
    }
    // 闭合点本身在 probe 首末：若首末重合，上面的循环把闭合段当成 0 增量，
    // 需要补上最后一段“从末回到首”的角度。
    if closed {
        let mut delta = signed_angle(projected[0], center_2d) - previous;
        while delta > PI {
            delta -= TAU;
        }
        while delta < -PI {
            delta += TAU;
        }
        total += delta;
        if (total.abs() - TAU).abs() > 1e-6 {
            return None;
        }
    } else if total.abs() >= TAU - 1e-9 || total.abs() <= 1e-9 {
        return None;
    }

    let (axis, sweep) = if total > 0.0 {
        (normal, total)
    } else {
        (-normal, -total)
    };
    let center = origin + basis_u * center_2d[0] + basis_v * center_2d[1];
    let start_point = *probe.first()?;
    // 起点必须落在拟合圆上（残差已检查，这里是冗余的数值防护）。
    if ((start_point - center).length() - radius).abs() > fit_tolerance.max(radius * 1e-9) {
        return None;
    }
    Some(CircularRail {
        center,
        axis,
        radius,
        sweep,
        start_point,
    })
}

fn signed_angle(point: [f64; 2], center: [f64; 2]) -> f64 {
    (point[1] - center[1]).atan2(point[0] - center[0])
}

/// Kasa 圆拟合：最小化 `Σ(x²+y² − 2cx·x − 2cy·y − c)²`；返回 `(center, radius)`。
fn fit_circle_2d(points: &[[f64; 2]]) -> Option<([f64; 2], f64)> {
    if points.len() < 3 {
        return None;
    }
    let count = points.len() as f64;
    let mut sx = 0.0;
    let mut sy = 0.0;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    let mut sxz = 0.0;
    let mut syz = 0.0;
    let mut sz = 0.0;
    for [x, y] in points {
        let z = x * x + y * y;
        sx += x;
        sy += y;
        sxx += x * x;
        syy += y * y;
        sxy += x * y;
        sxz += x * z;
        syz += y * z;
        sz += z;
    }
    // 法方程（z = a·x + b·y + c，中心 = (a/2, b/2)）：
    // [sxx sxy sx; sxy syy sy; sx sy n] [a b c]^T = [sxz syz sz]^T
    let a = [[sxx, sxy, sx], [sxy, syy, sy], [sx, sy, count]];
    let b = [sxz, syz, sz];
    let solution = solve3(a, b)?;
    let center = [solution[0] / 2.0, solution[1] / 2.0];
    let radius_squared = center[0] * center[0] + center[1] * center[1] + solution[2];
    if !radius_squared.is_finite() || radius_squared <= 0.0 {
        return None;
    }
    Some((center, radius_squared.sqrt()))
}

/// 3×3 线性方程组（部分主元高斯消去）。
fn solve3(mut matrix: [[f64; 3]; 3], mut rhs: [f64; 3]) -> Option<[f64; 3]> {
    for column in 0..3 {
        let mut pivot = column;
        for row in (column + 1)..3 {
            if matrix[row][column].abs() > matrix[pivot][column].abs() {
                pivot = row;
            }
        }
        if matrix[pivot][column].abs() <= 1e-30 {
            return None;
        }
        if pivot != column {
            matrix.swap(pivot, column);
            rhs.swap(pivot, column);
        }
        let divisor = matrix[column][column];
        for value in matrix[column].iter_mut().skip(column) {
            *value /= divisor;
        }
        rhs[column] /= divisor;
        for row in 0..3 {
            if row == column {
                continue;
            }
            let factor = matrix[row][column];
            if factor == 0.0 {
                continue;
            }
            for index in column..3 {
                matrix[row][index] -= factor * matrix[column][index];
            }
            rhs[row] -= factor * rhs[column];
        }
    }
    Some(rhs)
}

fn build_circular_pipe(
    circle: &CircularRail,
    radius: f64,
    caps: bool,
    closed_rail: bool,
    tolerance: f64,
) -> OpsResult<Brep> {
    if !circle.radius.is_finite() || circle.radius <= 0.0 {
        return Err(OpsError::new(
            "pipe.self-intersection",
            format!("检测到的圆 rail 半径非法（{}）", circle.radius),
        ));
    }
    // 弯得太急：中心线曲率半径 R 不大于管半径 r 时管道自交/自接触（喇叭环面）。
    if circle.radius <= radius + tolerance {
        return Err(OpsError::new(
            "pipe.self-intersection",
            format!(
                "管道自交：弯曲半径 {} ≤ 管半径 {}（圆截面越过曲率中心）",
                circle.radius, radius
            ),
        ));
    }
    let radial = (circle.start_point - circle.center)
        .normalized_against(circle.axis)
        .ok_or_else(|| {
            OpsError::new(
                "pipe.self-intersection",
                "圆 rail 起点径向退化（起点在轴上）",
            )
        })?;
    let sweep = if closed_rail { TAU } else { circle.sweep };
    let u_segments = arc_segments(sweep);
    // 环面的 v（小圆）方向固定用 8 段（45°），让体积/面积的 Gauss 分片充分小。
    const V_SEGMENTS: usize = 8;
    let u_arc = rational_arc_2d(sweep, u_segments)?;
    let v_arc = rational_arc_2d(TAU, V_SEGMENTS)?;
    let (surface, v_domain) = torus_surface(
        circle.center,
        circle.axis,
        radial,
        circle.radius,
        radius,
        &u_arc,
        &v_arc,
    )?;
    assemble_circular_pipe(
        &surface,
        v_domain,
        circle.center,
        circle.axis,
        radial,
        circle.radius,
        radius,
        sweep,
        closed_rail,
        caps,
        tolerance,
    )
}

/// 有理二次单位圆弧的 2D 控制点/权重/结点（`sweep` 弧度，按 ≤90° 分段）。
struct RationalArc {
    control: Vec<[f64; 2]>,
    weights: Vec<f64>,
    knots: Vec<f64>,
    segments: usize,
}

fn arc_segments(sweep: f64) -> usize {
    if !sweep.is_finite() || sweep.abs() <= 0.0 {
        return 1;
    }
    ((sweep.abs() / (FRAC_PI_2 + 1e-12)).ceil() as usize).max(1)
}

/// 单位圆/圆弧（从角度 0 开始，扫角 `sweep`）的有理二次表示；
/// 参数域归一化到 `[0,1]`。
fn rational_arc_2d(sweep: f64, segments: usize) -> OpsResult<RationalArc> {
    let segments = segments.max(1);
    let delta = sweep / segments as f64;
    if delta <= 0.0 || delta > FRAC_PI_2 + 1e-12 {
        return Err(OpsError::new(
            "pipe.construction",
            format!("圆轨道弧分段角非法（{segments} 段/整周）"),
        ));
    }
    let mut control = Vec::with_capacity(2 * segments + 1);
    let mut weights = Vec::with_capacity(2 * segments + 1);
    let point = |angle: f64| [angle.cos(), angle.sin()];
    control.push(point(0.0));
    weights.push(1.0);
    for index in 0..segments {
        let start = delta * index as f64;
        let end = start + delta;
        let middle = 0.5 * (start + end);
        let handle = [middle.cos(), middle.sin()];
        let scale = (0.5 * delta).cos();
        control.push([handle[0] / scale, handle[1] / scale]);
        weights.push(scale);
        control.push(point(end));
        weights.push(1.0);
    }
    let mut knots = Vec::with_capacity(2 * segments + 4);
    knots.extend_from_slice(&[0.0, 0.0, 0.0]);
    for index in 1..segments {
        knots.push(index as f64 / segments as f64);
        knots.push(index as f64 / segments as f64);
    }
    knots.extend_from_slice(&[1.0, 1.0, 1.0]);
    Ok(RationalArc {
        control,
        weights,
        knots,
        segments,
    })
}

/// 环面/环面扇段的**精确**有理二次 NURBS 曲面：
/// `S(u,v) = O + (R + r cos v)·radial(u) + A·r sin v`。
///
/// 控制网 `P_ij = O + (R + r·Cx_j)(Cx_i·e1 + Cy_i·e2) + A·r·Cy_j`，
/// 权重 `w_i·w_j`；两个方向都按 ≤90° 分段，因此体积/面积的 Gauss 分片在
/// 每段内是解析光滑函数。
#[allow(clippy::too_many_arguments)]
fn torus_surface(
    center: Point3,
    axis: Vec3,
    radial: Vec3,
    major_radius: f64,
    minor_radius: f64,
    u_arc: &RationalArc,
    v_arc: &RationalArc,
) -> OpsResult<(NurbsSurface, [f64; 2])> {
    let e1 = radial;
    let e2 = axis.cross(e1);
    let mut control_points = Vec::with_capacity(u_arc.control.len());
    let mut weights = Vec::with_capacity(u_arc.control.len());
    for (u_index, u_point) in u_arc.control.iter().enumerate() {
        let mut row = Vec::with_capacity(v_arc.control.len());
        let mut row_weights = Vec::with_capacity(v_arc.control.len());
        for (v_index, v_point) in v_arc.control.iter().enumerate() {
            let radial_scale = major_radius + minor_radius * v_point[0];
            let point = center
                + e1 * (u_point[0] * radial_scale)
                + e2 * (u_point[1] * radial_scale)
                + axis * (minor_radius * v_point[1]);
            row.push(point);
            row_weights.push(u_arc.weights[u_index] * v_arc.weights[v_index]);
        }
        control_points.push(row);
        weights.push(row_weights);
    }
    let degree_u = 2;
    let degree_v = 2;
    if u_arc.segments == 0 || v_arc.segments == 0 {
        return Err(OpsError::new("pipe.construction", "环面控制网分段数为 0"));
    }
    let surface = NurbsSurface {
        degree_u,
        degree_v,
        knots_u: u_arc.knots.clone(),
        knots_v: v_arc.knots.clone(),
        control_points,
        weights,
        rational: true,
        periodic_u: false,
        periodic_v: false,
    };
    Ok((surface, [0.0, 1.0]))
}

/// 用精确 NURBS 环面构造管道（开放/闭合、带/不带端盖）。
#[allow(clippy::too_many_arguments)]
fn assemble_circular_pipe(
    surface: &NurbsSurface,
    v_domain: [f64; 2],
    center: Point3,
    axis: Vec3,
    radial: Vec3,
    major_radius: f64,
    minor_radius: f64,
    sweep: f64,
    closed_rail: bool,
    caps: bool,
    tolerance: f64,
) -> OpsResult<Brep> {
    let e2 = axis.cross(radial);
    let mut builder = Builder::new();
    let surface_index = builder.add_surface(Surface::Nurbs(surface.clone()));
    let [v0, v1] = v_domain;

    let start_center = center + radial * major_radius;
    let start_circle = ArcCurve {
        reversed: false,
        center: start_center,
        radius: minor_radius,
        normal: radial.cross(axis),
        x_axis: radial,
        start_angle: 0.0,
        end_angle: TAU,
    };
    let start_point = start_center + radial * minor_radius;
    let end_radial = rotate_about_axis(radial, axis, sweep);
    let end_center = center + end_radial * major_radius;
    let end_circle = ArcCurve {
        reversed: false,
        center: end_center,
        radius: minor_radius,
        normal: end_radial.cross(axis),
        x_axis: end_radial,
        start_angle: 0.0,
        end_angle: TAU,
    };
    let end_point = end_center + end_radial * minor_radius;

    let v_start = builder.add_vertex(start_point);
    let v_end = if closed_rail {
        v_start
    } else {
        builder.add_vertex(end_point)
    };
    let profile_curve = builder.add_curve(Curve::Arc(start_circle));
    // 截面圆在 v 方向闭合：edge 起止顶点是同一个点（与 u=0/u=1 的 rail 端无关）。
    let profile_edge = builder.add_edge(profile_curve, v_start, v_start);
    let (end_profile_curve, end_profile_edge) = if closed_rail {
        (profile_curve, profile_edge)
    } else {
        let curve = builder.add_curve(Curve::Arc(end_circle.clone()));
        let edge = builder.add_edge(curve, v_end, v_end);
        (curve, edge)
    };

    // v = 0/1 边界：半径 R+r、参数 u 从 0 到 sweep 的大圆（整周时闭合）。
    let seam_curve = Curve::Arc(ArcCurve {
        reversed: false,
        center,
        radius: major_radius + minor_radius,
        normal: axis,
        x_axis: radial,
        start_angle: 0.0,
        end_angle: sweep,
    });
    let seam_index = builder.add_curve(seam_curve);
    let seam_edge = builder.add_edge(seam_index, v_start, v_end);

    let trim_a = builder.add_uv_trim([0.0, v0], [0.0, v1], profile_edge, false);
    let trim_b = builder.add_uv_trim([0.0, v1], [1.0, v1], seam_edge, false);
    let trim_c = builder.add_uv_trim([1.0, v1], [1.0, v0], end_profile_edge, true);
    let trim_d = builder.add_uv_trim([1.0, v0], [0.0, v0], seam_edge, true);
    let loop_index = builder.add_loop(LoopKind::Outer, vec![trim_a, trim_b, trim_c, trim_d]);
    let side = builder.add_face(surface_index, vec![loop_index]);
    builder.set_natural_domain(side, NaturalDomain::new([0.0, 1.0], [v0, v1]));

    if closed_rail {
        let mut brep = builder.finish();
        brep.shells.push(Shell {
            faces: vec![side],
            closed: true,
        });
        brep.flags.closed = true;
        brep.flags.solid = true;
        validate_solid(&brep, "pipe")?;
        return Ok(brep);
    }
    if !caps {
        let brep = builder.finish();
        validate_constructed(&brep, "pipe")?;
        return Ok(brep);
    }

    let cap_tolerance = tolerance.max(CONSTRUCT_TOLERANCE);
    let start_plane = PlaneSurface {
        origin: start_center,
        normal: e2,
        x_axis: radial,
    };
    let start_cap = add_planar_cap(
        &mut builder,
        start_plane,
        &Curve::Arc(ArcCurve {
            reversed: false,
            center: start_center,
            radius: minor_radius,
            normal: radial.cross(axis),
            x_axis: radial,
            start_angle: 0.0,
            end_angle: TAU,
        }),
        profile_edge,
        profile_curve,
        true,
        cap_tolerance,
    )?;
    let end_plane = PlaneSurface {
        origin: end_center,
        normal: rotate_about_axis(e2, axis, sweep),
        x_axis: end_radial,
    };
    let end_cap = add_planar_cap(
        &mut builder,
        end_plane,
        &Curve::Arc(end_circle),
        end_profile_edge,
        end_profile_curve,
        false,
        cap_tolerance,
    )?;
    let mut brep = builder.finish();
    brep.shells.push(Shell {
        faces: vec![side, start_cap, end_cap],
        closed: true,
    });
    brep.flags.closed = true;
    brep.flags.solid = true;
    validate_solid(&brep, "pipe")?;
    Ok(brep)
}

/* ───────────────────────── 采样构造（一般曲线） ───────────────────────── */

#[allow(clippy::too_many_arguments)]
fn build_sampled_pipe(
    rail: &Curve,
    domain: [f64; 2],
    radius_start: f64,
    radius_end: f64,
    options: &PipeOptions,
    closed_rail: bool,
    tolerance: f64,
    scale: f64,
) -> OpsResult<Brep> {
    let chord = (scale * 2e-4).max(tolerance);
    let (mut parameters, mut points) =
        adaptive_parameter_samples(rail, domain, chord, 0.1, 20, MAX_STATIONS * 4)?;
    if closed_rail
        && parameters.len() >= 2
        && points
            .first()
            .zip(points.last())
            .is_some_and(|(first, last)| first.distance_to(*last) <= tolerance.max(scale * 1e-9))
    {
        parameters.pop();
        points.pop();
    }
    if points.len() > MAX_STATIONS {
        let step = points.len().div_ceil(MAX_STATIONS);
        let mut kept_parameters = Vec::with_capacity(MAX_STATIONS + 1);
        let mut kept_points = Vec::with_capacity(MAX_STATIONS + 1);
        for (index, (parameter, point)) in parameters.iter().zip(points.iter()).enumerate() {
            if index % step == 0 {
                kept_parameters.push(*parameter);
                kept_points.push(*point);
            }
        }
        if let (Some(last_parameter), Some(last_point)) = (parameters.last(), points.last()) {
            if kept_parameters.last() != Some(last_parameter) {
                kept_parameters.push(*last_parameter);
                kept_points.push(*last_point);
            }
        }
        parameters = kept_parameters;
        points = kept_points;
    }
    let minimum_stations = if closed_rail { 3 } else { 2 };
    if points.len() < minimum_stations {
        return Err(OpsError::new(
            "pipe.rail-degenerate",
            format!(
                "rail 采样站不足（{} < {minimum_stations}），无法构造管道",
                points.len()
            ),
        ));
    }
    point_check(&points)?;

    let count = points.len();
    let span = domain[1] - domain[0];
    let mut tangents = Vec::with_capacity(count);
    let mut radii = Vec::with_capacity(count);
    if parameters.len() != points.len() {
        return Err(OpsError::new(
            "pipe.stations",
            "采样站参数/点位数量不一致（adaptive_polyline 返回异常）",
        ));
    }
    for parameter in &parameters {
        let tangent = unit_tangent(rail, *parameter)?;
        tangents.push(tangent);
        let fraction = ((parameter - domain[0]) / span).clamp(0.0, 1.0);
        radii.push(radius_start + (radius_end - radius_start) * fraction);
    }
    point_check(&points)?;
    let normals = build_frame_normals(&tangents, options.up)?;
    let stations: Vec<Station> = (0..count)
        .map(|index| {
            let tangent = tangents[index];
            let normal = normals[index];
            let binormal = tangent.cross(normal);
            Station {
                origin: points[index],
                tangent,
                normal,
                binormal,
                radius: radii[index],
            }
        })
        .collect();
    check_station_geometry(&stations, closed_rail, tolerance)?;
    assemble_sampled_pipe(&stations, closed_rail, options.caps, tolerance)
}

/// 直接在**原曲线参数域**上做弦高 + 切向角自适应采样。
///
/// 不能复用 `to_nurbs` + `adaptive_polyline` 的参数：Arc/Ellipse 的 NURBS 参数域
/// 与曲线自然参数域不同，混用会得到错误的切向/位置。
fn adaptive_parameter_samples(
    curve: &Curve,
    domain: [f64; 2],
    chord_tolerance: f64,
    angle_tolerance: f64,
    max_depth: usize,
    max_count: usize,
) -> OpsResult<(Vec<f64>, Vec<Point3>)> {
    let start = evaluate_any(curve, domain[0])?;
    let end = evaluate_any(curve, domain[1])?;
    let mut parameters = vec![domain[0]];
    let mut points = vec![start];
    refine_parameter_interval(
        curve,
        domain[0],
        start,
        domain[1],
        end,
        chord_tolerance.max(1e-12),
        angle_tolerance,
        0,
        max_depth,
        max_count,
        &mut parameters,
        &mut points,
    )?;
    Ok((parameters, points))
}

#[allow(clippy::too_many_arguments)]
fn refine_parameter_interval(
    curve: &Curve,
    start_parameter: f64,
    start_point: Point3,
    end_parameter: f64,
    end_point: Point3,
    chord_tolerance: f64,
    angle_tolerance: f64,
    depth: usize,
    max_depth: usize,
    max_count: usize,
    parameters: &mut Vec<f64>,
    points: &mut Vec<Point3>,
) -> OpsResult<()> {
    let middle_parameter = 0.5 * (start_parameter + end_parameter);
    let middle_point = evaluate_any(curve, middle_parameter)?;
    let chord_middle = start_point.lerp(end_point, 0.5);
    let deviation = middle_point.distance_to(chord_middle);
    let start_tangent = tangent_any(curve, start_parameter)?;
    let end_tangent = tangent_any(curve, end_parameter)?;
    let angle = match (start_tangent.normalized(), end_tangent.normalized()) {
        (Some(first), Some(second)) => angle_between(first, second),
        _ => 0.0,
    };
    let acceptable = deviation <= chord_tolerance && angle <= angle_tolerance;
    if acceptable || depth >= max_depth || points.len() >= max_count {
        parameters.push(end_parameter);
        points.push(end_point);
        return Ok(());
    }
    refine_parameter_interval(
        curve,
        start_parameter,
        start_point,
        middle_parameter,
        middle_point,
        chord_tolerance,
        angle_tolerance,
        depth + 1,
        max_depth,
        max_count,
        parameters,
        points,
    )?;
    refine_parameter_interval(
        curve,
        middle_parameter,
        middle_point,
        end_parameter,
        end_point,
        chord_tolerance,
        angle_tolerance,
        depth + 1,
        max_depth,
        max_count,
        parameters,
        points,
    )
}

/// 采样点有限性检查。
fn point_check(points: &[Point3]) -> OpsResult<()> {
    if points.iter().any(|point| !point.is_finite()) {
        return Err(OpsError::new(
            "pipe.rail-degenerate",
            "rail 采样点含非有限坐标",
        ));
    }
    Ok(())
}

/// 尖角 + 局部曲率/自交检查（闭合轨道按环回处理）。
fn check_station_geometry(
    stations: &[Station],
    closed_rail: bool,
    tolerance: f64,
) -> OpsResult<()> {
    let count = stations.len();
    if count < 2 {
        return Err(OpsError::new("pipe.stations", "管道至少需要 2 个采样站"));
    }
    let pair_count = if closed_rail { count } else { count - 1 };
    for index in 0..pair_count {
        let first = stations[index];
        let second = stations[(index + 1) % count];
        let turn = angle_between(first.tangent, second.tangent);
        if turn > MAX_TURN {
            return Err(OpsError::new(
                "pipe.sharp-corner",
                format!(
                    "rail 在站 {index} → {} 之间转折 {:.1}°（超过 {:.0}°），圆管需要 G1 曲线（不做 miter）",
                    (index + 1) % count,
                    turn.to_degrees(),
                    MAX_TURN.to_degrees()
                ),
            ));
        }
    }

    let triple_count = if closed_rail {
        count
    } else {
        count.saturating_sub(2)
    };
    for offset in 0..triple_count {
        let indices = if closed_rail {
            [
                (offset + count - 1) % count,
                offset % count,
                (offset + 1) % count,
            ]
        } else {
            [offset, offset + 1, offset + 2]
        };
        let a = stations[indices[0]].origin;
        let b = stations[indices[1]].origin;
        let c = stations[indices[2]].origin;
        let u = b - a;
        let v = c - b;
        let w = c - a;
        let cross = u.cross(v).length();
        let distances = [u.length(), v.length(), w.length()];
        if distances.iter().any(|value| *value <= tolerance) {
            continue;
        }
        if cross <= tolerance * distances[1] {
            continue; // 近似共线，曲率半径无穷
        }
        let curvature_radius = distances[0] * distances[1] * distances[2] / (2.0 * cross);
        let radius = stations[indices[1]].radius;
        if curvature_radius <= radius + tolerance {
            return Err(OpsError::new(
                "pipe.self-intersection",
                format!(
                    "管道自交：站 {offset} 处弯曲半径 {curvature_radius:.6} ≤ 管半径 {radius:.6}（圆截面越过曲率中心）"
                ),
            ));
        }
    }
    Ok(())
}

fn assemble_sampled_pipe(
    stations: &[Station],
    closed_rail: bool,
    caps: bool,
    tolerance: f64,
) -> OpsResult<Brep> {
    let circle = unit_circle_nurbs()?;
    let circle_domain = circle
        .knot_domain()
        .ok_or_else(|| OpsError::new("pipe.profile", "单位圆 NURBS 参数域非法"))?;
    let [v0, v1] = circle_domain;
    let count = stations.len();
    let rows = if closed_rail { count + 1 } else { count };

    let mut control_points: Vec<Vec<Point3>> = Vec::with_capacity(rows);
    let mut weights: Vec<Vec<f64>> = if circle.rational {
        Vec::with_capacity(rows)
    } else {
        Vec::new()
    };
    for row in 0..rows {
        let station = stations[row % count];
        let mapped: Vec<Point3> = circle
            .control_points
            .iter()
            .map(|point| {
                station.origin
                    + station.normal * (point.x * station.radius)
                    + station.binormal * (point.y * station.radius)
            })
            .collect();
        control_points.push(mapped);
        if circle.rational {
            weights.push(circle.weights.clone());
        }
    }
    let knots_u = linear_clamped_knots(rows);
    let surface = NurbsSurface {
        degree_u: 1,
        degree_v: circle.degree,
        knots_u,
        knots_v: circle.knots.clone(),
        control_points,
        weights,
        rational: circle.rational,
        periodic_u: false,
        periodic_v: false,
    };

    let mut builder = Builder::new();
    let surface_index = builder.add_surface(Surface::Nurbs(surface));
    let first = stations[0];
    let last = stations[count - 1];
    let start_point = first.origin + first.normal * first.radius;
    let end_point = last.origin + last.normal * last.radius;
    let v_start = builder.add_vertex(start_point);
    let v_end = if closed_rail {
        v_start
    } else {
        builder.add_vertex(end_point)
    };

    let start_circle = ArcCurve {
        reversed: false,
        center: first.origin,
        radius: first.radius,
        normal: first.tangent,
        x_axis: first.normal,
        start_angle: 0.0,
        end_angle: TAU,
    };
    let profile_curve = builder.add_curve(Curve::Arc(start_circle));
    // v 方向截面圆闭合：起止顶点同为截面起点。
    let profile_edge = builder.add_edge(profile_curve, v_start, v_start);

    let (end_profile_curve, end_profile_edge, end_circle) = if closed_rail {
        (profile_curve, profile_edge, None)
    } else {
        let end_circle = ArcCurve {
            reversed: false,
            center: last.origin,
            radius: last.radius,
            normal: last.tangent,
            x_axis: last.normal,
            start_angle: 0.0,
            end_angle: TAU,
        };
        let curve_index = builder.add_curve(Curve::Arc(end_circle.clone()));
        let edge = builder.add_edge(curve_index, v_end, v_end);
        (curve_index, edge, Some(end_circle))
    };

    // v = v0 的 seam 曲线：每站截面角 0 点连成的折线；闭合轨道首末同点。
    let mut seam_points: Vec<Point3> = stations
        .iter()
        .map(|station| station.origin + station.normal * station.radius)
        .collect();
    if closed_rail {
        seam_points.push(seam_points[0]);
    }
    let seam_curve = builder.add_curve(polyline_curve(seam_points, false));
    let seam_edge = builder.add_edge(seam_curve, v_start, v_end);

    let trim_a = builder.add_uv_trim([0.0, v0], [0.0, v1], profile_edge, false);
    let trim_b = builder.add_uv_trim([0.0, v1], [1.0, v1], seam_edge, false);
    let trim_c = builder.add_uv_trim([1.0, v1], [1.0, v0], end_profile_edge, true);
    let trim_d = builder.add_uv_trim([1.0, v0], [0.0, v0], seam_edge, true);
    let loop_index = builder.add_loop(LoopKind::Outer, vec![trim_a, trim_b, trim_c, trim_d]);
    let side = builder.add_face(surface_index, vec![loop_index]);
    builder.set_natural_domain(side, NaturalDomain::new([0.0, 1.0], [v0, v1]));

    if closed_rail {
        let mut brep = builder.finish();
        brep.shells.push(Shell {
            faces: vec![side],
            closed: true,
        });
        brep.flags.closed = true;
        brep.flags.solid = true;
        validate_solid(&brep, "pipe")?;
        let naked = naked_edges(&brep);
        if !naked.is_empty() {
            return Err(OpsError::new(
                "pipe.not-watertight",
                format!("闭合管道存在裸边（edge 使用次数 != 2）：{naked:?}；拒绝伪造闭合"),
            ));
        }
        return Ok(brep);
    }

    if !caps {
        let brep = builder.finish();
        validate_constructed(&brep, "pipe")?;
        return Ok(brep);
    }

    let cap_tolerance = tolerance.max(CONSTRUCT_TOLERANCE);
    let start_plane = PlaneSurface {
        origin: first.origin,
        normal: first.tangent,
        x_axis: first.normal,
    };
    let start_cap = add_planar_cap(
        &mut builder,
        start_plane,
        &Curve::Arc(ArcCurve {
            reversed: false,
            center: first.origin,
            radius: first.radius,
            normal: first.tangent,
            x_axis: first.normal,
            start_angle: 0.0,
            end_angle: TAU,
        }),
        profile_edge,
        profile_curve,
        true,
        cap_tolerance,
    )?;
    let end_circle = end_circle.expect("开放轨道一定有终点截面");
    let end_plane = PlaneSurface {
        origin: last.origin,
        normal: last.tangent,
        x_axis: last.normal,
    };
    let end_cap = add_planar_cap(
        &mut builder,
        end_plane,
        &Curve::Arc(end_circle),
        end_profile_edge,
        end_profile_curve,
        false,
        cap_tolerance,
    )?;
    let mut brep = builder.finish();
    brep.shells.push(Shell {
        faces: vec![side, start_cap, end_cap],
        closed: true,
    });
    brep.flags.closed = true;
    brep.flags.solid = true;
    validate_solid(&brep, "pipe")?;
    let naked = naked_edges(&brep);
    if !naked.is_empty() {
        return Err(OpsError::new(
            "pipe.not-watertight",
            format!("管道端盖存在裸边（edge 使用次数 != 2）：{naked:?}；拒绝伪造闭合"),
        ));
    }
    Ok(brep)
}

/// 单位圆的有理二次 NURBS（xy 平面，`[0,1]` 参数域）。
fn unit_circle_nurbs() -> OpsResult<geom_core::curve::NurbsCurve> {
    let arc = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius: 1.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    });
    Ok(to_nurbs(&arc)?)
}

/// 一次 clamped 结点向量：`[0,0, 1/(n-1), ..., (n-2)/(n-1), 1,1]`。
fn linear_clamped_knots(count: usize) -> Vec<f64> {
    let denominator = (count.saturating_sub(1)).max(1) as f64;
    let mut knots = Vec::with_capacity(count + 2);
    knots.push(0.0);
    knots.push(0.0);
    for index in 1..count.saturating_sub(1) {
        knots.push(index as f64 / denominator);
    }
    knots.push(1.0);
    knots.push(1.0);
    knots
}

/// Vec3 的辅助方法：去掉 `axis` 分量并归一化。
trait NormalizedAgainst {
    fn normalized_against(self, axis: Vec3) -> Option<Vec3>;
}

impl NormalizedAgainst for Vec3 {
    fn normalized_against(self, axis: Vec3) -> Option<Vec3> {
        (self - axis * axis.dot(self)).normalized()
    }
}

/* ───────────────────────── 模块内小测试 ───────────────────────── */

#[cfg(test)]
mod tests {
    use super::{fit_circle_2d, linear_clamped_knots, solve3};

    #[test]
    fn linear_clamped_knots_shape_and_endpoints() {
        let knots = linear_clamped_knots(4);
        assert_eq!(knots, vec![0.0, 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0, 1.0]);
        assert_eq!(linear_clamped_knots(2), vec![0.0, 0.0, 1.0, 1.0]);
    }

    #[test]
    fn circle_fit_recovers_known_circle() {
        let points: Vec<[f64; 2]> = (0..8)
            .map(|index| {
                let angle = std::f64::consts::TAU * index as f64 / 8.0;
                [3.0 + 2.0 * angle.cos(), -1.0 + 2.0 * angle.sin()]
            })
            .collect();
        let (center, radius) = fit_circle_2d(&points).expect("拟合圆");
        assert!((center[0] - 3.0).abs() < 1e-9);
        assert!((center[1] + 1.0).abs() < 1e-9);
        assert!((radius - 2.0).abs() < 1e-9);
    }

    #[test]
    fn solve3_handles_singular_and_regular_systems() {
        let matrix = [[2.0, 1.0, 0.0], [1.0, 3.0, 1.0], [0.0, 1.0, 2.0]];
        let rhs = [3.0, 4.0, 5.0];
        let solution = solve3(matrix, rhs).expect("可解");
        for row in 0..3 {
            let value = matrix[row][0] * solution[0]
                + matrix[row][1] * solution[1]
                + matrix[row][2] * solution[2];
            assert!((value - rhs[row]).abs() < 1e-12);
        }
        // 第二行 = 第一行 × 2，第三行与它们线性相关 ⇒ 奇异。
        assert!(solve3(
            [[1.0, 2.0, 3.0], [2.0, 4.0, 6.0], [1.0, 1.0, 1.0]],
            [1.0, 2.0, 0.0]
        )
        .is_none());
    }
}
