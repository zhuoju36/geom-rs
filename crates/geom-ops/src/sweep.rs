//! M5.3 高级扫掠：闭合轨道 sweep1 / 闭合截面 sweep2 / rail revolve 径向缩放
//! 与扭转 / 自交检测。
//!
//! 设计约定（纯 Rust，不依赖 `geom-mesh`，失败返回可读错误、不伪造拓扑）：
//!
//! ## sweep1：单轨扫掠
//!
//! `S(u, v) = F(u)(profile(v))`，其中 `F(u)` 是沿 rail 的**移动标架**：
//!
//! - 默认用**平行传输**（rotation-minimizing frame，最小扭转）：每站把上一站的
//!   法向绕 `T_prev × T_cur` 旋转到新的切平面，`N'` 没有沿 `T` 的扭转分量；
//! - 给出 [`SweepOptions::up`] 时改用「保持 up」模式：每站把 `up` 投影到
//!   `T(u)` 的法平面；`up` 与某个切向平行、或标架翻转时报退化错误；
//! - 标架原点在 rail 上，`T` 为 rail 切向，profile 的三维坐标先投影到
//!   `(N0, B0, T0)` 局部系，再在每个站位按 `(N(u), B(u), T(u))` 装配（刚体变换）。
//!
//! **闭合轨道**（首末点重合，[`ClosedRailPolicy::Auto`]）：
//!
//! - 末站与首站合并为同一站（点、切向、法向逐位一致），`u=0` 与 `u=1` 的
//!   profile 复用同一条 seam edge，**不复制接缝**；
//! - 平行传输绕闭合轨道一周的 holonomy 残差角按站号线性摊回整圈，使末站法向
//!   严格回到首站；`up` 模式也做同样修正（因此 `up` 只在首站附近严格保持）；
//! - 闭合 profile → 环面/闭合管**实体**：单张侧面 + 无端盖 + 闭合 shell；
//! - 开放 profile → `u` 方向闭合的管面：单张曲面、两条环形边界，`solid=false`；
//! - 闭合轨道要求 `twist = 0`、终端 `scale = 1`（否则接缝两侧 profile 不同），
//!   分别报 `sweep.closed-twist` / `sweep.closed-scale`；
//! - [`ClosedRailPolicy::Reject`] 保留 M4.4 的 `sweep.closed-rail` 错误。
//!
//! **开放轨道**：闭合 profile 输出两端平面端盖的实体；开放 profile 输出单张
//! 曲面（`solid = closed = false`）。
//!
//! 截面控制（[`SweepOptions`]）：
//!
//! - `twist`：绕轨道切向的总扭转角，第 `i` 站扭转 `twist·i/(n−1)`。`Line`/
//!   `Polyline` 轨道在有 twist 时会细分到 `stations` 站，避免把整段扭转压进
//!   一次旋转插值（那会让中途截面按 `cos(Δ/2)` 收缩）；
//! - `scale`：profile 相对轨道点（标架原点）的终端缩放，第 `i` 站
//!   `1 + (scale−1)·i/(n−1)`；截面整体绕轨道点缩放，端盖随之变换。
//!
//! 轨道参数 `u ∈ [0, 1]`；曲轨默认 48 站，`Line`/`Polyline` 轨道自动取端点/
//! 顶点参数，折线轨道因此**逐段精确**（无 twist 时）。
//!
//! ## sweep2：双轨扫掠
//!
//! profile 的「两轨贴合点」分别落到 `rail1(0)`、`rail2(0)`。第 `i` 站令
//! `d_i = normalize(B_i − A_i)`，标架 `(d_i, U_i, V_i)` 由两轨切向平均方向
//! 构造；profile 局部坐标 `(s_norm, t, w)`（沿两轨起点弦归一化）映射为
//!
//! `Q = A_i + s_norm·(B_i − A_i) + λ_i·(t·U_i + w·V_i)`，
//! `λ_i = |B_i − A_i| / |B_0 − A_0|`，即**线性插值标架 + 统一尺度**。
//!
//! - 开放 profile：两个端点就是贴合点（`sweep2.attachment`）；
//! - **闭合 profile**（M5.3）：要求曲线经过两条轨道起点（曲线上最近点距离
//!   ≤ 贴合容差，否则 `sweep2.closed-attachment`），再按两轨起点弦建立标架；
//!   输出实体：开放轨道加两个平面端盖，两条闭合轨道则无缝闭合（环面/管）；
//! - 两条轨道必须同为闭合或同为开放（`sweep2.closed-mismatch`）；闭合轨道
//!   同样共享 u seam，`ClosedRailPolicy::Reject` 报 `sweep2.closed-rail`；
//! - `up`/`twist`/`scale` 属于 sweep1 的截面控制，sweep2 显式报
//!   `sweep2.option`。
//!
//! ## rail_revolve：轨道控制轴向/径向缩放的旋转
//!
//! 为避免与 Rhino `RailRevolve` 的歧义，本实现的语义**显式定义**为：
//!
//! - profile 绕轴 `axis_origin + t·axis` 旋转；基础角度 `angle ∈ (0, 2π]`，
//!   实际扫掠角 `W = angle + twist`（`twist` 是绕轴附加旋转角）；
//! - rail 参数按其自然域线性归一化到 `f ∈ [0,1]`：第 `f` 站取
//!   `a(f) = (rail(f) − O)·axis` 与 `ρ(f) = |(rail(f) − O) − axis·a(f)|`；
//! - 轴向缩放 `k_a(f) = a(f)/a(0)`；[`RailRevolveOptions::radial_scale`] 开启时
//!   径向缩放 `k_r(f) = ρ(f)/ρ(0)`（默认关闭，保持 M4.4「只看轴向」行为）；
//! - 每站先做轴向/径向缩放，再绕轴旋转 `W·f`：
//!   `Q = O + R( axis·(k_a·(p−O)·axis) + k_r·((p−O) − axis·a), axis, W·f )`。
//!
//! **twist 的几何含义（显式说明）**：profile 位于含轴平面内，绕轴的额外旋转
//! 等价于把扫掠扇区从 `angle` 加宽/收窄到 `W`，并在更宽的角域内重新分布 rail
//! 缩放（rail 进度 `f` 对应 `W·f`）。因此 `twist` 不是独立于旋转的自由形状
//! 参数，而是「轨道缩放随扫掠角一起扭转」的角域参数；整周 `angle = 2π` 时
//! 不能再叠加 twist（接缝会重叠）。要求 `0 < angle + twist ≤ 2π`。
//!
//! 恒定 `k_a = k_r = 1` 的**整周**旋转直接输出精确 `revolution` 解析曲面
//!（圆柱/圆锥解析对拍用它）；其余情况用 NURBS 站网。profile 闭合时输出实体：
//! 整周无端盖，部分角度加两个平面端盖。整周要求 `k_a(1) = k_r(1) = 1`，否则
//! 报 `rail-revolve.seam`。
//!
//! ## 自交检测
//!
//! - **步长**：相邻采样站距离 ≤ 容差 → `sweep.degenerate-step`；
//! - **尖角**：相邻切向夹角 > 45°（闭合轨道的接缝也按同一规则）→
//!   `sweep.sharp-corner`；
//! - **曲率半径**：profile（含 `scale` 的保守放大）越过轨道曲率中心 →
//!   `sweep.self-intersection`；
//! - **轨道交叉**：轨道在（至多 128 个采样点构成的）折线上非相邻线段最近距离
//!   ≤ 容差 → `sweep.self-intersection`；sweep2 的两轨交叉另有弦方向翻转
//!   （`sweep2.flip`）与弦长退化（`sweep2.degenerate`）。
//!
//! ## 限制（显式报错/文档化，不伪造）
//!
//! - 轨道自交检测是**采样级**的：非常短的局部打结可能落在采样点之间；
//! - 站间沿 u 方向仍是**一次**插值（直纹），曲轨精度由站数控制；
//! - 闭合轨道的 `twist ≠ 0` / 终端 `scale ≠ 1` 被拒绝（接缝无法逐点重合）；
//! - `sweep2` 的闭合截面要求经过两条轨道起点；不经过时明确报贴合错误，
//!   不做隐式裁剪/投影；
//! - `rail_revolve` 的 `twist` 是角域语义（见上），不是独立扭转自由度。

use std::f64::consts::TAU;

use geom_core::brep::{Brep, LoopKind, NaturalDomain, Shell};
use geom_core::curve::{Curve, NurbsCurve};
use geom_core::math::{Point3, Vec3};
use geom_core::surface::{NurbsSurface, PlaneSurface};
use geom_core::Surface;
use geom_nurbs::{any_domain, evaluate_any, tangent_any, to_nurbs};

use crate::construct::{
    add_planar_cap, analyze_planar_profile, curve_endpoints, curve_scale, naked_edges,
    polyline_curve, sample_curve_points, validate_constructed, validate_solid, Builder,
    CONSTRUCT_TOLERANCE,
};
use crate::error::{OpsError, OpsResult};

/// 闭合轨道处理策略（M5.3）。
///
/// 闭合轨道（首末点重合）默认按「共享 seam」处理：`u=0` 与 `u=end` 的
/// profile 是同一条边，实体没有端盖，曲面不复制接缝。需要 M4.4 的显式拒绝
/// 行为时用 [`ClosedRailPolicy::Reject`]。
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ClosedRailPolicy {
    /// 自动闭合：共享 seam、无端盖，避免接缝重复或错位。
    #[default]
    Auto,
    /// 显式拒绝闭合轨道（错误码 `sweep.closed-rail` / `sweep2.closed-rail`）。
    Reject,
}

/// 单轨/双轨扫掠选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SweepOptions {
    /// 曲轨（Arc/NURBS）的站位上限；`Line`/`Polyline` 轨道自动取端点/顶点数，
    /// 不受该值影响（折线轨道逐段精确）。允许范围 `[2, 4096]`。
    pub stations: usize,
    /// 用户 up 向量；`None` 用最小扭转（平行传输）。
    pub up: Option<Vec3>,
    /// 构造/检查容差（模型单位）。
    pub tolerance: f64,
    /// 绕轨道切向的**总扭转角**（弧度）：第 `i` 站相对首站扭转
    /// `twist·i/(n−1)`，从 0 线性到 `twist`。闭合轨道要求 `twist = 0`
    /// （否则接缝两侧的 profile 不再逐点相同）。
    pub twist: f64,
    /// profile 相对轨道点（标架原点）的**终端缩放因子**：第 `i` 站缩放
    /// `1 + (scale−1)·i/(n−1)`。要求 `scale > 0`；闭合轨道要求 `scale = 1`。
    pub scale: f64,
    /// 闭合轨道策略（默认 [`ClosedRailPolicy::Auto`]）。
    pub closed: ClosedRailPolicy,
}

impl Default for SweepOptions {
    fn default() -> Self {
        Self {
            stations: 48,
            up: None,
            tolerance: CONSTRUCT_TOLERANCE,
            twist: 0.0,
            scale: 1.0,
            closed: ClosedRailPolicy::Auto,
        }
    }
}

/// 轨道旋转选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RailRevolveOptions {
    /// 曲轨（Arc/NURBS）的站位；整周会自动放宽到至少 16 站。
    pub stations: usize,
    /// 基础旋转角度（弧度），位于 `(0, 2π]`。
    pub angle: f64,
    /// 构造/检查容差（模型单位）。
    pub tolerance: f64,
    /// 是否让 rail 的**径向坐标**也参与缩放（默认 `false`，保持 M4.4 的
    /// 「rail 只控制轴向缩放」行为）。开启后 `k_r(f) = ρ(f)/ρ(0)`。
    pub radial_scale: bool,
    /// 绕轴**附加旋转角**（弧度）：实际扫掠角为 `angle + twist`。
    ///
    /// 由于 profile 位于含轴的平面内，额外绕轴旋转等价于加宽扫掠扇区（并在
    /// 更宽的角域内重新分布 rail 缩放）；这是本实现的显式语义，详见模块文档。
    /// 要求 `0 < angle + twist ≤ 2π`；`angle = 2π` 时 `twist` 必须为 0。
    pub twist: f64,
}

impl Default for RailRevolveOptions {
    fn default() -> Self {
        Self {
            stations: 48,
            angle: TAU,
            tolerance: CONSTRUCT_TOLERANCE,
            radial_scale: false,
            twist: 0.0,
        }
    }
}

/// 校验 `SweepOptions` 的通用字段（容差/站数/twist/scale/up）。
fn validate_sweep_options(options: &SweepOptions) -> OpsResult<()> {
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(OpsError::new(
            "sweep.tolerance",
            format!("扫掠容差必须是有限正数，实际 {}", options.tolerance),
        ));
    }
    if !(2..=4096).contains(&options.stations) {
        return Err(OpsError::new(
            "sweep.stations",
            format!(
                "扫掠站数必须位于 [2, 4096]，实际 {}（站数过少无法张成曲面）",
                options.stations
            ),
        ));
    }
    if !options.twist.is_finite() {
        return Err(OpsError::new(
            "sweep.twist",
            format!("扫掠扭转角必须是有限数，实际 {}", options.twist),
        ));
    }
    if !options.scale.is_finite() || options.scale <= 0.0 {
        return Err(OpsError::new(
            "sweep.scale",
            format!("扫掠缩放因子必须是有限正数，实际 {}", options.scale),
        ));
    }
    if let Some(up) = options.up {
        if !up.is_finite() || up.length() <= 0.0 {
            return Err(OpsError::new("sweep.up", "up 向量必须是有限非零向量"));
        }
    }
    Ok(())
}

/// 闭合轨道的额外选项约束：接缝两侧的 profile 必须逐点相同。
fn validate_closed_sweep_options(options: &SweepOptions) -> OpsResult<()> {
    if options.twist.abs() > 1e-12 {
        return Err(OpsError::new(
            "sweep.closed-twist",
            format!(
                "闭合轨道要求 twist = 0（实际 {} 弧度）：接缝两侧的 profile 必须逐点相同，附加扭转会破坏闭合",
                options.twist
            ),
        ));
    }
    if (options.scale - 1.0).abs() > 1e-12 {
        return Err(OpsError::new(
            "sweep.closed-scale",
            format!(
                "闭合轨道要求终端 scale = 1（实际 {}）：接缝两侧的 profile 必须逐点相同，缩放会破坏闭合",
                options.scale
            ),
        ));
    }
    Ok(())
}

/// 一条轨道上的采样站：参数 + 点 + 单位切向。
#[derive(Clone, Copy, Debug)]
struct TrackStation {
    parameter: f64,
    point: Point3,
    tangent: Vec3,
}

/// 移动标架（右手系，`binormal = tangent × normal`）。
#[derive(Clone, Copy, Debug)]
struct Frame {
    origin: Point3,
    tangent: Vec3,
    normal: Vec3,
    binormal: Vec3,
}

/* ───────────────────────── 轨道采样 ───────────────────────── */

/// 折线参与几何的点数（闭合折线含隐式闭合点）。
fn polyline_point_count(points: &[Point3], closed: bool) -> usize {
    if closed {
        match (points.first(), points.last()) {
            (Some(first), Some(last)) if first.distance_to(*last) > 0.0 => points.len() + 1,
            _ => points.len(),
        }
    } else {
        points.len()
    }
}

/// 轨道的站参数（曲线自然参数域内）。
///
/// - `Line`：`[0, 1]` 两站（直轨精确）；
/// - `Polyline`：每个顶点一站（逐段精确，含首末）；
/// - `Arc`/`Nurbs`：自然参数域内均匀 `max(stations, 2)` 站。
fn track_parameters(curve: &Curve, stations: usize) -> OpsResult<Vec<f64>> {
    let domain = any_domain(curve).ok_or_else(|| {
        OpsError::new(
            "sweep.rail-domain",
            "轨道曲线参数域非法（NURBS 结点/控制点数量不足）",
        )
    })?;
    if !domain[0].is_finite() || !domain[1].is_finite() || domain[1] <= domain[0] {
        return Err(OpsError::new(
            "sweep.rail-domain",
            format!("轨道曲线参数域必须有限且递增，实际 {domain:?}"),
        ));
    }
    let count = stations.clamp(2, 4096);
    let parameters = match curve {
        Curve::Line(_) => vec![domain[0], domain[1]],
        Curve::Polyline(polyline) => {
            let points = polyline_point_count(&polyline.points, polyline.closed);
            let segments = points.saturating_sub(1).max(1);
            (0..=segments)
                .map(|index| domain[0] + (domain[1] - domain[0]) * index as f64 / segments as f64)
                .collect()
        }
        _ => (0..count)
            .map(|index| domain[0] + (domain[1] - domain[0]) * index as f64 / (count - 1) as f64)
            .collect(),
    };
    Ok(parameters)
}

/// 需要沿 u 扭转时的站参数：
///
/// `Line` 默认只有 2 站；把整段 twist 放在 2 站之间等于对两端的旋转做线性
/// 插值（中途截面按 `cos(twist/2)` 收缩，几何错误）。因此有 twist 时把轨道
/// 细分为 `stations` 站（Polyline 逐段细分），使扭转率在每段内足够小。
fn subdivided_track_parameters(curve: &Curve, stations: usize) -> OpsResult<Vec<f64>> {
    let domain = any_domain(curve).ok_or_else(|| {
        OpsError::new(
            "sweep.rail-domain",
            "轨道曲线参数域非法（NURBS 结点/控制点数量不足）",
        )
    })?;
    if !domain[0].is_finite() || !domain[1].is_finite() || domain[1] <= domain[0] {
        return Err(OpsError::new(
            "sweep.rail-domain",
            format!("轨道曲线参数域必须有限且递增，实际 {domain:?}"),
        ));
    }
    let count = stations.clamp(2, 4096);
    let span = domain[1] - domain[0];
    let parameters = match curve {
        Curve::Polyline(polyline) => {
            let points = polyline_point_count(&polyline.points, polyline.closed);
            let segments = points.saturating_sub(1).max(1);
            let per_segment = ((count - 1) as f64 / segments as f64).ceil() as usize;
            let per_segment = per_segment.max(1);
            let total = segments * per_segment;
            (0..=total)
                .map(|index| domain[0] + span * index as f64 / total as f64)
                .collect()
        }
        _ => (0..count)
            .map(|index| domain[0] + span * index as f64 / (count - 1) as f64)
            .collect(),
    };
    Ok(parameters)
}

/// 采样轨道（点 + 单位切向）。切向退化报 `sweep.degenerate-frame`。
fn sample_track(curve: &Curve, parameters: &[f64]) -> OpsResult<Vec<TrackStation>> {
    let mut stations = Vec::with_capacity(parameters.len());
    for parameter in parameters {
        let point = evaluate_any(curve, *parameter)?;
        let tangent = tangent_any(curve, *parameter)?;
        let tangent = tangent.normalized().ok_or_else(|| {
            OpsError::new(
                "sweep.degenerate-frame",
                format!("轨道在参数 {parameter} 处切向为零（退化标架）"),
            )
        })?;
        stations.push(TrackStation {
            parameter: *parameter,
            point,
            tangent,
        });
    }
    Ok(stations)
}

/// 任意与 `tangent` 垂直的单位向量（用于初始法向）。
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

/// 由轨道站构造移动标架；`up` 为 `Some` 时保持 up，否则平行传输。
///
/// `closed_rail` 为 `true` 时轨道首末站必须已经合并为同一站（点/切向相同）；
/// 平行传输绕闭合轨道一周通常带一个 holonomy 残差角，这里把它按站号线性
/// 摊回整圈，使末站法向严格回到首站（接缝不错位）。
///
/// 检查：尖角（相邻切向夹角超过 45°）报 `sweep.sharp-corner`；up 与切向平行、
/// 或标架翻转报 `sweep.degenerate-frame`。
fn build_frames(
    stations: &[TrackStation],
    up: Option<Vec3>,
    closed_rail: bool,
) -> OpsResult<Vec<Frame>> {
    if stations.len() < 2 {
        return Err(OpsError::new(
            "sweep.rail-stations",
            "轨道至少需要 2 个采样站",
        ));
    }
    const MAX_TURN: f64 = std::f64::consts::FRAC_PI_4;
    for pair in stations.windows(2) {
        let cosine = pair[0].tangent.dot(pair[1].tangent).clamp(-1.0, 1.0);
        let turn = cosine.acos();
        if turn > MAX_TURN {
            return Err(OpsError::new(
                "sweep.sharp-corner",
                format!(
                    "轨道在参数 {} → {} 之间转折 {:.1}°（超过 {:.0}°），尖角扫掠未支持",
                    pair[0].parameter,
                    pair[1].parameter,
                    turn.to_degrees(),
                    MAX_TURN.to_degrees()
                ),
            ));
        }
    }
    let mut normals: Vec<Vec3> = Vec::with_capacity(stations.len());
    match up {
        Some(up) => {
            if !up.is_finite() || up.length() <= 0.0 {
                return Err(OpsError::new("sweep.up", "up 向量必须是有限非零向量"));
            }
            for station in stations {
                let projected = up - station.tangent * station.tangent.dot(up);
                let normal = projected.normalized().ok_or_else(|| {
                    OpsError::new(
                        "sweep.degenerate-frame",
                        format!(
                            "up 向量在参数 {} 处与轨道切向平行，无法确定法向",
                            station.parameter
                        ),
                    )
                })?;
                normals.push(normal);
            }
            for pair in normals.windows(2) {
                if pair[0].dot(pair[1]) < 0.0 {
                    return Err(OpsError::new(
                        "sweep.degenerate-frame",
                        "up 模式下标架翻转（轨道转向超过 90°），请改用平行传输",
                    ));
                }
            }
        }
        None => {
            let mut normal = arbitrary_perpendicular(stations[0].tangent);
            normals.push(normal);
            for pair in stations.windows(2) {
                let cross = pair[0].tangent.cross(pair[1].tangent);
                let sine = cross.length();
                if sine > 1e-12 {
                    let axis = cross / sine;
                    let cosine = pair[0].tangent.dot(pair[1].tangent).clamp(-1.0, 1.0);
                    normal = rotate_about_axis(normal, axis, cosine.acos());
                }
                let projected = normal - pair[1].tangent * pair[1].tangent.dot(normal);
                normal = projected.normalized().ok_or_else(|| {
                    OpsError::new(
                        "sweep.degenerate-frame",
                        format!("平行传输在参数 {} 处退化", pair[1].parameter),
                    )
                })?;
                if normals
                    .last()
                    .is_some_and(|previous| previous.dot(normal) < 0.0)
                {
                    return Err(OpsError::new(
                        "sweep.degenerate-frame",
                        "平行传输标架翻转，轨道可能退化",
                    ));
                }
                normals.push(normal);
            }
        }
    }
    let mut frames = Vec::with_capacity(stations.len());
    for (station, normal) in stations.iter().zip(normals) {
        let binormal = station.tangent.cross(normal);
        if binormal.length() <= 0.0 || !binormal.is_finite() {
            return Err(OpsError::new(
                "sweep.degenerate-frame",
                format!("参数 {} 处标架退化", station.parameter),
            ));
        }
        frames.push(Frame {
            origin: station.point,
            tangent: station.tangent,
            normal,
            binormal,
        });
    }
    if closed_rail {
        close_frame_holonomy(&mut frames);
    }
    Ok(frames)
}

/// 闭合轨道接缝的标架闭合：把平行传输的 holonomy 残差角线性摊回整圈。
///
/// 残差角 `α` 定义为「首站法向绕首站切向转到末站法向的角度」；第 `i` 站把
/// 法向绕自身切向转 `−α·i/(n−1)`，于是末站法向严格等于首站法向。`up` 模式下
/// 也会做同样修正（否则非平面闭合轨道的接缝会错位），因此 `up` 只在首站附近
/// 严格保持。
fn close_frame_holonomy(frames: &mut [Frame]) {
    let count = frames.len();
    if count < 2 {
        return;
    }
    let first = frames[0];
    let last = frames[count - 1];
    let signed = first
        .tangent
        .dot(first.normal.cross(last.normal))
        .atan2(first.normal.dot(last.normal));
    if signed.abs() > 1e-12 {
        for (index, frame) in frames.iter_mut().enumerate() {
            let fraction = index as f64 / (count - 1) as f64;
            let corrected = rotate_about_axis(frame.normal, frame.tangent, -signed * fraction);
            if let Some(normal) = corrected.normalized() {
                frame.normal = normal;
                frame.binormal = frame.tangent.cross(frame.normal);
            }
        }
    }
    // 首末站已经合并为同一站，强制逐位一致，避免浮点残差留下微小接缝。
    let first_normal = frames[0].normal;
    let first_binormal = frames[0].binormal;
    if let Some(last) = frames.last_mut() {
        last.normal = first_normal;
        last.binormal = first_binormal;
    }
}

/// 把轨道采样站的首末站合并成同一站（闭合轨道）。
///
/// Polyline 轨道在末参数处给的是「闭合段方向」的切向；闭合轨道的站约定与
/// 内部顶点一致：站点的切向取**离开该顶点**的方向，因此末站切向取首站切向。
fn close_track_seam(stations: &mut [TrackStation]) {
    let first = stations[0];
    if let Some(last) = stations.last_mut() {
        last.point = first.point;
        last.tangent = first.tangent;
    }
}

/// 检查采样站之间的步长：两个不同参数落到同一位置（或步长小于容差）时，
/// 扫掠面会退化成环/翻转，显式报 `sweep.degenerate-step`。
fn check_station_steps(stations: &[TrackStation], tolerance: f64) -> OpsResult<()> {
    for pair in stations.windows(2) {
        let step = pair[0].point.distance_to(pair[1].point);
        if !step.is_finite() || step <= tolerance {
            return Err(OpsError::new(
                "sweep.degenerate-step",
                format!(
                    "轨道在参数 {} → {} 之间步长 {step} 不超过容差 {tolerance}（采样过密或曲线退化）",
                    pair[0].parameter, pair[1].parameter
                ),
            ));
        }
    }
    Ok(())
}

/// 轨道自交检查：在（最多 128 个）采样点构成的折线上检查非相邻线段是否相交。
///
/// 3D 线段间最近距离小于 `tolerance` 视为轨道交叉。采样上限保证 O(n²) 检查
/// 的开销可忽略；非常短的局部打结可能落在采样之间，这是显式限制。
fn check_rail_self_intersection(curve: &Curve, scale: f64, tolerance: f64) -> OpsResult<()> {
    let domain = any_domain(curve).ok_or_else(|| {
        OpsError::new(
            "sweep.rail-domain",
            "轨道曲线参数域非法（NURBS 结点/控制点数量不足）",
        )
    })?;
    const MAX_SAMPLES: usize = 128;
    let mut points: Vec<Point3> = match curve {
        Curve::Line(_) => return Ok(()),
        Curve::Polyline(polyline) => crate::construct::polyline_points(polyline),
        _ => {
            let count = MAX_SAMPLES;
            let mut samples = Vec::with_capacity(count);
            for index in 0..count {
                let parameter =
                    domain[0] + (domain[1] - domain[0]) * index as f64 / (count - 1) as f64;
                samples.push(evaluate_any(curve, parameter)?);
            }
            samples
        }
    };
    if points.len() > MAX_SAMPLES {
        // 折线顶点太多时按参数等距抽稀，控制 O(n²) 成本。
        let step = (points.len() - 1) as f64 / (MAX_SAMPLES - 1) as f64;
        points = (0..MAX_SAMPLES)
            .map(|index| points[((index as f64 * step).round() as usize).min(points.len() - 1)])
            .collect();
    }
    if points.len() < 4 {
        return Ok(());
    }
    let closed = points.first().is_some_and(|first| {
        points
            .last()
            .is_some_and(|last| first.distance_to(*last) <= scale * 1e-9)
    });
    let mut vertices = points.clone();
    if closed {
        vertices.pop();
    }
    let count = vertices.len();
    let segment_count = if closed { count } else { count - 1 };
    if segment_count < 3 {
        return Ok(());
    }
    let threshold = tolerance.max(scale * 1e-6);
    for first in 0..segment_count {
        let a0 = vertices[first];
        let a1 = vertices[(first + 1) % count];
        for second in (first + 1)..segment_count {
            let adjacent =
                second == first + 1 || (closed && first == 0 && second == segment_count - 1);
            if adjacent {
                continue;
            }
            let b0 = vertices[second];
            let b1 = vertices[(second + 1) % count];
            if segment_segment_distance(a0, a1, b0, b1) <= threshold {
                return Err(OpsError::new(
                    "sweep.self-intersection",
                    format!(
                        "轨道自交（线段 {first} 与 {second} 的最近距离不超过容差 {threshold}），扫掠面会自交"
                    ),
                ));
            }
        }
    }
    Ok(())
}

/// 两条 3D 线段的最近距离（Real-Time Collision Detection 的 clamp 版本）。
fn segment_segment_distance(p1: Point3, p2: Point3, q1: Point3, q2: Point3) -> f64 {
    const EPSILON: f64 = 1e-30;
    let d1 = p2 - p1;
    let d2 = q2 - q1;
    let r = p1 - q1;
    let a = d1.dot(d1);
    let e = d2.dot(d2);
    let f = d2.dot(r);
    let (s, t);
    if a <= EPSILON && e <= EPSILON {
        return p1.distance_to(q1);
    }
    if a <= EPSILON {
        s = 0.0;
        t = (f / e).clamp(0.0, 1.0);
    } else {
        let c = d1.dot(r);
        if e <= EPSILON {
            t = 0.0;
            s = (-c / a).clamp(0.0, 1.0);
        } else {
            let b = d1.dot(d2);
            let denominator = a * e - b * b;
            let mut candidate_s = if denominator != 0.0 {
                ((b * f - c * e) / denominator).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let mut candidate_t = (b * candidate_s + f) / e;
            if candidate_t < 0.0 {
                candidate_t = 0.0;
                candidate_s = (-c / a).clamp(0.0, 1.0);
            } else if candidate_t > 1.0 {
                candidate_t = 1.0;
                candidate_s = ((b - c) / a).clamp(0.0, 1.0);
            }
            s = candidate_s;
            t = candidate_t;
        }
    }
    let closest_a = p1 + d1 * s;
    let closest_b = q1 + d2 * t;
    closest_a.distance_to(closest_b)
}

/// 把 `twist` 按站号线性加到标架上：第 `i` 站绕自身切向扭转
/// `twist·i/(n−1)`。
fn apply_frame_twist(frames: &mut [Frame], twist: f64) {
    if twist.abs() <= 0.0 || frames.len() < 2 {
        return;
    }
    let count = frames.len();
    for (index, frame) in frames.iter_mut().enumerate() {
        let fraction = index as f64 / (count - 1) as f64;
        let corrected = rotate_about_axis(frame.normal, frame.tangent, twist * fraction);
        if let Some(normal) = corrected.normalized() {
            frame.normal = normal;
            frame.binormal = frame.tangent.cross(frame.normal);
        }
    }
}

/* ───────────────────────── 仿射变换 ───────────────────────── */

/// 仿射映射：`Q = translation + columns[0]·p.x + columns[1]·p.y + columns[2]·p.z`。
#[derive(Clone, Copy, Debug)]
struct Affine {
    translation: Vec3,
    columns: [Vec3; 3],
}

impl Affine {
    const IDENTITY: Self = Self {
        translation: Vec3::ZERO,
        columns: [Vec3::X, Vec3::Y, Vec3::Z],
    };

    fn apply(&self, point: Point3) -> Point3 {
        let value = self.translation
            + self.columns[0] * point.x
            + self.columns[1] * point.y
            + self.columns[2] * point.z;
        Point3::new(value.x, value.y, value.z)
    }

    /// 刚体映射：`Q = target.origin + N·((p − base.origin)·N0) + B·(...) + T·(...)`。
    fn from_frames(base: &Frame, target: &Frame) -> Self {
        let sources = [base.normal, base.binormal, base.tangent];
        let targets = [target.normal, target.binormal, target.tangent];
        let column = |pick: fn(&Vec3) -> f64| {
            let mut value = Vec3::ZERO;
            for (source, target) in sources.iter().zip(targets) {
                value += target * pick(source);
            }
            value
        };
        let columns = [
            column(|vector| vector.x),
            column(|vector| vector.y),
            column(|vector| vector.z),
        ];
        let image = Affine {
            translation: Vec3::ZERO,
            columns,
        }
        .apply(base.origin);
        Self {
            translation: target.origin.to_vec3() - image.to_vec3(),
            columns,
        }
    }

    /// 绕 `origin` 做均匀缩放：`Q' = origin + factor·(Q − origin)`。
    ///
    /// 标架变换保证 `Q(rail_point) = rail_point`，因此只缩放线性部分、保留
    /// 平移即可；截面被整体放大/缩小，不会漂离轨道。
    fn scaled_about(&self, origin: Point3, factor: f64) -> Self {
        Self {
            translation: origin.to_vec3() * (1.0 - factor) + self.translation * factor,
            columns: [
                self.columns[0] * factor,
                self.columns[1] * factor,
                self.columns[2] * factor,
            ],
        }
    }
}

/// 把终端 `scale` 按站号线性施加到每个标架变换上（绕轨道点缩放）。
fn apply_transform_scale(transforms: &mut [Affine], frames: &[Frame], scale: f64) {
    if frames.len() < 2 || (scale - 1.0).abs() <= 0.0 {
        return;
    }
    let count = frames.len();
    for index in 1..count {
        let factor = 1.0 + (scale - 1.0) * index as f64 / (count - 1) as f64;
        transforms[index] = transforms[index].scaled_about(frames[index].origin, factor);
    }
}

fn transform_nurbs(curve: &NurbsCurve, transform: &Affine) -> NurbsCurve {
    NurbsCurve {
        reversed: curve.reversed,
        degree: curve.degree,
        knots: curve.knots.clone(),
        control_points: curve
            .control_points
            .iter()
            .map(|point| transform.apply(*point))
            .collect(),
        weights: curve.weights.clone(),
        rational: curve.rational,
        closed: curve.closed,
        periodic: curve.periodic,
    }
}

fn transform_curve(curve: &Curve, transform: &Affine) -> OpsResult<Curve> {
    Ok(Curve::Nurbs(transform_nurbs(&to_nurbs(curve)?, transform)))
}

/// 变换一个平面（三点定基，轴向缩放等仿射变换下仍给出正确法向）。
fn transform_plane(plane: &PlaneSurface, transform: &Affine) -> OpsResult<PlaneSurface> {
    let origin = transform.apply(plane.origin);
    let along_x = transform.apply(plane.origin + plane.x_axis);
    let along_y = transform.apply(plane.origin + plane.y_axis());
    let x_axis = (along_x - origin).normalized().ok_or_else(|| {
        OpsError::new(
            "sweep.cap-plane",
            "端盖平面的 x 轴在标架变换后退化（profile 平面被压扁）",
        )
    })?;
    let normal = x_axis.cross(along_y - origin).normalized().ok_or_else(|| {
        OpsError::new(
            "sweep.cap-plane",
            "端盖平面在标架变换后法向退化（profile 平面被压扁）",
        )
    })?;
    Ok(PlaneSurface {
        origin,
        normal,
        x_axis,
    })
}

/* ───────────────────────── 扫掠曲面/装配 ───────────────────────── */

/// 沿站位的仿射变换生成张量积 NURBS 曲面（u 一次 / v 继承 profile）。
fn swept_surface(
    profile: &NurbsCurve,
    transforms: &[Affine],
    u_span: f64,
) -> OpsResult<NurbsSurface> {
    if transforms.len() < 2 {
        return Err(OpsError::new("sweep.stations", "扫掠至少需要 2 个站位"));
    }
    if !u_span.is_finite() || u_span <= 0.0 {
        return Err(OpsError::new(
            "sweep.span",
            format!("扫掠参数跨度必须是有限正数，实际 {u_span}"),
        ));
    }
    let rows = transforms.len();
    let columns = profile.control_points.len();
    if columns < profile.degree + 1 || columns == 0 {
        return Err(OpsError::new(
            "sweep.profile",
            "profile 的 NURBS 控制点数不足（曲线结构非法）",
        ));
    }
    let control_points: Vec<Vec<Point3>> = transforms
        .iter()
        .map(|transform| {
            profile
                .control_points
                .iter()
                .map(|point| transform.apply(*point))
                .collect()
        })
        .collect();
    let mut knots_u = Vec::with_capacity(rows + 2);
    knots_u.push(0.0);
    knots_u.push(0.0);
    for index in 1..rows - 1 {
        knots_u.push(u_span * index as f64 / (rows - 1) as f64);
    }
    knots_u.push(u_span);
    knots_u.push(u_span);
    let (weights, rational) = if profile.rational {
        (
            (0..rows)
                .map(|_| profile.weights.clone())
                .collect::<Vec<_>>(),
            true,
        )
    } else {
        (Vec::new(), false)
    };
    Ok(NurbsSurface {
        degree_u: 1,
        degree_v: profile.degree,
        knots_u,
        knots_v: profile.knots.clone(),
        control_points,
        weights,
        rational,
        periodic_u: false,
        periodic_v: false,
    })
}

fn v_domain_of(profile_nurbs: &NurbsCurve) -> OpsResult<[f64; 2]> {
    profile_nurbs
        .knot_domain()
        .ok_or_else(|| OpsError::new("sweep.profile", "profile NURBS 参数域非法"))
}

/// 闭合环的点列：末站已与首站合并时去掉重复的尾点，再交给 `Polyline::closed`。
fn closed_loop_points(points: &[Point3]) -> OpsResult<Vec<Point3>> {
    if points.len() < 2 {
        return Err(OpsError::new(
            "sweep.stations",
            "闭合轨道至少需要 2 个站位才能构成闭合边界",
        ));
    }
    let mut loop_points = points.to_vec();
    if loop_points.len() > 1 && loop_points[0] == *loop_points.last().unwrap() {
        loop_points.pop();
    }
    if loop_points.len() < 2 {
        return Err(OpsError::new(
            "sweep.stations",
            "闭合轨道的首末站退化，无法构成闭合边界",
        ));
    }
    Ok(loop_points)
}

/// 扫掠装配输入。
struct SweepAssembly<'a> {
    profile: &'a Curve,
    profile_nurbs: &'a NurbsCurve,
    /// 每站的仿射变换（与 u 参数对应）。
    transforms: Vec<Affine>,
    /// u 参数跨度（sweep 为 1，rail_revolve 为 angle）。
    u_span: f64,
    /// 每站的 profile 起点/终点（三维）。
    start_points: Vec<Point3>,
    end_points: Vec<Point3>,
    closed: bool,
    /// 是否输出实体（整周旋转的实体没有端盖，因此不能只看 `cap_planes`）。
    solid: bool,
    /// 整周旋转：u=u_span 的 profile 与 u=0 的 profile 是同一条 seam edge。
    seam_identical: bool,
    /// 立面曲面的覆盖（`rail_revolve` 在轴向缩放恒为 1 时直接用精确的
    /// `revolution` 解析曲面；其余情况用 NURBS 站网）。
    surface_override: Option<Surface>,
    /// 立面 v 参数域（覆盖曲面用 profile 自身域，NURBS 站网用其结点域）。
    v_domain: [f64; 2],
    /// 端盖平面（`None` 表示无端盖；例如整周旋转）。
    cap_planes: Option<(PlaneSurface, PlaneSurface)>,
}

/// 装配扫掠曲面/实体（sweep1/sweep2/rail_revolve 共用）。
fn assemble_sweep(mut builder: Builder, assembly: &SweepAssembly<'_>) -> OpsResult<Brep> {
    let u_span = assembly.u_span;
    let surface = match &assembly.surface_override {
        Some(surface) => surface.clone(),
        None => Surface::Nurbs(swept_surface(
            assembly.profile_nurbs,
            &assembly.transforms,
            u_span,
        )?),
    };
    let surface_index = builder.add_surface(surface);

    // 侧面的 v 方向参数域：NURBS 站网用 profile 的 NURBS 结点域（Arc 的 NURBS
    // 域不等于角度域），解析覆盖曲面用 profile 自身域。trim/自然域必须与之一致，
    // 否则面积/体积会在错误区间积分。
    let [v0, v1] = assembly.v_domain;
    let (profile_start, profile_end) = curve_endpoints(assembly.profile)?;
    let closed = assembly.closed;
    let start_last = *assembly
        .start_points
        .last()
        .ok_or_else(|| OpsError::new("sweep.stations", "扫掠缺少站位"))?;
    let end_last = *assembly
        .end_points
        .last()
        .ok_or_else(|| OpsError::new("sweep.stations", "扫掠缺少站位"))?;

    let v_profile_start = builder.add_vertex(profile_start);
    let v_profile_end = if closed {
        v_profile_start
    } else {
        builder.add_vertex(profile_end)
    };
    // 整周时末站与首站是同一批点：复用顶点，避免拓扑上出现重复 seam。
    let (v_start_last, v_end_last) = if assembly.seam_identical {
        (v_profile_start, v_profile_end)
    } else {
        let start = builder.add_vertex(start_last);
        let end = if closed {
            start
        } else {
            builder.add_vertex(end_last)
        };
        (start, end)
    };

    let profile_curve = builder.add_curve(assembly.profile.clone());
    let last_transform = *assembly
        .transforms
        .last()
        .ok_or_else(|| OpsError::new("sweep.stations", "扫掠缺少站位"))?;
    let end_curve = transform_curve(assembly.profile, &last_transform)?;
    let (end_profile_curve, end_profile_edge) = if assembly.seam_identical {
        (profile_curve, None)
    } else {
        let index = builder.add_curve(end_curve.clone());
        let edge = builder.add_edge(index, v_start_last, v_end_last);
        (index, Some(edge))
    };
    let profile_edge = builder.add_edge(profile_curve, v_profile_start, v_profile_end);
    let end_profile_edge = end_profile_edge.unwrap_or(profile_edge);

    // 轨道在 u 方向闭合时，v=v0/v1 两条边界是封闭环（profile 起点/终点绕轨道
    // 一圈的轨迹）；它们各自复用成一条闭合 edge，并且 u=0/u=span 的 profile
    // 边界合并为同一条 seam edge，因此单张面就能组成无裸边的环面/管壳。
    let (seam_start_edge, seam_end_edge) = if assembly.seam_identical {
        let start_loop = closed_loop_points(&assembly.start_points)?;
        let start_curve = builder.add_curve(polyline_curve(start_loop, true));
        let start_edge = builder.add_edge(start_curve, v_profile_start, v_profile_start);
        let end_edge = if closed {
            // 闭合 profile：v0/v1 是同一条曲线，两个 trim 复用同一条闭合 edge。
            start_edge
        } else {
            let end_loop = closed_loop_points(&assembly.end_points)?;
            let end_curve = builder.add_curve(polyline_curve(end_loop, true));
            builder.add_edge(end_curve, v_profile_end, v_profile_end)
        };
        (start_edge, end_edge)
    } else {
        let start_curve = builder.add_curve(polyline_curve(assembly.start_points.clone(), false));
        let start_edge = builder.add_edge(start_curve, v_profile_start, v_start_last);
        let end_edge = if closed {
            // 开放轨道 + 闭合 profile：v0/v1 的轨迹几何重合，复用同一条 seam。
            start_edge
        } else {
            let curve = builder.add_curve(polyline_curve(assembly.end_points.clone(), false));
            builder.add_edge(curve, v_profile_end, v_end_last)
        };
        (start_edge, end_edge)
    };

    let trim_a = builder.add_uv_trim([0.0, v0], [0.0, v1], profile_edge, false);
    let trim_b = builder.add_uv_trim([0.0, v1], [u_span, v1], seam_end_edge, false);
    let trim_c = builder.add_uv_trim([u_span, v1], [u_span, v0], end_profile_edge, true);
    let trim_d = builder.add_uv_trim([u_span, v0], [0.0, v0], seam_start_edge, true);
    let loop_index = builder.add_loop(LoopKind::Outer, vec![trim_a, trim_b, trim_c, trim_d]);
    let side = builder.add_face(surface_index, vec![loop_index]);
    builder.set_natural_domain(side, NaturalDomain::new([0.0, u_span], [v0, v1]));

    if assembly.solid {
        if !closed {
            return Err(OpsError::new(
                "sweep.open-profile",
                "扫掠实体要求 profile 闭合（开放 profile 只生成曲面）",
            ));
        }
        let mut faces = vec![side];
        if let Some((cap_start_plane, cap_end_plane)) = &assembly.cap_planes {
            faces.push(add_planar_cap(
                &mut builder,
                cap_start_plane.clone(),
                assembly.profile,
                profile_edge,
                profile_curve,
                true,
                CONSTRUCT_TOLERANCE,
            )?);
            faces.push(add_planar_cap(
                &mut builder,
                cap_end_plane.clone(),
                &end_curve,
                end_profile_edge,
                end_profile_curve,
                false,
                CONSTRUCT_TOLERANCE,
            )?);
        }
        let mut brep = builder.finish();
        brep.shells.push(Shell {
            faces,
            closed: true,
        });
        brep.flags.closed = true;
        brep.flags.solid = true;
        validate_solid(&brep, "sweep")?;
        Ok(brep)
    } else {
        let brep = builder.finish();
        validate_constructed(&brep, "sweep")?;
        Ok(brep)
    }
}

/* ───────────────────────── 局部折叠检查 ───────────────────────── */

/// 局部折叠检查：profile 越过轨道曲率中心时扫掠面自交。
///
/// `profile_scale` 是 `SweepOptions::scale` 的保守上界（线性缩放取两端最大
/// 值）；缩放会让截面更容易越过曲率中心，因此必须一起检查。
fn check_sweep_fold(
    profile_points: &[Point3],
    frames: &[Frame],
    scale: f64,
    profile_scale: f64,
) -> OpsResult<()> {
    if frames.len() < 3 {
        return Ok(());
    }
    let base = frames[0];
    let mut local = Vec::with_capacity(profile_points.len());
    for point in profile_points {
        let relative = *point - base.origin;
        local.push((
            relative.dot(base.normal) * profile_scale,
            relative.dot(base.binormal) * profile_scale,
            relative.dot(base.tangent) * profile_scale,
        ));
    }
    let tolerance = scale * 1e-9;
    for index in 1..frames.len() - 1 {
        let previous = frames[index - 1];
        let next = frames[index + 1];
        let chord = next.origin - previous.origin;
        let chord_length = chord.length();
        if chord_length <= tolerance {
            continue;
        }
        let turn = next.tangent - previous.tangent;
        let curvature = turn.length() / chord_length;
        if curvature <= 1.0 / (scale * 1e6) {
            continue;
        }
        let Some(direction) = turn.normalized() else {
            continue;
        };
        let radius = 1.0 / curvature;
        let frame = frames[index];
        for (a, b, c) in &local {
            let point = frame.origin + frame.normal * *a + frame.binormal * *b + frame.tangent * *c;
            let extent = (point - frame.origin).dot(direction);
            if extent >= radius - tolerance {
                return Err(OpsError::new(
                    "sweep.self-intersection",
                    format!(
                        "profile 越过轨道曲率中心（站位 {index}：偏移 {extent:.6} ≥ 曲率半径 {radius:.6}），扫掠面会自交"
                    ),
                ));
            }
        }
    }
    Ok(())
}

fn combined_scale(profile: &Curve, rail: &Curve) -> OpsResult<f64> {
    Ok(curve_scale(profile)?.max(curve_scale(rail)?))
}

/* ───────────────────────── sweep1 ───────────────────────── */

/// 单轨扫掠：闭合 profile → 实体；开放 profile → 曲面。
///
/// 轨道沿 rail 切向 + 平行传输（最小扭转）或用户 up；profile 每站按标架刚体
/// 变换。闭合轨道默认共享 seam（环面/管），`ClosedRailPolicy::Reject` 时仍
/// 返回 M4.4 的 `sweep.closed-rail`。尖角、切向退化、标架退化、步长退化、
/// 轨道自交、局部折叠都会返回可读错误。
pub fn sweep1(profile: &Curve, rail: &Curve, options: &SweepOptions) -> OpsResult<Brep> {
    validate_sweep_options(options)?;
    let scale = combined_scale(profile, rail)?;
    let tolerance = options.tolerance.max(scale * 1e-9);
    let (profile_start, profile_end) = curve_endpoints(profile)?;
    let closed = profile_start.distance_to(profile_end) <= scale * 1e-9;
    let analysis = if closed {
        let analysis = analyze_planar_profile(profile, None, tolerance)?;
        if analysis.self_intersects {
            return Err(OpsError::new(
                "profile.self-intersection",
                "profile 在平面内自交，无法生成合法扫掠实体",
            ));
        }
        if analysis.signed_area.abs() <= scale * scale * 1e-12 {
            return Err(OpsError::new(
                "profile.degenerate",
                "profile 围成的面积为零（退化轮廓），无法生成扫掠实体",
            ));
        }
        Some(analysis)
    } else {
        None
    };
    let rail_parameters = if options.twist.abs() > 0.0 {
        subdivided_track_parameters(rail, options.stations)?
    } else {
        track_parameters(rail, options.stations)?
    };
    let mut stations = sample_track(rail, &rail_parameters)?;
    check_station_steps(&stations, tolerance)?;
    check_rail_self_intersection(rail, scale, tolerance)?;
    let closed_rail = stations[0]
        .point
        .distance_to(stations[stations.len() - 1].point)
        <= scale * 1e-9;
    if closed_rail {
        if options.closed == ClosedRailPolicy::Reject {
            return Err(OpsError::new(
                "sweep.closed-rail",
                "闭合轨道被 ClosedRailPolicy::Reject 显式拒绝；请拆分轨道或改用 ClosedRailPolicy::Auto",
            ));
        }
        validate_closed_sweep_options(options)?;
        close_track_seam(&mut stations);
    }
    let mut frames = build_frames(&stations, options.up, closed_rail)?;
    apply_frame_twist(&mut frames, options.twist);
    let profile_points = sample_curve_points(profile, (scale * 1e-4).max(1e-9))?;
    let profile_scale = options.scale.max(1.0);
    check_sweep_fold(&profile_points, &frames, scale, profile_scale)?;

    let base = frames[0];
    let mut transforms: Vec<Affine> = frames
        .iter()
        .map(|frame| Affine::from_frames(&base, frame))
        .collect();
    apply_transform_scale(&mut transforms, &frames, options.scale);
    if closed_rail {
        // 闭合轨道：末站与首站是同一站，变换必须逐位一致，接缝才是同一条边缘。
        *transforms.last_mut().unwrap() = Affine::IDENTITY;
    }
    let start_points: Vec<Point3> = transforms
        .iter()
        .map(|transform| transform.apply(profile_start))
        .collect();
    let end_points: Vec<Point3> = transforms
        .iter()
        .map(|transform| transform.apply(profile_end))
        .collect();
    // 闭合轨道没有「两端」：要么无缝闭合（闭合 profile），要么是闭合管面
    // （开放 profile），都不加平面端盖。
    let cap_planes = if closed_rail {
        None
    } else {
        match &analysis {
            Some(analysis) => {
                let start_plane = PlaneSurface {
                    origin: analysis.origin,
                    normal: analysis.normal,
                    x_axis: analysis.x_axis,
                };
                let end_plane = transform_plane(&start_plane, transforms.last().unwrap())?;
                Some((start_plane, end_plane))
            }
            None => None,
        }
    };
    let profile_nurbs = to_nurbs(profile)?;
    let assembly = SweepAssembly {
        profile,
        profile_nurbs: &profile_nurbs,
        transforms,
        u_span: 1.0,
        start_points,
        end_points,
        closed,
        solid: closed,
        seam_identical: closed_rail,
        surface_override: None,
        v_domain: v_domain_of(&profile_nurbs)?,
        cap_planes,
    };
    let brep = assemble_sweep(Builder::new(), &assembly)?;
    if closed {
        let naked = naked_edges(&brep);
        if naked.is_empty() {
            Ok(brep)
        } else {
            Err(OpsError::new(
                "sweep.not-watertight",
                format!("扫掠实体存在裸边（edge 使用次数 != 2）：{naked:?}；拒绝伪造闭合"),
            ))
        }
    } else {
        Ok(brep)
    }
}

/* ───────────────────────── sweep2 ───────────────────────── */

/// 双轨扫掠：profile 的「两轨贴合点」分别落到两条轨道上，线性插值标架 +
/// 统一尺度。
///
/// 开放 profile 的两个端点就是贴合点；闭合 profile 要求曲线经过两条轨道的
/// 起点（最近点距离 ≤ 贴合容差，否则报 `sweep2.closed-attachment`），再按
/// 两轨起点弦建立标架。闭合 profile 输出实体：开放轨道加两个平面端盖，
/// 两条闭合轨道则无缝闭合（环面/管，无端盖）。两条轨道必须同为闭合或同为
/// 开放（否则 `sweep2.closed-mismatch`）。`up`/`twist`/`scale` 属于 sweep1
/// 的截面控制，双轨扫掠显式报 `sweep2.option`。
pub fn sweep2(
    profile: &Curve,
    rail1: &Curve,
    rail2: &Curve,
    options: &SweepOptions,
) -> OpsResult<Brep> {
    validate_sweep_options(options)?;
    if options.up.is_some() {
        return Err(OpsError::new(
            "sweep2.option",
            "双轨扫掠的截面朝向由两条轨道决定，不支持 up；up 仅用于 sweep1",
        ));
    }
    if options.twist.abs() > 1e-12 {
        return Err(OpsError::new(
            "sweep2.option",
            "双轨扫掠的截面朝向由两条轨道决定，不支持 twist；twist 仅用于 sweep1",
        ));
    }
    if (options.scale - 1.0).abs() > 1e-12 {
        return Err(OpsError::new(
            "sweep2.option",
            "双轨扫掠的截面尺度由两轨距离决定，不支持 scale；scale 仅用于 sweep1",
        ));
    }
    let scale = combined_scale(profile, rail1)?.max(curve_scale(rail2)?);
    let tolerance = options.tolerance.max(scale * 1e-9);
    let (profile_start, profile_end) = curve_endpoints(profile)?;
    let profile_closed = profile_start.distance_to(profile_end) <= scale * 1e-9;

    let parameters1 = track_parameters(rail1, options.stations)?;
    let parameters2 = track_parameters(rail2, options.stations)?;
    let domain1 =
        any_domain(rail1).ok_or_else(|| OpsError::new("sweep2.rail", "rail1 参数域非法"))?;
    let domain2 =
        any_domain(rail2).ok_or_else(|| OpsError::new("sweep2.rail", "rail2 参数域非法"))?;
    let stations1 = sample_track(rail1, &parameters1)?;
    let stations2 = sample_track(rail2, &parameters2)?;
    check_station_steps(&stations1, tolerance)?;
    check_station_steps(&stations2, tolerance)?;
    check_rail_self_intersection(rail1, scale, tolerance)?;
    check_rail_self_intersection(rail2, scale, tolerance)?;
    let closed1 = stations1[0]
        .point
        .distance_to(stations1[stations1.len() - 1].point)
        <= scale * 1e-9;
    let closed2 = stations2[0]
        .point
        .distance_to(stations2[stations2.len() - 1].point)
        <= scale * 1e-9;
    if closed1 != closed2 {
        return Err(OpsError::new(
            "sweep2.closed-mismatch",
            format!(
                "两条轨道必须同为闭合或同为开放：rail1 闭合 = {closed1}，rail2 闭合 = {closed2}"
            ),
        ));
    }
    let closed_rails = closed1;
    if closed_rails && options.closed == ClosedRailPolicy::Reject {
        return Err(OpsError::new(
            "sweep2.closed-rail",
            "闭合轨道被 ClosedRailPolicy::Reject 显式拒绝；请改用 ClosedRailPolicy::Auto",
        ));
    }
    let count = stations1.len().max(stations2.len()).max(2);
    let attachment_tolerance = tolerance.max(scale * 1e-6);
    let a0 = stations1[0].point;
    let b0 = stations2[0].point;
    let chord0_vector = b0 - a0;
    let chord0 = chord0_vector.length();
    if chord0 <= tolerance {
        return Err(OpsError::new(
            "sweep2.degenerate",
            format!("两条轨道起点重合（弦长 {chord0}），双轨扫掠退化"),
        ));
    }

    // 闭合截面的两个贴合点：profile 上离两轨起点最近的点。
    let closed_anchors = if profile_closed {
        let profile_nurbs = to_nurbs(profile)?;
        let hit_a = geom_nurbs::closest_point(
            &profile_nurbs,
            a0,
            geom_nurbs::ProjectionOptions::default(),
        )?;
        let hit_b = geom_nurbs::closest_point(
            &profile_nurbs,
            b0,
            geom_nurbs::ProjectionOptions::default(),
        )?;
        if hit_a.distance > attachment_tolerance || hit_b.distance > attachment_tolerance {
            return Err(OpsError::new(
                "sweep2.closed-attachment",
                format!(
                    "闭合截面必须经过两条轨道起点：最近距离 |profile−rail1(0)| = {}，|profile−rail2(0)| = {}，容差 {attachment_tolerance}",
                    hit_a.distance, hit_b.distance
                ),
            ));
        }
        if hit_a.point.distance_to(hit_b.point) <= scale * 1e-9 {
            return Err(OpsError::new(
                "sweep2.closed-attachment",
                "闭合截面在两条轨道起点处的贴合点重合，无法确定截面弦",
            ));
        }
        Some((hit_a.point, hit_b.point))
    } else {
        let attach1 = a0.distance_to(profile_start);
        let attach2 = b0.distance_to(profile_end);
        if attach1 > attachment_tolerance || attach2 > attachment_tolerance {
            return Err(OpsError::new(
                "sweep2.attachment",
                format!(
                    "profile 端点未贴合轨道起点：|A−rail1(0)| = {attach1}，|B−rail2(0)| = {attach2}，容差 {attachment_tolerance}"
                ),
            ));
        }
        None
    };

    let analysis = if profile_closed {
        let analysis = analyze_planar_profile(profile, None, tolerance)?;
        if analysis.self_intersects {
            return Err(OpsError::new(
                "profile.self-intersection",
                "profile 在平面内自交，无法生成合法双轨扫掠实体",
            ));
        }
        if analysis.signed_area.abs() <= scale * scale * 1e-12 {
            return Err(OpsError::new(
                "profile.degenerate",
                "profile 围成的面积为零（退化轮廓），无法生成双轨扫掠实体",
            ));
        }
        Some(analysis)
    } else {
        None
    };

    let parameter1_at = |fraction: f64| domain1[0] + (domain1[1] - domain1[0]) * fraction;
    let parameter2_at = |fraction: f64| domain2[0] + (domain2[1] - domain2[0]) * fraction;
    // 闭合轨道：末站与首站是同一站，直接按零参数重算，保证逐位一致。
    let station_fraction = |index: usize| -> f64 {
        if closed_rails && index == count - 1 {
            0.0
        } else {
            index as f64 / (count - 1) as f64
        }
    };
    let d0 = chord0_vector / chord0;
    let average_tangent = (stations1[0].tangent + stations2[0].tangent)
        .normalized()
        .ok_or_else(|| {
            OpsError::new(
                "sweep2.degenerate-frame",
                "两条轨道起点切向相反，无法确定截面标架",
            )
        })?;
    let u0 = average_tangent.normalized_against(d0).ok_or_else(|| {
        OpsError::new(
            "sweep2.degenerate-frame",
            "两轨切向平均方向与 profile 弦平行，截面标架退化",
        )
    })?;
    let v0 = d0.cross(u0);

    let mut transforms = Vec::with_capacity(count);
    let mut start_points = Vec::with_capacity(count);
    let mut end_points = Vec::with_capacity(count);
    for index in 0..count {
        let fraction = station_fraction(index);
        let a = evaluate_any(rail1, parameter1_at(fraction))?;
        let b = evaluate_any(rail2, parameter2_at(fraction))?;
        let chord = b - a;
        let length = chord.length();
        if length <= tolerance {
            return Err(OpsError::new(
                "sweep2.degenerate",
                format!("第 {index} 站两条轨道重合（弦长 {length}），双轨扫掠退化"),
            ));
        }
        let d = chord / length;
        let tangent1 = tangent_any(rail1, parameter1_at(fraction))?
            .normalized()
            .unwrap_or(Vec3::ZERO);
        let tangent2 = tangent_any(rail2, parameter2_at(fraction))?
            .normalized()
            .unwrap_or(Vec3::ZERO);
        let average = (tangent1 + tangent2).normalized().ok_or_else(|| {
            OpsError::new(
                "sweep2.degenerate-frame",
                format!("第 {index} 站两轨切向相反，无法确定截面标架"),
            )
        })?;
        let u_axis = average.normalized_against(d).ok_or_else(|| {
            OpsError::new(
                "sweep2.degenerate-frame",
                format!("第 {index} 站平均切向与弦平行，截面标架退化"),
            )
        })?;
        let v_axis = d.cross(u_axis);
        let scale_i = length / chord0;
        // Q = A_i + ((p−A0)·d0/chord0)·chord + λ_i·[((p−A0)·U0)·U_i + ((p−A0)·V0)·V_i]
        let target_d = chord / chord0;
        let u_source = [u0.x, u0.y, u0.z];
        let v_source = [v0.x, v0.y, v0.z];
        let d_source = [d0.x, d0.y, d0.z];
        let columns = std::array::from_fn(|component| {
            target_d * d_source[component]
                + u_axis * (u_source[component] * scale_i)
                + v_axis * (v_source[component] * scale_i)
        });
        let transform = Affine {
            translation: Vec3::ZERO,
            columns,
        };
        let image = transform.apply(a0);
        let transform = Affine {
            translation: a.to_vec3() - image.to_vec3(),
            columns,
        };
        // 贴合点必须跟随轨道；闭合截面检查两个最近点，开放截面检查端点。
        let (mapped_start, mapped_end) = match &closed_anchors {
            Some((anchor_a, anchor_b)) => (transform.apply(*anchor_a), transform.apply(*anchor_b)),
            None => (transform.apply(profile_start), transform.apply(profile_end)),
        };
        if mapped_start.distance_to(a) > attachment_tolerance
            || mapped_end.distance_to(b) > attachment_tolerance
        {
            return Err(OpsError::new(
                "sweep2.attachment",
                format!("第 {index} 站 profile 贴合点没有落到两条轨道上"),
            ));
        }
        start_points.push(transform.apply(profile_start));
        end_points.push(transform.apply(profile_end));
        transforms.push(transform);
    }
    if closed_rails {
        // 首末站是同一站：变换与贴合点逐位一致，接缝复用同一条 edge。
        *transforms.last_mut().unwrap() = Affine::IDENTITY;
        for points in [&mut start_points, &mut end_points] {
            let first = points[0];
            *points.last_mut().unwrap() = first;
        }
    }
    // 相邻站弦方向翻转检查（用两站轨道点重算）。
    for index in 1..count {
        let fraction_previous = station_fraction(index - 1);
        let fraction = station_fraction(index);
        let previous = evaluate_any(rail2, parameter2_at(fraction_previous))?
            - evaluate_any(rail1, parameter1_at(fraction_previous))?;
        let current = evaluate_any(rail2, parameter2_at(fraction))?
            - evaluate_any(rail1, parameter1_at(fraction))?;
        if previous.length() > tolerance
            && current.length() > tolerance
            && previous.dot(current) <= 0.0
        {
            return Err(OpsError::new(
                "sweep2.flip",
                format!("第 {index} 站剖面弦方向翻转（两条轨道交叉），双轨扫掠会自交"),
            ));
        }
    }

    let cap_planes = match (&analysis, closed_rails) {
        (Some(analysis), false) => {
            let start_plane = PlaneSurface {
                origin: analysis.origin,
                normal: analysis.normal,
                x_axis: analysis.x_axis,
            };
            let end_plane = transform_plane(&start_plane, transforms.last().unwrap())?;
            Some((start_plane, end_plane))
        }
        _ => None,
    };
    let profile_nurbs = to_nurbs(profile)?;
    let assembly = SweepAssembly {
        profile,
        profile_nurbs: &profile_nurbs,
        transforms,
        u_span: 1.0,
        start_points,
        end_points,
        closed: profile_closed,
        solid: profile_closed,
        seam_identical: closed_rails,
        surface_override: None,
        v_domain: v_domain_of(&profile_nurbs)?,
        cap_planes,
    };
    assemble_sweep(Builder::new(), &assembly)
}

/* ───────────────────────── rail revolve ───────────────────────── */

/// 轨道旋转：profile 绕轴旋转，rail 的轴向坐标控制沿轴缩放（语义见模块文档）。
///
/// 闭合 profile → 实体（整周无端盖；部分角度加端盖）；开放 profile → 曲面。
/// rail 起点轴向坐标为 0、缩放因子非正、整周首末缩放不一致都会显式报错。
pub fn rail_revolve(
    profile: &Curve,
    rail: &Curve,
    axis_origin: Point3,
    axis_direction: Vec3,
    options: &RailRevolveOptions,
) -> OpsResult<Brep> {
    if !axis_origin.is_finite() {
        return Err(OpsError::new("rail-revolve.axis", "旋转轴起点必须是有限数"));
    }
    let axis = axis_direction
        .normalized()
        .ok_or_else(|| OpsError::new("rail-revolve.axis", "旋转轴方向不能是零向量"))?;
    if !options.angle.is_finite() || options.angle <= 0.0 || options.angle > TAU + 1e-12 {
        return Err(OpsError::new(
            "rail-revolve.angle",
            format!("旋转角度必须位于 (0, 2π]，实际 {} 弧度", options.angle),
        ));
    }
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(OpsError::new(
            "rail-revolve.tolerance",
            "轨道旋转容差必须是有限正数",
        ));
    }
    if !options.twist.is_finite() {
        return Err(OpsError::new(
            "rail-revolve.twist",
            format!("轨道旋转的附加扭转角必须是有限数，实际 {}", options.twist),
        ));
    }
    let angle = if (TAU - options.angle).abs() <= 1e-12 {
        TAU
    } else {
        options.angle
    };
    // twist 是绕轴的附加旋转角：实际扫掠角 = angle + twist。整周（2π）再加
    // 角度会越过接缝，要求 twist = 0；部分角度则允许正/负 twist 在 (0, 2π]
    // 内调整扫掠扇区宽度（语义见模块文档）。
    if (TAU - angle).abs() <= 1e-12 && options.twist.abs() > 1e-12 {
        return Err(OpsError::new(
            "rail-revolve.twist",
            format!(
                "整周旋转（2π）不能再叠加 twist（实际 {}）：接缝会重叠；请使用部分角度",
                options.twist
            ),
        ));
    }
    let effective_angle = angle + options.twist;
    if !effective_angle.is_finite() || effective_angle <= 0.0 || effective_angle > TAU + 1e-12 {
        return Err(OpsError::new(
            "rail-revolve.twist",
            format!(
                "angle + twist 必须位于 (0, 2π]：angle = {angle}，twist = {}，实际 {}",
                options.twist, effective_angle
            ),
        ));
    }
    let effective_angle = if (TAU - effective_angle).abs() <= 1e-12 {
        TAU
    } else {
        effective_angle
    };
    let full = (TAU - effective_angle).abs() <= 1e-12;
    let scale = combined_scale(profile, rail)?;
    let tolerance = options.tolerance.max(scale * 1e-9);
    check_rail_self_intersection(rail, scale, tolerance)?;
    let (profile_start, profile_end) = curve_endpoints(profile)?;
    let closed = profile_start.distance_to(profile_end) <= scale * 1e-9;
    let samples = sample_curve_points(profile, (scale * 1e-4).max(1e-9))?;
    let analysis = if closed {
        // 用离轴最远的采样点确定「包含轴的平面」的基，再验证 profile 与轴共面。
        let mut reference_radius = 0.0_f64;
        let mut reference = Point3::ORIGIN;
        for point in &samples {
            let relative = *point - axis_origin;
            let axial = relative.dot(axis);
            let radius = (relative - axis * axial).length();
            if radius > reference_radius {
                reference_radius = radius;
                reference = *point;
            }
        }
        if reference_radius <= tolerance {
            return Err(OpsError::new(
                "rail-revolve.profile-degenerate",
                "profile 整体落在旋转轴上（径向尺寸为 0），无法生成轨道旋转实体",
            ));
        }
        let relative = reference - axis_origin;
        let radial_direction = (relative - axis * relative.dot(axis))
            .normalized()
            .ok_or_else(|| OpsError::new("rail-revolve.axis", "profile 参考点径向退化"))?;
        let plane_normal = axis.cross(radial_direction).normalized().ok_or_else(|| {
            OpsError::new(
                "rail-revolve.axis",
                "旋转轴与 profile 参考方向平行，无法确定端盖平面",
            )
        })?;
        let mut max_deviation = 0.0_f64;
        for point in &samples {
            max_deviation = max_deviation.max((*point - axis_origin).dot(plane_normal).abs());
        }
        if max_deviation > tolerance {
            return Err(OpsError::new(
                "rail-revolve.coplanar",
                format!(
                    "profile 与旋转轴不共面：最大离面距离 {max_deviation} 超过容差 {tolerance}"
                ),
            ));
        }
        let analysis = analyze_planar_profile(
            profile,
            Some((axis_origin, plane_normal, radial_direction)),
            tolerance,
        )?;
        if analysis.self_intersects {
            return Err(OpsError::new(
                "profile.self-intersection",
                "profile 在包含轴的平面内自交，无法生成合法轨道旋转实体",
            ));
        }
        if analysis.signed_area.abs() <= scale * scale * 1e-12 {
            return Err(OpsError::new(
                "profile.degenerate",
                "profile 围成的面积为零（退化轮廓），无法生成轨道旋转实体",
            ));
        }
        // 不穿越轴：analysis 的 u 坐标就是径向坐标。
        let minimum_radial = analysis
            .uv
            .iter()
            .map(|point| point[0])
            .fold(f64::INFINITY, f64::min);
        if minimum_radial < -tolerance {
            return Err(OpsError::new(
                "rail-revolve.cross-axis",
                format!("profile 穿过旋转轴（最小径向坐标 {minimum_radial}），无法生成合法实体"),
            ));
        }
        Some(analysis)
    } else {
        None
    };

    // 站位：角度均匀站 + 轨道折线拐点（保证 a(u) 分段线性精确）。
    let rail_domain =
        any_domain(rail).ok_or_else(|| OpsError::new("rail-revolve.rail", "轨道曲线参数域非法"))?;
    let domain_span = rail_domain[1] - rail_domain[0];
    if !domain_span.is_finite() || domain_span <= 0.0 {
        return Err(OpsError::new(
            "rail-revolve.rail",
            "轨道参数域必须有限且递增",
        ));
    }
    let angle_stations = if full {
        options.stations.clamp(2, 4096).max(16)
    } else {
        options.stations.clamp(2, 4096)
    };
    let mut fractions: Vec<f64> = (0..angle_stations)
        .map(|index| index as f64 / (angle_stations - 1) as f64)
        .collect();
    if let Curve::Polyline(polyline) = rail {
        let count = polyline_point_count(&polyline.points, polyline.closed);
        let segments = count.saturating_sub(1).max(1);
        for index in 0..=segments {
            fractions.push(index as f64 / segments as f64);
        }
    }
    fractions.sort_by(|left, right| left.partial_cmp(right).unwrap_or(std::cmp::Ordering::Equal));
    fractions.dedup_by(|left, right| (*left - *right).abs() <= 1e-12);
    if fractions.len() < 2 {
        return Err(OpsError::new(
            "rail-revolve.stations",
            "轨道旋转至少需要 2 个站位",
        ));
    }

    let rail_parameter_at = |fraction: f64| rail_domain[0] + domain_span * fraction.clamp(0.0, 1.0);
    let rail_point_at = |fraction: f64| -> OpsResult<Point3> {
        Ok(evaluate_any(rail, rail_parameter_at(fraction))?)
    };
    let axial_at = |fraction: f64| -> OpsResult<f64> {
        Ok((rail_point_at(fraction)? - axis_origin).dot(axis))
    };
    let radial_at = |fraction: f64| -> OpsResult<f64> {
        let relative = rail_point_at(fraction)? - axis_origin;
        Ok((relative - axis * relative.dot(axis)).length())
    };
    let axial_first = axial_at(0.0)?;
    if axial_first.abs() <= tolerance {
        return Err(OpsError::new(
            "rail-revolve.rail-axial",
            format!(
                "rail 起点轴向坐标 {axial_first} 接近 0，无法以 a(u)/a(0) 定义轴向缩放；请把 rail 放在离轴参考平面之外"
            ),
        ));
    }
    let radial_first = if options.radial_scale {
        let value = radial_at(0.0)?;
        if value <= tolerance {
            return Err(OpsError::new(
                "rail-revolve.rail-radial",
                format!(
                    "rail 起点径向坐标 {value} 接近 0，无法以 ρ(u)/ρ(0) 定义径向缩放；请把 rail 放到离轴的位置"
                ),
            ));
        }
        value
    } else {
        1.0
    };
    let mut transforms = Vec::with_capacity(fractions.len());
    let mut last_axial_scale = 1.0_f64;
    let mut last_radial_scale = 1.0_f64;
    for (index, fraction) in fractions.iter().enumerate() {
        if *fraction <= 1e-12 {
            transforms.push(Affine::IDENTITY);
            continue;
        }
        let axial_scale_factor = axial_at(*fraction)? / axial_first;
        if !axial_scale_factor.is_finite() || axial_scale_factor <= 0.0 {
            return Err(OpsError::new(
                "rail-revolve.rail-axial",
                format!(
                    "第 {index} 站 rail 轴向缩放因子 {axial_scale_factor} 非正（rail 穿过参考平面），拒绝生成翻转几何"
                ),
            ));
        }
        let radial_scale_factor = if options.radial_scale {
            let value = radial_at(*fraction)? / radial_first;
            if !value.is_finite() || value <= 0.0 {
                return Err(OpsError::new(
                    "rail-revolve.rail-radial",
                    format!(
                        "第 {index} 站 rail 径向缩放因子 {value} 非正（rail 穿过轴），拒绝生成翻转几何"
                    ),
                ));
            }
            value
        } else {
            1.0
        };
        last_axial_scale = axial_scale_factor;
        last_radial_scale = radial_scale_factor;
        transforms.push(scale_rotate_affine(
            axis_origin,
            axis,
            axial_scale_factor,
            radial_scale_factor,
            effective_angle * *fraction,
        ));
    }
    if full {
        if (last_axial_scale - 1.0).abs() > tolerance.max(1e-9) {
            return Err(OpsError::new(
                "rail-revolve.seam",
                format!(
                    "整周旋转要求 rail 首末轴向缩放一致（a(1)/a(0) = {last_axial_scale}），否则接缝不闭合"
                ),
            ));
        }
        if (last_radial_scale - 1.0).abs() > tolerance.max(1e-9) {
            return Err(OpsError::new(
                "rail-revolve.seam",
                format!(
                    "整周旋转要求 rail 首末径向缩放一致（ρ(1)/ρ(0) = {last_radial_scale}），否则接缝不闭合"
                ),
            ));
        }
        // 强制末站严格回到首站几何，避免 2π 旋转的浮点接缝。
        if let Some(last) = transforms.last_mut() {
            *last = Affine::IDENTITY;
        }
    }

    let profile_nurbs = to_nurbs(profile)?;
    let mut start_points: Vec<Point3> = transforms
        .iter()
        .map(|transform| transform.apply(profile_start))
        .collect();
    let mut end_points: Vec<Point3> = transforms
        .iter()
        .map(|transform| transform.apply(profile_end))
        .collect();
    let seam_identical = full;
    if seam_identical {
        if let Some(first) = start_points.first().copied() {
            *start_points.last_mut().unwrap() = first;
        }
        if let Some(first) = end_points.first().copied() {
            *end_points.last_mut().unwrap() = first;
        }
    }
    let cap_planes = match &analysis {
        Some(analysis) if !full => {
            let start_plane = PlaneSurface {
                origin: analysis.origin,
                normal: analysis.normal,
                x_axis: analysis.x_axis,
            };
            let end_plane = transform_plane(&start_plane, transforms.last().unwrap())?;
            Some((start_plane, end_plane))
        }
        _ => None,
    };
    // 轴向/径向缩放在所有站都为 1、且没有 twist 的**整周**旋转，直接用精确的
    // 旋转解析曲面，避免站网离散带来的体积/面积损失；否则用 NURBS 站网近似。
    // （部分角度不能用整周解析曲面，否则 u 域与曲面域不一致。）
    let constant_scaling = fractions.iter().all(|fraction| {
        if *fraction <= 1e-12 {
            return true;
        }
        let axial_ok = axial_at(*fraction)
            .map(|axial| ((axial / axial_first) - 1.0).abs() <= tolerance.max(1e-12))
            .unwrap_or(false);
        let radial_ok = !options.radial_scale
            || radial_at(*fraction)
                .map(|radial| ((radial / radial_first) - 1.0).abs() <= tolerance.max(1e-12))
                .unwrap_or(false);
        axial_ok && radial_ok
    });
    let use_revolution = full && constant_scaling;
    let (surface_override, v_domain) = if use_revolution {
        let domain = any_domain(profile)
            .ok_or_else(|| OpsError::new("rail-revolve.profile", "profile 参数域非法"))?;
        (
            Some(Surface::Revolution(geom_core::surface::RevolutionSurface {
                curve: profile.clone(),
                axis_origin,
                axis_direction: axis,
                u_domain: None,
                v_domain: None,
            })),
            domain,
        )
    } else {
        (None, v_domain_of(&profile_nurbs)?)
    };

    let assembly = SweepAssembly {
        profile,
        profile_nurbs: &profile_nurbs,
        transforms,
        u_span: effective_angle,
        start_points,
        end_points,
        closed,
        solid: closed,
        seam_identical,
        surface_override,
        v_domain,
        cap_planes,
    };
    let brep = assemble_sweep(Builder::new(), &assembly)?;
    if closed {
        let naked = naked_edges(&brep);
        if naked.is_empty() {
            Ok(brep)
        } else {
            Err(OpsError::new(
                "rail-revolve.not-watertight",
                format!("轨道旋转实体存在裸边（edge 使用次数 != 2）：{naked:?}；拒绝伪造闭合"),
            ))
        }
    } else {
        Ok(brep)
    }
}

/// 「轴向/径向缩放 + 绕轴旋转」的仿射映射。
///
/// `Q = O + R( axis·(k_a·(p−O)·axis) + k_r·((p−O) − axis·((p−O)·axis)), axis, θ )`。
fn scale_rotate_affine(
    axis_origin: Point3,
    axis: Vec3,
    axial_scale: f64,
    radial_scale: f64,
    angle: f64,
) -> Affine {
    let linear = |vector: Vec3| {
        let axial = axis.dot(vector);
        let radial = vector - axis * axial;
        let scaled = axis * (axial_scale * axial) + radial * radial_scale;
        rotate_about_axis(scaled, axis, angle)
    };
    let columns = [linear(Vec3::X), linear(Vec3::Y), linear(Vec3::Z)];
    let image =
        columns[0] * axis_origin.x + columns[1] * axis_origin.y + columns[2] * axis_origin.z;
    let image_origin = Point3::new(image.x, image.y, image.z);
    Affine {
        translation: axis_origin.to_vec3() - image_origin.to_vec3(),
        columns,
    }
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
