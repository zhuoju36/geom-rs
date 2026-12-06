//! M4.4 sweep1 / sweep2 / rail revolve。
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
//! profile **闭合**时输出封盖实体（两端平面端盖 + 共享边 + 闭合 shell，
//! `naked_edges = 0`）；**开放**时输出单张扫掠曲面（`solid = closed = false`）。
//! 轨道参数 `u ∈ [0, 1]`；曲轨默认 48 站，`Line`/`Polyline` 轨道自动取端点/
//! 顶点参数，折线轨道因此**逐段精确**。
//!
//! ## sweep2：双轨扫掠（简化）
//!
//! profile 的两个端点分别贴合 `rail1(0)`、`rail2(0)`（超过容差报
//! `sweep2.attachment`）。第 `i` 站令 `d_i = normalize(B_i − A_i)`，标架
//! `(d_i, U_i, V_i)` 由两轨切向平均方向构造；profile 局部坐标
//! `(s_norm, t, w)`（`s_norm` 沿 profile 弦归一化）映射为
//!
//! `Q = A_i + s_norm·(B_i − A_i) + λ_i·(t·U_i + w·V_i)`，
//! `λ_i = |B_i − A_i| / |B_0 − A_0|`，即**线性插值标架 + 统一尺度**。
//!
//! MVP 只支持**开放 profile**（两端是贴合点）；闭合 profile 报
//! `sweep2.closed-profile`（M5）。输出是曲面（无端盖）。
//!
//! ## rail_revolve：轨道控制轴向缩放的旋转
//!
//! 为避免与 Rhino `RailRevolve` 的歧义，本实现的语义**显式定义**为：
//!
//! - profile 绕轴 `axis_origin + t·axis` 旋转，`u ∈ [0, angle]` 为弧度（默认整周）；
//! - rail 参数按其自然域线性归一化到与 `u` 相同的比例：第 `k` 站取
//!   `a_k = (rail(u_k) − axis_origin)·axis`（rail 的**轴向坐标**）；
//! - 缩放因子 `k(u) = a(u) / a(0)`，要求 `|a(0)|` 不退化且所有 `k > 0`；
//! - 每个站位把 profile 的轴向坐标乘以 `k`（径向坐标不变），再绕轴旋转 `u`：
//!   `Q = O + R( (p − O) + axis·((k−1)·(p − O)·axis), axis, u )`。
//!
//! 因此 **rail 与轴垂直且轴向坐标恒定时 `k ≡ 1`，退化为普通 revolve**
//! （圆柱/圆锥解析对拍用它）；rail 的轴向坐标沿旋转变化时得到「沿轴缩放」的
//! 旋转体（整周要求 `a(1) = a(0)`，否则接缝不闭合报 `rail-revolve.seam`）。
//! profile 闭合时输出实体：整周无端盖，部分角度加两个平面端盖。
//!
//! ## 限制（M4.4 显式报错，不伪造）
//!
//! - 闭合轨道（首末点重合）未实现（`sweep.closed-rail`）；
//! - `rail_revolve` 的 rail 只影响**轴向缩放**，不做径向缩放/扭转（M5）；
//! - 扫掠曲面沿 u 方向是**一次**插值（站位之间直纹），曲轨精度由站数控制；
//! - 局部折叠（profile 越过轨道曲率中心）用离散曲率检测；远处的整体自交
//!   （轨道自身打结）不检测。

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
}

impl Default for SweepOptions {
    fn default() -> Self {
        Self {
            stations: 48,
            up: None,
            tolerance: CONSTRUCT_TOLERANCE,
        }
    }
}

/// 轨道旋转选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RailRevolveOptions {
    /// 曲轨（Arc/NURBS）的站位；整周会自动放宽到至少 16 站。
    pub stations: usize,
    /// 旋转角度（弧度），位于 `(0, 2π]`。
    pub angle: f64,
    /// 构造/检查容差（模型单位）。
    pub tolerance: f64,
}

impl Default for RailRevolveOptions {
    fn default() -> Self {
        Self {
            stations: 48,
            angle: TAU,
            tolerance: CONSTRUCT_TOLERANCE,
        }
    }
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
/// 检查：尖角（相邻切向夹角超过 45°）报 `sweep.sharp-corner`；up 与切向平行、
/// 或标架翻转报 `sweep.degenerate-frame`。
fn build_frames(stations: &[TrackStation], up: Option<Vec3>) -> OpsResult<Vec<Frame>> {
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
    Ok(frames)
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

    let seam_at_start = builder.add_curve(polyline_curve(assembly.start_points.clone(), false));
    let seam_start_edge = builder.add_edge(seam_at_start, v_profile_start, v_start_last);
    let seam_at_end = if closed {
        None
    } else {
        let curve = builder.add_curve(polyline_curve(assembly.end_points.clone(), false));
        Some(builder.add_edge(curve, v_profile_end, v_end_last))
    };

    let trim_a = builder.add_uv_trim([0.0, v0], [0.0, v1], profile_edge, false);
    let trim_b = {
        let edge = seam_at_end.unwrap_or(seam_start_edge);
        builder.add_uv_trim([0.0, v1], [u_span, v1], edge, false)
    };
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
fn check_sweep_fold(profile_points: &[Point3], frames: &[Frame], scale: f64) -> OpsResult<()> {
    if frames.len() < 3 {
        return Ok(());
    }
    let base = frames[0];
    let mut local = Vec::with_capacity(profile_points.len());
    for point in profile_points {
        let relative = *point - base.origin;
        local.push((
            relative.dot(base.normal),
            relative.dot(base.binormal),
            relative.dot(base.tangent),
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

/// 单轨扫掠：闭合 profile → 封盖实体；开放 profile → 单张曲面。
///
/// 轨道沿 rail 切向 + 平行传输（最小扭转）或用户 up；profile 每站按标架刚体
/// 变换。轨道闭合、尖角、切向退化、标架退化、局部折叠都会返回可读错误。
pub fn sweep1(profile: &Curve, rail: &Curve, options: &SweepOptions) -> OpsResult<Brep> {
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(OpsError::new(
            "sweep.tolerance",
            format!("扫掠容差必须是有限正数，实际 {}", options.tolerance),
        ));
    }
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
    let rail_parameters = track_parameters(rail, options.stations)?;
    let rail_start = evaluate_any(rail, rail_parameters[0])?;
    let rail_end = evaluate_any(rail, *rail_parameters.last().unwrap())?;
    if rail_start.distance_to(rail_end) <= scale * 1e-9 {
        return Err(OpsError::new(
            "sweep.closed-rail",
            "闭合轨道扫掠（带接缝）M4.4 未实现；请拆分轨道或使用 revolve/rail_revolve",
        ));
    }
    let stations = sample_track(rail, &rail_parameters)?;
    let frames = build_frames(&stations, options.up)?;
    let profile_points = sample_curve_points(profile, (scale * 1e-4).max(1e-9))?;
    check_sweep_fold(&profile_points, &frames, scale)?;

    let base = frames[0];
    let transforms: Vec<Affine> = frames
        .iter()
        .map(|frame| Affine::from_frames(&base, frame))
        .collect();
    let start_points: Vec<Point3> = transforms
        .iter()
        .map(|transform| transform.apply(profile_start))
        .collect();
    let end_points: Vec<Point3> = transforms
        .iter()
        .map(|transform| transform.apply(profile_end))
        .collect();
    let cap_planes = match &analysis {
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
        seam_identical: false,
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

/// 双轨扫掠（曲面）：profile 两端分别贴合两条轨道；线性插值标架 + 统一尺度。
///
/// 只支持开放 profile（M5 再支持闭合截面按两个贴合点拆分）。两条轨道参数按
/// 归一化比例同步；轨道交叉/退化、profile 端点不贴合都会返回可读错误。
pub fn sweep2(
    profile: &Curve,
    rail1: &Curve,
    rail2: &Curve,
    options: &SweepOptions,
) -> OpsResult<Brep> {
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(OpsError::new("sweep.tolerance", "扫掠容差必须是有限正数"));
    }
    let scale = combined_scale(profile, rail1)?.max(curve_scale(rail2)?);
    let tolerance = options.tolerance.max(scale * 1e-9);
    let (profile_start, profile_end) = curve_endpoints(profile)?;
    let chord0 = profile_start.distance_to(profile_end);
    if chord0 <= scale * 1e-9 {
        return Err(OpsError::new(
            "sweep2.closed-profile",
            "sweep2 MVP 只支持开放 profile（两端贴合两条轨道）；闭合截面留给 M5",
        ));
    }
    let parameters1 = track_parameters(rail1, options.stations)?;
    let parameters2 = track_parameters(rail2, options.stations)?;
    let domain1 =
        any_domain(rail1).ok_or_else(|| OpsError::new("sweep2.rail", "rail1 参数域非法"))?;
    let domain2 =
        any_domain(rail2).ok_or_else(|| OpsError::new("sweep2.rail", "rail2 参数域非法"))?;
    let stations1 = sample_track(rail1, &parameters1)?;
    let stations2 = sample_track(rail2, &parameters2)?;
    let count = stations1.len().max(stations2.len()).max(2);
    let attachment_tolerance = tolerance.max(scale * 1e-6);
    let attach1 = stations1[0].point.distance_to(profile_start);
    let attach2 = stations2[0].point.distance_to(profile_end);
    if attach1 > attachment_tolerance || attach2 > attachment_tolerance {
        return Err(OpsError::new(
            "sweep2.attachment",
            format!(
                "profile 端点未贴合轨道起点：|A−rail1(0)| = {attach1}，|B−rail2(0)| = {attach2}，容差 {attachment_tolerance}"
            ),
        ));
    }

    let parameter1_at = |fraction: f64| domain1[0] + (domain1[1] - domain1[0]) * fraction;
    let parameter2_at = |fraction: f64| domain2[0] + (domain2[1] - domain2[0]) * fraction;
    let d0 = (profile_end - profile_start) / chord0;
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
        let fraction = index as f64 / (count - 1) as f64;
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
        let image = transform.apply(profile_start);
        let transform = Affine {
            translation: a.to_vec3() - image.to_vec3(),
            columns,
        };
        let mapped_start = transform.apply(profile_start);
        let mapped_end = transform.apply(profile_end);
        if mapped_start.distance_to(a) > attachment_tolerance
            || mapped_end.distance_to(b) > attachment_tolerance
        {
            return Err(OpsError::new(
                "sweep2.attachment",
                format!("第 {index} 站 profile 端点没有贴合轨道"),
            ));
        }
        start_points.push(mapped_start);
        end_points.push(mapped_end);
        transforms.push(transform);
    }
    // 相邻站弦方向翻转检查（用两站轨道点重算）。
    for index in 1..count {
        let fraction_previous = (index - 1) as f64 / (count - 1) as f64;
        let fraction = index as f64 / (count - 1) as f64;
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

    let profile_nurbs = to_nurbs(profile)?;
    let assembly = SweepAssembly {
        profile,
        profile_nurbs: &profile_nurbs,
        transforms,
        u_span: 1.0,
        start_points,
        end_points,
        closed: false,
        solid: false,
        seam_identical: false,
        surface_override: None,
        v_domain: v_domain_of(&profile_nurbs)?,
        cap_planes: None,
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
    let angle = if (TAU - options.angle).abs() <= 1e-12 {
        TAU
    } else {
        options.angle
    };
    let full = (TAU - angle).abs() <= 1e-12;
    let scale = combined_scale(profile, rail)?;
    let tolerance = options.tolerance.max(scale * 1e-9);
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
    let axial_at = |fraction: f64| -> OpsResult<f64> {
        let point = evaluate_any(rail, rail_parameter_at(fraction))?;
        Ok((point - axis_origin).dot(axis))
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
    let mut transforms = Vec::with_capacity(fractions.len());
    let mut last_scale = 1.0_f64;
    for (index, fraction) in fractions.iter().enumerate() {
        if *fraction <= 1e-12 {
            transforms.push(Affine::IDENTITY);
            continue;
        }
        let axial = axial_at(*fraction)?;
        let scale_factor = axial / axial_first;
        if !scale_factor.is_finite() || scale_factor <= 0.0 {
            return Err(OpsError::new(
                "rail-revolve.rail-axial",
                format!(
                    "第 {index} 站 rail 轴向缩放因子 {scale_factor} 非正（rail 穿过参考平面），拒绝生成翻转几何"
                ),
            ));
        }
        last_scale = scale_factor;
        transforms.push(axial_scale_rotate_affine(
            axis_origin,
            axis,
            scale_factor,
            angle * *fraction,
        ));
    }
    if full {
        if (last_scale - 1.0).abs() > tolerance.max(1e-9) {
            return Err(OpsError::new(
                "rail-revolve.seam",
                format!(
                    "整周旋转要求 rail 首末轴向缩放一致（a(1)/a(0) = {last_scale}），否则接缝不闭合"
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
    // 轴向缩放在所有站都为 1 时（恒定轴向坐标的 rail），直接用精确的旋转
    // 解析曲面，避免站网离散带来的体积/面积损失；否则用 NURBS 站网近似。
    let constant_axial = fractions.iter().all(|fraction| {
        if *fraction <= 1e-12 {
            return true;
        }
        axial_at(*fraction)
            .map(|axial| ((axial / axial_first) - 1.0).abs() <= tolerance.max(1e-12))
            .unwrap_or(false)
    });
    let (surface_override, v_domain) = if constant_axial {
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
        u_span: angle,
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

/// 「轴向缩放 + 绕轴旋转」的仿射映射：`Q = O + R((p−O) + axis·((k−1)·(p−O)·axis))`。
fn axial_scale_rotate_affine(
    axis_origin: Point3,
    axis: Vec3,
    scale_factor: f64,
    angle: f64,
) -> Affine {
    let linear = |vector: Vec3| {
        let scaled = vector + axis * ((scale_factor - 1.0) * axis.dot(vector));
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
