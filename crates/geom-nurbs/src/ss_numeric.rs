//! M5.0：一般曲面曲面-曲面求交（S-S）的数值内核。
//!
//! 该模块只被 [`crate::surface_surface::intersect_surface_surface`] 在“非解析
//! 闭式对”时调用：NURBS/NURBS、NURBS/解析、旋转/拉伸与任意解析组合。解析闭式
//! 对（plane-plane / plane-cylinder / ... / cylinder-cylinder）仍走
//! `surface_surface.rs` 的精确路径，不进入这里。
//!
//! # 流水线
//!
//! 1. **工作参数域**：解析曲面的无界方向（平面、圆柱/圆锥 v、拉伸 u）由另一张
//!    曲面的有限参考包围盒反推一个有限窗口；两边都无界时按参考盒尺度扩大窗口，
//!    并在窗口边界截断时给 `unbounded` warning（不伪造有界曲线）。
//! 2. **Bezier patch 分解**：NURBS 先按结点把每个方向拆成多项式段（内部结点提升
//!    到重数 = 次数，夹持端保持 p+1），再用齐次控制网做张量积得到有理 Bezier
//!    patch；控制点凸包给出保守 AABB。解析/旋转/拉伸曲面按参数网格切 patch，
//!    用 5×5 采样 + 半格边距给出保守 AABB。
//! 3. **patch 对 BVH**：复用 [`crate::curve_surface::Bvh`] 剔除 AABB 不重叠的
//!    patch 对。
//! 4. **种子**：每个 patch 对在 A patch 的 3×3 参数网格上采样，投影到 B 曲面
//!    （Gauss-Newton 最近点），距离小于半个 patch 对角线的候选再做 4 变量
//!    Levenberg–Marquardt 精化 `S1(u1,v1) - S2(u2,v2) = 0`；只有残差 ≤ 容差且
//!    法向不平行（`|n1×n2| > tangent_tolerance`）的候选才算种子。相切/重合
//!    只累计诊断，不生成点。
//! 5. **marching（预估-校正）**：切向 `t = normalize(n1 × n2)`；RK2 中点预估
//!    （沿半步步长取中点切向），再用“交替投影 + 4 变量 Newton/LM”校正回两张
//!    曲面；按转角自适应步长（转角大减半，转角小放大）。法向平行、校正失败
//!    或步长低于下限时停止，绝不跨过奇异点硬连。
//! 6. **闭环/拼接/去重**：正向/反向各走一遍；回到种子（且切向一致）标记闭环，
//!    闭环末点精确吸附到首点（数值闭环保留该重复点，便于上层验证首尾一致）。
//!    开链端点落在参数域边界时 `bounded=false`。随后按端点距离 + 切向连续性
//!    拼接（穿过相切奇异点的两段弧），再按“首/中/末三点是否已被覆盖 + 切向
//!    一致”去重。
//!
//! # 精度与诚实性
//!
//! - 每个输出采样点都满足 `|S1(u1,v1) - S2(u2,v2)| <= tolerance`（内部目标
//!   `tolerance × 1e-4`，默认约 1e-12），由 [`crate::surface_surface`] 的收尾
//!   逻辑再次校验；不达标点被丢弃并计数 warning，不写进曲线。
//! - 相切/重合/法向平行/退化步长/预算超限都给显式 warning；没有横截种子时
//!   返回空曲线，不伪造。
//! - 所有搜索都有硬上限（patch 对、种子尝试、marching 步数、校正重试），
//!   退化输入不会死循环。

use geom_core::math::{Point3, Vec3};
use geom_core::surface::{NurbsSurface, Surface};

use crate::basis::{find_span, multiplicity, nonzero_spans};
use crate::curve::{any_domain, evaluate_any};
use crate::curve_surface::{Aabb, Bvh};
use crate::surface::{
    evaluate_surface, is_periodic, surface_derivatives, surface_domain, SurfacePartials,
};

use crate::surface_surface::SsOptions;

/// 单次 marching 的最大步数（防止死循环）。
const MAX_MARCH_STEPS: usize = 8192;
/// 闭环判定前至少需要的步数（避免极小环在种子附近误判）。
const CLOSURE_MIN_STEPS: usize = 6;
/// 单个校正点的最大步长折半重试次数。
const MAX_CORRECTOR_TRIES: usize = 8;
/// 单步允许的最大转角（弧度）。
const MAX_TURN: f64 = 0.35;
/// 种子尝试总数上限（防止参数网格爆炸导致长时间搜索）。
const MAX_SEED_ATTEMPTS: usize = 40_000;
/// patch AABB 采样网格（每方向段数）。
const BOX_SAMPLES: usize = 4;
/// 种子参数网格（2×2 四等分点）：每个 patch 内任一点到最近种子采样不超过
/// 0.25×patch 对角线，足以覆盖穿过该 patch 的横截交线，同时把候选数从 9 降到 4。
const SEED_FRACTIONS: [f64; 2] = [0.25, 0.75];

/* ───────────────────────── 输出类型 ───────────────────────── */

/// 数值交线的一个采样点（两曲面参数 + 3D 点 + 残差）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct NumericSample {
    pub(crate) point: Point3,
    pub(crate) u1: f64,
    pub(crate) v1: f64,
    pub(crate) u2: f64,
    pub(crate) v2: f64,
    pub(crate) distance: f64,
}

/// 一条数值交线。
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct NumericCurve {
    pub(crate) samples: Vec<NumericSample>,
    pub(crate) closed: bool,
    pub(crate) bounded: bool,
}

/// 数值求交结果（曲线 + warning）。
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct NumericResult {
    pub(crate) curves: Vec<NumericCurve>,
    pub(crate) warnings: Vec<String>,
}

/* ───────────────────────── 参数域 ───────────────────────── */

/// 数值求交的工作参数域。
///
/// `artificial_u/v` 标记该方向是“为了把无界曲面限制到有限窗口而人工加上的
/// 边界”；marching 撞到这种边界时给 `unbounded` warning，否则给
/// `truncated`（真实参数域边界）。
#[derive(Clone, Copy, Debug)]
pub(crate) struct ParamDomain {
    pub(crate) u: [f64; 2],
    pub(crate) v: [f64; 2],
    pub(crate) periodic_u: bool,
    pub(crate) periodic_v: bool,
    pub(crate) artificial_u: bool,
    pub(crate) artificial_v: bool,
}

impl ParamDomain {
    fn span_u(self) -> f64 {
        (self.u[1] - self.u[0]).max(1e-12)
    }

    fn span_v(self) -> f64 {
        (self.v[1] - self.v[0]).max(1e-12)
    }

    /// 把参数规整到域内：周期方向取模，非周期方向夹取。
    fn fix(self, u: f64, v: f64) -> (f64, f64) {
        let u = if self.periodic_u {
            self.u[0] + (u - self.u[0]).rem_euclid(self.span_u())
        } else {
            u.clamp(self.u[0], self.u[1])
        };
        let v = if self.periodic_v {
            self.v[0] + (v - self.v[0]).rem_euclid(self.span_v())
        } else {
            v.clamp(self.v[0], self.v[1])
        };
        (u, v)
    }

    /// 参数是否贴到（非周期）边界。
    fn on_boundary(self, u: f64, v: f64) -> bool {
        let tolerance_u = self.span_u() * 1e-9;
        let tolerance_v = self.span_v() * 1e-9;
        (!self.periodic_u && (u - self.u[0] <= tolerance_u || self.u[1] - u <= tolerance_u))
            || (!self.periodic_v && (v - self.v[0] <= tolerance_v || self.v[1] - v <= tolerance_v))
    }
}

/* ───────────────────────── 公开入口 ───────────────────────── */

/// 数值 S-S 求交（NURBS/旋转/拉伸/一般解析组合）。
pub(crate) fn intersect_numeric(
    first: &Surface,
    second: &Surface,
    options: &SsOptions,
) -> NumericResult {
    let mut warnings: Vec<String> = Vec::new();
    let (first_domain, second_domain) = match build_domains(first, second, options) {
        Ok(domains) => domains,
        Err(reason) => {
            return NumericResult {
                curves: Vec::new(),
                warnings: vec![format!("unsupported: {reason}")],
            };
        }
    };
    // 两曲面都含无界参数方向时，把参考盒扩大一个自身尺度，给“可能远离原点”
    // 的交线一个合理窗口；截断时仍会显式 warning。
    // （该扩大在 build_domains 中按 hint 完成。）

    let patches_first = match build_patches(first, &first_domain, options) {
        Ok(patches) => patches,
        Err(reason) => {
            return NumericResult {
                curves: Vec::new(),
                warnings: vec![format!("unsupported: {reason}")],
            };
        }
    };
    let patches_second = match build_patches(second, &second_domain, options) {
        Ok(patches) => patches,
        Err(reason) => {
            return NumericResult {
                curves: Vec::new(),
                warnings: vec![format!("unsupported: {reason}")],
            };
        }
    };
    if patches_first.is_empty() || patches_second.is_empty() {
        return NumericResult {
            curves: Vec::new(),
            warnings: vec!["invalid-surface: 曲面 patch 分解为空，无法求交".to_string()],
        };
    }

    let degenerate_patches = patches_first
        .iter()
        .chain(patches_second.iter())
        .filter(|patch| patch.degenerate)
        .count();
    if degenerate_patches > 0 {
        warnings.push(format!(
            "degenerate: 有 {degenerate_patches} 个曲面 patch 塌缩/零法向，已跳过（不伪造交线）"
        ));
    }

    let global_scale = estimate_scale(&patches_first, &patches_second);
    let h_min = (global_scale * 1e-9)
        .max(options.tolerance * 4.0)
        .max(1e-12);
    let h_max = (global_scale / 8.0).max(h_min);
    let h0 = if options.step_size > 0.0 {
        options.step_size.clamp(h_min, h_max)
    } else {
        (global_scale / 64.0).clamp(h_min, h_max)
    };

    let (seeds, stats) = collect_seeds(
        first,
        &first_domain,
        second,
        &second_domain,
        &patches_first,
        &patches_second,
        options,
    );
    if stats.truncated > 0 {
        warnings.push(format!(
            "budget: 种子尝试数超过上限 {MAX_SEED_ATTEMPTS}，已截断 {} 个 patch 对的搜索（可能遗漏分支）",
            stats.truncated
        ));
    }

    let mut raw_chains: Vec<RawChain> = Vec::new();
    for seed in &seeds {
        if seed_covered(seed, &raw_chains, h0, options.tolerance) {
            continue;
        }
        let Some(chain) = march_chain(
            first,
            &first_domain,
            second,
            &second_domain,
            seed,
            h0,
            h_min,
            h_max,
            options,
        ) else {
            continue;
        };
        if chain.states.len() >= 2 {
            raw_chains.push(chain);
        }
    }

    let mut merged = assemble_chains(raw_chains, global_scale, options);
    let mut boundary_hit = false;
    let mut degenerate_stop = false;
    for chain in &merged {
        boundary_hit |= chain.boundary;
        degenerate_stop |= chain.degenerate;
    }

    merged.sort_by(|left, right| {
        let a = left.states.first().map(|state| state.point);
        let b = right.states.first().map(|state| state.point);
        compare_points(a, b)
    });
    merged = dedupe_chains(merged, global_scale, options);
    // 相切点附近的数值接触噪声：长度远小于场景尺度、且法向夹角接近 0/π 的
    // 极短链不是真实交线（两曲面只在一个点接触），丢弃并保留 tangential 诊断。
    let contact_threshold = (global_scale * 1e-4).max(options.tolerance * 100.0);
    merged.retain(|chain| {
        let length = polyline_length(chain);
        let min_normal_angle = chain
            .states
            .iter()
            .map(|state| {
                state
                    .normal_angle
                    .min(std::f64::consts::PI - state.normal_angle)
            })
            .fold(std::f64::consts::FRAC_PI_2, f64::min);
        !(length <= contact_threshold && min_normal_angle <= 1e-2)
    });

    let mut curves = Vec::with_capacity(merged.len());
    for chain in &merged {
        let mut samples: Vec<NumericSample> = Vec::with_capacity(chain.states.len());
        let mut closed = chain.closed;
        let mut states = chain.states.clone();
        if closed && states.len() >= 2 {
            // 闭环：末点吸附到首点（数值曲线保留重复点，首尾完全一致）。
            let first = states[0];
            let last_index = states.len() - 1;
            states[last_index] = first;
        }
        for state in &states {
            samples.push(NumericSample {
                point: state.point,
                u1: state.u1,
                v1: state.v1,
                u2: state.u2,
                v2: state.v2,
                distance: state.distance,
            });
        }
        if samples.len() < 2 || (closed && samples.len() < 3) {
            continue;
        }
        if samples
            .windows(2)
            .all(|window| window[0].point.distance_to(window[1].point) <= options.dedupe)
        {
            continue;
        }
        // 开链若首尾在数值上已经重合（marching 提前停），补一个闭环标记。
        if !closed
            && samples.len() >= 4
            && samples[0]
                .point
                .distance_to(samples[samples.len() - 1].point)
                <= (global_scale * 1e-6).max(options.tolerance * 100.0)
        {
            closed = true;
            let first = samples[0];
            let last_index = samples.len() - 1;
            samples[last_index] = first;
        }
        curves.push(NumericCurve {
            samples,
            closed,
            bounded: chain.bounded,
        });
    }

    if curves.is_empty() {
        if stats.coincident_pairs > 0 {
            warnings.push(
                "coincident: 两张曲面在重叠 patch 上法向平行且距离为零（重合/部分重合），\
                 交线不唯一，不伪造曲线"
                    .to_string(),
            );
        } else if stats.tangential > 0 {
            warnings.push(
                "tangent: 两曲面在参数域内相切/法向平行，未找到横截交线（不伪造曲线）".to_string(),
            );
        } else if degenerate_stop || stats.degenerate > 0 {
            warnings.push(
                "degenerate: 交线在奇异点/零法向处退化，未能得到有效点列（不伪造曲线）".to_string(),
            );
        } else {
            warnings.push(
                "no-intersection: 参数窗口内未找到两曲面交线（patch 剔除/种子搜索为空）"
                    .to_string(),
            );
        }
    } else {
        if boundary_hit {
            let artificial = first_domain.artificial_u
                || first_domain.artificial_v
                || second_domain.artificial_u
                || second_domain.artificial_v;
            if artificial {
                warnings.push(
                    "unbounded: 交线在人工参数窗口边界被截断（bounded=false），窗口外可能继续延伸"
                        .to_string(),
                );
            } else {
                warnings.push(
                    "truncated: 交线在曲面参数域边界被截断（bounded=false，裁剪交给上层）"
                        .to_string(),
                );
            }
        }
        if degenerate_stop {
            warnings.push(
                "degenerate: marching 在法向平行/校正失败处提前终止（该侧不伪造后续段）"
                    .to_string(),
            );
        }
        if stats.tangential > 0 {
            warnings.push(
                "tangential: 存在法向平行的种子/端点，交线在相切邻域退化，已跳过不伪造".to_string(),
            );
        }
        warnings.push(
            "approximate: 一般曲面交线由 Bezier patch 种子 + 切向 marching + 两曲面 Newton 投影数值得到（残差在容差内）"
                .to_string(),
        );
    }
    let mut unique: Vec<String> = Vec::with_capacity(warnings.len());
    for warning in warnings {
        if !unique.contains(&warning) {
            unique.push(warning);
        }
    }
    NumericResult {
        curves,
        warnings: unique,
    }
}

/* ───────────────────────── 工作参数域 ───────────────────────── */

/// 曲面是“相对可参照几何”的有限参考盒。
///
/// 平面无有限范围（`None`）；圆柱/圆锥/拉伸的轴向无界方向用 `v = 0` 处的
/// 横截面估计；NURBS 用控制点凸包（保守）；其余采样自然域。
pub(crate) fn reference_box(surface: &Surface) -> Option<Aabb> {
    match surface {
        Surface::Plane(_) => None,
        Surface::Sphere(sphere) => Some(Aabb::from_point(sphere.center).expand(sphere.radius)),
        Surface::Torus(torus) => {
            Some(Aabb::from_point(torus.center).expand(torus.major_radius + torus.minor_radius))
        }
        Surface::Nurbs(nurbs) => {
            let mut bounds = Aabb::empty();
            for row in &nurbs.control_points {
                for point in row {
                    bounds = bounds.union(Aabb::from_point(*point));
                }
            }
            bounds.is_finite().then_some(bounds)
        }
        _ => sample_reference_box(surface),
    }
}

fn sample_reference_box(surface: &Surface) -> Option<Aabb> {
    let (u_range, v_range) = surface_domain(surface)?;
    let u_range = finite_range_or_zero(u_range);
    let v_range = finite_range_or_zero(v_range);
    let mut bounds = Aabb::empty();
    for i in 0..=16 {
        for j in 0..=8 {
            let u = lerp(u_range[0], u_range[1], i as f64 / 16.0);
            let v = lerp(v_range[0], v_range[1], j as f64 / 8.0);
            if let Ok(point) = evaluate_surface(surface, u, v) {
                bounds = bounds.union(Aabb::from_point(point));
            }
        }
    }
    bounds.is_finite().then_some(bounds)
}

fn finite_range_or_zero(range: [f64; 2]) -> [f64; 2] {
    if range[0].is_finite() && range[1].is_finite() {
        range
    } else {
        [0.0, 0.0]
    }
}

fn build_domains(
    first: &Surface,
    second: &Surface,
    options: &SsOptions,
) -> Result<(ParamDomain, ParamDomain), String> {
    let first_box = reference_box(first);
    let second_box = reference_box(second);
    let mut hint = match (first_box, second_box) {
        (Some(a), Some(b)) => a.union(b),
        (Some(a), None) => a,
        (None, Some(b)) => b,
        (None, None) => {
            return Err(
                "两张曲面都没有有限几何范围（例如平面×平面），无法建立数值求交窗口".to_string(),
            )
        }
    };
    if !hint.is_finite() {
        return Err("曲面参考包围盒不是有限值，无法建立数值求交窗口".to_string());
    }
    let scale = hint_diagonal(hint).max(1e-9);
    // 两曲面都带无界参数方向（如平面 × 无界拉伸）：真实交线可能无界，扩大一个
    // 自身尺度作为截断窗口；窗口边界会触发 unbounded warning。
    if has_unbounded_direction(first) && has_unbounded_direction(second) {
        hint = hint.expand(scale.max(1.0));
    }
    hint = hint.expand(scale * 1e-3 + options.tolerance * 100.0);
    let first_domain = domain_for(first, hint, options)?;
    let second_domain = domain_for(second, hint, options)?;
    Ok((first_domain, second_domain))
}

fn has_unbounded_direction(surface: &Surface) -> bool {
    match surface_domain(surface) {
        None => true,
        Some((u, v)) => {
            !(u[0].is_finite() && u[1].is_finite() && v[0].is_finite() && v[1].is_finite())
        }
    }
}

pub(crate) fn domain_for(
    surface: &Surface,
    hint: Aabb,
    options: &SsOptions,
) -> Result<ParamDomain, String> {
    let (periodic_u, periodic_v) = is_periodic(surface);
    let hint_scale = hint_diagonal(hint).max(1e-9);
    let margin = hint_scale * 0.05 + options.tolerance * 100.0;
    match surface {
        Surface::Plane(plane) => {
            let x_axis = plane.x_axis;
            let y_axis = plane.normal.cross(plane.x_axis);
            let mut u = [f64::INFINITY, f64::NEG_INFINITY];
            let mut v = [f64::INFINITY, f64::NEG_INFINITY];
            for corner in aabb_corners(hint) {
                let local = corner - plane.origin;
                let (pu, pv) = solve_plane_parameters(local, x_axis, y_axis)
                    .ok_or_else(|| "平面参数基退化，无法由参考盒反解参数".to_string())?;
                u = [u[0].min(pu), u[1].max(pu)];
                v = [v[0].min(pv), v[1].max(pv)];
            }
            Ok(ParamDomain {
                u: expand_range(u, margin),
                v: expand_range(v, margin),
                periodic_u,
                periodic_v,
                artificial_u: true,
                artificial_v: true,
            })
        }
        Surface::Cylinder(cylinder) => {
            let axis = cylinder
                .axis
                .normalized()
                .ok_or_else(|| "圆柱轴为零向量，无法建立参数窗口".to_string())?;
            Ok(ParamDomain {
                u: natural_range(surface, true)?,
                v: axial_window(hint, cylinder.origin, axis, margin),
                periodic_u,
                periodic_v,
                artificial_u: false,
                artificial_v: true,
            })
        }
        Surface::Cone(cone) => {
            let axis = cone
                .axis
                .normalized()
                .ok_or_else(|| "圆锥轴为零向量，无法建立参数窗口".to_string())?;
            Ok(ParamDomain {
                u: natural_range(surface, true)?,
                v: axial_window(hint, cone.apex, axis, margin),
                periodic_u,
                periodic_v,
                artificial_u: false,
                artificial_v: true,
            })
        }
        Surface::Revolution(revolution) => {
            let (u, v) = surface_domain(surface).ok_or_else(|| "旋转曲面缺少参数域".to_string())?;
            if !(u[0].is_finite() && u[1].is_finite() && v[0].is_finite() && v[1].is_finite()) {
                return Err("旋转曲面的自然参数域应为有限值".to_string());
            }
            // 闭合轮廓（起止点重合）绕轴旋转后 v 方向也是闭合的；geom-core 的
            // `periodic()` 只声明 u，这里按几何补上 v 的周期性，避免 marching 在
            // 轮廓缝合处被误判为“参数域边界”而截断闭环。
            let closed_profile = profile_is_closed(&revolution.curve);
            Ok(ParamDomain {
                u: valid_range(u, "u")?,
                v: valid_range(v, "v")?,
                periodic_u,
                periodic_v: periodic_v || closed_profile,
                artificial_u: false,
                artificial_v: false,
            })
        }
        Surface::Sphere(_) | Surface::Torus(_) => {
            let (u, v) =
                surface_domain(surface).ok_or_else(|| "曲面缺少参数域（球/圆环）".to_string())?;
            if !(u[0].is_finite() && u[1].is_finite() && v[0].is_finite() && v[1].is_finite()) {
                return Err("球/圆环曲面的自然参数域应为有限值".to_string());
            }
            Ok(ParamDomain {
                u: valid_range(u, "u")?,
                v: valid_range(v, "v")?,
                periodic_u,
                periodic_v,
                artificial_u: false,
                artificial_v: false,
            })
        }
        Surface::Nurbs(nurbs) => {
            let u = nurbs
                .knot_domain_u()
                .ok_or_else(|| "NURBS 曲面缺少 u 参数域（结点不足）".to_string())?;
            let v = nurbs
                .knot_domain_v()
                .ok_or_else(|| "NURBS 曲面缺少 v 参数域（结点不足）".to_string())?;
            Ok(ParamDomain {
                u: valid_range(u, "u")?,
                v: valid_range(v, "v")?,
                periodic_u,
                periodic_v,
                artificial_u: false,
                artificial_v: false,
            })
        }
        Surface::Extrusion(extrusion) => {
            let (_, natural_v) =
                surface_domain(surface).ok_or_else(|| "拉伸曲面缺少轮廓参数域".to_string())?;
            let v = valid_range(natural_v, "v")?;
            let vector = extrusion.vector;
            let length_squared = vector.length_squared();
            if !length_squared.is_finite() || length_squared <= 0.0 {
                return Err("拉伸方向为零向量，无法建立参数窗口".to_string());
            }
            let v_mid = 0.5 * (v[0] + v[1]);
            let u_anchor = extrusion.u_domain.map_or(0.0, |domain| domain[0]);
            let profile = evaluate_surface(surface, u_anchor, v_mid)
                .map_err(|error| format!("拉伸轮廓求值失败：{error}"))?;
            let mut low = f64::INFINITY;
            let mut high = f64::NEG_INFINITY;
            for corner in aabb_corners(hint) {
                let fraction = (corner - profile).dot(vector) / length_squared;
                let parameter = match extrusion.u_domain {
                    Some([start, end]) => start + fraction * (end - start),
                    None => fraction,
                };
                low = low.min(parameter);
                high = high.max(parameter);
            }
            let u = match extrusion.u_domain {
                Some([start, end]) => {
                    let clipped = [low.max(start), high.min(end)];
                    if clipped[0] >= clipped[1] {
                        return Err("拉伸曲面与参考盒在 u 方向没有重叠".to_string());
                    }
                    expand_range(clipped, margin)
                }
                None => expand_range([low, high], margin),
            };
            // 闭合轮廓沿 vector 拉伸后 v 方向几何闭合（筒状），同上补周期性。
            let closed_profile = profile_is_closed(&extrusion.profile);
            Ok(ParamDomain {
                u,
                v: expand_range(v, margin * 0.1),
                periodic_u,
                periodic_v: periodic_v || closed_profile,
                artificial_u: extrusion.u_domain.is_none(),
                artificial_v: false,
            })
        }
    }
}

/// 轮廓曲线是否几何闭合（起止点重合），用于给旋转/拉伸曲面补 v 方向周期性。
fn profile_is_closed(curve: &geom_core::Curve) -> bool {
    let Some(domain) = any_domain(curve) else {
        return false;
    };
    match (
        evaluate_any(curve, domain[0]),
        evaluate_any(curve, domain[1]),
    ) {
        (Ok(start), Ok(end)) => start.distance_to(end) <= 1e-9 * (1.0 + start.to_vec3().length()),
        _ => false,
    }
}

fn natural_range(surface: &Surface, u_direction: bool) -> Result<[f64; 2], String> {
    let (u, v) = surface_domain(surface).ok_or_else(|| "曲面缺少参数域".to_string())?;
    let range = if u_direction { u } else { v };
    valid_range(range, if u_direction { "u" } else { "v" })
}

fn valid_range(range: [f64; 2], name: &str) -> Result<[f64; 2], String> {
    if !range[0].is_finite() || !range[1].is_finite() || range[1] <= range[0] {
        return Err(format!("参数域 {name} 非法：{:?}", range));
    }
    Ok(range)
}

fn axial_window(hint: Aabb, origin: Point3, axis: Vec3, margin: f64) -> [f64; 2] {
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    for corner in aabb_corners(hint) {
        let value = (corner - origin).dot(axis);
        low = low.min(value);
        high = high.max(value);
    }
    expand_range([low, high], margin)
}

fn solve_plane_parameters(local: Vec3, x_axis: Vec3, y_axis: Vec3) -> Option<(f64, f64)> {
    let gxx = x_axis.dot(x_axis);
    let gxy = x_axis.dot(y_axis);
    let gyy = y_axis.dot(y_axis);
    let determinant = gxx * gyy - gxy * gxy;
    if determinant.abs() <= 1e-30 {
        return None;
    }
    let bx = local.dot(x_axis);
    let by = local.dot(y_axis);
    Some((
        (bx * gyy - by * gxy) / determinant,
        (by * gxx - bx * gxy) / determinant,
    ))
}

fn expand_range(range: [f64; 2], margin: f64) -> [f64; 2] {
    let margin = margin.max(1e-12);
    [range[0] - margin, range[1] + margin]
}

pub(crate) fn aabb_corners(bounds: Aabb) -> [Point3; 8] {
    let xs = [bounds.min[0], bounds.max[0]];
    let ys = [bounds.min[1], bounds.max[1]];
    let zs = [bounds.min[2], bounds.max[2]];
    let mut corners = [Point3::ORIGIN; 8];
    let mut index = 0;
    for x in xs {
        for y in ys {
            for z in zs {
                corners[index] = Point3::new(x, y, z);
                index += 1;
            }
        }
    }
    corners
}

pub(crate) fn hint_diagonal(bounds: Aabb) -> f64 {
    let extents = [
        bounds.max[0] - bounds.min[0],
        bounds.max[1] - bounds.min[1],
        bounds.max[2] - bounds.min[2],
    ];
    (extents[0] * extents[0] + extents[1] * extents[1] + extents[2] * extents[2]).sqrt()
}

/* ───────────────────────── Bezier patch 分解 ───────────────────────── */

/// 曲面参数矩形 patch（AABB 保守包围 + 中心点用于投影初值）。
#[derive(Clone, Copy, Debug)]
pub(crate) struct Patch {
    pub(crate) u: [f64; 2],
    pub(crate) v: [f64; 2],
    pub(crate) bbox: Aabb,
    pub(crate) center_params: (f64, f64),
    pub(crate) degenerate: bool,
}

impl Patch {
    fn diagonal(self) -> f64 {
        hint_diagonal(self.bbox)
    }
}

pub(crate) fn build_patches(
    surface: &Surface,
    domain: &ParamDomain,
    options: &SsOptions,
) -> Result<Vec<Patch>, String> {
    let max_patches = options.max_patches.max(1);
    if let Surface::Nurbs(nurbs) = surface {
        if let Some(patches) = exact_nurbs_patches(nurbs) {
            if !patches.is_empty() && patches.len() <= max_patches {
                return Ok(patches);
            }
        }
    }
    let (mut cells_u, mut cells_v) = default_cells(surface);
    while cells_u.saturating_mul(cells_v) > max_patches {
        if cells_u >= cells_v && cells_u > 1 {
            cells_u -= 1;
        } else if cells_v > 1 {
            cells_v -= 1;
        } else {
            break;
        }
    }
    let mut patches = Vec::with_capacity(cells_u * cells_v);
    for i in 0..cells_u {
        for j in 0..cells_v {
            let u0 = domain.u[0] + domain.span_u() * i as f64 / cells_u as f64;
            let u1 = domain.u[0] + domain.span_u() * (i + 1) as f64 / cells_u as f64;
            let v0 = domain.v[0] + domain.span_v() * j as f64 / cells_v as f64;
            let v1 = domain.v[0] + domain.span_v() * (j + 1) as f64 / cells_v as f64;
            let u = [u0, u1];
            let v = [v0, v1];
            let bbox = sample_patch_bbox(surface, u, v)?;
            let center_params = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
            let degenerate = patch_is_collapsed(bbox);
            patches.push(Patch {
                u,
                v,
                bbox,
                center_params,
                degenerate,
            });
        }
    }
    Ok(patches)
}

/// 为射线/求交粗筛建立参数 patch：NURBS 优先精确 Bezier 分解，解析曲面/旋转/
/// 拉伸按工作参数域切网格。
///
/// `hint` 是调用方给的参考包围盒（例如射线搜索段），与曲面自身的有限参考盒
/// 合并后用于给无界方向（拉伸 u、圆柱/圆锥 v）反推有限窗口。**这是内部粗筛
/// 接口**：patch 的 AABB 只保证保守，不承诺是最紧包围盒。
pub(crate) fn patches_with_hint(
    surface: &Surface,
    hint: Option<Aabb>,
    max_patches: usize,
) -> Option<Vec<Patch>> {
    let own = reference_box(surface);
    let hint = match (own, hint) {
        (Some(own), Some(hint)) => own.union(hint),
        (Some(own), None) => own,
        (None, Some(hint)) => hint,
        (None, None) => return None,
    };
    if !hint.is_finite() {
        return None;
    }
    let scale = hint_diagonal(hint).max(1e-9);
    let hint = hint.expand(scale * 1e-3 + 1e-12);
    let options = SsOptions {
        max_patches: max_patches.max(1),
        ..SsOptions::default()
    };
    let domain = domain_for(surface, hint, &options).ok()?;
    build_patches(surface, &domain, &options).ok()
}

fn patch_is_collapsed(bbox: Aabb) -> bool {
    let extents = [
        bbox.max[0] - bbox.min[0],
        bbox.max[1] - bbox.min[1],
        bbox.max[2] - bbox.min[2],
    ];
    extents.iter().all(|extent| *extent <= 1e-12)
}

fn default_cells(surface: &Surface) -> (usize, usize) {
    match surface {
        Surface::Nurbs(nurbs) => {
            let rows = nurbs.control_points.len();
            let columns = nurbs.control_points.first().map_or(0, Vec::len);
            let cells_u = nonzero_spans(&nurbs.knots_u, nurbs.degree_u, rows)
                .len()
                .clamp(1, 8);
            let cells_v = nonzero_spans(&nurbs.knots_v, nurbs.degree_v, columns)
                .len()
                .clamp(1, 8);
            (cells_u, cells_v)
        }
        Surface::Plane(_) => (4, 4),
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) => (8, 4),
        Surface::Torus(_) => (8, 8),
        // 轮廓参数方向给 4 段；u（旋转角）整周 8 段。
        Surface::Revolution(_) => (8, 4),
        Surface::Extrusion(_) => (4, 4),
    }
}

/// 5×5 采样 + 半格边距的保守 AABB（用于解析/旋转/拉伸与 NURBS 回退）。
fn sample_patch_bbox(surface: &Surface, u: [f64; 2], v: [f64; 2]) -> Result<Aabb, String> {
    let mut points: Vec<Point3> = Vec::with_capacity((BOX_SAMPLES + 1) * (BOX_SAMPLES + 1));
    for i in 0..=BOX_SAMPLES {
        for j in 0..=BOX_SAMPLES {
            let u_value = lerp(u[0], u[1], i as f64 / BOX_SAMPLES as f64);
            let v_value = lerp(v[0], v[1], j as f64 / BOX_SAMPLES as f64);
            let point = evaluate_surface(surface, u_value, v_value)
                .map_err(|error| format!("曲面 patch 采样失败：{error}"))?;
            points.push(point);
        }
    }
    let stride = BOX_SAMPLES + 1;
    let mut max_edge: f64 = 0.0;
    for i in 0..=BOX_SAMPLES {
        for j in 0..=BOX_SAMPLES {
            let index = i * stride + j;
            if i < BOX_SAMPLES {
                max_edge = max_edge.max(points[index].distance_to(points[index + stride]));
            }
            if j < BOX_SAMPLES {
                max_edge = max_edge.max(points[index].distance_to(points[index + 1]));
            }
        }
    }
    let bounds =
        Aabb::from_points(&points).ok_or_else(|| "曲面 patch 采样点不是有限值".to_string())?;
    Ok(bounds.expand(max_edge * 0.5 + 1e-12))
}

/// NURBS 的精确 Bezier patch 分解：内部结点提升到重数 = 次数，张量积后每个
/// patch 的控制点网就是有理 Bezier 控制网，其凸包是保守 AABB。
fn exact_nurbs_patches(nurbs: &NurbsSurface) -> Option<Vec<Patch>> {
    let surface = Surface::Nurbs(nurbs.clone());
    let mut net = homogeneous_control_net(nurbs);
    let mut knots_u = nurbs.knots_u.clone();
    let mut knots_v = nurbs.knots_v.clone();
    promote_direction(nurbs.degree_u, &mut knots_u, &mut net, 0)?;
    promote_direction(nurbs.degree_v, &mut knots_v, &mut net, 1)?;
    let rows = net.len();
    let columns = net.first()?.len();
    let spans_u = nonzero_spans(&knots_u, nurbs.degree_u, rows);
    let spans_v = nonzero_spans(&knots_v, nurbs.degree_v, columns);
    if spans_u.is_empty() || spans_v.is_empty() {
        return None;
    }
    if spans_u.len() * nurbs.degree_u + 1 != rows || spans_v.len() * nurbs.degree_v + 1 != columns {
        return None;
    }
    let mut patches = Vec::with_capacity(spans_u.len() * spans_v.len());
    for (iu, range_u) in spans_u.iter().enumerate() {
        for (iv, range_v) in spans_v.iter().enumerate() {
            let mut bbox = Aabb::empty();
            for di in 0..=nurbs.degree_u {
                for dj in 0..=nurbs.degree_v {
                    let control = net[iu * nurbs.degree_u + di][iv * nurbs.degree_v + dj];
                    if !control.iter().all(|value| value.is_finite()) || control[3] <= 0.0 {
                        return None;
                    }
                    let point = Point3::new(
                        control[0] / control[3],
                        control[1] / control[3],
                        control[2] / control[3],
                    );
                    bbox = bbox.union(Aabb::from_point(point));
                }
            }
            if !bbox.is_finite() {
                return None;
            }
            let range_u = [range_u.0, range_u.1];
            let range_v = [range_v.0, range_v.1];
            let center_params = (
                0.5 * (range_u[0] + range_u[1]),
                0.5 * (range_v[0] + range_v[1]),
            );
            // 中心点只用于确认 patch 可求值（真正的投影初值用参数中心）。
            evaluate_surface(&surface, center_params.0, center_params.1).ok()?;
            patches.push(Patch {
                u: range_u,
                v: range_v,
                bbox,
                center_params,
                degenerate: patch_is_collapsed(bbox),
            });
        }
    }
    Some(patches)
}

fn homogeneous_control_net(nurbs: &NurbsSurface) -> Vec<Vec<[f64; 4]>> {
    nurbs
        .control_points
        .iter()
        .enumerate()
        .map(|(i, row)| {
            row.iter()
                .enumerate()
                .map(|(j, point)| {
                    let weight = if nurbs.rational {
                        nurbs.weights[i][j]
                    } else {
                        1.0
                    };
                    [point.x * weight, point.y * weight, point.z * weight, weight]
                })
                .collect()
        })
        .collect()
}

fn promote_direction(
    degree: usize,
    knots: &mut Vec<f64>,
    net: &mut Vec<Vec<[f64; 4]>>,
    axis: usize,
) -> Option<()> {
    let count = if axis == 0 {
        net.len()
    } else {
        net.first()?.len()
    };
    if degree == 0 || count < degree + 1 {
        return None;
    }
    if knots.len() != count + degree + 1 {
        return None;
    }
    let start = knots[degree];
    let end = knots[count];
    if !start.is_finite() || !end.is_finite() || end <= start {
        return None;
    }
    if multiplicity(knots, start) != degree + 1 || multiplicity(knots, end) != degree + 1 {
        return None;
    }
    let mut distinct: Vec<f64> = Vec::new();
    for value in &knots[degree + 1..count] {
        if *value > start && *value < end && !distinct.iter().any(|existing| existing == value) {
            distinct.push(*value);
        }
    }
    distinct.sort_by(|left, right| left.total_cmp(right));
    for value in distinct {
        let existing = multiplicity(knots, value);
        if existing > degree {
            return None;
        }
        if existing == degree {
            continue;
        }
        for _ in existing..degree {
            insert_net_once(net, degree, knots, value, axis);
        }
    }
    Some(())
}

/// 在二维齐次控制网的一个方向插入一次结点。
fn insert_net_once(
    net: &mut Vec<Vec<[f64; 4]>>,
    degree: usize,
    knots: &mut Vec<f64>,
    value: f64,
    axis: usize,
) {
    let count = if axis == 0 {
        net.len()
    } else {
        net.first().map_or(0, Vec::len)
    };
    if count < degree + 1 {
        return;
    }
    let n = count - 1;
    let span = find_span(n, degree, value, knots);
    let mult = multiplicity(knots, value);
    if mult >= degree {
        return;
    }
    let front = span - degree + 1;
    let back_start = span - mult + 1;
    if axis == 0 {
        let columns = net.first().map_or(0, Vec::len);
        let mut expanded: Vec<Vec<[f64; 4]>> = vec![vec![[0.0; 4]; columns]; n + 2];
        for (index, row) in net.iter().enumerate().take(front) {
            expanded[index] = row.clone();
        }
        for (index, row) in net.iter().enumerate().skip(back_start.saturating_sub(1)) {
            if index > n {
                break;
            }
            expanded[index + 1] = row.clone();
        }
        for index in front..=span.saturating_sub(mult) {
            let denominator = knots[index + degree] - knots[index];
            let alpha = if denominator == 0.0 {
                0.0
            } else {
                (value - knots[index]) / denominator
            };
            let previous = net[index - 1].clone();
            let current = &net[index];
            for (column, value_slot) in expanded[index].iter_mut().enumerate() {
                *value_slot = combine_homogeneous(current[column], previous[column], alpha);
            }
        }
        *net = expanded;
    } else {
        let rows = net.len();
        let mut expanded: Vec<Vec<[f64; 4]>> = vec![vec![[0.0; 4]; n + 2]; rows];
        for (row_index, row) in net.iter().enumerate() {
            for (index, cell) in row.iter().enumerate().take(front) {
                expanded[row_index][index] = *cell;
            }
            for (index, cell) in row.iter().enumerate().skip(back_start.saturating_sub(1)) {
                if index > n {
                    break;
                }
                expanded[row_index][index + 1] = *cell;
            }
            for index in front..=span.saturating_sub(mult) {
                let denominator = knots[index + degree] - knots[index];
                let alpha = if denominator == 0.0 {
                    0.0
                } else {
                    (value - knots[index]) / denominator
                };
                expanded[row_index][index] = combine_homogeneous(row[index], row[index - 1], alpha);
            }
        }
        *net = expanded;
    }
    let mut expanded_knots = Vec::with_capacity(knots.len() + 1);
    expanded_knots.extend_from_slice(&knots[..=span]);
    expanded_knots.push(value);
    expanded_knots.extend_from_slice(&knots[span + 1..]);
    *knots = expanded_knots;
}

fn combine_homogeneous(current: [f64; 4], previous: [f64; 4], alpha: f64) -> [f64; 4] {
    let mut out = [0.0; 4];
    for ((slot, current), previous) in out.iter_mut().zip(current).zip(previous) {
        *slot = alpha * current + (1.0 - alpha) * previous;
    }
    out
}

/* ───────────────────────── 投影与 Newton/LM ───────────────────────── */

/// 点到曲面最近点（Gauss-Newton，参数按域跨度缩放）。
fn project_point(
    surface: &Surface,
    domain: &ParamDomain,
    target: Point3,
    seed: (f64, f64),
    max_iterations: usize,
) -> Option<(f64, f64, f64)> {
    let (mut u, mut v) = domain.fix(seed.0, seed.1);
    let mut partials = eval_partials(surface, u, v)?;
    let mut best = (u, v, partials.point.distance_to(target));
    let scale_u = domain.span_u();
    let scale_v = domain.span_v();
    let tolerance = 1e-15 * (1.0 + target.to_vec3().length());
    for _ in 0..max_iterations {
        if best.2 <= tolerance {
            break;
        }
        let residual = partials.point - target;
        let j_u = partials.du * scale_u;
        let j_v = partials.dv * scale_v;
        let a = j_u.dot(j_u);
        let b = j_u.dot(j_v);
        let c = j_v.dot(j_v);
        let g_u = residual.dot(j_u);
        let g_v = residual.dot(j_v);
        let determinant = a * c - b * b;
        let (mut step_u, mut step_v);
        if determinant.abs() <= 1e-30 * (a * c).max(1.0) {
            let gradient = (g_u * g_u + g_v * g_v).sqrt().max(1e-300);
            step_u = -g_u / gradient * 0.05;
            step_v = -g_v / gradient * 0.05;
        } else {
            step_u = (-c * g_u + b * g_v) / determinant;
            step_v = (b * g_u - a * g_v) / determinant;
        }
        step_u = step_u.clamp(-0.5, 0.5);
        step_v = step_v.clamp(-0.5, 0.5);
        if step_u.abs() + step_v.abs() < 1e-16 {
            break;
        }
        let candidate = domain.fix(u + step_u * scale_u, v + step_v * scale_v);
        let candidate_partials = eval_partials(surface, candidate.0, candidate.1)?;
        let candidate_distance = candidate_partials.point.distance_to(target);
        if candidate_distance + 1e-16 < best.2 {
            u = candidate.0;
            v = candidate.1;
            best = (u, v, candidate_distance);
            partials = candidate_partials;
            continue;
        }
        let half = domain.fix(u + step_u * 0.5 * scale_u, v + step_v * 0.5 * scale_v);
        if half == (u, v) {
            break;
        }
        let half_partials = eval_partials(surface, half.0, half.1)?;
        let half_distance = half_partials.point.distance_to(target);
        if half_distance + 1e-16 < best.2 {
            u = half.0;
            v = half.1;
            best = (u, v, half_distance);
            partials = half_partials;
            continue;
        }
        break;
    }
    Some(best)
}

fn eval_partials(surface: &Surface, u: f64, v: f64) -> Option<SurfacePartials> {
    surface_derivatives(surface, u, v).ok()
}

/// 两曲面上的一个交点状态。
#[derive(Clone, Copy, Debug)]
struct JointState {
    u1: f64,
    v1: f64,
    u2: f64,
    v2: f64,
    point: Point3,
    distance: f64,
    tangent: Vec3,
    normal_angle: f64,
    transverse: bool,
}

fn eval_joint(
    first: &Surface,
    second: &Surface,
    u1: f64,
    v1: f64,
    u2: f64,
    v2: f64,
) -> Option<JointState> {
    let a = eval_partials(first, u1, v1)?;
    let b = eval_partials(second, u2, v2)?;
    let normal1 = a.du.cross(a.dv).normalized();
    let normal2 = b.du.cross(b.dv).normalized();
    let (tangent, normal_angle, transverse) = match (normal1, normal2) {
        (Some(normal1), Some(normal2)) => {
            let cross = normal1.cross(normal2);
            let angle = normal1.dot(normal2).clamp(-1.0, 1.0).acos();
            (
                cross.normalized().unwrap_or(Vec3::ZERO),
                angle,
                cross.length() > 0.0,
            )
        }
        _ => (Vec3::ZERO, std::f64::consts::FRAC_PI_2, false),
    };
    Some(JointState {
        u1,
        v1,
        u2,
        v2,
        point: a.point,
        distance: a.point.distance_to(b.point),
        tangent,
        normal_angle,
        transverse,
    })
}

/// 4 变量 Newton/LM：解 `S1(u1,v1) - S2(u2,v2) = 0`（3 方程 4 未知，解集是
/// 交线本身；LM 阻尼 + 最小范数步保证停在离初值最近的交点）。
fn refine_joint(
    first: &Surface,
    first_domain: &ParamDomain,
    second: &Surface,
    second_domain: &ParamDomain,
    start: (f64, f64, f64, f64),
    max_iterations: usize,
    tolerance: f64,
) -> Option<JointState> {
    let (mut u1, mut v1) = first_domain.fix(start.0, start.1);
    let (mut u2, mut v2) = second_domain.fix(start.2, start.3);
    let scale_u1 = first_domain.span_u();
    let scale_v1 = first_domain.span_v();
    let scale_u2 = second_domain.span_u();
    let scale_v2 = second_domain.span_v();
    let target = (tolerance * 1e-4).max(1e-13);
    let initial = eval_joint(first, second, u1, v1, u2, v2)?;
    let mut current = initial;
    if current.distance <= target {
        return Some(current);
    }
    let mut lambda = 1e-8_f64;
    for iteration in 0..max_iterations {
        let a = eval_partials(first, u1, v1)?;
        let b = eval_partials(second, u2, v2)?;
        let residual = a.point - b.point;
        if residual.length() <= target {
            return eval_joint(first, second, u1, v1, u2, v2);
        }
        if iteration >= 5 && residual.length() > initial.distance * 0.75 {
            break;
        }
        let columns = [
            a.du * scale_u1,
            a.dv * scale_v1,
            -(b.du * scale_u2),
            -(b.dv * scale_v2),
        ];
        let mut normal_matrix = [[0.0_f64; 4]; 4];
        for row in 0..4 {
            for column in 0..4 {
                normal_matrix[row][column] = columns[row].dot(columns[column]);
            }
        }
        let mut gradient = [0.0_f64; 4];
        for row in 0..4 {
            gradient[row] = columns[row].dot(residual);
        }
        let mut accepted = false;
        for _ in 0..10 {
            let mut damped = normal_matrix;
            for (index, row) in damped.iter_mut().enumerate() {
                row[index] += lambda * normal_matrix[index][index].abs().max(1e-12);
            }
            let rhs = [-gradient[0], -gradient[1], -gradient[2], -gradient[3]];
            let Some(step) = solve4(damped, rhs) else {
                lambda = (lambda * 10.0).min(1e12);
                continue;
            };
            let step = [
                step[0].clamp(-0.5, 0.5),
                step[1].clamp(-0.5, 0.5),
                step[2].clamp(-0.5, 0.5),
                step[3].clamp(-0.5, 0.5),
            ];
            if step.iter().all(|value| value.abs() < 1e-16) {
                break;
            }
            let candidate = (
                first_domain.fix(u1 + step[0] * scale_u1, v1 + step[1] * scale_v1),
                second_domain.fix(u2 + step[2] * scale_u2, v2 + step[3] * scale_v2),
            );
            let Some(candidate_state) = eval_joint(
                first,
                second,
                candidate.0 .0,
                candidate.0 .1,
                candidate.1 .0,
                candidate.1 .1,
            ) else {
                break;
            };
            if candidate_state.distance < current.distance {
                u1 = candidate.0 .0;
                v1 = candidate.0 .1;
                u2 = candidate.1 .0;
                v2 = candidate.1 .1;
                current = candidate_state;
                lambda = (lambda * 0.3).max(1e-14);
                accepted = true;
                break;
            }
            lambda = (lambda * 10.0).min(1e12);
        }
        if !accepted {
            break;
        }
        if current.distance <= target {
            break;
        }
    }
    Some(current)
}

fn solve4(mut matrix: [[f64; 4]; 4], mut rhs: [f64; 4]) -> Option<[f64; 4]> {
    for column in 0..4 {
        let mut pivot = column;
        for row in column + 1..4 {
            if matrix[row][column].abs() > matrix[pivot][column].abs() {
                pivot = row;
            }
        }
        if matrix[pivot][column].abs() <= 1e-300 {
            return None;
        }
        if pivot != column {
            matrix.swap(column, pivot);
            rhs.swap(column, pivot);
        }
        let diagonal = matrix[column][column];
        for row in column + 1..4 {
            let factor = matrix[row][column] / diagonal;
            if factor == 0.0 {
                continue;
            }
            for slot in column..4 {
                matrix[row][slot] -= factor * matrix[column][slot];
            }
            rhs[row] -= factor * rhs[column];
        }
    }
    let mut solution = [0.0_f64; 4];
    for row in (0..4).rev() {
        let mut sum = rhs[row];
        for column in row + 1..4 {
            sum -= matrix[row][column] * solution[column];
        }
        solution[row] = sum / matrix[row][row];
    }
    solution
        .iter()
        .all(|value| value.is_finite())
        .then_some(solution)
}

/* ───────────────────────── 种子 ───────────────────────── */

#[derive(Clone, Copy, Debug, Default)]
struct SeedStats {
    tangential: usize,
    coincident_pairs: usize,
    degenerate: usize,
    truncated: usize,
}

#[allow(clippy::too_many_arguments)]
fn collect_seeds(
    first: &Surface,
    first_domain: &ParamDomain,
    second: &Surface,
    second_domain: &ParamDomain,
    patches_first: &[Patch],
    patches_second: &[Patch],
    options: &SsOptions,
) -> (Vec<JointState>, SeedStats) {
    let mut stats = SeedStats::default();
    let tree = Bvh::build(patches_second.iter().map(|patch| patch.bbox).collect());
    let transverse_limit = options.tangent_tolerance.max(1e-9);
    let projection_iterations = options.max_iterations.min(16);
    // 预计算每个 patch 的 3×3 采样点：既用于“采样点集最近距离”预筛（避免对
    // 明明相距很远的 patch 对做昂贵的最近点/Newton），也直接作为种子候选。
    let first_samples: Vec<Option<Vec<SeedSample>>> = patches_first
        .iter()
        .map(|patch| patch_seed_samples(first, patch))
        .collect();
    let second_samples: Vec<Option<Vec<SeedSample>>> = patches_second
        .iter()
        .map(|patch| patch_seed_samples(second, patch))
        .collect();
    let mut seeds: Vec<JointState> = Vec::new();
    let mut attempts = 0usize;
    for (patch_index, patch_first) in patches_first.iter().enumerate() {
        if patch_first.degenerate {
            continue;
        }
        let Some(a_samples) = first_samples[patch_index].as_ref() else {
            stats.degenerate += 1;
            continue;
        };
        let seed_radius = 0.5 * patch_first.diagonal() + options.tolerance * 100.0;
        let mut candidates = Vec::new();
        tree.query(patch_first.bbox, &mut candidates);
        candidates.sort_unstable();
        for index in candidates {
            let patch_second = &patches_second[index];
            if patch_second.degenerate {
                continue;
            }
            let Some(b_samples) = second_samples[index].as_ref() else {
                stats.degenerate += 1;
                continue;
            };
            // 若两 patch 的采样点集最近距离大于“两 patch 采样能覆盖的半格跨度
            // 之和”，则交线不可能同时穿过这两个 patch，直接跳过（保守预筛）。
            let mut min_grid_distance = f64::INFINITY;
            for a in a_samples {
                for b in b_samples {
                    min_grid_distance = min_grid_distance.min(a.point.distance_to(b.point));
                }
            }
            let grid_threshold = 0.4 * (patch_first.diagonal() + patch_second.diagonal())
                + options.tolerance * 100.0;
            if min_grid_distance > grid_threshold {
                continue;
            }
            let mut all_close = true;
            let mut all_parallel = true;
            let mut saw_normal = false;
            for sample in a_samples {
                if attempts >= MAX_SEED_ATTEMPTS {
                    stats.truncated += 1;
                    break;
                }
                attempts += 1;
                let (u1, v1) = (sample.u, sample.v);
                let Some((u2, v2, projected_distance)) = project_point(
                    second,
                    second_domain,
                    sample.point,
                    patch_second.center_params,
                    projection_iterations,
                ) else {
                    stats.degenerate += 1;
                    continue;
                };
                let close = projected_distance <= options.tolerance * 10.0;
                all_close &= close;
                let (normal1, normal2) =
                    match (eval_partials(first, u1, v1), eval_partials(second, u2, v2)) {
                        (Some(a), Some(b)) => {
                            (a.du.cross(a.dv).normalized(), b.du.cross(b.dv).normalized())
                        }
                        _ => (None, None),
                    };
                let sine = match (normal1, normal2) {
                    (Some(normal1), Some(normal2)) => {
                        saw_normal = true;
                        normal1.cross(normal2).length()
                    }
                    _ => {
                        all_parallel = false;
                        continue;
                    }
                };
                all_parallel &= sine <= 1e-6;
                if projected_distance > seed_radius + 1e-12 {
                    continue;
                }
                let Some(state) = refine_joint(
                    first,
                    first_domain,
                    second,
                    second_domain,
                    (u1, v1, u2, v2),
                    options.max_iterations,
                    options.tolerance,
                ) else {
                    stats.degenerate += 1;
                    continue;
                };
                if state.distance > options.tolerance {
                    continue;
                }
                if !state.transverse || state.tangent.length() < 0.5 {
                    stats.tangential += 1;
                    continue;
                }
                // 法向夹角接近 0 或 π 都表示两曲面相切（平行）。
                let normal_parallel = state
                    .normal_angle
                    .min(std::f64::consts::PI - state.normal_angle);
                if normal_parallel <= transverse_limit {
                    stats.tangential += 1;
                    continue;
                }
                seeds.push(state);
            }
            if saw_normal && all_close && all_parallel {
                stats.coincident_pairs += 1;
            }
        }
        if stats.truncated > 0 {
            break;
        }
    }
    // 同一点附近（相邻 patch 边界/同一个 cell）只保留一个种子。
    seeds.sort_by(|left, right| compare_points(Some(left.point), Some(right.point)));
    let mut unique: Vec<JointState> = Vec::with_capacity(seeds.len());
    let duplicate_tolerance = (options.dedupe * 10.0).max(options.tolerance * 100.0);
    for seed in seeds {
        if unique
            .iter()
            .any(|existing| existing.point.distance_to(seed.point) <= duplicate_tolerance)
        {
            continue;
        }
        unique.push(seed);
    }
    (unique, stats)
}

/// patch 上的 3×3 种子采样点（参数 + 3D 点）。
#[derive(Clone, Copy, Debug)]
struct SeedSample {
    u: f64,
    v: f64,
    point: Point3,
}

fn patch_seed_samples(surface: &Surface, patch: &Patch) -> Option<Vec<SeedSample>> {
    let mut samples = Vec::with_capacity(SEED_FRACTIONS.len() * SEED_FRACTIONS.len());
    for fraction_u in SEED_FRACTIONS {
        for fraction_v in SEED_FRACTIONS {
            let u = lerp(patch.u[0], patch.u[1], fraction_u);
            let v = lerp(patch.v[0], patch.v[1], fraction_v);
            let point = evaluate_surface(surface, u, v).ok()?;
            samples.push(SeedSample { u, v, point });
        }
    }
    Some(samples)
}

fn compare_points(a: Option<Point3>, b: Option<Point3>) -> std::cmp::Ordering {
    let key = |point: Option<Point3>| {
        point.map_or((f64::INFINITY, f64::INFINITY, f64::INFINITY), |value| {
            (value.x, value.y, value.z)
        })
    };
    let (ax, ay, az) = key(a);
    let (bx, by, bz) = key(b);
    ax.total_cmp(&bx)
        .then_with(|| ay.total_cmp(&by))
        .then_with(|| az.total_cmp(&bz))
}

fn seed_covered(seed: &JointState, chains: &[RawChain], h: f64, tolerance: f64) -> bool {
    let radius = h * 1.25 + tolerance * 100.0;
    let direction = seed.tangent.normalized();
    for chain in chains {
        for sample in &chain.states {
            if sample.point.distance_to(seed.point) > radius {
                continue;
            }
            match (direction, sample.tangent.normalized()) {
                (Some(a), Some(b)) if a.dot(b).abs() > 0.9 => return true,
                (None, _) => return true,
                _ => {}
            }
        }
    }
    false
}

/* ───────────────────────── marching ───────────────────────── */

#[derive(Clone, Debug)]
struct RawChain {
    states: Vec<JointState>,
    closed: bool,
    bounded: bool,
    boundary: bool,
    degenerate: bool,
}

struct MarchLeg {
    states: Vec<JointState>,
    closed: bool,
    boundary: bool,
    degenerate: bool,
}

#[allow(clippy::too_many_arguments)]
fn march_chain(
    first: &Surface,
    first_domain: &ParamDomain,
    second: &Surface,
    second_domain: &ParamDomain,
    seed: &JointState,
    h0: f64,
    h_min: f64,
    h_max: f64,
    options: &SsOptions,
) -> Option<RawChain> {
    let direction = seed.tangent.normalized()?;
    let forward = march_leg(
        first,
        first_domain,
        second,
        second_domain,
        seed,
        direction,
        h0,
        h_min,
        h_max,
        options,
    );
    if forward.closed {
        return Some(RawChain {
            states: forward.states,
            closed: true,
            bounded: true,
            boundary: false,
            degenerate: false,
        });
    }
    let backward = march_leg(
        first,
        first_domain,
        second,
        second_domain,
        seed,
        -direction,
        h0,
        h_min,
        h_max,
        options,
    );
    let (states, closed, boundary, degenerate) = if backward.closed {
        (
            backward.states,
            true,
            backward.boundary,
            backward.degenerate,
        )
    } else {
        let mut states: Vec<JointState> = backward.states.iter().rev().copied().collect();
        states.extend(forward.states.iter().skip(1).copied());
        (
            states,
            false,
            forward.boundary || backward.boundary,
            forward.degenerate || backward.degenerate,
        )
    };
    if states.len() < 2 {
        return None;
    }
    Some(RawChain {
        states,
        closed,
        bounded: !boundary,
        boundary,
        degenerate,
    })
}

#[allow(clippy::too_many_arguments)]
fn march_leg(
    first: &Surface,
    first_domain: &ParamDomain,
    second: &Surface,
    second_domain: &ParamDomain,
    seed: &JointState,
    initial_tangent: Vec3,
    h0: f64,
    h_min: f64,
    h_max: f64,
    options: &SsOptions,
) -> MarchLeg {
    let mut states = vec![*seed];
    // 曲面法向叉积给的是“几何切向”，方向符号由 marching 方向单独决定；
    // 这样正向/反向都能用同一套角度/闭环判定（否则反向一步就转 180°）。
    let direction_sign = if initial_tangent.dot(seed.tangent) < 0.0 {
        -1.0
    } else {
        1.0
    };
    let mut tangent = seed.tangent.normalized().unwrap_or(initial_tangent);
    let mut h = h0;
    let mut closed = false;
    let mut boundary = false;
    let mut degenerate = false;
    let mut tiny_steps = 0usize;
    let mut steps = 0usize;
    while steps < MAX_MARCH_STEPS {
        let current = *states.last().expect("marching 至少有一个状态");
        if tangent.length() < 0.5 {
            degenerate = true;
            break;
        }
        // 接近种子时按剩余弧长收缩步长（0.5×gap），避免跨过种子后反复绕圈。
        // 只有“朝种子方向走”时才收缩，防止把恰好在附近经过的分支误当闭环。
        let current_gap = current.point.distance_to(seed.point);
        let toward_seed = (seed.point - current.point)
            .normalized()
            .is_some_and(|to_seed| (tangent * direction_sign).dot(to_seed) > 0.0);
        let approaching = steps >= CLOSURE_MIN_STEPS && current_gap < 4.0 * h && toward_seed;
        let mut local_h = if approaching {
            (current_gap * 0.5).min(h).max(h_min)
        } else {
            h
        };
        let mut accepted: Option<(JointState, f64)> = None;
        for _ in 0..MAX_CORRECTOR_TRIES {
            if local_h < h_min {
                break;
            }
            let midpoint_target = current.point + tangent * (direction_sign * local_h * 0.5);
            let Some(midpoint) = correct_target(
                first,
                first_domain,
                second,
                second_domain,
                midpoint_target,
                &current,
                options,
            ) else {
                local_h *= 0.5;
                continue;
            };
            let mut midpoint_tangent = midpoint.tangent;
            if midpoint_tangent.length() < 0.5 {
                local_h *= 0.5;
                continue;
            }
            // 对齐到种子的几何切向（不是 marching 方向）。
            if midpoint_tangent.dot(tangent) < 0.0 {
                midpoint_tangent = -midpoint_tangent;
            }
            let target = current.point + midpoint_tangent * (direction_sign * local_h);
            let Some(mut next) = correct_target(
                first,
                first_domain,
                second,
                second_domain,
                target,
                &midpoint,
                options,
            ) else {
                local_h *= 0.5;
                continue;
            };
            if next.tangent.length() < 0.5 {
                local_h *= 0.5;
                continue;
            }
            if next.tangent.dot(tangent) < 0.0 {
                next.tangent = -next.tangent;
            }
            let angle = tangent.dot(next.tangent).clamp(-1.0, 1.0).acos();
            if angle > MAX_TURN {
                local_h *= 0.5;
                continue;
            }
            accepted = Some((next, angle));
            break;
        }
        let Some((next, angle)) = accepted else {
            degenerate = true;
            break;
        };
        h = local_h;
        // 参数域边界：真实域边界与人工窗口都截断。
        if first_domain.on_boundary(next.u1, next.v1) || second_domain.on_boundary(next.u2, next.v2)
        {
            if next.point.distance_to(current.point) > options.dedupe {
                states.push(next);
            }
            boundary = true;
            break;
        }
        // 闭环：回到种子附近且切向一致；吸附到种子（末点与首点完全一致）。
        if steps >= CLOSURE_MIN_STEPS {
            let gap = next.point.distance_to(seed.point);
            let aligned = next.tangent.dot(seed.tangent) > 0.2;
            let snap = global_snap_tolerance(h_min, options);
            if aligned && gap <= snap {
                states.push(*seed);
                closed = true;
                break;
            }
        }
        // 连续“几乎不动”的步长说明进入了相切/奇异邻域（数值接触斑），
        // 显式停止，避免在极小区间里空转成千上万步。
        if next.point.distance_to(current.point) <= h_min * 8.0 {
            tiny_steps += 1;
            if tiny_steps >= 32 {
                degenerate = true;
                break;
            }
        } else {
            tiny_steps = 0;
        }
        if next.point.distance_to(current.point) > options.dedupe {
            states.push(next);
        }
        if angle > MAX_TURN * 0.6 {
            h = (h * 0.6).max(h_min);
        } else if angle < MAX_TURN * 0.15 {
            h = (h * 1.5).min(h_max);
        }
        tangent = next.tangent;
        steps += 1;
    }
    MarchLeg {
        states,
        closed,
        boundary,
        degenerate,
    }
}

fn global_snap_tolerance(h_min: f64, options: &SsOptions) -> f64 {
    (options.tolerance * 10.0).max(h_min * 20.0).max(1e-12)
}

#[allow(clippy::too_many_arguments)]
fn correct_target(
    first: &Surface,
    first_domain: &ParamDomain,
    second: &Surface,
    second_domain: &ParamDomain,
    target: Point3,
    from: &JointState,
    options: &SsOptions,
) -> Option<JointState> {
    let mut seed_first = (from.u1, from.v1);
    let mut seed_second = (from.u2, from.v2);
    let mut query = target;
    for _ in 0..2 {
        let (u1, v1, _) = project_point(
            first,
            first_domain,
            query,
            seed_first,
            options.max_iterations,
        )?;
        let first_point = evaluate_surface(first, u1, v1).ok()?;
        let (u2, v2, _) = project_point(
            second,
            second_domain,
            first_point,
            seed_second,
            options.max_iterations,
        )?;
        query = evaluate_surface(second, u2, v2).ok()?;
        seed_first = (u1, v1);
        seed_second = (u2, v2);
    }
    let refined = refine_joint(
        first,
        first_domain,
        second,
        second_domain,
        (seed_first.0, seed_first.1, seed_second.0, seed_second.1),
        options.max_iterations,
        options.tolerance,
    )?;
    if refined.distance <= options.tolerance {
        Some(refined)
    } else {
        None
    }
}

/* ───────────────────────── 拼接 / 去重 ───────────────────────── */

/// 链端点（点 + 指向链外的切向）。
#[derive(Clone, Copy)]
struct ChainEnd {
    point: Point3,
    outward: Vec3,
}

fn chain_end(chain: &RawChain, at_start: bool) -> Option<ChainEnd> {
    let states = &chain.states;
    if states.len() < 2 {
        return None;
    }
    let (point, neighbor) = if at_start {
        (states[0].point, states[1].point)
    } else {
        (
            states[states.len() - 1].point,
            states[states.len() - 2].point,
        )
    };
    Some(ChainEnd {
        point,
        outward: (point - neighbor).normalized()?,
    })
}

fn reversed_chain(chain: &RawChain) -> RawChain {
    let mut states = chain.states.clone();
    states.reverse();
    RawChain {
        states,
        closed: chain.closed,
        bounded: chain.bounded,
        boundary: chain.boundary,
        degenerate: chain.degenerate,
    }
}

fn merge_tolerance(first: &RawChain, second: &RawChain, global_scale: f64) -> f64 {
    let step = median_step(first).min(median_step(second));
    let step = if step.is_finite() && step > 0.0 {
        step
    } else {
        global_scale * 1e-3
    };
    (step * 8.0).clamp(global_scale * 1e-6, global_scale * 0.08)
}

fn median_step(chain: &RawChain) -> f64 {
    let mut steps: Vec<f64> = chain
        .states
        .windows(2)
        .map(|window| window[0].point.distance_to(window[1].point))
        .filter(|step| step.is_finite() && *step > 0.0)
        .collect();
    if steps.is_empty() {
        return f64::INFINITY;
    }
    steps.sort_by(|left, right| left.total_cmp(right));
    steps[steps.len() / 2]
}

/// 尝试把两段开链在端点处按“切向相反（链内方向连续）”拼起来。
fn try_merge(first: &RawChain, second: &RawChain, tolerance: f64) -> Option<RawChain> {
    if first.closed || second.closed {
        return None;
    }
    let first_ends = [
        (false, chain_end(first, false)?),
        (true, chain_end(first, true)?),
    ];
    let second_ends = [
        (false, chain_end(second, false)?),
        (true, chain_end(second, true)?),
    ];
    let mut best: Option<((bool, bool), f64)> = None;
    for (reverse_first, end_first) in first_ends {
        for (reverse_second, end_second) in second_ends {
            let gap = end_first.point.distance_to(end_second.point);
            if gap > tolerance {
                continue;
            }
            let alignment = end_first.outward.dot(end_second.outward);
            if alignment > -0.9 {
                continue;
            }
            let score = -gap + alignment * tolerance * 0.01;
            if best.map_or(true, |(_, current)| score > current) {
                best = Some(((reverse_first, reverse_second), score));
            }
        }
    }
    let ((reverse_first, reverse_second), _) = best?;
    let orient = |chain: &RawChain, reverse: bool| {
        if reverse {
            reversed_chain(chain)
        } else {
            chain.clone()
        }
    };
    let mut head = orient(first, reverse_first);
    let tail = orient(second, reverse_second);
    let joint_gap = head
        .states
        .last()
        .expect("开链至少两点")
        .point
        .distance_to(tail.states[0].point);
    if joint_gap <= tolerance * 0.01 {
        head.states.extend(tail.states.iter().skip(1).copied());
    } else {
        head.states.extend(tail.states.iter().copied());
    }
    head.boundary = first.boundary || second.boundary;
    head.degenerate = first.degenerate || second.degenerate;
    head.bounded = !head.boundary;
    // 合并后若首尾相接，形成闭环。
    if let (Some(start), Some(end)) = (chain_end(&head, true), chain_end(&head, false)) {
        let gap = start.point.distance_to(end.point);
        if gap <= tolerance && start.outward.dot(end.outward) < -0.9 {
            let first_state = head.states[0];
            let last_index = head.states.len() - 1;
            head.states[last_index] = first_state;
            head.closed = true;
            head.bounded = true;
            head.boundary = false;
        }
    }
    Some(head)
}

fn assemble_chains(chains: Vec<RawChain>, global_scale: f64, options: &SsOptions) -> Vec<RawChain> {
    let mut pool: Vec<Option<RawChain>> = chains.into_iter().map(Some).collect();
    loop {
        let mut choice: Option<(usize, usize, RawChain)> = None;
        for i in 0..pool.len() {
            let Some(first) = pool[i].as_ref() else {
                continue;
            };
            for (j, second_slot) in pool.iter().enumerate().skip(i + 1) {
                let Some(second) = second_slot.as_ref() else {
                    continue;
                };
                let tolerance = merge_tolerance(first, second, global_scale);
                if let Some(merged) = try_merge(first, second, tolerance) {
                    choice = Some((i, j, merged));
                    break;
                }
            }
            if choice.is_some() {
                break;
            }
        }
        match choice {
            Some((i, j, merged)) => {
                pool[i] = None;
                pool[j] = Some(merged);
            }
            None => break,
        }
    }
    // 单链自闭合检查（marching 未吸附但首尾已在数值上重合）。
    let mut result: Vec<RawChain> = Vec::new();
    for chain in pool.into_iter().flatten() {
        let mut chain = chain;
        if !chain.closed {
            if let (Some(start), Some(end)) = (chain_end(&chain, true), chain_end(&chain, false)) {
                let gap = start.point.distance_to(end.point);
                let tolerance = (global_scale * 1e-6).max(options.tolerance * 100.0);
                if gap <= tolerance && start.outward.dot(end.outward) < -0.9 {
                    let first_state = chain.states[0];
                    let last_index = chain.states.len() - 1;
                    chain.states[last_index] = first_state;
                    chain.closed = true;
                    chain.bounded = true;
                    chain.boundary = false;
                }
            }
        }
        if chain.states.len() >= 2 {
            result.push(chain);
        }
    }
    result
}

fn dedupe_chains(chains: Vec<RawChain>, global_scale: f64, options: &SsOptions) -> Vec<RawChain> {
    let mut sorted: Vec<RawChain> = chains;
    sorted.sort_by(|left, right| {
        let left_length = polyline_length(left);
        let right_length = polyline_length(right);
        right_length.total_cmp(&left_length).then_with(|| {
            compare_points(
                left.states.first().map(|state| state.point),
                right.states.first().map(|state| state.point),
            )
        })
    });
    let mut kept: Vec<RawChain> = Vec::new();
    for chain in sorted {
        if chain.states.len() < 2 {
            continue;
        }
        if chain_covered(&chain, &kept, global_scale, options) {
            continue;
        }
        kept.push(chain);
    }
    kept
}

fn chain_covered(
    chain: &RawChain,
    kept: &[RawChain],
    global_scale: f64,
    options: &SsOptions,
) -> bool {
    if chain.states.len() < 3 {
        return false;
    }
    let probes = [0usize, chain.states.len() / 2, chain.states.len() - 1];
    let base_radius = (global_scale * 1e-6).max(options.tolerance * 100.0);
    for probe in probes {
        let state = &chain.states[probe];
        let direction = state.tangent.normalized();
        let mut covered = false;
        for existing in kept {
            let radius = base_radius.max(median_step(existing) * 3.0);
            for sample in &existing.states {
                if sample.point.distance_to(state.point) > radius {
                    continue;
                }
                match (direction, sample.tangent.normalized()) {
                    (Some(a), Some(b)) if a.dot(b).abs() > 0.9 => {
                        covered = true;
                        break;
                    }
                    _ => {}
                }
            }
            if covered {
                break;
            }
        }
        if !covered {
            return false;
        }
    }
    true
}

fn polyline_length(chain: &RawChain) -> f64 {
    let mut length = 0.0;
    for window in chain.states.windows(2) {
        length += window[0].point.distance_to(window[1].point);
    }
    length
}

fn estimate_scale(first: &[Patch], second: &[Patch]) -> f64 {
    let mut bounds = Aabb::empty();
    for patch in first.iter().chain(second.iter()) {
        bounds = bounds.union(patch.bbox);
    }
    let diagonal = hint_diagonal(bounds);
    if diagonal.is_finite() && diagonal > 0.0 {
        diagonal
    } else {
        1.0
    }
}

fn lerp(a: f64, b: f64, fraction: f64) -> f64 {
    a + (b - a) * fraction
}

#[cfg(test)]
mod tests {
    use super::*;
    use geom_core::NurbsSurface;

    /// 标准有理 biquadratic 单位球：u 整周（4 段）、v 南北极（2 段）。
    fn rational_sphere() -> NurbsSurface {
        let cosine = std::f64::consts::FRAC_PI_4.cos();
        // 经线半圆的两段 90° 有理二次弧：角点控制多边形 (0,-1),(1,-1),(1,0),(1,1),(0,1)。
        let phi = [
            (0.0, -1.0, 1.0),
            (1.0, -1.0, cosine),
            (1.0, 0.0, 1.0),
            (1.0, 1.0, cosine),
            (0.0, 1.0, 1.0),
        ];
        // u 方向有理整圆控制多边形（含 45° 角点 (1,1)）。
        let polygon = [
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
        let weights = [1.0, cosine, 1.0, cosine, 1.0, cosine, 1.0, cosine, 1.0];
        let mut control_points = Vec::new();
        let mut surface_weights = Vec::new();
        for (index, (x, y)) in polygon.iter().enumerate() {
            let row = phi
                .iter()
                .map(|(radial, height, _)| Point3::new(radial * x, radial * y, *height))
                .collect::<Vec<_>>();
            control_points.push(row);
            surface_weights.push(
                phi.iter()
                    .map(|(_, _, weight)| weights[index] * weight)
                    .collect::<Vec<_>>(),
            );
        }
        NurbsSurface {
            degree_u: 2,
            degree_v: 2,
            knots_u: vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
            knots_v: vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
            control_points,
            weights: surface_weights,
            rational: true,
            periodic_u: true,
            periodic_v: false,
        }
    }

    #[test]
    fn bezier_patch_count_for_rational_sphere() {
        // u 4 段 × v 2 段 = 8 个有理 Bezier patch。
        let nurbs = rational_sphere();
        let patches = exact_nurbs_patches(&nurbs).expect("有理球应可精确分解");
        assert_eq!(patches.len(), 8);
        for patch in &patches {
            assert!(patch.bbox.is_finite());
            assert!(patch.diagonal() > 0.0);
        }
    }

    #[test]
    fn plane_parameters_round_trip() {
        let x_axis = Vec3::new(1.0, 1.0, 0.0);
        let y_axis = Vec3::new(-1.0, 1.0, 0.0);
        let local = x_axis * 2.5 + y_axis * -0.75;
        let (u, v) = solve_plane_parameters(local, x_axis, y_axis).unwrap();
        assert!((u - 2.5).abs() < 1e-12);
        assert!((v + 0.75).abs() < 1e-12);
    }

    #[test]
    fn solve4_matches_small_system() {
        let matrix = [
            [2.0, 1.0, 0.0, 0.0],
            [1.0, 3.0, 1.0, 0.0],
            [0.0, 1.0, 4.0, 1.0],
            [0.0, 0.0, 1.0, 2.0],
        ];
        let rhs = [1.0, 2.0, 3.0, 4.0];
        let solution = solve4(matrix, rhs).unwrap();
        for (row, value) in rhs.iter().enumerate() {
            let mut sum = 0.0;
            for (column, coefficient) in matrix[row].iter().enumerate() {
                sum += coefficient * solution[column];
            }
            assert!((sum - value).abs() < 1e-12);
        }
    }
}
