//! 曲面**精确归一化**（G-3b）：`cone / torus / revolution / extrusion` →
//! 有理/多项式 NURBS。
//!
//! 为什么需要：布尔（`geom_adv::boolean_curved`）的分类/分裂/S-S 求交/装配
//! 都已覆盖 NURBS，但四种「非解析」曲面的参数化方向各不相同——`extrusion`
//! 的周期在 `v`（轮廓闭环），`revolution/cone/torus` 的周期在 `u`（旋转角），
//! `torus` 两个方向都周期。归一化把它们**精确**（不是拟合）写成 NURBS，
//! 参数化约定与 [`geom_nurbs::evaluate_surface`] 完全一致，因此：
//!
//! - 值的误差只来自浮点舍入（转换本身是恒等式，见各分支推导）；
//! - 面的自然域语义不变（`u`/`v` 的含义、范围都不变——归一化不做方向交换）；
//! - `v` 方向的周期信息保留在 NURBS 的结点/控制点里（几何闭合）。
//!
//! 精确表示：
//!
//! | 曲面 | 次数 | 推导 |
//! | --- | --- | --- |
//! | `Extrusion` `S = P(v) + vec·f(u)` | `(deg P, 1)` | `u` 线性（两个控制行），`v` 用轮廓曲线的精确 NURBS |
//! | `Revolution` `S = O + Rot(θ(u))·(P(v) − O)` | `(2, deg P)` | `u` 有理二次整圆（每段 ≤ 90°，权重 cos(Δ/2)）；控制点按径向缩放 `sec(Δ/2)` 再旋转 |
//! | `Cone` `S = apex + axis·v + radial(u)·(v·tanα)` | `(2, 1)` | `u` 有理二次整圆，`v` 线性（顶点行退化但精确） |
//! | `Torus` `S = center + radial(u)·(R + r cos v) + axis·(r sin v)` | `(2, 2)` | `u`/`v` 各一条有理二次整圆，权重相乘、控制点按 `(radial, axial)` 复合 |
//!
//! 无界参数方向（`cone` 的 `v`、`extrusion` 的 `u`）必须由调用方给出有限
//! 区间；[`surfaces_to_nurbs`] 用**引用该曲面的所有面的记录自然域**取并集，
//! 推不出来时返回 `surface-normalize.domain`（不猜域）。

use std::f64::consts::{FRAC_PI_2, TAU};

use geom_core::brep::Brep;
use geom_core::curve::Curve;
use geom_core::math::{Point3, Vec3};
use geom_core::surface::NurbsSurface;
use geom_core::Surface;

use crate::error::{OpsError, OpsResult};

/// 有理二次整圆每段的张角上限：`θ < π` 才有正权重，取 90° 留足数值余量。
const ARC_SEGMENT: f64 = FRAC_PI_2;

/// 曲面是否需要归一化（四种非解析类型）。
pub fn needs_normalize(surface: &Surface) -> bool {
    matches!(
        surface,
        Surface::Cone(_) | Surface::Torus(_) | Surface::Revolution(_) | Surface::Extrusion(_)
    )
}

/// 把 Brep 里所有 `cone / torus / revolution / extrusion` 曲面**精确**替换成
/// 等价的 NURBS 曲面；其余曲面（plane/cylinder/sphere/NURBS）原样保留。
///
/// 参数化（`u`/`v` 的含义与范围）不变：面的 `natural_domain` 仍然有效，
/// 3D 曲线/pcurve 也不需要改写。无界参数方向由引用该曲面的面的记录自然域
/// 推出有限区间（并集）；推不出来时报 `surface-normalize.domain`。
pub fn surfaces_to_nurbs(brep: &Brep) -> OpsResult<Brep> {
    let mut output = brep.clone();
    for surface_index in 0..brep.surfaces.len() {
        let surface = &brep.surfaces[surface_index];
        if !needs_normalize(surface) {
            continue;
        }
        // 无界参数方向：用所有引用该曲面的面的记录自然域取并集。
        let mut u_bounds: Option<[f64; 2]> = None;
        let mut v_bounds: Option<[f64; 2]> = None;
        for (face_index, face) in brep.faces.iter().enumerate() {
            if face.surface != surface_index {
                continue;
            }
            if let Some(domain) = brep.face_natural_domain(face_index) {
                if domain.is_valid() {
                    u_bounds = Some(merge_range(u_bounds, domain.u));
                    v_bounds = Some(merge_range(v_bounds, domain.v));
                }
            }
        }
        let converted = surface_to_nurbs(surface, u_bounds, v_bounds)?;
        output.surfaces[surface_index] = converted;
    }
    Ok(output)
}

/// 单张曲面的精确 NURBS 表示。
///
/// `u_range` / `v_range` 只用于**无界**参数方向（`cone` 的 `v`、`extrusion`
/// 的 `u`）：有界方向一律用曲面自身记录的自然域。非目标类型原样返回。
pub fn surface_to_nurbs(
    surface: &Surface,
    u_range: Option<[f64; 2]>,
    v_range: Option<[f64; 2]>,
) -> OpsResult<Surface> {
    match surface {
        Surface::Cone(cone) => {
            let v = require_range(v_range, "cone 的 v（轴向坐标）")?;
            Ok(Surface::Nurbs(cone_to_nurbs(cone, v)?))
        }
        Surface::Torus(torus) => Ok(Surface::Nurbs(torus_to_nurbs(torus)?)),
        Surface::Revolution(revolution) => {
            let v = revolution
                .v_domain
                .or_else(|| revolution.curve.domain())
                .ok_or_else(|| {
                    OpsError::new("surface-normalize.domain", "revolution 的轮廓参数域非法")
                })?;
            let full_u = revolution.u_domain.unwrap_or([0.0, TAU]);
            // 部分角旋转面（例如 `revolve_surface(..., angle = π)`，其 `u_domain = None`、
            // 实际角范围记在 face `natural_domain.u`）：按 `u_range` 只构造对应张角的有界
            // NURBS（`periodic_u = false`），而不是铺成整周 2π 周期面；否则相邻半环带面
            // 在归一化后重叠成两张完整环面，S-S 会产出重合交线并触发事件爆炸。
            let u = match u_range {
                Some(range)
                    if valid_range(range)
                        && (map_parameter(range[1], full_u, [0.0, TAU])
                            - map_parameter(range[0], full_u, [0.0, TAU]))
                        .abs()
                            <= TAU + 1e-12 =>
                {
                    range
                }
                _ => full_u,
            };
            Ok(Surface::Nurbs(revolution_to_nurbs(revolution, u, v)?))
        }
        Surface::Extrusion(extrusion) => {
            let u = match extrusion.u_domain.or(u_range) {
                Some(range) if valid_range(range) => range,
                _ => {
                    return Err(OpsError::new(
                        "surface-normalize.domain",
                        "extrusion 的 u（拉伸方向）无界且没有有限的面自然域；\
                         无法确定归一化区间",
                    ))
                }
            };
            let v = extrusion
                .v_domain
                .or_else(|| extrusion.profile.domain())
                .ok_or_else(|| {
                    OpsError::new("surface-normalize.domain", "extrusion 的轮廓参数域非法")
                })?;
            Ok(Surface::Nurbs(extrusion_to_nurbs(extrusion, u, v)?))
        }
        other => Ok(other.clone()),
    }
}

/* ───────────────────────── 各曲面 → NURBS ───────────────────────── */

fn extrusion_to_nurbs(
    extrusion: &geom_core::surface::ExtrusionSurface,
    u_range: [f64; 2],
    v_range: [f64; 2],
) -> OpsResult<NurbsSurface> {
    let profile = profile_nurbs(&extrusion.profile, v_range)?;
    // f(u) = u（无显式 u_domain）或 map(u, u_domain, [0,1])，都关于 u 线性。
    let fraction = |u: f64| match extrusion.u_domain {
        Some(domain) => map_parameter(u, domain, [0.0, 1.0]),
        None => u,
    };
    let vector = extrusion.vector;
    let stations = [u_range[0], u_range[1]];
    let mut control_points = Vec::with_capacity(2);
    let mut weights = Vec::with_capacity(2);
    for station in stations {
        let offset = vector * fraction(station);
        control_points.push(
            profile
                .points
                .iter()
                .map(|point| *point + offset)
                .collect::<Vec<_>>(),
        );
        weights.push(profile.weights.clone());
    }
    Ok(NurbsSurface {
        degree_u: 1,
        degree_v: profile.degree,
        knots_u: vec![u_range[0], u_range[0], u_range[1], u_range[1]],
        knots_v: profile.knots,
        control_points,
        weights,
        rational: true,
        periodic_u: false,
        periodic_v: false,
    })
}

fn revolution_to_nurbs(
    revolution: &geom_core::surface::RevolutionSurface,
    u_range: [f64; 2],
    v_range: [f64; 2],
) -> OpsResult<NurbsSurface> {
    let axis = revolution.axis_direction.normalized().ok_or_else(|| {
        OpsError::new(
            "surface-normalize.revolution-axis",
            "旋转轴方向不能是零向量",
        )
    })?;
    let origin = revolution.axis_origin;
    let profile = profile_nurbs(&revolution.curve, v_range)?;
    // 表面 u → 旋转角：按曲面自身的 `u_domain`（缺省 [0, 2π]）线性映射到 [0, 2π]；
    // 当 `u_range` 是其子区间（例如部分角旋转面 [0, π]）时，只构造对应张角圆弧。
    let full_u = revolution.u_domain.unwrap_or([0.0, TAU]);
    let start_angle = map_parameter(u_range[0], full_u, [0.0, TAU]);
    let end_angle = map_parameter(u_range[1], full_u, [0.0, TAU]);
    let sweep = end_angle - start_angle;
    let arc = rational_arc(start_angle, sweep)?;
    let arc_knots = map_knots(&arc.knots, [0.0, arc.span], u_range);
    // 轮廓控制点分解成轴向 + 径向分量；径向按圆控制点的 sec 缩放并旋转。
    let mut radial = Vec::with_capacity(profile.points.len());
    let mut axial = Vec::with_capacity(profile.points.len());
    for point in &profile.points {
        let relative = *point - origin;
        let along = axis * relative.dot(axis);
        axial.push(along);
        radial.push(relative - along);
    }
    let mut control_points = Vec::with_capacity(arc.controls.len());
    let mut weights = Vec::with_capacity(arc.controls.len());
    for &(angle, scale, weight) in &arc.controls {
        let mut row = Vec::with_capacity(profile.points.len());
        let mut row_weights = Vec::with_capacity(profile.points.len());
        for (index, _) in profile.points.iter().enumerate() {
            let rotated = rotate_around_axis(radial[index], axis, angle) * scale;
            row.push(origin + axial[index] + rotated);
            row_weights.push(weight * profile.weights[index]);
        }
        control_points.push(row);
        weights.push(row_weights);
    }
    Ok(NurbsSurface {
        degree_u: 2,
        degree_v: profile.degree,
        knots_u: arc_knots,
        knots_v: profile.knots,
        control_points,
        weights,
        rational: true,
        periodic_u: arc.periodic,
        periodic_v: false,
    })
}

fn cone_to_nurbs(
    cone: &geom_core::surface::ConeSurface,
    v_range: [f64; 2],
) -> OpsResult<NurbsSurface> {
    let axis = cone
        .axis
        .normalized()
        .ok_or_else(|| OpsError::new("surface-normalize.cone-axis", "圆锥轴方向不能是零向量"))?;
    let x_axis = cone.x_axis.normalized().ok_or_else(|| {
        OpsError::new(
            "surface-normalize.cone-x-axis",
            "圆锥参考轴方向不能是零向量",
        )
    })?;
    let y_axis = axis.cross(x_axis);
    let tangent = cone.half_angle.tan();
    let arc = rational_arc(0.0, TAU)?;
    let stations = [v_range[0], v_range[1]];
    let mut control_points = Vec::with_capacity(arc.controls.len());
    let mut weights = Vec::with_capacity(arc.controls.len());
    for &(angle, scale, weight) in &arc.controls {
        let radial = x_axis * angle.cos() + y_axis * angle.sin();
        let mut row = Vec::with_capacity(stations.len());
        for station in stations {
            row.push(cone.apex + axis * station + radial * (scale * station * tangent));
        }
        control_points.push(row);
        weights.push(vec![weight; stations.len()]);
    }
    Ok(NurbsSurface {
        degree_u: 2,
        degree_v: 1,
        knots_u: arc.knots,
        knots_v: vec![v_range[0], v_range[0], v_range[1], v_range[1]],
        control_points,
        weights,
        rational: true,
        periodic_u: true,
        periodic_v: false,
    })
}

fn torus_to_nurbs(torus: &geom_core::surface::TorusSurface) -> OpsResult<NurbsSurface> {
    let axis = torus
        .axis
        .normalized()
        .ok_or_else(|| OpsError::new("surface-normalize.torus-axis", "圆环轴方向不能是零向量"))?;
    let x_axis = torus.x_axis.normalized().ok_or_else(|| {
        OpsError::new(
            "surface-normalize.torus-x-axis",
            "圆环参考轴方向不能是零向量",
        )
    })?;
    let y_axis = axis.cross(x_axis);
    let u_arc = rational_arc(0.0, TAU)?;
    let v_arc = rational_arc(0.0, TAU)?;
    // 小圆控制点：相对小圆圆心 (R, 0) 的 (径向, 轴向) 分量。
    let minor: Vec<(f64, f64, f64)> = v_arc
        .controls
        .iter()
        .map(|&(angle, scale, weight)| {
            (
                torus.major_radius + scale * torus.minor_radius * angle.cos(),
                scale * torus.minor_radius * angle.sin(),
                weight,
            )
        })
        .collect();
    let mut control_points = Vec::with_capacity(u_arc.controls.len());
    let mut weights = Vec::with_capacity(u_arc.controls.len());
    for &(angle, scale, weight) in &u_arc.controls {
        let radial = x_axis * angle.cos() + y_axis * angle.sin();
        let mut row = Vec::with_capacity(minor.len());
        let mut row_weights = Vec::with_capacity(minor.len());
        for &(minor_radial, minor_axial, minor_weight) in &minor {
            row.push(torus.center + radial * (scale * minor_radial) + axis * minor_axial);
            row_weights.push(weight * minor_weight);
        }
        control_points.push(row);
        weights.push(row_weights);
    }
    Ok(NurbsSurface {
        degree_u: 2,
        degree_v: 2,
        knots_u: u_arc.knots,
        knots_v: v_arc.knots,
        control_points,
        weights,
        rational: true,
        periodic_u: true,
        periodic_v: true,
    })
}

/* ───────────────────────── 曲线 → NURBS ───────────────────────── */

/// 轮廓曲线在 **`target_range` 参数**下的精确 NURBS。
///
/// 轮廓曲线的自然参数域可能和曲面 `v` 的域不同（`revolution.v_domain` /
/// `extrusion.v_domain`）：此时按仿射映射搬结点，表示仍然精确。
struct ProfileNurbs {
    degree: usize,
    knots: Vec<f64>,
    points: Vec<Point3>,
    weights: Vec<f64>,
}

fn profile_nurbs(curve: &Curve, target_range: [f64; 2]) -> OpsResult<ProfileNurbs> {
    let mut nurbs = geom_nurbs::to_nurbs(curve)?;
    let domain = nurbs.knot_domain().ok_or_else(|| {
        OpsError::new(
            "surface-normalize.profile",
            "轮廓曲线的 NURBS 结点域非法（结点/控制点数量不足）",
        )
    })?;
    if !valid_range(domain) {
        return Err(OpsError::new(
            "surface-normalize.profile",
            format!("轮廓曲线参数域非法：{domain:?}"),
        ));
    }
    let mut points = nurbs.control_points.clone();
    let mut weights = if nurbs.rational && nurbs.weights.len() == points.len() {
        nurbs.weights.clone()
    } else {
        vec![1.0; points.len()]
    };
    let mut knots = nurbs.knots.clone();
    if nurbs.reversed {
        points.reverse();
        weights.reverse();
        let mirrored: Vec<f64> = nurbs
            .knots
            .iter()
            .rev()
            .map(|knot| domain[0] + domain[1] - knot)
            .collect();
        knots = mirrored;
        nurbs.reversed = false;
    }
    if target_range != domain {
        knots = map_knots(&knots, domain, target_range);
    }
    Ok(ProfileNurbs {
        degree: nurbs.degree,
        knots,
        points,
        weights,
    })
}

/* ───────────────────────── 有理二次整圆 ───────────────────────── */

/// 有理二次圆弧的骨架：参数 `t ∈ [0, span]`（span = |sweep|）。
struct RationalArc {
    /// 参数 `t` 上的完整结点向量（次数 2）。
    knots: Vec<f64>,
    /// 每个控制点：`(角度, 径向缩放, 权重)`。
    controls: Vec<(f64, f64, f64)>,
    /// 参数跨度 = |sweep|。
    span: f64,
    /// 是否整周（|sweep| = 2π）。
    periodic: bool,
}

/// `n` 段有理二次圆弧（每段 ≤ 90°，`tan` 交点作中间控制点）。
///
/// 控制点顺序沿参数 `t` 递增；角度按 `signed_sweep` 的符号走。
fn rational_arc(start_angle: f64, signed_sweep: f64) -> OpsResult<RationalArc> {
    let span = signed_sweep.abs();
    if !span.is_finite() || span <= 0.0 {
        return Err(OpsError::new(
            "surface-normalize.arc",
            format!("旋转/圆环的圆弧张角必须为正有限数，实际 {signed_sweep}"),
        ));
    }
    if span > TAU + 1e-12 {
        return Err(OpsError::new(
            "surface-normalize.arc",
            format!("圆弧张角不能超过 2π，实际 {signed_sweep}"),
        ));
    }
    let segments = (span / ARC_SEGMENT - 1e-12).ceil().max(1.0) as usize;
    let step = signed_sweep / segments as f64;
    let half = 0.5 * step;
    let middle_weight = half.cos();
    let middle_scale = 1.0 / middle_weight;
    let mut controls: Vec<(f64, f64, f64)> = Vec::with_capacity(2 * segments + 1);
    controls.push((start_angle, 1.0, 1.0));
    for segment in 0..segments {
        let begin = start_angle + step * segment as f64;
        controls.push((begin + half, middle_scale, middle_weight));
        controls.push((begin + step, 1.0, 1.0));
    }
    let mut knots = vec![0.0, 0.0, 0.0];
    for segment in 1..segments {
        let knot = span * segment as f64 / segments as f64;
        knots.push(knot);
        knots.push(knot);
    }
    knots.extend([span, span, span]);
    Ok(RationalArc {
        knots,
        controls,
        span,
        periodic: (span - TAU).abs() <= 1e-12,
    })
}

/* ───────────────────────── 工具 ───────────────────────── */

fn valid_range(range: [f64; 2]) -> bool {
    range[0].is_finite() && range[1].is_finite() && range[0] < range[1]
}

fn require_range(range: Option<[f64; 2]>, label: &str) -> OpsResult<[f64; 2]> {
    match range {
        Some(range) if valid_range(range) => Ok(range),
        _ => Err(OpsError::new(
            "surface-normalize.domain",
            format!("{label} 参数域无界且没有有限的面自然域；无法确定归一化区间"),
        )),
    }
}

fn merge_range(current: Option<[f64; 2]>, next: [f64; 2]) -> [f64; 2] {
    match current {
        Some(range) => [range[0].min(next[0]), range[1].max(next[1])],
        None => next,
    }
}

/// 线性映射参数（与 `geom_nurbs::surface` 的 `map_parameter` 同口径）。
fn map_parameter(value: f64, from: [f64; 2], to: [f64; 2]) -> f64 {
    let span = from[1] - from[0];
    if !span.is_finite() || span <= 0.0 {
        return value;
    }
    to[0] + (value - from[0]) * (to[1] - to[0]) / span
}

/// 把结点向量从参数域 `from` 仿射搬到 `to`（B 样条重参数化，表示精确）。
fn map_knots(knots: &[f64], from: [f64; 2], to: [f64; 2]) -> Vec<f64> {
    knots
        .iter()
        .map(|knot| map_parameter(*knot, from, to))
        .collect()
}

/// 绕轴旋转（右手法则），轴必须是单位向量。
fn rotate_around_axis(vector: Vec3, axis: Vec3, angle: f64) -> Vec3 {
    let (sine, cosine) = angle.sin_cos();
    vector * cosine + axis.cross(vector) * sine + axis * (axis.dot(vector) * (1.0 - cosine))
}

#[cfg(test)]
mod tests {
    use super::*;
    use geom_core::curve::{ArcCurve, LineCurve, PolylineCurve};
    use geom_core::surface::{ConeSurface, ExtrusionSurface, RevolutionSurface, TorusSurface};
    use geom_nurbs::evaluate_surface;

    /// 四个域角点必须**逐点相同**：有理二次圆弧在段边界（含两端）精确经过
    /// 原曲面的角度参数点，线性方向本来就是原参数。
    fn assert_corners(surface: &Surface, nurbs: &Surface, domain: ([f64; 2], [f64; 2])) {
        for u in domain.0 {
            for v in domain.1 {
                let expected = evaluate_surface(surface, u, v).expect("原曲面");
                let actual = evaluate_surface(nurbs, u, v).expect("NURBS");
                assert!(
                    expected.distance_to(actual) <= 1e-12 * expected.to_vec3().length().max(1.0),
                    "角点 ({u}, {v}) 原曲面 {expected} 与 NURBS {actual} 不等"
                );
            }
        }
    }

    /// 域内采样点必须落在原曲面的**几何集合**上（圆弧的角度参数 → 有理参数
    /// 是单调但非线性的重参数化，所以不能逐参数比点）。
    fn assert_on_surface<I>(nurbs: &Surface, domain: ([f64; 2], [f64; 2]), invariant: I)
    where
        I: Fn(Point3) -> f64,
    {
        for i in 0..=8 {
            for j in 0..=8 {
                let u = domain.0[0] + (domain.0[1] - domain.0[0]) * i as f64 / 8.0;
                let v = domain.1[0] + (domain.1[1] - domain.1[0]) * j as f64 / 8.0;
                let point = evaluate_surface(nurbs, u, v).expect("NURBS");
                let defect = invariant(point);
                assert!(
                    defect <= 1e-12 * point.to_vec3().length().max(1.0),
                    "({u}, {v}) 点 {point} 不在原曲面上（几何残差 {defect}）"
                );
            }
        }
    }

    #[test]
    fn extrusion_converts_exactly() {
        // 圆弧轮廓：u 是拉伸比例（线性、精确），v 是轮廓参数。
        let surface = Surface::Extrusion(ExtrusionSurface {
            profile: Curve::Arc(ArcCurve {
                reversed: false,
                center: Point3::new(1.0, 2.0, 0.0),
                radius: 0.75,
                normal: Vec3::Z,
                x_axis: Vec3::X,
                start_angle: 0.0,
                end_angle: TAU,
            }),
            vector: Vec3::new(0.0, 0.0, 2.5),
            u_domain: None,
            v_domain: None,
        });
        let domain = ([0.0, 1.0], [0.0, TAU]);
        let converted = surface_to_nurbs(&surface, Some([0.0, 1.0]), None).expect("归一化");
        assert_corners(&surface, &converted, domain);
        // 拉伸面几何：p − vec·(p.z/2.5) 必须落在轮廓圆上。
        let center = Point3::new(1.0, 2.0, 0.0);
        assert_on_surface(&converted, domain, |point| {
            let profile_point = point - Vec3::new(0.0, 0.0, 2.5) * (point.z / 2.5);
            (profile_point.distance_to(center) - 0.75).abs()
        });
        // 折线轮廓：整条曲面逐参数精确（degree 1 轮廓没有角度重参数化）。
        let profile = Curve::Polyline(PolylineCurve {
            reversed: false,
            points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
            closed: true,
        });
        let surface = Surface::Extrusion(ExtrusionSurface {
            profile,
            vector: Vec3::new(0.0, 0.0, 3.0),
            u_domain: Some([0.0, 1.0]),
            v_domain: None,
        });
        let domain = ([0.0, 1.0], [0.0, 4.0]);
        let converted = surface_to_nurbs(&surface, None, None).expect("归一化");
        for i in 0..=8 {
            for j in 0..=8 {
                let u = domain.0[0] + (domain.0[1] - domain.0[0]) * i as f64 / 8.0;
                let v = domain.1[0] + (domain.1[1] - domain.1[0]) * j as f64 / 8.0;
                let expected = evaluate_surface(&surface, u, v).expect("原曲面");
                let actual = evaluate_surface(&converted, u, v).expect("NURBS");
                assert!(expected.distance_to(actual) <= 1e-12);
            }
        }
    }

    #[test]
    fn revolution_converts_exactly_for_partial_and_full_sweeps() {
        // 母线是直线：轴向/径向坐标线性，几何不变量可以逐点校验。
        for (u_domain, _sweep) in [
            (None, TAU),
            (Some([0.0, FRAC_PI_2]), FRAC_PI_2),
            (Some([2.0, 3.5]), 1.5),
        ] {
            let surface = Surface::Revolution(RevolutionSurface {
                curve: Curve::Line(LineCurve {
                    reversed: false,
                    start: Point3::new(1.25, 0.0, 0.0),
                    end: Point3::new(0.5, 0.0, 2.0),
                }),
                axis_origin: Point3::new(0.25, -0.5, 0.0),
                axis_direction: Vec3::new(0.0, 0.0, 2.0),
                u_domain,
                v_domain: None,
            });
            let u = u_domain.unwrap_or([0.0, TAU]);
            let domain = (u, [0.0, 1.0]);
            let converted = surface_to_nurbs(&surface, None, None).expect("归一化");
            assert_corners(&surface, &converted, domain);
            // 母线是直线：`v` 方向没有重参数化（轮廓 NURBS 与原参数一致），
            // 只有 `u` 的角度参数 → 有理参数是非线性的，所以逐参数比点只能
            // 在 u 的段边界成立；这里 u 取段结点、v 取密集采样。
            let nurbs = match &converted {
                Surface::Nurbs(nurbs) => nurbs,
                _ => panic!("归一化结果必须是 NURBS"),
            };
            for knot in &nurbs.knots_u {
                if !(u[0]..=u[1]).contains(knot) {
                    continue;
                }
                for j in 0..=8 {
                    let v = (domain.1[1] - domain.1[0]) * j as f64 / 8.0;
                    let expected = evaluate_surface(&surface, *knot, v).expect("原曲面");
                    let actual = evaluate_surface(&converted, *knot, v).expect("NURBS");
                    assert!(
                        expected.distance_to(actual)
                            <= 1e-12 * expected.to_vec3().length().max(1.0),
                        "u = {knot} 段边界、v = {v} 处两曲面不等：{expected} vs {actual}"
                    );
                }
            }
        }
    }

    #[test]
    fn partial_angle_revolution_normalizes_to_bounded_non_periodic_nurbs() {
        let surface = Surface::Revolution(RevolutionSurface {
            curve: Curve::Line(LineCurve {
                reversed: false,
                start: Point3::new(1.5, 0.0, 0.0),
                end: Point3::new(1.5, 0.0, 2.0),
            }),
            axis_origin: Point3::ORIGIN,
            axis_direction: Vec3::Z,
            u_domain: None,
            v_domain: None,
        });
        let u_range = [0.0, std::f64::consts::PI];
        let converted = surface_to_nurbs(&surface, Some(u_range), None).expect("半周旋转面归一化");
        let Surface::Nurbs(nurbs) = &converted else {
            panic!("归一化结果必须是 NURBS");
        };
        assert!(!nurbs.periodic_u, "半周旋转面不应标为 periodic_u");
        let (u_dom, _) = converted.natural_domain().expect("NURBS 自然域");
        assert!((u_dom[0] - 0.0).abs() < 1e-12);
        assert!((u_dom[1] - std::f64::consts::PI).abs() < 1e-12);
        for &u in &[0.0, std::f64::consts::FRAC_PI_2, std::f64::consts::PI] {
            for &v in &[0.0, 0.5, 1.0] {
                let expected = evaluate_surface(&surface, u, v).expect("原曲面");
                let actual = evaluate_surface(&converted, u, v).expect("NURBS");
                assert!(
                    expected.distance_to(actual) <= 1e-12,
                    "u={u} v={v}: expected={expected} actual={actual}"
                );
            }
        }
    }

    #[test]
    fn cone_and_torus_convert_exactly() {
        let cone = Surface::Cone(ConeSurface {
            apex: Point3::new(0.5, 0.25, 1.0),
            axis: Vec3::new(0.0, 0.0, 3.0),
            x_axis: Vec3::new(2.0, 0.0, 0.0),
            half_angle: 0.4,
        });
        let domain = ([0.0, TAU], [0.0, 2.5]);
        let converted = surface_to_nurbs(&cone, None, Some([0.0, 2.5])).expect("cone");
        assert_corners(&cone, &converted, domain);
        let apex = Point3::new(0.5, 0.25, 1.0);
        let tangent = 0.4_f64.tan();
        assert_on_surface(&converted, domain, |point| {
            let relative = point - apex;
            let v = relative.z;
            let radial = (relative.x * relative.x + relative.y * relative.y).sqrt();
            (radial - v * tangent).abs()
        });

        let torus = Surface::Torus(TorusSurface {
            center: Point3::new(0.0, 0.0, 1.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            x_axis: Vec3::new(1.0, 0.0, 0.0),
            major_radius: 2.0,
            minor_radius: 0.5,
        });
        let domain = ([0.0, TAU], [0.0, TAU]);
        let converted = surface_to_nurbs(&torus, None, None).expect("torus");
        assert_corners(&torus, &converted, domain);
        assert_on_surface(&converted, domain, |point| {
            let radial = (point.x * point.x + point.y * point.y).sqrt();
            let axial = point.z - 1.0;
            (((radial - 2.0).powi(2) + axial * axial).sqrt() - 0.5).abs()
        });
    }

    #[test]
    fn unbounded_directions_require_a_range() {
        let cone = Surface::Cone(ConeSurface {
            apex: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::X,
            half_angle: 0.3,
        });
        assert_eq!(
            surface_to_nurbs(&cone, None, None).unwrap_err().code,
            "surface-normalize.domain"
        );
        let extrusion = Surface::Extrusion(ExtrusionSurface {
            profile: Curve::Line(LineCurve {
                reversed: false,
                start: Point3::ORIGIN,
                end: Point3::new(1.0, 0.0, 0.0),
            }),
            vector: Vec3::Z,
            u_domain: None,
            v_domain: None,
        });
        let error = surface_to_nurbs(&extrusion, None, None).unwrap_err();
        assert_eq!(error.code, "surface-normalize.domain");
    }
}
