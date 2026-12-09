//! 曲面 `(u, v)` 反解共享实现（裁决 A 里程碑 1）。
//!
//! 从 `geom-adv::boolean_curved` 下沉而来：解析曲面（plane / cylinder /
//! sphere）走闭式反解，NURBS 走 Newton（可选温启动 + 7×7 网格播种兜底）；
//! 周期 seam 由 [`UvProjector::wrap`] 与 [`unwrap_near`] 处理。
//!
//! 其余曲面（cone / torus / revolution / extrusion）在**调用方提供一组落在
//! 曲面上的采样点**时（[`UvProjector::new_with_residual_and_points`]）走通用
//! 数值反解兜底：用 [`crate::surface_edit::NumericSeeds`] 在有限参数域上做
//! 「网格播种 + 最小距离 Newton」，无界参数方向由采样点包围盒反推（cone 的 v、
//! extrusion 的 u）。不提供采样点时仍返回 `uv-project.unsupported-surface`
//! ——没有采样点就无法得到有限参数域，不能凭空猜域。
//!
//! `geom-adv` 的曲面布尔与 `geom-ops` 的面-参数域映射共用这一份实现。
//!
//! 错误码（稳定）：`uv-project.unsupported-surface`、
//! `uv-project.cylinder-axis`、`uv-project.nurbs-domain`、
//! `uv-project.nurbs-convergence`、`uv-project.numeric-convergence`。

use std::f64::consts::TAU;

use geom_core::math::Point3;
use geom_core::surface::{NurbsSurface, PlaneSurface, Surface};
use geom_nurbs::{evaluate_surface, surface_derivatives};

use crate::error::{OpsError, OpsResult};
use crate::surface_edit::{
    refine_surface_inverse, refine_surface_inverse_from, NumericSeeds, ProjectionOptions,
};
use crate::uv::Uv;

/// 通用数值兜底的网格播种密度（每方向采样数）。
const NUMERIC_GRID_SAMPLES: usize = 12;

/// 曲面 `(u, v)` 反解器（解析优先，NURBS 走 Newton）。
pub struct UvProjector {
    surface: Surface,
    domain: Option<([f64; 2], [f64; 2])>,
    period_u: Option<f64>,
    u_origin: Option<f64>,
    /// `v` 方向周期（双周期曲面，如整张圆环面归一化出的 NURBS）。
    period_v: Option<f64>,
    v_origin: Option<f64>,
    last: Option<Uv>,
    /// NURBS / 数值反解允许的 3D 残差（`None` = 严格 1e-9·scale）。
    residual_tolerance: Option<f64>,
    /// 调用方给的曲面采样点（面环点）；空 = 关闭通用数值兜底。
    numeric_points: Vec<Point3>,
    /// 惰性构建的数值种子网格（只对解析闭式未覆盖的曲面构建）。
    numeric: Option<NumericSeeds>,
}

impl UvProjector {
    pub fn new(surface: Surface) -> OpsResult<Self> {
        let domain = surface.natural_domain();
        let period_u = detect_period_u(&surface, domain)?;
        let u_origin = domain.map(|(u, _)| u[0]);
        let period_v = detect_period_v(&surface, domain)?;
        let v_origin = domain.map(|(_, v)| v[0]);
        Ok(Self {
            surface,
            domain,
            period_u,
            u_origin,
            period_v,
            v_origin,
            last: None,
            residual_tolerance: None,
            numeric_points: Vec::new(),
            numeric: None,
        })
    }

    /// 允许多大 3D 残差（用于质量属性：输出边界是折线，顶点可能偏离曲面
    /// 一个弦高，不能按 1e-9 严格要求）。
    pub fn new_with_residual(surface: Surface, residual_tolerance: f64) -> OpsResult<Self> {
        let mut projector = Self::new(surface)?;
        projector.residual_tolerance = Some(residual_tolerance.max(1e-12));
        Ok(projector)
    }

    /// 带采样点的构造器：给解析闭式未覆盖的曲面（cone / torus / revolution /
    /// extrusion）启用通用数值反解兜底。
    ///
    /// `points` 应是调用方手里**确实落在该曲面上**的边界采样点（面环点）：
    /// 无界参数方向（extrusion 的 u、cone 的 v）由这些点的包围盒反推有限参数域，
    /// 再网格播种 + 最小距离 Newton。`points` 为空时行为与
    /// [`Self::new_with_residual`] 完全一致（不猜域、仍报 unsupported-surface）。
    pub fn new_with_residual_and_points(
        surface: Surface,
        residual_tolerance: f64,
        points: &[Point3],
    ) -> OpsResult<Self> {
        let mut projector = Self::new_with_residual(surface, residual_tolerance)?;
        if !points.is_empty() {
            projector.numeric_points = points.to_vec();
        }
        Ok(projector)
    }

    /// 带采样点、保持**严格**残差（与 [`Self::new`] 同口径）的构造器。
    ///
    /// 布尔入口用它：分类/分裂要的是「点确实落在曲面上」的严格反解，同时
    /// 解析闭式未覆盖的曲面（cone/torus/revolution/extrusion）仍要由面环采样
    /// 点推出有限参数域，才能走通用数值兜底。对 plane/cylinder/sphere/NURBS
    /// 这些点不被使用，行为与 [`Self::new`] 完全一致。
    pub fn new_with_points(surface: Surface, points: &[Point3]) -> OpsResult<Self> {
        let mut projector = Self::new(surface)?;
        if !points.is_empty() {
            projector.numeric_points = points.to_vec();
        }
        Ok(projector)
    }

    /// 曲面的自然参数域；无有限域时为 `None`。
    pub fn domain(&self) -> Option<([f64; 2], [f64; 2])> {
        self.domain
    }

    /// `u` 方向的周期（几何闭合且参数域有限时）；否则 `None`。
    pub fn period_u(&self) -> Option<f64> {
        self.period_u
    }

    /// `v` 方向的周期（双周期曲面才有）；否则 `None`。
    pub fn period_v(&self) -> Option<f64> {
        self.period_v
    }

    /// 被反解的曲面。
    pub fn surface(&self) -> &Surface {
        &self.surface
    }

    pub fn project(&mut self, point: Point3, seed: Option<Uv>) -> OpsResult<Uv> {
        let seed = seed.or(self.last);
        let uv = match &self.surface {
            Surface::Plane(plane) => plane_uv(plane, point),
            Surface::Cylinder(cylinder) => {
                let axis = cylinder
                    .axis
                    .normalized()
                    .ok_or_else(|| OpsError::new("uv-project.cylinder-axis", "圆柱轴退化"))?;
                let x_axis = cylinder
                    .x_axis
                    .normalized()
                    .ok_or_else(|| OpsError::new("uv-project.cylinder-axis", "圆柱 x 轴退化"))?;
                let y_axis = axis.cross(x_axis);
                let relative = point - cylinder.origin;
                let v = relative.dot(axis);
                let radial = relative - axis * v;
                let u = radial.dot(y_axis).atan2(radial.dot(x_axis));
                [u.rem_euclid(TAU), v]
            }
            Surface::Sphere(sphere) => {
                let relative = point - sphere.center;
                let v = (relative.z / sphere.radius).clamp(-1.0, 1.0).asin();
                let radial = (relative.x * relative.x + relative.y * relative.y).sqrt();
                if radial <= sphere.radius * 1e-9 {
                    // 极点：经度无定义，沿用上一个采样点的 u（子午线在极点等 u）。
                    let u = seed
                        .or(self.last)
                        .map(|previous| previous[0])
                        .unwrap_or(0.0);
                    [u, v]
                } else {
                    let u = relative.y.atan2(relative.x).rem_euclid(TAU);
                    [u, v]
                }
            }
            Surface::Nurbs(nurbs) => {
                let domain = self.domain.ok_or_else(|| {
                    OpsError::new(
                        "uv-project.nurbs-domain",
                        "NURBS 曲面没有有限参数域，无法反解 UV",
                    )
                })?;
                let frame = NurbsFrame {
                    domain,
                    period_u: self.period_u,
                    u_origin: self.u_origin.unwrap_or(0.0),
                    period_v: self.period_v,
                    v_origin: self.v_origin.unwrap_or(0.0),
                };
                nurbs_uv(
                    &self.surface,
                    nurbs,
                    point,
                    seed,
                    frame,
                    self.residual_tolerance,
                )?
            }
            _ => {
                if self.numeric_points.is_empty() {
                    return Err(OpsError::new(
                        "uv-project.unsupported-surface",
                        format!("曲面类型 {} 不支持", self.surface.kind()),
                    ));
                }
                self.ensure_numeric_seeds()?;
                let seeds = self
                    .numeric
                    .as_ref()
                    .expect("numeric seeds built by ensure_numeric_seeds");
                numeric_uv(&self.surface, point, seed, seeds, self.residual_tolerance)?
            }
        };
        self.last = Some(uv);
        Ok(uv)
    }

    /// 惰性构建数值种子网格（只给解析闭式未覆盖的曲面用）。
    fn ensure_numeric_seeds(&mut self) -> OpsResult<()> {
        if self.numeric.is_none() {
            self.numeric = Some(NumericSeeds::build(
                &self.surface,
                &self.numeric_points,
                NUMERIC_GRID_SAMPLES,
            )?);
        }
        Ok(())
    }

    pub fn eval(&mut self, uv: Uv) -> OpsResult<Point3> {
        let uv = self.wrap(uv);
        evaluate_surface(&self.surface, uv[0], uv[1]).map_err(OpsError::from)
    }

    pub fn derivatives(&mut self, uv: Uv) -> OpsResult<geom_nurbs::SurfacePartials> {
        let uv = self.wrap(uv);
        surface_derivatives(&self.surface, uv[0], uv[1]).map_err(OpsError::from)
    }

    pub fn wrap(&self, uv: Uv) -> Uv {
        match self.period_u {
            Some(period) if period > 0.0 => {
                let origin = self.u_origin.unwrap_or(0.0);
                [origin + (uv[0] - origin).rem_euclid(period), uv[1]]
            }
            _ => uv,
        }
    }
}

pub(crate) fn detect_period_u(
    surface: &Surface,
    domain: Option<([f64; 2], [f64; 2])>,
) -> OpsResult<Option<f64>> {
    let (periodic, _) = surface.periodic();
    let Some((u, v)) = domain else {
        return Ok(None);
    };
    if !u[0].is_finite() || !u[1].is_finite() || u[1] <= u[0] {
        return Ok(None);
    }
    if periodic {
        return Ok(Some(u[1] - u[0]));
    }
    if !matches!(surface, Surface::Nurbs(_)) {
        return Ok(None);
    }
    // NURBS：几何闭合但未标 periodic 时也按周期处理。
    for fraction in [0.0, 0.25, 0.5, 0.75, 1.0] {
        let v_value = v[0] + (v[1] - v[0]) * fraction;
        let left = evaluate_surface(surface, u[0], v_value)?;
        let right = evaluate_surface(surface, u[1], v_value)?;
        if left.distance_to(right) > 1e-7 {
            return Ok(None);
        }
    }
    Ok(Some(u[1] - u[0]))
}

/// `v` 方向的几何周期：双周期曲面（整张圆环面归一化出的 NURBS）才有。
///
/// 判据与 [`detect_period_u`] 相同：`periodic().1` 为真且 v 域有限时取域跨度；
/// NURBS 几何闭合但未标 periodic_v 时，用域两端 5 个采样点对拍兜底。
pub(crate) fn detect_period_v(
    surface: &Surface,
    domain: Option<([f64; 2], [f64; 2])>,
) -> OpsResult<Option<f64>> {
    let (_, periodic) = surface.periodic();
    let Some((u, v)) = domain else {
        return Ok(None);
    };
    if !v[0].is_finite() || !v[1].is_finite() || v[1] <= v[0] {
        return Ok(None);
    }
    if periodic {
        return Ok(Some(v[1] - v[0]));
    }
    if !matches!(surface, Surface::Nurbs(_)) {
        return Ok(None);
    }
    for fraction in [0.0, 0.25, 0.5, 0.75, 1.0] {
        let u_value = u[0] + (u[1] - u[0]) * fraction;
        let left = evaluate_surface(surface, u_value, v[0])?;
        let right = evaluate_surface(surface, u_value, v[1])?;
        if left.distance_to(right) > 1e-7 {
            return Ok(None);
        }
    }
    Ok(Some(v[1] - v[0]))
}

/// 平面上的 `(u, v)`：解 `x_axis` / `y_axis` 的 2×2 正规方程（轴未必正交）。
pub fn plane_uv(plane: &PlaneSurface, point: Point3) -> Uv {
    let direction = point - plane.origin;
    let x_axis = plane.x_axis;
    let y_axis = plane.y_axis();
    let xx = x_axis.dot(x_axis);
    let xy = x_axis.dot(y_axis);
    let yy = y_axis.dot(y_axis);
    let determinant = xx * yy - xy * xy;
    let bx = direction.dot(x_axis);
    let by = direction.dot(y_axis);
    if determinant.abs() <= 1e-300 {
        return [bx, by];
    }
    [
        (bx * yy - by * xy) / determinant,
        (xx * by - xy * bx) / determinant,
    ]
}

/// 通用数值反解兜底：优先用上一点 UV 温启动（保证周期 seam / 逐点投影的
/// 参数连续），温启动残差超限时退回网格播种；两者都是
/// [`crate::surface_edit::refine_surface_inverse`] 的同一套 Newton。
fn numeric_uv(
    surface: &Surface,
    point: Point3,
    seed: Option<Uv>,
    seeds: &NumericSeeds,
    residual_tolerance: Option<f64>,
) -> OpsResult<Uv> {
    let options = ProjectionOptions::default();
    let allowed = residual_tolerance.unwrap_or(1e-9 * seeds.scale());
    if let Some(seed) = seed {
        let warm = refine_surface_inverse_from(surface, point, seeds, seed, &options)?;
        let uv: Uv = [warm.0, warm.1];
        if surface_residual(surface, uv, point)? <= allowed {
            return Ok(uv);
        }
    }
    let refined = refine_surface_inverse(surface, point, seeds, &options)?;
    let uv: Uv = [refined.0, refined.1];
    let residual = surface_residual(surface, uv, point)?;
    if !residual.is_finite() || residual > allowed * 100.0 {
        return Err(OpsError::new(
            "uv-project.numeric-convergence",
            format!(
                "曲面 {} 数值反解不收敛（残差 {residual}，点 {point}）",
                surface.kind()
            ),
        ));
    }
    Ok(uv)
}

fn surface_residual(surface: &Surface, uv: Uv, point: Point3) -> OpsResult<f64> {
    Ok(evaluate_surface(surface, uv[0], uv[1])?.distance_to(point))
}

/// NURBS 反解的参数上下文：自然域 + 周期方向（接缝）信息。
#[derive(Clone, Copy)]
struct NurbsFrame {
    domain: ([f64; 2], [f64; 2]),
    period_u: Option<f64>,
    u_origin: f64,
    period_v: Option<f64>,
    v_origin: f64,
}

fn nurbs_uv(
    surface: &Surface,
    nurbs: &NurbsSurface,
    point: Point3,
    seed: Option<Uv>,
    frame: NurbsFrame,
    residual_tolerance: Option<f64>,
) -> OpsResult<Uv> {
    let _ = nurbs;
    if let Some(seed) = seed {
        if let Ok(uv) = nurbs_newton(surface, point, seed, frame, residual_tolerance) {
            return Ok(uv);
        }
    }
    // 温启动失败（典型：点落在周期接缝附近，上一点的参数在另一侧）：
    // 用网格播种重来一次。
    nurbs_newton(
        surface,
        point,
        nurbs_grid_seed(surface, point, frame.domain)?,
        frame,
        residual_tolerance,
    )
}

/// 把周期方向的参数回绕进 `[origin, origin + period)`。
fn wrap_period(value: f64, origin: f64, period: f64) -> f64 {
    if !period.is_finite() || period <= 0.0 || !value.is_finite() {
        return value;
    }
    origin + (value - origin).rem_euclid(period)
}

fn nurbs_grid_seed(
    surface: &Surface,
    point: Point3,
    domain: ([f64; 2], [f64; 2]),
) -> OpsResult<Uv> {
    let (u_domain, v_domain) = domain;
    let mut best = (f64::INFINITY, [u_domain[0], v_domain[0]]);
    for i in 0..=6 {
        for j in 0..=6 {
            let u = u_domain[0] + (u_domain[1] - u_domain[0]) * i as f64 / 6.0;
            let v = v_domain[0] + (v_domain[1] - v_domain[0]) * j as f64 / 6.0;
            let sample = evaluate_surface(surface, u, v)?;
            let distance = sample.distance_to(point);
            if distance < best.0 {
                best = (distance, [u, v]);
            }
        }
    }
    Ok(best.1)
}

fn nurbs_newton(
    surface: &Surface,
    point: Point3,
    seed: Uv,
    frame: NurbsFrame,
    residual_tolerance: Option<f64>,
) -> OpsResult<Uv> {
    let NurbsFrame {
        domain: (u_domain, v_domain),
        period_u,
        u_origin,
        period_v,
        v_origin,
    } = frame;
    let scale = ((u_domain[1] - u_domain[0])
        .abs()
        .max((v_domain[1] - v_domain[0]).abs()))
    .max(1.0);
    let residual_tolerance = residual_tolerance.unwrap_or(1e-9 * scale);
    // 周期方向（闭合曲面）的 u **不能**夹到参数域里：接缝两侧是同一几何的
    // 两个参数分支，夹取会让 Newton 卡在接缝端点、残差停在 1e-2 量级（实测
    // 有理二次整圆圆柱在 u=0 处的接缝点：残差 0.011）。做法是每步把 u 按周期
    // 回绕回 `[u0, u0 + period)` 再求值；v 仍夹在自然域内。
    let mut uv = seed;
    if let Some(period) = period_u {
        uv[0] = wrap_period(uv[0], u_origin, period);
    }
    if let Some(period) = period_v {
        uv[1] = wrap_period(uv[1], v_origin, period);
    }
    // 收敛判据只决定"可以接受"，不决定"停止迭代"：若一达到容差就返回，返回的
    // 参数带着一个与容差同量级的系统偏差（实测质量属性路径残差 1e-5 时锥面
    // 底圆点的 v 偏 1.9e-6，体积相对误差 1.6e-6，超过验收 1e-6）。接近收敛后
    // 再补 2 步 Newton（二次收敛，2 步即到机器精度），不放大任何容差。
    let mut polish_steps = 0usize;
    for _ in 0..48 {
        let partials = surface_derivatives(surface, uv[0], uv[1])?;
        let residual = partials.point - point;
        if residual.length() <= residual_tolerance {
            if polish_steps >= 2 {
                return Ok(finalize_nurbs_uv(
                    uv, period_u, u_origin, period_v, v_origin,
                ));
            }
            polish_steps += 1;
        }
        let a = partials.du.dot(partials.du);
        let b = partials.du.dot(partials.dv);
        let c = partials.dv.dot(partials.dv);
        // 参数化在极点处**秩亏**（锥顶/球极点：整条参数线塌缩成一个点，
        // 例如 `du = 0`），此时正规方程 `[a b; b c] δ = [d; e]` 的行列式为 0，
        // 旧的 `det <= 1e-28 break` 直接放弃——但目标点可能严格在曲面上，
        // 只是退化方向（这里是 v）之外的方向不可辨认。按对称正定矩阵的
        // 特征分解取**截断伪逆**：只在可辨认的特征方向上走，退化方向的参数
        // 保持 seed（与球面极点"沿用上一个采样点的 u"同一口径），不放大残差
        // 判据、也不伪造参数。
        let trace_value = a + c;
        let discriminant = ((a - c) * (a - c) + 4.0 * b * b).sqrt();
        let lambda_major = 0.5 * (trace_value + discriminant);
        let lambda_minor = 0.5 * (trace_value - discriminant);
        if !lambda_major.is_finite() || lambda_major <= 1e-28 {
            break;
        }
        let (major_u, major_v) = if b.abs() > 0.0 {
            let norm = (b * b + (lambda_major - a) * (lambda_major - a)).sqrt();
            if norm > 0.0 {
                (b / norm, (lambda_major - a) / norm)
            } else {
                (1.0, 0.0)
            }
        } else if a >= c {
            (1.0, 0.0)
        } else {
            (0.0, 1.0)
        };
        let (minor_u, minor_v) = (-major_v, major_u);
        let d = -partials.du.dot(residual);
        let e = -partials.dv.dot(residual);
        let major_rhs = major_u * d + major_v * e;
        let minor_rhs = minor_u * d + minor_v * e;
        let major_step = major_rhs / lambda_major;
        let minor_step = if lambda_minor > lambda_major * 1e-12 {
            minor_rhs / lambda_minor
        } else {
            0.0
        };
        let delta_u = major_step * major_u + minor_step * minor_u;
        let delta_v = major_step * major_v + minor_step * minor_v;
        let mut next = [uv[0] + delta_u, uv[1] + delta_v];
        match period_u {
            // 周期方向每步都把 u 回绕进自然域再求值：曲面求值对域外参数是
            // **夹取**（不是周期外推），所以「放开夹取」会让 Newton 卡在接缝
            // 上原地打转；回绕则让参数可以真正跨过接缝、落在等价分支上。
            Some(period) => next[0] = wrap_period(next[0], u_origin, period),
            None => next[0] = next[0].clamp(u_domain[0], u_domain[1]),
        }
        match period_v {
            // 双周期曲面（整张圆环面）：v 与 u 同理按周期回绕，否则接缝点会被
            // 夹在 v=0、残差停在弦高量级（实测 3.1e-3）。
            Some(period) => next[1] = wrap_period(next[1], v_origin, period),
            None => next[1] = next[1].clamp(v_domain[0], v_domain[1]),
        }
        let movement = (next[0] - uv[0]).abs() + (next[1] - uv[1]).abs();
        uv = next;
        if movement <= 1e-15 * scale {
            break;
        }
    }
    let uv = finalize_nurbs_uv(uv, period_u, u_origin, period_v, v_origin);
    let residual = evaluate_surface(surface, uv[0], uv[1])?.distance_to(point);
    if residual > residual_tolerance * 100.0 {
        return Err(OpsError::new(
            "uv-project.nurbs-convergence",
            format!("NURBS 曲面反解不收敛（残差 {residual}，点 {point}）"),
        ));
    }
    Ok(uv)
}

/// 收敛后的 u 回绕到 `[u_origin, u_origin + period)`；非周期原样返回。
fn finalize_nurbs_uv(
    uv: Uv,
    period_u: Option<f64>,
    u_origin: f64,
    period_v: Option<f64>,
    v_origin: f64,
) -> Uv {
    let mut uv = uv;
    if let Some(period) = period_u {
        uv[0] = wrap_period(uv[0], u_origin, period);
    }
    if let Some(period) = period_v {
        uv[1] = wrap_period(uv[1], v_origin, period);
    }
    uv
}

/// 把 `value` 平移到离 `reference` 最近的等价角（相差 `period` 的整数倍）。
pub fn unwrap_near(value: f64, reference: f64, period: f64) -> f64 {
    if period <= 0.0 {
        return value;
    }
    value + ((reference - value) / period).round() * period
}

#[cfg(test)]
mod tests {
    use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

    use geom_core::curve::{Curve, LineCurve};
    use geom_core::math::Vec3;
    use geom_core::surface::{
        ConeSurface, CylinderSurface, ExtrusionSurface, RevolutionSurface, SphereSurface,
        TorusSurface,
    };

    use super::*;

    fn curved_nurbs_patch() -> Surface {
        let control_points = vec![
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.5),
                Point3::new(0.0, 2.0, 0.0),
            ],
            vec![
                Point3::new(1.0, 0.0, 0.5),
                Point3::new(1.0, 1.0, 1.25),
                Point3::new(1.0, 2.0, 0.5),
            ],
            vec![
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(2.0, 1.0, 0.5),
                Point3::new(2.0, 2.0, 0.0),
            ],
        ];
        Surface::Nurbs(NurbsSurface {
            degree_u: 2,
            degree_v: 2,
            knots_u: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            knots_v: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            control_points,
            weights: Vec::new(),
            rational: false,
            periodic_u: false,
            periodic_v: false,
        })
    }

    fn closed_nurbs_cylinder(radius: f64, height: f64) -> Surface {
        let w = FRAC_PI_4.cos();
        let ring = [
            (1.0, 0.0, 1.0),
            (1.0, 1.0, w),
            (0.0, 1.0, 1.0),
            (-1.0, 1.0, w),
            (-1.0, 0.0, 1.0),
            (-1.0, -1.0, w),
            (0.0, -1.0, 1.0),
            (1.0, -1.0, w),
            (1.0, 0.0, 1.0),
        ];
        let mut control_points = Vec::with_capacity(ring.len());
        let mut weights = Vec::with_capacity(ring.len());
        for (x, y, weight) in ring {
            control_points.push(vec![
                Point3::new(radius * x, radius * y, 0.0),
                Point3::new(radius * x, radius * y, height),
            ]);
            weights.push(vec![weight, weight]);
        }
        Surface::Nurbs(NurbsSurface {
            degree_u: 2,
            degree_v: 1,
            knots_u: vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
            knots_v: vec![0.0, 0.0, 1.0, 1.0],
            control_points,
            weights,
            rational: true,
            // 故意设为 false：验证 detect_period_u 对几何闭合 NURBS 的识别。
            periodic_u: false,
            periodic_v: false,
        })
    }

    #[test]
    fn plane_projector_and_plane_uv_cover_non_unit_and_degenerate_axes() {
        let plane = PlaneSurface {
            origin: Point3::new(1.0, 2.0, 3.0),
            normal: Vec3::Z,
            x_axis: Vec3::new(2.0, 0.0, 0.0),
        };
        let uv = plane_uv(&plane, Point3::new(5.0, 8.0, 10.0));
        assert!((uv[0] - 2.0).abs() < 1e-12);
        assert!((uv[1] - 3.0).abs() < 1e-12);

        let degenerate = PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::Z,
        };
        let fallback = plane_uv(&degenerate, Point3::new(1.0, 2.0, 4.0));
        assert!((fallback[0] - 4.0).abs() < 1e-12);
        assert!(fallback[1].abs() < 1e-12);

        let mut projector = UvProjector::new(Surface::Plane(plane)).expect("plane projector");
        assert!(projector.domain().is_none());
        assert!(projector.period_u().is_none());
        assert!(matches!(projector.surface(), Surface::Plane(_)));
        assert_eq!(projector.wrap([-1.5, 2.5]), [-1.5, 2.5]);

        let projected = projector
            .project(Point3::new(4.0, 6.0, 3.0), None)
            .expect("project");
        let evaluated = projector.eval(projected).expect("eval");
        assert!(evaluated.distance_to(Point3::new(4.0, 6.0, 3.0)) < 1e-12);
        let partials = projector.derivatives(projected).expect("derivatives");
        assert!(partials.point.distance_to(evaluated) < 1e-12);
        assert!(partials.du.distance_to(Vec3::new(2.0, 0.0, 0.0)) < 1e-12);
        assert!(partials.dv.distance_to(Vec3::new(0.0, 2.0, 0.0)) < 1e-12);
    }

    #[test]
    fn cylinder_projector_wraps_and_rejects_degenerate_axes() {
        let cylinder = CylinderSurface {
            origin: Point3::new(0.0, 0.0, 1.0),
            axis: Vec3::Z,
            x_axis: Vec3::X,
            radius: 2.0,
        };
        let mut projector =
            UvProjector::new(Surface::Cylinder(cylinder)).expect("cylinder projector");
        assert_eq!(
            projector.domain(),
            Some(([0.0, TAU], [f64::NEG_INFINITY, f64::INFINITY]))
        );
        assert_eq!(projector.period_u(), Some(TAU));
        let wrapped = projector.wrap([-0.25, 3.0]);
        assert!((wrapped[0] - (TAU - 0.25)).abs() < 1e-12);
        assert_eq!(wrapped[1], 3.0);

        let point = Point3::new(0.0, -2.0, 4.5);
        let uv = projector.project(point, None).expect("cylinder project");
        assert!((uv[0] - 1.5 * PI).abs() < 1e-12);
        assert!((uv[1] - 3.5).abs() < 1e-12);
        assert!(projector.eval(uv).unwrap().distance_to(point) < 1e-12);
        let partials = projector.derivatives([-FRAC_PI_2, 3.5]).unwrap();
        assert!(partials.point.distance_to(point) < 1e-12);

        let bad_axis = Surface::Cylinder(CylinderSurface {
            origin: Point3::ORIGIN,
            axis: Vec3::ZERO,
            x_axis: Vec3::X,
            radius: 1.0,
        });
        let err = UvProjector::new(bad_axis)
            .unwrap()
            .project(Point3::new(1.0, 0.0, 0.0), None)
            .unwrap_err();
        assert_eq!(err.code, "uv-project.cylinder-axis");

        let bad_x = Surface::Cylinder(CylinderSurface {
            origin: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::ZERO,
            radius: 1.0,
        });
        let err = UvProjector::new(bad_x)
            .unwrap()
            .project(Point3::new(1.0, 0.0, 0.0), None)
            .unwrap_err();
        assert_eq!(err.code, "uv-project.cylinder-axis");
    }

    #[test]
    fn sphere_projector_round_trips_and_handles_pole_singularity() {
        let sphere = SphereSurface {
            center: Point3::new(1.0, -1.0, 2.0),
            radius: 3.0,
        };
        let mut projector = UvProjector::new(Surface::Sphere(sphere)).expect("sphere projector");
        assert_eq!(
            projector.domain(),
            Some(([0.0, TAU], [-FRAC_PI_2, FRAC_PI_2]))
        );
        assert_eq!(projector.period_u(), Some(TAU));

        let north_pole = Point3::new(1.0, -1.0, 5.0);
        let uv_default = projector.project(north_pole, None).expect("pole default");
        assert_eq!(uv_default[0], 0.0);
        assert!((uv_default[1] - FRAC_PI_2).abs() < 1e-12);

        let south_pole = Point3::new(1.0, -1.0, -1.0);
        let uv_seeded = projector
            .project(south_pole, Some([1.23, 0.0]))
            .expect("pole seeded");
        assert!((uv_seeded[0] - 1.23).abs() < 1e-12);
        assert!((uv_seeded[1] + FRAC_PI_2).abs() < 1e-12);

        let sample = projector.eval([0.75, 0.4]).expect("eval");
        let uv_mid = projector.project(sample, None).expect("mid project");
        assert!((uv_mid[0] - 0.75).abs() < 1e-12);
        assert!((uv_mid[1] - 0.4).abs() < 1e-12);

        // 上一次求值设置了 last[0] = 0.75，极点未传 seed 时应继承该经度。
        let uv_pole_last = projector.project(north_pole, None).expect("pole last");
        assert!((uv_pole_last[0] - 0.75).abs() < 1e-12);
    }

    #[test]
    fn nurbs_projector_covers_open_closed_warm_start_residual_and_errors() {
        let patch = curved_nurbs_patch();
        let mut projector = UvProjector::new(patch.clone()).expect("nurbs projector");
        assert_eq!(projector.domain(), Some(([0.0, 1.0], [0.0, 1.0])));
        assert_eq!(projector.period_u(), None);

        let target = projector.eval([0.37, 0.68]).expect("eval patch");
        let uv = projector.project(target, None).expect("grid seed newton");
        assert!((uv[0] - 0.37).abs() < 1e-9);
        assert!((uv[1] - 0.68).abs() < 1e-9);

        let uv_warm = projector
            .project(target, Some([0.35, 0.70]))
            .expect("warm start newton");
        assert!((uv_warm[0] - 0.37).abs() < 1e-9);
        assert!((uv_warm[1] - 0.68).abs() < 1e-9);

        // 偏离曲面 0.4 的点：严格残差应报收敛失败，宽松残差允许通过。
        let partials = projector.derivatives([0.5, 0.5]).expect("derivatives");
        let normal = partials.du.cross(partials.dv).normalized().unwrap();
        let off_surface = partials.point + normal * 0.4;
        let strict_err = projector.project(off_surface, None).unwrap_err();
        assert_eq!(strict_err.code, "uv-project.nurbs-convergence");

        let mut clamped_low = UvProjector::new_with_residual(patch.clone(), 0.0).unwrap();
        let low_err = clamped_low.project(off_surface, None).unwrap_err();
        assert_eq!(low_err.code, "uv-project.nurbs-convergence");

        let mut relaxed = UvProjector::new_with_residual(patch, 0.5).unwrap();
        let relaxed_uv = relaxed.project(off_surface, None).expect("relaxed");
        assert!((relaxed_uv[0] - 0.5).abs() < 1e-6);
        assert!((relaxed_uv[1] - 0.5).abs() < 1e-6);

        // 几何闭合 NURBS（periodic_u = false）也应检测出周期，且坏 seed 能兜底回网格。
        let closed = closed_nurbs_cylinder(2.0, 3.0);
        let mut closed_proj = UvProjector::new(closed).expect("closed nurbs");
        assert_eq!(closed_proj.period_u(), Some(4.0));
        let wrapped = closed_proj.wrap([-0.5, 0.5]);
        assert!((wrapped[0] - 3.5).abs() < 1e-12);
        let seam_target = closed_proj.eval([0.1, 0.5]).unwrap();
        // 给定对侧（u=2.1）的坏 seed 触发 Newton 回退到 7x7 网格播种。
        let recovered = closed_proj
            .project(seam_target, Some([2.1, 0.5]))
            .expect("grid fallback");
        assert!(
            closed_proj
                .eval(recovered)
                .unwrap()
                .distance_to(seam_target)
                < 1e-8
        );

        // 无有限域 NURBS 报错。
        let invalid_domain = Surface::Nurbs(NurbsSurface {
            degree_u: 1,
            degree_v: 1,
            knots_u: Vec::new(),
            knots_v: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![vec![Point3::ORIGIN; 2]; 2],
            weights: Vec::new(),
            rational: false,
            periodic_u: false,
            periodic_v: false,
        });
        let mut bad_domain = UvProjector::new(invalid_domain).unwrap();
        let err = bad_domain.project(Point3::ORIGIN, None).unwrap_err();
        assert_eq!(err.code, "uv-project.nurbs-domain");
    }

    #[test]
    fn unsupported_surfaces_return_explicit_error() {
        let unsupported = [
            Surface::Cone(ConeSurface {
                apex: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::X,
                half_angle: 0.2,
            }),
            Surface::Torus(TorusSurface {
                center: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::X,
                major_radius: 3.0,
                minor_radius: 1.0,
            }),
            Surface::Revolution(RevolutionSurface {
                curve: Curve::Line(LineCurve {
                    reversed: false,
                    start: Point3::new(1.0, 0.0, 0.0),
                    end: Point3::new(1.0, 0.0, 1.0),
                }),
                axis_origin: Point3::ORIGIN,
                axis_direction: Vec3::Z,
                u_domain: None,
                v_domain: None,
            }),
            Surface::Extrusion(ExtrusionSurface {
                profile: Curve::Line(LineCurve {
                    reversed: false,
                    start: Point3::ORIGIN,
                    end: Point3::new(1.0, 0.0, 0.0),
                }),
                vector: Vec3::Z,
                u_domain: None,
                v_domain: None,
            }),
        ];
        for surface in unsupported {
            let mut projector = UvProjector::new(surface).expect("projector");
            let err = projector.project(Point3::ORIGIN, None).unwrap_err();
            assert_eq!(err.code, "uv-project.unsupported-surface");
        }
    }

    #[test]
    fn unwrap_near_shifts_across_period_and_ignores_non_positive_period() {
        assert!((unwrap_near(0.1, TAU - 0.1, TAU) - (TAU + 0.1)).abs() < 1e-12);
        assert!((unwrap_near(TAU - 0.1, 0.1, TAU) - (-0.1)).abs() < 1e-12);
        assert!((unwrap_near(0.5, 0.5 + 3.0 * TAU, TAU) - (0.5 + 3.0 * TAU)).abs() < 1e-12);
        assert_eq!(unwrap_near(1.23, 5.0, 0.0), 1.23);
        assert_eq!(unwrap_near(1.23, 5.0, -2.0), 1.23);
    }

    /// 闭合/周期曲面接缝处的反解分支（G-3b 前置缺陷回归）。
    ///
    /// 有理二次整圆圆柱面（4 段 90° 弧、9 控制点、权重 1/√2 交替）在接缝
    /// `u = 0 ≡ u = period` 处：从接缝一侧（u = 0）热启动、目标点落在接缝
    /// **另一侧**（角度 -2π/512）时，旧实现把 u 夹在参数域端点，Newton 原地
    /// 打转、残差停在 0.011（实测），`measure` 因此报
    /// `boolean.curved-project`。修好后 u 每步按周期回绕，收敛到等价分支
    /// `u = period - period/512`，残差 < 1e-9。
    #[test]
    fn nurbs_projector_crosses_periodic_seam_from_a_seam_side_seed() {
        let surface = closed_nurbs_cylinder(1.0, 3.0);
        let period = 4.0;
        let u_true = period - period / 512.0;
        let target = evaluate_surface(&surface, u_true, 1.0).expect("接缝邻域点");
        // 目标点确实在曲面上（不是靠放宽容差蒙过去）。
        assert!(target.distance_to(Point3::new(1.0, 0.0, 3.0)) < 0.02);

        for seed in [[0.0, 1.0], [4.0, 1.0], [0.0, 0.0]] {
            let mut projector = UvProjector::new(surface.clone()).expect("projector");
            let uv = projector
                .project(target, Some(seed))
                .unwrap_or_else(|error| panic!("seed {seed:?} 应跨接缝收敛：{error}"));
            let residual = evaluate_surface(&surface, uv[0], uv[1])
                .expect("回代")
                .distance_to(target);
            assert!(
                residual < 1e-9,
                "seed {seed:?} 残差 {residual} 应 < 1e-9（旧实现卡在 0.011）"
            );
            let expected_u = period - period / 512.0;
            let delta = (uv[0] - expected_u)
                .abs()
                .min((uv[0] - expected_u + period).abs());
            assert!(
                delta < 1e-6,
                "seed {seed:?} 应落在等价分支 u = {expected_u}，实际 {uv:?}"
            );
        }
    }

    /// 采样点驱动的通用数值兜底：cone（v 无界）、torus（有限域）、revolution、
    /// extrusion（u 无界）都能反解并回代到原 3D 点。
    #[test]
    fn numeric_fallback_projects_surfaces_outside_the_closed_form_set() {
        let ring_samples = |surface: &Surface, v: f64| -> Vec<Point3> {
            (0..8)
                .map(|index| {
                    let u = index as f64 * TAU / 8.0;
                    evaluate_surface(surface, u, v).expect("surface sample")
                })
                .collect()
        };

        // 圆锥：v 是无界方向，参数域只能由采样点包围盒推出来。
        let cone = ConeSurface {
            apex: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::X,
            half_angle: 0.4,
        };
        let cone_surface = Surface::Cone(cone);
        let mut cone_points = ring_samples(&cone_surface, 1.0);
        cone_points.extend(ring_samples(&cone_surface, 3.0));
        let mut cone_projector =
            UvProjector::new_with_residual_and_points(cone_surface.clone(), 1e-9, &cone_points)
                .expect("cone projector");
        let cone_target = evaluate_surface(&cone_surface, 1.25, 2.0).expect("cone target");
        let cone_uv = cone_projector
            .project(cone_target, None)
            .expect("cone project");
        assert!((cone_uv[0] - 1.25).abs() < 1e-7, "cone u = {cone_uv:?}");
        assert!((cone_uv[1] - 2.0).abs() < 1e-7, "cone v = {cone_uv:?}");
        assert!(
            cone_projector
                .eval(cone_uv)
                .unwrap()
                .distance_to(cone_target)
                < 1e-9
        );

        // 圆环：两个方向都有限，数值兜底同样可用。
        let torus = TorusSurface {
            center: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::X,
            major_radius: 3.0,
            minor_radius: 1.0,
        };
        let torus_surface = Surface::Torus(torus);
        let torus_points = ring_samples(&torus_surface, 1.1);
        let mut torus_projector =
            UvProjector::new_with_residual_and_points(torus_surface.clone(), 1e-9, &torus_points)
                .expect("torus projector");
        let torus_target = evaluate_surface(&torus_surface, 2.0, 4.0).expect("torus target");
        let torus_uv = torus_projector
            .project(torus_target, None)
            .expect("torus project");
        assert!((torus_uv[0] - 2.0).abs() < 1e-7, "torus u = {torus_uv:?}");
        assert!((torus_uv[1] - 4.0).abs() < 1e-7, "torus v = {torus_uv:?}");

        // 旋转曲面：整周 u 周期，v 是轮廓参数。
        let revolution = RevolutionSurface {
            curve: Curve::Line(LineCurve {
                reversed: false,
                start: Point3::new(1.0, 0.0, 0.0),
                end: Point3::new(1.0, 0.0, 2.0),
            }),
            axis_origin: Point3::ORIGIN,
            axis_direction: Vec3::Z,
            u_domain: None,
            v_domain: None,
        };
        let revolution_surface = Surface::Revolution(revolution);
        let revolution_points = ring_samples(&revolution_surface, 0.5);
        let mut revolution_projector = UvProjector::new_with_residual_and_points(
            revolution_surface.clone(),
            1e-9,
            &revolution_points,
        )
        .expect("revolution projector");
        let revolution_target =
            evaluate_surface(&revolution_surface, 1.0, 0.75).expect("revolution target");
        let revolution_uv = revolution_projector
            .project(revolution_target, None)
            .expect("revolution project");
        assert!(
            (revolution_uv[0] - 1.0).abs() < 1e-7,
            "revolution u = {revolution_uv:?}"
        );
        assert!(
            (revolution_uv[1] - 0.75).abs() < 1e-7,
            "revolution v = {revolution_uv:?}"
        );

        // 拉伸曲面：u 无界（u_domain 未记录），由两端采样点包围盒推出。
        let extrusion = ExtrusionSurface {
            profile: Curve::Line(LineCurve {
                reversed: false,
                start: Point3::ORIGIN,
                end: Point3::new(0.0, 1.0, 0.0),
            }),
            vector: Vec3::Z,
            u_domain: None,
            v_domain: None,
        };
        let extrusion_surface = Surface::Extrusion(extrusion);
        let mut extrusion_points = Vec::new();
        for fraction in [0.0, 2.0] {
            for index in 0..5 {
                let v = index as f64 / 4.0;
                extrusion_points.push(
                    evaluate_surface(&extrusion_surface, fraction, v).expect("extrude sample"),
                );
            }
        }
        let mut extrusion_projector = UvProjector::new_with_residual_and_points(
            extrusion_surface.clone(),
            1e-9,
            &extrusion_points,
        )
        .expect("extrusion projector");
        let extrusion_target =
            evaluate_surface(&extrusion_surface, 1.5, 0.5).expect("extrusion target");
        let extrusion_uv = extrusion_projector
            .project(extrusion_target, None)
            .expect("extrusion project");
        assert!(
            (extrusion_uv[0] - 1.5).abs() < 1e-7,
            "extrusion u = {extrusion_uv:?}"
        );
        assert!(
            (extrusion_uv[1] - 0.5).abs() < 1e-7,
            "extrusion v = {extrusion_uv:?}"
        );

        // 没有采样点时仍然显式拒绝（不猜参数域）。
        let mut no_points = UvProjector::new(cone_surface).expect("projector");
        assert_eq!(
            no_points.project(cone_target, None).unwrap_err().code,
            "uv-project.unsupported-surface"
        );
    }
}
