//! 曲面 `(u, v)` 反解共享实现（裁决 A 里程碑 1）。
//!
//! 从 `geom-adv::boolean_curved` 下沉而来：解析曲面（plane / cylinder /
//! sphere）走闭式反解，NURBS 走 Newton（可选温启动 + 7×7 网格播种兜底）；
//! 周期 seam 由 [`UvProjector::wrap`] 与 [`unwrap_near`] 处理。
//!
//! `geom-adv` 的曲面布尔与 `geom-ops` 的面-参数域映射共用这一份实现；本模块
//! 只覆盖 plane/cylinder/sphere/NURBS 四种曲面，其它曲面返回
//! `uv-project.unsupported-surface`。
//!
//! 错误码（稳定）：`uv-project.unsupported-surface`、
//! `uv-project.cylinder-axis`、`uv-project.nurbs-domain`、
//! `uv-project.nurbs-convergence`。

use std::f64::consts::TAU;

use geom_core::math::Point3;
use geom_core::surface::{NurbsSurface, PlaneSurface, Surface};
use geom_nurbs::{evaluate_surface, surface_derivatives};

use crate::error::{OpsError, OpsResult};
use crate::uv::Uv;

/// 曲面 `(u, v)` 反解器（解析优先，NURBS 走 Newton）。
pub struct UvProjector {
    surface: Surface,
    domain: Option<([f64; 2], [f64; 2])>,
    period_u: Option<f64>,
    u_origin: Option<f64>,
    last: Option<Uv>,
    /// NURBS 反解允许的 3D 残差（`None` = 严格 1e-9·scale）。
    residual_tolerance: Option<f64>,
}

impl UvProjector {
    pub fn new(surface: Surface) -> OpsResult<Self> {
        let domain = surface.natural_domain();
        let period_u = detect_period_u(&surface, domain)?;
        let u_origin = domain.map(|(u, _)| u[0]);
        Ok(Self {
            surface,
            domain,
            period_u,
            u_origin,
            last: None,
            residual_tolerance: None,
        })
    }

    /// 允许多大 3D 残差（用于质量属性：输出边界是折线，顶点可能偏离曲面
    /// 一个弦高，不能按 1e-9 严格要求）。
    pub fn new_with_residual(surface: Surface, residual_tolerance: f64) -> OpsResult<Self> {
        let mut projector = Self::new(surface)?;
        projector.residual_tolerance = Some(residual_tolerance.max(1e-12));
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
                nurbs_uv(
                    &self.surface,
                    nurbs,
                    point,
                    seed,
                    domain,
                    self.residual_tolerance,
                )?
            }
            _ => {
                return Err(OpsError::new(
                    "uv-project.unsupported-surface",
                    format!("曲面类型 {} 不支持", self.surface.kind()),
                ))
            }
        };
        self.last = Some(uv);
        Ok(uv)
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

fn nurbs_uv(
    surface: &Surface,
    nurbs: &NurbsSurface,
    point: Point3,
    seed: Option<Uv>,
    domain: ([f64; 2], [f64; 2]),
    residual_tolerance: Option<f64>,
) -> OpsResult<Uv> {
    let _ = nurbs;
    if let Some(seed) = seed {
        if let Ok(uv) = nurbs_newton(surface, point, seed, domain, residual_tolerance) {
            return Ok(uv);
        }
    }
    // 温启动失败（典型：点落在周期接缝附近，上一点的参数在另一侧）：
    // 用网格播种重来一次。
    nurbs_newton(
        surface,
        point,
        nurbs_grid_seed(surface, point, domain)?,
        domain,
        residual_tolerance,
    )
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
    domain: ([f64; 2], [f64; 2]),
    residual_tolerance: Option<f64>,
) -> OpsResult<Uv> {
    let (u_domain, v_domain) = domain;
    let scale = ((u_domain[1] - u_domain[0])
        .abs()
        .max((v_domain[1] - v_domain[0]).abs()))
    .max(1.0);
    let residual_tolerance = residual_tolerance.unwrap_or(1e-9 * scale);
    let mut uv = seed;
    for _ in 0..48 {
        let partials = surface_derivatives(surface, uv[0], uv[1])?;
        let residual = partials.point - point;
        if residual.length() <= residual_tolerance {
            return Ok(uv);
        }
        let a = partials.du.dot(partials.du);
        let b = partials.du.dot(partials.dv);
        let c = partials.dv.dot(partials.dv);
        let determinant = a * c - b * b;
        if determinant.abs() <= 1e-28 {
            break;
        }
        let d = -partials.du.dot(residual);
        let e = -partials.dv.dot(residual);
        let delta_u = (d * c - b * e) / determinant;
        let delta_v = (a * e - b * d) / determinant;
        let mut next = [uv[0] + delta_u, uv[1] + delta_v];
        next[0] = next[0].clamp(u_domain[0], u_domain[1]);
        next[1] = next[1].clamp(v_domain[0], v_domain[1]);
        let movement = (next[0] - uv[0]).abs() + (next[1] - uv[1]).abs();
        uv = next;
        if movement <= 1e-15 * scale {
            break;
        }
    }
    let residual = evaluate_surface(surface, uv[0], uv[1])?.distance_to(point);
    if residual > residual_tolerance * 100.0 {
        return Err(OpsError::new(
            "uv-project.nurbs-convergence",
            format!("NURBS 曲面反解不收敛（残差 {residual}，点 {point}）"),
        ));
    }
    Ok(uv)
}

/// 把 `value` 平移到离 `reference` 最近的等价角（相差 `period` 的整数倍）。
pub fn unwrap_near(value: f64, reference: f64, period: f64) -> f64 {
    if period <= 0.0 {
        return value;
    }
    value + ((reference - value) / period).round() * period
}
