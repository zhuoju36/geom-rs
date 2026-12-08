//! 面-参数域映射（M4.1）：曲线投影、UV 环提取、自然域与面积。
//!
//! 这是 trim / untrim / split / join / hole 的公共底座：
//! - [`project_curve_to_surface`]：把 3D 曲线投到曲面参数域。解析曲面
//!   （plane/cylinder/cone/sphere/torus）用解析反解；NURBS/旋转/拉伸曲面用
//!   M4.0 曲线-曲面求交命中 + 参数网格做 Newton 种子，再解最小距离。
//! - [`face_uv_loops`]：把面环采样成 UV 多边形（优先用 `curve2d`；只有 3D
//!   曲线时投影），供 2D 多边形布尔使用。
//! - [`face_natural_domain`]：未修剪自然域；有记录用记录，否则由曲面自然域
//!   + 外环包围盒推导。
//! - [`face_area`]：平面/圆柱走解析（Green 公式 / `R·ΔuΔv`），其它曲面走
//!   参数多边形耳切 + Gauss 数值积分。
//!
//! ## M6.1 沿方向投影
//!
//! [`project_curve_to_surface_along`] 与最近点投影并列：对每个曲线点求
//! `S(u, v) = C(t) + s·direction`（解析曲面闭式二次求根；圆环/NURBS/旋转/
//! 拉伸曲面参数三角化 + 3×3 Newton），返回 UV 曲线/点、有符号距离与残差；
//! 无交 / 相切 / 多解 / 平行 / 重合均显式（错误码或 `tangent`/warning）。
//!
//! 限制：UV 环不能跨周期 seam（会得到不连续参数多边形）；解析反解假定
//! 曲面轴/参考轴在数值上正交（与 `geom-nurbs` 的解析参数化一致）。

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use geom_core::brep::{Brep, LoopKind, NaturalDomain};
use geom_core::curve::PolylineCurve;
use geom_core::math::{Point3, Vec3};
use geom_core::{Curve, Surface};
use geom_nurbs::curve_surface::{
    intersect_curve_surface_report, CurveSurfaceHit, IntersectOptions,
};
use geom_nurbs::surface::{is_periodic, normalize_parameters, surface_domain};
use geom_nurbs::{evaluate_any, evaluate_surface, surface_derivatives, to_nurbs};

use crate::construct::{curve_scale, gauss4, gauss8};
use crate::error::{OpsError, OpsResult};
use crate::uv::{
    clean_polygon, dedupe_polygon, distance, distance_point_segment, point3_to_uv, polygon_area,
    signed_area, uv_to_point3, Uv,
};
use crate::uv_project::{unwrap_near, UvProjector};

/* ───────────────────────── 曲线投影 ───────────────────────── */

/// 曲线投影选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ProjectionOptions {
    /// 允许的最大 3D 残差 `|S(u, v) - C(t)|`（模型单位）。
    pub tolerance: f64,
    /// 曲线自适应折线的弦高。
    pub chord_tolerance: f64,
    /// 曲线自适应折线的切向角容差（弧度）。
    pub angle_tolerance: f64,
    /// 数值反解的参数收敛容差（相对参数域跨度）。
    pub parameter_tolerance: f64,
    /// 数值反解最大迭代次数。
    pub max_iterations: usize,
    /// 数值反解参数网格每方向采样数。
    pub grid_samples: usize,
    /// 是否调用 M4.0 曲线-曲面求交并把它作为数值反解的种子/诊断。
    pub intersection_seeds: bool,
    /// 是否要求曲线真的落在曲面上（残差超 `tolerance` 报错）。
    pub require_on_surface: bool,
}

impl Default for ProjectionOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-7,
            chord_tolerance: 1e-6,
            angle_tolerance: 0.2,
            parameter_tolerance: 1e-12,
            max_iterations: 64,
            grid_samples: 12,
            intersection_seeds: true,
            require_on_surface: true,
        }
    }
}

/// 一个曲线采样点的投影结果。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ProjectedSample {
    /// 曲线自然参数。
    pub parameter: f64,
    pub u: f64,
    pub v: f64,
    /// 曲线上的点。
    pub point: Point3,
    /// `|S(u, v) - C(t)|`。
    pub residual: f64,
}

/// 曲线投影报告。
#[derive(Clone, Debug, PartialEq)]
pub struct CurveProjectionReport {
    /// 按曲线参数升序。
    pub samples: Vec<ProjectedSample>,
    /// 所有采样点的最大 3D 残差。
    pub max_residual: f64,
    /// M4.0 曲线-曲面求交命中（`intersection_seeds = false` 时为空）。
    pub intersection_hits: Vec<CurveSurfaceHit>,
    /// 可读 warning（求交重合/未收敛等）。
    pub warnings: Vec<String>,
}

impl CurveProjectionReport {
    /// 采样点对应的 UV 折线。
    pub fn uv_points(&self) -> Vec<Uv> {
        self.samples
            .iter()
            .map(|sample| [sample.u, sample.v])
            .collect()
    }
}

fn is_analytic(surface: &Surface) -> bool {
    matches!(
        surface,
        Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
    )
}

/// 数值曲面（NURBS / 旋转 / 拉伸 / 圆锥）的参数域；无界方向从采样点推导。
fn numeric_domain(surface: &Surface, points: &[Point3]) -> OpsResult<([f64; 2], [f64; 2])> {
    let (u_range, v_range) = surface_domain(surface).ok_or_else(|| {
        OpsError::new(
            "project.surface-domain",
            format!("曲面 {} 没有可用的参数域", surface.kind()),
        )
    })?;
    let u_range = if u_range[0].is_finite() && u_range[1].is_finite() {
        u_range
    } else {
        derive_unbounded_u(surface, points)?
    };
    let v_range = if v_range[0].is_finite() && v_range[1].is_finite() {
        v_range
    } else {
        derive_unbounded_v(surface, points)?
    };
    if u_range[0] >= u_range[1] || v_range[0] >= v_range[1] {
        return Err(OpsError::new(
            "project.surface-domain",
            "曲面参数域必须是非退化区间",
        ));
    }
    Ok((u_range, v_range))
}

/// 拉伸曲面 u 方向无界：用 `P = profile(v) + u * vector` 反推。
fn derive_unbounded_u(surface: &Surface, points: &[Point3]) -> OpsResult<[f64; 2]> {
    let Surface::Extrusion(extrusion) = surface else {
        return Err(OpsError::new(
            "project.surface-domain",
            format!("曲面 {} 的 u 方向无界，无法推导参数域", surface.kind()),
        ));
    };
    let vector = extrusion.vector;
    let length_squared = vector.dot(vector);
    if length_squared <= 0.0 {
        return Err(OpsError::new(
            "project.surface-domain",
            "拉伸曲面的拉伸向量为零，无法推导 u 参数域",
        ));
    }
    let profile_domain = geom_nurbs::any_domain(&extrusion.profile)
        .ok_or_else(|| OpsError::new("project.surface-domain", "拉伸曲面轮廓曲线参数域非法"))?;
    let middle = 0.5 * (profile_domain[0] + profile_domain[1]);
    let anchor = evaluate_any(&extrusion.profile, middle)?;
    let mut minimum = f64::INFINITY;
    let mut maximum = f64::NEG_INFINITY;
    for point in points {
        let value = (*point - anchor).dot(vector) / length_squared;
        minimum = minimum.min(value);
        maximum = maximum.max(value);
    }
    if !minimum.is_finite() || !maximum.is_finite() || minimum >= maximum {
        return Err(OpsError::new(
            "project.surface-domain",
            "拉伸曲面 u 参数域推导失败（曲线采样点退化）",
        ));
    }
    let margin = (maximum - minimum) * 0.25 + 1e-6;
    Ok([minimum - margin, maximum + margin])
}

/// 圆锥面 v（顶点沿轴的有向距离）无界：用 `P = apex + axis·v + radial·(v·tanα)`
/// 反推 `v = (P − apex)·axis`。
fn derive_unbounded_v(surface: &Surface, points: &[Point3]) -> OpsResult<[f64; 2]> {
    let Surface::Cone(cone) = surface else {
        return Err(OpsError::new(
            "project.surface-domain",
            format!(
                "曲面 {} 的 v 方向无界，无法从采样点推导参数域",
                surface.kind()
            ),
        ));
    };
    let axis = cone
        .axis
        .normalized()
        .ok_or_else(|| OpsError::new("project.surface-domain", "圆锥轴退化，无法推导 v 参数域"))?;
    let mut minimum = f64::INFINITY;
    let mut maximum = f64::NEG_INFINITY;
    for point in points {
        let value = (*point - cone.apex).dot(axis);
        minimum = minimum.min(value);
        maximum = maximum.max(value);
    }
    if !minimum.is_finite() || !maximum.is_finite() || minimum >= maximum {
        return Err(OpsError::new(
            "project.surface-domain",
            "圆锥面 v 参数域推导失败（曲线采样点退化）",
        ));
    }
    let margin = (maximum - minimum) * 0.25 + 1e-6;
    Ok([minimum - margin, maximum + margin])
}

/// 数值曲面的种子网格 + 周期信息。
///
/// `pub(crate)`：`uv_project::UvProjector` 的通用数值反解兜底复用同一套网格播种 +
/// 最小距离 Newton（不另写一套）。
pub(crate) struct NumericSeeds {
    seeds: Vec<(f64, f64, Point3)>,
    domain: ([f64; 2], [f64; 2]),
    periodic: (bool, bool),
    scale: f64,
}

impl NumericSeeds {
    pub(crate) fn build(
        surface: &Surface,
        points: &[Point3],
        grid_samples: usize,
    ) -> OpsResult<Self> {
        let domain = numeric_domain(surface, points)?;
        let periodic = geom_nurbs::surface::is_periodic(surface);
        let samples = grid_samples.max(2);
        let mut seeds = Vec::with_capacity((samples + 1) * (samples + 1));
        for i in 0..=samples {
            let u = domain.0[0] + (domain.0[1] - domain.0[0]) * i as f64 / samples as f64;
            for j in 0..=samples {
                let v = domain.1[0] + (domain.1[1] - domain.1[0]) * j as f64 / samples as f64;
                let point = evaluate_surface(surface, u, v)?;
                seeds.push((u, v, point));
            }
        }
        let scale = (domain.0[1] - domain.0[0])
            .abs()
            .max((domain.1[1] - domain.1[0]).abs())
            .max(1.0);
        Ok(Self {
            seeds,
            domain,
            periodic,
            scale,
        })
    }

    fn add_seed(&mut self, surface: &Surface, u: f64, v: f64) -> OpsResult<()> {
        let point = evaluate_surface(surface, u, v)?;
        self.seeds.push((u, v, point));
        Ok(())
    }

    pub(crate) fn scale(&self) -> f64 {
        self.scale
    }

    fn nearest(&self, target: Point3) -> (f64, f64) {
        let mut best = self.seeds[0];
        let mut best_distance = best.2.distance_to(target);
        for seed in self.seeds.iter().skip(1) {
            let distance = seed.2.distance_to(target);
            if distance < best_distance {
                best = *seed;
                best_distance = distance;
            }
        }
        (best.0, best.1)
    }
}

struct Projector<'a> {
    surface: &'a Surface,
    options: ProjectionOptions,
    numeric: Option<NumericSeeds>,
}

impl<'a> Projector<'a> {
    fn new(surface: &'a Surface, points: &[Point3], options: ProjectionOptions) -> OpsResult<Self> {
        let numeric = if is_analytic(surface) {
            None
        } else {
            Some(NumericSeeds::build(surface, points, options.grid_samples)?)
        };
        Ok(Self {
            surface,
            options,
            numeric,
        })
    }

    fn add_intersection_seeds(&mut self, hits: &[CurveSurfaceHit]) -> OpsResult<()> {
        if let Some(seeds) = &mut self.numeric {
            for hit in hits {
                seeds.add_seed(self.surface, hit.u, hit.v)?;
            }
        }
        Ok(())
    }

    fn project(&self, point: Point3) -> OpsResult<(f64, f64)> {
        if let Some(analytic) = analytic_parameters(self.surface, point)? {
            return Ok(normalize_parameters(self.surface, analytic.0, analytic.1));
        }
        let seeds = self.numeric.as_ref().ok_or_else(|| {
            OpsError::new(
                "project.surface",
                "数值反解缺少参数种子（曲面既非解析也不是可反解的 NURBS）",
            )
        })?;
        refine_surface_inverse(self.surface, point, seeds, &self.options)
    }
}

/// 解析曲面反解：返回参数 `(u, v)`；无解析解返回 `None`。
fn analytic_parameters(surface: &Surface, point: Point3) -> OpsResult<Option<(f64, f64)>> {
    match surface {
        Surface::Plane(plane) => {
            let direction = point - plane.origin;
            let x_axis = plane.x_axis;
            let y_axis = plane.y_axis();
            let xx = x_axis.dot(x_axis);
            let xy = x_axis.dot(y_axis);
            let yy = y_axis.dot(y_axis);
            let determinant = xx * yy - xy * xy;
            let scale = (xx + yy).max(1.0);
            if determinant.abs() <= 1e-24 * scale * scale {
                return Err(OpsError::new(
                    "project.plane-axes",
                    "平面 xAxis 与 yAxis 线性相关，无法反解参数",
                ));
            }
            let bx = direction.dot(x_axis);
            let by = direction.dot(y_axis);
            let u = (bx * yy - by * xy) / determinant;
            let v = (xx * by - xy * bx) / determinant;
            Ok(Some((u, v)))
        }
        Surface::Cylinder(cylinder) => {
            let axis = unit(cylinder.axis, "cylinder.axis")?;
            let x_axis = unit(cylinder.x_axis, "cylinder.xAxis")?;
            let y_axis = axis.cross(x_axis);
            let direction = point - cylinder.origin;
            let v = direction.dot(axis);
            let radial = direction - axis * v;
            let radial_length = radial.length();
            if radial_length <= 1e-15 {
                return Ok(None);
            }
            let u = radial.dot(y_axis).atan2(radial.dot(x_axis));
            Ok(Some((u.rem_euclid(TAU), v)))
        }
        Surface::Cone(cone) => {
            let axis = unit(cone.axis, "cone.axis")?;
            let x_axis = unit(cone.x_axis, "cone.xAxis")?;
            let y_axis = axis.cross(x_axis);
            let direction = point - cone.apex;
            let v = direction.dot(axis);
            let radial = direction - axis * v;
            if radial.length() <= 1e-15 {
                return Ok(None);
            }
            let u = radial.dot(y_axis).atan2(radial.dot(x_axis));
            Ok(Some((u.rem_euclid(TAU), v)))
        }
        Surface::Sphere(sphere) => {
            let direction = point - sphere.center;
            if direction.length() <= 1e-15 {
                return Ok(None);
            }
            let u = direction.y.atan2(direction.x).rem_euclid(TAU);
            let sine = (direction.z / sphere.radius).clamp(-1.0, 1.0);
            let v = sine.asin();
            Ok(Some((u, v)))
        }
        Surface::Torus(torus) => {
            let axis = unit(torus.axis, "torus.axis")?;
            let x_axis = unit(torus.x_axis, "torus.xAxis")?;
            let y_axis = axis.cross(x_axis);
            let direction = point - torus.center;
            let axial = direction.dot(axis);
            let radial = direction - axis * axial;
            let radial_length = radial.length();
            if radial_length <= 1e-15 {
                return Ok(None);
            }
            let u = radial.dot(y_axis).atan2(radial.dot(x_axis));
            let v = axial.atan2(radial_length - torus.major_radius);
            Ok(Some((u.rem_euclid(TAU), v.rem_euclid(TAU))))
        }
        _ => Ok(None),
    }
}

fn unit(vector: Vec3, code: &'static str) -> OpsResult<Vec3> {
    vector
        .normalized()
        .ok_or_else(|| OpsError::new(code, "曲面轴向量退化（长度为 0），无法反解参数"))
}

/// 数值最小距离反解：Gauss-Newton（`JᵀJ + λI`）。
///
/// `pub(crate)`：`uv_project::UvProjector` 的通用数值反解兜底复用同一实现。
pub(crate) fn refine_surface_inverse(
    surface: &Surface,
    target: Point3,
    seeds: &NumericSeeds,
    options: &ProjectionOptions,
) -> OpsResult<(f64, f64)> {
    let (u, v) = seeds.nearest(target);
    refine_surface_inverse_from(surface, target, seeds, [u, v], options)
}

/// 从给定初值（温启动）出发的 [`refine_surface_inverse`]。
///
/// 调用方（质量属性逐点投影）用上一点的 UV 作初值，保证周期曲面/接缝附近的
/// 参数连续；初值先按参数域回绕/夹取，再走同一套 Newton。
pub(crate) fn refine_surface_inverse_from(
    surface: &Surface,
    target: Point3,
    seeds: &NumericSeeds,
    start: Uv,
    options: &ProjectionOptions,
) -> OpsResult<(f64, f64)> {
    let mut u = wrap_or_clamp(start[0], seeds.domain.0, seeds.periodic.0);
    let mut v = wrap_or_clamp(start[1], seeds.domain.1, seeds.periodic.1);
    let mut best = {
        let partials = surface_derivatives(surface, u, v)?;
        let distance = partials.point.distance_to(target);
        (distance, u, v)
    };
    let step_limit_u = (seeds.domain.0[1] - seeds.domain.0[0]).abs() * 0.25;
    let step_limit_v = (seeds.domain.1[1] - seeds.domain.1[0]).abs() * 0.25;
    for _ in 0..options.max_iterations {
        let partials = surface_derivatives(surface, u, v)?;
        let residual = partials.point - target;
        let distance = residual.length();
        if distance < best.0 {
            best = (distance, u, v);
        }
        if distance <= 1e-14 * seeds.scale {
            break;
        }
        let a = partials.du.dot(partials.du);
        let b = partials.du.dot(partials.dv);
        let c = partials.dv.dot(partials.dv);
        let g1 = partials.du.dot(residual);
        let g2 = partials.dv.dot(residual);
        let mut aaa = a;
        let mut ccc = c;
        let mut determinant = aaa * ccc - b * b;
        let trace = (a + c).max(1e-30);
        if determinant.abs() <= 1e-20 * trace * trace {
            let lambda = 1e-10 * trace;
            aaa += lambda;
            ccc += lambda;
            determinant = aaa * ccc - b * b;
        }
        if determinant.abs() <= 1e-30 * trace * trace {
            break;
        }
        let mut step_u = (-g1 * ccc + b * g2) / determinant;
        let mut step_v = (-aaa * g2 + b * g1) / determinant;
        if !step_u.is_finite() || !step_v.is_finite() {
            break;
        }
        step_u = step_u.clamp(-step_limit_u, step_limit_u);
        step_v = step_v.clamp(-step_limit_v, step_limit_v);
        u = wrap_or_clamp(u + step_u, seeds.domain.0, seeds.periodic.0);
        v = wrap_or_clamp(v + step_v, seeds.domain.1, seeds.periodic.1);
        let step = (step_u.abs() / seeds.scale).max(step_v.abs() / seeds.scale);
        if step <= options.parameter_tolerance {
            break;
        }
    }
    let partials = surface_derivatives(surface, u, v)?;
    let distance = partials.point.distance_to(target);
    if distance < best.0 {
        best = (distance, u, v);
    }
    Ok((best.1, best.2))
}

fn wrap_or_clamp(value: f64, range: [f64; 2], periodic: bool) -> f64 {
    if periodic {
        let period = range[1] - range[0];
        if period > 0.0 {
            return range[0] + (value - range[0]).rem_euclid(period);
        }
    }
    value.clamp(range[0], range[1])
}

/// 曲线初始采样参数：定义域端点 + 结点断点 + 每个非零结点区间均分。
fn projection_parameters(nurbs: &geom_core::NurbsCurve, per_span: usize) -> OpsResult<Vec<f64>> {
    let domain = geom_nurbs::curve_domain(nurbs)?;
    let span = (domain[1] - domain[0]).abs().max(1.0);
    let mut breaks: Vec<f64> = vec![domain[0], domain[1]];
    for knot in &nurbs.knots {
        if *knot > domain[0] && *knot < domain[1] {
            breaks.push(*knot);
        }
    }
    breaks.sort_by(|first, second| {
        first
            .partial_cmp(second)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    breaks.dedup_by(|first, second| (*first - *second).abs() <= 1e-12 * span);
    let per_span = per_span.max(2);
    let mut parameters = Vec::with_capacity(breaks.len() * per_span + 1);
    for pair in breaks.windows(2) {
        let (start, end) = (pair[0], pair[1]);
        if end <= start {
            continue;
        }
        for index in 0..per_span {
            parameters.push(start + (end - start) * index as f64 / per_span as f64);
        }
    }
    parameters.push(domain[1]);
    parameters.dedup_by(|first, second| (*first - *second).abs() <= 1e-12 * span);
    Ok(parameters)
}

/// 在参数中点做 UV 自适应细分：UV 中点与弦中点偏差超过容差才继续细分。
#[allow(clippy::too_many_arguments)]
fn refine_projection_interval(
    nurbs: &geom_core::NurbsCurve,
    projector: &Projector<'_>,
    start_parameter: f64,
    start_uv: (f64, f64),
    end_parameter: f64,
    end_point: Point3,
    end_uv: (f64, f64),
    tolerance: f64,
    depth: usize,
    output: &mut Vec<(f64, Point3, (f64, f64))>,
) -> OpsResult<()> {
    let middle_parameter = 0.5 * (start_parameter + end_parameter);
    let middle_point = geom_nurbs::evaluate(nurbs, middle_parameter)?;
    let middle_uv = projector.project(middle_point)?;
    let chord_uv = (0.5 * (start_uv.0 + end_uv.0), 0.5 * (start_uv.1 + end_uv.1));
    let deviation = distance([middle_uv.0, middle_uv.1], [chord_uv.0, chord_uv.1]);
    if deviation <= tolerance || depth >= 24 {
        output.push((end_parameter, end_point, end_uv));
        return Ok(());
    }
    refine_projection_interval(
        nurbs,
        projector,
        start_parameter,
        start_uv,
        middle_parameter,
        middle_point,
        middle_uv,
        tolerance,
        depth + 1,
        output,
    )?;
    refine_projection_interval(
        nurbs,
        projector,
        middle_parameter,
        middle_uv,
        end_parameter,
        end_point,
        end_uv,
        tolerance,
        depth + 1,
        output,
    )
}

/// 把 3D 曲线投影到曲面参数域。
///
/// 做法：曲线自适应折线化 → 每个采样点求曲面反解（解析或 Newton）→ 统一检查
/// 最大 3D 残差。NURBS/旋转/拉伸曲面额外调用 M4.0
/// [`intersect_curve_surface_report`]，把横截命中作为 Newton 种子并写进报告；
/// 解析曲面不需要种子，因此只保留求交诊断信息。
pub fn project_curve_to_surface(
    curve: &Curve,
    surface: &Surface,
    options: &ProjectionOptions,
) -> OpsResult<CurveProjectionReport> {
    if !options.tolerance.is_finite() || options.tolerance < 0.0 {
        return Err(OpsError::new(
            "project.tolerance",
            format!("投影容差必须是非负有限数，实际为 {}", options.tolerance),
        ));
    }
    let nurbs = to_nurbs(curve)?;
    let parameters = projection_parameters(&nurbs, 8)?;
    let mut sample_points = Vec::with_capacity(parameters.len());
    for parameter in &parameters {
        sample_points.push(geom_nurbs::evaluate(&nurbs, *parameter)?);
    }
    if parameters.len() < 2 {
        return Err(OpsError::new(
            "project.curve",
            "曲线采样后少于 2 个点，无法投影",
        ));
    }

    let mut projector = Projector::new(surface, &sample_points, *options)?;
    let mut warnings = Vec::new();
    let mut hits = Vec::new();
    // 解析曲面有精确反解；曲线落在曲面上时 C-S 只会返回“重合”warning，没有
    // 离散交点。为控制耗时，只在数值曲面（NURBS/旋转/拉伸）上调用 C-S 取种子。
    if options.intersection_seeds && !is_analytic(surface) {
        let intersect_options = IntersectOptions {
            tolerance: options.tolerance.max(1e-9),
            polyline_chord_tolerance: options.chord_tolerance.max(1e-9),
            surface_samples: 4,
            max_iterations: 64,
            ..IntersectOptions::default()
        };
        match intersect_curve_surface_report(curve, surface, &intersect_options) {
            Ok(report) => {
                hits = report.hits;
                warnings.extend(report.warnings);
            }
            Err(error) => warnings.push(format!("曲线-曲面求交诊断失败（投影继续）：{error}")),
        }
        projector.add_intersection_seeds(&hits)?;
    }

    // 先投影初始采样，再在 UV 空间按弦高细化（对“曲线落在曲面上”最稳，
    // 也避免 3D 自适应折线在 C0 结点附近过度细分）。
    let mut initial: Vec<(f64, Point3, (f64, f64))> = Vec::with_capacity(parameters.len());
    for (parameter, point) in parameters.iter().zip(&sample_points) {
        initial.push((*parameter, *point, projector.project(*point)?));
    }
    let uv_tolerance = options.chord_tolerance.max(1e-12);
    let mut refined: Vec<(f64, Point3, (f64, f64))> = Vec::with_capacity(initial.len() * 2);
    refined.push(initial[0]);
    for pair in initial.windows(2) {
        refine_projection_interval(
            &nurbs,
            &projector,
            pair[0].0,
            pair[0].2,
            pair[1].0,
            pair[1].1,
            pair[1].2,
            uv_tolerance,
            0,
            &mut refined,
        )?;
    }

    let mut projected_samples = Vec::with_capacity(refined.len());
    let mut max_residual = 0.0_f64;
    for (parameter, point, (u, v)) in refined {
        let projected = evaluate_surface(surface, u, v)?;
        let residual = projected.distance_to(point);
        max_residual = max_residual.max(residual);
        projected_samples.push(ProjectedSample {
            parameter,
            u,
            v,
            point,
            residual,
        });
    }
    if options.require_on_surface && max_residual > options.tolerance {
        return Err(OpsError::new(
            "project.off-surface",
            format!(
                "曲线不在曲面上：最大 3D 残差 {max_residual} 超过容差 {}（面投影失败）",
                options.tolerance
            ),
        ));
    }
    Ok(CurveProjectionReport {
        samples: projected_samples,
        max_residual,
        intersection_hits: hits,
        warnings,
    })
}

/* ───────────────────────── 沿方向投影（M6.1） ───────────────────────── */

/// 沿方向投影选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AlongProjectionOptions {
    /// 允许的最大 3D 残差 `|S(u, v) - (C(t) + s·direction)|`。
    pub tolerance: f64,
    /// 输出 UV 折线的弦高（参数平面单位）。
    pub chord_tolerance: f64,
    /// 数值反解的参数收敛容差。
    pub parameter_tolerance: f64,
    /// 数值反解最大迭代次数。
    pub max_iterations: usize,
    /// 曲线初始采样：每个非零结点区间均分数（>= 2）。
    pub samples: usize,
    /// 数值曲面（NURBS/旋转/拉伸/圆环）的 u/v 三角化网格采样数（>= 4）。
    pub grid_samples: usize,
    /// 同一曲线点有多个解时是否报错（默认取 `|distance|` 最小分支并 warning）。
    pub require_unique: bool,
    /// 是否要求横截（相切解报错；默认只标记 `tangent` 并 warning）。
    pub require_transverse: bool,
}

impl Default for AlongProjectionOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-7,
            chord_tolerance: 1e-6,
            parameter_tolerance: 1e-12,
            max_iterations: 64,
            samples: 8,
            grid_samples: 16,
            require_unique: false,
            require_transverse: false,
        }
    }
}

/// 沿方向投影的一个解。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AlongProjectionHit {
    /// 曲面上的命中点 `S(u, v)`。
    pub point: Point3,
    pub u: f64,
    pub v: f64,
    /// `S(u, v) = C(t) + distance·direction` 中的有符号距离。
    pub distance: f64,
    /// `|S(u, v) - (C(t) + distance·direction)|`。
    pub residual: f64,
    /// 该解是否相切（方向与曲面法向近似垂直）。
    pub tangent: bool,
}

/// 一个曲线采样点的沿方向投影结果。
#[derive(Clone, Debug, PartialEq)]
pub struct AlongProjectionSample {
    /// 曲线自然参数。
    pub parameter: f64,
    /// 曲线上的点 `C(t)`。
    pub curve_point: Point3,
    /// 按 `|distance|` 升序的全部解；无解时为空。
    pub hits: Vec<AlongProjectionHit>,
    /// 选中的分支下标（`hits` 为空时无意义）。
    pub selected: usize,
}

impl AlongProjectionSample {
    /// 选中分支（无解时 `None`）。
    pub fn selected_hit(&self) -> Option<&AlongProjectionHit> {
        self.hits.get(self.selected)
    }
}

/// 沿给定方向把曲线投影到曲面参数域的报告。
#[derive(Clone, Debug, PartialEq)]
pub struct AlongProjectionReport {
    /// 按曲线参数升序。
    pub samples: Vec<AlongProjectionSample>,
    /// 所有解的最大 3D 残差。
    pub max_residual: f64,
    /// 可读说明（多解、相切、分支跳变等）。
    pub warnings: Vec<String>,
}

impl AlongProjectionReport {
    /// 选中分支的 UV 点列。
    pub fn uv_points(&self) -> Vec<Uv> {
        self.samples
            .iter()
            .filter_map(|sample| sample.selected_hit().map(|hit| [hit.u, hit.v]))
            .collect()
    }

    /// 选中分支的 UV 折线曲线（2D 坐标存在 `(x, y)`、`z = 0`）。
    pub fn uv_curve(&self) -> OpsResult<Curve> {
        let points: Vec<Point3> = self.uv_points().into_iter().map(uv_to_point3).collect();
        if points.len() < 2 {
            return Err(OpsError::new(
                "project.uv-curve",
                "沿方向投影的 UV 点数少于 2，无法构造 UV 曲线",
            ));
        }
        let closed = points[0].distance_to(*points.last().unwrap()) <= 1e-9;
        let mut points = points;
        if closed && points.len() > 2 {
            points.pop();
        }
        Ok(Curve::Polyline(PolylineCurve {
            reversed: false,
            points,
            closed,
        }))
    }
}

/// 沿 `direction` 把曲线投影到曲面：对每个曲线点求解
/// `S(u, v) = C(t) + s·direction`，返回 UV 曲线/点与残差。
///
/// - 解析曲面（plane/cylinder/cone/sphere）用闭式二次方程求根；
/// - 圆环/NURBS/旋转/拉伸曲面用参数网格三角化 + 3×3 Newton 反解；
/// - 无交 → `project.no-intersection`；相切标记 `tangent` 并 warning
///   （`require_transverse` 时 `project.tangent`）；多解取 `|distance|` 最小
///   分支并 warning（`require_unique` 时 `project.multiple-solutions`）；
/// - 残差超过 `options.tolerance` → `project.residual`。
pub fn project_curve_to_surface_along(
    curve: &Curve,
    surface: &Surface,
    direction: Vec3,
    options: &AlongProjectionOptions,
) -> OpsResult<AlongProjectionReport> {
    if !direction.is_finite() || direction.length_squared() <= 0.0 {
        return Err(OpsError::new(
            "project.direction",
            "沿方向投影的 direction 必须是有限非零向量",
        ));
    }
    if !options.tolerance.is_finite() || options.tolerance < 0.0 {
        return Err(OpsError::new(
            "project.tolerance",
            format!("投影容差必须是非负有限数，实际为 {}", options.tolerance),
        ));
    }
    if !options.chord_tolerance.is_finite() || options.chord_tolerance <= 0.0 {
        return Err(OpsError::new(
            "project.chord-tolerance",
            format!(
                "UV 弦高容差必须是有限正数，实际为 {}",
                options.chord_tolerance
            ),
        ));
    }
    if options.samples < 2 {
        return Err(OpsError::new(
            "project.samples",
            format!("曲线采样数至少为 2，实际为 {}", options.samples),
        ));
    }
    let direction = direction
        .normalized()
        .ok_or_else(|| OpsError::new("project.direction", "direction 归一化失败（零向量）"))?;

    let nurbs = to_nurbs(curve)?;
    let parameters = projection_parameters(&nurbs, options.samples)?;
    if parameters.len() < 2 {
        return Err(OpsError::new(
            "project.curve",
            "曲线采样后少于 2 个点，无法沿方向投影",
        ));
    }
    let numeric = AlongNumericData::new(surface, options.grid_samples)?;

    let mut initial: Vec<AlongProjectionSample> = Vec::with_capacity(parameters.len());
    for parameter in &parameters {
        let curve_point = geom_nurbs::evaluate(&nurbs, *parameter)?;
        let hits = solve_along_sample(surface, numeric.as_ref(), curve_point, direction, options)?;
        initial.push(AlongProjectionSample {
            parameter: *parameter,
            curve_point,
            hits,
            selected: 0,
        });
    }
    let mut refined: Vec<AlongProjectionSample> = Vec::with_capacity(initial.len() * 2);
    refined.push(initial[0].clone());
    for pair in initial.windows(2) {
        refine_along_interval(
            &nurbs,
            surface,
            numeric.as_ref(),
            direction,
            &pair[0],
            &pair[1],
            options.chord_tolerance.max(1e-12),
            0,
            options,
            &mut refined,
        )?;
    }

    // 明确无交 / 多解 / 相切 / 残差。
    let mut missing = Vec::new();
    let mut multiple = Vec::new();
    let mut tangent_count = 0usize;
    for sample in &refined {
        if sample.hits.is_empty() {
            missing.push(sample.parameter);
        } else {
            if sample.hits.len() > 1 {
                multiple.push(sample.parameter);
            }
            if sample.selected_hit().is_some_and(|hit| hit.tangent) {
                tangent_count += 1;
            }
        }
    }
    if !missing.is_empty() {
        return Err(OpsError::new(
            "project.no-intersection",
            format!(
                "沿方向投影无交点：{} 个曲线采样点未命中曲面（首个参数 {:.6e}）",
                missing.len(),
                missing[0]
            ),
        ));
    }
    if options.require_unique && !multiple.is_empty() {
        return Err(OpsError::new(
            "project.multiple-solutions",
            format!(
                "沿方向投影存在多解：{} 个采样点有多于 1 个交点（首个参数 {:.6e}），require_unique 要求唯一解",
                multiple.len(),
                multiple[0]
            ),
        ));
    }
    let mut warnings = Vec::new();
    if !multiple.is_empty() {
        warnings.push(format!(
            "沿方向投影存在多解：{} 个采样点有多个交点，已取 |distance| 最小分支",
            multiple.len()
        ));
    }
    if tangent_count > 0 {
        if options.require_transverse {
            return Err(OpsError::new(
                "project.tangent",
                format!("沿方向投影存在 {tangent_count} 个相切采样点，require_transverse 要求横截"),
            ));
        }
        warnings.push(format!(
            "沿方向投影存在 {tangent_count} 个相切采样点（方向与曲面法向近似垂直）"
        ));
    }

    let mut max_residual = 0.0_f64;
    for sample in &refined {
        for hit in &sample.hits {
            max_residual = max_residual.max(hit.residual);
        }
    }
    let scale = curve_scale(curve)?.max(1.0);
    let residual_tolerance = options.tolerance.max(scale * 1e-12);
    if max_residual > residual_tolerance {
        return Err(OpsError::new(
            "project.residual",
            format!(
                "沿方向投影残差 {max_residual} 超过容差 {residual_tolerance}（反解未收敛，拒绝伪造交点）"
            ),
        ));
    }
    // 分支跳变（选中分支在相邻采样点之间 UV 距离过大）显式 warning。
    let mut jumps = 0usize;
    for pair in refined.windows(2) {
        let (Some(first), Some(second)) = (pair[0].selected_hit(), pair[1].selected_hit()) else {
            continue;
        };
        if distance([first.u, first.v], [second.u, second.v]) > PI {
            jumps += 1;
        }
    }
    if jumps > 0 {
        warnings.push(format!(
            "选中分支在 {jumps} 处相邻采样点之间发生 UV 跳变（可能是周期 seam/多解分支切换）"
        ));
    }

    Ok(AlongProjectionReport {
        samples: refined,
        max_residual,
        warnings,
    })
}

fn solve_along_sample(
    surface: &Surface,
    numeric: Option<&AlongNumericData>,
    curve_point: Point3,
    direction: Vec3,
    options: &AlongProjectionOptions,
) -> OpsResult<Vec<AlongProjectionHit>> {
    if let Some(hits) = analytic_along_hits(surface, curve_point, direction, options)? {
        return Ok(hits);
    }
    let data = numeric.ok_or_else(|| {
        OpsError::new(
            "project.unsupported",
            format!("曲面 {} 没有对应的沿方向投影实现", surface.kind()),
        )
    })?;
    data.hits(surface, curve_point, direction, options)
}

fn analytic_along_hits(
    surface: &Surface,
    curve_point: Point3,
    direction: Vec3,
    options: &AlongProjectionOptions,
) -> OpsResult<Option<Vec<AlongProjectionHit>>> {
    match surface {
        Surface::Plane(plane) => Ok(Some(plane_along_hits(
            surface,
            plane,
            curve_point,
            direction,
            options,
        )?)),
        Surface::Cylinder(cylinder) => Ok(Some(cylinder_along_hits(
            surface,
            cylinder,
            curve_point,
            direction,
            options,
        )?)),
        Surface::Sphere(sphere) => Ok(Some(sphere_along_hits(
            surface,
            sphere,
            curve_point,
            direction,
            options,
        )?)),
        Surface::Cone(cone) => Ok(Some(cone_along_hits(
            surface,
            cone,
            curve_point,
            direction,
            options,
        )?)),
        _ => Ok(None),
    }
}

fn plane_along_hits(
    surface: &Surface,
    plane: &geom_core::surface::PlaneSurface,
    curve_point: Point3,
    direction: Vec3,
    options: &AlongProjectionOptions,
) -> OpsResult<Vec<AlongProjectionHit>> {
    let normal = plane.normal.normalized().ok_or_else(|| {
        OpsError::new("project.plane", "平面法向退化（长度为 0），无法沿方向投影")
    })?;
    let offset = (plane.origin - curve_point).dot(normal);
    if offset.abs() <= options.tolerance {
        return Err(OpsError::new(
            "project.coincident",
            "曲线点落在平面上：沿方向投影有无限多解，拒绝伪造 UV",
        ));
    }
    let denominator = direction.dot(normal);
    if denominator.abs() <= 1e-12 {
        return Err(OpsError::new(
            "project.parallel",
            "投影方向与平面平行，曲线与曲面没有唯一交点",
        ));
    }
    let distance_along = offset / denominator;
    let (u, v) = analytic_parameters(surface, curve_point + direction * distance_along)?
        .ok_or_else(|| OpsError::new("project.plane", "平面上命中点反解参数失败"))?;
    Ok(vec![along_hit_from_uv(
        surface,
        curve_point,
        direction,
        u,
        v,
        false,
        options,
    )?])
}

fn cylinder_along_hits(
    surface: &Surface,
    cylinder: &geom_core::surface::CylinderSurface,
    curve_point: Point3,
    direction: Vec3,
    options: &AlongProjectionOptions,
) -> OpsResult<Vec<AlongProjectionHit>> {
    let axis = unit(cylinder.axis, "project.cylinder")?;
    let x_axis = unit(cylinder.x_axis, "project.cylinder")?;
    let y_axis = axis.cross(x_axis);
    let relative = curve_point - cylinder.origin;
    let radial = relative - axis * relative.dot(axis);
    let direction_radial = direction - axis * direction.dot(axis);
    let a = direction_radial.dot(direction_radial);
    let b = 2.0 * direction_radial.dot(radial);
    let c = radial.dot(radial) - cylinder.radius * cylinder.radius;
    if a <= 1e-24 {
        // 射线平行轴：整条射线在柱面上或不在柱面上。
        if (radial.length() - cylinder.radius).abs() <= options.tolerance {
            return Err(OpsError::new(
                "project.coincident",
                "投影方向与圆柱轴平行且曲线点落在柱面上：沿方向投影有无限多解",
            ));
        }
        return Ok(Vec::new());
    }
    let Some((first, second, tangent_root)) = quadratic_roots(a, b, c) else {
        return Ok(Vec::new());
    };
    let mut hits = Vec::new();
    for (distance_along, tangent) in [
        (first, tangent_root),
        (second, tangent_root && first == second),
    ] {
        let hit_point = curve_point + direction * distance_along;
        let Some((u, v)) = analytic_parameters(surface, hit_point)? else {
            continue;
        };
        let (u, v) = normalize_parameters(surface, u, v);
        hits.push(along_hit_from_uv(
            surface,
            curve_point,
            direction,
            u,
            v,
            tangent,
            options,
        )?);
    }
    let _ = y_axis;
    Ok(dedupe_along_hits(hits, options.tolerance))
}

fn sphere_along_hits(
    surface: &Surface,
    sphere: &geom_core::surface::SphereSurface,
    curve_point: Point3,
    direction: Vec3,
    options: &AlongProjectionOptions,
) -> OpsResult<Vec<AlongProjectionHit>> {
    let relative = curve_point - sphere.center;
    let a = direction.dot(direction);
    let b = 2.0 * direction.dot(relative);
    let c = relative.dot(relative) - sphere.radius * sphere.radius;
    let Some((first, second, tangent_root)) = quadratic_roots(a, b, c) else {
        return Ok(Vec::new());
    };
    let mut hits = Vec::new();
    for (distance_along, tangent) in [
        (first, tangent_root),
        (second, tangent_root && first == second),
    ] {
        let hit_point = curve_point + direction * distance_along;
        let Some((u, v)) = analytic_parameters(surface, hit_point)? else {
            continue;
        };
        let (u, v) = normalize_parameters(surface, u, v);
        hits.push(along_hit_from_uv(
            surface,
            curve_point,
            direction,
            u,
            v,
            tangent,
            options,
        )?);
    }
    Ok(dedupe_along_hits(hits, options.tolerance))
}

fn cone_along_hits(
    surface: &Surface,
    cone: &geom_core::surface::ConeSurface,
    curve_point: Point3,
    direction: Vec3,
    options: &AlongProjectionOptions,
) -> OpsResult<Vec<AlongProjectionHit>> {
    let axis = unit(cone.axis, "project.cone")?;
    let cosine = cone.half_angle.cos();
    if !cosine.is_finite() || cosine.abs() <= 1e-12 {
        return Err(OpsError::new(
            "project.cone",
            format!(
                "圆锥半顶角 {} 使 cos 半角退化，无法沿方向投影",
                cone.half_angle
            ),
        ));
    }
    let inverse_cosine_squared = 1.0 / (cosine * cosine);
    let relative = curve_point - cone.apex;
    let a = direction.dot(direction)
        - inverse_cosine_squared * direction.dot(axis) * direction.dot(axis);
    let b = 2.0
        * (relative.dot(direction)
            - inverse_cosine_squared * relative.dot(axis) * direction.dot(axis));
    let c =
        relative.dot(relative) - inverse_cosine_squared * relative.dot(axis) * relative.dot(axis);
    let Some((first, second, tangent_root)) = quadratic_roots(a, b, c) else {
        return Ok(Vec::new());
    };
    let mut hits = Vec::new();
    for (distance_along, tangent) in [
        (first, tangent_root),
        (second, tangent_root && first == second),
    ] {
        let hit_point = curve_point + direction * distance_along;
        let Some((u, mut v)) = analytic_parameters(surface, hit_point)? else {
            continue;
        };
        // 双叶锥：v < 0 时参数化径向方向与几何径向相反，需把 u 转 π。
        let mut u = u;
        if v < 0.0 {
            u = (u + PI).rem_euclid(TAU);
        }
        let (normalized_u, _) = normalize_parameters(surface, u, v);
        u = normalized_u;
        if !v.is_finite() {
            v = 0.0;
        }
        hits.push(along_hit_from_uv(
            surface,
            curve_point,
            direction,
            u,
            v,
            tangent,
            options,
        )?);
    }
    Ok(dedupe_along_hits(hits, options.tolerance))
}

fn along_hit_from_uv(
    surface: &Surface,
    curve_point: Point3,
    direction: Vec3,
    u: f64,
    v: f64,
    tangent_hint: bool,
    options: &AlongProjectionOptions,
) -> OpsResult<AlongProjectionHit> {
    let point = evaluate_surface(surface, u, v)?;
    let distance_along = (point - curve_point).dot(direction);
    let projected = curve_point + direction * distance_along;
    let residual = point.distance_to(projected);
    let tangent = tangent_hint || surface_is_tangent(surface, u, v, direction)?;
    let _ = options;
    Ok(AlongProjectionHit {
        point,
        u,
        v,
        distance: distance_along,
        residual,
        tangent,
    })
}

fn surface_is_tangent(surface: &Surface, u: f64, v: f64, direction: Vec3) -> OpsResult<bool> {
    let partials = surface_derivatives(surface, u, v)?;
    let normal = partials.du.cross(partials.dv);
    match normal.normalized() {
        Some(unit) => Ok(unit.dot(direction).abs() <= 1e-6),
        None => Ok(true),
    }
}

fn dedupe_along_hits(mut hits: Vec<AlongProjectionHit>, tolerance: f64) -> Vec<AlongProjectionHit> {
    hits.sort_by(|first, second| {
        first
            .distance
            .abs()
            .partial_cmp(&second.distance.abs())
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let mut unique: Vec<AlongProjectionHit> = Vec::with_capacity(hits.len());
    for hit in hits {
        if unique.iter().any(|existing| {
            existing.point.distance_to(hit.point) <= tolerance.max(1e-12)
                || ((existing.u - hit.u).abs() <= 1e-9 && (existing.v - hit.v).abs() <= 1e-9)
        }) {
            continue;
        }
        unique.push(hit);
    }
    unique
}

/// 二次方程求根：返回 `(root1, root2, discriminant≈0)`；无实根返回 `None`。
fn quadratic_roots(a: f64, b: f64, c: f64) -> Option<(f64, f64, bool)> {
    let scale = a.abs().max(b.abs()).max(c.abs()).max(1e-30);
    if a.abs() <= 1e-14 * scale {
        if b.abs() <= 1e-14 * scale {
            return None;
        }
        let root = -c / b;
        return Some((root, root, false));
    }
    let discriminant = b * b - 4.0 * a * c;
    let discriminant_scale = (b * b).max((4.0 * a * c).abs()).max(1e-30);
    if discriminant < -1e-12 * discriminant_scale {
        return None;
    }
    if discriminant <= 1e-12 * discriminant_scale {
        let root = -b / (2.0 * a);
        return Some((root, root, true));
    }
    let square_root = discriminant.sqrt();
    let first = (-b - square_root) / (2.0 * a);
    let second = (-b + square_root) / (2.0 * a);
    if first <= second {
        Some((first, second, false))
    } else {
        Some((second, first, false))
    }
}

/// 数值曲面三角化数据：用于球面/NURBS/旋转/拉伸/圆环的射线求交种子。
struct AlongNumericData {
    domain: ([f64; 2], [f64; 2]),
    periodic: (bool, bool),
    triangles: Vec<([Point3; 3], [Uv; 3])>,
}

impl AlongNumericData {
    fn new(surface: &Surface, grid_samples: usize) -> OpsResult<Option<Self>> {
        if matches!(
            surface,
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_)
        ) {
            return Ok(None);
        }
        let (u_range, v_range) = surface_domain(surface).ok_or_else(|| {
            OpsError::new(
                "project.surface-domain",
                format!("曲面 {} 没有可用的参数域，无法数值三角化", surface.kind()),
            )
        })?;
        if !u_range[0].is_finite()
            || !u_range[1].is_finite()
            || !v_range[0].is_finite()
            || !v_range[1].is_finite()
            || u_range[1] <= u_range[0]
            || v_range[1] <= v_range[0]
        {
            return Err(OpsError::new(
                "project.surface-domain",
                format!(
                    "曲面 {} 的参数域非法/无界（u={u_range:?}, v={v_range:?}），沿方向数值投影需要有限参数域",
                    surface.kind()
                ),
            ));
        }
        let grid = grid_samples.clamp(4, 64);
        let mut corners: Vec<Vec<(Point3, Uv)>> = Vec::with_capacity(grid + 1);
        for index_u in 0..=grid {
            let u = u_range[0] + (u_range[1] - u_range[0]) * index_u as f64 / grid as f64;
            let mut row = Vec::with_capacity(grid + 1);
            for index_v in 0..=grid {
                let v = v_range[0] + (v_range[1] - v_range[0]) * index_v as f64 / grid as f64;
                let point = evaluate_surface(surface, u, v)?;
                row.push((point, [u, v]));
            }
            corners.push(row);
        }
        let mut triangles = Vec::with_capacity(2 * grid * grid);
        for index_u in 0..grid {
            for index_v in 0..grid {
                let p00 = corners[index_u][index_v];
                let p10 = corners[index_u + 1][index_v];
                let p11 = corners[index_u + 1][index_v + 1];
                let p01 = corners[index_u][index_v + 1];
                triangles.push(([p00.0, p10.0, p11.0], [p00.1, p10.1, p11.1]));
                triangles.push(([p00.0, p11.0, p01.0], [p00.1, p11.1, p01.1]));
            }
        }
        Ok(Some(Self {
            domain: (u_range, v_range),
            periodic: is_periodic(surface),
            triangles,
        }))
    }

    fn hits(
        &self,
        surface: &Surface,
        curve_point: Point3,
        direction: Vec3,
        options: &AlongProjectionOptions,
    ) -> OpsResult<Vec<AlongProjectionHit>> {
        let mut raw: Vec<(f64, f64, f64, f64)> = Vec::new();
        for (points, uvs) in &self.triangles {
            let Some((distance_along, barycentric)) = ray_triangle(curve_point, direction, points)
            else {
                continue;
            };
            let u_seed = barycentric[0] * uvs[0][0]
                + barycentric[1] * uvs[1][0]
                + barycentric[2] * uvs[2][0];
            let v_seed = barycentric[0] * uvs[0][1]
                + barycentric[1] * uvs[1][1]
                + barycentric[2] * uvs[2][1];
            if raw
                .iter()
                .any(|existing| (existing.0 - distance_along).abs() <= options.tolerance.max(1e-12))
            {
                continue;
            }
            raw.push((distance_along, u_seed, v_seed, 0.0));
            if raw.len() > 64 {
                break;
            }
        }
        let mut hits = Vec::new();
        for (distance_along, u_seed, v_seed, _) in raw {
            let refined = refine_along_hit(
                surface,
                curve_point,
                direction,
                u_seed,
                v_seed,
                distance_along,
                self.domain,
                self.periodic,
                options,
            )?;
            if let Some(hit) = refined {
                hits.push(hit);
            }
        }
        Ok(dedupe_along_hits(hits, options.tolerance.max(1e-12)))
    }
}

fn ray_triangle(point: Point3, direction: Vec3, triangle: &[Point3; 3]) -> Option<(f64, [f64; 3])> {
    let [a, b, c] = *triangle;
    let edge1 = b - a;
    let edge2 = c - a;
    let h = direction.cross(edge2);
    let determinant = edge1.dot(h);
    let scale = edge1.length().max(edge2.length()).max(1e-30);
    if determinant.abs() <= 1e-14 * scale * scale {
        return None;
    }
    let inverse = 1.0 / determinant;
    let s = point - a;
    let barycentric_u = s.dot(h) * inverse;
    if !(-1e-9..=1.0 + 1e-9).contains(&barycentric_u) {
        return None;
    }
    let q = s.cross(edge1);
    let barycentric_v = direction.dot(q) * inverse;
    if barycentric_v < -1e-9 || barycentric_u + barycentric_v > 1.0 + 1e-9 {
        return None;
    }
    let distance_along = edge2.dot(q) * inverse;
    Some((
        distance_along,
        [
            1.0 - barycentric_u - barycentric_v,
            barycentric_u,
            barycentric_v,
        ],
    ))
}

#[allow(clippy::too_many_arguments)]
fn refine_along_hit(
    surface: &Surface,
    curve_point: Point3,
    direction: Vec3,
    u_seed: f64,
    v_seed: f64,
    distance_seed: f64,
    domain: ([f64; 2], [f64; 2]),
    periodic: (bool, bool),
    options: &AlongProjectionOptions,
) -> OpsResult<Option<AlongProjectionHit>> {
    let mut u = u_seed;
    let mut v = v_seed;
    let mut distance_along = distance_seed;
    let mut best: Option<AlongProjectionHit> = None;
    let mut best_residual = f64::INFINITY;
    for _ in 0..options.max_iterations.max(1) {
        let partials = surface_derivatives(surface, u, v)?;
        let target = curve_point + direction * distance_along;
        let residual = partials.point - target;
        let magnitude = residual.length();
        if magnitude < best_residual {
            best_residual = magnitude;
            let (normalized_u, normalized_v) = normalize_parameters(surface, u, v);
            best = Some(along_hit_from_uv(
                surface,
                curve_point,
                direction,
                normalized_u,
                normalized_v,
                false,
                options,
            )?);
        }
        if magnitude <= options.tolerance.max(1e-14) * 0.1 {
            break;
        }
        let matrix = [
            [partials.du.x, partials.dv.x, -direction.x],
            [partials.du.y, partials.dv.y, -direction.y],
            [partials.du.z, partials.dv.z, -direction.z],
        ];
        let rhs = [-residual.x, -residual.y, -residual.z];
        let Some(step) = solve_3x3(matrix, rhs) else {
            break;
        };
        if !step.iter().all(|value| value.is_finite()) {
            break;
        }
        u += step[0];
        v += step[1];
        distance_along += step[2];
        u = wrap_or_clamp(u, domain.0, periodic.0);
        v = wrap_or_clamp(v, domain.1, periodic.1);
        let parameter_step = (step[0] / (domain.0[1] - domain.0[0]).abs().max(1e-12))
            .abs()
            .max((step[1] / (domain.1[1] - domain.1[0]).abs().max(1e-12)).abs());
        if parameter_step <= options.parameter_tolerance {
            break;
        }
    }
    match best {
        Some(hit) if hit.residual <= options.tolerance.max(1e-9) * 1e3 => Ok(Some(hit)),
        Some(_) => Ok(None),
        None => Ok(None),
    }
}

/// 三阶线性方程组（部分主元高斯消元）。
fn solve_3x3(mut matrix: [[f64; 3]; 3], mut rhs: [f64; 3]) -> Option<[f64; 3]> {
    for column in 0..3 {
        let mut pivot = column;
        for row in (column + 1)..3 {
            if matrix[row][column].abs() > matrix[pivot][column].abs() {
                pivot = row;
            }
        }
        if matrix[pivot][column].abs() <= 1e-14 {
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
        let pivot_row = matrix[column];
        let pivot_rhs = rhs[column];
        for row in 0..3 {
            if row == column {
                continue;
            }
            let factor = matrix[row][column];
            if factor == 0.0 {
                continue;
            }
            for (value, pivot_value) in matrix[row].iter_mut().zip(pivot_row.iter()) {
                *value -= factor * pivot_value;
            }
            rhs[row] -= factor * pivot_rhs;
        }
    }
    Some(rhs)
}

#[allow(clippy::too_many_arguments)]
fn refine_along_interval(
    nurbs: &geom_core::NurbsCurve,
    surface: &Surface,
    numeric: Option<&AlongNumericData>,
    direction: Vec3,
    start: &AlongProjectionSample,
    end: &AlongProjectionSample,
    tolerance: f64,
    depth: usize,
    options: &AlongProjectionOptions,
    output: &mut Vec<AlongProjectionSample>,
) -> OpsResult<()> {
    if depth >= 8 || start.hits.is_empty() || end.hits.is_empty() {
        output.push(end.clone());
        return Ok(());
    }
    let middle_parameter = 0.5 * (start.parameter + end.parameter);
    let middle_point = geom_nurbs::evaluate(nurbs, middle_parameter)?;
    let hits = solve_along_sample(surface, numeric, middle_point, direction, options)?;
    if hits.is_empty() {
        output.push(end.clone());
        return Ok(());
    }
    let middle = AlongProjectionSample {
        parameter: middle_parameter,
        curve_point: middle_point,
        hits,
        selected: 0,
    };
    let (Some(start_hit), Some(end_hit), Some(middle_hit)) = (
        start.selected_hit(),
        end.selected_hit(),
        middle.selected_hit(),
    ) else {
        output.push(end.clone());
        return Ok(());
    };
    let chord = [
        0.5 * (start_hit.u + end_hit.u),
        0.5 * (start_hit.v + end_hit.v),
    ];
    if distance([middle_hit.u, middle_hit.v], chord) <= tolerance {
        output.push(end.clone());
        return Ok(());
    }
    refine_along_interval(
        nurbs,
        surface,
        numeric,
        direction,
        start,
        &middle,
        tolerance,
        depth + 1,
        options,
        output,
    )?;
    refine_along_interval(
        nurbs,
        surface,
        numeric,
        direction,
        &middle,
        end,
        tolerance,
        depth + 1,
        options,
        output,
    )
}

/* ───────────────────────── UV 环提取 ───────────────────────── */

/// 一个面环在 UV 平面的多边形表示。
#[derive(Clone, Debug, PartialEq)]
pub struct UvLoop {
    pub kind: LoopKind,
    /// 使用方向（沿环遍历）的多边形点列，不含重复首点。
    pub points: Vec<Uv>,
    /// 原始 trim 下标（诊断用）。
    pub trims: Vec<usize>,
}

/// 2D pcurve 采样成 UV 折线。
pub fn sample_pcurve(curve: &Curve, chord_tolerance: f64) -> OpsResult<Vec<Uv>> {
    let nurbs = to_nurbs(curve)?;
    let parameters = projection_parameters(&nurbs, 2)?;
    let tolerance = chord_tolerance.max(1e-12);
    let mut samples: Vec<(f64, Uv)> = Vec::with_capacity(parameters.len());
    for parameter in &parameters {
        samples.push((
            *parameter,
            point3_to_uv(geom_nurbs::evaluate(&nurbs, *parameter)?),
        ));
    }
    let mut output: Vec<(f64, Uv)> = Vec::with_capacity(samples.len() * 2);
    output.push(samples[0]);
    for pair in samples.windows(2) {
        refine_uv_interval(
            &nurbs,
            pair[0].0,
            pair[0].1,
            pair[1].0,
            pair[1].1,
            tolerance,
            0,
            &mut output,
        )?;
    }
    if output.len() < 2 {
        return Err(OpsError::new("trim.pcurve", "2D pcurve 采样后少于 2 个点"));
    }
    Ok(output.into_iter().map(|(_, point)| point).collect())
}

/// 2D pcurve 的 UV 自适应细分（偏差以参数平面距离衡量）。
#[allow(clippy::too_many_arguments)]
fn refine_uv_interval(
    nurbs: &geom_core::NurbsCurve,
    start_parameter: f64,
    start_uv: Uv,
    end_parameter: f64,
    end_uv: Uv,
    tolerance: f64,
    depth: usize,
    output: &mut Vec<(f64, Uv)>,
) -> OpsResult<()> {
    let middle_parameter = 0.5 * (start_parameter + end_parameter);
    let middle_point = geom_nurbs::evaluate(nurbs, middle_parameter)?;
    let middle_uv = point3_to_uv(middle_point);
    let chord_middle = [
        0.5 * (start_uv[0] + end_uv[0]),
        0.5 * (start_uv[1] + end_uv[1]),
    ];
    if distance(middle_uv, chord_middle) <= tolerance || depth >= 24 {
        output.push((end_parameter, end_uv));
        return Ok(());
    }
    refine_uv_interval(
        nurbs,
        start_parameter,
        start_uv,
        middle_parameter,
        middle_uv,
        tolerance,
        depth + 1,
        output,
    )?;
    refine_uv_interval(
        nurbs,
        middle_parameter,
        middle_uv,
        end_parameter,
        end_uv,
        tolerance,
        depth + 1,
        output,
    )
}

/// 3D 边曲线的**递增**参数区间：优先 `edge.domain`（方向已由导入器异或进
/// `trim.reversed`），否则取曲线自然域。
fn trim_3d_parameter_range(
    brep: &Brep,
    trim: &geom_core::brep::Trim,
    nurbs: &geom_core::NurbsCurve,
) -> OpsResult<[f64; 2]> {
    if let Some(edge_index) = trim.edge {
        if let Some(domain) = brep.edges.get(edge_index).and_then(|edge| edge.domain) {
            let low = domain[0].min(domain[1]);
            let high = domain[0].max(domain[1]);
            if high > low {
                return Ok([low, high]);
            }
        }
    }
    Ok(geom_nurbs::curve_domain(nurbs)?)
}

/// 一致性裁决的 7 个比例（含端点）。
const PCURVE_CONSISTENCY_FRACTIONS: [f64; 7] = [
    0.0,
    1.0 / 6.0,
    2.0 / 6.0,
    3.0 / 6.0,
    4.0 / 6.0,
    5.0 / 6.0,
    1.0,
];

/// 3D 边采样点离曲面本身有多远（`None` = 量不了：曲面类型没有 `UvProjector`
/// 快路，或反解不收敛——后者说明点离曲面超过投影器的宽松上限）。
///
/// 用途：geom-rs 自己构造的面片（如 `offset_surface` 的输出）用弦折线当 3D 边，
/// 弦高 ~1e-3 量级，天然“对不上”精确 pcurve。这种 3D 边不能用来否定 pcurve。
fn trim_curve_surface_residual(
    surface: &Surface,
    points: &[Point3],
    tolerance: f64,
) -> OpsResult<Option<f64>> {
    let mut projector = match UvProjector::new_with_residual(surface.clone(), tolerance) {
        Ok(projector) => projector,
        Err(error) if error.code == "uv-project.unsupported-surface" => return Ok(None),
        Err(error) => return Err(error),
    };
    let mut residual = 0.0_f64;
    for point in points {
        let Ok(uv) = projector.project(*point, None) else {
            return Ok(None);
        };
        let on_surface = evaluate_surface(surface, uv[0], uv[1])?;
        residual = residual.max(on_surface.distance_to(*point));
    }
    Ok(Some(residual))
}

/// 在 **3D** 里裁决 `curve2d` 与 3D 边是否描述同一条边界。
///
/// 只在 3D 里比位置：周期 seam 的 `u` 分支、子域 trim 的 UV 截断都不会造成
/// 假阳性（C2 的教训：在 UV 里比端点会被“相差一个周期”骗）。
///
/// 两级判据：
/// 1. **参数比例对应**（主判据，常数次求值）：两侧都按自然参数域取 7 个等比
///    参数（含端点），`max|S(pcurve(t)) − C3d(t')|` 就是失配。这批 3dm 的
///    pcurve 与 3D 边来自同一条 NURBS（同参数化），所以这一步就能拍板；平面
///    面的失配恒为 0。不做自适应细分（C1 性能教训）。
/// 2. **参数化无关兜底**（主判据失败时才走，少见）：pcurve 的 7 个等比点经
///    曲面映射到 3D 后，到 3D 边的最近距离必须都 ≤ 阈值，且首末点必须落在
///    3D 边的两个端点上（防止 pcurve 只覆盖边的一段）。几何一致但参数化不同
///    （如圆角/球面混合的 pcurve 是投影出来的）走这里，不会被误判。
fn pcurve_is_consistent_in_3d(
    brep: &Brep,
    trim: &geom_core::brep::Trim,
    surface: &Surface,
    tolerance: f64,
) -> OpsResult<bool> {
    let (Some(curve_2d_index), Some(curve_3d_index)) = (trim.curve_2d, trim.curve_3d) else {
        return Ok(true);
    };
    let (Some(curve_2d), Some(curve_3d)) = (
        brep.curves.get(curve_2d_index),
        brep.curves.get(curve_3d_index),
    ) else {
        return Ok(true);
    };
    let nurbs_2d = to_nurbs(curve_2d)?;
    let nurbs_3d = to_nurbs(curve_3d)?;
    let pcurve_domain = geom_nurbs::curve_domain(&nurbs_2d)?;
    let [edge_low, edge_high] = trim_3d_parameter_range(brep, trim, &nurbs_3d)?;
    let pcurve_reversed = curve_2d.reversed();

    // 3D 边在使用方向上的 7 个点（同时给出边长估计）。
    let mut edge_points: Vec<Point3> = Vec::with_capacity(PCURVE_CONSISTENCY_FRACTIONS.len());
    let mut edge_length = 0.0_f64;
    let mut previous: Option<Point3> = None;
    for fraction in PCURVE_CONSISTENCY_FRACTIONS {
        let edge_fraction = if trim.reversed {
            1.0 - fraction
        } else {
            fraction
        };
        let edge_parameter = edge_low + (edge_high - edge_low) * edge_fraction;
        let on_edge = geom_nurbs::evaluate(&nurbs_3d, edge_parameter)?;
        if let Some(previous) = previous {
            edge_length += previous.distance_to(on_edge);
        }
        previous = Some(on_edge);
        edge_points.push(on_edge);
    }
    let threshold = (tolerance * 10.0).max(edge_length * 1e-5).max(1e-9);

    // 一级：参数比例对应。
    let mut mismatch = 0.0_f64;
    for (fraction, on_edge) in PCURVE_CONSISTENCY_FRACTIONS.iter().zip(&edge_points) {
        let pcurve_fraction = if pcurve_reversed {
            1.0 - fraction
        } else {
            *fraction
        };
        let pcurve_parameter =
            pcurve_domain[0] + (pcurve_domain[1] - pcurve_domain[0]) * pcurve_fraction;
        let uv = point3_to_uv(geom_nurbs::evaluate(&nurbs_2d, pcurve_parameter)?);
        let on_surface = evaluate_surface(surface, uv[0], uv[1])?;
        mismatch = mismatch.max(on_surface.distance_to(*on_edge));
    }
    if mismatch <= threshold {
        return Ok(true);
    }

    // 走二级之前先量一下 3D 边自身离曲面有多远：
    // - 曲面类型没有 `UvProjector` 快路（cone/torus/revolution/extrusion）：
    //   量不了，保持旧行为，信任 pcurve；
    // - 投影失败（残差超过投影器的宽松上限）：3D 边是弦折线近似（geom-rs 自己
    //   造的 offset 面片就是这样，64 段弦高 ~3e-3），不能拿它否定精确的 pcurve；
    // - 否则按实测残差放宽阈值，再做参数化无关的几何比对。
    let Some(residual) = trim_curve_surface_residual(surface, &edge_points, tolerance)? else {
        return Ok(true);
    };
    let threshold = threshold.max(residual * 2.0);

    // 二级：参数化无关的几何兜底。
    let options = geom_nurbs::ProjectionOptions::default();
    let mut follow = 0.0_f64;
    let mut endpoint_mismatch = 0.0_f64;
    for (index, fraction) in PCURVE_CONSISTENCY_FRACTIONS.iter().enumerate() {
        let pcurve_fraction = if pcurve_reversed {
            1.0 - fraction
        } else {
            *fraction
        };
        let pcurve_parameter =
            pcurve_domain[0] + (pcurve_domain[1] - pcurve_domain[0]) * pcurve_fraction;
        let uv = point3_to_uv(geom_nurbs::evaluate(&nurbs_2d, pcurve_parameter)?);
        let on_surface = evaluate_surface(surface, uv[0], uv[1])?;
        let projection = geom_nurbs::closest_point(&nurbs_3d, on_surface, options)?;
        follow = follow.max(projection.distance);
        if index == 0 || index == PCURVE_CONSISTENCY_FRACTIONS.len() - 1 {
            let first = edge_points.first().copied().unwrap_or(Point3::ORIGIN);
            let last = edge_points.last().copied().unwrap_or(Point3::ORIGIN);
            let nearest_endpoint = on_surface
                .distance_to(first)
                .min(on_surface.distance_to(last));
            endpoint_mismatch = endpoint_mismatch.max(nearest_endpoint);
        }
    }
    Ok(follow <= threshold && endpoint_mismatch <= threshold)
}

/// 3D 边 → 使用方向的 UV 折线（`UvProjector` 快路，跨 seam 连续）。
///
/// 采样参数复用 [`projection_parameters`]（按结点分段），只取 `edge.domain`
/// 区间内的参数并补上端点；逐点 `project` 后用 [`unwrap_near`] 把 `u` 拉到上
/// 一点的同一周期分支——这样跨接缝的环天然连续，且每个 trim 的求值次数与
/// 结点数成正比、不做自适应细分（C1 性能教训的直接对策）。
///
/// cone/torus/revolution/extrusion 没有 `UvProjector` 快路，回退到原来的
/// [`project_curve_to_surface`]，这些曲面的行为不变。
fn project_trim_curve_uv(
    brep: &Brep,
    trim: &geom_core::brep::Trim,
    surface: &Surface,
    curve: &Curve,
    tolerance: f64,
    refine_projected: bool,
) -> OpsResult<Vec<Uv>> {
    let nurbs = to_nurbs(curve)?;
    let [edge_low, edge_high] = trim_3d_parameter_range(brep, trim, &nurbs)?;
    let span = (edge_high - edge_low).abs().max(1.0);
    let mut parameters: Vec<f64> = projection_parameters(&nurbs, 8)?
        .into_iter()
        .filter(|parameter| *parameter >= edge_low && *parameter <= edge_high)
        .collect();
    parameters.push(edge_low);
    parameters.push(edge_high);
    parameters.sort_by(|first, second| {
        first
            .partial_cmp(second)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    parameters.dedup_by(|first, second| (*first - *second).abs() <= 1e-12 * span);
    let mut points: Vec<Uv> = Vec::with_capacity(parameters.len());
    match UvProjector::new_with_residual(surface.clone(), tolerance) {
        Ok(mut projector) => {
            let mut samples: Vec<(f64, Uv)> = Vec::with_capacity(parameters.len());
            for parameter in parameters {
                let point = geom_nurbs::evaluate(&nurbs, parameter)?;
                let mut uv = projector.project(point, None)?;
                if let (Some(period), Some((_, previous))) = (projector.period_u(), samples.last())
                {
                    uv[0] = unwrap_near(uv[0], previous[0], period);
                }
                samples.push((parameter, uv));
            }
            if refine_projected && samples.len() >= 2 {
                // 面积回退：把 UV 折线按弦高细分开，平面端盖这类整圆边界才
                // 不会因为每结点段固定 8 点采样而丢掉 O(1e-3) 的面积。
                points.push(samples[0].1);
                for pair in samples.windows(2) {
                    refine_projected_uv_interval(
                        &nurbs,
                        &mut projector,
                        pair[0].0,
                        pair[0].1,
                        pair[1].0,
                        pair[1].1,
                        tolerance,
                        0,
                        &mut points,
                    )?;
                }
            } else {
                points = samples.into_iter().map(|(_, uv)| uv).collect();
            }
        }
        Err(error) if error.code == "uv-project.unsupported-surface" => {
            let report = project_curve_to_surface(
                curve,
                surface,
                &ProjectionOptions {
                    tolerance: (tolerance * 10.0).max(1e-7),
                    chord_tolerance: tolerance,
                    intersection_seeds: false,
                    ..ProjectionOptions::default()
                },
            )?;
            points = report.uv_points();
        }
        Err(error) => return Err(error),
    }
    if points.len() < 2 {
        return Err(OpsError::new(
            "project.curve",
            "曲线采样后少于 2 个点，无法投影",
        ));
    }
    if trim.reversed {
        points.reverse();
    }
    Ok(points)
}

/// 在参数中点求 UV 并与弦中点比较，偏差超过 `tolerance` 就二分细分。
///
/// 与 [`project_curve_to_surface`] 的 `refine_projection_interval` 同口径，
/// 只是直接用 [`UvProjector`]（不做 C-S 求交种子），供面积回退使用。
#[allow(clippy::too_many_arguments)]
fn refine_projected_uv_interval(
    nurbs: &geom_core::NurbsCurve,
    projector: &mut UvProjector,
    start_parameter: f64,
    start_uv: Uv,
    end_parameter: f64,
    end_uv: Uv,
    tolerance: f64,
    depth: usize,
    output: &mut Vec<Uv>,
) -> OpsResult<()> {
    let middle_parameter = 0.5 * (start_parameter + end_parameter);
    let middle_point = geom_nurbs::evaluate(nurbs, middle_parameter)?;
    let mut middle_uv = projector.project(middle_point, None)?;
    let chord_middle: Uv = [
        0.5 * (start_uv[0] + end_uv[0]),
        0.5 * (start_uv[1] + end_uv[1]),
    ];
    if let Some(period) = projector.period_u() {
        middle_uv[0] = unwrap_near(middle_uv[0], chord_middle[0], period);
    }
    let deviation = distance(middle_uv, chord_middle);
    if deviation <= tolerance || depth >= 20 {
        output.push(end_uv);
        return Ok(());
    }
    refine_projected_uv_interval(
        nurbs,
        projector,
        start_parameter,
        start_uv,
        middle_parameter,
        middle_uv,
        tolerance,
        depth + 1,
        output,
    )?;
    refine_projected_uv_interval(
        nurbs,
        projector,
        middle_parameter,
        middle_uv,
        end_parameter,
        end_uv,
        tolerance,
        depth + 1,
        output,
    )
}

/// 单条 trim 在使用方向上的 UV 折线。
///
/// 有 `curve2d` 也有 `curve3d` 时，先用 [`pcurve_is_consistent_in_3d`] 在 3D 里
/// 裁决 pcurve 是否可信：一致走 pcurve 快路（绝大多数面，零行为变更），不一致
/// 则改用 3D 边投影（G-0 修复：这批 3dm 里存在 pcurve 与 3D 边不一致的面）。
fn trim_uv_points(
    brep: &Brep,
    trim_index: usize,
    surface: &Surface,
    chord_tolerance: f64,
    refine_projected: bool,
) -> OpsResult<Vec<Uv>> {
    let trim = brep.trims.get(trim_index).ok_or_else(|| {
        OpsError::new(
            "trim.index",
            format!(
                "trim 索引 {trim_index} 越界（trims 表长度 {}）",
                brep.trims.len()
            ),
        )
    })?;
    let tolerance = chord_tolerance.max(1e-12);
    let curve_3d = match trim.curve_3d {
        Some(curve_index) => Some(brep.curves.get(curve_index).ok_or_else(|| {
            OpsError::new(
                "trim.curve3d",
                format!("trim {trim_index} 的 curve3d 索引 {curve_index} 越界"),
            )
        })?),
        None => None,
    };
    let pcurve_points = match trim.curve_2d {
        Some(curve_index) => {
            let curve = brep.curves.get(curve_index).ok_or_else(|| {
                OpsError::new(
                    "trim.curve2d",
                    format!("trim {trim_index} 的 curve2d 索引 {curve_index} 越界"),
                )
            })?;
            let mut points = sample_pcurve(curve, tolerance)?;
            // 2D pcurve 的 `reversed` 是 loop 使用方向（ON_Brep 语义：m_c2 已按环
            // 方向存储）；trim.reversed 只描述 3D 边方向，这里不重复使用。
            if curve.reversed() {
                points.reverse();
            }
            Some(points)
        }
        None => None,
    };
    match (pcurve_points, curve_3d) {
        (Some(points), None) => Ok(points),
        (None, Some(curve)) => {
            project_trim_curve_uv(brep, trim, surface, curve, tolerance, refine_projected)
        }
        (None, None) => Err(OpsError::new(
            "trim.no-uv",
            format!("trim {trim_index} 既没有 curve2d 也没有 curve3d，无法得到 UV"),
        )),
        (Some(points), Some(curve)) => {
            if pcurve_is_consistent_in_3d(brep, trim, surface, tolerance)? {
                Ok(points)
            } else {
                project_trim_curve_uv(brep, trim, surface, curve, tolerance, refine_projected)
            }
        }
    }
}

/// 环在 3D 端点意义下是否闭合（忽略 UV 在周期 seam/退化极点处的跳变）。
fn loop_is_closed_in_3d(brep: &Brep, loop_: &geom_core::Loop, tolerance: f64) -> bool {
    let (Some(first), Some(last)) = (loop_.trims.first(), loop_.trims.last()) else {
        return false;
    };
    let (Some(start), Some(end)) = (brep.trim_start_point(*first), brep.trim_end_point(*last))
    else {
        return false;
    };
    start.distance_to(end) <= tolerance
}

/// 把面的所有环采样成 UV 多边形。
///
/// 环按 trim 顺序拼接，相邻 trim 的重复端点会在 `chord_tolerance` 容差内去掉；
/// 每条 trim 拼进来之前，整条 UV 折线按 [`unwrap_near`] 平移到与上一条 trim
/// 末端相同的周期分支（只在 trim 边界上裁决，不改 trim 内部形状）：周期曲面上
/// 相邻 trim 的 `u` 可能相差整数个周期（无 pcurve 的圆柱侧面就是 u=0 与 u=2π
/// 的两条 seam），不平移会把带子拼成零面积多边形（G-1）。trim 内部本来连续，
/// 普通环在边界处的 `u` 相同，平移量为 0，所以是恒等变换。
///
/// 首尾不闭合时报 `loop.not-closed`（不伪造拓扑）。
pub fn face_uv_loops(
    brep: &Brep,
    face_index: usize,
    chord_tolerance: f64,
) -> OpsResult<Vec<UvLoop>> {
    face_uv_loops_impl(brep, face_index, chord_tolerance, false)
}

/// 面积回退专用的 [`face_uv_loops`]：无 pcurve 的 trim 额外在 UV 里按
/// `chord_tolerance` 做弦高细分（拓扑映射路径仍用固定 8 点/结点段的粗采样，
/// 速度快但面积精度只有 O(1e-3)）。
fn face_uv_loops_refined(
    brep: &Brep,
    face_index: usize,
    chord_tolerance: f64,
) -> OpsResult<Vec<UvLoop>> {
    face_uv_loops_impl(brep, face_index, chord_tolerance, true)
}

/// [`face_uv_loops`] / [`face_uv_loops_refined`] 的实现。
fn face_uv_loops_impl(
    brep: &Brep,
    face_index: usize,
    chord_tolerance: f64,
    refine_projected: bool,
) -> OpsResult<Vec<UvLoop>> {
    let face = brep.faces.get(face_index).ok_or_else(|| {
        OpsError::new(
            "face.index",
            format!(
                "面索引 {face_index} 越界（faces 表长度 {}）",
                brep.faces.len()
            ),
        )
    })?;
    let surface = brep.surfaces.get(face.surface).ok_or_else(|| {
        OpsError::new(
            "face.surface",
            format!(
                "faces[{face_index}].surface 索引 {} 越界（surfaces 表长度 {}）",
                face.surface,
                brep.surfaces.len()
            ),
        )
    })?;
    let tolerance = chord_tolerance.max(1e-12);
    // 周期方向（cylinder/cone/sphere/torus/revolution/NURBS 闭合 u）：跨 trim
    // 的 u 展开用它把各 trim 放到同一周期分支；非周期曲面为 `None`（不展开）。
    let period_u = crate::uv_project::detect_period_u(surface, surface.natural_domain())?;
    let mut loops = Vec::with_capacity(face.loops.len());
    for (position, loop_index) in face.loops.iter().enumerate() {
        let loop_ = brep.loops.get(*loop_index).ok_or_else(|| {
            OpsError::new(
                "face.loop",
                format!(
                    "faces[{face_index}].loops[{position}] 索引 {loop_index} 越界（loops 表长度 {}）",
                    brep.loops.len()
                ),
            )
        })?;
        let mut points: Vec<Uv> = Vec::new();
        let mut previous_trim: Option<usize> = None;
        for trim_index in &loop_.trims {
            let mut trim_points =
                trim_uv_points(brep, *trim_index, surface, tolerance, refine_projected)?;
            // 只把整条 trim 平移到上一条末端所在的周期分支，且只在「两条 trim
            // 3D 上首尾相接、UV 端点相差整数个周期」时裁决——两者缺一不可：
            // - trim 内部可能有真实的跨参数域折线（球面补片的 pcurve 从 u=2π
            //   直连到 u=π/2），逐点 unwrap 会把它折回小矩形（实测面积减半）；
            // - 极点处相邻 trim 的 3D 端点重合，但 UV 差是面片真实宽度（球面
            //   补片两条经线相差 3π/2），不是周期分支问题，平移同样减半；
            // - 无 pcurve 的圆柱侧面两条 seam 分别给出 u=0 与 u=2π，正是
            //   「3D 相接 + UV 相差一个周期」，不平移就是零面积带子（G-1）。
            let contiguous_in_3d = previous_trim.is_some_and(|previous| {
                match (
                    brep.trim_end_point(previous),
                    brep.trim_start_point(*trim_index),
                ) {
                    (Some(end), Some(start)) => end.distance_to(start) <= tolerance,
                    _ => false,
                }
            });
            if contiguous_in_3d {
                if let (Some(period), Some(previous)) = (period_u, points.last().copied()) {
                    if let Some(first) = trim_points.first().copied() {
                        let gap = first[0] - previous[0];
                        let periods = (gap / period).round();
                        let same_uv_point =
                            (gap - periods * period).abs() <= (period * 1e-9).max(1e-12);
                        if same_uv_point && periods != 0.0 {
                            let offset = -periods * period;
                            for point in &mut trim_points {
                                point[0] += offset;
                            }
                        }
                    }
                }
            }
            if let Some(last) = points.last().copied() {
                if let Some(first) = trim_points.first().copied() {
                    if distance(last, first) <= tolerance {
                        trim_points.remove(0);
                    }
                }
            }
            for point in trim_points {
                if points
                    .last()
                    .map_or(true, |last| distance(*last, point) > tolerance)
                {
                    points.push(point);
                }
            }
            previous_trim = Some(*trim_index);
        }
        if points.len() < 3 {
            return Err(OpsError::new(
                "loop.degenerate",
                format!(
                    "faces[{face_index}].loops[{position}] 采样后不足 3 个 UV 点（实际 {}）",
                    points.len()
                ),
            ));
        }
        let gap = distance(points[0], *points.last().unwrap());
        if gap <= tolerance * 10.0 {
            points.pop();
        } else if loop_is_closed_in_3d(brep, loop_, tolerance * 10.0) {
            // 周期曲面的退化极点/接缝：3D 上环闭合，但 UV 首末参数相差一个
            // 参数跨度（如球极在 UV 是一条边、3D 是一个点）。补上首点把退化
            // 边显式闭合，供面积/体积积分使用。
            points.push(points[0]);
        } else {
            return Err(OpsError::new(
                "loop.not-closed",
                format!(
                    "faces[{face_index}].loops[{position}] 首尾相距 {gap}，超过容差 {}，环不闭合",
                    tolerance * 10.0
                ),
            ));
        }
        let points = clean_polygon(&points, tolerance);
        if points.len() < 3 {
            return Err(OpsError::new(
                "loop.degenerate",
                format!("faces[{face_index}].loops[{position}] 清理后不足 3 个点（共线/重复）"),
            ));
        }
        loops.push(UvLoop {
            kind: loop_.kind,
            points,
            trims: loop_.trims.clone(),
        });
    }
    Ok(loops)
}

/// 面的外环（UV 多边形）；没有 outer 环时报错。
pub fn face_outer_uv_loop(
    brep: &Brep,
    face_index: usize,
    chord_tolerance: f64,
) -> OpsResult<UvLoop> {
    let loops = face_uv_loops(brep, face_index, chord_tolerance)?;
    loops
        .iter()
        .find(|loop_| loop_.kind == LoopKind::Outer)
        .cloned()
        .ok_or_else(|| {
            OpsError::new(
                "face.outer-loop",
                format!("面 {face_index} 没有 outer 环（校验应已拒绝）"),
            )
        })
}

/* ───────────────────────── 自然域 ───────────────────────── */

/// 由 UV 多边形包围盒推导自然域。
pub fn natural_domain_from_polygon(polygon: &[Uv]) -> Option<NaturalDomain> {
    let (minimum, maximum) = crate::uv::bounding_box(polygon)?;
    let domain = NaturalDomain::new([minimum[0], maximum[0]], [minimum[1], maximum[1]]);
    domain.is_valid().then_some(domain)
}

/// 面的未修剪自然域。
///
/// 优先返回 [`geom_core::FaceAttributes::natural_domain`] 记录；缺失时：
/// - 曲面参数域**有限**的方向直接取参数域（周期方向取 `[0, 2π]`）；
/// - **无界**方向（平面 u/v、圆柱 v 等）取外环 UV 包围盒；
/// - 两者都不可用时返回 `natural-domain.unknown`。
pub fn face_natural_domain(
    brep: &Brep,
    face_index: usize,
    chord_tolerance: f64,
) -> OpsResult<NaturalDomain> {
    if let Some(domain) = brep.face_natural_domain(face_index) {
        if domain.is_valid() {
            return Ok(domain);
        }
        return Err(OpsError::new(
            "natural-domain.invalid",
            format!(
                "面 {face_index} 记录的自然域非法：u={:?}, v={:?}",
                domain.u, domain.v
            ),
        ));
    }
    let face = brep.faces.get(face_index).ok_or_else(|| {
        OpsError::new(
            "face.index",
            format!(
                "面索引 {face_index} 越界（faces 表长度 {}）",
                brep.faces.len()
            ),
        )
    })?;
    let surface = brep
        .surfaces
        .get(face.surface)
        .ok_or_else(|| OpsError::new("face.surface", format!("面 {face_index} 的曲面索引越界")))?;
    let outer = face_outer_uv_loop(brep, face_index, chord_tolerance)?;
    let bbox = crate::uv::bounding_box(&outer.points).ok_or_else(|| {
        OpsError::new(
            "natural-domain.unknown",
            format!("面 {face_index} 的外环为空，无法推导自然域"),
        )
    })?;
    let (surface_u, surface_v) = match surface_domain(surface) {
        Some((u, v)) => (u, v),
        None => (
            [f64::NEG_INFINITY, f64::INFINITY],
            [f64::NEG_INFINITY, f64::INFINITY],
        ),
    };
    let u = if surface_u[0].is_finite() && surface_u[1].is_finite() {
        surface_u
    } else {
        [bbox.0[0], bbox.1[0]]
    };
    let v = if surface_v[0].is_finite() && surface_v[1].is_finite() {
        surface_v
    } else {
        [bbox.0[1], bbox.1[1]]
    };
    let domain = NaturalDomain::new(u, v);
    if !domain.is_valid() {
        return Err(OpsError::new(
            "natural-domain.unknown",
            format!(
                "面 {face_index} 的自然域无法推导：曲面 {} 参数域无界且外环包围盒退化",
                surface.kind()
            ),
        ));
    }
    Ok(domain)
}

/* ───────────────────────── 面积 ───────────────────────── */

/// 面的面积（含内环扣减）。
///
/// - 平面/圆柱（所有 trim 都有 pcurve）：Green 公式逐条 pcurve 精确积分
///   （Line/Arc/Polyline 有闭式，NURBS 自适应 Gauss）；内环按 [`LoopKind`] 扣除；
///   圆柱再乘 `|S_u × S_v| = R`；
/// - 平面/圆柱但任一 trim 缺 `curve_2d`（如无 pcurve 的带状面），以及其它曲面：
///   UV 多边形耳切 + Gauss 数值积分 `∬|S_u × S_v| du dv`（G-1：逐 trim 的
///   Green 积分拿不到接缝两侧的 u 周期关系，会退化成零面积）。
///
/// `tolerance` 同时用作 3D 曲线投影残差与数值积分目标。
///
/// G-2：先走既有数值路径（保持 `face.index` / `face.surface` / `face.loop` /
/// `trim.*` 这些面级稳定错误码的原有优先级），计算成功后**必须**再做一次
/// 面级拓扑校验（[`geom_core::validate::validate_face_topology`]）；面→曲面/
/// 环、环→trim、trim→曲线/边的引用非法时返回 `area.topology`，不再静默出数。
pub fn face_area(brep: &Brep, face_index: usize, tolerance: f64) -> OpsResult<f64> {
    let area = face_area_unchecked(brep, face_index, tolerance)?;
    geom_core::validate::validate_face_topology(brep, face_index).map_err(area_topology_error)?;
    Ok(area)
}

/// 面积入口的拓扑校验（G-2）：非法 Brep 不允许给出面积数值。
///
/// 错误码固定为 `area.topology`，消息带首条校验错误的 code 与 path，便于定位。
pub(crate) fn validate_area_topology(brep: &Brep) -> OpsResult<()> {
    geom_core::validate::validate_topology(brep).map_err(area_topology_error)?;
    // 环闭合检查抓不到「删掉一条端点重合的 trim」：端点仍首尾相接，只有闭合壳
    // 的边使用次数变了。面积入口必须连这条纯关联不变量一起查。
    geom_core::validate::validate_closed_shell_topology(brep).map_err(area_topology_error)
}

/// 体积入口的拓扑校验（G-2 的另一半）：非法 Brep 不允许给出体积数值。
///
/// 判据与 [`validate_area_topology`] 完全一致（同样两条），只有错误码不同：
/// 面积/体积是同一个 Brep 同一份拓扑下的两个质量属性，对非法输入不该一个给数、
/// 一个报错。
///
/// 注意 `solid_volume` 的「壳表缺失时按共享 edge 回退」仍然保留：壳表**为空**
/// 时闭合壳检查没有可检查的壳，自然通过；只有壳表**自相矛盾**（例如给某个面
/// 再压一个 closed 壳）才会被拒——那种情形面积入口本来就已拒绝。
pub(crate) fn validate_volume_topology(brep: &Brep) -> OpsResult<()> {
    geom_core::validate::validate_topology(brep).map_err(volume_topology_error)?;
    geom_core::validate::validate_closed_shell_topology(brep).map_err(volume_topology_error)
}

/// 把 `ValidationErrors` 转成体积入口的 `OpsError`（code = `volume.topology`）。
fn volume_topology_error(errors: geom_core::ValidationErrors) -> OpsError {
    let detail = match errors.as_slice().first() {
        Some(error) => format!(
            "首条校验错误 {} at {}（共 {} 条）",
            error.code,
            error.path,
            errors.len()
        ),
        None => "拓扑校验失败".to_string(),
    };
    OpsError::new(
        "volume.topology",
        format!("Brep 拓扑非法，无法计算体积：{detail}"),
    )
}

/// 把 `ValidationErrors` 转成面积入口的 `OpsError`（code = `area.topology`）。
fn area_topology_error(errors: geom_core::ValidationErrors) -> OpsError {
    let detail = match errors.as_slice().first() {
        Some(error) => format!(
            "首条校验错误 {} at {}（共 {} 条）",
            error.code,
            error.path,
            errors.len()
        ),
        None => "拓扑校验失败".to_string(),
    };
    OpsError::new(
        "area.topology",
        format!("Brep 拓扑非法，无法计算面积：{detail}"),
    )
}

/// [`face_area`] 的数值实现：不做整份 Brep 的拓扑校验。
///
/// 只供已经在上层统一做过一次拓扑校验的批量入口（[`crate::solid_area`]）复用，
/// 避免逐面调用时退化成 O(面数²)；公开 API 请用 [`face_area`]。
pub(crate) fn face_area_unchecked(
    brep: &Brep,
    face_index: usize,
    tolerance: f64,
) -> OpsResult<f64> {
    let face = brep.faces.get(face_index).ok_or_else(|| {
        OpsError::new(
            "face.index",
            format!(
                "面索引 {face_index} 越界（faces 表长度 {}）",
                brep.faces.len()
            ),
        )
    })?;
    let surface = brep.surfaces.get(face.surface).ok_or_else(|| {
        OpsError::new(
            "face.surface",
            format!("faces[{face_index}].surface 索引 {} 越界", face.surface),
        )
    })?;
    // 批量入口：NURBS 控制网/权重完整校验一次；下面成千上万次求值只做局部
    // 检查（P2：旧实现每次求值都扫描整张 99×9 控制网）。
    geom_nurbs::surface::validate_surface(surface)?;
    let chord_tolerance = (tolerance * 1e-3).max(1e-6);
    // 平面/圆柱的解析快路只读 pcurve 做 Green 积分：环上有 trim 缺 `curve_2d`
    // 时（典型：无 pcurve 的圆柱侧面两条 seam），逐 trim 的 Green 积分拿不到
    // 接缝两侧的 u 周期关系，面积会退化成 0（G-1）。此时改走 UV 环积分；所有
    // trim 都有 pcurve 时保持原解析路径，行为逐位不变。
    if matches!(surface, Surface::Plane(_) | Surface::Cylinder(_))
        && !face_has_missing_pcurve(brep, &face.loops)
    {
        // 解析路径不需要采样：直接对 pcurve 做 Green 积分（圆孔面积精确）。
        let factor = match surface {
            Surface::Cylinder(cylinder) => cylinder.radius,
            _ => 1.0,
        };
        let mut total = 0.0;
        for (position, loop_index) in face.loops.iter().enumerate() {
            let loop_ = brep.loops.get(*loop_index).ok_or_else(|| {
                OpsError::new(
                    "face.loop",
                    format!("faces[{face_index}].loops[{position}] 索引 {loop_index} 越界"),
                )
            })?;
            // 面积走 3D 一致性裁决：错 pcurve 的 Green 面积会把面积算大
            // （G-0 / corpus20 idx19 face2：17.22 vs 真值 1.60）。
            let signed =
                loop_signed_uv_area_impl(brep, &loop_.trims, surface, chord_tolerance, true)?;
            total += loop_sign(loop_.kind) * signed.abs() * factor;
        }
        return Ok(total);
    }
    let loops = face_uv_loops_refined(brep, face_index, chord_tolerance)?;
    let mut total = 0.0;
    for loop_ in &loops {
        let area = integrate_uv_polygon(surface, &loop_.points, tolerance)?;
        total += loop_sign(loop_.kind) * area;
    }
    Ok(total)
}

/// 面的任一环里是否有 trim 缺 `curve_2d`（解析面积快路不可用）。
///
/// 索引越界一律当作“有 pcurve”，让原解析路径照旧报索引错误，保持错误行为
/// 不变。
fn face_has_missing_pcurve(brep: &Brep, loops: &[usize]) -> bool {
    loops.iter().any(|loop_index| {
        brep.loops.get(*loop_index).is_some_and(|loop_| {
            loop_.trims.iter().any(|trim_index| {
                brep.trims
                    .get(*trim_index)
                    .is_some_and(|trim| trim.curve_2d.is_none())
            })
        })
    })
}

fn loop_sign(kind: LoopKind) -> f64 {
    match kind {
        LoopKind::Outer => 1.0,
        LoopKind::Inner => -1.0,
    }
}

/// 单环的有符号 UV 面积（使用方向，逆时针为正）。
///
/// 只依赖 pcurve 的解析 Green 积分（Line/Arc/Polyline 闭式、NURBS 自适应
/// Gauss），不按弦高采样整环；体积的“环方向定号”复用它，避免为判符号付出
/// 细采样成本。
///
/// **故意不做 3D 一致性裁决**：环方向是 ON_Brep 的相对信息，`Face.reversed`
/// 与曲面参数化取向在 [`crate::construct::face_orientation_sign`] 里合并；若
/// 这里改用 3D 投影环，`m_bRev` 的标志会与投影取向重复翻转（F1 回归
/// `reversed_planar_cap_orientation_is_merged_into_volume` 依赖这一点）。
pub(crate) fn loop_signed_uv_area(
    brep: &Brep,
    trims: &[usize],
    surface: &Surface,
    chord_tolerance: f64,
) -> OpsResult<f64> {
    loop_signed_uv_area_impl(brep, trims, surface, chord_tolerance, false)
}

/// [`loop_signed_uv_area`] 的可选 3D 一致性裁决版本。
///
/// `judge_pcurve = true` 时用于**面积**（G-0：这批 3dm 的 pcurve 可能是错的，
/// 错 pcurve 的 Green 面积会把平面/圆柱面的面积算大）；`false` 时保持旧行为
/// （环方向定号用，见上）。
fn loop_signed_uv_area_impl(
    brep: &Brep,
    trims: &[usize],
    surface: &Surface,
    chord_tolerance: f64,
    judge_pcurve: bool,
) -> OpsResult<f64> {
    let mut green = 0.0;
    for trim_index in trims {
        let trim = brep.trims.get(*trim_index).ok_or_else(|| {
            OpsError::new("trim.index", format!("环引用的 trim {trim_index} 越界"))
        })?;
        let use_pcurve = if judge_pcurve {
            match (trim.curve_2d, trim.curve_3d) {
                (Some(_), Some(_)) => {
                    pcurve_is_consistent_in_3d(brep, trim, surface, chord_tolerance.max(1e-12))?
                }
                (Some(_), None) => true,
                _ => false,
            }
        } else {
            trim.curve_2d.is_some()
        };
        if use_pcurve {
            let curve_index = trim.curve_2d.ok_or_else(|| {
                OpsError::new(
                    "trim.no-uv",
                    format!("trim {trim_index} 没有 2D/3D 曲线，无法算面积"),
                )
            })?;
            let curve = brep.curves.get(curve_index).ok_or_else(|| {
                OpsError::new(
                    "trim.curve2d",
                    format!("trim {trim_index} 的 curve2d 索引 {curve_index} 越界"),
                )
            })?;
            green += green_integral_usage(curve)?;
        } else if let Some(curve_index) = trim.curve_3d {
            let curve = brep.curves.get(curve_index).ok_or_else(|| {
                OpsError::new(
                    "trim.curve3d",
                    format!("trim {trim_index} 的 curve3d 索引 {curve_index} 越界"),
                )
            })?;
            let report = project_curve_to_surface(
                curve,
                surface,
                &ProjectionOptions {
                    tolerance: (chord_tolerance * 10.0).max(1e-7),
                    chord_tolerance,
                    intersection_seeds: false,
                    ..ProjectionOptions::default()
                },
            )?;
            let mut points = report.uv_points();
            if trim.reversed {
                points.reverse();
            }
            green += polyline_green(&points);
        } else {
            return Err(OpsError::new(
                "trim.no-uv",
                format!("trim {trim_index} 没有 2D/3D 曲线，无法算面积"),
            ));
        }
    }
    Ok(0.5 * green)
}

/// 使用方向的 Green 积分 `∫(u dv - v du)`。
fn green_integral_usage(curve: &Curve) -> OpsResult<f64> {
    let natural = green_integral_natural(curve)?;
    Ok(if curve.reversed() { -natural } else { natural })
}

/// 自然方向的 Green 积分。
fn green_integral_natural(curve: &Curve) -> OpsResult<f64> {
    match curve {
        Curve::Line(line) => {
            let (x0, y0) = (line.start.x, line.start.y);
            let (x1, y1) = (line.end.x, line.end.y);
            Ok(x0 * y1 - x1 * y0)
        }
        Curve::Arc(arc) => {
            let normal = arc.normal.normalized();
            let x_axis = arc.x_axis.normalized();
            let canonical = normal
                .map(|normal| (normal - Vec3::Z).length() <= 1e-9)
                .unwrap_or(false)
                && x_axis
                    .map(|x_axis| (x_axis - Vec3::X).length() <= 1e-9)
                    .unwrap_or(false);
            if canonical {
                let (cx, cy) = (arc.center.x, arc.center.y);
                let sweep = arc.end_angle - arc.start_angle;
                Ok(arc.radius * arc.radius * sweep
                    + arc.radius
                        * (cx * (arc.end_angle.sin() - arc.start_angle.sin())
                            - cy * (arc.end_angle.cos() - arc.start_angle.cos())))
            } else {
                // 非标准 2D 轴（带缩放/旋转）：退回数值积分。
                let nurbs = to_nurbs(curve)?;
                integrate_green_nurbs(&nurbs)
            }
        }
        Curve::Polyline(polyline) => {
            let mut points = polyline.points.clone();
            if polyline.closed {
                if let (Some(first), Some(last)) = (points.first().copied(), points.last().copied())
                {
                    if first.distance_to(last) > 0.0 {
                        points.push(first);
                    }
                }
            }
            if points.len() < 2 {
                return Err(OpsError::new("curve.degenerate", "折线少于 2 个点"));
            }
            let mut total = 0.0;
            for pair in points.windows(2) {
                total += pair[0].x * pair[1].y - pair[1].x * pair[0].y;
            }
            Ok(total)
        }
        Curve::Ellipse(_) => {
            // 椭圆 pcurve 的 Green 积分没有像圆那样的简单闭式；直接对精确
            // NURBS 表示做分片 Simpson（几何精确，误差由积分器控制）。
            let nurbs = to_nurbs(curve)?;
            integrate_green_nurbs(&nurbs)
        }
        Curve::PolyCurve(polycurve) => {
            let mut total = 0.0;
            for segment in &polycurve.segments {
                total += green_integral_usage(segment)?;
            }
            Ok(total)
        }
        Curve::Nurbs(nurbs) => integrate_green_nurbs(nurbs),
    }
}

fn polyline_green(points: &[Uv]) -> f64 {
    if points.len() < 2 {
        return 0.0;
    }
    let mut total = 0.0;
    for window in points.windows(2) {
        total += window[0][0] * window[1][1] - window[1][0] * window[0][1];
    }
    total
}

/// NURBS pcurve 的 Green 积分：在结点处分段，每段自适应 Simpson。
///
/// **必须先在结点处分段**：整条有理圆弧的 Green 被积函数在等距结点上会被
/// 自适应 Simpson 的初始 5 点误判为收敛（左右估计恰好抵消 `delta = 0`），
/// 得到偏小的面积。分片后每片是光滑段，误差估计可靠。
fn integrate_green_nurbs(nurbs: &geom_core::NurbsCurve) -> OpsResult<f64> {
    let domain = geom_nurbs::curve_domain(nurbs)?;
    if domain[1] <= domain[0] {
        return Ok(0.0);
    }
    let integrand = |parameter: f64| -> OpsResult<f64> {
        let values = geom_nurbs::derivatives(nurbs, parameter, 1)?;
        let point = values[0];
        let tangent = values[1];
        Ok(point.x * tangent.y - point.y * tangent.x)
    };
    let mut breaks: Vec<f64> = nurbs.knots.clone();
    breaks.retain(|value| *value > domain[0] + 1e-12 && *value < domain[1] - 1e-12);
    breaks.sort_by(|left, right| left.partial_cmp(right).unwrap_or(std::cmp::Ordering::Equal));
    breaks.dedup_by(|left, right| (*left - *right).abs() <= 1e-12);
    let mut edges = Vec::with_capacity(breaks.len() + 2);
    edges.push(domain[0]);
    edges.extend(breaks);
    edges.push(domain[1]);
    let mut total = 0.0;
    for pair in edges.windows(2) {
        if pair[1] <= pair[0] {
            continue;
        }
        total += adaptive_simpson(&integrand, pair[0], pair[1], 1e-13, 26)?;
    }
    Ok(total)
}

fn adaptive_simpson<F>(function: &F, a: f64, b: f64, tolerance: f64, depth: usize) -> OpsResult<f64>
where
    F: Fn(f64) -> OpsResult<f64>,
{
    let middle = 0.5 * (a + b);
    let fa = function(a)?;
    let fm = function(middle)?;
    let fb = function(b)?;
    simpson_recursive(function, a, b, fa, fm, fb, tolerance, depth)
}

#[allow(clippy::too_many_arguments)]
fn simpson_recursive<F>(
    function: &F,
    a: f64,
    b: f64,
    fa: f64,
    fm: f64,
    fb: f64,
    tolerance: f64,
    depth: usize,
) -> OpsResult<f64>
where
    F: Fn(f64) -> OpsResult<f64>,
{
    let middle = 0.5 * (a + b);
    let left_middle = 0.5 * (a + middle);
    let right_middle = 0.5 * (middle + b);
    let flm = function(left_middle)?;
    let frm = function(right_middle)?;
    let whole = (b - a) / 6.0 * (fa + 4.0 * fm + fb);
    let left = (middle - a) / 6.0 * (fa + 4.0 * flm + fm);
    let right = (b - middle) / 6.0 * (fm + 4.0 * frm + fb);
    let delta = left + right - whole;
    if depth == 0 || delta.abs() <= 15.0 * tolerance {
        return Ok(left + right + delta / 15.0);
    }
    Ok(
        simpson_recursive(function, a, middle, fa, flm, fm, tolerance * 0.5, depth - 1)?
            + simpson_recursive(function, middle, b, fm, frm, fb, tolerance * 0.5, depth - 1)?,
    )
}

/// 曲线参数方向上的结点/折线分段断点。
///
/// 供面积/体积的分片 Gauss 积分使用：轮廓在折角处 `|S_u × S_v|` 只有 C0，
/// 跨折角积分会损失精度，因此在断点处拆片。
pub(crate) fn curve_breaks(curve: &Curve) -> Vec<f64> {
    let Some(domain) = geom_nurbs::any_domain(curve) else {
        return Vec::new();
    };
    let mut breaks = vec![domain[0], domain[1]];
    match curve {
        Curve::Line(_) | Curve::Arc(_) | Curve::Ellipse(_) => {}
        Curve::Polyline(polyline) => {
            let points = crate::construct::polyline_points(polyline);
            let segments = points.len().saturating_sub(1);
            if segments > 1 {
                for index in 1..segments {
                    breaks
                        .push(domain[0] + (domain[1] - domain[0]) * index as f64 / segments as f64);
                }
            }
        }
        Curve::PolyCurve(polycurve) => {
            for segment_domain in polycurve.segment_domains.iter().skip(1) {
                breaks.push(segment_domain[0]);
            }
        }
        Curve::Nurbs(nurbs) => {
            for knot in &nurbs.knots {
                if *knot > domain[0] && *knot < domain[1] {
                    breaks.push(*knot);
                }
            }
        }
    }
    breaks.sort_by(|first, second| {
        first
            .partial_cmp(second)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    breaks.dedup_by(|first, second| (*first - *second).abs() <= 1e-12);
    breaks
}

/// 曲面 u 方向断点（落在 `domain` 内部）。
pub(crate) fn surface_breaks_u(surface: &Surface, domain: [f64; 2]) -> Vec<f64> {
    let mut breaks: Vec<f64> = match surface {
        Surface::Nurbs(nurbs) => nurbs.knots_u.clone(),
        _ => Vec::new(),
    };
    breaks.retain(|knot| *knot > domain[0] + 1e-12 && *knot < domain[1] - 1e-12);
    breaks.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    breaks.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
    breaks
}

/// 曲面 v 方向断点（落在 `domain` 内部）。
pub(crate) fn surface_breaks_v(surface: &Surface, domain: [f64; 2]) -> Vec<f64> {
    let mut breaks: Vec<f64> = match surface {
        Surface::Nurbs(nurbs) => nurbs.knots_v.clone(),
        Surface::Revolution(revolution) => curve_breaks(&revolution.curve),
        Surface::Extrusion(extrusion) => curve_breaks(&extrusion.profile),
        _ => Vec::new(),
    };
    breaks.retain(|knot| *knot > domain[0] + 1e-12 && *knot < domain[1] - 1e-12);
    breaks.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    breaks.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
    breaks
}

/// Sutherland–Hodgman 半平面裁剪（`axis = 0` 裁 u、`1` 裁 v）。
fn clip_half_plane(polygon: &[Uv], axis: usize, value: f64, keep_less: bool) -> Vec<Uv> {
    if polygon.len() < 3 {
        return Vec::new();
    }
    let inside = |point: Uv| {
        if keep_less {
            point[axis] <= value
        } else {
            point[axis] >= value
        }
    };
    let mut result = Vec::with_capacity(polygon.len() + 1);
    for index in 0..polygon.len() {
        let current = polygon[index];
        let next = polygon[(index + 1) % polygon.len()];
        let current_inside = inside(current);
        let next_inside = inside(next);
        if current_inside {
            result.push(current);
        }
        if current_inside != next_inside {
            let denominator = next[axis] - current[axis];
            if denominator.abs() > 1e-300 {
                let t = (value - current[axis]) / denominator;
                result.push([
                    current[0] + (next[0] - current[0]) * t,
                    current[1] + (next[1] - current[1]) * t,
                ]);
            }
        }
    }
    result
}

/// 用 u/v 断点把参数多边形拆成单调小区间，避免跨折角积分。
pub(crate) fn split_uv_polygon(
    polygon: &[Uv],
    u_breaks: &[f64],
    v_breaks: &[f64],
    tolerance: f64,
) -> Vec<Vec<Uv>> {
    let mut cells = vec![polygon.to_vec()];
    for (axis, breaks) in [(0usize, u_breaks), (1usize, v_breaks)] {
        for value in breaks {
            let mut next = Vec::with_capacity(cells.len() * 2);
            for cell in &cells {
                for keep_less in [true, false] {
                    let clipped = clip_half_plane(cell, axis, *value, keep_less);
                    let cleaned = crate::uv::clean_polygon(&clipped, tolerance.max(1e-12));
                    if cleaned.len() >= 3 {
                        next.push(cleaned);
                    }
                }
            }
            cells = next;
        }
    }
    cells
}

/// 曲面上参数多边形的数值面积 `∬|S_u × S_v| du dv`。
///
/// 三层策略（F2 修复：固定 7 点对高曲率曲面只有 O(h⁶)，四边形球这类有理二次
/// 面会留下 1e-3 量级系统误差）：
/// 1. 先在曲面断点（NURBS 结点 / 拉伸-旋转轮廓的折角）处把多边形拆片；
/// 2. **轴对齐矩形单元**优先走张量 Gauss 的 h 自适应细分
///    （[`adaptive_rectangle_area`]）——未切割的 NURBS 面片、拉伸/旋转侧面都
///    属于这一类；
/// 3. 其余单元耳切成参数三角形，每个三角形用 **7 点 Dunavant 与其 4 等分
///    细分的 4×7 点之差**做误差估计，超过容差就递归细分
///    （[`adaptive_triangle_area`]）。
///
/// 对分片多项式被积函数（多段线拉伸/旋转的侧面）一次比较即可收敛；只有曲率
/// 变化大的面才会真正细分，因此不会明显拖慢常规 B-Rep。
fn integrate_uv_polygon(surface: &Surface, polygon: &[Uv], tolerance: f64) -> OpsResult<f64> {
    let Some((minimum, maximum)) = crate::uv::bounding_box(polygon) else {
        return Err(OpsError::new(
            "area.degenerate",
            "参数多边形为空，无法积分面积",
        ));
    };
    let tolerance = tolerance.max(1e-15);
    let u_breaks = surface_breaks_u(surface, [minimum[0], maximum[0]]);
    let v_breaks = surface_breaks_v(surface, [minimum[1], maximum[1]]);
    let cells = split_uv_polygon(polygon, &u_breaks, &v_breaks, tolerance.max(1e-12));
    let nodes = triangle_gauss_nodes();
    let mut total = 0.0;
    for cell in cells {
        // 轴对齐矩形（未切割的 NURBS 面片、拉伸/旋转侧面）走张量 Gauss 快路：
        // 4×4 vs 8×8 的收敛阶远高于三角形 7 点，四边形球/棱柱侧面 1–2 次细分
        // 即可到 1e-10；非矩形单元（孔、斜切边界）才退回三角形自适应。
        if let Some((u_range, v_range)) = axis_aligned_rectangle_cell(&cell) {
            total += adaptive_rectangle_area(surface, u_range, v_range, tolerance, 0, None)?;
            continue;
        }
        for triangle in triangulate_uv(&cell) {
            total += adaptive_triangle_area(surface, &triangle, tolerance, &nodes, 0, None)?;
        }
    }
    if total <= 0.0 {
        return Err(OpsError::new(
            "area.degenerate",
            "参数多边形退化，无法三角化积分面积",
        ));
    }
    Ok(total)
}

/// 自适应细分深度上限。4 等分下每层误差约降 64×，8 层已远超双精度。
pub(crate) const UV_AREA_MAX_DEPTH: usize = 8;

/// 单个参数三角形的 7 点 Dunavant 面积估计：`Area · Σ wᵢ |S_u × S_v|`。
///
/// 三角形面积由参数坐标用行列式解析给出，7 点规则只负责积分被积函数
/// `|S_u × S_v|` 的平均值（权重和为 1）。
fn triangle_area_estimate(
    surface: &Surface,
    triangle: &[Uv; 3],
    nodes: &[(f64, f64, f64)],
) -> OpsResult<f64> {
    let area = polygon_area(triangle);
    if area <= 0.0 {
        return Ok(0.0);
    }
    let mut average = 0.0;
    for (weight, r, s) in nodes {
        let u = triangle[0][0]
            + (triangle[1][0] - triangle[0][0]) * r
            + (triangle[2][0] - triangle[0][0]) * s;
        let v = triangle[0][1]
            + (triangle[1][1] - triangle[0][1]) * r
            + (triangle[2][1] - triangle[0][1]) * s;
        let partials = surface_derivatives(surface, u, v)?;
        average += weight * partials.du.cross(partials.dv).length();
    }
    Ok(area * average)
}

/// 递归自适应三角形面积（7 点 vs 4×7 点比较）。
///
/// `coarse` 是父层已经算过的本三角形 7 点估计，避免递归时重复求值；细分只
/// 发生在参数三角形内部，不会跨越 `surface_breaks_*` 给出的断点。
fn adaptive_triangle_area(
    surface: &Surface,
    triangle: &[Uv; 3],
    tolerance: f64,
    nodes: &[(f64, f64, f64)],
    depth: usize,
    coarse: Option<f64>,
) -> OpsResult<f64> {
    let coarse = match coarse {
        Some(value) => value,
        None => triangle_area_estimate(surface, triangle, nodes)?,
    };
    if depth >= UV_AREA_MAX_DEPTH {
        return Ok(coarse);
    }
    let [p0, p1, p2] = *triangle;
    let middle = |a: Uv, b: Uv| -> Uv { [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])] };
    let m01 = middle(p0, p1);
    let m12 = middle(p1, p2);
    let m20 = middle(p2, p0);
    // 4 等分：三个角三角形 + 中间倒三角形。
    let children = [
        [p0, m01, m20],
        [m01, p1, m12],
        [m20, m12, p2],
        [m01, m12, m20],
    ];
    let mut estimates = [0.0_f64; 4];
    let mut fine = 0.0;
    for (index, child) in children.iter().enumerate() {
        estimates[index] = triangle_area_estimate(surface, child, nodes)?;
        fine += estimates[index];
    }
    // 与 geom_nurbs::area 同款口径：4 等分后容差按面积比例缩到 1/4。
    if !fine.is_finite() || (fine - coarse).abs() <= tolerance * (1.0 + fine.abs()) {
        return Ok(fine);
    }
    let child_tolerance = tolerance * 0.25;
    let mut total = 0.0;
    for (index, child) in children.iter().enumerate() {
        total += adaptive_triangle_area(
            surface,
            child,
            child_tolerance,
            nodes,
            depth + 1,
            Some(estimates[index]),
        )?;
    }
    Ok(total)
}

pub(crate) fn triangulate_uv(polygon: &[Uv]) -> Vec<[Uv; 3]> {
    crate::uv::triangulate(polygon, 1e-12)
}

/// 单元是否为轴对齐矩形：面积等于包围盒面积时返回 `(u 区间, v 区间)`。
///
/// `split_uv_polygon` 按断点半平面裁剪后，未跨越孔/斜边的单元会保持完整
/// 矩形；这里用“面积 == 包围盒面积”判定，避免逐个顶点判平行。
pub(crate) fn axis_aligned_rectangle_cell(cell: &[Uv]) -> Option<([f64; 2], [f64; 2])> {
    let (minimum, maximum) = crate::uv::bounding_box(cell)?;
    let width = maximum[0] - minimum[0];
    let height = maximum[1] - minimum[1];
    if !width.is_finite() || !height.is_finite() || width <= 0.0 || height <= 0.0 {
        return None;
    }
    let box_area = width * height;
    if (polygon_area(cell) - box_area).abs() > 1e-10 * box_area.max(1.0) {
        return None;
    }
    Some(([minimum[0], maximum[0]], [minimum[1], maximum[1]]))
}

/// 矩形单元上的张量 Gauss 面积估计：`(u1−u0)(v1−v0)/4 · Σ wᵢ wⱼ |S_u×S_v|`。
fn rectangle_area_estimate(
    surface: &Surface,
    u_range: [f64; 2],
    v_range: [f64; 2],
    nodes: &[crate::construct::GaussNode],
) -> OpsResult<f64> {
    if u_range[1] <= u_range[0] || v_range[1] <= v_range[0] {
        return Ok(0.0);
    }
    let u_middle = 0.5 * (u_range[0] + u_range[1]);
    let u_half = 0.5 * (u_range[1] - u_range[0]);
    let v_middle = 0.5 * (v_range[0] + v_range[1]);
    let v_half = 0.5 * (v_range[1] - v_range[0]);
    let mut total = 0.0;
    for node_u in nodes {
        let u = u_middle + u_half * node_u.x;
        for node_v in nodes {
            let v = v_middle + v_half * node_v.x;
            let partials = surface_derivatives(surface, u, v)?;
            total += node_u.weight * node_v.weight * partials.du.cross(partials.dv).length();
        }
    }
    Ok(0.25 * (u_range[1] - u_range[0]) * (v_range[1] - v_range[0]) * total)
}

/// 递归自适应矩形面积（同一 8×8 张量 Gauss 做 h 细分）。
///
/// 8 点 Gauss 每方向可精确积分 15 次多项式，对有理二次球面这类解析被积函数
/// 收敛极快。误差估计用「父矩形 8×8」与「4 个子矩形 8×8 之和」比较：被积函数
/// 光滑时细分一次误差约降 `2^17`，这里取差值的 `1/64` 作为**保守**上界（比
/// 渐近比 1/131072 松 2000 倍），仍能在 1–2 层内收敛到远优于 `tolerance` 的
/// 精度，同时避免为高曲率面付出过多次细分。
fn adaptive_rectangle_area(
    surface: &Surface,
    u_range: [f64; 2],
    v_range: [f64; 2],
    tolerance: f64,
    depth: usize,
    coarse: Option<f64>,
) -> OpsResult<f64> {
    let coarse = match coarse {
        Some(value) => value,
        None => rectangle_area_estimate(surface, u_range, v_range, &gauss8())?,
    };
    if depth >= UV_AREA_MAX_DEPTH {
        return Ok(coarse);
    }
    // 便宜的一步：4×4 与 8×8 已一致到机器精度时，本单元的被积函数对高阶
    // Gauss 已是“精确”的（平面双线性片、直线拉伸侧面即属此类），直接返回，
    // 省掉 4 个子单元的 8×8（320 → 80 次求值）。
    let cheap4 = rectangle_area_estimate(surface, u_range, v_range, &gauss4())?;
    if !cheap4.is_finite() || (coarse - cheap4).abs() <= 1e-13 * (1.0 + coarse.abs()) {
        return Ok(coarse);
    }
    let u_middle = 0.5 * (u_range[0] + u_range[1]);
    let v_middle = 0.5 * (v_range[0] + v_range[1]);
    let children = [
        ([u_range[0], u_middle], [v_range[0], v_middle]),
        ([u_middle, u_range[1]], [v_range[0], v_middle]),
        ([u_range[0], u_middle], [v_middle, v_range[1]]),
        ([u_middle, u_range[1]], [v_middle, v_range[1]]),
    ];
    let mut estimates = [0.0_f64; 4];
    let mut fine = 0.0;
    for (index, (child_u, child_v)) in children.iter().enumerate() {
        estimates[index] = rectangle_area_estimate(surface, *child_u, *child_v, &gauss8())?;
        fine += estimates[index];
    }
    if !fine.is_finite() || (fine - coarse).abs() <= 64.0 * tolerance * (1.0 + fine.abs()) {
        return Ok(fine);
    }
    let child_tolerance = tolerance * 0.25;
    let mut total = 0.0;
    for (index, (child_u, child_v)) in children.iter().enumerate() {
        total += adaptive_rectangle_area(
            surface,
            *child_u,
            *child_v,
            child_tolerance,
            depth + 1,
            Some(estimates[index]),
        )?;
    }
    Ok(total)
}

/// Dunavant 7 点规则（权重和为 1，作用在参数三角形上）。
pub(crate) fn triangle_gauss_nodes() -> Vec<(f64, f64, f64)> {
    let a = 0.059_715_871_789_770;
    let b = 0.470_142_064_105_115;
    let c = 0.797_426_985_353_087;
    let d = 0.101_286_507_323_456;
    vec![
        (0.225, 1.0 / 3.0, 1.0 / 3.0),
        (0.132_394_152_788_506, a, b),
        (0.132_394_152_788_506, b, a),
        (0.132_394_152_788_506, b, b),
        (0.125_939_180_544_827, c, d),
        (0.125_939_180_544_827, d, c),
        (0.125_939_180_544_827, d, d),
    ]
}

/* ───────────────────────── 曲线 → UV pcurve ───────────────────────── */

/// 3D 曲线 → UV pcurve。
///
/// 平面曲面（轴单位正交）走仿射精确映射：Line/Arc/Polyline 保持类型，
/// Nurbs 只映射控制点（仿射映射与有理求值可交换，几何精确）。其它曲面
/// （或平面轴被缩放/非正交）返回投影采样折线。
pub fn curve_to_uv_curve(
    curve: &Curve,
    surface: &Surface,
    options: &ProjectionOptions,
) -> OpsResult<Curve> {
    if let Surface::Plane(plane) = surface {
        if plane_is_isometric(plane) {
            return map_curve_to_plane_uv(curve, plane);
        }
    }
    let report = project_curve_to_surface(curve, surface, options)?;
    let mut points: Vec<Uv> = report.uv_points();
    if points.len() < 2 {
        return Err(OpsError::new("trim.pcurve", "曲线投影后少于 2 个 UV 点"));
    }
    let tolerance = options.tolerance.max(1e-9);
    let first = points[0];
    let last = *points.last().unwrap();
    let closed = distance(first, last) <= tolerance * 10.0;
    if closed {
        points.pop();
    }
    let points = dedupe_polygon(&points, tolerance * 0.01);
    if points.len() < 2 {
        return Err(OpsError::new(
            "trim.pcurve",
            "曲线投影到参数域后退化为一个点",
        ));
    }
    Ok(Curve::Polyline(PolylineCurve {
        reversed: false,
        points: points.into_iter().map(uv_to_point3).collect(),
        closed,
    }))
}

fn plane_is_isometric(plane: &geom_core::PlaneSurface) -> bool {
    let x_axis = plane.x_axis;
    let y_axis = plane.y_axis();
    ((x_axis.length() - 1.0).abs() <= 1e-9)
        && ((y_axis.length() - 1.0).abs() <= 1e-9)
        && (x_axis.dot(y_axis)).abs() <= 1e-9
}

fn plane_point_uv(plane: &geom_core::PlaneSurface, point: Point3) -> Uv {
    let direction = point - plane.origin;
    let x_axis = plane.x_axis;
    let y_axis = plane.y_axis();
    let xx = x_axis.dot(x_axis);
    let xy = x_axis.dot(y_axis);
    let yy = y_axis.dot(y_axis);
    let determinant = xx * yy - xy * xy;
    let bx = direction.dot(x_axis);
    let by = direction.dot(y_axis);
    if determinant.abs() <= 1e-30 {
        return [bx, by];
    }
    [
        (bx * yy - by * xy) / determinant,
        (xx * by - xy * bx) / determinant,
    ]
}

fn map_curve_to_plane_uv(curve: &Curve, plane: &geom_core::PlaneSurface) -> OpsResult<Curve> {
    match curve {
        Curve::Line(line) => {
            let start = plane_point_uv(plane, line.start);
            let end = plane_point_uv(plane, line.end);
            if distance(start, end) <= 1e-15 {
                return Err(OpsError::new(
                    "trim.degenerate-projection",
                    "直线投影到参数域后退化为一个点（曲线垂直于曲面）",
                ));
            }
            Ok(Curve::Line(geom_core::LineCurve {
                reversed: false,
                start: uv_to_point3(start),
                end: uv_to_point3(end),
            }))
        }
        Curve::Polyline(polyline) => {
            let mut source = polyline.points.clone();
            if polyline.closed {
                if let (Some(first), Some(last)) = (source.first().copied(), source.last().copied())
                {
                    if first.distance_to(last) > 0.0 {
                        source.push(first);
                    }
                }
            }
            let mut points: Vec<Uv> = source
                .iter()
                .map(|point| plane_point_uv(plane, *point))
                .collect();
            let closed = points.len() > 2 && distance(points[0], *points.last().unwrap()) <= 1e-12;
            if closed {
                points.pop();
            }
            if points.len() < 2 {
                return Err(OpsError::new(
                    "trim.degenerate-projection",
                    "折线投影到参数域后少于 2 个点",
                ));
            }
            Ok(Curve::Polyline(PolylineCurve {
                reversed: false,
                points: points.into_iter().map(uv_to_point3).collect(),
                closed,
            }))
        }
        Curve::Arc(arc) => {
            let x_axis = arc.x_axis;
            let normal = arc.normal;
            if (x_axis.length() - 1.0).abs() > 1e-9 || (normal.length() - 1.0).abs() > 1e-9 {
                return sampled_curve_to_uv(curve, &Surface::Plane(plane.clone()));
            }
            let center = plane_point_uv(plane, arc.center);
            let start_point = plane_point_uv(plane, arc.point_at(arc.start_angle));
            let radial = crate::uv::sub(start_point, center);
            if crate::uv::norm(radial) <= 1e-15 {
                return sampled_curve_to_uv(curve, &Surface::Plane(plane.clone()));
            }
            let start_angle = radial[1].atan2(radial[0]);
            let plane_normal = plane
                .normal
                .normalized()
                .ok_or_else(|| OpsError::new("project.plane-axes", "平面法向退化，无法映射圆弧"))?;
            let sign = if normal.dot(plane_normal) >= 0.0 {
                1.0
            } else {
                -1.0
            };
            let sweep = arc.end_angle - arc.start_angle;
            if sweep.abs() <= f64::EPSILON {
                return Err(OpsError::new(
                    "trim.arc",
                    "圆弧扫掠角为零，无法映射到参数域",
                ));
            }
            Ok(Curve::Arc(geom_core::ArcCurve {
                reversed: false,
                center: uv_to_point3(center),
                radius: arc.radius,
                normal: Vec3::Z,
                x_axis: Vec3::X,
                start_angle,
                end_angle: start_angle + sign * sweep,
            }))
        }
        Curve::Ellipse(ellipse) => {
            let x_axis = ellipse.x_axis;
            let normal = ellipse.normal;
            if (x_axis.length() - 1.0).abs() > 1e-9 || (normal.length() - 1.0).abs() > 1e-9 {
                return sampled_curve_to_uv(curve, &Surface::Plane(plane.clone()));
            }
            let plane_normal = plane
                .normal
                .normalized()
                .ok_or_else(|| OpsError::new("project.plane-axes", "平面法向退化，无法映射椭圆"))?;
            let ellipse_normal = normal
                .normalized()
                .ok_or_else(|| OpsError::new("project.ellipse", "椭圆法向退化"))?;
            // 只有同向（保定向）时参数角才可直接复用；反向/镜像退回采样。
            if ellipse_normal.dot(plane_normal) < 0.0 {
                return sampled_curve_to_uv(curve, &Surface::Plane(plane.clone()));
            }
            let center = plane_point_uv(plane, ellipse.center);
            let tip = plane_point_uv(plane, ellipse.center + x_axis);
            let radial = crate::uv::sub(tip, center);
            let length = crate::uv::norm(radial);
            if length <= 1e-15 {
                return sampled_curve_to_uv(curve, &Surface::Plane(plane.clone()));
            }
            Ok(Curve::Ellipse(geom_core::EllipseCurve {
                reversed: false,
                center: uv_to_point3(center),
                normal: Vec3::Z,
                x_axis: Vec3::new(radial[0] / length, radial[1] / length, 0.0),
                major_radius: ellipse.major_radius,
                minor_radius: ellipse.minor_radius,
                start_angle: ellipse.start_angle,
                end_angle: ellipse.end_angle,
            }))
        }
        Curve::PolyCurve(polycurve) => {
            let mut segments = Vec::with_capacity(polycurve.segments.len());
            for segment in &polycurve.segments {
                segments.push(map_curve_to_plane_uv(segment, plane)?);
            }
            let mut mapped = geom_core::PolyCurve::new(segments, Vec::new()).ok_or_else(|| {
                OpsError::new(
                    "trim.polycurve",
                    "复合曲线投影到参数域后无法重建（段参数域非法）",
                )
            })?;
            mapped.continuity = geom_nurbs::polycurve::polycurve_continuity(&mapped, 1e-9)?;
            mapped.closed = polycurve.closed;
            Ok(Curve::PolyCurve(mapped))
        }
        Curve::Nurbs(nurbs) => {
            let control_points: Vec<Point3> = nurbs
                .control_points
                .iter()
                .map(|point| uv_to_point3(plane_point_uv(plane, *point)))
                .collect();
            let mut mapped = nurbs.clone();
            mapped.control_points = control_points;
            mapped.reversed = false;
            Ok(Curve::Nurbs(mapped))
        }
    }
}

fn sampled_curve_to_uv(curve: &Curve, surface: &Surface) -> OpsResult<Curve> {
    // 这里**不能**再调 `curve_to_uv_curve`：等距平面会走 isometric 快路，
    // 快路遇到非单位轴/镜像椭圆又回退到本函数，形成无限递归（栈溢出）。
    // 直接走数值投影，再复用与 `curve_to_uv_curve` 相同的 UV 折线收尾。
    let options = ProjectionOptions {
        require_on_surface: false,
        intersection_seeds: false,
        ..ProjectionOptions::default()
    };
    let report = project_curve_to_surface(curve, surface, &options)?;
    let mut points: Vec<Uv> = report.uv_points();
    if points.len() < 2 {
        return Err(OpsError::new("trim.pcurve", "曲线投影后少于 2 个 UV 点"));
    }
    let tolerance = options.tolerance.max(1e-9);
    let first = points[0];
    let last = *points.last().unwrap();
    let closed = distance(first, last) <= tolerance * 10.0;
    if closed {
        points.pop();
    }
    let points = dedupe_polygon(&points, tolerance * 0.01);
    if points.len() < 2 {
        return Err(OpsError::new(
            "trim.pcurve",
            "曲线投影到参数域后退化为一个点",
        ));
    }
    Ok(Curve::Polyline(PolylineCurve {
        reversed: false,
        points: points.into_iter().map(uv_to_point3).collect(),
        closed,
    }))
}

/* ───────────────────────── 3D 边界采样 ───────────────────────── */

/// 沿曲面参数直线 `uv_a → uv_b` 采样 3D 折线（自适应弦高）。
///
/// UV 直线在一般曲面上是曲线（如圆柱上的等 v 线是圆弧）；这个采样保证 3D 边
/// 不会退化成弦。
pub fn sample_surface_segment(
    surface: &Surface,
    from: Uv,
    to: Uv,
    chord_tolerance: f64,
) -> OpsResult<Vec<Point3>> {
    let chord = chord_tolerance.max(1e-12);
    let mut points = Vec::with_capacity(8);
    points.push(evaluate_surface(surface, from[0], from[1])?);
    let mut stack = vec![(from, to, 0usize)];
    while let Some((start, end, depth)) = stack.pop() {
        let middle = crate::uv::lerp(start, end, 0.5);
        let middle_point = evaluate_surface(surface, middle[0], middle[1])?;
        let start_point = evaluate_surface(surface, start[0], start[1])?;
        let end_point = evaluate_surface(surface, end[0], end[1])?;
        let chord_middle = start_point.lerp(end_point, 0.5);
        let deviation = middle_point.distance_to(chord_middle);
        if deviation <= chord || depth >= 20 {
            points.push(end_point);
        } else {
            stack.push((middle, end, depth + 1));
            stack.push((start, middle, depth + 1));
        }
    }
    Ok(points)
}

/// 点到曲面参数折线的最近距离（用于孔间隙判定等诊断）。
pub fn distance_point_to_uv_polyline(point: Uv, polygon: &[Uv]) -> f64 {
    if polygon.len() < 2 {
        return f64::INFINITY;
    }
    let mut minimum = f64::INFINITY;
    for index in 0..polygon.len() {
        let next = (index + 1) % polygon.len();
        minimum = minimum.min(distance_point_segment(point, polygon[index], polygon[next]));
    }
    minimum
}

/// 把一条闭合 UV 折线规整成环、并去掉重复首点。
pub fn closed_uv_polygon(points: &[Uv], tolerance: f64) -> Vec<Uv> {
    let cleaned = dedupe_polygon(points, tolerance);
    if cleaned.len() >= 3 && signed_area(&cleaned).abs() <= tolerance * tolerance {
        return Vec::new();
    }
    cleaned
}

/// 常用常量：完整周期（供调用方构造周期域）。
pub const FULL_TURN: f64 = TAU;

/// 常用常量：半球（供调用方构造球面 v 域）。
pub const HALF_TURN: f64 = PI;

/// `-π/2`（球面 v 下界）。
pub const MIN_LATITUDE: f64 = -FRAC_PI_2;

/// `+π/2`（球面 v 上界）。
pub const MAX_LATITUDE: f64 = FRAC_PI_2;

#[cfg(test)]
mod tests {
    use super::*;
    use geom_core::surface::PlaneSurface;

    fn xy_plane() -> Surface {
        Surface::Plane(PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        })
    }

    fn line(start: Point3, end: Point3) -> Curve {
        Curve::Line(geom_core::LineCurve {
            reversed: false,
            start,
            end,
        })
    }

    #[test]
    fn plane_projection_is_exact() {
        let curve = line(Point3::new(0.3, 0.4, 0.0), Point3::new(2.0, 1.0, 0.0));
        let report = project_curve_to_surface(&curve, &xy_plane(), &ProjectionOptions::default())
            .expect("平面投影应成功");
        assert!(report.max_residual < 1e-15);
        for sample in &report.samples {
            assert!((sample.u - sample.point.x).abs() < 1e-12);
            assert!((sample.v - sample.point.y).abs() < 1e-12);
        }
    }

    #[test]
    fn off_surface_curve_is_rejected() {
        let curve = line(Point3::new(0.0, 0.0, 1.0), Point3::new(1.0, 0.0, 1.0));
        let error = project_curve_to_surface(&curve, &xy_plane(), &ProjectionOptions::default())
            .unwrap_err();
        assert_eq!(error.code, "project.off-surface");
    }

    #[test]
    fn plane_arc_maps_to_exact_arc_pcurve() {
        let arc = Curve::Arc(geom_core::ArcCurve {
            reversed: false,
            center: Point3::new(1.0, 2.0, 0.0),
            radius: 0.5,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::FRAC_PI_2,
        });
        let mapped = curve_to_uv_curve(&arc, &xy_plane(), &ProjectionOptions::default())
            .expect("平面圆弧映射应成功");
        match mapped {
            Curve::Arc(mapped_arc) => {
                assert!((mapped_arc.center.x - 1.0).abs() < 1e-15);
                assert!((mapped_arc.center.y - 2.0).abs() < 1e-15);
                assert!((mapped_arc.radius - 0.5).abs() < 1e-15);
                assert!((mapped_arc.start_angle - 0.0).abs() < 1e-15);
                assert!((mapped_arc.end_angle - std::f64::consts::FRAC_PI_2).abs() < 1e-15);
            }
            other => panic!("期望 Arc pcurve，实际 {other:?}"),
        }
    }

    #[test]
    fn cylinder_projection_is_exact() {
        let surface = Surface::Cylinder(geom_core::CylinderSurface {
            origin: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::X,
            radius: 2.0,
        });
        let arc = Curve::Arc(geom_core::ArcCurve {
            reversed: false,
            center: Point3::new(0.0, 0.0, 1.5),
            radius: 2.0,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::FRAC_PI_2,
        });
        let report =
            project_curve_to_surface(&arc, &surface, &ProjectionOptions::default()).unwrap();
        assert!(report.max_residual < 1e-12);
        for sample in &report.samples {
            assert!((sample.v - 1.5).abs() < 1e-12);
        }
    }

    fn bilinear_patch() -> Surface {
        Surface::Nurbs(geom_core::NurbsSurface {
            degree_u: 1,
            degree_v: 1,
            knots_u: vec![0.0, 0.0, 1.0, 1.0],
            knots_v: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
                vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
            ],
            weights: Vec::new(),
            rational: false,
            periodic_u: false,
            periodic_v: false,
        })
    }

    #[test]
    fn nurbs_patch_projection_uses_numeric_inverse() {
        let surface = bilinear_patch();
        let curve = line(Point3::new(0.2, 0.5, 0.0), Point3::new(0.8, 0.5, 0.0));
        let report = project_curve_to_surface(&curve, &surface, &ProjectionOptions::default())
            .expect("NURBS 曲面投影应成功");
        assert!(report.max_residual < 1e-9);
        for sample in &report.samples {
            assert!((sample.u - sample.point.x).abs() < 1e-8);
            assert!((sample.v - sample.point.y).abs() < 1e-8);
        }
    }

    #[test]
    fn curve_surface_hits_are_reported_for_transverse_curves() {
        let surface = bilinear_patch();
        // 垂直穿过参数域中心的直线：C-S 命中用于数值反解种子。
        let curve = line(Point3::new(0.5, 0.5, -1.0), Point3::new(0.5, 0.5, 1.0));
        let report = project_curve_to_surface(
            &curve,
            &surface,
            &ProjectionOptions {
                require_on_surface: false,
                ..ProjectionOptions::default()
            },
        )
        .expect("投影应成功（允许不在面上）");
        assert!(
            !report.intersection_hits.is_empty(),
            "NURBS 曲面上的横截曲线应报告 C-S 命中"
        );
        let hit = report.intersection_hits[0];
        assert!((hit.u - 0.5).abs() < 1e-6, "命中 u = {}", hit.u);
        assert!((hit.v - 0.5).abs() < 1e-6, "命中 v = {}", hit.v);
    }

    #[test]
    fn green_integral_matches_polygon_area() {
        let square = Curve::Polyline(PolylineCurve {
            reversed: false,
            points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(2.0, 3.0, 0.0),
                Point3::new(0.0, 3.0, 0.0),
            ],
            closed: true,
        });
        let area = 0.5 * green_integral_natural(&square).unwrap();
        assert!((area - 6.0).abs() < 1e-15);
    }

    #[test]
    fn rational_nurbs_circle_green_integral_is_pi_r_squared() {
        let radius = 2.0;
        let circle = geom_nurbs::to_nurbs(&Curve::Arc(geom_core::ArcCurve {
            reversed: false,
            center: Point3::new(0.0, 0.0, 0.0),
            radius,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::TAU,
        }))
        .unwrap();
        let area = 0.5 * green_integral_natural(&Curve::Nurbs(circle)).unwrap();
        assert!(
            (area - std::f64::consts::PI * radius * radius).abs() < 1e-9,
            "area {area}"
        );
    }

    #[test]
    fn full_circle_green_integral_is_pi_r_squared() {
        let radius = 0.75;
        let circle = Curve::Arc(geom_core::ArcCurve {
            reversed: false,
            center: Point3::new(1.0, -2.0, 0.0),
            radius,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::TAU,
        });
        let area = 0.5 * green_integral_natural(&circle).unwrap();
        assert!((area - std::f64::consts::PI * radius * radius).abs() < 1e-14);
    }
}
