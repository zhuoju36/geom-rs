//! 射线 × 曲面求交（P4）。
//!
//! # 契约口径
//!
//! - **`distance` 沿归一化方向、以模型单位计**：与 [`crate::raycast_brep`] 同
//!   口径。内部先把 `direction` 归一化，`distance` 是米，满足
//!   `point = origin + normalize(direction) * distance`；
//! - **`distance >= 0`**：只保留射线前方（含起点）的命中。起点正好落在曲面上
//!   时 `distance = 0`（球面测试即依赖这一点）；
//! - **`(u, v)` 是命中处的曲面参数**，与 [`geom_nurbs::evaluate_surface`] 的
//!   参数化一致（周期方向规整到自然域）；
//! - **`normal` 是命中处曲面法线，未定向**：可能朝外也可能朝内、可能与射线同
//!   向；本模块不做背面剔除、不按任何拓扑方向翻转；
//! - **零/非有限方向是参数错误**，返回 [`RaySurfaceError::DegenerateRay`]，
//!   不是“没命中”（`Ok(None)` / 空 `Vec`）。
//!
//! # 解析闭式 / 数值近似
//!
//! `analytic = true` 只用于五种解析曲面：
//!
//! | 曲面 | 方法 |
//! |---|---|
//! | plane | 射线 × 平面 → 唯一参数根，再反解 `(u, v)` |
//! | cylinder | 径向分量二次方程 |
//! | cone | 半顶角约束二次方程（双叶都覆盖，`v` 带符号） |
//! | sphere | 球面二次方程 |
//! | torus | 圆环隐式方程四次多项式（实根隔离 + 二分/Newton 抛光） |
//!
//! 解析路径的 `distance`/`point` 只受浮点运算误差影响；torus 四次求根精度目标
//! `≤ 1e-9`（实根隔离 + 二分 200 步 + Newton 抛光）。
//!
//! NURBS / revolution / extrusion 走 `analytic = false` 的数值路径：
//!
//! 1. 用 `geom_nurbs` 的 patch 分解（NURBS 精确 Bezier patch；旋转/拉伸按自然
//!    参数域切网格）建立 patch AABB BVH，先做射线-patch 粗筛；
//! 2. 只对候选 patch 按弦高 `deflection` 自适应三角化（`S_u × S_v` 的平面近似），
//!    射线-三角形给出初始 `(u, v, t)`；
//! 3. 用 3×3 Newton 精化 `S(u,v) - (origin + t·direction) = 0`，命中点取精化后
//!    的曲面点，`analytic = false`。Newton 失败（相切/奇异）时保留三角形命中，
//!    误差上界就是 `deflection` 量级。
//!
//! 有限参数域的曲面（NURBS/revolution/extrusion）按自然域裁剪；解析曲面无界，
//! 只由 [`RaySurfaceOptions::max_distance`] 限制。数值路径对无界拉伸面的搜索
//! 窗口由“曲面参考盒 ∪ 射线搜索段”反推，**窗口之外的远处命中不会被枚举**。
//!
//! # 已知限制
//!
//! - 解析路径不处理裁剪/trim（输入只有 `Surface`，没有 Brep 面环）；
//! - 数值路径的初始三角形是曲面的内接近似，相切/近相切命中可能漏报；Newton
//!   失败时保留的三角形命中误差上界为 `deflection`（默认 `1e-3` 模型单位）；
//! - 尺寸远小于 `deflection` 的 NURBS 小特征可能被三角化跳过；
//! - 非法曲面（零轴、非正半径、退化控制网等）不会伪造命中，通常表现为空结果；
//! - 四次求根对重根/极端尺度系数做了容差处理，不保证任意病态输入的稳定性。

use std::f64::consts::TAU;

use geom_core::math::{Point3, Vec3};
use geom_core::surface::{ConeSurface, CylinderSurface, PlaneSurface, SphereSurface, TorusSurface};
use geom_core::Surface;
use geom_nurbs::surface::normalize_parameters;
use geom_nurbs::{evaluate_surface, surface_derivatives, surface_normal, SurfacePatchSet};

/// 射线命中一张曲面。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RaySurfaceHit {
    /// 命中点（世界坐标，落在曲面上）。
    pub point: Point3,
    /// 沿归一化方向的参数距离（模型单位，`>= 0`）。
    pub distance: f64,
    /// 命中处曲面参数 `u`。
    pub u: f64,
    /// 命中处曲面参数 `v`。
    pub v: f64,
    /// 命中处曲面法线（单位向量，未定向）。
    pub normal: Vec3,
    /// `true` = 解析闭式；`false` = 数值/patch 三角化近似。
    pub analytic: bool,
}

impl RaySurfaceHit {
    /// 命中点是否满足 `point = origin + normalize(direction) * distance`（按
    /// 绝对/相对容差判断，诊断用）。
    pub fn is_on_ray(&self, origin: Point3, direction: Vec3, tolerance: f64) -> bool {
        let Some(unit) = direction.normalized() else {
            return false;
        };
        let target = origin + unit * self.distance;
        (self.point - target).length() <= tolerance * (1.0 + self.distance.abs())
    }
}

/// 射线 × 曲面选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RaySurfaceOptions {
    /// 沿归一化方向的最大搜索距离；`None` = 不限制。
    ///
    /// 非有限值或负数按“不限制”处理（本模块的错误类型只承载方向退化）。
    pub max_distance: Option<f64>,
    /// 数值路径 triangulation 的弦高容差（模型单位）。
    ///
    /// 只影响 NURBS/revolution/extrusion 的初始三角形与“Newton 失败时的兜底
    /// 命中”精度；解析路径不使用。非有限或非正数按默认 `1e-3` 处理。
    pub deflection: f64,
}

impl Default for RaySurfaceOptions {
    fn default() -> Self {
        Self {
            max_distance: None,
            deflection: 1e-3,
        }
    }
}

/// 射线 × 曲面错误。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RaySurfaceError {
    /// 方向向量为零长度（或非有限），无法确定射线方向。
    ///
    /// 这是**参数错误**，不是“没命中”；无交返回 `Ok(None)` / 空 `Vec`。
    DegenerateRay,
}

impl std::fmt::Display for RaySurfaceError {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::DegenerateRay => write!(
                formatter,
                "ray-surface.degenerate-ray: 射线方向向量长度为零或非有限"
            ),
        }
    }
}

impl std::error::Error for RaySurfaceError {}

/// 求最近命中；无交返回 `Ok(None)`，零方向返回
/// [`RaySurfaceError::DegenerateRay`]。
pub fn ray_surface(
    surface: &Surface,
    origin: Point3,
    direction: Vec3,
    options: &RaySurfaceOptions,
) -> Result<Option<RaySurfaceHit>, RaySurfaceError> {
    Ok(ray_surface_all(surface, origin, direction, options)?
        .into_iter()
        .next())
}

/// 求全部命中，按 `distance` 升序；无交返回空 `Vec`，零方向返回
/// [`RaySurfaceError::DegenerateRay`]。
pub fn ray_surface_all(
    surface: &Surface,
    origin: Point3,
    direction: Vec3,
    options: &RaySurfaceOptions,
) -> Result<Vec<RaySurfaceHit>, RaySurfaceError> {
    let unit = unit_direction(direction)?;
    let limit = distance_limit(options);
    let hits = match surface {
        Surface::Plane(plane) => plane_hits(plane, origin, unit),
        Surface::Cylinder(cylinder) => cylinder_hits(cylinder, origin, unit),
        Surface::Cone(cone) => cone_hits(cone, origin, unit),
        Surface::Sphere(sphere) => sphere_hits(sphere, origin, unit),
        Surface::Torus(torus) => torus_hits(torus, origin, unit),
        Surface::Nurbs(_) | Surface::Revolution(_) | Surface::Extrusion(_) => {
            numeric_hits(surface, origin, unit, limit, options)
        }
    };
    Ok(finalize_hits(hits, limit))
}

/* ───────────────────────── 公共小工具 ───────────────────────── */

fn unit_direction(direction: Vec3) -> Result<Vec3, RaySurfaceError> {
    if !direction.is_finite() {
        return Err(RaySurfaceError::DegenerateRay);
    }
    direction.normalized().ok_or(RaySurfaceError::DegenerateRay)
}

fn distance_limit(options: &RaySurfaceOptions) -> Option<f64> {
    options
        .max_distance
        .filter(|value| value.is_finite() && *value >= 0.0)
}

fn effective_deflection(options: &RaySurfaceOptions) -> f64 {
    if options.deflection.is_finite() && options.deflection > 0.0 {
        options.deflection
    } else {
        1e-3
    }
}

/// 命中点是否在 `max_distance` 内（相对容差避免 `distance == limit` 的浮点抖动）。
fn within_limit(distance: f64, limit: Option<f64>) -> bool {
    match limit {
        Some(limit) => distance <= limit + 1e-12 * limit.max(1.0),
        None => true,
    }
}

fn finalize_hits(mut hits: Vec<RaySurfaceHit>, limit: Option<f64>) -> Vec<RaySurfaceHit> {
    hits.retain(|hit| {
        hit.distance.is_finite()
            && hit.distance >= 0.0
            && hit.normal.is_finite()
            && hit.point.is_finite()
            && within_limit(hit.distance, limit)
    });
    hits.sort_by(|first, second| first.distance.total_cmp(&second.distance));
    let mut deduped: Vec<RaySurfaceHit> = Vec::with_capacity(hits.len());
    for hit in hits {
        let scale = 1.0 + hit.point.to_vec3().length() + hit.distance.abs();
        let tolerance = 1e-7 * scale;
        let duplicate = deduped.iter().any(|existing| {
            existing.point.distance_to(hit.point) <= tolerance
                || (existing.distance - hit.distance).abs() <= tolerance
        });
        if !duplicate {
            deduped.push(hit);
        }
    }
    deduped
}

fn wrap_angle(angle: f64) -> f64 {
    let wrapped = angle.rem_euclid(TAU);
    if wrapped >= TAU {
        0.0
    } else {
        wrapped
    }
}

fn unit_or_none(vector: Vec3) -> Option<Vec3> {
    if vector.is_finite() {
        vector.normalized()
    } else {
        None
    }
}

fn make_hit(
    point: Point3,
    distance: f64,
    u: f64,
    v: f64,
    normal: Vec3,
    analytic: bool,
) -> Option<RaySurfaceHit> {
    if !point.is_finite() || !distance.is_finite() || distance < 0.0 {
        return None;
    }
    if !u.is_finite() || !v.is_finite() || !normal.is_finite() {
        return None;
    }
    let normal = normal.normalized()?;
    Some(RaySurfaceHit {
        point,
        distance,
        u,
        v,
        normal,
        analytic,
    })
}

/* ───────────────────────── 解析：平面 ───────────────────────── */

fn plane_hits(plane: &PlaneSurface, origin: Point3, direction: Vec3) -> Vec<RaySurfaceHit> {
    let mut hits = Vec::new();
    let Some(normal) = plane.normal.normalized() else {
        return hits;
    };
    let denominator = plane.normal.dot(direction);
    let scale = plane.normal.length().max(1e-12);
    if denominator.abs() <= 1e-12 * scale {
        // 射线与平面平行：没有唯一交点（落在平面内是无限多个交点）。
        return hits;
    }
    let distance = plane.normal.dot(plane.origin - origin) / denominator;
    if !distance.is_finite() || distance < -1e-9 * (1.0 + origin.to_vec3().length()) {
        return hits;
    }
    let distance = distance.max(0.0);
    let point = origin + direction * distance;
    let local = point - plane.origin;
    let x_axis = plane.x_axis;
    let y_axis = plane.normal.cross(x_axis);
    let gxx = x_axis.dot(x_axis);
    let gxy = x_axis.dot(y_axis);
    let gyy = y_axis.dot(y_axis);
    let determinant = gxx * gyy - gxy * gxy;
    if !determinant.is_finite() || determinant.abs() <= 1e-30 {
        return hits;
    }
    let bx = local.dot(x_axis);
    let by = local.dot(y_axis);
    let u = (bx * gyy - by * gxy) / determinant;
    let v = (by * gxx - bx * gxy) / determinant;
    if let Some(hit) = make_hit(point, distance, u, v, normal, true) {
        hits.push(hit);
    }
    hits
}

/* ───────────────────────── 解析：二次曲面 ───────────────────────── */

/// 实系数二次方程 `a t² + b t + c = 0` 的实根（升序，去重）。
fn quadratic_roots(a: f64, b: f64, c: f64) -> Vec<f64> {
    if !a.is_finite() || !b.is_finite() || !c.is_finite() {
        return Vec::new();
    }
    let scale = a.abs().max(b.abs()).max(c.abs());
    if scale == 0.0 {
        return Vec::new();
    }
    if a.abs() <= 1e-14 * scale {
        // 退化成一次方程；b≈0 时没有孤立根（整条直线在曲面上或没有交点）。
        if b.abs() <= 1e-14 * scale {
            return Vec::new();
        }
        return vec![-c / b];
    }
    let discriminant = b * b - 4.0 * a * c;
    let tolerance = 1e-14 * (b * b + (4.0 * a * c).abs()).max(1e-300);
    if discriminant < -tolerance {
        return Vec::new();
    }
    if discriminant <= tolerance {
        return vec![-b / (2.0 * a)];
    }
    let square_root = discriminant.sqrt();
    // 数值稳定的 q 形式，避免 -b ± sqrt 的相消。
    let q = -0.5 * (b + b.signum() * square_root);
    let mut roots = Vec::with_capacity(2);
    roots.push(q / a);
    if q != 0.0 {
        roots.push(c / q);
    } else {
        roots.push(-b / a - q / a);
    }
    roots.sort_by(|first, second| first.total_cmp(second));
    roots.dedup_by(|first, second| (*first - *second).abs() <= 1e-14 * (1.0 + first.abs()));
    roots
}

fn cylinder_hits(
    cylinder: &CylinderSurface,
    origin: Point3,
    direction: Vec3,
) -> Vec<RaySurfaceHit> {
    let mut hits = Vec::new();
    if !cylinder.radius.is_finite() || cylinder.radius <= 0.0 {
        return hits;
    }
    let (Some(axis), Some(x_axis)) = (unit_or_none(cylinder.axis), unit_or_none(cylinder.x_axis))
    else {
        return hits;
    };
    let y_axis = axis.cross(x_axis);
    let local = origin - cylinder.origin;
    let local_axis = local.dot(axis);
    let direction_axis = direction.dot(axis);
    let local_perp = local - axis * local_axis;
    let direction_perp = direction - axis * direction_axis;
    let a = direction_perp.length_squared();
    let b = 2.0 * local_perp.dot(direction_perp);
    let c = local_perp.length_squared() - cylinder.radius * cylinder.radius;
    for distance in quadratic_roots(a, b, c) {
        if distance < 0.0 || !distance.is_finite() {
            continue;
        }
        let point = origin + direction * distance;
        let offset = point - cylinder.origin;
        let v = offset.dot(axis);
        let radial = offset - axis * v;
        let Some(normal) = radial.normalized() else {
            continue;
        };
        let u = wrap_angle(radial.dot(y_axis).atan2(radial.dot(x_axis)));
        if let Some(hit) = make_hit(point, distance, u, v, normal, true) {
            hits.push(hit);
        }
    }
    hits
}

fn cone_hits(cone: &ConeSurface, origin: Point3, direction: Vec3) -> Vec<RaySurfaceHit> {
    let mut hits = Vec::new();
    let tangent = cone.half_angle.tan();
    if !tangent.is_finite() || tangent.abs() <= 1e-15 {
        return hits;
    }
    let (Some(axis), Some(x_axis)) = (unit_or_none(cone.axis), unit_or_none(cone.x_axis)) else {
        return hits;
    };
    let y_axis = axis.cross(x_axis);
    let tangent_squared = tangent * tangent;
    let local = origin - cone.apex;
    let local_axis = local.dot(axis);
    let direction_axis = direction.dot(axis);
    let local_perp = local - axis * local_axis;
    let direction_perp = direction - axis * direction_axis;
    let a = direction_perp.length_squared() - direction_axis * direction_axis * tangent_squared;
    let b = 2.0 * (local_perp.dot(direction_perp) - local_axis * direction_axis * tangent_squared);
    let c = local_perp.length_squared() - local_axis * local_axis * tangent_squared;
    for distance in quadratic_roots(a, b, c) {
        if distance < 0.0 || !distance.is_finite() {
            continue;
        }
        let point = origin + direction * distance;
        let offset = point - cone.apex;
        let v = offset.dot(axis);
        let perp = offset - axis * v;
        let radius = perp.length();
        let scale = 1.0 + point.to_vec3().length();
        if radius <= 1e-12 * scale {
            // 顶点处法向退化（参数化奇异），不伪造法线。
            continue;
        }
        let sign = if v * tangent >= 0.0 { 1.0 } else { -1.0 };
        let u = wrap_angle((sign * perp.dot(y_axis)).atan2(sign * perp.dot(x_axis)));
        let gradient = perp - axis * (v * tangent_squared);
        let Some(normal) = gradient.normalized() else {
            continue;
        };
        if let Some(hit) = make_hit(point, distance, u, v, normal, true) {
            hits.push(hit);
        }
    }
    hits
}

fn sphere_hits(sphere: &SphereSurface, origin: Point3, direction: Vec3) -> Vec<RaySurfaceHit> {
    let mut hits = Vec::new();
    if !sphere.radius.is_finite() || sphere.radius <= 0.0 {
        return hits;
    }
    let local = origin - sphere.center;
    let b = local.dot(direction);
    let c = local.length_squared() - sphere.radius * sphere.radius;
    for distance in quadratic_roots(1.0, 2.0 * b, c) {
        if distance < 0.0 || !distance.is_finite() {
            continue;
        }
        let point = origin + direction * distance;
        let offset = point - sphere.center;
        let Some(normal) = offset.normalized() else {
            continue;
        };
        let u = wrap_angle(offset.y.atan2(offset.x));
        let v = (offset.z / sphere.radius).clamp(-1.0, 1.0).asin();
        if let Some(hit) = make_hit(point, distance, u, v, normal, true) {
            hits.push(hit);
        }
    }
    hits
}

fn torus_hits(torus: &TorusSurface, origin: Point3, direction: Vec3) -> Vec<RaySurfaceHit> {
    let mut hits = Vec::new();
    let (Some(axis), Some(x_axis)) = (unit_or_none(torus.axis), unit_or_none(torus.x_axis)) else {
        return hits;
    };
    if !torus.major_radius.is_finite()
        || !torus.minor_radius.is_finite()
        || torus.major_radius <= 0.0
        || torus.minor_radius <= 0.0
    {
        return hits;
    }
    let y_axis = axis.cross(x_axis);
    let local = origin - torus.center;
    let major = torus.major_radius;
    let minor = torus.minor_radius;
    let b = local.dot(direction);
    let c = local.length_squared();
    let local_axis = local.dot(axis);
    let direction_axis = direction.dot(axis);
    let constant = c + major * major - minor * minor;

    // (|p|² + R² - r²)² - 4R²ρ² = 0 展开成 t 的四次多项式（首项 1）。
    let coefficients = [
        1.0,
        4.0 * b,
        2.0 * constant + 4.0 * b * b
            - 4.0 * major * major * (1.0 - direction_axis * direction_axis),
        4.0 * b * constant - 8.0 * major * major * (b - local_axis * direction_axis),
        constant * constant - 4.0 * major * major * (c - local_axis * local_axis),
    ];
    for distance in real_roots(&coefficients) {
        if distance < 0.0 || !distance.is_finite() {
            continue;
        }
        let point = origin + direction * distance;
        let offset = point - torus.center;
        let axial = offset.dot(axis);
        let radial = offset - axis * axial;
        let rho = radial.length();
        let scale = 1.0 + point.to_vec3().length();
        if rho <= 1e-14 * scale {
            continue;
        }
        let u = wrap_angle(radial.dot(y_axis).atan2(radial.dot(x_axis)));
        let v = wrap_angle((axial / minor).atan2((rho - major) / minor));
        let gradient = offset * (2.0 * (offset.length_squared() + major * major - minor * minor))
            - radial * (4.0 * major * major);
        let Some(normal) = gradient.normalized() else {
            continue;
        };
        if let Some(hit) = make_hit(point, distance, u, v, normal, true) {
            hits.push(hit);
        }
    }
    hits
}

/* ───────────────────────── 四次/低次多项式实根 ───────────────────────── */

/// 降幂系数（`coefficients[0]` 是最高次）的多项式实根，升序去重。
fn real_roots(coefficients: &[f64]) -> Vec<f64> {
    let mut coefficients = coefficients.to_vec();
    let maximum = coefficients
        .iter()
        .fold(0.0f64, |current, value| current.max(value.abs()));
    if maximum == 0.0 || !maximum.is_finite() {
        return Vec::new();
    }
    let cutoff = 1e-15 * maximum;
    while coefficients.len() > 1 && coefficients[0].abs() <= cutoff {
        coefficients.remove(0);
    }
    if coefficients.len() <= 1 {
        return Vec::new();
    }
    let normalization = coefficients[0].abs();
    if normalization == 0.0 || !normalization.is_finite() {
        return Vec::new();
    }
    for coefficient in &mut coefficients {
        *coefficient /= normalization;
    }
    let mut roots = Vec::new();
    isolate_real_roots(&coefficients, &mut roots);
    polish_roots(&coefficients, &mut roots);
    roots.sort_by(|first, second| first.total_cmp(second));
    roots.dedup_by(|first, second| {
        (*first - *second).abs() <= 1e-9 * (1.0 + first.abs().max(second.abs()))
    });
    roots
}

fn isolate_real_roots(coefficients: &[f64], out: &mut Vec<f64>) {
    let degree = coefficients.len().saturating_sub(1);
    if degree == 0 {
        return;
    }
    if degree == 1 {
        out.push(-coefficients[1] / coefficients[0]);
        return;
    }
    let derivative: Vec<f64> = coefficients
        .iter()
        .enumerate()
        .take(degree)
        .map(|(index, value)| value * (degree - index) as f64)
        .collect();
    let mut critical = Vec::new();
    isolate_real_roots(&derivative, &mut critical);
    critical.sort_by(|first, second| first.total_cmp(second));
    critical.dedup_by(|first, second| {
        (*first - *second).abs() <= 1e-12 * (1.0 + first.abs().max(second.abs()))
    });
    let bound = cauchy_bound(coefficients);
    let mut breakpoints = Vec::with_capacity(critical.len() + 2);
    breakpoints.push(-bound);
    breakpoints.extend(critical);
    breakpoints.push(bound);
    breakpoints.sort_by(|first, second| first.total_cmp(second));
    breakpoints.dedup_by(|first, second| {
        (*first - *second).abs() <= 1e-14 * (1.0 + first.abs().max(second.abs()))
    });
    for point in &breakpoints {
        if polynomial_is_zero(coefficients, *point) {
            out.push(*point);
        }
    }
    for window in breakpoints.windows(2) {
        let (low, high) = (window[0], window[1]);
        let value_low = evaluate_polynomial(coefficients, low);
        let value_high = evaluate_polynomial(coefficients, high);
        if value_low == 0.0 || value_high == 0.0 {
            continue;
        }
        if (value_low > 0.0) != (value_high > 0.0) {
            out.push(bisect_root(coefficients, low, high, value_low));
        }
    }
}

fn evaluate_polynomial(coefficients: &[f64], value: f64) -> f64 {
    let mut result = 0.0;
    for coefficient in coefficients {
        result = result * value + coefficient;
    }
    result
}

fn cauchy_bound(coefficients: &[f64]) -> f64 {
    let leading = coefficients[0].abs();
    if leading == 0.0 || !leading.is_finite() {
        return 1.0;
    }
    let mut maximum = 0.0f64;
    for coefficient in &coefficients[1..] {
        maximum = maximum.max(coefficient.abs() / leading);
    }
    1.0 + maximum
}

fn polynomial_is_zero(coefficients: &[f64], value: f64) -> bool {
    let magnitude = evaluate_polynomial(coefficients, value).abs();
    let mut scale = 0.0f64;
    let mut power = 1.0f64;
    for coefficient in coefficients.iter().rev() {
        scale += coefficient.abs() * power;
        power *= value.abs();
    }
    magnitude <= 1e-12 * scale.max(1e-300)
}

fn bisect_root(coefficients: &[f64], mut low: f64, mut high: f64, mut value_low: f64) -> f64 {
    for _ in 0..200 {
        let middle = 0.5 * (low + high);
        let value_middle = evaluate_polynomial(coefficients, middle);
        if value_middle == 0.0 {
            return middle;
        }
        if (value_low > 0.0) != (value_middle > 0.0) {
            high = middle;
        } else {
            low = middle;
            value_low = value_middle;
        }
        if (high - low).abs() <= 1e-15 * (1.0 + middle.abs()) {
            return middle;
        }
    }
    0.5 * (low + high)
}

fn polish_roots(coefficients: &[f64], roots: &mut [f64]) {
    let degree = coefficients.len().saturating_sub(1);
    if degree == 0 {
        return;
    }
    let derivative: Vec<f64> = coefficients
        .iter()
        .enumerate()
        .take(degree)
        .map(|(index, value)| value * (degree - index) as f64)
        .collect();
    for root in roots.iter_mut() {
        for _ in 0..4 {
            let slope = evaluate_polynomial(&derivative, *root);
            if slope.abs() <= 1e-14 {
                break;
            }
            let step = evaluate_polynomial(coefficients, *root) / slope;
            if !step.is_finite() {
                break;
            }
            *root -= step;
            if step.abs() <= 1e-15 * (1.0 + root.abs()) {
                break;
            }
        }
    }
}

/* ───────────────────────── 数值：patch + 三角化 + Newton ───────────────────────── */

/// 数值路径 patch 数上限（与 `SsOptions::max_patches` 默认值同量级）。
const MAX_PATCHES: usize = 1024;
/// 单次查询全局三角形预算，防止病态 `deflection` 无限细分。
const MAX_TRIANGLES: usize = 200_000;
/// 单个 patch 的三角形预算。
const MAX_PATCH_TRIANGLES: usize = 16_384;
/// 自适应三角化最大细分深度（每层 4 分）。
const MAX_CELL_DEPTH: u8 = 8;
/// Newton 最大迭代次数。
const NEWTON_ITERATIONS: usize = 32;

#[derive(Clone, Copy, Debug)]
struct PatchTriangle {
    points: [Point3; 3],
    uv: [(f64, f64); 3],
    normal: Vec3,
}

struct Cell {
    corners: [Point3; 4],
    uv: [(f64, f64); 4],
    sag: f64,
}

impl Cell {
    fn push_triangles(&self, out: &mut Vec<PatchTriangle>) {
        for indices in [[0usize, 1, 2], [0, 2, 3]] {
            let points = [
                self.corners[indices[0]],
                self.corners[indices[1]],
                self.corners[indices[2]],
            ];
            let edge1 = points[1] - points[0];
            let edge2 = points[2] - points[0];
            let cross = edge1.cross(edge2);
            let Some(normal) = cross.normalized() else {
                continue;
            };
            out.push(PatchTriangle {
                points,
                uv: [
                    self.uv[indices[0]],
                    self.uv[indices[1]],
                    self.uv[indices[2]],
                ],
                normal,
            });
        }
    }
}

fn numeric_hits(
    surface: &Surface,
    origin: Point3,
    direction: Vec3,
    limit: Option<f64>,
    options: &RaySurfaceOptions,
) -> Vec<RaySurfaceHit> {
    let deflection = effective_deflection(options);
    let Some(patches) = SurfacePatchSet::for_ray(surface, origin, direction, limit, MAX_PATCHES)
    else {
        return Vec::new();
    };
    let mut candidates = Vec::new();
    patches.query_ray(origin, direction, limit, &mut candidates);
    candidates.sort_unstable();
    let mut hits = Vec::new();
    let mut triangles = Vec::new();
    let mut tested = 0usize;
    'patches: for index in candidates {
        let Some(patch) = patches.patches().get(index) else {
            continue;
        };
        if patch.degenerate {
            continue;
        }
        triangles.clear();
        tessellate_patch(surface, patch, deflection, &mut triangles);
        for triangle in &triangles {
            if tested >= MAX_TRIANGLES {
                break 'patches;
            }
            tested += 1;
            let Some((distance, weight_b, weight_c)) = ray_triangle(origin, direction, triangle)
            else {
                continue;
            };
            let distance = if distance < -1e-12 {
                continue;
            } else {
                distance.max(0.0)
            };
            if !within_limit(distance, limit) {
                continue;
            }
            let weight_a = 1.0 - weight_b - weight_c;
            let seed_u = weight_a * triangle.uv[0].0
                + weight_b * triangle.uv[1].0
                + weight_c * triangle.uv[2].0;
            let seed_v = weight_a * triangle.uv[0].1
                + weight_b * triangle.uv[1].1
                + weight_c * triangle.uv[2].1;
            match refine_hit(
                surface,
                origin,
                direction,
                seed_u,
                seed_v,
                distance,
                triangle.normal,
            ) {
                Some(hit) => hits.push(hit),
                None => {
                    // Newton 失败（相切/奇异/边界外）：保留三角形兜底命中，
                    // 误差上界为入参 deflection。
                    if let Some(hit) = make_hit(
                        origin + direction * distance,
                        distance,
                        seed_u,
                        seed_v,
                        triangle.normal,
                        false,
                    ) {
                        hits.push(hit);
                    }
                }
            }
        }
    }
    hits
}

fn tessellate_patch(
    surface: &Surface,
    patch: &geom_nurbs::SurfacePatch,
    deflection: f64,
    out: &mut Vec<PatchTriangle>,
) {
    let mut stack = vec![(patch.u[0], patch.u[1], patch.v[0], patch.v[1], 0u8)];
    while let Some((u0, u1, v0, v1, depth)) = stack.pop() {
        if out.len() + 2 > MAX_PATCH_TRIANGLES {
            break;
        }
        let Some(cell) = evaluate_cell(surface, u0, u1, v0, v1) else {
            continue;
        };
        if cell.sag <= deflection || depth >= MAX_CELL_DEPTH {
            cell.push_triangles(out);
            continue;
        }
        let u_middle = 0.5 * (u0 + u1);
        let v_middle = 0.5 * (v0 + v1);
        stack.push((u0, u_middle, v0, v_middle, depth + 1));
        stack.push((u_middle, u1, v0, v_middle, depth + 1));
        stack.push((u0, u_middle, v_middle, v1, depth + 1));
        stack.push((u_middle, u1, v_middle, v1, depth + 1));
    }
}

fn evaluate_cell(surface: &Surface, u0: f64, u1: f64, v0: f64, v1: f64) -> Option<Cell> {
    let u_middle = 0.5 * (u0 + u1);
    let v_middle = 0.5 * (v0 + v1);
    let corner = |u: f64, v: f64| evaluate_surface(surface, u, v).ok();
    let corners = [
        corner(u0, v0)?,
        corner(u1, v0)?,
        corner(u1, v1)?,
        corner(u0, v1)?,
    ];
    let [p00, p10, p11, p01] = corners;
    let center = corner(u_middle, v_middle)?;
    let edge_bottom = corner(u_middle, v0)?;
    let edge_top = corner(u_middle, v1)?;
    let edge_left = corner(u0, v_middle)?;
    let edge_right = corner(u1, v_middle)?;
    let mut sag = center.distance_to(p00.lerp(p11, 0.5));
    for (point, bilinear) in [
        (edge_bottom, p00.lerp(p10, 0.5)),
        (edge_top, p01.lerp(p11, 0.5)),
        (edge_left, p00.lerp(p01, 0.5)),
        (edge_right, p10.lerp(p11, 0.5)),
    ] {
        sag = sag.max(point.distance_to(bilinear));
    }
    Some(Cell {
        corners,
        uv: [(u0, v0), (u1, v0), (u1, v1), (u0, v1)],
        sag,
    })
}

/// Möller–Trumbore 射线-三角形求交：返回 `(distance, weight_b, weight_c)`。
fn ray_triangle(
    origin: Point3,
    direction: Vec3,
    triangle: &PatchTriangle,
) -> Option<(f64, f64, f64)> {
    let [a, b, c] = triangle.points;
    let edge1 = b - a;
    let edge2 = c - a;
    let h = direction.cross(edge2);
    let determinant = edge1.dot(h);
    let scale = edge1.length() * edge2.length();
    if scale <= 0.0 || determinant.abs() <= 1e-14 * scale {
        return None;
    }
    let inverse = 1.0 / determinant;
    let s = origin - a;
    let weight_b = s.dot(h) * inverse;
    if !(-1e-12..=1.0 + 1e-12).contains(&weight_b) {
        return None;
    }
    let q = s.cross(edge1);
    let weight_c = direction.dot(q) * inverse;
    if weight_c < -1e-12 || weight_b + weight_c > 1.0 + 1e-12 {
        return None;
    }
    let distance = edge2.dot(q) * inverse;
    if !distance.is_finite() || distance < -1e-12 {
        return None;
    }
    Some((distance, weight_b, weight_c))
}

fn refine_hit(
    surface: &Surface,
    origin: Point3,
    direction: Vec3,
    seed_u: f64,
    seed_v: f64,
    seed_distance: f64,
    fallback_normal: Vec3,
) -> Option<RaySurfaceHit> {
    let mut u = seed_u;
    let mut v = seed_v;
    let mut distance = seed_distance;
    for _ in 0..NEWTON_ITERATIONS {
        let partials = surface_derivatives(surface, u, v).ok()?;
        let target = origin + direction * distance;
        let residual = target - partials.point;
        let scale = 1.0 + partials.point.to_vec3().length() + distance.abs();
        if residual.length() <= 1e-13 * scale {
            break;
        }
        let jacobian = [
            [partials.du.x, partials.dv.x, -direction.x],
            [partials.du.y, partials.dv.y, -direction.y],
            [partials.du.z, partials.dv.z, -direction.z],
        ];
        let delta = solve3(jacobian, residual.to_array())?;
        u += delta[0];
        v += delta[1];
        distance += delta[2];
        if !u.is_finite() || !v.is_finite() || !distance.is_finite() {
            return None;
        }
    }
    let (u, v) = normalize_parameters(surface, u, v);
    let point = evaluate_surface(surface, u, v).ok()?;
    let distance = (point - origin).dot(direction);
    if !distance.is_finite() {
        return None;
    }
    let scale = 1.0 + point.to_vec3().length() + distance.abs();
    let perpendicular = (point - (origin + direction * distance)).length();
    if perpendicular > 1e-9 * scale {
        return None;
    }
    if distance < -1e-9 * scale {
        return None;
    }
    let distance = distance.max(0.0);
    let normal = surface_normal(surface, u, v)
        .ok()
        .flatten()
        .unwrap_or(fallback_normal);
    make_hit(point, distance, u, v, normal, false)
}

/// 3×3 线性方程组 `matrix * x = rhs`（列主元高斯消元）。
fn solve3(matrix: [[f64; 3]; 3], rhs: [f64; 3]) -> Option<[f64; 3]> {
    let mut matrix = matrix;
    let mut rhs = rhs;
    let scale = matrix
        .iter()
        .flat_map(|row| row.iter())
        .fold(0.0f64, |current, value| current.max(value.abs()));
    if !scale.is_finite() || scale == 0.0 {
        return None;
    }
    for column in 0..3 {
        let mut pivot = column;
        for row in column + 1..3 {
            if matrix[row][column].abs() > matrix[pivot][column].abs() {
                pivot = row;
            }
        }
        if matrix[pivot][column].abs() <= 1e-14 * scale {
            return None;
        }
        if pivot != column {
            matrix.swap(pivot, column);
            rhs.swap(pivot, column);
        }
        for row in column + 1..3 {
            let factor = matrix[row][column] / matrix[column][column];
            for index in column..3 {
                matrix[row][index] -= factor * matrix[column][index];
            }
            rhs[row] -= factor * rhs[column];
        }
    }
    let mut solution = [0.0f64; 3];
    for row in (0..3).rev() {
        let mut sum = rhs[row];
        for column in row + 1..3 {
            sum -= matrix[row][column] * solution[column];
        }
        solution[row] = sum / matrix[row][row];
        if !solution[row].is_finite() {
            return None;
        }
    }
    Some(solution)
}
