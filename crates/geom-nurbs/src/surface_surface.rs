//! 曲面-曲面求交（M4.3 解析闭式 + M5.0 一般曲面数值）。
//!
//! # 范围
//!
//! 解析闭式对（下表）走精确公式；其余所有组合（NURBS/NURBS、NURBS/解析、
//! 旋转/拉伸、以及未列出的解析对如 cylinder-sphere）走
//! 内部模块 `ss_numeric` 的 Bezier patch + BVH + 种子 +
//! marching + Newton 投影数值内核，结果 `approximate=true`、`analytic=None`：
//!
//! | 组合 | 结果 | 是否闭式 |
//! |---|---|---|
//! | plane-plane | 直线 / 平行（无交）/ 重合 warning | 闭式 |
//! | plane-cylinder | 圆（平面⊥轴）/ 椭圆（斜截）/ 两条母线（平行轴）/ 一条切线 | 闭式 |
//! | plane-cone | 圆/椭圆（闭式采样）；过顶点 → 两条母线；双曲线/抛物线 → 截断 warning | 采样 |
//! | plane-sphere | 圆（含大圆）/ 相切点 warning | 闭式 |
//! | plane-torus | 用 v 的闭式解按 u 追踪（0/1/2 支） | 采样 |
//! | sphere-sphere | 圆 / 相切点 / 同心 warning | 闭式 |
//! | cylinder-cylinder 同轴 | 异半径无交；同半径 → 重合 warning | 闭式 |
//! | cylinder-cylinder 平行异轴 | 0/1/2 条母线直线（相切 1 条） | 闭式 |
//! | cylinder-cylinder 相交轴 | 二次方程闭式解 v(u) + 分支追踪，`approximate=true` | 采样 |
//! | 其它（含 NURBS/旋转/拉伸） | patch 对 + 种子 + marching + Newton（M5.0） | 数值 |
//!
//! # 输出
//!
//! 每条 [`IntersectionCurve`] 是参数化点列（[`SsSample`]），每个采样点同时带
//! 两张曲面上的 `(u1, v1)` / `(u2, v2)`；坐标系约定与
//! [`crate::evaluate_surface`] 完全一致：
//!
//! - plane：`p = origin + x_axis·u + (normal × x_axis)·v`；
//! - cylinder/cone/torus：`x`/`y` 为轴正交化后的径向基，`v` 为轴向参数
//!   （torus 的 `v` 为管截面参数）；
//! - sphere：OpenNURBS 约定的世界 Z 经纬度参数化；
//! - revolution/extrusion：与 [`crate::evaluate_surface`] 的域映射一致；
//! - NURBS：de Boor 张量积参数化（u/v 直接是结点参数）。
//!
//! `max_distance` 是同一采样点在两张曲面上求值后的最大距离，解析/数值曲线都
//! 必须在容差内（默认 `1e-8`）。`tangent_error` 是离散切向相对两张曲面切平面
//! 的最大偏差（`|t̂·n|`），`surface_normal_angle` 是两张曲面法向夹角的最小值——
//! 接近 0 表示两曲面沿交线相切，会追加 `tangential` warning，但**不伪造**曲线。
//!
//! # 约定与限制
//!
//! - 解析闭曲线 `closed=true`，点列**不重复首点**（长度包含闭合弦）；数值
//!   marching 得到的闭曲线保留“末点 = 首点”的重复采样，便于上层直接验证
//!   首尾一致（长度中该段长度为 0）。
//! - 解析直线是无界的，`bounded=false`，点列给出直线上一段代表（起点 + 单位
//!   方向），长度字段只对有限曲线有意义。
//! - 无界分支（如 plane-cone 的双曲线/抛物线、无界拉伸与平面的交线）按
//!   [`SsOptions::max_extent`] / 数值窗口截断，`bounded=false` 并给
//!   `unbounded` warning；不伪造有限闭曲线。
//! - 数值求交的相切/重合/法向平行只给 `tangent` / `tangential` / `coincident`
//!   warning，不生成伪点；退化步长/预算超限同样 warning + 空结果或提前终止。
//! - 不处理裁剪（面域）：本 API 给的是**无限曲面**（或 NURBS 自然参数域）的
//!   交线，裁剪由调用方做。
//! - 性能：典型单对（< 16 个 Bezier patch）在 release 下单次 < 100 ms，见
//!   `docs/m5.0-ss-nurbs.md`。

use std::f64::consts::TAU;

use geom_core::math::{Point3, Vec3};
use geom_core::surface::{
    ConeSurface, CylinderSurface, PlaneSurface, SphereSurface, Surface, TorusSurface,
};

use crate::ss_numeric::{intersect_numeric, NumericSample};
use crate::surface::{evaluate_surface, surface_derivatives, surface_domain, validate_surface};

/// 判定两方向平行的正弦阈值（相对量，不做尺度缩放）。
const PARALLEL_EPS: f64 = 1e-12;
/// 判定平面基/轴向退化的阈值。
const DEGENERATE_EPS: f64 = 1e-12;

/* ───────────────────────── 公开类型 ───────────────────────── */

/// 曲面-曲面求交选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SsOptions {
    /// 采样点必须同时落在两张曲面上的最大距离（模型单位）。
    pub tolerance: f64,
    /// 闭曲线/椭圆/圆环每条曲线的采样点数（同时是分支追踪的 u 采样数）。
    pub closed_samples: usize,
    /// 分支追踪时判定“跳变”的倍数（相邻采样距离 / 中位步长），超过即拆段。
    pub branch_jump_factor: f64,
    /// 无界圆锥曲线（双曲线/抛物线）的截断参数上界。
    pub max_extent: f64,
    /// 采样点去重的空间容差。
    pub duplicate_tolerance: f64,
    /// 曲面沿交线相切的法向夹角阈值（弧度），低于它追加 `tangential` warning。
    pub tangent_tolerance: f64,
    /// 数值 Newton/LM 的最大迭代次数（M5.0 一般曲面求交）。
    pub max_iterations: usize,
    /// 每张曲面 Bezier/参数 patch 数上限（M5.0；防止参数网格爆炸）。
    pub max_patches: usize,
    /// marching 的 3D 步长（模型单位）；`0` 表示按场景尺度自动取。
    pub step_size: f64,
    /// 数值交线拼接/去重的空间容差（M5.0）。
    pub dedupe: f64,
}

impl Default for SsOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-8,
            closed_samples: 256,
            branch_jump_factor: 24.0,
            max_extent: 1e4,
            duplicate_tolerance: 1e-9,
            tangent_tolerance: 1e-6,
            max_iterations: 48,
            max_patches: 1024,
            step_size: 0.0,
            dedupe: 1e-7,
        }
    }
}

/// 交线类型。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SsCurveKind {
    /// 直线（无界）。
    Line,
    /// 圆。
    Circle,
    /// 椭圆。
    Ellipse,
    /// 其它圆锥曲线（椭圆以外的采样表示，可能开链/截断）。
    Conic,
    /// 只能用参数采样表示的曲线。
    Sampled,
}

impl SsCurveKind {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Line => "line",
            Self::Circle => "circle",
            Self::Ellipse => "ellipse",
            Self::Conic => "conic",
            Self::Sampled => "sampled",
        }
    }
}

/// 可用闭式几何描述的交线（可选）。
///
/// `approximate=false` 时若该字段为 `Some`，表示曲线几何由它精确给出；
/// 否则曲线只有采样点列（`points`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SsAnalytic {
    /// 无限直线。
    Line { origin: Point3, direction: Vec3 },
    /// 圆。
    Circle {
        center: Point3,
        normal: Vec3,
        radius: f64,
    },
    /// 椭圆（`major_direction` 为长轴方向，`normal` 为所在平面法向）。
    Ellipse {
        center: Point3,
        normal: Vec3,
        major_direction: Vec3,
        major_radius: f64,
        minor_radius: f64,
    },
}

/// 一个交线采样点：3D 点 + 两张曲面上的参数。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SsSample {
    /// 点（取第一张曲面上的求值点）。
    pub point: Point3,
    /// 第一张曲面上的 `u`。
    pub u1: f64,
    /// 第一张曲面上的 `v`。
    pub v1: f64,
    /// 第二张曲面上的 `u`。
    pub u2: f64,
    /// 第二张曲面上的 `v`。
    pub v2: f64,
    /// `|S1(u1,v1) - S2(u2,v2)|`。
    pub distance: f64,
}

/// 一条交线。
#[derive(Clone, Debug, PartialEq)]
pub struct IntersectionCurve {
    /// 曲线类型。
    pub kind: SsCurveKind,
    /// 采样点列；闭曲线不重复首点。
    pub points: Vec<SsSample>,
    /// 是否闭环。
    pub closed: bool,
    /// 是否有界（无界直线的采样点只是代表段）。
    pub bounded: bool,
    /// 几何是否只有采样表示（没有闭式描述）。
    pub approximate: bool,
    /// 可选的闭式几何。
    pub analytic: Option<SsAnalytic>,
    /// 折线长度；闭合弦计入（无界直线无意义）。
    pub length: f64,
    /// 所有采样点 `|S1-S2|` 的最大值。
    pub max_distance: f64,
    /// 离散切向相对两张曲面切平面的最大偏差 `max |t̂·n|`。
    pub tangent_error: f64,
    /// 两张曲面法向夹角的最小值（弧度）；接近 0 表示相切。
    pub surface_normal_angle: f64,
}

impl IntersectionCurve {
    /// 第一张曲面上的 2D `(u, v)` 点列。
    pub fn uv_on_first(&self) -> Vec<[f64; 2]> {
        self.points
            .iter()
            .map(|sample| [sample.u1, sample.v1])
            .collect()
    }

    /// 第二张曲面上的 2D `(u, v)` 点列。
    pub fn uv_on_second(&self) -> Vec<[f64; 2]> {
        self.points
            .iter()
            .map(|sample| [sample.u2, sample.v2])
            .collect()
    }

    /// 3D 点列。
    pub fn point_list(&self) -> Vec<Point3> {
        self.points.iter().map(|sample| sample.point).collect()
    }
}

/// 曲面-曲面求交结果。
#[derive(Clone, Debug, PartialEq)]
pub struct SsResult {
    /// 交线（可能为空）。
    pub curves: Vec<IntersectionCurve>,
    /// 可读 warning（前缀稳定：`unsupported` / `invalid-options` /
    /// `invalid-surface` / `coincident` / `parallel` / `tangent` / `tangential` /
    /// `unbounded` / `truncated` / `degenerate` / `budget` / `no-intersection` /
    /// `approximate` / `precision`）。
    pub warnings: Vec<String>,
    /// 该曲面类型组合是否属于第一阶段支持矩阵。
    pub supported: bool,
}

impl SsResult {
    fn unsupported(reason: impl Into<String>) -> Self {
        Self {
            curves: Vec::new(),
            warnings: vec![reason.into()],
            supported: false,
        }
    }
}

/* ───────────────────────── 公开入口 ───────────────────────── */

/// 该曲面组合是否支持 S-S 求交（与输入几何是否合法无关）。
///
/// M5.0 起所有 [`Surface`] 变体组合都支持：解析闭式对走精确路径，其余走数值
/// 内核；几何非法由 [`intersect_surface_surface`] 返回 `invalid-surface`。
pub fn supports_surface_surface(_first: &Surface, _second: &Surface) -> bool {
    true
}

/// 是否属于 M4.3 的解析闭式/闭式采样矩阵。
fn is_analytic_pair(first: &Surface, second: &Surface) -> bool {
    use Surface::*;
    matches!(
        (first, second),
        (Plane(_), Plane(_))
            | (Plane(_), Cylinder(_))
            | (Cylinder(_), Plane(_))
            | (Plane(_), Cone(_))
            | (Cone(_), Plane(_))
            | (Plane(_), Sphere(_))
            | (Sphere(_), Plane(_))
            | (Plane(_), Torus(_))
            | (Torus(_), Plane(_))
            | (Sphere(_), Sphere(_))
            | (Cylinder(_), Cylinder(_))
    )
}

/// 选项合法性校验。非法选项显式 `invalid-options`，不静默夹取。
fn validate_options(options: &SsOptions) -> Result<(), String> {
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(format!(
            "tolerance 必须是有限正数，实际 {}",
            options.tolerance
        ));
    }
    if options.closed_samples < 3 {
        return Err(format!(
            "closed_samples 必须 >= 3，实际 {}",
            options.closed_samples
        ));
    }
    if !options.branch_jump_factor.is_finite() || options.branch_jump_factor < 1.0 {
        return Err(format!(
            "branch_jump_factor 必须是 >= 1 的有限数，实际 {}",
            options.branch_jump_factor
        ));
    }
    if !options.max_extent.is_finite() || options.max_extent <= 0.0 {
        return Err(format!(
            "max_extent 必须是有限正数，实际 {}",
            options.max_extent
        ));
    }
    if !options.duplicate_tolerance.is_finite() || options.duplicate_tolerance <= 0.0 {
        return Err(format!(
            "duplicate_tolerance 必须是有限正数，实际 {}",
            options.duplicate_tolerance
        ));
    }
    if !options.tangent_tolerance.is_finite() || options.tangent_tolerance < 0.0 {
        return Err(format!(
            "tangent_tolerance 必须是有限非负数，实际 {}",
            options.tangent_tolerance
        ));
    }
    if options.max_iterations == 0 || options.max_iterations > 4096 {
        return Err(format!(
            "max_iterations 必须在 1..=4096 内，实际 {}",
            options.max_iterations
        ));
    }
    if options.max_patches == 0 || options.max_patches > 1_000_000 {
        return Err(format!(
            "max_patches 必须在 1..=1000000 内，实际 {}",
            options.max_patches
        ));
    }
    if !options.step_size.is_finite() || options.step_size < 0.0 {
        return Err(format!(
            "step_size 必须是有限非负数（0 = 自动），实际 {}",
            options.step_size
        ));
    }
    if !options.dedupe.is_finite() || options.dedupe <= 0.0 {
        return Err(format!("dedupe 必须是有限正数，实际 {}", options.dedupe));
    }
    Ok(())
}

/// 求两张曲面的交线（解析闭式优先，其余走 M5.0 数值内核）。
///
/// 非法选项/几何返回 `supported=false` + `invalid-options` / `invalid-surface`
/// warning，不报错、不伪造：上层（例如 OCCT 回退）可据此决定下一步。
pub fn intersect_surface_surface(
    first: &Surface,
    second: &Surface,
    options: &SsOptions,
) -> SsResult {
    if let Err(reason) = validate_options(options) {
        return SsResult::unsupported(format!("invalid-options: {reason}"));
    }
    for surface in [first, second] {
        if let Err(reason) = check_surface(surface) {
            return SsResult::unsupported(format!(
                "invalid-surface: {} 几何非法：{reason}",
                surface.kind()
            ));
        }
    }

    let output = if is_analytic_pair(first, second) {
        let mut output = SsOutput::default();
        match (first, second) {
            (Surface::Plane(a), Surface::Plane(b)) => plane_plane(a, b, options, &mut output),
            (Surface::Plane(a), Surface::Cylinder(b)) => plane_cylinder(a, b, options, &mut output),
            (Surface::Cylinder(a), Surface::Plane(b)) => plane_cylinder(b, a, options, &mut output),
            (Surface::Plane(a), Surface::Sphere(b)) => plane_sphere(a, b, options, &mut output),
            (Surface::Sphere(a), Surface::Plane(b)) => plane_sphere(b, a, options, &mut output),
            (Surface::Plane(a), Surface::Cone(b)) => plane_cone(a, b, options, &mut output),
            (Surface::Cone(a), Surface::Plane(b)) => plane_cone(b, a, options, &mut output),
            (Surface::Plane(a), Surface::Torus(b)) => plane_torus(a, b, options, &mut output),
            (Surface::Torus(a), Surface::Plane(b)) => plane_torus(b, a, options, &mut output),
            (Surface::Sphere(a), Surface::Sphere(b)) => sphere_sphere(a, b, options, &mut output),
            (Surface::Cylinder(a), Surface::Cylinder(b)) => {
                cylinder_cylinder(a, b, options, &mut output)
            }
            _ => {
                // is_analytic_pair 已覆盖全部分支。
                return SsResult::unsupported("unsupported: 内部派发失败（不应发生）");
            }
        }
        output
    } else {
        numeric_output(first, second, options)
    };
    // 数值内核在无法建立参数窗口/patch 分解失败时给 `unsupported:` /
    // `invalid-surface:`；这些属于“不支持/几何非法”，保持 supported=false，
    // 与解析路径的语义一致（上层可据此回退）。
    if let Some(reason) = output.warnings.iter().find(|warning| {
        warning.starts_with("unsupported") || warning.starts_with("invalid-surface")
    }) {
        return SsResult::unsupported(reason.clone());
    }
    finalize(first, second, options, output)
}

/// M5.0 数值内核结果 → 内部原始曲线（显式采样点，收尾阶段不再反解参数）。
fn numeric_output(first: &Surface, second: &Surface, options: &SsOptions) -> SsOutput {
    let result = intersect_numeric(first, second, options);
    let mut output = SsOutput {
        curves: Vec::new(),
        warnings: result.warnings,
    };
    for curve in result.curves {
        output.push(RawCurve {
            kind: SsCurveKind::Sampled,
            points: curve.samples.iter().map(|sample| sample.point).collect(),
            closed: curve.closed,
            bounded: curve.bounded,
            approximate: true,
            analytic: None,
            explicit: Some(curve.samples),
        });
    }
    output
}

/* ───────────────────────── 内部：结果累积与收尾 ───────────────────────── */

/// 生成阶段的一条原始曲线（只有几何，参数在 [`finalize`] 统一求）。
#[derive(Clone, Debug)]
struct RawCurve {
    kind: SsCurveKind,
    points: Vec<Point3>,
    closed: bool,
    bounded: bool,
    approximate: bool,
    analytic: Option<SsAnalytic>,
    /// M5.0 数值交线：已带两张曲面参数与残差的显式采样点。
    ///
    /// 有值时收尾阶段不再做参数反解（NURBS/旋转/拉伸没有全局闭式反解），
    /// 只做精度复核、拼接与统计。
    explicit: Option<Vec<NumericSample>>,
}

impl RawCurve {
    fn line(origin: Point3, direction: Vec3) -> Self {
        let direction = direction.normalized().unwrap_or(Vec3::X);
        Self {
            kind: SsCurveKind::Line,
            points: vec![origin, origin + direction],
            closed: false,
            bounded: false,
            approximate: false,
            analytic: Some(SsAnalytic::Line { origin, direction }),
            explicit: None,
        }
    }

    fn circle(center: Point3, normal: Vec3, x_axis: Vec3, radius: f64, samples: usize) -> Self {
        let points = circle_points(center, normal, x_axis, radius, samples);
        Self {
            kind: SsCurveKind::Circle,
            points,
            closed: true,
            bounded: true,
            approximate: false,
            analytic: Some(SsAnalytic::Circle {
                center,
                normal,
                radius,
            }),
            explicit: None,
        }
    }

    fn sampled(kind: SsCurveKind, points: Vec<Point3>, closed: bool, approximate: bool) -> Self {
        Self {
            kind,
            points,
            closed,
            bounded: closed,
            approximate,
            analytic: None,
            explicit: None,
        }
    }
}

#[derive(Default)]
struct SsOutput {
    curves: Vec<RawCurve>,
    warnings: Vec<String>,
}

impl SsOutput {
    fn warn(&mut self, warning: impl Into<String>) {
        self.warnings.push(warning.into());
    }

    fn push(&mut self, curve: RawCurve) {
        self.curves.push(curve);
    }
}

fn finalize(first: &Surface, second: &Surface, options: &SsOptions, output: SsOutput) -> SsResult {
    let mut curves = Vec::with_capacity(output.curves.len());
    let mut warnings = output.warnings;
    for raw in output.curves {
        let (curve, curve_warnings) = build_curve(first, second, options, raw);
        warnings.extend(curve_warnings);
        if let Some(curve) = curve {
            curves.push(curve);
        }
    }
    // warning 去重（保序）：分支追踪对每条曲线都会追加同一条 approximate。
    let mut unique: Vec<String> = Vec::with_capacity(warnings.len());
    for warning in warnings {
        if !unique.contains(&warning) {
            unique.push(warning);
        }
    }
    SsResult {
        curves,
        warnings: unique,
        supported: true,
    }
}

fn build_curve(
    first: &Surface,
    second: &Surface,
    options: &SsOptions,
    mut raw: RawCurve,
) -> (Option<IntersectionCurve>, Vec<String>) {
    if let Some(explicit) = raw.explicit.take() {
        return build_explicit_curve(first, second, options, raw, explicit);
    }
    build_analytic_curve(first, second, options, raw)
}

/// 解析/分支追踪曲线收尾：3D 点 → 两曲面参数（闭式反解）→ 精度复核。
fn build_analytic_curve(
    first: &Surface,
    second: &Surface,
    options: &SsOptions,
    mut raw: RawCurve,
) -> (Option<IntersectionCurve>, Vec<String>) {
    let mut warnings = Vec::new();
    // 1) 连续重复点去重（闭曲线首尾若重复则去掉尾点）。
    raw.points = dedupe_points(&raw.points, options.duplicate_tolerance);
    if raw.closed
        && raw.points.len() >= 2
        && raw.points[0].distance_to(*raw.points.last().unwrap()) <= options.duplicate_tolerance
    {
        raw.points.pop();
    }
    if raw.points.len() < 2 {
        warnings.push("precision: 采样点不足 2 个，已丢弃该交线（不伪造）".to_string());
        return (None, warnings);
    }

    // 2) 求两曲面参数、求值并检查精度。
    let mut samples = Vec::with_capacity(raw.points.len());
    let mut skipped = 0usize;
    for point in &raw.points {
        let Some((u1, v1)) = inverse_parameters(first, *point) else {
            skipped += 1;
            continue;
        };
        let Some((u2, v2)) = inverse_parameters(second, *point) else {
            skipped += 1;
            continue;
        };
        let (Ok(point1), Ok(point2)) = (
            evaluate_surface(first, u1, v1),
            evaluate_surface(second, u2, v2),
        ) else {
            skipped += 1;
            continue;
        };
        let distance = point1.distance_to(point2);
        if distance > options.tolerance * 10.0 {
            skipped += 1;
            continue;
        }
        samples.push(SsSample {
            point: point1,
            u1,
            v1,
            u2,
            v2,
            distance,
        });
    }
    if skipped > 0 {
        warnings.push(format!(
            "precision: {skipped} 个采样点的 |S1-S2| 超过容差 {}，已忽略",
            options.tolerance * 10.0
        ));
    }
    if samples.len() < 2 {
        warnings.push("precision: 有效采样点不足 2 个，已丢弃该交线（不伪造）".to_string());
        return (None, warnings);
    }
    let closed = raw.closed && samples.len() >= 3;
    let (curve, curve_warnings) = finish_curve(
        first,
        second,
        options,
        raw.kind,
        samples,
        closed,
        raw.bounded,
        raw.approximate,
        raw.analytic,
        false,
    );
    warnings.extend(curve_warnings);
    (curve, warnings)
}

/// M5.0 数值曲线收尾：显式采样点已带参数与残差，只做严格复核与统计。
fn build_explicit_curve(
    first: &Surface,
    second: &Surface,
    options: &SsOptions,
    raw: RawCurve,
    explicit: Vec<NumericSample>,
) -> (Option<IntersectionCurve>, Vec<String>) {
    let mut warnings = Vec::new();
    let dedupe = options.dedupe.max(options.duplicate_tolerance).max(1e-15);
    let mut chosen: Vec<NumericSample> = Vec::with_capacity(explicit.len());
    for sample in explicit {
        if !sample.point.is_finite()
            || !sample.u1.is_finite()
            || !sample.v1.is_finite()
            || !sample.u2.is_finite()
            || !sample.v2.is_finite()
        {
            continue;
        }
        if chosen
            .last()
            .map_or(true, |last| last.point.distance_to(sample.point) > dedupe)
        {
            chosen.push(sample);
        }
    }
    let mut samples: Vec<SsSample> = Vec::with_capacity(chosen.len());
    let mut skipped = 0usize;
    for sample in chosen {
        let (Ok(point1), Ok(point2)) = (
            evaluate_surface(first, sample.u1, sample.v1),
            evaluate_surface(second, sample.u2, sample.v2),
        ) else {
            skipped += 1;
            continue;
        };
        let distance = point1.distance_to(point2);
        if !distance.is_finite() || distance > options.tolerance {
            skipped += 1;
            continue;
        }
        samples.push(SsSample {
            point: point1,
            u1: sample.u1,
            v1: sample.v1,
            u2: sample.u2,
            v2: sample.v2,
            distance,
        });
    }
    if skipped > 0 {
        warnings.push(format!(
            "precision: {skipped} 个数值采样点的 |S1-S2| 超过容差 {}，已忽略",
            options.tolerance
        ));
    }
    // 闭环：末端精确吸附到首点（数值闭环保留重复首点，首尾一致）。
    let closed = raw.closed && samples.len() >= 3;
    if closed {
        let snapped = samples[0];
        let last_index = samples.len() - 1;
        samples[last_index] = snapped;
    }
    if samples.len() < 2 || (closed && samples.len() < 3) {
        warnings.push("precision: 有效采样点不足 2 个，已丢弃该交线（不伪造）".to_string());
        return (None, warnings);
    }
    let (curve, curve_warnings) = finish_curve(
        first,
        second,
        options,
        raw.kind,
        samples,
        closed,
        raw.bounded,
        true,
        None,
        true,
    );
    warnings.extend(curve_warnings);
    (curve, warnings)
}

/// 统一统计：切向误差/法向夹角/长度/相切 warning/近似 warning。
#[allow(clippy::too_many_arguments)]
fn finish_curve(
    first: &Surface,
    second: &Surface,
    options: &SsOptions,
    kind: SsCurveKind,
    samples: Vec<SsSample>,
    closed: bool,
    bounded: bool,
    approximate: bool,
    analytic: Option<SsAnalytic>,
    numeric: bool,
) -> (Option<IntersectionCurve>, Vec<String>) {
    let mut warnings = Vec::new();
    let count = samples.len();
    let mut max_distance = 0.0_f64;
    for sample in &samples {
        max_distance = max_distance.max(sample.distance);
    }
    // 1) 切向误差 + 法向夹角（相切检测）。
    let mut tangent_error = 0.0_f64;
    let mut min_normal_angle = std::f64::consts::FRAC_PI_2;
    for index in 0..count {
        let previous = if index == 0 {
            if closed {
                count - 1
            } else {
                0
            }
        } else {
            index - 1
        };
        let next = if index + 1 == count {
            if closed {
                0
            } else {
                count - 1
            }
        } else {
            index + 1
        };
        if previous == next {
            continue;
        }
        let tangent = samples[next].point - samples[previous].point;
        let Some(tangent) = tangent.normalized() else {
            continue;
        };
        let sample = &samples[index];
        let Ok(first_partials) = surface_derivatives(first, sample.u1, sample.v1) else {
            continue;
        };
        let Ok(second_partials) = surface_derivatives(second, sample.u2, sample.v2) else {
            continue;
        };
        let Some(normal1) = first_partials.du.cross(first_partials.dv).normalized() else {
            continue;
        };
        let Some(normal2) = second_partials.du.cross(second_partials.dv).normalized() else {
            continue;
        };
        tangent_error = tangent_error
            .max(tangent.dot(normal1).abs())
            .max(tangent.dot(normal2).abs());
        let angle = normal1.dot(normal2).clamp(-1.0, 1.0).acos();
        min_normal_angle = min_normal_angle.min(angle);
    }
    // 2) 长度（闭曲线含闭合弦）。
    let mut length = 0.0_f64;
    for window in samples.windows(2) {
        length += window[0].point.distance_to(window[1].point);
    }
    if closed {
        length += samples[0]
            .point
            .distance_to(samples[samples.len() - 1].point);
    }

    if min_normal_angle <= options.tangent_tolerance {
        warnings.push(format!(
            "tangential: 两张曲面沿交线相切（最小法向夹角 {min_normal_angle:.3e} rad），交线退化，请勿据此做布尔"
        ));
    }
    if approximate && !numeric {
        warnings.push(
            "approximate: 交线拓扑由参数采样/分支追踪得到（采样点仍满足精度容差）".to_string(),
        );
    }

    (
        Some(IntersectionCurve {
            kind,
            points: samples,
            closed,
            bounded,
            approximate,
            analytic,
            length,
            max_distance,
            tangent_error,
            surface_normal_angle: min_normal_angle,
        }),
        warnings,
    )
}

fn dedupe_points(points: &[Point3], tolerance: f64) -> Vec<Point3> {
    let tolerance = tolerance.max(1e-15);
    let mut result: Vec<Point3> = Vec::with_capacity(points.len());
    for point in points {
        if !point.is_finite() {
            continue;
        }
        if result
            .last()
            .map_or(true, |last| last.distance_to(*point) > tolerance)
        {
            result.push(*point);
        }
    }
    result
}

/* ───────────────────────── 内部：曲面帧与参数反解 ───────────────────────── */

#[derive(Clone, Copy, Debug)]
struct PlaneFrame {
    origin: Point3,
    normal: Vec3,
    x: Vec3,
}

fn plane_frame(plane: &PlaneSurface) -> Option<PlaneFrame> {
    let normal = plane.normal.normalized()?;
    let raw_x = plane.x_axis;
    let x = (raw_x - normal * normal.dot(raw_x)).normalized()?;
    Some(PlaneFrame {
        origin: plane.origin,
        normal,
        x,
    })
}

#[derive(Clone, Copy, Debug)]
struct AxisFrame {
    origin: Point3,
    axis: Vec3,
    x: Vec3,
    y: Vec3,
}

fn axis_frame(origin: Point3, axis: Vec3, x_axis: Vec3) -> Option<AxisFrame> {
    let axis = axis.normalized()?;
    let x = (x_axis - axis * axis.dot(x_axis)).normalized()?;
    let y = axis.cross(x);
    Some(AxisFrame { origin, axis, x, y })
}

fn check_surface(surface: &Surface) -> Result<(), String> {
    match surface {
        Surface::Plane(plane) => {
            if !plane.origin.is_finite() {
                return Err("origin 不是有限点".to_string());
            }
            if !plane.normal.is_finite() || plane.normal.length() <= DEGENERATE_EPS {
                return Err("normal 是零向量或非有限值".to_string());
            }
            if !plane.x_axis.is_finite() || plane.x_axis.length() <= DEGENERATE_EPS {
                return Err("xAxis 是零向量或非有限值".to_string());
            }
            let normal = plane.normal.normalized().unwrap();
            let x = plane.x_axis.normalized().unwrap();
            if normal.dot(x).abs() > 1e-6 {
                return Err("xAxis 与 normal 不垂直（解析参数化要求正交基）".to_string());
            }
            Ok(())
        }
        Surface::Cylinder(cylinder) => {
            if !cylinder.origin.is_finite() {
                return Err("origin 不是有限点".to_string());
            }
            if !finite_positive(cylinder.radius) {
                return Err("radius 必须是有限正数".to_string());
            }
            check_axis_basis(cylinder.axis, cylinder.x_axis)
        }
        Surface::Cone(cone) => {
            if !cone.apex.is_finite() {
                return Err("apex 不是有限点".to_string());
            }
            let half_angle = cone.half_angle;
            if !half_angle.is_finite()
                || half_angle <= 0.0
                || half_angle >= std::f64::consts::FRAC_PI_2
            {
                return Err("halfAngle 必须在 (0, π/2) 内".to_string());
            }
            check_axis_basis(cone.axis, cone.x_axis)
        }
        Surface::Sphere(sphere) => {
            if !sphere.center.is_finite() {
                return Err("center 不是有限点".to_string());
            }
            if !finite_positive(sphere.radius) {
                return Err("radius 必须是有限正数".to_string());
            }
            Ok(())
        }
        Surface::Torus(torus) => {
            if !torus.center.is_finite() {
                return Err("center 不是有限点".to_string());
            }
            if !finite_positive(torus.major_radius) || !finite_positive(torus.minor_radius) {
                return Err("majorRadius/minorRadius 必须是有限正数".to_string());
            }
            check_axis_basis(torus.axis, torus.x_axis)
        }
        Surface::Nurbs(_) | Surface::Revolution(_) | Surface::Extrusion(_) => {
            check_general_surface(surface)
        }
    }
}

/// M5.0 一般曲面（NURBS/旋转/拉伸）的结构与可求值性校验。
///
/// 只拒绝“根本无法求值”的几何（缺域、权重非法、轴/方向为零等）；零法向的
/// 退化 patch 留给数值内核给 `degenerate` warning，不在这里报 invalid-surface。
fn check_general_surface(surface: &Surface) -> Result<(), String> {
    let (u, v) =
        surface_domain(surface).ok_or_else(|| "缺少自然参数域（结点/轮廓域不足）".to_string())?;
    let probe = |range: [f64; 2]| -> f64 {
        if range[0].is_finite() && range[1].is_finite() && range[1] > range[0] {
            0.5 * (range[0] + range[1])
        } else {
            0.0
        }
    };
    let (u, v) = (probe(u), probe(v));
    // 批量入口：NURBS 控制网/权重完整校验一次，避免把非法曲面带进数值迭代。
    validate_surface(surface).map_err(|error| format!("曲面校验失败：{error}"))?;
    evaluate_surface(surface, u, v).map_err(|error| format!("曲面求值失败：{error}"))?;
    surface_derivatives(surface, u, v).map_err(|error| format!("曲面偏导求值失败：{error}"))?;
    match surface {
        Surface::Nurbs(nurbs) => {
            for (name, knots) in [("u", &nurbs.knots_u), ("v", &nurbs.knots_v)] {
                if knots.len() < 2 || knots.iter().any(|value| !value.is_finite()) {
                    return Err(format!("NURBS 结点向量 {name} 含非有限值"));
                }
                if knots.windows(2).any(|window| window[1] < window[0]) {
                    return Err(format!("NURBS 结点向量 {name} 不是非降序"));
                }
            }
            Ok(())
        }
        Surface::Revolution(revolution) => {
            if !revolution.axis_origin.is_finite() {
                return Err("旋转轴 origin 不是有限点".to_string());
            }
            if !revolution.axis_direction.is_finite()
                || revolution.axis_direction.length() <= DEGENERATE_EPS
            {
                return Err("旋转轴方向是零向量或非有限值".to_string());
            }
            Ok(())
        }
        Surface::Extrusion(extrusion) => {
            if !extrusion.vector.is_finite() || extrusion.vector.length() <= DEGENERATE_EPS {
                return Err("拉伸方向是零向量或非有限值".to_string());
            }
            Ok(())
        }
        // NURBS 的结构/权重校验已在入口用 `validate_surface` 做完整扫描，
        // 单点求值只做局部检查（P2：避免把整网格校验带进数值迭代）。
        _ => Ok(()),
    }
}

fn finite_positive(value: f64) -> bool {
    value.is_finite() && value > 0.0
}

fn check_axis_basis(axis: Vec3, x_axis: Vec3) -> Result<(), String> {
    if !axis.is_finite() || axis.length() <= DEGENERATE_EPS {
        return Err("axis 是零向量或非有限值".to_string());
    }
    if !x_axis.is_finite() || x_axis.length() <= DEGENERATE_EPS {
        return Err("xAxis 是零向量或非有限值".to_string());
    }
    let a = axis.normalized().unwrap();
    let x = x_axis.normalized().unwrap();
    if a.dot(x).abs() > 1e-6 {
        return Err("xAxis 与 axis 不垂直（解析参数化要求正交基）".to_string());
    }
    Ok(())
}

/// 3D 点 → 曲面参数 `(u, v)`，与 [`crate::evaluate_surface`] 的参数化一致。
///
/// 返回 `None` 表示该点无法用该参数化表示（参数退化，如圆锥顶点）。
fn inverse_parameters(surface: &Surface, point: Point3) -> Option<(f64, f64)> {
    match surface {
        Surface::Plane(plane) => {
            let x = plane.x_axis;
            let y = plane.normal.cross(plane.x_axis);
            let local = point - plane.origin;
            let gxx = x.dot(x);
            let gxy = x.dot(y);
            let gyy = y.dot(y);
            let determinant = gxx * gyy - gxy * gxy;
            if determinant.abs() <= 1e-30 {
                return None;
            }
            let bx = local.dot(x);
            let by = local.dot(y);
            let u = (bx * gyy - by * gxy) / determinant;
            let v = (by * gxx - bx * gxy) / determinant;
            Some((u, v))
        }
        Surface::Cylinder(cylinder) => {
            let frame = axis_frame(cylinder.origin, cylinder.axis, cylinder.x_axis)?;
            let local = point - cylinder.origin;
            let v = local.dot(frame.axis);
            let radial = local - frame.axis * v;
            let u = radial.dot(frame.y).atan2(radial.dot(frame.x));
            Some((wrap_angle(u), v))
        }
        Surface::Cone(cone) => {
            let frame = axis_frame(cone.apex, cone.axis, cone.x_axis)?;
            let local = point - cone.apex;
            let v = local.dot(frame.axis);
            let radial = local - frame.axis * v;
            if radial.length() <= DEGENERATE_EPS {
                // 圆锥顶点：u 由参数化本身不唯一，取 0（求值仍回到顶点）。
                return Some((0.0, v));
            }
            let u = radial.dot(frame.y).atan2(radial.dot(frame.x));
            Some((wrap_angle(u), v))
        }
        Surface::Sphere(sphere) => {
            let local = point - sphere.center;
            let radius = sphere.radius;
            let v = (local.z / radius).clamp(-1.0, 1.0).asin();
            let u = local.y.atan2(local.x);
            Some((wrap_angle(u), v))
        }
        Surface::Torus(torus) => {
            let frame = axis_frame(torus.center, torus.axis, torus.x_axis)?;
            let local = point - torus.center;
            let axial = local.dot(frame.axis);
            let radial_vector = local - frame.axis * axial;
            let ring = radial_vector.length();
            let u = radial_vector.dot(frame.y).atan2(radial_vector.dot(frame.x));
            let v = axial.atan2(ring - torus.major_radius);
            Some((wrap_angle(u), wrap_angle(v)))
        }
        Surface::Nurbs(_) | Surface::Revolution(_) | Surface::Extrusion(_) => None,
    }
}

fn wrap_angle(angle: f64) -> f64 {
    angle.rem_euclid(TAU)
}

/* ───────────────────────── 内部：基础几何工具 ───────────────────────── */

/// 与 `normal` 正交的一组基。
fn perpendicular_basis(normal: Vec3) -> Option<(Vec3, Vec3)> {
    let normal = normal.normalized()?;
    let helper = if normal.x.abs() <= normal.y.abs() && normal.x.abs() <= normal.z.abs() {
        Vec3::X
    } else if normal.y.abs() <= normal.z.abs() {
        Vec3::Y
    } else {
        Vec3::Z
    };
    let x = (helper - normal * helper.dot(normal)).normalized()?;
    Some((x, normal.cross(x)))
}

/// 圆上的采样点（不含重复首点）。
fn circle_points(
    center: Point3,
    normal: Vec3,
    x_axis: Vec3,
    radius: f64,
    samples: usize,
) -> Vec<Point3> {
    let samples = samples.max(8);
    let normal = normal.normalized().unwrap_or(Vec3::Z);
    let x = (x_axis - normal * normal.dot(x_axis))
        .normalized()
        .unwrap_or_else(|| perpendicular_basis(normal).unwrap().0);
    let y = normal.cross(x);
    (0..samples)
        .map(|index| {
            let angle = TAU * index as f64 / samples as f64;
            center + x * (radius * angle.cos()) + y * (radius * angle.sin())
        })
        .collect()
}

/// 椭圆的半轴：由参数平面上的两个共轭半轴 `e1`/`e2` 求长/短半轴与长轴方向。
fn ellipse_axes(e1: Vec3, e2: Vec3) -> Option<(Vec3, f64, f64)> {
    let a = e1.dot(e1);
    let b = e2.dot(e2);
    let c = e1.dot(e2);
    let trace = a + b;
    let discriminant = ((a - b) * (a - b) + 4.0 * c * c).sqrt();
    let lambda1 = 0.5 * (trace + discriminant);
    let lambda2 = 0.5 * (trace - discriminant);
    if !lambda1.is_finite() || !lambda2.is_finite() || lambda1 <= 0.0 || lambda2 < 0.0 {
        return None;
    }
    let major = lambda1.sqrt();
    let minor = lambda2.max(0.0).sqrt();
    let direction = if c.abs() <= 1e-14 * a.max(b).max(1e-300) {
        if a >= b {
            e1.normalized()?
        } else {
            e2.normalized()?
        }
    } else {
        (e1 * c + e2 * (lambda1 - a)).normalized()?
    };
    Some((direction, major, minor))
}

/* ───────────────────────── plane-plane ───────────────────────── */

fn plane_plane(
    first: &PlaneSurface,
    second: &PlaneSurface,
    options: &SsOptions,
    output: &mut SsOutput,
) {
    let Some(a) = plane_frame(first) else {
        output.warn("invalid-surface: 第一张平面的基退化");
        return;
    };
    let Some(b) = plane_frame(second) else {
        output.warn("invalid-surface: 第二张平面的基退化");
        return;
    };
    let cross = a.normal.cross(b.normal);
    let sine = cross.length();
    if sine <= PARALLEL_EPS {
        let distance = (b.origin - a.origin).dot(a.normal);
        if distance.abs() <= options.tolerance.max(1e-12) {
            output.warn("coincident: 两张平面重合，交线不唯一（不伪造曲线）");
        } else {
            output.warn(format!(
                "parallel: 两张平面平行（间距 {distance:.3e}），无交线"
            ));
        }
        return;
    }
    let direction = cross / sine;
    // 平面方程 n·x = d。
    let d1 = a.normal.dot(a.origin.to_vec3());
    let d2 = b.normal.dot(b.origin.to_vec3());
    let origin = ((b.normal * d1 - a.normal * d2).cross(cross)) / (sine * sine);
    output.push(RawCurve::line(
        Point3::from_array(origin.to_array()),
        direction,
    ));
}

/* ───────────────────────── plane-cylinder ───────────────────────── */

fn plane_cylinder(
    plane: &PlaneSurface,
    cylinder: &CylinderSurface,
    options: &SsOptions,
    output: &mut SsOutput,
) {
    let Some(frame) = plane_frame(plane) else {
        output.warn("invalid-surface: 平面基退化");
        return;
    };
    let Some(axis) = axis_frame(cylinder.origin, cylinder.axis, cylinder.x_axis) else {
        output.warn("invalid-surface: 圆柱轴/参考轴退化");
        return;
    };
    let radius = cylinder.radius;
    let normal = frame.normal;
    let cosine = normal.dot(axis.axis);
    let height = normal.dot(axis.origin - frame.origin);
    let coefficient_x = normal.dot(axis.x);
    let coefficient_y = normal.dot(axis.y);
    let tolerance = options.tolerance.max(1e-12);

    if cosine.abs() <= 1e-9 {
        // 平面与轴平行：横截圆被平面切成 0/1/2 条母线。
        if height.abs() > radius + tolerance {
            output.warn(format!(
                "parallel: 平面平行于圆柱轴且距离 {:.3e} 大于半径 {radius}，无交线",
                height.abs()
            ));
            return;
        }
        let rho = (coefficient_x * coefficient_x + coefficient_y * coefficient_y).sqrt();
        if rho <= DEGENERATE_EPS {
            output.warn("invalid-surface: 平面法向在横截面上退化为零");
            return;
        }
        let target = (-height / (radius * rho)).clamp(-1.0, 1.0);
        let delta = target.acos();
        let phi = coefficient_y.atan2(coefficient_x);
        if delta <= 1e-9 || (std::f64::consts::PI - delta).abs() <= 1e-9 {
            let angle = phi + delta;
            let origin =
                axis.origin + axis.x * (radius * angle.cos()) + axis.y * (radius * angle.sin());
            output.push(RawCurve::line(origin, axis.axis));
            output.warn("tangent: 平面与圆柱相切，交线退化为一条母线");
            return;
        }
        for angle in [phi + delta, phi - delta] {
            let origin =
                axis.origin + axis.x * (radius * angle.cos()) + axis.y * (radius * angle.sin());
            output.push(RawCurve::line(origin, axis.axis));
        }
        return;
    }

    // 斜截/垂直截：闭式椭圆（平面⊥轴时退化为圆）。
    let samples = options.closed_samples.max(16);
    let center = axis.origin - axis.axis * (height / cosine);
    let e1 = axis.x * radius - axis.axis * (radius * coefficient_x / cosine);
    let e2 = axis.y * radius - axis.axis * (radius * coefficient_y / cosine);
    let Some((major_direction, major_radius, minor_radius)) = ellipse_axes(e1, e2) else {
        output.warn("invalid-surface: 平面-圆柱椭圆半轴退化");
        return;
    };
    let points: Vec<Point3> = (0..samples)
        .map(|index| {
            let angle = TAU * index as f64 / samples as f64;
            center + e1 * angle.cos() + e2 * angle.sin()
        })
        .collect();
    let circular = (major_radius - minor_radius).abs() <= 1e-9 * major_radius.max(1.0);
    if circular {
        let curve = RawCurve {
            kind: SsCurveKind::Circle,
            points,
            closed: true,
            bounded: true,
            approximate: false,
            analytic: Some(SsAnalytic::Circle {
                center,
                normal,
                radius: major_radius,
            }),
            explicit: None,
        };
        output.push(curve);
    } else {
        output.push(RawCurve {
            kind: SsCurveKind::Ellipse,
            points,
            closed: true,
            bounded: true,
            approximate: false,
            analytic: Some(SsAnalytic::Ellipse {
                center,
                normal,
                major_direction,
                major_radius,
                minor_radius,
            }),
            explicit: None,
        });
    }
}

/* ───────────────────────── plane-sphere ───────────────────────── */

fn plane_sphere(
    plane: &PlaneSurface,
    sphere: &SphereSurface,
    options: &SsOptions,
    output: &mut SsOutput,
) {
    let Some(frame) = plane_frame(plane) else {
        output.warn("invalid-surface: 平面基退化");
        return;
    };
    let tolerance = options.tolerance.max(1e-12);
    let radius = sphere.radius;
    let signed = (sphere.center - frame.origin).dot(frame.normal);
    if signed.abs() > radius + tolerance {
        output.warn(format!(
            "no-intersection: 平面到球心距离 {:.3e} 大于半径 {radius}",
            signed.abs()
        ));
        return;
    }
    if (radius - signed.abs()).abs() <= tolerance {
        output.warn("tangent: 平面与球面相切，交线退化为一个点（不生成伪曲线）");
        return;
    }
    let center = sphere.center - frame.normal * signed;
    let circle_radius = (radius * radius - signed * signed).max(0.0).sqrt();
    if circle_radius <= tolerance {
        output.warn("tangent: 平面与球面近似相切，交线半径过小（不生成伪曲线）");
        return;
    }
    output.push(RawCurve::circle(
        center,
        frame.normal,
        frame.x,
        circle_radius,
        options.closed_samples.max(16),
    ));
}

/* ───────────────────────── sphere-sphere ───────────────────────── */

fn sphere_sphere(
    first: &SphereSurface,
    second: &SphereSurface,
    options: &SsOptions,
    output: &mut SsOutput,
) {
    let tolerance = options.tolerance.max(1e-12);
    let delta = second.center - first.center;
    let distance = delta.length();
    let (r1, r2) = (first.radius, second.radius);
    if distance <= tolerance {
        if (r1 - r2).abs() <= tolerance {
            output.warn("coincident: 两张球面重合（同心同半径），交线不唯一（不伪造曲线）");
        } else {
            output.warn(format!(
                "no-intersection: 两球同心但半径不同（{r1} vs {r2}），无交线"
            ));
        }
        return;
    }
    if distance > r1 + r2 + tolerance {
        output.warn(format!(
            "no-intersection: 两球分离（球心距 {distance:.3e} > 半径和 {:.3e}）",
            r1 + r2
        ));
        return;
    }
    let radius_difference = (r1 - r2).abs();
    if distance < radius_difference - tolerance {
        output.warn(format!(
            "no-intersection: 一球包含另一球（球心距 {distance:.3e} < 半径差 {radius_difference:.3e}）"
        ));
        return;
    }
    if (distance - (r1 + r2)).abs() <= tolerance
        || (distance - radius_difference).abs() <= tolerance
    {
        output.warn("tangent: 两球相切，交线退化为一个点（不生成伪曲线）");
        return;
    }
    let direction = delta / distance;
    let a = (distance * distance + r1 * r1 - r2 * r2) / (2.0 * distance);
    let h_squared = r1 * r1 - a * a;
    if h_squared <= 0.0 {
        output.warn("tangent: 两球交圆半径数值退化（不生成伪曲线）");
        return;
    }
    let circle_radius = h_squared.sqrt();
    let center = first.center + direction * a;
    let Some((x_axis, _)) = perpendicular_basis(direction) else {
        output.warn("invalid-surface: 两球交线平面基退化");
        return;
    };
    output.push(RawCurve::circle(
        center,
        direction,
        x_axis,
        circle_radius,
        options.closed_samples.max(16),
    ));
}

/* ───────────────────────── plane-cone ───────────────────────── */

fn plane_cone(
    plane: &PlaneSurface,
    cone: &ConeSurface,
    options: &SsOptions,
    output: &mut SsOutput,
) {
    let Some(frame) = plane_frame(plane) else {
        output.warn("invalid-surface: 平面基退化");
        return;
    };
    let Some(axis) = axis_frame(cone.apex, cone.axis, cone.x_axis) else {
        output.warn("invalid-surface: 圆锥轴/参考轴退化");
        return;
    };
    let normal = frame.normal;
    let tangent = cone.half_angle.tan();
    let height = normal.dot(axis.origin - frame.origin);
    let axial = normal.dot(axis.axis);
    let coefficient_x = normal.dot(axis.x);
    let coefficient_y = normal.dot(axis.y);
    let tolerance = options.tolerance.max(1e-12);
    let phi = coefficient_y.atan2(coefficient_x);
    let rho = (coefficient_x * coefficient_x + coefficient_y * coefficient_y).sqrt();

    // 1) 平面过圆锥顶点：两条母线（或相切的一条/只交顶点）。
    if height.abs() <= tolerance {
        if rho <= DEGENERATE_EPS || tangent <= DEGENERATE_EPS {
            output.warn("tangent: 平面过圆锥顶点且与圆锥相切（只交于顶点，不生成伪曲线）");
            return;
        }
        let target = -axial / (tangent * rho);
        if target.abs() > 1.0 + 1e-9 {
            output.warn("tangent: 平面过圆锥顶点，但只与顶点相切（不生成伪曲线）");
            return;
        }
        let delta = target.clamp(-1.0, 1.0).acos();
        if delta <= 1e-9 || (std::f64::consts::PI - delta).abs() <= 1e-9 {
            let angle = phi + delta;
            let direction = axis.axis + (axis.x * angle.cos() + axis.y * angle.sin()) * tangent;
            output.push(RawCurve::line(cone.apex, direction));
            output.warn("tangent: 平面过圆锥顶点并与圆锥相切，交线退化为一条母线");
            return;
        }
        for angle in [phi + delta, phi - delta] {
            let direction = axis.axis + (axis.x * angle.cos() + axis.y * angle.sin()) * tangent;
            output.push(RawCurve::line(cone.apex, direction));
        }
        return;
    }

    // 2) 一般位置：v(u) = -h / (d + T·(A cos u + B sin u))。
    let denominator =
        |angle: f64| axial + tangent * (coefficient_x * angle.cos() + coefficient_y * angle.sin());
    let samples = options.closed_samples.max(64);
    let mut finite_points = Vec::with_capacity(samples);
    let mut minimum_denominator = f64::INFINITY;
    let mut maximum_parameter = 0.0_f64;
    for index in 0..samples {
        let angle = TAU * index as f64 / samples as f64;
        let value = denominator(angle);
        minimum_denominator = minimum_denominator.min(value.abs());
        let parameter = -height / value;
        if parameter.is_finite() {
            maximum_parameter = maximum_parameter.max(parameter.abs());
        }
        let radial = axis.x * angle.cos() + axis.y * angle.sin();
        finite_points.push(cone.apex + axis.axis * parameter + radial * (parameter * tangent));
    }
    let scale = height.abs().max(1.0);
    let unbounded = minimum_denominator <= 1e-12 * scale || maximum_parameter > options.max_extent;
    if !unbounded {
        output.push(RawCurve::sampled(
            SsCurveKind::Conic,
            finite_points,
            true,
            true,
        ));
        return;
    }

    // 3) 双曲线/抛物线：按 |v| <= max_extent 采样并截断，明确 warning。
    let fine_samples = samples.saturating_mul(8).min(16384);
    let limit = options.max_extent.max(1.0);
    let mut chains: Vec<Vec<Point3>> = Vec::new();
    let mut current: Vec<Point3> = Vec::new();
    for index in 0..=fine_samples {
        let angle = TAU * index as f64 / fine_samples as f64;
        let value = denominator(angle);
        let parameter = if value.abs() <= 1e-300 {
            f64::INFINITY
        } else {
            -height / value
        };
        if parameter.is_finite() && parameter.abs() <= limit {
            let radial = axis.x * angle.cos() + axis.y * angle.sin();
            current.push(cone.apex + axis.axis * parameter + radial * (parameter * tangent));
        } else if current.len() >= 2 {
            chains.push(std::mem::take(&mut current));
        } else {
            current.clear();
        }
    }
    if current.len() >= 2 {
        chains.push(current);
    }
    if chains.is_empty() {
        output.warn("unbounded: 平面-圆锥交线为无界退化曲线，截断后没有可用分支");
        return;
    }
    output.warn(format!(
        "unbounded: 平面-圆锥交线为双曲线/抛物线（无界），已按 |v| <= {limit:.3e} 截断，共 {} 支",
        chains.len()
    ));
    for chain in chains {
        output.push(RawCurve::sampled(SsCurveKind::Conic, chain, false, true));
    }
}

/* ───────────────────────── plane-torus ───────────────────────── */

fn plane_torus(
    plane: &PlaneSurface,
    torus: &TorusSurface,
    options: &SsOptions,
    output: &mut SsOutput,
) {
    let Some(frame) = plane_frame(plane) else {
        output.warn("invalid-surface: 平面基退化");
        return;
    };
    let Some(axis) = axis_frame(torus.center, torus.axis, torus.x_axis) else {
        output.warn("invalid-surface: 圆环轴/参考轴退化");
        return;
    };
    let normal = frame.normal;
    let height = normal.dot(axis.origin - frame.origin);
    let axial = normal.dot(axis.axis);
    let major = torus.major_radius;
    let minor = torus.minor_radius;
    if minor <= DEGENERATE_EPS {
        output.warn("invalid-surface: 圆环管半径退化");
        return;
    }

    // 对每个 u，方程 A cos v + D sin v = k 有 0/1/2 个 v 解。
    let solve = |angle: f64| -> Vec<f64> {
        let radial = axis.x * angle.cos() + axis.y * angle.sin();
        let coefficient = normal.dot(radial);
        let constant = -(height + coefficient * major) / minor;
        let rho = (coefficient * coefficient + axial * axial).sqrt();
        if rho <= DEGENERATE_EPS {
            return Vec::new();
        }
        let target = constant / rho;
        if target.abs() > 1.0 + 1e-9 {
            return Vec::new();
        }
        let delta = target.clamp(-1.0, 1.0).acos();
        let phi = axial.atan2(coefficient);
        if delta <= 1e-12 {
            return vec![wrap_angle(phi)];
        }
        let mut values = vec![wrap_angle(phi + delta), wrap_angle(phi - delta)];
        values.sort_by(|left, right| left.total_cmp(right));
        values
    };
    let point = |angle: f64, minor_parameter: f64| -> Point3 {
        let radial = axis.x * angle.cos() + axis.y * angle.sin();
        axis.origin
            + radial * (major + minor * minor_parameter.cos())
            + axis.axis * (minor * minor_parameter.sin())
    };
    let mut curves = trace_two_branches(
        options.closed_samples.max(32),
        options.branch_jump_factor,
        solve,
        point,
    );
    if curves.is_empty() {
        output.warn("no-intersection: 平面与圆环无交线");
        return;
    }
    for (points, closed) in curves.drain(..) {
        output.push(RawCurve::sampled(
            SsCurveKind::Sampled,
            points,
            closed,
            true,
        ));
    }
    output.warn(
        "approximate: 平面-圆环交线为四次曲线，用 v 的闭式解按 u 采样追踪（点精确、拓扑近似）"
            .to_string(),
    );
}

/* ───────────────────────── cylinder-cylinder ───────────────────────── */

fn cylinder_cylinder(
    first: &CylinderSurface,
    second: &CylinderSurface,
    options: &SsOptions,
    output: &mut SsOutput,
) {
    let Some(a) = axis_frame(first.origin, first.axis, first.x_axis) else {
        output.warn("invalid-surface: 第一圆柱轴/参考轴退化");
        return;
    };
    let Some(b) = axis_frame(second.origin, second.axis, second.x_axis) else {
        output.warn("invalid-surface: 第二圆柱轴/参考轴退化");
        return;
    };
    let tolerance = options.tolerance.max(1e-12);
    let (r1, r2) = (first.radius, second.radius);
    let alpha = a.axis.dot(b.axis);
    let delta = b.origin - a.origin;

    if (1.0 - alpha.abs()) <= 1e-9 {
        // 轴平行（同向或反向）：横截面圆距离问题。
        let axial = delta.dot(a.axis);
        let perpendicular = delta - a.axis * axial;
        let distance = perpendicular.length();
        if distance <= tolerance {
            if (r1 - r2).abs() <= tolerance {
                output.warn("coincident: 两个同轴等半径圆柱面重合，交线不唯一（不伪造曲线）");
            } else {
                output.warn(format!(
                    "no-intersection: 两个同轴圆柱半径不同（{r1} vs {r2}），无交线"
                ));
            }
            return;
        }
        let px = perpendicular.dot(a.x);
        let py = perpendicular.dot(a.y);
        let rho = (px * px + py * py).sqrt();
        if rho <= DEGENERATE_EPS {
            output.warn("invalid-surface: 两圆柱轴的横截偏移退化");
            return;
        }
        // |perp - r1·径向|² = r2² → px·cos u + py·sin u = (r1² + D² - r2²) / (2 r1)。
        let target = (r1 * r1 + distance * distance - r2 * r2) / (2.0 * r1 * rho);
        if target.abs() > 1.0 + 1e-9 {
            output.warn(format!(
                "no-intersection: 两平行轴圆柱无交（轴距 {distance:.3e}，半径 {r1}/{r2}）"
            ));
            return;
        }
        let target = target.clamp(-1.0, 1.0);
        let delta_angle = target.acos();
        let phi = py.atan2(px);
        if delta_angle <= 1e-9 || (std::f64::consts::PI - delta_angle).abs() <= 1e-9 {
            let angle = phi + delta_angle;
            let origin = a.origin + a.x * (r1 * angle.cos()) + a.y * (r1 * angle.sin());
            output.push(RawCurve::line(origin, a.axis));
            output.warn("tangent: 两个平行轴圆柱相切，交线退化为一条母线");
            return;
        }
        for angle in [phi + delta_angle, phi - delta_angle] {
            let origin = a.origin + a.x * (r1 * angle.cos()) + a.y * (r1 * angle.sin());
            output.push(RawCurve::line(origin, a.axis));
        }
        return;
    }

    // 相交轴：|q|² - (q·a2)² = r2²，其中 q = w(u) + v·a1 对 v 是二次方程。
    let w0 = a.origin - b.origin;
    let solve = |angle: f64| -> Vec<f64> {
        let w = w0 + a.x * (r1 * angle.cos()) + a.y * (r1 * angle.sin());
        let quadratic = 1.0 - alpha * alpha;
        let linear = 2.0 * (w.dot(a.axis) - alpha * w.dot(b.axis));
        let constant = w.length_squared() - w.dot(b.axis).powi(2) - r2 * r2;
        let discriminant = linear * linear - 4.0 * quadratic * constant;
        let epsilon = 1e-12 * (linear * linear).max(1.0);
        if discriminant < -epsilon {
            return Vec::new();
        }
        let root = (-linear / (2.0 * quadratic)).clamp(-1e12, 1e12);
        if discriminant.abs() <= epsilon {
            return vec![root];
        }
        let spread = discriminant.max(0.0).sqrt() / (2.0 * quadratic);
        let mut values = vec![root - spread, root + spread];
        values.sort_by(|left, right| left.total_cmp(right));
        values
    };
    let point = |angle: f64, parameter: f64| -> Point3 {
        a.origin + a.x * (r1 * angle.cos()) + a.y * (r1 * angle.sin()) + a.axis * parameter
    };
    let samples = options.closed_samples.max(64);
    let curves = trace_two_branches(samples, options.branch_jump_factor, solve, point);
    if curves.is_empty() {
        output.warn("no-intersection: 两圆柱面在采样参数下无交线");
        return;
    }
    for (points, closed) in curves {
        output.push(RawCurve::sampled(
            SsCurveKind::Sampled,
            points,
            closed,
            true,
        ));
    }
    output.warn(
        "approximate: 相交轴圆柱-圆柱交线用二次方程闭式解 v(u) + 分支追踪（点精确、拓扑近似）"
            .to_string(),
    );
}

/* ───────────────────────── 分支追踪 ───────────────────────── */

/// 对“每个 u 有 0/1/2 个解”的参数化曲线做两支追踪。
///
/// 返回 `(点列, 是否闭环)`；突变（相邻点距离超过中位步长的
/// `branch_jump_factor` 倍）会拆成开链并丢弃跳变段，避免伪造连续曲线。
fn trace_two_branches<Solve, Point>(
    samples: usize,
    jump_factor: f64,
    mut solve: Solve,
    mut point: Point,
) -> Vec<(Vec<Point3>, bool)>
where
    Solve: FnMut(f64) -> Vec<f64>,
    Point: FnMut(f64, f64) -> Point3,
{
    let samples = samples.max(16);
    let mut active: [Vec<Point3>; 2] = [Vec::new(), Vec::new()];
    let mut finished: Vec<(Vec<Point3>, bool)> = Vec::new();
    let mut previous_count = 0usize;
    for index in 0..samples {
        let angle = TAU * index as f64 / samples as f64;
        let solutions = solve(angle);
        for branch in 0..2 {
            let value = if solutions.len() > branch {
                Some(solutions[branch])
            } else if solutions.len() == 1 && previous_count >= 2 {
                // 只在“刚刚还有两支”的相切合并点让两支都拿到该点；
                // 整段只有单解时只生成一条曲线，避免重复输出。
                Some(solutions[0])
            } else {
                None
            };
            match value {
                Some(parameter) => active[branch].push(point(angle, parameter)),
                None => {
                    if active[branch].len() >= 2 {
                        let points = std::mem::take(&mut active[branch]);
                        finished.push((points, false));
                    } else {
                        active[branch].clear();
                    }
                }
            }
        }
        previous_count = solutions.len();
    }
    for points in active {
        if points.len() >= 2 {
            let closed = looks_like_closed_loop(&points, samples);
            finished.push((points, closed));
        }
    }
    // 跳变拆段：防止分支顺序在奇点处交换导致“横穿”。
    let mut result: Vec<(Vec<Point3>, bool)> = Vec::new();
    for (points, closed) in finished {
        for (segment, segment_closed) in split_jumps(&points, closed, jump_factor) {
            if segment.len() >= 2 {
                result.push((segment, segment_closed));
            }
        }
    }
    result
}

/// 周期参数 u 上追踪出的分支是否闭合：整圈都有采样则闭合；若只少了 1 个
/// 起点采样（相切起点），用末点到首点的距离是否接近典型步长来判定。
fn looks_like_closed_loop(points: &[Point3], samples: usize) -> bool {
    if points.len() == samples {
        return true;
    }
    if points.len() + 1 < samples || points.len() < 8 {
        return false;
    }
    let mut steps: Vec<f64> = points
        .windows(2)
        .map(|window| window[0].distance_to(window[1]))
        .filter(|step| step.is_finite() && *step > 0.0)
        .collect();
    if steps.is_empty() {
        return false;
    }
    steps.sort_by(|left, right| left.total_cmp(right));
    let median = steps[steps.len() / 2];
    points[0].distance_to(*points.last().unwrap()) <= 4.0 * median
}

fn split_jumps(points: &[Point3], closed: bool, jump_factor: f64) -> Vec<(Vec<Point3>, bool)> {
    if points.len() < 3 {
        return vec![(points.to_vec(), closed && points.len() >= 2)];
    }
    let mut steps: Vec<f64> = points
        .windows(2)
        .map(|window| window[0].distance_to(window[1]))
        .filter(|step| step.is_finite() && *step > 0.0)
        .collect();
    if steps.is_empty() {
        return vec![(points.to_vec(), closed)];
    }
    steps.sort_by(|left, right| left.total_cmp(right));
    let median = steps[steps.len() / 2];
    let threshold = median * jump_factor.max(2.0);
    let mut result = Vec::new();
    let mut current: Vec<Point3> = vec![points[0]];
    for window in points.windows(2) {
        let step = window[0].distance_to(window[1]);
        if step > threshold {
            if current.len() >= 2 {
                result.push((std::mem::take(&mut current), false));
            } else {
                current.clear();
            }
            current.push(window[1]);
        } else {
            current.push(window[1]);
        }
    }
    if current.len() >= 2 {
        result.push((current, closed));
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use geom_core::surface::PlaneSurface;

    fn z_plane(height: f64) -> Surface {
        Surface::Plane(PlaneSurface {
            origin: Point3::new(0.0, 0.0, height),
            normal: Vec3::Z,
            x_axis: Vec3::X,
        })
    }

    #[test]
    fn plane_plane_line_parameters_round_trip() {
        let first = Surface::Plane(PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::X,
            x_axis: Vec3::Y,
        });
        let second = z_plane(1.0);
        let result = intersect_surface_surface(&first, &second, &SsOptions::default());
        assert!(result.supported);
        assert_eq!(result.curves.len(), 1);
        let curve = &result.curves[0];
        assert_eq!(curve.kind, SsCurveKind::Line);
        for sample in &curve.points {
            let point = evaluate_surface(&first, sample.u1, sample.v1).unwrap();
            assert!(point.distance_to(sample.point) < 1e-12);
            assert!(sample.u2.is_finite() && sample.v2.is_finite());
        }
        assert!(curve.max_distance < 1e-12);
    }

    #[test]
    fn perpendicular_basis_is_orthonormal() {
        for normal in [Vec3::Z, Vec3::new(1.0, 2.0, 3.0), Vec3::new(0.0, 0.0, -1.0)] {
            let (x, y) = perpendicular_basis(normal).unwrap();
            let n = normal.normalized().unwrap();
            assert!((x.length() - 1.0).abs() < 1e-12);
            assert!((y.length() - 1.0).abs() < 1e-12);
            assert!(n.dot(x).abs() < 1e-12);
            assert!(n.dot(y).abs() < 1e-12);
            assert!(x.dot(y).abs() < 1e-12);
        }
    }

    #[test]
    fn dedupe_points_keeps_last_and_drops_repeats() {
        let points = vec![
            Point3::ORIGIN,
            Point3::ORIGIN,
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        ];
        let deduped = dedupe_points(&points, 1e-12);
        assert_eq!(deduped.len(), 2);
    }

    #[test]
    fn ellipse_axes_for_circle_and_oval() {
        let (direction, major, minor) = ellipse_axes(Vec3::X, Vec3::Y).unwrap();
        assert!((major - 1.0).abs() < 1e-15);
        assert!((minor - 1.0).abs() < 1e-15);
        assert!(direction.is_finite());

        let (direction, major, minor) = ellipse_axes(Vec3::X * 2.0, Vec3::Y).unwrap();
        assert!((major - 2.0).abs() < 1e-12);
        assert!((minor - 1.0).abs() < 1e-12);
        assert!(direction.dot(Vec3::X).abs() > 1.0 - 1e-12);
        // 共线退化：仍给出有限结果（用于上层判退化，不 panic）。
        let (_, major, minor) = ellipse_axes(Vec3::X, Vec3::X * 0.5).unwrap();
        assert!(major.is_finite() && minor < 1e-12);
    }

    #[test]
    fn nurbs_pair_is_supported_by_m5_numeric_kernel() {
        let nurbs = Surface::Nurbs(geom_core::surface::NurbsSurface {
            degree_u: 1,
            degree_v: 1,
            knots_u: vec![0.0, 0.0, 1.0, 1.0],
            knots_v: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![
                vec![Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)],
                vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
            ],
            weights: Vec::new(),
            rational: false,
            periodic_u: false,
            periodic_v: false,
        });
        // z = 0.5 的平面与 z = 0 的双线性 patch 无交；M5.0 起该组合由数值内核
        // 处理（supported=true），只给 no-intersection 而不是 unsupported。
        let result = intersect_surface_surface(&z_plane(0.5), &nurbs, &SsOptions::default());
        assert!(result.supported);
        assert!(result.curves.is_empty());
        assert!(!result.warnings.iter().any(|w| w.starts_with("unsupported")));
        assert!(result
            .warnings
            .iter()
            .any(|w| w.starts_with("no-intersection")));
    }
}
