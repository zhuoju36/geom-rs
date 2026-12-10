//! 曲线×实体（P2）与曲面×实体（P3）求交，统一输出
//! [`geom_nurbs::intersect_types::IntersectionReport`]。
//!
//! 本模块**不新写求交内核**，只在既有能力之上做「按实体的面域裁剪 + 装配」：
//!
//! | API | 复用 | 输出 |
//! | --- | --- | --- |
//! | [`curve_solid_report`] | `geom_nurbs::intersect_curve_surface` + 面 UV 域 | `points`（离散交点） |
//! | [`surface_solid_report`] | `geom_nurbs::intersect_surface_surface` + 面 UV 域 + 拼接 | `curves`（边界交线） |
//!
//! # 曲线×实体（[`curve_solid_report`]）
//!
//! 1. 实体必须封闭：`geom_ops::naked_edges` 非空 → `intersect.solid-open`；
//! 2. 逐面调用 `geom_nurbs::intersect_curve_surface`（几何是无限曲面）；
//! 3. 用 [`geom_ops::face_uv_loops`] 把面环采样成 UV 多边形，再用
//!    [`geom_ops::uv::point_in_polygon`] 判断交点是否落在**有限面域**内
//!    （外环内且不在任一内环/孔内）。周期面按 `unwrap_near` 把交点的
//!    `u/v` 对齐到环所在的周期分支后再判定，判定口径与
//!    `boolean_curved` 的周期处理一致；
//! 4. 同一 3D 点被两张相邻面同时命中的（棱/顶点上的点）按 3D 距离去重；
//! 5. 每个保留点用**实体点分类器**（多方向射线奇偶）标「进入/穿出」：
//!    沿曲线在 `t ± δ` 各取一点判定体内外，两侧状态不同 = 真实穿越
//!    （`transverse` 沿用 C-S 的相切标记），相同 = 相切/擦边
//!    （`transverse = false`）。分类歧义时回退 C-S 的标记；
//! 6. `points` 按曲线参数升序（进入/穿出沿曲线交替出现），`curves` 留空。
//!
//! # 曲面×实体（[`surface_solid_report`]）
//!
//! 1. 实体封闭性同上；
//! 2. 逐面调用 `geom_nurbs::intersect_surface_surface`（几何是无限曲面），
//!    取回完整旧输出（采样点 + **两张曲面的 UV** + `bounded`/`analytic`）；
//! 3. 把每条交线裁到**实体面的 UV 域**：UV 来自 S-S 的采样点（第二张曲面
//!    参数），周期方向先沿采样序列 `unwrap_near` 保持连续；无界直线
//!    （`plane-plane` / `plane-cylinder` 母线的闭式 `Line`）在 UV 里按面域
//!    包围盒取参数区间后用「包含判定 + 二分」求交，因此可以裁到面域内部；
//!    有界曲线（圆/椭圆/数值采样）按采样折线裁成若干段；
//! 4. 同一实体边界上跨面的交线按端点焊接**拼成完整链/闭环**（例如
//!    `z = 0` × 立方体 = 4 条面内线段拼成 1 条 4 角点的闭环）；
//! 5. 输出 `curves`：`provenance = Some((实体面下标, 0))`（拼接后的链取
//!    第一条组成段的面下标；P0 统一类型的第二槽是 `usize` 而不是 `Option`，
//!    实体边界交线没有「第二张输入面」，按无第二来源填 0），
//!    `closed`/`approximate` 沿用（拼接后 `analytic` 置 `None`，因为裁剪
//!    产物不再是原闭式曲线）；`points` 留空。
//!
//! `allow_numeric = false` 时，S-S 只给出数值采样表示（`approximate = true`）
//! 的交线报 `intersect.solid-numeric`；解析闭式（plane/cylinder/sphere 等）
//! 不受影响。
//!
//! 查询曲面自身的有限自然域**不再二次裁剪**：S-S 的采样点本来就由两张曲面
//! 在各自自然域内求值得到（数值分支在域内 marching），已满足该约束。
//!
//! # 错误码（稳定）
//!
//! - `intersect.solid-tolerance`：`tolerance` 非有限或非正；
//! - `intersect.solid-open`：实体不封闭（`naked_edges` 非空）或没有面；
//! - `intersect.solid-unsupported-surface`：曲面类型/面域无法处理；
//! - `intersect.solid-numeric`：只得到数值交线且 `allow_numeric = false`。
//!
//! # 已知限制
//!
//! - 点分类器用射线奇偶，射线恰好穿过棱/顶点或与曲面相切时可能歧义
//!   （换方向重试，仍歧义则回退 C-S 标记）；
//! - 曲线整体落在实体表面上（重合）时 C-S 只给 warning，本模块不伪造交点；
//! - 面域 UV 由 `face_uv_loops` 的弦高采样近似，边界容差是采样级的；
//! - 相切交线：S-S 的 `tangent`/`coincident` 只作为 warning 保留，不生成伪造
//!   曲线；无界直线的裁剪依赖「包含判定 + 二分」，极薄的面域可能漏裁。

use geom_core::brep::{Brep, LoopKind};
use geom_core::curve::{Curve, LineCurve};
use geom_core::math::{Box3, Point3, Vec3};
use geom_core::surface::Surface;

use geom_nurbs::intersect_types::{
    IntersectionCurve as UnifiedCurve, IntersectionPoint, IntersectionReport,
};
use geom_nurbs::{SsAnalytic, SsOptions, SsSample};
use geom_ops::uv::{point_in_polygon, Uv};
use geom_ops::{brep_bounds, face_uv_loops, naked_edges, unwrap_near, UvLoop, UvProjector};

use crate::boolean_curved::surface_supported;
use crate::error::{AdvError, AdvResult};

/* ───────────────────────── 公开类型 ───────────────────────── */

/// 曲线/曲面 × 实体求交选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolidIntersectOptions {
    /// 3D 容差（模型单位）：用于 C-S/S-S 求交、点去重与包含判定。
    pub tolerance: f64,
    /// 是否接受数值（非闭式）交线；`false` 时只保留解析闭式交线。
    ///
    /// 只影响 [`surface_solid_report`]（曲线×实体没有「数值/闭式」之分；
    /// C-S 本身就是数值解）。
    pub allow_numeric: bool,
}

impl Default for SolidIntersectOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-9,
            allow_numeric: true,
        }
    }
}

/// 错误码：实体不封闭。
const CODE_OPEN: &str = "intersect.solid-open";
/// 错误码：容差非法。
const CODE_TOLERANCE: &str = "intersect.solid-tolerance";
/// 错误码：曲面/面域不支持。
const CODE_UNSUPPORTED: &str = "intersect.solid-unsupported-surface";
/// 错误码：只得到数值交线但未允许。
const CODE_NUMERIC: &str = "intersect.solid-numeric";

/// 射线方向（三条方向都不与常见轴/面对齐，降低穿过棱/顶点的概率）。
///
/// 与 `boolean_curved::SolidClassifier` 使用同一组方向，口径一致。
const RAY_DIRECTIONS: [[f64; 3]; 3] = [
    [
        0.267_261_241_912_424_4,
        0.534_522_483_824_848_8,
        0.801_783_725_737_273_2,
    ],
    [
        0.534_522_483_824_848_8,
        -0.267_261_241_912_424_4,
        0.801_783_725_737_273_2,
    ],
    [
        0.801_783_725_737_273_2,
        0.267_261_241_912_424_4,
        -0.534_522_483_824_848_8,
    ],
];

/// 无界直线裁剪时的 UV 采样数。
const LINE_CLIP_SAMPLES: usize = 2048;
/// 有界折线裁剪时每条线段的子采样数（用于发现线段内部的穿越/薄区域）。
const EDGE_CLIP_SUBDIVISIONS: usize = 8;
/// 包含判定二分迭代次数（UV 参数）。
const CLIP_BISECTION_ITERATIONS: usize = 60;

/* ───────────────────────── 公开入口 ───────────────────────── */

/// 曲线 × 实体：返回曲线与实体边界的离散交点（进入/穿出）。
///
/// - 返回 `points`（按曲线参数升序），`curves` 恒为空；
/// - `transverse` 来自 C-S 的相切/横截判定，并用实体点分类器把「两侧都在
///   体外/体内」的擦边点标成 `transverse = false`；
/// - 实体不封闭 → `intersect.solid-open`；容差非法 →
///   `intersect.solid-tolerance`；面域无法解析 →
///   `intersect.solid-unsupported-surface`。
///
/// 用法见模块文档；数值行为全部复用 `geom-nurbs` 的 C-S 实现。
pub fn curve_solid_report(
    curve: &Curve,
    solid: &Brep,
    options: &SolidIntersectOptions,
) -> AdvResult<IntersectionReport> {
    validate_options(options)?;
    check_closed_solid(solid)?;
    let regions = build_face_regions(solid, options.tolerance)?;
    if regions.is_empty() {
        // `check_closed_solid` 已拒绝空面，这里只是防御。
        return Ok(IntersectionReport::default());
    }
    let cs_options = geom_nurbs::IntersectOptions {
        tolerance: options.tolerance.max(1e-12),
        ..geom_nurbs::IntersectOptions::default()
    };
    let mut warnings: Vec<String> = Vec::new();
    let weld = weld_tolerance(solid, options.tolerance);
    // (曲线参数, 3D 点, C-S 横截标记, 命中面的曲面 u)
    let mut hits: Vec<(f64, Point3, bool, f64)> = Vec::new();
    for region in &regions {
        let report =
            geom_nurbs::intersect_curve_surface_report(curve, &region.surface, &cs_options)
                .map_err(|error| {
                    AdvError::new(
                        CODE_UNSUPPORTED,
                        format!("faces[{}] 的曲线-曲面求交失败：{error}", region.face_index),
                    )
                })?;
        warnings.extend(report.warnings);
        for hit in report.hits {
            // 无限曲面上的交点还要落在**有限面域**内。
            if region.contains_uv([hit.u, hit.v]) {
                hits.push((hit.t, hit.point, hit.transverse, hit.u));
            }
        }
    }
    // 按曲线参数升序；同一 3D 点（棱/顶点）被相邻面重复命中时去重。
    hits.sort_by(|left, right| left.0.total_cmp(&right.0));
    let mut kept: Vec<(f64, Point3, bool, f64)> = Vec::with_capacity(hits.len());
    for hit in hits {
        if kept
            .iter()
            .any(|previous| previous.1.distance_to(hit.1) <= weld)
        {
            continue;
        }
        kept.push(hit);
    }
    let classifier = SolidClassifier::new(&regions, brep_bounds(solid), options.tolerance);
    let points = kept
        .into_iter()
        .map(
            |(parameter, point, transverse, surface_u)| IntersectionPoint {
                point,
                parameter_a: parameter,
                // 实体边界没有「唯一一张曲面」；这里保留第一个报出该点的面的曲面 u，
                // 仅作诊断（跨棱点可能由相邻面重复报出，已按 3D 位置去重）。
                parameter_b: surface_u,
                transverse: refine_transverse(&classifier, curve, parameter, transverse, options),
            },
        )
        .collect();
    Ok(IntersectionReport {
        curves: Vec::new(),
        points,
        warnings: dedupe_warnings(warnings),
    })
}

/// 曲面 × 实体：返回落在实体边界上的交线。
///
/// - 返回 `curves`（`provenance = Some((实体面下标, 0))`；P0 统一类型的
///   第二槽是 `usize`，没有第二来源时填 0），`points` 恒为空；
/// - `closed` / `approximate` 沿用 S-S 输出（跨面拼接后的链 `analytic = None`）；
/// - 实体不封闭 → `intersect.solid-open`；容差非法 →
///   `intersect.solid-tolerance`；只得到数值交线且
///   [`SolidIntersectOptions::allow_numeric`] 为 `false` →
///   `intersect.solid-numeric`。
pub fn surface_solid_report(
    surface: &Surface,
    solid: &Brep,
    options: &SolidIntersectOptions,
) -> AdvResult<IntersectionReport> {
    validate_options(options)?;
    check_closed_solid(solid)?;
    if !surface_supported(surface) {
        return Err(AdvError::new(
            CODE_UNSUPPORTED,
            format!("查询曲面是 {} 曲面，当前不支持", surface.kind()),
        ));
    }
    let regions = build_face_regions(solid, options.tolerance)?;
    let ss_options = SsOptions {
        tolerance: options.tolerance.max(1e-12),
        ..SsOptions::default()
    };
    let mut warnings: Vec<String> = Vec::new();
    let mut pieces: Vec<CurvePiece> = Vec::new();
    for region in &regions {
        let result = geom_nurbs::intersect_surface_surface(surface, &region.surface, &ss_options);
        if !result.supported {
            return Err(AdvError::new(
                CODE_UNSUPPORTED,
                format!(
                    "{} × faces[{}]（{}）的曲面-曲面组合不受支持",
                    surface.kind(),
                    region.face_index,
                    region.surface.kind()
                ),
            ));
        }
        warnings.extend(result.warnings);
        for curve in &result.curves {
            if curve.approximate && !options.allow_numeric {
                return Err(AdvError::new(
                    CODE_NUMERIC,
                    format!(
                        "faces[{}] 的 {} × {} 交线只有数值采样表示（allow_numeric=false）",
                        region.face_index,
                        surface.kind(),
                        region.surface.kind()
                    ),
                ));
            }
            pieces.extend(clip_curve_to_region(curve, region));
        }
    }
    let curves = assemble_curves(pieces, options.tolerance);
    Ok(IntersectionReport {
        curves,
        points: Vec::new(),
        warnings: dedupe_warnings(warnings),
    })
}

/* ───────────────────────── 实体/面域 ───────────────────────── */

/// 一张实体的面：曲面 + 有限面域（UV 环）+ 周期。
struct FaceRegion {
    face_index: usize,
    surface: Surface,
    /// 面域 UV 环（外环 + 内环/孔）。
    loops: Vec<UvLoop>,
    period_u: Option<f64>,
    period_v: Option<f64>,
}

impl FaceRegion {
    /// 点（曲面 UV）是否落在有限面域内：外环内且不在任一内环内。
    ///
    /// 周期方向上先把点平移/回绕到环所在的周期分支，再按 2D 多边形判定
    /// （落在边界上按「在内」处理，交点在棱上时本来就应保留）。
    fn contains_uv(&self, uv: Uv) -> bool {
        region_contains(&self.loops, uv, self.period_u, self.period_v)
    }
}

/// 判断 UV 点是否在「外环 − 内环」面域内。
fn region_contains(loops: &[UvLoop], uv: Uv, period_u: Option<f64>, period_v: Option<f64>) -> bool {
    let in_outer = loops
        .iter()
        .filter(|loop_| loop_.kind == LoopKind::Outer)
        .any(|loop_| polygon_contains(&loop_.points, uv, period_u, period_v));
    if !in_outer {
        return false;
    }
    !loops
        .iter()
        .filter(|loop_| loop_.kind == LoopKind::Inner)
        .any(|loop_| polygon_contains(&loop_.points, uv, period_u, period_v))
}

/// UV 点是否在（某个周期分支下的）2D 多边形内；边界算「在内」。
fn polygon_contains(polygon: &[Uv], uv: Uv, period_u: Option<f64>, period_v: Option<f64>) -> bool {
    if polygon.len() < 3 {
        return false;
    }
    let mut point = uv;
    if let Some(period) = period_u {
        point[0] = unwrap_near(point[0], reference_center(polygon, 0), period);
    }
    if let Some(period) = period_v {
        point[1] = unwrap_near(point[1], reference_center(polygon, 1), period);
    }
    point_in_polygon(point, polygon)
}

/// 多边形某个坐标分量的包围盒中心（周期对齐的参考点）。
fn reference_center(polygon: &[Uv], axis: usize) -> f64 {
    let mut minimum = f64::INFINITY;
    let mut maximum = f64::NEG_INFINITY;
    for point in polygon {
        minimum = minimum.min(point[axis]);
        maximum = maximum.max(point[axis]);
    }
    if minimum.is_finite() && maximum.is_finite() {
        0.5 * (minimum + maximum)
    } else {
        0.0
    }
}

/// 逐面构造 [`FaceRegion`]。
fn build_face_regions(solid: &Brep, tolerance: f64) -> AdvResult<Vec<FaceRegion>> {
    // 面域边界是弦高采样的，采样太粗会让边界容差盖过求交容差；取容差量级
    // 即可（平面 pcurve 是直线，采样密度不影响结果）。
    let chord_tolerance = (tolerance * 0.1).max(1e-12);
    let mut regions = Vec::with_capacity(solid.faces.len());
    for face_index in 0..solid.faces.len() {
        let face = solid.faces.get(face_index).ok_or_else(|| {
            AdvError::new(CODE_UNSUPPORTED, format!("faces[{face_index}] 不存在"))
        })?;
        let surface = solid.surfaces.get(face.surface).cloned().ok_or_else(|| {
            AdvError::new(
                CODE_UNSUPPORTED,
                format!(
                    "faces[{face_index}].surface 索引 {} 越界（surfaces 表长度 {}）",
                    face.surface,
                    solid.surfaces.len()
                ),
            )
        })?;
        if !surface_supported(&surface) {
            return Err(AdvError::new(
                CODE_UNSUPPORTED,
                format!(
                    "faces[{face_index}] 是 {} 曲面，曲线/曲面×实体暂不支持",
                    surface.kind()
                ),
            ));
        }
        let loops = face_uv_loops(solid, face_index, chord_tolerance).map_err(|error| {
            AdvError::new(
                CODE_UNSUPPORTED,
                format!("faces[{face_index}] 的有限面域无法解析：{error}"),
            )
        })?;
        let projector = UvProjector::new(surface.clone()).map_err(|error| {
            AdvError::new(
                CODE_UNSUPPORTED,
                format!(
                    "faces[{face_index}] 的 {} 曲面参数化无法解析：{error}",
                    surface.kind()
                ),
            )
        })?;
        regions.push(FaceRegion {
            face_index,
            surface,
            loops,
            period_u: projector.period_u(),
            period_v: projector.period_v(),
        });
    }
    Ok(regions)
}

/// 焊接/去重容差：实体容差与选项容差取大者再乘 10。
fn weld_tolerance(solid: &Brep, tolerance: f64) -> f64 {
    let model = if solid.tolerance.is_finite() && solid.tolerance > 0.0 {
        solid.tolerance
    } else {
        tolerance
    };
    (model.max(tolerance) * 10.0).max(1e-12)
}

/* ───────────────────────── 选项/输入校验 ───────────────────────── */

fn validate_options(options: &SolidIntersectOptions) -> AdvResult<()> {
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(AdvError::new(
            CODE_TOLERANCE,
            format!("tolerance 必须是有限正数，实际 {}", options.tolerance),
        ));
    }
    Ok(())
}

/// 实体必须封闭：`naked_edges` 为空，否则拒绝（`intersect.solid-open`）。
fn check_closed_solid(solid: &Brep) -> AdvResult<()> {
    if solid.faces.is_empty() {
        return Err(AdvError::new(CODE_OPEN, "实体没有面"));
    }
    let naked = naked_edges(solid);
    if !naked.is_empty() {
        return Err(AdvError::new(
            CODE_OPEN,
            format!(
                "实体不封闭：有 {} 条边使用次数不等于 2（naked_edges 非空），\
                 需要封闭实体（naked_edges=0）",
                naked.len()
            ),
        ));
    }
    if brep_bounds(solid).is_empty() {
        return Err(AdvError::new(
            CODE_OPEN,
            "实体没有可用包围盒（几何为空或全部非有限）",
        ));
    }
    Ok(())
}

/* ───────────────────────── 实体点分类器 ───────────────────────── */

/// 实体点分类器：多方向射线奇偶判定点是否在封闭实体内。
///
/// 每个方向用一条长射线（长度覆盖包围盒对角线数倍）逐面做
/// `intersect_curve_surface`，命中点还必须落在该面的有限面域内；统计命中数
/// 的奇偶。三条方向都遇到边界歧义时返回 `None`（不猜）。
struct SolidClassifier<'a> {
    bbox: Box3,
    regions: &'a [FaceRegion],
    tolerance: f64,
}

impl<'a> SolidClassifier<'a> {
    fn new(regions: &'a [FaceRegion], bounds: geom_ops::Bounds, tolerance: f64) -> Self {
        let bbox = if bounds.is_empty() {
            Box3::new(Point3::ORIGIN, Point3::ORIGIN)
        } else {
            Box3::new(bounds.min, bounds.max)
        };
        Self {
            bbox,
            regions,
            tolerance,
        }
    }

    /// 点是否在体内；`None` 表示三条射线都遇到歧义（不猜）。
    fn contains(&self, point: Point3) -> Option<bool> {
        let margin = self.tolerance * 10.0;
        if point.x < self.bbox.min.x - margin
            || point.x > self.bbox.max.x + margin
            || point.y < self.bbox.min.y - margin
            || point.y > self.bbox.max.y + margin
            || point.z < self.bbox.min.z - margin
            || point.z > self.bbox.max.z + margin
        {
            return Some(false);
        }
        for raw in RAY_DIRECTIONS {
            let direction = Vec3::new(raw[0], raw[1], raw[2]).normalized()?;
            if let Some(inside) = self.ray_parity(point, direction) {
                return Some(inside);
            }
        }
        None
    }

    fn ray_parity(&self, origin: Point3, direction: Vec3) -> Option<bool> {
        let length = self.bbox.size().length() * 4.0 + 1.0;
        let end = origin + direction * length;
        let ray = Curve::Line(LineCurve {
            reversed: false,
            start: origin,
            end,
        });
        let options = geom_nurbs::IntersectOptions {
            tolerance: self.tolerance.max(1e-9),
            ..geom_nurbs::IntersectOptions::default()
        };
        let mut crossings = 0usize;
        for region in self.regions {
            let hits = geom_nurbs::intersect_curve_surface(&ray, &region.surface, &options).ok()?;
            for hit in hits {
                // 跳过射线起点/终点正好落在曲面上的退化命中。
                if hit.t <= 1e-12 || hit.t >= 1.0 - 1e-12 {
                    continue;
                }
                if region.contains_uv([hit.u, hit.v]) {
                    crossings += 1;
                }
            }
        }
        Some(crossings % 2 == 1)
    }
}

/// 用点分类器细化 C-S 的横截标记。
///
/// 沿曲线在 `t ± δ` 各取一点：两侧体内外状态不同 = 真实穿越（沿用 C-S 的
/// `transverse`）；相同 = 相切/擦边（`false`）；分类歧义或取样越界时回退
/// C-S 的标记。
fn refine_transverse(
    classifier: &SolidClassifier<'_>,
    curve: &Curve,
    parameter: f64,
    transverse: bool,
    options: &SolidIntersectOptions,
) -> bool {
    // C-S 内部先把任意曲线转成 NURBS 再求交，`hit.t` 是**NURBS 参数**而不是
    // Arc/Ellipse 的角度；取样必须走同一参数化，否则相切/穿越判定会取到错误
    // 位置（半径 0.6 的圆弧实测会被误判成擦边）。
    let Ok(nurbs) = geom_nurbs::to_nurbs(curve) else {
        return transverse;
    };
    let Ok(domain) = geom_nurbs::curve_domain(&nurbs) else {
        return transverse;
    };
    let span = domain[1] - domain[0];
    if !span.is_finite() || span <= 0.0 {
        return transverse;
    }
    let Some(tangent) = geom_nurbs::curve::tangent(&nurbs, parameter).ok() else {
        return transverse;
    };
    let scale = {
        let bounds = classifier.bbox.size().length();
        if bounds.is_finite() && bounds > 0.0 {
            bounds
        } else {
            1.0
        }
    };
    let step = (scale * 1e-6).max(options.tolerance * 1e3).min(span * 1e-3);
    let speed = tangent.length();
    let parameter_step = if speed > 1e-12 {
        step / speed
    } else {
        span * 1e-4
    };
    let before_t = parameter - parameter_step;
    let after_t = parameter + parameter_step;
    let before = if before_t >= domain[0] {
        geom_nurbs::evaluate(&nurbs, before_t)
            .ok()
            .and_then(|point| classifier.contains(point))
    } else {
        None
    };
    let after = if after_t <= domain[1] {
        geom_nurbs::evaluate(&nurbs, after_t)
            .ok()
            .and_then(|point| classifier.contains(point))
    } else {
        None
    };
    match (before, after) {
        // 两侧都判出来才细化：状态不同 = 真实穿越，相同 = 擦边/相切。
        (Some(left), Some(right)) => left != right && transverse,
        // 曲线端点落在边界上、分类歧义时回退 C-S 的判定（不猜）。
        _ => transverse,
    }
}

/* ───────────────────────── 曲面×实体：裁剪 ───────────────────────── */

/// 一段（尚未跨面拼接的）实体边界交线。
struct CurvePiece {
    points: Vec<Point3>,
    closed: bool,
    approximate: bool,
    analytic: Option<&'static str>,
    face: usize,
}

impl CurvePiece {
    /// 是否保留解析类型名：只有「整条原样保留」的闭式曲线才保留。
    fn analytic_for(curve: &geom_nurbs::IntersectionCurve, clipped: bool) -> Option<&'static str> {
        if clipped || curve.approximate {
            None
        } else {
            Some(curve.kind.as_str())
        }
    }
}

/// 把一条 S-S 交线裁到单张实体面的 UV 域，返回若干段。
fn clip_curve_to_region(
    curve: &geom_nurbs::IntersectionCurve,
    region: &FaceRegion,
) -> Vec<CurvePiece> {
    if curve.points.len() < 2 {
        return Vec::new();
    }
    let samples: &[SsSample] = &curve.points;
    let uvs = unwrap_face_uv(samples, region);
    let points: Vec<Point3> = samples.iter().map(|sample| sample.point).collect();
    // 无界直线：采样点只是「代表段」，必须沿闭式直线把面域包围盒范围内的
    // 参数区间裁出来，否则只能拿到代表段里的可见部分。
    if !curve.bounded {
        if let Some(SsAnalytic::Line { origin, direction }) = curve.analytic {
            let clipped = clip_unbounded_line(origin, direction, &uvs, region);
            if !clipped.is_empty() {
                return clipped
                    .into_iter()
                    .map(|points| CurvePiece {
                        points,
                        closed: false,
                        approximate: curve.approximate,
                        analytic: CurvePiece::analytic_for(curve, true),
                        face: region.face_index,
                    })
                    .collect();
            }
        }
    }
    let mut pieces = Vec::new();
    if curve.closed {
        let all_inside = uvs.iter().all(|uv| region.contains_uv(*uv));
        if all_inside {
            pieces.push(CurvePiece {
                points,
                closed: true,
                approximate: curve.approximate,
                analytic: CurvePiece::analytic_for(curve, false),
                face: region.face_index,
            });
            return pieces;
        }
        // 找一个明确的体外面采样点作为起点，把闭环展开成开折线，避免区间
        // 在首尾处跨接。
        let Some(outside_index) = uvs.iter().position(|uv| !region.contains_uv(*uv)) else {
            // 采样点全在内、但前面 all_inside 已判 True；这里只是防御。
            return pieces;
        };
        let mut rotated_uv = Vec::with_capacity(uvs.len() + 1);
        let mut rotated_points = Vec::with_capacity(points.len() + 1);
        for offset in 0..=uvs.len() {
            let index = (outside_index + offset) % uvs.len();
            rotated_uv.push(uvs[index]);
            rotated_points.push(points[index]);
        }
        for run in clip_open_polyline(&rotated_uv, &rotated_points, region) {
            pieces.push(CurvePiece {
                points: run,
                closed: false,
                approximate: curve.approximate,
                analytic: CurvePiece::analytic_for(curve, true),
                face: region.face_index,
            });
        }
        return pieces;
    }
    for run in clip_open_polyline(&uvs, &points, region) {
        pieces.push(CurvePiece {
            points: run,
            closed: false,
            approximate: curve.approximate,
            analytic: CurvePiece::analytic_for(curve, true),
            face: region.face_index,
        });
    }
    pieces
}

/// 把 S-S 采样点的第二张曲面 `(u, v)` 沿序列连续展开（周期方向 unwrap）。
fn unwrap_face_uv(samples: &[SsSample], region: &FaceRegion) -> Vec<Uv> {
    let mut result = Vec::with_capacity(samples.len());
    let mut previous: Option<Uv> = None;
    for sample in samples {
        let mut uv = [sample.u2, sample.v2];
        if let Some(previous) = previous {
            if let Some(period) = region.period_u {
                uv[0] = unwrap_near(uv[0], previous[0], period);
            }
            if let Some(period) = region.period_v {
                uv[1] = unwrap_near(uv[1], previous[1], period);
            }
        }
        result.push(uv);
        previous = Some(uv);
    }
    result
}

/// 裁剪一条**有界**开折线（`uvs`/`points` 一一对应，长度 ≥ 2）。
///
/// 采样点落在面域内的极大连续段被保留；段边界用「包含判定 + 二分」求到面域
/// 边界上的精确 UV，再在该面的曲面上求值成 3D 点（不伪造面外点）。
fn clip_open_polyline(uvs: &[Uv], points: &[Point3], region: &FaceRegion) -> Vec<Vec<Point3>> {
    let segments = points.len().saturating_sub(1);
    if segments == 0 {
        return Vec::new();
    }
    let mut boundaries: Vec<f64> = vec![0.0, segments as f64];
    let mut previous_inside = region.contains_uv(uvs[0]);
    for index in 0..segments {
        for step in 1..=EDGE_CLIP_SUBDIVISIONS {
            let parameter = index as f64 + step as f64 / EDGE_CLIP_SUBDIVISIONS as f64;
            let inside = region.contains_uv(interpolate_uv(uvs, segments, parameter));
            if inside != previous_inside {
                let crossing = bisect_boundary(
                    uvs,
                    segments,
                    region,
                    parameter - 1.0 / EDGE_CLIP_SUBDIVISIONS as f64,
                    parameter,
                );
                boundaries.push(crossing);
            }
            previous_inside = inside;
        }
    }
    boundaries.sort_by(|left, right| left.total_cmp(right));
    boundaries.dedup_by(|left, right| (*left - *right).abs() <= 1e-12);
    let mut runs: Vec<(f64, f64)> = Vec::new();
    for window in boundaries.windows(2) {
        let (start, end) = (window[0], window[1]);
        if end - start <= 1e-12 {
            continue;
        }
        if region.contains_uv(interpolate_uv(uvs, segments, 0.5 * (start + end))) {
            match runs.last_mut() {
                Some(last) if (last.1 - start).abs() <= 1e-9 => last.1 = end,
                _ => runs.push((start, end)),
            }
        }
    }
    runs.into_iter()
        .filter_map(|(start, end)| sample_run(uvs, points, region, start, end))
        .collect()
}

/// 把参数区间 `[start, end]` 变成 3D 点列：两端求到面域边界上的点，内部用
/// S-S 采样点。
fn sample_run(
    uvs: &[Uv],
    points: &[Point3],
    region: &FaceRegion,
    start: f64,
    end: f64,
) -> Option<Vec<Point3>> {
    let segments = points.len().checked_sub(1)?;
    let mut result: Vec<Point3> = Vec::new();
    push_unique(
        &mut result,
        point_at_parameter(uvs, points, region, segments, start),
    );
    let first_interior = start.floor() as usize + 1;
    let last_interior = end.ceil() as usize;
    for index in first_interior..last_interior {
        if index < points.len() {
            push_unique(&mut result, points[index]);
        }
    }
    push_unique(
        &mut result,
        point_at_parameter(uvs, points, region, segments, end),
    );
    (result.len() >= 2).then_some(result)
}

/// 参数 `s ∈ [0, segments]` 处的 3D 点：整数点是采样点本身，非整数点求值到
/// 该面的曲面上（裁剪边界点）。
fn point_at_parameter(
    uvs: &[Uv],
    points: &[Point3],
    region: &FaceRegion,
    segments: usize,
    parameter: f64,
) -> Point3 {
    let rounded = parameter.round();
    if (parameter - rounded).abs() <= 1e-12 {
        let index = (rounded as isize).clamp(0, segments as isize) as usize;
        if let Some(point) = points.get(index) {
            return *point;
        }
    }
    let uv = interpolate_uv(uvs, segments, parameter);
    geom_nurbs::evaluate_surface(&region.surface, uv[0], uv[1]).unwrap_or_else(|_| {
        // 求值失败时退回最近采样点（不 panic）；调用方已经保证参数在折线内。
        let index = (parameter.floor() as usize).min(points.len() - 1);
        points[index]
    })
}

/// 折线参数 `s ∈ [0, segments]` 处的 UV（线性插值）。
fn interpolate_uv(uvs: &[Uv], segments: usize, parameter: f64) -> Uv {
    let clamped = parameter.clamp(0.0, segments as f64);
    let index = (clamped.floor() as usize).min(segments.saturating_sub(1));
    let fraction = clamped - index as f64;
    let left = uvs[index];
    let next = uvs.get(index + 1).copied().unwrap_or(left);
    [
        left[0] + (next[0] - left[0]) * fraction,
        left[1] + (next[1] - left[1]) * fraction,
    ]
}

/// 在 `[low, high]` 内二分 UV 参数，使包含判定发生跳变的位置收敛到面域边界。
fn bisect_boundary(uvs: &[Uv], segments: usize, region: &FaceRegion, low: f64, high: f64) -> f64 {
    let low_inside = region.contains_uv(interpolate_uv(uvs, segments, low));
    let mut left = low;
    let mut right = high;
    for _ in 0..CLIP_BISECTION_ITERATIONS {
        let middle = 0.5 * (left + right);
        if region.contains_uv(interpolate_uv(uvs, segments, middle)) == low_inside {
            left = middle;
        } else {
            right = middle;
        }
    }
    0.5 * (left + right)
}

/// 把无界直线裁到面的 UV 域，返回若干 3D 线段（每段 2 点）。
///
/// `uvs` 是 S-S 给出代表段的两个采样点 UV（对应 `origin` 与
/// `origin + direction`），用它们得到 UV 方向；随后在面域包围盒范围内按
/// `LINE_CLIP_SAMPLES` 采样做包含判定 + 二分，得到穿出/进入参数。
fn clip_unbounded_line(
    origin: Point3,
    direction: Vec3,
    uvs: &[Uv],
    region: &FaceRegion,
) -> Vec<Vec<Point3>> {
    if uvs.len() < 2 {
        return Vec::new();
    }
    let direction = direction.normalized().unwrap_or(Vec3::X);
    let mut delta = [uvs[1][0] - uvs[0][0], uvs[1][1] - uvs[0][1]];
    if let Some(period) = region.period_u {
        if period > 0.0 {
            delta[0] -= (delta[0] / period).round() * period;
        }
    }
    if let Some(period) = region.period_v {
        if period > 0.0 {
            delta[1] -= (delta[1] / period).round() * period;
        }
    }
    if delta[0].abs() <= 1e-14 && delta[1].abs() <= 1e-14 {
        return Vec::new();
    }
    let base = uvs[0];
    let margin = 1e-9;
    let mut range: Option<(f64, f64)> = None;
    for loop_ in region
        .loops
        .iter()
        .filter(|loop_| loop_.kind == LoopKind::Outer)
    {
        if let Some(bounds) = polygon_bounds(&loop_.points) {
            let mut shifted = base;
            if let Some(period) = region.period_u {
                shifted[0] = unwrap_near(shifted[0], reference_center(&loop_.points, 0), period);
            }
            if let Some(period) = region.period_v {
                shifted[1] = unwrap_near(shifted[1], reference_center(&loop_.points, 1), period);
            }
            if let Some((low, high)) = slab_interval(shifted, delta, bounds, margin) {
                range = Some(match range {
                    Some((current_low, current_high)) => {
                        (current_low.min(low), current_high.max(high))
                    }
                    None => (low, high),
                });
            }
        }
    }
    let Some((low, high)) = range else {
        return Vec::new();
    };
    if !low.is_finite() || !high.is_finite() || high <= low {
        return Vec::new();
    }
    let inside = |parameter: f64| {
        region.contains_uv([
            base[0] + delta[0] * parameter,
            base[1] + delta[1] * parameter,
        ])
    };
    let step = (high - low) / LINE_CLIP_SAMPLES as f64;
    let mut boundaries: Vec<f64> = vec![low, high];
    let mut previous_inside = inside(low);
    for index in 0..LINE_CLIP_SAMPLES {
        let parameter = low + step * (index + 1) as f64;
        let current_inside = inside(parameter);
        if current_inside != previous_inside {
            boundaries.push(bisect_parameter(&inside, parameter - step, parameter));
        }
        previous_inside = current_inside;
    }
    boundaries.sort_by(|left, right| left.total_cmp(right));
    boundaries.dedup_by(|left, right| (*left - *right).abs() <= 1e-12);
    let mut segments: Vec<Vec<Point3>> = Vec::new();
    for window in boundaries.windows(2) {
        let (start, end) = (window[0], window[1]);
        if end - start <= 1e-12 {
            continue;
        }
        if inside(0.5 * (start + end)) {
            let from = origin + direction * start;
            let to = origin + direction * end;
            if from.distance_to(to) > 1e-12 {
                segments.push(vec![from, to]);
            }
        }
    }
    segments
}

/// 二分无界直线参数，使包含判定跳变位置收敛到面域边界。
fn bisect_parameter(inside: &dyn Fn(f64) -> bool, low: f64, high: f64) -> f64 {
    let low_inside = inside(low);
    let mut left = low;
    let mut right = high;
    for _ in 0..CLIP_BISECTION_ITERATIONS {
        let middle = 0.5 * (left + right);
        if inside(middle) == low_inside {
            left = middle;
        } else {
            right = middle;
        }
    }
    0.5 * (left + right)
}

/// UV 多边形包围盒 `(u_min, u_max, v_min, v_max)`。
fn polygon_bounds(polygon: &[Uv]) -> Option<(f64, f64, f64, f64)> {
    if polygon.len() < 3 {
        return None;
    }
    let mut u_min = f64::INFINITY;
    let mut u_max = f64::NEG_INFINITY;
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;
    for point in polygon {
        u_min = u_min.min(point[0]);
        u_max = u_max.max(point[0]);
        v_min = v_min.min(point[1]);
        v_max = v_max.max(point[1]);
    }
    (u_min.is_finite() && u_max.is_finite() && v_min.is_finite() && v_max.is_finite())
        .then_some((u_min, u_max, v_min, v_max))
}

/// 直线 `base + delta * t` 落在包围盒（按 `margin` 扩张）内的参数区间。
fn slab_interval(
    base: Uv,
    delta: [f64; 2],
    bounds: (f64, f64, f64, f64),
    margin: f64,
) -> Option<(f64, f64)> {
    let limits = [
        (base[0], delta[0], bounds.0 - margin, bounds.1 + margin),
        (base[1], delta[1], bounds.2 - margin, bounds.3 + margin),
    ];
    let mut low = f64::NEG_INFINITY;
    let mut high = f64::INFINITY;
    for (origin, direction, minimum, maximum) in limits {
        if direction.abs() <= 1e-14 {
            if origin < minimum || origin > maximum {
                return None;
            }
            continue;
        }
        let first = (minimum - origin) / direction;
        let second = (maximum - origin) / direction;
        low = low.max(first.min(second));
        high = high.min(first.max(second));
    }
    (low.is_finite() && high.is_finite() && high > low).then_some((low, high))
}

/* ───────────────────────── 拼接与装配 ───────────────────────── */

/// 把跨面的开线段按端点焊接成链/闭环，并与本来闭合的曲线一起输出。
fn assemble_curves(pieces: Vec<CurvePiece>, tolerance: f64) -> Vec<UnifiedCurve> {
    let weld = (tolerance * 10.0).max(1e-9);
    let mut output: Vec<UnifiedCurve> = Vec::new();
    let mut open: Vec<CurvePiece> = Vec::new();
    for piece in pieces {
        if piece.closed {
            output.push(unified_curve(
                piece.points,
                true,
                piece.approximate,
                piece.analytic,
                piece.face,
            ));
        } else if piece.points.len() >= 2 {
            open.push(piece);
        }
    }
    while let Some(seed) = open.pop() {
        let mut chain = seed.points;
        let mut provenance = seed.face;
        let mut approximate = seed.approximate;
        loop {
            let mut extended = false;
            if let Some(last) = chain.last().copied() {
                if let Some((mut piece, reversed)) = take_matching(&mut open, last, weld) {
                    if reversed {
                        piece.points.reverse();
                    }
                    // 丢掉与链尾重复的首点。
                    if !piece.points.is_empty() {
                        piece.points.remove(0);
                    }
                    chain.extend(piece.points);
                    approximate |= piece.approximate;
                    extended = true;
                }
            }
            if !extended {
                if let Some(first) = chain.first().copied() {
                    if let Some((mut piece, reversed)) = take_matching(&mut open, first, weld) {
                        if reversed {
                            piece.points.reverse();
                        }
                        // 丢掉与链首重复的尾点。
                        piece.points.pop();
                        piece.points.extend(chain);
                        chain = piece.points;
                        approximate |= piece.approximate;
                        provenance = piece.face;
                        extended = true;
                    }
                }
            }
            if !extended {
                break;
            }
        }
        let closed = chain.len() > 2
            && chain
                .first()
                .zip(chain.last())
                .is_some_and(|(first, last)| first.distance_to(*last) <= weld);
        if closed {
            chain.pop();
        }
        if chain.len() >= 2 {
            output.push(unified_curve(chain, closed, approximate, None, provenance));
        }
    }
    output
}

/// 从待拼接段里取一段：首点或尾点与 `target` 焊接。
///
/// 返回的 `bool` 表示是否需要反转（尾点匹配时要反转）。
fn take_matching(
    open: &mut Vec<CurvePiece>,
    target: Point3,
    weld: f64,
) -> Option<(CurvePiece, bool)> {
    let mut index = None;
    for (position, piece) in open.iter().enumerate() {
        if piece
            .points
            .first()
            .is_some_and(|point| point.distance_to(target) <= weld)
        {
            index = Some((position, false));
            break;
        }
        if piece
            .points
            .last()
            .is_some_and(|point| point.distance_to(target) <= weld)
        {
            index = Some((position, true));
            break;
        }
    }
    let (position, reversed) = index?;
    Some((open.swap_remove(position), reversed))
}

fn unified_curve(
    points: Vec<Point3>,
    closed: bool,
    approximate: bool,
    analytic: Option<&'static str>,
    face: usize,
) -> UnifiedCurve {
    UnifiedCurve {
        points,
        closed,
        approximate,
        analytic,
        // P0 统一类型的 provenance 第二槽是 `usize`（不是 `Option`）；实体边界
        // 交线没有「第二张输入面」，按无第二来源填 0。
        provenance: Some((face, 0)),
    }
}

/* ───────────────────────── 小工具 ───────────────────────── */

/// 3D 点去重（按 weld 容差）；空/单点时也会插入。
fn push_unique(points: &mut Vec<Point3>, point: Point3) {
    if points
        .last()
        .is_some_and(|last| last.distance_to(point) <= 1e-12)
    {
        return;
    }
    points.push(point);
}

/// warning 去重（保序）。
fn dedupe_warnings(warnings: Vec<String>) -> Vec<String> {
    let mut unique: Vec<String> = Vec::with_capacity(warnings.len());
    for warning in warnings {
        if !unique.contains(&warning) {
            unique.push(warning);
        }
    }
    unique
}
