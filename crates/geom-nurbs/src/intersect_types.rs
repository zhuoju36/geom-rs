//! 求交统一出口（P0）：把三种求交的异构输出收敛到同一组类型。
//!
//! 背景：本 crate 历史上有三类求交 API，返回结构互不一致：
//!
//! | 旧 API | 旧返回类型 | 几何形态 |
//! | --- | --- | --- |
//! | [`crate::intersect_curves`] | `Vec<CurveCurveHit>` | 离散交点（u, v） |
//! | [`crate::intersect_curve_surface`] | `Vec<CurveSurfaceHit>` | 离散交点（t, u, v） |
//! | [`crate::intersect_surface_surface`] | [`crate::SsResult`] | 参数化交线（采样点列 + 闭式描述） |
//!
//! 本模块只做**类型适配**：定义统一的 [`IntersectionReport`] /
//! [`IntersectionCurve`] / [`IntersectionPoint`]，并提供三个 `*_report`
//! 适配器，把旧输出原样搬进统一结构。
//!
//! **不改变数值行为**：适配器逐字段复制旧结果（点、参数、`closed`、
//! `approximate`、`analytic`、`warnings`），不重新求交、不重采样、不排序、
//! 不去重、不夹取。旧函数保持原样、语义不变，仍可继续使用；需要统一出口
//! 的调用方（P1–P5 的求交缺口）改用本模块。
//!
//! # 字段映射与已知限制
//!
//! ## [`IntersectionPoint`]
//!
//! - 曲线-曲线：[`curve_curve_report`] 取旧 `CurveCurveHit`：
//!   `point = point_a`（**第一条曲线**上的点；`point_b` 与它相距
//!   `distance <= tolerance`），`parameter_a = u`，`parameter_b = v`。
//! - 曲线-曲面：[`curve_surface_report`] 取旧 `CurveSurfaceHit`：
//!   `point = point`（曲线上的求值点），`parameter_a = t`（曲线参数），
//!   `parameter_b = u`（曲面 u 参数）。
//! - **限制 1**：统一 `IntersectionPoint` 只容纳两个参数。曲线-曲面还有
//!   曲面 `v` 参数，旧输出里有、统一类型里表达不了，因此被丢弃；需要 `v`
//!   的调用方请直接使用 [`crate::intersect_curve_surface`] 的
//!   `CurveSurfaceHit`。
//! - **限制 2**：旧的曲线-曲线输出**没有**相切/横截判定，无法区分
//!   `transverse`，适配器统一填 `true`（并在此注明）。曲线-曲面的
//!   `transverse` 逐点来自旧 `CurveSurfaceHit::transverse`。
//!
//! ## [`IntersectionCurve`]
//!
//! - 目前只有曲面-曲面有连续交线输出：[`surface_surface_report`] 把旧
//!   [`crate::IntersectionCurve`]（`surface_surface` 模块的同名类型）逐条
//!   转换：`points = point_list()`（世界坐标，闭曲线不重复首点，与旧输出
//!   一致），`closed` / `approximate` 原样复制。
//! - `analytic`：旧 `approximate = false`（有闭式几何）时填
//!   `Some(kind.as_str())`，即 `"line"` / `"circle"` / `"ellipse"` /
//!   `"conic"`；`approximate = true`（只有采样表示）时为 `None`。这里刻意
//!   只保留**类型名**，具体闭式参数（圆心/半径/直线原点和方向）仍留在旧
//!   [`crate::SsAnalytic`] 里，统一类型不复制，避免两套几何真值漂移。
//! - `provenance`：适配器一律填 `None`。适配器只知道"第 0/1 张输入面"，
//!   但该字段语义是上层（装配/特征）的实体下标，按结构体文档"上层按需填"
//!   留给调用方。
//! - 曲线-曲线、曲线-曲面不产生交线，因此 [`IntersectionReport::curves`]
//!   为空。
//!
//! ## 错误与 warning
//!
//! 三个适配器都是**全函数**（`-> IntersectionReport`）：旧 API 返回
//! `Err(..)` 时，错误文本以 `"error: "` 前缀放进
//! [`IntersectionReport::warnings`]，其余字段为空（不 panic、不伪造几何）。
//! 旧 API 已有的 warning 原样收集，不重排、不改写。
//! 曲面-曲面的"不支持"组合由旧 `SsResult::supported = false` 表达，其原因
//! 本身就在 `warnings` 里（`unsupported` / `invalid-options` 等前缀），
//! 统一报告不再单独保留 `supported` 标志。

use geom_core::{Curve, NurbsCurve, Point3, Surface};

use crate::curve_surface::{intersect_curve_surface_report, IntersectOptions};
use crate::intersect::{intersect_curves, IntersectionOptions};
use crate::surface_surface::{intersect_surface_surface, SsOptions};

/// 一条交线：参数化点列（世界坐标）。
///
/// 与 [`crate::surface_surface::IntersectionCurve`] 同名但**不同**：旧类型
/// 保存每条采样点的两张曲面参数（`u1/v1/u2/v2`）和精度统计，本类型只保留
/// 统一出口所需的 3D 几何与语义标签。
#[derive(Clone, Debug, PartialEq)]
pub struct IntersectionCurve {
    /// 世界坐标采样点列。
    pub points: Vec<Point3>,
    /// 是否闭环。
    pub closed: bool,
    /// 数值解（非闭式）时为 `true`。
    pub approximate: bool,
    /// 闭式时给解析类型名（如 `"circle"` / `"line"`），数值为 `None`。
    pub analytic: Option<&'static str>,
    /// 来源（如两张面的下标），上层按需填；适配器一律填 `None`。
    pub provenance: Option<(usize, usize)>,
}

/// 一个交点（零维求交）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IntersectionPoint {
    /// 交点的世界坐标。
    ///
    /// 曲线-曲线取第一条曲线上的点；曲线-曲面取曲线上的求值点。
    pub point: Point3,
    /// 第一个参数（曲线-曲线：第一条曲线参数 `u`；曲线-曲面：曲线参数 `t`）。
    pub parameter_a: f64,
    /// 第二个参数（曲线-曲线：第二条曲线参数 `v`；曲线-曲面：曲面 `u`）。
    pub parameter_b: f64,
    /// 是否横截（`false` = 相切/奇异）。
    ///
    /// 曲线-曲面逐点来自旧输出；曲线-曲线旧输出没有该信息，统一固定 `true`
    /// （见模块文档"已知限制"）。
    pub transverse: bool,
}

/// 统一求交报告：零维交点 + 一维交线 + 诊断 warning。
///
/// 这是三种求交的**统一出口**，不改变任何数值：字段直接来自旧输出。
#[derive(Clone, Debug, Default, PartialEq)]
pub struct IntersectionReport {
    /// 一维交线（参数化点列）；零维求交时为空。
    pub curves: Vec<IntersectionCurve>,
    /// 零维交点；一维求交时为空。
    pub points: Vec<IntersectionPoint>,
    /// 可读 warning（旧 warning 原样收集；旧 API 的错误以 `"error: "` 前缀
    /// 追加在这里）。
    pub warnings: Vec<String>,
}

/// 曲线-曲线求交的统一报告适配器。
///
/// 调用 [`intersect_curves`] 后把每个 `CurveCurveHit` 转成
/// [`IntersectionPoint`]：`point = point_a`、`parameter_a = u`、
/// `parameter_b = v`、`transverse = true`（旧输出无相切判定，详见模块文档）。
/// 不产生交线，`curves` 为空；旧 API 无 warning 通道，`warnings` 只在
/// 出错时包含 `"error: ..."`。
///
/// 旧 [`intersect_curves`] 保持原样、语义不变。
pub fn curve_curve_report(
    first: &NurbsCurve,
    second: &NurbsCurve,
    options: IntersectionOptions,
) -> IntersectionReport {
    match intersect_curves(first, second, options) {
        Ok(hits) => IntersectionReport {
            curves: Vec::new(),
            points: hits
                .into_iter()
                .map(|hit| IntersectionPoint {
                    point: hit.point_a,
                    parameter_a: hit.u,
                    parameter_b: hit.v,
                    // 旧曲线-曲线输出没有横截/相切分类，只能按契约填 true。
                    transverse: true,
                })
                .collect(),
            warnings: Vec::new(),
        },
        Err(error) => IntersectionReport {
            curves: Vec::new(),
            points: Vec::new(),
            warnings: vec![format!("error: {error}")],
        },
    }
}

/// 曲线-曲面求交的统一报告适配器。
///
/// 调用 [`intersect_curve_surface_report`]（与
/// [`crate::intersect_curve_surface`] 同一实现，保留 warning 通道）后把每个
/// `CurveSurfaceHit` 转成 [`IntersectionPoint`]：`point = point`、
/// `parameter_a = t`、`parameter_b = u`、`transverse = hit.transverse`。
/// 曲面 `v` 参数统一类型容纳不下，被丢弃（见模块文档"已知限制"）。
/// 不产生交线，`curves` 为空；旧输出无交点时仍保留其 warning（重合/未收敛
/// 等）。
///
/// 旧 `intersect_curve_surface` / `intersect_curve_surface_report` 保持原样、
/// 语义不变。
pub fn curve_surface_report(
    curve: &Curve,
    surface: &Surface,
    options: &IntersectOptions,
) -> IntersectionReport {
    match intersect_curve_surface_report(curve, surface, options) {
        Ok(report) => IntersectionReport {
            curves: Vec::new(),
            points: report
                .hits
                .into_iter()
                .map(|hit| IntersectionPoint {
                    point: hit.point,
                    parameter_a: hit.t,
                    parameter_b: hit.u,
                    transverse: hit.transverse,
                })
                .collect(),
            warnings: report.warnings,
        },
        Err(error) => IntersectionReport {
            curves: Vec::new(),
            points: Vec::new(),
            warnings: vec![format!("error: {error}")],
        },
    }
}

/// 曲面-曲面求交的统一报告适配器。
///
/// 调用 [`intersect_surface_surface`] 后把每条旧
/// [`crate::surface_surface::IntersectionCurve`] 转成统一
/// [`IntersectionCurve`]：`points` 逐点取旧 `point_list()`（世界坐标，
/// 闭曲线不重复首点），`closed` / `approximate` 原样复制，`analytic` 在
/// `approximate = false` 时取旧 `kind.as_str()`（`"line"` / `"circle"` /
/// `"ellipse"` / `"conic"`）、否则 `None`，`provenance` 留 `None`。
/// 旧 `SsResult::warnings` 原样进入 `warnings`；`supported` 标志不保留
/// （不支持的原因已在 warning 里）。
///
/// 旧 [`intersect_surface_surface`] 保持原样、语义不变。
pub fn surface_surface_report(
    first: &Surface,
    second: &Surface,
    options: &SsOptions,
) -> IntersectionReport {
    let result = intersect_surface_surface(first, second, options);
    IntersectionReport {
        curves: result
            .curves
            .into_iter()
            .map(|curve| IntersectionCurve {
                points: curve.point_list(),
                closed: curve.closed,
                approximate: curve.approximate,
                analytic: if curve.approximate {
                    // 只有采样表示（数值解），没有闭式类型名。
                    None
                } else {
                    Some(curve.kind.as_str())
                },
                // 上层（装配/特征）才知道实体下标；适配器不臆造。
                provenance: None,
            })
            .collect(),
        points: Vec::new(),
        warnings: result.warnings,
    }
}
