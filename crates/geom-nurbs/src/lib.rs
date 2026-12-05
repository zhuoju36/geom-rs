//! `geom-nurbs`：自研的 NURBS 求值/微分/积分与求交基础库
//! （M2-A 求值 + M4.0 曲线-曲面求交）。
//!
//! 设计边界：
//! - **净室实现**：算法来自公开的 B-spline/NURBS 数学定义（de Boor、Boehm
//!   结点插入、Gauss-Legendre 积分），不读取/复制 OCCT 源码；
//! - 只依赖 `geom-core` 的中性数据结构（`NurbsCurve` / `NurbsSurface` /
//!   `Surface`），不反向依赖网格或 sidecar；
//! - 有理曲线/曲面的控制点在 `geom-core` 里是**欧氏坐标** + 权重，求值时再
//!   升到齐次空间（`w` 分量）；见 `docs/schema.md` 与 `geom_core::io::three_dm`。
//!
//! 覆盖：
//! - 曲线：domain/周期处理、de Boor 求值、1/2 阶导数、弧长（自适应 Gauss）、
//!   最近点（采样 + Newton）、自适应折线化（弦高/角度）、结点插入与分裂；
//! - 曲面：de Boor 求值、u/v 偏导、法向、面积（Gauss）、周期处理；
//!   `plane/cylinder/cone/sphere/torus/revolution/extrusion` 也提供解析参数化，
//!   供三角化裁剪使用；
//! - P1：曲线-曲线求交（区间/折线初值 + Newton 精化），报告残差；
//! - M4.0：曲线-曲面求交（自适应折线 + 曲面 u/v 网格/BVH 粗筛 + 3×3
//!   Newton/LM 精化；相切/奇异标 `transverse=false`，重合只给 warning）。
//! - M4.3：曲面-曲面求交（解析优先：plane-plane/cylinder/cone/sphere/torus、
//!   sphere-sphere、cylinder-cylinder；一般曲面显式 `unsupported`，M5 再做）。
//!
//! 限制：
//! - 曲线-曲面求交只枚举离散横截/相切点；曲线整体落在曲面上（重合）不返回
//!   连续交线；部分重合/极端相切跳过并计入 warning，不伪造交点；
//! - 曲线-曲线求交只保证横截相交；相切/重合交线不保证能枚举；
//! - 面积只对张量积参数域做积分，裁剪区域由调用方给参数矩形；
//! - `cone` 的参数化沿用 OpenNURBS 的 `(u, v)` 约定，未在真实 3dm 上验证。

#![forbid(unsafe_code)]

pub mod basis;
pub mod curve;
pub mod curve_surface;
pub mod error;
pub mod gauss;
pub mod intersect;
pub mod knot;
pub mod surface;
pub mod surface_surface;

pub use curve::{
    adaptive_polyline, any_domain, arc_length, arc_length_between, closest_point, curve_domain,
    derivatives, evaluate, evaluate_any, tangent_any, to_nurbs, CurvePolyline, CurveProjection,
    PolylineOptions, ProjectionOptions,
};
pub use curve_surface::{
    intersect_curve_surface, intersect_curve_surface_report, CurveSurfaceHit, IntersectError,
    IntersectOptions, IntersectReport,
};
pub use error::{NurbsError, NurbsResult};
pub use intersect::{intersect_curves, CurveCurveHit, IntersectionOptions};
pub use knot::{insert_knot, insert_knot_times, split};
pub use surface::{
    area, evaluate_surface, surface_derivatives, surface_domain, surface_normal, SurfacePartials,
};
pub use surface_surface::{
    intersect_surface_surface, supports_surface_surface, IntersectionCurve, SsAnalytic,
    SsCurveKind, SsOptions, SsResult, SsSample,
};
