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
//! - `cone` 的参数化沿用 OpenNURBS 的 `(u, v)` 约定，未在真实 3dm 上验证；
//! - R1 类型化曲线：`Ellipse` 解析求值/导数/弧长/最近点/精确 NURBS 转换；
//!   `PolyCurve` 段映射、G0/G1 检查、逐段弧长/最近点、升次拼接单 NURBS；
//!   `typed_from_nurbs` 只做**结构 + 容差验证**的精确类型识别，自由 NURBS
//!   返回 `None`（不拟合、不硬转）。

#![forbid(unsafe_code)]

pub mod basis;
pub mod curve;
pub mod curve_surface;
pub mod ellipse;
pub mod error;
pub mod gauss;
pub mod intersect;
pub mod knot;
pub mod polycurve;
pub mod reparam;
pub mod surface;
pub mod surface_surface;
pub mod typed;

pub use curve::{
    adaptive_polyline, any_domain, arc_length, arc_length_any, arc_length_between, closest_point,
    curve_domain, derivatives, derivatives_any, evaluate, evaluate_any, tangent_any, to_nurbs,
    CurvePolyline, CurveProjection, PolylineOptions, ProjectionOptions,
};
pub use curve_surface::{
    intersect_curve_surface, intersect_curve_surface_report, CurveSurfaceHit, IntersectError,
    IntersectOptions, IntersectReport,
};
pub use error::{NurbsError, NurbsResult};
pub use intersect::{intersect_curves, CurveCurveHit, IntersectionOptions};
pub use knot::{insert_knot, insert_knot_times, split};
pub use reparam::{
    domain_is_natural, normalize_domain, normalize_surface_domain, reparameterize_curve,
    reparameterize_curve_with_plan, reparameterize_surface, reparameterize_surface_with_plan,
    surface_domain_is_natural, ReparameterizePlan,
};
pub use surface::{
    area, evaluate_surface, surface_derivatives, surface_domain, surface_normal, SurfacePartials,
};
pub use surface_surface::{
    intersect_surface_surface, supports_surface_surface, IntersectionCurve, SsAnalytic,
    SsCurveKind, SsOptions, SsResult, SsSample,
};
pub use typed::typed_from_nurbs;
