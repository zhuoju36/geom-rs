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
//!   sphere-sphere、cylinder-cylinder）。
//! - M5.0：一般曲面 S-S 求交（`ss_numeric` 数值内核）：NURBS 按结点/重数拆
//!   Bezier patch（控制点凸包 BVH 剔除）→ patch 采样种子（距离 + 法向夹角）→
//!   切向 `n1×n2` 的 RK2 预估-校正 marching（自适应步长）→ 两曲面 4 变量
//!   Newton/LM 投影（3 方程 4 未知 + 最小范数步）→ 拼接/闭环/去重；支持
//!   NURBS/NURBS、NURBS/解析、旋转/拉伸组合，残差 ≤ `tolerance`（默认 1e-8，
//!   实测 ~1e-13），相切/重合/退化只给 warning、不伪造曲线。
//! - P0：**统一求交出口**（[`intersect_types::IntersectionReport`] + 三个
//!   `*_report` 适配器）把上述三种求交的异构输出收敛到同一组类型；只做类型
//!   适配，不改数值，旧函数保持原样、语义不变。
//! - P5：**曲线自交检测**（[`curve_self_intersections`]）：复用自适应折线化 +
//!   [`curve_surface::Bvh`] 粗筛 + [`intersect_curves`] 子曲线精化（相切时退到
//!   距离极小化）；`curves` 恒空，`points` 给同一曲线上的两个参数且
//!   `parameter_a < parameter_b`，相切自触标 `transverse=false` 并给 warning，
//!   完全重合区间只给 warning，闭环接缝不算自交。
//! - 曲线公开 API（R8）：过点**精确**插值（弦长参数化，周期 B 样条）、三点
//!   圆弧、曲线**紧**包围盒（Line/Polyline 精确、Arc/Ellipse 解析极值角、
//!   NURBS 采样 + 导数零点细化、PolyCurve 逐段并集；不用控制点凸包）、按
//!   弧长等分（段数 / 间距 + 余数）、按弦高自适应采样。
//!
//! 限制：
//! - 曲线-曲面求交只枚举离散横截/相切点；曲线整体落在曲面上（重合）不返回
//!   连续交线；部分重合/极端相切跳过并计入 warning，不伪造交点；
//! - 曲线-曲线求交只保证横截相交；相切/重合交线不保证能枚举；
//! - 面积只对张量积参数域做积分，裁剪区域由调用方给参数矩形；
//! - `cone` 的参数化沿用 OpenNURBS 的 `(u, v)` 约定，未在真实 3dm 上验证；
//! - 一般曲面 S-S 数值求交只处理**未裁剪**曲面：交线在参数域/人工窗口边界
//!   截断时 `bounded=false` 并给 `truncated`/`unbounded` warning；相切邻域
//!   可能整段跳过（`tangent`/`tangential`），裁剪与布尔由 M5.1 负责；
//! - R1 类型化曲线：`Ellipse` 解析求值/导数/弧长/最近点/精确 NURBS 转换；
//!   `PolyCurve` 段映射、G0/G1 检查、逐段弧长/最近点、升次拼接单 NURBS；
//!   `typed_from_nurbs` 只做**结构 + 容差验证**的精确类型识别，自由 NURBS
//!   返回 `None`（不拟合、不硬转）。
//!
//! ## 快速示例
//!
//! 曲线求值与弧长：
//!
//! ```rust
//! use geom_core::{NurbsCurve, Point3};
//! use geom_nurbs::{arc_length, evaluate};
//!
//! let line = NurbsCurve {
//!     reversed: false,
//!     degree: 1,
//!     knots: vec![0.0, 0.0, 1.0, 1.0],
//!     control_points: vec![Point3::new(0.0, 0.0, 0.0), Point3::new(3.0, 4.0, 0.0)],
//!     weights: vec![],
//!     rational: false,
//!     closed: false,
//!     periodic: false,
//! };
//! let mid = evaluate(&line, 0.5).unwrap();
//! assert!((mid.x - 1.5).abs() < 1e-12 && (mid.y - 2.0).abs() < 1e-12);
//! assert!((arc_length(&line, 1e-9).unwrap() - 5.0).abs() < 1e-9);
//! ```
//!
//! 曲面-曲面解析求交：
//!
//! ```rust
//! use geom_core::{PlaneSurface, Point3, Surface, Vec3};
//! use geom_nurbs::{intersect_surface_surface, SsOptions};
//!
//! let xy = Surface::Plane(PlaneSurface {
//!     origin: Point3::new(0.0, 0.0, 0.0),
//!     normal: Vec3::new(0.0, 0.0, 1.0),
//!     x_axis: Vec3::new(1.0, 0.0, 0.0),
//! });
//! let xz = Surface::Plane(PlaneSurface {
//!     origin: Point3::new(0.0, 0.0, 0.0),
//!     normal: Vec3::new(0.0, 1.0, 0.0),
//!     x_axis: Vec3::new(1.0, 0.0, 0.0),
//! });
//! let res = intersect_surface_surface(&xy, &xz, &SsOptions::default());
//! assert!(res.supported);
//! assert_eq!(res.curves.len(), 1);
//! ```

#![forbid(unsafe_code)]

pub mod basis;
pub mod bounds;
pub mod construct;
pub mod curve;
pub mod curve_surface;
pub mod divide;
pub mod ellipse;
pub mod error;
pub mod gauss;
pub mod intersect;
pub mod intersect_types;
pub mod knot;
pub mod polycurve;
pub mod reparam;
pub mod sampling;
pub mod self_intersect;
pub mod surface;
pub mod surface_patch;
pub mod surface_surface;

mod ss_numeric;
pub mod typed;

pub use bounds::curve_bounds;
pub use construct::{arc_from_three_points, interpolate_points};
pub use curve::{
    adaptive_polyline, any_domain, arc_length, arc_length_any, arc_length_between, closest_point,
    curve_domain, derivatives, derivatives_any, evaluate, evaluate_any, tangent_any, to_nurbs,
    CurvePolyline, CurveProjection, PolylineOptions, ProjectionOptions,
};
pub use curve_surface::{
    intersect_curve_surface, intersect_curve_surface_report, CurveSurfaceHit, IntersectError,
    IntersectOptions, IntersectReport,
};
pub use divide::{divide_curve_by_count, divide_curve_by_distance};
pub use error::{NurbsError, NurbsResult};
pub use intersect::{intersect_curves, CurveCurveHit, IntersectionOptions};
pub use intersect_types::{
    curve_curve_report, curve_surface_report, surface_surface_report, IntersectionPoint,
    IntersectionReport,
};
// 统一交线类型在 crate 根以 `UnifiedIntersectionCurve` 导出：`IntersectionCurve`
// 这个名字已被 `surface_surface` 的旧类型占用（旧 API 语义必须保持不变）；
// 完整路径仍为 `intersect_types::IntersectionCurve`。
pub use intersect_types::IntersectionCurve as UnifiedIntersectionCurve;
pub use knot::{insert_knot, insert_knot_times, remove_knot, split};
pub use reparam::{
    domain_is_natural, normalize_domain, normalize_surface_domain, reparameterize_curve,
    reparameterize_curve_with_plan, reparameterize_surface, reparameterize_surface_with_plan,
    surface_domain_is_natural, ReparameterizePlan,
};
pub use sampling::sample_curve_by_chord;
pub use self_intersect::{curve_self_intersections, SelfIntersectOptions};
pub use surface::{
    area, evaluate_surface, surface_derivatives, surface_domain, surface_normal, SurfacePartials,
};
pub use surface_patch::{SurfaceBounds, SurfacePatch, SurfacePatchSet};
pub use surface_surface::{
    intersect_surface_surface, supports_surface_surface, IntersectionCurve, SsAnalytic,
    SsCurveKind, SsOptions, SsResult, SsSample,
};
pub use typed::typed_from_nurbs;
