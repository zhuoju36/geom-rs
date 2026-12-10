//! `geom-adv`：净室高级几何算子（M4.3 平面体布尔 + M4.4 圆角/倒角/抽壳 +
//! M5.1 一般曲面布尔）。
//!
//! 设计边界：
//! - **纯 Rust API**，不依赖 sidecar/bio；曲面求交复用 `geom-nurbs`（M4.3 的
//!   S-S），B-Rep 装配复用 `geom-core` 的数据模型与 M4.1 的参数域口径；
//! - [`boolean`] 只做 **planar-faced solid** 的 union/intersection/difference
//!   （面片用 [`PlanarSolid`] 表示）；[`boolean_curved`] 把同一套语义扩展到
//!   **plane/cylinder/sphere/NURBS 混合**的封闭 Brep（交线走 M5.0 的 S-S，
//!   UV 分裂 + 平面图区域追踪 + 射线分类 + 共享边装配，见
//!   `docs/m5.1-curved-boolean.md`）；
//! - M4.4 的圆角/倒角/抽壳针对**凸平面多面体**：`fillet_edges` 生成
//!   「平面 + 圆柱」混合实体，`chamfer_edges`/`shell_solid` 仍输出平面体；
//! - M5.2 追加：`fillet_edges_variable`（沿直边线性变半径，斜圆锥有理 NURBS）、
//!   `fillet_edges_corner`（三边正交盒子角的球面八分片）、`fillet_edges_concave`
//!   （平面体凹边定半径圆角），以及 `shell_solid` 对 plane/cylinder/sphere 解析
//!   面片的一般抽壳（闭合正/负厚度 + 平面开口面 rim）；
//! - 解析不支持时（NURBS 布尔、NURBS/旋转/拉伸偏移、曲面开口等）返回显式
//!   `unsupported` 错误码，由上层回退 OCCT；
//! - 失败/退化（非流形、零体积、非水密）返回可读错误，不伪造拓扑。
//!
//! 实际用法见 [`union`] / [`intersection`] / [`difference`]，输入用
//! [`PlanarSolid::box_from_corners`] 或 [`PlanarSolid::from_brep`] 构造。
//!
//! ## 快速示例
//!
//! ```rust
//! use geom_adv::{difference, intersection, solid_volume_analytic, union, BooleanOptions, PlanarSolid};
//! use geom_core::Point3;
//!
//! let a = PlanarSolid::box_from_corners(Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 2.0, 2.0)).unwrap();
//! let b = PlanarSolid::box_from_corners(Point3::new(1.0, 0.0, 0.0), Point3::new(3.0, 2.0, 2.0)).unwrap();
//! let opts = BooleanOptions::default();
//!
//! let u = union(&a, &b, &opts).unwrap();
//! let i = intersection(&a, &b, &opts).unwrap();
//! let d = difference(&a, &b, &opts).unwrap();
//! assert!((solid_volume_analytic(&u.brep, 1e-6).unwrap() - 12.0).abs() < 1e-6);
//! assert!((solid_volume_analytic(&i.brep, 1e-6).unwrap() - 4.0).abs() < 1e-6);
//! assert!((solid_volume_analytic(&d.brep, 1e-6).unwrap() - 4.0).abs() < 1e-6);
//! ```

#![forbid(unsafe_code)]

pub mod boolean;
pub mod boolean_curved;
#[cfg(test)]
mod boolean_curved_tests;
pub mod chamfer;
mod curved;
pub mod error;
pub mod fillet;
pub mod fillet_corner;
pub mod fillet_variable;
pub mod intersect_solid;
#[cfg(test)]
mod m5_occt_compare_tests;
#[cfg(test)]
mod m5_stress_tests;
mod nurbs_fit;
#[cfg(test)]
mod p3_boolean_perf_tests;
pub mod planar;
pub mod section_curves;
pub mod shell;
mod shell_general;
pub mod solid_ops;
#[cfg(test)]
mod test_support;
mod topology;
pub mod volume;

pub use boolean::{
    boolean, count_face_pair_lines, difference, intersection, naked_edge_count, solid_reference,
    union, BooleanOp, BooleanOptions, BooleanReport, BooleanResult,
};
pub use boolean_curved::{
    boolean_curved, difference_curved, intersection_curved, trimmed_solid_area,
    trimmed_solid_volume, union_curved, CurvedBooleanOptions, CurvedBooleanReport,
    CurvedBooleanResult,
};
pub use chamfer::chamfer_edges;
pub use error::{AdvError, AdvResult};
pub use fillet::{fillet_edges, fillet_edges_concave};
pub use fillet_corner::fillet_edges_corner;
pub use fillet_variable::{fillet_edges_variable, VariableFilletOptions};
pub use intersect_solid::{curve_solid_report, surface_solid_report, SolidIntersectOptions};
pub use planar::{PlanarFace, PlanarSolid, PLANAR_TOLERANCE};
pub use section_curves::{section_curves, SectionCurvesOptions, SectionCurvesReport};
pub use shell::shell_solid;
pub use solid_ops::{offset_solid, section, thicken, OffsetError, SectionError, ThickenError};
pub use volume::{solid_area_analytic, solid_volume_analytic};
