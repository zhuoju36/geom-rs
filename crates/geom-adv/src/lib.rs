//! `geom-adv`：净室高级几何算子（M4.3 起：S-S 驱动的平面体布尔）。
//!
//! 设计边界：
//! - **纯 Rust API**，不依赖 sidecar/bio；曲面求交复用 `geom-nurbs`（M4.3 的
//!   S-S），B-Rep 装配复用 `geom-core` 的数据模型与 M4.1 的参数域口径；
//! - 目前只做 **planar-faced solid** 的 union/intersection/difference：输入
//!   所有面必须是平面，面片用 [`PlanarSolid`] 表示（可从 Brep 提取/导出）；
//! - 解析不支持时（NURBS/圆柱面布尔、带孔平面面等）返回显式 `unsupported`
//!   错误码，由上层回退 OCCT（M5 再做 NURBS 布尔）；
//! - 失败/退化（非流形、零体积、非水密）返回可读错误，不伪造拓扑。
//!
//! 实际用法见 [`union`] / [`intersection`] / [`difference`]，输入用
//! [`PlanarSolid::box_from_corners`] 或 [`PlanarSolid::from_brep`] 构造。

#![forbid(unsafe_code)]

pub mod boolean;
pub mod error;
pub mod planar;

pub use boolean::{
    boolean, count_face_pair_lines, difference, intersection, naked_edge_count, solid_reference,
    union, BooleanOp, BooleanOptions, BooleanReport, BooleanResult,
};
pub use error::{AdvError, AdvResult};
pub use planar::{PlanarFace, PlanarSolid, PLANAR_TOLERANCE};
