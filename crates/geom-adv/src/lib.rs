//! `geom-adv`：净室高级几何算子（M4.3 平面体布尔 + M4.4 圆角/倒角/抽壳）。
//!
//! 设计边界：
//! - **纯 Rust API**，不依赖 sidecar/bio；曲面求交复用 `geom-nurbs`（M4.3 的
//!   S-S），B-Rep 装配复用 `geom-core` 的数据模型与 M4.1 的参数域口径；
//! - 布尔只做 **planar-faced solid** 的 union/intersection/difference：输入
//!   所有面必须是平面，面片用 [`PlanarSolid`] 表示（可从 Brep 提取/导出）；
//! - M4.4 的圆角/倒角/抽壳针对**凸平面多面体**：`fillet_edges` 生成
//!   「平面 + 圆柱」混合实体，`chamfer_edges`/`shell_solid` 仍输出平面体；
//! - 解析不支持时（NURBS 布尔、变半径/角部圆角、凹多面体/带孔面抽壳等）返回
//!   显式 `unsupported` 错误码，由上层回退 OCCT（M5）；
//! - 失败/退化（非流形、零体积、非水密）返回可读错误，不伪造拓扑。
//!
//! 实际用法见 [`union`] / [`intersection`] / [`difference`]，输入用
//! [`PlanarSolid::box_from_corners`] 或 [`PlanarSolid::from_brep`] 构造。

#![forbid(unsafe_code)]

pub mod boolean;
pub mod chamfer;
mod curved;
pub mod error;
pub mod fillet;
pub mod planar;
pub mod shell;
#[cfg(test)]
mod test_support;
mod topology;

pub use boolean::{
    boolean, count_face_pair_lines, difference, intersection, naked_edge_count, solid_reference,
    union, BooleanOp, BooleanOptions, BooleanReport, BooleanResult,
};
pub use chamfer::chamfer_edges;
pub use error::{AdvError, AdvResult};
pub use fillet::fillet_edges;
pub use planar::{PlanarFace, PlanarSolid, PLANAR_TOLERANCE};
pub use shell::shell_solid;
