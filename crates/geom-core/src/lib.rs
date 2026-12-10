//! `geom-core`：几何内核 M0 数据模型、校验、版本化 JSON 与 3dm 中性结构适配。
//!
//! 设计边界：
//! - 只做**存储 + 一致性校验 + 序列化**，不做曲面求值/求交/布尔/三角化；
//! - 数据模型按 OpenNURBS `ON_Brep` 语义组织，3dm 二进制 IO 仍由 C++ sidecar 负责；
//! - 中性 JSON 带 `format:"bio-geom"` 与 `version:1`，字段 camelCase；
//! - 未知 JSON 字段忽略（向前兼容），`format`/`version` 严格校验。
//!
//! ## 快速示例
//!
//! ```rust
//! use geom_core::{Brep, BrepDocument, FORMAT, VERSION};
//!
//! let doc = BrepDocument::new(Brep::default());
//! assert_eq!(doc.format(), FORMAT);
//! assert_eq!(doc.version(), VERSION);
//! doc.validate().unwrap();
//!
//! let json = doc.to_json_string().unwrap();
//! let roundtrip = BrepDocument::from_json_str(&json).unwrap();
//! assert_eq!(roundtrip, doc);
//! ```

#![forbid(unsafe_code)]

pub mod brep;
pub mod codes;
pub mod curve;
pub mod document;
pub mod error;
pub mod io;
pub mod math;
pub mod surface;
pub mod tolerance;
pub mod validate;

pub use brep::{
    Brep, BrepFlags, Edge, Face, FaceAttributes, Loop, LoopKind, NaturalDomain, Shell, Trim,
    TrimHistory, Vertex,
};
pub use curve::{
    ArcCurve, Curve, EllipseCurve, LineCurve, NurbsCurve, PolyCurve, PolyCurveContinuity,
    PolylineCurve,
};
pub use document::{BrepDocument, FORMAT, VERSION};
pub use error::{DocumentError, ValidationError, ValidationErrors};
pub use math::{plane_basis, Box3, Point2, Point3, Transform, Vec3};
pub use surface::{
    ConeSurface, CylinderSurface, ExtrusionSurface, NurbsSurface, PlaneSurface, RevolutionSurface,
    SphereSurface, Surface, TorusSurface,
};
pub use tolerance::Tolerance;

/// 当前 M0 的 crate 版本（与 Cargo.toml 同步）。
pub const CRATE_VERSION: &str = env!("CARGO_PKG_VERSION");
