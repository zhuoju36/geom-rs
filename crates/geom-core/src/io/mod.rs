//! IO 适配层。
//!
//! M0 只包含 C++ `3dm-sidecar` 的 `kind:"brep"` JSON 行的读写；
//! 3dm 二进制格式仍由 OpenNURBS sidecar 负责，Rust 侧不实现 3dm 二进制 IO。

pub mod three_dm;

pub use three_dm::{
    import_line, import_value, to_three_dm_json, to_three_dm_value, ImportedBrep, ThreeDmError,
};
