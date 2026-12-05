//! `geom-adv` 错误：稳定错误码 + 可读中文说明。
//!
//! 与 `geom-ops` / `geom-nurbs` 保持一致：**不伪造**。退化几何、非流形拓扑、
//! 超出当前能力（NURBS 曲面布尔等）都返回可读错误，由上层决定回退 OCCT。

use std::fmt;

/// 高级算子错误。
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AdvError {
    /// 稳定错误码，例如 `boolean.non-manifold`、`planar.unsupported`。
    pub code: &'static str,
    /// 面向人的中文说明。
    pub message: String,
}

impl AdvError {
    pub fn new(code: &'static str, message: impl Into<String>) -> Self {
        Self {
            code,
            message: message.into(),
        }
    }
}

impl fmt::Display for AdvError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{}: {}", self.code, self.message)
    }
}

impl std::error::Error for AdvError {}

impl From<geom_ops::OpsError> for AdvError {
    fn from(error: geom_ops::OpsError) -> Self {
        Self {
            code: error.code,
            message: error.message,
        }
    }
}

impl From<geom_nurbs::NurbsError> for AdvError {
    fn from(error: geom_nurbs::NurbsError) -> Self {
        Self {
            code: error.code,
            message: error.message,
        }
    }
}

/// 便捷结果类型。
pub type AdvResult<T> = Result<T, AdvError>;
