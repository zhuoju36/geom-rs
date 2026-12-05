//! `geom-ops` 错误：稳定错误码 + 可读中文说明。

use std::fmt;

/// 编辑算子错误。
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OpsError {
    /// 稳定错误码，例如 `join.gap`、`split.domain`。
    pub code: &'static str,
    /// 面向人的中文说明。
    pub message: String,
}

impl OpsError {
    pub fn new(code: &'static str, message: impl Into<String>) -> Self {
        Self {
            code,
            message: message.into(),
        }
    }
}

impl fmt::Display for OpsError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{}: {}", self.code, self.message)
    }
}

impl std::error::Error for OpsError {}

impl From<geom_nurbs::NurbsError> for OpsError {
    fn from(error: geom_nurbs::NurbsError) -> Self {
        Self {
            code: error.code,
            message: error.message,
        }
    }
}

/// 便捷结果类型。
pub type OpsResult<T> = Result<T, OpsError>;
