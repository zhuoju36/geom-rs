//! `geom-nurbs` 错误：稳定错误码 + 可读中文说明。

use std::fmt;

/// NURBS 运算错误。
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NurbsError {
    /// 稳定错误码，例如 `curve.degree`、`curve.domain`。
    pub code: &'static str,
    /// 面向人的中文说明。
    pub message: String,
}

impl NurbsError {
    pub fn new(code: &'static str, message: impl Into<String>) -> Self {
        Self {
            code,
            message: message.into(),
        }
    }
}

impl fmt::Display for NurbsError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{}: {}", self.code, self.message)
    }
}

impl std::error::Error for NurbsError {}

/// 便捷结果类型。
pub type NurbsResult<T> = Result<T, NurbsError>;
