//! 错误模型：可读错误码 + JSON 路径。
//!
//! 校验错误不 fail-fast：`Brep::validate` 收集全部错误后一次性返回，
//! 便于 sidecar 在一行输入里报告所有问题。
//! 反序列化/版本错误单独用 [`DocumentError`]。

use std::fmt;

use serde_json::Error as JsonError;

/// 单条校验错误。
///
/// `Display` 形如：`loop.not-closed at faces[2].loops[0].trims[3]: ...`
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ValidationError {
    /// 稳定错误码，例如 `index.out-of-range`、`loop.not-closed`。
    pub code: String,
    /// JSON 路径，例如 `faces[2].loops[0].trims[3]`；根级错误为空串。
    pub path: String,
    /// 面向人的中文说明。
    pub message: String,
}

impl ValidationError {
    pub fn new(
        code: impl Into<String>,
        path: impl Into<String>,
        message: impl Into<String>,
    ) -> Self {
        Self {
            code: code.into(),
            path: path.into(),
            message: message.into(),
        }
    }
}

impl fmt::Display for ValidationError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.path.is_empty() {
            write!(formatter, "{}: {}", self.code, self.message)
        } else {
            write!(
                formatter,
                "{} at {}: {}",
                self.code, self.path, self.message
            )
        }
    }
}

/// 一条 Brep 的全部校验错误。
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ValidationErrors {
    errors: Vec<ValidationError>,
}

impl ValidationErrors {
    pub fn new(errors: Vec<ValidationError>) -> Self {
        Self { errors }
    }

    pub fn as_slice(&self) -> &[ValidationError] {
        &self.errors
    }

    pub fn into_vec(self) -> Vec<ValidationError> {
        self.errors
    }

    pub fn len(&self) -> usize {
        self.errors.len()
    }

    pub fn is_empty(&self) -> bool {
        self.errors.is_empty()
    }
}

impl fmt::Display for ValidationErrors {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(formatter, "几何校验失败（{} 个错误）：", self.errors.len())?;
        for (index, error) in self.errors.iter().enumerate() {
            if index >= 8 {
                writeln!(formatter, "  … 其余 {} 个错误省略", self.errors.len() - 8)?;
                break;
            }
            writeln!(formatter, "  - {error}")?;
        }
        Ok(())
    }
}

impl std::error::Error for ValidationErrors {}

impl From<Vec<ValidationError>> for ValidationErrors {
    fn from(errors: Vec<ValidationError>) -> Self {
        Self::new(errors)
    }
}

impl IntoIterator for ValidationErrors {
    type Item = ValidationError;
    type IntoIter = std::vec::IntoIter<ValidationError>;

    fn into_iter(self) -> Self::IntoIter {
        self.errors.into_iter()
    }
}

/// 文档格式/版本/JSON 解析错误。
#[derive(Debug)]
pub enum DocumentError {
    /// JSON 语法或类型错误。
    Json(JsonError),
    /// 不是 `format:"bio-geom"`。
    UnknownFormat { found: String },
    /// 版本高于当前内核支持。
    UnsupportedVersion { found: u32, supported: u32 },
    /// 其他格式问题（如字段为空）。
    Invalid(String),
}

impl fmt::Display for DocumentError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Json(error) => write!(formatter, "JSON 解析失败：{error}"),
            Self::UnknownFormat { found } => write!(
                formatter,
                "不支持的格式标记 format={found:?}（期望 \"bio-geom\"）"
            ),
            Self::UnsupportedVersion { found, supported } => write!(
                formatter,
                "文档版本 version={found} 高于当前支持版本 {supported}"
            ),
            Self::Invalid(message) => write!(formatter, "文档格式无效：{message}"),
        }
    }
}

impl std::error::Error for DocumentError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Json(error) => Some(error),
            _ => None,
        }
    }
}

impl From<JsonError> for DocumentError {
    fn from(error: JsonError) -> Self {
        Self::Json(error)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn display_contains_code_and_path() {
        let error = ValidationError::new(
            "loop.not-closed",
            "faces[2].loops[0].trims[3]",
            "trim 终点与下一条 trim 起点距离超容差",
        );
        assert_eq!(
            error.to_string(),
            "loop.not-closed at faces[2].loops[0].trims[3]: trim 终点与下一条 trim 起点距离超容差"
        );
    }

    #[test]
    fn display_omits_empty_path() {
        let error = ValidationError::new("tolerance.non-positive", "", "容差必须为正");
        assert_eq!(error.to_string(), "tolerance.non-positive: 容差必须为正");
    }

    #[test]
    fn collects_and_truncates_display() {
        let errors: Vec<_> = (0..10)
            .map(|index| ValidationError::new("x", format!("faces[{index}]"), "bad"))
            .collect();
        let display = ValidationErrors::new(errors).to_string();
        assert!(display.contains("10 个错误"));
        assert!(display.contains("其余 2 个错误省略"));
    }
}
