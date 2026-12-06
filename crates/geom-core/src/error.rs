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

    #[test]
    fn collection_accessors_and_iteration() {
        let errors = ValidationErrors::new(vec![
            ValidationError::new("a", "faces[0]", "第一条"),
            ValidationError::new("b", "", "第二条"),
        ]);
        assert_eq!(errors.len(), 2);
        assert!(!errors.is_empty());
        assert_eq!(errors.as_slice()[0].code, "a");
        assert_eq!(errors.as_slice()[1].path, "");

        // IntoIterator 按下标顺序逐个产出。
        let codes: Vec<String> = errors.clone().into_iter().map(|error| error.code).collect();
        assert_eq!(codes, vec!["a", "b"]);

        // From<Vec<_>> 与 into_vec 互逆。
        let vector = errors.clone().into_vec();
        assert_eq!(ValidationErrors::from(vector), errors);

        // 空集合的边界。
        let empty = ValidationErrors::new(Vec::new());
        assert!(empty.is_empty());
        assert_eq!(empty.len(), 0);
        assert!(empty.to_string().contains("0 个错误"));
    }

    #[test]
    fn display_lists_at_most_eight_errors() {
        // 恰好 8 条：不应出现省略行，8 条全部列出。
        let eight: Vec<_> = (0..8)
            .map(|index| ValidationError::new("x", format!("faces[{index}]"), "bad"))
            .collect();
        let display = ValidationErrors::new(eight).to_string();
        assert_eq!(display.lines().count(), 9, "标题 + 8 条错误：{display}");
        assert!(!display.contains("省略"));
        for index in 0..8 {
            assert!(display.contains(&format!("faces[{index}]")), "{display}");
        }
    }

    #[test]
    fn validation_errors_is_std_error_without_source() {
        use std::error::Error as _;
        let errors = ValidationErrors::new(vec![ValidationError::new("x", "", "bad")]);
        assert!(errors.source().is_none());
        // 可被当作 Box<dyn Error> 传播。
        let boxed: Box<dyn std::error::Error> = Box::new(errors);
        assert!(boxed.to_string().contains("几何校验失败"));
    }

    #[test]
    fn document_error_display_and_source() {
        use std::error::Error as _;

        let json_error: JsonError = serde_json::from_str::<serde_json::Value>("{bad").unwrap_err();
        let document_error = DocumentError::from(json_error);
        assert!(matches!(document_error, DocumentError::Json(_)));
        assert!(
            document_error.to_string().contains("JSON 解析失败"),
            "{document_error}"
        );
        assert!(document_error.source().is_some(), "JSON 错误应保留 source");

        let unknown = DocumentError::UnknownFormat {
            found: "other".to_string(),
        };
        assert_eq!(
            unknown.to_string(),
            "不支持的格式标记 format=\"other\"（期望 \"bio-geom\"）"
        );
        assert!(unknown.source().is_none());

        let version = DocumentError::UnsupportedVersion {
            found: 9,
            supported: 1,
        };
        assert_eq!(version.to_string(), "文档版本 version=9 高于当前支持版本 1");
        assert!(version.source().is_none());

        let invalid = DocumentError::Invalid("缺少 brep".to_string());
        assert_eq!(invalid.to_string(), "文档格式无效：缺少 brep");
        assert!(invalid.source().is_none());
    }
}
