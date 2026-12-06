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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constructs_displays_and_sources_errors() {
        let error = NurbsError::new("curve.degree", "次数必须 >= 1");
        assert_eq!(error.code, "curve.degree");
        assert_eq!(error.message, "次数必须 >= 1");
        assert_eq!(error.to_string(), "curve.degree: 次数必须 >= 1");

        // `impl Into<String>`：&str 与 String 都要能构造。
        let owned = NurbsError::new("surface.axis", String::from("轴非法"));
        assert_eq!(owned.message, "轴非法");
        assert_ne!(owned, error);
        assert_eq!(owned.clone(), owned);

        // Display / Debug / std::error::Error 的 source 契约。
        let formatted = format!("{error:?}");
        assert!(formatted.contains("curve.degree"), "{formatted}");
        let dynamic: &dyn std::error::Error = &owned;
        assert!(dynamic.source().is_none());
        assert_eq!(dynamic.to_string(), "surface.axis: 轴非法");
    }
}
