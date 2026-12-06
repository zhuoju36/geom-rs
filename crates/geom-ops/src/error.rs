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

#[cfg(test)]
mod tests {
    use super::{OpsError, OpsResult};

    #[test]
    fn constructs_with_static_and_owned_messages() {
        let from_static = OpsError::new("join.gap", "静态消息");
        assert_eq!(from_static.code, "join.gap");
        assert_eq!(from_static.message, "静态消息");

        let owned = String::from("拥有所有权的消息");
        let from_owned = OpsError::new("split.domain", owned.clone());
        assert_eq!(from_owned.code, "split.domain");
        assert_eq!(from_owned.message, owned);

        // Clone/PartialEq/Eq：错误可比较、可复制，便于重试与断言。
        assert_eq!(from_owned.clone(), from_owned);
        assert_ne!(from_owned, from_static);
    }

    #[test]
    fn display_is_stable_code_colon_message() {
        assert_eq!(
            OpsError::new("join.gap", "join 间隙过大").to_string(),
            "join.gap: join 间隙过大"
        );
        // 空消息也保持 “code: ” 的稳定格式，不 panic。
        let empty = OpsError::new("trim.empty", "");
        assert_eq!(empty.to_string(), "trim.empty: ");
    }

    #[test]
    fn implements_std_error_without_source() {
        let error = OpsError::new("face.degenerate", "零面积");
        let boxed: Box<dyn std::error::Error> = Box::new(error.clone());
        assert_eq!(boxed.to_string(), "face.degenerate: 零面积");
        assert!(boxed.source().is_none(), "OpsError 没有下层 source");
        let borrowed: &dyn std::error::Error = &error;
        assert_eq!(borrowed.to_string(), error.to_string());
    }

    #[test]
    fn converts_nurbs_errors_preserving_code_and_message() {
        let nurbs = geom_nurbs::NurbsError::new("curve.degree", "次数非法");
        let converted: OpsError = nurbs.into();
        assert_eq!(converted.code, "curve.degree");
        assert_eq!(converted.message, "次数非法");
    }

    #[test]
    fn question_mark_propagates_nurbs_errors() {
        fn evaluate() -> OpsResult<u32> {
            let error = geom_nurbs::NurbsError::new("surface.project", "投影失败");
            let _ = Err::<u32, _>(error)?;
            Ok(7)
        }
        let error = evaluate().unwrap_err();
        assert_eq!(error.code, "surface.project");
        assert_eq!(error.message, "投影失败");
    }

    #[test]
    fn ops_result_alias_wraps_values_and_errors() {
        fn parse(ok: bool) -> OpsResult<u32> {
            if ok {
                Ok(7)
            } else {
                Err(OpsError::new("test.code", "测试错误"))
            }
        }
        assert_eq!(parse(true).unwrap(), 7);
        assert_eq!(parse(false).unwrap_err().code, "test.code");
    }
}
