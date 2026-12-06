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

#[cfg(test)]
mod tests {
    use super::{AdvError, AdvResult};

    #[test]
    fn constructs_with_static_and_owned_messages() {
        let from_static = AdvError::new("boolean.test", "静态消息");
        assert_eq!(from_static.code, "boolean.test");
        assert_eq!(from_static.message, "静态消息");

        let owned = String::from("拥有所有权的消息");
        let from_owned = AdvError::new("planar.test", owned.clone());
        assert_eq!(from_owned.code, "planar.test");
        assert_eq!(from_owned.message, owned);

        // Clone/PartialEq/Eq：错误可比较、可复制，便于重试与断言。
        let copy = from_owned.clone();
        assert_eq!(copy, from_owned);
        assert_ne!(copy, from_static);
    }

    #[test]
    fn display_is_stable_code_colon_message() {
        let error = AdvError::new("blend.reflex", "凹边圆角未支持");
        assert_eq!(error.to_string(), "blend.reflex: 凹边圆角未支持");

        let formatted = format!("{error}");
        assert!(formatted.contains("blend.reflex"));
        assert!(formatted.contains("凹边圆角未支持"));
    }

    #[test]
    fn implements_std_error_without_source() {
        let error = AdvError::new("solid.degenerate", "零体积");
        let boxed: Box<dyn std::error::Error> = Box::new(error.clone());
        assert_eq!(boxed.to_string(), "solid.degenerate: 零体积");
        assert!(boxed.source().is_none(), "AdvError 没有下层 source");
        let borrowed: &dyn std::error::Error = &error;
        assert_eq!(borrowed.to_string(), error.to_string());
    }

    #[test]
    fn converts_ops_errors_preserving_code_and_message() {
        let ops = geom_ops::OpsError::new("join.gap", "join 间隙过大");
        let converted: AdvError = ops.into();
        assert_eq!(converted.code, "join.gap");
        assert_eq!(converted.message, "join 间隙过大");
    }

    #[test]
    fn converts_nurbs_errors_preserving_code_and_message() {
        let nurbs = geom_nurbs::NurbsError::new("curve.degree", "次数非法");
        let converted: AdvError = nurbs.into();
        assert_eq!(converted.code, "curve.degree");
        assert_eq!(converted.message, "次数非法");
    }

    #[test]
    fn adv_result_alias_wraps_values_and_errors() {
        fn parse(ok: bool) -> AdvResult<u32> {
            if ok {
                Ok(7)
            } else {
                Err(AdvError::new("test.code", "测试错误"))
            }
        }
        match parse(true) {
            Ok(value) => assert_eq!(value, 7),
            Err(error) => panic!("期望 Ok，实际 {error}"),
        }
        match parse(false) {
            Ok(value) => panic!("期望 Err，实际 {value}"),
            Err(error) => assert_eq!(error.code, "test.code"),
        }
    }
}

#[cfg(test)]
mod extra_tests {
    use super::{AdvError, AdvResult};

    #[test]
    fn display_handles_empty_message() {
        assert_eq!(
            AdvError::new("blend.empty", "").to_string(),
            "blend.empty: "
        );
    }

    #[test]
    fn question_mark_propagates_ops_and_nurbs_errors() {
        fn ops_chain() -> AdvResult<u32> {
            let error = geom_ops::OpsError::new("offset.radius", "半径非法");
            let _ = Err::<u32, _>(error)?;
            Ok(1)
        }
        let error = ops_chain().unwrap_err();
        assert_eq!(error.code, "offset.radius");
        assert_eq!(error.message, "半径非法");

        fn nurbs_chain() -> AdvResult<u32> {
            let error = geom_nurbs::NurbsError::new("blend.degree", "次数过高");
            let _ = Err::<u32, _>(error)?;
            Ok(1)
        }
        let error = nurbs_chain().unwrap_err();
        assert_eq!(error.code, "blend.degree");
        assert_eq!(error.message, "次数过高");
    }
}
