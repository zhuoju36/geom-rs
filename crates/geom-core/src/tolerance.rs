//! 容差模型。
//!
//! 借鉴 OpenNURBS/建模内核的常见分层：
//! - `modeling`：几何本身的一致性容差（建模容差）；
//! - `stitching`：缝合/合并拓扑时的容差；
//! - `comparison`：只读比较/测试用的严格容差。

use serde::{Deserialize, Serialize};

use crate::error::ValidationError;

/// 默认建模容差。
pub const DEFAULT_MODEL_TOLERANCE: f64 = 1e-6;

/// 内核的三类容差。单位与模型单位一致。
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Tolerance {
    /// 建模容差，默认 `1e-6`。
    pub modeling: f64,
    /// 缝合容差，默认 `1e-3`。
    pub stitching: f64,
    /// 比较容差，默认 `1e-9`。
    pub comparison: f64,
}

impl Default for Tolerance {
    fn default() -> Self {
        Self {
            modeling: DEFAULT_MODEL_TOLERANCE,
            stitching: 1e-3,
            comparison: 1e-9,
        }
    }
}

impl Tolerance {
    pub const fn new(modeling: f64, stitching: f64, comparison: f64) -> Self {
        Self {
            modeling,
            stitching,
            comparison,
        }
    }

    pub fn is_valid(&self) -> bool {
        is_positive_finite(self.modeling)
            && is_positive_finite(self.stitching)
            && is_positive_finite(self.comparison)
    }

    /// 按 JSON 路径前缀收集容差错误。
    pub fn validate(&self, path: &str, errors: &mut Vec<ValidationError>) {
        for (name, value) in [
            ("modeling", self.modeling),
            ("stitching", self.stitching),
            ("comparison", self.comparison),
        ] {
            if !is_positive_finite(value) {
                errors.push(ValidationError::new(
                    "tolerance.non-positive",
                    format!("{path}.{name}"),
                    format!("容差必须是有限正数，实际为 {value}"),
                ));
            }
        }
    }
}

/// 判定一个容差值是否为有限正数。
pub(crate) fn is_positive_finite(value: f64) -> bool {
    value.is_finite() && value > 0.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_is_valid() {
        assert!(Tolerance::default().is_valid());
    }

    #[test]
    fn rejects_nan_and_zero() {
        let mut errors = Vec::new();
        Tolerance::new(0.0, f64::NAN, -1.0).validate("brep.tolerance", &mut errors);
        assert_eq!(errors.len(), 3);
        assert!(errors
            .iter()
            .all(|error| error.code == "tolerance.non-positive"));
        assert_eq!(errors[0].path, "brep.tolerance.modeling");
    }
}
