//! 版本化中性文档：`{"format":"bio-geom","version":1,"brep":{...}}`。
//!
//! 读取策略：
//! - `format` 必须等于 [`FORMAT`]；
//! - `version` 必须等于 [`VERSION`]（M0 只支持 v1）；
//! - 其余未知字段**忽略**，以便主仓 TS 侧向前添加附加字段而不破坏 Rust 读取；
//! - 几何校验与格式校验分离：`from_json_*` 只解析，调用方再调用 `validate()`。

use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::brep::Brep;
use crate::error::{DocumentError, ValidationErrors};

/// 中性几何文档的格式标记。
pub const FORMAT: &str = "bio-geom";

/// 当前支持的 schema 版本。
pub const VERSION: u32 = 1;

/// 单 Brep 的中性文档。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct BrepDocument {
    format: String,
    version: u32,
    brep: Brep,
}

impl BrepDocument {
    /// 用当前格式/版本包装一个 Brep。
    pub fn new(brep: Brep) -> Self {
        Self {
            format: FORMAT.to_string(),
            version: VERSION,
            brep,
        }
    }

    pub fn format(&self) -> &str {
        &self.format
    }

    pub fn version(&self) -> u32 {
        self.version
    }

    pub fn brep(&self) -> &Brep {
        &self.brep
    }

    pub fn brep_mut(&mut self) -> &mut Brep {
        &mut self.brep
    }

    pub fn into_brep(self) -> Brep {
        self.brep
    }

    /// 校验内嵌 Brep。
    pub fn validate(&self) -> Result<(), ValidationErrors> {
        self.brep.validate()
    }

    /// 从 JSON 文本解析（只检查格式/版本，不做几何校验）。
    pub fn from_json_str(text: &str) -> Result<Self, DocumentError> {
        let document: Self = serde_json::from_str(text)?;
        document.check_header()?;
        Ok(document)
    }

    /// 从 `serde_json::Value` 解析。
    pub fn from_json_value(value: Value) -> Result<Self, DocumentError> {
        let document: Self = serde_json::from_value(value)?;
        document.check_header()?;
        Ok(document)
    }

    /// 序列化为紧凑 JSON（一行）。
    pub fn to_json_string(&self) -> Result<String, DocumentError> {
        Ok(serde_json::to_string(self)?)
    }

    /// 序列化为带缩进的 JSON（调试/文档）。
    pub fn to_json_pretty(&self) -> Result<String, DocumentError> {
        Ok(serde_json::to_string_pretty(self)?)
    }

    pub fn to_json_value(&self) -> Result<Value, DocumentError> {
        Ok(serde_json::to_value(self)?)
    }

    fn check_header(&self) -> Result<(), DocumentError> {
        if self.format != FORMAT {
            return Err(DocumentError::UnknownFormat {
                found: self.format.clone(),
            });
        }
        if self.version != VERSION {
            return Err(DocumentError::UnsupportedVersion {
                found: self.version,
                supported: VERSION,
            });
        }
        Ok(())
    }
}

impl From<Brep> for BrepDocument {
    fn from(brep: Brep) -> Self {
        Self::new(brep)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trips_through_json() {
        let document = BrepDocument::new(Brep::default());
        let text = document.to_json_string().unwrap();
        let parsed = BrepDocument::from_json_str(&text).unwrap();
        assert_eq!(parsed, document);
        assert_eq!(parsed.format(), FORMAT);
        assert_eq!(parsed.version(), VERSION);
        assert!(text.contains("\"format\":\"bio-geom\""));
        assert!(text.contains("\"version\":1"));
    }

    #[test]
    fn rejects_unknown_format() {
        let text = r#"{"format":"other","version":1,"brep":{
            "surfaces":[],"curves":[],"trims":[],"loops":[],"faces":[]
        }}"#;
        let error = BrepDocument::from_json_str(text).unwrap_err();
        assert!(matches!(error, DocumentError::UnknownFormat { .. }));
        assert!(error.to_string().contains("bio-geom"));
    }

    #[test]
    fn rejects_future_version() {
        let text = r#"{"format":"bio-geom","version":2,"brep":{
            "surfaces":[],"curves":[],"trims":[],"loops":[],"faces":[]
        }}"#;
        let error = BrepDocument::from_json_str(text).unwrap_err();
        assert!(matches!(
            error,
            DocumentError::UnsupportedVersion {
                found: 2,
                supported: 1
            }
        ));
    }

    #[test]
    fn ignores_unknown_document_fields() {
        let text = r#"{"format":"bio-geom","version":1,"extra":"future","brep":{
            "surfaces":[],"curves":[],"trims":[],"loops":[],"faces":[],
            "edges":[],"vertices":[]
        }}"#;
        let document = BrepDocument::from_json_str(text).unwrap();
        assert_eq!(document.format(), FORMAT);
        assert_eq!(document.version(), VERSION);
        assert_eq!(document.brep().counts(), crate::brep::BrepCounts::default());
        assert_eq!(document.validate(), Ok(()));
    }

    #[test]
    fn value_pretty_mutators_and_from_conversion() {
        let mut brep = Brep::new(1e-5);
        brep.vertices
            .push(crate::brep::vertex(crate::math::Point3::ORIGIN));
        let mut document = BrepDocument::from(brep);
        assert_eq!(document.brep().tolerance, 1e-5);
        assert_eq!(document.brep().vertices.len(), 1);

        document.brep_mut().tolerance = 1e-4;
        let value = document.to_json_value().unwrap();
        assert_eq!(value["format"], FORMAT);
        assert_eq!(value["version"], VERSION);
        assert_eq!(value["brep"]["tolerance"], 1e-4);

        let from_value = BrepDocument::from_json_value(value).unwrap();
        assert_eq!(from_value, document);

        let pretty = document.to_json_pretty().unwrap();
        assert!(pretty.contains('\n'));
        assert_eq!(BrepDocument::from_json_str(&pretty).unwrap(), document);

        let extracted = document.into_brep();
        assert_eq!(extracted.tolerance, 1e-4);
        assert_eq!(extracted.vertices.len(), 1);
    }
}
