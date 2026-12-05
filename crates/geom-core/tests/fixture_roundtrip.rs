//! 3dm 单 Brep fixture 的导入/校验/序列化/回写 round-trip 测试。
//!
//! fixture 来自真实 3dm（`230927-951-AJN-SD-3D-ENV.3dm`）的一个 Brep 行：
//! `3dm-sidecar <file> --breps --breps-limit 1`。原始 1.73 GiB 文件不提交。

use std::fs;
use std::path::PathBuf;

use geom_core::io::three_dm::{import_line, to_three_dm_json, to_three_dm_value};
use geom_core::{BrepDocument, LoopKind};

fn fixture_path() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/brep-230927-951-AJN-SD-3D-ENV.json")
}

fn fixture_line() -> String {
    let path = fixture_path();
    fs::read_to_string(&path).unwrap_or_else(|error| {
        panic!(
            "读不到 fixture {}: {error}\n先运行 3dm-sidecar --breps --breps-limit 1 生成",
            path.display()
        )
    })
}

#[test]
fn fixture_imports_validates_and_reports_m0_gaps() {
    let imported = import_line(fixture_line().trim()).expect("fixture 应能解析");
    assert!(imported.warnings.is_empty());
    assert_eq!(imported.gaps.len(), 3);

    let brep = &imported.brep;
    assert_eq!(brep.faces.len(), 10);
    assert_eq!(brep.loops.len(), 10);
    assert_eq!(brep.trims.len(), 48);
    assert_eq!(brep.surfaces.len(), 10);
    assert_eq!(brep.curves.len(), 96);
    assert_eq!(brep.edges.len(), 0);
    assert_eq!(brep.vertices.len(), 0);
    assert!(!brep.flags.topology_complete);
    assert!(!brep.flags.solid);
    assert!(!brep.flags.closed);
    assert_eq!(brep.tolerance, 1e-6);

    assert!(brep
        .surfaces
        .iter()
        .all(|surface| surface.kind() == "nurbs"));
    assert!(brep.curves.iter().all(|curve| curve.kind() == "nurbs"));
    assert!(brep.loops.iter().all(|loop_| loop_.kind == LoopKind::Outer));
    assert_eq!(brep.trims.iter().filter(|trim| trim.reversed).count(), 24);
    assert!(brep
        .trims
        .iter()
        .all(|trim| trim.curve_2d.is_some() && trim.curve_3d.is_some()));

    brep.validate().expect("fixture 应通过 M0 校验");
}

#[test]
fn neutral_json_roundtrips_semantically() {
    let imported = import_line(fixture_line().trim()).expect("fixture 应能解析");
    let document = BrepDocument::new(imported.brep.clone());
    let text = document.to_json_string().expect("序列化应成功");

    assert!(text.contains("\"format\":\"bio-geom\""));
    assert!(text.contains("\"version\":1"));
    assert!(!text.contains('\n'), "紧凑 JSON 应为单行");

    let reparsed = BrepDocument::from_json_str(&text).expect("应能重新解析");
    assert_eq!(reparsed.brep(), &imported.brep);
    assert_eq!(reparsed.format(), "bio-geom");
    assert_eq!(reparsed.version(), 1);
    reparsed.validate().expect("重新解析后仍应通过校验");
}

#[test]
fn three_dm_writeback_roundtrips_semantically() {
    let imported = import_line(fixture_line().trim()).expect("fixture 应能解析");
    let value = to_three_dm_value(&imported.brep).expect("回写 3dm JSON 应成功");

    assert_eq!(value["type"], "object");
    assert_eq!(value["kind"], "brep");
    assert_eq!(value["faces"].as_array().map(Vec::len), Some(10));
    assert_eq!(value["warnings"].as_array().map(Vec::len), Some(0));

    let text = serde_json::to_string(&value).expect("回写 JSON 应可序列化");
    let reimported = import_line(&text).expect("回写 JSON 应能重新导入");
    assert_eq!(reimported.brep, imported.brep);
    reimported.brep.validate().expect("回写后仍应通过校验");

    // 回写后的 surface 变体仍应是 sidecar 能读的四种之一。
    for face in value["faces"].as_array().unwrap() {
        let kind = face["surface"]["kind"].as_str().unwrap();
        assert!(
            matches!(kind, "plane" | "bspline" | "revolution" | "extrusion"),
            "未知曲面 kind: {kind}"
        );
    }
}

#[test]
fn malformed_json_reports_readable_error() {
    let error = import_line("{ this is not json }").unwrap_err();
    let message = error.to_string();
    assert!(message.contains("JSON"), "错误信息应可读：{message}");
}

#[test]
fn non_brep_line_is_reported() {
    let error = import_line(r#"{"type":"header","layers":[]}"#).unwrap_err();
    assert!(matches!(
        error,
        geom_core::io::three_dm::ThreeDmError::NotBrep { .. }
    ));
}

#[test]
fn unknown_surface_kind_is_rejected_with_path() {
    let line = r#"{"type":"object","kind":"brep","faces":[{"surface":{"kind":"torus","center":[0,0,0],"axis":[0,0,1],"xAxis":[1,0,0],"majorRadius":1,"minorRadius":0.1},"loops":[]}],"warnings":[]}"#;
    let error = import_line(line).unwrap_err();
    let message = error.to_string();
    assert!(
        message.contains("faces[0].surface") && message.contains("torus"),
        "错误应带路径与 kind：{message}"
    );
}

#[test]
fn three_dm_json_string_wrapper_is_single_line() {
    let imported = import_line(fixture_line().trim()).expect("fixture 应能解析");
    let text = to_three_dm_json(&imported.brep).expect("回写文本应成功");
    assert!(!text.contains('\n'), "3dm 回写应是一行 NDJSON");
    let value: serde_json::Value = serde_json::from_str(&text).expect("回写文本应是合法 JSON");
    assert_eq!(value["kind"], "brep");
    assert_eq!(value["faces"].as_array().map(Vec::len), Some(10));
}
