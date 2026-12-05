//! 3dm 单 Brep fixture 的导入/校验/序列化/回写 round-trip 测试。
//!
//! 两个 fixture 都来自真实 3dm（`230927-951-AJN-SD-3D-ENV.3dm`，1.73 GiB，
//! 不提交）：
//! - `brep-230927-951-AJN-SD-3D-ENV.json`：
//!   `3dm-sidecar <file> --breps --breps-topology --breps-limit 1`，带完整 topology；
//! - `brep-230927-951-AJN-SD-3D-ENV-faces-only.json`：
//!   同一对象在 `--breps --breps-limit 1`（无 topology）下的旧行，用于兼容回归。

use std::fs;
use std::path::PathBuf;

use geom_core::io::three_dm::{import_line, to_three_dm_json, to_three_dm_value};
use geom_core::{BrepDocument, LoopKind, Shell};
use serde_json::Value;

fn fixture_path(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures")
        .join(name)
}

fn fixture_text(name: &str) -> String {
    let path = fixture_path(name);
    fs::read_to_string(&path).unwrap_or_else(|error| {
        panic!(
            "读不到 fixture {}: {error}\n先运行 3dm-sidecar 生成",
            path.display()
        )
    })
}

fn topology_fixture_line() -> String {
    fixture_text("brep-230927-951-AJN-SD-3D-ENV.json")
        .trim()
        .to_string()
}

fn faces_only_fixture_line() -> String {
    fixture_text("brep-230927-951-AJN-SD-3D-ENV-faces-only.json")
        .trim()
        .to_string()
}

/* ───────────────────────── 带 topology 的新行 ───────────────────────── */

#[test]
fn topology_fixture_imports_full_topology_and_validates() {
    let imported = import_line(&topology_fixture_line()).expect("topology fixture 应能解析");

    // 3dm 上游对 ON_UNSET_VALUE 容差给出显式 warning，不是导入失败。
    assert!(
        imported
            .warnings
            .iter()
            .any(|warning| warning.contains("容差") && warning.contains("未设置")),
        "应保留上游 topology warning：{:?}",
        imported.warnings
    );
    assert!(imported.gaps.is_empty(), "topology 行不应再报告 M0 缺口");

    let brep = &imported.brep;
    assert_eq!(brep.faces.len(), 10);
    assert_eq!(brep.loops.len(), 10);
    assert_eq!(brep.trims.len(), 48);
    assert_eq!(brep.surfaces.len(), 10);
    // 24 条 3D 边曲线共享（topology.curves）+ 48 条 2D trim 曲线。
    assert_eq!(brep.curves.len(), 24 + 48);
    assert_eq!(brep.edges.len(), 24);
    assert_eq!(brep.vertices.len(), 16);
    assert_eq!(brep.shells.len(), 1);
    assert_eq!(brep.shells[0].faces, (0..10).collect::<Vec<_>>());

    assert!(brep.flags.topology_complete);
    assert!(brep.flags.solid);
    assert!(brep.flags.closed);
    assert_eq!(brep.flags.periodic_u, Some(false));
    assert_eq!(brep.flags.periodic_v, Some(false));
    assert!(brep.shells[0].closed);

    assert!(brep.loops.iter().all(|loop_| loop_.kind == LoopKind::Outer));
    assert_eq!(brep.trims.iter().filter(|trim| trim.reversed).count(), 24);
    assert!(brep
        .trims
        .iter()
        .all(|trim| trim.curve_2d.is_some() && trim.curve_3d.is_some() && trim.edge.is_some()));

    // trim→edge/curve 一致；edge→curve/vertex 引用都在表内。
    for (trim_index, trim) in brep.trims.iter().enumerate() {
        let edge = &brep.edges[trim.edge.expect("fixture trim 都有 edge")];
        assert_eq!(
            Some(edge.curve),
            trim.curve_3d,
            "trims[{trim_index}] 的 curve3d 应等于 edge.curve"
        );
        assert!(edge.vertex_start.is_some());
        assert!(edge.vertex_end.is_some());
        let domain = edge.domain.expect("topology edge 都带 domain");
        assert!(domain[0] < domain[1]);
    }

    brep.validate().expect("topology fixture 应通过完整校验");
}

#[test]
fn topology_neutral_json_roundtrips_semantically() {
    let imported = import_line(&topology_fixture_line()).expect("fixture 应能解析");
    let document = BrepDocument::new(imported.brep.clone());
    let text = document.to_json_string().expect("序列化应成功");

    assert!(text.contains("\"format\":\"bio-geom\""));
    assert!(text.contains("\"topologyComplete\":true"));
    assert!(!text.contains('\n'), "紧凑 JSON 应为单行");

    let reparsed = BrepDocument::from_json_str(&text).expect("应能重新解析");
    assert_eq!(reparsed.brep(), &imported.brep);
    assert_eq!(reparsed.format(), "bio-geom");
    assert_eq!(reparsed.version(), 1);
    reparsed.validate().expect("重新解析后仍应通过校验");
}

#[test]
fn topology_three_dm_writeback_roundtrips_semantically() {
    let imported = import_line(&topology_fixture_line()).expect("fixture 应能解析");
    let value = to_three_dm_value(&imported.brep).expect("完整拓扑回写应成功");

    assert_eq!(value["type"], "object");
    assert_eq!(value["kind"], "brep");
    assert_eq!(value["faces"].as_array().map(Vec::len), Some(10));
    assert_eq!(value["warnings"].as_array().map(Vec::len), Some(0));

    let topology = value["topology"].as_object().expect("回写应带 topology");
    assert_eq!(topology["surfaces"].as_array().map(Vec::len), Some(10));
    assert_eq!(topology["curves"].as_array().map(Vec::len), Some(24));
    assert_eq!(topology["vertices"].as_array().map(Vec::len), Some(16));
    assert_eq!(topology["edges"].as_array().map(Vec::len), Some(24));
    assert_eq!(topology["trims"].as_array().map(Vec::len), Some(48));
    assert_eq!(topology["loops"].as_array().map(Vec::len), Some(10));
    assert_eq!(topology["faces"].as_array().map(Vec::len), Some(10));
    assert_eq!(topology["shells"].as_array().map(Vec::len), Some(1));
    assert_eq!(topology["flags"]["closed"], true);
    assert_eq!(topology["flags"]["solid"], true);

    let text = serde_json::to_string(&value).expect("回写 JSON 应可序列化");
    let reimported = import_line(&text).expect("回写 JSON 应能重新导入");
    assert_eq!(reimported.brep, imported.brep, "回写再导入应逐字段相等");
    reimported.brep.validate().expect("回写后仍应通过校验");

    // 旧 faces 结构仍在，OCCT 等旧消费方不需要改。
    for face in value["faces"].as_array().unwrap() {
        let kind = face["surface"]["kind"].as_str().unwrap();
        assert!(
            matches!(kind, "plane" | "bspline" | "revolution" | "extrusion"),
            "未知曲面 kind: {kind}"
        );
    }
}

#[test]
fn topology_three_dm_json_string_wrapper_is_single_line() {
    let imported = import_line(&topology_fixture_line()).expect("fixture 应能解析");
    let text = to_three_dm_json(&imported.brep).expect("回写文本应成功");
    assert!(!text.contains('\n'), "3dm 回写应是一行 NDJSON");
    let value: serde_json::Value = serde_json::from_str(&text).expect("回写文本应是合法 JSON");
    assert_eq!(value["kind"], "brep");
    assert!(value.get("topology").is_some());
}

/* ───────────────────────── 无 topology 的旧行兼容 ───────────────────────── */

#[test]
fn faces_only_fixture_still_parses_with_m0_shape() {
    let imported = import_line(&faces_only_fixture_line()).expect("旧 fixture 应能解析");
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
    assert_eq!(brep.shells.len(), 0);
    assert!(!brep.flags.topology_complete);
    assert!(!brep.flags.solid);
    assert!(!brep.flags.closed);
    assert_eq!(brep.flags.periodic_u, None);
    assert_eq!(brep.flags.periodic_v, None);
    assert_eq!(brep.tolerance, 1e-6);

    assert!(brep
        .trims
        .iter()
        .all(|trim| trim.curve_2d.is_some() && trim.curve_3d.is_some() && trim.edge.is_none()));
    brep.validate().expect("旧 fixture 仍应通过 M0 校验");
}

#[test]
fn faces_only_fixture_writes_back_legacy_structure() {
    let imported = import_line(&faces_only_fixture_line()).expect("旧 fixture 应能解析");
    let value = to_three_dm_value(&imported.brep).expect("旧路径回写应成功");
    assert!(
        value.get("topology").is_none(),
        "旧路径不应凭空产生 topology"
    );

    let text = serde_json::to_string(&value).expect("回写 JSON 应可序列化");
    let reimported = import_line(&text).expect("旧路径回写应能重新导入");
    assert_eq!(reimported.brep, imported.brep);
    assert!(!reimported.brep.flags.topology_complete);
    reimported.brep.validate().expect("回写后仍应通过校验");
}

#[test]
fn faces_only_fixture_neutral_json_roundtrips() {
    let imported = import_line(&faces_only_fixture_line()).expect("旧 fixture 应能解析");
    let document = BrepDocument::new(imported.brep.clone());
    let text = document.to_json_string().expect("序列化应成功");
    let reparsed = BrepDocument::from_json_str(&text).expect("应能重新解析");
    assert_eq!(reparsed.brep(), &imported.brep);
    reparsed.validate().expect("重新解析后仍应通过校验");
}

/* ───────────────────────── 畸形 topology ───────────────────────── */

fn mutated_topology_fixture(mutator: impl FnOnce(&mut Value)) -> String {
    let mut value: Value =
        serde_json::from_str(&topology_fixture_line()).expect("fixture 应是合法 JSON");
    mutator(&mut value);
    serde_json::to_string(&value).expect("变异后应可序列化")
}

#[test]
fn malformed_topology_reports_readable_errors() {
    // 越界 curve 索引
    let line = mutated_topology_fixture(|value| {
        value["topology"]["edges"][0]["curve"] = Value::from(9999);
    });
    let message = import_line(&line).unwrap_err().to_string();
    assert!(
        message.contains("index.out-of-range") && message.contains("topology.edges[0].curve"),
        "越界 curve 应带路径：{message}"
    );

    // 悬空 trim.edge 引用
    let line = mutated_topology_fixture(|value| {
        value["topology"]["trims"][0]["edge"] = Value::from(9999);
    });
    let message = import_line(&line).unwrap_err().to_string();
    assert!(
        message.contains("index.out-of-range") && message.contains("topology.trims[0].edge"),
        "悬空 edge 应带路径：{message}"
    );

    // trim.curve3d 与 edge.curve 不一致
    let line = mutated_topology_fixture(|value| {
        value["topology"]["trims"][0]["curve3d"] = Value::from(1);
    });
    let message = import_line(&line).unwrap_err().to_string();
    assert!(
        message.contains("trim.edge-curve-mismatch"),
        "curve3d 与 edge 不一致应报错：{message}"
    );

    // curve3d 存在但 edge 被删掉
    let line = mutated_topology_fixture(|value| {
        value["topology"]["trims"][0]
            .as_object_mut()
            .unwrap()
            .remove("edge");
    });
    let message = import_line(&line).unwrap_err().to_string();
    assert!(
        message.contains("trim.curve3d-without-edge"),
        "curve3d 无 edge 应报错：{message}"
    );

    // shell 引用越界 face
    let line = mutated_topology_fixture(|value| {
        value["topology"]["shells"][0]["faces"]
            .as_array_mut()
            .unwrap()
            .push(Value::from(99));
    });
    let message = import_line(&line).unwrap_err().to_string();
    assert!(
        message.contains("index.out-of-range") && message.contains("topology.shells[0].faces"),
        "shell 悬空 face 应带路径：{message}"
    );

    // loop 引用越界 trim
    let line = mutated_topology_fixture(|value| {
        value["topology"]["loops"][0]["trims"]
            .as_array_mut()
            .unwrap()[0] = Value::from(999);
    });
    let message = import_line(&line).unwrap_err().to_string();
    assert!(
        message.contains("index.out-of-range") && message.contains("topology.loops[0].trims"),
        "loop 悬空 trim 应带路径：{message}"
    );

    // face 引用越界 surface
    let line = mutated_topology_fixture(|value| {
        value["topology"]["faces"][0]["surface"] = Value::from(999);
    });
    let message = import_line(&line).unwrap_err().to_string();
    assert!(
        message.contains("index.out-of-range") && message.contains("topology.faces[0].surface"),
        "face 悬空 surface 应带路径：{message}"
    );
}

#[test]
fn topology_with_inconsistent_flags_fails_validation_readably() {
    // flags.closed=false 但唯一 shell closed=true：导入成功，validate 报可读错误。
    let line = mutated_topology_fixture(|value| {
        value["topology"]["flags"]["closed"] = Value::from(false);
    });
    let imported = import_line(&line).expect("结构本身合法，应能导入");
    let errors = imported.brep.validate().unwrap_err();
    assert!(errors
        .as_slice()
        .iter()
        .any(|error| error.code == "flags.closed-mismatch" && error.path == "flags.closed"));

    // flags.solid=true 但 flags.closed=false：应报 solid-open。
    let line = mutated_topology_fixture(|value| {
        value["topology"]["flags"]["closed"] = Value::from(false);
        value["topology"]["shells"][0]["closed"] = Value::from(false);
    });
    let imported = import_line(&line).expect("结构本身合法，应能导入");
    let errors = imported.brep.validate().unwrap_err();
    assert!(errors
        .as_slice()
        .iter()
        .any(|error| error.code == "flags.solid-open" && error.path == "flags.solid"));
}

#[test]
fn shell_face_missing_is_reported_when_topology_complete() {
    // 把 face 9 从 shell 中删掉：topologyComplete 要求每个面恰好属于一个 shell。
    let line = mutated_topology_fixture(|value| {
        let faces = value["topology"]["shells"][0]["faces"]
            .as_array_mut()
            .unwrap();
        faces.retain(|face| face.as_u64() != Some(9));
    });
    let imported = import_line(&line).expect("结构本身合法，应能导入");
    let errors = imported.brep.validate().unwrap_err();
    assert!(errors
        .as_slice()
        .iter()
        .any(|error| error.code == "shell.face-uncovered" && error.path == "faces[9]"));
}

#[test]
fn shell_struct_roundtrips_in_neutral_json() {
    // 手写一个小 Brep 的 shell，确认中性 JSON 序列化字段名稳定。
    let shell = Shell {
        faces: vec![0, 1],
        closed: true,
    };
    let value = serde_json::to_value(&shell).unwrap();
    assert_eq!(value["faces"], serde_json::json!([0, 1]));
    assert_eq!(value["closed"], true);
}

/* ───────────────────────── 其它既有回归 ───────────────────────── */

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
fn reversed_edge_domain_roundtrips_and_keeps_orientation() {
    // 把 edge 0 改成“与曲线参数反向”，同时把它所有 trim 的 m_bRev3d 取反：
    // trim 的空间方向不变，只是 edge.domain 变成递减。用来覆盖 XOR 方向逻辑。
    let mut value: Value = serde_json::from_str(&topology_fixture_line()).expect("fixture JSON");
    let domain = value["topology"]["edges"][0]["domain"].clone();
    value["topology"]["edges"][0]["domain"] = serde_json::json!([domain[1], domain[0]]);
    // edge 方向翻转时 vertexStart/End 也必须交换（ON_Brep 的 edge.m_vi 随方向）。
    let edge = &mut value["topology"]["edges"][0];
    let start = edge["vertexStart"].clone();
    let end = edge["vertexEnd"].clone();
    edge["vertexStart"] = end;
    edge["vertexEnd"] = start;
    for trim in value["topology"]["trims"].as_array_mut().unwrap() {
        if trim.get("edge").and_then(Value::as_u64) == Some(0) {
            let reversed = trim["reversed"].as_bool().expect("trim.reversed");
            trim["reversed"] = Value::from(!reversed);
        }
    }

    let text = serde_json::to_string(&value).expect("变异 JSON");
    let imported = import_line(&text).expect("反向 edge 应能导入");
    let edge_domain = imported.brep.edges[0].domain.expect("edge domain");
    assert!(edge_domain[0] > edge_domain[1], "domain 应递减");
    assert!(imported.brep.edges[0].reversed_relative_to_curve());
    // 相对曲线的 trim 方向不应因 edge 表示方式改变（仍 24 条 reversed）。
    assert_eq!(
        imported
            .brep
            .trims
            .iter()
            .filter(|trim| trim.reversed)
            .count(),
        24
    );
    imported.brep.validate().expect("反向 edge 的环仍应闭合");

    let written = to_three_dm_value(&imported.brep).expect("回写应成功");
    let topology = &written["topology"];
    let written_domain = &topology["edges"][0]["domain"];
    assert!(
        written_domain[0].as_f64() > written_domain[1].as_f64(),
        "回写应保留递减 domain"
    );
    let reimported =
        import_line(&serde_json::to_string(&written).unwrap()).expect("回写应能重新导入");
    assert_eq!(reimported.brep, imported.brep);
}

/* ─────────────────── 有理控制点：3dm 齐次 → 中性欧氏 ─────────────────── */

#[test]
fn rational_circle_fixture_poles_are_converted_to_euclidean() {
    let path = fixture_path("brep-rational-circle.json");
    let text = fs::read_to_string(path).expect("读不到有理圆 fixture");
    let imported = import_line(text.trim()).expect("有理圆 fixture 应能导入");
    imported.brep.validate().expect("有理圆 fixture 应通过校验");

    let curve = match &imported.brep.curves[0] {
        geom_core::Curve::Nurbs(curve) => curve,
        other => panic!("期望 NURBS 曲线，实际 {}", other.kind()),
    };
    assert!(curve.rational);
    assert_eq!(curve.degree, 2);
    assert_eq!(curve.control_points.len(), 9);
    assert_eq!(curve.weights.len(), 9);
    // 3dm sidecar 的 poles 是齐次坐标；导入后应是单位圆控制点（欧氏）。
    assert_eq!(
        curve.control_points[0],
        geom_core::Point3::new(1.0, 0.0, 0.0)
    );
    let root_half = std::f64::consts::FRAC_PI_4.cos();
    assert!((curve.weights[1] - root_half).abs() < 1e-15);
    assert!((curve.control_points[1] - geom_core::Point3::new(1.0, 1.0, 0.0)).length() < 1e-15);
    assert_eq!(curve.knot_domain(), Some([0.0, 4.0]));

    // 2D trim pcurve 同样除回欧氏坐标（z=0）。
    let trim = &imported.brep.trims[0];
    let curve_2d = match &imported.brep.curves[trim.curve_2d.expect("curve2d")] {
        geom_core::Curve::Nurbs(curve) => curve,
        other => panic!("期望 NURBS 2D 曲线，实际 {}", other.kind()),
    };
    assert_eq!(
        curve_2d.control_points[1],
        geom_core::Point3::new(1.0, 1.0, 0.0)
    );

    // 回写 3dm JSON 时必须乘回权重，保持 sidecar 的齐次口径。
    let value = to_three_dm_value(&imported.brep).expect("有理圆回写应成功");
    let poles = value["topology"]["curves"][0]["poles"]
        .as_array()
        .expect("topology curve poles");
    let second = poles[1].as_array().unwrap();
    assert!((second[0].as_f64().unwrap() - root_half).abs() < 1e-15);
    assert!((second[1].as_f64().unwrap() - root_half).abs() < 1e-15);
    assert!((second[2].as_f64().unwrap()).abs() < 1e-15);
    let weights = value["topology"]["curves"][0]["weights"]
        .as_array()
        .unwrap();
    assert!((weights[1].as_f64().unwrap() - root_half).abs() < 1e-15);

    let legacy_poles = value["faces"][0]["loops"][0]["trims"][0]["curve2d"]["poles"]
        .as_array()
        .expect("legacy curve2d poles");
    let legacy_second = legacy_poles[1].as_array().unwrap();
    assert!((legacy_second[0].as_f64().unwrap() - root_half).abs() < 1e-15);
    assert!((legacy_second[1].as_f64().unwrap() - root_half).abs() < 1e-15);

    let reimported =
        import_line(&serde_json::to_string(&value).unwrap()).expect("回写应能重新导入");
    assert_eq!(reimported.brep, imported.brep);
}
