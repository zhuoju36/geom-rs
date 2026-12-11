//! BREP 快照（协议 §10）内核测试：`geom-brep@1` 往返、面级捕获、错误码与拓扑摘要。
//!
//! 口径：
//! - 往返用 `PartialEq` 比较整份 `Brep`（含 f64 逐位），并要求 `validate()` 通过；
//! - `capture_faces` 取单位盒两个相邻面，断言开放壳（`naked_edges` 非空），不硬凑闭合；
//! - 错误：外部 codec → `unsupported-codec`；坏 JSON / 几何非法 Brep → `invalid-payload`；
//! - 拓扑摘要：单位盒 `faceAreas` 全 1.0（±1e-9）、faceCount=6 / edgeCount=12 /
//!   vertexCount=8 / solid=true。

use geom_core::brep::Brep;
use geom_core::math::{Point3, Vec3};
use geom_ops::snapshot::{
    capture, capture_faces, capture_with_options, restore, restore_value, RestoreErrorKind, CODEC,
    LEGACY_CODEC,
};
use geom_ops::{box_solid, naked_edges};

fn unit_box() -> Brep {
    box_solid(Point3::ORIGIN, Vec3::new(1.0, 1.0, 1.0)).expect("单位盒构造失败")
}

fn close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    let error = (actual - expected).abs();
    assert!(
        error <= tolerance,
        "{label}: 实际 {actual}，期望 {expected}，绝对差 {error}（容差 {tolerance}）"
    );
}

#[test]
fn capture_restore_roundtrip_is_bitwise_identical() {
    let brep = unit_box();
    let snapshot = capture(&brep, 1e-9).expect("capture 失败");
    assert_eq!(snapshot.codec, CODEC);
    assert_eq!(snapshot.data, brep);

    // 序列化后 data 应直接为 JSON 对象（不再双重转义为字符串）。
    let snapshot_json = serde_json::to_value(&snapshot).expect("snapshot 序列化失败");
    assert!(snapshot_json["data"].is_object());
    let restored = restore_value(CODEC, &snapshot_json["data"]).expect("restore_value 失败");
    // PartialEq 覆盖 Brep 全家族：f64 逐位相等。
    assert_eq!(restored, brep, "往返后 Brep 必须与原始逐位一致");
    restored.validate().expect("往返结果必须通过 validate()");

    // 旧 geom-brep@1 字符串形式也必须兼容还原。
    let text = serde_json::to_string(&snapshot.data).expect("序列化");
    assert_eq!(restore(LEGACY_CODEC, &text).expect("v1 restore 失败"), brep);

    // 再捕获一次，JSON 文本也必须逐字一致（serde_json 字段顺序稳定）。
    let again = capture(&restored, 1e-9).expect("二次 capture 失败");
    assert_eq!(again.data, snapshot.data, "往返数据必须一致");

    // 按需关闭 topology 摘要时省略 topology 字段。
    let light = capture_with_options(&brep, 1e-9, 0.01, false).expect("light capture");
    assert!(light.topology.is_none());
    let light_json = serde_json::to_value(&light).expect("light json");
    assert!(light_json.get("topology").is_none());
}

#[test]
fn unit_box_topology_summary_matches_contract_numbers() {
    let snapshot = capture(&unit_box(), 1e-9).expect("capture 失败");
    let topology = snapshot.topology.as_ref().expect("含摘要");
    assert_eq!(snapshot.face_count, 6);
    assert_eq!(snapshot.edge_count, 12);
    assert_eq!(snapshot.vertex_count, 8);
    assert!(snapshot.valid, "单位盒必须 valid=true");
    assert!(topology.solid, "单位盒 naked_edges 为空 → solid=true");
    assert_eq!(topology.face_areas.len(), 6);
    for (face, area) in topology.face_areas.iter().enumerate() {
        close(*area, 1.0, 1e-9, &format!("faceAreas[{face}]"));
    }
    assert_eq!(
        topology.face_triangle_counts,
        vec![2usize; 6],
        "每张平面四边形面应三角化成 2 个三角形"
    );
    assert_eq!(topology.edges.len(), 12);
    for (edge, info) in topology.edges.iter().enumerate() {
        assert_eq!(
            info.points.len(),
            2,
            "盒子的 12 条边都是直线，折线应含 2 个端点（edge {edge}）"
        );
        assert_eq!(
            info.face_indices.len(),
            2,
            "闭合盒每条边恰被 2 张面共享（edge {edge}）"
        );
    }
    close(snapshot.area, 6.0, 1e-12, "area");
    close(snapshot.bounds.min.x, -0.5, 1e-12, "bounds.min.x");
    close(snapshot.bounds.max.z, 0.5, 1e-12, "bounds.max.z");
}

#[test]
fn capture_faces_two_adjacent_faces_yields_open_shell() {
    let brep = unit_box();
    let full = capture(&brep, 1e-9).expect("capture 失败");
    // 从拓扑摘要里找一条被 2 张面共享的边，确保选中的两张面确实相邻。
    let (first, second) = full
        .topology
        .as_ref()
        .expect("含摘要")
        .edges
        .iter()
        .find_map(|edge| match edge.face_indices.as_slice() {
            [first, second, ..] => Some((*first, *second)),
            _ => None,
        })
        .expect("单位盒必须存在共享边");

    let snapshot = capture_faces(&brep, &[second, first], 1e-9).expect("capture_faces 失败");
    let topology = snapshot.topology.as_ref().expect("含摘要");
    assert_eq!(snapshot.face_count, 2, "两张面缝成的 Brep 必须恰好 2 张面");
    assert_eq!(topology.face_areas.len(), 2);
    let sum: f64 = topology.face_areas.iter().sum();
    close(sum, 2.0, 1e-9, "两张面的 faceAreas 之和");
    close(snapshot.area, sum, 1e-12, "area 必须等于逐面面积之和");
    close(snapshot.area, 2.0, 1e-9, "选中两面的面积");

    // 开放壳：不是实体，naked_edges 必须非空（如实断言，不硬凑闭合）。
    assert!(!topology.solid, "两张面缝成的开放壳不能声称 solid=true");
    assert!(snapshot.valid, "开放壳本身仍是合法 Brep（validate 通过）");
    let data = serde_json::to_value(&snapshot.data).expect("序列化");
    let restored = restore_value(CODEC, &data).expect("capture_faces 结果必须可 restore");
    restored
        .validate()
        .expect("缝出的开放壳必须通过 validate()");
    assert!(
        !naked_edges(&restored).is_empty(),
        "两张相邻面缝出的开放壳必须留下裸边（不是水密实体）"
    );
    assert_eq!(
        restored.faces.len(),
        2,
        "恢复后的 Brep 面数与快照 faceCount 一致"
    );

    // 请求顺序无关：按升序重排后缝合，结果与调用顺序无关。
    let reordered = capture_faces(&brep, &[first, second], 1e-9).expect("capture_faces 失败");
    assert_eq!(
        reordered.data, snapshot.data,
        "faces 顺序不同但集合相同 → payload 必须一致"
    );
}

#[test]
fn capture_faces_all_six_faces_is_closed_solid() {
    let brep = unit_box();
    let snapshot = capture_faces(&brep, &[0, 1, 2, 3, 4, 5], 1e-9).expect("capture_faces 失败");
    assert_eq!(snapshot.face_count, 6);
    assert!(
        snapshot.topology.as_ref().expect("含摘要").solid,
        "六个面全部选中应缝回闭合实体"
    );
    assert!(snapshot.topology.as_ref().expect("含摘要").face_areas.len() == 6);
    close(snapshot.area, 6.0, 1e-9, "六面面积");
}

#[test]
fn capture_faces_rejects_empty_duplicate_and_out_of_range() {
    let brep = unit_box();
    let empty = capture_faces(&brep, &[], 1e-9).expect_err("空 faces 必须失败");
    assert_eq!(empty.code, "snapshot.faces");
    let duplicate = capture_faces(&brep, &[0, 0], 1e-9).expect_err("重复 faces 必须失败");
    assert_eq!(duplicate.code, "snapshot.faces");
    let out_of_range = capture_faces(&brep, &[0, 6], 1e-9).expect_err("越界 faces 必须失败");
    assert_eq!(out_of_range.code, "snapshot.faces");
    assert!(
        out_of_range.message.contains("越界"),
        "越界错误必须说明越界（不静默丢弃）：{}",
        out_of_range.message
    );
}

#[test]
fn restore_rejects_foreign_codec_and_bad_payloads() {
    // 外部 codec：unsupported-codec，且报文写明两边 codec。
    let error = restore("occt-brep@1", "whatever").expect_err("外部 codec 必须失败");
    assert_eq!(error.kind, RestoreErrorKind::UnsupportedCodec);
    assert_eq!(error.code(), "unsupported-codec");
    assert!(
        error.message.contains("occt-brep@1") && error.message.contains("geom-brep@1"),
        "unsupported-codec 报文必须写明两边 codec：{}",
        error.message
    );

    // JSON 损坏：invalid-payload。
    let error = restore(CODEC, "{bad").expect_err("坏 JSON 必须失败");
    assert_eq!(error.kind, RestoreErrorKind::InvalidPayload);
    assert_eq!(error.code(), "invalid-payload");

    // JSON 合法但几何非法（面引用不存在的曲面、环为空）：invalid-payload。
    let invalid_geometry = concat!(
        r#"{"surfaces":[],"curves":[],"trims":[],"loops":[],"#,
        r#""faces":[{"surface":0,"loops":[]}]}"#
    );
    let error = restore(CODEC, invalid_geometry).expect_err("几何非法的合法 JSON 必须失败");
    assert_eq!(error.kind, RestoreErrorKind::InvalidPayload);
    assert_eq!(error.code(), "invalid-payload");
    assert!(
        error.message.contains("校验"),
        "几何非法必须说明 validate 失败：{}",
        error.message
    );
}

#[test]
fn restore_accepts_empty_but_valid_brep() {
    // 空 Brep 是合法 Brep（validate 通过），restore 必须接受。
    let data = serde_json::to_string(&Brep::default()).expect("序列化失败");
    let restored = restore(CODEC, &data).expect("空 Brep 必须可还原");
    assert_eq!(restored, Brep::default());
    let snapshot = capture(&restored, 1e-9).expect("空 Brep 的 capture 必须成功");
    assert_eq!(snapshot.face_count, 0);
    assert_eq!(snapshot.edge_count, 0);
    assert_eq!(snapshot.vertex_count, 0);
    close(snapshot.area, 0.0, 0.0, "空 Brep 面积");
    close(snapshot.bounds.min.x, 0.0, 0.0, "空 Brep bounds 归零");
}
