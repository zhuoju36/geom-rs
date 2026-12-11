//! `geom-sidecar --model` 的 BREP 快照（`brep.*`，协议 §10）协议测试。
//!
//! 全部走真实子进程的 NDJSON 往返（与 `model_protocol.rs` 同口径），覆盖：
//! `brep.capture` 的字段与拓扑摘要、`brep.capture_faces` 的开放壳、`brep.restore`
//! 的 `brep-N` 命名空间与 `unsupported-codec` / `invalid-payload` 错误矩阵、
//! 参数校验、`status.breps` 计数、失败不注册半成品、进程存活。

use std::io::{Read, Write};
use std::process::{Command, Output, Stdio};
use std::time::{Duration, Instant};

use serde_json::{json, Value};

const TIMEOUT: Duration = Duration::from_secs(60);

/// 跑一段固定的 NDJSON 脚本，返回 stdout 的逐行 JSON 响应与原进程输出。
fn run_model(lines: &[String]) -> (Vec<Value>, Output) {
    let mut child = Command::new(env!("CARGO_BIN_EXE_geom-sidecar"))
        .args(["--model"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("启动 geom-sidecar --model 失败");

    let payload = format!("{}\n", lines.join("\n"));
    let stdin = child.stdin.take().expect("stdin");
    let writer = std::thread::spawn(move || {
        let mut stdin = stdin;
        let _ = stdin.write_all(payload.as_bytes());
    });
    let mut stdout_pipe = child.stdout.take().expect("stdout");
    let stdout_reader = std::thread::spawn(move || {
        let mut buffer = Vec::new();
        let _ = stdout_pipe.read_to_end(&mut buffer);
        buffer
    });
    let mut stderr_pipe = child.stderr.take().expect("stderr");
    let stderr_reader = std::thread::spawn(move || {
        let mut buffer = Vec::new();
        let _ = stderr_pipe.read_to_end(&mut buffer);
        buffer
    });

    let deadline = Instant::now() + TIMEOUT;
    let status = loop {
        if let Some(status) = child.try_wait().expect("等待 sidecar 失败") {
            break status;
        }
        if Instant::now() >= deadline {
            let _ = child.kill();
            let _ = child.wait();
            panic!("--model 子进程超时（args = {:?}）", lines);
        }
        std::thread::sleep(Duration::from_millis(5));
    };
    let _ = writer.join();
    let stdout = stdout_reader.join().unwrap_or_default();
    let stderr = stderr_reader.join().unwrap_or_default();
    let text = String::from_utf8(stdout).expect("stdout 应为 UTF-8");
    let responses = text
        .lines()
        .map(|line| serde_json::from_str::<Value>(line).expect("响应行应为 JSON"))
        .collect();
    (
        responses,
        Output {
            status,
            stdout: text.into_bytes(),
            stderr,
        },
    )
}

fn create_box(id: &str) -> String {
    json!({
        "op": "create",
        "id": id,
        "kind": "box",
        "params": {"center": [0.0, 0.0, 0.0], "size": [1.0, 1.0, 1.0]},
    })
    .to_string()
}

fn capture_line(id: &str) -> String {
    json!({"op": "brep.capture", "id": id}).to_string()
}

fn capture_faces_line(id: &str, faces: Value) -> String {
    json!({"op": "brep.capture_faces", "id": id, "faces": faces}).to_string()
}

fn restore_line(codec: &str, data: Value) -> String {
    json!({"op": "brep.restore", "codec": codec, "data": data}).to_string()
}

fn close_line() -> String {
    "{\"op\":\"close\"}".to_string()
}

fn assert_ok(response: &Value, op: &str) {
    assert_eq!(response["ok"], true, "响应失败：{response}");
    assert_eq!(response["op"], op, "响应 op 不符：{response}");
}

fn assert_error(response: &Value, op: &str, code: &str) {
    assert_eq!(response["ok"], false, "响应应失败：{response}");
    assert_eq!(response["op"], op, "响应 op 不符：{response}");
    assert_eq!(response["code"], code, "错误码不符：{response}");
}

fn number(value: &Value) -> f64 {
    value.as_f64().expect("数值字段")
}

fn array(value: &Value) -> &Vec<Value> {
    value.as_array().expect("数组字段")
}

fn triple(value: &Value) -> [f64; 3] {
    let items = array(value);
    assert_eq!(items.len(), 3, "应为长度 3 的向量：{value}");
    [number(&items[0]), number(&items[1]), number(&items[2])]
}

fn close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    let error = (actual - expected).abs();
    assert!(
        error <= tolerance,
        "{label}: 实际 {actual}，期望 {expected}，绝对差 {error}（容差 {tolerance}）"
    );
}

fn assert_bounds(response: &Value, min: [f64; 3], max: [f64; 3]) {
    let bounds = &response["bounds"];
    let actual_min = triple(&bounds["min"]);
    let actual_max = triple(&bounds["max"]);
    for index in 0..3 {
        close(actual_min[index], min[index], 1e-12, "bounds.min");
        close(actual_max[index], max[index], 1e-12, "bounds.max");
    }
}

/// 断言快照响应与协议 §10 / ADR-0001 的字段口径（不含 mesh，v2 data 为结构化 JSON 对象）。
fn assert_snapshot(response: &Value, op: &str) {
    assert_ok(response, op);
    assert_eq!(response["codec"], "geom-brep@2");
    assert!(
        response.get("mesh").is_none() && response.get("positions").is_none(),
        "快照不得携带网格（协议 §10 由 bio 用既有 tessellate 取）：{response}"
    );
    let parsed = response["data"]
        .as_object()
        .expect("v2 data 必须是结构化 JSON 对象");
    assert_eq!(
        parsed["faces"].as_array().expect("data.faces").len(),
        number(&response["faceCount"]) as usize,
        "data 解析出的面数必须等于 faceCount"
    );
    let topology = &response["topology"];
    assert_eq!(
        array(&topology["faceAreas"]).len(),
        number(&response["faceCount"]) as usize,
        "faceAreas 长度必须等于 faceCount"
    );
    assert_eq!(
        array(&topology["faceTriangleCounts"]).len(),
        number(&response["faceCount"]) as usize,
        "faceTriangleCounts 长度必须等于 faceCount"
    );
    assert_eq!(
        array(&topology["edges"]).len(),
        number(&response["edgeCount"]) as usize,
        "edges 长度必须等于 edgeCount"
    );
    for edge in array(&topology["edges"]) {
        assert!(array(&edge["points"]).len() >= 2, "边折线至少 2 点：{edge}");
        assert!(
            !array(&edge["faceIndices"]).is_empty(),
            "边必须至少属于一张面：{edge}"
        );
    }
}

/* ───────────────────────── capture / restore 往返 ───────────────────────── */

#[test]
fn capture_restore_roundtrip_and_topology_numbers() {
    let lines = vec![
        create_box("body-1"),
        capture_line("body-1"),
        json!({"op": "status"}).to_string(),
        close_line(),
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success(), "退出码应为 0：{output:?}");
    assert_eq!(responses.len(), 4);

    let create = &responses[0];
    assert_ok(create, "create");
    assert_eq!(create["faces"], 6);
    assert_eq!(create["edges"], 12);
    assert_eq!(create["vertices"], 8);

    let capture = &responses[1];
    assert_snapshot(capture, "brep.capture");
    assert_eq!(capture["faceCount"], 6);
    assert_eq!(capture["edgeCount"], 12);
    assert_eq!(capture["vertexCount"], 8);
    assert_eq!(capture["valid"], true);
    close(number(&capture["area"]), 6.0, 1e-12, "area");
    assert_bounds(capture, [-0.5, -0.5, -0.5], [0.5, 0.5, 0.5]);

    // 拓扑摘要口径：单位盒 6 面 × 2 三角形、12 条边各属 2 张面、solid=true。
    let topology = &capture["topology"];
    assert_eq!(topology["solid"], true);
    let face_areas = array(&topology["faceAreas"]);
    assert_eq!(face_areas.len(), 6);
    for area in face_areas {
        close(number(area), 1.0, 1e-9, "faceAreas[]");
    }
    assert_eq!(
        array(&topology["faceTriangleCounts"]),
        &vec![json!(2); 6],
        "每张平面四边形面应三角化成 2 个三角形"
    );
    let edges = array(&topology["edges"]);
    assert_eq!(edges.len(), 12);
    for edge in edges {
        assert_eq!(array(&edge["points"]).len(), 2, "盒边是直线：{edge}");
        assert_eq!(array(&edge["faceIndices"]).len(), 2, "闭合盒共享边：{edge}");
    }

    // status 新增 breps 计数（capture 不注册 brep）。
    assert_ok(&responses[2], "status");
    assert_eq!(responses[2]["bodies"], 1);
    assert_eq!(responses[2]["breps"], 0);

    // restore：新的 brep-N，几何指标与捕获一致；重复 restore 生成新 id；同时兼容 v1 字符串还原。
    let data = capture["data"].clone();
    let legacy_data = Value::String(serde_json::to_string(&data).unwrap());
    let restore_script = vec![
        restore_line("geom-brep@2", data),
        restore_line("geom-brep@1", legacy_data),
        json!({"op": "brep.capture", "id": "brep-1", "includeSummary": false}).to_string(),
        json!({"op": "status"}).to_string(),
        close_line(),
    ];
    let (restored, output) = run_model(&restore_script);
    assert!(output.status.success(), "退出码应为 0：{output:?}");
    for (index, expected_id) in ["brep-1", "brep-2"].iter().enumerate() {
        let response = &restored[index];
        assert_ok(response, "brep.restore");
        assert_eq!(
            response["id"].as_str(),
            Some(*expected_id),
            "还原 id 必须是 {expected_id}：{response}"
        );
        assert_eq!(response["kind"], "polysurface");
        assert_eq!(response["faceCount"], 6);
        assert_eq!(response["valid"], true);
        close(number(&response["area"]), 6.0, 1e-12, "restore.area");
        assert_bounds(response, [-0.5, -0.5, -0.5], [0.5, 0.5, 0.5]);
    }
    assert_ok(&restored[2], "brep.capture");
    assert!(
        restored[2].get("topology").is_none(),
        "includeSummary=false 不应输出 topology 摘要"
    );
    assert_ok(&restored[3], "status");
    assert_eq!(restored[3]["breps"], 2, "每次 restore 都是一条新的 brep-N");
    assert_eq!(restored[3]["bodies"], 0, "restore 不进 bodies 表");
}

/* ───────────────────────── capture_faces：开放壳 ───────────────────────── */

#[test]
fn capture_faces_two_adjacent_faces_yields_open_shell() {
    // 先 capture 全实体，从拓扑摘要里找一条共享边确定相邻面下标。
    let (initial, _) = run_model(&[create_box("body-1"), capture_line("body-1")]);
    let capture = &initial[1];
    assert_snapshot(capture, "brep.capture");
    let (first, second) = array(&capture["topology"]["edges"])
        .iter()
        .find_map(|edge| match array(&edge["faceIndices"]).as_slice() {
            [first, second, ..] => Some((first.as_u64().unwrap(), second.as_u64().unwrap())),
            _ => None,
        })
        .expect("单位盒必须存在共享边");

    let lines = vec![
        create_box("body-1"),
        capture_faces_line("body-1", json!([first, second])),
        close_line(),
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success(), "退出码应为 0：{output:?}");
    let snapshot = &responses[1];
    assert_snapshot(snapshot, "brep.capture_faces");
    assert_eq!(
        snapshot["faceCount"], 2,
        "两张面缝成的 Brep 必须恰好 2 张面"
    );
    assert_eq!(
        snapshot["topology"]["solid"], false,
        "开放壳不能声称 solid=true"
    );
    assert_eq!(
        array(&snapshot["topology"]["faceTriangleCounts"]),
        &vec![json!(2); 2]
    );
    let face_areas = array(&snapshot["topology"]["faceAreas"]);
    assert_eq!(face_areas.len(), 2);
    let mut sum = 0.0;
    for area in face_areas {
        close(number(area), 1.0, 1e-9, "faceAreas[]");
        sum += number(area);
    }
    close(
        number(&snapshot["area"]),
        sum,
        1e-12,
        "area 必须等于两面之和",
    );
    close(sum, 2.0, 1e-9, "选中两面面积");
    assert_eq!(snapshot["edgeCount"], 7, "两张四边形面共享一条边 → 7 条边");
    // 两面共享一条边（2 条 trim），其余 6 条是开放边界。
    let shared = array(&snapshot["topology"]["edges"])
        .iter()
        .filter(|edge| array(&edge["faceIndices"]).len() == 2)
        .count();
    assert_eq!(shared, 1, "两张面只能共享一条边");

    // 缝出的开放壳仍可 restore（合法 Brep，不是半成品）。
    let data = snapshot["data"].clone();
    let (restored, output) = run_model(&[restore_line("geom-brep@2", data), close_line()]);
    assert!(output.status.success(), "退出码应为 0：{output:?}");
    assert_ok(&restored[0], "brep.restore");
    assert_eq!(restored[0]["faceCount"], 2);
    assert_eq!(restored[0]["valid"], true);
    close(number(&restored[0]["area"]), 2.0, 1e-9, "restore.area");

    // faces 顺序无关：升序重排后缝合，payload 一致。
    let (reordered, _) = run_model(&[
        create_box("body-1"),
        capture_faces_line("body-1", json!([second, first])),
        close_line(),
    ]);
    assert_eq!(
        reordered[1]["data"], snapshot["data"],
        "faces 顺序不同但集合相同 → payload 必须一致"
    );
}

/* ───────────────────────── restore 错误矩阵 ───────────────────────── */

#[test]
fn restore_rejects_foreign_codec_and_bad_payloads() {
    let (initial, _) = run_model(&[create_box("body-1"), capture_line("body-1")]);
    let data = initial[1]["data"].clone();
    let invalid_geometry =
        r#"{"surfaces":[],"curves":[],"trims":[],"loops":[],"faces":[{"surface":0,"loops":[]}]}"#;

    let lines = vec![
        restore_line("occt-brep@1", data.clone()),
        restore_line("geom-brep@2", json!("{bad")),
        restore_line("geom-brep@2", json!(invalid_geometry)),
        restore_line("geom-brep@2", json!("")),
        json!({"op": "brep.restore", "data": data.clone()}).to_string(),
        json!({"op": "brep.restore", "codec": "geom-brep@2"}).to_string(),
        json!({"op": "brep.restore", "codec": 42, "data": data}).to_string(),
        json!({"op": "brep.restore", "codec": "geom-brep@2", "data": 42}).to_string(),
        json!({"op": "status"}).to_string(),
        close_line(),
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success(), "退出码应为 0：{output:?}");

    // 外部 codec：unsupported-codec，报文写明两边 codec。
    assert_error(&responses[0], "brep.restore", "unsupported-codec");
    let message = responses[0]["message"].as_str().unwrap();
    assert!(
        message.contains("occt-brep@1") && message.contains("geom-brep@2"),
        "报文必须写明两边 codec：{message}"
    );

    // JSON 损坏 / JSON 合法但几何非法 / 空 data：invalid-payload。
    for response in &responses[1..4] {
        assert_error(response, "brep.restore", "invalid-payload");
    }

    // codec / data 缺失或类型不对：invalid-parameter。
    for response in &responses[4..8] {
        assert_error(response, "brep.restore", "invalid-parameter");
    }

    // 任何失败都不注册半成品，进程仍存活。
    assert_ok(&responses[8], "status");
    assert_eq!(responses[8]["breps"], 0, "失败的 restore 不得注册 brep-N");
    assert_eq!(responses[8]["bodies"], 0, "restore 不进 bodies 表");
}

/* ───────────────────────── capture / capture_faces 参数错误 ───────────────────────── */

#[test]
fn capture_errors_keep_session_alive() {
    let lines = vec![
        create_box("body-1"),
        capture_line("missing"),
        capture_faces_line("body-1", json!([])),
        capture_faces_line("body-1", json!([0, 0])),
        capture_faces_line("body-1", json!([0, 6])),
        capture_faces_line("body-1", json!([-1])),
        capture_faces_line("body-1", json!([1.5])),
        capture_faces_line("body-1", json!("0")),
        json!({"op": "brep.capture_faces", "id": "body-1"}).to_string(),
        json!({"op": "brep.nope"}).to_string(),
        json!({"op": "status"}).to_string(),
        capture_line("body-1"),
        close_line(),
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success(), "退出码应为 0：{output:?}");

    assert_error(&responses[1], "brep.capture", "body-not-found");
    for (index, response) in responses[2..10].iter().enumerate() {
        assert_error(
            response,
            if index == 7 {
                "brep.nope"
            } else {
                "brep.capture_faces"
            },
            "invalid-parameter",
        );
    }
    assert_ok(&responses[10], "status");
    assert_eq!(responses[10]["bodies"], 1);
    assert_eq!(responses[10]["breps"], 0);
    // 坏请求之后进程仍然能正常 capture（未被杀死）。
    assert_snapshot(&responses[11], "brep.capture");
}

/* ───────────────────────── capture：body-N / brep-N / surface-N ───────────────────────── */

#[test]
fn capture_accepts_surface_and_brep_namespaces() {
    let lines = vec![
        // surface-1：4×4 平面，表里存的是单面 Brep。
        json!({
            "op": "surface.create",
            "spec": {"kind": "planar", "points": [[0, 0, 0], [4, 0, 0], [4, 4, 0], [0, 4, 0]]},
        })
        .to_string(),
        // surface-N 直接快照：faceCount 恒为 1，area = 单面面积 16。
        capture_line("surface-1"),
        // P2 结果：把 surface-1 加厚成 4×4×0.5 实体，进 brep-N 表。
        json!({"op": "brep.apply", "id": "surface-1", "kind": "thicken", "thickness": 0.5})
            .to_string(),
        // brep-N 也能 capture。
        capture_line("brep-1"),
        // capture_faces 对 brep-N：取两个面 → faceCount=2。
        capture_faces_line("brep-1", json!([0, 1])),
        // surface-N 只有一张面：faces=[1] 越界 → invalid-parameter。
        capture_faces_line("surface-1", json!([1])),
        // 不存在的 id：按前缀回对应命名空间的错误码。
        capture_line("body-9"),
        capture_line("brep-9"),
        capture_line("surface-9"),
        json!({"op": "status"}).to_string(),
        close_line(),
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success(), "退出码应为 0：{output:?}");

    let surface = &responses[1];
    assert_snapshot(surface, "brep.capture");
    assert_eq!(surface["faceCount"], 1, "surface-N 是单面 Brep");
    assert_eq!(surface["topology"]["solid"], false);
    close(number(&surface["area"]), 16.0, 1e-9, "surface 面积");
    // 快照 data 里只有一张面，且面积与响应一致。
    assert_eq!(
        array(&surface["topology"]["faceAreas"]),
        &vec![json!(number(&surface["area"]))],
        "单面快照的 faceAreas 应只有一项且等于 area"
    );

    let thicken = &responses[2];
    assert_ok(thicken, "brep.apply");
    assert_eq!(thicken["kind"], "thicken");
    assert_eq!(thicken["id"], "brep-1");

    let brep = &responses[3];
    assert_snapshot(brep, "brep.capture");
    assert_eq!(brep["faceCount"], 6, "4×4×0.5 加厚实体是 6 面盒体");
    close(number(&brep["area"]), 40.0, 1e-9, "brep-N 面积");
    assert_eq!(brep["valid"], true);

    let faces = &responses[4];
    assert_snapshot(faces, "brep.capture_faces");
    assert_eq!(faces["faceCount"], 2, "取两个面必须得到 2 张面");
    assert_eq!(
        array(&faces["topology"]["faceAreas"]).len(),
        2,
        "两个选中面各一个面积"
    );

    assert_error(&responses[5], "brep.capture_faces", "invalid-parameter");
    assert_error(&responses[6], "brep.capture", "body-not-found");
    assert_error(&responses[7], "brep.capture", "brep-not-found");
    assert_error(&responses[8], "brep.capture", "surface-not-found");

    assert_ok(&responses[9], "status");
    assert_eq!(responses[9]["surfaces"], 1);
    assert_eq!(responses[9]["breps"], 1, "只有 brep.apply 的结果进 brep-N");
}
