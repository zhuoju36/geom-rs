//! `geom-sidecar --model` 黑盒协议测试：NDJSON 请求/响应、错误矩阵、会话生命周期。
//!
//! 覆盖任务书验收 3–10：单位盒体积/面积/包围盒、三轴偏移立方体布尔体积、
//! 圆柱/环面解析值、平移/旋转/缩放/负缩放、query centroid/bounds、
//! tessellate（无 NaN、faceOfTriangle 与三角形一一对应）、错误矩阵与进程存活、
//! 会话 create/status/dispose/close 生命周期。

use std::io::{Read, Write};
use std::process::{Command, Output, Stdio};
use std::time::{Duration, Instant};

use serde_json::Value;

const TIMEOUT: Duration = Duration::from_secs(30);

/// 跑一段固定的 NDJSON 脚本，返回 stdout 的逐行 JSON 响应与原进程输出。
fn run_model(lines: &[&str]) -> (Vec<Value>, Output) {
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

fn assert_ok(response: &Value, op: &str) {
    assert_eq!(response["ok"], true, "响应失败：{response}");
    assert_eq!(response["op"], op, "响应 op 不符：{response}");
}

fn number(value: &Value) -> f64 {
    value.as_f64().expect("数值字段")
}

fn assert_relative(actual: f64, expected: f64, relative: f64, label: &str) {
    let error = (actual - expected).abs();
    assert!(
        error <= relative * expected.abs().max(1.0),
        "{label}: 实际 {actual}，期望 {expected}，绝对差 {error}"
    );
}

fn box_line(id: &str, center: [f64; 3], size: [f64; 3]) -> String {
    format!(
        "{{\"op\":\"create\",\"id\":\"{id}\",\"kind\":\"box\",\"params\":{{\"center\":{center:?},\"size\":{size:?}}}}}"
    )
}

fn query_line(id: &str) -> String {
    format!("{{\"op\":\"query\",\"id\":\"{id}\"}}")
}

/* ───────────────────────── 验收 3 / 8：单位盒 ───────────────────────── */

#[test]
fn unit_box_create_query_matches_analytic_values() {
    let lines = [
        box_line("b1", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]),
        query_line("b1"),
        "{\"op\":\"close\"}".to_string(),
    ];
    let refs: Vec<&str> = lines.iter().map(String::as_str).collect();
    let (responses, output) = run_model(&refs);
    assert!(output.status.success(), "退出码应为 0");
    assert_eq!(responses.len(), 3);

    let create = &responses[0];
    assert_ok(create, "create");
    assert_eq!(create["id"], "b1");
    assert_eq!(create["faces"], 6);
    assert_eq!(create["edges"], 12);
    assert_eq!(create["vertices"], 8);

    let query = &responses[1];
    assert_ok(query, "query");
    assert_relative(number(&query["volume"]), 1.0, 1e-9, "体积");
    assert_relative(number(&query["area"]), 6.0, 1e-9, "面积");
    assert_eq!(query["valid"], true);
    for component in query["centroid"].as_array().expect("centroid") {
        assert!(number(component).abs() <= 1e-12, "质心分量应为 0");
    }
    let bounds = &query["bounds"];
    for (name, expected) in [("min", -0.5), ("max", 0.5)] {
        let values = bounds[name].as_array().expect("bounds");
        assert_eq!(values.len(), 3);
        for value in values {
            assert_relative(number(value), expected, 1e-12, name);
        }
    }
}

/* ───────────────────────── 验收 4：布尔 ───────────────────────── */

#[test]
fn offset_box_boolean_three_ops_match_analytic_volumes() {
    let lines = [
        box_line("b1", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]),
        box_line("b2", [0.5, 0.0, 0.0], [1.0, 1.0, 1.0]),
        // 任务书示例的重复键写法（serde_json 取最后一个 op = union）也必须可用。
        "{\"op\":\"boolean\",\"id\":\"b3\",\"op\":\"union\",\"a\":\"b1\",\"b\":\"b2\"}".to_string(),
        "{\"op\":\"boolean\",\"id\":\"b4\",\"booleanOp\":\"intersection\",\"a\":\"b1\",\"b\":\"b2\"}"
            .to_string(),
        "{\"op\":\"difference\",\"id\":\"b5\",\"a\":\"b1\",\"b\":\"b2\"}".to_string(),
        query_line("b3"),
        query_line("b4"),
        query_line("b5"),
        "{\"op\":\"close\"}".to_string(),
    ];
    let refs: Vec<&str> = lines.iter().map(String::as_str).collect();
    let (responses, output) = run_model(&refs);
    assert!(output.status.success());
    assert_eq!(responses.len(), 9);

    let union = &responses[2];
    assert_ok(union, "boolean");
    assert_eq!(union["valid"], true);
    assert_relative(number(&union["volume"]), 1.5, 1e-9, "union 响应体积");
    assert_relative(number(&union["area"]), 8.0, 1e-9, "union 响应面积");
    for (index, expected) in [(3, 0.5), (4, 0.5)] {
        assert_ok(&responses[index], "boolean");
        assert_relative(
            number(&responses[index]["volume"]),
            expected,
            1e-9,
            "布尔响应体积",
        );
    }
    for (index, expected, label) in [
        (5, 1.5, "union"),
        (6, 0.5, "intersection"),
        (7, 0.5, "difference"),
    ] {
        let query = &responses[index];
        assert_ok(query, "query");
        assert_eq!(query["valid"], true);
        assert_relative(number(&query["volume"]), expected, 1e-9, label);
    }
}

/* ───────────────────────── 验收 5 / 6：圆柱、环面 ───────────────────────── */

#[test]
fn cylinder_and_torus_query_match_analytic_values() {
    let lines = [
        "{\"op\":\"create\",\"id\":\"c1\",\"kind\":\"cylinder\",\"params\":{\"base\":[0,0,0],\"axis\":[0,0,1],\"ref\":[1,0,0],\"radius\":0.5,\"height\":1}}".to_string(),
        "{\"op\":\"create\",\"id\":\"t1\",\"kind\":\"torus\",\"params\":{\"center\":[0,0,0],\"axis\":[0,0,1],\"ref\":[1,0,0],\"majorRadius\":1,\"minorRadius\":0.25}}".to_string(),
        query_line("c1"),
        query_line("t1"),
        "{\"op\":\"close\"}".to_string(),
    ];
    let refs: Vec<&str> = lines.iter().map(String::as_str).collect();
    let (responses, output) = run_model(&refs);
    assert!(output.status.success());
    let cylinder = &responses[2];
    assert_ok(cylinder, "query");
    assert_eq!(cylinder["valid"], true);
    assert_relative(
        number(&cylinder["volume"]),
        std::f64::consts::FRAC_PI_4,
        1e-9,
        "圆柱体积 π/4",
    );
    assert_relative(
        number(&cylinder["area"]),
        4.712_388_980_384_69,
        1e-9,
        "圆柱面积 3π/2",
    );
    let torus = &responses[3];
    assert_ok(torus, "query");
    assert_eq!(torus["valid"], true);
    assert_relative(
        number(&torus["volume"]),
        1.233_700_550_136_17,
        1e-9,
        "环面体积 2π²Rr²",
    );
}

/* ───────────────────────── 验收 7：变换 ───────────────────────── */

#[test]
fn translate_rotate_scale_and_negative_scale_are_observable() {
    let lines = [
        box_line("b1", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]),
        box_line("wide", [0.0, 0.0, 0.0], [2.0, 1.0, 1.0]),
        "{\"op\":\"transform\",\"id\":\"moved\",\"source\":\"b1\",\"translate\":[0,0,1]}".to_string(),
        "{\"op\":\"transform\",\"id\":\"rotated\",\"source\":\"wide\",\"rotate\":{\"axis\":[0,0,1],\"angleDeg\":90}}".to_string(),
        "{\"op\":\"transform\",\"id\":\"scaled\",\"source\":\"b1\",\"scale\":[2,1,1]}".to_string(),
        "{\"op\":\"transform\",\"id\":\"mirrored\",\"source\":\"b1\",\"scale\":[-1,1,1]}".to_string(),
        query_line("b1"),
        query_line("moved"),
        query_line("rotated"),
        query_line("scaled"),
        query_line("mirrored"),
        "{\"op\":\"close\"}".to_string(),
    ];
    let refs: Vec<&str> = lines.iter().map(String::as_str).collect();
    let (responses, output) = run_model(&refs);
    assert!(output.status.success());
    assert_eq!(responses.len(), 12);

    for response in &responses[2..=5] {
        assert_ok(response, "transform");
    }
    let before = &responses[6];
    let moved = &responses[7];
    let before_min_z = number(&before["bounds"]["min"][2]);
    let moved_min_z = number(&moved["bounds"]["min"][2]);
    let before_max_z = number(&before["bounds"]["max"][2]);
    let moved_max_z = number(&moved["bounds"]["max"][2]);
    assert_relative(moved_min_z - before_min_z, 1.0, 1e-12, "z 平移 min");
    assert_relative(moved_max_z - before_max_z, 1.0, 1e-12, "z 平移 max");
    assert_relative(number(&moved["volume"]), 1.0, 1e-9, "平移体积");

    let rotated = &responses[8];
    assert_relative(
        number(&rotated["bounds"]["min"][0]),
        -0.5,
        1e-9,
        "旋转 min.x",
    );
    assert_relative(
        number(&rotated["bounds"]["max"][0]),
        0.5,
        1e-9,
        "旋转 max.x",
    );
    assert_relative(
        number(&rotated["bounds"]["min"][1]),
        -1.0,
        1e-9,
        "旋转 min.y",
    );
    assert_relative(
        number(&rotated["bounds"]["max"][1]),
        1.0,
        1e-9,
        "旋转 max.y",
    );

    let scaled = &responses[9];
    assert_relative(number(&scaled["volume"]), 2.0, 1e-9, "三轴缩放体积");

    let mirrored = &responses[10];
    assert_eq!(mirrored["valid"], true);
    let mirrored_volume = number(&mirrored["volume"]);
    assert!(mirrored_volume > 0.0, "负缩放后体积必须为正");
    assert_relative(mirrored_volume, 1.0, 1e-9, "负缩放体积");
    assert_relative(
        number(&mirrored["bounds"]["min"][0]),
        -0.5,
        1e-9,
        "镜像 min.x",
    );
    assert_relative(
        number(&mirrored["bounds"]["max"][0]),
        0.5,
        1e-9,
        "镜像 max.x",
    );
}

/* ───────────────────────── 验收 8：tessellate ───────────────────────── */

#[test]
fn tessellate_returns_finite_positions_and_face_of_triangle() {
    let lines = [
        box_line("b1", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]),
        "{\"op\":\"tessellate\",\"id\":\"b1\",\"deflection\":0.01,\"angle\":0.35,\"maxTriangles\":200000}".to_string(),
        "{\"op\":\"close\"}".to_string(),
    ];
    let refs: Vec<&str> = lines.iter().map(String::as_str).collect();
    let (responses, output) = run_model(&refs);
    assert!(output.status.success());
    let mesh = &responses[1];
    assert_ok(mesh, "tessellate");
    let positions = mesh["positions"].as_array().expect("positions");
    let normals = mesh["normals"].as_array().expect("normals");
    let indices = mesh["indices"].as_array().expect("indices");
    let face_of_triangle = mesh["faceOfTriangle"].as_array().expect("faceOfTriangle");
    assert!(!positions.is_empty());
    assert_eq!(positions.len(), normals.len());
    assert_eq!(indices.len(), face_of_triangle.len());
    assert!(indices.len() >= 12, "单位盒至少 12 个三角形");
    for position in positions {
        let values = position.as_array().expect("position");
        assert_eq!(values.len(), 3);
        assert!(values.iter().all(|value| number(value).is_finite()));
    }
    for normal in normals {
        assert!(normal
            .as_array()
            .unwrap()
            .iter()
            .all(|value| number(value).is_finite()));
    }
    for (triangle, face) in indices.iter().zip(face_of_triangle) {
        let triangle = triangle.as_array().expect("indices");
        assert_eq!(triangle.len(), 3);
        for vertex in triangle {
            let vertex = vertex.as_u64().expect("index") as usize;
            assert!(vertex < positions.len(), "索引越界");
        }
        let face = face.as_u64().expect("faceOfTriangle") as usize;
        assert!(face < 6, "面归属越界：{face}");
    }
    assert_eq!(mesh["faceCount"].as_u64(), Some(6));
}

#[test]
fn unified_tessellate_flat_raycast_and_dispose_work_across_namespaces() {
    let lines = [
        box_line("b1", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]),
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[2,0,0],[2,2,0],[0,2,0]]}}".to_string(),
        "{\"op\":\"tessellate\",\"id\":\"b1\",\"flat\":true,\"includeEdges\":true}".to_string(),
        "{\"op\":\"tessellate\",\"id\":\"surface-1\",\"flat\":true}".to_string(),
        "{\"op\":\"raycast\",\"id\":\"surface-1\",\"origin\":[1,1,2],\"direction\":[0,0,-1]}".to_string(),
        "{\"op\":\"dispose\",\"id\":\"surface-1\"}".to_string(),
        "{\"op\":\"dispose\",\"id\":\"b1\"}".to_string(),
        "{\"op\":\"status\"}".to_string(),
        "{\"op\":\"close\"}".to_string(),
    ];
    let refs: Vec<&str> = lines.iter().map(String::as_str).collect();
    let (responses, output) = run_model(&refs);
    assert!(output.status.success());

    let flat_body = &responses[2];
    assert_ok(flat_body, "tessellate");
    assert_eq!(flat_body["flat"], true);
    assert_eq!(flat_body["faceCount"], 6);
    assert!(flat_body["edges"].as_array().is_some());
    let flat_pos = flat_body["positions"].as_array().unwrap();
    let flat_norm = flat_body["normals"].as_array().unwrap();
    let flat_idx = flat_body["indices"].as_array().unwrap();
    let flat_faces = flat_body["faceOfTriangle"].as_array().unwrap();
    assert_eq!(flat_pos.len() % 3, 0);
    assert_eq!(flat_pos.len(), flat_norm.len());
    assert_eq!(flat_idx.len(), flat_faces.len() * 3);

    let flat_surf = &responses[3];
    assert_ok(flat_surf, "tessellate");
    assert_eq!(flat_surf["flat"], true);
    assert_eq!(flat_surf["faceCount"], 1);

    let hit = &responses[4];
    assert_ok(hit, "raycast");
    assert_eq!(hit["hit"]["face"], 0);
    assert_relative(
        number(&hit["hit"]["distance"]),
        2.0,
        1e-9,
        "raycast distance",
    );

    assert_eq!(responses[5]["freed"], true);
    assert_eq!(responses[6]["freed"], true);
    assert_eq!(responses[7]["bodies"], 0);
    assert_eq!(responses[7]["surfaces"], 0);
}

/* ───────────────────────── 验收 9：错误矩阵与存活 ───────────────────────── */

#[test]
fn error_matrix_does_not_kill_the_process() {
    let lines = [
        "{\"op\":\"query\",\"id\":\"missing\"}".to_string(),
        "{\"op\":\"create\",\"id\":\"bad\",\"kind\":\"cylinder\",\"params\":{\"radius\":-1,\"height\":1}}".to_string(),
        "{\"op\":\"create\",\"id\":\"pyr\",\"kind\":\"pyramid\",\"params\":{}}".to_string(),
        "this is not json".to_string(),
        "{\"op\":\"nope\"}".to_string(),
        "{}".to_string(),
        "{\"op\":\"status\"}".to_string(),
        "{\"op\":\"close\"}".to_string(),
    ];
    let refs: Vec<&str> = lines.iter().map(String::as_str).collect();
    let (responses, output) = run_model(&refs);
    // 前 6 条是错误响应，第 7 条 status 仍成功，第 8 条 close 后退出码 0。
    assert!(output.status.success(), "坏请求不应终止进程");
    assert_eq!(responses.len(), 8);
    assert_eq!(responses[0]["ok"], false);
    assert_eq!(responses[0]["code"], "body-not-found");
    assert_eq!(responses[1]["code"], "invalid-parameter");
    assert_eq!(responses[2]["code"], "unsupported-kind");
    assert_eq!(responses[3]["code"], "invalid-parameter");
    assert_eq!(responses[4]["code"], "invalid-parameter");
    assert_eq!(responses[5]["code"], "invalid-parameter");
    assert_eq!(responses[6]["ok"], true);
    assert_eq!(responses[6]["op"], "status");
    assert_eq!(responses[6]["bodies"], 0);
    assert_eq!(responses[7]["op"], "close");
}

/* ───────────────────────── 验收 10：会话生命周期 ───────────────────────── */

#[test]
fn session_lifecycle_counts_bodies_and_dispose_is_idempotent() {
    let lines = [
        box_line("a", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]),
        box_line("b", [2.0, 0.0, 0.0], [1.0, 1.0, 1.0]),
        "{\"op\":\"status\"}".to_string(),
        "{\"op\":\"dispose\",\"id\":\"a\"}".to_string(),
        "{\"op\":\"status\"}".to_string(),
        "{\"op\":\"dispose\",\"id\":\"a\"}".to_string(),
        "{\"op\":\"close\"}".to_string(),
    ];
    let refs: Vec<&str> = lines.iter().map(String::as_str).collect();
    let (responses, output) = run_model(&refs);
    assert!(output.status.success(), "close 后退出码必须为 0");
    assert_eq!(responses[2]["bodies"], 2);
    assert_eq!(responses[3]["freed"], true);
    assert_eq!(responses[4]["bodies"], 1);
    assert_eq!(responses[5]["ok"], true);
    assert_eq!(responses[5]["freed"], false);
    assert_eq!(responses[6]["op"], "close");
    // 空行被忽略（不产生响应）。
    let (responses, _) = run_model(&["", "   ", "{\"op\":\"status\"}", "{\"op\":\"close\"}"]);
    assert_eq!(responses.len(), 2);
}

#[test]
fn stdin_eof_without_close_is_a_successful_run() {
    let (responses, output) = run_model(&["{\"op\":\"status\"}"]);
    assert!(output.status.success(), "EOF 应正常退出");
    assert_eq!(responses.len(), 1);
    assert_eq!(responses[0]["op"], "status");
}

#[test]
fn model_mode_rejects_tessellate_and_is_documented() {
    let run = |args: &[&str]| -> Output {
        Command::new(env!("CARGO_BIN_EXE_geom-sidecar"))
            .args(args)
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .output()
            .expect("启动 sidecar 失败")
    };
    let conflict = run(&["--model", "--tessellate"]);
    assert_eq!(conflict.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&conflict.stderr).contains("参数错误"));
    let help = run(&["--help"]);
    assert!(help.status.success());
    assert!(String::from_utf8_lossy(&help.stdout).contains("--model"));
}
