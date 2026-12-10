//! `geom-sidecar --model` 的曲面（`surface.*`）与形状（`shape.*`）op 族协议测试。
//!
//! 全部走真实子进程的 NDJSON 往返（与 `model_protocol.rs` 同口径），覆盖：
//! 六种曲面 kind、四种 shape kind、三角化字段自洽、接缝计数、幂等 dispose、
//! `shape.update` 失败不破坏旧对象、status 计数与错误矩阵。

use std::io::{Read, Write};
use std::process::{Command, Output, Stdio};
use std::time::{Duration, Instant};

use serde_json::Value;

const TIMEOUT: Duration = Duration::from_secs(60);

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

/// 断言一个 MeshData 自洽（长度关系 + 下标范围），并返回三角形数。
fn assert_mesh_consistent(response: &Value) -> usize {
    let positions = array(&response["positions"]);
    let normals = array(&response["normals"]);
    let indices = array(&response["indices"]);
    let face_of_triangle = array(&response["faceOfTriangle"]);
    let face_count = response["faceCount"].as_u64().expect("faceCount");
    assert_eq!(
        positions.len(),
        normals.len(),
        "positions 与 normals 必须等长：{response}"
    );
    for item in positions {
        let _ = triple(item);
    }
    for item in normals {
        let _ = triple(item);
    }
    for triangle in indices {
        let items = array(triangle);
        assert_eq!(items.len(), 3, "indices 每项必须是三元组：{triangle}");
        for item in items {
            let index = item.as_u64().expect("indices 元素是非负整数");
            assert!(
                (index as usize) < positions.len(),
                "顶点下标 {index} 越界（顶点数 {}）",
                positions.len()
            );
        }
    }
    assert_eq!(
        face_of_triangle.len(),
        indices.len(),
        "faceOfTriangle 长度必须等于三角形数"
    );
    for item in face_of_triangle {
        let face = item.as_u64().expect("faceOfTriangle 元素是非负整数");
        assert!(face < face_count, "faceId {face} 越界（面数 {face_count}）");
    }
    for edge in array(&response["edges"]) {
        let points = array(&edge["points"]);
        assert!(!points.is_empty(), "edges[].points 不能为空：{edge}");
        for point in points {
            let _ = triple(point);
        }
        for face in array(&edge["faceIds"]) {
            let face = face.as_u64().expect("faceIds 元素是非负整数");
            assert!(face < face_count, "edges[].faceIds 越界：{face}");
        }
    }
    indices.len()
}

/* ───────────────────────── surface.create ───────────────────────── */

#[test]
fn surface_create_all_six_kinds() {
    let lines = [
        // planar：面积必须等于多边形面积（鞋带公式 8/2 = 4）。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[3,0,0],[2,2,0],[0,1,0]]}}",
        // extrude：1×1 方形沿 z 拉伸 3 → 侧面积 = 周长 4 × 高 3 = 12。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"extrude\",\"profile\":[[0,0,0],[1,0,0],[1,1,0],[0,1,0]],\"vector\":[0,0,3]}}",
        // revolve：矩形轮廓绕 z 轴整周。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"revolve\",\"profile\":[[1,0,0],[2,0,0],[2,0,1],[1,0,1]],\"axisOrigin\":[0,0,0],\"axisDirection\":[0,0,1],\"angle\":6.283185307179586}}",
        // loft：两个 1×1 与 2×2 截面（点数一致）。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"loft\",\"sections\":[[[0,0,0],[1,0,0],[1,1,0],[0,1,0]],[[0,0,2],[2,0,2],[2,2,2],[0,2,2]]]}}",
        // sweep：方形轮廓沿 z 轴直轨。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"sweep\",\"profile\":[[0,0,0],[1,0,0],[1,1,0],[0,1,0]],\"path\":[[0,0,0],[0,0,2]]}}",
        // patch：两条开放边界 → 直纹面。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"patch\",\"boundaries\":[[[0,0,0],[2,0,0]],[[0,1,0],[2,1,1]]]}}",
        "{\"op\":\"status\"}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success(), "退出码应为 0");
    assert_eq!(responses.len(), 8);

    let planar = &responses[0];
    assert_ok(planar, "surface.create");
    assert_eq!(planar["id"], "surface-1");
    assert_eq!(planar["kind"], "planar");
    assert_eq!(planar["faceCount"], 1);
    close(number(&planar["area"]), 4.0, 1e-9, "planar 面积");
    assert_bounds(planar, [0.0, 0.0, 0.0], [3.0, 2.0, 0.0]);

    let extrude = &responses[1];
    assert_ok(extrude, "surface.create");
    assert_eq!(extrude["id"], "surface-2");
    assert_eq!(extrude["kind"], "extrude");
    assert_eq!(extrude["faceCount"], 1);
    close(
        number(&extrude["area"]),
        12.0,
        1e-9,
        "extrude 面积（周长×高）",
    );
    assert_bounds(extrude, [0.0, 0.0, 0.0], [1.0, 1.0, 3.0]);

    let revolve = &responses[2];
    assert_ok(revolve, "surface.create");
    assert_eq!(revolve["kind"], "revolve");
    assert_eq!(revolve["faceCount"], 1);
    assert!(number(&revolve["area"]) > 0.0);
    // 整周旋转后 x/y 都到 ±2。
    assert_bounds(revolve, [-2.0, -2.0, 0.0], [2.0, 2.0, 1.0]);

    let loft = &responses[3];
    assert_ok(loft, "surface.create");
    assert_eq!(loft["kind"], "loft");
    assert_eq!(loft["faceCount"], 1);
    assert!(number(&loft["area"]) > 0.0);

    let sweep = &responses[4];
    assert_ok(sweep, "surface.create");
    assert_eq!(sweep["kind"], "sweep");
    // sweep1 对闭合轮廓会加端盖；surface 语义只保留侧面（faceCount = 1）。
    assert_eq!(sweep["faceCount"], 1);
    close(
        number(&sweep["area"]),
        8.0,
        1e-9,
        "sweep 侧面积（周长×轨道长）",
    );
    assert_bounds(sweep, [0.0, 0.0, 0.0], [1.0, 1.0, 2.0]);

    let patch = &responses[5];
    assert_ok(patch, "surface.create");
    assert_eq!(patch["kind"], "patch");
    assert_eq!(patch["faceCount"], 1);
    assert!(number(&patch["area"]) > 0.0);
    assert_bounds(patch, [0.0, 0.0, 0.0], [2.0, 1.0, 1.0]);

    let status = &responses[6];
    assert_ok(status, "status");
    assert_eq!(status["bodies"], 0);
    assert_eq!(status["curves"], 0);
    assert_eq!(status["surfaces"], 6);
    assert_eq!(status["shapes"], 0);
    assert!(status["version"].is_string());
}

#[test]
fn surface_create_patch_three_and_four_edges() {
    let lines = [
        // 4 边：2×2 平面正方形按环顺序首尾相接，面积 = 4。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"patch\",\"boundaries\":[[[0,0,0],[2,0,0]],[[2,0,0],[2,2,0]],[[2,2,0],[0,2,0]],[[0,2,0],[0,0,0]]]}}",
        // 3 边：直角三角形 (0,0)-(1,0)-(0,1)，面积 = 0.5。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"patch\",\"boundaries\":[[[0,0,0],[1,0,0]],[[1,0,0],[0,1,0]],[[0,1,0],[0,0,0]]]}}",
        "{\"op\":\"status\"}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success(), "填充面请求不应终止进程");
    assert_eq!(responses.len(), 4);

    let square = &responses[0];
    assert_ok(square, "surface.create");
    assert_eq!(square["id"], "surface-1");
    assert_eq!(square["kind"], "patch");
    assert_eq!(square["faceCount"], 1);
    close(number(&square["area"]), 4.0, 1e-9, "4 边正方形面积");
    assert_bounds(square, [0.0, 0.0, 0.0], [2.0, 2.0, 0.0]);

    let triangle = &responses[1];
    assert_ok(triangle, "surface.create");
    assert_eq!(triangle["id"], "surface-2");
    assert_eq!(triangle["kind"], "patch");
    assert_eq!(triangle["faceCount"], 1);
    close(number(&triangle["area"]), 0.5, 1e-9, "3 边三角形面积");
    assert_bounds(triangle, [0.0, 0.0, 0.0], [1.0, 1.0, 0.0]);

    assert_ok(&responses[2], "status");
    assert_eq!(responses[2]["surfaces"], 2);
}

#[test]
fn surface_create_error_matrix() {
    let lines = [
        // planarity 违规 → invalid-parameter。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[1,0,0],[1,1,0],[0,1,0.5]]}}",
        // 点数不足。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[1,0,0]]}}",
        // 拉伸向量为零。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"extrude\",\"profile\":[[0,0,0],[1,0,0],[1,1,0]],\"vector\":[0,0,0]}}",
        // 旋转角越界。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"revolve\",\"profile\":[[1,0,0],[2,0,0],[2,0,1]],\"axisOrigin\":[0,0,0],\"axisDirection\":[0,0,1],\"angle\":7}}",
        // loft 截面点数不一致。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"loft\",\"sections\":[[[0,0,0],[1,0,0],[1,1,0]],[[0,0,1],[1,0,1]]]}}",
        // patch 1 条边界 → invalid-parameter（2–4 条才合法）。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"patch\",\"boundaries\":[[[0,0,0],[1,0,0]]]}}",
        // patch 环不闭合 → invalid-parameter（patch.closed）。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"patch\",\"boundaries\":[[[0,0,0],[1,0,0]],[[1,0,0],[1,1,0]],[[1,1,0],[0,1,0]],[[0,1,0],[0.1,0.1,0]]]}}",
        // 未知 kind → unsupported-kind。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"bogus\"}}",
        // 缺 spec。
        "{\"op\":\"surface.create\"}",
        "{\"op\":\"status\"}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success(), "坏请求不应终止进程");
    assert_eq!(responses.len(), 11);

    assert_error(&responses[0], "surface.create", "invalid-parameter");
    assert!(
        responses[0]["message"]
            .as_str()
            .unwrap_or_default()
            .contains("同一平面"),
        "非共面消息应可读：{}",
        responses[0]
    );
    assert_error(&responses[1], "surface.create", "invalid-parameter");
    assert_error(&responses[2], "surface.create", "invalid-parameter");
    assert_error(&responses[3], "surface.create", "invalid-parameter");
    assert_error(&responses[4], "surface.create", "invalid-parameter");
    assert_error(&responses[5], "surface.create", "invalid-parameter");
    assert_error(&responses[6], "surface.create", "invalid-parameter");
    assert!(
        responses[6]["message"]
            .as_str()
            .unwrap_or_default()
            .contains("patch.closed"),
        "不闭合消息应带稳定码：{}",
        responses[6]
    );
    assert_error(&responses[7], "surface.create", "unsupported-kind");
    assert_error(&responses[8], "surface.create", "invalid-parameter");
    // 坏请求之后会话仍然可用。
    assert_ok(&responses[9], "status");
    assert_eq!(responses[9]["surfaces"], 0);
}

/* ───────────────────────── surface.tessellate / dispose ───────────────────────── */

#[test]
fn surface_tessellate_mesh_edges_and_seams() {
    let lines = [
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"extrude\",\"profile\":[[0,0,0],[1,0,0],[1,1,0],[0,1,0]],\"vector\":[0,0,2]}}",
        "{\"op\":\"surface.tessellate\",\"id\":\"surface-1\",\"options\":{\"chord\":0.05}}",
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[1,0,0],[1,1,0],[0,1,0]]}}",
        "{\"op\":\"surface.tessellate\",\"id\":\"surface-2\"}",
        // 不存在的 id。
        "{\"op\":\"surface.tessellate\",\"id\":\"surface-99\"}",
        // 坏 options。
        "{\"op\":\"surface.tessellate\",\"id\":\"surface-1\",\"options\":{\"chord\":0}}",
        // 缺 id。
        "{\"op\":\"surface.tessellate\"}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success());
    assert_eq!(responses.len(), 8);

    let extrude = &responses[1];
    assert_ok(extrude, "surface.tessellate");
    assert_eq!(extrude["id"], "surface-1");
    assert_eq!(extrude["faceCount"], 1);
    let triangles = assert_mesh_consistent(extrude);
    assert!(triangles > 0, "拉伸曲面应有三角形：{extrude}");
    // 闭合轮廓拉伸：profile 的 v 方向两条边界重合，共用 1 条接缝边。
    assert_eq!(extrude["seamCount"], 1, "闭合轮廓拉伸应有 1 条接缝边");
    assert!(!array(&extrude["edges"]).is_empty(), "应有真实边折线");
    // 每条边都属于唯一的 face 0。
    for edge in array(&extrude["edges"]) {
        assert_eq!(edge["faceIds"], serde_json::json!([0]));
    }

    let planar = &responses[3];
    assert_ok(planar, "surface.tessellate");
    assert_eq!(planar["faceCount"], 1);
    assert_eq!(planar["seamCount"], 0, "平面面没有接缝边");
    let triangles = assert_mesh_consistent(planar);
    assert_eq!(triangles, 2, "四边形平面应三角化成 2 个三角形");
    close(
        number(&planar["positions"][0][0]),
        0.0,
        1e-9,
        "positions 应贴近输入多边形",
    );

    assert_error(&responses[4], "surface.tessellate", "surface-not-found");
    assert_error(&responses[5], "surface.tessellate", "invalid-parameter");
    assert_error(&responses[6], "surface.tessellate", "invalid-parameter");
}

#[test]
fn surface_dispose_is_idempotent() {
    let lines = [
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[1,0,0],[1,1,0],[0,1,0]]}}",
        "{\"op\":\"surface.dispose\",\"id\":\"surface-1\"}",
        "{\"op\":\"surface.dispose\",\"id\":\"surface-1\"}",
        "{\"op\":\"surface.tessellate\",\"id\":\"surface-1\"}",
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[1,0,0],[1,1,0],[0,1,0]]}}",
        "{\"op\":\"surface.dispose\"}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success());
    assert_ok(&responses[1], "surface.dispose");
    assert_eq!(responses[1]["freed"], true);
    assert_ok(&responses[2], "surface.dispose");
    assert_eq!(responses[2]["freed"], false, "重复 dispose 必须幂等");
    assert_error(&responses[3], "surface.tessellate", "surface-not-found");
    // id 单调递增，dispose 后不回收。
    assert_ok(&responses[4], "surface.create");
    assert_eq!(responses[4]["id"], "surface-2");
    assert_error(&responses[5], "surface.dispose", "invalid-parameter");
}

/* ───────────────────────── shape.create ───────────────────────── */

#[test]
fn shape_create_four_kinds() {
    let lines = [
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"vertex\",\"point\":[1,2,3]}}",
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"edge\",\"start\":[0,0,0],\"end\":[3,4,0]}}",
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"polyline\",\"points\":[[0,0,0],[1,0,0],[1,1,0]],\"closed\":false}}",
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"polyline\",\"points\":[[0,0,0],[1,0,0],[1,1,0]],\"closed\":true}}",
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"face\",\"points\":[[0,0,0],[3,0,0],[2,2,0],[0,1,0]]}}",
        "{\"op\":\"status\"}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success());
    assert_eq!(responses.len(), 7);

    let vertex = &responses[0];
    assert_ok(vertex, "shape.create");
    assert_eq!(vertex["id"], "shape-1");
    assert_eq!(vertex["kind"], "vertex");
    assert_eq!(vertex["faceCount"], 0);
    assert!(vertex.get("length").is_none(), "vertex 不给 length");
    assert!(vertex.get("area").is_none(), "vertex 不给 area");
    assert_bounds(vertex, [1.0, 2.0, 3.0], [1.0, 2.0, 3.0]);

    let edge = &responses[1];
    assert_ok(edge, "shape.create");
    assert_eq!(edge["kind"], "edge");
    assert_eq!(edge["faceCount"], 0);
    close(number(&edge["length"]), 5.0, 1e-12, "edge 长度");
    assert!(edge.get("area").is_none());

    let open = &responses[2];
    assert_ok(open, "shape.create");
    assert_eq!(open["kind"], "polyline");
    assert_eq!(open["faceCount"], 0);
    close(number(&open["length"]), 2.0, 1e-12, "开放折线长度");

    let closed = &responses[3];
    assert_ok(closed, "shape.create");
    close(
        number(&closed["length"]),
        2.0 + 2.0_f64.sqrt(),
        1e-12,
        "闭合折线长度（含闭合段）",
    );

    let face = &responses[4];
    assert_ok(face, "shape.create");
    assert_eq!(face["kind"], "face");
    assert_eq!(face["faceCount"], 1);
    close(number(&face["area"]), 4.0, 1e-9, "face 面积");
    assert_bounds(face, [0.0, 0.0, 0.0], [3.0, 2.0, 0.0]);

    let status = &responses[5];
    assert_ok(status, "status");
    assert_eq!(status["shapes"], 5);
    assert_eq!(status["bodies"], 0);
    assert_eq!(status["curves"], 0);
    assert_eq!(status["surfaces"], 0);
}

#[test]
fn shape_create_error_matrix() {
    let lines = [
        // 不共面 face。
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"face\",\"points\":[[0,0,0],[1,0,0],[1,1,0],[0,1,0.5]]}}",
        // 零长 edge。
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"edge\",\"start\":[1,1,1],\"end\":[1,1,1]}}",
        // 闭合 polyline 只有 2 点。
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"polyline\",\"points\":[[0,0,0],[1,0,0]],\"closed\":true}}",
        // 未知 kind。
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"bogus\"}}",
        // face 点共线。
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"face\",\"points\":[[0,0,0],[1,0,0],[2,0,0]]}}",
        "{\"op\":\"status\"}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success());
    assert_error(&responses[0], "shape.create", "invalid-parameter");
    assert!(responses[0]["message"]
        .as_str()
        .unwrap_or_default()
        .contains("同一平面"));
    assert_error(&responses[1], "shape.create", "invalid-parameter");
    assert_error(&responses[2], "shape.create", "invalid-parameter");
    assert_error(&responses[3], "shape.create", "unsupported-kind");
    assert_error(&responses[4], "shape.create", "invalid-parameter");
    assert_ok(&responses[5], "status");
    assert_eq!(responses[5]["shapes"], 0);
}

/* ───────────────────────── shape.update / tessellate / dispose ───────────────────────── */

#[test]
fn shape_update_replaces_successfully_and_preserves_on_failure() {
    let lines = [
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"face\",\"points\":[[0,0,0],[2,0,0],[2,2,0],[0,2,0]]}}",
        // 成功替换成 edge：旧 face 被换掉。
        "{\"op\":\"shape.update\",\"id\":\"shape-1\",\"spec\":{\"kind\":\"edge\",\"start\":[0,0,0],\"end\":[0,0,4]}}",
        // 再造一个 face，随后用非法 spec 更新它。
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"face\",\"points\":[[0,0,0],[2,0,0],[2,2,0],[0,2,0]]}}",
        "{\"op\":\"shape.update\",\"id\":\"shape-2\",\"spec\":{\"kind\":\"face\",\"points\":[[0,0,0],[2,0,0],[2,2,0],[0,2,0.5]]}}",
        // 失败后旧 face 仍然可用：三角化必须成功且 faceCount = 1。
        "{\"op\":\"shape.tessellate\",\"id\":\"shape-2\"}",
        // 更新不存在的 id。
        "{\"op\":\"shape.update\",\"id\":\"shape-99\",\"spec\":{\"kind\":\"edge\",\"start\":[0,0,0],\"end\":[1,0,0]}}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success());

    let updated = &responses[1];
    assert_ok(updated, "shape.update");
    assert_eq!(updated["id"], "shape-1");
    assert_eq!(updated["kind"], "edge");
    assert_eq!(updated["faceCount"], 0);
    close(number(&updated["length"]), 4.0, 1e-12, "更新后 edge 长度");

    assert_error(&responses[3], "shape.update", "invalid-parameter");
    let tessellated = &responses[4];
    assert_ok(tessellated, "shape.tessellate");
    assert_eq!(tessellated["faceCount"], 1, "失败更新后旧 face 必须保留");
    assert!(
        !array(&tessellated["indices"]).is_empty(),
        "旧 face 仍应有三角形"
    );

    assert_error(&responses[5], "shape.update", "shape-not-found");
}

#[test]
fn shape_tessellate_line_shapes_have_edges_but_no_triangles() {
    let lines = [
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"vertex\",\"point\":[5,6,7]}}",
        "{\"op\":\"shape.tessellate\",\"id\":\"shape-1\"}",
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"edge\",\"start\":[0,0,0],\"end\":[1,2,2]}}",
        "{\"op\":\"shape.tessellate\",\"id\":\"shape-2\"}",
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"polyline\",\"points\":[[0,0,0],[1,0,0],[1,1,0]],\"closed\":true}}",
        "{\"op\":\"shape.tessellate\",\"id\":\"shape-3\"}",
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"face\",\"points\":[[0,0,0],[1,0,0],[1,1,0],[0,1,0]]}}",
        "{\"op\":\"shape.tessellate\",\"id\":\"shape-4\"}",
        "{\"op\":\"shape.tessellate\",\"id\":\"shape-99\"}",
        // 坏 options。
        "{\"op\":\"shape.tessellate\",\"id\":\"shape-4\",\"options\":{\"chord\":-1}}",
        // 缺 id。
        "{\"op\":\"shape.tessellate\"}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success());

    // 线状 shape：0 三角形 + edges 折线。
    for index in [1usize, 3, 5] {
        let mesh = &responses[index];
        assert_ok(mesh, "shape.tessellate");
        assert_eq!(mesh["faceCount"], 0);
        assert!(
            array(&mesh["indices"]).is_empty(),
            "线状 shape 不得有三角形"
        );
        assert!(
            array(&mesh["faceOfTriangle"]).is_empty(),
            "线状 shape 的 faceOfTriangle 必须为空"
        );
        assert!(array(&mesh["positions"]).is_empty());
        assert!(array(&mesh["normals"]).is_empty());
        assert!(!array(&mesh["edges"]).is_empty(), "线状 shape 必须有 edges");
    }
    // 闭合 polyline 按协议 §2 不重复首点。
    let closed = &array(&responses[5]["edges"])[0];
    assert_eq!(array(&closed["points"]).len(), 3);
    // face：有三角形，faceId 都是 0。
    let face = &responses[7];
    assert_ok(face, "shape.tessellate");
    assert_eq!(face["faceCount"], 1);
    let triangles = assert_mesh_consistent(face);
    assert_eq!(triangles, 2);
    for item in array(&face["faceOfTriangle"]) {
        assert_eq!(item, 0);
    }
    assert_error(&responses[8], "shape.tessellate", "shape-not-found");
    assert_error(&responses[9], "shape.tessellate", "invalid-parameter");
    assert_error(&responses[10], "shape.tessellate", "invalid-parameter");
}

#[test]
fn shape_dispose_is_idempotent() {
    let lines = [
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"vertex\",\"point\":[0,0,0]}}",
        "{\"op\":\"shape.dispose\",\"id\":\"shape-1\"}",
        "{\"op\":\"shape.dispose\",\"id\":\"shape-1\"}",
        "{\"op\":\"shape.tessellate\",\"id\":\"shape-1\"}",
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"vertex\",\"point\":[1,2,3]}}",
        "{\"op\":\"shape.dispose\"}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success());
    assert_ok(&responses[1], "shape.dispose");
    assert_eq!(responses[1]["freed"], true);
    assert_ok(&responses[2], "shape.dispose");
    assert_eq!(responses[2]["freed"], false);
    assert_error(&responses[3], "shape.tessellate", "shape-not-found");
    assert_ok(&responses[4], "shape.create");
    assert_eq!(responses[4]["id"], "shape-2");
    assert_error(&responses[5], "shape.dispose", "invalid-parameter");
}
