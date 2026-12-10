//! `geom-sidecar --model` 的射线 op（协议 §9：`body.raycast` / `shape.raycast`）测试。
//!
//! 全部走真实子进程的 NDJSON 往返（与 `model_protocol.rs` / `model_surface_shape.rs`
//! 同口径），覆盖：
//! - 立方体从外沿 −Z 打：`distance` 精确、`face` 正确、命中点/法线自洽；
//! - `direction` 不必归一（`[0,0,-2]` 与 `[0,0,-1]` 结果相同）、打空 → `hit:null`；
//! - 零方向 → `invalid-parameter`（不是 null）；
//! - 线状 shape（vertex/edge/polyline）→ `hit:null`，零方向仍 `invalid-parameter`；
//! - 不存在的 body/shape → `body-not-found` / `shape-not-found`；
//! - dispose 后 → not-found；同 id 重建（旧场景作废）后命中随新几何变化；
//! - `shape.update` 后缓存失效（命中跟随新平面）；
//! - 缓存命中与冷启动结果**逐字段相同**（同一会话第二次查询 == 第一次）。
//!
//! 数值口径：`box_solid(center=[0,0,0], size=[1,1,1])` 的 +Z 面是 `brep.faces[1]`
//! （构造顺序：−Z、+Z、−Y、+X、+Y、−X），平面解析求交没有三角化误差，所以
//! `distance` 可以断言到 1e-12。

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

fn triple(value: &Value) -> [f64; 3] {
    let items = value.as_array().expect("数组字段");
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

fn close_triple(actual: [f64; 3], expected: [f64; 3], tolerance: f64, label: &str) {
    for index in 0..3 {
        close(actual[index], expected[index], tolerance, label);
    }
}

/* ───────────────────────── body.raycast ───────────────────────── */

#[test]
fn body_raycast_cube_hit_is_exact() {
    let lines = [
        // 单位立方体：z ∈ [−0.5, 0.5]，+Z 面是 faces[1]。
        "{\"op\":\"create\",\"id\":\"body-1\",\"kind\":\"box\",\"params\":{\"center\":[0,0,0],\"size\":[1,1,1]}}",
        // 从 z=2 沿 −Z 打：命中 +Z 面，distance = 2 − 0.5 = 1.5。
        "{\"op\":\"body.raycast\",\"id\":\"body-1\",\"origin\":[0,0,2],\"direction\":[0,0,-1]}",
        // direction 不必归一：长度 2 的同一方向，distance 仍是米。
        "{\"op\":\"body.raycast\",\"id\":\"body-1\",\"origin\":[0,0,2],\"direction\":[0,0,-2]}",
        // 第二次（缓存命中）与第一次逐字段相同。
        "{\"op\":\"body.raycast\",\"id\":\"body-1\",\"origin\":[0,0,2],\"direction\":[0,0,-1]}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success(), "退出码应为 0");
    assert_eq!(responses.len(), 5);
    assert_ok(&responses[0], "create");
    assert_eq!(responses[0]["faces"], 6);

    let hit = &responses[1];
    assert_ok(hit, "body.raycast");
    let payload = &hit["hit"];
    assert!(!payload.is_null(), "从外部沿 −Z 打必须命中：{hit}");
    assert_eq!(payload["face"], 1, "应命中 +Z 面（faces[1]）：{hit}");
    close(number(&payload["distance"]), 1.5, 1e-12, "distance");
    close_triple(triple(&payload["point"]), [0.0, 0.0, 0.5], 1e-12, "point");
    close_triple(triple(&payload["normal"]), [0.0, 0.0, 1.0], 1e-12, "normal");

    let normalized = &responses[2]["hit"];
    assert_eq!(
        normalized, payload,
        "未归一方向应得到同一次命中（sidecar 负责归一）：{normalized}"
    );

    let warm = &responses[3];
    assert_ok(warm, "body.raycast");
    assert_eq!(warm, &responses[1], "缓存命中与冷启动结果必须一致");
}

#[test]
fn body_raycast_miss_and_bad_direction() {
    let lines = [
        "{\"op\":\"create\",\"id\":\"body-1\",\"kind\":\"box\",\"params\":{\"center\":[0,0,0],\"size\":[1,1,1]}}",
        // 朝相反方向（背向盒子）→ 无交。
        "{\"op\":\"body.raycast\",\"id\":\"body-1\",\"origin\":[0,0,2],\"direction\":[0,0,1]}",
        // 侧向掠过。
        "{\"op\":\"body.raycast\",\"id\":\"body-1\",\"origin\":[5,5,5],\"direction\":[1,0,0]}",
        // 零方向 → 参数错误。
        "{\"op\":\"body.raycast\",\"id\":\"body-1\",\"origin\":[0,0,2],\"direction\":[0,0,0]}",
        // 缺少 direction。
        "{\"op\":\"body.raycast\",\"id\":\"body-1\",\"origin\":[0,0,2]}",
        // direction 分量不是数值。
        "{\"op\":\"body.raycast\",\"id\":\"body-1\",\"origin\":[0,0,2],\"direction\":[0,0,\"down\"]}",
        // 不存在的 body。
        "{\"op\":\"body.raycast\",\"id\":\"body-9\",\"origin\":[0,0,2],\"direction\":[0,0,-1]}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success(), "坏请求不应终止进程");
    assert_eq!(responses.len(), 8);

    for index in [1usize, 2] {
        let response = &responses[index];
        assert_ok(response, "body.raycast");
        assert!(response["hit"].is_null(), "应无命中：{response}");
    }
    assert_error(&responses[3], "body.raycast", "invalid-parameter");
    assert_error(&responses[4], "body.raycast", "invalid-parameter");
    assert_error(&responses[5], "body.raycast", "invalid-parameter");
    assert_error(&responses[6], "body.raycast", "body-not-found");
}

#[test]
fn body_raycast_dispose_and_rebuild_invalidate_cache() {
    let lines = [
        "{\"op\":\"create\",\"id\":\"body-1\",\"kind\":\"box\",\"params\":{\"center\":[0,0,0],\"size\":[1,1,1]}}",
        // 先建一次场景（缓存 z ∈ [−0.5, 0.5]）。
        "{\"op\":\"body.raycast\",\"id\":\"body-1\",\"origin\":[0,0,2],\"direction\":[0,0,-1]}",
        // dispose 后 id 不可用。
        "{\"op\":\"dispose\",\"id\":\"body-1\"}",
        "{\"op\":\"body.raycast\",\"id\":\"body-1\",\"origin\":[0,0,2],\"direction\":[0,0,-1]}",
        // 同 id 重建，但几何右移 10：缓存若未作废会给出旧命中（z=0.5）。
        "{\"op\":\"create\",\"id\":\"body-1\",\"kind\":\"box\",\"params\":{\"center\":[10,0,0],\"size\":[1,1,1]}}",
        "{\"op\":\"body.raycast\",\"id\":\"body-1\",\"origin\":[10,0,2],\"direction\":[0,0,-1]}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success());
    assert_eq!(responses.len(), 7);

    let cold = &responses[1]["hit"];
    assert_eq!(cold["face"], 1);
    close(number(&cold["distance"]), 1.5, 1e-12, "重建前 distance");

    assert_ok(&responses[2], "dispose");
    assert_error(&responses[3], "body.raycast", "body-not-found");

    let rebuilt = &responses[5]["hit"];
    assert_eq!(rebuilt["face"], 1);
    close(number(&rebuilt["distance"]), 1.5, 1e-12, "重建后 distance");
    close_triple(
        triple(&rebuilt["point"]),
        [10.0, 0.0, 0.5],
        1e-12,
        "重建后 point（不能是旧几何）",
    );
}

/* ───────────────────────── shape.raycast ───────────────────────── */

#[test]
fn shape_raycast_face_hit_and_line_shapes_miss() {
    let lines = [
        // z=0 的正方形面（2×2，角点在原点一侧）。
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"face\",\"points\":[[0,0,0],[2,0,0],[2,2,0],[0,2,0]]}}",
        "{\"op\":\"shape.raycast\",\"id\":\"shape-1\",\"origin\":[1,1,3],\"direction\":[0,0,-1]}",
        // 面的包围盒外（x=3）→ null。
        "{\"op\":\"shape.raycast\",\"id\":\"shape-1\",\"origin\":[3,1,3],\"direction\":[0,0,-1]}",
        // 线状三种 kind：再打也不命中。
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"vertex\",\"point\":[0,0,0]}}",
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"edge\",\"start\":[0,0,0],\"end\":[2,0,0]}}",
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"polyline\",\"points\":[[0,0,0],[2,0,0],[2,2,0]]}}",
        "{\"op\":\"shape.raycast\",\"id\":\"shape-2\",\"origin\":[0,0,1],\"direction\":[0,0,-1]}",
        "{\"op\":\"shape.raycast\",\"id\":\"shape-3\",\"origin\":[0,0,1],\"direction\":[0,0,-1]}",
        "{\"op\":\"shape.raycast\",\"id\":\"shape-4\",\"origin\":[0,0,1],\"direction\":[0,0,-1]}",
        // 线状 shape 的零方向仍然 invalid-parameter（不是 null）。
        "{\"op\":\"shape.raycast\",\"id\":\"shape-3\",\"origin\":[0,0,1],\"direction\":[0,0,0]}",
        // 不存在的 shape。
        "{\"op\":\"shape.raycast\",\"id\":\"shape-99\",\"origin\":[0,0,1],\"direction\":[0,0,-1]}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success());
    assert_eq!(responses.len(), 12);

    assert_ok(&responses[0], "shape.create");
    let hit = &responses[1];
    assert_ok(hit, "shape.raycast");
    assert_eq!(hit["hit"]["face"], 0, "单面 shape 的 face 必为 0");
    close(
        number(&hit["hit"]["distance"]),
        3.0,
        1e-12,
        "face shape distance",
    );
    close_triple(
        triple(&hit["hit"]["point"]),
        [1.0, 1.0, 0.0],
        1e-12,
        "face shape point",
    );
    assert!(!hit["hit"]["normal"].is_null(), "face shape 应给法线");
    assert_eq!(
        triple(&hit["hit"]["normal"]).map(f64::abs),
        [0.0, 0.0, 1.0],
        "法线应是 ±Z"
    );

    assert_ok(&responses[2], "shape.raycast");
    assert!(responses[2]["hit"].is_null(), "包围盒外应无命中");

    for index in [6usize, 7, 8] {
        assert_ok(&responses[index], "shape.raycast");
        assert!(
            responses[index]["hit"].is_null(),
            "vertex/edge/polyline 一律 hit:null：{}",
            responses[index]
        );
    }
    assert_error(&responses[9], "shape.raycast", "invalid-parameter");
    assert_error(&responses[10], "shape.raycast", "shape-not-found");
}

#[test]
fn shape_update_invalidates_cached_scene() {
    let lines = [
        // 初始：z=0 的平面。
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"face\",\"points\":[[0,0,0],[2,0,0],[2,2,0],[0,2,0]]}}",
        "{\"op\":\"shape.raycast\",\"id\":\"shape-1\",\"origin\":[1,1,5],\"direction\":[0,0,-1]}",
        // 把面抬到 z=1：同一射线应打在新平面上。
        "{\"op\":\"shape.update\",\"id\":\"shape-1\",\"spec\":{\"kind\":\"face\",\"points\":[[0,0,1],[2,0,1],[2,2,1],[0,2,1]]}}",
        "{\"op\":\"shape.raycast\",\"id\":\"shape-1\",\"origin\":[1,1,5],\"direction\":[0,0,-1]}",
        // 再打一次（缓存命中）与 update 后的冷启动一致。
        "{\"op\":\"shape.raycast\",\"id\":\"shape-1\",\"origin\":[1,1,5],\"direction\":[0,0,-1]}",
        // dispose 后 → not-found（同时清掉场景）。
        "{\"op\":\"shape.dispose\",\"id\":\"shape-1\"}",
        "{\"op\":\"shape.raycast\",\"id\":\"shape-1\",\"origin\":[1,1,5],\"direction\":[0,0,-1]}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success());
    assert_eq!(responses.len(), 8);

    let before = &responses[1]["hit"];
    close(
        number(&before["distance"]),
        5.0,
        1e-12,
        "update 前 distance",
    );
    close_triple(
        triple(&before["point"]),
        [1.0, 1.0, 0.0],
        1e-12,
        "update 前 point",
    );

    assert_ok(&responses[2], "shape.update");
    let after = &responses[3]["hit"];
    assert!(
        !after.is_null(),
        "update 后必须命中新平面：{}",
        responses[3]
    );
    close(number(&after["distance"]), 4.0, 1e-12, "update 后 distance");
    close_triple(
        triple(&after["point"]),
        [1.0, 1.0, 1.0],
        1e-12,
        "update 后 point",
    );

    assert_eq!(
        &responses[4]["hit"], after,
        "update 后缓存命中应与冷启动一致"
    );
    assert_ok(&responses[5], "shape.dispose");
    assert_error(&responses[6], "shape.raycast", "shape-not-found");
}
