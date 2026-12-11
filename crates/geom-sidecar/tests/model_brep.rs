//! `geom-sidecar --model` 的 B-rep 编辑 op 族（`brep.*`，协议 §11）协议测试。
//!
//! 全部走真实子进程的 NDJSON 往返（与 `model_protocol.rs` / `model_surface_shape.rs`
//! 同口径），覆盖 7 个 op：
//! `brep.apply`（fillet / chamfer / shell / offset / thicken / section）、
//! `brep.sew`、`brep.trim`、`brep.trim_by_curves`、`brep.chain`、
//! `brep.tessellate`、`brep.dispose`，以及 `brep-not-found` 与参数矩阵。
//!
//! 数值口径（都是解析可算的）：
//! - 单位盒 fillet r=0.1：只对极大不相邻边集（4 条）圆角，
//!   体积 = 1 − 4(r² − πr²/4) = 0.9914159265358979；
//! - 单位盒 chamfer d=0.1：体积 = 1 − 4·d²/2 = 0.98；
//! - 单位盒 shell t=0.1（向内）：体积 = 1 − 0.8³ = 0.488；
//! - 单位盒 offset 0.1（外扩）：体积 = 1.1³ = 1.728；
//! - 2×2 平面 thicken t=0.5：体积 = 4 × 0.5 = 2.0；
//! - 单位盒 z=0.5 平面修剪（保留正侧/负侧）：体积 = 0.5；
//! - 单位盒 0.5×0.5 棱柱修剪：体积 = 0.25；
//! - chain surface → trim → offset：偏移平面保持裁剪边界，面积 = 1.0。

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

fn message(response: &Value) -> &str {
    response["message"].as_str().unwrap_or_default()
}

/// 断言一个 MeshData 自洽（长度关系 + 下标范围），并返回三角形数。
fn assert_mesh_consistent(response: &Value) -> usize {
    let positions = array(&response["positions"]);
    let normals = array(&response["normals"]);
    let indices = array(&response["indices"]);
    let face_of_triangle = array(&response["faceOfTriangle"]);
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
    let face_count = response["faceCount"].as_u64().expect("faceCount");
    for face in face_of_triangle {
        let face = face.as_u64().expect("faceOfTriangle 元素是非负整数");
        assert!(
            face < face_count,
            "faceOfTriangle 元素 {face} 越界（faceCount {face_count}）"
        );
    }
    indices.len()
}

/* ───────────────────────── brep.apply ───────────────────────── */

#[test]
fn brep_apply_fillet_chamfer_shell_offset_and_radius_error() {
    let lines = [
        // 单位盒 [0,1]³。
        "{\"op\":\"create\",\"id\":\"body-1\",\"kind\":\"box\",\"params\":{\"center\":[0.5,0.5,0.5],\"size\":[1,1,1]}}",
        // fillet r=0.1：bio v1 是"全部边"，geom 角部混合未实现 → 极大不相邻边集（4 条）。
        "{\"op\":\"brep.apply\",\"id\":\"body-1\",\"kind\":\"fillet\",\"radius\":0.1}",
        // chamfer d=0.1：同样退化为互不相邻的边。
        "{\"op\":\"brep.apply\",\"id\":\"body-1\",\"kind\":\"chamfer\",\"distance\":0.1}",
        // shell t=0.1 向内：体积 = 1 − 0.8³ = 0.488。
        "{\"op\":\"brep.apply\",\"id\":\"body-1\",\"kind\":\"shell\",\"thickness\":0.1}",
        // offset 0.1 外扩：体积 = 1.1³ = 1.728。
        "{\"op\":\"brep.apply\",\"id\":\"body-1\",\"kind\":\"offset\",\"distance\":0.1}",
        // 半径过大：明确错误（不 panic，进程继续服务）。
        "{\"op\":\"brep.apply\",\"id\":\"body-1\",\"kind\":\"fillet\",\"radius\":2.0}",
        "{\"op\":\"status\"}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success(), "合法/非法请求都不应终止进程");
    assert_eq!(responses.len(), 8);

    let fillet = &responses[1];
    assert_ok(fillet, "brep.apply");
    assert_eq!(fillet["kind"], "fillet");
    assert_eq!(fillet["valid"], true);
    assert_eq!(fillet["requestedEdges"], 12, "全部边 = 12 条：{fillet}");
    let filleted = fillet["filletedEdges"].as_u64().expect("filletedEdges");
    assert!(
        (1..12).contains(&filleted),
        "角部混合未实现时只能退化为不相邻边集：{fillet}"
    );
    assert!(
        fillet["note"].as_str().unwrap_or_default().contains("角部"),
        "退化时必须在响应里如实标注：{fillet}"
    );
    let volume = number(&fillet["volume"]);
    assert!(
        volume < 1.0 && volume > 0.9,
        "圆角必然削掉体积但保形：volume = {volume}"
    );

    let chamfer = &responses[2];
    assert_ok(chamfer, "brep.apply");
    assert_eq!(chamfer["kind"], "chamfer");
    assert_eq!(chamfer["valid"], true);
    close(number(&chamfer["volume"]), 0.98, 1e-9, "倒角体积");

    let shell = &responses[3];
    assert_ok(shell, "brep.apply");
    assert_eq!(shell["kind"], "shell");
    assert_eq!(shell["valid"], true);
    close(number(&shell["volume"]), 0.488, 1e-9, "抽壳体积");

    let offset = &responses[4];
    assert_ok(offset, "brep.apply");
    assert_eq!(offset["kind"], "offset");
    assert_eq!(offset["valid"], true);
    close(number(&offset["volume"]), 1.728, 1e-9, "外扩体积");

    let too_large = &responses[5];
    assert_error(too_large, "brep.apply", "invalid-parameter");
    assert!(
        message(too_large).contains("半径") || message(too_large).contains("radius"),
        "半径过大应给可读原因：{too_large}"
    );

    // 坏请求后会话仍然可用。
    assert_ok(&responses[6], "status");
    assert_eq!(responses[6]["breps"], 4, "status 应报告 breps 计数");
}

#[test]
fn brep_apply_thicken_from_planar_surface_and_shape_face() {
    let lines = [
        // surface-N：2×2 平面。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[2,0,0],[2,2,0],[0,2,0]]}}",
        // shape-N（face）：同尺寸平面。
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"face\",\"points\":[[0,0,0],[2,0,0],[2,2,0],[0,2,0]]}}",
        // 加厚 t=0.5：体积 = 面积 4 × 0.5 = 2.0（精确，±1e-9）。
        "{\"op\":\"brep.apply\",\"id\":\"surface-1\",\"kind\":\"thicken\",\"thickness\":0.5}",
        "{\"op\":\"brep.apply\",\"id\":\"shape-1\",\"kind\":\"thicken\",\"thickness\":0.5}",
        // 线状 shape 没有面 → invalid-parameter。
        "{\"op\":\"shape.create\",\"spec\":{\"kind\":\"edge\",\"start\":[0,0,0],\"end\":[1,0,0]}}",
        "{\"op\":\"brep.apply\",\"id\":\"shape-2\",\"kind\":\"thicken\",\"thickness\":0.5}",
        // thickness ≤ 0 → invalid-parameter。
        "{\"op\":\"brep.apply\",\"id\":\"surface-1\",\"kind\":\"thicken\",\"thickness\":0}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success());
    assert_eq!(responses.len(), 8);

    for (index, label) in [(2usize, "surface 源加厚"), (3, "shape face 源加厚")] {
        let response = &responses[index];
        assert_ok(response, "brep.apply");
        assert_eq!(response["kind"], "thicken", "{label}");
        assert_eq!(response["valid"], true, "{label}");
        close(
            number(&response["volume"]),
            2.0,
            1e-9,
            &format!("{label}体积"),
        );
    }

    assert_error(&responses[5], "brep.apply", "invalid-parameter");
    assert!(
        message(&responses[5]).contains("线状 shape"),
        "线状 shape 应说明没有面：{}",
        responses[5]
    );
    assert_error(&responses[6], "brep.apply", "invalid-parameter");
}

#[test]
fn brep_apply_section_is_unsupported_and_error_matrix() {
    let lines = [
        "{\"op\":\"create\",\"id\":\"body-1\",\"kind\":\"box\",\"params\":{\"center\":[0.5,0.5,0.5],\"size\":[1,1,1]}}",
        // section：bio 语义是两实体交线，geom 的 section 是实体×平面→面片 → 明确不支持。
        "{\"op\":\"brep.apply\",\"id\":\"body-1\",\"kind\":\"section\",\"otherBodyId\":\"body-2\"}",
        // 未知 kind。
        "{\"op\":\"brep.apply\",\"id\":\"body-1\",\"kind\":\"bogus\"}",
        // 源不存在。
        "{\"op\":\"brep.apply\",\"id\":\"body-99\",\"kind\":\"fillet\",\"radius\":0.1}",
        // 缺 kind。
        "{\"op\":\"brep.apply\",\"id\":\"body-1\"}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success());
    assert_eq!(responses.len(), 6);

    assert_error(&responses[1], "brep.apply", "unsupported-kind");
    assert!(
        message(&responses[1]).contains("语义不同"),
        "section 的 message 必须写明语义差异：{}",
        responses[1]
    );
    assert!(
        message(&responses[1]).contains("两实体交线"),
        "section 的 message 必须写明 bio 语义：{}",
        responses[1]
    );
    assert_error(&responses[2], "brep.apply", "unsupported-kind");
    assert_error(&responses[3], "brep.apply", "body-not-found");
    assert_error(&responses[4], "brep.apply", "invalid-parameter");
}

/* ───────────────────────── brep.sew ───────────────────────── */

#[test]
fn brep_sew_two_adjacent_faces_and_parameter_matrix() {
    let lines = [
        // 两张相邻 1×1 平面：共享 (0,0,0)-(0,1,0)，整体是开放 L 形。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[1,0,0],[1,1,0],[0,1,0]]}}",
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[0,1,0],[0,1,1],[0,0,1]]}}",
        "{\"op\":\"brep.sew\",\"surfaces\":[\"surface-1\",\"surface-2\"]}",
        // 少于 2 个。
        "{\"op\":\"brep.sew\",\"surfaces\":[\"surface-1\"]}",
        // 重复 id。
        "{\"op\":\"brep.sew\",\"surfaces\":[\"surface-1\",\"surface-1\"]}",
        // 不存在的 surface。
        "{\"op\":\"brep.sew\",\"surfaces\":[\"surface-1\",\"surface-99\"]}",
        // 非法容差。
        "{\"op\":\"brep.sew\",\"surfaces\":[\"surface-1\",\"surface-2\"],\"tolerance\":0}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success(), "开放缝合不应终止进程");
    assert_eq!(responses.len(), 8);

    let sewn = &responses[2];
    assert_ok(sewn, "brep.sew");
    assert_eq!(sewn["kind"], "sew");
    assert_eq!(sewn["faceCount"], 2, "两张面都应保留：{sewn}");
    assert_eq!(sewn["sourceCount"], 2);
    assert_eq!(sewn["valid"], true);
    // 开放输入按 bio 口径退化为复合体（不伪装水密单一壳）。
    assert_eq!(sewn["sewn"], false);
    assert!(
        sewn["note"].as_str().unwrap_or_default().contains("复合体"),
        "开放输入应标注复合体语义：{sewn}"
    );
    close(number(&sewn["area"]), 2.0, 1e-9, "两张 1×1 面面积和");

    assert_error(&responses[3], "brep.sew", "invalid-parameter");
    assert_error(&responses[4], "brep.sew", "invalid-parameter");
    assert_error(&responses[5], "brep.sew", "surface-not-found");
    assert_error(&responses[6], "brep.sew", "invalid-parameter");
}

#[test]
fn brep_sew_six_box_faces_is_watertight() {
    let lines = [
        // 单位盒 6 张面，外法向朝外（逆时针）。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[0,1,0],[1,1,0],[1,0,0]]}}",
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,1],[1,0,1],[1,1,1],[0,1,1]]}}",
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[1,0,0],[1,0,1],[0,0,1]]}}",
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,1,0],[0,1,1],[1,1,1],[1,1,0]]}}",
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[0,0,1],[0,1,1],[0,1,0]]}}",
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[1,0,0],[1,1,0],[1,1,1],[1,0,1]]}}",
        "{\"op\":\"brep.sew\",\"surfaces\":[\"surface-1\",\"surface-2\",\"surface-3\",\"surface-4\",\"surface-5\",\"surface-6\"]}",
        "{\"op\":\"brep.tessellate\",\"id\":\"brep-1\"}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success());
    assert_eq!(responses.len(), 9);

    let sewn = &responses[6];
    assert_ok(sewn, "brep.sew");
    assert_eq!(sewn["faceCount"], 6);
    assert_eq!(sewn["sewn"], true, "六面盒应缝成水密壳：{sewn}");
    assert_eq!(sewn["valid"], true);
    close(number(&sewn["volume"]), 1.0, 1e-9, "六面盒体积");
    close(number(&sewn["area"]), 6.0, 1e-9, "六面盒表面积");

    let mesh = &responses[7];
    assert_ok(mesh, "brep.tessellate");
    assert_eq!(mesh["faceCount"], 6);
    let triangles = assert_mesh_consistent(mesh);
    assert_eq!(triangles, 12, "六面盒每面 2 个三角形");
}

/* ───────────────────────── brep.trim ───────────────────────── */

#[test]
fn brep_trim_unit_box_by_plane() {
    let lines = [
        "{\"op\":\"create\",\"id\":\"body-1\",\"kind\":\"box\",\"params\":{\"center\":[0.5,0.5,0.5],\"size\":[1,1,1]}}",
        // z=0.5 保留正侧 → 体积 0.5。
        "{\"op\":\"brep.trim\",\"surface\":\"body-1\",\"plane\":{\"origin\":[0,0,0.5],\"normal\":[0,0,1],\"keepSide\":\"positive\"}}",
        // z=0.5 保留负侧 → 体积 0.5。
        "{\"op\":\"brep.trim\",\"surface\":\"body-1\",\"plane\":{\"origin\":[0,0,0.5],\"normal\":[0,0,1],\"keepSide\":\"negative\"}}",
        // 平面完全在盒外、保留侧为空 → operation-failed（不返回 0 面积成功）。
        "{\"op\":\"brep.trim\",\"surface\":\"body-1\",\"plane\":{\"origin\":[0,0,2],\"normal\":[0,0,1],\"keepSide\":\"positive\"}}",
        // 零法向 → invalid-parameter。
        "{\"op\":\"brep.trim\",\"surface\":\"body-1\",\"plane\":{\"origin\":[0,0,0.5],\"normal\":[0,0,0],\"keepSide\":\"positive\"}}",
        // keepSide 非法。
        "{\"op\":\"brep.trim\",\"surface\":\"body-1\",\"plane\":{\"origin\":[0,0,0.5],\"normal\":[0,0,1],\"keepSide\":\"middle\"}}",
        // 源不存在。
        "{\"op\":\"brep.trim\",\"surface\":\"body-99\",\"plane\":{\"origin\":[0,0,0.5],\"normal\":[0,0,1],\"keepSide\":\"positive\"}}",
        // 开放平面面（surface-N）按 x=1 裁：2×2 保留正侧面积 2。
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[2,0,0],[2,2,0],[0,2,0]]}}",
        "{\"op\":\"brep.trim\",\"surface\":\"surface-1\",\"plane\":{\"origin\":[1,0,0],\"normal\":[1,0,0],\"keepSide\":\"positive\"}}",
        // 开放面整块被裁掉 → operation-failed。
        "{\"op\":\"brep.trim\",\"surface\":\"surface-1\",\"plane\":{\"origin\":[3,0,0],\"normal\":[1,0,0],\"keepSide\":\"positive\"}}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success());
    assert_eq!(responses.len(), 11);

    for index in [1usize, 2] {
        let response = &responses[index];
        assert_ok(response, "brep.trim");
        assert_eq!(response["kind"], "trim");
        assert_eq!(response["valid"], true);
        close(number(&response["volume"]), 0.5, 1e-9, "平面修剪体积");
    }

    assert_error(&responses[3], "brep.trim", "operation-failed");
    assert!(
        message(&responses[3]).contains("空"),
        "裁空应说明结果为空：{}",
        responses[3]
    );
    assert_error(&responses[4], "brep.trim", "invalid-parameter");
    assert_error(&responses[5], "brep.trim", "invalid-parameter");
    assert_error(&responses[6], "brep.trim", "body-not-found");

    let surface_trim = &responses[8];
    assert_ok(surface_trim, "brep.trim");
    assert_eq!(surface_trim["kind"], "trim");
    assert_eq!(surface_trim["valid"], true);
    close(number(&surface_trim["area"]), 2.0, 1e-9, "平面面修剪面积");
    assert!(
        surface_trim.get("volume").is_none(),
        "开放面没有体积字段：{surface_trim}"
    );
    assert_error(&responses[9], "brep.trim", "operation-failed");
}

/* ───────────────────────── brep.trim_by_curves ───────────────────────── */

#[test]
fn brep_trim_by_curves_solid_and_surface() {
    let lines = [
        "{\"op\":\"create\",\"id\":\"body-1\",\"kind\":\"box\",\"params\":{\"center\":[0.5,0.5,0.5],\"size\":[1,1,1]}}",
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[2,0,0],[2,2,0],[0,2,0]]}}",
        // 实体：0.5×0.5 棱柱 inside → 体积 0.5×0.5×1 = 0.25。
        "{\"op\":\"brep.trim_by_curves\",\"surface\":\"body-1\",\"cutters\":[{\"points\":[[0.25,0.25,0.5],[0.75,0.25,0.5],[0.75,0.75,0.5],[0.25,0.75,0.5]]}],\"keep\":\"inside\"}",
        // 实体 outside → 体积 0.75。
        "{\"op\":\"brep.trim_by_curves\",\"surface\":\"body-1\",\"cutters\":[{\"points\":[[0.25,0.25,0.5],[0.75,0.25,0.5],[0.75,0.75,0.5],[0.25,0.75,0.5]]}],\"keep\":\"outside\"}",
        // 平面面：1×1 闭合边界 inside → 面积 1。
        "{\"op\":\"brep.trim_by_curves\",\"surface\":\"surface-1\",\"cutters\":[{\"points\":[[0.5,0.5,0],[1.5,0.5,0],[1.5,1.5,0],[0.5,1.5,0]]}],\"keep\":\"inside\"}",
        // 平面面 outside → 面积 3（带孔）。
        "{\"op\":\"brep.trim_by_curves\",\"surface\":\"surface-1\",\"cutters\":[{\"points\":[[0.5,0.5,0],[1.5,0.5,0],[1.5,1.5,0],[0.5,1.5,0]]}],\"keep\":\"outside\"}",
        // 棱柱完全在实体外、保留 inside → 空结果 operation-failed。
        "{\"op\":\"brep.trim_by_curves\",\"surface\":\"body-1\",\"cutters\":[{\"points\":[[3,3,0.5],[4,3,0.5],[4,4,0.5],[3,4,0.5]]}],\"keep\":\"inside\"}",
        // 点数不足 → invalid-parameter。
        "{\"op\":\"brep.trim_by_curves\",\"surface\":\"body-1\",\"cutters\":[{\"points\":[[0,0,0],[1,0,0]]}],\"keep\":\"inside\"}",
        // keep 非法 → invalid-parameter。
        "{\"op\":\"brep.trim_by_curves\",\"surface\":\"body-1\",\"cutters\":[{\"points\":[[0,0,0],[1,0,0],[1,1,0]]}],\"keep\":\"middle\"}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success());
    assert_eq!(responses.len(), 10);

    let inside = &responses[2];
    assert_ok(inside, "brep.trim_by_curves");
    assert_eq!(inside["kind"], "trim");
    assert_eq!(inside["valid"], true);
    close(number(&inside["volume"]), 0.25, 1e-9, "棱柱 inside 体积");

    let outside = &responses[3];
    assert_ok(outside, "brep.trim_by_curves");
    close(number(&outside["volume"]), 0.75, 1e-9, "棱柱 outside 体积");

    let surface_inside = &responses[4];
    assert_ok(surface_inside, "brep.trim_by_curves");
    close(number(&surface_inside["area"]), 1.0, 1e-9, "面 inside 面积");

    let surface_outside = &responses[5];
    assert_ok(surface_outside, "brep.trim_by_curves");
    close(
        number(&surface_outside["area"]),
        3.0,
        1e-9,
        "面 outside 面积",
    );

    assert_error(&responses[6], "brep.trim_by_curves", "operation-failed");
    assert_error(&responses[7], "brep.trim_by_curves", "invalid-parameter");
    assert_error(&responses[8], "brep.trim_by_curves", "invalid-parameter");
}

/* ───────────────────────── brep.chain ───────────────────────── */

#[test]
fn brep_chain_surface_trim_offset() {
    let lines = [
        // surface → trim（保留 1×1 内部）→ offset 0.5：平面偏移保持裁剪边界，面积 1。
        "{\"op\":\"brep.chain\",\"steps\":[{\"type\":\"surface\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[2,0,0],[2,2,0],[0,2,0]]}},{\"type\":\"trim\",\"keep\":\"inside\",\"cutters\":[{\"points\":[[0.5,0.5,0],[1.5,0.5,0],[1.5,1.5,0],[0.5,1.5,0]]}]},{\"type\":\"offset\",\"distance\":0.5}]}",
        // brep 底步骤（带 bytes）：base64 合法但 payload 不是 Brep JSON → invalid-payload。
        "{\"op\":\"brep.chain\",\"steps\":[{\"type\":\"brep\",\"codec\":\"geom-brep@1\",\"dataBase64\":\"AAAA\"}]}",
        // 只含 surface 基步骤 → 参数错误。
        "{\"op\":\"brep.chain\",\"steps\":[{\"type\":\"surface\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[2,0,0],[2,2,0],[0,2,0]]}}]}",
        // 空链 → 参数错误。
        "{\"op\":\"brep.chain\",\"steps\":[]}",
        // 缺 steps。
        "{\"op\":\"brep.chain\"}",
        // 未知步骤类型。
        "{\"op\":\"brep.chain\",\"steps\":[{\"type\":\"surface\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[2,0,0],[2,2,0],[0,2,0]]}},{\"type\":\"explode\"}]}",
        // flip 步骤：面积不变、valid。
        "{\"op\":\"brep.chain\",\"steps\":[{\"type\":\"surface\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[2,0,0],[2,2,0],[0,2,0]]}},{\"type\":\"flip\"}]}",
        "{\"op\":\"status\"}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success());
    assert_eq!(responses.len(), 9);

    let chain = &responses[0];
    assert_ok(chain, "brep.chain");
    assert_eq!(chain["kind"], "offset", "链的结果 kind = 最后一个编辑步骤");
    assert_eq!(chain["valid"], true);
    let area = number(&chain["area"]);
    assert!(
        area.is_finite() && (area - 1.0).abs() <= 1e-9,
        "chain 面积应保留 trim 边界（1.0）：{area}"
    );

    assert_error(&responses[1], "brep.chain", "invalid-payload");
    assert!(
        message(&responses[1]).contains("brep"),
        "brep 底步骤错误应指明步骤：{}",
        responses[1]
    );
    assert_error(&responses[2], "brep.chain", "invalid-parameter");
    assert_error(&responses[3], "brep.chain", "invalid-parameter");
    assert_error(&responses[4], "brep.chain", "invalid-parameter");
    assert_error(&responses[5], "brep.chain", "unsupported-kind");

    let flip = &responses[6];
    assert_ok(flip, "brep.chain");
    assert_eq!(flip["kind"], "flip");
    assert_eq!(flip["valid"], true);
    close(number(&flip["area"]), 4.0, 1e-9, "flip 面积不变");

    // 3 个成功结果：chain、flip；status 只报告计数。
    assert_ok(&responses[7], "status");
    assert_eq!(responses[7]["breps"], 2, "两个成功结果进 brep-N");
}

#[test]
fn brep_chain_brep_base_step_trim_offset() {
    // 阶段一：造一个 4×4 平面并 capture，测试 v2 结构化 data 与兼容 dataBase64 两种 brep 底步骤。
    let (captured, output) = run_model(&[
        "{\"op\":\"surface.create\",\"spec\":{\"kind\":\"planar\",\"points\":[[0,0,0],[4,0,0],[4,4,0],[0,4,0]]}}",
        "{\"op\":\"brep.capture\",\"id\":\"surface-1\"}",
        "{\"op\":\"close\"}",
    ]);
    assert!(output.status.success(), "退出码应为 0：{output:?}");
    let data = &captured[1]["data"];
    assert!(
        data.is_object(),
        "geom-brep@2 的 brep.capture 应返回结构化 JSON 对象 data"
    );
    let data_text = serde_json::to_string(data).expect("序列化 Brep JSON");
    let encoded = base64_encode(data_text.as_bytes());

    let base_b64 = |codec: &str, payload: &str| {
        format!("{{\"type\":\"brep\",\"codec\":\"{codec}\",\"dataBase64\":\"{payload}\"}}")
    };
    let good_v2 = format!(
        "{{\"op\":\"brep.chain\",\"steps\":[{{\"type\":\"brep\",\"codec\":\"geom-brep@2\",\"data\":{data_text}}},{{\"type\":\"trim\",\"keep\":\"inside\",\
         \"cutters\":[{{\"points\":[[1,1,0],[3,1,0],[3,3,0],[1,3,0]]}}]}},\
         {{\"type\":\"offset\",\"distance\":0.5}}]}}"
    );
    // 旧口径兼容：codec=geom-brep@1 + dataBase64 同样可执行。
    let good_legacy = format!(
        "{{\"op\":\"brep.chain\",\"steps\":[{},{{\"type\":\"trim\",\"keep\":\"inside\",\
         \"cutters\":[{{\"points\":[[1,1,0],[3,1,0],[3,3,0],[1,3,0]]}}]}},\
         {{\"type\":\"offset\",\"distance\":0.5}}]}}",
        base_b64("geom-brep@1", &encoded)
    );
    let bad_codec = format!(
        "{{\"op\":\"brep.chain\",\"steps\":[{}]}}",
        base_b64("geom-brep@0", &encoded)
    );
    let bad_base64 = format!(
        "{{\"op\":\"brep.chain\",\"steps\":[{}]}}",
        base_b64("geom-brep@1", "!!!!")
    );
    let bad_payload = format!(
        "{{\"op\":\"brep.chain\",\"steps\":[{}]}}",
        base_b64("geom-brep@1", "AAAA")
    );
    let missing_payload =
        "{\"op\":\"brep.chain\",\"steps\":[{\"type\":\"brep\",\"codec\":\"geom-brep@2\"}]}";
    // 空 codec 与 `brep.restore` 同口径：unsupported-codec。
    let empty_codec = "{\"op\":\"brep.chain\",\"steps\":[{\"type\":\"brep\",\"codec\":\"\",\"dataBase64\":\"AAAA\"}]}";

    let (responses, output) = run_model(&[
        good_v2.as_str(),
        good_legacy.as_str(),
        bad_codec.as_str(),
        bad_base64.as_str(),
        bad_payload.as_str(),
        missing_payload,
        empty_codec,
        "{\"op\":\"close\"}",
    ]);
    assert!(output.status.success(), "退出码应为 0：{output:?}");

    for (slot, label) in [(0, "v2 结构化 data"), (1, "v1 dataBase64 兼容")] {
        let chain = &responses[slot];
        assert_ok(chain, "brep.chain");
        assert_eq!(
            chain["kind"], "offset",
            "{label}: 链的结果 kind = 最后一个编辑步骤"
        );
        assert_eq!(chain["valid"], true);
        close(
            number(&chain["area"]),
            4.0,
            1e-9,
            &format!("{label}: brep 底步骤 → trim → offset 面积"),
        );
    }

    assert_error(&responses[2], "brep.chain", "unsupported-codec");
    assert_error(&responses[3], "brep.chain", "invalid-payload");
    assert_error(&responses[4], "brep.chain", "invalid-payload");
    assert_error(&responses[5], "brep.chain", "invalid-parameter");
    assert_error(&responses[6], "brep.chain", "unsupported-codec");
}

/// 测试用标准 base64 编码器（生产端只带解码器，见 `src/base64.rs`）。
fn base64_encode(bytes: &[u8]) -> String {
    const ALPHABET: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut output = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for chunk in bytes.chunks(3) {
        let mut buffer = [0u8; 3];
        buffer[..chunk.len()].copy_from_slice(chunk);
        let value =
            (u32::from(buffer[0]) << 16) | (u32::from(buffer[1]) << 8) | u32::from(buffer[2]);
        for slot in 0..4 {
            if slot <= chunk.len() {
                let shift = 18 - slot * 6;
                output.push(char::from(ALPHABET[((value >> shift) & 0x3f) as usize]));
            } else {
                output.push('=');
            }
        }
    }
    output
}

/* ───────────────────────── tessellate / dispose ───────────────────────── */

#[test]
fn brep_tessellate_and_dispose_is_idempotent() {
    let lines = [
        "{\"op\":\"create\",\"id\":\"body-1\",\"kind\":\"box\",\"params\":{\"center\":[0.5,0.5,0.5],\"size\":[1,1,1]}}",
        "{\"op\":\"brep.apply\",\"id\":\"body-1\",\"kind\":\"fillet\",\"radius\":0.1}",
        // 三角化结果：positions/normals/indices/faceOfTriangle/edges/faceCount。
        "{\"op\":\"brep.tessellate\",\"id\":\"brep-1\"}",
        "{\"op\":\"brep.dispose\",\"id\":\"brep-1\"}",
        // 幂等：不存在时 ok + freed:false。
        "{\"op\":\"brep.dispose\",\"id\":\"brep-1\"}",
        "{\"op\":\"brep.dispose\",\"id\":\"brep-99\"}",
        // 释放后三角化 → brep-not-found。
        "{\"op\":\"brep.tessellate\",\"id\":\"brep-1\"}",
        // 缺 id。
        "{\"op\":\"brep.tessellate\"}",
        "{\"op\":\"status\"}",
        "{\"op\":\"close\"}",
    ];
    let (responses, output) = run_model(&lines);
    assert!(output.status.success());
    assert_eq!(responses.len(), 10);

    assert_ok(&responses[1], "brep.apply");
    assert_eq!(responses[1]["kind"], "fillet");

    let mesh = &responses[2];
    assert_ok(mesh, "brep.tessellate");
    assert_eq!(mesh["id"], "brep-1");
    let face_count = mesh["faceCount"].as_u64().expect("faceCount");
    assert!(face_count > 6, "圆角结果面数应增加：{face_count}");
    let triangles = assert_mesh_consistent(mesh);
    assert!(triangles > 0, "圆角实体应有三角形");
    assert!(!array(&mesh["edges"]).is_empty(), "应输出真实边折线");
    for edge in array(&mesh["edges"]) {
        assert!(!array(&edge["points"]).is_empty(), "边折线不能为空：{edge}");
    }
    assert_eq!(mesh["seamCount"], 0);

    assert_ok(&responses[3], "brep.dispose");
    assert_eq!(responses[3]["freed"], true);
    assert_ok(&responses[4], "brep.dispose");
    assert_eq!(responses[4]["freed"], false, "重复 dispose 必须幂等");
    assert_ok(&responses[5], "brep.dispose");
    assert_eq!(responses[5]["freed"], false, "释放不存在的 id 也幂等");

    assert_error(&responses[6], "brep.tessellate", "brep-not-found");
    assert_error(&responses[7], "brep.tessellate", "invalid-parameter");

    assert_ok(&responses[8], "status");
    assert_eq!(responses[8]["breps"], 0);
    assert_eq!(responses[8]["bodies"], 1);
}
