//! `geom-sidecar` 命令行黑盒测试：fixture 归一化、错误继续、fail-fast、统计。

use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Output, Stdio};

use geom_core::BrepDocument;
use serde_json::Value;

fn fixture_path() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/brep-230927-951-AJN-SD-3D-ENV.json")
}

fn fixture_line() -> String {
    std::fs::read_to_string(fixture_path())
        .expect("读不到 fixture")
        .trim()
        .to_string()
}

fn run(input: &str, args: &[&str]) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_geom-sidecar"))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("启动 geom-sidecar 失败");
    if let Some(mut stdin) = child.stdin.take() {
        // fail-fast 时子进程可能提前退出，忽略 BrokenPipe。
        let _ = stdin.write_all(input.as_bytes());
    }
    child.wait_with_output().expect("等待 geom-sidecar 失败")
}

fn stderr_text(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).to_string()
}

#[test]
fn fixture_stdin_normalizes_and_reports_stats() {
    let input = format!("{}\n", fixture_line());
    let output = run(&input, &["--stats"]);
    assert!(output.status.success(), "stderr: {}", stderr_text(&output));

    let stdout = String::from_utf8(output.stdout.clone()).expect("stdout 应为 UTF-8");
    let lines: Vec<&str> = stdout.lines().collect();
    assert_eq!(lines.len(), 1, "每个 Brep 输出一行");

    let document = BrepDocument::from_json_str(lines[0]).expect("输出应为 bio-geom v1");
    document.validate().expect("输出几何应通过校验");
    assert_eq!(document.brep().faces.len(), 10);
    assert_eq!(document.brep().trims.len(), 48);
    assert_eq!(document.brep().surfaces.len(), 10);
    // topology 行：24 条共享 3D 边曲线 + 48 条 2D trim 曲线。
    assert_eq!(document.brep().curves.len(), 72);
    assert_eq!(document.brep().edges.len(), 24);
    assert_eq!(document.brep().vertices.len(), 16);
    assert!(document.brep().flags.topology_complete);
    assert_eq!(document.brep().shells.len(), 1);
    assert!(document.brep().shells[0].closed);

    let stderr = stderr_text(&output);
    let stats_line = stderr.lines().last().expect("stderr 应有统计行");
    let stats: Value = serde_json::from_str(stats_line).expect("统计应为 JSON");
    assert_eq!(stats["format"], "bio-geom");
    assert_eq!(stats["version"], 1);
    assert_eq!(stats["breps"], 1);
    assert_eq!(stats["faces"], 10);
    assert_eq!(stats["trims"], 48);
    assert_eq!(stats["curves"], 72);
    assert_eq!(stats["edges"], 24);
    assert_eq!(stats["vertices"], 16);
    // ON_Brep 的 ON_UNSET_VALUE 容差警告随行带回。
    assert_eq!(stats["warnings"], 1);
    assert_eq!(stats["skippedLines"], 0);
    assert_eq!(stats["failedLines"], 0);
    assert_eq!(stats["outputBytes"], stdout.len());
}

#[test]
fn input_file_is_supported() {
    let path = fixture_path();
    let output = run("", &["--input", path.to_str().unwrap(), "--stats"]);
    assert!(output.status.success(), "stderr: {}", stderr_text(&output));
    let stdout = String::from_utf8(output.stdout.clone()).expect("stdout 应为 UTF-8");
    assert_eq!(stdout.lines().count(), 1);
    let stats: Value =
        serde_json::from_str(stderr_text(&output).lines().last().expect("统计行")).unwrap();
    assert_eq!(stats["breps"], 1);
    assert_eq!(stats["inputBytes"], std::fs::metadata(path).unwrap().len());
}

#[test]
fn malformed_line_continues_to_next_line() {
    let input = format!("{{bad json}}\n{}\n", fixture_line());
    let output = run(&input, &["--stats"]);
    assert_eq!(output.status.code(), Some(1));
    let stdout = String::from_utf8(output.stdout.clone()).expect("stdout 应为 UTF-8");
    assert_eq!(stdout.lines().count(), 1, "坏行后仍应输出好的 Brep");
    let stderr = stderr_text(&output);
    assert!(stderr.contains("第 1 行"), "stderr: {stderr}");
    assert!(stderr.contains("JSON 解析失败"), "stderr: {stderr}");
    let stats: Value = serde_json::from_str(stderr.lines().last().unwrap()).unwrap();
    assert_eq!(stats["failedLines"], 1);
    assert_eq!(stats["breps"], 1);
}

#[test]
fn fail_fast_stops_after_first_bad_line() {
    let input = format!("{{bad json}}\n{}\n", fixture_line());
    let output = run(&input, &["--fail-fast", "--stats"]);
    assert_eq!(output.status.code(), Some(1));
    assert!(output.stdout.is_empty(), "fail-fast 不应输出后续 Brep");
    let stats: Value =
        serde_json::from_str(stderr_text(&output).lines().last().expect("统计行")).unwrap();
    assert_eq!(stats["failedLines"], 1);
    assert_eq!(stats["breps"], 0);
}

#[test]
fn validation_failure_reports_code_and_path() {
    let line = r#"{"type":"object","kind":"brep","faces":[{"surface":{"kind":"plane","origin":[0,0,0],"normal":[0,0,1],"xAxis":[1,0,0]},"orientation":"forward","loops":[]}],"warnings":[]}"#;
    let output = run(&format!("{line}\n"), &[]);
    assert_eq!(output.status.code(), Some(1));
    assert!(output.stdout.is_empty());
    let stderr = stderr_text(&output);
    assert!(stderr.contains("几何校验失败"), "stderr: {stderr}");
    assert!(stderr.contains("face.no-loops"), "stderr: {stderr}");
    assert!(stderr.contains("faces[0].loops"), "stderr: {stderr}");
}

#[test]
fn non_brep_lines_are_skipped() {
    let input = format!(
        "{{\"type\":\"header\",\"layers\":[]}}\n{{\"type\":\"done\"}}\n{}\n",
        fixture_line()
    );
    let output = run(&input, &["--stats"]);
    assert!(output.status.success());
    let stdout = String::from_utf8(output.stdout.clone()).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    let stats: Value =
        serde_json::from_str(stderr_text(&output).lines().last().expect("统计行")).unwrap();
    assert_eq!(stats["skippedLines"], 2);
    assert_eq!(stats["breps"], 1);
}

/* ───────────────────────── M2-A 三角化模式 ───────────────────────── */

#[test]
fn tessellate_mode_emits_mesh_line() {
    let input = format!("{}\n", fixture_line());
    let output = run(&input, &["--tessellate", "--stats"]);
    assert!(output.status.success(), "stderr: {}", stderr_text(&output));
    let stdout = String::from_utf8(output.stdout.clone()).expect("stdout 应为 UTF-8");
    let lines: Vec<&str> = stdout.lines().collect();
    assert_eq!(lines.len(), 1, "每个 Brep 输出一行网格");
    let value: Value = serde_json::from_str(lines[0]).expect("网格行应是 JSON");
    assert_eq!(value["format"], "bio-geom-mesh");
    assert_eq!(value["version"], 1);
    let positions = value["positions"].as_array().expect("positions");
    let normals = value["normals"].as_array().expect("normals");
    let indices = value["indices"].as_array().expect("indices");
    assert_eq!(positions.len(), normals.len());
    assert!(indices
        .iter()
        .all(|index| index.as_array().unwrap().len() == 3));
    assert_eq!(
        value["triangleCount"].as_u64().unwrap() as usize,
        indices.len()
    );
    assert!(value["triangleCount"].as_u64().unwrap() > 0);
    assert_eq!(value["stats"]["faces"], 10);
    assert_eq!(value["stats"]["skippedFaces"], 0);

    let stderr = stderr_text(&output);
    let stats: Value = serde_json::from_str(stderr.lines().last().unwrap()).unwrap();
    assert_eq!(stats["breps"], 1);
    assert_eq!(stats["tessellatedBreps"], 1);
    assert_eq!(stats["triangles"], value["triangleCount"]);
    assert_eq!(stats["meshVertices"], positions.len());
    assert_eq!(stats["skippedFaces"], 0);
    assert!(stats["peakMemoryMb"].is_number());
}

#[test]
fn tessellate_mode_respects_triangle_budget() {
    let input = format!("{}\n", fixture_line());
    let loose = run(
        &input,
        &[
            "--tessellate",
            "--deflection",
            "1.0",
            "--max-triangles",
            "100000",
        ],
    );
    let tight = run(
        &input,
        &[
            "--tessellate",
            "--deflection",
            "1.0",
            "--max-triangles",
            "30",
        ],
    );
    assert!(loose.status.success() && tight.status.success());
    let loose_count: Value =
        serde_json::from_str(String::from_utf8(loose.stdout).unwrap().trim()).unwrap();
    let tight_count: Value =
        serde_json::from_str(String::from_utf8(tight.stdout).unwrap().trim()).unwrap();
    assert!(tight_count["triangleCount"].as_u64().unwrap() <= 30);
    assert!(
        loose_count["triangleCount"].as_u64().unwrap()
            >= tight_count["triangleCount"].as_u64().unwrap()
    );
}

#[test]
fn mesh_out_writes_file_and_keeps_stdout_empty() {
    let input = format!("{}\n", fixture_line());
    let path = std::env::temp_dir().join(format!(
        "geom-sidecar-mesh-{}-{}.ndjson",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let output = run(
        &input,
        &[
            "--tessellate",
            "--mesh-out",
            path.to_str().unwrap(),
            "--stats",
        ],
    );
    assert!(output.status.success(), "stderr: {}", stderr_text(&output));
    assert!(
        output.stdout.is_empty(),
        "指定 --mesh-out 时 stdout 不应有网格"
    );
    let text = std::fs::read_to_string(&path).expect("应生成网格文件");
    assert_eq!(text.lines().count(), 1);
    let value: Value = serde_json::from_str(text.lines().next().unwrap()).unwrap();
    assert_eq!(value["format"], "bio-geom-mesh");
    let stats: Value = serde_json::from_str(stderr_text(&output).lines().last().unwrap()).unwrap();
    assert_eq!(stats["tessellatedBreps"], 1);
    assert_eq!(stats["outputBytes"], text.len() as u64);
    let _ = std::fs::remove_file(path);
}

#[test]
fn tessellate_mode_batches_multiple_breps() {
    let input = format!("{}\n{}\n", fixture_line(), fixture_line());
    let output = run(&input, &["--tessellate", "--stats"]);
    assert!(output.status.success(), "stderr: {}", stderr_text(&output));
    let stderr = stderr_text(&output);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 2, "两行输入应得两行网格");
    let stats: Value = serde_json::from_str(stderr.lines().last().unwrap()).unwrap();
    assert_eq!(stats["tessellatedBreps"], 2);
    assert_eq!(stats["breps"], 2);
}
