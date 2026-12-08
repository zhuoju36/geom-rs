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

fn run_bytes(input: &[u8], args: &[&str]) -> Output {
    use std::io::Read as _;
    use std::time::{Duration, Instant};

    const SUBPROCESS_TIMEOUT: Duration = Duration::from_secs(15);

    let mut child = Command::new(env!("CARGO_BIN_EXE_geom-sidecar"))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("启动 geom-sidecar 失败");

    let stdin_handle = child.stdin.take().map(|mut stdin| {
        let payload = input.to_vec();
        std::thread::spawn(move || {
            // fail-fast 时子进程可能提前退出，忽略 BrokenPipe。
            let _ = stdin.write_all(&payload);
        })
    });

    let mut stdout_pipe = child.stdout.take().expect("stdout");
    let stdout_handle = std::thread::spawn(move || {
        let mut buf = Vec::new();
        let _ = stdout_pipe.read_to_end(&mut buf);
        buf
    });

    let mut stderr_pipe = child.stderr.take().expect("stderr");
    let stderr_handle = std::thread::spawn(move || {
        let mut buf = Vec::new();
        let _ = stderr_pipe.read_to_end(&mut buf);
        buf
    });

    let deadline = Instant::now() + SUBPROCESS_TIMEOUT;
    let status = loop {
        if let Some(status) = child.try_wait().expect("等待 geom-sidecar 失败") {
            break status;
        }
        if Instant::now() >= deadline {
            let _ = child.kill();
            let _ = child.wait();
            if let Some(handle) = stdin_handle {
                let _ = handle.join();
            }
            let stdout = stdout_handle.join().unwrap_or_default();
            let stderr = stderr_handle.join().unwrap_or_default();
            panic!(
                "geom-sidecar 子进程超过 {}s 超时 (args={args:?}, stdout={}, stderr={})",
                SUBPROCESS_TIMEOUT.as_secs(),
                String::from_utf8_lossy(&stdout),
                String::from_utf8_lossy(&stderr),
            );
        }
        std::thread::sleep(Duration::from_millis(10));
    };

    if let Some(handle) = stdin_handle {
        let _ = handle.join();
    }
    let stdout = stdout_handle.join().expect("读取 stdout 失败");
    let stderr = stderr_handle.join().expect("读取 stderr 失败");
    Output {
        status,
        stdout,
        stderr,
    }
}

fn run(input: &str, args: &[&str]) -> Output {
    run_bytes(input.as_bytes(), args)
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

/* ───────────────────────── CLI 边界/错误分支 ───────────────────────── */

fn assert_exit_2(output: &Output, needle: &str) {
    assert_eq!(output.status.code(), Some(2), "退出码应为参数/IO 错误");
    assert!(output.stdout.is_empty(), "参数错误时 stdout 应为空");
    let stderr = stderr_text(output);
    assert!(stderr.contains(needle), "stderr 缺少 {needle:?}：{stderr}");
}

#[test]
fn help_and_version_are_printed_without_reading_stdin() {
    let help = run("", &["--help"]);
    assert!(help.status.success());
    let stdout = String::from_utf8(help.stdout.clone()).unwrap();
    assert!(stdout.contains("用法："), "stdout: {stdout}");
    assert!(stdout.contains("--tessellate"), "stdout: {stdout}");
    assert!(stderr_text(&help).is_empty(), "help 不应写 stderr");

    let version = run("", &["--version"]);
    assert!(version.status.success());
    assert_eq!(
        String::from_utf8(version.stdout.clone()).unwrap().trim(),
        format!("geom-sidecar {}", env!("CARGO_PKG_VERSION"))
    );
    assert!(stderr_text(&version).is_empty());

    let short_help = run("", &["-h"]);
    assert!(short_help.status.success());
    let short_version = run("", &["-V"]);
    assert!(short_version.status.success());
}

#[test]
fn empty_stdin_without_args_is_a_successful_empty_run() {
    let output = run("", &["--stats"]);
    assert!(output.status.success());
    assert!(output.stdout.is_empty());
    let stats: Value =
        serde_json::from_str(stderr_text(&output).lines().last().expect("统计行")).unwrap();
    assert_eq!(stats["lines"], 0);
    assert_eq!(stats["breps"], 0);
    assert_eq!(stats["failedLines"], 0);
}

#[test]
fn unknown_missing_and_extra_arguments_exit_2() {
    for args in [
        vec!["--nope"],
        vec!["--input"],
        vec!["--mesh-out"],
        vec!["--deflection"],
        vec!["--angle"],
        vec!["--max-triangles"],
        vec!["--weld-tolerance"],
        vec!["--input="],
        vec!["positional"],
    ] {
        let output = run("", &args);
        assert_exit_2(&output, "参数错误");
        let stderr = stderr_text(&output);
        assert!(stderr.contains("用法："), "参数错误应附带 usage：{stderr}");
    }
}

#[test]
fn upstream_cpp_sidecar_flags_are_unknown_here() {
    // 这几个开关属于 C++ 3dm-sidecar（--breps-topology/--write-brep-json/
    // --typed-curves/--no-typed-curves），geom-sidecar 只消费其输出。
    for flag in [
        "--breps-topology",
        "--write-brep-json",
        "--typed-curves",
        "--no-typed-curves",
    ] {
        let output = run("", &[flag]);
        assert_exit_2(&output, "参数错误");
        assert!(stderr_text(&output).contains("未知参数"), "{flag}");
    }
}

#[test]
fn tessellation_params_require_tessellate_and_values_must_be_positive() {
    let output = run("", &["--deflection", "0.1"]);
    assert_exit_2(&output, "需要与 --tessellate");

    let invalid = [
        vec!["--tessellate", "--deflection", "0"],
        vec!["--tessellate", "--deflection", "-1"],
        vec!["--tessellate", "--deflection", "NaN"],
        vec!["--tessellate", "--deflection", "inf"],
        vec!["--tessellate", "--angle", "0"],
        vec!["--tessellate", "--angle", "-0.5"],
        vec!["--tessellate", "--angle", "NaN"],
        vec!["--tessellate", "--max-triangles", "0"],
        vec!["--tessellate", "--max-triangles", "abc"],
        vec!["--tessellate", "--max-triangles", "-1"],
        vec!["--tessellate", "--max-triangles", "18446744073709551616"],
        vec!["--tessellate", "--weld-tolerance", "0"],
        vec!["--tessellate", "--weld-tolerance", "inf"],
        vec!["--tessellate", "--deflection="],
        vec!["--tessellate", "--angle="],
        vec!["--tessellate", "--max-triangles="],
    ];
    for args in invalid {
        let output = run("", &args);
        assert_exit_2(&output, "参数错误");
    }

    // 边界内的合法值：极小 deflection/angle、maxTriangles=1、usize 上界。
    let valid = run(
        "",
        &[
            "--tessellate",
            "--deflection",
            "1e-12",
            "--angle",
            "1e-12",
            "--max-triangles",
            "1",
            "--weld-tolerance",
            "1e-12",
        ],
    );
    assert!(valid.status.success(), "stderr: {}", stderr_text(&valid));
    let max = run(
        "",
        &["--tessellate", "--max-triangles", "18446744073709551615"],
    );
    assert!(max.status.success());
    let huge = run("", &["--tessellate", "--deflection", "1e308"]);
    assert!(huge.status.success(), "stderr: {}", stderr_text(&huge));
}

#[test]
fn missing_input_file_exits_2() {
    let path = std::env::temp_dir().join(format!(
        "geom-sidecar-missing-{}-{}.ndjson",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let output = run("", &["--input", path.to_str().unwrap()]);
    assert_exit_2(&output, "无法打开输入");
}

#[cfg(unix)]
#[test]
fn directory_input_fails_as_io_error() {
    // 目录能被 open，但 read 会返回 EISDIR，走 process 的 IO 错误分支。
    let output = run("", &["--input", std::env::temp_dir().to_str().unwrap()]);
    assert_eq!(
        output.status.code(),
        Some(2),
        "stderr: {}",
        stderr_text(&output)
    );
    assert!(stderr_text(&output).contains("IO 错误"));
}

#[test]
fn empty_input_file_is_successful() {
    let path = std::env::temp_dir().join(format!(
        "geom-sidecar-empty-{}-{}.ndjson",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    std::fs::write(&path, b"").unwrap();
    let output = run("", &["--input", path.to_str().unwrap(), "--stats"]);
    assert!(output.status.success(), "stderr: {}", stderr_text(&output));
    assert!(output.stdout.is_empty());
    let _ = std::fs::remove_file(path);
}

#[test]
fn malformed_json_half_ndjson_and_non_object_lines_are_reported() {
    // 坏 JSON、半截 NDJSON、数组/字符串/数字/null 行。
    let input = "{\"kind\":\"brep\"\n[1,2,3]\n\"text\"\n42\nnull\n{}\n";
    let output = run(input, &["--stats"]);
    // 只有无法解析的 JSON 计入 failedLines；可解析但不是对象的行被跳过。
    assert_eq!(output.status.code(), Some(1));
    let stderr = stderr_text(&output);
    assert!(stderr.contains("第 1 行"), "stderr: {stderr}");
    assert!(stderr.contains("JSON 解析失败"), "stderr: {stderr}");
    let stats: Value = serde_json::from_str(stderr.lines().last().unwrap()).unwrap();
    assert_eq!(stats["lines"], 6);
    assert_eq!(stats["failedLines"], 1);
    assert_eq!(stats["skippedLines"], 5);
    assert_eq!(stats["breps"], 0);

    // 没有结尾换行的半截 NDJSON 也要报错（read_line 仍返回最后一段）。
    let output = run("{\"kind\":\"brep\",\"faces\":[", &[]);
    assert_eq!(output.status.code(), Some(1));
    assert!(stderr_text(&output).contains("JSON 解析失败"));
}

#[test]
fn mesh_out_to_unwritable_path_exits_2() {
    // 把一个普通文件当作父目录，File::create 会得到 ENOTDIR。
    let blocker = std::env::temp_dir().join(format!(
        "geom-sidecar-blocker-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    std::fs::write(&blocker, b"x").unwrap();
    let mesh_path = blocker.join("mesh.ndjson");
    let output = run(
        "",
        &["--tessellate", "--mesh-out", mesh_path.to_str().unwrap()],
    );
    assert_eq!(
        output.status.code(),
        Some(2),
        "stderr: {}",
        stderr_text(&output)
    );
    assert!(
        stderr_text(&output).contains("无法创建网格输出"),
        "stderr: {}",
        stderr_text(&output)
    );
    let _ = std::fs::remove_file(blocker);
}

#[cfg(unix)]
#[test]
fn closed_stdout_pipe_is_an_io_error_not_a_crash() {
    // 关闭子进程 stdout 的读端后，写入/刷新会得到 EPIPE；Rust 忽略 SIGPIPE，
    // 因此应稳定返回退出码 2，而不是被信号杀死。
    use std::io::Write as _;

    let mut child = Command::new(env!("CARGO_BIN_EXE_geom-sidecar"))
        .args(["--stats"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("启动 geom-sidecar 失败");
    let mut stdin = child.stdin.take().expect("stdin");
    let stdout = child.stdout.take().expect("stdout");
    drop(stdout);
    let _ = stdin.write_all(fixture_line().as_bytes());
    let _ = stdin.write_all(b"\n");
    drop(stdin);

    let output = child.wait_with_output().expect("等待 geom-sidecar 失败");
    assert_eq!(
        output.status.code(),
        Some(2),
        "stderr: {}",
        stderr_text(&output)
    );
    let stderr = stderr_text(&output);
    assert!(
        stderr.contains("刷新 stdout 失败") || stderr.contains("IO 错误"),
        "stderr: {stderr}"
    );
}

#[test]
fn degenerate_loop_warns_and_skips_face() {
    // 2 个点的外环：结构校验通过，三角化时面被跳过并给出警告（退出码仍为 0）。
    let line = r#"{"kind":"brep","faces":[{"surface":{"kind":"plane","origin":[0,0,0],"normal":[0,0,1],"xAxis":[1,0,0]},"orientation":"forward","loops":[{"kind":"outer","trims":[{"curve2d":{"kind":"bspline","degree":1,"poles":[[0,0],[1,0]],"knots":[0,1],"multiplicities":[2,2],"domain":[0,1],"reversed":false},"edge3d":{"kind":"bspline","degree":1,"poles":[[0,0,0],[1,0,0]],"knots":[0,1],"multiplicities":[2,2],"domain":[0,1],"reversed":false},"start":[0,0,0],"end":[1,0,0],"tolerance":1e-6},{"curve2d":{"kind":"bspline","degree":1,"poles":[[1,0],[0,0]],"knots":[0,1],"multiplicities":[2,2],"domain":[0,1],"reversed":false},"edge3d":{"kind":"bspline","degree":1,"poles":[[1,0,0],[0,0,0]],"knots":[0,1],"multiplicities":[2,2],"domain":[0,1],"reversed":false},"start":[1,0,0],"end":[0,0,0],"tolerance":1e-6}]}]}],"warnings":[]}"#;
    let input = format!("{line}\n");
    let output = run(&input, &["--tessellate", "--stats"]);
    assert!(output.status.success(), "stderr: {}", stderr_text(&output));
    let stdout = String::from_utf8(output.stdout.clone()).unwrap();
    let value: Value = serde_json::from_str(stdout.trim()).unwrap();
    assert_eq!(value["triangleCount"], 0);
    assert_eq!(value["stats"]["skippedFaces"], 1);
    assert!(value["positions"].as_array().unwrap().is_empty());
    let stderr = stderr_text(&output);
    assert!(stderr.contains("三角化警告"), "stderr: {stderr}");
    let stats: Value = serde_json::from_str(stderr.lines().last().unwrap()).unwrap();
    assert_eq!(stats["skippedFaces"], 1);
    assert_eq!(stats["triangles"], 0);
}

#[test]
fn invalid_utf8_stdin_exits_2() {
    let output = run_bytes(b"{\"type\":\"done\"}\n\xff\xfe\xfd\n", &[]);
    assert_exit_2(&output, "IO 错误");
    assert!(
        stderr_text(&output).contains("UTF-8"),
        "stderr: {}",
        stderr_text(&output)
    );
}

#[test]
fn tessellate_mixed_batch_continues_and_fail_fast_stops() {
    let invalid_brep = r#"{"kind":"brep","faces":[{"surface":{"kind":"plane","origin":[0,0,0],"normal":[0,0,1],"xAxis":[1,0,0]},"orientation":"forward","loops":[]}]}"#;
    let input = format!(
        "{{\"type\":\"header\"}}\n{{bad json}}\n{invalid_brep}\n{}\n",
        fixture_line()
    );

    let output = run(&input, &["--tessellate", "--stats"]);
    assert_eq!(output.status.code(), Some(1));
    let stdout = String::from_utf8(output.stdout.clone()).expect("stdout 应为 UTF-8");
    let lines: Vec<&str> = stdout.lines().collect();
    assert_eq!(lines.len(), 1, "混合批次中仅合法 Brep 应输出网格");
    let mesh: Value = serde_json::from_str(lines[0]).unwrap();
    assert_eq!(mesh["format"], "bio-geom-mesh");
    let stderr = stderr_text(&output);
    assert!(
        stderr.contains("第 2 行: JSON 解析失败"),
        "stderr: {stderr}"
    );
    assert!(stderr.contains("第 3 行: 几何校验失败"), "stderr: {stderr}");
    let stats: Value = serde_json::from_str(stderr.lines().last().unwrap()).unwrap();
    assert_eq!(stats["lines"], 4);
    assert_eq!(stats["skippedLines"], 1);
    assert_eq!(stats["failedLines"], 2);
    assert_eq!(stats["breps"], 1);
    assert_eq!(stats["tessellatedBreps"], 1);

    let fast_output = run(&input, &["--tessellate", "--fail-fast", "--stats"]);
    assert_eq!(fast_output.status.code(), Some(1));
    assert!(fast_output.stdout.is_empty(), "fail-fast 不应输出网格");
    let fast_stats: Value =
        serde_json::from_str(stderr_text(&fast_output).lines().last().unwrap()).unwrap();
    assert_eq!(fast_stats["lines"], 2);
    assert_eq!(fast_stats["skippedLines"], 1);
    assert_eq!(fast_stats["failedLines"], 1);
    assert_eq!(fast_stats["breps"], 0);
    assert_eq!(fast_stats["tessellatedBreps"], 0);
}
