//! `geom-sidecar`：3dm Brep NDJSON → 中性 `bio-geom` v1 JSON / 三角网格。
//!
//! 两种模式：
//! - 默认（M0 行为）：解析 → 校验 → 规范化中性 JSON，每行一个 Brep；
//! - `--tessellate`（M2-A）：解析 → 校验 → `geom-mesh` 三角化，每行输出一个
//!   `bio-geom-mesh` 网格；`--mesh-out <path>` 可把网格写到单独文件。
//!
//! 网格模式支持 `--deflection` / `--angle` / `--max-triangles` / 焊接容差，
//! 便于 LOD 与批量基准；统计仍走 `--stats`（stderr 一行 JSON）。

use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use geom_core::io::three_dm::import_value;
use geom_core::{BrepDocument, FORMAT, VERSION};
use geom_mesh::{tessellate, TessellationOptions};
use serde::Serialize;
use serde_json::{json, Value};

const USAGE: &str = "\
geom-sidecar — 3dm Brep 中性 JSON 规范化 / 三角化（M2-A）

用法：
  geom-sidecar [--input <path>] [--stats] [--fail-fast]
  <3dm-sidecar 输出> | geom-sidecar --stats > brep.geom.json

  geom-sidecar --tessellate [--deflection <d>] [--angle <a>]
               [--max-triangles <n>] [--mesh-out <path>] [--stats]

参数：
  --input <path>        输入 NDJSON 文件（默认 stdin）
  --tessellate          三角化模式：输出 bio-geom-mesh 网格行
  --mesh-out <path>     网格写入文件（默认 stdout）；stdout 不再输出中性 JSON
  --deflection <f64>    弦高误差（模型单位，默认 0.01）
  --angle <f64>         法向夹角上限（弧度，默认 0.35）
  --max-triangles <n>   三角形总数上限（默认 1000000）
  --weld-tolerance <f>  顶点焊接容差（默认按 Brep 容差推导）
  --stats               结束时向 stderr 输出一行统计 JSON
  --fail-fast           第一条坏行立即退出（默认继续处理下一行）
  -h, --help            显示帮助
  -V, --version         显示版本

退出码：0 成功；1 存在解析/校验/三角化失败的行；2 参数或 IO 错误。
";

/// 解析后的命令行选项。
#[derive(Clone, Debug, Default, PartialEq)]
struct Options {
    input: Option<PathBuf>,
    stats: bool,
    fail_fast: bool,
    tessellate: bool,
    mesh_out: Option<PathBuf>,
    deflection: Option<f64>,
    angle: Option<f64>,
    max_triangles: Option<usize>,
    weld_tolerance: Option<f64>,
}

impl Options {
    fn tessellation_options(&self) -> TessellationOptions {
        let mut options = TessellationOptions::default();
        if let Some(deflection) = self.deflection {
            options.deflection = deflection;
        }
        if let Some(angle) = self.angle {
            options.angle = angle;
        }
        if let Some(max_triangles) = self.max_triangles {
            options.max_triangles = max_triangles;
        }
        options.weld_tolerance = self.weld_tolerance;
        options
    }
}

/// 参数解析结果。
#[derive(Clone, Debug, PartialEq)]
enum ParsedArgs {
    Run(Options),
    Help,
    Version,
}

fn parse_args<I>(args: I) -> Result<ParsedArgs, String>
where
    I: IntoIterator<Item = String>,
{
    let mut options = Options::default();
    let mut iterator = args.into_iter();
    while let Some(argument) = iterator.next() {
        match argument.as_str() {
            "-h" | "--help" => return Ok(ParsedArgs::Help),
            "-V" | "--version" => return Ok(ParsedArgs::Version),
            "--stats" => options.stats = true,
            "--fail-fast" => options.fail_fast = true,
            "--tessellate" => options.tessellate = true,
            "--input" => {
                let value = iterator
                    .next()
                    .ok_or_else(|| "--input 需要一个文件路径".to_string())?;
                options.input = Some(PathBuf::from(value));
            }
            other if other.starts_with("--input=") => {
                let value = &other["--input=".len()..];
                if value.is_empty() {
                    return Err("--input= 需要一个文件路径".to_string());
                }
                options.input = Some(PathBuf::from(value));
            }
            "--mesh-out" => {
                let value = iterator
                    .next()
                    .ok_or_else(|| "--mesh-out 需要一个文件路径".to_string())?;
                options.mesh_out = Some(PathBuf::from(value));
            }
            other if other.starts_with("--mesh-out=") => {
                let value = &other["--mesh-out=".len()..];
                if value.is_empty() {
                    return Err("--mesh-out= 需要一个文件路径".to_string());
                }
                options.mesh_out = Some(PathBuf::from(value));
            }
            "--deflection" => {
                let value = iterator
                    .next()
                    .ok_or_else(|| "--deflection 需要一个数值".to_string())?;
                options.deflection = Some(parse_positive(&value, "--deflection")?);
            }
            other if other.starts_with("--deflection=") => {
                options.deflection = Some(parse_positive(
                    &other["--deflection=".len()..],
                    "--deflection",
                )?);
            }
            "--angle" => {
                let value = iterator
                    .next()
                    .ok_or_else(|| "--angle 需要一个数值".to_string())?;
                options.angle = Some(parse_positive(&value, "--angle")?);
            }
            other if other.starts_with("--angle=") => {
                options.angle = Some(parse_positive(&other["--angle=".len()..], "--angle")?);
            }
            "--max-triangles" => {
                let value = iterator
                    .next()
                    .ok_or_else(|| "--max-triangles 需要一个正整数".to_string())?;
                options.max_triangles = Some(parse_positive_usize(&value, "--max-triangles")?);
            }
            other if other.starts_with("--max-triangles=") => {
                options.max_triangles = Some(parse_positive_usize(
                    &other["--max-triangles=".len()..],
                    "--max-triangles",
                )?);
            }
            "--weld-tolerance" => {
                let value = iterator
                    .next()
                    .ok_or_else(|| "--weld-tolerance 需要一个数值".to_string())?;
                options.weld_tolerance = Some(parse_positive(&value, "--weld-tolerance")?);
            }
            other if other.starts_with("--weld-tolerance=") => {
                options.weld_tolerance = Some(parse_positive(
                    &other["--weld-tolerance=".len()..],
                    "--weld-tolerance",
                )?);
            }
            other if other.starts_with('-') => {
                return Err(format!("未知参数：{other}"));
            }
            other => {
                return Err(format!(
                    "多余的参数：{other}（输入请用 --input <path> 或 stdin）"
                ));
            }
        }
    }
    if options.tessellate && options.mesh_out.is_none() {
        // stdout 输出网格时仍允许；这里仅提示参数组合合法即可。
    }
    if !options.tessellate
        && (options.deflection.is_some()
            || options.angle.is_some()
            || options.max_triangles.is_some()
            || options.weld_tolerance.is_some())
    {
        return Err(
            "--deflection/--angle/--max-triangles/--weld-tolerance 需要与 --tessellate 一起使用"
                .to_string(),
        );
    }
    Ok(ParsedArgs::Run(options))
}

fn parse_positive(value: &str, flag: &str) -> Result<f64, String> {
    let parsed: f64 = value
        .parse()
        .map_err(|_| format!("{flag} 需要数值，实际为 {value:?}"))?;
    if !parsed.is_finite() || parsed <= 0.0 {
        return Err(format!("{flag} 需要有限正数，实际为 {value:?}"));
    }
    Ok(parsed)
}

fn parse_positive_usize(value: &str, flag: &str) -> Result<usize, String> {
    let parsed: usize = value
        .parse()
        .map_err(|_| format!("{flag} 需要正整数，实际为 {value:?}"))?;
    if parsed == 0 {
        return Err(format!("{flag} 需要正整数，实际为 {value:?}"));
    }
    Ok(parsed)
}

/// 运行统计。
#[derive(Clone, Debug, Default, PartialEq)]
struct Stats {
    input_bytes: u64,
    output_bytes: u64,
    lines: u64,
    breps: u64,
    skipped_lines: u64,
    failed_lines: u64,
    faces: u64,
    loops: u64,
    trims: u64,
    surfaces: u64,
    curves: u64,
    edges: u64,
    vertices: u64,
    warnings: u64,
    // M2-A 三角化统计
    tessellated_breps: u64,
    skipped_faces: u64,
    triangles: u64,
    mesh_vertices: u64,
    tessellation_ms: u64,
}

impl Stats {
    fn to_json(&self, elapsed_ms: u64, peak_memory_mb: Option<f64>) -> Value {
        json!({
            "format": FORMAT,
            "version": VERSION,
            "inputBytes": self.input_bytes,
            "outputBytes": self.output_bytes,
            "lines": self.lines,
            "breps": self.breps,
            "skippedLines": self.skipped_lines,
            "failedLines": self.failed_lines,
            "faces": self.faces,
            "loops": self.loops,
            "trims": self.trims,
            "surfaces": self.surfaces,
            "curves": self.curves,
            "edges": self.edges,
            "vertices": self.vertices,
            "warnings": self.warnings,
            "tessellatedBreps": self.tessellated_breps,
            "skippedFaces": self.skipped_faces,
            "triangles": self.triangles,
            "meshVertices": self.mesh_vertices,
            "tessellationMs": self.tessellation_ms,
            "peakMemoryMb": peak_memory_mb,
            "elapsedMs": elapsed_ms,
        })
    }
}

/// 网格行统计。
#[derive(Clone, Debug, Serialize)]
#[serde(rename_all = "camelCase")]
struct MeshLineStats {
    faces: usize,
    skipped_faces: usize,
    refinement_level: u32,
    welded_vertices: usize,
    elapsed_ms: u64,
}

/// `bio-geom-mesh` 网格行。
#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct MeshLine<'a> {
    format: &'static str,
    version: u32,
    positions: &'a [geom_core::Point3],
    normals: &'a [geom_core::Vec3],
    indices: &'a [[u32; 3]],
    triangle_count: usize,
    stats: MeshLineStats,
}

const MESH_FORMAT: &str = "bio-geom-mesh";

fn main() -> ExitCode {
    let parsed = match parse_args(std::env::args().skip(1)) {
        Ok(parsed) => parsed,
        Err(message) => {
            eprintln!("[geom-sidecar] 参数错误：{message}");
            eprint!("{USAGE}");
            return ExitCode::from(2);
        }
    };
    match parsed {
        ParsedArgs::Help => {
            print!("{USAGE}");
            ExitCode::SUCCESS
        }
        ParsedArgs::Version => {
            println!("geom-sidecar {}", env!("CARGO_PKG_VERSION"));
            ExitCode::SUCCESS
        }
        ParsedArgs::Run(options) => run(options),
    }
}

fn run(options: Options) -> ExitCode {
    let started = Instant::now();
    let reader: Box<dyn BufRead> = match &options.input {
        Some(path) => match File::open(path) {
            Ok(file) => Box::new(BufReader::new(file)),
            Err(error) => {
                eprintln!("[geom-sidecar] 无法打开输入 {}：{error}", path.display());
                return ExitCode::from(2);
            }
        },
        None => Box::new(BufReader::new(io::stdin())),
    };

    let mut mesh_out: Option<BufWriter<File>> = match &options.mesh_out {
        Some(path) => match File::create(path) {
            Ok(file) => Some(BufWriter::new(file)),
            Err(error) => {
                eprintln!(
                    "[geom-sidecar] 无法创建网格输出 {}：{error}",
                    path.display()
                );
                return ExitCode::from(2);
            }
        },
        None => None,
    };

    let stdout = io::stdout();
    let stderr = io::stderr();
    let mut out = BufWriter::new(stdout.lock());
    let mut err = BufWriter::new(stderr.lock());

    let stats = match process(reader, &mut out, &mut err, &mut mesh_out, &options) {
        Ok(stats) => stats,
        Err(error) => {
            let _ = writeln!(err, "[geom-sidecar] IO 错误：{error}");
            let _ = err.flush();
            return ExitCode::from(2);
        }
    };

    if options.stats {
        let elapsed_ms = u64::try_from(started.elapsed().as_millis()).unwrap_or(u64::MAX);
        let peak_memory = peak_memory_mb();
        if let Ok(text) = serde_json::to_string(&stats.to_json(elapsed_ms, peak_memory)) {
            let _ = writeln!(err, "{text}");
        }
    }
    if let Err(error) = out.flush() {
        let _ = writeln!(err, "[geom-sidecar] 刷新 stdout 失败：{error}");
        let _ = err.flush();
        return ExitCode::from(2);
    }
    if let Some(mesh_out) = mesh_out.as_mut() {
        if let Err(error) = mesh_out.flush() {
            let _ = writeln!(err, "[geom-sidecar] 刷新网格输出失败：{error}");
            let _ = err.flush();
            return ExitCode::from(2);
        }
    }
    if let Err(error) = err.flush() {
        eprintln!("[geom-sidecar] 刷新 stderr 失败：{error}");
        return ExitCode::from(2);
    }

    if stats.failed_lines == 0 {
        ExitCode::SUCCESS
    } else {
        ExitCode::from(1)
    }
}

fn process<R, W, E>(
    mut reader: R,
    out: &mut W,
    err: &mut E,
    mesh_out: &mut Option<BufWriter<File>>,
    options: &Options,
) -> io::Result<Stats>
where
    R: BufRead,
    W: Write,
    E: Write,
{
    let mut stats = Stats::default();
    let mut line = String::new();
    let mut line_number: u64 = 0;

    loop {
        line.clear();
        let read = reader.read_line(&mut line)?;
        if read == 0 {
            break;
        }
        line_number += 1;
        stats.lines += 1;
        stats.input_bytes += read as u64;

        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }

        let value: Value = match serde_json::from_str(trimmed) {
            Ok(value) => value,
            Err(error) => {
                report_json_error(err, line_number, &error)?;
                stats.failed_lines += 1;
                if options.fail_fast {
                    break;
                }
                continue;
            }
        };

        let kind = value.get("kind").and_then(Value::as_str);
        if kind != Some("brep") {
            stats.skipped_lines += 1;
            continue;
        }

        let imported = match import_value(&value) {
            Ok(imported) => imported,
            Err(error) => {
                writeln!(err, "[geom-sidecar] 第 {line_number} 行: {error}")?;
                stats.failed_lines += 1;
                if options.fail_fast {
                    break;
                }
                continue;
            }
        };

        for warning in &imported.warnings {
            writeln!(err, "[geom-sidecar] 第 {line_number} 行警告：{warning}")?;
        }
        stats.warnings += imported.warnings.len() as u64;

        if let Err(errors) = imported.brep.validate() {
            writeln!(err, "[geom-sidecar] 第 {line_number} 行: 几何校验失败")?;
            for error in errors.as_slice() {
                writeln!(err, "  - {error}")?;
            }
            stats.failed_lines += 1;
            if options.fail_fast {
                break;
            }
            continue;
        }

        let counts = imported.brep.counts();
        stats.faces += counts.faces as u64;
        stats.loops += counts.loops as u64;
        stats.trims += counts.trims as u64;
        stats.surfaces += counts.surfaces as u64;
        stats.curves += counts.curves as u64;
        stats.edges += counts.edges as u64;
        stats.vertices += counts.vertices as u64;

        if options.tessellate {
            let tessellation = tessellate(&imported.brep, options.tessellation_options());
            for warning in &tessellation.warnings {
                writeln!(
                    err,
                    "[geom-sidecar] 第 {line_number} 行三角化警告：{warning}"
                )?;
            }
            let elapsed_ms =
                u64::try_from(tessellation.stats.elapsed.as_millis()).unwrap_or(u64::MAX);
            let mesh_line = MeshLine {
                format: MESH_FORMAT,
                version: VERSION,
                positions: &tessellation.mesh.positions,
                normals: &tessellation.mesh.normals,
                indices: &tessellation.mesh.indices,
                triangle_count: tessellation.mesh.triangle_count(),
                stats: MeshLineStats {
                    faces: tessellation.stats.faces,
                    skipped_faces: tessellation.stats.skipped_faces,
                    refinement_level: tessellation.stats.refinement_level,
                    welded_vertices: tessellation.stats.welded_vertices,
                    elapsed_ms,
                },
            };
            let text = match serde_json::to_string(&mesh_line) {
                Ok(text) => text,
                Err(error) => {
                    writeln!(
                        err,
                        "[geom-sidecar] 第 {line_number} 行: 网格序列化失败：{error}"
                    )?;
                    stats.failed_lines += 1;
                    if options.fail_fast {
                        break;
                    }
                    continue;
                }
            };
            let writer: &mut dyn Write = match mesh_out {
                Some(writer) => writer,
                None => out,
            };
            writer.write_all(text.as_bytes())?;
            writer.write_all(b"\n")?;
            stats.output_bytes += text.len() as u64 + 1;
            stats.breps += 1;
            stats.tessellated_breps += 1;
            stats.skipped_faces += tessellation.stats.skipped_faces as u64;
            stats.triangles += tessellation.mesh.triangle_count() as u64;
            stats.mesh_vertices += tessellation.mesh.vertex_count() as u64;
            stats.tessellation_ms += elapsed_ms;
            continue;
        }

        let document = BrepDocument::new(imported.brep);
        let text = match document.to_json_string() {
            Ok(text) => text,
            Err(error) => {
                writeln!(
                    err,
                    "[geom-sidecar] 第 {line_number} 行: 序列化失败：{error}"
                )?;
                stats.failed_lines += 1;
                if options.fail_fast {
                    break;
                }
                continue;
            }
        };

        out.write_all(text.as_bytes())?;
        out.write_all(b"\n")?;
        stats.output_bytes += text.len() as u64 + 1;
        stats.breps += 1;
    }

    Ok(stats)
}

fn report_json_error(
    err: &mut impl Write,
    line_number: u64,
    error: &serde_json::Error,
) -> io::Result<()> {
    writeln!(
        err,
        "[geom-sidecar] 第 {line_number} 行: JSON 解析失败：{error}"
    )
}

/// 读取 `/proc/self/status` 的 VmHWM（峰值 RSS），单位 MB；非 Linux 返回 None。
fn peak_memory_mb() -> Option<f64> {
    let text = std::fs::read_to_string("/proc/self/status").ok()?;
    for line in text.lines() {
        if let Some(rest) = line.strip_prefix("VmHWM:") {
            let value = rest.trim().trim_end_matches("kB").trim();
            let kb: f64 = value.parse().ok()?;
            return Some(kb / 1024.0);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    fn strings(values: &[&str]) -> Vec<String> {
        values.iter().map(|value| value.to_string()).collect()
    }

    #[test]
    fn parses_default_options() {
        assert_eq!(
            parse_args(Vec::new()).unwrap(),
            ParsedArgs::Run(Options::default())
        );
    }

    #[test]
    fn parses_input_stats_and_fail_fast() {
        let parsed = parse_args(strings(&[
            "--input",
            "/tmp/brep.ndjson",
            "--stats",
            "--fail-fast",
        ]))
        .unwrap();
        assert_eq!(
            parsed,
            ParsedArgs::Run(Options {
                input: Some(PathBuf::from("/tmp/brep.ndjson")),
                stats: true,
                fail_fast: true,
                ..Options::default()
            })
        );
    }

    #[test]
    fn parses_equals_form() {
        let parsed = parse_args(strings(&["--input=/tmp/a.ndjson"])).unwrap();
        assert_eq!(
            parsed,
            ParsedArgs::Run(Options {
                input: Some(PathBuf::from("/tmp/a.ndjson")),
                ..Options::default()
            })
        );
    }

    #[test]
    fn parses_tessellation_options() {
        let parsed = parse_args(strings(&[
            "--tessellate",
            "--deflection",
            "0.5",
            "--angle=0.2",
            "--max-triangles",
            "1000",
            "--weld-tolerance=1e-4",
        ]))
        .unwrap();
        assert_eq!(
            parsed,
            ParsedArgs::Run(Options {
                tessellate: true,
                deflection: Some(0.5),
                angle: Some(0.2),
                max_triangles: Some(1000),
                weld_tolerance: Some(1e-4),
                ..Options::default()
            })
        );
    }

    #[test]
    fn tessellation_params_require_tessellate() {
        assert!(parse_args(strings(&["--deflection", "0.1"])).is_err());
    }

    #[test]
    fn rejects_non_positive_tessellation_values() {
        assert!(parse_args(strings(&["--tessellate", "--deflection", "0"])).is_err());
        assert!(parse_args(strings(&["--tessellate", "--angle", "-1"])).is_err());
        assert!(parse_args(strings(&["--tessellate", "--max-triangles", "0"])).is_err());
    }

    #[test]
    fn parses_help_and_version() {
        assert_eq!(parse_args(strings(&["--help"])).unwrap(), ParsedArgs::Help);
        assert_eq!(parse_args(strings(&["-V"])).unwrap(), ParsedArgs::Version);
    }

    #[test]
    fn rejects_unknown_and_missing_input() {
        assert!(parse_args(strings(&["--nope"])).is_err());
        assert!(parse_args(strings(&["--input"])).is_err());
        assert!(parse_args(strings(&["positional"])).is_err());
        assert!(parse_args(strings(&["--input="])).is_err());
    }

    #[test]
    fn process_skips_non_brep_lines() {
        let input = "{\"type\":\"done\"}\n\n";
        let mut out = Vec::new();
        let mut err = Vec::new();
        let mut mesh_out = None;
        let stats = process(
            input.as_bytes(),
            &mut out,
            &mut err,
            &mut mesh_out,
            &Options::default(),
        )
        .unwrap();
        assert_eq!(stats.lines, 2);
        assert_eq!(stats.skipped_lines, 1);
        assert_eq!(stats.breps, 0);
        assert_eq!(out.len(), 0);
        assert!(err.is_empty());
    }
}
