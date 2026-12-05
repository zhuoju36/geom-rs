//! `geom-sidecar` M0 原型：3dm Brep NDJSON → 中性 `bio-geom` v1 JSON。
//!
//! 设计目标：验证“解析 → 校验 → 归一化序列化”闭环与错误路径，不做任何几何
//! 求值/三角化/3dm 二进制 IO。协议与统计字段见 crate README。

use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use geom_core::io::three_dm::import_value;
use geom_core::{BrepDocument, FORMAT, VERSION};
use serde_json::{json, Value};

const USAGE: &str = "\
geom-sidecar — 3dm Brep 中性 JSON 规范化（M0）

用法：
  geom-sidecar [--input <path>] [--stats] [--fail-fast]
  <3dm-sidecar 输出> | geom-sidecar --stats > brep.geom.json

参数：
  --input <path>  输入 NDJSON 文件（默认 stdin）
  --stats         结束时向 stderr 输出一行统计 JSON
  --fail-fast     第一条坏行立即退出（默认继续处理下一行）
  -h, --help      显示帮助
  -V, --version   显示版本

退出码：0 成功；1 存在解析/校验失败的行；2 参数或 IO 错误。
";

/// 解析后的命令行选项。
#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct Options {
    input: Option<PathBuf>,
    stats: bool,
    fail_fast: bool,
}

/// 参数解析结果。
#[derive(Clone, Debug, PartialEq, Eq)]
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
    Ok(ParsedArgs::Run(options))
}

/// 运行统计。
#[derive(Clone, Debug, Default, PartialEq, Eq)]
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
}

impl Stats {
    fn to_json(&self, elapsed_ms: u64) -> Value {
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
            "elapsedMs": elapsed_ms,
        })
    }
}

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

    let stdout = io::stdout();
    let stderr = io::stderr();
    let mut out = BufWriter::new(stdout.lock());
    let mut err = BufWriter::new(stderr.lock());

    let stats = match process(reader, &mut out, &mut err, &options) {
        Ok(stats) => stats,
        Err(error) => {
            let _ = writeln!(err, "[geom-sidecar] IO 错误：{error}");
            let _ = err.flush();
            return ExitCode::from(2);
        }
    };

    if options.stats {
        let elapsed_ms = u64::try_from(started.elapsed().as_millis()).unwrap_or(u64::MAX);
        // 统计本身失败（理论上不会）时忽略，避免覆盖真正的处理结果。
        if let Ok(text) = serde_json::to_string(&stats.to_json(elapsed_ms)) {
            let _ = writeln!(err, "{text}");
        }
    }
    if let Err(error) = out.flush() {
        let _ = writeln!(err, "[geom-sidecar] 刷新 stdout 失败：{error}");
        let _ = err.flush();
        return ExitCode::from(2);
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

fn process<R, W, E>(mut reader: R, out: &mut W, err: &mut E, options: &Options) -> io::Result<Stats>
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
        let counts = document.brep().counts();
        stats.faces += counts.faces as u64;
        stats.loops += counts.loops as u64;
        stats.trims += counts.trims as u64;
        stats.surfaces += counts.surfaces as u64;
        stats.curves += counts.curves as u64;
        stats.edges += counts.edges as u64;
        stats.vertices += counts.vertices as u64;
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
                stats: false,
                fail_fast: false,
            })
        );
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
        let stats = process(input.as_bytes(), &mut out, &mut err, &Options::default()).unwrap();
        assert_eq!(stats.lines, 2);
        assert_eq!(stats.skipped_lines, 1);
        assert_eq!(stats.breps, 0);
        assert_eq!(out.len(), 0);
        assert!(err.is_empty());
    }
}
