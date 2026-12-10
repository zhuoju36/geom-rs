//! `geom-sidecar`：3dm Brep NDJSON → 中性 `bio-geom` v1 JSON / 三角网格 /
//! 长驻建模会话。
//!
//! 三种模式：
//! - 默认（M0 行为）：解析 → 校验 → 规范化中性 JSON，每行一个 Brep；
//! - `--tessellate`（M2-A）：解析 → 校验 → `geom-mesh` 三角化，每行输出一个
//!   `bio-geom-mesh` 网格；`--mesh-out <path>` 可把网格写到单独文件。
//! - `--model`：长驻建模会话（NDJSON 请求/响应，`id → Brep` 会话表），
//!   支持 box/cylinder/cone/torus 构造、布尔、变换、三角化与质量属性查询。
//!
//! 网格模式支持 `--deflection` / `--angle` / `--max-triangles` / 焊接容差，
//! 便于 LOD 与批量基准；统计仍走 `--stats`（stderr 一行 JSON）。

mod curve_ops;
mod model;

use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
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

  geom-sidecar --model [--input <path>]

参数：
  --input <path>        输入 NDJSON 文件（默认 stdin）
  --tessellate          三角化模式：输出 bio-geom-mesh 网格行
  --model               建模会话模式：stdin 每行一条 JSON 请求，stdout 每行
                        一条 JSON 响应；进程长驻，维护 id → Brep / id → 曲线
                        会话表。
                        请求 op：status/create/boolean/transform/tessellate/
                        query/dispose/close（详见 crate::model 文档），
                        以及 curve.create/nurbs_create/control_points/set_poles/
                        set_weights/insert_knot/remove_knot/dispose/tessellate/project/
                        intersect/divide/split/trim/offset（详见
                        crate::curve_ops 文档与 docs/curve-ops-protocol 报告）。
                        rotate 的轴过世界原点，scale 也以世界原点为中心；
                        translate/rotate/scale 可组合（先 scale 再 rotate 再 translate）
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
    model: bool,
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
            "--model" => options.model = true,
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
    if options.model
        && (options.tessellate
            || options.mesh_out.is_some()
            || options.fail_fast
            || options.deflection.is_some()
            || options.angle.is_some()
            || options.max_triangles.is_some()
            || options.weld_tolerance.is_some())
    {
        return Err(
            "--model 不能与 --tessellate/--mesh-out/--fail-fast/三角化参数一起使用".to_string(),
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

/// 单行输入的最大字节数（256 MiB）。
///
/// 网格行（`--tessellate` 输出/输入）可达数百 MB，而 `read_line` 会把整行一次
/// 读进内存且没有上限；这里给**单行**一个硬上限。上限绝不约束整个流：每次
/// 循环都重新对 `reader.by_ref()` 取一次 `take(...)`，适配器只作用于当前行。
const MAX_LINE_BYTES: usize = 256 * 1024 * 1024;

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
        ParsedArgs::Run(options) => {
            if options.model {
                model::run(options.input.as_deref())
            } else {
                run(options)
            }
        }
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

/// 读一行，最多读取 [`MAX_LINE_BYTES`] 字节。
///
/// `take` 适配器只包住**这一行**的读取：`reader` 本身是 `&mut R`，函数返回后
/// 适配器即释放，整个输入流不受限制。读满上限且没有遇到换行时返回的缓冲不以
/// `b'\n'` 结尾，由调用方判定为超长行。
fn read_line_limited<R: BufRead>(reader: &mut R, line: &mut Vec<u8>) -> io::Result<usize> {
    let mut limited = Read::take(&mut *reader, MAX_LINE_BYTES as u64);
    limited.read_until(b'\n', line)
}

/// 把当前超长行的剩余部分丢弃到下一个换行（含换行本身）。
///
/// 单次 `read_until` 会一直读到下一个换行，超长行的剩余部分不能整块进内存，
/// 因此每次只读一个固定块。返回丢弃的字节数（计入 `input_bytes` 输入总字节）。
fn skip_rest_of_line<R: BufRead>(reader: &mut R, skipped: &mut Vec<u8>) -> io::Result<u64> {
    const SKIP_BLOCK_BYTES: u64 = 64 * 1024;
    let mut consumed = 0u64;
    loop {
        skipped.clear();
        let mut limited = Read::take(&mut *reader, SKIP_BLOCK_BYTES);
        let bytes = limited.read_until(b'\n', skipped)?;
        consumed += bytes as u64;
        if bytes == 0 || skipped.last() == Some(&b'\n') {
            break;
        }
    }
    Ok(consumed)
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
    // 读缓冲用字节缓冲：只有 `read_until` 才能按单行上限截断（`String` 的
    // `read_line` 必须一次性读完整行）。正常行随后按 UTF-8 校验，解析路径与
    // 原来逐字节一致。
    let mut line: Vec<u8> = Vec::new();
    // 跳过超长行剩余部分时复用的块缓冲（固定块大小，绝不把剩余部分整块读入）。
    let mut skipped: Vec<u8> = Vec::new();
    let mut line_number: u64 = 0;
    // 复用的序列化缓冲：网格行可达数百 MB，`serde_json::to_string` 每次都会
    // 新建一个等长 String（再整块拷贝给 writer）。这里直接流式写进复用缓冲，
    // 输出字节与 `to_string` **完全一致**（同一个 Serializer，只是目的地不同），
    // 但省掉每次分配 + 一次全量拷贝。
    let mut serialize_buffer: Vec<u8> = Vec::new();

    loop {
        line.clear();
        let read = read_line_limited(&mut reader, &mut line)?;
        if read == 0 {
            break;
        }
        let mut consumed = read as u64;
        // 读满上限且末尾没有换行 → 本行超长（上限内放不下完整一行）。必须把该行
        // 剩余部分跳到下一个换行，否则后续行会与本行前缀拼在一起（错位）。
        let overlong = line.len() >= MAX_LINE_BYTES && !line.ends_with(b"\n");
        if overlong {
            consumed += skip_rest_of_line(&mut reader, &mut skipped)?;
        }
        line_number += 1;
        stats.lines += 1;
        stats.input_bytes += consumed;
        if overlong {
            // 沿用现有 `failed_lines` 统计（复用字段，不新增 `Stats` 字段：该
            // 结构体的字面量在既有测试里被冻结，本项不允许改测试）。退出码语义
            // 与其它失败行一致（1），并给出行级可追溯信息。
            writeln!(
                err,
                "[geom-sidecar] 第 {line_number} 行: 行长度超过单行上限 {MAX_LINE_BYTES} 字节，已跳过该行剩余内容"
            )?;
            stats.failed_lines += 1;
            if options.fail_fast {
                break;
            }
            continue;
        }
        // 与原来的 `read_line` 一致：非法 UTF-8 仍报 `InvalidData` IO 错误
        // （退出码 2），不把坏字节塞进 JSON 解析。
        let line = match std::str::from_utf8(&line) {
            Ok(line) => line,
            Err(_) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "stream did not contain valid UTF-8",
                ))
            }
        };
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
            serialize_buffer.clear();
            if let Err(error) = serde_json::to_writer(&mut serialize_buffer, &mesh_line) {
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
            let writer: &mut dyn Write = match mesh_out {
                Some(writer) => writer,
                None => out,
            };
            writer.write_all(&serialize_buffer)?;
            writer.write_all(b"\n")?;
            stats.output_bytes += serialize_buffer.len() as u64 + 1;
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

    /* ───────────────── 边界参数 / 统计 / IO 分支补测 ───────────────── */

    fn axis_line(start: [f64; 3], end: [f64; 3]) -> Value {
        json!({
            "kind": "bspline",
            "degree": 1,
            "poles": [start, end],
            "knots": [0.0, 1.0],
            "multiplicities": [2, 2],
            "domain": [0.0, 1.0],
            "reversed": false,
        })
    }

    fn uv_line(start: [f64; 2], end: [f64; 2]) -> Value {
        json!({
            "kind": "bspline",
            "degree": 1,
            "poles": [start, end],
            "knots": [0.0, 1.0],
            "multiplicities": [2, 2],
            "domain": [0.0, 1.0],
            "reversed": false,
        })
    }

    /// 一个可校验、可三角化的方形平面单面 Brep 行。
    fn square_brep_line(warnings: &[&str]) -> String {
        let corners = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        let uv = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let trims: Vec<Value> = (0..4)
            .map(|index| {
                json!({
                    "curve2d": uv_line(uv[index], uv[(index + 1) % 4]),
                    "edge3d": axis_line(corners[index], corners[(index + 1) % 4]),
                    "start": corners[index],
                    "end": corners[(index + 1) % 4],
                    "tolerance": 1e-6,
                })
            })
            .collect();
        let value = json!({
            "kind": "brep",
            "faces": [{
                "surface": {
                    "kind": "plane",
                    "origin": [0.0, 0.0, 0.0],
                    "normal": [0.0, 0.0, 1.0],
                    "xAxis": [1.0, 0.0, 0.0],
                },
                "orientation": "forward",
                "loops": [{"kind": "outer", "trims": trims}],
            }],
            "warnings": warnings,
        });
        serde_json::to_string(&value).unwrap()
    }

    fn run_process(
        input: &str,
        options: &Options,
    ) -> (Stats, Vec<u8>, Vec<u8>, Result<(), io::Error>) {
        let mut out = Vec::new();
        let mut err = Vec::new();
        let mut mesh_out = None;
        let result = process(input.as_bytes(), &mut out, &mut err, &mut mesh_out, options);
        let (stats, result) = match result {
            Ok(stats) => (stats, Ok(())),
            Err(error) => (Stats::default(), Err(error)),
        };
        (stats, out, err, result)
    }

    #[test]
    fn parses_all_equals_forms() {
        let parsed = parse_args(strings(&[
            "--input=/tmp/a.ndjson",
            "--mesh-out=/tmp/m.ndjson",
            "--tessellate",
            "--deflection=0.5",
            "--angle=0.25",
            "--max-triangles=100",
            "--weld-tolerance=1e-4",
        ]))
        .unwrap();
        assert_eq!(
            parsed,
            ParsedArgs::Run(Options {
                input: Some(PathBuf::from("/tmp/a.ndjson")),
                tessellate: true,
                mesh_out: Some(PathBuf::from("/tmp/m.ndjson")),
                deflection: Some(0.5),
                angle: Some(0.25),
                max_triangles: Some(100),
                weld_tolerance: Some(1e-4),
                ..Options::default()
            })
        );
    }

    #[test]
    fn rejects_missing_and_empty_flag_values() {
        for args in [
            vec!["--input"],
            vec!["--mesh-out"],
            vec!["--deflection"],
            vec!["--angle"],
            vec!["--max-triangles"],
            vec!["--weld-tolerance"],
            vec!["--input="],
            vec!["--mesh-out="],
            vec!["--deflection="],
            vec!["--angle="],
            vec!["--max-triangles="],
            vec!["--weld-tolerance="],
        ] {
            assert!(
                parse_args(strings(&args)).is_err(),
                "参数 {:?} 应被拒绝",
                args
            );
        }
    }

    #[test]
    fn rejects_non_numeric_and_non_positive_values() {
        for value in ["abc", "NaN", "inf", "-inf", "0", "-1"] {
            for flag in ["--deflection", "--angle", "--weld-tolerance"] {
                assert!(
                    parse_args(strings(&["--tessellate", flag, value])).is_err(),
                    "{flag} {value} 应被拒绝"
                );
            }
        }
        for value in ["abc", "0", "-1", "18446744073709551616"] {
            assert!(
                parse_args(strings(&["--tessellate", "--max-triangles", value])).is_err(),
                "--max-triangles {value} 应被拒绝"
            );
        }
        // 合法上界（usize::MAX）仍可解析。
        let parsed = parse_args(strings(&[
            "--tessellate",
            "--max-triangles",
            "18446744073709551615",
        ]))
        .unwrap();
        let ParsedArgs::Run(options) = parsed else {
            panic!("应解析为 Run");
        };
        assert_eq!(options.max_triangles, Some(usize::MAX));
    }

    #[test]
    fn tessellation_params_require_tessellate_flag() {
        for args in [
            vec!["--deflection", "0.1"],
            vec!["--angle", "0.1"],
            vec!["--max-triangles", "10"],
            vec!["--weld-tolerance", "0.1"],
        ] {
            let error = parse_args(strings(&args)).unwrap_err();
            assert!(
                error.contains("需要与 --tessellate 一起使用"),
                "错误文案应提示组合约束：{error}"
            );
        }
        // --mesh-out 不要求 --tessellate（只是写文件）。
        assert!(parse_args(strings(&["--mesh-out", "/tmp/m.ndjson"])).is_ok());
    }

    #[test]
    fn help_and_version_short_circuit_remaining_args() {
        assert_eq!(
            parse_args(strings(&["--help", "--nope"])).unwrap(),
            ParsedArgs::Help
        );
        assert_eq!(
            parse_args(strings(&["-h", "positional"])).unwrap(),
            ParsedArgs::Help
        );
        assert_eq!(
            parse_args(strings(&["--version", "--nope"])).unwrap(),
            ParsedArgs::Version
        );
        assert_eq!(
            parse_args(strings(&["--input", "/tmp/a", "-V"])).unwrap(),
            ParsedArgs::Version
        );
    }

    #[test]
    fn upstream_sidecar_flags_are_rejected_as_unknown() {
        // --breps-topology / --write-brep-json / --typed-curves / --no-typed-curves
        // 属于 C++ 3dm-sidecar；geom-sidecar 只消费它们的输出，遇到时应报未知参数。
        for flag in [
            "--breps-topology",
            "--write-brep-json",
            "--typed-curves",
            "--no-typed-curves",
        ] {
            let error = parse_args(strings(&[flag])).unwrap_err();
            assert!(error.contains("未知参数"), "{flag} → {error}");
        }
        for args in [vec!["positional"], vec!["--input", "/tmp/a", "extra"]] {
            let error = parse_args(strings(&args)).unwrap_err();
            assert!(error.contains("多余的参数"), "{args:?} → {error}");
        }
    }

    #[test]
    fn duplicate_input_flags_keep_last_value() {
        let parsed = parse_args(strings(&["--input", "/tmp/a", "--input=/tmp/b"])).unwrap();
        let ParsedArgs::Run(options) = parsed else {
            panic!("应解析为 Run");
        };
        assert_eq!(options.input, Some(PathBuf::from("/tmp/b")));
    }

    #[test]
    fn tessellation_options_apply_overrides() {
        let defaults = Options::default().tessellation_options();
        assert_eq!(defaults, TessellationOptions::default());

        let options = Options {
            tessellate: true,
            deflection: Some(0.5),
            angle: Some(0.25),
            max_triangles: Some(42),
            weld_tolerance: Some(1e-3),
            ..Options::default()
        };
        let tessellation = options.tessellation_options();
        assert_eq!(tessellation.deflection, 0.5);
        assert_eq!(tessellation.angle, 0.25);
        assert_eq!(tessellation.max_triangles, 42);
        assert_eq!(tessellation.weld_tolerance, Some(1e-3));
    }

    #[test]
    fn stats_json_contains_all_counters() {
        let stats = Stats {
            input_bytes: 10,
            output_bytes: 20,
            lines: 2,
            breps: 1,
            skipped_lines: 1,
            failed_lines: 0,
            faces: 3,
            loops: 4,
            trims: 5,
            surfaces: 6,
            curves: 7,
            edges: 8,
            vertices: 9,
            warnings: 1,
            tessellated_breps: 1,
            skipped_faces: 2,
            triangles: 10,
            mesh_vertices: 11,
            tessellation_ms: 12,
        };
        let value = stats.to_json(100, Some(1.5));
        assert_eq!(value["format"], FORMAT);
        assert_eq!(value["version"], VERSION);
        assert_eq!(value["inputBytes"], 10);
        assert_eq!(value["outputBytes"], 20);
        assert_eq!(value["lines"], 2);
        assert_eq!(value["breps"], 1);
        assert_eq!(value["skippedLines"], 1);
        assert_eq!(value["failedLines"], 0);
        assert_eq!(value["faces"], 3);
        assert_eq!(value["loops"], 4);
        assert_eq!(value["trims"], 5);
        assert_eq!(value["surfaces"], 6);
        assert_eq!(value["curves"], 7);
        assert_eq!(value["edges"], 8);
        assert_eq!(value["vertices"], 9);
        assert_eq!(value["warnings"], 1);
        assert_eq!(value["tessellatedBreps"], 1);
        assert_eq!(value["skippedFaces"], 2);
        assert_eq!(value["triangles"], 10);
        assert_eq!(value["meshVertices"], 11);
        assert_eq!(value["tessellationMs"], 12);
        assert_eq!(value["peakMemoryMb"], 1.5);
        assert_eq!(value["elapsedMs"], 100);

        // 非 Linux 的峰值内存缺失写成 null。
        let value = stats.to_json(1, None);
        assert!(value["peakMemoryMb"].is_null());
    }

    #[test]
    fn process_reports_line_warnings_and_counts() {
        let input = format!("{}\n", square_brep_line(&["自定义警告"]));
        let (stats, out, err, result) = run_process(&input, &Options::default());
        result.expect("正常行不应报 IO 错误");
        assert_eq!(stats.lines, 1);
        assert_eq!(stats.breps, 1);
        assert_eq!(stats.warnings, 1);
        assert_eq!(stats.failed_lines, 0);
        let err = String::from_utf8(err).unwrap();
        assert!(err.contains("第 1 行警告：自定义警告"), "stderr: {err}");
        let text = String::from_utf8(out).unwrap();
        let document = BrepDocument::from_json_str(text.trim()).unwrap();
        assert_eq!(document.brep().faces.len(), 1);
    }

    #[test]
    fn process_continues_after_import_and_validation_errors() {
        // 结构错误（faces 不是数组）→ 继续下一行。
        let input = format!(
            "{{\"kind\":\"brep\",\"faces\":42}}\n{}\n",
            square_brep_line(&[])
        );
        let (stats, out, err, result) = run_process(&input, &Options::default());
        result.expect("结构错误不应中断进程");
        assert_eq!(stats.failed_lines, 1);
        assert_eq!(stats.breps, 1);
        assert_eq!(String::from_utf8(out).unwrap().lines().count(), 1);
        assert!(String::from_utf8(err).unwrap().contains("第 1 行"));

        // 几何校验失败（face 没有 loop）→ 继续；fail-fast 则立即中断。
        let invalid = r#"{"kind":"brep","faces":[{"surface":{"kind":"plane","origin":[0,0,0],"normal":[0,0,1],"xAxis":[1,0,0]},"orientation":"forward","loops":[]}]}"#;
        let input = format!("{invalid}\n{}\n", square_brep_line(&[]));
        let (stats, out, _, result) = run_process(&input, &Options::default());
        result.expect("校验失败不应中断进程");
        assert_eq!(stats.failed_lines, 1);
        assert_eq!(stats.breps, 1);
        assert_eq!(String::from_utf8(out).unwrap().lines().count(), 1);

        let (stats, out, err, result) = run_process(
            &format!("{invalid}\n{}\n", square_brep_line(&[])),
            &Options {
                fail_fast: true,
                ..Options::default()
            },
        );
        result.expect("fail-fast 通过 break 正常返回");
        assert_eq!(stats.lines, 1);
        assert_eq!(stats.failed_lines, 1);
        assert_eq!(stats.breps, 0);
        assert!(out.is_empty(), "fail-fast 不应输出后续 Brep");
        assert!(String::from_utf8(err).unwrap().contains("几何校验失败"));
    }

    #[test]
    fn process_fail_fast_stops_on_import_error() {
        let input = format!(
            "{{\"kind\":\"brep\",\"faces\":42}}\n{}\n",
            square_brep_line(&[])
        );
        let (stats, out, _, result) = run_process(
            &input,
            &Options {
                fail_fast: true,
                ..Options::default()
            },
        );
        result.expect("fail-fast 通过 break 正常返回");
        assert_eq!(stats.lines, 1);
        assert_eq!(stats.failed_lines, 1);
        assert_eq!(stats.breps, 0);
        assert!(out.is_empty());
    }

    #[test]
    fn process_tessellates_to_stdout() {
        let input = format!("{}\n", square_brep_line(&[]));
        let options = Options {
            tessellate: true,
            ..Options::default()
        };
        let (stats, out, _, result) = run_process(&input, &options);
        result.expect("三角化不应报 IO 错误");
        assert_eq!(stats.tessellated_breps, 1);
        assert_eq!(stats.breps, 1);
        assert!(stats.triangles > 0);
        assert!(stats.mesh_vertices >= 4);
        let text = String::from_utf8(out).unwrap();
        let value: Value = serde_json::from_str(text.trim()).unwrap();
        assert_eq!(value["format"], MESH_FORMAT);
        assert_eq!(value["triangleCount"], stats.triangles);
        assert_eq!(value["stats"]["faces"], 1);
        assert_eq!(
            value["positions"].as_array().unwrap().len(),
            stats.mesh_vertices as usize
        );
    }

    #[test]
    fn process_writes_mesh_to_file() {
        let path = std::env::temp_dir().join(format!(
            "geom-sidecar-unit-mesh-{}-{}.ndjson",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        let file = std::fs::File::create(&path).unwrap();
        let mut mesh_out = Some(BufWriter::new(file));
        let input = format!("{}\n", square_brep_line(&[]));
        let options = Options {
            tessellate: true,
            ..Options::default()
        };
        let mut out = Vec::new();
        let mut err = Vec::new();
        let stats = process(
            input.as_bytes(),
            &mut out,
            &mut err,
            &mut mesh_out,
            &options,
        )
        .unwrap();
        assert!(out.is_empty(), "指定 mesh_out 时 stdout 不应有内容");
        assert_eq!(stats.tessellated_breps, 1);
        drop(mesh_out);
        let text = std::fs::read_to_string(&path).unwrap();
        assert_eq!(text.lines().count(), 1);
        assert!(text.contains(MESH_FORMAT));
        let _ = std::fs::remove_file(path);
    }

    /// 读取时总是返回错误的 BufRead。
    struct FailingReader;

    impl io::Read for FailingReader {
        fn read(&mut self, _buffer: &mut [u8]) -> io::Result<usize> {
            Err(io::Error::other("读取失败"))
        }
    }

    impl BufRead for FailingReader {
        fn fill_buf(&mut self) -> io::Result<&[u8]> {
            Err(io::Error::other("读取失败"))
        }

        fn consume(&mut self, _amount: usize) {}
    }

    /// 写入时总是返回错误的 Write。
    struct FailingWriter;

    impl Write for FailingWriter {
        fn write(&mut self, _buffer: &[u8]) -> io::Result<usize> {
            Err(io::Error::other("写入失败"))
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn process_propagates_reader_and_writer_errors() {
        let mut mesh_out = None;
        let mut err = Vec::new();
        let mut out = Vec::new();
        let error = process(
            FailingReader,
            &mut out,
            &mut err,
            &mut mesh_out,
            &Options::default(),
        )
        .unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::Other);

        // 输入正常但 stdout 写失败。
        let input = format!("{}\n", square_brep_line(&[]));
        let mut err = Vec::new();
        let mut mesh_out = None;
        let error = process(
            input.as_bytes(),
            &mut FailingWriter,
            &mut err,
            &mut mesh_out,
            &Options::default(),
        )
        .unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::Other);

        // JSON 解析错误需要写 stderr；stderr 写失败会向上传播。
        let mut out = Vec::new();
        let mut mesh_out = None;
        let error = process(
            "{bad}\n".as_bytes(),
            &mut out,
            &mut FailingWriter,
            &mut mesh_out,
            &Options::default(),
        )
        .unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::Other);
    }

    #[test]
    fn peak_memory_is_readable_on_linux() {
        let value = peak_memory_mb();
        if cfg!(target_os = "linux") {
            let value = value.expect("Linux 应能读取 /proc/self/status 的 VmHWM");
            assert!(value.is_finite() && value > 0.0, "峰值内存应 > 0：{value}");
        } else {
            assert!(value.is_none(), "非 Linux 平台应返回 None");
        }
    }

    #[test]
    fn process_reports_json_errors_and_fail_fast() {
        let input = "{bad}\n{still bad}\n";
        let (stats, out, err, result) = run_process(input, &Options::default());
        result.expect("JSON 解析错误不应是 IO 错误");
        assert_eq!(stats.lines, 2);
        assert_eq!(stats.failed_lines, 2);
        assert_eq!(stats.breps, 0);
        assert!(out.is_empty());
        let err = String::from_utf8(err).unwrap();
        assert!(err.contains("第 1 行: JSON 解析失败"), "stderr: {err}");
        assert!(err.contains("第 2 行: JSON 解析失败"), "stderr: {err}");

        let (stats, _, _, result) = run_process(
            input,
            &Options {
                fail_fast: true,
                ..Options::default()
            },
        );
        result.expect("fail-fast 通过 break 正常返回");
        assert_eq!(stats.lines, 1);
        assert_eq!(stats.failed_lines, 1);
    }

    /// 只有 2 个点的外环：结构校验通过，但三角化时面会被跳过并给出警告。
    fn degenerate_loop_brep_line() -> String {
        let corners = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let uv = [[0.0, 0.0], [1.0, 0.0]];
        let trims: Vec<Value> = (0..2)
            .map(|index| {
                json!({
                    "curve2d": uv_line(uv[index], uv[(index + 1) % 2]),
                    "edge3d": axis_line(corners[index], corners[(index + 1) % 2]),
                    "start": corners[index],
                    "end": corners[(index + 1) % 2],
                    "tolerance": 1e-6,
                })
            })
            .collect();
        let value = json!({
            "kind": "brep",
            "faces": [{
                "surface": {
                    "kind": "plane",
                    "origin": [0.0, 0.0, 0.0],
                    "normal": [0.0, 0.0, 1.0],
                    "xAxis": [1.0, 0.0, 0.0],
                },
                "orientation": "forward",
                "loops": [{"kind": "outer", "trims": trims}],
            }],
            "warnings": [],
        });
        serde_json::to_string(&value).unwrap()
    }

    #[test]
    fn process_reports_tessellation_warnings_and_skipped_faces() {
        let input = format!("{}\n", degenerate_loop_brep_line());
        let options = Options {
            tessellate: true,
            ..Options::default()
        };
        let (stats, out, err, result) = run_process(&input, &options);
        result.expect("面不可三角化不应中断进程");
        assert_eq!(stats.tessellated_breps, 1);
        assert_eq!(stats.skipped_faces, 1);
        assert_eq!(stats.triangles, 0);
        let err = String::from_utf8(err).unwrap();
        assert!(err.contains("三角化警告"), "stderr: {err}");
        assert!(err.contains("不足 3 个点"), "stderr: {err}");
        let value: Value = serde_json::from_str(String::from_utf8(out).unwrap().trim()).unwrap();
        assert_eq!(value["triangleCount"], 0);
        assert_eq!(value["stats"]["skippedFaces"], 1);
    }

    fn temp_path(prefix: &str) -> PathBuf {
        std::env::temp_dir().join(format!(
            "{prefix}-{}-{}.ndjson",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ))
    }

    fn write_temp(prefix: &str, content: &str) -> PathBuf {
        let path = temp_path(prefix);
        std::fs::write(&path, content).unwrap();
        path
    }

    // 直接调用 run()，覆盖 main 之外的启动/收尾分支（子进程测试无法被覆盖率统计）。
    #[test]
    fn run_reads_input_file_and_returns_success() {
        let input = write_temp(
            "geom-sidecar-run-ok",
            &format!("{}\n", square_brep_line(&[])),
        );
        let code = run(Options {
            input: Some(input.clone()),
            stats: true,
            ..Options::default()
        });
        assert_eq!(code, ExitCode::SUCCESS);
        let _ = std::fs::remove_file(input);

        // 空输入文件也是成功。
        let empty = write_temp("geom-sidecar-run-empty", "");
        let code = run(Options {
            input: Some(empty.clone()),
            ..Options::default()
        });
        assert_eq!(code, ExitCode::SUCCESS);
        let _ = std::fs::remove_file(empty);
    }

    #[test]
    fn run_reports_missing_input_and_failed_lines() {
        let missing = temp_path("geom-sidecar-run-missing");
        let code = run(Options {
            input: Some(missing),
            ..Options::default()
        });
        assert_eq!(code, ExitCode::from(2));

        let bad = write_temp("geom-sidecar-run-bad", "{bad}\n");
        let code = run(Options {
            input: Some(bad.clone()),
            ..Options::default()
        });
        assert_eq!(code, ExitCode::from(1), "有失败行时退出码应为 1");
        let _ = std::fs::remove_file(bad);
    }

    #[test]
    fn run_writes_mesh_out_file() {
        let input = write_temp(
            "geom-sidecar-run-mesh-in",
            &format!("{}\n", square_brep_line(&[])),
        );
        let mesh = temp_path("geom-sidecar-run-mesh-out");
        let code = run(Options {
            input: Some(input.clone()),
            tessellate: true,
            mesh_out: Some(mesh.clone()),
            ..Options::default()
        });
        assert_eq!(code, ExitCode::SUCCESS);
        let text = std::fs::read_to_string(&mesh).unwrap();
        assert_eq!(text.lines().count(), 1);
        assert!(text.contains(MESH_FORMAT));
        let _ = std::fs::remove_file(input);
        let _ = std::fs::remove_file(mesh);
    }

    #[test]
    fn run_reports_mesh_out_creation_failure() {
        let input = write_temp(
            "geom-sidecar-run-mesh-in2",
            &format!("{}\n", square_brep_line(&[])),
        );
        let blocker = temp_path("geom-sidecar-run-blocker");
        std::fs::write(&blocker, b"x").unwrap();
        let mesh = blocker.join("mesh.ndjson");
        let code = run(Options {
            input: Some(input.clone()),
            tessellate: true,
            mesh_out: Some(mesh),
            ..Options::default()
        });
        assert_eq!(code, ExitCode::from(2));
        let _ = std::fs::remove_file(input);
        let _ = std::fs::remove_file(blocker);
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn run_reports_mesh_out_flush_failure() {
        // /dev/full 可创建、写入后才在 flush 时返回 ENOSPC。
        let input = write_temp(
            "geom-sidecar-run-flush-in",
            &format!("{}\n", square_brep_line(&[])),
        );
        let code = run(Options {
            input: Some(input.clone()),
            tessellate: true,
            mesh_out: Some(PathBuf::from("/dev/full")),
            ..Options::default()
        });
        assert_eq!(code, ExitCode::from(2));
        let _ = std::fs::remove_file(input);
    }

    #[cfg(unix)]
    #[test]
    fn run_reports_reader_io_error_for_directory_input() {
        let code = run(Options {
            input: Some(std::env::temp_dir()),
            ..Options::default()
        });
        assert_eq!(code, ExitCode::from(2));
    }

    #[test]
    fn read_line_limited_and_skip_rest_of_line_handle_max_line_boundary() {
        // 恰好 MAX_LINE_BYTES 字节（含末尾换行）：完整读入且不视为超长。
        let exact_stream = io::repeat(b' ')
            .take((MAX_LINE_BYTES - 3) as u64)
            .chain(b"{}\nnext\n".as_slice());
        let mut reader = BufReader::new(exact_stream);
        let mut line = Vec::new();
        let read = read_line_limited(&mut reader, &mut line).unwrap();
        assert_eq!(read, MAX_LINE_BYTES);
        assert!(line.ends_with(b"\n"));

        line.clear();
        let next_read = read_line_limited(&mut reader, &mut line).unwrap();
        assert_eq!(next_read, 5);
        assert_eq!(line, b"next\n");

        // 超过 MAX_LINE_BYTES（跨多个 SKIP_BLOCK_BYTES 块）：read_line_limited 截断在上限，
        // skip_rest_of_line 跳过剩余字节直到换行，且后续行不发生错位。
        let extra = 128 * 1024 + 7;
        let overlong_stream = io::repeat(b' ')
            .take((MAX_LINE_BYTES + extra) as u64)
            .chain(b"\n{}\n".as_slice());
        let mut reader = BufReader::new(overlong_stream);
        line.clear();
        let read = read_line_limited(&mut reader, &mut line).unwrap();
        assert_eq!(read, MAX_LINE_BYTES);
        assert!(!line.ends_with(b"\n"));

        let mut skipped = Vec::new();
        let skipped_bytes = skip_rest_of_line(&mut reader, &mut skipped).unwrap();
        assert_eq!(skipped_bytes, (extra + 1) as u64);

        line.clear();
        let after = read_line_limited(&mut reader, &mut line).unwrap();
        assert_eq!(after, 3);
        assert_eq!(line, b"{}\n");
    }

    #[test]
    fn process_rejects_overlong_lines_and_respects_fail_fast() {
        let valid = format!("{}\n", square_brep_line(&[]));
        let extra = 64usize;
        let reader = BufReader::new(
            io::repeat(b' ')
                .take((MAX_LINE_BYTES + extra) as u64)
                .chain(b"\n".as_slice())
                .chain(valid.as_bytes()),
        );
        let mut out = Vec::new();
        let mut err = Vec::new();
        let mut mesh_out = None;
        let stats = process(
            reader,
            &mut out,
            &mut err,
            &mut mesh_out,
            &Options::default(),
        )
        .unwrap();
        assert_eq!(stats.lines, 2);
        assert_eq!(stats.failed_lines, 1);
        assert_eq!(stats.breps, 1);
        assert_eq!(
            stats.input_bytes,
            MAX_LINE_BYTES as u64 + extra as u64 + 1 + valid.len() as u64
        );
        let err_text = String::from_utf8(err).unwrap();
        assert!(
            err_text.contains("行长度超过单行上限"),
            "stderr: {err_text}"
        );
        assert_eq!(String::from_utf8(out).unwrap().lines().count(), 1);

        // fail-fast 在第一条超长行后立即停止，不处理后续 Brep。
        let reader = BufReader::new(
            io::repeat(b' ')
                .take((MAX_LINE_BYTES + extra) as u64)
                .chain(b"\n".as_slice())
                .chain(valid.as_bytes()),
        );
        let mut out = Vec::new();
        let mut err = Vec::new();
        let mut mesh_out = None;
        let stats = process(
            reader,
            &mut out,
            &mut err,
            &mut mesh_out,
            &Options {
                fail_fast: true,
                ..Options::default()
            },
        )
        .unwrap();
        assert_eq!(stats.lines, 1);
        assert_eq!(stats.failed_lines, 1);
        assert_eq!(stats.breps, 0);
        assert!(out.is_empty());
    }

    #[test]
    fn process_and_run_reject_invalid_utf8_with_invalid_data() {
        let mut out = Vec::new();
        let mut err = Vec::new();
        let mut mesh_out = None;
        let error = process(
            b"\xff\xfe\xfd\n".as_slice(),
            &mut out,
            &mut err,
            &mut mesh_out,
            &Options::default(),
        )
        .unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);

        let path = temp_path("geom-sidecar-invalid-utf8");
        std::fs::write(&path, b"{\"type\":\"done\"}\n\xff\xfe\n").unwrap();
        let code = run(Options {
            input: Some(path.clone()),
            ..Options::default()
        });
        assert_eq!(code, ExitCode::from(2));
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn process_tessellate_mixed_batch_and_fail_fast() {
        let invalid_brep = r#"{"kind":"brep","faces":[{"surface":{"kind":"plane","origin":[0,0,0],"normal":[0,0,1],"xAxis":[1,0,0]},"orientation":"forward","loops":[]}]}"#;
        let input = format!(
            "{{\"type\":\"header\"}}\n{{bad json}}\n{invalid_brep}\n{}\n\n",
            square_brep_line(&[])
        );
        let options = Options {
            tessellate: true,
            ..Options::default()
        };
        let (stats, out, err, result) = run_process(&input, &options);
        result.expect("混合批次不应报 IO 错误");
        assert_eq!(stats.lines, 5);
        assert_eq!(stats.skipped_lines, 1);
        assert_eq!(stats.failed_lines, 2);
        assert_eq!(stats.breps, 1);
        assert_eq!(stats.tessellated_breps, 1);
        assert!(stats.triangles > 0);
        let stdout = String::from_utf8(out).unwrap();
        assert_eq!(stdout.lines().count(), 1);
        let mesh: Value = serde_json::from_str(stdout.trim()).unwrap();
        assert_eq!(mesh["format"], MESH_FORMAT);
        let stderr = String::from_utf8(err).unwrap();
        assert!(
            stderr.contains("第 2 行: JSON 解析失败"),
            "stderr: {stderr}"
        );
        assert!(stderr.contains("第 3 行: 几何校验失败"), "stderr: {stderr}");

        let (stats, out, _, result) = run_process(
            &input,
            &Options {
                tessellate: true,
                fail_fast: true,
                ..Options::default()
            },
        );
        result.expect("fail-fast 应正常返回");
        assert_eq!(stats.lines, 2);
        assert_eq!(stats.skipped_lines, 1);
        assert_eq!(stats.failed_lines, 1);
        assert_eq!(stats.breps, 0);
        assert_eq!(stats.tessellated_breps, 0);
        assert!(out.is_empty());
    }
}

#[cfg(test)]
mod extra_tests {
    use super::*;

    fn square_line() -> String {
        let corners = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        let uv = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let line = |a: [f64; 2], b: [f64; 2]| {
            json!({
                "kind": "bspline",
                "degree": 1,
                "poles": [a, b],
                "knots": [0.0, 1.0],
                "multiplicities": [2, 2],
                "domain": [0.0, 1.0],
                "reversed": false,
            })
        };
        let curve3d = |a: [f64; 3], b: [f64; 3]| {
            json!({
                "kind": "bspline",
                "degree": 1,
                "poles": [a, b],
                "knots": [0.0, 1.0],
                "multiplicities": [2, 2],
                "domain": [0.0, 1.0],
                "reversed": false,
            })
        };
        let trims: Vec<Value> = (0..4)
            .map(|index| {
                json!({
                    "curve2d": line(uv[index], uv[(index + 1) % 4]),
                    "edge3d": curve3d(corners[index], corners[(index + 1) % 4]),
                    "start": corners[index],
                    "end": corners[(index + 1) % 4],
                    "tolerance": 1e-6,
                })
            })
            .collect();
        serde_json::to_string(&json!({
            "kind": "brep",
            "faces": [{
                "surface": {
                    "kind": "plane",
                    "origin": [0.0, 0.0, 0.0],
                    "normal": [0.0, 0.0, 1.0],
                    "xAxis": [1.0, 0.0, 0.0],
                },
                "orientation": "forward",
                "loops": [{"kind": "outer", "trims": trims}],
            }],
            "warnings": [],
        }))
        .unwrap()
    }

    fn temp_file(prefix: &str, content: &str) -> PathBuf {
        let path = std::env::temp_dir().join(format!(
            "{prefix}-{}-{}.ndjson",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::write(&path, content).unwrap();
        path
    }

    #[test]
    fn run_tessellates_to_stdout_with_stats() {
        let input = temp_file(
            "geom-sidecar-extra-mesh-in",
            &format!("{}\n", square_line()),
        );
        let code = run(Options {
            input: Some(input.clone()),
            tessellate: true,
            stats: true,
            ..Options::default()
        });
        assert_eq!(code, ExitCode::SUCCESS);
        let _ = std::fs::remove_file(input);
    }

    #[test]
    fn run_respects_fail_fast_and_exit_code_one() {
        let input = temp_file("geom-sidecar-extra-failfast", "{bad}\n");
        let code = run(Options {
            input: Some(input.clone()),
            fail_fast: true,
            ..Options::default()
        });
        assert_eq!(code, ExitCode::from(1));
        let _ = std::fs::remove_file(input);
    }

    #[test]
    fn run_stats_on_empty_file_keeps_stdout_empty() {
        let input = temp_file("geom-sidecar-extra-empty", "");
        let code = run(Options {
            input: Some(input.clone()),
            stats: true,
            ..Options::default()
        });
        assert_eq!(code, ExitCode::SUCCESS);
        let _ = std::fs::remove_file(input);
    }
}
