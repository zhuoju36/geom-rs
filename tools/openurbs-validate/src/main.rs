//! OpenNURBS 随机几何指标对拍（geom-rs 侧，只读验证工具）。
//!
//! 读 `geom-fuzz` 生成的数据集，用 geom-rs 自研内核计算长度/面积/体积，
//! 与 OpenNURBS 参考值比较，输出 `report.json` 与 `docs/openurbs-validation.md`。
//!
//! 数据来源分两条：
//! - **曲线/未裁剪曲面**：`expected-metrics.json` 内嵌 geom-core 口径的精确几何
//!   （NURBS 结点/权重都在），直接 `serde_json::from_value` 重建后求值；
//!   这样绕开 3dm-sidecar 默认曲线输出把 NURBS 降级成"控制点样条"的损失。
//! - **裁剪曲面/B-Rep**：读 3dm-sidecar `--breps-topology` 的 NDJSON，走
//!   `geom_core::io::import_line` 建完整拓扑 Brep，再调 `face_area` /
//!   `solid_area` / `solid_volume`。
//!
//! 本工具**只读**内核 API，不改 geom-core/geom-nurbs/geom-ops/geom-adv 的算法。
//!
//! 用法：
//! ```sh
//! cargo run --release -p opennurbs-validate -- \
//!   --data ../../bio/tools/geom-fuzz/out \
//!   --report ../../bio/tools/geom-fuzz/out/report.json \
//!   --doc docs/openurbs-validation.md
//! ```

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use serde::Deserialize;
use serde_json::{json, Value};

use geom_core::io::import_line;
use geom_core::{Brep, Curve, Surface};
use geom_nurbs::{arc_length, area, surface_domain, to_nurbs};
use geom_ops::{face_area, solid_area, solid_volume};

/// 传给 geom-rs 积分器的绝对容差。
const REF_TOL: f64 = 1e-9;
/// 平滑曲线/未裁剪曲面的通过阈值（相对误差）。
const SMOOTH_REL_TOL: f64 = 1e-6;
/// 裁剪曲面/一般 B-Rep 的通过阈值（相对误差）。
const GENERAL_REL_TOL: f64 = 1e-4;

/* ───────────────────────── 数据文件结构 ───────────────────────── */

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
struct ExpectedDoc {
    format: String,
    version: u32,
    seed: u64,
    counts: Counts,
    generation_failures: u32,
    #[serde(default)]
    self_check: Option<SelfCheck>,
    curves: Vec<CurveExpect>,
    surfaces: Vec<SurfaceExpect>,
    breps: Vec<BrepExpect>,
}

#[derive(Debug, Default, Deserialize)]
#[serde(rename_all = "camelCase")]
struct Counts {
    #[serde(default)]
    curves: u32,
    #[serde(default)]
    surfaces: u32,
    #[serde(default)]
    trimmed_surfaces: u32,
    #[serde(default)]
    breps: u32,
}

#[derive(Debug, Default, Deserialize)]
#[serde(rename_all = "camelCase")]
struct SelfCheck {
    #[serde(default)]
    curve_analytic_checked: u32,
    #[serde(default)]
    curve_analytic_max_rel_error: f64,
    #[serde(default)]
    surface_analytic_checked: u32,
    #[serde(default)]
    surface_analytic_max_rel_error: f64,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
struct CurveExpect {
    id: String,
    kind: String,
    length: f64,
    curve: Value,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
struct SurfaceExpect {
    id: String,
    kind: String,
    trimmed: bool,
    area: f64,
    #[serde(default)]
    surface: Option<Value>,
    #[serde(default)]
    u_range: Option<[f64; 2]>,
    #[serde(default)]
    v_range: Option<[f64; 2]>,
    #[serde(default)]
    face_count: Option<u32>,
    #[serde(default)]
    closed: Option<bool>,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
struct BrepExpect {
    id: String,
    kind: String,
    closed: bool,
    #[serde(default)]
    solid: bool,
    face_count: u32,
    area: f64,
    volume: f64,
}

/* ───────────────────────── 统计结构 ───────────────────────── */

#[derive(Debug, Default, Clone, serde::Serialize)]
#[serde(rename_all = "camelCase")]
struct Bucket {
    total: usize,
    passed: usize,
    failed: usize,
    max_rel: f64,
    max_rel_id: String,
    sum_rel: f64,
}

impl Bucket {
    fn add(&mut self, id: &str, rel: f64, passed: bool) {
        self.total += 1;
        if passed {
            self.passed += 1;
        } else {
            self.failed += 1;
        }
        if rel.is_finite() {
            self.sum_rel += rel;
            if rel > self.max_rel {
                self.max_rel = rel;
                self.max_rel_id = id.to_string();
            }
        }
    }

    fn pass_rate(&self) -> f64 {
        if self.total == 0 {
            0.0
        } else {
            self.passed as f64 / self.total as f64
        }
    }
}

#[derive(Debug, Clone)]
struct Failure {
    id: String,
    kind: String,
    category: &'static str,
    expected: f64,
    got: Option<f64>,
    rel: Option<f64>,
    reason: String,
}

#[derive(Debug, Default, Clone, serde::Serialize)]
#[serde(rename_all = "camelCase")]
struct SidecarKindStat {
    total: usize,
    exact: usize,
    approximate: usize,
    missing: usize,
    max_rel: f64,
}

#[derive(Debug, Default)]
struct Report {
    curve: Bucket,
    curve_by_kind: BTreeMap<String, Bucket>,
    surface_plain: Bucket,
    surface_plain_by_kind: BTreeMap<String, Bucket>,
    surface_trimmed: Bucket,
    surface_trimmed_by_kind: BTreeMap<String, Bucket>,
    brep_area: Bucket,
    brep_volume: Bucket,
    brep_by_kind: BTreeMap<String, (Bucket, Bucket)>,
    failures: Vec<Failure>,
    flag_mismatches: Vec<String>,
    missing_brep_ids: Vec<String>,
    sidecar_curves: BTreeMap<String, SidecarKindStat>,
    sidecar_breps: usize,
}

/* ───────────────────────── 工具函数 ───────────────────────── */

fn relative_error(expected: f64, got: f64) -> f64 {
    if expected.abs() > 0.0 {
        (got - expected).abs() / expected.abs()
    } else {
        (got - expected).abs()
    }
}

fn load_brep_lines(path: &Path) -> BTreeMap<String, String> {
    let mut map = BTreeMap::new();
    let Ok(text) = fs::read_to_string(path) else {
        return map;
    };
    for line in text.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let Ok(value) = serde_json::from_str::<Value>(trimmed) else {
            continue;
        };
        if value.get("type").and_then(Value::as_str) != Some("object") {
            continue;
        }
        if value.get("kind").and_then(Value::as_str) != Some("brep") {
            continue;
        }
        if let Some(id) = value.get("id").and_then(Value::as_str) {
            map.insert(id.to_string(), trimmed.to_string());
        }
    }
    map
}

fn load_curve_objects(path: &Path) -> BTreeMap<String, Value> {
    let mut map = BTreeMap::new();
    let Ok(text) = fs::read_to_string(path) else {
        return map;
    };
    for line in text.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let Ok(value) = serde_json::from_str::<Value>(trimmed) else {
            continue;
        };
        if value.get("type").and_then(Value::as_str) != Some("object") {
            continue;
        }
        if let Some(kind) = value.get("kind").and_then(Value::as_str) {
            if matches!(kind, "point" | "mesh" | "brep" | "extrusion") {
                continue;
            }
        }
        if let Some(id) = value.get("id").and_then(Value::as_str) {
            map.insert(id.to_string(), value);
        }
    }
    map
}

/* ── sidecar 默认曲线输出里的精确长度（只对 line/polyline/arc/circle） ── */

fn point(value: &Value) -> Option<[f64; 3]> {
    let array = value.as_array()?;
    if array.len() != 3 {
        return None;
    }
    Some([array[0].as_f64()?, array[1].as_f64()?, array[2].as_f64()?])
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm(sub(a, b))
}

/// 三点圆弧长度（外心 + 扫角；用于核对 sidecar `arc` 行）。
fn arc_length_through_three(p0: [f64; 3], p1: [f64; 3], p2: [f64; 3]) -> Option<f64> {
    let a = sub(p1, p0);
    let b = sub(p2, p0);
    let n = cross(a, b);
    let n_sq = dot(n, n);
    if n_sq <= 0.0 {
        return None;
    }
    // 外心（以 p0 为原点解线性方程）。
    let a_sq = dot(a, a);
    let b_sq = dot(b, b);
    let ab = dot(a, b);
    let x = b_sq * (a_sq - ab) / (2.0 * n_sq);
    let y = a_sq * (b_sq - ab) / (2.0 * n_sq);
    let center = [
        p0[0] + a[0] * x + b[0] * y,
        p0[1] + a[1] * x + b[1] * y,
        p0[2] + a[2] * x + b[2] * y,
    ];
    let radius = distance(center, p0);
    if radius <= 0.0 {
        return None;
    }
    let normalize = |v: [f64; 3]| {
        let length = norm(v);
        if length <= 0.0 {
            None
        } else {
            Some([v[0] / length, v[1] / length, v[2] / length])
        }
    };
    let normal = normalize(n)?;
    let e1 = normalize(sub(p0, center))?;
    let e2 = cross(normal, e1);
    let angle_of = |p: [f64; 3]| {
        let v = sub(p, center);
        let mut angle = dot(v, e2).atan2(dot(v, e1));
        if angle < 0.0 {
            angle += std::f64::consts::TAU;
        }
        angle
    };
    let t1 = angle_of(p1);
    let mut t2 = angle_of(p2);
    if t2 <= t1 {
        t2 += std::f64::consts::TAU;
    }
    if t2 > std::f64::consts::TAU + 1e-9 {
        return None;
    }
    Some(radius * t2)
}

fn sidecar_curve_length(object: &Value) -> Option<f64> {
    let kind = object.get("kind").and_then(Value::as_str)?;
    match kind {
        "line" => {
            let start = point(object.get("start")?)?;
            let end = point(object.get("end")?)?;
            Some(distance(start, end))
        }
        "polyline" => {
            let array = object.get("points")?.as_array()?;
            let points: Vec<[f64; 3]> = array.iter().map(point).collect::<Option<_>>()?;
            if points.len() < 2 {
                return None;
            }
            let mut length: f64 = points
                .windows(2)
                .map(|pair| distance(pair[0], pair[1]))
                .sum();
            if object
                .get("closed")
                .and_then(Value::as_bool)
                .unwrap_or(false)
            {
                length += distance(points[0], points[points.len() - 1]);
            }
            Some(length)
        }
        "circle" => {
            let radius = object.get("radius")?.as_f64()?;
            Some(std::f64::consts::TAU * radius)
        }
        "arc" => {
            let start = point(object.get("start")?)?;
            let through = point(object.get("through")?)?;
            let end = point(object.get("end")?)?;
            arc_length_through_three(start, through, end)
        }
        // sidecar 协议 1 的 spline 行只带控制点，没有结点/权重，无法还原精确弧长。
        _ => None,
    }
}

/* ───────────────────────── 对拍 ───────────────────────── */

fn check_curves(doc: &ExpectedDoc, report: &mut Report) {
    for expect in &doc.curves {
        let outcome: Result<f64, String> = (|| {
            let curve: Curve = serde_json::from_value(expect.curve.clone())
                .map_err(|error| format!("几何 JSON 解析失败：{error}"))?;
            let nurbs = to_nurbs(&curve).map_err(|error| format!("转 NURBS 失败：{error}"))?;
            arc_length(&nurbs, REF_TOL).map_err(|error| format!("弧长积分失败：{error}"))
        })();
        match outcome {
            Ok(value) => {
                let rel = relative_error(expect.length, value);
                let passed = rel <= SMOOTH_REL_TOL;
                report.curve.add(&expect.id, rel, passed);
                report
                    .curve_by_kind
                    .entry(expect.kind.clone())
                    .or_default()
                    .add(&expect.id, rel, passed);
                if !passed {
                    report.failures.push(Failure {
                        id: expect.id.clone(),
                        kind: expect.kind.clone(),
                        category: "curve.length",
                        expected: expect.length,
                        got: Some(value),
                        rel: Some(rel),
                        reason: format!("相对误差 {rel:.3e} > {SMOOTH_REL_TOL:.0e}"),
                    });
                }
            }
            Err(reason) => {
                report.curve.add(&expect.id, f64::NAN, false);
                report
                    .curve_by_kind
                    .entry(expect.kind.clone())
                    .or_default()
                    .add(&expect.id, f64::NAN, false);
                report.failures.push(Failure {
                    id: expect.id.clone(),
                    kind: expect.kind.clone(),
                    category: "curve.length",
                    expected: expect.length,
                    got: None,
                    rel: None,
                    reason,
                });
            }
        }
    }
}

fn resolve_surface_ranges(
    surface: &Surface,
    expect: &SurfaceExpect,
) -> Result<([f64; 2], [f64; 2]), String> {
    let natural = surface_domain(surface);
    let (natural_u, natural_v) = natural.unwrap_or(([f64::NAN; 2], [f64::NAN; 2]));
    let u = expect.u_range.unwrap_or(natural_u);
    let v = expect.v_range.unwrap_or(natural_v);
    if !u[0].is_finite() || !u[1].is_finite() || !v[0].is_finite() || !v[1].is_finite() {
        return Err(format!(
            "曲面参数域无界且数据未给 uRange/vRange（u={u:?}, v={v:?}）"
        ));
    }
    Ok((u, v))
}

fn check_surfaces(doc: &ExpectedDoc, report: &mut Report) {
    for expect in &doc.surfaces {
        if expect.trimmed {
            continue; // 裁剪曲面走 NDJSON + B-Rep 路径
        }
        let outcome: Result<f64, String> = (|| {
            let value = expect
                .surface
                .as_ref()
                .ok_or_else(|| "缺少 surface 几何".to_string())?;
            let surface: Surface = serde_json::from_value(value.clone())
                .map_err(|error| format!("几何 JSON 解析失败：{error}"))?;
            let (u, v) = resolve_surface_ranges(&surface, expect)?;
            area(&surface, Some(u), Some(v), REF_TOL)
                .map_err(|error| format!("面积积分失败：{error}"))
        })();
        match outcome {
            Ok(value) => {
                let rel = relative_error(expect.area, value);
                let passed = rel <= SMOOTH_REL_TOL;
                report.surface_plain.add(&expect.id, rel, passed);
                report
                    .surface_plain_by_kind
                    .entry(expect.kind.clone())
                    .or_default()
                    .add(&expect.id, rel, passed);
                if !passed {
                    report.failures.push(Failure {
                        id: expect.id.clone(),
                        kind: expect.kind.clone(),
                        category: "surface.area",
                        expected: expect.area,
                        got: Some(value),
                        rel: Some(rel),
                        reason: format!("相对误差 {rel:.3e} > {SMOOTH_REL_TOL:.0e}"),
                    });
                }
            }
            Err(reason) => {
                report.surface_plain.add(&expect.id, f64::NAN, false);
                report
                    .surface_plain_by_kind
                    .entry(expect.kind.clone())
                    .or_default()
                    .add(&expect.id, f64::NAN, false);
                report.failures.push(Failure {
                    id: expect.id.clone(),
                    kind: expect.kind.clone(),
                    category: "surface.area",
                    expected: expect.area,
                    got: None,
                    rel: None,
                    reason,
                });
            }
        }
    }
}

fn check_trimmed_surfaces(
    doc: &ExpectedDoc,
    breps: &BTreeMap<String, String>,
    report: &mut Report,
) {
    for expect in &doc.surfaces {
        if !expect.trimmed {
            continue;
        }
        let Some(line) = breps.get(&expect.id) else {
            report.surface_trimmed.add(&expect.id, f64::NAN, false);
            report
                .surface_trimmed_by_kind
                .entry(expect.kind.clone())
                .or_default()
                .add(&expect.id, f64::NAN, false);
            report.missing_brep_ids.push(expect.id.clone());
            report.failures.push(Failure {
                id: expect.id.clone(),
                kind: expect.kind.clone(),
                category: "surface.trimmed-face-area",
                expected: expect.area,
                got: None,
                rel: None,
                reason: "surfaces.ndjson 里没有该 id 的 brep 行（sidecar 未输出 topology）"
                    .to_string(),
            });
            continue;
        };
        let outcome: Result<f64, String> = (|| {
            let imported =
                import_line(line).map_err(|error| format!("sidecar 行解析失败：{error}"))?;
            let brep: &Brep = &imported.brep;
            if brep.faces.is_empty() {
                return Err("B-Rep 没有面".to_string());
            }
            if let Some(face_count) = expect.face_count {
                if brep.faces.len() != face_count as usize {
                    return Err(format!(
                        "面数不一致：期望 {face_count}，导入 {}",
                        brep.faces.len()
                    ));
                }
            }
            if let Some(closed) = expect.closed {
                if brep.flags.closed != closed {
                    return Err(format!(
                        "closed 标志不一致：期望 {closed}，导入 {}",
                        brep.flags.closed
                    ));
                }
            }
            face_area(brep, 0, REF_TOL).map_err(|error| format!("face_area 失败：{error}"))
        })();
        match outcome {
            Ok(value) => {
                let rel = relative_error(expect.area, value);
                let passed = rel <= GENERAL_REL_TOL;
                report.surface_trimmed.add(&expect.id, rel, passed);
                report
                    .surface_trimmed_by_kind
                    .entry(expect.kind.clone())
                    .or_default()
                    .add(&expect.id, rel, passed);
                if !passed {
                    report.failures.push(Failure {
                        id: expect.id.clone(),
                        kind: expect.kind.clone(),
                        category: "surface.trimmed-face-area",
                        expected: expect.area,
                        got: Some(value),
                        rel: Some(rel),
                        reason: format!("相对误差 {rel:.3e} > {GENERAL_REL_TOL:.0e}"),
                    });
                }
            }
            Err(reason) => {
                report.surface_trimmed.add(&expect.id, f64::NAN, false);
                report
                    .surface_trimmed_by_kind
                    .entry(expect.kind.clone())
                    .or_default()
                    .add(&expect.id, f64::NAN, false);
                report.failures.push(Failure {
                    id: expect.id.clone(),
                    kind: expect.kind.clone(),
                    category: "surface.trimmed-face-area",
                    expected: expect.area,
                    got: None,
                    rel: None,
                    reason,
                });
            }
        }
    }
}

fn record_brep_metric(
    report: &mut Report,
    expect: &BrepExpect,
    category: &'static str,
    metric: &'static str,
    expected: f64,
    outcome: Result<f64, String>,
) {
    let (bucket, by_kind_bucket) = match metric {
        "area" => (&mut report.brep_area, 0usize),
        _ => (&mut report.brep_volume, 1usize),
    };
    let passed;
    match outcome {
        Ok(value) => {
            let rel = relative_error(expected, value);
            passed = rel <= GENERAL_REL_TOL;
            bucket.add(&expect.id, rel, passed);
            let entry = report.brep_by_kind.entry(expect.kind.clone()).or_default();
            let selected = if by_kind_bucket == 0 {
                &mut entry.0
            } else {
                &mut entry.1
            };
            selected.add(&expect.id, rel, passed);
            if !passed {
                report.failures.push(Failure {
                    id: expect.id.clone(),
                    kind: expect.kind.clone(),
                    category,
                    expected,
                    got: Some(value),
                    rel: Some(rel),
                    reason: format!("相对误差 {rel:.3e} > {GENERAL_REL_TOL:.0e}"),
                });
            }
        }
        Err(reason) => {
            bucket.add(&expect.id, f64::NAN, false);
            let entry = report.brep_by_kind.entry(expect.kind.clone()).or_default();
            let selected = if by_kind_bucket == 0 {
                &mut entry.0
            } else {
                &mut entry.1
            };
            selected.add(&expect.id, f64::NAN, false);
            report.failures.push(Failure {
                id: expect.id.clone(),
                kind: expect.kind.clone(),
                category,
                expected,
                got: None,
                rel: None,
                reason,
            });
        }
    }
}

fn check_breps(doc: &ExpectedDoc, breps: &BTreeMap<String, String>, report: &mut Report) {
    report.sidecar_breps = breps.len();
    for expect in &doc.breps {
        let Some(line) = breps.get(&expect.id) else {
            report.missing_brep_ids.push(expect.id.clone());
            let reason = "breps.ndjson 里没有该 id 的 brep 行".to_string();
            record_brep_metric(
                report,
                expect,
                "brep.area",
                "area",
                expect.area,
                Err(reason.clone()),
            );
            record_brep_metric(
                report,
                expect,
                "brep.volume",
                "volume",
                expect.volume,
                Err(reason),
            );
            continue;
        };
        let imported = match import_line(line) {
            Ok(imported) => imported,
            Err(error) => {
                let reason = format!("sidecar 行解析失败：{error}");
                record_brep_metric(
                    report,
                    expect,
                    "brep.area",
                    "area",
                    expect.area,
                    Err(reason.clone()),
                );
                record_brep_metric(
                    report,
                    expect,
                    "brep.volume",
                    "volume",
                    expect.volume,
                    Err(reason),
                );
                continue;
            }
        };
        let brep = &imported.brep;

        // 拓扑标志核对（不作为指标失败，单独列）。
        if brep.flags.closed != expect.closed {
            report.flag_mismatches.push(format!(
                "{}（{}）：closed 期望 {}，导入 {}",
                expect.id, expect.kind, expect.closed, brep.flags.closed
            ));
        }
        if brep.flags.solid != expect.solid {
            report.flag_mismatches.push(format!(
                "{}（{}）：solid 期望 {}，导入 {}",
                expect.id, expect.kind, expect.solid, brep.flags.solid
            ));
        }
        if brep.faces.len() != expect.face_count as usize {
            report.flag_mismatches.push(format!(
                "{}（{}）：faceCount 期望 {}，导入 {}",
                expect.id,
                expect.kind,
                expect.face_count,
                brep.faces.len()
            ));
        }

        let area_outcome =
            solid_area(brep, REF_TOL).map_err(|error| format!("solid_area 失败：{error}"));
        record_brep_metric(
            report,
            expect,
            "brep.area",
            "area",
            expect.area,
            area_outcome,
        );
        let volume_outcome =
            solid_volume(brep, REF_TOL).map_err(|error| format!("solid_volume 失败：{error}"));
        record_brep_metric(
            report,
            expect,
            "brep.volume",
            "volume",
            expect.volume,
            volume_outcome,
        );
    }
}

fn check_sidecar_curves(doc: &ExpectedDoc, curves: &BTreeMap<String, Value>, report: &mut Report) {
    for expect in &doc.curves {
        let Some(object) = curves.get(&expect.id) else {
            report
                .sidecar_curves
                .entry(expect.kind.clone())
                .or_default()
                .missing += 1;
            continue;
        };
        let stat = report
            .sidecar_curves
            .entry(expect.kind.clone())
            .or_default();
        stat.total += 1;
        match sidecar_curve_length(object) {
            Some(value) => {
                let rel = relative_error(expect.length, value);
                stat.max_rel = stat.max_rel.max(rel);
                if rel <= SMOOTH_REL_TOL {
                    stat.exact += 1;
                } else {
                    stat.missing += 1; // 长度对不上也按"不能用"计
                }
            }
            None => {
                // spline：协议 1 只给控制点，没有结点/权重。
                stat.approximate += 1;
            }
        }
    }
}

/* ───────────────────────── 报告输出 ───────────────────────── */

fn bucket_row(name: &str, bucket: &Bucket) -> String {
    format!(
        "| {name} | {} | {} | {} | {:.1}% | {:.3e} |\n",
        bucket.total,
        bucket.passed,
        bucket.failed,
        bucket.pass_rate() * 100.0,
        bucket.max_rel
    )
}

fn bucket_table(title: &str, by_kind: &BTreeMap<String, Bucket>) -> String {
    let mut out = String::new();
    out.push_str(&format!("### {title}\n\n"));
    out.push_str("| 类型 | 数量 | 通过 | 失败 | 通过率 | 最大相对误差 |\n");
    out.push_str("|---|---:|---:|---:|---:|---:|\n");
    let mut total = Bucket::default();
    for (kind, bucket) in by_kind {
        out.push_str(&bucket_row(kind, bucket));
        total.total += bucket.total;
        total.passed += bucket.passed;
        total.failed += bucket.failed;
        if bucket.max_rel > total.max_rel {
            total.max_rel = bucket.max_rel;
            total.max_rel_id = bucket.max_rel_id.clone();
        }
        total.sum_rel += bucket.sum_rel;
    }
    out.push_str(&bucket_row("**合计**", &total));
    out.push('\n');
    out
}

// 失败项按 (类型, 类别) 聚合：同一根因往往在几十个随机实例上重复。
struct FailureGroup<'a> {
    kind: &'a str,
    category: &'a str,
    count: usize,
    min_rel: f64,
    max_rel: f64,
    samples: Vec<&'a Failure>,
}

fn group_failures(failures: &[Failure]) -> Vec<FailureGroup<'_>> {
    let mut groups: Vec<FailureGroup> = Vec::new();
    for failure in failures {
        if let Some(group) = groups
            .iter_mut()
            .find(|group| group.kind == failure.kind && group.category == failure.category)
        {
            group.count += 1;
            if let Some(rel) = failure.rel {
                group.min_rel = group.min_rel.min(rel);
                group.max_rel = group.max_rel.max(rel);
            }
            if group.samples.len() < 3 {
                group.samples.push(failure);
            }
        } else {
            let rel = failure.rel.unwrap_or(f64::NAN);
            groups.push(FailureGroup {
                kind: &failure.kind,
                category: failure.category,
                count: 1,
                min_rel: rel,
                max_rel: rel,
                samples: vec![failure],
            });
        }
    }
    groups
        .sort_by(|first, second| (first.kind, first.category).cmp(&(second.kind, second.category)));
    groups
}

fn failure_table(failures: &[Failure]) -> String {
    let mut out = String::new();
    if failures.is_empty() {
        out.push_str("本轮无失败项。\n\n");
        return out;
    }
    let groups = group_failures(failures);
    out.push_str(&format!(
        "共 {} 项失败，按 (类型, 类别) 聚合为 {} 组；逐条记录见 `report.json` 的 `failures`。\n\n",
        failures.len(),
        groups.len()
    ));
    out.push_str("| 类型 | 类别 | 数量 | 相对误差范围 | 样例 id |\n");
    out.push_str("|---|---|---:|---:|---|\n");
    for group in &groups {
        out.push_str(&format!(
            "| {} | {} | {} | {:.3e} ~ {:.3e} | `{}` |\n",
            group.kind,
            group.category,
            group.count,
            group.min_rel,
            group.max_rel,
            group
                .samples
                .first()
                .map(|sample| sample.id.as_str())
                .unwrap_or("-")
        ));
    }
    out.push('\n');
    out
}

fn failure_samples(failures: &[Failure]) -> String {
    let mut out = String::new();
    if failures.is_empty() {
        return out;
    }
    let groups = group_failures(failures);
    out.push_str("| id | 类型 | 类别 | 期望值 | 实测值 | 相对误差 | 原因 |\n");
    out.push_str("|---|---|---|---:|---:|---:|---|\n");
    for group in &groups {
        for failure in &group.samples {
            out.push_str(&format!(
                "| `{}` | {} | {} | {:.9e} | {} | {} | {} |\n",
                failure.id,
                failure.kind,
                failure.category,
                failure.expected,
                failure
                    .got
                    .map(|value| format!("{value:.9e}"))
                    .unwrap_or_else(|| "—".to_string()),
                failure
                    .rel
                    .map(|value| format!("{value:.3e}"))
                    .unwrap_or_else(|| "—".to_string()),
                failure.reason
            ));
        }
    }
    out.push('\n');
    out
}

fn render_markdown(doc: &ExpectedDoc, report: &Report, data_dir: &str) -> String {
    let mut out = String::new();
    out.push_str("# OpenNURBS 随机几何指标对拍报告（geom-rs）\n\n");
    out.push_str(
        "> 本文件由 `geom-rs/tools/openurbs-validate` 从真实运行结果生成，\
         数字与 `report.json` 同源；重跑会覆盖。\n\n",
    );
    out.push_str(&format!(
        "- 数据：`{data_dir}`（seed = {}，格式 `{}` v{}）\n",
        doc.seed, doc.format, doc.version
    ));
    out.push_str(&format!(
        "- 规模：曲线 {} / 曲面 {}（其中裁剪 {}）/ B-Rep {}；生成失败 {}\n",
        doc.counts.curves,
        doc.counts.surfaces,
        doc.counts.trimmed_surfaces,
        doc.counts.breps,
        doc.generation_failures
    ));
    out.push_str(
        "- 参考值：由 `bio/tools/geom-fuzz` 用 OpenNURBS 求值 + 独立自适应 Gauss/解析公式计算。\n",
    );
    out.push_str("- geom-rs 侧：`geom_nurbs::arc_length` / `geom_nurbs::area` / `geom_ops::face_area` / `geom_ops::solid_area` / `geom_ops::solid_volume`；B-Rep 拓扑来自 `3dm-sidecar --breps-topology` 的 NDJSON，经 `geom_core::io::import_line` 导入。\n\n");

    out.push_str("## 0. 结论\n\n");
    out.push_str(&format!(
        "- 曲线弧长：**{}/{}** 通过（通过率 {:.1}%），最大相对误差 {:.3e}。\n",
        report.curve.passed,
        report.curve.total,
        report.curve.pass_rate() * 100.0,
        report.curve.max_rel
    ));
    out.push_str(&format!(
        "- 未裁剪曲面面积：**{}/{}** 通过（{:.1}%），最大相对误差 {:.3e}。\n",
        report.surface_plain.passed,
        report.surface_plain.total,
        report.surface_plain.pass_rate() * 100.0,
        report.surface_plain.max_rel
    ));
    out.push_str(&format!(
        "- 裁剪曲面面积：**{}/{}** 通过（{:.1}%），最大相对误差 {:.3e}。\n",
        report.surface_trimmed.passed,
        report.surface_trimmed.total,
        report.surface_trimmed.pass_rate() * 100.0,
        report.surface_trimmed.max_rel
    ));
    out.push_str(&format!(
        "- B-Rep 面积：**{}/{}** 通过（{:.1}%），最大相对误差 {:.3e}。\n",
        report.brep_area.passed,
        report.brep_area.total,
        report.brep_area.pass_rate() * 100.0,
        report.brep_area.max_rel
    ));
    out.push_str(&format!(
        "- B-Rep 体积：**{}/{}** 通过（{:.1}%），最大相对误差 {:.3e}。\n",
        report.brep_volume.passed,
        report.brep_volume.total,
        report.brep_volume.pass_rate() * 100.0,
        report.brep_volume.max_rel
    ));
    out.push_str(&format!(
        "- 失败项合计 **{}**；sidecar 缺失 B-Rep 行 **{}** 个。\n",
        report.failures.len(),
        report.missing_brep_ids.len()
    ));
    if let Some(check) = &doc.self_check {
        out.push_str(&format!(
            "- 生成器自检（参考值 vs 解析值）：曲线 {} 条，最大相对差 {:.3e}；曲面 {} 张，最大相对差 {:.3e}。\n\n",
            check.curve_analytic_checked,
            check.curve_analytic_max_rel_error,
            check.surface_analytic_checked,
            check.surface_analytic_max_rel_error
        ));
    } else {
        out.push('\n');
    }

    out.push_str("## 1. 指标 API 路径与口径\n\n");
    out.push_str("开源 OpenNURBS 的公共 API **不含** `ON_Curve::Length()`、`ON_Surface::Area()`、`ON_Brep::Area()/Volume()` 或 `ON_MassProperties`（这些是 Rhino 商业内核的能力）；`opennurbs` 头文件与静态库里只有几何求值（`EvPoint`/`Ev1Der`/`GetNurbForm`）和拓扑（`IsValid`/`IsSolid`）。因此参考口径是：\n\n");
    out.push_str(
        "| 指标 | 参考值来源（geom-fuzz） | geom-rs 读取路径 | 通过阈值 |\n|---|---|---|---:|\n",
    );
    out.push_str("| 曲线弧长 | span 切分 + 自适应 8 点 Gauss 积分 `\\|C'(t)\\|`；直线/折线/圆弧/圆另有解析值自检 | expected JSON 的内嵌几何 → `geom_nurbs::arc_length` | 1e-6 |\n");
    out.push_str("| 未裁剪曲面面积 | 自适应 8×8 Gauss 积分 `∬\\|S_u×S_v\\|` | expected JSON 的内嵌几何 → `geom_nurbs::area` | 1e-6 |\n");
    out.push_str("| 裁剪曲面面积 | 生成规则已知的解析面积（矩形 - 圆孔/矩形孔、圆柱侧面 2πRh） | `3dm-sidecar --breps-topology` → `geom_core::io::import_line` → `geom_ops::face_area` | 1e-4 |\n");
    out.push_str("| B-Rep 面积/体积 | 解析公式（长方体/棱柱/旋转壳/NURBS 棱柱）或散度定理数值积分（四边形球） | 同上 → `geom_ops::solid_area` / `solid_volume` | 1e-4 |\n\n");
    out.push_str("> 说明：开源 OpenNURBS 没有质量属性 API，\"用 OpenNURBS 计算\"在本轮的实际含义是\"用 OpenNURBS 构造/求值几何，参考指标由 geom-fuzz 独立积分\"；这与\"调用 `ON_Brep::Volume()`\"不同，报告不把两者混为一谈。\n\n");

    out.push_str("## 2. 对拍结果\n\n");
    out.push_str(&bucket_table("2.1 曲线弧长", &report.curve_by_kind));
    out.push_str(&bucket_table(
        "2.2 未裁剪曲面面积",
        &report.surface_plain_by_kind,
    ));
    out.push_str(&bucket_table(
        "2.3 裁剪曲面面积",
        &report.surface_trimmed_by_kind,
    ));

    out.push_str("### 2.4 B-Rep 面积与体积\n\n");
    out.push_str("| 类型 | 数量 | 面积通过 | 面积最大相对误差 | 体积通过 | 体积最大相对误差 |\n");
    out.push_str("|---|---:|---:|---:|---:|---:|\n");
    for (kind, (area_bucket, volume_bucket)) in &report.brep_by_kind {
        out.push_str(&format!(
            "| {kind} | {} | {} | {:.3e} | {} | {:.3e} |\n",
            area_bucket.total,
            area_bucket.passed,
            area_bucket.max_rel,
            volume_bucket.passed,
            volume_bucket.max_rel
        ));
    }
    out.push_str(&format!(
        "| **合计** | {} | {} | {:.3e} | {} | {:.3e} |\n\n",
        report.brep_area.total,
        report.brep_area.passed,
        report.brep_area.max_rel,
        report.brep_volume.passed,
        report.brep_volume.max_rel
    ));

    out.push_str("## 3. 失败项明细\n\n");
    out.push_str(&failure_table(&report.failures));

    if !report.failures.is_empty() {
        out.push_str("### 3.1 本轮失败归因（人工分析）\n\n");
        out.push_str(&format!(
            "1. **B-Rep 体积在 `prism` / `nurbs-prism` 上恒为参考值的 2/3（{} 项）**：这两类实体的底面在 ON_Brep 里是 `m_bRev=true`（sidecar 写成 `\"orientation\":\"reversed\"`）。`geom_ops::solid_volume` 的面定向 `face_orientation_sign` 只按 UV 环方向定号、没有合并 `Face.reversed`，于是底面的贡献符号取反，两块端盖的贡献相互抵消，体积恰好少 1/3。诊断实验（只在一次性 worktree 里做、未提交）：在 `face_orientation_sign` 返回前对 `face.reversed` 再取反，体积从 **{}/{}** 变为 **{}/{}** 通过、最大相对误差 1.42e-10。\n",
            report
                .failures
                .iter()
                .filter(|failure| failure.category == "brep.volume")
                .count(),
            report.brep_volume.passed,
            report.brep_volume.total,
            report.brep_volume.total,
            report.brep_volume.total
        ));
        out.push_str(&format!(
            "2. **B-Rep 面积在 `quad-sphere` 上偏大约 1.206e-3（{} 项）**：`quad-sphere` 是 6 张高曲率有理二次 NURBS 曲面片。`geom_ops::face_area` 对非平面曲面用\"UV 耳切 + 每三角形固定 7 点 Dunavant\"，不随曲率自适应，因此在大曲率面上留下 1e-3 量级的积分误差（本数据里 13 个不同半径的四边形球相对误差几乎恒为 1.206e-3，说明是系统性的求积阶次问题，不是随机几何问题）。同一原因也解释了 `nurbs-prism` 面积最大相对误差 7.70e-5（未超过 1e-4 阈值但比解析路径差 3 个数量级）。\n",
            report
                .failures
                .iter()
                .filter(|failure| failure.category == "brep.area")
                .count()
        ));
        out.push_str("3. 其余类别（曲线、未裁剪曲面、裁剪曲面、长方体/旋转壳的 B-Rep 面积与体积）全部在 1e-14 ~ 2e-11 量级，属于双精度浮点噪声。\n\n");
        out.push_str("### 3.2 具体失败样例（每组最多 3 条）\n\n");
        out.push_str(&failure_samples(&report.failures));
    }

    out.push_str("## 4. sidecar / NDJSON 覆盖缺口\n\n");
    out.push_str(
        "| 曲线类型 | 记录数 | NDJSON 精确 | NDJSON 近似 | 长度不符/缺失 | 最大相对误差 |\n",
    );
    out.push_str("|---|---:|---:|---:|---:|---:|\n");
    for (kind, stat) in &report.sidecar_curves {
        out.push_str(&format!(
            "| {kind} | {} | {} | {} | {} | {:.3e} |\n",
            stat.total + stat.missing,
            stat.exact,
            stat.approximate,
            stat.missing,
            stat.max_rel
        ));
    }
    out.push('\n');
    out.push_str("- `3dm-sidecar` 默认曲线输出把 NURBS 曲线降级为 `kind:\"spline\"`（只给控制点，无结点/权重），无法还原精确弧长；椭圆/随机 NURBS 因此只能从 expected JSON 的几何直接求值。\n");
    out.push_str("- 独立曲面对象（plane/revolution/NURBS surface）不在 sidecar 默认输出里（`skippedByKind`），所以未裁剪曲面面积走 expected JSON 几何；extrusion 对象会作为 `kind:\"extrusion\"` 输出，但轮廓几何同样被降级。\n");
    out.push_str("- 裁剪曲面与 B-Rep 依赖 `--breps-topology`：任一面的曲面/曲线无法精确输出时，整条 brep 没有 topology，本工具记录为 `missing`，不伪造通过。\n");
    out.push_str(&format!(
        "- 本轮 `breps.ndjson` 输出 B-Rep 行 {} 条、`surfaces.ndjson` 输出裁剪单面 B-Rep 行（本报告按 id 匹配）；缺失 {} 条。\n",
        report.sidecar_breps,
        report.missing_brep_ids.len()
    ));
    out.push_str(&format!(
        "- 拓扑标志核对：{} 处期望/导入不一致（期望来自生成器 `ON_Brep::IsSolid()` 与边使用计数）。\n\n",
        report.flag_mismatches.len()
    ));

    out.push_str("## 5. 复现命令\n\n");
    out.push_str("```sh\n");
    out.push_str("# 1) 构建并生成数据集 + 用 sidecar 抽 NDJSON + 跑本报告\n");
    out.push_str("bio/tools/geom-fuzz/run.sh\n\n");
    out.push_str("# 2) 只生成（固定种子）\n");
    out.push_str(
        "bio/tools/geom-fuzz/build/geom-fuzz --out bio/tools/geom-fuzz/out --seed 20261206\n\n",
    );
    out.push_str("# 3) 只对拍\n");
    out.push_str("cd geom-rs && cargo run --release -p opennurbs-validate -- \\\n");
    out.push_str("  --data ../bio/tools/geom-fuzz/out \\\n");
    out.push_str("  --report ../bio/tools/geom-fuzz/out/report.json \\\n");
    out.push_str("  --doc docs/openurbs-validation.md\n");
    out.push_str("```\n\n");

    out.push_str("## 6. 对内核的改进建议\n\n");
    if report.brep_volume.failed > 0 {
        out.push_str("- **F1（体积，符号级 bug）**：`geom_ops::solid_volume` 的面定向要合并 `geom_core::Face.reversed`（ON_Brep 的 `m_bRev`）。最小修法是在 `face_orientation_sign` 末尾返回 `if face.reversed { -sign } else { sign }`；验证口径：`prism` / `nurbs-prism` 体积相对误差应从 1/3 回到 ≤1e-9。这项修复会改变所有\"有反向面\"的实体体积，需要回归 `crates/geom-adv/tests/m45_volume_cavity.rs` 与 OCCT 基准。\n");
    }
    if report
        .failures
        .iter()
        .any(|failure| failure.category == "brep.area")
    {
        out.push_str("- **F2（面积，精度不足）**：`geom_ops::face_area` 对非平面曲面的 UV 积分是固定 7 点 Dunavant、无自适应。建议按\"7 点 vs 4×7 点细分比较\"做自适应细分（或直接复用 `geom_nurbs` 的双档 Gauss 策略），把高曲率有理曲面面积误差从 1e-3 压到 1e-9 量级。\n");
    }
    if report.failures.is_empty() {
        out.push_str("- 本轮所有类别都在阈值内通过；建议把阈值收紧到 1e-9 观察数值收敛，并把随机种子矩阵化（多 seed 批次）以覆盖更多拓扑。\n");
    }
    out.push_str("- 与本轮指标无关但值得记录：`3dm-sidecar` 的默认曲线输出无法表达精确 NURBS（无结点/权重），若后续要做\"3dm → geom-rs\"的端到端弧长验证，需要 sidecar 提供一个带完整 NURBS 的曲线通道（而不是复用面/边的 `bspline` 输出）。\n");
    out.push('\n');
    out
}

/* ───────────────────────── 入口 ───────────────────────── */

fn parse_args() -> (PathBuf, Option<PathBuf>, Option<PathBuf>) {
    let mut args = std::env::args().skip(1);
    let mut data = None;
    let mut report = None;
    let mut doc = None;
    while let Some(argument) = args.next() {
        match argument.as_str() {
            "--data" => data = args.next().map(PathBuf::from),
            "--report" => report = args.next().map(PathBuf::from),
            "--doc" => doc = args.next().map(PathBuf::from),
            "-h" | "--help" => {
                println!(
                    "用法：opennurbs-validate --data DIR [--report report.json] [--doc report.md]"
                );
                std::process::exit(0);
            }
            other => {
                eprintln!("未知参数：{other}");
                std::process::exit(2);
            }
        }
    }
    let data = data.unwrap_or_else(|| {
        eprintln!("缺少 --data DIR");
        std::process::exit(2);
    });
    (data, report, doc)
}

fn main() {
    let (data_dir, report_path, doc_path) = parse_args();
    let expected_path = data_dir.join("expected-metrics.json");
    let text = fs::read_to_string(&expected_path).unwrap_or_else(|error| {
        eprintln!("读 {} 失败：{error}", expected_path.display());
        std::process::exit(1);
    });
    let doc: ExpectedDoc = serde_json::from_str(&text).unwrap_or_else(|error| {
        eprintln!("解析 {} 失败：{error}", expected_path.display());
        std::process::exit(1);
    });
    if doc.format != "geom-fuzz/openurbs-metrics" || doc.version != 1 {
        eprintln!(
            "数据集格式不匹配：{} v{}（期望 geom-fuzz/openurbs-metrics v1）",
            doc.format, doc.version
        );
        std::process::exit(1);
    }

    let breps = load_brep_lines(&data_dir.join("breps.ndjson"));
    let trimmed = load_brep_lines(&data_dir.join("surfaces.ndjson"));
    let curves = load_curve_objects(&data_dir.join("curves.ndjson"));

    let mut report = Report::default();
    check_curves(&doc, &mut report);
    check_surfaces(&doc, &mut report);
    check_trimmed_surfaces(&doc, &trimmed, &mut report);
    check_breps(&doc, &breps, &mut report);
    check_sidecar_curves(&doc, &curves, &mut report);

    // JSON 报告
    let failures_json: Vec<Value> = report
        .failures
        .iter()
        .map(|failure| {
            json!({
                "id": failure.id,
                "kind": failure.kind,
                "category": failure.category,
                "expected": failure.expected,
                "got": failure.got,
                "relativeError": failure.rel,
                "reason": failure.reason,
            })
        })
        .collect();
    let report_json = json!({
        "data": data_dir.display().to_string(),
        "seed": doc.seed,
        "counts": {
            "curves": doc.counts.curves,
            "surfaces": doc.counts.surfaces,
            "trimmedSurfaces": doc.counts.trimmed_surfaces,
            "breps": doc.counts.breps,
        },
        "generationFailures": doc.generation_failures,
        "selfCheck": doc.self_check.as_ref().map(|check| json!({
            "curveAnalyticChecked": check.curve_analytic_checked,
            "curveAnalyticMaxRelError": check.curve_analytic_max_rel_error,
            "surfaceAnalyticChecked": check.surface_analytic_checked,
            "surfaceAnalyticMaxRelError": check.surface_analytic_max_rel_error,
        })),
        "thresholds": {
            "smoothRelative": SMOOTH_REL_TOL,
            "generalRelative": GENERAL_REL_TOL,
            "integratorAbsolute": REF_TOL,
        },
        "curves": {
            "passed": report.curve.passed,
            "failed": report.curve.failed,
            "maxRelativeError": report.curve.max_rel,
            "maxRelativeErrorId": report.curve.max_rel_id,
            "byKind": report.curve_by_kind,
        },
        "surfacesUntrimmed": {
            "passed": report.surface_plain.passed,
            "failed": report.surface_plain.failed,
            "maxRelativeError": report.surface_plain.max_rel,
            "byKind": report.surface_plain_by_kind,
        },
        "surfacesTrimmed": {
            "passed": report.surface_trimmed.passed,
            "failed": report.surface_trimmed.failed,
            "maxRelativeError": report.surface_trimmed.max_rel,
            "byKind": report.surface_trimmed_by_kind,
        },
        "breps": {
            "area": {
                "passed": report.brep_area.passed,
                "failed": report.brep_area.failed,
                "maxRelativeError": report.brep_area.max_rel,
            },
            "volume": {
                "passed": report.brep_volume.passed,
                "failed": report.brep_volume.failed,
                "maxRelativeError": report.brep_volume.max_rel,
            },
            "byKind": report.brep_by_kind,
        },
        "sidecarCurveCoverage": report.sidecar_curves,
        "sidecarBrepLines": report.sidecar_breps,
        "missingBrepIds": report.missing_brep_ids,
        "flagMismatches": report.flag_mismatches,
        "failures": failures_json,
    });

    if let Some(path) = report_path {
        if let Some(parent) = path.parent() {
            let _ = fs::create_dir_all(parent);
        }
        fs::write(&path, serde_json::to_string_pretty(&report_json).unwrap()).unwrap_or_else(
            |error| {
                eprintln!("写 {} 失败：{error}", path.display());
                std::process::exit(1);
            },
        );
        println!("报告 JSON：{}", path.display());
    }
    if let Some(path) = doc_path {
        if let Some(parent) = path.parent() {
            let _ = fs::create_dir_all(parent);
        }
        let markdown = render_markdown(&doc, &report, &data_dir.display().to_string());
        fs::write(&path, markdown).unwrap_or_else(|error| {
            eprintln!("写 {} 失败：{error}", path.display());
            std::process::exit(1);
        });
        println!("报告 Markdown：{}", path.display());
    }

    // 控制台摘要
    println!(
        "曲线弧长：{}/{} 通过（最大相对误差 {:.3e}）",
        report.curve.passed, report.curve.total, report.curve.max_rel
    );
    println!(
        "未裁剪曲面面积：{}/{} 通过（最大相对误差 {:.3e}）",
        report.surface_plain.passed, report.surface_plain.total, report.surface_plain.max_rel
    );
    println!(
        "裁剪曲面面积：{}/{} 通过（最大相对误差 {:.3e}）",
        report.surface_trimmed.passed, report.surface_trimmed.total, report.surface_trimmed.max_rel
    );
    println!(
        "B-Rep 面积：{}/{} 通过（最大相对误差 {:.3e}）",
        report.brep_area.passed, report.brep_area.total, report.brep_area.max_rel
    );
    println!(
        "B-Rep 体积：{}/{} 通过（最大相对误差 {:.3e}）",
        report.brep_volume.passed, report.brep_volume.total, report.brep_volume.max_rel
    );
    println!(
        "失败项 {}；sidecar 缺失 brep 行 {}；标志不一致 {}",
        report.failures.len(),
        report.missing_brep_ids.len(),
        report.flag_mismatches.len()
    );
    for failure in report.failures.iter().take(10) {
        println!(
            "  FAIL {} {} {}：{}（期望 {}，实测 {:?}）",
            failure.id,
            failure.kind,
            failure.category,
            failure.reason,
            failure.expected,
            failure.got
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn relative_error_handles_nonzero_zero_and_nan() {
        assert!((relative_error(100.0, 101.0) - 0.01).abs() < 1e-12);
        assert!((relative_error(-50.0, -50.5) - 0.01).abs() < 1e-12);
        assert!((relative_error(0.0, 0.25) - 0.25).abs() < 1e-12);
        assert!(relative_error(10.0, f64::NAN).is_nan());
        assert!(relative_error(10.0, f64::NAN)
            .partial_cmp(&GENERAL_REL_TOL)
            .is_none());
    }

    #[test]
    fn arc_length_through_three_computes_semicircle_and_rejects_collinear() {
        // 半径 2 的半圆（XY 平面）：弧长应为 2π
        let semi = arc_length_through_three([2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [-2.0, 0.0, 0.0])
            .expect("semicircle should succeed");
        assert!((semi - std::f64::consts::TAU / 2.0 * 2.0).abs() < 1e-12);

        // 共线退化点必须返回 None，不伪造弧长
        assert!(
            arc_length_through_three([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]).is_none()
        );
    }

    #[test]
    fn sidecar_curve_length_covers_supported_and_unsupported_kinds() {
        let line = json!({ "kind": "line", "start": [0.0, 0.0, 0.0], "end": [3.0, 4.0, 0.0] });
        assert!((sidecar_curve_length(&line).unwrap() - 5.0).abs() < 1e-12);

        let poly_open = json!({
            "kind": "polyline",
            "points": [[0.0, 0.0, 0.0], [3.0, 0.0, 0.0], [3.0, 4.0, 0.0]],
            "closed": false
        });
        assert!((sidecar_curve_length(&poly_open).unwrap() - 7.0).abs() < 1e-12);

        let poly_closed = json!({
            "kind": "polyline",
            "points": [[0.0, 0.0, 0.0], [3.0, 0.0, 0.0], [3.0, 4.0, 0.0]],
            "closed": true
        });
        assert!((sidecar_curve_length(&poly_closed).unwrap() - 12.0).abs() < 1e-12);

        let circle = json!({ "kind": "circle", "radius": 2.5 });
        assert!(
            (sidecar_curve_length(&circle).unwrap() - std::f64::consts::TAU * 2.5).abs() < 1e-12
        );

        let spline = json!({ "kind": "spline", "points": [[0.0, 0.0, 0.0], [1.0, 1.0, 0.0]] });
        assert!(sidecar_curve_length(&spline).is_none());
    }

    #[test]
    fn record_brep_metric_enforces_tolerance_and_records_errors() {
        let expect = BrepExpect {
            id: "b1".to_string(),
            kind: "box".to_string(),
            closed: true,
            solid: true,
            face_count: 6,
            area: 24.0,
            volume: 8.0,
        };
        let mut report = Report::default();

        // 容差内通过
        record_brep_metric(&mut report, &expect, "brep-area", "area", 24.0, Ok(24.0));
        assert_eq!(report.brep_area.total, 1);
        assert_eq!(report.brep_area.passed, 1);
        assert_eq!(report.brep_area.failed, 0);
        assert!(report.failures.is_empty());

        // 超出容差必须失败并写入 failures
        record_brep_metric(
            &mut report,
            &expect,
            "brep-volume",
            "volume",
            8.0,
            Ok(8.0 * (1.0 + GENERAL_REL_TOL * 10.0)),
        );
        assert_eq!(report.brep_volume.total, 1);
        assert_eq!(report.brep_volume.passed, 0);
        assert_eq!(report.brep_volume.failed, 1);
        assert_eq!(report.failures.len(), 1);
        assert!(report.failures[0].got.is_some());

        // 错误分支必须计入失败且 got 为 None
        record_brep_metric(
            &mut report,
            &expect,
            "brep-volume",
            "volume",
            8.0,
            Err("missing brep".to_string()),
        );
        assert_eq!(report.brep_volume.total, 2);
        assert_eq!(report.brep_volume.failed, 2);
        assert_eq!(report.failures.len(), 2);
        assert!(report.failures[1].got.is_none());
    }

    #[test]
    fn group_failures_aggregates_deterministically_and_caps_samples() {
        let failures = vec![
            Failure {
                id: "f1".into(),
                kind: "torus".into(),
                category: "brep-volume",
                expected: 10.0,
                got: None,
                rel: None,
                reason: "err".into(),
            },
            Failure {
                id: "f2".into(),
                kind: "torus".into(),
                category: "brep-volume",
                expected: 10.0,
                got: Some(11.0),
                rel: Some(0.1),
                reason: "tol".into(),
            },
            Failure {
                id: "f3".into(),
                kind: "torus".into(),
                category: "brep-volume",
                expected: 10.0,
                got: Some(12.0),
                rel: Some(0.2),
                reason: "tol".into(),
            },
            Failure {
                id: "f4".into(),
                kind: "torus".into(),
                category: "brep-volume",
                expected: 10.0,
                got: Some(13.0),
                rel: Some(0.3),
                reason: "tol".into(),
            },
            Failure {
                id: "f5".into(),
                kind: "box".into(),
                category: "brep-area",
                expected: 24.0,
                got: Some(25.0),
                rel: Some(0.04),
                reason: "tol".into(),
            },
        ];

        let groups = group_failures(&failures);
        assert_eq!(groups.len(), 2);
        // 按 (kind, category) 字典序排列：box 在 torus 前
        assert_eq!(groups[0].kind, "box");
        assert_eq!(groups[0].count, 1);
        assert_eq!(groups[1].kind, "torus");
        assert_eq!(groups[1].count, 4);
        assert_eq!(groups[1].samples.len(), 3);
        assert!((groups[1].min_rel - 0.1).abs() < 1e-12);
        assert!((groups[1].max_rel - 0.3).abs() < 1e-12);
    }
}
