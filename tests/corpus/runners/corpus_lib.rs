//! geom-rs 统一内核算例库 runner（测试/基准代码，不含几何算法）。
//!
//! 被两个目标 `include!`：
//! - `crates/geom-adv/examples/corpus_runner.rs`（写报告，可 `--mode fast|full`）；
//! - `crates/geom-adv/tests/corpus_fast.rs`（CI 只跑 `fast` 子集，不写文件）。
//!
//! 设计：
//! - 算例是 `tests/corpus/cases/<feature>/*.json`；参考值由解析公式或成熟库
//!   （OCCT/OpenNURBS）**预先算出并入库**，运行时只用 geom-rs 计算并与参考比较；
//! - 每个算例显式声明 `op`，runner 按 op 构造几何、算指标；
//! - 失败/异常显式记录（错误码 + 原文），不伪造通过，不把 N/A 当失败；
//! - 不修改任何几何算法。
//!
//! 目录约定与通过标准见 `tests/corpus/README.md`。

#![allow(clippy::too_many_arguments)]
// 被 example 与 integration test 两个目标 include：各目标只用其中一部分。
#![allow(dead_code)]

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use serde_json::{json, Value};

use geom_core::brep::{
    Brep, BrepFlags, Edge, Face, FaceAttributes, Loop, LoopKind, NaturalDomain, Shell, Trim, Vertex,
};
use geom_core::curve::{
    ArcCurve, Curve, EllipseCurve, LineCurve, NurbsCurve, PolyCurve, PolylineCurve,
};
use geom_core::surface::{
    CylinderSurface, NurbsSurface, PlaneSurface, SphereSurface, Surface, TorusSurface,
};
use geom_core::{Point3, Vec3};

use geom_nurbs::{
    arc_length_any, area as surface_area, derivatives_any, evaluate_any, evaluate_surface,
    intersect_curve_surface_report, intersect_curves, intersect_surface_surface,
    reparameterize_curve, reparameterize_surface, surface_derivatives, surface_domain,
    surface_domain_is_natural, surface_normal, typed_from_nurbs, IntersectOptions,
    IntersectionOptions, ProjectionOptions, SsOptions, SsResult,
};

use geom_mesh::{check_mesh, tessellate, TessellationOptions};

use geom_ops::{
    add_circle_hole, add_hole, cap_boundaries, curve_is_closed, curve_tangent, edge_trim_counts,
    extend_curve, extrude_solid, extrude_surface, face_area, face_natural_domain,
    face_outer_uv_loop, join_curves, join_faces, loft_solid, loft_surface, naked_edges,
    offset_surface_report, pipe_curve, pipe_curve_mitered, project_curve_to_surface,
    project_curve_to_surface_along, rail_revolve, reverse_curve, revolve_solid, revolve_surface,
    sew_faces, solid_area, solid_volume, split_curve, split_face, sweep1, sweep2, trim_curve,
    trim_face, untrim_face, AlongProjectionOptions, CapOptions, ClosedMode, CurveEnd, ExtendMode,
    HoleOptions, OffsetOptions, OffsetSide, PipeOptions,
    ProjectionOptions as SurfaceProjectionOptions, RailRevolveOptions, SplitDirection,
    SplitOptions, SplitSpec, SurfaceOffsetOptions, SweepOptions, TrimCurve, TrimMode, TrimOptions,
    TrimSide,
};

use geom_adv::{
    boolean, boolean_curved, chamfer_edges, fillet_edges, fillet_edges_concave,
    fillet_edges_corner, fillet_edges_variable, shell_solid, trimmed_solid_area,
    trimmed_solid_volume, AdvError, BooleanOp, BooleanOptions, CurvedBooleanOptions, PlanarFace,
    PlanarSolid, VariableFilletOptions,
};

use geom_core::io::three_dm::{import_line, to_three_dm_json};

/* ═════════════════════════ 指标与比较 ═════════════════════════ */

/// runner 产出的一个指标。只用于比较，不参与几何计算。
#[derive(Clone, Debug, PartialEq)]
pub enum Metric {
    Num(f64),
    Int(i64),
    Bool(bool),
    Str(String),
    Point([f64; 3]),
    Points(Vec<[f64; 3]>),
}

impl Metric {
    fn to_json(&self) -> Value {
        match self {
            Metric::Num(value) => json!(value),
            Metric::Int(value) => json!(value),
            Metric::Bool(value) => json!(value),
            Metric::Str(value) => json!(value),
            Metric::Point(point) => json!(point),
            Metric::Points(points) => json!(points),
        }
    }
}

/// 单个指标比较失败。
#[derive(Clone, Debug)]
pub struct MetricMismatch {
    pub metric: String,
    pub expected: Value,
    pub actual: Value,
    pub detail: String,
}

/// 比较容差（来自算例 `tolerance`）。
#[derive(Clone, Copy, Debug)]
pub struct Tolerance {
    pub relative: f64,
    pub absolute: f64,
}

impl Default for Tolerance {
    fn default() -> Self {
        Self {
            relative: 1e-9,
            absolute: 0.0,
        }
    }
}

fn relative_scale(expected: f64) -> f64 {
    let abs = expected.abs();
    if abs == 0.0 {
        1.0
    } else {
        abs
    }
}

fn vector_scale(expected: &[f64]) -> f64 {
    let max_abs = expected
        .iter()
        .fold(0.0_f64, |accumulator, value| accumulator.max(value.abs()));
    if max_abs == 0.0 {
        1.0
    } else {
        max_abs
    }
}

fn number_ok(expected: f64, actual: f64, tolerance: Tolerance) -> bool {
    if expected.is_nan() || actual.is_nan() {
        return expected.is_nan() && actual.is_nan();
    }
    if !expected.is_finite() || !actual.is_finite() {
        return expected == actual;
    }
    let allowed = tolerance.absolute + tolerance.relative * relative_scale(expected);
    (expected - actual).abs() <= allowed
}

fn array_ok(expected: &[f64], actual: &[f64], tolerance: Tolerance) -> bool {
    if expected.len() != actual.len() {
        return false;
    }
    if expected.len() == 3 {
        // 3D 点/向量按欧氏距离比较。
        let mut square = 0.0;
        for (a, b) in expected.iter().zip(actual.iter()) {
            square += (a - b) * (a - b);
        }
        let distance = square.sqrt();
        let scale = vector_scale(expected);
        return distance <= tolerance.absolute + tolerance.relative * scale;
    }
    expected
        .iter()
        .zip(actual.iter())
        .all(|(a, b)| number_ok(*a, *b, tolerance))
}

/// 1 对 1 匹配期望点集与实际点集，避免多个期望点重复命中同一个实际点。
fn points_match_bijective(reference: &[Value], values: &[[f64; 3]], tolerance: Tolerance) -> bool {
    if reference.len() != values.len() {
        return false;
    }
    let Some(expected_points) = reference
        .iter()
        .map(|point| {
            point
                .as_array()
                .and_then(|array| array.iter().map(Value::as_f64).collect::<Option<Vec<_>>>())
        })
        .collect::<Option<Vec<_>>>()
    else {
        return false;
    };

    fn try_match(
        expected_index: usize,
        expected_points: &[Vec<f64>],
        values: &[[f64; 3]],
        tolerance: Tolerance,
        visited: &mut [bool],
        matched_to_expected: &mut [Option<usize>],
    ) -> bool {
        for actual_index in 0..values.len() {
            if visited[actual_index]
                || !array_ok(
                    &expected_points[expected_index],
                    &values[actual_index],
                    tolerance,
                )
            {
                continue;
            }
            visited[actual_index] = true;
            let can_assign = match matched_to_expected[actual_index] {
                None => true,
                Some(prev_expected) => try_match(
                    prev_expected,
                    expected_points,
                    values,
                    tolerance,
                    visited,
                    matched_to_expected,
                ),
            };
            if can_assign {
                matched_to_expected[actual_index] = Some(expected_index);
                return true;
            }
        }
        false
    }

    let mut matched_to_expected = vec![None; values.len()];
    for expected_index in 0..expected_points.len() {
        let mut visited = vec![false; values.len()];
        if !try_match(
            expected_index,
            &expected_points,
            values,
            tolerance,
            &mut visited,
            &mut matched_to_expected,
        ) {
            return false;
        }
    }
    true
}

/// 按算例参考值逐项比较。返回（不匹配列表，最大相对误差）。
fn compare_values(
    expected: &Value,
    actual: &BTreeMap<String, Metric>,
    tolerance: Tolerance,
) -> (Vec<MetricMismatch>, f64) {
    let mut mismatches = Vec::new();
    let mut max_error = 0.0_f64;
    let Some(object) = expected.as_object() else {
        mismatches.push(MetricMismatch {
            metric: "<reference.objects>".into(),
            expected: expected.clone(),
            actual: Value::Null,
            detail: "reference.values 必须是对象".into(),
        });
        return (mismatches, max_error);
    };
    for (key, reference_value) in object {
        // 单边界参考用 `@min` / `@max` 后缀（避免和指标自身的 max_error/
        // max_distance 等名字冲突）。
        let (name, kind) = if let Some(base) = key.strip_suffix("@min") {
            (base.to_string(), "min")
        } else if let Some(base) = key.strip_suffix("@max") {
            (base.to_string(), "max")
        } else {
            (key.clone(), "eq")
        };
        let Some(metric) = actual.get(&name) else {
            mismatches.push(MetricMismatch {
                metric: name,
                expected: reference_value.clone(),
                actual: Value::Null,
                detail: "runner 未产出该指标".into(),
            });
            continue;
        };
        // 记录最大相对误差（数值/点），用于报告。
        match (reference_value, metric) {
            (Value::Number(reference), Metric::Num(value)) => {
                let reference = reference.as_f64().unwrap_or(f64::NAN);
                if reference.is_finite() && value.is_finite() {
                    max_error =
                        max_error.max((reference - value).abs() / relative_scale(reference));
                }
            }
            (Value::Array(reference), Metric::Point(value)) if reference.len() == 3 => {
                if let Some(expected) = reference
                    .iter()
                    .map(Value::as_f64)
                    .collect::<Option<Vec<f64>>>()
                {
                    let scale = vector_scale(&expected);
                    let distance = ((expected[0] - value[0]).powi(2)
                        + (expected[1] - value[1]).powi(2)
                        + (expected[2] - value[2]).powi(2))
                    .sqrt();
                    max_error = max_error.max(distance / scale);
                }
            }
            _ => {}
        }
        let passed = match (reference_value, metric) {
            (Value::Number(reference), Metric::Num(value)) => match kind {
                "eq" => number_ok(reference.as_f64().unwrap_or(f64::NAN), *value, tolerance),
                "min" => {
                    let reference = reference.as_f64().unwrap_or(f64::NAN);
                    *value
                        >= reference
                            - tolerance.absolute
                            - tolerance.relative * relative_scale(reference)
                }
                "max" => {
                    let reference = reference.as_f64().unwrap_or(f64::NAN);
                    *value
                        <= reference
                            + tolerance.absolute
                            + tolerance.relative * relative_scale(reference)
                }
                _ => false,
            },
            (Value::Number(reference), Metric::Int(value)) => {
                let reference = reference.as_f64().unwrap_or(f64::NAN);
                match kind {
                    "eq" => (reference - *value as f64).abs() <= 0.5,
                    "min" => *value as f64 >= reference - 0.5,
                    "max" => *value as f64 <= reference + 0.5,
                    _ => false,
                }
            }
            (Value::Bool(reference), Metric::Bool(value)) => *reference == *value,
            (Value::String(reference), Metric::Str(value)) => reference == value,
            (Value::Array(reference), Metric::Point(value)) => {
                let expected: Option<Vec<f64>> = reference.iter().map(Value::as_f64).collect();
                expected.is_some_and(|expected| array_ok(&expected, value, tolerance))
            }
            (Value::Array(reference), Metric::Points(values)) => {
                points_match_bijective(reference, values, tolerance)
            }
            _ => false,
        };
        if !passed {
            mismatches.push(MetricMismatch {
                metric: name,
                expected: reference_value.clone(),
                actual: metric.to_json(),
                detail: format!(
                    "超出容差（relative={}, absolute={}）",
                    tolerance.relative, tolerance.absolute
                ),
            });
        }
    }
    (mismatches, max_error)
}

/* ═════════════════════════ 算例模型 ═════════════════════════ */

#[derive(Clone, Debug)]
pub struct Case {
    pub id: String,
    pub feature: String,
    pub op: String,
    pub params: Value,
    pub reference: Value,
    /// 顶层 `expect`：**实现自产**的期望值（不是外部真值）。
    ///
    /// 与 `reference.values` 分开存放，是因为 `reference.kind` 是对外声明的
    /// 真值来源（`occt` / `analytic` / …）。曾把 NURBS 拟合误差这类由我们自己的
    /// 实现产出的指标塞进 `reference.values`，于是 `fit_max_error@max` 等于
    /// `params.fit_tolerance` —— 用自家阈值当外部真值断言自己（F-1）。
    /// 现在 provenance 不同的值各归各位，比较逻辑与容差完全相同。
    pub expect: Option<Value>,
    pub tolerance: Tolerance,
    pub tags: Vec<String>,
    pub notes: String,
    /// 顶层 `status`（`"pending"` 表示等待 API 的算例，按 N/A 判定）。
    pub status: Option<String>,
    pub path: PathBuf,
}

impl Case {
    fn from_value(value: &Value, path: &Path) -> Result<Self, String> {
        let id = value
            .get("id")
            .and_then(Value::as_str)
            .ok_or_else(|| format!("{}: 缺少 id", path.display()))?
            .to_string();
        let feature = value
            .get("feature")
            .and_then(Value::as_str)
            .ok_or_else(|| format!("{id}: 缺少 feature"))?
            .to_string();
        let op = value
            .get("op")
            .and_then(Value::as_str)
            .ok_or_else(|| format!("{id}: 缺少 op"))?
            .to_string();
        let params = value.get("params").cloned().unwrap_or(Value::Null);
        let expect = value.get("expect").cloned();
        let reference = value
            .get("reference")
            .cloned()
            .ok_or_else(|| format!("{id}: 缺少 reference"))?;
        let tolerance = value
            .get("tolerance")
            .map_or(Tolerance::default(), |tolerance| Tolerance {
                relative: tolerance
                    .get("relative")
                    .and_then(Value::as_f64)
                    .unwrap_or(1e-9),
                absolute: tolerance
                    .get("absolute")
                    .and_then(Value::as_f64)
                    .unwrap_or(0.0),
            });
        let tags = value
            .get("tags")
            .and_then(Value::as_array)
            .map(|tags| {
                tags.iter()
                    .filter_map(Value::as_str)
                    .map(str::to_string)
                    .collect()
            })
            .unwrap_or_default();
        let notes = value
            .get("notes")
            .and_then(Value::as_str)
            .unwrap_or("")
            .to_string();
        let status = value
            .get("status")
            .and_then(Value::as_str)
            .map(str::to_string);
        Ok(Self {
            id,
            feature,
            op,
            params,
            reference,
            expect,
            tolerance,
            tags,
            notes,
            status,
            path: path.to_path_buf(),
        })
    }

    fn reference_kind(&self) -> &str {
        self.reference
            .get("kind")
            .and_then(Value::as_str)
            .unwrap_or("")
    }

    fn is_fast(&self) -> bool {
        self.tags.iter().any(|tag| tag == "fast")
    }
}

/// 算例执行结果状态。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Status {
    Pass,
    Fail,
    Na,
    Error,
}

impl Status {
    fn as_str(self) -> &'static str {
        match self {
            Status::Pass => "pass",
            Status::Fail => "fail",
            Status::Na => "na",
            Status::Error => "error",
        }
    }
}

/// 单个算例结果。
#[derive(Clone, Debug)]
pub struct CaseResult {
    pub id: String,
    pub feature: String,
    pub status: Status,
    pub actual: BTreeMap<String, Metric>,
    pub mismatches: Vec<MetricMismatch>,
    pub error: Option<String>,
    pub reason: String,
    pub elapsed: Duration,
    /// 本算例所有数值/点指标的最大相对误差（用于报告）。
    pub max_error: f64,
}

impl CaseResult {
    fn to_json(&self) -> Value {
        let actual: serde_json::Map<String, Value> = self
            .actual
            .iter()
            .map(|(key, metric)| (key.clone(), metric.to_json()))
            .collect();
        json!({
            "id": self.id,
            "feature": self.feature,
            "status": self.status.as_str(),
            "elapsedMs": self.elapsed.as_secs_f64() * 1000.0,
            "maxRelativeError": self.max_error,
            "actual": actual,
            "mismatches": self.mismatches.iter().map(|mismatch| json!({
                "metric": mismatch.metric,
                "expected": mismatch.expected,
                "actual": mismatch.actual,
                "detail": mismatch.detail,
            })).collect::<Vec<_>>(),
            "error": self.error,
            "reason": self.reason,
        })
    }
}

/* ═════════════════════════ 读取算例 ═════════════════════════ */

fn collect_case_files(dir: &Path, output: &mut Vec<PathBuf>) {
    let Ok(entries) = fs::read_dir(dir) else {
        return;
    };
    let mut entries: Vec<_> = entries.filter_map(Result::ok).collect();
    entries.sort_by_key(|entry| entry.path());
    for entry in entries {
        let path = entry.path();
        if path.is_dir() {
            collect_case_files(&path, output);
        } else if path
            .extension()
            .is_some_and(|extension| extension == "json")
        {
            output.push(path);
        }
    }
}

/// 载入全部算例（按 id 排序，保证报告稳定）。
pub fn load_cases(root: &Path) -> Result<Vec<Case>, String> {
    let cases_dir = root.join("cases");
    let mut files = Vec::new();
    collect_case_files(&cases_dir, &mut files);
    if files.is_empty() {
        return Err(format!("{} 下没有算例 JSON", cases_dir.display()));
    }
    let mut cases = Vec::with_capacity(files.len());
    for path in files {
        let text = fs::read_to_string(&path)
            .map_err(|error| format!("读取 {} 失败：{error}", path.display()))?;
        let value: Value = serde_json::from_str(&text)
            .map_err(|error| format!("解析 {} 失败：{error}", path.display()))?;
        cases.push(Case::from_value(&value, &path)?);
    }
    cases.sort_by(|left, right| left.id.cmp(&right.id));
    Ok(cases)
}

/* ═════════════════════════ JSON 几何构造 ═════════════════════════ */

fn json_point(value: &Value, path: &str) -> Result<[f64; 3], String> {
    let array = value
        .as_array()
        .ok_or_else(|| format!("{path} 必须是 [x,y,z]"))?;
    if array.len() != 3 {
        return Err(format!("{path} 必须有 3 个分量"));
    }
    let mut output = [0.0; 3];
    for (index, component) in array.iter().enumerate() {
        output[index] = component
            .as_f64()
            .ok_or_else(|| format!("{path}[{index}] 必须是有限数"))?;
        if !output[index].is_finite() {
            return Err(format!("{path}[{index}] 必须是有限数"));
        }
    }
    Ok(output)
}

fn point3(value: &Value, path: &str) -> Result<Point3, String> {
    Ok(Point3::from_array(json_point(value, path)?))
}

fn vec3(value: &Value, path: &str) -> Result<Vec3, String> {
    Ok(Vec3::from_array(json_point(value, path)?))
}

fn number(value: &Value, key: &str, path: &str) -> Result<f64, String> {
    value
        .get(key)
        .and_then(Value::as_f64)
        .ok_or_else(|| format!("{path}.{key} 必须是数字"))
}

fn optional_number(value: &Value, key: &str) -> Option<f64> {
    value.get(key).and_then(Value::as_f64)
}

fn optional_bool(value: &Value, key: &str) -> bool {
    value.get(key).and_then(Value::as_bool).unwrap_or(false)
}

fn point_array(point: Point3) -> [f64; 3] {
    [point.x, point.y, point.z]
}

/// 解析曲线 spec（见 README §算例格式）。
pub fn parse_curve(value: &Value) -> Result<Curve, String> {
    let path = "curve";
    let kind = value
        .get("kind")
        .and_then(Value::as_str)
        .ok_or_else(|| format!("{path}.kind 缺失"))?;
    match kind {
        "line" => Ok(Curve::Line(LineCurve {
            reversed: optional_bool(value, "reversed"),
            start: point3(value.get("start").ok_or("curve.start 缺失")?, "curve.start")?,
            end: point3(value.get("end").ok_or("curve.end 缺失")?, "curve.end")?,
        })),
        "arc" => Ok(Curve::Arc(ArcCurve {
            reversed: optional_bool(value, "reversed"),
            center: point3(
                value.get("center").ok_or("curve.center 缺失")?,
                "curve.center",
            )?,
            radius: number(value, "radius", path)?,
            normal: vec3(
                value.get("normal").ok_or("curve.normal 缺失")?,
                "curve.normal",
            )?,
            x_axis: vec3(
                value.get("x_axis").ok_or("curve.x_axis 缺失")?,
                "curve.x_axis",
            )?,
            start_angle: number(value, "start_angle", path)?,
            end_angle: number(value, "end_angle", path)?,
        })),
        "ellipse" => Ok(Curve::Ellipse(EllipseCurve {
            reversed: optional_bool(value, "reversed"),
            center: point3(
                value.get("center").ok_or("curve.center 缺失")?,
                "curve.center",
            )?,
            normal: vec3(
                value.get("normal").ok_or("curve.normal 缺失")?,
                "curve.normal",
            )?,
            x_axis: vec3(
                value.get("x_axis").ok_or("curve.x_axis 缺失")?,
                "curve.x_axis",
            )?,
            major_radius: number(value, "major_radius", path)?,
            minor_radius: number(value, "minor_radius", path)?,
            start_angle: number(value, "start_angle", path)?,
            end_angle: number(value, "end_angle", path)?,
        })),
        "polyline" => Ok(Curve::Polyline(PolylineCurve {
            reversed: optional_bool(value, "reversed"),
            points: value
                .get("points")
                .and_then(Value::as_array)
                .ok_or("curve.points 缺失")?
                .iter()
                .enumerate()
                .map(|(index, point)| point3(point, &format!("curve.points[{index}]")))
                .collect::<Result<Vec<_>, _>>()?,
            closed: optional_bool(value, "closed"),
        })),
        "nurbs" => {
            let degree = value
                .get("degree")
                .and_then(Value::as_u64)
                .ok_or("curve.degree 缺失")? as usize;
            let knots = value
                .get("knots")
                .and_then(Value::as_array)
                .ok_or("curve.knots 缺失")?
                .iter()
                .enumerate()
                .map(|(index, knot)| {
                    knot.as_f64()
                        .ok_or_else(|| format!("curve.knots[{index}] 必须是数字"))
                })
                .collect::<Result<Vec<_>, _>>()?;
            let control_points = value
                .get("control_points")
                .and_then(Value::as_array)
                .ok_or("curve.control_points 缺失")?
                .iter()
                .enumerate()
                .map(|(index, point)| point3(point, &format!("curve.control_points[{index}]")))
                .collect::<Result<Vec<_>, _>>()?;
            let weights = value
                .get("weights")
                .and_then(Value::as_array)
                .map(|weights| {
                    weights
                        .iter()
                        .enumerate()
                        .map(|(index, weight)| {
                            weight
                                .as_f64()
                                .ok_or_else(|| format!("curve.weights[{index}] 必须是数字"))
                        })
                        .collect::<Result<Vec<_>, _>>()
                })
                .transpose()?
                .unwrap_or_default();
            Ok(Curve::Nurbs(NurbsCurve {
                reversed: optional_bool(value, "reversed"),
                degree,
                knots,
                control_points,
                weights,
                rational: optional_bool(value, "rational"),
                closed: optional_bool(value, "closed"),
                periodic: optional_bool(value, "periodic"),
            }))
        }
        "polycurve" => {
            let segments = value
                .get("segments")
                .and_then(Value::as_array)
                .ok_or("curve.segments 缺失")?
                .iter()
                .enumerate()
                .map(|(index, segment)| {
                    parse_curve(segment)
                        .map_err(|error| format!("curve.segments[{index}]: {error}"))
                })
                .collect::<Result<Vec<_>, _>>()?;
            let polycurve = PolyCurve::new(segments, Vec::new())
                .ok_or_else(|| "curve.polycurve 段域非法".to_string())?;
            Ok(Curve::PolyCurve(polycurve))
        }
        other => Err(format!("未知曲线类型 {other}")),
    }
}

/// 解析曲面 spec。
pub fn parse_surface(value: &Value) -> Result<Surface, String> {
    let path = "surface";
    let kind = value
        .get("kind")
        .and_then(Value::as_str)
        .ok_or_else(|| format!("{path}.kind 缺失"))?;
    match kind {
        "plane" => Ok(Surface::Plane(PlaneSurface {
            origin: point3(
                value.get("origin").ok_or("surface.origin 缺失")?,
                "surface.origin",
            )?,
            normal: vec3(
                value.get("normal").ok_or("surface.normal 缺失")?,
                "surface.normal",
            )?,
            x_axis: vec3(
                value.get("x_axis").ok_or("surface.x_axis 缺失")?,
                "surface.x_axis",
            )?,
        })),
        "cylinder" => Ok(Surface::Cylinder(CylinderSurface {
            origin: point3(
                value.get("origin").ok_or("surface.origin 缺失")?,
                "surface.origin",
            )?,
            axis: vec3(
                value.get("axis").ok_or("surface.axis 缺失")?,
                "surface.axis",
            )?,
            x_axis: vec3(
                value.get("x_axis").ok_or("surface.x_axis 缺失")?,
                "surface.x_axis",
            )?,
            radius: number(value, "radius", path)?,
        })),
        "sphere" => Ok(Surface::Sphere(SphereSurface {
            center: point3(
                value.get("center").ok_or("surface.center 缺失")?,
                "surface.center",
            )?,
            radius: number(value, "radius", path)?,
        })),
        "torus" => Ok(Surface::Torus(TorusSurface {
            center: point3(
                value.get("center").ok_or("surface.center 缺失")?,
                "surface.center",
            )?,
            axis: vec3(
                value.get("axis").ok_or("surface.axis 缺失")?,
                "surface.axis",
            )?,
            x_axis: vec3(
                value.get("x_axis").ok_or("surface.x_axis 缺失")?,
                "surface.x_axis",
            )?,
            major_radius: number(value, "major_radius", path)?,
            minor_radius: number(value, "minor_radius", path)?,
        })),
        "nurbs" => {
            let degree_u = value
                .get("degree_u")
                .and_then(Value::as_u64)
                .ok_or("surface.degree_u 缺失")? as usize;
            let degree_v = value
                .get("degree_v")
                .and_then(Value::as_u64)
                .ok_or("surface.degree_v 缺失")? as usize;
            let knots_u = number_array(
                value.get("knots_u").ok_or("surface.knots_u 缺失")?,
                "surface.knots_u",
            )?;
            let knots_v = number_array(
                value.get("knots_v").ok_or("surface.knots_v 缺失")?,
                "surface.knots_v",
            )?;
            let control_points = value
                .get("control_points")
                .and_then(Value::as_array)
                .ok_or("surface.control_points 缺失")?
                .iter()
                .enumerate()
                .map(|(u, row)| {
                    row.as_array()
                        .ok_or_else(|| format!("surface.control_points[{u}] 必须是数组"))?
                        .iter()
                        .enumerate()
                        .map(|(v, point)| {
                            point3(point, &format!("surface.control_points[{u}][{v}]"))
                        })
                        .collect::<Result<Vec<_>, _>>()
                })
                .collect::<Result<Vec<_>, _>>()?;
            let weights = value
                .get("weights")
                .and_then(Value::as_array)
                .map(|rows| {
                    rows.iter()
                        .enumerate()
                        .map(|(u, row)| {
                            row.as_array()
                                .ok_or_else(|| format!("surface.weights[{u}] 必须是数组"))?
                                .iter()
                                .enumerate()
                                .map(|(v, weight)| {
                                    weight.as_f64().ok_or_else(|| {
                                        format!("surface.weights[{u}][{v}] 必须是数字")
                                    })
                                })
                                .collect::<Result<Vec<_>, _>>()
                        })
                        .collect::<Result<Vec<_>, _>>()
                })
                .transpose()?
                .unwrap_or_default();
            Ok(Surface::Nurbs(NurbsSurface {
                degree_u,
                degree_v,
                knots_u,
                knots_v,
                control_points,
                weights,
                rational: optional_bool(value, "rational"),
                periodic_u: optional_bool(value, "periodic_u"),
                periodic_v: optional_bool(value, "periodic_v"),
            }))
        }
        other => Err(format!("未知曲面类型 {other}")),
    }
}

fn number_array(value: &Value, path: &str) -> Result<Vec<f64>, String> {
    value
        .as_array()
        .ok_or_else(|| format!("{path} 必须是数字数组"))?
        .iter()
        .enumerate()
        .map(|(index, number)| {
            number
                .as_f64()
                .ok_or_else(|| format!("{path}[{index}] 必须是数字"))
        })
        .collect()
}

fn require<'a>(value: &'a Value, key: &str) -> Result<&'a Value, String> {
    value.get(key).ok_or_else(|| format!("params.{key} 缺失"))
}

/// 解析实体 spec（测试几何构造入口）。
fn parse_solid(value: &Value) -> Result<Brep, String> {
    let kind = value
        .get("kind")
        .and_then(Value::as_str)
        .ok_or("solid.kind 缺失")?;
    match kind {
        "box" => {
            let min = json_point(value.get("min").ok_or("solid.min 缺失")?, "solid.min")?;
            let max = json_point(value.get("max").ok_or("solid.max 缺失")?, "solid.max")?;
            box_brep(min, max)
        }
        "cylinder" => {
            let origin = point3(
                value.get("origin").ok_or("solid.origin 缺失")?,
                "solid.origin",
            )?;
            let axis = vec3(value.get("axis").ok_or("solid.axis 缺失")?, "solid.axis")?;
            let x_axis = match value.get("x_axis") {
                Some(x_axis) => vec3(x_axis, "solid.x_axis")?,
                None => Vec3::X,
            };
            cylinder_brep(
                origin,
                axis,
                x_axis,
                number(value, "radius", "solid")?,
                number(value, "height", "solid")?,
            )
        }
        "sphere" => sphere_brep(
            point3(
                value.get("center").ok_or("solid.center 缺失")?,
                "solid.center",
            )?,
            number(value, "radius", "solid")?,
            optional_number(value, "phase").unwrap_or(0.0),
        ),
        "l_prism" => l_prism_brep(),
        "uv_face" => {
            let surface = parse_surface(value.get("surface").ok_or("solid.surface 缺失")?)
                .map_err(|error| format!("solid.surface: {error}"))?;
            let u = number_array(
                value.get("u_range").ok_or("solid.u_range 缺失")?,
                "solid.u_range",
            )?;
            let v = number_array(
                value.get("v_range").ok_or("solid.v_range 缺失")?,
                "solid.v_range",
            )?;
            uv_face_brep(surface, [u[0], u[1]], [v[0], v[1]])
        }
        "plane_rect" => {
            let u = number(value, "u", "solid")?;
            let v = number(value, "v", "solid")?;
            plane_rect_brep(u, v)
        }
        "extrude" => {
            let profile = parse_curve(value.get("profile").ok_or("solid.profile 缺失")?)?;
            let vector = vec3(
                value.get("vector").ok_or("solid.vector 缺失")?,
                "solid.vector",
            )?;
            extrude_solid(&profile, vector)
                .map_err(|error| format!("{}: {}", error.code, error.message))
        }
        "extrude_surface" => {
            let profile = parse_curve(value.get("profile").ok_or("solid.profile 缺失")?)?;
            let vector = vec3(
                value.get("vector").ok_or("solid.vector 缺失")?,
                "solid.vector",
            )?;
            extrude_surface(&profile, vector)
                .map_err(|error| format!("{}: {}", error.code, error.message))
        }
        "revolve" => {
            let profile = parse_curve(value.get("profile").ok_or("solid.profile 缺失")?)?;
            let axis_origin = point3(
                value.get("axis_origin").ok_or("solid.axis_origin 缺失")?,
                "solid.axis_origin",
            )?;
            let axis = vec3(value.get("axis").ok_or("solid.axis 缺失")?, "solid.axis")?;
            let angle = number(value, "angle", "solid")?;
            revolve_solid(&profile, axis_origin, axis, angle)
                .map_err(|error| format!("{}: {}", error.code, error.message))
        }
        "revolve_surface" => {
            let profile = parse_curve(value.get("profile").ok_or("solid.profile 缺失")?)?;
            let axis_origin = point3(
                value.get("axis_origin").ok_or("solid.axis_origin 缺失")?,
                "solid.axis_origin",
            )?;
            let axis = vec3(value.get("axis").ok_or("solid.axis 缺失")?, "solid.axis")?;
            let angle = number(value, "angle", "solid")?;
            revolve_surface(&profile, axis_origin, axis, angle)
                .map_err(|error| format!("{}: {}", error.code, error.message))
        }
        other => Err(format!("未知实体类型 {other}")),
    }
}

fn ops_error(error: geom_ops::OpsError) -> CaseFailure {
    CaseFailure::new(error.code, error.message)
}

fn adv_error(error: AdvError) -> CaseFailure {
    CaseFailure::new(error.code, error.message)
}

fn mesh_metrics(
    map: &mut Metrics,
    mesh: &geom_mesh::Mesh,
    tolerance: f64,
) -> Result<(), CaseFailure> {
    metric_num(map, "area", mesh.area());
    metric_int(map, "triangles", mesh.triangle_count() as i64);
    metric_int(map, "vertices", mesh.vertex_count() as i64);
    let bounds = mesh
        .bounds()
        .ok_or_else(|| CaseFailure::new("mesh.empty", "网格为空"))?;
    metric_num(map, "bounds_diagonal", bounds.min.distance_to(bounds.max));
    let mut edges: std::collections::HashMap<(u32, u32), usize> = std::collections::HashMap::new();
    // 共享边两侧绕向：+1 表示 (a,b) 方向，-1 表示 (b,a) 方向。两个三角形
    // 使用同一条无向边时绕向必须相反（和为 0），否则朝向翻转。
    let mut orientation: std::collections::HashMap<(u32, u32), i32> =
        std::collections::HashMap::new();
    let mut edge_users: std::collections::HashMap<(u32, u32), Vec<usize>> =
        std::collections::HashMap::new();
    for (triangle_index, triangle) in mesh.indices.iter().enumerate() {
        for (a, b) in [
            (triangle[0], triangle[1]),
            (triangle[1], triangle[2]),
            (triangle[2], triangle[0]),
        ] {
            let key = if a < b { (a, b) } else { (b, a) };
            *edges.entry(key).or_insert(0) += 1;
            *orientation.entry(key).or_insert(0) += if a < b { 1 } else { -1 };
            edge_users.entry(key).or_default().push(triangle_index);
        }
    }
    let boundary = edges.values().filter(|count| **count == 1).count();
    let non_manifold = edges.values().filter(|count| **count > 2).count();
    metric_int(map, "boundary_edges", boundary as i64);
    metric_int(map, "non_manifold_edges", non_manifold as i64);
    let mut flipped = vec![false; mesh.indices.len()];
    for (edge, sum) in &orientation {
        if edges.get(edge) == Some(&2) && *sum != 0 {
            for triangle in edge_users.get(edge).into_iter().flatten() {
                flipped[*triangle] = true;
            }
        }
    }
    metric_int(
        map,
        "flipped_triangles",
        flipped.iter().filter(|value| **value).count() as i64,
    );
    metric_int(
        map,
        "degenerate_triangles",
        mesh.indices
            .iter()
            .filter(|triangle| mesh.triangle_area(**triangle) <= tolerance)
            .count() as i64,
    );
    Ok(())
}

/* ═════════════════════════ 构造辅助（仅测试几何） ═════════════════════════ */

fn box_brep(min: [f64; 3], max: [f64; 3]) -> Result<Brep, String> {
    PlanarSolid::box_from_corners(
        Point3::new(min[0], min[1], min[2]),
        Point3::new(max[0], max[1], max[2]),
    )
    .map_err(|error| format!("{}: {}", error.code, error.message))?
    .to_brep()
    .map_err(|error| format!("{}: {}", error.code, error.message))
}

/// 平面矩形面 `[0,u]×[0,v]` 的最小 Brep（pcurve-only 环，和 geom-ops 面编辑
/// 测试同口径；`topology_complete=false`）。
fn plane_rect_brep(u: f64, v: f64) -> Result<Brep, String> {
    let mut brep = Brep::new(1e-9);
    brep.flags.topology_complete = false;
    brep.surfaces.push(Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
    }));
    let corners = [[0.0, 0.0], [u, 0.0], [u, v], [0.0, v]];
    let mut trims = Vec::with_capacity(corners.len());
    for index in 0..corners.len() {
        let start = corners[index];
        let end = corners[(index + 1) % corners.len()];
        let curve = uv_line([start[0], start[1]], [end[0], end[1]]);
        let curve_2d = brep.curves.len();
        brep.curves.push(curve);
        let trim = brep.trims.len();
        brep.trims.push(Trim {
            curve_2d: Some(curve_2d),
            curve_3d: None,
            edge: None,
            reversed: false,
            tolerance: 1e-9,
            start: None,
            end: None,
        });
        trims.push(trim);
    }
    let loop_index = brep.loops.len();
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims,
    });
    brep.faces.push(Face {
        surface: 0,
        loops: vec![loop_index],
        reversed: false,
    });
    Ok(brep)
}

/// 参数矩形面 Brep（topology_complete=false，UV 矩形环，和 geom-mesh 测试
/// 同口径）；用于三角化/曲面面积类算例。
fn uv_face_brep(surface: Surface, u: [f64; 2], v: [f64; 2]) -> Result<Brep, String> {
    let mut brep = Brep::new(1e-9);
    brep.flags.topology_complete = false;
    brep.surfaces.push(surface);
    let corners = [[u[0], v[0]], [u[1], v[0]], [u[1], v[1]], [u[0], v[1]]];
    let mut trims = Vec::with_capacity(corners.len());
    for index in 0..corners.len() {
        let start = corners[index];
        let end = corners[(index + 1) % corners.len()];
        let curve_2d = brep.curves.len();
        brep.curves
            .push(uv_line([start[0], start[1]], [end[0], end[1]]));
        let trim = brep.trims.len();
        brep.trims.push(Trim {
            curve_2d: Some(curve_2d),
            curve_3d: None,
            edge: None,
            reversed: false,
            tolerance: 1e-9,
            start: None,
            end: None,
        });
        trims.push(trim);
    }
    let loop_index = brep.loops.len();
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims,
    });
    brep.faces.push(Face {
        surface: 0,
        loops: vec![loop_index],
        reversed: false,
    });
    Ok(brep)
}

/// L 形棱柱（凹多面体）Brep，和 geom-adv 测试同口径（边长 2、高 1、体积 3）。
fn l_prism_brep() -> Result<Brep, String> {
    let profile = [
        (0.0, 0.0),
        (2.0, 0.0),
        (2.0, 1.0),
        (1.0, 1.0),
        (1.0, 2.0),
        (0.0, 2.0),
    ];
    let mut faces = Vec::new();
    for (height, normal) in [
        (0.0, Vec3::new(0.0, 0.0, -1.0)),
        (1.0, Vec3::new(0.0, 0.0, 1.0)),
    ] {
        let outer: Vec<Point3> = profile
            .iter()
            .map(|(x, y)| Point3::new(*x, *y, height))
            .collect();
        faces.push(
            PlanarFace::new(
                PlaneSurface {
                    origin: Point3::new(0.0, 0.0, height),
                    normal,
                    x_axis: Vec3::X,
                },
                outer,
            )
            .map_err(|error| format!("{}: {}", error.code, error.message))?,
        );
    }
    for index in 0..profile.len() {
        let (x0, y0) = profile[index];
        let (x1, y1) = profile[(index + 1) % profile.len()];
        let normal = Vec3::new(y1 - y0, -(x1 - x0), 0.0)
            .normalized()
            .ok_or("L 形侧面法向退化")?;
        let outer = vec![
            Point3::new(x0, y0, 0.0),
            Point3::new(x1, y1, 0.0),
            Point3::new(x1, y1, 1.0),
            Point3::new(x0, y0, 1.0),
        ];
        faces.push(
            PlanarFace::new(
                PlaneSurface {
                    origin: Point3::new(x0, y0, 0.0),
                    normal,
                    x_axis: Vec3::Z,
                },
                outer,
            )
            .map_err(|error| format!("{}: {}", error.code, error.message))?,
        );
    }
    PlanarSolid::new(faces)
        .map_err(|error| format!("{}: {}", error.code, error.message))?
        .to_brep()
        .map_err(|error| format!("{}: {}", error.code, error.message))
}

/// 在 Brep 里按端点（无序）找边。
fn find_edge(brep: &Brep, first: Point3, second: Point3) -> Result<usize, String> {
    for (index, edge) in brep.edges.iter().enumerate() {
        let (Some(start), Some(end)) = (edge.vertex_start, edge.vertex_end) else {
            continue;
        };
        let start = brep.vertices[start].point;
        let end = brep.vertices[end].point;
        if (start.approx_eq(first, 1e-9) && end.approx_eq(second, 1e-9))
            || (start.approx_eq(second, 1e-9) && end.approx_eq(first, 1e-9))
        {
            return Ok(index);
        }
    }
    Err(format!("找不到边 {first:?} → {second:?}"))
}

/// 找平面法向最接近 `normal` 的面。
fn find_face_by_normal(brep: &Brep, normal: Vec3) -> Result<usize, String> {
    let normal = normal.normalized().ok_or("面法向不能是零向量")?;
    let mut best: Option<(usize, f64)> = None;
    for (index, face) in brep.faces.iter().enumerate() {
        if let Surface::Plane(plane) = &brep.surfaces[face.surface] {
            let Some(plane_normal) = plane.normal.normalized() else {
                continue;
            };
            let dot = plane_normal.dot(normal);
            let better = match best {
                None => true,
                Some((_, best_dot)) => dot > best_dot,
            };
            if better {
                best = Some((index, dot));
            }
        }
    }
    best.map(|(index, _)| index)
        .ok_or_else(|| "Brep 里没有平面面".to_string())
}

/* ── 解析圆柱/球 Brep（面类型 = plane/cylinder/sphere，供曲面布尔与 S-S） ── */

fn uv_line(from: [f64; 2], to: [f64; 2]) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start: Point3::new(from[0], from[1], 0.0),
        end: Point3::new(to[0], to[1], 0.0),
    })
}

fn uv_arc(center: [f64; 2], radius: f64, start: f64, end: f64) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::new(center[0], center[1], 0.0),
        radius,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: start,
        end_angle: end,
    })
}

struct BrepAssembler {
    brep: Brep,
    attributes: Vec<FaceAttributes>,
}

impl BrepAssembler {
    fn new(tolerance: f64) -> Self {
        let mut brep = Brep::new(tolerance);
        brep.flags = BrepFlags {
            solid: true,
            closed: true,
            topology_complete: true,
            periodic_u: None,
            periodic_v: None,
        };
        Self {
            attributes: Vec::new(),
            brep,
        }
    }

    fn vertex(&mut self, point: Point3) -> usize {
        for (index, vertex) in self.brep.vertices.iter().enumerate() {
            if vertex.point.approx_eq(point, 1e-9) {
                return index;
            }
        }
        let index = self.brep.vertices.len();
        self.brep.vertices.push(Vertex {
            point,
            tolerance: self.brep.tolerance,
        });
        index
    }

    fn edge(&mut self, curve: Curve, start: Point3, end: Point3) -> usize {
        let index = self.brep.edges.len();
        let curve_index = self.brep.curves.len();
        self.brep.curves.push(curve);
        let vertex_start = self.vertex(start);
        let vertex_end = self.vertex(end);
        self.brep.edges.push(Edge {
            curve: curve_index,
            vertex_start: Some(vertex_start),
            vertex_end: Some(vertex_end),
            tolerance: self.brep.tolerance,
            domain: None,
        });
        index
    }

    fn face(
        &mut self,
        surface: Surface,
        trims: &[(usize, Curve, bool)],
        natural_domain: Option<NaturalDomain>,
    ) -> usize {
        let surface_index = self.brep.surfaces.len();
        self.brep.surfaces.push(surface);
        let mut trim_indices = Vec::with_capacity(trims.len());
        for (edge, pcurve, reversed) in trims {
            let curve_2d = self.brep.curves.len();
            self.brep.curves.push(pcurve.clone());
            let trim = self.brep.trims.len();
            self.brep.trims.push(Trim {
                curve_2d: Some(curve_2d),
                curve_3d: Some(self.brep.edges[*edge].curve),
                edge: Some(*edge),
                reversed: *reversed,
                tolerance: self.brep.tolerance,
                start: None,
                end: None,
            });
            trim_indices.push(trim);
        }
        let loop_index = self.brep.loops.len();
        self.brep.loops.push(Loop {
            kind: LoopKind::Outer,
            trims: trim_indices,
        });
        let face_index = self.brep.faces.len();
        self.brep.faces.push(Face {
            surface: surface_index,
            loops: vec![loop_index],
            reversed: false,
        });
        self.attributes.push(FaceAttributes {
            natural_domain,
            trim_history: None,
        });
        face_index
    }

    fn finish(self) -> Result<Brep, String> {
        let mut brep = self.brep;
        let face_count = brep.faces.len();
        brep.face_attributes = self.attributes;
        brep.shells.push(Shell {
            faces: (0..face_count).collect(),
            closed: true,
        });
        brep.validate()
            .map_err(|errors| format!("装配出的 Brep 未通过校验：{errors:?}"))?;
        Ok(brep)
    }
}

/// 解析圆柱实体：侧面 `Surface::Cylinder` + 上下平面盘。
fn cylinder_brep(
    origin: Point3,
    axis: Vec3,
    x_axis: Vec3,
    radius: f64,
    height: f64,
) -> Result<Brep, String> {
    use std::f64::consts::TAU;
    let axis = axis.normalized().ok_or("圆柱轴退化")?;
    let y_axis = axis.cross(x_axis).normalized().ok_or("圆柱参考轴退化")?;
    let x_axis = y_axis
        .cross(axis)
        .normalized()
        .ok_or("圆柱参考轴正交化失败")?;
    let top = origin + axis * height;
    let mut assembler = BrepAssembler::new(1e-9);

    // 侧面：底圆（0→2π）、上行母线、顶圆（2π→0，与底圆方向相反）、下行母线。
    let bottom_arc = Curve::Arc(ArcCurve {
        reversed: false,
        center: origin,
        radius,
        normal: axis,
        x_axis,
        start_angle: 0.0,
        end_angle: TAU,
    });
    let top_arc = Curve::Arc(ArcCurve {
        reversed: false,
        center: top,
        radius,
        normal: axis,
        x_axis,
        start_angle: 0.0,
        end_angle: TAU,
    });
    let bottom_point = origin + x_axis * radius;
    let top_point = top + x_axis * radius;
    let bottom_edge = assembler.edge(bottom_arc, bottom_point, bottom_point);
    let top_edge = assembler.edge(top_arc, top_point, top_point);
    let seam_edge = assembler.edge(
        Curve::Line(LineCurve {
            reversed: false,
            start: bottom_point,
            end: top_point,
        }),
        bottom_point,
        top_point,
    );
    let t = TAU;
    assembler.face(
        Surface::Cylinder(CylinderSurface {
            origin,
            axis,
            x_axis,
            radius,
        }),
        &[
            (bottom_edge, uv_line([0.0, 0.0], [t, 0.0]), false),
            (seam_edge, uv_line([0.0, 0.0], [0.0, height]), false),
            (top_edge, uv_line([t, height], [0.0, height]), true),
            (seam_edge, uv_line([0.0, height], [0.0, 0.0]), true),
        ],
        Some(NaturalDomain::new([0.0, t], [0.0, height])),
    );
    // 底盖：法向 -axis，环沿 -axis 看逆时针（= 底圆反向）。
    assembler.face(
        Surface::Plane(PlaneSurface {
            origin,
            normal: -axis,
            x_axis,
        }),
        &[(
            bottom_edge,
            Curve::Arc(ArcCurve {
                reversed: true,
                center: Point3::ORIGIN,
                radius,
                normal: Vec3::Z,
                x_axis: Vec3::X,
                start_angle: 0.0,
                end_angle: t,
            }),
            true,
        )],
        Some(NaturalDomain::new([-radius, radius], [-radius, radius])),
    );
    // 顶盖：法向 +axis，环沿底圆同向。
    assembler.face(
        Surface::Plane(PlaneSurface {
            origin: top,
            normal: axis,
            x_axis,
        }),
        &[(top_edge, uv_arc([0.0, 0.0], radius, 0.0, t), false)],
        Some(NaturalDomain::new([-radius, radius], [-radius, radius])),
    );
    assembler.finish()
}

/// 北/南两个极点球冠（每片 u 覆盖整周、v 到极点）组成的解析球实体。
///
/// 每片是“带接缝的球冠”：接缝边在一个面环里正反各用一次，赤道边由南北
/// 两片共享，因此所有边使用次数都是 2。M6.0 的极点正规化要求球面片 u
/// 跨度 = 2π、v 到达极点；4 片经线球（u 跨度 π/2）不再被接受。
fn sphere_brep(center: Point3, radius: f64, phase: f64) -> Result<Brep, String> {
    use std::f64::consts::{FRAC_PI_2, TAU};
    if !radius.is_finite() || radius <= 0.0 {
        return Err("球半径必须是有限正数".to_string());
    }
    let mut assembler = BrepAssembler::new(1e-9);
    let surface = Surface::Sphere(SphereSurface { center, radius });
    let x_at_phase = Vec3::new(phase.cos(), phase.sin(), 0.0);
    let y_at_phase = Vec3::new(-phase.sin(), phase.cos(), 0.0);
    let equator_point = center + x_at_phase * radius;
    let north_pole = center + Vec3::Z * radius;
    let south_pole = center - Vec3::Z * radius;

    // 赤道圆（整周，方向 phase → phase+2π）。
    let equator_edge = assembler.edge(
        Curve::Arc(ArcCurve {
            reversed: false,
            center,
            radius,
            normal: Vec3::Z,
            x_axis: x_at_phase,
            start_angle: 0.0,
            end_angle: TAU,
        }),
        equator_point,
        equator_point,
    );

    // 北半球：赤道 → 北极 seam（环里正反各一次）+ 赤道边反向。
    let north_seam_edge = assembler.edge(
        Curve::Arc(ArcCurve {
            reversed: false,
            center,
            radius,
            normal: y_at_phase,
            x_axis: x_at_phase,
            start_angle: 0.0,
            end_angle: -FRAC_PI_2,
        }),
        equator_point,
        north_pole,
    );
    assembler.face(
        surface.clone(),
        &[
            (
                north_seam_edge,
                uv_line([phase, 0.0], [phase, FRAC_PI_2]),
                false,
            ),
            (
                north_seam_edge,
                uv_line([phase + TAU, FRAC_PI_2], [phase + TAU, 0.0]),
                true,
            ),
            (
                equator_edge,
                uv_line([phase + TAU, 0.0], [phase, 0.0]),
                true,
            ),
        ],
        Some(NaturalDomain::new([phase, phase + TAU], [0.0, FRAC_PI_2])),
    );

    // 南半球：南极 → 赤道 seam + 赤道边正向。
    let south_seam_edge = assembler.edge(
        Curve::Arc(ArcCurve {
            reversed: false,
            center,
            radius,
            normal: y_at_phase,
            x_axis: x_at_phase,
            start_angle: FRAC_PI_2,
            end_angle: 0.0,
        }),
        south_pole,
        equator_point,
    );
    assembler.face(
        surface,
        &[
            (
                south_seam_edge,
                uv_line([phase, -FRAC_PI_2], [phase, 0.0]),
                false,
            ),
            (
                equator_edge,
                uv_line([phase, 0.0], [phase + TAU, 0.0]),
                false,
            ),
            (
                south_seam_edge,
                uv_line([phase + TAU, 0.0], [phase + TAU, -FRAC_PI_2]),
                true,
            ),
        ],
        Some(NaturalDomain::new([phase, phase + TAU], [-FRAC_PI_2, 0.0])),
    );
    assembler.finish()
}

/* ═════════════════════════ 指标计算（按 feature/op） ═════════════════════════ */

struct CaseFailure {
    code: String,
    message: String,
}

impl CaseFailure {
    fn new(code: impl Into<String>, message: impl Into<String>) -> Self {
        Self {
            code: code.into(),
            message: message.into(),
        }
    }
}

type Metrics = BTreeMap<String, Metric>;

fn metric_num(map: &mut Metrics, key: &str, value: f64) {
    map.insert(key.to_string(), Metric::Num(value));
}
fn metric_int(map: &mut Metrics, key: &str, value: i64) {
    map.insert(key.to_string(), Metric::Int(value));
}
fn metric_bool(map: &mut Metrics, key: &str, value: bool) {
    map.insert(key.to_string(), Metric::Bool(value));
}
fn metric_str(map: &mut Metrics, key: &str, value: &str) {
    map.insert(key.to_string(), Metric::Str(value.to_string()));
}
fn metric_point(map: &mut Metrics, key: &str, value: Point3) {
    map.insert(key.to_string(), Metric::Point(point_array(value)));
}

fn vector_metric(value: Vec3) -> Metric {
    Metric::Point([value.x, value.y, value.z])
}

fn metric_vec(map: &mut Metrics, key: &str, value: Vec3) {
    map.insert(key.to_string(), vector_metric(value));
}

fn curve_param(params: &Value, key: &str) -> Result<f64, CaseFailure> {
    params
        .get(key)
        .and_then(Value::as_f64)
        .ok_or_else(|| CaseFailure::new("case.param", format!("params.{key} 缺失/非数字")))
}

fn surface_uv(params: &Value) -> Result<(f64, f64), CaseFailure> {
    Ok((curve_param(params, "u")?, curve_param(params, "v")?))
}

/* ═════════════════════════ 执行与报告 ═════════════════════════ */

/// 按 feature/op 计算指标。
fn compute_metrics(case: &Case) -> Result<Metrics, CaseFailure> {
    match case.feature.as_str() {
        "nurbs_curve" => eval_nurbs_curve(case),
        "nurbs_surface" => eval_nurbs_surface(case),
        "curve_surface" => eval_curve_surface(case),
        "surface_surface" => eval_surface_surface(case),
        "face_edit" => eval_face_edit(case),
        "construct" => eval_construct(case),
        "sweep" => eval_sweep(case),
        "pipe" => eval_pipe(case),
        "sew_cap" => eval_sew_cap(case),
        "boolean" => eval_boolean(case),
        "blend" => eval_blend(case),
        "offset_curve" => eval_offset_curve(case),
        "tessellation" => eval_tessellation(case),
        "parameterization" => eval_parameterization(case),
        "io_3dm" => eval_io_3dm(case),
        other => Err(CaseFailure::new(
            "corpus.unknown-feature",
            format!("未知 feature {other}"),
        )),
    }
}

/// N/A / pending 算例不做几何计算，但至少验证声明的几何 spec 可解析：
/// 否则“坏参数”会长期潜伏在 N/A 里（P1-2 的 uv_face 就是这样）。
fn validate_declared_geometry(case: &Case) -> Result<(), CaseFailure> {
    let params = &case.params;
    let solid = |value: &Value, path: &str| {
        parse_solid(value).map(|_| ()).map_err(|error| {
            CaseFailure::new("na.geometry", format!("{path} 实体不可解析：{error}"))
        })
    };
    let curve = |value: &Value, path: &str| {
        parse_curve(value).map(|_| ()).map_err(|error| {
            CaseFailure::new("na.geometry", format!("{path} 曲线不可解析：{error}"))
        })
    };
    let surface = |value: &Value, path: &str| {
        parse_surface(value).map(|_| ()).map_err(|error| {
            CaseFailure::new("na.geometry", format!("{path} 曲面不可解析：{error}"))
        })
    };
    if let Some(value) = params.get("solid") {
        solid(value, "params.solid")?;
    }
    if let Some(values) = params.get("solids").and_then(Value::as_array) {
        for (index, value) in values.iter().enumerate() {
            solid(value, &format!("params.solids[{index}]"))?;
        }
    }
    for key in ["curve", "profile", "rail", "rail1", "rail2"] {
        if let Some(value) = params.get(key) {
            curve(value, &format!("params.{key}"))?;
        }
    }
    if let Some(values) = params.get("sections").and_then(Value::as_array) {
        for (index, value) in values.iter().enumerate() {
            curve(value, &format!("params.sections[{index}]"))?;
        }
    }
    if let Some(value) = params.get("surface") {
        surface(value, "params.surface")?;
    }
    // 求交/布尔算例的 first/second 语义随 feature 不同。
    match case.feature.as_str() {
        "curve_surface" => {
            if let Some(value) = params.get("curve") {
                curve(value, "params.curve")?;
            }
            if let Some(value) = params.get("surface") {
                surface(value, "params.surface")?;
            }
        }
        "surface_surface" => {
            for key in ["first", "second"] {
                if let Some(value) = params.get(key) {
                    surface(value, &format!("params.{key}"))?;
                }
            }
        }
        "boolean" => {
            for key in ["first", "second"] {
                if let Some(value) = params.get(key) {
                    solid(value, &format!("params.{key}"))?;
                }
            }
        }
        _ => {}
    }
    Ok(())
}

fn run_case(case: &Case) -> CaseResult {
    let started = Instant::now();
    let kind = case.reference_kind();
    let pending = case.status.as_deref() == Some("pending");
    if pending && kind != "na" {
        return CaseResult {
            id: case.id.clone(),
            feature: case.feature.clone(),
            status: Status::Error,
            actual: Metrics::new(),
            mismatches: Vec::new(),
            error: Some(format!(
                "status:pending 的算例必须 reference.kind=na，实际 {kind:?}"
            )),
            reason: "pending 参考口径错误".into(),
            elapsed: started.elapsed(),
            max_error: 0.0,
        };
    }
    if kind == "na" || pending {
        if let Err(failure) = validate_declared_geometry(case) {
            return CaseResult {
                id: case.id.clone(),
                feature: case.feature.clone(),
                status: Status::Error,
                actual: Metrics::new(),
                mismatches: Vec::new(),
                error: Some(format!("{}: {}", failure.code, failure.message)),
                reason: "N/A/pending 算例的几何参数不可解析".into(),
                elapsed: started.elapsed(),
                max_error: 0.0,
            };
        }
        return CaseResult {
            id: case.id.clone(),
            feature: case.feature.clone(),
            status: Status::Na,
            actual: Metrics::new(),
            mismatches: Vec::new(),
            error: None,
            reason: case
                .reference
                .get("reason")
                .and_then(Value::as_str)
                .unwrap_or("参考值不可用")
                .to_string(),
            elapsed: started.elapsed(),
            max_error: 0.0,
        };
    }
    let computed = compute_metrics(case);
    let elapsed = started.elapsed();
    let mut result = match computed {
        Ok(actual) => {
            if kind == "error" {
                // 期望内核显式拒绝：只比较错误码。
                let expected_code = case
                    .reference
                    .get("values")
                    .and_then(|values| values.get("error_code"))
                    .and_then(Value::as_str)
                    .unwrap_or("");
                CaseResult {
                    id: case.id.clone(),
                    feature: case.feature.clone(),
                    status: Status::Fail,
                    actual,
                    mismatches: Vec::new(),
                    error: None,
                    reason: format!("期望错误 {expected_code}，实际成功"),
                    elapsed,
                    max_error: 0.0,
                }
            } else {
                let values = case.reference.get("values").cloned().unwrap_or(Value::Null);
                let (mut mismatches, mut max_error) =
                    compare_values(&values, &actual, case.tolerance);
                // 顶层 `expect` 是**实现自产**的期望（非外部真值），比较口径与容差相同，
                // 只是 provenance 分开记录（见 `Case::expect` 的文档）。
                if let Some(expect) = &case.expect {
                    let (expect_mismatches, expect_error) =
                        compare_values(expect, &actual, case.tolerance);
                    mismatches.extend(expect_mismatches);
                    max_error = max_error.max(expect_error);
                }
                let status = if mismatches.is_empty() {
                    Status::Pass
                } else {
                    Status::Fail
                };
                CaseResult {
                    id: case.id.clone(),
                    feature: case.feature.clone(),
                    status,
                    actual,
                    mismatches,
                    error: None,
                    reason: String::new(),
                    elapsed,
                    max_error,
                }
            }
        }
        Err(failure) => {
            if kind == "error" {
                let expected_code = case
                    .reference
                    .get("values")
                    .and_then(|values| values.get("error_code"))
                    .and_then(Value::as_str)
                    .unwrap_or("");
                let mut actual = Metrics::new();
                metric_str(&mut actual, "error_code", &failure.code);
                let (mismatches, max_error) = compare_values(
                    case.reference.get("values").unwrap_or(&Value::Null),
                    &actual,
                    Tolerance {
                        relative: 0.0,
                        absolute: 0.0,
                    },
                );
                let status = if expected_code == failure.code && mismatches.is_empty() {
                    Status::Pass
                } else {
                    Status::Fail
                };
                let reason = if status == Status::Pass {
                    String::new()
                } else if expected_code != failure.code {
                    format!(
                        "期望错误 {expected_code}，实际 {}: {}",
                        failure.code, failure.message
                    )
                } else {
                    "期望错误指标不匹配".into()
                };
                CaseResult {
                    id: case.id.clone(),
                    feature: case.feature.clone(),
                    status,
                    actual,
                    mismatches,
                    error: Some(format!("{}: {}", failure.code, failure.message)),
                    reason,
                    elapsed,
                    max_error,
                }
            } else {
                CaseResult {
                    id: case.id.clone(),
                    feature: case.feature.clone(),
                    status: Status::Error,
                    actual: Metrics::new(),
                    mismatches: Vec::new(),
                    error: Some(format!("{}: {}", failure.code, failure.message)),
                    reason: String::new(),
                    elapsed,
                    max_error: 0.0,
                }
            }
        }
    };
    // 成功但参考是 error 的情形在上面已经处理；统一标记。
    if result.status == Status::Fail && result.error.is_none() && result.reason.is_empty() {
        result.reason = "指标超出容差".into();
    }
    result
}

/* ───────────────────────── F1 NURBS 曲线 ───────────────────────── */

fn eval_nurbs_curve(case: &Case) -> Result<Metrics, CaseFailure> {
    let params = &case.params;
    let curve = parse_curve(
        require(params, "curve").map_err(|error| CaseFailure::new("case.curve", error))?,
    )
    .map_err(|error| CaseFailure::new("case.curve", error))?;
    let mut metrics = Metrics::new();
    match case.op.as_str() {
        "curve_eval" => {
            let t = curve_param(params, "t")?;
            let point = evaluate_any(&curve, t)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            metric_point(&mut metrics, "point", point);
        }
        "curve_eval_seeded" => {
            // 固定 seed 的确定性参数组：SplitMix64 与 gen_cases.py 逐位一致。
            let seed = params.get("seed").and_then(Value::as_u64).unwrap_or(0);
            let count = params.get("count").and_then(Value::as_u64).unwrap_or(16) as usize;
            if count == 0 || count > 4096 {
                return Err(CaseFailure::new(
                    "case.count",
                    format!("params.count 必须在 1..=4096，实际 {count}"),
                ));
            }
            let domain = geom_nurbs::any_domain(&curve)
                .ok_or_else(|| CaseFailure::new("corpus.domain", "曲线没有有限自然域"))?;
            let mut state = seed;
            let mut checksum = [0.0_f64; 3];
            let mut parameter_sum = 0.0_f64;
            for _ in 0..count {
                state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
                let mut z = state;
                z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
                z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
                z ^= z >> 31;
                let fraction = (z >> 11) as f64 / (1u64 << 53) as f64;
                let t = domain[0] + fraction * (domain[1] - domain[0]);
                let point = evaluate_any(&curve, t)
                    .map_err(|error| CaseFailure::new(error.code, error.message))?;
                checksum[0] += point.x;
                checksum[1] += point.y;
                checksum[2] += point.z;
                parameter_sum += t;
            }
            metric_num(&mut metrics, "checksum_x", checksum[0]);
            metric_num(&mut metrics, "checksum_y", checksum[1]);
            metric_num(&mut metrics, "checksum_z", checksum[2]);
            metric_num(&mut metrics, "parameter_sum", parameter_sum);
            metric_int(&mut metrics, "point_count", count as i64);
        }
        "curve_derivatives" => {
            let t = curve_param(params, "t")?;
            let order = params.get("order").and_then(Value::as_u64).unwrap_or(2) as usize;
            let derivatives = derivatives_any(&curve, t, order.max(2))
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            metric_vec(&mut metrics, "d1", derivatives[1]);
            if derivatives.len() > 2 {
                metric_vec(&mut metrics, "d2", derivatives[2]);
            }
        }
        "curve_arc_length" => {
            let length = arc_length_any(&curve, 1e-13)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            metric_num(&mut metrics, "length", length);
        }
        "curve_closest" => {
            let target = point3(
                require(params, "point").map_err(|error| CaseFailure::new("case.point", error))?,
                "params.point",
            )
            .map_err(|error| CaseFailure::new("case.point", error))?;
            let options = ProjectionOptions::default();
            let projection = match &curve {
                Curve::Ellipse(ellipse) => {
                    geom_nurbs::ellipse::closest_point(ellipse, target, options)
                }
                Curve::PolyCurve(polycurve) => {
                    geom_nurbs::polycurve::closest_point(polycurve, target, options)
                }
                _ => {
                    let nurbs = geom_nurbs::to_nurbs(&curve)
                        .map_err(|error| CaseFailure::new(error.code, error.message))?;
                    geom_nurbs::closest_point(&nurbs, target, options)
                }
            }
            .map_err(|error| CaseFailure::new(error.code, error.message))?;
            metric_num(&mut metrics, "parameter", projection.parameter);
            metric_num(&mut metrics, "distance", projection.distance);
            metric_point(&mut metrics, "point", projection.point);
        }
        "curve_domain" => {
            let domain = geom_nurbs::any_domain(&curve)
                .ok_or_else(|| CaseFailure::new("corpus.domain", "曲线没有有限自然域"))?;
            metrics.insert("domain".into(), Metric::Point([domain[0], domain[1], 0.0]));
            metric_bool(&mut metrics, "periodic", curve.is_periodic());
            metric_str(&mut metrics, "kind", curve.kind());
        }
        "curve_typed" => {
            let nurbs = geom_nurbs::to_nurbs(&curve)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            let typed = typed_from_nurbs(&nurbs, 1e-9);
            metric_str(
                &mut metrics,
                "typed_kind",
                typed.as_ref().map_or("none", |curve| curve.kind()),
            );
        }
        "intersect_curves" => {
            let second = parse_curve(
                require(params, "second")
                    .map_err(|error| CaseFailure::new("case.second", error))?,
            )
            .map_err(|error| CaseFailure::new("case.second", error))?;
            let first_nurbs = geom_nurbs::to_nurbs(&curve)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            let second_nurbs = geom_nurbs::to_nurbs(&second)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            let options = IntersectionOptions {
                tolerance: optional_number(params, "tolerance").unwrap_or(1e-9),
                polyline_chord_tolerance: optional_number(params, "chord_tolerance")
                    .unwrap_or(1e-4),
                ..IntersectionOptions::default()
            };
            let hits = intersect_curves(&first_nurbs, &second_nurbs, options)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            metric_int(&mut metrics, "hit_count", hits.len() as i64);
            let mut points: Vec<[f64; 3]> =
                hits.iter().map(|hit| point_array(hit.point_a)).collect();
            points.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
            metrics.insert("points".into(), Metric::Points(points));
            metric_num(
                &mut metrics,
                "residual",
                hits.iter().map(|hit| hit.distance).fold(0.0_f64, f64::max),
            );
            metric_bool(
                &mut metrics,
                "all_converged",
                hits.iter().all(|hit| hit.distance <= options.tolerance),
            );
        }
        "curve_split" => {
            let parameter = curve_param(params, "parameter")?;
            let (left, right) = split_curve(&curve, parameter)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            let left_domain = geom_nurbs::any_domain(&left)
                .ok_or_else(|| CaseFailure::new("param.domain", "左段没有有限域"))?;
            let right_domain = geom_nurbs::any_domain(&right)
                .ok_or_else(|| CaseFailure::new("param.domain", "右段没有有限域"))?;
            metric_num(
                &mut metrics,
                "left_length",
                arc_length_any(&left, 1e-13)
                    .map_err(|error| CaseFailure::new(error.code, error.message))?,
            );
            metric_num(
                &mut metrics,
                "right_length",
                arc_length_any(&right, 1e-13)
                    .map_err(|error| CaseFailure::new(error.code, error.message))?,
            );
            metric_point(
                &mut metrics,
                "left_end",
                evaluate_any(&left, left_domain[1])
                    .map_err(|error| CaseFailure::new(error.code, error.message))?,
            );
            metric_point(
                &mut metrics,
                "right_start",
                evaluate_any(&right, right_domain[0])
                    .map_err(|error| CaseFailure::new(error.code, error.message))?,
            );
        }
        "curve_trim" => {
            let start = curve_param(params, "start")?;
            let end = curve_param(params, "end")?;
            let mode = match params.get("mode").and_then(Value::as_str) {
                Some("remove") => TrimMode::Remove,
                _ => TrimMode::Keep,
            };
            let pieces = trim_curve(&curve, start, end, mode)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            metric_int(&mut metrics, "piece_count", pieces.len() as i64);
            let mut total_length = 0.0;
            for piece in &pieces {
                total_length += arc_length_any(piece, 1e-13)
                    .map_err(|error| CaseFailure::new(error.code, error.message))?;
            }
            metric_num(&mut metrics, "total_length", total_length);
            if let Some(first) = pieces.first() {
                let domain = geom_nurbs::any_domain(first)
                    .ok_or_else(|| CaseFailure::new("param.domain", "trim 段没有有限域"))?;
                metric_point(
                    &mut metrics,
                    "first_start",
                    evaluate_any(first, domain[0])
                        .map_err(|error| CaseFailure::new(error.code, error.message))?,
                );
            }
            if let Some(last) = pieces.last() {
                let domain = geom_nurbs::any_domain(last)
                    .ok_or_else(|| CaseFailure::new("param.domain", "trim 段没有有限域"))?;
                metric_point(
                    &mut metrics,
                    "last_end",
                    evaluate_any(last, domain[1])
                        .map_err(|error| CaseFailure::new(error.code, error.message))?,
                );
            }
        }
        "curve_extend" => {
            let length = curve_param(params, "length")?;
            let side = match params.get("side").and_then(Value::as_str) {
                Some("start") => CurveEnd::Start,
                _ => CurveEnd::End,
            };
            let mode = match params.get("mode").and_then(Value::as_str) {
                Some("curvature") => ExtendMode::Curvature,
                _ => ExtendMode::Tangent,
            };
            let extended = extend_curve(&curve, length, side, mode)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            let domain = geom_nurbs::any_domain(&extended)
                .ok_or_else(|| CaseFailure::new("param.domain", "延伸后没有有限域"))?;
            metric_num(
                &mut metrics,
                "length_after",
                arc_length_any(&extended, 1e-13)
                    .map_err(|error| CaseFailure::new(error.code, error.message))?,
            );
            metric_point(
                &mut metrics,
                "start_point",
                evaluate_any(&extended, domain[0])
                    .map_err(|error| CaseFailure::new(error.code, error.message))?,
            );
            metric_point(
                &mut metrics,
                "end_point",
                evaluate_any(&extended, domain[1])
                    .map_err(|error| CaseFailure::new(error.code, error.message))?,
            );
            metric_str(&mut metrics, "kind", extended.kind());
        }
        "curve_join" => {
            let second = parse_curve(
                require(params, "second")
                    .map_err(|error| CaseFailure::new("case.second", error))?,
            )
            .map_err(|error| CaseFailure::new("case.second", error))?;
            let tolerance = optional_number(params, "tolerance").unwrap_or(1e-9);
            let joined = join_curves(&curve, &second, tolerance)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            let domain = geom_nurbs::any_domain(&joined)
                .ok_or_else(|| CaseFailure::new("param.domain", "join 结果没有有限域"))?;
            metric_num(
                &mut metrics,
                "length",
                arc_length_any(&joined, 1e-13)
                    .map_err(|error| CaseFailure::new(error.code, error.message))?,
            );
            metric_str(&mut metrics, "kind", joined.kind());
            metric_bool(
                &mut metrics,
                "closed",
                curve_is_closed(&joined, 1e-9)
                    .map_err(|error| CaseFailure::new(error.code, error.message))?,
            );
            metric_point(
                &mut metrics,
                "start_point",
                evaluate_any(&joined, domain[0])
                    .map_err(|error| CaseFailure::new(error.code, error.message))?,
            );
            metric_point(
                &mut metrics,
                "end_point",
                evaluate_any(&joined, domain[1])
                    .map_err(|error| CaseFailure::new(error.code, error.message))?,
            );
        }
        "curve_reverse" => {
            let reversed_curve = reverse_curve(&curve)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            metric_bool(&mut metrics, "reversed", reversed_curve.reversed());
            metric_str(&mut metrics, "kind", reversed_curve.kind());
            metric_num(
                &mut metrics,
                "length",
                arc_length_any(&reversed_curve, 1e-13)
                    .map_err(|error| CaseFailure::new(error.code, error.message))?,
            );
        }
        "curve_tangent" => {
            let t = curve_param(params, "t")?;
            let tangent = curve_tangent(&curve, t)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            metric_vec(&mut metrics, "tangent", tangent);
        }
        other => {
            return Err(CaseFailure::new(
                "corpus.unknown-op",
                format!("nurbs_curve 未知 op {other}"),
            ))
        }
    }
    Ok(metrics)
}

/* ───────────────────────── F2 NURBS 曲面 ───────────────────────── */

fn eval_nurbs_surface(case: &Case) -> Result<Metrics, CaseFailure> {
    let params = &case.params;
    let surface = parse_surface(
        require(params, "surface").map_err(|error| CaseFailure::new("case.surface", error))?,
    )
    .map_err(|error| CaseFailure::new("case.surface", error))?;
    let mut metrics = Metrics::new();
    match case.op.as_str() {
        "surface_eval" => {
            let (u, v) = surface_uv(params)?;
            let point = evaluate_surface(&surface, u, v)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            metric_point(&mut metrics, "point", point);
        }
        "surface_partials" => {
            let (u, v) = surface_uv(params)?;
            let partials = surface_derivatives(&surface, u, v)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            metric_point(&mut metrics, "point", partials.point);
            metric_vec(&mut metrics, "du", partials.du);
            metric_vec(&mut metrics, "dv", partials.dv);
            let normal = partials.du.cross(partials.dv);
            match normal.normalized() {
                Some(normal) => metric_vec(&mut metrics, "normal", normal),
                None => metric_str(&mut metrics, "normal", "undefined"),
            }
        }
        "surface_normal" => {
            let (u, v) = surface_uv(params)?;
            let normal = surface_normal(&surface, u, v)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            match normal {
                Some(normal) => metric_vec(&mut metrics, "normal", normal),
                None => metric_str(&mut metrics, "normal", "undefined"),
            }
        }
        "surface_area" => {
            let u_range = params
                .get("u_range")
                .map(|range| number_array(range, "params.u_range"))
                .transpose()
                .map_err(|error| CaseFailure::new("case.u_range", error))?
                .map(|range| [range[0], range[1]]);
            let v_range = params
                .get("v_range")
                .map(|range| number_array(range, "params.v_range"))
                .transpose()
                .map_err(|error| CaseFailure::new("case.v_range", error))?
                .map(|range| [range[0], range[1]]);
            let tolerance = optional_number(params, "integration_tolerance").unwrap_or(1e-12);
            let area = surface_area(&surface, u_range, v_range, tolerance)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            metric_num(&mut metrics, "area", area);
        }
        "surface_domain" => {
            let domain = surface_domain(&surface);
            let (periodic_u, periodic_v) = surface.periodic();
            metric_bool(&mut metrics, "periodic_u", periodic_u);
            metric_bool(&mut metrics, "periodic_v", periodic_v);
            if let Some((u, v)) = domain {
                if u[0].is_finite() && u[1].is_finite() {
                    metric_num(&mut metrics, "u0", u[0]);
                    metric_num(&mut metrics, "u1", u[1]);
                }
                if v[0].is_finite() && v[1].is_finite() {
                    metric_num(&mut metrics, "v0", v[0]);
                    metric_num(&mut metrics, "v1", v[1]);
                }
            }
            metric_bool(
                &mut metrics,
                "domain_is_natural",
                surface_domain_is_natural(&surface),
            );
        }
        "surface_offset" => {
            let distance = curve_param(params, "distance")?;
            let domain = match (params.get("u_range"), params.get("v_range")) {
                (Some(u_range), Some(v_range)) => {
                    let u = number_array(u_range, "params.u_range")
                        .map_err(|error| CaseFailure::new("case.u_range", error))?;
                    let v = number_array(v_range, "params.v_range")
                        .map_err(|error| CaseFailure::new("case.v_range", error))?;
                    Some(([u[0], u[1]], [v[0], v[1]]))
                }
                _ => None,
            };
            let options = SurfaceOffsetOptions {
                domain,
                tolerance: optional_number(params, "tolerance").unwrap_or(1e-6),
                ..SurfaceOffsetOptions::default()
            };
            let report = offset_surface_report(&surface, distance, &options).map_err(ops_error)?;
            metric_num(
                &mut metrics,
                "area",
                face_area(&report.brep, 0, 1e-9).map_err(ops_error)?,
            );
            metric_str(&mut metrics, "surface_kind", report.surface.kind());
            metric_bool(&mut metrics, "is_approximate", report.is_approximate);
            metric_num(&mut metrics, "max_error", report.max_error);
            metric_bool(
                &mut metrics,
                "warnings_nonempty",
                !report.warnings.is_empty(),
            );
            if let Surface::Plane(plane) = &report.surface {
                metric_point(&mut metrics, "origin", plane.origin);
            }
            if let Surface::Cylinder(cylinder) = &report.surface {
                metric_num(&mut metrics, "radius", cylinder.radius);
            }
            // 偏移位置自检：在参数域中心求值，断言偏移面真的移动了 distance
            // （只看 area/kind 时，“返回原面拟合”也能通过）。
            if let Some((u_range, v_range)) = domain {
                let u = 0.5 * (u_range[0] + u_range[1]);
                let v = 0.5 * (v_range[0] + v_range[1]);
                let point = evaluate_surface(&report.surface, u, v)
                    .map_err(|error| CaseFailure::new(error.code, error.message))?;
                metric_point(&mut metrics, "point", point);
            }
        }
        other => {
            return Err(CaseFailure::new(
                "corpus.unknown-op",
                format!("nurbs_surface 未知 op {other}"),
            ))
        }
    }
    Ok(metrics)
}

/* ───────────────────────── 其余 feature（逐步实现） ───────────────────────── */

/* ───────────────────────── F3 曲线-曲面求交 ───────────────────────── */

fn eval_curve_surface(case: &Case) -> Result<Metrics, CaseFailure> {
    let params = &case.params;
    let curve = parse_curve(
        require(params, "curve").map_err(|error| CaseFailure::new("case.curve", error))?,
    )
    .map_err(|error| CaseFailure::new("case.curve", error))?;
    let surface = parse_surface(
        require(params, "surface").map_err(|error| CaseFailure::new("case.surface", error))?,
    )
    .map_err(|error| CaseFailure::new("case.surface", error))?;
    let mut metrics = Metrics::new();
    match case.op.as_str() {
        "project_along_direction" => {
            let direction = vec3(
                require(params, "direction")
                    .map_err(|error| CaseFailure::new("case.direction", error))?,
                "direction",
            )
            .map_err(|error| CaseFailure::new("case.direction", error))?;
            let options = AlongProjectionOptions {
                tolerance: optional_number(params, "tolerance").unwrap_or(1e-7),
                ..AlongProjectionOptions::default()
            };
            let report = project_curve_to_surface_along(&curve, &surface, direction, &options)
                .map_err(ops_error)?;
            let selected: Vec<_> = report
                .samples
                .iter()
                .filter_map(|sample| sample.selected_hit())
                .collect();
            metric_int(&mut metrics, "sample_count", report.samples.len() as i64);
            metric_int(&mut metrics, "selected_count", selected.len() as i64);
            metric_num(&mut metrics, "max_residual", report.max_residual);
            metric_bool(
                &mut metrics,
                "warnings_nonempty",
                !report.warnings.is_empty(),
            );
            if let Some(first) = selected.first() {
                metric_point(&mut metrics, "first_point", first.point);
            }
            if let Some(last) = selected.last() {
                metric_point(&mut metrics, "last_point", last.point);
            }
            Ok(metrics)
        }
        "project_curve_to_surface" => {
            let options = SurfaceProjectionOptions {
                tolerance: optional_number(params, "tolerance").unwrap_or(1e-7),
                ..SurfaceProjectionOptions::default()
            };
            let report = project_curve_to_surface(&curve, &surface, &options).map_err(ops_error)?;
            metric_int(&mut metrics, "sample_count", report.samples.len() as i64);
            metric_num(&mut metrics, "max_residual", report.max_residual);
            metric_bool(
                &mut metrics,
                "warnings_nonempty",
                !report.warnings.is_empty(),
            );
            if let Some(first) = report.samples.first() {
                metric_point(&mut metrics, "first_point", first.point);
            }
            if let Some(last) = report.samples.last() {
                metric_point(&mut metrics, "last_point", last.point);
            }
            Ok(metrics)
        }
        "cs_intersection" => {
            let tolerance = optional_number(params, "tolerance").unwrap_or(1e-9);
            let options = IntersectOptions {
                tolerance,
                ..IntersectOptions::default()
            };
            let report = intersect_curve_surface_report(&curve, &surface, &options)
                .map_err(|error| CaseFailure::new("cs.error", format!("{error:?}")))?;
            let mut metrics = Metrics::new();
            metric_int(&mut metrics, "hit_count", report.hits.len() as i64);
            let mut points: Vec<[f64; 3]> = report
                .hits
                .iter()
                .map(|hit| point_array(hit.point))
                .collect();
            points.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
            metrics.insert("points".into(), Metric::Points(points));
            let residual = report
                .hits
                .iter()
                .map(|hit| hit.residual)
                .fold(0.0_f64, f64::max);
            metric_num(&mut metrics, "residual", residual);
            metric_bool(
                &mut metrics,
                "transverse_first",
                report.hits.first().is_some_and(|hit| hit.transverse),
            );
            metric_bool(
                &mut metrics,
                "all_converged",
                report.hits.iter().all(|hit| hit.converged),
            );
            metric_bool(
                &mut metrics,
                "warnings_nonempty",
                !report.warnings.is_empty(),
            );
            Ok(metrics)
        }
        other => Err(CaseFailure::new(
            "corpus.unknown-op",
            format!("curve_surface 未知 op {other}"),
        )),
    }
}

/* ───────────────────────── F4 曲面-曲面求交 ───────────────────────── */

fn eval_surface_surface(case: &Case) -> Result<Metrics, CaseFailure> {
    let params = &case.params;
    let first = parse_surface(
        require(params, "first").map_err(|error| CaseFailure::new("case.first", error))?,
    )
    .map_err(|error| CaseFailure::new("case.first", error))?;
    let second = parse_surface(
        require(params, "second").map_err(|error| CaseFailure::new("case.second", error))?,
    )
    .map_err(|error| CaseFailure::new("case.second", error))?;
    match case.op.as_str() {
        "ss_intersection" => {
            let tolerance = optional_number(params, "tolerance").unwrap_or(1e-8);
            let options = SsOptions {
                tolerance,
                ..SsOptions::default()
            };
            let result: SsResult = intersect_surface_surface(&first, &second, &options);
            let mut metrics = Metrics::new();
            metric_bool(&mut metrics, "supported", result.supported);
            metric_int(&mut metrics, "curve_count", result.curves.len() as i64);
            let first_curve = result.curves.first();
            metric_str(
                &mut metrics,
                "kind_first",
                first_curve.map_or("none", |curve| curve.kind.as_str()),
            );
            metric_bool(
                &mut metrics,
                "closed_first",
                first_curve.is_some_and(|curve| curve.closed),
            );
            metric_bool(
                &mut metrics,
                "bounded_first",
                first_curve.is_some_and(|curve| curve.bounded),
            );
            let length_max = result
                .curves
                .iter()
                .map(|curve| curve.length)
                .fold(0.0_f64, f64::max);
            metric_num(&mut metrics, "length", length_max);
            let max_distance = result
                .curves
                .iter()
                .map(|curve| curve.max_distance)
                .fold(0.0_f64, f64::max);
            metric_num(&mut metrics, "max_distance", max_distance);
            // 所有采样点必须同时落在两张曲面上；用残差上界代替点坐标比较。
            let mut points: Vec<[f64; 3]> = result
                .curves
                .iter()
                .filter_map(|curve| curve.points.first())
                .map(|sample| point_array(sample.point))
                .collect();
            points.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
            metrics.insert("points".into(), Metric::Points(points));
            metric_bool(
                &mut metrics,
                "warnings_nonempty",
                !result.warnings.is_empty(),
            );
            Ok(metrics)
        }
        other => Err(CaseFailure::new(
            "corpus.unknown-op",
            format!("surface_surface 未知 op {other}"),
        )),
    }
}
/* ───────────────────────── F5 trim / untrim / hole / split / join ───────────────────────── */

fn case_face(brep: &Brep, params: &Value) -> Result<usize, CaseFailure> {
    if let Some(face) = params.get("face").and_then(Value::as_u64) {
        return Ok(face as usize);
    }
    match params.get("face_normal") {
        Some(value) => {
            let normal = vec3(value, "params.face_normal")
                .map_err(|error| CaseFailure::new("case.face", error))?;
            find_face_by_normal(brep, normal).map_err(|error| CaseFailure::new("case.face", error))
        }
        None => Ok(0),
    }
}

fn trim_options(params: &Value) -> TrimOptions {
    let side = match params.get("side").and_then(Value::as_str) {
        Some("left") => TrimSide::Left,
        _ => TrimSide::Right,
    };
    TrimOptions {
        side,
        tolerance: 1e-6,
        chord_tolerance: 1e-6,
    }
}

/// 面编辑结果的拓扑契约指标（K4 F2）。
///
/// 硬校验 `Brep::validate()`：任何面编辑返回矛盾拓扑都算算例失败，而不是
/// 只比较几个指标。随后输出 flags/shells 一致性指标供算例引用。
fn face_edit_topology_metrics(map: &mut Metrics, brep: &Brep) -> Result<(), CaseFailure> {
    brep.validate()
        .map_err(|errors| CaseFailure::new("topology.invalid", format!("{errors}")))?;
    let shells_closed = !brep.shells.is_empty() && brep.shells.iter().all(|shell| shell.closed);
    let expected_closed = if brep.shells.is_empty() {
        false
    } else {
        shells_closed
    };
    metric_bool(map, "valid", true);
    metric_bool(map, "closed", brep.flags.closed);
    metric_bool(map, "solid", brep.flags.solid);
    metric_bool(map, "shells_closed", shells_closed);
    metric_bool(
        map,
        "flags_match_shells",
        brep.flags.closed == expected_closed && brep.flags.solid == brep.flags.closed,
    );
    metric_int(map, "naked_edges", naked_edges(brep).len() as i64);
    metric_int(map, "face_count", brep.faces.len() as i64);
    metric_int(
        map,
        "non_manifold_edges",
        edge_trim_counts(brep)
            .iter()
            .filter(|count| **count > 2)
            .count() as i64,
    );
    Ok(())
}

fn eval_face_edit(case: &Case) -> Result<Metrics, CaseFailure> {
    let params = &case.params;
    let mut metrics = Metrics::new();
    match case.op.as_str() {
        "trim_face" => {
            let brep = parse_solid(
                require(params, "solid").map_err(|error| CaseFailure::new("case.solid", error))?,
            )
            .map_err(|error| CaseFailure::new("case.solid", error))?;
            let face = case_face(&brep, params)?;
            let curve = parse_curve(
                require(params, "curve").map_err(|error| CaseFailure::new("case.curve", error))?,
            )
            .map_err(|error| CaseFailure::new("case.curve", error))?;
            let result = trim_face(
                &brep,
                face,
                &TrimCurve::Curve3d(curve),
                &trim_options(params),
            )
            .map_err(ops_error)?;
            metric_num(
                &mut metrics,
                "area",
                face_area(&result, face, 1e-9).map_err(ops_error)?,
            );
            face_edit_topology_metrics(&mut metrics, &result)?;
        }
        "untrim_face" => {
            let brep = parse_solid(
                require(params, "solid").map_err(|error| CaseFailure::new("case.solid", error))?,
            )
            .map_err(|error| CaseFailure::new("case.solid", error))?;
            let face = case_face(&brep, params)?;
            let curve = parse_curve(
                require(params, "curve").map_err(|error| CaseFailure::new("case.curve", error))?,
            )
            .map_err(|error| CaseFailure::new("case.curve", error))?;
            let trimmed = trim_face(
                &brep,
                face,
                &TrimCurve::Curve3d(curve),
                &trim_options(params),
            )
            .map_err(ops_error)?;
            let report = untrim_face(&trimmed, face, 1e-7).map_err(ops_error)?;
            metric_num(&mut metrics, "area_before", report.area_before);
            metric_num(&mut metrics, "area_after", report.area_after);
            metric_bool(
                &mut metrics,
                "restored_from_history",
                report.restored_from_history,
            );
            face_edit_topology_metrics(&mut metrics, &report.brep)?;
        }
        "add_circle_hole" => {
            let brep = parse_solid(
                require(params, "solid").map_err(|error| CaseFailure::new("case.solid", error))?,
            )
            .map_err(|error| CaseFailure::new("case.solid", error))?;
            let face = case_face(&brep, params)?;
            let center = point3(
                require(params, "center")
                    .map_err(|error| CaseFailure::new("case.center", error))?,
                "center",
            )
            .map_err(|error| CaseFailure::new("case.center", error))?;
            let face_normal = match &brep.surfaces[brep.faces[face].surface] {
                Surface::Plane(plane) => plane.normal,
                _ => Vec3::Z,
            };
            let hole_normal = match params.get("hole_normal") {
                Some(value) => vec3(value, "hole_normal")
                    .map_err(|error| CaseFailure::new("case.hole_normal", error))?,
                None => face_normal,
            };
            let radius = curve_param(params, "radius")?;
            let result = add_circle_hole(
                &brep,
                face,
                center,
                hole_normal,
                radius,
                &HoleOptions::default(),
            )
            .map_err(ops_error)?;
            metric_num(
                &mut metrics,
                "area",
                face_area(&result, face, 1e-9).map_err(ops_error)?,
            );
            metric_int(
                &mut metrics,
                "face_loop_count",
                result.faces[face].loops.len() as i64,
            );
            face_edit_topology_metrics(&mut metrics, &result)?;
        }
        "add_hole" => {
            let brep = parse_solid(
                require(params, "solid").map_err(|error| CaseFailure::new("case.solid", error))?,
            )
            .map_err(|error| CaseFailure::new("case.solid", error))?;
            let face = case_face(&brep, params)?;
            let curve = parse_curve(
                require(params, "curve").map_err(|error| CaseFailure::new("case.curve", error))?,
            )
            .map_err(|error| CaseFailure::new("case.curve", error))?;
            let result =
                add_hole(&brep, face, &curve, &HoleOptions::default()).map_err(ops_error)?;
            metric_num(
                &mut metrics,
                "area",
                face_area(&result, face, 1e-9).map_err(ops_error)?,
            );
            metric_int(
                &mut metrics,
                "face_loop_count",
                result.faces[face].loops.len() as i64,
            );
            face_edit_topology_metrics(&mut metrics, &result)?;
        }
        "split_face" => {
            let brep = parse_solid(
                require(params, "solid").map_err(|error| CaseFailure::new("case.solid", error))?,
            )
            .map_err(|error| CaseFailure::new("case.solid", error))?;
            let face = case_face(&brep, params)?;
            let direction = match params.get("direction").and_then(Value::as_str) {
                Some("v") => SplitDirection::V,
                _ => SplitDirection::U,
            };
            let parameter = curve_param(params, "parameter")?;
            let report = split_face(
                &brep,
                face,
                &SplitSpec::Isoparametric {
                    direction,
                    parameter,
                },
                &SplitOptions::default(),
            )
            .map_err(ops_error)?;
            metric_num(
                &mut metrics,
                "area_a",
                face_area(&report.brep, report.face_a, 1e-9).map_err(ops_error)?,
            );
            metric_num(
                &mut metrics,
                "area_b",
                face_area(&report.brep, report.face_b, 1e-9).map_err(ops_error)?,
            );
            metric_int(&mut metrics, "face_count", report.brep.faces.len() as i64);
            metric_bool(
                &mut metrics,
                "shares_edge",
                report
                    .brep
                    .trims
                    .iter()
                    .filter(|trim| trim.edge == Some(report.shared_edge))
                    .count()
                    == 2,
            );
            face_edit_topology_metrics(&mut metrics, &report.brep)?;
        }
        "join_faces" => {
            let brep = parse_solid(
                require(params, "solid").map_err(|error| CaseFailure::new("case.solid", error))?,
            )
            .map_err(|error| CaseFailure::new("case.solid", error))?;
            let face = case_face(&brep, params)?;
            let direction = match params.get("direction").and_then(Value::as_str) {
                Some("v") => SplitDirection::V,
                _ => SplitDirection::U,
            };
            let parameter = curve_param(params, "parameter")?;
            let split = split_face(
                &brep,
                face,
                &SplitSpec::Isoparametric {
                    direction,
                    parameter,
                },
                &SplitOptions::default(),
            )
            .map_err(ops_error)?;
            let report =
                join_faces(&split.brep, split.face_a, split.face_b, 1e-7).map_err(ops_error)?;
            metric_num(&mut metrics, "area_before", report.area_before);
            metric_num(&mut metrics, "area_after", report.area_after);
            face_edit_topology_metrics(&mut metrics, &report.brep)?;
        }
        "explode" => {
            let brep = parse_solid(
                require(params, "solid").map_err(|error| CaseFailure::new("case.solid", error))?,
            )
            .map_err(|error| CaseFailure::new("case.solid", error))?;
            let parts = geom_ops::explode(&brep).map_err(ops_error)?;
            metric_int(&mut metrics, "part_count", parts.len() as i64);
            let mut total = 0.0;
            for part in &parts {
                total += face_area(part, 0, 1e-9).map_err(ops_error)?;
            }
            metric_num(&mut metrics, "total_area", total);
            metric_bool(
                &mut metrics,
                "all_single_face",
                parts.iter().all(|part| part.faces.len() == 1),
            );
            let all_valid = parts.iter().all(|part| part.validate().is_ok());
            let all_open = parts.iter().all(|part| {
                !part.flags.closed
                    && !part.flags.solid
                    && part.shells.iter().all(|shell| !shell.closed)
            });
            metric_bool(&mut metrics, "all_valid", all_valid);
            metric_bool(&mut metrics, "all_open", all_open);
        }
        other => {
            return Err(CaseFailure::new(
                "corpus.unknown-op",
                format!("face_edit 未知 op {other}"),
            ))
        }
    }
    Ok(metrics)
}

/* ───────────────────────── F6 extrude / revolve / loft ───────────────────────── */

/// Brep 拓扑契约：`validate()` 是否通过 + 非流形边（被 >2 条 trim 使用）。
///
/// 对开放/闭合、实体/曲面都适用；失败时输出 `valid=false` 让参考断言失败，
/// 而不是在 runner 里 panic（便于报告区分“拓扑坏”与“内核报错”）。
fn brep_topology_metrics(map: &mut Metrics, brep: &Brep) {
    metric_bool(map, "valid", brep.validate().is_ok());
    metric_int(
        map,
        "non_manifold_edges",
        edge_trim_counts(brep)
            .iter()
            .filter(|count| **count > 2)
            .count() as i64,
    );
}

fn solid_metrics(map: &mut Metrics, brep: &Brep, tolerance: f64) -> Result<(), CaseFailure> {
    metric_num(
        map,
        "volume",
        solid_volume(brep, tolerance).map_err(ops_error)?,
    );
    metric_num(map, "area", solid_area(brep, tolerance).map_err(ops_error)?);
    metric_int(map, "naked_edges", naked_edges(brep).len() as i64);
    metric_int(map, "face_count", brep.faces.len() as i64);
    metric_bool(map, "closed", brep.flags.closed);
    metric_bool(map, "solid", brep.flags.solid);
    brep_topology_metrics(map, brep);
    Ok(())
}

fn any_metrics(map: &mut Metrics, brep: &Brep, tolerance: f64) -> Result<(), CaseFailure> {
    if brep.flags.solid && brep.flags.closed {
        solid_metrics(map, brep, tolerance)
    } else {
        surface_metrics(map, brep, tolerance)
    }
}

fn surface_metrics(map: &mut Metrics, brep: &Brep, tolerance: f64) -> Result<(), CaseFailure> {
    metric_num(map, "area", solid_area(brep, tolerance).map_err(ops_error)?);
    metric_int(map, "naked_edges", naked_edges(brep).len() as i64);
    metric_int(map, "face_count", brep.faces.len() as i64);
    metric_bool(map, "closed", brep.flags.closed);
    metric_bool(map, "solid", brep.flags.solid);
    brep_topology_metrics(map, brep);
    Ok(())
}

fn parse_sections(params: &Value) -> Result<Vec<Curve>, CaseFailure> {
    require(params, "sections")
        .map_err(|error| CaseFailure::new("case.sections", error))?
        .as_array()
        .ok_or_else(|| CaseFailure::new("case.sections", "params.sections 必须是数组"))?
        .iter()
        .enumerate()
        .map(|(index, section)| {
            parse_curve(section).map_err(|error| {
                CaseFailure::new("case.section", format!("sections[{index}]: {error}"))
            })
        })
        .collect()
}

fn eval_construct(case: &Case) -> Result<Metrics, CaseFailure> {
    let params = &case.params;
    let mut metrics = Metrics::new();
    match case.op.as_str() {
        "extrude_solid" => {
            let profile = parse_curve(
                require(params, "profile")
                    .map_err(|error| CaseFailure::new("case.profile", error))?,
            )
            .map_err(|error| CaseFailure::new("case.profile", error))?;
            let vector = vec3(
                require(params, "vector")
                    .map_err(|error| CaseFailure::new("case.vector", error))?,
                "vector",
            )
            .map_err(|error| CaseFailure::new("case.vector", error))?;
            let brep = extrude_solid(&profile, vector).map_err(ops_error)?;
            solid_metrics(&mut metrics, &brep, 1e-9)?;
        }
        "extrude_surface" => {
            let profile = parse_curve(
                require(params, "profile")
                    .map_err(|error| CaseFailure::new("case.profile", error))?,
            )
            .map_err(|error| CaseFailure::new("case.profile", error))?;
            let vector = vec3(
                require(params, "vector")
                    .map_err(|error| CaseFailure::new("case.vector", error))?,
                "vector",
            )
            .map_err(|error| CaseFailure::new("case.vector", error))?;
            let brep = extrude_surface(&profile, vector).map_err(ops_error)?;
            surface_metrics(&mut metrics, &brep, 1e-9)?;
        }
        "revolve_solid" => {
            let profile = parse_curve(
                require(params, "profile")
                    .map_err(|error| CaseFailure::new("case.profile", error))?,
            )
            .map_err(|error| CaseFailure::new("case.profile", error))?;
            let axis_origin = point3(
                require(params, "axis_origin")
                    .map_err(|error| CaseFailure::new("case.axis", error))?,
                "axis_origin",
            )
            .map_err(|error| CaseFailure::new("case.axis", error))?;
            let axis = vec3(
                require(params, "axis").map_err(|error| CaseFailure::new("case.axis", error))?,
                "axis",
            )
            .map_err(|error| CaseFailure::new("case.axis", error))?;
            let angle = curve_param(params, "angle")?;
            let brep = revolve_solid(&profile, axis_origin, axis, angle).map_err(ops_error)?;
            solid_metrics(&mut metrics, &brep, 1e-9)?;
        }
        "loft_solid" => {
            let sections = parse_sections(params)?;
            let brep = loft_solid(&sections).map_err(ops_error)?;
            solid_metrics(&mut metrics, &brep, 1e-7)?;
        }
        "loft_surface" => {
            let sections = parse_sections(params)?;
            let brep = loft_surface(&sections).map_err(ops_error)?;
            surface_metrics(&mut metrics, &brep, 1e-7)?;
        }
        other => {
            return Err(CaseFailure::new(
                "corpus.unknown-op",
                format!("construct 未知 op {other}"),
            ))
        }
    }
    Ok(metrics)
}

/* ───────────────────────── F7 sweep ───────────────────────── */

fn sweep_options(params: &Value) -> SweepOptions {
    let mut options = SweepOptions::default();
    if let Some(stations) = params.get("stations").and_then(Value::as_u64) {
        options.stations = stations as usize;
    }
    if let Some(twist) = params.get("twist").and_then(Value::as_f64) {
        options.twist = twist;
    }
    if let Some(scale) = params.get("scale").and_then(Value::as_f64) {
        options.scale = scale;
    }
    options
}

fn eval_sweep(case: &Case) -> Result<Metrics, CaseFailure> {
    let params = &case.params;
    let mut metrics = Metrics::new();
    match case.op.as_str() {
        "sweep1" => {
            let profile = parse_curve(
                require(params, "profile")
                    .map_err(|error| CaseFailure::new("case.profile", error))?,
            )
            .map_err(|error| CaseFailure::new("case.profile", error))?;
            let rail = parse_curve(
                require(params, "rail").map_err(|error| CaseFailure::new("case.rail", error))?,
            )
            .map_err(|error| CaseFailure::new("case.rail", error))?;
            let brep = sweep1(&profile, &rail, &sweep_options(params)).map_err(ops_error)?;
            any_metrics(&mut metrics, &brep, 1e-8)?;
        }
        "sweep2" => {
            let profile = parse_curve(
                require(params, "profile")
                    .map_err(|error| CaseFailure::new("case.profile", error))?,
            )
            .map_err(|error| CaseFailure::new("case.profile", error))?;
            let rail1 = parse_curve(
                require(params, "rail1").map_err(|error| CaseFailure::new("case.rail1", error))?,
            )
            .map_err(|error| CaseFailure::new("case.rail1", error))?;
            let rail2 = parse_curve(
                require(params, "rail2").map_err(|error| CaseFailure::new("case.rail2", error))?,
            )
            .map_err(|error| CaseFailure::new("case.rail2", error))?;
            let brep =
                sweep2(&profile, &rail1, &rail2, &sweep_options(params)).map_err(ops_error)?;
            any_metrics(&mut metrics, &brep, 1e-8)?;
        }
        "rail_revolve" => {
            let profile = parse_curve(
                require(params, "profile")
                    .map_err(|error| CaseFailure::new("case.profile", error))?,
            )
            .map_err(|error| CaseFailure::new("case.profile", error))?;
            let rail = parse_curve(
                require(params, "rail").map_err(|error| CaseFailure::new("case.rail", error))?,
            )
            .map_err(|error| CaseFailure::new("case.rail", error))?;
            let axis_origin = point3(
                require(params, "axis_origin")
                    .map_err(|error| CaseFailure::new("case.axis", error))?,
                "axis_origin",
            )
            .map_err(|error| CaseFailure::new("case.axis", error))?;
            let axis = vec3(
                require(params, "axis").map_err(|error| CaseFailure::new("case.axis", error))?,
                "axis",
            )
            .map_err(|error| CaseFailure::new("case.axis", error))?;
            let options = RailRevolveOptions {
                angle: optional_number(params, "angle").unwrap_or(std::f64::consts::TAU),
                radial_scale: optional_bool(params, "radial_scale"),
                ..RailRevolveOptions::default()
            };
            let brep =
                rail_revolve(&profile, &rail, axis_origin, axis, &options).map_err(ops_error)?;
            any_metrics(&mut metrics, &brep, 1e-8)?;
        }
        other => {
            return Err(CaseFailure::new(
                "corpus.unknown-op",
                format!("sweep 未知 op {other}"),
            ))
        }
    }
    Ok(metrics)
}

/* ───────────────────────── F8 pipe ───────────────────────── */

fn eval_pipe(case: &Case) -> Result<Metrics, CaseFailure> {
    let params = &case.params;
    let mut metrics = Metrics::new();
    match case.op.as_str() {
        "pipe_curve" => {
            let rail = parse_curve(
                require(params, "rail").map_err(|error| CaseFailure::new("case.rail", error))?,
            )
            .map_err(|error| CaseFailure::new("case.rail", error))?;
            let radius = curve_param(params, "radius")?;
            let mut options = PipeOptions::new().with_caps(optional_bool(params, "caps"));
            if let Some(radius_end) = optional_number(params, "radius_end") {
                options = options.with_radius_end(Some(radius_end));
            }
            if let Some(closed) = params.get("closed").and_then(Value::as_str) {
                options = options.with_closed(match closed {
                    "closed" => ClosedMode::Closed,
                    "open" => ClosedMode::Open,
                    _ => ClosedMode::Auto,
                });
            }
            let brep = if optional_bool(params, "miter") {
                pipe_curve_mitered(&rail, radius, &options).map_err(ops_error)?
            } else {
                pipe_curve(&rail, radius, &options).map_err(ops_error)?
            };
            any_metrics(&mut metrics, &brep, 1e-8)?;
        }
        other => {
            return Err(CaseFailure::new(
                "corpus.unknown-op",
                format!("pipe 未知 op {other}"),
            ))
        }
    }
    Ok(metrics)
}

/* ───────────────────────── F9 sew_faces / cap_boundaries ───────────────────────── */

fn eval_sew_cap(case: &Case) -> Result<Metrics, CaseFailure> {
    let params = &case.params;
    let mut metrics = Metrics::new();
    match case.op.as_str() {
        "cap_boundaries" => {
            let brep = parse_solid(
                require(params, "solid").map_err(|error| CaseFailure::new("case.solid", error))?,
            )
            .map_err(|error| CaseFailure::new("case.solid", error))?;
            let capped = cap_boundaries(&brep, CapOptions::new(1e-6)).map_err(ops_error)?;
            solid_metrics(&mut metrics, &capped, 1e-9)?;
        }
        "sew_exploded" => {
            let brep = parse_solid(
                require(params, "solid").map_err(|error| CaseFailure::new("case.solid", error))?,
            )
            .map_err(|error| CaseFailure::new("case.solid", error))?;
            let parts = geom_ops::explode(&brep).map_err(ops_error)?;
            let sewn = sew_faces(&parts, 1e-7).map_err(ops_error)?;
            solid_metrics(&mut metrics, &sewn, 1e-9)?;
        }
        "sew_solids" => {
            let breps = require(params, "solids")
                .map_err(|error| CaseFailure::new("case.solids", error))?
                .as_array()
                .ok_or_else(|| CaseFailure::new("case.solids", "params.solids 必须是数组"))?
                .iter()
                .enumerate()
                .map(|(index, value)| {
                    parse_solid(value).map_err(|error| {
                        CaseFailure::new("case.solid", format!("solids[{index}]: {error}"))
                    })
                })
                .collect::<Result<Vec<_>, _>>()?;
            let sewn = sew_faces(&breps, 1e-7).map_err(ops_error)?;
            any_metrics(&mut metrics, &sewn, 1e-9)?;
        }
        "sew_cap_open_shell" => {
            let brep = parse_solid(
                require(params, "solid").map_err(|error| CaseFailure::new("case.solid", error))?,
            )
            .map_err(|error| CaseFailure::new("case.solid", error))?;
            let normal = vec3(
                require(params, "open_normal")
                    .map_err(|error| CaseFailure::new("case.face", error))?,
                "open_normal",
            )
            .map_err(|error| CaseFailure::new("case.face", error))?;
            let open_face = find_face_by_normal(&brep, normal)
                .map_err(|error| CaseFailure::new("case.face", error))?;
            let parts = geom_ops::explode(&brep).map_err(ops_error)?;
            let kept: Vec<Brep> = parts
                .into_iter()
                .enumerate()
                .filter(|(index, _)| *index != open_face)
                .map(|(_, part)| part)
                .collect();
            let sewn = sew_faces(&kept, 1e-7).map_err(ops_error)?;
            let capped = cap_boundaries(&sewn, CapOptions::new(1e-6)).map_err(ops_error)?;
            solid_metrics(&mut metrics, &capped, 1e-9)?;
        }
        other => {
            return Err(CaseFailure::new(
                "corpus.unknown-op",
                format!("sew_cap 未知 op {other}"),
            ))
        }
    }
    Ok(metrics)
}

/* ───────────────────────── F10 布尔（平面体 + 曲面体） ───────────────────────── */

fn boolean_op(params: &Value) -> Result<BooleanOp, CaseFailure> {
    match params.get("op").and_then(Value::as_str) {
        Some("union") => Ok(BooleanOp::Union),
        Some("intersection") => Ok(BooleanOp::Intersection),
        Some("difference") => Ok(BooleanOp::Difference),
        other => Err(CaseFailure::new(
            "case.op",
            format!("params.op 必须是 union/intersection/difference，实际 {other:?}"),
        )),
    }
}

fn eval_boolean(case: &Case) -> Result<Metrics, CaseFailure> {
    let params = &case.params;
    let op = boolean_op(params)?;
    let mut metrics = Metrics::new();
    match case.op.as_str() {
        "planar_boolean" => {
            let first = parse_solid(
                require(params, "first").map_err(|error| CaseFailure::new("case.first", error))?,
            )
            .map_err(|error| CaseFailure::new("case.first", error))?;
            let second = parse_solid(
                require(params, "second")
                    .map_err(|error| CaseFailure::new("case.second", error))?,
            )
            .map_err(|error| CaseFailure::new("case.second", error))?;
            let first = PlanarSolid::from_brep(&first).map_err(adv_error)?;
            let second = PlanarSolid::from_brep(&second).map_err(adv_error)?;
            let result =
                boolean(&first, &second, op, &BooleanOptions::default()).map_err(adv_error)?;
            metric_num(&mut metrics, "volume", result.report.volume);
            metric_num(&mut metrics, "area", result.report.area);
            metric_int(
                &mut metrics,
                "naked_edges",
                result.report.naked_edges as i64,
            );
            metric_bool(&mut metrics, "empty", result.report.empty);
            metric_int(&mut metrics, "face_count", result.brep.faces.len() as i64);
            metric_bool(&mut metrics, "closed", result.brep.flags.closed);
            metric_bool(&mut metrics, "solid", result.brep.flags.solid);
            brep_topology_metrics(&mut metrics, &result.brep);
        }
        "curved_boolean" => {
            let first = parse_solid(
                require(params, "first").map_err(|error| CaseFailure::new("case.first", error))?,
            )
            .map_err(|error| CaseFailure::new("case.first", error))?;
            let second = parse_solid(
                require(params, "second")
                    .map_err(|error| CaseFailure::new("case.second", error))?,
            )
            .map_err(|error| CaseFailure::new("case.second", error))?;
            let options = CurvedBooleanOptions {
                fit_nurbs: optional_bool(params, "fit_nurbs"),
                fit_tolerance: optional_number(params, "fit_tolerance")
                    .unwrap_or(CurvedBooleanOptions::default().fit_tolerance),
                ..CurvedBooleanOptions::default()
            };
            let result = boolean_curved(&first, &second, op, &options).map_err(adv_error)?;
            let volume = trimmed_solid_volume(&result.brep, 1e-7).map_err(adv_error)?;
            let area = trimmed_solid_area(&result.brep, 1e-7).map_err(adv_error)?;
            metric_num(&mut metrics, "volume", volume);
            metric_num(&mut metrics, "area", area);
            metric_int(
                &mut metrics,
                "naked_edges",
                result.report.naked_edges as i64,
            );
            metric_int(&mut metrics, "face_count", result.report.face_count as i64);
            metric_int(
                &mut metrics,
                "nurbs_edges",
                result.report.nurbs_edges as i64,
            );
            metric_int(
                &mut metrics,
                "nurbs_trims",
                result.report.nurbs_trims as i64,
            );
            metric_int(
                &mut metrics,
                "fit_failures",
                result.report.fit_failures as i64,
            );
            metric_num(&mut metrics, "fit_max_error", result.report.fit_max_error);
            metric_bool(&mut metrics, "closed", result.brep.flags.closed);
            metric_bool(&mut metrics, "solid", result.brep.flags.solid);
            brep_topology_metrics(&mut metrics, &result.brep);
        }
        other => {
            return Err(CaseFailure::new(
                "corpus.unknown-op",
                format!("boolean 未知 op {other}"),
            ))
        }
    }
    Ok(metrics)
}
/* ───────────────────────── F11 fillet / chamfer / shell ───────────────────────── */

fn edge_indices(brep: &Brep, params: &Value) -> Result<Vec<usize>, CaseFailure> {
    let edges = params
        .get("edges")
        .and_then(Value::as_array)
        .ok_or_else(|| CaseFailure::new("case.edges", "params.edges 缺失"))?;
    edges
        .iter()
        .enumerate()
        .map(|(index, edge)| {
            let from_value = edge.get("from").ok_or_else(|| {
                CaseFailure::new("case.edge", format!("edges[{index}].from 缺失"))
            })?;
            let to_value = edge
                .get("to")
                .ok_or_else(|| CaseFailure::new("case.edge", format!("edges[{index}].to 缺失")))?;
            let from = point3(from_value, &format!("edges[{index}].from"))
                .map_err(|error| CaseFailure::new("case.edge", error))?;
            let to = point3(to_value, &format!("edges[{index}].to"))
                .map_err(|error| CaseFailure::new("case.edge", error))?;
            find_edge(brep, from, to).map_err(|error| CaseFailure::new("case.edge", error))
        })
        .collect()
}

fn eval_blend(case: &Case) -> Result<Metrics, CaseFailure> {
    let params = &case.params;
    let brep = parse_solid(
        require(params, "solid").map_err(|error| CaseFailure::new("case.solid", error))?,
    )
    .map_err(|error| CaseFailure::new("case.solid", error))?;
    let mut metrics = Metrics::new();
    let result = match case.op.as_str() {
        "fillet" => {
            let edges = edge_indices(&brep, params)?;
            let radius = curve_param(params, "radius")?;
            fillet_edges(&brep, &edges, radius).map_err(adv_error)?
        }
        "fillet_variable" => {
            let edges = edge_indices(&brep, params)?;
            let r0 = curve_param(params, "r0")?;
            let r1 = curve_param(params, "r1")?;
            fillet_edges_variable(&brep, &edges, r0, r1, &VariableFilletOptions::default())
                .map_err(adv_error)?
        }
        "fillet_corner" => {
            let edges = edge_indices(&brep, params)?;
            let radius = curve_param(params, "radius")?;
            fillet_edges_corner(&brep, &edges, radius).map_err(adv_error)?
        }
        "fillet_concave" => {
            let edges = edge_indices(&brep, params)?;
            let radius = curve_param(params, "radius")?;
            fillet_edges_concave(&brep, &edges, radius).map_err(adv_error)?
        }
        "chamfer" => {
            let edges = edge_indices(&brep, params)?;
            let distance = curve_param(params, "distance")?;
            chamfer_edges(&brep, &edges, distance).map_err(adv_error)?
        }
        "shell" => {
            let thickness = curve_param(params, "thickness")?;
            let open_faces = match params.get("open_normals") {
                Some(normals) => normals
                    .as_array()
                    .ok_or_else(|| CaseFailure::new("case.open", "open_normals 必须是数组"))?
                    .iter()
                    .enumerate()
                    .map(|(index, normal)| {
                        let normal = vec3(normal, &format!("open_normals[{index}]"))
                            .map_err(|error| CaseFailure::new("case.open", error))?;
                        find_face_by_normal(&brep, normal)
                            .map_err(|error| CaseFailure::new("case.open", error))
                    })
                    .collect::<Result<Vec<_>, _>>()?,
                None => Vec::new(),
            };
            shell_solid(&brep, thickness, &open_faces).map_err(adv_error)?
        }
        other => {
            return Err(CaseFailure::new(
                "corpus.unknown-op",
                format!("blend 未知 op {other}"),
            ))
        }
    };
    solid_metrics(&mut metrics, &result, 1e-9)?;
    metric_int(
        &mut metrics,
        "cylinder_faces",
        result
            .surfaces
            .iter()
            .filter(|surface| surface.kind() == "cylinder")
            .count() as i64,
    );
    metric_int(
        &mut metrics,
        "sphere_faces",
        result
            .surfaces
            .iter()
            .filter(|surface| surface.kind() == "sphere")
            .count() as i64,
    );
    metric_int(
        &mut metrics,
        "nurbs_faces",
        result
            .surfaces
            .iter()
            .filter(|surface| surface.kind() == "nurbs")
            .count() as i64,
    );
    Ok(metrics)
}

/* ───────────────────────── F12 offset_curve ───────────────────────── */

/// 点到线段的最短距离（解析）。
fn point_segment_distance(point: Point3, start: Point3, end: Point3) -> f64 {
    let direction = end - start;
    let length_squared = direction.length_squared();
    if length_squared <= 0.0 {
        return point.distance_to(start);
    }
    let fraction = ((point - start).dot(direction) / length_squared).clamp(0.0, 1.0);
    point.distance_to(start + direction * fraction)
}

/// 点到曲线的最近距离（Line/Polyline 用解析线段距离；其它曲线走 closest_point）。
///
/// 折线的 `closest_point`（NURBS 反解）在斜接拐角附近会收敛到非全局极小的
/// 局部解（实测闭合矩形外偏拐角返回 0.9718，解析应为 0.5√2），所以偏移自检
/// 对折线必须用解析距离，不能拿 `closest_point` 当基准。
fn point_curve_distance(curve: &Curve, point: Point3) -> Result<f64, CaseFailure> {
    match curve {
        Curve::Line(line) => Ok(point_segment_distance(point, line.start, line.end)),
        Curve::Polyline(polyline) => {
            let mut points = polyline.points.clone();
            if polyline.closed {
                if let (Some(first), Some(last)) = (points.first().copied(), points.last().copied())
                {
                    if first.distance_to(last) > 0.0 {
                        points.push(first);
                    }
                }
            }
            if points.len() < 2 {
                return Ok(points
                    .first()
                    .map_or(f64::INFINITY, |start| point.distance_to(*start)));
            }
            Ok(points
                .windows(2)
                .map(|segment| point_segment_distance(point, segment[0], segment[1]))
                .fold(f64::INFINITY, f64::min))
        }
        _ => {
            let nurbs = geom_nurbs::to_nurbs(curve)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            let projection = geom_nurbs::closest_point(&nurbs, point, ProjectionOptions::default())
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            Ok(projection.distance)
        }
    }
}

fn eval_offset_curve(case: &Case) -> Result<Metrics, CaseFailure> {
    let params = &case.params;
    let curve = parse_curve(
        require(params, "curve").map_err(|error| CaseFailure::new("case.curve", error))?,
    )
    .map_err(|error| CaseFailure::new("case.curve", error))?;
    let side = match params.get("side").and_then(Value::as_str) {
        Some("right") => OffsetSide::Right,
        _ => OffsetSide::Left,
    };
    let distance = curve_param(params, "distance")?;
    let options = OffsetOptions {
        plane_normal: match params.get("plane_normal") {
            Some(value) => Some(
                vec3(value, "plane_normal")
                    .map_err(|error| CaseFailure::new("case.plane_normal", error))?,
            ),
            None => None,
        },
        ..OffsetOptions::default()
    };
    let report =
        geom_ops::offset_curve_with_options(&curve, side, distance, &options).map_err(ops_error)?;
    let mut metrics = Metrics::new();
    metric_num(&mut metrics, "length_before", report.length_before);
    metric_num(&mut metrics, "length_after", report.length_after);
    if let Some(area) = report.area_before {
        metric_num(&mut metrics, "area_before", area);
    }
    if let Some(area) = report.area_after {
        metric_num(&mut metrics, "area_after", area);
    }
    metric_bool(&mut metrics, "is_approximate", report.is_approximate);
    metric_num(&mut metrics, "max_error", report.max_error);
    metric_str(&mut metrics, "curve_kind", report.curve.kind());
    // 偏移几何自检：偏移曲线上 9 个采样点到原曲线的最近距离必须等于 distance。
    // 偏移几何自检：
    // - 折线：斜接拐角到原曲线的距离天然是 d/cos(半角)（外凸拐角 = d√2），
    //   不能把拐角点纳入“距离 = d”的断言；改为逐段中点（解析最近距离）+
    //   单独输出拐角距离上界 `corner_distance_max`；
    // - 解析曲线（Line/Arc/Ellipse）：9 个均匀采样点，距离应恒为 d；
    // - NURBS 拟合：仍采样，但容差由算例覆盖拟合偏差。
    let mut max_distance_error = 0.0_f64;
    let mut corner_distance_max = 0.0_f64;
    let mut has_corner_metric = false;
    if let Curve::Polyline(polyline) = &report.curve {
        let mut points = polyline.points.clone();
        if polyline.closed {
            if let (Some(first), Some(last)) = (points.first().copied(), points.last().copied()) {
                if first.distance_to(last) > 0.0 {
                    points.push(first);
                }
            }
        }
        has_corner_metric = true;
        for point in &points {
            corner_distance_max = corner_distance_max.max(point_curve_distance(&curve, *point)?);
        }
        for segment in points.windows(2) {
            let midpoint = segment[0].lerp(segment[1], 0.5);
            let distance_to_original = point_curve_distance(&curve, midpoint)?;
            max_distance_error = max_distance_error.max((distance_to_original - distance).abs());
        }
    } else {
        let domain = geom_nurbs::any_domain(&report.curve)
            .ok_or_else(|| CaseFailure::new("offset.domain", "偏移曲线没有有限自然域"))?;
        for step in 0..=8 {
            let t = domain[0] + (domain[1] - domain[0]) * step as f64 / 8.0;
            let point = evaluate_any(&report.curve, t)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            let distance_to_original = point_curve_distance(&curve, point)?;
            max_distance_error = max_distance_error.max((distance_to_original - distance).abs());
        }
    }
    metric_num(&mut metrics, "distance_error_max", max_distance_error);
    if has_corner_metric {
        metric_num(&mut metrics, "corner_distance_max", corner_distance_max);
    }
    Ok(metrics)
}

/* ───────────────────────── F13 三角化 ───────────────────────── */

/// 用 `GEOM_TESS_THREADS` 强制串行/并行；调用结束恢复原环境变量。
fn tessellate_with_env(
    brep: &Brep,
    options: TessellationOptions,
    threads: usize,
) -> geom_mesh::TessellationResult {
    const KEY: &str = "GEOM_TESS_THREADS";
    let previous = std::env::var_os(KEY);
    std::env::set_var(KEY, threads.to_string());
    let result = tessellate(brep, options);
    match previous {
        Some(value) => std::env::set_var(KEY, value),
        None => std::env::remove_var(KEY),
    }
    result
}

fn eval_tessellation(case: &Case) -> Result<Metrics, CaseFailure> {
    let params = &case.params;
    let brep = parse_solid(
        require(params, "solid").map_err(|error| CaseFailure::new("case.solid", error))?,
    )
    .map_err(|error| CaseFailure::new("case.solid", error))?;
    let options = TessellationOptions {
        deflection: optional_number(params, "deflection").unwrap_or(0.01),
        angle: optional_number(params, "angle").unwrap_or(0.35),
        max_triangles: params
            .get("max_triangles")
            .and_then(Value::as_u64)
            .unwrap_or(1_000_000) as usize,
        weld_tolerance: None,
    };
    if case.op.as_str() == "tessellation_parallel" {
        // M6.2/P4：同一输入强制线程数 1 与 8，比较网格逐位一致。
        let serial = tessellate_with_env(&brep, options, 1);
        let parallel = tessellate_with_env(&brep, options, 8);
        let mut metrics = Metrics::new();
        mesh_metrics(&mut metrics, &parallel.mesh, 1e-12)?;
        metric_bool(&mut metrics, "same_mesh", serial.mesh == parallel.mesh);
        metric_bool(
            &mut metrics,
            "same_triangle_count",
            serial.mesh.triangle_count() == parallel.mesh.triangle_count(),
        );
        metric_bool(
            &mut metrics,
            "same_vertex_count",
            serial.mesh.vertex_count() == parallel.mesh.vertex_count(),
        );
        metric_bool(
            &mut metrics,
            "complete",
            serial.is_complete() && parallel.is_complete(),
        );
        return Ok(metrics);
    }
    if case.op.as_str() == "mesh_check" {
        // 直接调用 geom_mesh::check_mesh（P2 覆盖缺口），把质量检查的原始
        // 输出逐项入库；`self_intersection_checked=false` 时不把“没检查”
        // 当成“没问题”。
        let result = tessellate(&brep, options);
        let check = check_mesh(&result.mesh);
        let mut metrics = Metrics::new();
        metric_int(&mut metrics, "triangles", check.triangles as i64);
        metric_int(&mut metrics, "boundary_edges", check.boundary_edges as i64);
        metric_int(
            &mut metrics,
            "non_manifold_edges",
            check.non_manifold_edges as i64,
        );
        metric_int(
            &mut metrics,
            "degenerate_triangles",
            check.degenerate_triangles as i64,
        );
        metric_int(
            &mut metrics,
            "flipped_triangles",
            check.flipped_triangles as i64,
        );
        metric_int(
            &mut metrics,
            "self_intersections",
            check.self_intersections as i64,
        );
        metric_bool(
            &mut metrics,
            "self_intersection_checked",
            check.self_intersection_checked,
        );
        metric_bool(&mut metrics, "complete", result.is_complete());
        return Ok(metrics);
    }
    let result = tessellate(&brep, options);
    let mut metrics = Metrics::new();
    mesh_metrics(&mut metrics, &result.mesh, 1e-12)?;
    metric_int(
        &mut metrics,
        "refinement_level",
        result.stats.refinement_level as i64,
    );
    metric_int(
        &mut metrics,
        "base_triangles",
        result.stats.base_triangles as i64,
    );
    let skipped: Vec<String> = result
        .face_stats
        .iter()
        .filter(|stats| stats.skipped)
        .map(|stats| format!("{}:{:?}", stats.face, stats.reason))
        .collect();
    metric_str(&mut metrics, "skipped_reasons", &skipped.join("|"));
    metric_int(
        &mut metrics,
        "skipped_faces",
        result.stats.skipped_faces as i64,
    );
    metric_int(
        &mut metrics,
        "tessellated_faces",
        result.stats.tessellated_faces as i64,
    );
    metric_bool(&mut metrics, "complete", result.is_complete());
    Ok(metrics)
}

/* ───────────────────────── F14 参数化（域/重参数化/trim 后域） ───────────────────────── */

fn domain_metrics(metrics: &mut Metrics, domain: [f64; 2]) {
    metric_num(metrics, "u0", domain[0]);
    metric_num(metrics, "u1", domain[1]);
}

fn eval_parameterization(case: &Case) -> Result<Metrics, CaseFailure> {
    let params = &case.params;
    let mut metrics = Metrics::new();
    match case.op.as_str() {
        "curve_domain" => {
            let curve = parse_curve(
                require(params, "curve").map_err(|error| CaseFailure::new("case.curve", error))?,
            )
            .map_err(|error| CaseFailure::new("case.curve", error))?;
            let domain = geom_nurbs::any_domain(&curve)
                .ok_or_else(|| CaseFailure::new("param.domain", "曲线没有有限域"))?;
            domain_metrics(&mut metrics, domain);
            metric_bool(&mut metrics, "periodic", curve.is_periodic());
            metric_str(&mut metrics, "kind", curve.kind());
        }
        "surface_domain" => {
            let surface = parse_surface(
                require(params, "surface")
                    .map_err(|error| CaseFailure::new("case.surface", error))?,
            )
            .map_err(|error| CaseFailure::new("case.surface", error))?;
            let (periodic_u, periodic_v) = surface.periodic();
            metric_bool(&mut metrics, "periodic_u", periodic_u);
            metric_bool(&mut metrics, "periodic_v", periodic_v);
            if let Some((u, v)) = surface_domain(&surface) {
                metric_num(&mut metrics, "u0", u[0]);
                metric_num(&mut metrics, "u1", u[1]);
                metric_num(&mut metrics, "v0", v[0]);
                metric_num(&mut metrics, "v1", v[1]);
            }
            metric_bool(
                &mut metrics,
                "domain_is_natural",
                surface_domain_is_natural(&surface),
            );
        }
        "normalize_curve" => {
            let curve = parse_curve(
                require(params, "curve").map_err(|error| CaseFailure::new("case.curve", error))?,
            )
            .map_err(|error| CaseFailure::new("case.curve", error))?;
            let normalized = geom_nurbs::normalize_domain(&curve)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            let domain = geom_nurbs::any_domain(&normalized)
                .ok_or_else(|| CaseFailure::new("param.domain", "规整后没有有限域"))?;
            domain_metrics(&mut metrics, domain);
            let original_domain = geom_nurbs::any_domain(&curve)
                .ok_or_else(|| CaseFailure::new("param.domain", "原曲线没有有限域"))?;
            let t = optional_number(params, "t").unwrap_or(0.5);
            let original_t = original_domain[0] + t * (original_domain[1] - original_domain[0]);
            let mapped_t = domain[0] + t * (domain[1] - domain[0]);
            let original_point = evaluate_any(&curve, original_t)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            let point = evaluate_any(&normalized, mapped_t)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            metric_point(&mut metrics, "original_point", original_point);
            metric_point(&mut metrics, "point", point);
            metric_num(
                &mut metrics,
                "map_residual",
                original_point.distance_to(point),
            );
            // 参数映射自检：新对象在映射参数处必须与原对象在旧参数处几何一致。
            let mut sample_residual_max = 0.0_f64;
            for step in 0..=4 {
                let fraction = step as f64 / 4.0;
                let old_t =
                    original_domain[0] + fraction * (original_domain[1] - original_domain[0]);
                let new_t = domain[0] + fraction * (domain[1] - domain[0]);
                let old_point = evaluate_any(&curve, old_t)
                    .map_err(|error| CaseFailure::new(error.code, error.message))?;
                let new_point = evaluate_any(&normalized, new_t)
                    .map_err(|error| CaseFailure::new(error.code, error.message))?;
                sample_residual_max = sample_residual_max.max(old_point.distance_to(new_point));
            }
            metric_num(&mut metrics, "sample_residual_max", sample_residual_max);
            metric_bool(
                &mut metrics,
                "domain_is_natural",
                geom_nurbs::domain_is_natural(&curve),
            );
        }
        "reparameterize_curve" => {
            let curve = parse_curve(
                require(params, "curve").map_err(|error| CaseFailure::new("case.curve", error))?,
            )
            .map_err(|error| CaseFailure::new("case.curve", error))?;
            let new_domain_values = number_array(
                require(params, "new_domain")
                    .map_err(|error| CaseFailure::new("case.domain", error))?,
                "new_domain",
            )
            .map_err(|error| CaseFailure::new("case.domain", error))?;
            let new_domain = [new_domain_values[0], new_domain_values[1]];
            let mapped = reparameterize_curve(&curve, new_domain)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            let domain = geom_nurbs::any_domain(&mapped)
                .ok_or_else(|| CaseFailure::new("param.domain", "重参数化后没有有限域"))?;
            domain_metrics(&mut metrics, domain);
            let original_domain = geom_nurbs::any_domain(&curve)
                .ok_or_else(|| CaseFailure::new("param.domain", "原曲线没有有限域"))?;
            let fraction = optional_number(params, "fraction").unwrap_or(0.5);
            let original_t =
                original_domain[0] + fraction * (original_domain[1] - original_domain[0]);
            let mapped_t = domain[0] + fraction * (domain[1] - domain[0]);
            let original_point = evaluate_any(&curve, original_t)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            let point = evaluate_any(&mapped, mapped_t)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            metric_point(&mut metrics, "original_point", original_point);
            metric_point(&mut metrics, "point", point);
            metric_num(
                &mut metrics,
                "map_residual",
                original_point.distance_to(point),
            );
            let mut sample_residual_max = 0.0_f64;
            for step in 0..=4 {
                let sample_fraction = step as f64 / 4.0;
                let old_t = original_domain[0]
                    + sample_fraction * (original_domain[1] - original_domain[0]);
                let new_t = domain[0] + sample_fraction * (domain[1] - domain[0]);
                let old_point = evaluate_any(&curve, old_t)
                    .map_err(|error| CaseFailure::new(error.code, error.message))?;
                let new_point = evaluate_any(&mapped, new_t)
                    .map_err(|error| CaseFailure::new(error.code, error.message))?;
                sample_residual_max = sample_residual_max.max(old_point.distance_to(new_point));
            }
            metric_num(&mut metrics, "sample_residual_max", sample_residual_max);
        }
        "reparameterize_surface" => {
            let surface = parse_surface(
                require(params, "surface")
                    .map_err(|error| CaseFailure::new("case.surface", error))?,
            )
            .map_err(|error| CaseFailure::new("case.surface", error))?;
            let new_u = number_array(
                require(params, "new_u").map_err(|error| CaseFailure::new("case.u", error))?,
                "new_u",
            )
            .map_err(|error| CaseFailure::new("case.u", error))?;
            let new_v = number_array(
                require(params, "new_v").map_err(|error| CaseFailure::new("case.v", error))?,
                "new_v",
            )
            .map_err(|error| CaseFailure::new("case.v", error))?;
            let mapped =
                reparameterize_surface(&surface, [new_u[0], new_u[1]], [new_v[0], new_v[1]])
                    .map_err(|error| CaseFailure::new(error.code, error.message))?;
            let domain = surface_domain(&mapped)
                .ok_or_else(|| CaseFailure::new("param.domain", "重参数化曲面没有域"))?;
            metric_num(&mut metrics, "u0", domain.0[0]);
            metric_num(&mut metrics, "u1", domain.0[1]);
            metric_num(&mut metrics, "v0", domain.1[0]);
            metric_num(&mut metrics, "v1", domain.1[1]);
            let original_domain = surface_domain(&surface)
                .ok_or_else(|| CaseFailure::new("param.domain", "原曲面没有域"))?;
            let (u, v) = surface_uv(params)?;
            let u_fraction =
                (u - original_domain.0[0]) / (original_domain.0[1] - original_domain.0[0]);
            let v_fraction =
                (v - original_domain.1[0]) / (original_domain.1[1] - original_domain.1[0]);
            let mapped_u = domain.0[0] + u_fraction * (domain.0[1] - domain.0[0]);
            let mapped_v = domain.1[0] + v_fraction * (domain.1[1] - domain.1[0]);
            let original_point = evaluate_surface(&surface, u, v)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            let point = evaluate_surface(&mapped, mapped_u, mapped_v)
                .map_err(|error| CaseFailure::new(error.code, error.message))?;
            metric_point(&mut metrics, "original_point", original_point);
            metric_point(&mut metrics, "point", point);
            metric_num(
                &mut metrics,
                "map_residual",
                original_point.distance_to(point),
            );
            let mut sample_residual_max = 0.0_f64;
            for u_step in 0..=2 {
                for v_step in 0..=2 {
                    let u_fraction = u_step as f64 / 2.0;
                    let v_fraction = v_step as f64 / 2.0;
                    let old_u = original_domain.0[0]
                        + u_fraction * (original_domain.0[1] - original_domain.0[0]);
                    let old_v = original_domain.1[0]
                        + v_fraction * (original_domain.1[1] - original_domain.1[0]);
                    let new_u = domain.0[0] + u_fraction * (domain.0[1] - domain.0[0]);
                    let new_v = domain.1[0] + v_fraction * (domain.1[1] - domain.1[0]);
                    let old_point = evaluate_surface(&surface, old_u, old_v)
                        .map_err(|error| CaseFailure::new(error.code, error.message))?;
                    let new_point = evaluate_surface(&mapped, new_u, new_v)
                        .map_err(|error| CaseFailure::new(error.code, error.message))?;
                    sample_residual_max = sample_residual_max.max(old_point.distance_to(new_point));
                }
            }
            metric_num(&mut metrics, "sample_residual_max", sample_residual_max);
        }
        "trimmed_face_domain" => {
            let brep = parse_solid(
                require(params, "solid").map_err(|error| CaseFailure::new("case.solid", error))?,
            )
            .map_err(|error| CaseFailure::new("case.solid", error))?;
            let face = case_face(&brep, params)?;
            let curve = parse_curve(
                require(params, "curve").map_err(|error| CaseFailure::new("case.curve", error))?,
            )
            .map_err(|error| CaseFailure::new("case.curve", error))?;
            let trimmed = trim_face(
                &brep,
                face,
                &TrimCurve::Curve3d(curve),
                &trim_options(params),
            )
            .map_err(ops_error)?;
            let loop_ = face_outer_uv_loop(&trimmed, face, 1e-9).map_err(ops_error)?;
            let u_max = loop_
                .points
                .iter()
                .map(|uv| uv[0])
                .fold(f64::NEG_INFINITY, f64::max);
            let u_min = loop_
                .points
                .iter()
                .map(|uv| uv[0])
                .fold(f64::INFINITY, f64::min);
            let v_max = loop_
                .points
                .iter()
                .map(|uv| uv[1])
                .fold(f64::NEG_INFINITY, f64::max);
            metric_num(&mut metrics, "loop_u_min", u_min);
            metric_num(&mut metrics, "loop_u_max", u_max);
            metric_num(&mut metrics, "loop_v_max", v_max);
            metric_num(
                &mut metrics,
                "area",
                face_area(&trimmed, face, 1e-9).map_err(ops_error)?,
            );
            let natural = face_natural_domain(&trimmed, face, 1e-9).map_err(ops_error)?;
            metric_num(&mut metrics, "natural_u0", natural.u[0]);
            metric_num(&mut metrics, "natural_u1", natural.u[1]);
        }
        other => {
            return Err(CaseFailure::new(
                "corpus.unknown-op",
                format!("parameterization 未知 op {other}"),
            ))
        }
    }
    Ok(metrics)
}

/* ───────────────────────── F15 3dm IO ───────────────────────── */

fn fixture_path(name: &str) -> PathBuf {
    default_root().join("fixtures").join(name)
}

fn import_fixture(name: &str) -> Result<geom_core::io::three_dm::ImportedBrep, CaseFailure> {
    let path = fixture_path(name);
    let text = fs::read_to_string(&path).map_err(|error| {
        CaseFailure::new(
            "io.fixture",
            format!("读取 {} 失败：{error}", path.display()),
        )
    })?;
    import_line(text.trim()).map_err(|error| CaseFailure::new("io.import", format!("{error:?}")))
}

/// 面参数域多点曲面采样（序列化往返的几何指纹）。
fn face_sample_points(brep: &Brep, face_index: usize) -> Vec<Option<Point3>> {
    let Some(face) = brep.faces.get(face_index) else {
        return Vec::new();
    };
    let Some(surface) = brep.surfaces.get(face.surface) else {
        return Vec::new();
    };
    const FRACTIONS: [(f64, f64); 5] = [
        (0.25, 0.25),
        (0.5, 0.5),
        (0.75, 0.25),
        (0.25, 0.75),
        (0.75, 0.75),
    ];
    let domain = surface_domain(surface);
    FRACTIONS
        .iter()
        .map(|&(fu, fv)| {
            let (u, v) = match domain {
                Some((u, v))
                    if u[0].is_finite()
                        && u[1].is_finite()
                        && v[0].is_finite()
                        && v[1].is_finite() =>
                {
                    (u[0] + fu * (u[1] - u[0]), v[0] + fv * (v[1] - v[0]))
                }
                _ => (fu, fv),
            };
            evaluate_surface(surface, u, v).ok()
        })
        .collect()
}

/// 序列化/回写往返的几何一致性：计数、面曲面类型、面环数、多点面采样。
///
/// 只比计数会让“几何被打乱但计数不变”的回写通过；这里补多点几何指纹，
/// 避免仅采中心点时遗漏旋转/镜像等对称变换。
fn brep_geometry_matches(left: &Brep, right: &Brep, tolerance: f64) -> bool {
    if left.faces.len() != right.faces.len()
        || left.edges.len() != right.edges.len()
        || left.trims.len() != right.trims.len()
        || left.vertices.len() != right.vertices.len()
        || left.shells.len() != right.shells.len()
    {
        return false;
    }
    for (index, (left_face, right_face)) in left.faces.iter().zip(right.faces.iter()).enumerate() {
        let Some(left_surface) = left.surfaces.get(left_face.surface) else {
            return false;
        };
        let Some(right_surface) = right.surfaces.get(right_face.surface) else {
            return false;
        };
        if left_surface.kind() != right_surface.kind()
            || left_face.loops.len() != right_face.loops.len()
        {
            return false;
        }
        let left_points = face_sample_points(left, index);
        let right_points = face_sample_points(right, index);
        if left_points.len() != right_points.len() {
            return false;
        }
        for (left_sample, right_sample) in left_points.into_iter().zip(right_points) {
            match (left_sample, right_sample) {
                (Some(left_point), Some(right_point)) => {
                    if left_point.distance_to(right_point) > tolerance {
                        return false;
                    }
                }
                (None, None) => {}
                _ => return false,
            }
        }
    }
    true
}

fn eval_io_3dm(case: &Case) -> Result<Metrics, CaseFailure> {
    let params = &case.params;
    let fixture = params
        .get("fixture")
        .and_then(Value::as_str)
        .ok_or_else(|| CaseFailure::new("case.fixture", "params.fixture 缺失"))?;
    let imported = import_fixture(fixture)?;
    let brep = &imported.brep;
    let mut metrics = Metrics::new();
    match case.op.as_str() {
        "import_counts" => {
            metric_int(&mut metrics, "faces", brep.faces.len() as i64);
            metric_int(&mut metrics, "loops", brep.loops.len() as i64);
            metric_int(&mut metrics, "trims", brep.trims.len() as i64);
            metric_int(&mut metrics, "edges", brep.edges.len() as i64);
            metric_int(&mut metrics, "vertices", brep.vertices.len() as i64);
            metric_int(&mut metrics, "shells", brep.shells.len() as i64);
            metric_bool(
                &mut metrics,
                "topology_complete",
                brep.flags.topology_complete,
            );
            metric_bool(&mut metrics, "solid", brep.flags.solid);
            metric_bool(&mut metrics, "closed", brep.flags.closed);
            metric_bool(&mut metrics, "gaps_empty", imported.gaps.is_empty());
            brep.validate()
                .map_err(|errors| CaseFailure::new("io.validate", format!("{errors:?}")))?;
            metric_bool(&mut metrics, "valid", true);
        }
        "import_typed" => {
            let mut line = 0;
            let mut arc = 0;
            let mut ellipse = 0;
            let mut nurbs = 0;
            let mut polyline = 0;
            for curve in &brep.curves {
                match curve {
                    Curve::Line(_) => line += 1,
                    Curve::Arc(_) => arc += 1,
                    Curve::Ellipse(_) => ellipse += 1,
                    Curve::Nurbs(_) => nurbs += 1,
                    Curve::Polyline(_) => polyline += 1,
                    Curve::PolyCurve(_) => {}
                }
            }
            metric_int(&mut metrics, "line_curves", line);
            metric_int(&mut metrics, "arc_curves", arc);
            metric_int(&mut metrics, "ellipse_curves", ellipse);
            metric_int(&mut metrics, "nurbs_curves", nurbs);
            metric_int(&mut metrics, "polyline_curves", polyline);
            metric_bool(
                &mut metrics,
                "warnings_nonempty",
                !imported.warnings.is_empty(),
            );
        }
        "document_roundtrip" => {
            let document = geom_core::BrepDocument::new(brep.clone());
            let text = document
                .to_json_string()
                .map_err(|error| CaseFailure::new("io.document", format!("{error:?}")))?;
            let parsed = geom_core::BrepDocument::from_json_str(&text)
                .map_err(|error| CaseFailure::new("io.document", format!("{error:?}")))?;
            let reparsed = parsed.brep();
            metric_int(&mut metrics, "faces", reparsed.faces.len() as i64);
            metric_int(&mut metrics, "edges", reparsed.edges.len() as i64);
            metric_int(&mut metrics, "trims", reparsed.trims.len() as i64);
            metric_int(&mut metrics, "vertices", reparsed.vertices.len() as i64);
            metric_bool(
                &mut metrics,
                "same_counts",
                reparsed.faces.len() == brep.faces.len()
                    && reparsed.edges.len() == brep.edges.len()
                    && reparsed.trims.len() == brep.trims.len()
                    && reparsed.vertices.len() == brep.vertices.len(),
            );
            metric_bool(
                &mut metrics,
                "same_geometry",
                brep_geometry_matches(brep, reparsed, 1e-9),
            );
        }
        "writeback_roundtrip" => {
            let text = to_three_dm_json(brep)
                .map_err(|error| CaseFailure::new("io.writeback", format!("{error:?}")))?;
            let reimported = import_line(&text)
                .map_err(|error| CaseFailure::new("io.writeback", format!("{error:?}")))?;
            let again = &reimported.brep;
            metric_int(&mut metrics, "faces", again.faces.len() as i64);
            metric_int(&mut metrics, "edges", again.edges.len() as i64);
            metric_int(&mut metrics, "trims", again.trims.len() as i64);
            metric_int(&mut metrics, "vertices", again.vertices.len() as i64);
            metric_bool(
                &mut metrics,
                "same_counts",
                again.faces.len() == brep.faces.len()
                    && again.edges.len() == brep.edges.len()
                    && again.trims.len() == brep.trims.len()
                    && again.vertices.len() == brep.vertices.len(),
            );
            metric_bool(
                &mut metrics,
                "same_geometry",
                brep_geometry_matches(brep, again, 1e-9),
            );
        }
        "faces_only_import" => {
            metric_int(&mut metrics, "faces", brep.faces.len() as i64);
            metric_int(&mut metrics, "curves", brep.curves.len() as i64);
            metric_bool(
                &mut metrics,
                "topology_complete",
                brep.flags.topology_complete,
            );
            metric_int(&mut metrics, "edges", brep.edges.len() as i64);
            metric_int(&mut metrics, "gaps", imported.gaps.len() as i64);
        }
        other => {
            return Err(CaseFailure::new(
                "corpus.unknown-op",
                format!("io_3dm 未知 op {other}"),
            ))
        }
    }
    Ok(metrics)
}

/* ═════════════════════════ 汇总、报告与入口 ═════════════════════════ */

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RunMode {
    Fast,
    Full,
}

/// 一次运行汇总。
#[derive(Clone, Debug)]
pub struct Summary {
    pub results: Vec<CaseResult>,
    pub mode: RunMode,
    pub cases_dir: PathBuf,
    pub elapsed: Duration,
}

impl Summary {
    pub fn count(&self, status: Status) -> usize {
        self.results
            .iter()
            .filter(|result| result.status == status)
            .count()
    }

    pub fn evaluated(&self) -> usize {
        self.results
            .iter()
            .filter(|result| result.status != Status::Na)
            .count()
    }

    pub fn pass_rate(&self) -> f64 {
        let evaluated = self.evaluated();
        if evaluated == 0 {
            return 0.0;
        }
        self.count(Status::Pass) as f64 / evaluated as f64
    }

    fn by_feature(&self) -> BTreeMap<String, (usize, usize, usize, usize)> {
        let mut map: BTreeMap<String, (usize, usize, usize, usize)> = BTreeMap::new();
        for result in &self.results {
            let entry = map.entry(result.feature.clone()).or_default();
            match result.status {
                Status::Pass => entry.0 += 1,
                Status::Fail => entry.1 += 1,
                Status::Na => entry.2 += 1,
                Status::Error => entry.3 += 1,
            }
        }
        map
    }
}

/// 运行算例；`filters` 为 `(feature, id)` 过滤（空表示不过滤）。
pub fn run(
    root: &Path,
    mode: RunMode,
    feature_filter: Option<&str>,
    id_filter: Option<&str>,
) -> Result<Summary, String> {
    let started = Instant::now();
    let cases = load_cases(root)?;
    let mut results = Vec::new();
    for case in cases {
        if mode == RunMode::Fast && !case.is_fast() {
            continue;
        }
        if feature_filter.is_some_and(|feature| case.feature != feature) {
            continue;
        }
        if id_filter.is_some_and(|id| !case.id.contains(id)) {
            continue;
        }
        results.push(run_case(&case));
    }
    Ok(Summary {
        results,
        mode,
        cases_dir: root.join("cases"),
        elapsed: started.elapsed(),
    })
}

fn write_reports(root: &Path, summary: &Summary) -> Result<(), String> {
    let reports_dir = root.join("reports");
    fs::create_dir_all(&reports_dir)
        .map_err(|error| format!("创建 {} 失败：{error}", reports_dir.display()))?;
    let cases: Vec<Value> = summary.results.iter().map(CaseResult::to_json).collect();
    let features: BTreeMap<String, Value> = summary
        .by_feature()
        .into_iter()
        .map(|(feature, (pass, fail, na, error))| {
            let evaluated = pass + fail + error;
            (
                feature,
                json!({
                    "pass": pass,
                    "fail": fail,
                    "na": na,
                    "error": error,
                    "passRate": if evaluated == 0 { 0.0 } else { pass as f64 / evaluated as f64 },
                }),
            )
        })
        .collect();
    let max_error = summary
        .results
        .iter()
        .map(|result| result.max_error)
        .fold(0.0_f64, f64::max);
    let summary_json = json!({
        "schema": "geom-corpus-report/v1",
        "generatedBy": "cargo run -p geom-adv --example corpus_runner",
        "mode": if summary.mode == RunMode::Fast { "fast" } else { "full" },
        "casesDir": summary.cases_dir.display().to_string(),
        "elapsedMs": summary.elapsed.as_secs_f64() * 1000.0,
        "total": summary.results.len(),
        "pass": summary.count(Status::Pass),
        "fail": summary.count(Status::Fail),
        "error": summary.count(Status::Error),
        "na": summary.count(Status::Na),
        "passRate": summary.pass_rate(),
        "maxRelativeError": max_error,
        "features": features,
        "cases": cases,
    });
    let json_path = reports_dir.join("summary.json");
    fs::write(
        &json_path,
        serde_json::to_string_pretty(&summary_json).map_err(|error| error.to_string())? + "\n",
    )
    .map_err(|error| format!("写 {} 失败：{error}", json_path.display()))?;

    // Markdown 报告：按 feature 汇总 + 失败/错误明细 + N/A 原因。
    let mut markdown = String::new();
    markdown.push_str("# geom-rs 内核算例报告\n\n");
    markdown.push_str(&format!(
        "- 模式：`{}`\n- 用例：{}（pass {} / fail {} / error {} / na {}）\n- 通过率（不含 N/A）：{:.2}%\n- 总耗时：{:.1} ms\n- 最大相对误差（数值/点）：{max_error:.3e}\n\n",
        if summary.mode == RunMode::Fast { "fast" } else { "full" },
        summary.results.len(),
        summary.count(Status::Pass),
        summary.count(Status::Fail),
        summary.count(Status::Error),
        summary.count(Status::Na),
        summary.pass_rate() * 100.0,
        summary.elapsed.as_secs_f64() * 1000.0,
    ));
    markdown
        .push_str("> 参考值由解析公式/OCCT/OpenNURBS 预先算出并入库；不是 geom-rs 自身输出。\n\n");
    markdown.push_str(
        "## 按功能\n\n| feature | pass | fail | na | error | 通过率 | 最大相对误差 |\n|---|---|---|---|---|---|---|\n",
    );
    for (feature, (pass, fail, na, error)) in summary.by_feature() {
        let evaluated = pass + fail + error;
        let rate = if evaluated == 0 {
            0.0
        } else {
            pass as f64 / evaluated as f64
        };
        let feature_error = summary
            .results
            .iter()
            .filter(|result| result.feature == feature)
            .map(|result| result.max_error)
            .fold(0.0_f64, f64::max);
        markdown.push_str(&format!(
            "| `{feature}` | {pass} | {fail} | {na} | {error} | {:.1}% | {feature_error:.3e} |\n",
            rate * 100.0
        ));
    }
    // 最慢的 8 个算例（定位性能回归）。
    let mut slowest: Vec<&CaseResult> = summary.results.iter().collect();
    slowest.sort_by_key(|result| std::cmp::Reverse(result.elapsed));
    markdown.push_str("\n## 最慢算例（前 8）\n\n| id | 耗时 (ms) | 状态 |\n|---|---|---|\n");
    for result in slowest.into_iter().take(8) {
        markdown.push_str(&format!(
            "| `{}` | {:.1} | {} |\n",
            result.id,
            result.elapsed.as_secs_f64() * 1000.0,
            result.status.as_str()
        ));
    }
    let problems: Vec<&CaseResult> = summary
        .results
        .iter()
        .filter(|result| matches!(result.status, Status::Fail | Status::Error))
        .collect();
    markdown.push_str("\n## 失败/错误明细\n\n");
    if problems.is_empty() {
        markdown.push_str("无。\n");
    } else {
        markdown.push_str("| id | status | 说明 |\n|---|---|---|\n");
        for result in problems {
            let detail = if let Some(error) = &result.error {
                error.replace('|', "\\|")
            } else if let Some(mismatch) = result.mismatches.first() {
                format!(
                    "{}: expected {} actual {}",
                    mismatch.metric, mismatch.expected, mismatch.actual
                )
            } else {
                result.reason.clone()
            };
            markdown.push_str(&format!(
                "| `{}` | {} | {} |\n",
                result.id,
                result.status.as_str(),
                detail.replace('|', "\\|")
            ));
        }
    }
    markdown.push_str("\n## N/A 原因\n\n");
    let na: Vec<&CaseResult> = summary
        .results
        .iter()
        .filter(|result| result.status == Status::Na)
        .collect();
    if na.is_empty() {
        markdown.push_str("无。\n");
    } else {
        for result in na {
            markdown.push_str(&format!("- `{}`：{}\n", result.id, result.reason));
        }
    }
    let markdown_path = reports_dir.join("report.md");
    fs::write(&markdown_path, markdown)
        .map_err(|error| format!("写 {} 失败：{error}", markdown_path.display()))?;
    Ok(())
}

/// 报告位置（便于 README/CI 打印）。
pub fn default_root() -> PathBuf {
    if let Ok(root) = std::env::var("GEOM_CORPUS_ROOT") {
        return PathBuf::from(root);
    }
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/corpus")
}

fn print_summary(summary: &Summary) {
    println!(
        "corpus {}: {} 例，pass {} / fail {} / error {} / na {}，通过率 {:.1}%，{:.1} ms",
        if summary.mode == RunMode::Fast {
            "fast"
        } else {
            "full"
        },
        summary.results.len(),
        summary.count(Status::Pass),
        summary.count(Status::Fail),
        summary.count(Status::Error),
        summary.count(Status::Na),
        summary.pass_rate() * 100.0,
        summary.elapsed.as_secs_f64() * 1000.0,
    );
    for (feature, (pass, fail, na, error)) in summary.by_feature() {
        println!("  {feature:<18} pass {pass:<3} fail {fail:<3} error {error:<3} na {na}");
    }
    for result in &summary.results {
        if matches!(result.status, Status::Fail | Status::Error) {
            let detail = result
                .error
                .clone()
                .or_else(|| {
                    result.mismatches.first().map(|mismatch| {
                        format!(
                            "{}: expected {} actual {}",
                            mismatch.metric, mismatch.expected, mismatch.actual
                        )
                    })
                })
                .unwrap_or_default();
            println!(
                "  {} [{}] {}",
                result.status.as_str().to_uppercase(),
                result.id,
                detail
            );
        }
    }
}

/// `cargo run --example corpus_runner -- ...`
pub fn main() {
    let mut mode = RunMode::Fast;
    let mut root = default_root();
    let mut feature: Option<String> = None;
    let mut id: Option<String> = None;
    let mut write = true;
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    let mut index = 0;
    while index < arguments.len() {
        match arguments[index].as_str() {
            "--mode" => {
                index += 1;
                mode = match arguments.get(index).map(String::as_str) {
                    Some("full") => RunMode::Full,
                    Some("fast") => RunMode::Fast,
                    other => panic!("--mode 只接受 fast/full，实际 {other:?}"),
                };
            }
            "--root" => {
                index += 1;
                root = PathBuf::from(arguments.get(index).expect("--root 需要路径"));
            }
            "--feature" => {
                index += 1;
                feature = arguments.get(index).cloned();
            }
            "--case" => {
                index += 1;
                id = arguments.get(index).cloned();
            }
            "--no-write" => write = false,
            "--help" | "-h" => {
                println!("用法：corpus_runner [--mode fast|full] [--root DIR] [--feature NAME] [--case SUBSTR] [--no-write]");
                return;
            }
            other => panic!("未知参数 {other}"),
        }
        index += 1;
    }
    match run(&root, mode, feature.as_deref(), id.as_deref()) {
        Ok(summary) => {
            if summary.results.is_empty() {
                eprintln!(
                    "没有匹配的算例（feature={feature:?}, case={id:?}）；过滤到 0 例视为失败"
                );
                std::process::exit(2);
            }
            print_summary(&summary);
            if write {
                match write_reports(&root, &summary) {
                    Ok(()) => println!("报告：{}", root.join("reports").display()),
                    Err(error) => {
                        eprintln!("写报告失败：{error}");
                        std::process::exit(2);
                    }
                }
            }
            if summary.count(Status::Fail) + summary.count(Status::Error) > 0 {
                std::process::exit(1);
            }
        }
        Err(error) => {
            eprintln!("corpus runner 失败：{error}");
            std::process::exit(2);
        }
    }
}

/// CI 入口：只跑 `fast` 子集，不写文件，任何 fail/error 都让测试失败。
pub fn run_fast_for_test() {
    // 与 `tests/corpus/cases/**` 的 fast 标签数同步；新增/删除 fast 算例时
    // 必须显式更新，避免“fast 标签大批丢失但 CI 仍绿”。
    const FAST_CASE_COUNT: usize = 188;
    let root = default_root();
    match run(&root, RunMode::Fast, None, None) {
        Ok(summary) => {
            print_summary(&summary);
            assert_eq!(
                summary.results.len(),
                FAST_CASE_COUNT,
                "fast 子集算例数变化（{} != {}）：请同步更新 FAST_CASE_COUNT",
                summary.results.len(),
                FAST_CASE_COUNT
            );
            assert_eq!(summary.count(Status::Fail), 0, "fast 子集有失败算例");
            assert_eq!(summary.count(Status::Error), 0, "fast 子集有执行错误算例");
        }
        Err(error) => panic!("corpus runner 失败：{error}"),
    }
}

#[cfg(test)]
mod unit_tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn points_match_bijective_rejects_duplicate_hit() {
        let reference = vec![json!([0.0, 0.0, 0.0]), json!([1.0, 0.0, 0.0])];
        let tol = Tolerance {
            relative: 1e-6,
            absolute: 1e-6,
        };
        assert!(points_match_bijective(
            &reference,
            &[[1.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
            tol
        ));
        assert!(!points_match_bijective(
            &reference,
            &[[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
            tol
        ));
        // 两个期望点彼此很近时仍要求 1 对 1 匹配两个不同的实际点。
        let close_ref = vec![json!([0.0, 0.0, 0.0]), json!([1e-7, 0.0, 0.0])];
        assert!(!points_match_bijective(
            &close_ref,
            &[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]],
            tol
        ));
    }

    #[test]
    fn relative_tolerance_applies_to_small_nonzero_values() {
        let tol = Tolerance {
            relative: 1e-3,
            absolute: 0.0,
        };
        // 0 < |expected| < 1.0 时按相对误差判断，不能放大到 1.0 * relative。
        assert!(!number_ok(1e-4, 2e-4, tol));
        assert!(number_ok(1e-4, 1.0005e-4, tol));
        // expected == 0.0 且 absolute == 0.0 时保留 1.0 回退尺度以便残差断言。
        assert!(number_ok(0.0, 1e-12, tol));

        // 3D 小向量同理。
        assert!(!array_ok(&[1e-4, 0.0, 0.0], &[2e-4, 0.0, 0.0], tol));
        assert!(array_ok(&[1e-4, 0.0, 0.0], &[1.0005e-4, 0.0, 0.0], tol));
        assert!(array_ok(&[0.0, 0.0, 0.0], &[1e-12, 0.0, 0.0], tol));
    }

    #[test]
    fn error_kind_fails_when_mismatches_are_non_empty() {
        let case = Case {
            expect: None,
            id: "unit.error_extra_mismatch".into(),
            feature: "pipe".into(),
            op: "pipe_curve".into(),
            params: json!({
                "rail": { "kind": "line", "start": [0, 0, 0], "end": [0, 0, 3] },
                "radius": 0.0,
                "caps": true,
            }),
            reference: json!({
                "kind": "error",
                "values": {
                    "error_code": "pipe.radius",
                    "missing_metric": 1
                }
            }),
            tolerance: Tolerance {
                relative: 0.0,
                absolute: 0.0,
            },
            tags: Vec::new(),
            notes: String::new(),
            status: None,
            path: PathBuf::from("unit/error.json"),
        };
        let result = run_case(&case);
        assert_eq!(result.status, Status::Fail);
        assert!(!result.mismatches.is_empty());
    }
}
