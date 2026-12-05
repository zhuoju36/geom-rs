//! 3dm sidecar `kind:"brep"` JSON ↔ 中性 [`Brep`] 适配。
//!
//! # 输入口径
//!
//! C++ `bio/tools/3dm-sidecar/src/import.cpp` 的 `WriteBrepObjectFields` 输出：
//!
//! ```json
//! {"type":"object","kind":"brep","id":"…","index":0,
//!  "faces":[{"surface":{…},"orientation":"forward",
//!            "loops":[{"kind":"outer","trims":[
//!              {"curve2d":{…},"edge3d":{…},"start":[x,y,z],"end":[x,y,z],"tolerance":1e-6}
//!            ]}]}],
//!  "warnings":[]}
//! ```
//!
//! - 曲面 `kind`：`plane` / `bspline` / `revolution` / `extrusion`；
//! - 曲线 `kind`：`bspline`（C++ 对所有 2D/3D 曲线先 `GetNurbForm`）；
//! - NURBS 结点为 `distinct knots + multiplicities`（OCCT 口径，端点重数已 +1），
//!   这里展开成完整结点向量；回写时再压缩。
//!
//! # 已知缺口（M0）
//!
//! 3dm JSON **只有 face/loop/trim**，没有全局 edges/vertices/shells，也没有
//! `brep.closed/solid`、NURBS `closed/periodic`、曲面共享关系。因此导入：
//!
//! - `edges` / `vertices` 为空，`flags.topologyComplete = false`；
//! - 每条 trim 的 `curve3d` 是边曲线的**副本**，不是共享 edge；
//! - 每个 face 的曲面单独入表（同曲面被多 face 共享的信息丢失）；
//! - `trim.start/end` 原样保留，供环闭合校验与回写；M1 扩展 C++ sidecar
//!   输出完整拓扑后再填 `edges/vertices` 并置 `topologyComplete = true`。
//!
//! # 回写
//!
//! [`to_three_dm_value`] 生成 sidecar 兼容的嵌套 JSON；M0 只支持 NURBS 曲线与
//! plane/nurbs/revolution/extrusion 曲面（sidecar 能产出的子集）。解析曲面
//! `cylinder/cone/sphere/torus` 和 line/arc/polyline 曲线需要先转 NURBS（M1）。

use std::fmt;

use serde::de::DeserializeOwned;
use serde::Deserialize;
use serde_json::{json, Value};

use crate::brep::{Brep, Face, Loop, LoopKind, Trim};
use crate::curve::{Curve, NurbsCurve};
use crate::error::ValidationErrors;
use crate::math::{Point3, Vec3};
use crate::surface::{ExtrusionSurface, NurbsSurface, PlaneSurface, RevolutionSurface, Surface};
use crate::tolerance::DEFAULT_MODEL_TOLERANCE;

/// 导入结果：中性 Brep + sidecar 警告 + 已知缺口说明。
#[derive(Clone, Debug)]
pub struct ImportedBrep {
    pub brep: Brep,
    pub warnings: Vec<String>,
    /// M0 已知缺口（固定说明，便于调用方日志/报告）。
    pub gaps: Vec<String>,
}

impl ImportedBrep {
    /// M0 从 3dm JSON 导入时的已知缺口。
    pub fn known_gaps() -> Vec<String> {
        vec![
            "3dm sidecar 只输出 face/loop/trim，没有全局 edges/vertices/shells；edges/vertices 为空，topologyComplete=false。".to_string(),
            "trim 的 3D 曲线是边曲线副本，不共享 edge；曲面也按 face 各存一份。".to_string(),
            "3dm sidecar 未输出 closed/periodic/实体标志，M0 一律置 false；M1 由 C++ sidecar 补齐。".to_string(),
        ]
    }
}

/// 3dm 适配错误。每条错误都带 JSON 路径。
#[derive(Debug)]
pub enum ThreeDmError {
    /// 输入行不是 `kind:"brep"`（例如 header/done/其它对象）。
    NotBrep { kind: Option<String> },
    /// JSON 字段缺失或类型错误。
    Json {
        path: String,
        source: serde_json::Error,
    },
    /// 缺少必填字段（在类型反序列化前发现）。
    MissingField { path: String, field: &'static str },
    /// 曲面变体不在 M0 映射范围。
    UnsupportedSurface { kind: String, path: String },
    /// 曲线变体不在 M0 映射范围。
    UnsupportedCurve { kind: String, path: String },
    /// 写回时遇到 3dm 协议无法表达的拓扑（edges/vertices）。
    UnsupportedTopology { message: String },
    /// 数值/结构不变量错误。
    Invalid {
        code: &'static str,
        path: String,
        message: String,
    },
    /// 调用方在内层带上了完整校验错误。
    Validation(ValidationErrors),
}

impl ThreeDmError {
    fn invalid(code: &'static str, path: impl Into<String>, message: impl Into<String>) -> Self {
        Self::Invalid {
            code,
            path: path.into(),
            message: message.into(),
        }
    }
}

impl fmt::Display for ThreeDmError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotBrep { kind } => write!(
                formatter,
                "输入行不是 kind=\"brep\"（实际 kind = {}）",
                kind.as_deref().unwrap_or("<缺失>")
            ),
            Self::Json { path, source } => {
                write!(formatter, "{path}: JSON 字段错误：{source}")
            }
            Self::MissingField { path, field } => {
                write!(formatter, "{path}: 缺少字段 `{field}`")
            }
            Self::UnsupportedSurface { kind, path } => write!(
                formatter,
                "{path}: M0 不支持曲面 kind = {kind:?}（只支持 plane/bspline/revolution/extrusion）"
            ),
            Self::UnsupportedCurve { kind, path } => write!(
                formatter,
                "{path}: M0 不支持曲线 kind = {kind:?}（3dm sidecar 的 brep 曲线应全为 bspline）"
            ),
            Self::UnsupportedTopology { message } => {
                write!(formatter, "无法写回 3dm sidecar JSON：{message}")
            }
            Self::Invalid {
                code,
                path,
                message,
            } => write!(formatter, "{code} at {path}: {message}"),
            Self::Validation(errors) => write!(formatter, "{errors}"),
        }
    }
}

impl std::error::Error for ThreeDmError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Json { source, .. } => Some(source),
            Self::Validation(errors) => Some(errors),
            _ => None,
        }
    }
}

/// 解析一行 NDJSON；非 brep 行返回 [`ThreeDmError::NotBrep`]。
pub fn import_line(line: &str) -> Result<ImportedBrep, ThreeDmError> {
    let value: Value = serde_json::from_str(line).map_err(|source| ThreeDmError::Json {
        path: "line".to_string(),
        source,
    })?;
    import_value(&value)
}

/// 从已解析的 JSON 值导入一个 Brep 行。
pub fn import_value(value: &Value) -> Result<ImportedBrep, ThreeDmError> {
    // 先看 kind，避免把 header/done/曲线对象当成坏 Brep 报字段错误。
    let kind = value
        .get("kind")
        .and_then(Value::as_str)
        .map(str::to_string);
    if kind.as_deref() != Some("brep") {
        return Err(ThreeDmError::NotBrep { kind });
    }
    let line: ThreeDmLine = from_value(value, "line")?;

    let mut brep = Brep::new(DEFAULT_MODEL_TOLERANCE);
    brep.flags.topology_complete = false;

    for (face_index, face_value) in line.faces.iter().enumerate() {
        let face_path = format!("faces[{face_index}]");
        let face: ThreeDmFace = from_value(face_value, &face_path)?;
        let surface_path = format!("{face_path}.surface");
        let surface = parse_surface(&face.surface, &surface_path)?;
        let surface_index = brep.surfaces.len();
        brep.surfaces.push(surface);

        let reversed = match face.orientation.as_str() {
            "forward" => false,
            "reversed" => true,
            other => {
                return Err(ThreeDmError::invalid(
                    "face.orientation",
                    format!("{face_path}.orientation"),
                    format!("朝向必须是 forward/reversed，实际为 {other:?}"),
                ));
            }
        };

        let mut loop_indices = Vec::with_capacity(face.loops.len());
        for (loop_index, loop_value) in face.loops.iter().enumerate() {
            let loop_path = format!("{face_path}.loops[{loop_index}]");
            let loop_dto: ThreeDmLoop = from_value(loop_value, &loop_path)?;
            let kind = match loop_dto.kind.as_str() {
                "outer" => LoopKind::Outer,
                "inner" => LoopKind::Inner,
                other => {
                    return Err(ThreeDmError::invalid(
                        "loop.kind",
                        format!("{loop_path}.kind"),
                        format!("环类型必须是 outer/inner，实际为 {other:?}"),
                    ));
                }
            };
            let mut trim_indices = Vec::with_capacity(loop_dto.trims.len());
            for (trim_index, trim_dto) in loop_dto.trims.into_iter().enumerate() {
                let trim_path = format!("{loop_path}.trims[{trim_index}]");
                let mut trim = Trim {
                    curve_2d: None,
                    curve_3d: None,
                    edge: None,
                    reversed: false,
                    tolerance: trim_dto.tolerance.unwrap_or(DEFAULT_MODEL_TOLERANCE),
                    start: trim_dto.start.map(Point3::from_array),
                    end: trim_dto.end.map(Point3::from_array),
                };
                if let Some(curve_value) = &trim_dto.curve_2d {
                    let curve = parse_curve(curve_value, &format!("{trim_path}.curve2d"), 2)?;
                    trim.curve_2d = Some(brep.curves.len());
                    brep.curves.push(curve);
                }
                if let Some(curve_value) = &trim_dto.curve_3d {
                    let curve = parse_curve(curve_value, &format!("{trim_path}.edge3d"), 3)?;
                    // trim 在 loop 里的 3D 方向由 sidecar 编码在 edge3d.reversed 中；
                    // 中性层同时把该方向记到 trim.reversed，便于消费方无需看曲线。
                    trim.reversed = curve.reversed();
                    trim.curve_3d = Some(brep.curves.len());
                    brep.curves.push(curve);
                }
                trim_indices.push(brep.trims.len());
                brep.trims.push(trim);
            }
            loop_indices.push(brep.loops.len());
            brep.loops.push(Loop {
                kind,
                trims: trim_indices,
            });
        }

        brep.faces.push(Face {
            surface: surface_index,
            loops: loop_indices,
            reversed,
        });
    }

    Ok(ImportedBrep {
        brep,
        warnings: line.warnings,
        gaps: ImportedBrep::known_gaps(),
    })
}

/// 把中性 Brep 写成 3dm sidecar 兼容的嵌套 JSON。
///
/// M0 限制：
/// - `edges` / `vertices` 必须为空（sidecar JSON 无此结构）；
/// - 曲线必须全是 NURBS；曲面必须是 plane/nurbs/revolution/extrusion。
pub fn to_three_dm_value(brep: &Brep) -> Result<Value, ThreeDmError> {
    if !brep.edges.is_empty() || !brep.vertices.is_empty() {
        return Err(ThreeDmError::UnsupportedTopology {
            message: format!(
                "当前 Brep 有 {} 条边、{} 个顶点，而 3dm sidecar JSON 没有 edges/vertices 字段",
                brep.edges.len(),
                brep.vertices.len()
            ),
        });
    }
    if brep.faces.is_empty() {
        return Err(ThreeDmError::invalid(
            "brep.no-faces",
            "brep.faces",
            "至少需要一个 face 才能写回 3dm sidecar JSON",
        ));
    }

    let mut faces = Vec::with_capacity(brep.faces.len());
    for (face_index, face) in brep.faces.iter().enumerate() {
        let face_path = format!("faces[{face_index}]");
        let surface = brep.surfaces.get(face.surface).ok_or_else(|| {
            ThreeDmError::invalid(
                "index.out-of-range",
                format!("{face_path}.surface"),
                format!(
                    "曲面索引 {} 越界（surfaces 长度 {}）",
                    face.surface,
                    brep.surfaces.len()
                ),
            )
        })?;
        let surface_value = surface_to_value(surface, &format!("{face_path}.surface"))?;

        let mut loops = Vec::with_capacity(face.loops.len());
        for (loop_position, loop_index) in face.loops.iter().enumerate() {
            let loop_path = format!("{face_path}.loops[{loop_position}]");
            let loop_ = brep.loops.get(*loop_index).ok_or_else(|| {
                ThreeDmError::invalid(
                    "index.out-of-range",
                    loop_path.clone(),
                    format!(
                        "环索引 {loop_index} 越界（loops 长度 {}）",
                        brep.loops.len()
                    ),
                )
            })?;
            let mut trims = Vec::with_capacity(loop_.trims.len());
            for (trim_position, trim_index) in loop_.trims.iter().enumerate() {
                let trim_path = format!("{loop_path}.trims[{trim_position}]");
                let trim = brep.trims.get(*trim_index).ok_or_else(|| {
                    ThreeDmError::invalid(
                        "index.out-of-range",
                        trim_path.clone(),
                        format!(
                            "trim 索引 {trim_index} 越界（trims 长度 {}）",
                            brep.trims.len()
                        ),
                    )
                })?;
                if trim.curve_2d.is_none() && trim.curve_3d.is_none() {
                    return Err(ThreeDmError::invalid(
                        "trim.no-curve",
                        trim_path,
                        "trim 至少需要 curve2d / curve3d 之一",
                    ));
                }

                let mut trim_object = serde_json::Map::new();
                if let Some(index) = trim.curve_2d {
                    let curve = brep.curves.get(index).ok_or_else(|| {
                        ThreeDmError::invalid(
                            "index.out-of-range",
                            format!("{trim_path}.curve2d"),
                            format!(
                                "2D 曲线索引 {index} 越界（curves 长度 {}）",
                                brep.curves.len()
                            ),
                        )
                    })?;
                    trim_object.insert(
                        "curve2d".to_string(),
                        curve_to_value(curve, 2, &format!("{trim_path}.curve2d"))?,
                    );
                }
                if let Some(index) = trim.curve_3d {
                    let curve = brep.curves.get(index).ok_or_else(|| {
                        ThreeDmError::invalid(
                            "index.out-of-range",
                            format!("{trim_path}.curve3d"),
                            format!(
                                "3D 曲线索引 {index} 越界（curves 长度 {}）",
                                brep.curves.len()
                            ),
                        )
                    })?;
                    // 3D 边曲线在 loop 中的方向以 Trim.reversed 为准；sidecar
                    // 的 edge3d.reversed 正是这个方向。
                    let mut curve_value = curve_to_value(curve, 3, &format!("{trim_path}.edge3d"))?;
                    if let Some(object) = curve_value.as_object_mut() {
                        object.insert("reversed".to_string(), json!(trim.reversed));
                    }
                    trim_object.insert("edge3d".to_string(), curve_value);
                }
                trim_object.insert(
                    "start".to_string(),
                    point3_value(trim_start(brep, trim, &trim_path)?),
                );
                trim_object.insert(
                    "end".to_string(),
                    point3_value(trim_end(brep, trim, &trim_path)?),
                );
                if trim.tolerance.is_finite() && trim.tolerance > 0.0 {
                    trim_object.insert("tolerance".to_string(), json!(trim.tolerance));
                }
                trims.push(Value::Object(trim_object));
            }
            loops.push(json!({
                "kind": match loop_.kind { LoopKind::Outer => "outer", LoopKind::Inner => "inner" },
                "trims": trims,
            }));
        }

        faces.push(json!({
            "surface": surface_value,
            "orientation": if face.reversed { "reversed" } else { "forward" },
            "loops": loops,
        }));
    }

    Ok(json!({
        "type": "object",
        "kind": "brep",
        "faces": faces,
        "warnings": [],
    }))
}

/// 把中性 Brep 写成紧凑的 3dm sidecar JSON 文本（单行）。
pub fn to_three_dm_json(brep: &Brep) -> Result<String, ThreeDmError> {
    let value = to_three_dm_value(brep)?;
    serde_json::to_string(&value).map_err(|source| ThreeDmError::Json {
        path: "<three_dm_output>".to_string(),
        source,
    })
}

fn point3_value(point: Point3) -> Value {
    json!([point.x, point.y, point.z])
}

/// trim 起点：优先用 sidecar 端点，其次按方向取 3D 曲线端点。
fn trim_start(brep: &Brep, trim: &Trim, path: &str) -> Result<Point3, ThreeDmError> {
    trim.start
        .or_else(|| {
            trim.curve_3d
                .and_then(|index| brep.curves.get(index))
                .and_then(Curve::directed_start)
        })
        .ok_or_else(|| {
            ThreeDmError::invalid(
                "trim.start-missing",
                format!("{path}.start"),
                "trim 既没有 start 端点，也无法从 clamped 3D 曲线推导起点",
            )
        })
}

/// trim 终点：优先用 sidecar 端点，其次按方向取 3D 曲线端点。
fn trim_end(brep: &Brep, trim: &Trim, path: &str) -> Result<Point3, ThreeDmError> {
    trim.end
        .or_else(|| {
            trim.curve_3d
                .and_then(|index| brep.curves.get(index))
                .and_then(Curve::directed_end)
        })
        .ok_or_else(|| {
            ThreeDmError::invalid(
                "trim.end-missing",
                format!("{path}.end"),
                "trim 既没有 end 端点，也无法从 clamped 3D 曲线推导终点",
            )
        })
}

fn from_value<T: DeserializeOwned>(value: &Value, path: &str) -> Result<T, ThreeDmError> {
    T::deserialize(value).map_err(|source| ThreeDmError::Json {
        path: path.to_string(),
        source,
    })
}

fn value_kind<'a>(value: &'a Value, path: &str) -> Result<&'a str, ThreeDmError> {
    let object = value
        .as_object()
        .ok_or_else(|| ThreeDmError::invalid("value.type", path, "期望 JSON 对象"))?;
    object
        .get("kind")
        .and_then(Value::as_str)
        .ok_or(ThreeDmError::MissingField {
            path: path.to_string(),
            field: "kind",
        })
}

fn parse_surface(value: &Value, path: &str) -> Result<Surface, ThreeDmError> {
    let kind = value_kind(value, path)?;
    match kind {
        "plane" => {
            let plane: ThreeDmPlane = from_value(value, path)?;
            Ok(Surface::Plane(PlaneSurface {
                origin: Point3::from_array(plane.origin),
                normal: Vec3::from_array(plane.normal),
                x_axis: Vec3::from_array(plane.x_axis),
            }))
        }
        "bspline" => {
            let dto: ThreeDmNurbsSurface = from_value(value, path)?;
            Ok(Surface::Nurbs(parse_nurbs_surface(dto, path)?))
        }
        "revolution" => {
            let dto: ThreeDmRevolution = from_value(value, path)?;
            let curve_path = format!("{path}.curve");
            let curve = parse_curve(&dto.curve, &curve_path, 3)?;
            Ok(Surface::Revolution(RevolutionSurface {
                curve,
                axis_origin: Point3::from_array(dto.axis.origin),
                axis_direction: Vec3::from_array(dto.axis.direction),
            }))
        }
        "extrusion" => {
            let dto: ThreeDmExtrusion = from_value(value, path)?;
            let profile_path = format!("{path}.profile");
            let profile = parse_curve(&dto.profile, &profile_path, 3)?;
            Ok(Surface::Extrusion(ExtrusionSurface {
                profile,
                vector: Vec3::from_array(dto.vector),
            }))
        }
        other => Err(ThreeDmError::UnsupportedSurface {
            kind: other.to_string(),
            path: path.to_string(),
        }),
    }
}

fn parse_nurbs_surface(dto: ThreeDmNurbsSurface, path: &str) -> Result<NurbsSurface, ThreeDmError> {
    let rows = dto.poles.len();
    let columns = dto.poles.first().map_or(0, Vec::len);
    let control_points: Vec<Vec<Point3>> = dto
        .poles
        .iter()
        .map(|row| row.iter().map(|point| Point3::from_array(*point)).collect())
        .collect();

    let knots_u = expand_knots(
        &dto.knots_u,
        &dto.multiplicities_u,
        &format!("{path}.knotsU"),
    )?;
    let expected_u = rows.saturating_add(dto.degree_u).saturating_add(1);
    if knots_u.len() != expected_u {
        return Err(ThreeDmError::invalid(
            "nurbs.knot-count",
            format!("{path}.knotsU"),
            format!(
                "展开后 u 向结点数 {} 不等于行数 {rows} + degreeU {} + 1 = {expected_u}",
                knots_u.len(),
                dto.degree_u
            ),
        ));
    }
    let knots_v = expand_knots(
        &dto.knots_v,
        &dto.multiplicities_v,
        &format!("{path}.knotsV"),
    )?;
    let expected_v = columns.saturating_add(dto.degree_v).saturating_add(1);
    if knots_v.len() != expected_v {
        return Err(ThreeDmError::invalid(
            "nurbs.knot-count",
            format!("{path}.knotsV"),
            format!(
                "展开后 v 向结点数 {} 不等于列数 {columns} + degreeV {} + 1 = {expected_v}",
                knots_v.len(),
                dto.degree_v
            ),
        ));
    }

    let rational = dto.weights.is_some();
    let weights = dto.weights.unwrap_or_default();
    Ok(NurbsSurface {
        degree_u: dto.degree_u,
        degree_v: dto.degree_v,
        knots_u,
        knots_v,
        control_points,
        weights,
        rational,
        periodic_u: false,
        periodic_v: false,
    })
}

fn parse_curve(value: &Value, path: &str, dimension: usize) -> Result<Curve, ThreeDmError> {
    let kind = value_kind(value, path)?;
    if kind != "bspline" {
        return Err(ThreeDmError::UnsupportedCurve {
            kind: kind.to_string(),
            path: path.to_string(),
        });
    }
    let dto: ThreeDmCurve = from_value(value, path)?;
    if dimension != 2 && dimension != 3 {
        return Err(ThreeDmError::invalid(
            "value.dimension",
            path,
            format!("曲线维度只能是 2 或 3，实际为 {dimension}"),
        ));
    }
    if dto.poles.is_empty() {
        return Err(ThreeDmError::invalid(
            "nurbs.control-points",
            format!("{path}.poles"),
            "NURBS 曲线控制点不能为空",
        ));
    }
    let mut control_points = Vec::with_capacity(dto.poles.len());
    for (index, pole) in dto.poles.iter().enumerate() {
        if pole.len() != dimension {
            return Err(ThreeDmError::invalid(
                "value.dimension",
                format!("{path}.poles[{index}]"),
                format!("控制点维度 {} 与期望的 {dimension} 不一致", pole.len()),
            ));
        }
        let point = if dimension == 2 {
            Point3::new(pole[0], pole[1], 0.0)
        } else {
            Point3::new(pole[0], pole[1], pole[2])
        };
        control_points.push(point);
    }

    let knots = expand_knots(&dto.knots, &dto.multiplicities, &format!("{path}.knots"))?;
    let control_count = control_points.len();
    let expected = control_count.saturating_add(dto.degree).saturating_add(1);
    if knots.len() != expected {
        return Err(ThreeDmError::invalid(
            "nurbs.knot-count",
            format!("{path}.knots"),
            format!(
                "展开后结点数 {} 不等于控制点数 {control_count} + degree {} + 1 = {expected}",
                knots.len(),
                dto.degree
            ),
        ));
    }

    if let Some(domain) = dto.domain {
        if let (Some(a), Some(b)) = (knots.get(dto.degree), knots.get(control_count)) {
            if !approx_equal(domain[0], *a) || !approx_equal(domain[1], *b) {
                return Err(ThreeDmError::invalid(
                    "curve.domain-mismatch",
                    format!("{path}.domain"),
                    format!(
                        "输入域 [{}, {}] 与结点域 [{a}, {b}] 不一致；中性层不单独存域",
                        domain[0], domain[1]
                    ),
                ));
            }
        }
    }

    let rational = dto.weights.is_some();
    Ok(Curve::Nurbs(NurbsCurve {
        reversed: dto.reversed,
        degree: dto.degree,
        knots,
        control_points,
        weights: dto.weights.unwrap_or_default(),
        rational,
        closed: false,
        periodic: false,
    }))
}

fn approx_equal(a: f64, b: f64) -> bool {
    let scale = a.abs().max(b.abs()).max(1.0);
    (a - b).abs() <= 1e-9 * scale
}

fn expand_knots(
    knots: &[f64],
    multiplicities: &[usize],
    path: &str,
) -> Result<Vec<f64>, ThreeDmError> {
    if knots.len() != multiplicities.len() {
        return Err(ThreeDmError::invalid(
            "nurbs.knot-count",
            path,
            format!(
                "knots 数 {} 与 multiplicities 数 {} 不一致",
                knots.len(),
                multiplicities.len()
            ),
        ));
    }
    let total: usize = multiplicities.iter().sum();
    let mut expanded = Vec::with_capacity(total);
    for (index, (&knot, &multiplicity)) in knots.iter().zip(multiplicities.iter()).enumerate() {
        if multiplicity == 0 {
            return Err(ThreeDmError::invalid(
                "nurbs.knot-count",
                format!("{path}[{index}]"),
                "结点重数必须 >= 1",
            ));
        }
        for _ in 0..multiplicity {
            expanded.push(knot);
        }
    }
    Ok(expanded)
}

fn surface_to_value(surface: &Surface, path: &str) -> Result<Value, ThreeDmError> {
    match surface {
        Surface::Plane(plane) => Ok(json!({
            "kind": "plane",
            "origin": point3_value(plane.origin),
            "normal": [plane.normal.x, plane.normal.y, plane.normal.z],
            "xAxis": [plane.x_axis.x, plane.x_axis.y, plane.x_axis.z],
        })),
        Surface::Nurbs(nurbs) => nurbs_surface_to_value(nurbs, path),
        Surface::Revolution(revolution) => Ok(json!({
            "kind": "revolution",
            "curve": curve_to_value(&revolution.curve, 3, &format!("{path}.curve"))?,
            "axis": {
                "origin": point3_value(revolution.axis_origin),
                "direction": [
                    revolution.axis_direction.x,
                    revolution.axis_direction.y,
                    revolution.axis_direction.z
                ],
            },
        })),
        Surface::Extrusion(extrusion) => Ok(json!({
            "kind": "extrusion",
            "profile": curve_to_value(&extrusion.profile, 3, &format!("{path}.profile"))?,
            "vector": [
                extrusion.vector.x,
                extrusion.vector.y,
                extrusion.vector.z
            ],
        })),
        other => Err(ThreeDmError::UnsupportedSurface {
            kind: other.kind().to_string(),
            path: path.to_string(),
        }),
    }
}

fn nurbs_surface_to_value(nurbs: &NurbsSurface, path: &str) -> Result<Value, ThreeDmError> {
    let rows = nurbs.control_points.len();
    let columns = nurbs.control_points.first().map_or(0, Vec::len);
    if rows == 0 || columns == 0 {
        return Err(ThreeDmError::invalid(
            "nurbs.control-points",
            format!("{path}.controlPoints"),
            "NURBS 曲面控制点网格不能为空",
        ));
    }
    let expected_u = rows.saturating_add(nurbs.degree_u).saturating_add(1);
    if nurbs.knots_u.len() != expected_u {
        return Err(ThreeDmError::invalid(
            "nurbs.knot-count",
            format!("{path}.knotsU"),
            format!(
                "u 向结点数 {} 不等于行数 {rows} + degreeU {} + 1 = {expected_u}",
                nurbs.knots_u.len(),
                nurbs.degree_u
            ),
        ));
    }
    let expected_v = columns.saturating_add(nurbs.degree_v).saturating_add(1);
    if nurbs.knots_v.len() != expected_v {
        return Err(ThreeDmError::invalid(
            "nurbs.knot-count",
            format!("{path}.knotsV"),
            format!(
                "v 向结点数 {} 不等于列数 {columns} + degreeV {} + 1 = {expected_v}",
                nurbs.knots_v.len(),
                nurbs.degree_v
            ),
        ));
    }

    let mut poles = Vec::with_capacity(rows);
    for (row, points) in nurbs.control_points.iter().enumerate() {
        if points.len() != columns {
            return Err(ThreeDmError::invalid(
                "nurbs.control-points",
                format!("{path}.controlPoints[{row}]"),
                format!(
                    "控制点网格不是矩形：第 {row} 行有 {} 个点，期望 {columns}",
                    points.len()
                ),
            ));
        }
        let mut row_values = Vec::with_capacity(columns);
        for point in points {
            ensure_finite_point(*point, path)?;
            row_values.push(point3_value(*point));
        }
        poles.push(Value::Array(row_values));
    }

    let (knots_u, multiplicities_u) = collapse_knots(&nurbs.knots_u);
    let (knots_v, multiplicities_v) = collapse_knots(&nurbs.knots_v);
    let mut object = serde_json::Map::new();
    object.insert("kind".to_string(), json!("bspline"));
    object.insert("degreeU".to_string(), json!(nurbs.degree_u));
    object.insert("degreeV".to_string(), json!(nurbs.degree_v));
    object.insert("poles".to_string(), Value::Array(poles));
    if nurbs.rational {
        if nurbs.weights.len() != rows
            || nurbs
                .weights
                .iter()
                .any(|row_weights| row_weights.len() != columns)
        {
            return Err(ThreeDmError::invalid(
                "nurbs.weights",
                format!("{path}.weights"),
                format!("权重网格必须与 {rows}×{columns} 控制点网格同形"),
            ));
        }
        let weights: Vec<Value> = nurbs.weights.iter().map(|row| json!(row)).collect();
        object.insert("weights".to_string(), Value::Array(weights));
    } else if !nurbs.weights.is_empty() {
        return Err(ThreeDmError::invalid(
            "nurbs.weights-unexpected",
            format!("{path}.weights"),
            "非有理曲面的 weights 必须为空",
        ));
    }
    object.insert("knotsU".to_string(), json!(knots_u));
    object.insert("multiplicitiesU".to_string(), json!(multiplicities_u));
    object.insert("knotsV".to_string(), json!(knots_v));
    object.insert("multiplicitiesV".to_string(), json!(multiplicities_v));
    Ok(Value::Object(object))
}

fn curve_to_value(curve: &Curve, dimension: usize, path: &str) -> Result<Value, ThreeDmError> {
    let Curve::Nurbs(nurbs) = curve else {
        return Err(ThreeDmError::UnsupportedCurve {
            kind: curve.kind().to_string(),
            path: path.to_string(),
        });
    };
    let expected = nurbs
        .control_points
        .len()
        .saturating_add(nurbs.degree)
        .saturating_add(1);
    if nurbs.knots.len() != expected {
        return Err(ThreeDmError::invalid(
            "nurbs.knot-count",
            format!("{path}.knots"),
            format!(
                "结点数 {} 不等于控制点数 {} + degree {} + 1 = {expected}",
                nurbs.knots.len(),
                nurbs.control_points.len(),
                nurbs.degree
            ),
        ));
    }
    if nurbs.rational && nurbs.weights.len() != nurbs.control_points.len() {
        return Err(ThreeDmError::invalid(
            "nurbs.weights",
            format!("{path}.weights"),
            format!(
                "权重数 {} 与控制点数 {} 不一致",
                nurbs.weights.len(),
                nurbs.control_points.len()
            ),
        ));
    }
    if !nurbs.rational && !nurbs.weights.is_empty() {
        return Err(ThreeDmError::invalid(
            "nurbs.weights-unexpected",
            format!("{path}.weights"),
            "非有理曲线的 weights 必须为空",
        ));
    }

    let mut poles = Vec::with_capacity(nurbs.control_points.len());
    for point in &nurbs.control_points {
        ensure_finite_point(*point, path)?;
        let value = if dimension == 2 {
            if point.z != 0.0 {
                return Err(ThreeDmError::invalid(
                    "curve.2d-z",
                    format!("{path}.controlPoints"),
                    format!("2D 曲线控制点的 z 必须为 0，实际为 {}", point.z),
                ));
            }
            json!([point.x, point.y])
        } else {
            point3_value(*point)
        };
        poles.push(value);
    }

    let (knots, multiplicities) = collapse_knots(&nurbs.knots);
    let domain = nurbs.knot_domain().ok_or_else(|| {
        ThreeDmError::invalid(
            "nurbs.knot-count",
            format!("{path}.knots"),
            "无法从结点向量推导曲线参数域",
        )
    })?;
    let mut object = serde_json::Map::new();
    object.insert("kind".to_string(), json!("bspline"));
    object.insert("degree".to_string(), json!(nurbs.degree));
    object.insert("poles".to_string(), Value::Array(poles));
    if nurbs.rational {
        object.insert("weights".to_string(), json!(nurbs.weights));
    }
    object.insert("knots".to_string(), json!(knots));
    object.insert("multiplicities".to_string(), json!(multiplicities));
    object.insert("domain".to_string(), json!(domain));
    object.insert("reversed".to_string(), json!(nurbs.reversed));
    Ok(Value::Object(object))
}

fn ensure_finite_point(point: Point3, path: &str) -> Result<(), ThreeDmError> {
    if point.is_finite() {
        Ok(())
    } else {
        Err(ThreeDmError::invalid(
            "value.non-finite",
            format!("{path}.controlPoints"),
            format!("控制点坐标必须是有限数，实际为 {point}"),
        ))
    }
}

fn collapse_knots(knots: &[f64]) -> (Vec<f64>, Vec<usize>) {
    let mut distinct = Vec::new();
    let mut multiplicities = Vec::new();
    for &knot in knots {
        if distinct.last() == Some(&knot) {
            if let Some(last) = multiplicities.last_mut() {
                *last += 1;
            }
        } else {
            distinct.push(knot);
            multiplicities.push(1);
        }
    }
    (distinct, multiplicities)
}

/* ─────────────────────────── DTO ─────────────────────────── */

#[derive(Debug, Deserialize)]
struct ThreeDmLine {
    #[serde(default)]
    faces: Vec<Value>,
    #[serde(default)]
    warnings: Vec<String>,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
struct ThreeDmFace {
    surface: Value,
    #[serde(default = "forward_orientation")]
    orientation: String,
    #[serde(default)]
    loops: Vec<Value>,
}

fn forward_orientation() -> String {
    "forward".to_string()
}

#[derive(Debug, Deserialize)]
struct ThreeDmLoop {
    kind: String,
    #[serde(default)]
    trims: Vec<ThreeDmTrim>,
}

#[derive(Debug, Deserialize)]
struct ThreeDmTrim {
    #[serde(rename = "curve2d", default)]
    curve_2d: Option<Value>,
    #[serde(rename = "edge3d", default)]
    curve_3d: Option<Value>,
    #[serde(default)]
    start: Option<[f64; 3]>,
    #[serde(default)]
    end: Option<[f64; 3]>,
    #[serde(default)]
    tolerance: Option<f64>,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
struct ThreeDmPlane {
    origin: [f64; 3],
    normal: [f64; 3],
    #[serde(rename = "xAxis")]
    x_axis: [f64; 3],
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
struct ThreeDmCurve {
    degree: usize,
    #[serde(default)]
    poles: Vec<Vec<f64>>,
    #[serde(default)]
    weights: Option<Vec<f64>>,
    #[serde(default)]
    knots: Vec<f64>,
    #[serde(default)]
    multiplicities: Vec<usize>,
    #[serde(default)]
    domain: Option<[f64; 2]>,
    #[serde(default)]
    reversed: bool,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
struct ThreeDmNurbsSurface {
    #[serde(rename = "degreeU")]
    degree_u: usize,
    #[serde(rename = "degreeV")]
    degree_v: usize,
    poles: Vec<Vec<[f64; 3]>>,
    #[serde(default)]
    weights: Option<Vec<Vec<f64>>>,
    #[serde(rename = "knotsU")]
    knots_u: Vec<f64>,
    #[serde(rename = "multiplicitiesU")]
    multiplicities_u: Vec<usize>,
    #[serde(rename = "knotsV")]
    knots_v: Vec<f64>,
    #[serde(rename = "multiplicitiesV")]
    multiplicities_v: Vec<usize>,
}

#[derive(Debug, Deserialize)]
struct ThreeDmRevolution {
    curve: Value,
    axis: ThreeDmAxis,
}

#[derive(Debug, Deserialize)]
struct ThreeDmAxis {
    origin: [f64; 3],
    direction: [f64; 3],
}

#[derive(Debug, Deserialize)]
struct ThreeDmExtrusion {
    profile: Value,
    vector: [f64; 3],
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_non_brep_line() {
        let error = import_line(r#"{"type":"done","stats":{}}"#).unwrap_err();
        assert!(matches!(error, ThreeDmError::NotBrep { .. }));
    }

    #[test]
    fn rejects_malformed_json() {
        let error = import_line("{not json}").unwrap_err();
        assert!(matches!(error, ThreeDmError::Json { .. }));
    }

    #[test]
    fn knot_expand_and_collapse_roundtrip() {
        let knots = [0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0];
        let (distinct, multiplicities) = collapse_knots(&knots);
        assert_eq!(distinct, vec![0.0, 0.25, 0.5, 0.75, 1.0]);
        assert_eq!(multiplicities, vec![3, 1, 1, 1, 3]);
        let expanded = expand_knots(&distinct, &multiplicities, "test").unwrap();
        assert_eq!(expanded, knots);
    }

    #[test]
    fn zero_multiplicity_is_rejected() {
        let error = expand_knots(&[0.0, 1.0], &[0, 2], "curves[0].knots").unwrap_err();
        assert!(matches!(
            error,
            ThreeDmError::Invalid {
                code: "nurbs.knot-count",
                ..
            }
        ));
    }

    #[test]
    fn writes_back_unsupported_topology_error() {
        let mut brep = Brep::default();
        brep.edges.push(crate::brep::Edge {
            curve: 0,
            vertex_start: None,
            vertex_end: None,
            tolerance: 1e-6,
        });
        let error = to_three_dm_value(&brep).unwrap_err();
        assert!(matches!(error, ThreeDmError::UnsupportedTopology { .. }));
    }
}
