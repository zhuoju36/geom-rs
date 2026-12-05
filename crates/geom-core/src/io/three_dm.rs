//! 3dm sidecar `kind:"brep"` JSON ↔ 中性 [`Brep`] 适配。
//!
//! # 输入口径
//!
//! C++ `bio/tools/3dm-sidecar/src/import.cpp` 的 `WriteBrepObjectFields` 输出。
//! 旧行（无 `--breps-topology`）只有嵌套 faces：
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
//! 新行（`--breps-topology`）额外带全局索引表 `topology`：
//!
//! ```json
//! {"topology":{
//!   "surfaces":[{surface…}], "curves":[{curve…}],
//!   "vertices":[{"point":[x,y,z],"tolerance":1e-6}],
//!   "edges":[{"curve":0,"vertexStart":0,"vertexEnd":1,"tolerance":1e-6,"domain":[t0,t1]}],
//!   "trims":[{"curve2d":{…}|null,"curve3d":0|null,"edge":0,"reversed":false,
//!             "tolerance":1e-6}],
//!   "loops":[{"kind":"outer","trims":[0,1,2,3]}],
//!   "faces":[{"surface":0,"loops":[0],"orientation":"forward"}],
//!   "shells":[{"faces":[0,1],"closed":true}],
//!   "flags":{"closed":true,"solid":true,"periodicU":false,"periodicV":false}}}
//! ```
//!
//! 方向约定（与 C++ 端一致）：
//! - `topology.curves[]` 是 `m_C3` 的原始参数化，`reversed=false`；
//! - `topology.edges[].domain` 按 **edge 方向**排列：递增=与曲线同向，递减=反向；
//! - `topology.trims[].reversed` 是 ON_Brep 的 `m_bRev3d`（trim 相对 edge 方向）。
//!   导入后 `Trim.reversed` 统一成“相对曲线参数方向”（= 该值 XOR edge 递减方向）。
//!
//! - 曲面 `kind`：`plane` / `bspline` / `revolution` / `extrusion`；
//! - 曲线 `kind`：`bspline`（C++ 对所有 2D/3D 曲线先 `GetNurbForm`）；
//! - NURBS 结点为 `distinct knots + multiplicities`（OCCT 口径，端点重数已 +1），
//!   这里展开成完整结点向量；回写时再压缩。
//!
//! # 无 topology 的旧行
//!
//! 没有全局 edges/vertices/shells，也没有 `closed/solid` 标志。导入后
//! `edges/vertices/shells` 为空、`flags.topologyComplete=false`；每条 trim 的
//! `curve3d` 是边曲线副本。有 `topology` 时这些缺口全部补齐。
//!
//! # 回写
//!
//! [`to_three_dm_value`]：`topologyComplete` 时同时输出旧的嵌套 `faces` 和新
//! `topology`（旧消费方不用改）；否则只输出 `faces`。只支持 NURBS 曲线与
//! plane/nurbs/revolution/extrusion 曲面（sidecar 能产出的子集）。

use std::fmt;

use serde::de::DeserializeOwned;
use serde::Deserialize;
use serde_json::{json, Value};

use crate::brep::{Brep, Edge, Face, Loop, LoopKind, Shell, Trim, Vertex};
use crate::curve::{Curve, NurbsCurve};
use crate::error::ValidationErrors;
use crate::math::{Point3, Vec3};
use crate::surface::{ExtrusionSurface, NurbsSurface, PlaneSurface, RevolutionSurface, Surface};
use crate::tolerance::{is_positive_finite, DEFAULT_MODEL_TOLERANCE};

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
///
/// 有 `topology` 时按索引表构建完整 Brep（`topologyComplete=true`）；否则保持
/// 旧嵌套 `faces` 路径（`topologyComplete=false`），两种行都能继续消费。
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
    if let Some(topology) = &line.topology {
        import_topology(topology, &line.warnings)
    } else {
        import_faces_only(&line)
    }
}

/// 旧路径：只有嵌套 `faces`（无全局拓扑）。
fn import_faces_only(line: &ThreeDmLine) -> Result<ImportedBrep, ThreeDmError> {
    let mut brep = Brep::new(DEFAULT_MODEL_TOLERANCE);
    brep.flags.topology_complete = false;

    for (face_index, face_value) in line.faces.iter().enumerate() {
        let face_path = format!("faces[{face_index}]");
        let face: ThreeDmFace = from_value(face_value, &face_path)?;
        let surface_path = format!("{face_path}.surface");
        let surface = parse_surface(&face.surface, &surface_path)?;
        let surface_index = brep.surfaces.len();
        brep.surfaces.push(surface);

        let reversed = parse_orientation(&face.orientation, &format!("{face_path}.orientation"))?;

        let mut loop_indices = Vec::with_capacity(face.loops.len());
        for (loop_index, loop_value) in face.loops.iter().enumerate() {
            let loop_path = format!("{face_path}.loops[{loop_index}]");
            let loop_dto: ThreeDmLoop = from_value(loop_value, &loop_path)?;
            let kind = parse_loop_kind(&loop_dto.kind, &format!("{loop_path}.kind"))?;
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
        warnings: line.warnings.clone(),
        gaps: ImportedBrep::known_gaps(),
    })
}

/// 完整拓扑路径：按索引表构建 surfaces/curves/edges/vertices/loops/trims/
/// faces/shells/flags，并置 `topologyComplete=true`。
///
/// 结构错误（索引越界、悬空引用、trim→edge 曲线不一致）在这里就以带 JSON 路径
/// 的可读错误返回；`closed/solid` 与 shells 的一致性等语义问题交给
/// [`Brep::validate`]（解析与几何校验分离）。
fn import_topology(topology: &Value, warnings: &[String]) -> Result<ImportedBrep, ThreeDmError> {
    let dto: ThreeDmTopology = from_value(topology, "topology")?;
    let mut brep = Brep::new(DEFAULT_MODEL_TOLERANCE);
    brep.flags.topology_complete = true;

    if dto.faces.is_empty() {
        return Err(ThreeDmError::invalid(
            "topology.no-faces",
            "topology.faces",
            "topology 至少需要 1 个 face",
        ));
    }

    for (index, value) in dto.surfaces.iter().enumerate() {
        let path = format!("topology.surfaces[{index}]");
        brep.surfaces.push(parse_surface(value, &path)?);
    }
    for (index, value) in dto.curves.iter().enumerate() {
        let path = format!("topology.curves[{index}]");
        brep.curves.push(parse_curve(value, &path, 3)?);
    }
    for (index, value) in dto.vertices.iter().enumerate() {
        let path = format!("topology.vertices[{index}]");
        let point = Point3::from_array(value.point);
        if !point.is_finite() {
            return Err(ThreeDmError::invalid(
                "value.non-finite",
                format!("{path}.point"),
                "顶点坐标必须是有限数",
            ));
        }
        let tolerance = value.tolerance.unwrap_or(DEFAULT_MODEL_TOLERANCE);
        if !is_positive_finite(tolerance) {
            return Err(ThreeDmError::invalid(
                "tolerance.non-positive",
                format!("{path}.tolerance"),
                format!("顶点容差必须是有限正数，实际为 {tolerance}"),
            ));
        }
        brep.vertices.push(Vertex { point, tolerance });
    }

    for (index, value) in dto.edges.iter().enumerate() {
        let path = format!("topology.edges[{index}]");
        if value.curve >= dto.curves.len() {
            return Err(ThreeDmError::invalid(
                "index.out-of-range",
                format!("{path}.curve"),
                format!(
                    "曲线索引 {} 越界（topology.curves 长度 {}）",
                    value.curve,
                    dto.curves.len()
                ),
            ));
        }
        for (field, vertex) in [
            ("vertexStart", value.vertex_start),
            ("vertexEnd", value.vertex_end),
        ] {
            if let Some(vertex) = vertex {
                if vertex >= dto.vertices.len() {
                    return Err(ThreeDmError::invalid(
                        "index.out-of-range",
                        format!("{path}.{field}"),
                        format!(
                            "顶点索引 {vertex} 越界（topology.vertices 长度 {}）",
                            dto.vertices.len()
                        ),
                    ));
                }
            }
        }
        let tolerance = value.tolerance.unwrap_or(DEFAULT_MODEL_TOLERANCE);
        if !is_positive_finite(tolerance) {
            return Err(ThreeDmError::invalid(
                "tolerance.non-positive",
                format!("{path}.tolerance"),
                format!("边容差必须是有限正数，实际为 {tolerance}"),
            ));
        }
        if let Some(domain) = value.domain {
            if !domain[0].is_finite() || !domain[1].is_finite() || domain[0] == domain[1] {
                return Err(ThreeDmError::invalid(
                    "edge.domain",
                    format!("{path}.domain"),
                    format!(
                        "edge 参数域必须是长度非 0 的有限区间，实际为 [{}, {}]",
                        domain[0], domain[1]
                    ),
                ));
            }
        }
        brep.edges.push(Edge {
            curve: value.curve,
            vertex_start: value.vertex_start,
            vertex_end: value.vertex_end,
            tolerance,
            domain: value.domain,
        });
    }

    for (index, value) in dto.trims.iter().enumerate() {
        let path = format!("topology.trims[{index}]");
        let mut trim = Trim {
            curve_2d: None,
            curve_3d: None,
            edge: None,
            reversed: value.reversed,
            tolerance: value.tolerance.unwrap_or(DEFAULT_MODEL_TOLERANCE),
            start: None,
            end: None,
        };
        if let Some(curve_value) = &value.curve_2d {
            let curve = parse_curve(curve_value, &format!("{path}.curve2d"), 2)?;
            trim.curve_2d = Some(brep.curves.len());
            brep.curves.push(curve);
        }
        if let Some(curve_index) = value.curve_3d {
            if curve_index >= dto.curves.len() {
                return Err(ThreeDmError::invalid(
                    "index.out-of-range",
                    format!("{path}.curve3d"),
                    format!(
                        "曲线索引 {curve_index} 越界（topology.curves 长度 {}）",
                        dto.curves.len()
                    ),
                ));
            }
            trim.curve_3d = Some(curve_index);
        }
        if let Some(edge_index) = value.edge {
            if edge_index >= dto.edges.len() {
                return Err(ThreeDmError::invalid(
                    "index.out-of-range",
                    format!("{path}.edge"),
                    format!(
                        "edge 索引 {edge_index} 越界（topology.edges 长度 {}）",
                        dto.edges.len()
                    ),
                ));
            }
            let edge_dto = &dto.edges[edge_index];
            match value.curve_3d {
                Some(curve_index) if curve_index == edge_dto.curve => {}
                Some(curve_index) => {
                    return Err(ThreeDmError::invalid(
                        "trim.edge-curve-mismatch",
                        format!("{path}.curve3d"),
                        format!(
                            "trim 的 curve3d 索引 {curve_index} 与 edge[{edge_index}].curve {} 不一致",
                            edge_dto.curve
                        ),
                    ));
                }
                None => {
                    return Err(ThreeDmError::invalid(
                        "trim.edge-curve-missing",
                        format!("{path}.curve3d"),
                        format!("trim 引用了 edge[{edge_index}] 但没有 curve3d"),
                    ));
                }
            }
            trim.edge = Some(edge_index);
            // topology 的 trim.reversed 是 ON_Brep 的 m_bRev3d（相对 edge 方向）；
            // 中性层口径是相对曲线参数方向，需异或 edge.domain 的递减方向。
            let edge_reversed = edge_dto.domain.is_some_and(|domain| domain[0] > domain[1]);
            trim.reversed = value.reversed ^ edge_reversed;
        }
        if trim.curve_3d.is_some() && trim.edge.is_none() {
            return Err(ThreeDmError::invalid(
                "trim.curve3d-without-edge",
                format!("{path}.curve3d"),
                "topology 里 3D 曲线必须挂在 edge 上；只有 2D 曲线的 trim 请把 curve3d 设为 null",
            ));
        }
        if trim.curve_2d.is_none() && trim.curve_3d.is_none() && trim.edge.is_none() {
            return Err(ThreeDmError::invalid(
                "trim.no-curve",
                path.clone(),
                "topology trim 至少需要 curve2d / curve3d / edge 之一",
            ));
        }
        if !is_positive_finite(trim.tolerance) {
            return Err(ThreeDmError::invalid(
                "tolerance.non-positive",
                format!("{path}.tolerance"),
                format!("trim 容差必须是有限正数，实际为 {}", trim.tolerance),
            ));
        }
        brep.trims.push(trim);
    }

    for (index, value) in dto.loops.iter().enumerate() {
        let path = format!("topology.loops[{index}]");
        let kind = parse_loop_kind(&value.kind, &format!("{path}.kind"))?;
        for (position, trim_index) in value.trims.iter().enumerate() {
            if *trim_index >= dto.trims.len() {
                return Err(ThreeDmError::invalid(
                    "index.out-of-range",
                    format!("{path}.trims[{position}]"),
                    format!(
                        "trim 索引 {trim_index} 越界（topology.trims 长度 {}）",
                        dto.trims.len()
                    ),
                ));
            }
        }
        brep.loops.push(Loop {
            kind,
            trims: value.trims.clone(),
        });
    }

    for (index, value) in dto.faces.iter().enumerate() {
        let path = format!("topology.faces[{index}]");
        if value.surface >= dto.surfaces.len() {
            return Err(ThreeDmError::invalid(
                "index.out-of-range",
                format!("{path}.surface"),
                format!(
                    "曲面索引 {} 越界（topology.surfaces 长度 {}）",
                    value.surface,
                    dto.surfaces.len()
                ),
            ));
        }
        for (position, loop_index) in value.loops.iter().enumerate() {
            if *loop_index >= dto.loops.len() {
                return Err(ThreeDmError::invalid(
                    "index.out-of-range",
                    format!("{path}.loops[{position}]"),
                    format!(
                        "环索引 {loop_index} 越界（topology.loops 长度 {}）",
                        dto.loops.len()
                    ),
                ));
            }
        }
        let reversed = parse_orientation(&value.orientation, &format!("{path}.orientation"))?;
        brep.faces.push(Face {
            surface: value.surface,
            loops: value.loops.clone(),
            reversed,
        });
    }

    for (index, value) in dto.shells.iter().enumerate() {
        let path = format!("topology.shells[{index}]");
        for (position, face_index) in value.faces.iter().enumerate() {
            if *face_index >= dto.faces.len() {
                return Err(ThreeDmError::invalid(
                    "index.out-of-range",
                    format!("{path}.faces[{position}]"),
                    format!(
                        "面索引 {face_index} 越界（topology.faces 长度 {}）",
                        dto.faces.len()
                    ),
                ));
            }
        }
        brep.shells.push(Shell {
            faces: value.faces.clone(),
            closed: value.closed,
        });
    }

    if let Some(flags) = &dto.flags {
        brep.flags.solid = flags.solid.unwrap_or(false);
        brep.flags.closed = flags.closed.unwrap_or(false);
        brep.flags.periodic_u = flags.periodic_u;
        brep.flags.periodic_v = flags.periodic_v;
    }

    Ok(ImportedBrep {
        brep,
        warnings: warnings.to_vec(),
        gaps: Vec::new(),
    })
}

fn parse_orientation(value: &str, path: &str) -> Result<bool, ThreeDmError> {
    match value {
        "forward" => Ok(false),
        "reversed" => Ok(true),
        other => Err(ThreeDmError::invalid(
            "face.orientation",
            path,
            format!("朝向必须是 forward/reversed，实际为 {other:?}"),
        )),
    }
}

fn parse_loop_kind(value: &str, path: &str) -> Result<LoopKind, ThreeDmError> {
    match value {
        "outer" => Ok(LoopKind::Outer),
        "inner" => Ok(LoopKind::Inner),
        other => Err(ThreeDmError::invalid(
            "loop.kind",
            path,
            format!("环类型必须是 outer/inner，实际为 {other:?}"),
        )),
    }
}

/// 把中性 Brep 写成 3dm sidecar 兼容 JSON。
///
/// - `topologyComplete`：同时输出旧的嵌套 `faces` 和新的 `topology` 索引表
///   （旧消费方仍读 `faces`）；
/// - 否则只输出嵌套 `faces`，且要求 `edges` / `vertices` 为空。
///
/// 曲线必须全是 NURBS；曲面必须是 plane/nurbs/revolution/extrusion。
pub fn to_three_dm_value(brep: &Brep) -> Result<Value, ThreeDmError> {
    if brep.flags.topology_complete {
        to_three_dm_value_with_topology(brep)
    } else {
        to_three_dm_value_faces_only(brep)
    }
}

/// 旧路径回写：只有嵌套 `faces`。
fn to_three_dm_value_faces_only(brep: &Brep) -> Result<Value, ThreeDmError> {
    if !brep.edges.is_empty() || !brep.vertices.is_empty() {
        return Err(ThreeDmError::UnsupportedTopology {
            message: format!(
                "当前 Brep 有 {} 条边、{} 个顶点，但 flags.topologyComplete=false，\
                 3dm 旧 JSON 没有 edges/vertices 字段；请设置 topologyComplete=true 走完整拓扑回写",
                brep.edges.len(),
                brep.vertices.len()
            ),
        });
    }
    ensure_has_faces(brep)?;
    let faces = legacy_faces_value(brep)?;
    Ok(json!({
        "type": "object",
        "kind": "brep",
        "faces": faces,
        "warnings": [],
    }))
}

/// 完整拓扑回写：`faces`（旧消费方）+ `topology`（索引表）。
fn to_three_dm_value_with_topology(brep: &Brep) -> Result<Value, ThreeDmError> {
    ensure_has_faces(brep)?;
    // 先做一次语义校验，避免把悬空引用/closed 与 shells 不一致的拓扑写成 JSON。
    brep.validate().map_err(ThreeDmError::Validation)?;
    let faces = legacy_faces_value(brep)?;
    let topology = topology_value(brep)?;
    Ok(json!({
        "type": "object",
        "kind": "brep",
        "faces": faces,
        "topology": topology,
        "warnings": [],
    }))
}

fn ensure_has_faces(brep: &Brep) -> Result<(), ThreeDmError> {
    if brep.faces.is_empty() {
        return Err(ThreeDmError::invalid(
            "brep.no-faces",
            "brep.faces",
            "至少需要一个 face 才能写回 3dm sidecar JSON",
        ));
    }
    Ok(())
}

/// 嵌套 `faces` 值（旧协议），供两条回写路径复用。
fn legacy_faces_value(brep: &Brep) -> Result<Vec<Value>, ThreeDmError> {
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
                        // 完整拓扑行：edge 可能只用了曲线的一段，把 domain 收窄到
                        // edge 区间（递增；方向仍由 reversed 表达）。
                        if let Some(domain) = legacy_trim_domain(brep, trim) {
                            object.insert("domain".to_string(), json!(domain));
                        }
                    }
                    trim_object.insert("edge3d".to_string(), curve_value);
                }
                trim_object.insert(
                    "start".to_string(),
                    point3_value(trim_start(brep, *trim_index, &trim_path)?),
                );
                trim_object.insert(
                    "end".to_string(),
                    point3_value(trim_end(brep, *trim_index, &trim_path)?),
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
    Ok(faces)
}

/// 嵌套 edge3d 的参数域：完整拓扑行取 edge 区间（NURBS 参数空间，递增）。
fn legacy_trim_domain(brep: &Brep, trim: &Trim) -> Option<[f64; 2]> {
    let domain = brep.edges.get(trim.edge?)?.domain?;
    Some([domain[0].min(domain[1]), domain[0].max(domain[1])])
}

/// 构造 `topology` 索引表（`--breps-topology` 的反向结构）。
fn topology_value(brep: &Brep) -> Result<Value, ThreeDmError> {
    // 3D 曲线表：只收录被 edge 引用的曲线（curves 表里剩下的都是 2D trim 曲线）。
    let mut curve_map: Vec<Option<usize>> = vec![None; brep.curves.len()];
    let mut curve_order = Vec::new();
    for (edge_index, edge) in brep.edges.iter().enumerate() {
        if edge.curve >= brep.curves.len() {
            return Err(ThreeDmError::invalid(
                "index.out-of-range",
                format!("edges[{edge_index}].curve"),
                format!(
                    "曲线索引 {} 越界（curves 长度 {}）",
                    edge.curve,
                    brep.curves.len()
                ),
            ));
        }
        if curve_map[edge.curve].is_none() {
            curve_map[edge.curve] = Some(curve_order.len());
            curve_order.push(edge.curve);
        }
    }
    for (trim_index, trim) in brep.trims.iter().enumerate() {
        if let Some(index) = trim.curve_3d {
            if index >= brep.curves.len() {
                return Err(ThreeDmError::invalid(
                    "index.out-of-range",
                    format!("trims[{trim_index}].curve3d"),
                    format!(
                        "3D 曲线索引 {index} 越界（curves 长度 {}）",
                        brep.curves.len()
                    ),
                ));
            }
            if curve_map[index].is_none() {
                return Err(ThreeDmError::invalid(
                    "trim.curve3d-not-edge-curve",
                    format!("trims[{trim_index}].curve3d"),
                    format!(
                        "curve3d 索引 {index} 不属于任何 edge；topologyComplete 回写要求 3D 曲线都挂在 edge 上"
                    ),
                ));
            }
        }
    }

    let surfaces: Vec<Value> = brep
        .surfaces
        .iter()
        .enumerate()
        .map(|(index, surface)| surface_to_value(surface, &format!("topology.surfaces[{index}]")))
        .collect::<Result<_, _>>()?;

    let mut curves = Vec::with_capacity(curve_order.len());
    for (index, curve_index) in curve_order.iter().enumerate() {
        curves.push(curve_to_value(
            &brep.curves[*curve_index],
            3,
            &format!("topology.curves[{index}]"),
        )?);
    }

    let vertices: Vec<Value> = brep
        .vertices
        .iter()
        .map(|vertex| {
            json!({
                "point": point3_value(vertex.point),
                "tolerance": vertex.tolerance,
            })
        })
        .collect();

    let mut edges = Vec::with_capacity(brep.edges.len());
    for (index, edge) in brep.edges.iter().enumerate() {
        let path = format!("topology.edges[{index}]");
        let curve_index = curve_map[edge.curve].expect("edge curve 已建立映射");
        let domain = match edge.domain {
            Some(domain) => domain,
            None => curve_default_domain(brep, edge, &path)?,
        };
        let mut object = serde_json::Map::new();
        object.insert("curve".to_string(), json!(curve_index));
        if let Some(vertex) = edge.vertex_start {
            object.insert("vertexStart".to_string(), json!(vertex));
        }
        if let Some(vertex) = edge.vertex_end {
            object.insert("vertexEnd".to_string(), json!(vertex));
        }
        object.insert("tolerance".to_string(), json!(edge.tolerance));
        object.insert("domain".to_string(), json!(domain));
        edges.push(Value::Object(object));
    }

    let mut trims = Vec::with_capacity(brep.trims.len());
    for (index, trim) in brep.trims.iter().enumerate() {
        let path = format!("topology.trims[{index}]");
        let mut object = serde_json::Map::new();
        match trim.curve_2d {
            Some(curve_index) => {
                let curve = brep.curves.get(curve_index).ok_or_else(|| {
                    ThreeDmError::invalid(
                        "index.out-of-range",
                        format!("{path}.curve2d"),
                        format!(
                            "2D 曲线索引 {curve_index} 越界（curves 长度 {}）",
                            brep.curves.len()
                        ),
                    )
                })?;
                object.insert(
                    "curve2d".to_string(),
                    curve_to_value(curve, 2, &format!("{path}.curve2d"))?,
                );
            }
            None => {
                object.insert("curve2d".to_string(), Value::Null);
            }
        }
        // topology 的 reversed 是 m_bRev3d（相对 edge 方向）；中性层存的是
        // 相对曲线参数方向，需异或 edge.domain 的递减方向。
        let edge_reversed = trim
            .edge
            .and_then(|edge_index| brep.edges.get(edge_index))
            .is_some_and(|edge| edge.reversed_relative_to_curve());
        match trim.curve_3d {
            Some(curve_index) => {
                let mapped = curve_map[curve_index].expect("curve3d 已在 edge 曲线表中");
                object.insert("curve3d".to_string(), json!(mapped));
            }
            None => {
                object.insert("curve3d".to_string(), Value::Null);
            }
        }
        if let Some(edge_index) = trim.edge {
            object.insert("edge".to_string(), json!(edge_index));
        }
        object.insert("reversed".to_string(), json!(trim.reversed ^ edge_reversed));
        object.insert("tolerance".to_string(), json!(trim.tolerance));
        trims.push(Value::Object(object));
    }

    let loops: Vec<Value> = brep
        .loops
        .iter()
        .map(|loop_| {
            json!({
                "kind": match loop_.kind { LoopKind::Outer => "outer", LoopKind::Inner => "inner" },
                "trims": loop_.trims,
            })
        })
        .collect();

    let faces: Vec<Value> = brep
        .faces
        .iter()
        .map(|face| {
            json!({
                "surface": face.surface,
                "loops": face.loops,
                "orientation": if face.reversed { "reversed" } else { "forward" },
            })
        })
        .collect();

    let shells: Vec<Value> = brep
        .shells
        .iter()
        .map(|shell| json!({ "faces": shell.faces, "closed": shell.closed }))
        .collect();

    let mut flags = serde_json::Map::new();
    flags.insert("closed".to_string(), json!(brep.flags.closed));
    flags.insert("solid".to_string(), json!(brep.flags.solid));
    if let Some(periodic_u) = brep.flags.periodic_u {
        flags.insert("periodicU".to_string(), json!(periodic_u));
    }
    if let Some(periodic_v) = brep.flags.periodic_v {
        flags.insert("periodicV".to_string(), json!(periodic_v));
    }

    Ok(json!({
        "surfaces": surfaces,
        "curves": curves,
        "vertices": vertices,
        "edges": edges,
        "trims": trims,
        "loops": loops,
        "faces": faces,
        "shells": shells,
        "flags": Value::Object(flags),
    }))
}

/// edge 没有显式 domain 时，用曲线完整参数域（边方向=曲线方向）。
fn curve_default_domain(brep: &Brep, edge: &Edge, path: &str) -> Result<[f64; 2], ThreeDmError> {
    let curve = brep.curves.get(edge.curve).ok_or_else(|| {
        ThreeDmError::invalid(
            "index.out-of-range",
            format!("{path}.curve"),
            format!(
                "曲线索引 {} 越界（curves 长度 {}）",
                edge.curve,
                brep.curves.len()
            ),
        )
    })?;
    curve_parameter_domain(curve).ok_or_else(|| {
        ThreeDmError::invalid(
            "edge.domain-missing",
            format!("{path}.domain"),
            format!(
                "edge 没有 domain，且 curve kind={} 没有不求值即可确定的参数域",
                curve.kind()
            ),
        )
    })
}

/// 曲线参数域；只有 NURBS 有不求值即可确定的结点域。
fn curve_parameter_domain(curve: &Curve) -> Option<[f64; 2]> {
    match curve {
        Curve::Nurbs(nurbs) => nurbs.knot_domain(),
        _ => None,
    }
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

/// trim 起点：优先用 sidecar 端点 / edge 顶点，其次按方向取 3D 曲线端点。
fn trim_start(brep: &Brep, trim_index: usize, path: &str) -> Result<Point3, ThreeDmError> {
    brep.trim_start_point(trim_index).ok_or_else(|| {
        ThreeDmError::invalid(
            "trim.start-missing",
            format!("{path}.start"),
            "trim 既没有 start 端点/edge 顶点，也无法从 clamped 3D 曲线推导起点",
        )
    })
}

/// trim 终点：优先用 sidecar 端点 / edge 顶点，其次按方向取 3D 曲线端点。
fn trim_end(brep: &Brep, trim_index: usize, path: &str) -> Result<Point3, ThreeDmError> {
    brep.trim_end_point(trim_index).ok_or_else(|| {
        ThreeDmError::invalid(
            "trim.end-missing",
            format!("{path}.end"),
            "trim 既没有 end 端点/edge 顶点，也无法从 clamped 3D 曲线推导终点",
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
    if rows == 0 || columns == 0 {
        return Err(ThreeDmError::invalid(
            "nurbs.control-points",
            format!("{path}.poles"),
            "NURBS 曲面控制点网格不能为空",
        ));
    }
    let rational = dto.weights.is_some();
    let weights = dto.weights.unwrap_or_default();
    let mut control_points: Vec<Vec<Point3>> = Vec::with_capacity(rows);
    for (row, points) in dto.poles.iter().enumerate() {
        if points.len() != columns {
            return Err(ThreeDmError::invalid(
                "nurbs.control-points",
                format!("{path}.poles[{row}]"),
                format!(
                    "控制点网格不是矩形：第 {row} 行有 {} 个点，期望 {columns}",
                    points.len()
                ),
            ));
        }
        let mut decoded = Vec::with_capacity(columns);
        for (column, pole) in points.iter().enumerate() {
            let weight = if rational {
                Some(
                    *weights
                        .get(row)
                        .and_then(|values| values.get(column))
                        .ok_or_else(|| {
                            ThreeDmError::invalid(
                                "nurbs.weights",
                                format!("{path}.weights[{row}][{column}]"),
                                format!("权重网格必须与 {rows}×{columns} 控制点网格同形"),
                            )
                        })?,
                )
            } else {
                None
            };
            let (point, _) = decode_homogeneous_pole(
                pole,
                3,
                weight,
                &format!("{path}.poles[{row}][{column}]"),
            )?;
            decoded.push(point);
        }
        control_points.push(decoded);
    }
    if rational
        && (weights.len() != rows
            || weights
                .iter()
                .any(|row_weights| row_weights.len() != columns))
    {
        return Err(ThreeDmError::invalid(
            "nurbs.weights",
            format!("{path}.weights"),
            format!("权重网格必须与 {rows}×{columns} 控制点网格同形"),
        ));
    }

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

/// 解码 3dm sidecar 的控制点。
///
/// 口径（见 `docs/schema.md`）：sidecar 的 `poles` 对有理曲线/曲面是**齐次坐标**
/// （`[w*x, w*y, (w*z)]`，可能把 `w` 追加成第 4 个分量），欧氏坐标需要除以 `w`。
/// - `pole.len() == dimension` 且带 `weight`：坐标已乘过 `w`，除回去；
/// - `pole.len() == dimension + 1`：最后一个分量就是 `w`；
/// - 非有理：坐标原样使用。
fn decode_homogeneous_pole(
    pole: &[f64],
    dimension: usize,
    weight: Option<f64>,
    path: &str,
) -> Result<(Point3, f64), ThreeDmError> {
    let (coordinates, weight) = if pole.len() == dimension + 1 {
        (pole[..dimension].to_vec(), pole[dimension])
    } else if pole.len() == dimension {
        (pole.to_vec(), weight.unwrap_or(1.0))
    } else {
        return Err(ThreeDmError::invalid(
            "value.dimension",
            path,
            format!(
                "控制点维度 {} 与期望的 {dimension}（或带权重的 {}）不一致",
                pole.len(),
                dimension + 1
            ),
        ));
    };
    if !weight.is_finite() || weight == 0.0 {
        return Err(ThreeDmError::invalid(
            "nurbs.weights",
            path,
            format!("齐次控制点的权重必须是有限非零数，实际为 {weight}"),
        ));
    }
    for (axis, value) in coordinates.iter().enumerate() {
        if !value.is_finite() {
            return Err(ThreeDmError::invalid(
                "value.non-finite",
                path,
                format!("控制点第 {axis} 个分量必须是有限数，实际为 {value}"),
            ));
        }
    }
    let point = Point3::new(
        coordinates[0] / weight,
        coordinates[1] / weight,
        if dimension == 3 {
            coordinates[2] / weight
        } else {
            0.0
        },
    );
    Ok((point, weight))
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
    let rational = dto.weights.is_some();
    if rational && dto.weights.as_ref().map_or(0, Vec::len) != dto.poles.len() {
        return Err(ThreeDmError::invalid(
            "nurbs.weights",
            format!("{path}.weights"),
            format!(
                "权重数 {} 与控制点数 {} 不一致",
                dto.weights.as_ref().map_or(0, Vec::len),
                dto.poles.len()
            ),
        ));
    }
    let mut control_points = Vec::with_capacity(dto.poles.len());
    for (index, pole) in dto.poles.iter().enumerate() {
        let weight = if rational {
            Some(dto.weights.as_ref().expect("rational 已确认有 weights")[index])
        } else {
            None
        };
        let (point, _) =
            decode_homogeneous_pole(pole, dimension, weight, &format!("{path}.poles[{index}]"))?;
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
            // 3dm 的 curve.domain 可能是边曲线的 proxy 子区间（edge 只用了曲线的
            // 一部分），只要落在结点域内即可；中性层的参数域仍由结点推导。
            let scale = a.abs().max(b.abs()).max(1.0);
            let tolerance = 1e-9 * scale;
            if !(domain[0].is_finite() && domain[1].is_finite())
                || domain[0] >= domain[1]
                || domain[0] < *a - tolerance
                || domain[1] > *b + tolerance
            {
                return Err(ThreeDmError::invalid(
                    "curve.domain-out-of-range",
                    format!("{path}.domain"),
                    format!(
                        "输入域 [{}, {}] 必须是结点域 [{a}, {b}] 内的递增子区间；中性层不单独存域",
                        domain[0], domain[1]
                    ),
                ));
            }
        }
    }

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
        for (column, point) in points.iter().enumerate() {
            ensure_finite_point(*point, path)?;
            let weight = if nurbs.rational {
                nurbs.weights[row][column]
            } else {
                1.0
            };
            // sidecar 的 `poles` 是齐次坐标：回写时把欧氏控制点乘回权重。
            row_values.push(json!([
                point.x * weight,
                point.y * weight,
                point.z * weight
            ]));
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
    for (index, point) in nurbs.control_points.iter().enumerate() {
        ensure_finite_point(*point, path)?;
        if dimension == 2 && point.z != 0.0 {
            return Err(ThreeDmError::invalid(
                "curve.2d-z",
                format!("{path}.controlPoints"),
                format!("2D 曲线控制点的 z 必须为 0，实际为 {}", point.z),
            ));
        }
        // sidecar 的 `poles` 是齐次坐标：回写时把欧氏控制点乘回权重。
        let weight = if nurbs.rational {
            nurbs.weights[index]
        } else {
            1.0
        };
        let value = if dimension == 2 {
            json!([point.x * weight, point.y * weight])
        } else {
            json!([point.x * weight, point.y * weight, point.z * weight])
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
    /// `--breps-topology` 追加的完整索引表；旧行为空。
    #[serde(default)]
    topology: Option<Value>,
    #[serde(default)]
    warnings: Vec<String>,
}

/// `topology` 索引表 DTO。surfaces/curves 用 `Value` 是为了复用
/// `parse_surface` / `parse_curve`（它们接受 sidecar 的 kind 判别结构）。
#[derive(Debug, Deserialize)]
struct ThreeDmTopology {
    #[serde(default)]
    surfaces: Vec<Value>,
    #[serde(default)]
    curves: Vec<Value>,
    #[serde(default)]
    vertices: Vec<ThreeDmTopoVertex>,
    #[serde(default)]
    edges: Vec<ThreeDmTopoEdge>,
    #[serde(default)]
    trims: Vec<ThreeDmTopoTrim>,
    #[serde(default)]
    loops: Vec<ThreeDmTopoLoop>,
    #[serde(default)]
    faces: Vec<ThreeDmTopoFace>,
    #[serde(default)]
    shells: Vec<ThreeDmShell>,
    #[serde(default)]
    flags: Option<ThreeDmFlags>,
}

#[derive(Debug, Deserialize)]
struct ThreeDmTopoVertex {
    point: [f64; 3],
    #[serde(default)]
    tolerance: Option<f64>,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
struct ThreeDmTopoEdge {
    curve: usize,
    #[serde(default)]
    vertex_start: Option<usize>,
    #[serde(default)]
    vertex_end: Option<usize>,
    #[serde(default)]
    tolerance: Option<f64>,
    /// 按 edge 方向排列（递减表示与曲线参数反向）。
    #[serde(default)]
    domain: Option<[f64; 2]>,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
struct ThreeDmTopoTrim {
    #[serde(rename = "curve2d", default)]
    curve_2d: Option<Value>,
    #[serde(rename = "curve3d", default)]
    curve_3d: Option<usize>,
    #[serde(default)]
    edge: Option<usize>,
    #[serde(default)]
    reversed: bool,
    #[serde(default)]
    tolerance: Option<f64>,
}

#[derive(Debug, Deserialize)]
struct ThreeDmTopoLoop {
    kind: String,
    #[serde(default)]
    trims: Vec<usize>,
}

#[derive(Debug, Deserialize)]
struct ThreeDmTopoFace {
    surface: usize,
    #[serde(default)]
    loops: Vec<usize>,
    #[serde(default = "forward_orientation")]
    orientation: String,
}

#[derive(Debug, Deserialize)]
struct ThreeDmShell {
    #[serde(default)]
    faces: Vec<usize>,
    #[serde(default)]
    closed: bool,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
struct ThreeDmFlags {
    #[serde(default)]
    closed: Option<bool>,
    #[serde(default)]
    solid: Option<bool>,
    #[serde(default)]
    periodic_u: Option<bool>,
    #[serde(default)]
    periodic_v: Option<bool>,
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
    /// 每行是控制点数组；有理曲面的点是齐次坐标（见 `decode_homogeneous_pole`）。
    poles: Vec<Vec<Vec<f64>>>,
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
        brep.flags.topology_complete = false;
        brep.edges.push(crate::brep::Edge {
            curve: 0,
            vertex_start: None,
            vertex_end: None,
            tolerance: 1e-6,
            domain: None,
        });
        let error = to_three_dm_value(&brep).unwrap_err();
        assert!(matches!(error, ThreeDmError::UnsupportedTopology { .. }));
    }
}
