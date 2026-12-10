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
//! - 曲线 `kind`：`bspline`（NURBS，权威表示）；R3 起 sidecar 还会在对象末尾
//!   追加**加法字段** `curveType`（`line`/`arc`/`circle`/`ellipse`/`polyline`/
//!   `bspline`）与 `typedCurve`（类型参数），`topology.edges[]` 追加
//!   `typedDomain`（同一区间在类型参数域里的值）：
//!
//!   ```json
//!   {"kind":"bspline", ...,
//!    "curveType":"arc",
//!    "typedCurve":{"center":[x,y,z],"normal":[n…],"xAxis":[x…],
//!                  "radius":r,"startAngle":a0,"endAngle":a1}}
//!   ```
//!
//!   导入时**优先**用 typed 字段建 `Curve::Line/Arc/Ellipse/Polyline`；typed 缺
//!   失/非法/只覆盖子区间（`domain` 是结点域的真子集）时回退 NURBS。被 edge
//!   引用的曲线，只有每条 edge 都带 `typedDomain` 才切换（`edge.domain` 必须与
//!   曲线参数化一致）。回写时类型化曲线写成 `kind:"line"|…` + `typedCurve`
//!   （不转 NURBS），`edge.domain` 也已是类型参数域，形成类型保真的往返。
//!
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
use crate::curve::{ArcCurve, Curve, EllipseCurve, LineCurve, NurbsCurve, PolylineCurve};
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
                    let (curve, source_domain) =
                        parse_curve_with_source(curve_value, &format!("{trim_path}.curve2d"), 2)?;
                    let curve_index = brep.curves.len();
                    trim.curve_2d = Some(curve_index);
                    brep.curves.push(curve);
                    if let Some(source) = source_domain {
                        brep.set_curve_source_domain(curve_index, source);
                    }
                }
                if let Some(curve_value) = &trim_dto.curve_3d {
                    let (curve, source_domain) =
                        parse_curve_with_source(curve_value, &format!("{trim_path}.edge3d"), 3)?;
                    // trim 在 loop 里的 3D 方向由 sidecar 编码在 edge3d.reversed 中；
                    // 中性层同时把该方向记到 trim.reversed，便于消费方无需看曲线。
                    trim.reversed = curve.reversed();
                    let curve_index = brep.curves.len();
                    trim.curve_3d = Some(curve_index);
                    brep.curves.push(curve);
                    if let Some(source) = source_domain {
                        brep.set_curve_source_domain(curve_index, source);
                    }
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

    if !brep.curve_attributes.is_empty() {
        brep.ensure_curve_attributes();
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
    let mut warnings = warnings.to_vec();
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
    // 曲线先按“NURBS + 可选 typed”成对建好；等所有 edge 读完再决定用哪一种
    // （被 edge 引用的曲线只有在每条 edge 都给了 typedDomain 时才能切换参数域）。
    let mut parsed_curves: Vec<ParsedCurve> = Vec::with_capacity(dto.curves.len());
    for (index, value) in dto.curves.iter().enumerate() {
        let path = format!("topology.curves[{index}]");
        parsed_curves.push(parse_curve_pair(value, &path, 3)?);
    }
    for (index, value) in dto.vertices.iter().enumerate() {
        let path = format!("topology.vertices[{index}]");
        let point = Point3::from_array(value.point);
        if !point.is_finite() {
            return Err(ThreeDmError::invalid(
                crate::codes::VALUE_NON_FINITE,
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
                crate::codes::INDEX_OUT_OF_RANGE,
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
                        crate::codes::INDEX_OUT_OF_RANGE,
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
        if let Some(typed_domain) = value.typed_domain {
            if !typed_domain[0].is_finite()
                || !typed_domain[1].is_finite()
                || typed_domain[0] == typed_domain[1]
            {
                return Err(ThreeDmError::invalid(
                    "edge.typed-domain",
                    format!("{path}.typedDomain"),
                    format!(
                        "edge 的 typedDomain 必须是长度非 0 的有限区间，实际为 [{}, {}]",
                        typed_domain[0], typed_domain[1]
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

    /*
     * 决定每条曲线用 typed 还是 NURBS。
     *
     * 规则：被 edge 引用的曲线，**所有**引用它的 edge 都必须带 typedDomain ——
     * edge.domain 是曲线的参数区间，换参数化就必须换域，否则 trim 方向/子区间
     * 会错位。任何一条 edge 缺 typedDomain（例如 polyline 边）就整条曲线退回
     * NURBS：宁可少一个类型，也不能给出参数域自相矛盾的 Brep。
     */
    // 曲线最终用哪一种形态：0 = NURBS 兜底，1 = NURBS+typed 切到 typed，
    // 2 = typed-only（参数域本来就是类型自然域）。
    let mut curve_mode: Vec<u8> = parsed_curves
        .iter()
        .map(|parsed| match parsed {
            ParsedCurve::Nurbs { typed, .. } => u8::from(typed.is_some()),
            ParsedCurve::Typed { .. } => 2,
        })
        .collect();
    for value in &dto.edges {
        if value.curve >= curve_mode.len() {
            continue;
        }
        // typed-only 曲线没有 NURBS 兜底，也不需要 typedDomain（domain 本身就是
        // 类型参数域）。只有“NURBS + typed 替身”才要求每条 edge 都带 typedDomain。
        if curve_mode[value.curve] == 1 && value.typed_domain.is_none() {
            curve_mode[value.curve] = 0;
        }
    }
    let mut typed_source_mismatch = 0usize;
    for (index, parsed) in parsed_curves.into_iter().enumerate() {
        let (curve, source_domain, is_typed) = match parsed {
            ParsedCurve::Typed {
                curve,
                source_domain,
            } => (curve, source_domain, true),
            ParsedCurve::Nurbs {
                nurbs,
                typed,
                source_domain,
            } => {
                if curve_mode[index] == 1 {
                    (typed.unwrap_or(nurbs), source_domain, true)
                } else {
                    (nurbs, None, false)
                }
            }
        };
        let curve_index = brep.curves.len();
        if is_typed {
            if let Some(source) = source_domain {
                if !source_domain_matches_natural(&curve, source) {
                    typed_source_mismatch += 1;
                }
                brep.curves.push(curve);
                brep.set_curve_source_domain(curve_index, source);
            } else {
                brep.curves.push(curve);
            }
        } else {
            brep.curves.push(curve);
        }
    }
    if typed_source_mismatch > 0 {
        warnings.push(format!(
            "有 {typed_source_mismatch} 条类型化曲线的源参数域与类型自然域不同：             中性层按类型自然域求值、并在 curveAttributes.sourceDomain 记录源域，             3dm 回写保留 sourceDomain"
        ));
    }
    // edge.domain 切到与曲线一致的参数域（NURBS → typed 时换成 typedDomain）。
    // dto.edges 与 brep.edges 同序（上面按数组顺序 push）。
    for (index, edge) in brep.edges.iter_mut().enumerate() {
        if curve_mode.get(edge.curve).copied() == Some(1) {
            if let Some(domain) = dto.edges.get(index).and_then(|value| value.typed_domain) {
                edge.domain = Some(domain);
            }
        }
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
            let (curve, source_domain) =
                parse_curve_with_source(curve_value, &format!("{path}.curve2d"), 2)?;
            let curve_index = brep.curves.len();
            trim.curve_2d = Some(curve_index);
            if let Some(source) = source_domain {
                brep.curves.push(curve);
                brep.set_curve_source_domain(curve_index, source);
            } else {
                brep.curves.push(curve);
            }
        }
        if let Some(curve_index) = value.curve_3d {
            if curve_index >= dto.curves.len() {
                return Err(ThreeDmError::invalid(
                    crate::codes::INDEX_OUT_OF_RANGE,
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
                    crate::codes::INDEX_OUT_OF_RANGE,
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
                    crate::codes::INDEX_OUT_OF_RANGE,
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
                crate::codes::INDEX_OUT_OF_RANGE,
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
                    crate::codes::INDEX_OUT_OF_RANGE,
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
                    crate::codes::INDEX_OUT_OF_RANGE,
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

    if !brep.curve_attributes.is_empty() {
        brep.ensure_curve_attributes();
    }

    Ok(ImportedBrep {
        brep,
        warnings,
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
                crate::codes::INDEX_OUT_OF_RANGE,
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
                    crate::codes::INDEX_OUT_OF_RANGE,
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
                        crate::codes::INDEX_OUT_OF_RANGE,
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
                            crate::codes::INDEX_OUT_OF_RANGE,
                            format!("{trim_path}.curve2d"),
                            format!(
                                "2D 曲线索引 {index} 越界（curves 长度 {}）",
                                brep.curves.len()
                            ),
                        )
                    })?;
                    trim_object.insert(
                        "curve2d".to_string(),
                        curve_to_value_with_source(
                            curve,
                            brep.curve_source_domain(index),
                            2,
                            &format!("{trim_path}.curve2d"),
                        )?,
                    );
                }
                if let Some(index) = trim.curve_3d {
                    let curve = brep.curves.get(index).ok_or_else(|| {
                        ThreeDmError::invalid(
                            crate::codes::INDEX_OUT_OF_RANGE,
                            format!("{trim_path}.curve3d"),
                            format!(
                                "3D 曲线索引 {index} 越界（curves 长度 {}）",
                                brep.curves.len()
                            ),
                        )
                    })?;
                    // 3D 边曲线在 loop 中的方向以 Trim.reversed 为准；sidecar
                    // 的 edge3d.reversed 正是这个方向。
                    let mut curve_value = curve_to_value_with_source(
                        curve,
                        brep.curve_source_domain(index),
                        3,
                        &format!("{trim_path}.edge3d"),
                    )?;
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
                crate::codes::INDEX_OUT_OF_RANGE,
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
                    crate::codes::INDEX_OUT_OF_RANGE,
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
        curves.push(curve_to_value_with_source(
            &brep.curves[*curve_index],
            brep.curve_source_domain(*curve_index),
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
                        crate::codes::INDEX_OUT_OF_RANGE,
                        format!("{path}.curve2d"),
                        format!(
                            "2D 曲线索引 {curve_index} 越界（curves 长度 {}）",
                            brep.curves.len()
                        ),
                    )
                })?;
                object.insert(
                    "curve2d".to_string(),
                    curve_to_value_with_source(
                        curve,
                        brep.curve_source_domain(curve_index),
                        2,
                        &format!("{path}.curve2d"),
                    )?,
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
            crate::codes::INDEX_OUT_OF_RANGE,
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

/// 曲线自然参数域：类型化曲线用自身定义（角度 / [0,1]），NURBS 用结点域。
fn curve_parameter_domain(curve: &Curve) -> Option<[f64; 2]> {
    curve.natural_domain()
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
                u_domain: validate_optional_domain(dto.domain_u, path, "domainU")?,
                v_domain: validate_optional_domain(dto.domain_v, path, "domainV")?,
            }))
        }
        "extrusion" => {
            let dto: ThreeDmExtrusion = from_value(value, path)?;
            let profile_path = format!("{path}.profile");
            let profile = parse_curve(&dto.profile, &profile_path, 3)?;
            // 参数方向约定：ON_Extrusion 的 u 是**轮廓参数**、v 是**路径参数**；
            // 中性 `ExtrusionSurface` 是 u = 沿 vector 的比例、v = 轮廓参数。
            // 所以 3dm 的 domainU → 中性 v_domain，3dm 的 domainV → 中性 u_domain。
            Ok(Surface::Extrusion(ExtrusionSurface {
                profile,
                vector: Vec3::from_array(dto.vector),
                u_domain: validate_optional_domain(dto.domain_v, path, "domainV")?,
                v_domain: validate_optional_domain(dto.domain_u, path, "domainU")?,
            }))
        }
        other => Err(ThreeDmError::UnsupportedSurface {
            kind: other.to_string(),
            path: path.to_string(),
        }),
    }
}

/// 校验可选的曲面参数域：有限、递增。
fn validate_optional_domain(
    domain: Option<[f64; 2]>,
    path: &str,
    field: &'static str,
) -> Result<Option<[f64; 2]>, ThreeDmError> {
    match domain {
        Some(domain) if domain[0].is_finite() && domain[1].is_finite() && domain[1] > domain[0] => {
            Ok(Some(domain))
        }
        Some(domain) => Err(ThreeDmError::invalid(
            "surface.domain-invalid",
            format!("{path}.{field}"),
            format!(
                "曲面参数域必须是有限且递增的区间，实际为 [{}, {}]",
                domain[0], domain[1]
            ),
        )),
        None => Ok(None),
    }
}

/// 显式曲面域必须与结点展开后的域一致（曲面没有“按域裁剪”的语义）。
fn check_surface_domain(
    provided: Option<[f64; 2]>,
    expected: [f64; 2],
    path: &str,
    field: &str,
) -> Result<(), ThreeDmError> {
    let Some(provided) = provided else {
        return Ok(());
    };
    let scale = expected[0]
        .abs()
        .max(expected[1].abs())
        .max(provided[0].abs())
        .max(provided[1].abs())
        .max(1.0);
    let tolerance = 1e-9 * scale;
    if (provided[0] - expected[0]).abs() > tolerance
        || (provided[1] - expected[1]).abs() > tolerance
    {
        return Err(ThreeDmError::invalid(
            "surface.domain-mismatch",
            format!("{path}.{field}"),
            format!(
                "显式参数域 [{}, {}] 与结点域 [{}, {}] 不一致",
                provided[0], provided[1], expected[0], expected[1]
            ),
        ));
    }
    Ok(())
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
                                crate::codes::NURBS_WEIGHTS,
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
            crate::codes::NURBS_WEIGHTS,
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
            crate::codes::NURBS_KNOT_COUNT,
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
            crate::codes::NURBS_KNOT_COUNT,
            format!("{path}.knotsV"),
            format!(
                "展开后 v 向结点数 {} 不等于列数 {columns} + degreeV {} + 1 = {expected_v}",
                knots_v.len(),
                dto.degree_v
            ),
        ));
    }

    // R7：显式 domainU/V 必须与结点域一致；periodicU/V 由契约显式携带。
    let domain_u = [knots_u[dto.degree_u], knots_u[rows]];
    let domain_v = [knots_v[dto.degree_v], knots_v[columns]];
    check_surface_domain(dto.domain_u, domain_u, path, "domainU")?;
    check_surface_domain(dto.domain_v, domain_v, path, "domainV")?;

    Ok(NurbsSurface {
        degree_u: dto.degree_u,
        degree_v: dto.degree_v,
        knots_u,
        knots_v,
        control_points,
        weights,
        rational,
        periodic_u: dto.periodic_u.unwrap_or(false),
        periodic_v: dto.periodic_v.unwrap_or(false),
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
            crate::codes::NURBS_WEIGHTS,
            path,
            format!("齐次控制点的权重必须是有限非零数，实际为 {weight}"),
        ));
    }
    for (axis, value) in coordinates.iter().enumerate() {
        if !value.is_finite() {
            return Err(ThreeDmError::invalid(
                crate::codes::VALUE_NON_FINITE,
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

/// 解析 `typedCurve` 里的点/向量：2 元组按 2D 处理（z=0），3 元组按 3D。
fn typed_point(value: &Value, dimension: usize) -> Option<Point3> {
    let array = value.as_array()?;
    if array.len() != 2 && array.len() != 3 {
        return None;
    }
    let x = array[0].as_f64()?;
    let y = array[1].as_f64()?;
    let z = if array.len() == 3 {
        array[2].as_f64()?
    } else {
        0.0
    };
    if !x.is_finite() || !y.is_finite() || !z.is_finite() {
        return None;
    }
    if dimension == 2 {
        if z.abs() > 1e-9 {
            return None;
        }
        return Some(Point3::new(x, y, 0.0));
    }
    Some(Point3::new(x, y, z))
}

fn typed_vector(value: &Value, dimension: usize) -> Option<Vec3> {
    let point = typed_point(value, dimension)?;
    Some(Vec3::new(point.x, point.y, point.z))
}

fn typed_unit_vector(value: &Value, dimension: usize) -> Option<Vec3> {
    typed_vector(value, dimension)?.normalized()
}

/// 读一个有限标量。
fn typed_number(object: &Value, key: &str) -> Option<f64> {
    object.get(key)?.as_f64().filter(|value| value.is_finite())
}

fn typed_points(value: &Value, dimension: usize) -> Option<Vec<Point3>> {
    let array = value.as_array()?;
    if array.len() < 2 {
        return None;
    }
    array
        .iter()
        .map(|item| typed_point(item, dimension))
        .collect()
}

/// 曲线 JSON 是否就是一个整段（`domain` 缺省或等于结点域）。
///
/// typed 参数描述的是**整条**曲线；当 `domain` 是子区间时（trim 只用了曲线的
/// 一段），直接建 typed 曲线会丢掉“只取一段”的语义，这时必须退回 NURBS。
fn uses_full_curve_domain(dto: &ThreeDmCurve, knots: &[f64], control_count: usize) -> bool {
    let Some(domain) = dto.domain else {
        return true;
    };
    let (Some(start), Some(end)) = (knots.get(dto.degree), knots.get(control_count)) else {
        return false;
    };
    let scale = start.abs().max(end.abs()).max(1.0);
    let tolerance = 1e-9 * scale;
    (domain[0] - *start).abs() <= tolerance && (domain[1] - *end).abs() <= tolerance
}

/// 从 `curveType` + `typedCurve` 构造类型化曲线。
///
/// 返回 `Ok(None)` 表示“没有可用 typed 信息”（缺字段/字段非法/不是整条曲线），
/// 调用方退回 NURBS：typed 是**加法信息**，解析失败不应让整份 Brep 变非法。
fn typed_curve_from_value(
    value: &Value,
    path: &str,
    dimension: usize,
    dto: &ThreeDmCurve,
    knots: &[f64],
    control_count: usize,
) -> Result<Option<Curve>, ThreeDmError> {
    let Some(kind) = value.get("curveType").and_then(Value::as_str) else {
        return Ok(None);
    };
    if kind == "bspline" || kind == "nurbs" {
        return Ok(None);
    }
    if !uses_full_curve_domain(dto, knots, control_count) {
        return Ok(None);
    }
    let Some(object) = value.get("typedCurve") else {
        return Ok(None);
    };
    typed_curve_from_object(object, kind, path, dimension, dto)
}

/// 由 `typedCurve` 参数对象 + 类型名构造曲线；字段不合法返回 `Ok(None)`。
fn typed_curve_from_object(
    object: &Value,
    kind: &str,
    path: &str,
    dimension: usize,
    dto: &ThreeDmCurve,
) -> Result<Option<Curve>, ThreeDmError> {
    let reversed = dto.reversed;
    let curve = match kind {
        "line" => {
            let (Some(start), Some(end)) = (
                object
                    .get("start")
                    .and_then(|item| typed_point(item, dimension)),
                object
                    .get("end")
                    .and_then(|item| typed_point(item, dimension)),
            ) else {
                return Ok(None);
            };
            if start == end {
                return Ok(None);
            }
            Curve::Line(LineCurve {
                reversed,
                start,
                end,
            })
        }
        "polyline" => {
            let Some(points) = object
                .get("points")
                .and_then(|item| typed_points(item, dimension))
            else {
                return Ok(None);
            };
            let closed = object
                .get("closed")
                .and_then(Value::as_bool)
                .unwrap_or(false);
            Curve::Polyline(PolylineCurve {
                reversed,
                points,
                closed,
            })
        }
        "arc" | "circle" => {
            let (Some(center), Some(x_axis), Some(radius), Some(start_angle), Some(end_angle)) = (
                object
                    .get("center")
                    .and_then(|item| typed_point(item, dimension)),
                object
                    .get("xAxis")
                    .and_then(|item| typed_unit_vector(item, dimension)),
                typed_number(object, "radius"),
                typed_number(object, "startAngle"),
                typed_number(object, "endAngle"),
            ) else {
                return Ok(None);
            };
            if radius <= 0.0 || end_angle <= start_angle {
                return Ok(None);
            }
            let normal = object
                .get("normal")
                .and_then(|item| typed_unit_vector(item, 3))
                .unwrap_or(Vec3::Z);
            if dimension == 2 && (normal.z.abs() - 1.0).abs() > 1e-9 {
                return Ok(None);
            }
            Curve::Arc(ArcCurve {
                reversed,
                center,
                radius,
                normal: if dimension == 2 { Vec3::Z } else { normal },
                x_axis,
                start_angle,
                end_angle,
            })
        }
        "ellipse" => {
            let (
                Some(center),
                Some(x_axis),
                Some(major),
                Some(minor),
                Some(start_angle),
                Some(end_angle),
            ) = (
                object
                    .get("center")
                    .and_then(|item| typed_point(item, dimension)),
                object
                    .get("xAxis")
                    .and_then(|item| typed_unit_vector(item, dimension)),
                typed_number(object, "majorRadius"),
                typed_number(object, "minorRadius"),
                typed_number(object, "startAngle"),
                typed_number(object, "endAngle"),
            )
            else {
                return Ok(None);
            };
            if major <= 0.0 || minor <= 0.0 || minor > major || end_angle <= start_angle {
                return Ok(None);
            }
            let normal = object
                .get("normal")
                .and_then(|item| typed_unit_vector(item, 3))
                .unwrap_or(Vec3::Z);
            if dimension == 2 && (normal.z.abs() - 1.0).abs() > 1e-9 {
                return Ok(None);
            }
            Curve::Ellipse(EllipseCurve {
                reversed,
                center,
                normal: if dimension == 2 { Vec3::Z } else { normal },
                x_axis,
                major_radius: major,
                minor_radius: minor,
                start_angle,
                end_angle,
            })
        }
        _ => return Ok(None),
    };
    let _ = path;
    Ok(Some(curve))
}

/// 一条曲线的解析结果。
///
/// 三种输入形态：
/// - sidecar `kind:"bspline"` + `curveType`/`typedCurve` 加法字段（NURBS 仍是权威）；
/// - sidecar `kind:"bspline"` 纯 NURBS（R2 旧行）；
/// - geom-core 自己回写的 `kind:"line"|"polyline"|"arc"|"ellipse"`（typed-only，
///   没有 NURBS 字段；`edge.domain` 已经是类型自然参数域）。
enum ParsedCurve {
    /// NURBS 表示 + 可能存在的 typed 替身（带 `typedDomain` 时才能切换）；
    /// `source_domain` 记录类型化曲线的源参数域（R7）。
    Nurbs {
        nurbs: Curve,
        typed: Option<Curve>,
        source_domain: Option<[f64; 2]>,
    },
    /// 直接就是类型化曲线；参数域已经是类型自然域，不再有 NURBS 兜底。
    Typed {
        curve: Curve,
        source_domain: Option<[f64; 2]>,
    },
}

/// 解析 3dm 曲线对象的 `sourceDomain`（可选；有限、递增）。
fn parse_source_domain(value: &Value, path: &str) -> Result<Option<[f64; 2]>, ThreeDmError> {
    let Some(source) = value.get("sourceDomain") else {
        return Ok(None);
    };
    if source.is_null() {
        return Ok(None);
    }
    let domain: [f64; 2] = from_value(source, &format!("{path}.sourceDomain"))?;
    if !domain[0].is_finite() || !domain[1].is_finite() || domain[1] <= domain[0] {
        return Err(ThreeDmError::invalid(
            "curve.source-domain",
            format!("{path}.sourceDomain"),
            format!(
                "sourceDomain 必须是有限且递增的区间，实际为 [{}, {}]",
                domain[0], domain[1]
            ),
        ));
    }
    Ok(Some(domain))
}

/// 类型化曲线的源参数域是否就是它的类型自然域（差一个仿射刻度也算“不同”）。
fn source_domain_matches_natural(curve: &Curve, source: [f64; 2]) -> bool {
    let Some(natural) = curve.domain() else {
        return false;
    };
    let scale = source[0]
        .abs()
        .max(source[1].abs())
        .max(natural[0].abs())
        .max(natural[1].abs())
        .max(1.0);
    let tolerance = 1e-9 * scale;
    (source[0] - natural[0]).abs() <= tolerance && (source[1] - natural[1]).abs() <= tolerance
}

/// 解析一条曲线：NURBS 表示（权威） + 可选的类型化表示 + 可选源参数域。
fn parse_curve_pair(
    value: &Value,
    path: &str,
    dimension: usize,
) -> Result<ParsedCurve, ThreeDmError> {
    let kind = value_kind(value, path)?;
    if matches!(kind, "line" | "polyline" | "arc" | "circle" | "ellipse") {
        // typed-only 回写形态：没有 NURBS 字段，直接按类型参数建曲线。
        let Some(object) = value.get("typedCurve") else {
            return Err(ThreeDmError::invalid(
                "curve.typed-missing",
                path,
                format!("kind=\"{kind}\" 的曲线缺少 typedCurve 参数"),
            ));
        };
        let reversed = value
            .get("reversed")
            .and_then(Value::as_bool)
            .unwrap_or(false);
        let dto = ThreeDmCurve {
            degree: 1,
            poles: Vec::new(),
            weights: None,
            knots: Vec::new(),
            multiplicities: Vec::new(),
            domain: None,
            reversed,
        };
        let typed = typed_curve_from_object(object, kind, path, dimension, &dto)?;
        let source_domain = parse_source_domain(value, path)?;
        return Ok(match typed {
            Some(curve) => ParsedCurve::Typed {
                curve,
                source_domain,
            },
            None => {
                return Err(ThreeDmError::invalid(
                    "curve.typed-invalid",
                    path,
                    format!("kind=\"{kind}\" 的 typedCurve 参数不合法，无法重建曲线"),
                ))
            }
        });
    }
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
            crate::codes::NURBS_WEIGHTS,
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
            crate::codes::NURBS_KNOT_COUNT,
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

    // R7：类型化曲线的源参数域。显式 `sourceDomain` 优先；否则用 3dm 的
    // `domain`（sidecar 对整条曲线给的就是结点域）。只在使用 typed 替身时保留，
    // 退回 NURBS 时域由结点本身表达。
    let source_domain = match parse_source_domain(value, path)? {
        Some(domain) => Some(domain),
        None => dto.domain.or_else(|| {
            knots
                .get(dto.degree)
                .zip(knots.get(control_count))
                .map(|(start, end)| [*start, *end])
        }),
    };
    let nurbs = Curve::Nurbs(NurbsCurve {
        reversed: dto.reversed,
        degree: dto.degree,
        knots: knots.clone(),
        control_points,
        weights: dto.weights.clone().unwrap_or_default(),
        rational,
        closed: false,
        periodic: false,
    });
    let typed = typed_curve_from_value(value, path, dimension, &dto, &knots, control_count)?;
    Ok(ParsedCurve::Nurbs {
        nurbs,
        typed,
        source_domain,
    })
}

/// 解析一条曲线：优先用 typed 字段构建 `Line`/`Arc`/`Ellipse`/`Polyline`，
/// 无 typed（或缺字段/非法/只用了子区间）时回退 NURBS。
fn parse_curve(value: &Value, path: &str, dimension: usize) -> Result<Curve, ThreeDmError> {
    Ok(parse_curve_with_source(value, path, dimension)?.0)
}

/// 解析一条曲线 + 它的源参数域（类型化曲线才有意义）。
fn parse_curve_with_source(
    value: &Value,
    path: &str,
    dimension: usize,
) -> Result<(Curve, Option<[f64; 2]>), ThreeDmError> {
    Ok(match parse_curve_pair(value, path, dimension)? {
        ParsedCurve::Nurbs {
            nurbs,
            typed,
            source_domain,
        } => match typed {
            Some(typed) => (typed, source_domain),
            None => (nurbs, None),
        },
        ParsedCurve::Typed {
            curve,
            source_domain,
        } => (curve, source_domain),
    })
}

/// 单个结点重数的上限。NURBS 的重数不可能超过「次数 + 1」；CAD 里次数一般 ≤ 10，
/// 64 留足余量，同时把不可信输入能申请的展开规模钉死。
const MAX_KNOT_MULTIPLICITY: usize = 64;

/// 展开后结点总数的上限（1M × 8 字节 = 8 MB）。超大模型也不该超过这个量级。
const MAX_EXPANDED_KNOTS: usize = 1_000_000;

fn expand_knots(
    knots: &[f64],
    multiplicities: &[usize],
    path: &str,
) -> Result<Vec<f64>, ThreeDmError> {
    if knots.len() != multiplicities.len() {
        return Err(ThreeDmError::invalid(
            crate::codes::NURBS_KNOT_COUNT,
            path,
            format!(
                "knots 数 {} 与 multiplicities 数 {} 不一致",
                knots.len(),
                multiplicities.len()
            ),
        ));
    }
    // 先校验、后分配：`multiplicities` 来自不可信输入，`Vec::with_capacity(和)` 会在
    // 校验之前按攻击者给的重数申请内存（`multiplicities:[4000000000]` 即可要 32 GB）。
    let mut total: usize = 0;
    for (index, &multiplicity) in multiplicities.iter().enumerate() {
        if multiplicity == 0 {
            return Err(ThreeDmError::invalid(
                crate::codes::NURBS_KNOT_COUNT,
                format!("{path}[{index}]"),
                "结点重数必须 >= 1",
            ));
        }
        if multiplicity > MAX_KNOT_MULTIPLICITY {
            return Err(ThreeDmError::invalid(
                crate::codes::NURBS_KNOT_COUNT,
                format!("{path}[{index}]"),
                format!(
                    "结点重数 {multiplicity} 超过上限 {MAX_KNOT_MULTIPLICITY}（NURBS 重数不应超过次数+1）"
                ),
            ));
        }
        total = total.checked_add(multiplicity).ok_or_else(|| {
            ThreeDmError::invalid(
                crate::codes::NURBS_KNOT_COUNT,
                path,
                "结点重数之和溢出 usize",
            )
        })?;
    }
    if total > MAX_EXPANDED_KNOTS {
        return Err(ThreeDmError::invalid(
            crate::codes::NURBS_KNOT_COUNT,
            path,
            format!("展开后结点数 {total} 超过上限 {MAX_EXPANDED_KNOTS}"),
        ));
    }
    let mut expanded = Vec::with_capacity(total);
    for (&knot, &multiplicity) in knots.iter().zip(multiplicities.iter()) {
        for _ in 0..multiplicity {
            expanded.push(knot);
        }
    }
    Ok(expanded)
}

/// 把有限参数域写进 JSON 对象；无界方向不写（JSON 没有 ±∞）。
fn insert_finite_domain(object: &mut serde_json::Map<String, Value>, key: &str, domain: [f64; 2]) {
    if domain[0].is_finite() && domain[1].is_finite() {
        object.insert(key.to_string(), json!([domain[0], domain[1]]));
    }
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
        Surface::Revolution(revolution) => {
            let mut object = serde_json::Map::new();
            object.insert("kind".to_string(), json!("revolution"));
            object.insert(
                "curve".to_string(),
                curve_to_value(&revolution.curve, 3, &format!("{path}.curve"))?,
            );
            object.insert(
                "axis".to_string(),
                json!({
                    "origin": point3_value(revolution.axis_origin),
                    "direction": [
                        revolution.axis_direction.x,
                        revolution.axis_direction.y,
                        revolution.axis_direction.z
                    ],
                }),
            );
            // R7：显式 u/v 域 + 周期/接缝（旋转曲面 u 天然周期）。
            let natural = surface.natural_domain().expect("revolution 域可求");
            insert_finite_domain(&mut object, "domainU", natural.0);
            insert_finite_domain(&mut object, "domainV", natural.1);
            object.insert("periodicU".to_string(), json!(true));
            object.insert("periodicV".to_string(), json!(false));
            object.insert("seamU".to_string(), json!(natural.0[0]));
            Ok(Value::Object(object))
        }
        Surface::Extrusion(extrusion) => {
            let mut object = serde_json::Map::new();
            object.insert("kind".to_string(), json!("extrusion"));
            object.insert(
                "profile".to_string(),
                curve_to_value(&extrusion.profile, 3, &format!("{path}.profile"))?,
            );
            object.insert(
                "vector".to_string(),
                json!([extrusion.vector.x, extrusion.vector.y, extrusion.vector.z]),
            );
            // 3dm 的 u = 轮廓参数（中性 v），v = 路径参数（中性 u）；
            // 路径域无界时不写（3dm 只表达有限路径）。
            let natural = surface.natural_domain().expect("extrusion 域可求");
            insert_finite_domain(&mut object, "domainU", natural.1);
            insert_finite_domain(&mut object, "domainV", natural.0);
            object.insert("periodicU".to_string(), json!(false));
            object.insert("periodicV".to_string(), json!(false));
            Ok(Value::Object(object))
        }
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
            crate::codes::NURBS_KNOT_COUNT,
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
            crate::codes::NURBS_KNOT_COUNT,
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
                crate::codes::NURBS_WEIGHTS,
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
    // R7：显式 u/v 域 + 周期/接缝。NURBS 的域来自结点，这里冗余输出一份，
    // 消费方（含 sidecar 回写）可以不做“从结点反推域”的二次解释。
    if let Some((u, v)) = nurbs.knot_domain() {
        insert_finite_domain(&mut object, "domainU", u);
        insert_finite_domain(&mut object, "domainV", v);
        object.insert("periodicU".to_string(), json!(nurbs.periodic_u));
        object.insert("periodicV".to_string(), json!(nurbs.periodic_v));
        if nurbs.periodic_u {
            object.insert("seamU".to_string(), json!(u[0]));
        }
        if nurbs.periodic_v {
            object.insert("seamV".to_string(), json!(v[0]));
        }
    }
    Ok(Value::Object(object))
}

/// 类型化点/向量：`two_dimensional=true` 输出 (u,v)，否则 (x,y,z)。
fn typed_point_value(point: Point3, two_dimensional: bool) -> Value {
    if two_dimensional {
        json!([point.x, point.y])
    } else {
        json!([point.x, point.y, point.z])
    }
}

fn typed_vector_value(vector: Vec3, two_dimensional: bool) -> Value {
    if two_dimensional {
        json!([vector.x, vector.y])
    } else {
        json!([vector.x, vector.y, vector.z])
    }
}

/// 类型化曲线的 `sourceDomain`：显式记录优先，否则用类型自然域（线/折线 `[0,1]`、
/// 圆弧/椭圆角度区间）。这是 3dm 契约里 typed 曲线的**可选加法字段**。
fn insert_source_domain(object: &mut serde_json::Map<String, Value>, domain: [f64; 2]) {
    object.insert("sourceDomain".to_string(), json!([domain[0], domain[1]]));
}

/// `kind:"line"` 的写回形态。
fn typed_line_to_value(
    line: &LineCurve,
    two_dimensional: bool,
    source_domain: Option<[f64; 2]>,
) -> Result<Value, ThreeDmError> {
    ensure_finite_point(line.start, "curve.start")?;
    ensure_finite_point(line.end, "curve.end")?;
    let mut object = serde_json::Map::new();
    object.insert("kind".to_string(), json!("line"));
    object.insert("reversed".to_string(), json!(line.reversed));
    object.insert(
        "typedCurve".to_string(),
        json!({
            "start": typed_point_value(line.start, two_dimensional),
            "end": typed_point_value(line.end, two_dimensional),
        }),
    );
    insert_source_domain(&mut object, source_domain.unwrap_or([0.0, 1.0]));
    Ok(Value::Object(object))
}

/// `kind:"polyline"` 的写回形态。
fn typed_polyline_to_value(
    polyline: &PolylineCurve,
    two_dimensional: bool,
    source_domain: Option<[f64; 2]>,
) -> Result<Value, ThreeDmError> {
    if polyline.points.len() < 2 {
        return Err(ThreeDmError::invalid(
            "polyline.points",
            "curve.points",
            "折线至少需要 2 个点",
        ));
    }
    let mut points = Vec::with_capacity(polyline.points.len());
    for point in &polyline.points {
        ensure_finite_point(*point, "curve.points")?;
        points.push(typed_point_value(*point, two_dimensional));
    }
    let mut object = serde_json::Map::new();
    object.insert("kind".to_string(), json!("polyline"));
    object.insert("reversed".to_string(), json!(polyline.reversed));
    object.insert(
        "typedCurve".to_string(),
        json!({ "points": points, "closed": polyline.closed }),
    );
    insert_source_domain(&mut object, source_domain.unwrap_or([0.0, 1.0]));
    Ok(Value::Object(object))
}

/// `kind:"arc"` 的写回形态（2D 时省略 normal，隐含 +Z）。
fn typed_arc_to_value(
    arc: &ArcCurve,
    two_dimensional: bool,
    source_domain: Option<[f64; 2]>,
) -> Result<Value, ThreeDmError> {
    ensure_finite_point(arc.center, "curve.center")?;
    if arc.radius <= 0.0 || !arc.radius.is_finite() {
        return Err(ThreeDmError::invalid(
            "arc.radius",
            "curve.radius",
            "圆弧半径必须是有限正数",
        ));
    }
    if !arc.start_angle.is_finite() || arc.end_angle <= arc.start_angle {
        return Err(ThreeDmError::invalid(
            "arc.angle",
            "curve.startAngle",
            "圆弧角度必须是有限数且 endAngle > startAngle",
        ));
    }
    let mut typed = serde_json::Map::new();
    typed.insert(
        "center".to_string(),
        typed_point_value(arc.center, two_dimensional),
    );
    if !two_dimensional {
        typed.insert("normal".to_string(), typed_vector_value(arc.normal, false));
    }
    typed.insert(
        "xAxis".to_string(),
        typed_vector_value(arc.x_axis, two_dimensional),
    );
    typed.insert("radius".to_string(), json!(arc.radius));
    typed.insert("startAngle".to_string(), json!(arc.start_angle));
    typed.insert("endAngle".to_string(), json!(arc.end_angle));
    let mut object = serde_json::Map::new();
    object.insert("kind".to_string(), json!("arc"));
    object.insert("reversed".to_string(), json!(arc.reversed));
    object.insert("typedCurve".to_string(), Value::Object(typed));
    insert_source_domain(
        &mut object,
        source_domain.unwrap_or([arc.start_angle, arc.end_angle]),
    );
    Ok(Value::Object(object))
}

/// `kind:"ellipse"` 的写回形态。
fn typed_ellipse_to_value(
    ellipse: &EllipseCurve,
    two_dimensional: bool,
    source_domain: Option<[f64; 2]>,
) -> Result<Value, ThreeDmError> {
    ensure_finite_point(ellipse.center, "curve.center")?;
    if ellipse.major_radius <= 0.0
        || ellipse.minor_radius <= 0.0
        || ellipse.minor_radius > ellipse.major_radius
    {
        return Err(ThreeDmError::invalid(
            "ellipse.radius",
            "curve.majorRadius",
            "椭圆必须满足 majorRadius >= minorRadius > 0",
        ));
    }
    if !ellipse.start_angle.is_finite() || ellipse.end_angle <= ellipse.start_angle {
        return Err(ThreeDmError::invalid(
            "ellipse.angle",
            "curve.startAngle",
            "椭圆角度必须是有限数且 endAngle > startAngle",
        ));
    }
    let mut typed = serde_json::Map::new();
    typed.insert(
        "center".to_string(),
        typed_point_value(ellipse.center, two_dimensional),
    );
    if !two_dimensional {
        typed.insert(
            "normal".to_string(),
            typed_vector_value(ellipse.normal, false),
        );
    }
    typed.insert(
        "xAxis".to_string(),
        typed_vector_value(ellipse.x_axis, two_dimensional),
    );
    typed.insert("majorRadius".to_string(), json!(ellipse.major_radius));
    typed.insert("minorRadius".to_string(), json!(ellipse.minor_radius));
    typed.insert("startAngle".to_string(), json!(ellipse.start_angle));
    typed.insert("endAngle".to_string(), json!(ellipse.end_angle));
    let mut object = serde_json::Map::new();
    object.insert("kind".to_string(), json!("ellipse"));
    object.insert("reversed".to_string(), json!(ellipse.reversed));
    object.insert("typedCurve".to_string(), Value::Object(typed));
    insert_source_domain(
        &mut object,
        source_domain.unwrap_or([ellipse.start_angle, ellipse.end_angle]),
    );
    Ok(Value::Object(object))
}

/// 曲线 → 3dm JSON。
///
/// `source_domain` 是曲线级附加属性（[`crate::brep::CurveAttributes`]）里的
/// 类型化曲线原始域；NURBS 由结点向量本身表达，忽略该参数。
fn curve_to_value(curve: &Curve, dimension: usize, path: &str) -> Result<Value, ThreeDmError> {
    curve_to_value_with_source(curve, None, dimension, path)
}

fn curve_to_value_with_source(
    curve: &Curve,
    source_domain: Option<[f64; 2]>,
    dimension: usize,
    path: &str,
) -> Result<Value, ThreeDmError> {
    let two_dimensional = dimension == 2;
    match curve {
        Curve::Line(line) => {
            return typed_line_to_value(line, two_dimensional, source_domain);
        }
        Curve::Polyline(polyline) => {
            return typed_polyline_to_value(polyline, two_dimensional, source_domain);
        }
        Curve::Arc(arc) => return typed_arc_to_value(arc, two_dimensional, source_domain),
        Curve::Ellipse(ellipse) => {
            return typed_ellipse_to_value(ellipse, two_dimensional, source_domain);
        }
        Curve::Nurbs(_) => {}
        Curve::PolyCurve(_) => {
            // 复合曲线没有单条 NURBS 表示；3dm 写回通道不接受 polycurve。
            return Err(ThreeDmError::UnsupportedCurve {
                kind: curve.kind().to_string(),
                path: path.to_string(),
            });
        }
    }
    let Curve::Nurbs(nurbs) = curve else {
        unreachable!("上面已处理所有非 NURBS 变体");
    };
    let expected = nurbs
        .control_points
        .len()
        .saturating_add(nurbs.degree)
        .saturating_add(1);
    if nurbs.knots.len() != expected {
        return Err(ThreeDmError::invalid(
            crate::codes::NURBS_KNOT_COUNT,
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
            crate::codes::NURBS_WEIGHTS,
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
            crate::codes::NURBS_KNOT_COUNT,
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
            crate::codes::VALUE_NON_FINITE,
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
    /// 按 edge 方向排列（递减表示与曲线参数反向）；**NURBS 参数空间**。
    #[serde(default)]
    domain: Option<[f64; 2]>,
    /// R3：同一区间在曲线**类型自然参数域**里的值（线段 [0,1]、圆弧/椭圆角度）。
    /// 只有 curveType 为 line/arc/circle/ellipse 时才由 sidecar 输出；消费方用
    /// typed 曲线时改用它，退回 NURBS 时继续用 `domain`。
    #[serde(rename = "typedDomain", default)]
    typed_domain: Option<[f64; 2]>,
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
    /// 3dm 的曲线域（NURBS 参数空间；typed 曲线的原始参数域也在这里）。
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
    /// R7：显式 u/v 参数域（必须与展开后的结点域一致）。
    #[serde(rename = "domainU", default)]
    domain_u: Option<[f64; 2]>,
    #[serde(rename = "domainV", default)]
    domain_v: Option<[f64; 2]>,
    #[serde(rename = "periodicU", default)]
    periodic_u: Option<bool>,
    #[serde(rename = "periodicV", default)]
    periodic_v: Option<bool>,
}

#[derive(Debug, Deserialize)]
struct ThreeDmRevolution {
    curve: Value,
    axis: ThreeDmAxis,
    #[serde(rename = "domainU", default)]
    domain_u: Option<[f64; 2]>,
    #[serde(rename = "domainV", default)]
    domain_v: Option<[f64; 2]>,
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
    #[serde(rename = "domainU", default)]
    domain_u: Option<[f64; 2]>,
    #[serde(rename = "domainV", default)]
    domain_v: Option<[f64; 2]>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface::{ConeSurface, CylinderSurface, SphereSurface, TorusSurface};

    /* ───────────────── R3 类型化曲线 IO ───────────────── */

    /// sidecar 风格直线曲线：NURBS + 可选 typed 字段。
    fn line_curve(start: [f64; 3], end: [f64; 3], typed: bool) -> Value {
        let mut object = json!({
            "kind": "bspline",
            "degree": 1,
            "poles": [start, end],
            "knots": [0.0, 1.0],
            "multiplicities": [2, 2],
            "domain": [0.0, 1.0],
            "reversed": false,
        });
        if typed {
            object["curveType"] = json!("line");
            object["typedCurve"] = json!({ "start": start, "end": end });
        }
        object
    }

    fn line_2d(start: [f64; 2], end: [f64; 2]) -> Value {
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

    /// 方形单面 Brep：4 条 3D 边 + 4 条 2D trim，可选择带 typed 字段。
    fn square_brep(typed: bool) -> Value {
        let corners = [
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
        ];
        let curves3d: Vec<Value> = (0..4)
            .map(|index| line_curve(corners[index], corners[(index + 1) % 4], typed))
            .collect();
        let uv = [[0.0, 0.0], [5.0, 0.0], [5.0, 5.0], [0.0, 5.0]];
        let curves2d: Vec<Value> = (0..4)
            .map(|index| line_2d(uv[index], uv[(index + 1) % 4]))
            .collect();
        let vertices: Vec<Value> = corners
            .iter()
            .map(|point| json!({ "point": point, "tolerance": 1e-6 }))
            .collect();
        let edges: Vec<Value> = (0..4)
            .map(|index| {
                let mut edge = json!({
                    "curve": index,
                    "vertexStart": index,
                    "vertexEnd": (index + 1) % 4,
                    "tolerance": 1e-6,
                    "domain": [0.0, 1.0],
                });
                if typed {
                    edge["typedDomain"] = json!([0.0, 1.0]);
                }
                edge
            })
            .collect();
        let trims: Vec<Value> = (0..4)
            .map(|index| {
                json!({
                    "curve2d": curves2d[index],
                    "curve3d": index,
                    "edge": index,
                    "reversed": false,
                    "tolerance": 1e-6,
                })
            })
            .collect();
        json!({
            "kind": "brep",
            "id": "11111111-1111-1111-1111-111111111111",
            "topology": {
                "surfaces": [{
                    "kind": "plane",
                    "origin": [0.0, 0.0, 0.0],
                    "normal": [0.0, 0.0, 1.0],
                    "xAxis": [1.0, 0.0, 0.0],
                }],
                "curves": curves3d,
                "vertices": vertices,
                "edges": edges,
                "trims": trims,
                "loops": [{ "kind": "outer", "trims": [0, 1, 2, 3] }],
                "faces": [{ "surface": 0, "loops": [0], "orientation": "forward" }],
                "shells": [{ "faces": [0], "closed": false }],
                "flags": { "closed": false, "solid": false, "periodicU": false, "periodicV": false },
            },
            "warnings": [],
        })
    }

    fn assert_point_close(actual: Point3, expected: Point3, message: &str) {
        assert!(
            actual.distance_to(expected) <= 1e-12,
            "{message}: {actual:?} vs {expected:?}"
        );
    }

    #[test]
    fn typed_lines_build_typed_curves_and_roundtrip() {
        let value = square_brep(true);
        let imported = import_value(&value).expect("typed 方形单面应能导入");
        for (index, curve) in imported.brep.curves.iter().take(4).enumerate() {
            assert!(
                matches!(curve, Curve::Line(_)),
                "curves[{index}] 应是 Line，实际 {}",
                curve.kind()
            );
        }
        for (index, edge) in imported.brep.edges.iter().enumerate() {
            assert_eq!(
                edge.domain,
                Some([0.0, 1.0]),
                "edges[{index}] 域应来自 typedDomain"
            );
        }

        // 回写：类型化曲线直接写 typed 形态（不转 NURBS），再读回来类型不变。
        let exported = to_three_dm_value(&imported.brep).expect("typed Brep 应能回写");
        let curves = exported["topology"]["curves"]
            .as_array()
            .expect("curves 数组");
        assert_eq!(curves.len(), 4);
        for curve in curves {
            assert_eq!(curve["kind"], json!("line"), "回写应是 typed-only line");
        }
        let reimported = import_value(&exported).expect("typed-only 回写应能再读");
        assert_eq!(reimported.brep.curves.len(), imported.brep.curves.len());
        for (before, after) in imported
            .brep
            .curves
            .iter()
            .take(4)
            .zip(reimported.brep.curves.iter())
        {
            let (Curve::Line(before), Curve::Line(after)) = (before, after) else {
                panic!("类型在回写往返里丢失：{} → {}", before.kind(), after.kind());
            };
            assert_point_close(after.start, before.start, "line.start");
            assert_point_close(after.end, before.end, "line.end");
        }
        for (index, edge) in reimported.brep.edges.iter().enumerate() {
            assert_eq!(
                edge.domain, imported.brep.edges[index].domain,
                "edges[{index}].domain"
            );
        }
    }

    #[test]
    fn nurbs_only_rows_fall_back_to_nurbs() {
        let value = square_brep(false);
        let imported = import_value(&value).expect("纯 NURBS 方形单面应能导入");
        for curve in &imported.brep.curves {
            assert!(matches!(curve, Curve::Nurbs(_)), "无 typed 时必须是 NURBS");
        }
        let exported = to_three_dm_value(&imported.brep).expect("NURBS 回写");
        assert_eq!(exported["topology"]["curves"][0]["kind"], json!("bspline"));
    }

    /// 四分之一圆弧的精确有理二次 NURBS（角度 [a0, a1]，扫角 π/2）。
    fn quarter_arc(center: [f64; 3], radius: f64, a0: f64) -> Value {
        let a1 = a0 + std::f64::consts::FRAC_PI_2;
        let mid = 0.5 * (a0 + a1);
        let weight = std::f64::consts::FRAC_PI_4.cos();
        let point = |angle: f64| {
            [
                center[0] + radius * angle.cos(),
                center[1] + radius * angle.sin(),
                center[2],
            ]
        };
        let tangent = |angle: f64| {
            [
                center[0] + radius * angle.cos() / weight,
                center[1] + radius * angle.sin() / weight,
                center[2],
            ]
        };
        json!({
            "kind": "bspline",
            "degree": 2,
            "poles": [point(a0), tangent(mid), point(a1)],
            "weights": [1.0, weight, 1.0],
            "knots": [0.0, 1.0],
            "multiplicities": [3, 3],
            "domain": [0.0, 1.0],
            "reversed": false,
            "curveType": "arc",
            "typedCurve": {
                "center": center,
                "normal": [0.0, 0.0, 1.0],
                "xAxis": [1.0, 0.0, 0.0],
                "radius": radius,
                "startAngle": a0,
                "endAngle": a1,
            },
        })
    }

    /// 圆盘单面：外环 = 4 段四分之一弧（typed），用于验证角度参数域换算。
    fn disk_brep() -> Value {
        let radius = 2.0;
        let angles = [
            0.0,
            std::f64::consts::FRAC_PI_2,
            std::f64::consts::PI,
            1.5 * std::f64::consts::PI,
        ];
        let curve = |index: usize| quarter_arc([0.0, 0.0, 0.0], radius, angles[index]);
        let point = |angle: f64| [radius * angle.cos(), radius * angle.sin(), 0.0];
        let vertices: Vec<Value> = angles
            .iter()
            .map(|angle| json!({ "point": point(*angle), "tolerance": 1e-6 }))
            .collect();
        // 2D trim 用 uv 平面上的同一段弧（这里用折线近似即可，导入只校验结构）。
        let trim_curve = |index: usize| {
            let start = point(angles[index]);
            let end = point(angles[(index + 1) % 4]);
            json!({
                "kind": "bspline",
                "degree": 1,
                "poles": [[start[0], start[1]], [end[0], end[1]]],
                "knots": [0.0, 1.0],
                "multiplicities": [2, 2],
                "domain": [0.0, 1.0],
                "reversed": false,
            })
        };
        let edges: Vec<Value> = (0..4)
            .map(|index| {
                json!({
                    "curve": index,
                    "vertexStart": index,
                    "vertexEnd": (index + 1) % 4,
                    "tolerance": 1e-6,
                    "domain": [0.0, 1.0],
                    "typedDomain": [angles[index], angles[index] + std::f64::consts::FRAC_PI_2],
                })
            })
            .collect();
        let trims: Vec<Value> = (0..4)
            .map(|index| {
                json!({
                    "curve2d": trim_curve(index),
                    "curve3d": index,
                    "edge": index,
                    "reversed": false,
                    "tolerance": 1e-6,
                })
            })
            .collect();
        json!({
            "kind": "brep",
            "id": "22222222-2222-2222-2222-222222222222",
            "topology": {
                "surfaces": [{
                    "kind": "plane",
                    "origin": [0.0, 0.0, 0.0],
                    "normal": [0.0, 0.0, 1.0],
                    "xAxis": [1.0, 0.0, 0.0],
                }],
                "curves": (0..4).map(curve).collect::<Vec<Value>>(),
                "vertices": vertices,
                "edges": edges,
                "trims": trims,
                "loops": [{ "kind": "outer", "trims": [0, 1, 2, 3] }],
                "faces": [{ "surface": 0, "loops": [0], "orientation": "forward" }],
                "shells": [{ "faces": [0], "closed": false }],
                "flags": { "closed": false, "solid": false, "periodicU": false, "periodicV": false },
            },
            "warnings": [],
        })
    }

    #[test]
    fn typed_arcs_use_angle_domains_and_roundtrip() {
        let value = disk_brep();
        let imported = import_value(&value).expect("typed 圆弧面应能导入");
        let pi = std::f64::consts::PI;
        let angles = [0.0, 0.5 * pi, pi, 1.5 * pi];
        for (index, curve) in imported.brep.curves.iter().take(4).enumerate() {
            let Curve::Arc(arc) = curve else {
                panic!("curves[{index}] 应是 Arc，实际 {}", curve.kind());
            };
            assert!((arc.radius - 2.0).abs() <= 1e-12);
            assert!((arc.start_angle - angles[index]).abs() <= 1e-12);
            assert!((arc.end_angle - (angles[index] + 0.5 * pi)).abs() <= 1e-12);
        }
        // edge 域从 NURBS 参数（[0,1]）换成了角度参数域。
        for (index, edge) in imported.brep.edges.iter().enumerate() {
            let domain = edge.domain.expect("edge 应有 domain");
            assert!(
                (domain[0] - angles[index]).abs() <= 1e-12,
                "edges[{index}] {domain:?}"
            );
            assert!(
                (domain[1] - (angles[index] + 0.5 * pi)).abs() <= 1e-12,
                "edges[{index}] {domain:?}"
            );
        }

        let exported = to_three_dm_value(&imported.brep).expect("typed 圆弧回写");
        assert_eq!(exported["topology"]["curves"][0]["kind"], json!("arc"));
        let reimported = import_value(&exported).expect("typed-only arc 再读");
        for (before, after) in imported
            .brep
            .curves
            .iter()
            .take(4)
            .zip(reimported.brep.curves.iter())
        {
            let (Curve::Arc(before), Curve::Arc(after)) = (before, after) else {
                panic!("圆弧类型在回写里丢失");
            };
            assert_point_close(after.center, before.center, "arc.center");
            assert!((after.radius - before.radius).abs() <= 1e-12);
            assert!((after.start_angle - before.start_angle).abs() <= 1e-12);
            assert!((after.end_angle - before.end_angle).abs() <= 1e-12);
            assert!((after.x_axis.x - before.x_axis.x).abs() <= 1e-12);
        }
        for (index, edge) in reimported.brep.edges.iter().enumerate() {
            assert_eq!(
                edge.domain, imported.brep.edges[index].domain,
                "edges[{index}]"
            );
        }
    }

    /// 整椭圆的精确有理二次 NURBS（4 段 × 90°，9 个控制点）。
    fn full_ellipse_nurbs() -> Value {
        let major = 3.0;
        let minor = 2.0;
        let weight = std::f64::consts::FRAC_PI_4.cos();
        let quadrant = std::f64::consts::FRAC_PI_2;
        let mut poles = Vec::new();
        let mut weights = Vec::new();
        for span in 0..4 {
            let a0 = span as f64 * quadrant;
            let a1 = a0 + quadrant;
            let mid = 0.5 * (a0 + a1);
            let point = |angle: f64| [major * angle.cos(), minor * angle.sin(), 0.0];
            let tangent = |angle: f64| {
                [
                    major * angle.cos() / weight,
                    minor * angle.sin() / weight,
                    0.0,
                ]
            };
            if span == 0 {
                poles.push(point(a0));
                weights.push(1.0);
            }
            poles.push(tangent(mid));
            weights.push(weight);
            poles.push(point(a1));
            weights.push(1.0);
        }
        json!({
            "kind": "bspline",
            "degree": 2,
            "poles": poles,
            "weights": weights,
            "knots": [0.0, 1.0, 2.0, 3.0, 4.0],
            "multiplicities": [3, 2, 2, 2, 3],
            "domain": [0.0, 4.0],
            "reversed": false,
            "curveType": "ellipse",
            "typedCurve": {
                "center": [0.0, 0.0, 0.0],
                "normal": [0.0, 0.0, 1.0],
                "xAxis": [1.0, 0.0, 0.0],
                "majorRadius": major,
                "minorRadius": minor,
                "startAngle": 0.0,
                "endAngle": 2.0 * std::f64::consts::PI,
            },
        })
    }

    fn ellipse_face_brep() -> Value {
        // 2D trim 曲线只用于结构完整性（本测试关心 3D 类型化椭圆）。
        let curves2d = json!({
            "kind": "bspline",
            "degree": 1,
            "poles": [[3.0, 0.0], [-3.0, 0.0]],
            "knots": [0.0, 1.0],
            "multiplicities": [2, 2],
            "domain": [0.0, 1.0],
            "reversed": false,
        });
        json!({
            "kind": "brep",
            "id": "33333333-3333-3333-3333-333333333333",
            "topology": {
                "surfaces": [{
                    "kind": "plane",
                    "origin": [0.0, 0.0, 0.0],
                    "normal": [0.0, 0.0, 1.0],
                    "xAxis": [1.0, 0.0, 0.0],
                }],
                "curves": [full_ellipse_nurbs()],
                "vertices": [{ "point": [3.0, 0.0, 0.0], "tolerance": 1e-6 }],
                "edges": [{
                    "curve": 0,
                    "vertexStart": 0,
                    "vertexEnd": 0,
                    "tolerance": 1e-6,
                    "domain": [0.0, 4.0],
                    "typedDomain": [0.0, 2.0 * std::f64::consts::PI],
                }],
                "trims": [{
                    "curve2d": curves2d,
                    "curve3d": 0,
                    "edge": 0,
                    "reversed": false,
                    "tolerance": 1e-6,
                }],
                "loops": [{ "kind": "outer", "trims": [0] }],
                "faces": [{ "surface": 0, "loops": [0], "orientation": "forward" }],
                "shells": [{ "faces": [0], "closed": false }],
                "flags": { "closed": false, "solid": false, "periodicU": false, "periodicV": false },
            },
            "warnings": [],
        })
    }

    #[test]
    fn typed_ellipse_roundtrips() {
        let value = ellipse_face_brep();
        let imported = import_value(&value).expect("typed 椭圆面应能导入");
        let Curve::Ellipse(ellipse) = &imported.brep.curves[0] else {
            panic!(
                "首条曲线应是 Ellipse，实际 {}",
                imported.brep.curves[0].kind()
            );
        };
        assert!((ellipse.major_radius - 3.0).abs() <= 1e-12);
        assert!((ellipse.minor_radius - 2.0).abs() <= 1e-12);
        assert!((ellipse.end_angle - 2.0 * std::f64::consts::PI).abs() <= 1e-12);
        assert_eq!(
            imported.brep.edges[0].domain,
            Some([0.0, 2.0 * std::f64::consts::PI])
        );

        let exported = to_three_dm_value(&imported.brep).expect("typed 椭圆回写");
        assert_eq!(exported["topology"]["curves"][0]["kind"], json!("ellipse"));
        let reimported = import_value(&exported).expect("typed-only 椭圆再读");
        let Curve::Ellipse(after) = &reimported.brep.curves[0] else {
            panic!("回写往返丢失椭圆类型");
        };
        assert!((after.major_radius - ellipse.major_radius).abs() <= 1e-12);
        assert!((after.minor_radius - ellipse.minor_radius).abs() <= 1e-12);
        assert_point_close(after.center, ellipse.center, "ellipse.center");
        assert_eq!(
            reimported.brep.edges[0].domain,
            imported.brep.edges[0].domain
        );
    }

    #[test]
    fn sub_interval_domain_keeps_nurbs_representation() {
        // domain 是结点域的子区间 ⇒ trim 只用了曲线的一段，typed 会丢语义，
        // 必须回退 NURBS。
        let mut value = square_brep(true);
        value["topology"]["curves"][0]["domain"] = json!([0.0, 0.5]);
        let imported = import_value(&value).expect("子区间曲线应能导入");
        assert!(
            matches!(imported.brep.curves[0], Curve::Nurbs(_)),
            "子区间曲线上不能用 typed（实际 {}）",
            imported.brep.curves[0].kind()
        );
    }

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
                code: crate::codes::NURBS_KNOT_COUNT,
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

    /* ───────────────── R7 参数域契约 ───────────────── */

    /// 一条 NURBS-only 直线，参数域可以不是 [0,1]（结点域即权威域）。
    fn shifted_line(start: [f64; 3], end: [f64; 3], a: f64, b: f64) -> Value {
        json!({
            "kind": "bspline",
            "degree": 1,
            "poles": [start, end],
            "knots": [a, b],
            "multiplicities": [2, 2],
            "domain": [a, b],
            "reversed": false,
        })
    }

    #[test]
    fn nurbs_curve_domain_roundtrips_exactly() {
        let value = shifted_line([0.0, 0.0, 0.0], [2.0, 0.0, 0.0], 2.0, 5.0);
        let curve = parse_curve(&value, "curves[0]", 3).unwrap();
        assert_eq!(curve.domain(), Some([2.0, 5.0]), "NURBS 域来自结点");
        let exported = curve_to_value(&curve, 3, "curves[0]").unwrap();
        let reparsed = parse_curve(&exported, "curves[0]", 3).unwrap();
        let before = curve.domain().unwrap();
        let after = reparsed.domain().unwrap();
        assert!((before[0] - after[0]).abs() == 0.0 && (before[1] - after[1]).abs() == 0.0);
    }

    #[test]
    fn typed_curve_source_domain_roundtrips_and_is_recorded() {
        // 源 NURBS 域 [2,5]，但 typed 线段自然域是 [0,1]：源域必须记进
        // curveAttributes 并随回写以 sourceDomain 带回来。
        let mut value = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], true);
        value["knots"] = json!([2.0, 5.0]);
        value["multiplicities"] = json!([2, 2]);
        value["domain"] = json!([2.0, 5.0]);
        let imported = import_value(&square_with_curve(value)).expect("typed 方形应能导入");
        assert!(matches!(imported.brep.curves[0], Curve::Line(_)));
        assert_eq!(
            imported.brep.curve_source_domain(0),
            Some([2.0, 5.0]),
            "typed 曲线的源域必须记录"
        );
        assert!(
            imported
                .warnings
                .iter()
                .any(|warning| warning.contains("源参数域")),
            "源域与类型自然域不同应给出聚合 warning：{:?}",
            imported.warnings
        );

        let exported = to_three_dm_value(&imported.brep).expect("typed Brep 回写");
        assert_eq!(
            exported["topology"]["curves"][0]["sourceDomain"],
            json!([2.0, 5.0]),
            "回写必须带 sourceDomain"
        );
        let reimported = import_value(&exported).expect("sourceDomain 回写应能再读");
        assert_eq!(reimported.brep.curve_source_domain(0), Some([2.0, 5.0]));
        assert!(matches!(reimported.brep.curves[0], Curve::Line(_)));
    }

    /// 方形单面，但第一条 3D 曲线换成给定值（其余保持）。
    fn square_with_curve(first_curve: Value) -> Value {
        let mut value = square_brep(true);
        value["topology"]["curves"][0] = first_curve;
        value
    }

    #[test]
    fn invalid_source_domain_is_rejected() {
        let mut value = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
        value["sourceDomain"] = json!([2.0, 2.0]);
        let error = parse_curve(&value, "curves[0]", 3).unwrap_err();
        assert!(matches!(
            error,
            ThreeDmError::Invalid {
                code: "curve.source-domain",
                ..
            }
        ));
    }

    fn nurbs_surface_value() -> Value {
        json!({
            "kind": "bspline",
            "degreeU": 1,
            "degreeV": 1,
            "poles": [
                [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
                [[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
            ],
            "knotsU": [2.0, 5.0],
            "multiplicitiesU": [2, 2],
            "knotsV": [-1.0, 1.0],
            "multiplicitiesV": [2, 2],
            "domainU": [2.0, 5.0],
            "domainV": [-1.0, 1.0],
            "periodicU": false,
            "periodicV": false,
        })
    }

    #[test]
    fn nurbs_surface_domain_roundtrips_exactly() {
        let surface = parse_surface(&nurbs_surface_value(), "surfaces[0]").unwrap();
        assert_eq!(
            surface.natural_domain(),
            Some(([2.0, 5.0], [-1.0, 1.0])),
            "NURBS 曲面域必须来自结点"
        );
        let exported = surface_to_value(&surface, "surfaces[0]").unwrap();
        assert_eq!(exported["domainU"], json!([2.0, 5.0]));
        assert_eq!(exported["domainV"], json!([-1.0, 1.0]));
        assert_eq!(exported["periodicU"], json!(false));
        let reparsed = parse_surface(&exported, "surfaces[0]").unwrap();
        assert_eq!(reparsed.natural_domain(), surface.natural_domain());
    }

    #[test]
    fn surface_domain_mismatch_with_knots_is_rejected() {
        let mut value = nurbs_surface_value();
        value["domainU"] = json!([0.0, 1.0]);
        let error = parse_surface(&value, "surfaces[0]").unwrap_err();
        assert!(matches!(
            error,
            ThreeDmError::Invalid {
                code: "surface.domain-mismatch",
                ..
            }
        ));
    }

    #[test]
    fn revolution_and_extrusion_domains_roundtrip() {
        let revolution = json!({
            "kind": "revolution",
            "curve": shifted_line([1.0, 0.0, 0.0], [1.0, 0.0, 3.0], 0.0, 1.0),
            "axis": { "origin": [0.0, 0.0, 0.0], "direction": [0.0, 0.0, 1.0] },
            "domainU": [0.0, 1.0],
            "domainV": [0.0, 1.0],
        });
        let surface = parse_surface(&revolution, "surfaces[0]").unwrap();
        assert_eq!(
            surface.natural_domain(),
            Some(([0.0, 1.0], [0.0, 1.0])),
            "旋转曲面显式域应优先于默认 [0,2π]"
        );
        assert!(surface.periodic().0);
        assert_eq!(surface.seam().0, Some(0.0));
        let exported = surface_to_value(&surface, "surfaces[0]").unwrap();
        assert_eq!(exported["domainU"], json!([0.0, 1.0]));
        assert_eq!(exported["periodicU"], json!(true));
        assert_eq!(exported["seamU"], json!(0.0));
        let reparsed = parse_surface(&exported, "surfaces[0]").unwrap();
        assert_eq!(reparsed.natural_domain(), surface.natural_domain());

        let extrusion = json!({
            "kind": "extrusion",
            "profile": shifted_line([0.0, 0.0, 0.0], [0.0, 1.0, 0.0], 0.0, 1.0),
            "vector": [2.0, 0.0, 0.0],
            // 3dm 约定：u = 轮廓参数、v = 路径长度；中性层 u = 路径比例、v = 轮廓参数。
            "domainU": [0.0, 1.0],
            "domainV": [0.0, 2.0],
        });
        let surface = parse_surface(&extrusion, "surfaces[0]").unwrap();
        assert_eq!(surface.natural_domain(), Some(([0.0, 2.0], [0.0, 1.0])));
        let exported = surface_to_value(&surface, "surfaces[0]").unwrap();
        assert_eq!(exported["domainU"], json!([0.0, 1.0]), "3dm u 仍是轮廓域");
        assert_eq!(exported["domainV"], json!([0.0, 2.0]), "3dm v 仍是路径域");
        let reparsed = parse_surface(&exported, "surfaces[0]").unwrap();
        assert_eq!(reparsed.natural_domain(), surface.natural_domain());
    }

    /* ───────────────── 异常/低覆盖分支补测 ───────────────── */

    fn assert_invalid(value: &Value, code: &str, path: &str) {
        match import_value(value) {
            Err(ThreeDmError::Invalid {
                code: found_code,
                path: found_path,
                ..
            }) => {
                assert_eq!(found_code, code, "错误码应精确匹配");
                assert_eq!(found_path, path, "错误路径应精确匹配");
            }
            other => panic!("期望 Invalid({code} at {path})，实际 {other:?}"),
        }
    }

    fn assert_invalid_result<T: std::fmt::Debug>(
        result: Result<T, ThreeDmError>,
        code: &str,
        path: &str,
    ) {
        match result {
            Err(ThreeDmError::Invalid {
                code: found_code,
                path: found_path,
                ..
            }) => {
                assert_eq!(found_code, code);
                assert_eq!(found_path, path);
            }
            other => panic!("期望 Invalid({code} at {path})，实际 {other:?}"),
        }
    }

    /// 旧协议（只有嵌套 faces）的最小单面行。
    fn legacy_face_line(orientation: &str, warnings: Value) -> Value {
        json!({
            "kind": "brep",
            "faces": [{
                "surface": {
                    "kind": "plane",
                    "origin": [0.0, 0.0, 0.0],
                    "normal": [0.0, 0.0, 1.0],
                    "xAxis": [1.0, 0.0, 0.0],
                },
                "orientation": orientation,
                "loops": [{
                    "kind": "outer",
                    "trims": [{
                        "curve2d": line_2d([0.0, 0.0], [1.0, 0.0]),
                        "edge3d": line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false),
                        "start": [0.0, 0.0, 0.0],
                        "end": [1.0, 0.0, 0.0],
                        "tolerance": 1e-6,
                    }]
                }]
            }],
            "warnings": warnings,
        })
    }

    #[test]
    fn error_display_source_and_variants() {
        use std::error::Error as _;

        // NotBrep：有 kind / 无 kind 两种文案。
        let not_brep = import_value(&json!({"kind": "other"})).unwrap_err();
        assert!(matches!(not_brep, ThreeDmError::NotBrep { .. }));
        assert!(not_brep.to_string().contains("kind=\"brep\""));
        assert!(not_brep.to_string().contains("other"));
        assert!(not_brep.source().is_none());
        let missing_kind = import_value(&json!({"type": "header"})).unwrap_err();
        assert!(missing_kind.to_string().contains("<缺失>"));

        // JSON 错误保留 source。
        let json_error = import_line("{bad").unwrap_err();
        assert!(json_error.to_string().contains("JSON 字段错误"));
        assert!(json_error.source().is_some());

        // MissingField：曲面对象没有 kind。
        let missing = import_value(&json!({
            "kind": "brep",
            "topology": {
                "surfaces": [{"origin": [0.0, 0.0, 0.0]}],
                "faces": [{"surface": 0}],
            },
        }))
        .unwrap_err();
        assert!(matches!(
            &missing,
            ThreeDmError::MissingField { field: "kind", .. }
        ));
        assert!(missing.to_string().contains("缺少字段 `kind`"));
        assert!(missing.source().is_none());

        // UnsupportedSurface / UnsupportedCurve / UnsupportedTopology。
        let unsupported_surface =
            parse_surface(&json!({"kind": "sphere"}), "surfaces[0]").unwrap_err();
        assert!(matches!(
            unsupported_surface,
            ThreeDmError::UnsupportedSurface { .. }
        ));
        assert!(unsupported_surface.to_string().contains("M0 不支持曲面"));
        let unsupported_curve =
            parse_curve(&json!({"kind": "polycurve"}), "curves[0]", 3).unwrap_err();
        assert!(matches!(
            unsupported_curve,
            ThreeDmError::UnsupportedCurve { .. }
        ));
        assert!(unsupported_curve.to_string().contains("M0 不支持曲线"));
        let mut brep = Brep::default();
        brep.flags.topology_complete = false;
        brep.edges.push(Edge {
            curve: 0,
            vertex_start: None,
            vertex_end: None,
            tolerance: 1e-6,
            domain: None,
        });
        let unsupported_topology = to_three_dm_value(&brep).unwrap_err();
        assert!(matches!(
            unsupported_topology,
            ThreeDmError::UnsupportedTopology { .. }
        ));
        assert!(unsupported_topology.to_string().contains("无法写回 3dm"));

        // Invalid 带错误码与路径。
        let invalid = expand_knots(&[0.0], &[0], "curves[0].knots").unwrap_err();
        assert!(invalid
            .to_string()
            .contains("nurbs.knot-count at curves[0].knots[0]"));

        // Validation 内嵌完整校验错误并保留 source。
        let mut imported = import_value(&square_brep(true)).unwrap().brep;
        imported.faces[0].surface = 99;
        let validation = to_three_dm_value(&imported).unwrap_err();
        assert!(matches!(validation, ThreeDmError::Validation(_)));
        assert!(validation.to_string().contains("几何校验失败"));
        assert!(validation.source().is_some());
    }

    #[test]
    fn expand_knots_rejects_hostile_multiplicities_before_allocating() {
        // 攻击载荷：单个重数 40 亿。修复前 `Vec::with_capacity(4e9)` 会先申请 32 GB
        // 再走到校验分支；修复后必须在校验阶段直接报错，内存零增长。
        let hostile = expand_knots(&[0.0], &[4_000_000_000], "curves[0].knots").unwrap_err();
        assert!(hostile.to_string().contains(crate::codes::NURBS_KNOT_COUNT));
        assert!(
            hostile.to_string().contains("超过上限"),
            "应因重数超上限拒绝，实际：{hostile}"
        );

        // 重数之和超总量上限（20_000 × 64 = 1.28M > 1M）。
        let knots: Vec<f64> = (0..20_000).map(|index| index as f64).collect();
        let multiplicities = vec![MAX_KNOT_MULTIPLICITY; 20_000];
        let too_many = expand_knots(&knots, &multiplicities, "surfaces[0].knotsU").unwrap_err();
        assert!(
            too_many.to_string().contains("超过上限"),
            "实际：{too_many}"
        );

        // 边界值仍然合法：单个重数正好等于上限。
        let edge = expand_knots(&[0.0, 1.0], &[MAX_KNOT_MULTIPLICITY, 1], "ok").unwrap();
        assert_eq!(edge.len(), MAX_KNOT_MULTIPLICITY + 1);
    }

    #[test]
    fn import_line_accepts_valid_rows_and_known_gaps_are_stable() {
        let text = serde_json::to_string(&square_brep(true)).unwrap();
        let imported = import_line(&text).expect("合法拓扑行应能按行导入");
        assert!(imported.brep.flags.topology_complete);
        assert_eq!(imported.brep.faces.len(), 1);
        assert!(imported.gaps.is_empty(), "拓扑行不应报告 M0 缺口");

        let gaps = ImportedBrep::known_gaps();
        assert_eq!(gaps.len(), 3);
        assert!(gaps.iter().all(|gap| !gap.is_empty()));
    }

    #[test]
    fn legacy_faces_path_preserves_warnings_endpoints_and_reversed_flag() {
        let imported = import_value(&legacy_face_line("reversed", json!(["上游警告"])))
            .expect("旧协议行应能导入");
        assert!(!imported.brep.flags.topology_complete);
        assert_eq!(imported.warnings, vec!["上游警告"]);
        assert_eq!(imported.gaps, ImportedBrep::known_gaps());
        assert_eq!(imported.brep.curves.len(), 2);
        assert_eq!(imported.brep.trims.len(), 1);
        assert!(imported.brep.edges.is_empty() && imported.brep.vertices.is_empty());
        assert!(imported.brep.faces[0].reversed, "orientation=reversed");
        let trim = &imported.brep.trims[0];
        assert_eq!(trim.start, Some(Point3::ORIGIN));
        assert_eq!(trim.end, Some(Point3::new(1.0, 0.0, 0.0)));
        assert_eq!(trim.tolerance, 1e-6);
        assert_eq!(trim.curve_2d, Some(0));
        assert_eq!(trim.curve_3d, Some(1));

        // 旧行回写：只有 faces，没有 topology。
        let exported = to_three_dm_value(&imported.brep).expect("旧协议应能回写");
        assert!(exported.get("topology").is_none());
        assert_eq!(exported["kind"], json!("brep"));
        assert_eq!(exported["warnings"], json!([]));
        assert_eq!(
            exported["faces"][0]["loops"][0]["trims"][0]["edge3d"]["kind"],
            json!("bspline")
        );
    }

    #[test]
    fn legacy_faces_import_error_paths() {
        // 朝向非法。
        assert_invalid(
            &legacy_face_line("sideways", json!([])),
            "face.orientation",
            "faces[0].orientation",
        );

        // 环类型非法。
        let mut line = legacy_face_line("forward", json!([]));
        line["faces"][0]["loops"][0]["kind"] = json!("weird");
        assert_invalid(&line, "loop.kind", "faces[0].loops[0].kind");

        // face / loop / trim 不是对象或字段类型错误。
        let mut line = legacy_face_line("forward", json!([]));
        line["faces"] = json!([42]);
        match import_value(&line).unwrap_err() {
            ThreeDmError::Json { path, .. } => assert_eq!(path, "faces[0]"),
            other => panic!("期望 Json 错误，实际 {other:?}"),
        }
        let mut line = legacy_face_line("forward", json!([]));
        line["faces"][0]["loops"] = json!([42]);
        match import_value(&line).unwrap_err() {
            ThreeDmError::Json { path, .. } => assert_eq!(path, "faces[0].loops[0]"),
            other => panic!("期望 Json 错误，实际 {other:?}"),
        }
        let mut line = legacy_face_line("forward", json!([]));
        line["faces"][0]["surface"] = json!({"kind": "plane"});
        match import_value(&line).unwrap_err() {
            ThreeDmError::Json { path, .. } => assert_eq!(path, "faces[0].surface"),
            other => panic!("期望 Json 错误，实际 {other:?}"),
        }

        // 旧协议里的曲面类型不受支持。
        let mut line = legacy_face_line("forward", json!([]));
        line["faces"][0]["surface"] = json!({
            "kind": "cylinder",
            "origin": [0.0, 0.0, 0.0],
            "axis": [0.0, 0.0, 1.0],
            "xAxis": [1.0, 0.0, 0.0],
            "radius": 1.0,
        });
        match import_value(&line) {
            Err(ThreeDmError::UnsupportedSurface { kind, path }) => {
                assert_eq!(kind, "cylinder");
                assert_eq!(path, "faces[0].surface");
            }
            other => panic!("期望 UnsupportedSurface，实际 {other:?}"),
        }

        // 缺省 tolerance 走默认建模容差；trim 不要求带曲线即可导入（校验再报）。
        let mut line = legacy_face_line("forward", json!([]));
        line["faces"][0]["loops"][0]["trims"][0]
            .as_object_mut()
            .unwrap()
            .remove("tolerance");
        line["faces"][0]["loops"][0]["trims"][0]
            .as_object_mut()
            .unwrap()
            .remove("curve2d");
        line["faces"][0]["loops"][0]["trims"][0]
            .as_object_mut()
            .unwrap()
            .remove("edge3d");
        let imported = import_value(&line).expect("无边曲线的旧 trim 仍可结构导入");
        assert_eq!(imported.brep.trims[0].tolerance, DEFAULT_MODEL_TOLERANCE);
        assert!(imported.brep.trims[0].curve_2d.is_none());
        assert!(imported.brep.trims[0].curve_3d.is_none());

        // curveType=reversed 的 3D 曲线把方向带到 trim.reversed。
        let mut line = legacy_face_line("forward", json!([]));
        line["faces"][0]["loops"][0]["trims"][0]["edge3d"]["reversed"] = json!(true);
        let imported = import_value(&line).unwrap();
        assert!(imported.brep.trims[0].reversed);

        // 完全没有 faces 字段的 brep 行导入为空 Brep（由调用方决定是否可用）。
        let imported = import_value(&json!({"kind": "brep"})).expect("空 faces 行可导入");
        assert!(imported.brep.faces.is_empty());
        let error = to_three_dm_value(&imported.brep).unwrap_err();
        assert!(matches!(
            error,
            ThreeDmError::Invalid {
                code: "brep.no-faces",
                ..
            }
        ));
    }

    #[test]
    fn topology_structural_error_paths() {
        // 没有任何 face 的 topology。
        assert_invalid(
            &json!({"kind": "brep", "topology": {"faces": []}}),
            "topology.no-faces",
            "topology.faces",
        );

        // 曲面解析错误按路径上报。
        let mut value = square_brep(true);
        value["topology"]["surfaces"][0] = json!({"kind": "sphere"});
        match import_value(&value) {
            Err(ThreeDmError::UnsupportedSurface { kind, path }) => {
                assert_eq!(kind, "sphere");
                assert_eq!(path, "topology.surfaces[0]");
            }
            other => panic!("期望 UnsupportedSurface，实际 {other:?}"),
        }

        // 顶点容差非正。
        let mut value = square_brep(true);
        value["topology"]["vertices"][0]["tolerance"] = json!(0.0);
        assert_invalid(
            &value,
            "tolerance.non-positive",
            "topology.vertices[0].tolerance",
        );

        // edge：曲线/顶点索引越界、容差、参数域、typedDomain。
        let mut value = square_brep(true);
        value["topology"]["edges"][0]["curve"] = json!(99);
        assert_invalid(
            &value,
            crate::codes::INDEX_OUT_OF_RANGE,
            "topology.edges[0].curve",
        );
        let mut value = square_brep(true);
        value["topology"]["edges"][0]["vertexStart"] = json!(99);
        assert_invalid(
            &value,
            crate::codes::INDEX_OUT_OF_RANGE,
            "topology.edges[0].vertexStart",
        );
        let mut value = square_brep(true);
        value["topology"]["edges"][0]["vertexEnd"] = json!(99);
        assert_invalid(
            &value,
            crate::codes::INDEX_OUT_OF_RANGE,
            "topology.edges[0].vertexEnd",
        );
        let mut value = square_brep(true);
        value["topology"]["edges"][0]["tolerance"] = json!(0.0);
        assert_invalid(
            &value,
            "tolerance.non-positive",
            "topology.edges[0].tolerance",
        );
        let mut value = square_brep(true);
        value["topology"]["edges"][0]["domain"] = json!([1.0, 1.0]);
        assert_invalid(&value, "edge.domain", "topology.edges[0].domain");
        let mut value = square_brep(true);
        value["topology"]["edges"][0]["typedDomain"] = json!([1.0, 1.0]);
        assert_invalid(&value, "edge.typed-domain", "topology.edges[0].typedDomain");

        // 曲线：不支持的 kind、typed-only 缺参数、typed 参数非法。
        let mut value = square_brep(true);
        value["topology"]["curves"][0] = json!({"kind": "polycurve"});
        match import_value(&value).unwrap_err() {
            ThreeDmError::UnsupportedCurve { kind, path } => {
                assert_eq!(kind, "polycurve");
                assert_eq!(path, "topology.curves[0]");
            }
            other => panic!("期望 UnsupportedCurve，实际 {other:?}"),
        }
        let mut value = square_brep(true);
        value["topology"]["curves"][0] = json!({"kind": "line"});
        assert_invalid(&value, "curve.typed-missing", "topology.curves[0]");
        let mut value = square_brep(true);
        value["topology"]["curves"][0] = json!({
            "kind": "line",
            "typedCurve": {"start": [0.0, 0.0, 0.0], "end": [0.0, 0.0, 0.0]},
        });
        assert_invalid(&value, "curve.typed-invalid", "topology.curves[0]");

        // trim：曲线/edge 索引、匹配、缺少 curve3d、无 edge 挂 3D 曲线、无曲线、容差。
        let mut value = square_brep(true);
        value["topology"]["trims"][0]["curve3d"] = json!(99);
        assert_invalid(
            &value,
            crate::codes::INDEX_OUT_OF_RANGE,
            "topology.trims[0].curve3d",
        );
        let mut value = square_brep(true);
        value["topology"]["trims"][0]["edge"] = json!(99);
        assert_invalid(
            &value,
            crate::codes::INDEX_OUT_OF_RANGE,
            "topology.trims[0].edge",
        );
        let mut value = square_brep(true);
        value["topology"]["trims"][0]["curve3d"] = json!(1);
        assert_invalid(
            &value,
            "trim.edge-curve-mismatch",
            "topology.trims[0].curve3d",
        );
        let mut value = square_brep(true);
        value["topology"]["trims"][0]["curve3d"] = Value::Null;
        assert_invalid(
            &value,
            "trim.edge-curve-missing",
            "topology.trims[0].curve3d",
        );
        let mut value = square_brep(true);
        value["topology"]["trims"][0]["edge"] = Value::Null;
        assert_invalid(
            &value,
            "trim.curve3d-without-edge",
            "topology.trims[0].curve3d",
        );
        let mut value = square_brep(true);
        value["topology"]["trims"][0] = json!({
            "curve2d": Value::Null,
            "curve3d": Value::Null,
            "reversed": false,
            "tolerance": 1e-6,
        });
        assert_invalid(&value, "trim.no-curve", "topology.trims[0]");
        let mut value = square_brep(true);
        value["topology"]["trims"][0]["tolerance"] = json!(0.0);
        assert_invalid(
            &value,
            "tolerance.non-positive",
            "topology.trims[0].tolerance",
        );

        // loop：类型与 trim 索引。
        let mut value = square_brep(true);
        value["topology"]["loops"][0]["kind"] = json!("weird");
        assert_invalid(&value, "loop.kind", "topology.loops[0].kind");
        let mut value = square_brep(true);
        value["topology"]["loops"][0]["trims"] = json!([99]);
        assert_invalid(
            &value,
            crate::codes::INDEX_OUT_OF_RANGE,
            "topology.loops[0].trims[0]",
        );

        // face：曲面/环索引与朝向。
        let mut value = square_brep(true);
        value["topology"]["faces"][0]["surface"] = json!(99);
        assert_invalid(
            &value,
            crate::codes::INDEX_OUT_OF_RANGE,
            "topology.faces[0].surface",
        );
        let mut value = square_brep(true);
        value["topology"]["faces"][0]["loops"] = json!([99]);
        assert_invalid(
            &value,
            crate::codes::INDEX_OUT_OF_RANGE,
            "topology.faces[0].loops[0]",
        );
        let mut value = square_brep(true);
        value["topology"]["faces"][0]["orientation"] = json!("sideways");
        assert_invalid(&value, "face.orientation", "topology.faces[0].orientation");

        // shell 引用越界 face。
        let mut value = square_brep(true);
        value["topology"]["shells"][0]["faces"] = json!([99]);
        assert_invalid(
            &value,
            crate::codes::INDEX_OUT_OF_RANGE,
            "topology.shells[0].faces[0]",
        );
    }

    #[test]
    fn topology_flags_periodicity_and_typed_fallback_are_imported() {
        // flags 缺省 / 部分给出。
        let mut value = square_brep(true);
        value["topology"].as_object_mut().unwrap().remove("flags");
        let imported = import_value(&value).expect("无 flags 的 topology 应能导入");
        assert!(!imported.brep.flags.closed);
        assert!(!imported.brep.flags.solid);
        assert_eq!(imported.brep.flags.periodic_u, None);
        assert_eq!(imported.brep.flags.periodic_v, None);

        let mut value = square_brep(true);
        value["topology"]["flags"] = json!({"closed": true, "periodicU": true, "periodicV": false});
        let imported = import_value(&value).expect("部分 flags 应能导入");
        assert!(imported.brep.flags.closed);
        assert!(!imported.brep.flags.solid);
        assert_eq!(imported.brep.flags.periodic_u, Some(true));
        assert_eq!(imported.brep.flags.periodic_v, Some(false));

        // 只要有一条 edge 缺 typedDomain，被它引用的曲线就整条退回 NURBS。
        let mut value = square_brep(true);
        value["topology"]["edges"][0]
            .as_object_mut()
            .unwrap()
            .remove("typedDomain");
        let imported = import_value(&value).expect("缺 typedDomain 应回退 NURBS");
        assert!(
            matches!(imported.brep.curves[0], Curve::Nurbs(_)),
            "curves[0] 应回退 NURBS，实际 {}",
            imported.brep.curves[0].kind()
        );
        assert!(
            matches!(imported.brep.curves[1], Curve::Line(_)),
            "其余 edge 全带 typedDomain 时仍用类型化曲线"
        );

        // edge.domain 递减表示反向；trim.reversed 是相对 edge 的方向，导入时
        // 异或成“相对曲线参数方向”。
        let mut value = square_brep(false);
        value["topology"]["edges"][0]["domain"] = json!([1.0, 0.0]);
        let imported = import_value(&value).expect("递减 domain 应能导入");
        assert!(imported.brep.edges[0].reversed_relative_to_curve());
        assert!(
            imported.brep.trims[0].reversed,
            "trim.reversed 应 XOR edge 递减方向"
        );
        let exported = to_three_dm_value(&imported.brep).expect("反向 edge 应能回写");
        assert_eq!(
            exported["topology"]["trims"][0]["reversed"],
            json!(false),
            "回写要还原 sidecar 的 m_bRev3d"
        );
        assert_eq!(
            exported["topology"]["edges"][0]["domain"],
            json!([1.0, 0.0])
        );
    }

    #[test]
    fn surface_parse_error_paths_and_rational_decoding() {
        // 非法 kind 结构。
        assert_invalid_result(
            parse_surface(&json!(42), "surfaces[0]"),
            "value.type",
            "surfaces[0]",
        );
        match parse_surface(&json!({}), "surfaces[0]").unwrap_err() {
            ThreeDmError::MissingField { field, path } => {
                assert_eq!(field, "kind");
                assert_eq!(path, "surfaces[0]");
            }
            other => panic!("期望 MissingField，实际 {other:?}"),
        }
        match parse_surface(
            &json!({"kind": "plane", "normal": [0.0, 0.0, 1.0], "xAxis": [1.0, 0.0, 0.0]}),
            "surfaces[0]",
        )
        .unwrap_err()
        {
            ThreeDmError::Json { path, .. } => assert_eq!(path, "surfaces[0]"),
            other => panic!("期望 Json 错误，实际 {other:?}"),
        }

        // NURBS 曲面：空 / 非矩形 / 权重 / 结点数 / 结点域。
        let mut value = nurbs_surface_value();
        value["poles"] = json!([]);
        assert_invalid_result(
            parse_surface(&value, "surfaces[0]"),
            "nurbs.control-points",
            "surfaces[0].poles",
        );
        let mut value = nurbs_surface_value();
        value["poles"][1] = json!([[1.0, 0.0, 0.0]]);
        assert_invalid_result(
            parse_surface(&value, "surfaces[0]"),
            "nurbs.control-points",
            "surfaces[0].poles[1]",
        );
        let mut value = nurbs_surface_value();
        value["weights"] = json!([]);
        assert_invalid_result(
            parse_surface(&value, "surfaces[0]"),
            crate::codes::NURBS_WEIGHTS,
            "surfaces[0].weights[0][0]",
        );
        let mut value = nurbs_surface_value();
        value["multiplicitiesU"] = json!([1, 2]);
        assert_invalid_result(
            parse_surface(&value, "surfaces[0]"),
            crate::codes::NURBS_KNOT_COUNT,
            "surfaces[0].knotsU",
        );
        let mut value = nurbs_surface_value();
        value["knotsU"] = json!([2.0, 5.0, 7.0]);
        value["multiplicitiesU"] = json!([2, 2]);
        assert_invalid_result(
            parse_surface(&value, "surfaces[0]"),
            crate::codes::NURBS_KNOT_COUNT,
            "surfaces[0].knotsU",
        );

        // 有理 NURBS：齐次控制点最后一维是权重，欧氏坐标要除回去。
        let rational = json!({
            "kind": "bspline",
            "degreeU": 1,
            "degreeV": 1,
            "poles": [
                [[0.0, 0.0, 0.0, 2.0], [0.0, 2.0, 0.0, 2.0]],
                [[2.0, 0.0, 0.0, 2.0], [2.0, 2.0, 0.0, 2.0]],
            ],
            "weights": [[2.0, 2.0], [2.0, 2.0]],
            "knotsU": [0.0, 1.0],
            "multiplicitiesU": [2, 2],
            "knotsV": [0.0, 1.0],
            "multiplicitiesV": [2, 2],
            "periodicU": true,
            "periodicV": false,
        });
        let surface = parse_surface(&rational, "surfaces[0]").expect("有理曲面应能导入");
        let Surface::Nurbs(nurbs) = &surface else {
            panic!("应是 NURBS 曲面");
        };
        assert!(nurbs.rational);
        assert_eq!(nurbs.control_points[0][1], Point3::new(0.0, 1.0, 0.0));
        assert!(nurbs.periodic_u);
        assert!(!nurbs.periodic_v);
        assert_eq!(surface.natural_domain(), Some(([0.0, 1.0], [0.0, 1.0])));

        // 旋转 / 拉伸：参数域必须是有限递增区间。
        let mut revolution = json!({
            "kind": "revolution",
            "curve": shifted_line([1.0, 0.0, 0.0], [1.0, 0.0, 3.0], 0.0, 1.0),
            "axis": {"origin": [0.0, 0.0, 0.0], "direction": [0.0, 0.0, 1.0]},
        });
        revolution["domainU"] = json!([1.0, 1.0]);
        assert_invalid_result(
            parse_surface(&revolution, "surfaces[0]"),
            "surface.domain-invalid",
            "surfaces[0].domainU",
        );
        let mut extrusion = json!({
            "kind": "extrusion",
            "profile": shifted_line([0.0, 0.0, 0.0], [0.0, 1.0, 0.0], 0.0, 1.0),
            "vector": [1.0, 0.0, 0.0],
        });
        extrusion["domainV"] = json!([2.0, -1.0]);
        assert_invalid_result(
            parse_surface(&extrusion, "surfaces[0]"),
            "surface.domain-invalid",
            "surfaces[0].domainV",
        );
        // 缺 axis / profile 字段走 JSON 错误路径。
        match parse_surface(
            &json!({"kind": "revolution", "curve": shifted_line([1.0, 0.0, 0.0], [1.0, 0.0, 1.0], 0.0, 1.0)}),
            "surfaces[0]",
        )
        .unwrap_err()
        {
            ThreeDmError::Json { path, .. } => assert_eq!(path, "surfaces[0]"),
            other => panic!("期望 Json 错误，实际 {other:?}"),
        }
    }

    #[test]
    fn curve_parse_error_paths() {
        // 维度只接受 2/3。
        assert_invalid_result(
            parse_curve(
                &line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false),
                "curves[0]",
                4,
            ),
            "value.dimension",
            "curves[0]",
        );

        // NURBS 控制点为空 / 权重数不匹配 / 齐次维度错误 / 权重为 0。
        assert_invalid_result(
            parse_curve(
                &json!({
                    "kind": "bspline",
                    "degree": 1,
                    "poles": [],
                    "knots": [0.0, 1.0],
                    "multiplicities": [2, 2],
                }),
                "curves[0]",
                3,
            ),
            "nurbs.control-points",
            "curves[0].poles",
        );
        let mut weighted = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
        weighted["weights"] = json!([1.0]);
        assert_invalid_result(
            parse_curve(&weighted, "curves[0]", 3),
            crate::codes::NURBS_WEIGHTS,
            "curves[0].weights",
        );
        let mut wrong_dimension = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
        wrong_dimension["poles"] = json!([[0.0, 0.0]]);
        assert_invalid_result(
            parse_curve(&wrong_dimension, "curves[0]", 3),
            "value.dimension",
            "curves[0].poles[0]",
        );
        let mut zero_weight = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
        zero_weight["poles"] = json!([[0.0, 0.0, 0.0, 0.0], [1.0, 0.0, 0.0, 1.0]]);
        assert_invalid_result(
            parse_curve(&zero_weight, "curves[0]", 3),
            crate::codes::NURBS_WEIGHTS,
            "curves[0].poles[0]",
        );

        // 结点压缩形式错误 / 展开后数量错误。
        let mut knots = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
        knots["multiplicities"] = json!([2]);
        assert_invalid_result(
            parse_curve(&knots, "curves[0]", 3),
            crate::codes::NURBS_KNOT_COUNT,
            "curves[0].knots",
        );
        let mut knots = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
        knots["knots"] = json!([0.0, 1.0, 2.0]);
        knots["multiplicities"] = json!([2, 1]);
        assert_invalid_result(
            parse_curve(&knots, "curves[0]", 3),
            crate::codes::NURBS_KNOT_COUNT,
            "curves[0].knots",
        );

        // 3dm domain 必须是结点域内的递增子区间。
        let mut domain = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
        domain["domain"] = json!([1.0, 0.0]);
        assert_invalid_result(
            parse_curve(&domain, "curves[0]", 3),
            "curve.domain-out-of-range",
            "curves[0].domain",
        );
        let mut domain = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
        domain["domain"] = json!([-1.0, 2.0]);
        assert_invalid_result(
            parse_curve(&domain, "curves[0]", 3),
            "curve.domain-out-of-range",
            "curves[0].domain",
        );

        // sourceDomain 的类型 / 数值错误。
        let mut source = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
        source["sourceDomain"] = json!("bad");
        match parse_curve(&source, "curves[0]", 3).unwrap_err() {
            ThreeDmError::Json { path, .. } => assert_eq!(path, "curves[0].sourceDomain"),
            other => panic!("期望 Json 错误，实际 {other:?}"),
        }
        let mut source = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
        source["sourceDomain"] = json!([3.0, 3.0]);
        assert_invalid_result(
            parse_curve(&source, "curves[0]", 3),
            "curve.source-domain",
            "curves[0].sourceDomain",
        );
        // null 表示未记录。
        let mut source = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
        source["sourceDomain"] = Value::Null;
        match parse_curve(&source, "curves[0]", 3).unwrap() {
            Curve::Nurbs(nurbs) => {
                assert_eq!(nurbs.degree, 1);
                assert_eq!(
                    nurbs.control_points,
                    vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)]
                );
                assert_eq!(nurbs.knots, vec![0.0, 0.0, 1.0, 1.0]);
            }
            other => panic!("期望 Nurbs 直线，实际 {other:?}"),
        }
    }

    #[test]
    fn typed_curve_fallbacks_and_typed_only_rows() {
        // curveType=bspline/nurbs/未知、缺 typedCurve、参数不合法都退回 NURBS。
        for curve_type in ["bspline", "nurbs", "unknown"] {
            let mut value = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
            value["curveType"] = json!(curve_type);
            value["typedCurve"] = json!({"start": [0.0, 0.0, 0.0], "end": [1.0, 0.0, 0.0]});
            assert!(
                matches!(
                    parse_curve(&value, "curves[0]", 3).unwrap(),
                    Curve::Nurbs(_)
                ),
                "curveType={curve_type} 应退回 NURBS"
            );
        }

        let mut value = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
        value["curveType"] = json!("line");
        assert!(matches!(
            parse_curve(&value, "curves[0]", 3).unwrap(),
            Curve::Nurbs(_)
        ));

        // 退化 / 非法的 typed 直线。
        let mut value = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
        value["curveType"] = json!("line");
        value["typedCurve"] = json!({"start": [0.0, 0.0, 0.0], "end": [0.0, 0.0, 0.0]});
        assert!(matches!(
            parse_curve(&value, "curves[0]", 3).unwrap(),
            Curve::Nurbs(_)
        ));

        // 2D typed 直线的 z 必须为 0。
        let mut value = line_2d([0.0, 0.0], [1.0, 0.0]);
        value["curveType"] = json!("line");
        value["typedCurve"] = json!({"start": [0.0, 0.0, 1.0], "end": [1.0, 0.0, 0.0]});
        assert!(matches!(
            parse_curve(&value, "curves[0]", 2).unwrap(),
            Curve::Nurbs(_)
        ));

        // 合法 typed 折线：保留 closed 标志。
        let mut value = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
        value["curveType"] = json!("polyline");
        value["typedCurve"] = json!({
            "points": [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, 1.0, 0.0]],
            "closed": true,
        });
        match parse_curve(&value, "curves[0]", 3).unwrap() {
            Curve::Polyline(polyline) => {
                assert_eq!(polyline.points.len(), 3);
                assert!(polyline.closed);
            }
            other => panic!("期望 Polyline，实际 {}", other.kind()),
        }

        // 折线点数不足 / 点含 null：退回 NURBS。
        for points in [
            json!([[0.0, 0.0, 0.0]]),
            json!([[0.0, 0.0, 0.0], [null, 0.0, 0.0]]),
        ] {
            let mut value = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
            value["curveType"] = json!("polyline");
            value["typedCurve"] = json!({ "points": points });
            assert!(matches!(
                parse_curve(&value, "curves[0]", 3).unwrap(),
                Curve::Nurbs(_)
            ));
        }

        // 合法 typed 圆弧：缺 normal 时默认 +Z。
        let mut value = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
        value["curveType"] = json!("arc");
        value["typedCurve"] = json!({
            "center": [0.0, 0.0, 0.0],
            "xAxis": [1.0, 0.0, 0.0],
            "radius": 2.0,
            "startAngle": 0.0,
            "endAngle": 1.0,
        });
        match parse_curve(&value, "curves[0]", 3).unwrap() {
            Curve::Arc(arc) => {
                assert_eq!(arc.normal, Vec3::Z);
                assert_eq!(arc.radius, 2.0);
            }
            other => panic!("期望 Arc，实际 {}", other.kind()),
        }

        // 非法圆弧参数：半径 <= 0 / 扫角 <= 0 / 2D normal 不朝 Z。
        for typed in [
            json!({"center": [0.0, 0.0, 0.0], "xAxis": [1.0, 0.0, 0.0], "radius": 0.0, "startAngle": 0.0, "endAngle": 1.0}),
            json!({"center": [0.0, 0.0, 0.0], "xAxis": [1.0, 0.0, 0.0], "radius": 1.0, "startAngle": 1.0, "endAngle": 1.0}),
        ] {
            let mut value = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
            value["curveType"] = json!("arc");
            value["typedCurve"] = typed;
            assert!(matches!(
                parse_curve(&value, "curves[0]", 3).unwrap(),
                Curve::Nurbs(_)
            ));
        }
        let mut value = line_2d([0.0, 0.0], [1.0, 0.0]);
        value["curveType"] = json!("arc");
        value["typedCurve"] = json!({
            "center": [0.0, 0.0],
            "normal": [0.0, 1.0, 0.0],
            "xAxis": [1.0, 0.0],
            "radius": 1.0,
            "startAngle": 0.0,
            "endAngle": 1.0,
        });
        assert!(matches!(
            parse_curve(&value, "curves[0]", 2).unwrap(),
            Curve::Nurbs(_)
        ));

        // 合法 typed 椭圆。
        let mut value = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
        value["curveType"] = json!("ellipse");
        value["typedCurve"] = json!({
            "center": [0.0, 0.0, 0.0],
            "xAxis": [1.0, 0.0, 0.0],
            "majorRadius": 3.0,
            "minorRadius": 2.0,
            "startAngle": 0.0,
            "endAngle": 2.0,
        });
        match parse_curve(&value, "curves[0]", 3).unwrap() {
            Curve::Ellipse(ellipse) => {
                assert_eq!(ellipse.major_radius, 3.0);
                assert_eq!(ellipse.minor_radius, 2.0);
            }
            other => panic!("期望 Ellipse，实际 {}", other.kind()),
        }

        // 非法椭圆参数：长短轴颠倒 / 半径非正 / 扫角非正。
        for typed in [
            json!({"center": [0.0, 0.0, 0.0], "xAxis": [1.0, 0.0, 0.0], "majorRadius": 1.0, "minorRadius": 2.0, "startAngle": 0.0, "endAngle": 1.0}),
            json!({"center": [0.0, 0.0, 0.0], "xAxis": [1.0, 0.0, 0.0], "majorRadius": 0.0, "minorRadius": 0.0, "startAngle": 0.0, "endAngle": 1.0}),
            json!({"center": [0.0, 0.0, 0.0], "xAxis": [1.0, 0.0, 0.0], "majorRadius": 2.0, "minorRadius": 1.0, "startAngle": 1.0, "endAngle": 1.0}),
        ] {
            let mut value = line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], false);
            value["curveType"] = json!("ellipse");
            value["typedCurve"] = typed;
            assert!(matches!(
                parse_curve(&value, "curves[0]", 3).unwrap(),
                Curve::Nurbs(_)
            ));
        }

        // 类型化回写形态（typed-only）：没有 NURBS 字段，直接按类型参数建曲线。
        let typed_only = json!({
            "kind": "line",
            "reversed": true,
            "typedCurve": {"start": [0.0, 0.0, 0.0], "end": [2.0, 0.0, 0.0]},
            "sourceDomain": [2.0, 5.0],
        });
        let (curve, source) = parse_curve_with_source(&typed_only, "curves[0]", 3).unwrap();
        assert!(matches!(curve, Curve::Line(_)));
        assert!(curve.reversed());
        assert_eq!(source, Some([2.0, 5.0]));

        let typed_only = json!({
            "kind": "polyline",
            "typedCurve": {"points": [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], "closed": false},
            "sourceDomain": null,
        });
        let (curve, source) = parse_curve_with_source(&typed_only, "curves[0]", 3).unwrap();
        assert!(matches!(curve, Curve::Polyline(_)));
        assert_eq!(source, None);

        // typed-only 的错误：缺参数 / 参数非法 / 源域非法。
        assert_invalid_result(
            parse_curve(&json!({"kind": "line"}), "curves[0]", 3),
            "curve.typed-missing",
            "curves[0]",
        );
        assert_invalid_result(
            parse_curve(
                &json!({
                    "kind": "line",
                    "typedCurve": {"start": [0.0, 0.0, 0.0], "end": [0.0, 0.0, 0.0]},
                }),
                "curves[0]",
                3,
            ),
            "curve.typed-invalid",
            "curves[0]",
        );
        assert_invalid_result(
            parse_curve(
                &json!({
                    "kind": "line",
                    "typedCurve": {"start": [0.0, 0.0, 0.0], "end": [1.0, 0.0, 0.0]},
                    "sourceDomain": [1.0, 1.0],
                }),
                "curves[0]",
                3,
            ),
            "curve.source-domain",
            "curves[0].sourceDomain",
        );
    }

    #[test]
    fn helper_invariants_cover_short_curve_and_dimension_cases() {
        // uses_full_curve_domain：缺 domain = 整条曲线；显式域必须等于结点域。
        let mut dto = ThreeDmCurve {
            degree: 1,
            poles: Vec::new(),
            weights: None,
            knots: Vec::new(),
            multiplicities: Vec::new(),
            domain: None,
            reversed: false,
        };
        assert!(uses_full_curve_domain(&dto, &[0.0, 0.0, 1.0, 1.0], 2));
        dto.domain = Some([0.0, 1.0]);
        assert!(uses_full_curve_domain(&dto, &[0.0, 0.0, 1.0, 1.0], 2));
        dto.domain = Some([0.0, 0.5]);
        assert!(!uses_full_curve_domain(&dto, &[0.0, 0.0, 1.0, 1.0], 2));
        assert!(!uses_full_curve_domain(&dto, &[], 2), "结点不足时保守回退");

        // 复合曲线没有自然域：类型自然域比较返回 false。
        let empty_polycurve = Curve::PolyCurve(crate::curve::PolyCurve {
            reversed: false,
            segments: Vec::new(),
            segment_domains: Vec::new(),
            continuity: Vec::new(),
            closed: false,
        });
        assert!(!source_domain_matches_natural(&empty_polycurve, [0.0, 1.0]));
        let line = Curve::Line(LineCurve {
            reversed: false,
            start: Point3::ORIGIN,
            end: Point3::new(1.0, 0.0, 0.0),
        });
        assert!(source_domain_matches_natural(&line, [0.0, 1.0]));
        assert!(!source_domain_matches_natural(&line, [0.0, 0.5]));

        // decode_homogeneous_pole：2D/3D、额外权重分量、外带 weight。
        assert_eq!(
            decode_homogeneous_pole(&[2.0, 4.0, 2.0], 2, None, "p").unwrap(),
            (Point3::new(1.0, 2.0, 0.0), 2.0)
        );
        assert_eq!(
            decode_homogeneous_pole(&[2.0, 4.0], 2, Some(2.0), "p").unwrap(),
            (Point3::new(1.0, 2.0, 0.0), 2.0)
        );
        assert_eq!(
            decode_homogeneous_pole(&[3.0, 0.0, 0.0, 3.0], 3, None, "p").unwrap(),
            (Point3::new(1.0, 0.0, 0.0), 3.0)
        );
        assert_invalid_result(
            decode_homogeneous_pole(&[0.0, 0.0, 0.0, 0.0, 0.0], 3, None, "p"),
            "value.dimension",
            "p",
        );
        assert_invalid_result(
            decode_homogeneous_pole(&[0.0, 0.0, 0.0, 0.0], 3, None, "p"),
            crate::codes::NURBS_WEIGHTS,
            "p",
        );
        assert_invalid_result(
            decode_homogeneous_pole(&[f64::NAN, 0.0, 0.0], 3, None, "p"),
            crate::codes::VALUE_NON_FINITE,
            "p",
        );

        // 2D NURBS 曲线：控制点 z 必须为 0，回写时只写 (u, v)。
        let nurbs_2d = Curve::Nurbs(NurbsCurve {
            reversed: false,
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
            weights: Vec::new(),
            rational: false,
            closed: false,
            periodic: false,
        });
        let value = curve_to_value_with_source(&nurbs_2d, None, 2, "curves[0]").unwrap();
        assert_eq!(value["poles"], json!([[0.0, 0.0], [1.0, 0.0]]));
        assert_eq!(value["kind"], json!("bspline"));
        assert_eq!(value["domain"], json!([0.0, 1.0]));
    }

    #[test]
    fn curve_write_error_paths() {
        // 非 NURBS 且不可写的复合曲线。
        let polycurve = Curve::PolyCurve(crate::curve::PolyCurve {
            reversed: false,
            segments: vec![Curve::Line(LineCurve {
                reversed: false,
                start: Point3::ORIGIN,
                end: Point3::new(1.0, 0.0, 0.0),
            })],
            segment_domains: vec![[0.0, 1.0]],
            continuity: Vec::new(),
            closed: false,
        });
        match curve_to_value(&polycurve, 3, "curves[0]") {
            Err(ThreeDmError::UnsupportedCurve { kind, path }) => {
                assert_eq!(kind, "polycurve");
                assert_eq!(path, "curves[0]");
            }
            other => panic!("期望 UnsupportedCurve，实际 {other:?}"),
        }

        let base_curve = || NurbsCurve {
            reversed: false,
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)],
            weights: Vec::new(),
            rational: false,
            closed: false,
            periodic: false,
        };

        let mut nurbs = base_curve();
        nurbs.knots.pop();
        assert_invalid_result(
            curve_to_value(&Curve::Nurbs(nurbs), 3, "curves[0]"),
            crate::codes::NURBS_KNOT_COUNT,
            "curves[0].knots",
        );

        let mut nurbs = base_curve();
        nurbs.rational = true;
        nurbs.weights = vec![1.0];
        assert_invalid_result(
            curve_to_value(&Curve::Nurbs(nurbs), 3, "curves[0]"),
            crate::codes::NURBS_WEIGHTS,
            "curves[0].weights",
        );

        let mut nurbs = base_curve();
        nurbs.weights = vec![1.0, 1.0];
        assert_invalid_result(
            curve_to_value(&Curve::Nurbs(nurbs), 3, "curves[0]"),
            "nurbs.weights-unexpected",
            "curves[0].weights",
        );

        let mut nurbs = base_curve();
        nurbs.control_points[0] = Point3::new(f64::NAN, 0.0, 0.0);
        assert_invalid_result(
            curve_to_value(&Curve::Nurbs(nurbs), 3, "curves[0]"),
            crate::codes::VALUE_NON_FINITE,
            "curves[0].controlPoints",
        );

        let mut nurbs = base_curve();
        nurbs.control_points[0] = Point3::new(0.0, 0.0, 1.0);
        assert_invalid_result(
            curve_to_value(&Curve::Nurbs(nurbs), 2, "curves[0]"),
            "curve.2d-z",
            "curves[0].controlPoints",
        );

        // 有理 NURBS 回写把欧氏控制点乘回权重。
        let mut nurbs = base_curve();
        nurbs.rational = true;
        nurbs.weights = vec![2.0, 2.0];
        nurbs.control_points[1] = Point3::new(1.0, 1.0, 0.0);
        let value = curve_to_value(&Curve::Nurbs(nurbs), 3, "curves[0]").unwrap();
        assert_eq!(value["poles"], json!([[0.0, 0.0, 0.0], [2.0, 2.0, 0.0]]));
        assert_eq!(value["weights"], json!([2.0, 2.0]));

        // 类型化曲线的回写错误。
        let line = LineCurve {
            reversed: false,
            start: Point3::new(f64::NAN, 0.0, 0.0),
            end: Point3::new(1.0, 0.0, 0.0),
        };
        assert_invalid_result(
            typed_line_to_value(&line, false, None),
            crate::codes::VALUE_NON_FINITE,
            "curve.start.controlPoints",
        );
        let polyline = PolylineCurve {
            reversed: false,
            points: vec![Point3::ORIGIN],
            closed: false,
        };
        assert_invalid_result(
            typed_polyline_to_value(&polyline, false, None),
            "polyline.points",
            "curve.points",
        );
        let polyline = PolylineCurve {
            reversed: false,
            points: vec![Point3::ORIGIN, Point3::new(f64::NAN, 0.0, 0.0)],
            closed: false,
        };
        assert_invalid_result(
            typed_polyline_to_value(&polyline, false, None),
            crate::codes::VALUE_NON_FINITE,
            "curve.points.controlPoints",
        );

        let base_arc = || ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius: 1.0,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: 1.0,
        };
        let mut arc = base_arc();
        arc.radius = 0.0;
        assert_invalid_result(
            typed_arc_to_value(&arc, false, None),
            "arc.radius",
            "curve.radius",
        );
        let mut arc = base_arc();
        arc.end_angle = -1.0;
        assert_invalid_result(
            typed_arc_to_value(&arc, false, None),
            "arc.angle",
            "curve.startAngle",
        );
        let mut arc = base_arc();
        arc.center = Point3::new(f64::NAN, 0.0, 0.0);
        assert_invalid_result(
            typed_arc_to_value(&arc, false, None),
            crate::codes::VALUE_NON_FINITE,
            "curve.center.controlPoints",
        );

        let base_ellipse = || EllipseCurve {
            reversed: false,
            center: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            major_radius: 2.0,
            minor_radius: 1.0,
            start_angle: 0.0,
            end_angle: 1.0,
        };
        let mut ellipse = base_ellipse();
        ellipse.minor_radius = 3.0;
        assert_invalid_result(
            typed_ellipse_to_value(&ellipse, false, None),
            "ellipse.radius",
            "curve.majorRadius",
        );
        let mut ellipse = base_ellipse();
        ellipse.start_angle = f64::NAN;
        assert_invalid_result(
            typed_ellipse_to_value(&ellipse, false, None),
            "ellipse.angle",
            "curve.startAngle",
        );
        let mut ellipse = base_ellipse();
        ellipse.center = Point3::new(f64::NAN, 0.0, 0.0);
        assert_invalid_result(
            typed_ellipse_to_value(&ellipse, false, None),
            crate::codes::VALUE_NON_FINITE,
            "curve.center.controlPoints",
        );

        // 2D 类型化曲线省略 normal，并用 (u, v) 两个分量。
        let arc = base_arc();
        let value = typed_arc_to_value(&arc, true, None).unwrap();
        assert_eq!(value["typedCurve"]["center"], json!([0.0, 0.0]));
        assert!(value["typedCurve"].get("normal").is_none());
        assert_eq!(value["sourceDomain"], json!([0.0, 1.0]));
        let ellipse = base_ellipse();
        let value = typed_ellipse_to_value(&ellipse, true, Some([2.0, 5.0])).unwrap();
        assert_eq!(value["typedCurve"]["center"], json!([0.0, 0.0]));
        assert!(value["typedCurve"].get("normal").is_none());
        assert_eq!(value["sourceDomain"], json!([2.0, 5.0]));
        let line = LineCurve {
            reversed: false,
            start: Point3::ORIGIN,
            end: Point3::new(1.0, 2.0, 3.0),
        };
        let value = typed_line_to_value(&line, true, Some([2.0, 5.0])).unwrap();
        assert_eq!(value["typedCurve"]["start"], json!([0.0, 0.0]));
        assert_eq!(value["sourceDomain"], json!([2.0, 5.0]));
    }

    #[test]
    fn legacy_faces_write_error_paths() {
        fn legacy_brep() -> Brep {
            import_value(&legacy_face_line("forward", json!([])))
                .unwrap()
                .brep
        }

        let mut brep = legacy_brep();
        brep.faces[0].surface = 99;
        assert_invalid_result(
            legacy_faces_value(&brep),
            crate::codes::INDEX_OUT_OF_RANGE,
            "faces[0].surface",
        );

        let mut brep = legacy_brep();
        brep.faces[0].loops = vec![99];
        assert_invalid_result(
            legacy_faces_value(&brep),
            crate::codes::INDEX_OUT_OF_RANGE,
            "faces[0].loops[0]",
        );

        let mut brep = legacy_brep();
        brep.loops[0].trims = vec![99];
        assert_invalid_result(
            legacy_faces_value(&brep),
            crate::codes::INDEX_OUT_OF_RANGE,
            "faces[0].loops[0].trims[0]",
        );

        let mut brep = legacy_brep();
        brep.trims[0].curve_2d = Some(99);
        assert_invalid_result(
            legacy_faces_value(&brep),
            crate::codes::INDEX_OUT_OF_RANGE,
            "faces[0].loops[0].trims[0].curve2d",
        );

        let mut brep = legacy_brep();
        brep.trims[0].curve_3d = Some(99);
        assert_invalid_result(
            legacy_faces_value(&brep),
            crate::codes::INDEX_OUT_OF_RANGE,
            "faces[0].loops[0].trims[0].curve3d",
        );

        let mut brep = legacy_brep();
        brep.trims[0].curve_2d = None;
        brep.trims[0].curve_3d = None;
        assert_invalid_result(
            legacy_faces_value(&brep),
            "trim.no-curve",
            "faces[0].loops[0].trims[0]",
        );

        // 只有 2D 曲线时无法推导 3D 起点 / 终点。
        let mut brep = legacy_brep();
        brep.trims[0].curve_3d = None;
        brep.trims[0].start = None;
        brep.trims[0].end = None;
        assert_invalid_result(
            legacy_faces_value(&brep),
            "trim.start-missing",
            "faces[0].loops[0].trims[0].start",
        );
        let mut brep = legacy_brep();
        brep.trims[0].curve_3d = None;
        brep.trims[0].start = Some(Point3::ORIGIN);
        brep.trims[0].end = None;
        assert_invalid_result(
            legacy_faces_value(&brep),
            "trim.end-missing",
            "faces[0].loops[0].trims[0].end",
        );

        // 容差非有限/非正时省略该字段（而不是写 NaN）。
        for tolerance in [f64::NAN, 0.0] {
            let mut brep = legacy_brep();
            brep.trims[0].tolerance = tolerance;
            let faces = legacy_faces_value(&brep).unwrap();
            assert!(
                faces[0]["loops"][0]["trims"][0].get("tolerance").is_none(),
                "非法容差不应写入：{faces:?}"
            );
        }

        // 完整拓扑行的 edge3d 带收窄后的 domain。
        let imported = import_value(&square_brep(true)).unwrap();
        let faces = legacy_faces_value(&imported.brep).unwrap();
        assert_eq!(
            faces[0]["loops"][0]["trims"][0]["edge3d"]["domain"],
            json!([0.0, 1.0])
        );
    }

    #[test]
    fn topology_value_error_paths_and_default_domains() {
        let imported = import_value(&square_brep(true)).unwrap();

        let mut brep = imported.brep.clone();
        brep.edges[0].curve = 99;
        assert_invalid_result(
            topology_value(&brep),
            crate::codes::INDEX_OUT_OF_RANGE,
            "edges[0].curve",
        );

        let mut brep = imported.brep.clone();
        brep.trims[0].curve_3d = Some(99);
        assert_invalid_result(
            topology_value(&brep),
            crate::codes::INDEX_OUT_OF_RANGE,
            "trims[0].curve3d",
        );

        // curve3d 指向一条不属于任何 edge 的曲线。
        let mut brep = imported.brep.clone();
        brep.trims[0].curve_3d = Some(4);
        assert_invalid_result(
            topology_value(&brep),
            "trim.curve3d-not-edge-curve",
            "trims[0].curve3d",
        );

        let mut brep = imported.brep.clone();
        brep.trims[0].curve_2d = Some(99);
        assert_invalid_result(
            topology_value(&brep),
            crate::codes::INDEX_OUT_OF_RANGE,
            "topology.trims[0].curve2d",
        );

        // edge 没有显式 domain：按曲线自然域补齐。
        let mut brep = imported.brep.clone();
        for edge in &mut brep.edges {
            edge.domain = None;
        }
        let topology = topology_value(&brep).unwrap();
        for (index, edge) in topology["edges"].as_array().unwrap().iter().enumerate() {
            assert_eq!(
                edge["domain"],
                json!([0.0, 1.0]),
                "edges[{index}] 应用曲线自然域"
            );
        }

        // 曲线没有不求值即可确定的域：edge.domain 无法补齐。
        let mut brep = Brep::default();
        brep.curves.push(Curve::PolyCurve(crate::curve::PolyCurve {
            reversed: false,
            segments: Vec::new(),
            segment_domains: Vec::new(),
            continuity: Vec::new(),
            closed: false,
        }));
        brep.edges.push(Edge {
            curve: 0,
            vertex_start: None,
            vertex_end: None,
            tolerance: 1e-6,
            domain: None,
        });
        assert_invalid_result(
            curve_default_domain(&brep, &brep.edges[0], "topology.edges[0]"),
            "edge.domain-missing",
            "topology.edges[0].domain",
        );

        // 周期标志：Some 时写入，None 时省略。
        let mut brep = imported.brep.clone();
        brep.flags.periodic_u = Some(true);
        brep.flags.periodic_v = Some(false);
        let topology = topology_value(&brep).unwrap();
        assert_eq!(topology["flags"]["periodicU"], json!(true));
        assert_eq!(topology["flags"]["periodicV"], json!(false));

        let mut brep = imported.brep.clone();
        brep.flags.periodic_u = None;
        brep.flags.periodic_v = None;
        let topology = topology_value(&brep).unwrap();
        assert!(topology["flags"].get("periodicU").is_none());
        assert!(topology["flags"].get("periodicV").is_none());
    }

    #[test]
    fn complete_topology_write_uses_default_edge_domains_and_json_wrapper() {
        // 去掉 edge.domain 后完整回写仍应成功（domain 由曲线自然域补齐）。
        let imported = import_value(&square_brep(true)).unwrap();
        let mut brep = imported.brep.clone();
        for edge in &mut brep.edges {
            edge.domain = None;
        }
        let value = to_three_dm_value(&brep).expect("缺省 edge.domain 应能回写");
        assert_eq!(value["topology"]["edges"][0]["domain"], json!([0.0, 1.0]));
        assert_eq!(value["topology"]["faces"][0]["surface"], json!(0));

        // 文本包装：单行、可再解析。
        let text = to_three_dm_json(&imported.brep).expect("应能写成单行 JSON");
        assert!(!text.contains('\n'));
        let parsed: Value = serde_json::from_str(&text).unwrap();
        assert_eq!(parsed["kind"], json!("brep"));
        assert!(parsed.get("topology").is_some());
    }

    #[test]
    fn legacy_faces_typed_curves_record_source_domains() {
        // 旧协议里的 2D/3D 曲线也可以带 typed 加法字段；导入时把源参数域
        // 记进曲线平行表（set_curve_source_domain 的两条分支）。
        let mut line = legacy_face_line("forward", json!([]));
        let mut typed_2d = line_2d([0.0, 0.0], [1.0, 0.0]);
        typed_2d["curveType"] = json!("line");
        typed_2d["typedCurve"] = json!({"start": [0.0, 0.0], "end": [1.0, 0.0]});
        line["faces"][0]["loops"][0]["trims"][0]["curve2d"] = typed_2d;
        line["faces"][0]["loops"][0]["trims"][0]["edge3d"] =
            line_curve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], true);

        let imported = import_value(&line).expect("旧协议 typed 曲线应能导入");
        assert!(matches!(imported.brep.curves[0], Curve::Line(_)));
        assert!(matches!(imported.brep.curves[1], Curve::Line(_)));
        assert_eq!(imported.brep.curve_source_domain(0), Some([0.0, 1.0]));
        assert_eq!(imported.brep.curve_source_domain(1), Some([0.0, 1.0]));
    }

    #[test]
    fn topology_trim_2d_typed_curve_records_source_domain() {
        let mut value = square_brep(true);
        value["topology"]["trims"][0]["curve2d"] = json!({
            "kind": "bspline",
            "degree": 1,
            "poles": [[0.0, 0.0], [5.0, 0.0]],
            "knots": [0.0, 1.0],
            "multiplicities": [2, 2],
            "domain": [0.0, 1.0],
            "reversed": false,
            "curveType": "line",
            "typedCurve": {"start": [0.0, 0.0], "end": [5.0, 0.0]},
        });
        let imported = import_value(&value).expect("typed 2D trim 曲线应能导入");
        // 前 4 条是 edge 的 3D 曲线，随后是 trims 的 2D 曲线。
        let curve = &imported.brep.curves[4];
        assert!(matches!(curve, Curve::Line(_)), "实际 {}", curve.kind());
        assert_eq!(imported.brep.curve_source_domain(4), Some([0.0, 1.0]));
    }

    #[test]
    fn parse_surface_reports_v_knots_and_weight_grid_shape() {
        // v 向展开后结点数不匹配。
        let mut value = nurbs_surface_value();
        value["multiplicitiesV"] = json!([1, 2]);
        assert_invalid_result(
            parse_surface(&value, "surfaces[0]"),
            crate::codes::NURBS_KNOT_COUNT,
            "surfaces[0].knotsV",
        );

        // 权重网格行数多一行：逐点取值能过，最终形状检查报错。
        let mut value = nurbs_surface_value();
        value["weights"] = json!([[1.0, 1.0], [1.0, 1.0], [1.0, 1.0]]);
        assert_invalid_result(
            parse_surface(&value, "surfaces[0]"),
            crate::codes::NURBS_WEIGHTS,
            "surfaces[0].weights",
        );
    }

    #[test]
    fn typed_point_and_vector_helpers_reject_bad_shapes() {
        assert_eq!(typed_point(&json!(42), 3), None);
        assert_eq!(typed_point(&json!([1.0, 2.0, 3.0, 4.0]), 3), None);
        assert_eq!(typed_point(&json!([1.0, null, 3.0]), 3), None);
        assert_eq!(
            typed_point(&json!([1.0, 2.0]), 3),
            Some(Point3::new(1.0, 2.0, 0.0))
        );
        assert_eq!(
            typed_point(&json!([1.0, 2.0]), 2),
            Some(Point3::new(1.0, 2.0, 0.0))
        );
        assert_eq!(
            typed_vector(&json!([0.0, 0.0, 2.0]), 3),
            Some(Vec3::new(0.0, 0.0, 2.0))
        );
        assert_eq!(typed_unit_vector(&json!([0.0, 0.0, 0.0]), 3), None);
        assert_eq!(typed_unit_vector(&json!([0.0, 0.0, 2.0]), 3), Some(Vec3::Z));
        assert_eq!(typed_number(&json!({"radius": "x"}), "radius"), None);
    }

    #[test]
    fn topology_write_tolerates_trims_without_2d_or_3d_curve() {
        let imported = import_value(&square_brep(true)).unwrap();
        let mut brep = imported.brep.clone();
        brep.trims[0].curve_2d = None;
        brep.trims[0].curve_3d = None;
        brep.trims[0].edge = None;
        let topology = topology_value(&brep).unwrap();
        assert_eq!(topology["trims"][0]["curve2d"], Value::Null);
        assert_eq!(topology["trims"][0]["curve3d"], Value::Null);
        assert!(topology["trims"][0].get("edge").is_none());
    }

    #[test]
    fn curve_default_domain_reports_missing_curve() {
        let mut brep = Brep::default();
        brep.edges.push(Edge {
            curve: 99,
            vertex_start: None,
            vertex_end: None,
            tolerance: 1e-6,
            domain: None,
        });
        assert_invalid_result(
            curve_default_domain(&brep, &brep.edges[0], "topology.edges[0]"),
            crate::codes::INDEX_OUT_OF_RANGE,
            "topology.edges[0].curve",
        );
    }

    #[test]
    fn complete_topology_write_reports_unsupported_surface() {
        let imported = import_value(&square_brep(true)).unwrap();
        let mut brep = imported.brep.clone();
        brep.surfaces[0] = Surface::Cylinder(CylinderSurface {
            origin: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::X,
            radius: 1.0,
        });
        match to_three_dm_value(&brep).unwrap_err() {
            ThreeDmError::UnsupportedSurface { kind, path } => {
                assert_eq!(kind, "cylinder");
                assert_eq!(path, "faces[0].surface");
            }
            other => panic!("期望 UnsupportedSurface，实际 {other:?}"),
        }
    }

    #[test]
    fn surface_write_paths_cover_defaults_and_errors() {
        // 平面回写字段。
        let plane = Surface::Plane(PlaneSurface {
            origin: Point3::new(1.0, 2.0, 3.0),
            normal: Vec3::Z,
            x_axis: Vec3::X,
        });
        let value = surface_to_value(&plane, "surfaces[0]").unwrap();
        assert_eq!(value["kind"], json!("plane"));
        assert_eq!(value["origin"], json!([1.0, 2.0, 3.0]));
        assert_eq!(value["normal"], json!([0.0, 0.0, 1.0]));
        assert_eq!(value["xAxis"], json!([1.0, 0.0, 0.0]));

        // 旋转曲面缺省域：u = [0, 2π]、v = 轮廓自然域，并写周期/接缝。
        let revolution = Surface::Revolution(RevolutionSurface {
            curve: Curve::Line(LineCurve {
                reversed: false,
                start: Point3::new(1.0, 0.0, 0.0),
                end: Point3::new(1.0, 0.0, 2.0),
            }),
            axis_origin: Point3::ORIGIN,
            axis_direction: Vec3::Z,
            u_domain: None,
            v_domain: None,
        });
        let value = surface_to_value(&revolution, "surfaces[0]").unwrap();
        assert_eq!(value["domainU"], json!([0.0, std::f64::consts::TAU]));
        assert_eq!(value["domainV"], json!([0.0, 1.0]));
        assert_eq!(value["periodicU"], json!(true));
        assert_eq!(value["periodicV"], json!(false));
        assert_eq!(value["seamU"], json!(0.0));

        // 拉伸曲面缺省 u 无界：不写 domainV（JSON 无 ±∞ 表示）。
        let extrusion = Surface::Extrusion(ExtrusionSurface {
            profile: Curve::Line(LineCurve {
                reversed: false,
                start: Point3::ORIGIN,
                end: Point3::new(0.0, 1.0, 0.0),
            }),
            vector: Vec3::X,
            u_domain: None,
            v_domain: None,
        });
        let value = surface_to_value(&extrusion, "surfaces[0]").unwrap();
        assert_eq!(value["domainU"], json!([0.0, 1.0]), "3dm u 是轮廓域");
        assert!(
            value.get("domainV").is_none(),
            "无界路径域不应写入 JSON：{value}"
        );
        assert_eq!(value["periodicU"], json!(false));

        // 解析曲面（圆柱/球/圆锥/圆环）没有 3dm 回写通道。
        for surface in [
            Surface::Cylinder(CylinderSurface {
                origin: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::X,
                radius: 1.0,
            }),
            Surface::Cone(ConeSurface {
                apex: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::X,
                half_angle: 0.5,
            }),
            Surface::Sphere(SphereSurface {
                center: Point3::ORIGIN,
                radius: 1.0,
            }),
            Surface::Torus(TorusSurface {
                center: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::X,
                major_radius: 2.0,
                minor_radius: 1.0,
            }),
        ] {
            let expected = surface.kind().to_string();
            match surface_to_value(&surface, "surfaces[0]") {
                Err(ThreeDmError::UnsupportedSurface { kind, path }) => {
                    assert_eq!(kind, expected);
                    assert_eq!(path, "surfaces[0]");
                }
                other => panic!("期望 UnsupportedSurface，实际 {other:?}"),
            }
        }

        // NURBS 曲面回写：空网格 / 非矩形 / 结点数 / 非有限点 / 权重。
        assert_invalid_result(
            nurbs_surface_to_value(
                &NurbsSurface {
                    degree_u: 1,
                    degree_v: 1,
                    knots_u: Vec::new(),
                    knots_v: Vec::new(),
                    control_points: Vec::new(),
                    weights: Vec::new(),
                    rational: false,
                    periodic_u: false,
                    periodic_v: false,
                },
                "surfaces[0]",
            ),
            "nurbs.control-points",
            "surfaces[0].controlPoints",
        );

        let base_surface = || NurbsSurface {
            degree_u: 1,
            degree_v: 1,
            knots_u: vec![0.0, 0.0, 1.0, 1.0],
            knots_v: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![
                vec![Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)],
                vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
            ],
            weights: Vec::new(),
            rational: false,
            periodic_u: false,
            periodic_v: false,
        };

        let mut nurbs = base_surface();
        nurbs.control_points[1].pop();
        assert_invalid_result(
            nurbs_surface_to_value(&nurbs, "surfaces[0]"),
            "nurbs.control-points",
            "surfaces[0].controlPoints[1]",
        );

        let mut nurbs = base_surface();
        nurbs.knots_u.pop();
        assert_invalid_result(
            nurbs_surface_to_value(&nurbs, "surfaces[0]"),
            crate::codes::NURBS_KNOT_COUNT,
            "surfaces[0].knotsU",
        );
        let mut nurbs = base_surface();
        nurbs.knots_v.pop();
        assert_invalid_result(
            nurbs_surface_to_value(&nurbs, "surfaces[0]"),
            crate::codes::NURBS_KNOT_COUNT,
            "surfaces[0].knotsV",
        );

        let mut nurbs = base_surface();
        nurbs.control_points[0][0] = Point3::new(f64::NAN, 0.0, 0.0);
        assert_invalid_result(
            nurbs_surface_to_value(&nurbs, "surfaces[0]"),
            crate::codes::VALUE_NON_FINITE,
            "surfaces[0].controlPoints",
        );

        let mut nurbs = base_surface();
        nurbs.rational = true;
        // 行宽正确但行数多一行：函数先按 2×2 取权重，再做形状检查。
        nurbs.weights = vec![vec![1.0, 1.0]; 3];
        assert_invalid_result(
            nurbs_surface_to_value(&nurbs, "surfaces[0]"),
            crate::codes::NURBS_WEIGHTS,
            "surfaces[0].weights",
        );

        let mut nurbs = base_surface();
        nurbs.weights = vec![vec![1.0, 1.0], vec![1.0, 1.0]];
        assert_invalid_result(
            nurbs_surface_to_value(&nurbs, "surfaces[0]"),
            "nurbs.weights-unexpected",
            "surfaces[0].weights",
        );

        // 周期 NURBS 回写 seamU / seamV；非周期不写 seam。
        let mut nurbs = base_surface();
        nurbs.periodic_u = true;
        nurbs.periodic_v = true;
        let value = nurbs_surface_to_value(&nurbs, "surfaces[0]").unwrap();
        assert_eq!(value["periodicU"], json!(true));
        assert_eq!(value["periodicV"], json!(true));
        assert_eq!(value["seamU"], json!(0.0));
        assert_eq!(value["seamV"], json!(0.0));
        assert_eq!(value["domainU"], json!([0.0, 1.0]));
        let value = nurbs_surface_to_value(&base_surface(), "surfaces[0]").unwrap();
        assert!(value.get("seamU").is_none());
        assert!(value.get("seamV").is_none());
    }
}
