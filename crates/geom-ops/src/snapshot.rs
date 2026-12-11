//! BREP 快照（协议 §10 + ADR-0001）：单字段 `codec` 判别后端，v2 的 payload 是
//! 直接内嵌的 [`Brep`] 结构化 JSON（`geom-brep@2`），同时兼容读取旧字符串版 `geom-brep@1`。
//!
//! - [`capture`] / [`capture_faces`]：把 Brep（或选中面缝成的独立 Brep）写成
//!   可持久化快照，可选附带拓扑摘要（`include_summary`）；
//! - [`restore`] / [`restore_value`]：接受 [`CODEC`] 与 [`LEGACY_CODEC`]；
//!   先判 codec，再反序列化（支持结构化 JSON 对象或 JSON 字符串）并 `Brep::validate()`，
//!   失败分 `unsupported-codec` / `invalid-payload` 两种稳定错误码；
//! - 快照**不含网格**：bio 侧按需取网格或摘要。
//!
//! 拓扑摘要口径（协议 §10 逐字）：
//! - `faceAreas`：`geom_ops::face_area` 逐面；
//! - `faceTriangleCounts`：单次整体 `tessellate` 后按 `face_of_triangle` 计数；
//! - `edges`：`edge_polyline` + `edge_face_ids`；
//! - `solid`：`naked_edges(brep).is_empty()`。
//!
//! 一个必须说明的口径细节：`face_area` 对“整块参数矩形只记一条接缝边”的解析
//! 曲面（例如 `cone_solid` 的侧面）会返回 `area.degenerate`，`solid_area` 对此
//! 已有 `analytic_seam_area` 兜底。快照沿用同一兜底（`face_area` 返回 0 / 报错时
//! 才用兜底），否则 `capture` 对圆锥实体直接不可用；有值且有限时仍以
//! `face_area` 为准。

use geom_core::brep::Brep;
use geom_core::math::Point3;
use geom_mesh::{tessellate, TessellationOptions};
use serde::Serialize;
use serde_json::Value;

use crate::construct::{analytic_seam_area, brep_bounds, naked_edges};
use crate::error::{OpsError, OpsResult};
use crate::surface_edit::face_area;
use crate::surface_shape::{edge_face_ids, edge_polyline};

/// 协议 §10 / ADR-0001 的 geom 后端 codec：结构化 [`Brep`] JSON 对象。
pub const CODEC: &str = "geom-brep@2";

/// 过渡期兼容读取的旧版 codec：转义 JSON 字符串载荷。
pub const LEGACY_CODEC: &str = "geom-brep@1";

/// 快照包围盒（`{"min":[x,y,z],"max":[x,y,z]}`，与响应字段一一对应）。
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct SnapshotBounds {
    pub min: Point3,
    pub max: Point3,
}

/// 拓扑摘要里的一条边：折线点列 + 相邻面下标（`faces` 表 0 基）。
#[derive(Clone, Debug, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct EdgeTopology {
    pub points: Vec<Point3>,
    pub face_indices: Vec<usize>,
}

/// 拓扑摘要（协议 §10 的 `topology` 对象）。
#[derive(Clone, Debug, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct TopologySummary {
    pub solid: bool,
    pub face_areas: Vec<f64>,
    pub face_triangle_counts: Vec<usize>,
    pub edges: Vec<EdgeTopology>,
}

/// BREP 快照：codec + 结构化 payload + 可选拓扑摘要 + 质量属性。
#[derive(Clone, Debug, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct BrepSnapshot {
    pub codec: &'static str,
    pub data: Brep,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub topology: Option<TopologySummary>,
    pub area: f64,
    pub bounds: SnapshotBounds,
    pub valid: bool,
    pub face_count: usize,
    pub edge_count: usize,
    pub vertex_count: usize,
}

/// 还原失败的两种稳定错误（协议 §10）。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RestoreErrorKind {
    /// `codec` 不是本后端能读的（`geom-brep@1`）。
    UnsupportedCodec,
    /// payload 损坏 / 字段非法 / 反序列化后 `Brep::validate()` 不通过。
    InvalidPayload,
}

impl RestoreErrorKind {
    /// 协议错误码（`unsupported-codec` / `invalid-payload`）。
    pub const fn code(self) -> &'static str {
        match self {
            Self::UnsupportedCodec => "unsupported-codec",
            Self::InvalidPayload => "invalid-payload",
        }
    }
}

/// 还原失败：稳定错误码 + 人读说明。
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RestoreError {
    pub kind: RestoreErrorKind,
    pub message: String,
}

impl RestoreError {
    pub fn unsupported_codec(message: impl Into<String>) -> Self {
        Self {
            kind: RestoreErrorKind::UnsupportedCodec,
            message: message.into(),
        }
    }

    pub fn invalid_payload(message: impl Into<String>) -> Self {
        Self {
            kind: RestoreErrorKind::InvalidPayload,
            message: message.into(),
        }
    }

    /// 协议错误码（`unsupported-codec` / `invalid-payload`）。
    pub const fn code(&self) -> &'static str {
        self.kind.code()
    }
}

impl std::fmt::Display for RestoreError {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(formatter, "{}: {}", self.code(), self.message)
    }
}

impl std::error::Error for RestoreError {}

/// 捕获一个 Brep 的完整快照；`tolerance` 同时用于逐面面积与边折线采样。
///
/// 这是任务书要求的入口。sidecar 需要“面积用测量容差、边折线用显示弦高”时用
/// [`capture_with_edge_tolerance`]。
pub fn capture(brep: &Brep, tolerance: f64) -> OpsResult<BrepSnapshot> {
    capture_with_edge_tolerance(brep, tolerance, tolerance)
}

/// 同 [`capture`]，但边折线采样单独给弦高容差。
///
/// 快照里的 `edges` 是拓扑摘要（bio 侧按 `Float32Array` 存显示折线），与
/// `faceAreas` 的积分精度需求不同：面积需要 `measure_tolerance` 量级，边折线
/// 用 `tessellate` 缺省 `deflection`（0.01）即可，避免把圆边采样到 1e-9 弦高
/// 时产生每边数万点的快照。
pub fn capture_with_edge_tolerance(
    brep: &Brep,
    tolerance: f64,
    edge_tolerance: f64,
) -> OpsResult<BrepSnapshot> {
    capture_with_options(brep, tolerance, edge_tolerance, true)
}

/// 完整参数捕获快照：`include_summary` 控制是否计算 `topology`（逐面面积/三角形数/边折线）。
pub fn capture_with_options(
    brep: &Brep,
    tolerance: f64,
    edge_tolerance: f64,
    include_summary: bool,
) -> OpsResult<BrepSnapshot> {
    check_tolerance(tolerance, "snapshot.tolerance", "面积/测量容差")?;
    check_tolerance(edge_tolerance, "snapshot.edge-tolerance", "边折线弦高容差")?;

    let (topology, area) = if include_summary {
        let summary = topology_summary(brep, tolerance, edge_tolerance)?;
        let total = summary.face_areas.iter().sum();
        (Some(summary), total)
    } else {
        let mut total = 0.0;
        for face in 0..brep.faces.len() {
            total += face_area_with_fallback(brep, face, tolerance)?;
        }
        (None, total)
    };
    Ok(BrepSnapshot {
        codec: CODEC,
        data: brep.clone(),
        topology,
        area,
        bounds: snapshot_bounds(brep),
        valid: brep.validate().is_ok(),
        face_count: brep.faces.len(),
        edge_count: brep.edges.len(),
        vertex_count: brep.vertices.len(),
    })
}

/// 把 `faces` 选中的面缝成独立 Brep 再捕获（协议 §10 `brep.capture_faces`）。
///
/// 流程是 `explode(brep)` 取子集 + `sew_faces_open(&faces, tolerance)`：能配对
/// 的共享边照常合并，选区内本来开放的边界原样保留（不伪造闭合）。`faces` 必须
/// 非空、互不重复、每项都 `< brep.faces.len()`；返回按**升序重排**后缝合，结果与
/// 调用方顺序无关（bio `captureGeoBrepFaces` 契约同口径）。
pub fn capture_faces(brep: &Brep, faces: &[usize], tolerance: f64) -> OpsResult<BrepSnapshot> {
    capture_faces_with_options(brep, faces, tolerance, tolerance, true)
}

/// 同 [`capture_faces`]，但边折线采样单独给弦高容差。
pub fn capture_faces_with_edge_tolerance(
    brep: &Brep,
    faces: &[usize],
    tolerance: f64,
    edge_tolerance: f64,
) -> OpsResult<BrepSnapshot> {
    capture_faces_with_options(brep, faces, tolerance, edge_tolerance, true)
}

/// 完整参数捕获选中面快照。
pub fn capture_faces_with_options(
    brep: &Brep,
    faces: &[usize],
    tolerance: f64,
    edge_tolerance: f64,
    include_summary: bool,
) -> OpsResult<BrepSnapshot> {
    let selected = select_faces(brep, faces, tolerance)?;
    capture_with_options(&selected, tolerance, edge_tolerance, include_summary)
}

fn check_codec(codec: &str) -> Result<(), RestoreError> {
    if codec == CODEC || codec == LEGACY_CODEC {
        return Ok(());
    }
    Err(RestoreError::unsupported_codec(format!(
        "快照 codec={codec:?}，当前 geom 后端只读 {CODEC:?} / {LEGACY_CODEC:?}；跨 codec 不做转换"
    )))
}

/// 从快照 JSON 文本还原一个 Brep（支持 [`CODEC`] 与 [`LEGACY_CODEC`]）。
pub fn restore(codec: &str, data: &str) -> Result<Brep, RestoreError> {
    check_codec(codec)?;
    let brep: Brep = serde_json::from_str(data)
        .map_err(|error| RestoreError::invalid_payload(format!("Brep JSON 解析失败：{error}")))?;
    brep.validate().map_err(|errors| {
        RestoreError::invalid_payload(format!("Brep 未通过拓扑/几何校验：{errors}"))
    })?;
    Ok(brep)
}

/// 从结构化 JSON 值或 JSON 字符串还原一个 Brep（支持 [`CODEC`] 与 [`LEGACY_CODEC`]）。
pub fn restore_value(codec: &str, data: &Value) -> Result<Brep, RestoreError> {
    check_codec(codec)?;
    let brep: Brep = match data {
        Value::Object(_) => serde_json::from_value(data.clone()).map_err(|error| {
            RestoreError::invalid_payload(format!("Brep JSON 对象解析失败：{error}"))
        })?,
        Value::String(text) => serde_json::from_str(text).map_err(|error| {
            RestoreError::invalid_payload(format!("Brep JSON 解析失败：{error}"))
        })?,
        other => {
            return Err(RestoreError::invalid_payload(format!(
                "data 必须是 Brep JSON 对象或 JSON 字符串，实际：{other}"
            )));
        }
    };
    brep.validate().map_err(|errors| {
        RestoreError::invalid_payload(format!("Brep 未通过拓扑/几何校验：{errors}"))
    })?;
    Ok(brep)
}

/* ───────────────────────── 内部实现 ───────────────────────── */

fn check_tolerance(tolerance: f64, code: &'static str, label: &str) -> OpsResult<()> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(OpsError::new(
            code,
            format!("{label}必须是有限正数，实际为 {tolerance}"),
        ));
    }
    Ok(())
}

fn snapshot_bounds(brep: &Brep) -> SnapshotBounds {
    let bounds = brep_bounds(brep);
    if bounds.is_empty() {
        SnapshotBounds {
            min: Point3::ORIGIN,
            max: Point3::ORIGIN,
        }
    } else {
        SnapshotBounds {
            min: bounds.min,
            max: bounds.max,
        }
    }
}

fn topology_summary(
    brep: &Brep,
    tolerance: f64,
    edge_tolerance: f64,
) -> OpsResult<TopologySummary> {
    let mut face_areas = Vec::with_capacity(brep.faces.len());
    for face in 0..brep.faces.len() {
        face_areas.push(face_area_with_fallback(brep, face, tolerance)?);
    }
    let mut face_triangle_counts = vec![0usize; brep.faces.len()];
    if !brep.faces.is_empty() {
        let mesh = tessellate(brep, TessellationOptions::default());
        for &face in &mesh.face_of_triangle {
            if let Some(count) = face_triangle_counts.get_mut(face) {
                *count += 1;
            }
        }
    }
    let mut edges = Vec::with_capacity(brep.edges.len());
    for edge in 0..brep.edges.len() {
        let points = edge_polyline(brep, edge, edge_tolerance)?;
        edges.push(EdgeTopology {
            points,
            face_indices: edge_face_ids(brep, edge),
        });
    }
    Ok(TopologySummary {
        solid: naked_edges(brep).is_empty(),
        face_areas,
        face_triangle_counts,
        edges,
    })
}

/// `face_area` 优先；返回 0 或报错时退回 `solid_area` 的解析接缝面兜底。
///
/// 见模块文档：`cone_solid` 的侧面就是必须兜底的例子（`face_area` 报
/// `area.degenerate`，解析自然域矩形面积才是真实面积）。
fn face_area_with_fallback(brep: &Brep, face: usize, tolerance: f64) -> OpsResult<f64> {
    match face_area(brep, face, tolerance) {
        Ok(area) if area.is_finite() && area > 0.0 => Ok(area),
        Ok(area) => Ok(analytic_seam_area(brep, face).unwrap_or(area)),
        Err(error) => match analytic_seam_area(brep, face) {
            Some(area) => Ok(area),
            None => Err(error),
        },
    }
}

fn select_faces(brep: &Brep, faces: &[usize], tolerance: f64) -> OpsResult<Brep> {
    check_tolerance(tolerance, "sew.tolerance", "缝合容差")?;
    if faces.is_empty() {
        return Err(OpsError::new(
            "snapshot.faces",
            "faces 不能为空：capture_faces 至少需要 1 个面索引",
        ));
    }
    let mut seen = Vec::with_capacity(faces.len());
    for &face in faces {
        if face >= brep.faces.len() {
            return Err(OpsError::new(
                "snapshot.faces",
                format!(
                    "面索引 {face} 越界（faces 表长度 {}）；越界不静默丢弃",
                    brep.faces.len()
                ),
            ));
        }
        if seen.contains(&face) {
            return Err(OpsError::new(
                "snapshot.faces",
                format!("面索引 {face} 重复；faces 要求互不重复"),
            ));
        }
        seen.push(face);
    }
    // bio `captureGeoBrepFaces` 契约：实现按升序重排后缝合，结果与调用方顺序无关。
    seen.sort_unstable();

    let parts = crate::face::explode(brep)?;
    let mut selected = Vec::with_capacity(seen.len());
    for &face in &seen {
        selected.push(parts[face].clone());
    }
    crate::sew::sew_faces_open(&selected, tolerance)
}
