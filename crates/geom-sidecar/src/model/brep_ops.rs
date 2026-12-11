//! `brep.*` op 族（协议 §11：`GeoBrepKernel` 的 geom 后端）。
//!
//! 结果进**独立**命名空间 `brep-N`（与 `body-N` / `curve-N` / `surface-N` /
//! `shape-N` 并列，从 1 递增，dispose 后不回收）；`status` 增加 `breps` 计数。
//! 源对象一律保留，只有结果注册；失败不注册半成品。
//!
//! 输入口径（协议 §11 + bio `GeoBrepKernel` 注释）：
//! - `brep.apply` 的 `id` 是 `body-N`（bio 的 `bodyId`）。为让 bio 的
//!   "面/壳 → 加厚/偏移" 口径可测，这里也接受 `surface-N` 与 `shape-N`（face
//!   类）作为编辑源；线状 shape 没有面，回 `invalid-parameter`。
//! - `brep.sew` / `brep.trim` / `brep.trim_by_curves` 的源是 `surface-N`；
//!   `brep.trim*` 同时接受闭合实体（`body-N`），这样平面半空间/棱柱布尔对
//!   实体与开放曲面都能用（`volume` 只在结果闭合时给出）。
//!
//! 与内核能力的对应（**如实失败，不伪造**）：
//! - `fillet` / `chamfer`：bio v1 口径是"全部边"。`geom_adv::fillet_edges` /
//!   `chamfer_edges` 只支持**互不相邻**的边（角部混合未实现），任何闭合多面体
//!   的"全部边"都必然共享顶点。因此先按"全部边"调用；内核明确回角部限制
//!   （`fillet.corner` / `chamfer.corner`）时，退化为**贪心极大不相邻边集**
//!   （盒体为 4 条平行棱），并在响应里给出 `requestedEdges` / `filletedEdges` /
//!   `note`，不冒充"全部边都倒了圆角"。
//! - `shell`：直接映射 `geom_adv::shell_solid`，厚度符号沿用内核约定
//!   （`thickness > 0` 向内、`< 0` 向外）；`faceIds` 映射为开口面（被移除）。
//! - `offset`：`geom_adv::offset_solid`，只支持凸的 plane/cylinder/sphere 封闭
//!   实体；凹实体/开放输入/其它曲面显式失败。
//! - `section`：**不支持**。bio 的 `section` 是"两实体交线"，geom 的
//!   `geom_adv::section` 是"实体 × 平面 → 截面面片"，语义不同，返回
//!   `unsupported-kind` 并在 message 里写明。
//! - `sew`：`geom_ops::sew_faces` 只接受水密结果；开放输入（例如两个相邻面）
//!   按 bio 注释"不共边的面被 sew 打包成复合体"退化为**复合体**（不焊接共享边，
//!   但拓扑自洽），响应用 `sewn:false` + `note` 明示。
//! - `trim`（按平面）：闭合实体走半空间盒精确布尔；开放单面走 `trim_face`
//!   平面切割（只支持平面面，曲面-平面求交 geom 布尔不接受开放输入）。
//! - `trim_by_curves`：闭合实体走"闭合多边形拉成棱柱"的布尔（inside 交 /
//!   outside 差）；开放单面走 `trim_face` 的闭合区域裁剪（inside=内、outside=外）。
//! - `chain`：按 bio `GeoBrepChainStep` 重放，中间对象只存在于本次调用（Rust
//!   所有权自然释放），只有最终结果进 `brep-N`。`brep` 底步骤（`codec` +
//!   `dataBase64`）已接入：base64 解码后走 `snapshot::restore`，作为链起点继续
//!   重放后续步骤（codec 不是 `geom-brep@1` → `unsupported-codec`，base64/JSON
//!   坏了 → `invalid-payload`）。

use std::collections::HashSet;

use geom_adv::{
    boolean, boolean_curved, chamfer_edges, fillet_edges, offset_solid, shell_solid, thicken,
    AdvError, BooleanOp, BooleanOptions, CurvedBooleanOptions, PlanarFace, PlanarSolid,
};
use geom_core::brep::Brep;
use geom_core::curve::{Curve, LineCurve, PolylineCurve};
use geom_core::math::{plane_basis, Point3, Transform, Vec3};
use geom_core::surface::{PlaneSurface, Surface};
use geom_ops::{
    brep_bounds, edge_face_ids, edge_polyline, offset_surface_default, seam_edge_count, sew_faces,
    snapshot, solid_volume, trim_face,
};
use serde_json::{json, Map, Value};

use super::surface_shape::{
    bounds_json, build_surface, mesh_options, surface_area, tessellate_faces,
};
use super::{
    all_planar, error_response, field, measure_tolerance, number_from, required_array3,
    required_number, required_string, Session, BODY_NOT_FOUND, BREP_NOT_FOUND, INVALID_PARAMETER,
    INVALID_PAYLOAD, OPERATION_FAILED, SHAPE_NOT_FOUND, SURFACE_NOT_FOUND, UNSUPPORTED_CODEC,
    UNSUPPORTED_KIND,
};
use crate::base64;

/* ───────────────────────── 错误 ───────────────────────── */

/// op 内部错误：稳定错误码 + 可读说明（到 JSON 响应只差 op 名）。
struct BrepOpError {
    code: &'static str,
    message: String,
}

impl BrepOpError {
    fn new(code: &'static str, message: impl Into<String>) -> Self {
        Self {
            code,
            message: message.into(),
        }
    }

    fn invalid(message: impl Into<String>) -> Self {
        Self::new(INVALID_PARAMETER, message)
    }

    fn operation(message: impl Into<String>) -> Self {
        Self::new(OPERATION_FAILED, message)
    }

    fn unsupported(message: impl Into<String>) -> Self {
        Self::new(UNSUPPORTED_KIND, message)
    }
}

type BrepResult<T> = Result<T, BrepOpError>;

/* ───────────────────────── 入口 ───────────────────────── */

impl Session {
    pub(crate) fn brep_op(&mut self, op: &str, object: &Map<String, Value>) -> Value {
        match op {
            // 快照（协议 §10，实现仍在 model.rs）
            "brep.capture" => self.brep_capture(object),
            "brep.capture_faces" => self.brep_capture_faces(object),
            "brep.restore" => self.brep_restore(object),
            "brep.sew" => self.brep_sew(object),
            "brep.trim" => self.brep_trim(object),
            "brep.trim_by_curves" => self.brep_trim_by_curves(object),
            "brep.apply" => self.brep_apply(object),
            "brep.chain" => self.brep_chain(object),
            "brep.tessellate" => self.brep_tessellate(object),
            "brep.dispose" => self.brep_dispose(object),
            // 求交产品化（协议 §12，实现见 model::intersect_ops）
            "brep.section_curves" => self.brep_section_curves(object),
            "brep.section" => self.brep_section(object),
            other => error_response(
                other,
                INVALID_PARAMETER,
                format!(
                    "未知 op：{other:?}（支持 brep.capture/brep.capture_faces/\
                     brep.restore/brep.sew/brep.trim/brep.trim_by_curves/brep.apply/\
                     brep.chain/brep.tessellate/brep.dispose/brep.section_curves/\
                     brep.section）"
                ),
            ),
        }
    }

    /* ───────────────────────── sew ───────────────────────── */

    fn brep_sew(&mut self, object: &Map<String, Value>) -> Value {
        let Some(items) = object.get("surfaces").and_then(Value::as_array) else {
            return error_response(
                "brep.sew",
                INVALID_PARAMETER,
                "brep.sew 需要 surfaces 数组（surface-N 列表）",
            );
        };
        if items.len() < 2 {
            return error_response(
                "brep.sew",
                INVALID_PARAMETER,
                format!(
                    "brep.sew 至少需要 2 个曲面（当前 {} 个）；缝合需要一个以上的面",
                    items.len()
                ),
            );
        }
        let mut seen: HashSet<String> = HashSet::new();
        let mut parts = Vec::with_capacity(items.len());
        for (index, item) in items.iter().enumerate() {
            let Some(id) = item.as_str() else {
                return error_response(
                    "brep.sew",
                    INVALID_PARAMETER,
                    format!("surfaces[{index}] 必须是字符串 surface-N"),
                );
            };
            if id.is_empty() {
                return error_response(
                    "brep.sew",
                    INVALID_PARAMETER,
                    format!("surfaces[{index}] 不能为空"),
                );
            }
            if !seen.insert(id.to_string()) {
                return error_response(
                    "brep.sew",
                    INVALID_PARAMETER,
                    format!("surfaces[{index}] 重复指定了 {id}"),
                );
            }
            let Some(entry) = self.surfaces.get(id) else {
                return error_response("brep.sew", SURFACE_NOT_FOUND, format!("{id} 不存在"));
            };
            parts.push(entry.brep.clone());
        }
        let tolerance = match field(object, &["tolerance"]) {
            Some(value) => match number_from(value, "tolerance") {
                Ok(value) => value,
                Err(message) => return error_response("brep.sew", INVALID_PARAMETER, message),
            },
            None => 1e-6,
        };
        if !tolerance.is_finite() || tolerance <= 0.0 {
            return error_response(
                "brep.sew",
                INVALID_PARAMETER,
                format!("tolerance 必须是有限正数，实际 {tolerance}"),
            );
        }
        match sew_apply(&parts, tolerance) {
            Ok((brep, watertight)) => {
                let mut value = self.finish_brep("brep.sew", "sew", brep);
                if value.get("ok") == Some(&Value::Bool(true)) {
                    value["sourceCount"] = json!(parts.len());
                    value["sewn"] = json!(watertight);
                    if !watertight {
                        value["note"] = json!(
                            "geom 的 sew_faces 只接受水密结果；开放输入以复合体返回（共享边不焊接），\
                             faceCount/valid 如实报告"
                        );
                    }
                }
                value
            }
            Err(error) => error_response("brep.sew", error.code, error.message),
        }
    }

    /* ───────────────────────── trim ───────────────────────── */

    fn brep_trim(&mut self, object: &Map<String, Value>) -> Value {
        let id = match required_string(
            object,
            &["surface", "id", "source"],
            "brep.trim 需要 surface 字段（surface-N，也接受闭合实体 body-N）",
        ) {
            Ok(id) => id,
            Err(message) => return error_response("brep.trim", INVALID_PARAMETER, message),
        };
        let source = match self.resolve_edit_source(&id) {
            Ok(source) => source,
            Err(error) => return error_response("brep.trim", error.code, error.message),
        };
        let Some(plane) = object.get("plane").and_then(Value::as_object) else {
            return error_response(
                "brep.trim",
                INVALID_PARAMETER,
                "brep.trim 需要 plane 对象 {origin, normal, keepSide}",
            );
        };
        let origin = match required_array3(plane, &["origin"]) {
            Ok(origin) => Point3::from_array(origin.to_array()),
            Err(message) => return error_response("brep.trim", INVALID_PARAMETER, message),
        };
        let normal = match required_array3(plane, &["normal"]) {
            Ok(normal) => normal,
            Err(message) => return error_response("brep.trim", INVALID_PARAMETER, message),
        };
        let Some(normal) = normal.normalized() else {
            return error_response(
                "brep.trim",
                INVALID_PARAMETER,
                "plane.normal 不能是零向量（裁切方向未定义）",
            );
        };
        let keep_side = match required_string(
            plane,
            &["keepSide", "keep"],
            "plane.keepSide 必须是 positive|negative",
        ) {
            Ok(keep_side) => keep_side,
            Err(message) => return error_response("brep.trim", INVALID_PARAMETER, message),
        };
        let keep_positive = match keep_side.as_str() {
            "positive" => true,
            "negative" => false,
            other => {
                return error_response(
                    "brep.trim",
                    INVALID_PARAMETER,
                    format!("plane.keepSide 必须是 positive|negative，实际 {other:?}"),
                )
            }
        };
        match trim_by_plane_apply(&source, origin, normal, keep_positive) {
            Ok(brep) => self.finish_brep("brep.trim", "trim", brep),
            Err(error) => error_response("brep.trim", error.code, error.message),
        }
    }

    fn brep_trim_by_curves(&mut self, object: &Map<String, Value>) -> Value {
        let id = match required_string(
            object,
            &["surface", "id", "source"],
            "brep.trim_by_curves 需要 surface 字段（surface-N，也接受闭合实体 body-N）",
        ) {
            Ok(id) => id,
            Err(message) => {
                return error_response("brep.trim_by_curves", INVALID_PARAMETER, message)
            }
        };
        let source = match self.resolve_edit_source(&id) {
            Ok(source) => source,
            Err(error) => return error_response("brep.trim_by_curves", error.code, error.message),
        };
        let cutters = match parse_cutters(object) {
            Ok(cutters) => cutters,
            Err(error) => return error_response("brep.trim_by_curves", error.code, error.message),
        };
        let keep_inside = match parse_keep(object) {
            Ok(keep_inside) => keep_inside,
            Err(error) => return error_response("brep.trim_by_curves", error.code, error.message),
        };
        match trim_by_curves_apply(&source, &cutters, keep_inside) {
            Ok(brep) => self.finish_brep("brep.trim_by_curves", "trim", brep),
            Err(error) => error_response("brep.trim_by_curves", error.code, error.message),
        }
    }

    /* ───────────────────────── apply ───────────────────────── */

    fn brep_apply(&mut self, object: &Map<String, Value>) -> Value {
        let id = match required_string(
            object,
            &["id", "bodyId", "body"],
            "brep.apply 需要非空字符串 id（body-N / surface-N / shape-N）",
        ) {
            Ok(id) => id,
            Err(message) => return error_response("brep.apply", INVALID_PARAMETER, message),
        };
        let source = match self.resolve_edit_source(&id) {
            Ok(source) => source,
            Err(error) => return error_response("brep.apply", error.code, error.message),
        };
        let kind = match required_string(object, &["kind"], "brep.apply 需要字符串 kind") {
            Ok(kind) => kind,
            Err(message) => return error_response("brep.apply", INVALID_PARAMETER, message),
        };
        match kind.as_str() {
            "fillet" => self.apply_fillet(&source, object),
            "chamfer" => self.apply_chamfer(&source, object),
            "shell" => self.apply_shell(&source, object),
            "offset" => self.apply_offset(&source, object),
            "thicken" => self.apply_thicken(&source, object),
            "section" => error_response(
                "brep.apply",
                UNSUPPORTED_KIND,
                "bio 的 section 是两实体交线，geom 的 section 是实体×平面→截面面片，\
                 语义不同；geom 后端不冒充支持（请改用 body 布尔或其它后端）",
            ),
            other => error_response(
                "brep.apply",
                UNSUPPORTED_KIND,
                format!(
                    "不支持的 brep.apply kind：{other:?}（支持 fillet/chamfer/shell/offset/\
                     thicken/section）"
                ),
            ),
        }
    }

    fn apply_fillet(&mut self, source: &Brep, object: &Map<String, Value>) -> Value {
        let radius = match positive_number(object, "radius") {
            Ok(radius) => radius,
            Err(message) => return error_response("brep.apply", INVALID_PARAMETER, message),
        };
        let all: Vec<usize> = (0..source.edges.len()).collect();
        if all.is_empty() {
            return error_response(
                "brep.apply",
                INVALID_PARAMETER,
                "输入 Brep 没有边，无法圆角",
            );
        }
        match fillet_edges(source, &all, radius) {
            Ok(brep) => {
                let mut value = self.finish_brep("brep.apply", "fillet", brep);
                annotate_edges(&mut value, all.len(), all.len(), None);
                value
            }
            Err(error) if error.code == "fillet.corner" => {
                // 角部混合未实现：任何闭合多面体的"全部边"都共享顶点，退化为
                // 贪心极大不相邻边集合，并在响应里如实标注。
                let subset = maximal_non_adjacent_edges(source);
                if subset.is_empty() {
                    return error_response(
                        "brep.apply",
                        OPERATION_FAILED,
                        format!(
                            "{}: {}（且没有可同时圆角的互不相邻边集）",
                            error.code, error.message
                        ),
                    );
                }
                match fillet_edges(source, &subset, radius) {
                    Ok(brep) => {
                        let mut value = self.finish_brep("brep.apply", "fillet", brep);
                        annotate_edges(
                            &mut value,
                            all.len(),
                            subset.len(),
                            Some(
                                "geom 的圆角只支持互不相邻的边；全部边需要角部混合（未实现），\
                                 本次只对极大不相邻边集倒圆角",
                            ),
                        );
                        value
                    }
                    Err(error) => adv_error("brep.apply", error),
                }
            }
            Err(error) => adv_error("brep.apply", error),
        }
    }

    fn apply_chamfer(&mut self, source: &Brep, object: &Map<String, Value>) -> Value {
        let distance = match positive_number(object, "distance") {
            Ok(distance) => distance,
            Err(message) => return error_response("brep.apply", INVALID_PARAMETER, message),
        };
        let all: Vec<usize> = (0..source.edges.len()).collect();
        if all.is_empty() {
            return error_response(
                "brep.apply",
                INVALID_PARAMETER,
                "输入 Brep 没有边，无法倒角",
            );
        }
        match chamfer_edges(source, &all, distance) {
            Ok(brep) => {
                let mut value = self.finish_brep("brep.apply", "chamfer", brep);
                annotate_edges(&mut value, all.len(), all.len(), None);
                value
            }
            Err(error) if error.code == "chamfer.corner" => {
                let subset = maximal_non_adjacent_edges(source);
                if subset.is_empty() {
                    return error_response(
                        "brep.apply",
                        OPERATION_FAILED,
                        format!(
                            "{}: {}（且没有可同时倒角的互不相邻边集）",
                            error.code, error.message
                        ),
                    );
                }
                match chamfer_edges(source, &subset, distance) {
                    Ok(brep) => {
                        let mut value = self.finish_brep("brep.apply", "chamfer", brep);
                        annotate_edges(
                            &mut value,
                            all.len(),
                            subset.len(),
                            Some(
                                "geom 的倒角只支持互不相邻的边；全部边需要角部混合（未实现），\
                                 本次只对极大不相邻边集倒角",
                            ),
                        );
                        value
                    }
                    Err(error) => adv_error("brep.apply", error),
                }
            }
            Err(error) => adv_error("brep.apply", error),
        }
    }

    fn apply_shell(&mut self, source: &Brep, object: &Map<String, Value>) -> Value {
        let thickness = match required_number(object, &["thickness"]) {
            Ok(thickness) => thickness,
            Err(message) => return error_response("brep.apply", INVALID_PARAMETER, message),
        };
        if !thickness.is_finite() || thickness == 0.0 {
            return error_response(
                "brep.apply",
                INVALID_PARAMETER,
                format!("thickness 必须是非零有限数，实际 {thickness}"),
            );
        }
        let open_faces = match optional_face_ids(object) {
            Ok(open_faces) => open_faces,
            Err(error) => return error_response("brep.apply", error.code, error.message),
        };
        match shell_solid(source, thickness, &open_faces) {
            Ok(brep) => self.finish_brep("brep.apply", "shell", brep),
            Err(error) => adv_error("brep.apply", error),
        }
    }

    fn apply_offset(&mut self, source: &Brep, object: &Map<String, Value>) -> Value {
        let distance = match required_number(object, &["distance"]) {
            Ok(distance) => distance,
            Err(message) => return error_response("brep.apply", INVALID_PARAMETER, message),
        };
        if !distance.is_finite() || distance == 0.0 {
            return error_response(
                "brep.apply",
                INVALID_PARAMETER,
                format!("distance 必须是有限非零数，实际 {distance}"),
            );
        }
        match offset_solid(source, distance) {
            Ok(brep) => self.finish_brep("brep.apply", "offset", brep),
            Err(error) => {
                let code = if is_parameter_code(error.code) {
                    INVALID_PARAMETER
                } else {
                    OPERATION_FAILED
                };
                error_response(
                    "brep.apply",
                    code,
                    format!("{}: {}", error.code, error.message),
                )
            }
        }
    }

    fn apply_thicken(&mut self, source: &Brep, object: &Map<String, Value>) -> Value {
        let thickness = match positive_number(object, "thickness") {
            Ok(thickness) => thickness,
            Err(message) => return error_response("brep.apply", INVALID_PARAMETER, message),
        };
        match thicken(source, thickness) {
            Ok(brep) => self.finish_brep("brep.apply", "thicken", brep),
            Err(error) => {
                let code = if is_parameter_code(error.code) {
                    INVALID_PARAMETER
                } else {
                    OPERATION_FAILED
                };
                error_response(
                    "brep.apply",
                    code,
                    format!("{}: {}", error.code, error.message),
                )
            }
        }
    }

    /* ───────────────────────── chain ───────────────────────── */

    fn brep_chain(&mut self, object: &Map<String, Value>) -> Value {
        let Some(steps) = object.get("steps").and_then(Value::as_array) else {
            return error_response(
                "brep.chain",
                INVALID_PARAMETER,
                "brep.chain 需要 steps 数组（GeoBrepChainStep 列表）",
            );
        };
        if steps.is_empty() {
            return error_response(
                "brep.chain",
                INVALID_PARAMETER,
                "brep.chain 的 steps 不能为空",
            );
        }
        let mut stack: Vec<Brep> = Vec::new();
        let mut last_kind = String::from("surface");
        for (index, step_value) in steps.iter().enumerate() {
            let Some(step) = step_value.as_object() else {
                return error_response(
                    "brep.chain",
                    INVALID_PARAMETER,
                    format!("steps[{index}] 必须是 JSON 对象"),
                );
            };
            let step_type =
                match required_string(step, &["type"], &format!("steps[{index}] 需要字符串 type"))
                {
                    Ok(step_type) => step_type,
                    Err(message) => {
                        return error_response("brep.chain", INVALID_PARAMETER, message)
                    }
                };
            let outcome = self.chain_step(index, &step_type, step, &mut stack);
            if let Err(error) = outcome {
                return error_response("brep.chain", error.code, error.message);
            }
            last_kind = step_type;
        }
        if stack.len() != 1 {
            return error_response(
                "brep.chain",
                INVALID_PARAMETER,
                format!(
                    "链执行完栈内应恰好剩 1 个结果，实际 {} 个；请用 sew.sourceCount 收口",
                    stack.len()
                ),
            );
        }
        if last_kind == "surface" {
            return error_response(
                "brep.chain",
                INVALID_PARAMETER,
                "链只含 surface 基步骤，没有 trim/sew/offset/shell/flip 编辑结果",
            );
        }
        let result = stack.pop().expect("栈内恰好一个结果");
        self.finish_brep("brep.chain", &last_kind, result)
    }

    fn chain_step(
        &self,
        index: usize,
        step_type: &str,
        step: &Map<String, Value>,
        stack: &mut Vec<Brep>,
    ) -> BrepResult<()> {
        match step_type {
            "surface" => {
                let Some(spec) = step.get("spec").and_then(Value::as_object) else {
                    return Err(BrepOpError::invalid(format!(
                        "steps[{index}]（surface）需要 spec 对象"
                    )));
                };
                let built = build_surface(spec)
                    .map_err(|error| BrepOpError::new(error.code, error.message))?;
                stack.push(built.brep);
                Ok(())
            }
            "brep" => {
                let Some(codec) = step.get("codec").and_then(Value::as_str) else {
                    return Err(BrepOpError::invalid(format!(
                        "steps[{index}]（brep）需要字符串字段 codec"
                    )));
                };
                // 先判 codec（与 `snapshot::restore` 同口径；空 codec 也是
                // `unsupported-codec`），再解码 payload。
                if codec != snapshot::CODEC {
                    return Err(BrepOpError::new(
                        UNSUPPORTED_CODEC,
                        format!(
                            "steps[{index}] 的 brep 底步骤 codec={codec:?}，\
                             当前 geom 后端只读 {:?}",
                            snapshot::CODEC
                        ),
                    ));
                }
                let Some(encoded) = step.get("dataBase64").and_then(Value::as_str) else {
                    return Err(BrepOpError::invalid(format!(
                        "steps[{index}]（brep）需要字符串字段 dataBase64"
                    )));
                };
                let bytes = base64::decode(encoded).map_err(|message| {
                    BrepOpError::new(
                        INVALID_PAYLOAD,
                        format!("steps[{index}] dataBase64 解码失败：{message}"),
                    )
                })?;
                let text = String::from_utf8(bytes).map_err(|error| {
                    BrepOpError::new(
                        INVALID_PAYLOAD,
                        format!("steps[{index}] dataBase64 解码结果不是 UTF-8：{error}"),
                    )
                })?;
                let brep = snapshot::restore(codec, &text).map_err(|error| {
                    BrepOpError::new(
                        error.code(),
                        format!("steps[{index}] brep 底步骤还原失败：{error}"),
                    )
                })?;
                stack.push(brep);
                Ok(())
            }
            "trim" => {
                let top = stack
                    .pop()
                    .ok_or_else(|| BrepOpError::invalid("trim 步骤前没有可用结果"))?;
                let cutters = parse_cutters(step)?;
                let keep_inside = parse_keep(step)?;
                let trimmed = trim_by_curves_apply(&top, &cutters, keep_inside)?;
                stack.push(trimmed);
                Ok(())
            }
            "sew" => {
                let count = match required_number(step, &["sourceCount", "source_count"]) {
                    Ok(count) => count,
                    Err(message) => return Err(BrepOpError::invalid(message)),
                };
                if count < 1.0 || count.fract() != 0.0 {
                    return Err(BrepOpError::invalid(format!(
                        "sew.sourceCount 必须是正整数，实际 {count}"
                    )));
                }
                let count = count as usize;
                if stack.len() < count {
                    return Err(BrepOpError::invalid(format!(
                        "sew.sourceCount={count} 超过当前栈深度 {}",
                        stack.len()
                    )));
                }
                let parts: Vec<Brep> = stack.split_off(stack.len() - count);
                let (sewn, _) = sew_apply(&parts, 1e-6)?;
                stack.push(sewn);
                Ok(())
            }
            "offset" => {
                let top = stack
                    .pop()
                    .ok_or_else(|| BrepOpError::invalid("offset 步骤前没有可用结果"))?;
                let distance = match required_number(step, &["distance"]) {
                    Ok(distance) => distance,
                    Err(message) => return Err(BrepOpError::invalid(message)),
                };
                let offset = offset_apply(&top, distance)?;
                stack.push(offset);
                Ok(())
            }
            "shell" => {
                let top = stack
                    .pop()
                    .ok_or_else(|| BrepOpError::invalid("shell 步骤前没有可用结果"))?;
                let thickness = match required_number(step, &["thickness"]) {
                    Ok(thickness) => thickness,
                    Err(message) => return Err(BrepOpError::invalid(message)),
                };
                if !thickness.is_finite() || thickness <= 0.0 {
                    return Err(BrepOpError::invalid(format!(
                        "chain shell 的 thickness 必须大于 0，实际 {thickness}"
                    )));
                }
                let shelled = thicken(&top, thickness).map_err(|error| {
                    let code = if is_parameter_code(error.code) {
                        INVALID_PARAMETER
                    } else {
                        OPERATION_FAILED
                    };
                    BrepOpError::new(code, format!("{}: {}", error.code, error.message))
                })?;
                stack.push(shelled);
                Ok(())
            }
            "flip" => {
                let mut top = stack
                    .pop()
                    .ok_or_else(|| BrepOpError::invalid("flip 步骤前没有可用结果"))?;
                flip_brep(&mut top);
                stack.push(top);
                Ok(())
            }
            other => Err(BrepOpError::unsupported(format!(
                "steps[{index}] 的链步骤类型 {other:?} 不受支持\
                 （支持 brep/surface/trim/sew/offset/shell/flip）"
            ))),
        }
    }

    /* ───────────────────────── tessellate / dispose ───────────────────────── */

    fn brep_tessellate(&self, object: &Map<String, Value>) -> Value {
        let id = match required_string(object, &["id"], "brep.tessellate 需要非空字符串 id")
        {
            Ok(id) => id,
            Err(message) => return error_response("brep.tessellate", INVALID_PARAMETER, message),
        };
        let Some(brep) = self.breps.get(&id) else {
            return error_response("brep.tessellate", BREP_NOT_FOUND, format!("{id} 不存在"));
        };
        let options = match mesh_options(object) {
            Ok(options) => options,
            Err(message) => return error_response("brep.tessellate", INVALID_PARAMETER, message),
        };
        let mesh = tessellate_faces(brep, options.mesh);
        let edges = match brep_edges_json(brep, options.chord) {
            Ok(edges) => edges,
            Err(message) => return error_response("brep.tessellate", OPERATION_FAILED, message),
        };
        let seam_count = seam_edge_count(brep);
        json!({
            "ok": true,
            "op": "brep.tessellate",
            "id": id,
            "positions": mesh.positions,
            "normals": mesh.normals,
            "indices": mesh.indices,
            "faceOfTriangle": mesh.face_of_triangle,
            "edges": edges,
            "faceCount": brep.faces.len(),
            "seamCount": seam_count,
        })
    }

    fn brep_dispose(&mut self, object: &Map<String, Value>) -> Value {
        let id = match required_string(object, &["id"], "brep.dispose 需要非空字符串 id") {
            Ok(id) => id,
            Err(message) => return error_response("brep.dispose", INVALID_PARAMETER, message),
        };
        let freed = self.breps.remove(&id).is_some();
        json!({ "ok": true, "op": "brep.dispose", "id": id, "freed": freed })
    }

    /* ───────────────────────── 结果 / 源解析 ───────────────────────── */

    /// 注册一个成功结果并构造 `GeoBrepResult` 口径的响应。
    fn finish_brep(&mut self, op: &str, kind: &str, brep: Brep) -> Value {
        if let Err(errors) = brep.validate() {
            return error_response(
                op,
                OPERATION_FAILED,
                format!("结果未通过拓扑校验，已放弃：{errors}"),
            );
        }
        let area = match surface_area(&brep) {
            Ok(area) => area,
            Err(error) => {
                return error_response(
                    op,
                    OPERATION_FAILED,
                    format!("面积计算失败：{}: {}", error.code, error.message),
                )
            }
        };
        let tolerance = measure_tolerance(&brep);
        // 体积只对闭合实体有意义；开放面/复合体省略 `volume`（与 bio 口径一致）。
        let volume = solid_volume(&brep, tolerance).ok().map(f64::abs);
        let bounds = brep_bounds(&brep);
        let counts = brep.counts();
        let id = self.next_brep_id();
        let mut value = json!({
            "ok": true,
            "op": op,
            "id": id,
            "kind": kind,
            "faceCount": counts.faces,
            "valid": true,
            "area": area,
            "bounds": bounds_json(&bounds),
        });
        if let Some(volume) = volume {
            value["volume"] = json!(volume);
        }
        self.breps.insert(id, brep);
        value
    }

    fn next_brep_id(&mut self) -> String {
        loop {
            self.brep_next += 1;
            let id = format!("brep-{}", self.brep_next);
            if !self.breps.contains_key(&id) {
                return id;
            }
        }
    }

    /// 解析编辑源：body → surface → face-shape（后两者为 bio "面/壳加厚"口径扩充）。
    fn resolve_edit_source(&self, id: &str) -> BrepResult<Brep> {
        if let Some(body) = self.bodies.get(id) {
            return Ok(body.clone());
        }
        if let Some(surface) = self.surfaces.get(id) {
            return Ok(surface.brep.clone());
        }
        if let Some(shape) = self.shapes.get(id) {
            return match &shape.face {
                Some(face) => Ok(face.clone()),
                None => Err(BrepOpError::invalid(
                    "线状 shape（vertex/edge/polyline）没有面，不能做 B-rep 编辑",
                )),
            };
        }
        let code = if id.starts_with("surface-") {
            SURFACE_NOT_FOUND
        } else if id.starts_with("shape-") {
            SHAPE_NOT_FOUND
        } else {
            BODY_NOT_FOUND
        };
        Err(BrepOpError::new(code, format!("{id} 不存在")))
    }
}

/// `brep.*` 用的边折线输出：对"参数域递减的圆弧/椭圆"做兜底。
///
/// geom-adv 的 fillet/shell 等会生成 `startAngle > endAngle` 的弧（顺时针过渡
/// 弧），它们没有 `edge.domain`，`geom_ops::edge_polyline` 会在
/// `geom_ops::curve_domain` 上拒绝（M4.0 限制）。这里在失败时补一个等价
/// `domain = [start, end]` 的临时副本再采样：`evaluate_any` 对任意角度都能
/// 求值，采样顺序沿弧方向，几何不丢。
fn brep_edges_json(brep: &Brep, chord: f64) -> Result<Vec<Value>, String> {
    let mut edges = Vec::with_capacity(brep.edges.len());
    for edge in 0..brep.edges.len() {
        let points = safe_edge_polyline(brep, edge, chord)?;
        if points.is_empty() {
            continue;
        }
        edges.push(json!({
            "points": points,
            "faceIds": edge_face_ids(brep, edge),
        }));
    }
    Ok(edges)
}

fn safe_edge_polyline(brep: &Brep, edge: usize, chord: f64) -> Result<Vec<Point3>, String> {
    match edge_polyline(brep, edge, chord) {
        Ok(points) => Ok(points),
        Err(error) if matches!(error.code, "curve.arc-domain" | "curve.ellipse-domain") => {
            let mut fixed = brep.clone();
            let Some(source) = fixed.edges.get(edge) else {
                return Err(format!("边 {edge} 越界"));
            };
            let Some(curve) = fixed.curves.get(source.curve).cloned() else {
                return Err(format!("边 {edge} 的曲线索引越界"));
            };
            let (start, end) = match &curve {
                Curve::Arc(arc) => (arc.start_angle, arc.end_angle),
                Curve::Ellipse(ellipse) => (ellipse.start_angle, ellipse.end_angle),
                _ => return Err(format!("{}: {}", error.code, error.message)),
            };
            fixed.edges[edge].domain = Some([start, end]);
            edge_polyline(&fixed, edge, chord)
                .map_err(|error| format!("{}: {}", error.code, error.message))
        }
        Err(error) => Err(format!("{}: {}", error.code, error.message)),
    }
}

/* ───────────────────────── 缝合 / 复合体 ───────────────────────── */

/// 缝合：先走 `sew_faces`（只接受水密结果）；若只是"开放"（边界无法两两配对），
/// 按 bio 注释退化为复合体（面都保留、拓扑自洽，但不焊接共享边）。
fn sew_apply(parts: &[Brep], tolerance: f64) -> BrepResult<(Brep, bool)> {
    match sew_faces(parts, tolerance) {
        Ok(brep) => Ok((brep, true)),
        Err(error) if error.code == "sew.not-closed" => {
            let compound = compound_breps(parts);
            if let Err(errors) = compound.validate() {
                return Err(BrepOpError::operation(format!(
                    "复合体未通过拓扑校验：{errors}"
                )));
            }
            Ok((compound, false))
        }
        Err(error) => Err(BrepOpError::operation(format!(
            "{}: {}",
            error.code, error.message
        ))),
    }
}

/// 把若干 Brep 拼成一个复合体：各表顺序拼接、索引整体平移；壳/闭合标志清空。
fn compound_breps(parts: &[Brep]) -> Brep {
    let mut out = Brep::default();
    let mut face_attributes = Vec::new();
    let mut curve_attributes = Vec::new();
    let mut tolerance = 1e-6_f64;
    for part in parts {
        let surface_base = out.surfaces.len();
        out.surfaces.extend(part.surfaces.iter().cloned());

        let curve_base = out.curves.len();
        out.curves.extend(part.curves.iter().cloned());
        for index in 0..part.curves.len() {
            curve_attributes.push(
                part.curve_attributes
                    .get(index)
                    .cloned()
                    .unwrap_or_default(),
            );
        }

        let vertex_base = out.vertices.len();
        out.vertices.extend(part.vertices.iter().cloned());

        let edge_base = out.edges.len();
        for edge in &part.edges {
            let mut edge = edge.clone();
            edge.curve += curve_base;
            edge.vertex_start = edge.vertex_start.map(|vertex| vertex + vertex_base);
            edge.vertex_end = edge.vertex_end.map(|vertex| vertex + vertex_base);
            out.edges.push(edge);
        }

        let trim_base = out.trims.len();
        for trim in &part.trims {
            let mut trim = trim.clone();
            trim.curve_2d = trim.curve_2d.map(|curve| curve + curve_base);
            trim.curve_3d = trim.curve_3d.map(|curve| curve + curve_base);
            trim.edge = trim.edge.map(|edge| edge + edge_base);
            out.trims.push(trim);
        }

        let loop_base = out.loops.len();
        for loop_ in &part.loops {
            let mut loop_ = loop_.clone();
            loop_.trims = loop_.trims.iter().map(|trim| trim + trim_base).collect();
            out.loops.push(loop_);
        }

        for (index, face) in part.faces.iter().enumerate() {
            let mut face = face.clone();
            face.surface += surface_base;
            face.loops = face.loops.iter().map(|loop_| loop_ + loop_base).collect();
            out.faces.push(face);
            face_attributes.push(part.face_attributes.get(index).cloned().unwrap_or_default());
        }
        tolerance = tolerance.max(part.tolerance);
    }
    out.face_attributes = face_attributes;
    out.curve_attributes = curve_attributes;
    out.tolerance = tolerance;
    out.flags.closed = false;
    out.flags.solid = false;
    out.flags.topology_complete = true;
    out.shells.clear();
    out
}

/* ───────────────────────── 平面修剪 ───────────────────────── */

fn trim_by_plane_apply(
    source: &Brep,
    origin: Point3,
    normal: Vec3,
    keep_positive: bool,
) -> BrepResult<Brep> {
    if is_closed_solid(source) {
        trim_solid_by_plane(source, origin, normal, keep_positive)
    } else {
        trim_open_face_by_plane(source, origin, normal, keep_positive)
    }
}

fn is_closed_solid(brep: &Brep) -> bool {
    !brep.faces.is_empty()
        && brep.flags.closed
        && brep.shells.iter().all(|shell| shell.closed)
        && geom_ops::naked_edges(brep).is_empty()
}

fn trim_solid_by_plane(
    source: &Brep,
    origin: Point3,
    normal: Vec3,
    keep_positive: bool,
) -> BrepResult<Brep> {
    let prism = halfspace_prism(source, origin, normal, keep_positive)?;
    let result = boolean_intersection(source, &prism)?;
    if result.faces.is_empty() {
        return Err(BrepOpError::operation(
            "平面把对象整块裁掉，结果为空（不返回 0 面积的成功结果）",
        ));
    }
    Ok(result)
}

/// 平面一侧的大棱柱（半空间盒）：横截面覆盖源的包围盒，纵向从平面出发覆盖源。
fn halfspace_prism(
    source: &Brep,
    origin: Point3,
    normal: Vec3,
    keep_positive: bool,
) -> BrepResult<Brep> {
    let bounds = brep_bounds(source);
    if bounds.is_empty() {
        return Err(BrepOpError::operation("输入 Brep 没有有限包围盒"));
    }
    let Some((u, v)) = plane_basis(normal) else {
        return Err(BrepOpError::invalid("plane.normal 不能是零向量"));
    };
    let scale = bounds.size().length().max(1.0);
    let diagonal = scale * 2.0 + 1.0;
    let center = Point3::new(
        (bounds.min.x + bounds.max.x) * 0.5,
        (bounds.min.y + bounds.max.y) * 0.5,
        (bounds.min.z + bounds.max.z) * 0.5,
    );
    // 把源包围盒中心投影到切割平面，让棱柱横截面覆盖源。
    let base = center - normal * (center - origin).dot(normal);
    let mut max_depth: f64 = 0.0;
    for corner in bounds_corners(&bounds) {
        max_depth = max_depth.max((corner - origin).dot(normal).abs());
    }
    let depth = max_depth + diagonal;
    let (p, q) = if keep_positive { (u, v) } else { (v, u) };
    let points = vec![
        base - p * diagonal - q * diagonal,
        base + p * diagonal - q * diagonal,
        base + p * diagonal + q * diagonal,
        base - p * diagonal + q * diagonal,
    ];
    let direction = if keep_positive { normal } else { -normal };
    planar_prism(&points, direction, depth)
}

fn bounds_corners(bounds: &geom_ops::Bounds) -> [Point3; 8] {
    [
        Point3::new(bounds.min.x, bounds.min.y, bounds.min.z),
        Point3::new(bounds.max.x, bounds.min.y, bounds.min.z),
        Point3::new(bounds.min.x, bounds.max.y, bounds.min.z),
        Point3::new(bounds.max.x, bounds.max.y, bounds.min.z),
        Point3::new(bounds.min.x, bounds.min.y, bounds.max.z),
        Point3::new(bounds.max.x, bounds.min.y, bounds.max.z),
        Point3::new(bounds.min.x, bounds.max.y, bounds.max.z),
        Point3::new(bounds.max.x, bounds.max.y, bounds.max.z),
    ]
}

fn trim_open_face_by_plane(
    source: &Brep,
    origin: Point3,
    normal: Vec3,
    keep_positive: bool,
) -> BrepResult<Brep> {
    if source.faces.len() != 1 {
        return Err(BrepOpError::operation(format!(
            "平面修剪开放曲面目前只支持单面 Brep（当前 {} 张面）",
            source.faces.len()
        )));
    }
    let face = &source.faces[0];
    let Some(Surface::Plane(plane)) = source.surfaces.get(face.surface) else {
        return Err(BrepOpError::operation(
            "平面修剪开放曲面目前只支持平面面；曲面-平面求交 geom 布尔只接受闭合实体",
        ));
    };
    let tolerance = plane_trim_tolerance(source);
    let points = face_boundary_points(source, 0);
    if points.is_empty() {
        return Err(BrepOpError::operation("输入面没有可用的边界点"));
    }
    let signs: Vec<f64> = points
        .iter()
        .map(|point| (*point - origin).dot(normal))
        .collect();
    let all_positive = signs.iter().all(|sign| *sign >= -tolerance);
    let all_negative = signs.iter().all(|sign| *sign <= tolerance);
    if all_positive || all_negative {
        let keep = if keep_positive {
            all_positive
        } else {
            all_negative
        };
        return if keep {
            Ok(source.clone())
        } else {
            Err(BrepOpError::operation(
                "平面把对象整块裁掉，结果为空（不返回 0 面积的成功结果）",
            ))
        };
    }
    let Some(face_normal) = plane.normal.normalized() else {
        return Err(BrepOpError::operation("输入面的平面法向退化"));
    };
    let cosine = face_normal.dot(normal).clamp(-1.0, 1.0);
    let denominator = 1.0 - cosine * cosine;
    if denominator <= 1e-15 {
        return Err(BrepOpError::operation(
            "切割平面与面的支撑平面平行/共面，无法形成一条切割线",
        ));
    }
    let c1 = plane.origin.to_vec3().dot(face_normal);
    let c2 = origin.to_vec3().dot(normal);
    let a = (c1 - cosine * c2) / denominator;
    let b = (c2 - cosine * c1) / denominator;
    let anchor = Point3::ORIGIN + face_normal * a + normal * b;
    let direction = face_normal.cross(normal);
    let extent = plane_trim_scale(source) * 2.0 + 1.0;
    let curve = Curve::Line(LineCurve {
        reversed: false,
        start: anchor - direction * extent,
        end: anchor + direction * extent,
    });
    for side in [geom_ops::TrimSide::Left, geom_ops::TrimSide::Right] {
        let options = geom_ops::TrimOptions {
            side,
            tolerance,
            chord_tolerance: tolerance,
        };
        let Ok(candidate) = trim_face(
            source,
            0,
            &geom_ops::TrimCurve::Curve3d(curve.clone()),
            &options,
        ) else {
            continue;
        };
        if face_on_keep_side(&candidate, origin, normal, keep_positive, tolerance) {
            return Ok(candidate);
        }
    }
    Err(BrepOpError::operation(
        "平面修剪没能得到指定一侧的有效面（切割线可能未穿过面或结果退化）",
    ))
}

fn face_on_keep_side(
    brep: &Brep,
    origin: Point3,
    normal: Vec3,
    keep_positive: bool,
    tolerance: f64,
) -> bool {
    let points = face_boundary_points(brep, 0);
    if points.is_empty() {
        return false;
    }
    let signs: Vec<f64> = points
        .iter()
        .map(|point| (*point - origin).dot(normal))
        .collect();
    if keep_positive {
        signs.iter().all(|sign| *sign >= -tolerance)
    } else {
        signs.iter().all(|sign| *sign <= tolerance)
    }
}

/* ───────────────────────── 按曲线修剪 ───────────────────────── */

fn trim_by_curves_apply(
    source: &Brep,
    cutters: &[Vec<Point3>],
    keep_inside: bool,
) -> BrepResult<Brep> {
    let mut current = source.clone();
    for (index, cutter) in cutters.iter().enumerate() {
        if is_closed_solid(&current) {
            let prism = cutter_prism(&current, cutter).map_err(|error| {
                BrepOpError::new(error.code, format!("cutters[{index}]：{}", error.message))
            })?;
            current = if keep_inside {
                boolean_intersection(&current, &prism)?
            } else {
                boolean_difference(&current, &prism)?
            };
        } else {
            current = trim_open_face_by_curve(&current, cutter, keep_inside)?;
        }
        if current.faces.is_empty() {
            return Err(BrepOpError::operation(
                "修剪把对象整块裁掉，结果为空（不返回 0 面积的成功结果）",
            ));
        }
    }
    Ok(current)
}

fn trim_open_face_by_curve(
    source: &Brep,
    cutter: &[Point3],
    keep_inside: bool,
) -> BrepResult<Brep> {
    if source.faces.len() != 1 {
        return Err(BrepOpError::operation(format!(
            "按曲线修剪开放曲面目前只支持单面 Brep（当前 {} 张面）",
            source.faces.len()
        )));
    }
    let tolerance = plane_trim_tolerance(source);
    let curve = closed_polygon_curve(cutter)?;
    let side = if keep_inside {
        geom_ops::TrimSide::Left
    } else {
        geom_ops::TrimSide::Right
    };
    let options = geom_ops::TrimOptions {
        side,
        tolerance,
        chord_tolerance: tolerance,
    };
    trim_face(source, 0, &geom_ops::TrimCurve::Curve3d(curve), &options).map_err(ops_error)
}

/// 闭合多边形沿法向向两侧拉成棱柱（穿过源对象）。
fn cutter_prism(source: &Brep, cutter: &[Point3]) -> BrepResult<Brep> {
    let normal = polygon_normal(cutter)
        .ok_or_else(|| BrepOpError::invalid("cutters 的点共线，围不出有面积的多边形"))?;
    let scale = point_scale(cutter);
    let tolerance = (scale * 1e-9).max(1e-12);
    let origin = cutter[0];
    for point in cutter {
        if (*point - origin).dot(normal).abs() > tolerance {
            return Err(BrepOpError::invalid(
                "cutters 必须闭合且共面（非共面边界拒绝猜测投影方向）",
            ));
        }
    }
    let bounds = brep_bounds(source);
    if bounds.is_empty() {
        return Err(BrepOpError::operation("输入 Brep 没有有限包围盒"));
    }
    let source_scale = bounds.size().length().max(1.0);
    let mut max_depth: f64 = 0.0;
    for corner in bounds_corners(&bounds) {
        max_depth = max_depth.max((corner - origin).dot(normal).abs());
    }
    let depth = max_depth + source_scale * 2.0 + 1.0;
    let shifted: Vec<Point3> = cutter.iter().map(|point| *point - normal * depth).collect();
    planar_prism(&shifted, normal, depth * 2.0)
}

/// 由闭合多边形沿 `direction` 拉伸 `depth` 的**平面**棱柱（全平面面片）。
///
/// 用 `PlanarSolid`（而不是 `extrude_solid`）是为了让布尔走精确平面路径：
/// `extrude_solid` 的侧面是 `Surface::Extrusion`，会强制 `boolean_curved`，
/// 与平面半空间/棱柱相交时容易退化成非流形。
fn planar_prism(points: &[Point3], direction: Vec3, depth: f64) -> BrepResult<Brep> {
    if !(depth.is_finite() && depth > 0.0) {
        return Err(BrepOpError::operation(format!(
            "棱柱拉伸深度必须为正数，实际 {depth}"
        )));
    }
    let Some(direction) = direction.normalized() else {
        return Err(BrepOpError::invalid("棱柱拉伸方向不能是零向量"));
    };
    let mut ring = points.to_vec();
    let normal = polygon_normal(&ring)
        .ok_or_else(|| BrepOpError::invalid("多边形点共线，围不出有面积的面"))?;
    // 规整为绕 `direction` 逆时针，保证各侧面外法向一致。
    if normal.dot(direction) < 0.0 {
        ring.reverse();
    }
    let vec = direction * depth;
    let base: Vec<Point3> = ring.clone();
    let top: Vec<Point3> = ring.iter().map(|point| *point + vec).collect();
    let mut faces = Vec::with_capacity(ring.len() + 2);
    let (bottom_axis, _) =
        plane_basis(-direction).ok_or_else(|| BrepOpError::invalid("棱柱底面的平面基退化"))?;
    faces.push(
        PlanarFace::new(
            PlaneSurface {
                origin: base[0],
                normal: -direction,
                x_axis: bottom_axis,
            },
            base.clone(),
        )
        .map_err(adv_ops_error)?,
    );
    let (top_axis, _) =
        plane_basis(direction).ok_or_else(|| BrepOpError::invalid("棱柱顶面的平面基退化"))?;
    faces.push(
        PlanarFace::new(
            PlaneSurface {
                origin: top[0],
                normal: direction,
                x_axis: top_axis,
            },
            top.clone(),
        )
        .map_err(adv_ops_error)?,
    );
    for index in 0..ring.len() {
        let next = (index + 1) % ring.len();
        let a = base[index];
        let b = base[next];
        let side = vec![a, b, b + vec, a + vec];
        let Some(outward) = (b - a).cross(direction).normalized() else {
            return Err(BrepOpError::invalid("多边形存在零长边，无法生成棱柱侧面"));
        };
        let (side_axis, _) =
            plane_basis(outward).ok_or_else(|| BrepOpError::invalid("棱柱侧面的平面基退化"))?;
        faces.push(
            PlanarFace::new(
                PlaneSurface {
                    origin: a,
                    normal: outward,
                    x_axis: side_axis,
                },
                side,
            )
            .map_err(adv_ops_error)?,
        );
    }
    let solid = PlanarSolid::new(faces).map_err(adv_ops_error)?;
    solid.to_brep().map_err(adv_ops_error)
}

/* ───────────────────────── 链内 offset / flip ───────────────────────── */

fn offset_apply(source: &Brep, distance: f64) -> BrepResult<Brep> {
    if !distance.is_finite() || distance == 0.0 {
        return Err(BrepOpError::invalid(format!(
            "链内 offset 的 distance 必须是有限非零数，实际 {distance}"
        )));
    }
    if is_closed_solid(source) {
        return offset_solid(source, distance).map_err(|error| {
            let code = if is_parameter_code(error.code) {
                INVALID_PARAMETER
            } else {
                OPERATION_FAILED
            };
            BrepOpError::new(code, format!("{}: {}", error.code, error.message))
        });
    }
    if source.faces.len() != 1 {
        return Err(BrepOpError::operation(format!(
            "链内 offset 的开放输入只支持单面 Brep（当前 {} 张面）",
            source.faces.len()
        )));
    }
    let Some(surface) = source.surfaces.get(source.faces[0].surface).cloned() else {
        return Err(BrepOpError::operation("面的曲面索引越界"));
    };
    // 平面面的"沿法向偏移"就是精确平移：用平移可**保留原面裁剪边界**，
    // 而 `offset_surface` 只吃未修剪曲面，会丢掉 trim。
    if let Surface::Plane(plane) = &surface {
        let Some(normal) = plane.normal.normalized() else {
            return Err(BrepOpError::operation("平面法向退化，无法偏移"));
        };
        return geom_ops::transform_solid(source, &Transform::from_translation(normal * distance))
            .map_err(ops_error);
    }
    offset_surface_default(&surface, distance).map_err(ops_error)
}

fn flip_brep(brep: &mut Brep) {
    // 等价于 OCCT `TopoDS_Shape::Reverse`：只翻转面朝向（曲面参数化与坐标不动）。
    for face in &mut brep.faces {
        face.reversed = !face.reversed;
    }
}

/* ───────────────────────── 布尔 ───────────────────────── */

fn boolean_intersection(first: &Brep, second: &Brep) -> BrepResult<Brep> {
    run_boolean(first, second, BooleanOp::Intersection)
}

fn boolean_difference(first: &Brep, second: &Brep) -> BrepResult<Brep> {
    run_boolean(first, second, BooleanOp::Difference)
}

fn run_boolean(first: &Brep, second: &Brep, operation: BooleanOp) -> BrepResult<Brep> {
    if all_planar(first) && all_planar(second) {
        let first_solid = PlanarSolid::from_brep(first).map_err(adv_ops_error)?;
        let second_solid = PlanarSolid::from_brep(second).map_err(adv_ops_error)?;
        boolean(
            &first_solid,
            &second_solid,
            operation,
            &BooleanOptions::default(),
        )
        .map(|result| result.brep)
        .map_err(adv_ops_error)
    } else {
        boolean_curved(first, second, operation, &CurvedBooleanOptions::default())
            .map(|result| result.brep)
            .map_err(adv_ops_error)
    }
}

/* ───────────────────────── 参数解析 ───────────────────────── */

fn parse_cutters(object: &Map<String, Value>) -> BrepResult<Vec<Vec<Point3>>> {
    let Some(value) = object.get("cutters") else {
        return Err(BrepOpError::invalid("缺少参数 cutters"));
    };
    let Some(items) = value.as_array() else {
        return Err(BrepOpError::invalid(
            "cutters 必须是 [{points:[[x,y,z],...]}, ...] 数组",
        ));
    };
    if items.is_empty() {
        return Err(BrepOpError::invalid("cutters 不能为空"));
    }
    let mut cutters = Vec::with_capacity(items.len());
    for (index, item) in items.iter().enumerate() {
        let Some(cutter) = item.as_object() else {
            return Err(BrepOpError::invalid(format!(
                "cutters[{index}] 必须是 {{points}} 对象"
            )));
        };
        let Some(points_value) = cutter.get("points") else {
            return Err(BrepOpError::invalid(format!(
                "cutters[{index}] 缺少 points 点列"
            )));
        };
        cutters.push(normalize_closed_polygon(points_value, index)?);
    }
    Ok(cutters)
}

fn normalize_closed_polygon(value: &Value, index: usize) -> BrepResult<Vec<Point3>> {
    let Some(items) = value.as_array() else {
        return Err(BrepOpError::invalid(format!(
            "cutters[{index}].points 必须是点列（数组的数组）"
        )));
    };
    let mut points = Vec::with_capacity(items.len());
    for (position, item) in items.iter().enumerate() {
        let vector = super::array3_from(item, &format!("cutters[{index}].points[{position}]"))
            .map_err(BrepOpError::invalid)?;
        points.push(Point3::from_array(vector.to_array()));
    }
    let scale = point_scale(&points).max(1.0);
    let tolerance = scale * 1e-12;
    if points.len() >= 2 && points[0].distance_to(points[points.len() - 1]) <= tolerance {
        points.pop();
    }
    if points.len() < 3 {
        return Err(BrepOpError::invalid(format!(
            "cutters[{index}].points 至少需要 3 个点（当前 {} 个）",
            points.len()
        )));
    }
    if polygon_normal(&points).is_none() {
        return Err(BrepOpError::invalid(format!(
            "cutters[{index}].points 共线，围不出有面积的多边形"
        )));
    }
    Ok(points)
}

fn parse_keep(object: &Map<String, Value>) -> BrepResult<bool> {
    let keep = required_string(object, &["keep"], "需要 keep（inside|outside）")
        .map_err(BrepOpError::invalid)?;
    match keep.as_str() {
        "inside" => Ok(true),
        "outside" => Ok(false),
        other => Err(BrepOpError::invalid(format!(
            "keep 必须是 inside|outside，实际 {other:?}"
        ))),
    }
}

fn optional_face_ids(object: &Map<String, Value>) -> BrepResult<Vec<usize>> {
    let Some(value) = field(object, &["faceIds", "face_ids"]) else {
        return Ok(Vec::new());
    };
    let Some(items) = value.as_array() else {
        return Err(BrepOpError::invalid("faceIds 必须是整数数组"));
    };
    let mut faces = Vec::with_capacity(items.len());
    for (index, item) in items.iter().enumerate() {
        let Some(number) = item.as_u64() else {
            return Err(BrepOpError::invalid(format!(
                "faceIds[{index}] 必须是非负整数"
            )));
        };
        faces.push(number as usize);
    }
    Ok(faces)
}

fn positive_number(object: &Map<String, Value>, name: &str) -> Result<f64, String> {
    let value = required_number(object, &[name])?;
    if !value.is_finite() || value <= 0.0 {
        return Err(format!("{name} 必须是有限正数，实际 {value}"));
    }
    Ok(value)
}

/* ───────────────────────── 几何小工具 ───────────────────────── */

fn closed_polygon_curve(points: &[Point3]) -> BrepResult<Curve> {
    if points.len() < 3 {
        return Err(BrepOpError::invalid("闭合多边形至少需要 3 个点"));
    }
    let scale = point_scale(points).max(1.0);
    if points[0].distance_to(points[points.len() - 1]) <= scale * 1e-12 {
        return Err(BrepOpError::invalid(
            "闭合多边形不需要重复首点；内核会自动补闭合段",
        ));
    }
    if polygon_normal(points).is_none() {
        return Err(BrepOpError::invalid("多边形点共线，围不出有面积的面"));
    }
    Ok(Curve::Polyline(PolylineCurve {
        reversed: false,
        points: points.to_vec(),
        closed: true,
    }))
}

fn polygon_normal(points: &[Point3]) -> Option<Vec3> {
    let origin = points.first()?;
    for index in 1..points.len() {
        let first = points[index] - *origin;
        if first.length() <= 0.0 {
            continue;
        }
        for other in points.iter().skip(index + 1) {
            if let Some(normal) = first.cross(*other - *origin).normalized() {
                return Some(normal);
            }
        }
    }
    None
}

fn point_scale(points: &[Point3]) -> f64 {
    let mut scale = 0.0_f64;
    for point in points {
        scale = scale.max(point.x.abs());
        scale = scale.max(point.y.abs());
        scale = scale.max(point.z.abs());
    }
    scale
}

fn plane_trim_scale(brep: &Brep) -> f64 {
    let bounds = brep_bounds(brep);
    if bounds.is_empty() {
        1.0
    } else {
        bounds.size().length().max(1.0)
    }
}

fn plane_trim_tolerance(brep: &Brep) -> f64 {
    (plane_trim_scale(brep) * 1e-9).max(1e-12)
}

/// 某张面**当前环**引用的边界点（不取 brep 全部顶点：trim/untrim 会保留
/// 被裁掉的旧顶点，全部顶点不能代表当前区域）。
fn face_boundary_points(brep: &Brep, face_index: usize) -> Vec<Point3> {
    let mut points = Vec::new();
    let Some(face) = brep.faces.get(face_index) else {
        return points;
    };
    for loop_index in &face.loops {
        let Some(loop_) = brep.loops.get(*loop_index) else {
            continue;
        };
        for trim_index in &loop_.trims {
            let Some(trim) = brep.trims.get(*trim_index) else {
                continue;
            };
            if let Some(edge_index) = trim.edge {
                if let Some(edge) = brep.edges.get(edge_index) {
                    if let Some(vertex) = edge.vertex_start {
                        if let Some(vertex) = brep.vertices.get(vertex) {
                            points.push(vertex.point);
                        }
                    }
                    if let Some(vertex) = edge.vertex_end {
                        if let Some(vertex) = brep.vertices.get(vertex) {
                            points.push(vertex.point);
                        }
                    }
                }
            } else if let Some(curve_index) = trim.curve_3d {
                if let Some(curve) = brep.curves.get(curve_index) {
                    push_curve_endpoints(curve, &mut points);
                }
            }
        }
    }
    points
}

fn push_curve_endpoints(curve: &Curve, points: &mut Vec<Point3>) {
    match curve {
        Curve::Line(line) => {
            points.push(line.start);
            points.push(line.end);
        }
        Curve::Polyline(polyline) => points.extend(polyline.points.iter().copied()),
        _ => {}
    }
}

fn maximal_non_adjacent_edges(brep: &Brep) -> Vec<usize> {
    let mut used = vec![false; brep.vertices.len()];
    let mut chosen = Vec::new();
    for (index, edge) in brep.edges.iter().enumerate() {
        let (Some(start), Some(end)) = (edge.vertex_start, edge.vertex_end) else {
            continue;
        };
        if start == end || start >= used.len() || end >= used.len() {
            continue;
        }
        if used[start] || used[end] {
            continue;
        }
        used[start] = true;
        used[end] = true;
        chosen.push(index);
    }
    chosen
}

fn annotate_edges(value: &mut Value, requested: usize, filleted: usize, note: Option<&str>) {
    if value.get("ok") != Some(&Value::Bool(true)) {
        return;
    }
    value["requestedEdges"] = json!(requested);
    value["filletedEdges"] = json!(filleted);
    if let Some(note) = note {
        value["note"] = json!(note);
    }
}

/* ───────────────────────── 错误映射 ───────────────────────── */

fn is_parameter_code(code: &str) -> bool {
    matches!(
        code,
        "fillet.radius"
            | "fillet.empty-edges"
            | "fillet.duplicate-edge"
            | "fillet.edge-index"
            | "fillet.reflex"
            | "chamfer.distance"
            | "chamfer.empty-edges"
            | "chamfer.duplicate-edge"
            | "chamfer.edge-index"
            | "shell.thickness"
            | "shell.open-face"
            | "thicken.thickness"
            | "offset.distance"
            | "section.normal"
            | "section.origin"
    )
}

fn adv_error(op: &str, error: AdvError) -> Value {
    let code = if is_parameter_code(error.code) {
        INVALID_PARAMETER
    } else {
        OPERATION_FAILED
    };
    error_response(op, code, format!("{}: {}", error.code, error.message))
}

fn ops_error(error: geom_ops::OpsError) -> BrepOpError {
    BrepOpError::operation(format!("{}: {}", error.code, error.message))
}

fn adv_ops_error(error: AdvError) -> BrepOpError {
    BrepOpError::operation(format!("{}: {}", error.code, error.message))
}
