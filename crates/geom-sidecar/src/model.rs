//! `geom-sidecar --model`：长驻建模会话（NDJSON 逐行请求/响应）。
//!
//! 进程在内存里维护 `id → Brep` 的会话表；stdin 每行一条 JSON 请求，stdout
//! 每行一条 JSON 响应（**stderr 只放诊断日志**，不污染 stdout）。一行坏请求
//! 只回一条错误响应，绝不终止进程（除非收到 `close` 或 stdin EOF）。
//!
//! 支持的 op：
//! - 实体：`status` / `create` / `boolean` / `transform` / `tessellate` /
//!   `query` / `dispose` / `close` / `body.raycast`；
//! - 曲线：`curve.*`（16 个 op，会话表 `curve-N`，见 `crate::curve_ops`）；
//! - 曲面：`surface.create` / `surface.tessellate` / `surface.dispose`；
//! - 形状：`shape.create` / `shape.update` / `shape.tessellate` / `shape.dispose`，
//!   以及 `shape.raycast`（协议 §9）；
//! - BREP 快照（协议 §10）：`brep.capture` / `brep.capture_faces` /
//!   `brep.restore`，还原结果进独立的 `brep-N` 表（与 `body-N` 并列）；
//!   `brep.capture` 的源按 id 前缀解析 `body-N` / `brep-N` / `surface-N`
//!   （`surface-N` 存的是单面 Brep，快照 `faceCount` 恒为 1），
//!   `brep.capture_faces` 接受 `body-N` 与 `brep-N`；
//! - B-rep 编辑（协议 §11）：`brep.sew` / `brep.trim` / `brep.trim_by_curves` /
//!   `brep.apply` / `brep.chain` / `brep.tessellate` / `brep.dispose`
//!   （实现见 [`brep_ops`]），`status` 报 `breps` 计数。
//! - 求交产品化（协议 §12，实现见 [`intersect_ops`]）：`brep.section_curves`
//!   （P1 两实体表面-表面交线，`curves[]` + `warnings[]`）与 `brep.section`
//!   （同一结果装配成**边-only Brep**，注册为 `brep-N`；`area` / `faceCount`
//!   恒 0，`valid` 由 `Brep::validate` 实测）；曲线自交 `curve.self_intersect`
//!   （P5，`points[]` + `curves:[]` + `warnings[]`）在 `curve.*` 分派表里。
//!
//! 射线 op 按 id 缓存 [`geom_ops::RaycastScene`]，在实体 `create` / `boolean` /
//! `transform` / `dispose` 与形状 `shape.create` / `shape.update` /
//! `shape.dispose` 时失效；缓存只影响查询成本，不改变结果语义。实现见
//! [`raycast_ops`]。
//!
//! 快照 op 的错误码：`unsupported-codec`（codec 不是本后端能读的
//! `geom-brep@1`）/ `invalid-payload`（payload 损坏或反序列化后校验失败）/
//! `body-not-found` / `brep-not-found` / `surface-not-found` / `invalid-parameter`
//! （不存在的 id 按前缀回对应命名空间的 `*-not-found`，其余 id 回
//! `body-not-found`）。
//!
//! 错误码稳定为 `body-not-found` / `curve-not-found` / `surface-not-found` /
//! `shape-not-found` / `brep-not-found` / `invalid-parameter` / `operation-failed` /
//! `unsupported-kind` / `unsupported-codec` / `invalid-payload`。
//!
//! 协议细节（与任务书一致，另做两点向后兼容）：
//! - 布尔 op 名就是 `union` / `intersection` / `difference`；
//!   任务书示例把请求 op 与布尔 op 都写成 `"op"`（JSON 重复键），因此这里
//!   同时接受 `{"op":"union",...}` 与 `{"op":"boolean","booleanOp":"union",...}`；
//! - `dispose` 对不存在的 id 幂等：`ok:true` + `freed:false`。
//!
//! `transform` 的语义：`translate` / `rotate` / `scale` 可单独或组合使用，组合
//! 顺序是「先 scale，再 rotate，最后 translate」；`rotate` 的轴过**世界原点**，
//! `scale` 也以世界原点为中心（与任务书示例一致）。

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::process::ExitCode;

use geom_adv::{
    boolean, boolean_curved, BooleanOp, BooleanOptions, CurvedBooleanOptions, PlanarSolid,
};
use geom_core::brep::Brep;
use geom_core::math::{Point3, Transform, Vec3};
use geom_core::surface::Surface;
use geom_mesh::TessellationOptions;
use geom_ops::snapshot::{self, BrepSnapshot};
use geom_ops::{
    box_solid, brep_bounds, cone_solid, cylinder_solid, solid_area, solid_centroid, solid_volume,
    torus_solid, transform_solid,
};
use serde_json::{json, Map, Value};

pub(crate) const BODY_NOT_FOUND: &str = "body-not-found";
pub(crate) const SURFACE_NOT_FOUND: &str = "surface-not-found";
pub(crate) const SHAPE_NOT_FOUND: &str = "shape-not-found";
pub(crate) const BREP_NOT_FOUND: &str = "brep-not-found";
pub(crate) const INVALID_PARAMETER: &str = "invalid-parameter";
pub(crate) const OPERATION_FAILED: &str = "operation-failed";
pub(crate) const UNSUPPORTED_KIND: &str = "unsupported-kind";
pub(crate) const UNSUPPORTED_CODEC: &str = "unsupported-codec";
pub(crate) const INVALID_PAYLOAD: &str = "invalid-payload";

type ParamResult<T> = Result<T, String>;

pub(crate) mod brep_ops;
pub(crate) mod intersect_ops;
pub(crate) mod raycast_ops;
pub(crate) mod surface_shape;

use crate::frame::{read_frame, write_frame, FramePayload, TessellateOutput};
use raycast_ops::RaycastCache;
use surface_shape::{ShapeEntry, SurfaceEntry};

/// 统一句柄对象槽位（ADR-0001 §4：Body / Brep / Surface / Shape 单表存储）。
pub(crate) enum GeometryObject {
    Body(Brep),
    Brep(Brep),
    Surface(SurfaceEntry),
    Shape(ShapeEntry),
}

/// 建模会话：统一几何对象句柄表 + 曲线子表 + 射线场景缓存。
#[derive(Default)]
pub(crate) struct Session {
    pub(crate) objects: HashMap<String, GeometryObject>,
    /// 射线场景缓存（协议 §9）：按 body/shape id 复用 `RaycastScene`。
    raycasts: RaycastCache,
    curves: crate::curve_ops::CurveTable,
    meshes: crate::mesh_ops::MeshTable,
    /// `surface-N` / `shape-N` / `brep-N` 的单调递增计数器（dispose 后不回收 id）。
    surface_next: u64,
    shape_next: u64,
    brep_next: u64,
}

impl Session {
    pub(crate) fn insert_object(&mut self, id: String, object: GeometryObject) {
        self.objects.insert(id, object);
    }

    pub(crate) fn body(&self, id: &str) -> Option<&Brep> {
        match self.objects.get(id) {
            Some(GeometryObject::Body(brep)) => Some(brep),
            _ => None,
        }
    }

    #[cfg(test)]
    pub(crate) fn body_mut(&mut self, id: &str) -> Option<&mut Brep> {
        match self.objects.get_mut(id) {
            Some(GeometryObject::Body(brep)) => Some(brep),
            _ => None,
        }
    }

    pub(crate) fn brep(&self, id: &str) -> Option<&Brep> {
        match self.objects.get(id) {
            Some(GeometryObject::Brep(brep)) => Some(brep),
            _ => None,
        }
    }

    pub(crate) fn surface(&self, id: &str) -> Option<&SurfaceEntry> {
        match self.objects.get(id) {
            Some(GeometryObject::Surface(entry)) => Some(entry),
            _ => None,
        }
    }

    pub(crate) fn shape(&self, id: &str) -> Option<&ShapeEntry> {
        match self.objects.get(id) {
            Some(GeometryObject::Shape(entry)) => Some(entry),
            _ => None,
        }
    }

    fn count_by_kind(&self) -> (usize, usize, usize, usize) {
        let mut bodies = 0;
        let mut breps = 0;
        let mut surfaces = 0;
        let mut shapes = 0;
        for item in self.objects.values() {
            match item {
                GeometryObject::Body(_) => bodies += 1,
                GeometryObject::Brep(_) => breps += 1,
                GeometryObject::Surface(_) => surfaces += 1,
                GeometryObject::Shape(_) => shapes += 1,
            }
        }
        (bodies, surfaces, shapes, breps)
    }
}

/// `--model` 模式入口：支持 NDJSON（默认）或 `BIOF` 二进制帧（`--frame`）。
pub(crate) fn run(input: Option<&Path>, frame_mode: bool) -> ExitCode {
    let reader: Box<dyn Read> = match input {
        Some(path) => match File::open(path) {
            Ok(file) => Box::new(file),
            Err(error) => {
                eprintln!(
                    "[geom-sidecar --model] 无法打开输入 {}：{error}",
                    path.display()
                );
                return ExitCode::from(2);
            }
        },
        None => Box::new(io::stdin()),
    };
    let stdout = io::stdout();
    let mut out = BufWriter::new(stdout.lock());
    let mut session = Session::default();
    if frame_mode {
        return run_framed(reader, &mut out, &mut session);
    }
    let mut reader = BufReader::new(reader);
    let mut line = Vec::new();
    let mut line_number: u64 = 0;
    loop {
        line.clear();
        match reader.read_until(b'\n', &mut line) {
            Ok(0) => break,
            Ok(_) => {}
            Err(error) => {
                eprintln!("[geom-sidecar --model] 读取 stdin 失败：{error}");
                return ExitCode::from(2);
            }
        }
        line_number += 1;
        // 非法 UTF-8 按「坏 JSON 行」处理（继续服务），而不是像默认模式那样
        // 直接以 IO 错误退出：长驻进程不能因为一行坏字节死掉。
        let text = String::from_utf8_lossy(&line);
        let trimmed = text.trim();
        if trimmed.is_empty() {
            continue;
        }
        let response = match serde_json::from_str::<Value>(trimmed) {
            Ok(value) => session.handle(&value),
            Err(error) => error_response(
                "",
                INVALID_PARAMETER,
                format!("第 {line_number} 行不是合法 JSON：{error}"),
            ),
        };
        let closing = response.get("ok") == Some(&Value::Bool(true))
            && response.get("op").and_then(Value::as_str) == Some("close");
        if let Err(error) = write_response(&mut out, &response) {
            eprintln!("[geom-sidecar --model] 写 stdout 失败：{error}");
            return ExitCode::from(2);
        }
        if closing {
            return ExitCode::SUCCESS;
        }
    }
    ExitCode::SUCCESS
}

fn run_framed(reader: Box<dyn Read>, out: &mut impl Write, session: &mut Session) -> ExitCode {
    let mut reader = BufReader::new(reader);
    let mut frame_index: u64 = 0;
    loop {
        let (meta_bytes, _bin) = match read_frame(&mut reader) {
            Ok(Some(frame)) => frame,
            Ok(None) => break,
            Err(error) => {
                let err =
                    error_response("", INVALID_PARAMETER, format!("二进制帧读取失败：{error}"));
                let _ = write_frame(out, &err, &[]);
                eprintln!("[geom-sidecar --model --frame] 读帧失败：{error}");
                return ExitCode::from(2);
            }
        };
        frame_index += 1;
        let payload = match serde_json::from_slice::<Value>(&meta_bytes) {
            Ok(value) => session.handle_frame(&value),
            Err(error) => FramePayload::json(error_response(
                "",
                INVALID_PARAMETER,
                format!("第 {frame_index} 帧元数据不是合法 JSON：{error}"),
            )),
        };
        let closing = payload.meta.get("ok") == Some(&Value::Bool(true))
            && payload.meta.get("op").and_then(Value::as_str) == Some("close");
        if let Err(error) = write_frame(out, &payload.meta, &payload.bin) {
            eprintln!("[geom-sidecar --model --frame] 写 stdout 失败：{error}");
            return ExitCode::from(2);
        }
        if closing {
            return ExitCode::SUCCESS;
        }
    }
    ExitCode::SUCCESS
}

fn write_response(out: &mut impl Write, response: &Value) -> io::Result<()> {
    serde_json::to_writer(&mut *out, response).map_err(io::Error::other)?;
    out.write_all(b"\n")?;
    out.flush()
}

pub(crate) fn error_response(op: &str, code: &str, message: impl Into<String>) -> Value {
    json!({
        "ok": false,
        "op": op,
        "code": code,
        "message": message.into(),
    })
}

/// 把 P0 统一出口的交线类型摊平成协议 §12 的 `curves[]` 元素：
/// `points` / `closed` / `approximate` / `analytic` / `provenance:[a,b]|null`。
///
/// `brep.section_curves` 与 `curve.self_intersect`（`curves` 恒为空）共用，
/// 保证两处的曲线字段字面一致。
pub(crate) fn intersection_curve_json(
    curve: &geom_nurbs::intersect_types::IntersectionCurve,
) -> Value {
    json!({
        "points": curve.points.iter().map(|point| point.to_array()).collect::<Vec<[f64; 3]>>(),
        "closed": curve.closed,
        "approximate": curve.approximate,
        "analytic": curve.analytic,
        "provenance": curve.provenance.map(|(first, second)| [first, second]),
    })
}

impl Session {
    pub(crate) fn handle(&mut self, request: &Value) -> Value {
        self.dispatch_request(request, false).meta
    }

    pub(crate) fn handle_frame(&mut self, request: &Value) -> FramePayload {
        self.dispatch_request(request, true)
    }

    fn dispatch_request(&mut self, request: &Value, frame_mode: bool) -> FramePayload {
        let Some(object) = request.as_object() else {
            return FramePayload::json(error_response(
                "",
                INVALID_PARAMETER,
                "请求必须是 JSON 对象（每行一条）",
            ));
        };
        let Some(op) = object.get("op").and_then(Value::as_str) else {
            return FramePayload::json(error_response(
                "",
                INVALID_PARAMETER,
                "请求缺少字符串字段 op",
            ));
        };
        if matches!(op, "union" | "intersection" | "difference") {
            return FramePayload::json(self.boolean(object, op));
        }
        if op == "surface.tessellate" && frame_mode {
            return self.tessellate_surface_frame(object);
        }
        if op.starts_with("surface.") {
            return FramePayload::json(self.surface_op(op, object));
        }
        if op == "shape.tessellate" && frame_mode {
            return self.tessellate_shape_frame(object);
        }
        if op.starts_with("shape.") {
            return FramePayload::json(self.shape_op(op, object));
        }
        // 曲线 op 族（契约 §3）：`curve-N` 会话表在 `curve_ops` 里。
        if op.starts_with("curve.") {
            return FramePayload::json(crate::curve_ops::dispatch(&mut self.curves, op, object));
        }
        if op == "mesh.tessellate" && frame_mode {
            return self.meshes.tessellate_frame(object);
        }
        if op.starts_with("mesh.") {
            return FramePayload::json(self.meshes.dispatch(op, object));
        }
        if op == "brep.tessellate" && frame_mode {
            return self.tessellate_brep_frame(object);
        }
        // BREP 快照 op 族（协议 §10）。
        if op.starts_with("brep.") {
            return FramePayload::json(self.brep_op(op, object));
        }
        if op == "tessellate" && frame_mode {
            return self.tessellate_frame(object);
        }
        let response = match op {
            "status" => {
                let (bodies, surfaces, shapes, breps) = self.count_by_kind();
                let mut status = json!({
                    "ok": true,
                    "op": "status",
                    "bodies": bodies,
                    "curves": self.curves.len(),
                    "meshes": self.meshes.len(),
                    "surfaces": surfaces,
                    "shapes": shapes,
                    "breps": breps,
                    "version": env!("CARGO_PKG_VERSION"),
                });
                if frame_mode {
                    status["framing"] = json!("bio-frame@1");
                }
                status
            }
            "create" => self.create(object),
            "boolean" => {
                // `{"op":"boolean","op":"union"}`（重复键）在 serde_json 里最后
                // 一个键生效，已在上面按 union 处理；这里处理显式 boolean 请求。
                let boolean_op = ["booleanOp", "boolean", "bool", "kind"]
                    .iter()
                    .find_map(|name| object.get(*name).and_then(Value::as_str));
                match boolean_op {
                    Some(boolean_op) if is_boolean_op(boolean_op) => {
                        self.boolean(object, boolean_op)
                    }
                    _ => error_response(
                        "boolean",
                        INVALID_PARAMETER,
                        "boolean 请求需要 op 字段 \"union\"|\"intersection\"|\"difference\"，\
                         或 \"booleanOp\" 取同样三个值",
                    ),
                }
            }
            "transform" => self.transform(object),
            "tessellate" => self.tessellate(object),
            "query" => self.query(object),
            "raycast" => self.raycast(object),
            "body.raycast" => self.body_raycast(object),
            "dispose" => self.dispose(object),
            "close" => json!({ "ok": true, "op": "close" }),
            other => error_response(
                other,
                INVALID_PARAMETER,
                format!(
                    "未知 op：{other:?}（支持 status/create/boolean/transform/tessellate/\
                     query/raycast/dispose/close / body.raycast 与 curve.*、surface.*、shape.*、\
                     brep.capture / brep.capture_faces / brep.restore / brep.section_curves /\
                     brep.section）"
                ),
            ),
        };
        FramePayload::json(response)
    }

    fn tessellate_surface_frame(&self, object: &Map<String, Value>) -> FramePayload {
        const OP: &str = "surface.tessellate";
        let id = match required_string(object, &["id"], "surface.tessellate 需要非空字符串 id")
        {
            Ok(id) => id,
            Err(message) => {
                return FramePayload::json(error_response(OP, INVALID_PARAMETER, message))
            }
        };
        match self.tessellate_surface_output(OP, &id, object) {
            Ok(out) => out.into_binary_frame(),
            Err(err) => FramePayload::json(err),
        }
    }

    fn tessellate_shape_frame(&self, object: &Map<String, Value>) -> FramePayload {
        const OP: &str = "shape.tessellate";
        let id = match required_string(object, &["id"], "shape.tessellate 需要非空字符串 id")
        {
            Ok(id) => id,
            Err(message) => {
                return FramePayload::json(error_response(OP, INVALID_PARAMETER, message))
            }
        };
        match self.tessellate_shape_output(OP, &id, object) {
            Ok(out) => out.into_binary_frame(),
            Err(err) => FramePayload::json(err),
        }
    }

    fn tessellate_brep_frame(&self, object: &Map<String, Value>) -> FramePayload {
        const OP: &str = "brep.tessellate";
        let id = match required_string(object, &["id"], "brep.tessellate 需要非空字符串 id")
        {
            Ok(id) => id,
            Err(message) => {
                return FramePayload::json(error_response(OP, INVALID_PARAMETER, message))
            }
        };
        match self.tessellate_brep_output(OP, &id, object) {
            Ok(out) => out.into_binary_frame(),
            Err(err) => FramePayload::json(err),
        }
    }

    fn tessellate_frame(&self, object: &Map<String, Value>) -> FramePayload {
        const OP: &str = "tessellate";
        let id = match required_string(object, &["id"], "tessellate 需要非空字符串 id") {
            Ok(id) => id,
            Err(message) => {
                return FramePayload::json(error_response(OP, INVALID_PARAMETER, message))
            }
        };
        if self.curves.contains_key(&id) {
            return FramePayload::json(crate::curve_ops::tessellate_curve_op(
                &self.curves,
                object,
                OP,
            ));
        }
        match self.tessellate_object_output(OP, &id, object) {
            Ok(out) => out.into_binary_frame(),
            Err(err) => FramePayload::json(err),
        }
    }

    fn create(&mut self, object: &Map<String, Value>) -> Value {
        let id = match required_string(object, &["id"], "create 需要非空字符串 id") {
            Ok(id) => id,
            Err(message) => return error_response("create", INVALID_PARAMETER, message),
        };
        if self.objects.contains_key(&id) {
            return error_response(
                "create",
                INVALID_PARAMETER,
                format!("id {id:?} 已存在；请先 dispose 再重新 create"),
            );
        }
        let kind = match required_string(object, &["kind"], "create 需要字符串 kind") {
            Ok(kind) => kind,
            Err(message) => return error_response("create", INVALID_PARAMETER, message),
        };
        let params = match object.get("params") {
            Some(Value::Object(params)) => params,
            Some(_) => {
                return error_response("create", INVALID_PARAMETER, "params 必须是 JSON 对象")
            }
            None => return error_response("create", INVALID_PARAMETER, "create 需要 params 对象"),
        };
        let built = match kind.as_str() {
            "box" => create_box(params),
            "cylinder" => create_cylinder(params),
            "cone" => create_cone(params),
            "torus" => create_torus(params),
            _ => {
                return error_response(
                    "create",
                    UNSUPPORTED_KIND,
                    format!("不支持的 kind：{kind:?}（支持 box/cylinder/cone/torus）"),
                )
            }
        };
        let brep = match built {
            Ok(brep) => brep,
            Err(message) => return error_response("create", INVALID_PARAMETER, message),
        };
        if let Err(errors) = brep.validate() {
            return error_response(
                "create",
                OPERATION_FAILED,
                format!("构造结果未通过拓扑校验：{errors}"),
            );
        }
        let counts = brep.counts();
        self.insert_object(id.clone(), GeometryObject::Body(brep));
        self.raycasts.invalidate_body(&id);
        json!({
            "ok": true,
            "op": "create",
            "id": id,
            "faces": counts.faces,
            "edges": counts.edges,
            "vertices": counts.vertices,
        })
    }

    fn boolean(&mut self, object: &Map<String, Value>, op_name: &str) -> Value {
        let Some(operation) = boolean_operation(op_name) else {
            return error_response(
                "boolean",
                INVALID_PARAMETER,
                format!("未知布尔运算：{op_name:?}（union|intersection|difference）"),
            );
        };
        let id = match required_string(object, &["id"], "boolean 需要非空字符串 id") {
            Ok(id) => id,
            Err(message) => return error_response("boolean", INVALID_PARAMETER, message),
        };
        if self.objects.contains_key(&id) {
            return error_response(
                "boolean",
                INVALID_PARAMETER,
                format!("id {id:?} 已存在；请先 dispose 再重新布尔"),
            );
        }
        let first = match self.body_by(object, &["a", "first", "left"], "boolean") {
            Ok(body) => body,
            Err(response) => return response,
        };
        let second = match self.body_by(object, &["b", "second", "right"], "boolean") {
            Ok(body) => body,
            Err(response) => return response,
        };
        let result = if all_planar(first) && all_planar(second) {
            // 全平面输入走 `geom_adv::boolean`（`boolean_curved` 会因共面平面
            // 面片显式拒绝 `boolean.curved-coincident`）。
            match (
                PlanarSolid::from_brep(first),
                PlanarSolid::from_brep(second),
            ) {
                (Ok(first_solid), Ok(second_solid)) => boolean(
                    &first_solid,
                    &second_solid,
                    operation,
                    &BooleanOptions::default(),
                )
                .map(|result| result.brep),
                (Err(error), _) | (_, Err(error)) => Err(error),
            }
        } else {
            boolean_curved(first, second, operation, &CurvedBooleanOptions::default())
                .map(|result| result.brep)
        };
        let brep = match result {
            Ok(brep) => brep,
            Err(error) => {
                return error_response(
                    "boolean",
                    OPERATION_FAILED,
                    format!("{}: {}", error.code, error.message),
                )
            }
        };
        if let Err(errors) = brep.validate() {
            return error_response(
                "boolean",
                OPERATION_FAILED,
                format!("布尔结果未通过拓扑校验：{errors}"),
            );
        }
        let (volume, area) = match measure(&brep) {
            Ok(measures) => measures,
            Err(message) => return error_response("boolean", OPERATION_FAILED, message),
        };
        let counts = brep.counts();
        self.insert_object(id.clone(), GeometryObject::Body(brep));
        self.raycasts.invalidate_body(&id);
        json!({
            "ok": true,
            "op": "boolean",
            "id": id,
            "faces": counts.faces,
            "volume": volume,
            "area": area,
            "valid": true,
        })
    }

    fn transform(&mut self, object: &Map<String, Value>) -> Value {
        let id = match required_string(object, &["id"], "transform 需要非空字符串 id") {
            Ok(id) => id,
            Err(message) => return error_response("transform", INVALID_PARAMETER, message),
        };
        if self.objects.contains_key(&id) {
            return error_response(
                "transform",
                INVALID_PARAMETER,
                format!("id {id:?} 已存在；请先 dispose 再变换"),
            );
        }
        let source = match self.body_by(object, &["source", "body", "from"], "transform") {
            Ok(body) => body,
            Err(response) => return response,
        };
        let transform = match build_transform(object) {
            Ok(transform) => transform,
            Err(message) => return error_response("transform", INVALID_PARAMETER, message),
        };
        let target = match transform_solid(source, &transform) {
            Ok(target) => target,
            Err(error) => {
                let code = if error.code == "transform.degenerate" {
                    INVALID_PARAMETER
                } else {
                    OPERATION_FAILED
                };
                return error_response(
                    "transform",
                    code,
                    format!("{}: {}", error.code, error.message),
                );
            }
        };
        if let Err(errors) = target.validate() {
            return error_response(
                "transform",
                OPERATION_FAILED,
                format!("变换结果未通过拓扑校验：{errors}"),
            );
        }
        let counts = target.counts();
        self.insert_object(id.clone(), GeometryObject::Body(target));
        self.raycasts.invalidate_body(&id);
        json!({
            "ok": true,
            "op": "transform",
            "id": id,
            "faces": counts.faces,
        })
    }

    fn tessellate(&self, object: &Map<String, Value>) -> Value {
        const OP: &str = "tessellate";
        let id = match required_string(object, &["id"], "tessellate 需要非空字符串 id") {
            Ok(id) => id,
            Err(message) => return error_response(OP, INVALID_PARAMETER, message),
        };
        if self.curves.contains_key(&id) {
            return crate::curve_ops::tessellate_curve_op(&self.curves, object, OP);
        }
        match self.tessellate_object_output(OP, &id, object) {
            Ok(out) => out.into_json(),
            Err(err) => err,
        }
    }

    fn tessellate_object_output(
        &self,
        op: &str,
        id: &str,
        object: &Map<String, Value>,
    ) -> Result<TessellateOutput, Value> {
        match self.objects.get(id) {
            Some(GeometryObject::Body(body)) => {
                let options = tessellation_options(object)
                    .map_err(|message| error_response(op, INVALID_PARAMETER, message))?;
                let flat = object.get("flat").and_then(Value::as_bool).unwrap_or(false);
                let include_edges = object
                    .get("includeEdges")
                    .and_then(Value::as_bool)
                    .unwrap_or(false);
                let mesh = surface_shape::tessellate_faces(body, options);
                let edges = if include_edges {
                    Some(
                        surface_shape::edges_polyline_data(body, options.deflection)
                            .map_err(|message| error_response(op, OPERATION_FAILED, message))?,
                    )
                } else {
                    None
                };
                Ok(TessellateOutput {
                    op: op.to_string(),
                    id: id.to_string(),
                    flat,
                    mesh,
                    edges,
                    face_count: body.faces.len(),
                    seam_count: None,
                })
            }
            Some(GeometryObject::Brep(_)) => self.tessellate_brep_output(op, id, object),
            Some(GeometryObject::Surface(_)) => self.tessellate_surface_output(op, id, object),
            Some(GeometryObject::Shape(_)) => self.tessellate_shape_output(op, id, object),
            None => {
                let code = if id.starts_with("brep-") {
                    BREP_NOT_FOUND
                } else if id.starts_with("surface-") {
                    SURFACE_NOT_FOUND
                } else if id.starts_with("shape-") {
                    SHAPE_NOT_FOUND
                } else if id.starts_with("curve-") {
                    "curve-not-found"
                } else {
                    BODY_NOT_FOUND
                };
                Err(error_response(op, code, format!("{id} 不存在")))
            }
        }
    }

    fn query(&self, object: &Map<String, Value>) -> Value {
        let id = match required_string(object, &["id"], "query 需要非空字符串 id") {
            Ok(id) => id,
            Err(message) => return error_response("query", INVALID_PARAMETER, message),
        };
        let Some(body) = self.body(&id) else {
            return error_response("query", BODY_NOT_FOUND, format!("{id} 不存在"));
        };
        let counts = body.counts();
        let valid = body.validate().is_ok();
        let empty = body.faces.is_empty();
        let (volume, area, centroid) = if empty {
            (0.0, 0.0, Vec3::ZERO)
        } else {
            let tolerance = measure_tolerance(body);
            let volume = match solid_volume(body, tolerance) {
                Ok(volume) => volume,
                Err(error) => {
                    return error_response(
                        "query",
                        OPERATION_FAILED,
                        format!("{}: {}", error.code, error.message),
                    )
                }
            };
            let area = match solid_area(body, tolerance) {
                Ok(area) => area,
                Err(error) => {
                    return error_response(
                        "query",
                        OPERATION_FAILED,
                        format!("{}: {}", error.code, error.message),
                    )
                }
            };
            let centroid = match solid_centroid(body, tolerance) {
                Ok(centroid) => centroid,
                Err(error) => {
                    return error_response(
                        "query",
                        OPERATION_FAILED,
                        format!("{}: {}", error.code, error.message),
                    )
                }
            };
            (volume, area, centroid)
        };
        let bounds = brep_bounds(body);
        let (min, max) = if bounds.is_empty() {
            ([0.0, 0.0, 0.0], [0.0, 0.0, 0.0])
        } else {
            (bounds.min.to_array(), bounds.max.to_array())
        };
        json!({
            "ok": true,
            "op": "query",
            "id": id,
            "volume": volume,
            "area": area,
            "centroid": centroid.to_array(),
            "bounds": { "min": min, "max": max },
            "faces": counts.faces,
            "edges": counts.edges,
            "vertices": counts.vertices,
            "valid": valid,
        })
    }

    /* ───────────────────────── BREP 快照（协议 §10） ───────────────────────── */

    /// `brep.capture`：把 `body-N` / `brep-N` / `surface-N` 写成 `geom-brep@1`
    /// 快照。
    ///
    /// `surface-N` 表里存的就是单面 Brep（`build_surface` 已截成一张面），因此
    /// 直接快照它即可，`faceCount` 为 1；`brep-N` 是 P2 `brep.*` 的结果。
    fn brep_capture(&self, object: &Map<String, Value>) -> Value {
        const OP: &str = "brep.capture";
        let source = match self.capture_source(object, OP) {
            Ok(source) => source,
            Err(response) => return response,
        };
        let include_summary = object
            .get("includeSummary")
            .and_then(Value::as_bool)
            .unwrap_or(true);
        let tolerance = measure_tolerance(source);
        match snapshot::capture_with_options(
            source,
            tolerance,
            edge_chord_tolerance(),
            include_summary,
        ) {
            Ok(snapshot) => snapshot_response(OP, &snapshot),
            Err(error) => error_response(
                OP,
                OPERATION_FAILED,
                format!("{}: {}", error.code, error.message),
            ),
        }
    }

    /// `brep.capture_faces`：把 `body-N` / `brep-N` 的选中面重新缝成独立 Brep
    /// 再快照。
    ///
    /// `surface-N` 只有一张面：解析后 `faces` 里的索引（≥1）会按越界回
    /// `invalid-parameter`，与其它源的越界口径一致。
    fn brep_capture_faces(&self, object: &Map<String, Value>) -> Value {
        const OP: &str = "brep.capture_faces";
        let source = match self.capture_source(object, OP) {
            Ok(source) => source,
            Err(response) => return response,
        };
        let faces = match face_indices(object, source) {
            Ok(faces) => faces,
            Err(message) => return error_response(OP, INVALID_PARAMETER, message),
        };
        let include_summary = object
            .get("includeSummary")
            .and_then(Value::as_bool)
            .unwrap_or(true);
        let tolerance = measure_tolerance(source);
        match snapshot::capture_faces_with_options(
            source,
            &faces,
            tolerance,
            edge_chord_tolerance(),
            include_summary,
        ) {
            Ok(snapshot) => snapshot_response(OP, &snapshot),
            Err(error) => error_response(
                OP,
                OPERATION_FAILED,
                format!("{}: {}", error.code, error.message),
            ),
        }
    }

    /// 解析快照源 id：先按 `body-N` 表精确查（兼容 `create` 自定义 id），再按
    /// 前缀分派 `brep-N` / `surface-N`；不存在的 id 回对应命名空间的错误码，
    /// 其余（含 `shape-N`）回 `body-not-found`。
    fn capture_source<'a>(
        &'a self,
        object: &Map<String, Value>,
        op: &str,
    ) -> Result<&'a Brep, Value> {
        let id = match required_string(
            object,
            &["id"],
            &format!("{op} 需要非空字符串 id 字段 [\"id\"]"),
        ) {
            Ok(id) => id,
            Err(message) => return Err(error_response(op, INVALID_PARAMETER, message)),
        };
        match self.objects.get(&id) {
            Some(GeometryObject::Body(body)) => return Ok(body),
            Some(GeometryObject::Brep(brep)) => return Ok(brep),
            Some(GeometryObject::Surface(entry)) => return Ok(&entry.brep),
            Some(GeometryObject::Shape(_)) => {
                return Err(error_response(op, BODY_NOT_FOUND, format!("{id} 不存在")));
            }
            None => {}
        }
        let code = if id.starts_with("brep-") {
            BREP_NOT_FOUND
        } else if id.starts_with("surface-") {
            SURFACE_NOT_FOUND
        } else {
            BODY_NOT_FOUND
        };
        Err(error_response(op, code, format!("{id} 不存在")))
    }

    /// `brep.restore`：按 codec 还原一个**新的** `brep-N`（不注册半成品）。
    fn brep_restore(&mut self, object: &Map<String, Value>) -> Value {
        const OP: &str = "brep.restore";
        // codec 必须是字符串；data 支持 v2 结构化 JSON 对象或 v1 JSON 字符串。
        let Some(codec) = object.get("codec") else {
            return error_response(OP, INVALID_PARAMETER, "brep.restore 需要字符串字段 codec");
        };
        let Some(codec) = codec.as_str() else {
            return error_response(OP, INVALID_PARAMETER, "codec 必须是字符串");
        };
        let Some(data) = object.get("data") else {
            return error_response(
                OP,
                INVALID_PARAMETER,
                "brep.restore 需要 data（Brep JSON 对象或字符串）",
            );
        };
        if !data.is_object() && !data.is_string() {
            return error_response(OP, INVALID_PARAMETER, "data 必须是 Brep JSON 对象或字符串");
        }
        let brep = match snapshot::restore_value(codec, data) {
            Ok(brep) => brep,
            Err(error) => return error_response(OP, error.code(), error.message),
        };
        let tolerance = measure_tolerance(&brep);
        let area = match solid_area(&brep, tolerance) {
            Ok(area) => area,
            Err(error) => {
                return error_response(
                    OP,
                    OPERATION_FAILED,
                    format!("还原结果的面积计算失败：{}: {}", error.code, error.message),
                )
            }
        };
        let bounds = brep_bounds(&brep);
        let (min, max) = if bounds.is_empty() {
            ([0.0, 0.0, 0.0], [0.0, 0.0, 0.0])
        } else {
            (bounds.min.to_array(), bounds.max.to_array())
        };
        let face_count = brep.faces.len();
        let valid = brep.validate().is_ok();
        self.brep_next += 1;
        let id = format!("brep-{}", self.brep_next);
        self.insert_object(id.clone(), GeometryObject::Brep(brep));
        json!({
            "ok": true,
            "op": OP,
            "id": id,
            "kind": "polysurface",
            "area": area,
            "bounds": { "min": min, "max": max },
            "faceCount": face_count,
            "valid": valid,
        })
    }

    fn dispose(&mut self, object: &Map<String, Value>) -> Value {
        let id = match required_string(object, &["id"], "dispose 需要非空字符串 id") {
            Ok(id) => id,
            Err(message) => return error_response("dispose", INVALID_PARAMETER, message),
        };
        let freed = match self.objects.remove(&id) {
            Some(GeometryObject::Body(_)) => {
                self.raycasts.invalidate_body(&id);
                true
            }
            Some(GeometryObject::Shape(_)) => {
                self.raycasts.invalidate_shape(&id);
                true
            }
            Some(GeometryObject::Brep(_)) | Some(GeometryObject::Surface(_)) => true,
            None => self.curves.remove(&id) || self.meshes.remove(&id),
        };
        json!({ "ok": true, "op": "dispose", "id": id, "freed": freed })
    }

    fn body_by<'a>(
        &'a self,
        object: &Map<String, Value>,
        names: &[&str],
        op: &str,
    ) -> Result<&'a Brep, Value> {
        let id = match required_string(
            object,
            names,
            &format!("{op} 需要非空字符串 id 字段 {names:?}"),
        ) {
            Ok(id) => id,
            Err(message) => return Err(error_response(op, INVALID_PARAMETER, message)),
        };
        self.body(&id)
            .ok_or_else(|| error_response(op, BODY_NOT_FOUND, format!("{id} 不存在")))
    }
}

/* ───────────────────────── BREP 快照辅助 ───────────────────────── */

/// 把内核快照对象摊平进响应：`{"ok":true,"op":..., codec/data/topology/...}`。
fn snapshot_response(op: &str, snapshot: &BrepSnapshot) -> Value {
    let mut value =
        serde_json::to_value(snapshot).expect("BrepSnapshot 只含可序列化字段，序列化不会失败");
    if let Value::Object(object) = &mut value {
        object.insert("ok".to_string(), Value::Bool(true));
        object.insert("op".to_string(), Value::String(op.to_string()));
    }
    value
}

/// 拓扑摘要边折线的弦高容差。
///
/// 取 `tessellate` 的缺省 `deflection`：快照里的 `edges` 是拓扑摘要（bio 侧按
/// `Float32Array` 存显示折线），与 `faceAreas` 的积分精度需求不同；用
/// `measure_tolerance`（1e-9 量级）会把圆边采成每边数万点，快照膨胀到 MB 级。
fn edge_chord_tolerance() -> f64 {
    TessellationOptions::default().deflection
}

/// 解析 `brep.capture_faces` 的 `faces`：非空、非负整数、互不重复、不越界。
fn face_indices(object: &Map<String, Value>, body: &Brep) -> ParamResult<Vec<usize>> {
    let Some(value) = object.get("faces") else {
        return Err("brep.capture_faces 需要 faces 数组".to_string());
    };
    let Some(items) = value.as_array() else {
        return Err("faces 必须是数组".to_string());
    };
    if items.is_empty() {
        return Err("faces 不能为空：至少需要 1 个面索引".to_string());
    }
    let mut faces = Vec::with_capacity(items.len());
    for (position, item) in items.iter().enumerate() {
        let Some(number) = item.as_f64() else {
            return Err(format!("faces[{position}] 必须是非负整数，实际为 {item}"));
        };
        if !number.is_finite()
            || number < 0.0
            || number.fract() != 0.0
            || number > usize::MAX as f64
        {
            return Err(format!("faces[{position}] 必须是非负整数，实际为 {item}"));
        }
        let index = number as usize;
        if index >= body.faces.len() {
            return Err(format!(
                "faces[{position}] = {index} 越界（源对象面数 {}）；越界不静默丢弃",
                body.faces.len()
            ));
        }
        if faces.contains(&index) {
            return Err(format!(
                "faces[{position}] = {index} 重复；faces 要求互不重复"
            ));
        }
        faces.push(index);
    }
    Ok(faces)
}

/* ───────────────────────── 参数解析 ───────────────────────── */

pub(crate) fn required_string(
    object: &Map<String, Value>,
    names: &[&str],
    message: &str,
) -> ParamResult<String> {
    for name in names {
        if let Some(value) = object.get(*name) {
            let Some(text) = value.as_str() else {
                return Err(format!("{name} 必须是字符串"));
            };
            if text.is_empty() {
                return Err(format!("{name} 不能为空"));
            }
            return Ok(text.to_string());
        }
    }
    Err(message.to_string())
}

pub(crate) fn field<'a>(object: &'a Map<String, Value>, names: &[&str]) -> Option<&'a Value> {
    names.iter().find_map(|name| object.get(*name))
}

pub(crate) fn number_from(value: &Value, name: &str) -> ParamResult<f64> {
    let Some(number) = value.as_f64() else {
        return Err(format!("{name} 必须是数值"));
    };
    if !number.is_finite() {
        return Err(format!("{name} 必须是有限数值"));
    }
    Ok(number)
}

pub(crate) fn array3_from(value: &Value, name: &str) -> ParamResult<Vec3> {
    let Some(items) = value.as_array() else {
        return Err(format!("{name} 必须是长度 3 的数值数组"));
    };
    if items.len() != 3 {
        return Err(format!("{name} 必须是长度 3 的数值数组"));
    }
    let mut components = [0.0_f64; 3];
    for (slot, item) in components.iter_mut().zip(items) {
        *slot = number_from(item, name)?;
    }
    Ok(Vec3::from_array(components))
}

pub(crate) fn optional_array3(
    object: &Map<String, Value>,
    names: &[&str],
    default: Vec3,
) -> ParamResult<Vec3> {
    match field(object, names) {
        Some(value) => array3_from(value, names[0]),
        None => Ok(default),
    }
}

pub(crate) fn required_array3(object: &Map<String, Value>, names: &[&str]) -> ParamResult<Vec3> {
    match field(object, names) {
        Some(value) => array3_from(value, names[0]),
        None => Err(format!("缺少参数 {}", names[0])),
    }
}

pub(crate) fn required_number(object: &Map<String, Value>, names: &[&str]) -> ParamResult<f64> {
    match field(object, names) {
        Some(value) => number_from(value, names[0]),
        None => Err(format!("缺少参数 {}", names[0])),
    }
}

pub(crate) fn positive(value: f64, name: &str) -> ParamResult<f64> {
    if value <= 0.0 {
        return Err(format!("{name} 必须大于 0，实际为 {value}"));
    }
    Ok(value)
}

fn create_box(params: &Map<String, Value>) -> ParamResult<Brep> {
    let center = optional_array3(params, &["center"], Point3::ORIGIN.to_vec3())?;
    let size = required_array3(params, &["size"])?;
    for (component, name) in [
        (size.x, "size[0]"),
        (size.y, "size[1]"),
        (size.z, "size[2]"),
    ] {
        positive(component, name)?;
    }
    box_solid(Point3::from_array(center.to_array()), size)
        .map_err(|error| format!("{}: {}", error.code, error.message))
}

fn create_cylinder(params: &Map<String, Value>) -> ParamResult<Brep> {
    let base = optional_array3(params, &["base", "origin"], Point3::ORIGIN.to_vec3())?;
    let axis = optional_array3(params, &["axis"], Vec3::Z)?;
    let reference = optional_array3(params, &["ref", "xAxis", "x_axis"], Vec3::X)?;
    let radius = positive(required_number(params, &["radius"])?, "radius")?;
    let height = positive(required_number(params, &["height"])?, "height")?;
    validate_axes(axis, reference)?;
    cylinder_solid(
        Point3::from_array(base.to_array()),
        axis,
        reference,
        radius,
        height,
    )
    .map_err(|error| format!("{}: {}", error.code, error.message))
}

fn create_cone(params: &Map<String, Value>) -> ParamResult<Brep> {
    let base = optional_array3(params, &["base", "origin"], Point3::ORIGIN.to_vec3())?;
    let axis = optional_array3(params, &["axis"], Vec3::Z)?;
    let reference = optional_array3(params, &["ref", "xAxis", "x_axis"], Vec3::X)?;
    let radius = positive(required_number(params, &["radius"])?, "radius")?;
    let height = positive(required_number(params, &["height"])?, "height")?;
    validate_axes(axis, reference)?;
    cone_solid(
        Point3::from_array(base.to_array()),
        axis,
        reference,
        radius,
        height,
    )
    .map_err(|error| format!("{}: {}", error.code, error.message))
}

fn create_torus(params: &Map<String, Value>) -> ParamResult<Brep> {
    let center = optional_array3(params, &["center"], Point3::ORIGIN.to_vec3())?;
    let axis = optional_array3(params, &["axis"], Vec3::Z)?;
    let reference = optional_array3(params, &["ref", "xAxis", "x_axis"], Vec3::X)?;
    let major = positive(
        required_number(params, &["majorRadius", "major_radius"])?,
        "majorRadius",
    )?;
    let minor = positive(
        required_number(params, &["minorRadius", "minor_radius"])?,
        "minorRadius",
    )?;
    if minor >= major {
        return Err(format!(
            "minorRadius 必须小于 majorRadius（实际 {minor} >= {major}）"
        ));
    }
    validate_axes(axis, reference)?;
    torus_solid(
        Point3::from_array(center.to_array()),
        axis,
        reference,
        major,
        minor,
    )
    .map_err(|error| format!("{}: {}", error.code, error.message))
}

fn validate_axes(axis: Vec3, reference: Vec3) -> ParamResult<()> {
    if axis.normalized().is_none() {
        return Err("axis 不能是零向量".to_string());
    }
    if reference.normalized().is_none() {
        return Err("ref 不能是零向量".to_string());
    }
    if axis.cross(reference).length() <= 0.0 {
        return Err("axis 与 ref 不能平行".to_string());
    }
    Ok(())
}

fn is_boolean_op(name: &str) -> bool {
    boolean_operation(name).is_some()
}

fn boolean_operation(name: &str) -> Option<BooleanOp> {
    match name {
        "union" => Some(BooleanOp::Union),
        "intersection" => Some(BooleanOp::Intersection),
        "difference" => Some(BooleanOp::Difference),
        _ => None,
    }
}

fn all_planar(brep: &Brep) -> bool {
    brep.faces.iter().all(|face| {
        brep.surfaces
            .get(face.surface)
            .is_some_and(|surface| matches!(surface, Surface::Plane(_)))
    })
}

fn build_transform(object: &Map<String, Value>) -> ParamResult<Transform> {
    let translate = match field(object, &["translate"]) {
        Some(value) => Some(array3_from(value, "translate")?),
        None => None,
    };
    let scale = match field(object, &["scale"]) {
        Some(value) => Some(match value {
            Value::Array(_) => array3_from(value, "scale")?,
            Value::Number(_) => {
                let factor = number_from(value, "scale")?;
                Vec3::new(factor, factor, factor)
            }
            _ => return Err("scale 必须是数值或长度 3 的数值数组".to_string()),
        }),
        None => None,
    };
    let rotate = match field(object, &["rotate"]) {
        Some(Value::Object(rotate)) => Some(rotate),
        Some(_) => return Err("rotate 必须是对象 {axis, angleDeg}".to_string()),
        None => None,
    };
    if translate.is_none() && scale.is_none() && rotate.is_none() {
        return Err(
            "transform 需要 translate / rotate / scale 之一（可组合，顺序：先 scale 再 rotate 再 translate）"
                .to_string(),
        );
    }
    let mut transform = Transform::identity();
    if let Some(scale) = scale {
        transform = transform.then(Transform::from_matrix([
            [scale.x, 0.0, 0.0, 0.0],
            [0.0, scale.y, 0.0, 0.0],
            [0.0, 0.0, scale.z, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ]));
    }
    if let Some(rotate) = rotate {
        let axis = required_array3(rotate, &["axis"])?;
        let angle = match field(rotate, &["angleDeg"]) {
            Some(value) => number_from(value, "angleDeg")?.to_radians(),
            None => match field(rotate, &["angleRad", "angle"]) {
                Some(value) => number_from(value, "angleRad")?,
                None => return Err("rotate 需要 angleDeg（度）或 angleRad（弧度）".to_string()),
            },
        };
        let Some(axis) = axis.normalized() else {
            return Err("rotate.axis 不能是零向量".to_string());
        };
        transform = transform.then(rotation_transform(axis, angle));
    }
    if let Some(translate) = translate {
        transform = transform.then(Transform::from_translation(translate));
    }
    Ok(transform)
}

/// 绕过原点、方向为 `axis`（单位向量）的轴旋转 `angle` 弧度（Rodrigues）。
fn rotation_transform(axis: Vec3, angle: f64) -> Transform {
    let (sin, cos) = angle.sin_cos();
    let one_minus_cos = 1.0 - cos;
    let (x, y, z) = (axis.x, axis.y, axis.z);
    Transform::from_matrix([
        [
            cos + x * x * one_minus_cos,
            x * y * one_minus_cos - z * sin,
            x * z * one_minus_cos + y * sin,
            0.0,
        ],
        [
            y * x * one_minus_cos + z * sin,
            cos + y * y * one_minus_cos,
            y * z * one_minus_cos - x * sin,
            0.0,
        ],
        [
            z * x * one_minus_cos - y * sin,
            z * y * one_minus_cos + x * sin,
            cos + z * z * one_minus_cos,
            0.0,
        ],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

fn tessellation_options(object: &Map<String, Value>) -> ParamResult<TessellationOptions> {
    let mut options = TessellationOptions::default();
    if let Some(value) = field(object, &["deflection"]) {
        options.deflection = positive(number_from(value, "deflection")?, "deflection")?;
    }
    if let Some(value) = field(object, &["angle"]) {
        options.angle = positive(number_from(value, "angle")?, "angle")?;
    }
    if let Some(value) = field(object, &["maxTriangles", "max_triangles"]) {
        let number = number_from(value, "maxTriangles")?;
        if number < 1.0 || number.fract() != 0.0 || number > usize::MAX as f64 {
            return Err("maxTriangles 必须是正整数".to_string());
        }
        options.max_triangles = number as usize;
    }
    Ok(options)
}

fn measure_tolerance(brep: &Brep) -> f64 {
    let bounds = brep_bounds(brep);
    let scale = if bounds.is_empty() {
        1.0
    } else {
        bounds.size().length().max(1.0)
    };
    (1e-9 * scale).max(1e-12)
}

fn measure(brep: &Brep) -> ParamResult<(f64, f64)> {
    if brep.faces.is_empty() {
        return Ok((0.0, 0.0));
    }
    let tolerance = measure_tolerance(brep);
    let volume = solid_volume(brep, tolerance)
        .map_err(|error| format!("{}: {}", error.code, error.message))?;
    let area = solid_area(brep, tolerance)
        .map_err(|error| format!("{}: {}", error.code, error.message))?;
    Ok((volume, area))
}
