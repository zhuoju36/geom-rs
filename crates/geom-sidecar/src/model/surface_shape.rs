//! `surface.*` 与 `shape.*` op 族（协议 §4 / §5 / §6）。
//!
//! 两个 id 命名空间各自从 1 递增（`surface-1` / `shape-1`…，dispose 后不回收）；
//! `surface-N` / `shape-N` 不存在时分别回 `surface-not-found` / `shape-not-found`。
//!
//! 每次 create/update 都**先建新对象、成功后再替换表项**：`shape.update` 失败
//! 时旧 shape 保持可用（协议 §5）。

use geom_core::brep::Brep;
use geom_core::curve::{Curve, PolylineCurve};
use geom_core::math::{Point3, Vec3};
use geom_mesh::{tessellate, TessellationOptions};
use geom_ops::{
    brep_bounds, edge_face_ids, edge_polyline, extrude_surface, face_area,
    loft_surface_with_options, patch_surface, planar_face_from_polygon, revolve_surface,
    seam_edge_count, sweep1, Bounds, LoftOptions, OpsError, PatchError, SweepOptions,
};
use serde_json::{json, Map, Value};

use super::{
    array3_from, error_response, field, number_from, positive, required_array3, required_string,
    Session, INVALID_PARAMETER, OPERATION_FAILED, SHAPE_NOT_FOUND, SURFACE_NOT_FOUND,
    UNSUPPORTED_KIND,
};

/* ───────────────────────── 会话对象 ───────────────────────── */

/// 一张曲面（单面开放 Brep + 面数，供 tessellate 回显）。
pub(crate) struct SurfaceEntry {
    pub(crate) brep: Brep,
    pub(crate) face_count: usize,
}

/// shape 的四种 kind（响应里的 `kind` 就是这些字面量）。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ShapeKind {
    Vertex,
    Edge,
    Polyline,
    Face,
}

impl ShapeKind {
    fn name(self) -> &'static str {
        match self {
            Self::Vertex => "vertex",
            Self::Edge => "edge",
            Self::Polyline => "polyline",
            Self::Face => "face",
        }
    }
}

/// 一条形状：线状（vertex/edge/polyline）只存点列，face 另存单面 Brep。
pub(crate) struct ShapeEntry {
    pub(crate) kind: ShapeKind,
    pub(crate) points: Vec<Point3>,
    pub(crate) face: Option<Brep>,
    pub(crate) bounds: Bounds,
    pub(crate) face_count: usize,
    pub(crate) length: Option<f64>,
    pub(crate) area: Option<f64>,
}

/* ───────────────────────── 错误 ───────────────────────── */

pub(crate) struct SpecError {
    pub(crate) code: &'static str,
    pub(crate) message: String,
}

impl SpecError {
    pub(crate) fn invalid(message: impl Into<String>) -> Self {
        Self {
            code: INVALID_PARAMETER,
            message: message.into(),
        }
    }

    pub(crate) fn unsupported(message: impl Into<String>) -> Self {
        Self {
            code: UNSUPPORTED_KIND,
            message: message.into(),
        }
    }

    pub(crate) fn from_ops(error: OpsError) -> Self {
        // `profile.*` / `polygon.*` / `loft.*` 等是「输入几何本身不合法」；
        // 其余（拓扑校验、质量属性重建失败）才是 operation-failed。
        let code = match error.code.split('.').next().unwrap_or_default() {
            "profile" | "polygon" | "extrude" | "revolve" | "loft" | "sweep" | "patch" | "sew"
            | "area" | "curve" | "edge" => INVALID_PARAMETER,
            _ => OPERATION_FAILED,
        };
        Self {
            code,
            message: format!("{}: {}", error.code, error.message),
        }
    }

    /// `PatchError` 的码族分开映射：`patch.boundaries` / `patch.points` /
    /// `patch.closed` 是输入参数问题；`patch.degenerate` / `patch.topology`
    /// 是几何退化或建环/校验失败（计算结论）。
    pub(crate) fn from_patch(error: PatchError) -> Self {
        let code = match error.code {
            "patch.boundaries" | "patch.points" | "patch.closed" => INVALID_PARAMETER,
            _ => OPERATION_FAILED,
        };
        Self {
            code,
            message: format!("{}: {}", error.code, error.message),
        }
    }
}

type SpecResult<T> = Result<T, SpecError>;

/* ───────────────────────── 入口 ───────────────────────── */

impl Session {
    pub(crate) fn surface_op(&mut self, op: &str, object: &Map<String, Value>) -> Value {
        match op {
            "surface.create" => self.surface_create(object),
            "surface.tessellate" => self.surface_tessellate(object),
            "surface.dispose" => self.surface_dispose(object),
            other => error_response(
                other,
                INVALID_PARAMETER,
                format!(
                    "未知 op：{other:?}（支持 surface.create/surface.tessellate/surface.dispose）"
                ),
            ),
        }
    }

    pub(crate) fn shape_op(&mut self, op: &str, object: &Map<String, Value>) -> Value {
        match op {
            "shape.create" => self.shape_create(object),
            "shape.update" => self.shape_update(object),
            "shape.tessellate" => self.shape_tessellate(object),
            "shape.raycast" => self.shape_raycast(object),
            "shape.dispose" => self.shape_dispose(object),
            other => error_response(
                other,
                INVALID_PARAMETER,
                format!(
                    "未知 op：{other:?}（支持 shape.create/shape.update/shape.tessellate/\
                     shape.raycast/shape.dispose）"
                ),
            ),
        }
    }

    /* ───────────────────────── surface ───────────────────────── */

    fn surface_create(&mut self, object: &Map<String, Value>) -> Value {
        let Some(spec) = object.get("spec").and_then(Value::as_object) else {
            return error_response(
                "surface.create",
                INVALID_PARAMETER,
                "surface.create 需要 spec 对象",
            );
        };
        let built = match build_surface(spec) {
            Ok(built) => built,
            Err(error) => return error_response("surface.create", error.code, error.message),
        };
        let area = match surface_area(&built.brep) {
            Ok(area) => area,
            Err(error) => {
                return error_response(
                    "surface.create",
                    OPERATION_FAILED,
                    format!("曲面面积计算失败：{}: {}", error.code, error.message),
                )
            }
        };
        let id = self.next_surface_id();
        let response = json!({
            "ok": true,
            "op": "surface.create",
            "id": id,
            "kind": built.kind,
            "area": area,
            "bounds": bounds_json(&built.bounds),
            "faceCount": built.brep.faces.len(),
        });
        self.insert_object(
            id,
            super::GeometryObject::Surface(SurfaceEntry {
                brep: built.brep,
                face_count: built.face_count,
            }),
        );
        response
    }

    fn surface_tessellate(&self, object: &Map<String, Value>) -> Value {
        self.tessellate_surface_by_op("surface.tessellate", object)
    }

    pub(crate) fn tessellate_surface_by_op(&self, op: &str, object: &Map<String, Value>) -> Value {
        let id = match required_string(object, &["id"], &format!("{op} 需要非空字符串 id")) {
            Ok(id) => id,
            Err(message) => return error_response(op, INVALID_PARAMETER, message),
        };
        let Some(entry) = self.surface(&id) else {
            return error_response(op, SURFACE_NOT_FOUND, format!("{id} 不存在"));
        };
        let options = match mesh_options(object) {
            Ok(options) => options,
            Err(message) => return error_response(op, INVALID_PARAMETER, message),
        };
        let mesh = tessellate_faces(&entry.brep, options.mesh);
        let edges = match edges_json(&entry.brep, options.chord) {
            Ok(edges) => edges,
            Err(message) => return error_response(op, OPERATION_FAILED, message),
        };
        let seam_count = seam_edge_count(&entry.brep);
        mesh.to_json(
            op,
            &id,
            options.flat,
            Some(edges),
            entry.face_count,
            Some(seam_count),
        )
    }

    pub(crate) fn tessellate_surface_output(
        &self,
        op: &str,
        id: &str,
        object: &Map<String, Value>,
    ) -> Result<crate::frame::TessellateOutput, Value> {
        let Some(entry) = self.surface(id) else {
            return Err(error_response(
                op,
                SURFACE_NOT_FOUND,
                format!("{id} 不存在"),
            ));
        };
        let options = match mesh_options(object) {
            Ok(options) => options,
            Err(message) => return Err(error_response(op, INVALID_PARAMETER, message)),
        };
        let mesh = tessellate_faces(&entry.brep, options.mesh);
        let edges = edges_polyline_data(&entry.brep, options.chord)
            .map_err(|message| error_response(op, OPERATION_FAILED, message))?;
        let seam_count = seam_edge_count(&entry.brep);
        Ok(crate::frame::TessellateOutput {
            op: op.to_string(),
            id: id.to_string(),
            flat: options.flat,
            mesh,
            edges: Some(edges),
            face_count: entry.face_count,
            seam_count: Some(seam_count),
        })
    }

    fn surface_dispose(&mut self, object: &Map<String, Value>) -> Value {
        let id = match required_string(object, &["id"], "surface.dispose 需要非空字符串 id")
        {
            Ok(id) => id,
            Err(message) => return error_response("surface.dispose", INVALID_PARAMETER, message),
        };
        let freed = if self.surface(&id).is_some() {
            self.objects.remove(&id).is_some()
        } else {
            false
        };
        json!({ "ok": true, "op": "surface.dispose", "id": id, "freed": freed })
    }

    /* ───────────────────────── shape ───────────────────────── */

    fn shape_create(&mut self, object: &Map<String, Value>) -> Value {
        let Some(spec) = object.get("spec").and_then(Value::as_object) else {
            return error_response(
                "shape.create",
                INVALID_PARAMETER,
                "shape.create 需要 spec 对象",
            );
        };
        let entry = match build_shape(spec) {
            Ok(entry) => entry,
            Err(error) => return error_response("shape.create", error.code, error.message),
        };
        let id = self.next_shape_id();
        let response = shape_info("shape.create", &id, &entry);
        self.insert_object(id.clone(), super::GeometryObject::Shape(entry));
        self.raycasts.invalidate_shape(&id);
        response
    }

    fn shape_update(&mut self, object: &Map<String, Value>) -> Value {
        let id = match required_string(object, &["id"], "shape.update 需要非空字符串 id") {
            Ok(id) => id,
            Err(message) => return error_response("shape.update", INVALID_PARAMETER, message),
        };
        if self.shape(&id).is_none() {
            return error_response("shape.update", SHAPE_NOT_FOUND, format!("{id} 不存在"));
        }
        let Some(spec) = object.get("spec").and_then(Value::as_object) else {
            return error_response(
                "shape.update",
                INVALID_PARAMETER,
                "shape.update 需要 spec 对象",
            );
        };
        // 先建新、成功后再替换：失败时旧 shape 保持可用（协议 §5）。
        let entry = match build_shape(spec) {
            Ok(entry) => entry,
            Err(error) => return error_response("shape.update", error.code, error.message),
        };
        let response = shape_info("shape.update", &id, &entry);
        self.insert_object(id.clone(), super::GeometryObject::Shape(entry));
        // 几何换了，缓存的求交场景必须作废（协议 §9「在 update 时失效」）。
        self.raycasts.invalidate_shape(&id);
        response
    }

    fn shape_tessellate(&self, object: &Map<String, Value>) -> Value {
        self.tessellate_shape_by_op("shape.tessellate", object)
    }

    pub(crate) fn tessellate_shape_by_op(&self, op: &str, object: &Map<String, Value>) -> Value {
        let id = match required_string(object, &["id"], &format!("{op} 需要非空字符串 id")) {
            Ok(id) => id,
            Err(message) => return error_response(op, INVALID_PARAMETER, message),
        };
        match self.tessellate_shape_output(op, &id, object) {
            Ok(output) => output.into_json(),
            Err(error) => error,
        }
    }

    pub(crate) fn tessellate_shape_output(
        &self,
        op: &str,
        id: &str,
        object: &Map<String, Value>,
    ) -> Result<crate::frame::TessellateOutput, Value> {
        let Some(entry) = self.shape(id) else {
            return Err(error_response(op, SHAPE_NOT_FOUND, format!("{id} 不存在")));
        };
        let options = match mesh_options(object) {
            Ok(options) => options,
            Err(message) => return Err(error_response(op, INVALID_PARAMETER, message)),
        };
        if let Some(brep) = &entry.face {
            let mesh = tessellate_faces(brep, options.mesh);
            let edges = edges_polyline_data(brep, options.chord)
                .map_err(|message| error_response(op, OPERATION_FAILED, message))?;
            return Ok(crate::frame::TessellateOutput {
                op: op.to_string(),
                id: id.to_string(),
                flat: options.flat,
                mesh,
                edges: Some(edges),
                face_count: entry.face_count,
                seam_count: None,
            });
        }
        let edges = if entry.points.is_empty() {
            Vec::new()
        } else {
            vec![crate::frame::EdgePolylineData {
                points: entry.points.clone(),
                face_ids: Vec::new(),
            }]
        };
        Ok(crate::frame::TessellateOutput {
            op: op.to_string(),
            id: id.to_string(),
            flat: options.flat,
            mesh: MeshParts {
                positions: Vec::new(),
                normals: Vec::new(),
                indices: Vec::new(),
                face_of_triangle: Vec::new(),
            },
            edges: Some(edges),
            face_count: entry.face_count,
            seam_count: None,
        })
    }

    fn shape_dispose(&mut self, object: &Map<String, Value>) -> Value {
        let id = match required_string(object, &["id"], "shape.dispose 需要非空字符串 id") {
            Ok(id) => id,
            Err(message) => return error_response("shape.dispose", INVALID_PARAMETER, message),
        };
        let freed = if self.shape(&id).is_some() {
            self.objects.remove(&id).is_some()
        } else {
            false
        };
        self.raycasts.invalidate_shape(&id);
        json!({ "ok": true, "op": "shape.dispose", "id": id, "freed": freed })
    }

    fn next_surface_id(&mut self) -> String {
        loop {
            self.surface_next += 1;
            let id = format!("surface-{}", self.surface_next);
            if !self.objects.contains_key(&id) {
                return id;
            }
        }
    }

    fn next_shape_id(&mut self) -> String {
        loop {
            self.shape_next += 1;
            let id = format!("shape-{}", self.shape_next);
            if !self.objects.contains_key(&id) {
                return id;
            }
        }
    }
}

/* ───────────────────────── 曲面构造 ───────────────────────── */

pub(crate) struct BuiltSurface {
    pub(crate) kind: String,
    pub(crate) brep: Brep,
    pub(crate) bounds: Bounds,
    pub(crate) face_count: usize,
}

pub(crate) fn build_surface(spec: &Map<String, Value>) -> SpecResult<BuiltSurface> {
    let kind = spec
        .get("kind")
        .and_then(Value::as_str)
        .ok_or_else(|| SpecError::invalid("surface.create 的 spec 需要字符串 kind"))?;
    match kind {
        "planar" => {
            let points = points_field(spec, "points", "spec.points", 3)?;
            let tolerance = coplanar_tolerance(&points);
            let brep = planar_face_from_polygon(&points, tolerance).map_err(SpecError::from_ops)?;
            let bounds = points_bounds(&points);
            Ok(BuiltSurface {
                kind: kind.to_string(),
                face_count: brep.faces.len(),
                brep,
                bounds,
            })
        }
        "extrude" => {
            let profile = points_field(spec, "profile", "spec.profile", 3)?;
            let vector = required_array3(spec, &["vector"])
                .map_err(|message| SpecError::invalid(format!("spec.vector 非法：{message}")))?;
            if vector.length() <= 0.0 {
                return Err(SpecError::invalid("extrude.vector 不能是零向量"));
            }
            let curve = closed_polyline(&profile, "spec.profile")?;
            let brep = extrude_surface(&curve, vector).map_err(SpecError::from_ops)?;
            Ok(BuiltSurface {
                kind: kind.to_string(),
                face_count: brep.faces.len(),
                bounds: brep_bounds(&brep),
                brep,
            })
        }
        "revolve" => {
            let profile = points_field(spec, "profile", "spec.profile", 3)?;
            let axis_origin = required_array3(spec, &["axisOrigin"]).map_err(|message| {
                SpecError::invalid(format!("spec.axisOrigin 非法：{message}"))
            })?;
            let axis_direction = required_array3(spec, &["axisDirection"]).map_err(|message| {
                SpecError::invalid(format!("spec.axisDirection 非法：{message}"))
            })?;
            if axis_direction.normalized().is_none() {
                return Err(SpecError::invalid("revolve.axisDirection 不能是零向量"));
            }
            let angle = number_from(
                field(spec, &["angle"])
                    .ok_or_else(|| SpecError::invalid("revolve 缺少 angle（弧度）"))?,
                "spec.angle",
            )
            .map_err(SpecError::invalid)?;
            if angle <= 0.0 || angle > std::f64::consts::TAU + 1e-12 {
                return Err(SpecError::invalid(format!(
                    "angle 必须在 (0, 2π] 内（当前 {angle} rad）"
                )));
            }
            let curve = closed_polyline(&profile, "spec.profile")?;
            let brep = revolve_surface(
                &curve,
                Point3::from_array(axis_origin.to_array()),
                axis_direction,
                angle,
            )
            .map_err(SpecError::from_ops)?;
            Ok(BuiltSurface {
                kind: kind.to_string(),
                face_count: brep.faces.len(),
                bounds: brep_bounds(&brep),
                brep,
            })
        }
        "loft" => {
            let sections = section_list(spec)?;
            let curves: Vec<Curve> = sections
                .iter()
                .enumerate()
                .map(|(index, points)| closed_polyline(points, &format!("spec.sections[{index}]")))
                .collect::<SpecResult<Vec<Curve>>>()?;
            let brep = loft_surface_with_options(&curves, &LoftOptions::default())
                .map_err(SpecError::from_ops)?;
            Ok(BuiltSurface {
                kind: kind.to_string(),
                face_count: brep.faces.len(),
                bounds: brep_bounds(&brep),
                brep,
            })
        }
        "sweep" => {
            let profile = points_field(spec, "profile", "spec.profile", 3)?;
            let path = points_field(spec, "path", "spec.path", 2)?;
            let (path, path_closed) = normalize_open_polyline(path, "spec.path")?;
            let curve = closed_polyline(&profile, "spec.profile")?;
            let rail = Curve::Polyline(PolylineCurve {
                reversed: false,
                points: path,
                closed: path_closed,
            });
            let brep =
                sweep1(&curve, &rail, &SweepOptions::default()).map_err(SpecError::from_ops)?;
            // `sweep1` 对「闭合 profile + 开放轨道」返回带两张平面端盖的**实体**
            // （侧面在 face 0，端盖追加在后）。surface 语义只要侧面：截掉端盖面，
            // 清掉 solid/closed 标志；端盖引用的 loop/trim 留作孤儿对象（与
            // trim/untrim 的既有做法一致，`Brep::validate` 允许）。
            let brep = open_surface(brep);
            Ok(BuiltSurface {
                kind: kind.to_string(),
                face_count: brep.faces.len(),
                bounds: brep_bounds(&brep),
                brep,
            })
        }
        "patch" => {
            let boundaries = required_boundaries(spec)?;
            match boundaries.len() {
                // 2 条边界：直纹面（既有路径不变）。
                2 => {
                    let curves: Vec<Curve> = boundaries
                        .iter()
                        .enumerate()
                        .map(|(index, points)| {
                            open_curve(points, &format!("spec.boundaries[{index}]"))
                        })
                        .collect::<SpecResult<Vec<Curve>>>()?;
                    let counts: Vec<usize> = boundaries.iter().map(Vec::len).collect();
                    let mut options = LoftOptions::default();
                    if counts[0] != counts[1] {
                        // 直纹面允许两条边界点数不同：按参数均匀重采样到统一点数。
                        options.resample = Some(counts[0].max(counts[1]));
                    }
                    let brep = loft_surface_with_options(&curves, &options)
                        .map_err(SpecError::from_ops)?;
                    Ok(BuiltSurface {
                        kind: kind.to_string(),
                        face_count: brep.faces.len(),
                        bounds: brep_bounds(&brep),
                        brep,
                    })
                }
                // 3–4 条边界：Coons 填充面。
                3 | 4 => {
                    let brep = patch_surface(&boundaries).map_err(SpecError::from_patch)?;
                    Ok(BuiltSurface {
                        kind: kind.to_string(),
                        face_count: brep.faces.len(),
                        bounds: brep_bounds(&brep),
                        brep,
                    })
                }
                count => Err(SpecError::invalid(format!(
                    "patch 需要 2–4 条边界折线（当前 {count} 条）；2 条建直纹面，3–4 条建填充面"
                ))),
            }
        }
        other => Err(SpecError::unsupported(format!(
            "不支持的 surface kind：{other:?}（支持 planar/extrude/revolve/loft/sweep/patch）"
        ))),
    }
}

/* ───────────────────────── 形状构造 ───────────────────────── */

fn build_shape(spec: &Map<String, Value>) -> SpecResult<ShapeEntry> {
    let kind = spec
        .get("kind")
        .and_then(Value::as_str)
        .ok_or_else(|| SpecError::invalid("shape.create 的 spec 需要字符串 kind"))?;
    match kind {
        "vertex" => {
            let point = required_array3(spec, &["point"])
                .map_err(|message| SpecError::invalid(format!("spec.point 非法：{message}")))?;
            let point = Point3::from_array(point.to_array());
            Ok(ShapeEntry {
                kind: ShapeKind::Vertex,
                points: vec![point],
                face: None,
                bounds: points_bounds(&[point]),
                face_count: 0,
                length: None,
                area: None,
            })
        }
        "edge" => {
            let start = required_array3(spec, &["start"])
                .map_err(|message| SpecError::invalid(format!("spec.start 非法：{message}")))?;
            let end = required_array3(spec, &["end"])
                .map_err(|message| SpecError::invalid(format!("spec.end 非法：{message}")))?;
            let start = Point3::from_array(start.to_array());
            let end = Point3::from_array(end.to_array());
            let length = start.distance_to(end);
            if length <= 0.0 {
                return Err(SpecError::invalid("edge 的起点与终点不能重合（零长边）"));
            }
            Ok(ShapeEntry {
                kind: ShapeKind::Edge,
                points: vec![start, end],
                face: None,
                bounds: points_bounds(&[start, end]),
                face_count: 0,
                length: Some(length),
                area: None,
            })
        }
        "polyline" => {
            let closed = match field(spec, &["closed"]) {
                Some(Value::Bool(closed)) => *closed,
                Some(_) => return Err(SpecError::invalid("spec.closed 必须是布尔值")),
                None => false,
            };
            let points = points_field(spec, "points", "spec.points", if closed { 3 } else { 2 })?;
            let points = normalize_linestring(points, closed, "spec.points")?;
            let length = polyline_length(&points, closed);
            Ok(ShapeEntry {
                kind: ShapeKind::Polyline,
                bounds: points_bounds(&points),
                points,
                face: None,
                face_count: 0,
                length: Some(length),
                area: None,
            })
        }
        "face" => {
            let points = points_field(spec, "points", "spec.points", 3)?;
            let tolerance = coplanar_tolerance(&points);
            let brep = planar_face_from_polygon(&points, tolerance).map_err(SpecError::from_ops)?;
            let area = face_area(&brep, 0, tolerance.max(1e-12)).map_err(SpecError::from_ops)?;
            Ok(ShapeEntry {
                kind: ShapeKind::Face,
                bounds: points_bounds(&points),
                points,
                face: Some(brep),
                face_count: 1,
                length: None,
                area: Some(area),
            })
        }
        other => Err(SpecError::unsupported(format!(
            "不支持的 shape kind：{other:?}（支持 vertex/edge/polyline/face）"
        ))),
    }
}

/* ───────────────────────── JSON 输出 ───────────────────────── */

fn shape_info(op: &str, id: &str, entry: &ShapeEntry) -> Value {
    let mut value = json!({
        "ok": true,
        "op": op,
        "id": id,
        "kind": entry.kind.name(),
        "bounds": bounds_json(&entry.bounds),
        "faceCount": entry.face_count,
    });
    if let Some(length) = entry.length {
        value["length"] = json!(length);
    }
    if let Some(area) = entry.area {
        value["area"] = json!(area);
    }
    value
}

pub(crate) fn bounds_json(bounds: &Bounds) -> Value {
    if bounds.is_empty() {
        json!({ "min": [0.0, 0.0, 0.0], "max": [0.0, 0.0, 0.0] })
    } else {
        json!({
            "min": bounds.min.to_array(),
            "max": bounds.max.to_array(),
        })
    }
}

/* ───────────────────────── 网格 ───────────────────────── */

pub(crate) struct MeshParts {
    pub(crate) positions: Vec<Point3>,
    pub(crate) normals: Vec<Vec3>,
    pub(crate) indices: Vec<[u32; 3]>,
    pub(crate) face_of_triangle: Vec<usize>,
}

impl MeshParts {
    pub(crate) fn to_json(
        &self,
        op: &str,
        id: &str,
        flat: bool,
        edges: Option<Vec<Value>>,
        face_count: usize,
        seam_count: Option<usize>,
    ) -> Value {
        let mut response = if flat {
            let flat_positions: Vec<f64> = self
                .positions
                .iter()
                .flat_map(|p| [p.x, p.y, p.z])
                .collect();
            let flat_normals: Vec<f64> =
                self.normals.iter().flat_map(|n| [n.x, n.y, n.z]).collect();
            let flat_indices: Vec<u32> = self
                .indices
                .iter()
                .flat_map(|t| [t[0], t[1], t[2]])
                .collect();
            json!({
                "ok": true,
                "op": op,
                "id": id,
                "flat": true,
                "positions": flat_positions,
                "normals": flat_normals,
                "indices": flat_indices,
                "faceOfTriangle": &self.face_of_triangle,
                "faceCount": face_count,
            })
        } else {
            json!({
                "ok": true,
                "op": op,
                "id": id,
                "positions": &self.positions,
                "normals": &self.normals,
                "indices": &self.indices,
                "faceOfTriangle": &self.face_of_triangle,
                "faceCount": face_count,
            })
        };
        if let Some(map) = response.as_object_mut() {
            if let Some(edges) = edges {
                map.insert("edges".to_string(), Value::Array(edges));
            }
            if let Some(seam_count) = seam_count {
                map.insert("seamCount".to_string(), json!(seam_count));
            }
        }
        response
    }
}

/// 单次整体三角化（直接由 `geom-mesh` 输出 `face_of_triangle`，消除逐面克隆拼接）。
pub(crate) fn tessellate_faces(brep: &Brep, options: TessellationOptions) -> MeshParts {
    let result = tessellate(brep, options);
    MeshParts {
        positions: result.mesh.positions,
        normals: result.mesh.normals,
        indices: result.mesh.indices,
        face_of_triangle: result.face_of_triangle,
    }
}

pub(crate) fn edges_polyline_data(
    brep: &Brep,
    chord: f64,
) -> Result<Vec<crate::frame::EdgePolylineData>, String> {
    let mut edges = Vec::with_capacity(brep.edges.len());
    for edge in 0..brep.edges.len() {
        let points = safe_edge_polyline(brep, edge, chord)?;
        if points.is_empty() {
            continue;
        }
        edges.push(crate::frame::EdgePolylineData {
            points,
            face_ids: edge_face_ids(brep, edge),
        });
    }
    Ok(edges)
}

pub(crate) fn edges_json(brep: &Brep, chord: f64) -> Result<Vec<Value>, String> {
    Ok(edges_polyline_data(brep, chord)?
        .into_iter()
        .map(|edge| {
            json!({
                "points": edge.points,
                "faceIds": edge.face_ids,
            })
        })
        .collect())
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

/* ───────────────────────── 参数解析 ───────────────────────── */

pub(crate) struct MeshOptions {
    pub(crate) mesh: TessellationOptions,
    pub(crate) chord: f64,
    pub(crate) flat: bool,
}

pub(crate) fn mesh_options(object: &Map<String, Value>) -> Result<MeshOptions, String> {
    let mut mesh = TessellationOptions::default();
    let mut flat = object.get("flat").and_then(Value::as_bool).unwrap_or(false);
    if let Some(value) = field(object, &["options"]) {
        let Some(options) = value.as_object() else {
            return Err("options 必须是 JSON 对象".to_string());
        };
        if let Some(value) = field(options, &["chord", "deflection"]) {
            mesh.deflection = positive(number_from(value, "options.chord")?, "options.chord")?;
        }
        if let Some(value) = field(options, &["angle"]) {
            mesh.angle = positive(number_from(value, "options.angle")?, "options.angle")?;
        }
        if let Some(value) = field(options, &["maxTriangles", "max_triangles"]) {
            let number = number_from(value, "options.maxTriangles")?;
            if number < 1.0 || number.fract() != 0.0 || number > usize::MAX as f64 {
                return Err("options.maxTriangles 必须是正整数".to_string());
            }
            mesh.max_triangles = number as usize;
        }
        if let Some(value) = options.get("flat") {
            flat = value
                .as_bool()
                .ok_or_else(|| "options.flat 必须是布尔值".to_string())?;
        }
    }
    Ok(MeshOptions {
        chord: mesh.deflection,
        mesh,
        flat,
    })
}

fn point3(value: &Value, name: &str) -> SpecResult<Point3> {
    let vector = array3_from(value, name).map_err(SpecError::invalid)?;
    Ok(Point3::from_array(vector.to_array()))
}

/// 点列（最少 `minimum` 点）。
fn points_value(value: &Value, field_name: &str, minimum: usize) -> SpecResult<Vec<Point3>> {
    let Some(items) = value.as_array() else {
        return Err(SpecError::invalid(format!(
            "{field_name} 必须是点列（数组的数组）"
        )));
    };
    if items.len() < minimum {
        return Err(SpecError::invalid(format!(
            "{field_name} 至少需要 {minimum} 个点（当前 {} 个）",
            items.len()
        )));
    }
    let mut points = Vec::with_capacity(items.len());
    for (index, item) in items.iter().enumerate() {
        points.push(point3(item, &format!("{field_name}[{index}]"))?);
    }
    Ok(points)
}

/// 从 spec 对象里取一个点列字段。
fn points_field(
    spec: &Map<String, Value>,
    key: &str,
    field_name: &str,
    minimum: usize,
) -> SpecResult<Vec<Point3>> {
    let Some(value) = spec.get(key) else {
        return Err(SpecError::invalid(format!("缺少参数 {field_name}")));
    };
    points_value(value, field_name, minimum)
}

fn required_boundaries(spec: &Map<String, Value>) -> SpecResult<Vec<Vec<Point3>>> {
    let Some(value) = spec.get("boundaries") else {
        return Err(SpecError::invalid("缺少参数 spec.boundaries"));
    };
    let Some(items) = value.as_array() else {
        return Err(SpecError::invalid(
            "spec.boundaries 必须是边界折线数组（数组的数组的数组）",
        ));
    };
    let mut boundaries = Vec::with_capacity(items.len());
    for (index, item) in items.iter().enumerate() {
        let field_name = format!("spec.boundaries[{index}]");
        let points = points_value(item, &field_name, 2)?;
        let scale = coordinate_scale(&points);
        let tolerance = scale * 1e-12;
        if points[0].distance_to(points[points.len() - 1]) <= tolerance {
            return Err(SpecError::invalid(format!(
                "patch 的单条边界折线不能自身闭合（{field_name} 首尾点相同）"
            )));
        }
        ensure_no_duplicate_points(&points, &field_name)?;
        boundaries.push(points);
    }
    Ok(boundaries)
}

/// loft 截面：≥2 个，且每个截面点数一致（协议 §4）。
fn section_list(spec: &Map<String, Value>) -> SpecResult<Vec<Vec<Point3>>> {
    let Some(value) = field(spec, &["sections"]) else {
        return Err(SpecError::invalid("缺少参数 spec.sections"));
    };
    let Some(items) = value.as_array() else {
        return Err(SpecError::invalid("spec.sections 必须是截面数组"));
    };
    if items.len() < 2 {
        return Err(SpecError::invalid(format!(
            "loft 至少需要 2 个截面（当前 {} 个）",
            items.len()
        )));
    }
    let mut sections = Vec::with_capacity(items.len());
    for (index, item) in items.iter().enumerate() {
        let field_name = format!("spec.sections[{index}]");
        let Some(points) = item.as_array() else {
            return Err(SpecError::invalid(format!("{field_name} 必须是点列")));
        };
        let mut parsed = Vec::with_capacity(points.len());
        for (position, point) in points.iter().enumerate() {
            parsed.push(point3(point, &format!("{field_name}[{position}]"))?);
        }
        if parsed.len() < 3 {
            return Err(SpecError::invalid(format!(
                "{field_name} 至少需要 3 个点（当前 {} 个）",
                parsed.len()
            )));
        }
        sections.push(parsed);
    }
    let expected = sections[0].len();
    for (index, section) in sections.iter().enumerate().skip(1) {
        if section.len() != expected {
            return Err(SpecError::invalid(format!(
                "loft 各截面点数必须一致（第 0 个截面 {expected} 点，第 {index} 个截面 {} 点）",
                section.len()
            )));
        }
    }
    Ok(sections)
}

/* ───────────────────────── 几何校验 ───────────────────────── */

fn coordinate_scale(points: &[Point3]) -> f64 {
    let mut scale = 1.0_f64;
    for point in points {
        scale = scale.max(point.x.abs());
        scale = scale.max(point.y.abs());
        scale = scale.max(point.z.abs());
    }
    scale
}

fn coplanar_tolerance(points: &[Point3]) -> f64 {
    (coordinate_scale(points) * 1e-9).max(1e-12)
}

fn points_bounds(points: &[Point3]) -> Bounds {
    let Some(first) = points.first() else {
        return Bounds::empty();
    };
    let mut bounds = Bounds {
        min: *first,
        max: *first,
    };
    for point in points.iter().skip(1) {
        bounds.min = Point3::new(
            bounds.min.x.min(point.x),
            bounds.min.y.min(point.y),
            bounds.min.z.min(point.z),
        );
        bounds.max = Point3::new(
            bounds.max.x.max(point.x),
            bounds.max.y.max(point.y),
            bounds.max.z.max(point.z),
        );
    }
    bounds
}

/// 闭合多边形：校验点数、不重复首点、无重复点，返回闭合折线曲线。
fn closed_polyline(points: &[Point3], field_name: &str) -> SpecResult<Curve> {
    if points.len() < 3 {
        return Err(SpecError::invalid(format!(
            "{field_name} 至少需要 3 个点（当前 {} 个）",
            points.len()
        )));
    }
    let scale = coordinate_scale(points);
    let tolerance = scale * 1e-12;
    if points[0].distance_to(points[points.len() - 1]) <= tolerance {
        return Err(SpecError::invalid(format!(
            "{field_name} 不需要重复首点；内核会自动补闭合段"
        )));
    }
    ensure_no_duplicate_points(points, field_name)?;
    if polygon_normal(points).is_none() {
        return Err(SpecError::invalid(format!(
            "{field_name} 的点共线，围不出有面积的多边形"
        )));
    }
    Ok(Curve::Polyline(PolylineCurve {
        reversed: false,
        points: points.to_vec(),
        closed: true,
    }))
}

fn ensure_no_duplicate_points(points: &[Point3], field_name: &str) -> SpecResult<()> {
    for index in 0..points.len() {
        for other in (index + 1)..points.len() {
            if points[index].distance_to(points[other]) <= 0.0 {
                return Err(SpecError::invalid(format!(
                    "{field_name} 的点不能重复（{field_name}[{other}] 与前面的点重合）"
                )));
            }
        }
    }
    Ok(())
}

/// 轮廓的第一个非零叉积法向（全部共线时返回 `None`）。
fn polygon_normal(points: &[Point3]) -> Option<Vec3> {
    let origin = points.first()?;
    for index in 1..points.len() {
        let first = points[index] - *origin;
        if first.length() <= 0.0 {
            continue;
        }
        for other in points.iter().skip(index + 1) {
            let normal = first.cross(*other - *origin);
            if let Some(normal) = normal.normalized() {
                return Some(normal);
            }
        }
    }
    None
}

/// 线状点列：首尾不重复（按需剥离）、相邻不重合。
fn normalize_linestring(
    points: Vec<Point3>,
    closed: bool,
    field_name: &str,
) -> SpecResult<Vec<Point3>> {
    let scale = coordinate_scale(&points);
    let tolerance = scale * 1e-12;
    if closed && points.len() >= 2 && points[0].distance_to(points[points.len() - 1]) <= tolerance {
        return Err(SpecError::invalid(format!(
            "闭合 {field_name} 不需要重复首点；内核会自动补闭合段"
        )));
    }
    ensure_no_duplicate_points(&points, field_name)?;
    // 相邻点重合（零长段）会让采样/长度失去意义，明确报错。
    for index in 1..points.len() {
        if points[index - 1].distance_to(points[index]) <= 0.0 {
            return Err(SpecError::invalid(format!(
                "{field_name} 相邻点不能重合（{field_name}[{index}] 与前一点相同）"
            )));
        }
    }
    Ok(points)
}

/// 开放折线（patch 边界 / 扫掠路径）：≥2 点；首尾重合按闭合处理。
fn normalize_open_polyline(
    mut points: Vec<Point3>,
    field_name: &str,
) -> SpecResult<(Vec<Point3>, bool)> {
    if points.len() < 2 {
        return Err(SpecError::invalid(format!(
            "{field_name} 至少需要 2 个点（当前 {} 个）",
            points.len()
        )));
    }
    let scale = coordinate_scale(&points);
    let tolerance = scale * 1e-12;
    let closed = points[0].distance_to(points[points.len() - 1]) <= tolerance;
    if closed {
        points.pop();
        if points.len() < 2 {
            return Err(SpecError::invalid(format!(
                "{field_name} 闭合后不足 2 个点，无法构成折线"
            )));
        }
    }
    ensure_no_duplicate_points(&points, field_name)?;
    for index in 1..points.len() {
        if points[index - 1].distance_to(points[index]) <= 0.0 {
            return Err(SpecError::invalid(format!(
                "{field_name} 相邻点不能重合（{field_name}[{index}] 与前一点相同）"
            )));
        }
    }
    Ok((points, closed))
}

fn open_curve(points: &[Point3], field_name: &str) -> SpecResult<Curve> {
    let (points, closed) = normalize_open_polyline(points.to_vec(), field_name)?;
    if points.len() < 2 {
        return Err(SpecError::invalid(format!(
            "{field_name} 至少需要 2 个点（当前 {} 个）",
            points.len()
        )));
    }
    Ok(Curve::Polyline(PolylineCurve {
        reversed: false,
        points,
        closed,
    }))
}

fn polyline_length(points: &[Point3], closed: bool) -> f64 {
    let mut length = 0.0;
    for pair in points.windows(2) {
        length += pair[0].distance_to(pair[1]);
    }
    if closed && points.len() > 1 {
        length += points[points.len() - 1].distance_to(points[0]);
    }
    length
}

/// 把 `sweep1` 的封盖实体降为开放曲面：只保留侧面（face 0）。
fn open_surface(mut brep: Brep) -> Brep {
    if brep.faces.len() > 1 && brep.flags.solid {
        brep.faces.truncate(1);
        brep.shells.clear();
        brep.flags.solid = false;
        brep.flags.closed = false;
    }
    brep
}

pub(crate) fn surface_area(brep: &Brep) -> Result<f64, OpsError> {
    let bounds = brep_bounds(brep);
    let scale = if bounds.is_empty() {
        1.0
    } else {
        bounds.size().length().max(1.0)
    };
    let tolerance = (scale * 1e-9).max(1e-12);
    let mut total = 0.0;
    for face in 0..brep.faces.len() {
        total += face_area(brep, face, tolerance)?;
    }
    Ok(total)
}
