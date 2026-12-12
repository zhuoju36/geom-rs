//! 射线 op（协议 §9）：`body.raycast` / `shape.raycast` 与按 id 的场景缓存。
//!
//! ## 契约口径（`audit-reports/geom-curve-surface-protocol.md` §9）
//!
//! - `direction` 不必归一，sidecar 归一；**零/非有限方向 → `invalid-parameter`**，
//!   不是 `hit:null`（与 `geom_ops::raycast_brep` 的 `DegenerateRay` 同口径）；
//! - 无交 → `{"ok":true,"hit":null}`，不是错误；
//! - `face` 是 `brep.faces` 的 0 基下标（与 `faceOfTriangle` 同口径），
//!   `distance` 是沿归一化方向的米数：`point = origin + normalize(direction) * distance`；
//! - `normal` 未定向（平面取曲面法线、三角化面取命中三角形法线）；
//! - `vertex` / `edge` / `polyline` 形状**一律 `hit:null`**，但零方向仍然
//!   `invalid-parameter`（bio wasm 的既有口径）；只有 `face` 形状走求交。
//!
//! ## 缓存
//!
//! [`geom_ops::RaycastScene`] 按 id 缓存：冷启动要为非平面面三角化（实测
//! 41–55 ms），复用后只做 AABB 剪枝 + 求交（13.7k 三角面约 130–160 µs）。
//! 失效点是几何**被替换**的全部入口：实体 `create` / `boolean` / `transform` /
//! `dispose`，形状 `shape.create` / `shape.update` / `shape.dispose`；实体表项
//! 一旦建立就不会原地修改（transform/boolean 产生新 id），所以缓存不会指向旧
//! 几何。缓存**不参与结果语义**：命中路径与 `raycast_brep` 的冷启动完全一致，
//! 只是省掉重建场景（`tests/model_raycast.rs` 有「缓存命中 ≡ 冷启动」与
//! 「update 后命中随新几何变化」两条证据）。

use std::collections::HashMap;

use geom_core::math::{Point3, Vec3};
use geom_ops::{RayHit, RaycastScene};
use serde_json::{json, Map, Value};

use super::surface_shape::ShapeKind;
use super::{
    error_response, required_array3, required_string, Session, BODY_NOT_FOUND, BREP_NOT_FOUND,
    INVALID_PARAMETER, OPERATION_FAILED, SHAPE_NOT_FOUND, SURFACE_NOT_FOUND,
};

/// 会话里的射线场景缓存：实体与形状各一张表（两侧 id 命名空间互不影响）。
#[derive(Default)]
pub(crate) struct RaycastCache {
    bodies: HashMap<String, RaycastScene>,
    shapes: HashMap<String, RaycastScene>,
}

impl RaycastCache {
    /// 实体 id 的几何变了（create/boolean/transform/dispose）→ 丢掉场景。
    pub(crate) fn invalidate_body(&mut self, id: &str) {
        self.bodies.remove(id);
    }

    /// 形状 id 的几何变了（create/update/dispose）→ 丢掉场景。
    pub(crate) fn invalidate_shape(&mut self, id: &str) {
        self.shapes.remove(id);
    }
}

impl Session {
    /// 统一 `raycast` 入口：从统一对象表按句柄类型自动分派。
    pub(crate) fn raycast(&mut self, object: &Map<String, Value>) -> Value {
        const OP: &str = "raycast";
        let id = match required_string(object, &["id"], "raycast 需要非空字符串 id") {
            Ok(id) => id,
            Err(message) => return error_response(OP, INVALID_PARAMETER, message),
        };
        enum Kind {
            Body,
            Shape,
            Brep(Box<geom_core::brep::Brep>),
        }
        let found = match self.objects.get(&id) {
            Some(super::GeometryObject::Body(_)) => Some(Kind::Body),
            Some(super::GeometryObject::Shape(_)) => Some(Kind::Shape),
            Some(super::GeometryObject::Brep(brep)) => Some(Kind::Brep(Box::new(brep.clone()))),
            Some(super::GeometryObject::Surface(entry)) => {
                Some(Kind::Brep(Box::new(entry.brep.clone())))
            }
            None => None,
        };
        match found {
            Some(Kind::Body) => return self.raycast_body_by_op(OP, &id, object),
            Some(Kind::Shape) => return self.raycast_shape_by_op(OP, &id, object),
            Some(Kind::Brep(brep)) => return raycast_brep_by_op(OP, &brep, object),
            None => {}
        }
        let code = if id.starts_with("shape-") {
            SHAPE_NOT_FOUND
        } else if id.starts_with("brep-") {
            BREP_NOT_FOUND
        } else if id.starts_with("surface-") {
            SURFACE_NOT_FOUND
        } else {
            BODY_NOT_FOUND
        };
        error_response(OP, code, format!("{id} 不存在"))
    }

    pub(crate) fn body_raycast(&mut self, object: &Map<String, Value>) -> Value {
        let id = match required_string(object, &["id"], "body.raycast 需要非空字符串 id") {
            Ok(id) => id,
            Err(message) => return error_response("body.raycast", INVALID_PARAMETER, message),
        };
        self.raycast_body_by_op("body.raycast", &id, object)
    }

    fn raycast_body_by_op(&mut self, op: &str, id: &str, object: &Map<String, Value>) -> Value {
        let Some(body) = self.body(id) else {
            return error_response(op, BODY_NOT_FOUND, format!("{id} 不存在"));
        };
        let (origin, direction) = match ray_parameters(object, op) {
            Ok(ray) => ray,
            Err(response) => return response,
        };
        if !self.raycasts.bodies.contains_key(id) {
            // 冷启动：按默认选项（包围盒对角线 1e-3 弦高）建一次场景。
            let scene = RaycastScene::new(body);
            self.raycasts.bodies.insert(id.to_string(), scene);
        }
        let Some(scene) = self.raycasts.bodies.get(id) else {
            return error_response(op, OPERATION_FAILED, "射线场景缓存异常：刚插入的场景不可见");
        };
        let hit = match scene.raycast(origin, direction) {
            Ok(hit) => hit,
            Err(_) => {
                // 方向已在 `ray_parameters` 里校验；这里只做防御性映射。
                return error_response(op, INVALID_PARAMETER, "direction 不能是零向量或非有限向量");
            }
        };
        json!({ "ok": true, "op": op, "hit": hit_json(hit.as_ref()) })
    }

    pub(crate) fn shape_raycast(&mut self, object: &Map<String, Value>) -> Value {
        let id = match required_string(object, &["id"], "shape.raycast 需要非空字符串 id") {
            Ok(id) => id,
            Err(message) => return error_response("shape.raycast", INVALID_PARAMETER, message),
        };
        self.raycast_shape_by_op("shape.raycast", &id, object)
    }

    fn raycast_shape_by_op(&mut self, op: &str, id: &str, object: &Map<String, Value>) -> Value {
        let Some(entry) = self.shape(id) else {
            return error_response(op, SHAPE_NOT_FOUND, format!("{id} 不存在"));
        };
        // 线状 shape 也先校验方向：零方向是参数错误，不是"没命中"（协议 §9）。
        let (origin, direction) = match ray_parameters(object, op) {
            Ok(ray) => ray,
            Err(response) => return response,
        };
        if entry.kind != ShapeKind::Face {
            return json!({ "ok": true, "op": op, "hit": null });
        }
        let Some(brep) = entry.face.as_ref() else {
            return json!({ "ok": true, "op": op, "hit": null });
        };
        if !self.raycasts.shapes.contains_key(id) {
            let scene = RaycastScene::new(brep);
            self.raycasts.shapes.insert(id.to_string(), scene);
        }
        let Some(scene) = self.raycasts.shapes.get(id) else {
            return error_response(op, OPERATION_FAILED, "射线场景缓存异常：刚插入的场景不可见");
        };
        let hit = match scene.raycast(origin, direction) {
            Ok(hit) => hit,
            Err(_) => {
                return error_response(op, INVALID_PARAMETER, "direction 不能是零向量或非有限向量");
            }
        };
        json!({ "ok": true, "op": op, "hit": hit_json(hit.as_ref()) })
    }
}

fn raycast_brep_by_op(
    op: &str,
    brep: &geom_core::brep::Brep,
    object: &Map<String, Value>,
) -> Value {
    let (origin, direction) = match ray_parameters(object, op) {
        Ok(ray) => ray,
        Err(response) => return response,
    };
    let scene = RaycastScene::new(brep);
    let hit = match scene.raycast(origin, direction) {
        Ok(hit) => hit,
        Err(_) => {
            return error_response(op, INVALID_PARAMETER, "direction 不能是零向量或非有限向量");
        }
    };
    json!({ "ok": true, "op": op, "hit": hit_json(hit.as_ref()) })
}

/// 命中 → 协议 §9 的 `hit` 对象；无交 → JSON `null`。
///
/// `RayHit::normal` 是 `Option<Vec3>`（为将来无解析法线的路径保留）；当前实现
/// 的解析平面与三角化路径都给出 `Some`，`None` 时如实写 `null`，不伪造法线。
fn hit_json(hit: Option<&RayHit>) -> Value {
    match hit {
        None => Value::Null,
        Some(hit) => json!({
            "face": hit.face,
            "point": hit.point.to_array(),
            "distance": hit.distance,
            "normal": hit.normal.map(|normal| normal.to_array()),
        }),
    }
}

/// 请求里的 `origin` / `direction`；非有限或零方向 → `invalid-parameter`。
fn ray_parameters(object: &Map<String, Value>, op: &str) -> Result<(Point3, Vec3), Value> {
    let origin = required_array3(object, &["origin"]).map_err(|message| {
        error_response(op, INVALID_PARAMETER, format!("origin 非法：{message}"))
    })?;
    let direction = required_array3(object, &["direction"]).map_err(|message| {
        error_response(op, INVALID_PARAMETER, format!("direction 非法：{message}"))
    })?;
    if direction.normalized().is_none() {
        return Err(error_response(
            op,
            INVALID_PARAMETER,
            "direction 不能是零向量或非有限向量",
        ));
    }
    Ok((Point3::from_array(origin.to_array()), direction))
}
