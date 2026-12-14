//! `geom-sidecar --model` 的多边形网格 `mesh.*` op 族（ADR-0069 M1）。
//!
//! 维护独立句柄命名空间 `mesh-N → MeshEntry`（从 1 递增，dispose 后不回收），
//! 与 `body-N` / `curve-N` / `surface-N` / `shape-N` / `brep-N` 并列。
//!
//! 支持 op：
//! - `mesh.create`：支持 `faces` / CSR（`faceOffsets`+`faceVertices` 或 base64）/
//!   `format:"obj"|"ply" + content` 构造多边形网格（`3..=N` 边，可选 `cornerNormals`）；
//! - `mesh.query`：顶点/面/三/四/n-gon/多边形边计数、包围盒、表面积、有符号体积、
//!   流形/闭合拓扑统计与 `triCacheHash`；
//! - `mesh.tessellate`：按 `TriCache` 展开渲染缓冲，支持 JSON（含 `flat:true`）与
//!   `--frame` `BIOF` 二进制帧，返回 `faceOfTriangle` 与 `polyEdges`；
//! - `mesh.capture` / `mesh.restore`：无损 CSR 快照（`codec: "geom-poly@1"`），保持
//!   任意 `N`-gon 拓扑与 `cornerNormals`；
//! - `mesh.export`：直接输出无损 `.obj` 或 `.ply` 文本；
//! - `mesh.dispose`：幂等释放句柄。

use std::collections::HashMap;

use geom_poly::{
    parse_obj, parse_ply, validate_poly_mesh, write_obj, write_ply, PolyHalfEdge, PolyMesh,
    TriCache,
};
use serde_json::{json, Map, Value};

use crate::base64;
use crate::frame::FramePayload;
use crate::model::{
    error_response, required_string, INVALID_PARAMETER, INVALID_PAYLOAD, OPERATION_FAILED,
    UNSUPPORTED_CODEC, UNSUPPORTED_KIND,
};

pub(crate) const MESH_NOT_FOUND: &str = "mesh-not-found";
pub(crate) const MESH_CODEC: &str = "geom-poly@1";

/// 多边形网格会话条目：真拓扑 + 已验证 `TriCache`。
pub(crate) struct MeshEntry {
    pub(crate) mesh: PolyMesh,
    pub(crate) tri_cache: TriCache,
}

impl MeshEntry {
    fn from_poly_mesh(mesh: PolyMesh) -> Result<Self, String> {
        validate_poly_mesh(&mesh).map_err(|err| err.to_string())?;
        let tri_cache = TriCache::build(&mesh).map_err(|err| err.to_string())?;
        Ok(Self { mesh, tri_cache })
    }

    fn summary(&self) -> Value {
        let counts = self.mesh.counts();
        json!({
            "vertexCount": counts.vertex_count,
            "faceCount": counts.face_count,
            "triangleCount": self.tri_cache.indices.len(),
            "polyEdgeCount": self.tri_cache.poly_edges.len(),
            "triFaceCount": counts.triangle_face_count,
            "quadCount": counts.quad_face_count,
            "nGonCount": counts.ngon_face_count,
            "hasCornerNormals": self.mesh.corner_normals.is_some(),
            "triCacheHash": format_hash_hex(self.tri_cache.hash_u64()),
        })
    }
}

/// 多边形网格会话表（`mesh-N → MeshEntry`，id 从 1 递增）。
#[derive(Default)]
pub(crate) struct MeshTable {
    entries: HashMap<String, MeshEntry>,
    next: u64,
}

impl MeshTable {
    pub(crate) fn len(&self) -> usize {
        self.entries.len()
    }

    fn allocate(&mut self, entry: MeshEntry) -> String {
        self.next += 1;
        let id = format!("mesh-{}", self.next);
        self.entries.insert(id.clone(), entry);
        id
    }

    pub(crate) fn get(&self, id: &str) -> Option<&MeshEntry> {
        self.entries.get(id)
    }

    pub(crate) fn remove(&mut self, id: &str) -> bool {
        self.entries.remove(id).is_some()
    }

    pub(crate) fn dispatch(&mut self, op: &str, object: &Map<String, Value>) -> Value {
        match op {
            "mesh.create" => self.create(object),
            "mesh.query" => self.query(object),
            "mesh.tessellate" => self.tessellate(object),
            "mesh.capture" => self.capture(object),
            "mesh.restore" => self.restore(object),
            "mesh.export" => self.export(object),
            "mesh.dispose" => self.dispose(object),
            _ => error_response(
                op,
                INVALID_PARAMETER,
                format!(
                    "未知 mesh op：{op:?}（支持 mesh.create / mesh.query / mesh.tessellate / \
                     mesh.capture / mesh.restore / mesh.export / mesh.dispose）"
                ),
            ),
        }
    }

    pub(crate) fn tessellate_frame(&self, object: &Map<String, Value>) -> FramePayload {
        const OP: &str = "mesh.tessellate";
        let (id, entry) = match self.entry_from(object, OP) {
            Ok(pair) => pair,
            Err(err) => return FramePayload::json(err),
        };
        let (buffers, poly_edges) = match render_buffers_with_poly_edges(entry) {
            Ok(pair) => pair,
            Err(err) => {
                return FramePayload::json(error_response(OP, OPERATION_FAILED, err));
            }
        };

        let pos_floats = buffers.positions.len() * 3;
        let norm_floats = buffers.normals.len() * 3;
        let index_ints = buffers.indices.len() * 3;
        let face_tri_ints = buffers.face_of_triangle.len();
        let poly_edge_ints = poly_edges.len() * 2;
        let total_words = pos_floats + norm_floats + index_ints + face_tri_ints + poly_edge_ints;
        let mut bin = Vec::with_capacity(total_words * 4);

        for p in &buffers.positions {
            bin.extend_from_slice(&(p[0] as f32).to_le_bytes());
            bin.extend_from_slice(&(p[1] as f32).to_le_bytes());
            bin.extend_from_slice(&(p[2] as f32).to_le_bytes());
        }
        for n in &buffers.normals {
            bin.extend_from_slice(&(n[0] as f32).to_le_bytes());
            bin.extend_from_slice(&(n[1] as f32).to_le_bytes());
            bin.extend_from_slice(&(n[2] as f32).to_le_bytes());
        }
        for tri in &buffers.indices {
            bin.extend_from_slice(&tri[0].to_le_bytes());
            bin.extend_from_slice(&tri[1].to_le_bytes());
            bin.extend_from_slice(&tri[2].to_le_bytes());
        }
        for &face in &buffers.face_of_triangle {
            bin.extend_from_slice(&face.to_le_bytes());
        }
        for edge in &poly_edges {
            bin.extend_from_slice(&edge[0].to_le_bytes());
            bin.extend_from_slice(&edge[1].to_le_bytes());
        }

        let counts = entry.mesh.counts();
        FramePayload {
            meta: json!({
                "ok": true,
                "op": OP,
                "id": id,
                "faceCount": counts.face_count,
                "quadCount": counts.quad_face_count,
                "nGonCount": counts.ngon_face_count,
                "triCacheHash": format_hash_hex(entry.tri_cache.hash_u64()),
                "binaryMesh": {
                    "positionsFloats": pos_floats,
                    "normalsFloats": norm_floats,
                    "indicesInts": index_ints,
                    "faceOfTriangleInts": face_tri_ints,
                    "polyEdgesInts": poly_edge_ints,
                },
            }),
            bin,
        }
    }

    fn entry_from<'a>(
        &'a self,
        object: &Map<String, Value>,
        op: &str,
    ) -> Result<(String, &'a MeshEntry), Value> {
        let id = required_string(object, &["id"], &format!("{op} 需要非空字符串 id"))
            .map_err(|msg| error_response(op, INVALID_PARAMETER, msg))?;
        let entry = self
            .get(&id)
            .ok_or_else(|| error_response(op, MESH_NOT_FOUND, format!("mesh {id:?} 不存在")))?;
        Ok((id, entry))
    }

    fn create(&mut self, object: &Map<String, Value>) -> Value {
        const OP: &str = "mesh.create";
        let mesh = if object.contains_key("format") || object.contains_key("content") {
            let format = match required_string(
                object,
                &["format"],
                "mesh.create 导入文本网格时需要字符串 format",
            ) {
                Ok(fmt) => fmt,
                Err(msg) => return error_response(OP, INVALID_PARAMETER, msg),
            };
            let content = match object.get("content").and_then(Value::as_str) {
                Some(text) => text,
                None => {
                    return error_response(
                        OP,
                        INVALID_PARAMETER,
                        "mesh.create 导入文本网格时需要字符串 content",
                    )
                }
            };
            match format.to_ascii_lowercase().as_str() {
                "obj" => match parse_obj(content) {
                    Ok(mesh) => mesh,
                    Err(err) => return error_response(OP, INVALID_PAYLOAD, err.to_string()),
                },
                "ply" => match parse_ply(content) {
                    Ok(mesh) => mesh,
                    Err(err) => return error_response(OP, INVALID_PAYLOAD, err.to_string()),
                },
                other => {
                    return error_response(
                        OP,
                        UNSUPPORTED_KIND,
                        format!("不支持的文本网格格式：{other:?}（支持 obj / ply）"),
                    )
                }
            }
        } else {
            let positions = match parse_vec3_list(object, "positions", "positionsBase64") {
                Ok(pos) => pos,
                Err(msg) => return error_response(OP, INVALID_PARAMETER, msg),
            };
            let corner_normals =
                match parse_optional_vec3_list(object, "cornerNormals", "cornerNormalsBase64") {
                    Ok(cn) => cn,
                    Err(msg) => return error_response(OP, INVALID_PARAMETER, msg),
                };

            let poly_res = if let Some(faces_val) = object.get("faces") {
                let faces = match parse_faces_matrix(faces_val) {
                    Ok(faces) => faces,
                    Err(msg) => return error_response(OP, INVALID_PARAMETER, msg),
                };
                match corner_normals {
                    Some(cn) => PolyMesh::from_faces(positions, &faces)
                        .and_then(|m| PolyMesh::with_corner_normals(m, cn)),
                    None => PolyMesh::from_faces(positions, &faces),
                }
            } else {
                let offsets = match parse_u32_list(object, "faceOffsets", "faceOffsetsBase64") {
                    Ok(v) => v,
                    Err(msg) => return error_response(OP, INVALID_PARAMETER, msg),
                };
                let vertices = match parse_u32_list(object, "faceVertices", "faceVerticesBase64") {
                    Ok(v) => v,
                    Err(msg) => return error_response(OP, INVALID_PARAMETER, msg),
                };
                PolyMesh::from_csr(positions, offsets, vertices, corner_normals)
            };

            match poly_res {
                Ok(mesh) => mesh,
                Err(err) => return error_response(OP, INVALID_PARAMETER, err.to_string()),
            }
        };

        let entry = match MeshEntry::from_poly_mesh(mesh) {
            Ok(entry) => entry,
            Err(msg) => return error_response(OP, INVALID_PARAMETER, msg),
        };
        let mut resp = entry.summary();
        let id = self.allocate(entry);
        if let Some(map) = resp.as_object_mut() {
            map.insert("ok".to_string(), Value::Bool(true));
            map.insert("op".to_string(), Value::String(OP.to_string()));
            map.insert("id".to_string(), Value::String(id));
        }
        resp
    }

    fn query(&self, object: &Map<String, Value>) -> Value {
        const OP: &str = "mesh.query";
        let (id, entry) = match self.entry_from(object, OP) {
            Ok(pair) => pair,
            Err(err) => return err,
        };
        let halfedge = match PolyHalfEdge::build(&entry.mesh) {
            Ok(he) => he,
            Err(err) => return error_response(OP, OPERATION_FAILED, err.to_string()),
        };
        let stats = halfedge.stats();
        let bounds_val = match entry.mesh.bounds() {
            Some((min, max)) => json!({ "min": min, "max": max }),
            None => json!({ "min": [0.0, 0.0, 0.0], "max": [0.0, 0.0, 0.0] }),
        };
        let area = match entry.mesh.area() {
            Ok(v) => v,
            Err(err) => return error_response(OP, OPERATION_FAILED, err.to_string()),
        };
        let signed_volume = match entry.mesh.signed_volume() {
            Ok(v) => v,
            Err(err) => return error_response(OP, OPERATION_FAILED, err.to_string()),
        };
        let manifold = stats.non_manifold_edge_count == 0;
        let closed = manifold && stats.boundary_edge_count == 0 && stats.face_count > 0;
        let mut resp = entry.summary();
        if let Some(map) = resp.as_object_mut() {
            map.insert("ok".to_string(), Value::Bool(true));
            map.insert("op".to_string(), Value::String(OP.to_string()));
            map.insert("id".to_string(), Value::String(id));
            map.insert("bounds".to_string(), bounds_val);
            map.insert("area".to_string(), json!(area));
            map.insert("signedVolume".to_string(), json!(signed_volume));
            map.insert(
                "topology".to_string(),
                json!({
                    "vertexCount": stats.used_vertex_count,
                    "faceCount": stats.face_count,
                    "uniqueEdgeCount": stats.undirected_edge_count,
                    "boundaryEdges": stats.boundary_edge_count,
                    "interiorManifoldEdges": stats.interior_manifold_edge_count,
                    "nonManifoldEdges": stats.non_manifold_edge_count,
                    "invertedSharedEdges": stats.inverted_shared_edge_count,
                    "eulerCharacteristic": stats.euler_characteristic,
                    "manifold": manifold,
                    "closed": closed,
                }),
            );
        }
        resp
    }

    fn tessellate(&self, object: &Map<String, Value>) -> Value {
        const OP: &str = "mesh.tessellate";
        let (id, entry) = match self.entry_from(object, OP) {
            Ok(pair) => pair,
            Err(err) => return err,
        };
        let (buffers, poly_edges) = match render_buffers_with_poly_edges(entry) {
            Ok(pair) => pair,
            Err(err) => return error_response(OP, OPERATION_FAILED, err),
        };
        let flat = object.get("flat").and_then(Value::as_bool).unwrap_or(false);
        let counts = entry.mesh.counts();
        let hash = format_hash_hex(entry.tri_cache.hash_u64());
        if flat {
            let flat_positions: Vec<f64> = buffers.positions.iter().flat_map(|p| *p).collect();
            let flat_normals: Vec<f64> = buffers.normals.iter().flat_map(|n| *n).collect();
            let flat_indices: Vec<u32> = buffers.indices.iter().flat_map(|t| *t).collect();
            let flat_edges: Vec<u32> = poly_edges.iter().flat_map(|e| *e).collect();
            json!({
                "ok": true,
                "op": OP,
                "id": id,
                "flat": true,
                "positions": flat_positions,
                "normals": flat_normals,
                "indices": flat_indices,
                "faceOfTriangle": buffers.face_of_triangle,
                "polyEdges": flat_edges,
                "faceCount": counts.face_count,
                "quadCount": counts.quad_face_count,
                "nGonCount": counts.ngon_face_count,
                "triCacheHash": hash,
            })
        } else {
            json!({
                "ok": true,
                "op": OP,
                "id": id,
                "positions": buffers.positions,
                "normals": buffers.normals,
                "indices": buffers.indices,
                "faceOfTriangle": buffers.face_of_triangle,
                "polyEdges": poly_edges,
                "faceCount": counts.face_count,
                "quadCount": counts.quad_face_count,
                "nGonCount": counts.ngon_face_count,
                "triCacheHash": hash,
            })
        }
    }

    fn capture(&self, object: &Map<String, Value>) -> Value {
        const OP: &str = "mesh.capture";
        let (id, entry) = match self.entry_from(object, OP) {
            Ok(pair) => pair,
            Err(err) => return err,
        };
        let positions_base64 = base64::encode(&encode_f64_vec3_le(&entry.mesh.positions));
        let face_offsets_base64 = base64::encode(&encode_u32_le(&entry.mesh.face_offsets));
        let face_vertices_base64 = base64::encode(&encode_u32_le(&entry.mesh.face_vertices));
        let mut resp = entry.summary();
        if let Some(map) = resp.as_object_mut() {
            map.insert("ok".to_string(), Value::Bool(true));
            map.insert("op".to_string(), Value::String(OP.to_string()));
            map.insert("id".to_string(), Value::String(id));
            map.insert("codec".to_string(), json!(MESH_CODEC));
            map.insert("positionsBase64".to_string(), json!(positions_base64));
            map.insert("faceOffsetsBase64".to_string(), json!(face_offsets_base64));
            map.insert(
                "faceVerticesBase64".to_string(),
                json!(face_vertices_base64),
            );
            if let Some(cn) = &entry.mesh.corner_normals {
                let cn_base64 = base64::encode(&encode_f64_vec3_le(cn));
                map.insert("cornerNormalsBase64".to_string(), json!(cn_base64));
            }
        }
        resp
    }

    fn restore(&mut self, object: &Map<String, Value>) -> Value {
        const OP: &str = "mesh.restore";
        let codec = match required_string(object, &["codec"], "mesh.restore 需要字符串 codec")
        {
            Ok(c) => c,
            Err(msg) => return error_response(OP, INVALID_PARAMETER, msg),
        };
        if codec != MESH_CODEC {
            return error_response(
                OP,
                UNSUPPORTED_CODEC,
                format!("不支持的 mesh 快照编码：{codec:?}（期望 {MESH_CODEC:?}）"),
            );
        }
        let positions = match decode_f64_vec3_field(object, "positionsBase64") {
            Ok(v) => v,
            Err(msg) => return error_response(OP, INVALID_PAYLOAD, msg),
        };
        let face_offsets = match decode_u32_field(object, "faceOffsetsBase64") {
            Ok(v) => v,
            Err(msg) => return error_response(OP, INVALID_PAYLOAD, msg),
        };
        let face_vertices = match decode_u32_field(object, "faceVerticesBase64") {
            Ok(v) => v,
            Err(msg) => return error_response(OP, INVALID_PAYLOAD, msg),
        };
        let corner_normals = if object.contains_key("cornerNormalsBase64") {
            match decode_f64_vec3_field(object, "cornerNormalsBase64") {
                Ok(v) => Some(v),
                Err(msg) => return error_response(OP, INVALID_PAYLOAD, msg),
            }
        } else {
            None
        };

        let mesh = match PolyMesh::from_csr(positions, face_offsets, face_vertices, corner_normals)
        {
            Ok(m) => m,
            Err(err) => return error_response(OP, INVALID_PAYLOAD, err.to_string()),
        };
        let entry = match MeshEntry::from_poly_mesh(mesh) {
            Ok(e) => e,
            Err(msg) => return error_response(OP, INVALID_PAYLOAD, msg),
        };
        if let Some(expected_hash) = object.get("triCacheHash").and_then(Value::as_str) {
            let actual_hash = format_hash_hex(entry.tri_cache.hash_u64());
            if expected_hash != actual_hash {
                return error_response(
                    OP,
                    INVALID_PAYLOAD,
                    format!("triCacheHash 校验不通过：期望 {expected_hash}，实际 {actual_hash}"),
                );
            }
        }
        let mut resp = entry.summary();
        let id = self.allocate(entry);
        if let Some(map) = resp.as_object_mut() {
            map.insert("ok".to_string(), Value::Bool(true));
            map.insert("op".to_string(), Value::String(OP.to_string()));
            map.insert("id".to_string(), Value::String(id));
        }
        resp
    }

    fn export(&self, object: &Map<String, Value>) -> Value {
        const OP: &str = "mesh.export";
        let (id, entry) = match self.entry_from(object, OP) {
            Ok(pair) => pair,
            Err(err) => return err,
        };
        let format = match required_string(object, &["format"], "mesh.export 需要字符串 format")
        {
            Ok(f) => f,
            Err(msg) => return error_response(OP, INVALID_PARAMETER, msg),
        };
        let content = match format.to_ascii_lowercase().as_str() {
            "obj" => match write_obj(&entry.mesh) {
                Ok(text) => text,
                Err(err) => return error_response(OP, OPERATION_FAILED, err.to_string()),
            },
            "ply" => match write_ply(&entry.mesh) {
                Ok(text) => text,
                Err(err) => return error_response(OP, OPERATION_FAILED, err.to_string()),
            },
            other => {
                return error_response(
                    OP,
                    UNSUPPORTED_KIND,
                    format!("不支持的导出格式：{other:?}（支持 obj / ply）"),
                )
            }
        };
        json!({
            "ok": true,
            "op": OP,
            "id": id,
            "format": format.to_ascii_lowercase(),
            "content": content,
        })
    }

    fn dispose(&mut self, object: &Map<String, Value>) -> Value {
        const OP: &str = "mesh.dispose";
        let id = match required_string(object, &["id"], "mesh.dispose 需要非空字符串 id") {
            Ok(id) => id,
            Err(msg) => return error_response(OP, INVALID_PARAMETER, msg),
        };
        let freed = self.remove(&id);
        json!({ "ok": true, "op": OP, "id": id, "freed": freed })
    }
}

fn format_hash_hex(hash: u64) -> String {
    format!("{hash:016x}")
}

fn render_buffers_with_poly_edges(
    entry: &MeshEntry,
) -> Result<(geom_poly::RenderMeshBuffers, Vec<[u32; 2]>), String> {
    let buffers = entry
        .tri_cache
        .expand_render_buffers(&entry.mesh)
        .map_err(|err| err.to_string())?;
    if entry.mesh.corner_normals.is_none() {
        return Ok((buffers, entry.tri_cache.poly_edges.clone()));
    }
    let mut first_render_vertex = vec![None::<u32>; entry.mesh.positions.len()];
    for (tri_idx, &tri) in entry.tri_cache.indices.iter().enumerate() {
        if let Some(&render_tri) = buffers.indices.get(tri_idx) {
            for k in 0..3 {
                let orig = tri[k] as usize;
                if let Some(slot) = first_render_vertex.get_mut(orig) {
                    if slot.is_none() {
                        *slot = Some(render_tri[k]);
                    }
                }
            }
        }
    }
    let poly_edges = entry
        .tri_cache
        .poly_edges
        .iter()
        .filter_map(|&[u, v]| {
            let ru = first_render_vertex.get(u as usize).copied().flatten()?;
            let rv = first_render_vertex.get(v as usize).copied().flatten()?;
            Some([ru, rv])
        })
        .collect();
    Ok((buffers, poly_edges))
}

fn encode_u32_le(values: &[u32]) -> Vec<u8> {
    let mut bytes = Vec::with_capacity(values.len() * 4);
    for &v in values {
        bytes.extend_from_slice(&v.to_le_bytes());
    }
    bytes
}

fn encode_f64_vec3_le(values: &[[f64; 3]]) -> Vec<u8> {
    let mut bytes = Vec::with_capacity(values.len() * 24);
    for p in values {
        bytes.extend_from_slice(&p[0].to_le_bytes());
        bytes.extend_from_slice(&p[1].to_le_bytes());
        bytes.extend_from_slice(&p[2].to_le_bytes());
    }
    bytes
}

fn decode_u32_bytes(bytes: &[u8], field_name: &str) -> Result<Vec<u32>, String> {
    if bytes.len() % 4 != 0 {
        return Err(format!("{field_name} 字节长度必须是 4 的倍数"));
    }
    Ok(bytes
        .chunks_exact(4)
        .map(|chunk| u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]))
        .collect())
}

fn decode_f32_vec3_bytes(bytes: &[u8], field_name: &str) -> Result<Vec<[f64; 3]>, String> {
    if bytes.len() % 12 != 0 {
        return Err(format!("{field_name} f32 字节长度必须是 12 的倍数"));
    }
    Ok(bytes
        .chunks_exact(12)
        .map(|c| {
            [
                f64::from(f32::from_le_bytes([c[0], c[1], c[2], c[3]])),
                f64::from(f32::from_le_bytes([c[4], c[5], c[6], c[7]])),
                f64::from(f32::from_le_bytes([c[8], c[9], c[10], c[11]])),
            ]
        })
        .collect())
}

fn decode_f64_vec3_bytes(bytes: &[u8], field_name: &str) -> Result<Vec<[f64; 3]>, String> {
    if bytes.len() % 24 != 0 {
        return Err(format!("{field_name} f64 字节长度必须是 24 的倍数"));
    }
    Ok(bytes
        .chunks_exact(24)
        .map(|c| {
            [
                f64::from_le_bytes(c[0..8].try_into().unwrap()),
                f64::from_le_bytes(c[8..16].try_into().unwrap()),
                f64::from_le_bytes(c[16..24].try_into().unwrap()),
            ]
        })
        .collect())
}

fn decode_u32_field(object: &Map<String, Value>, key: &str) -> Result<Vec<u32>, String> {
    let encoded = object
        .get(key)
        .and_then(Value::as_str)
        .ok_or_else(|| format!("缺少字符串字段 {key}"))?;
    let bytes = base64::decode(encoded).map_err(|err| format!("{key} {err}"))?;
    decode_u32_bytes(&bytes, key)
}

fn decode_f64_vec3_field(object: &Map<String, Value>, key: &str) -> Result<Vec<[f64; 3]>, String> {
    let encoded = object
        .get(key)
        .and_then(Value::as_str)
        .ok_or_else(|| format!("缺少字符串字段 {key}"))?;
    let bytes = base64::decode(encoded).map_err(|err| format!("{key} {err}"))?;
    decode_f64_vec3_bytes(&bytes, key)
}

fn parse_faces_matrix(value: &Value) -> Result<Vec<Vec<u32>>, String> {
    let arr = value
        .as_array()
        .ok_or_else(|| "faces 必须是二维索引数组".to_string())?;
    let mut faces = Vec::with_capacity(arr.len());
    for (idx, face_val) in arr.iter().enumerate() {
        let row = face_val
            .as_array()
            .ok_or_else(|| format!("faces[{idx}] 必须是整数数组"))?;
        let mut verts = Vec::with_capacity(row.len());
        for v in row {
            let u = v
                .as_u64()
                .and_then(|n| u32::try_from(n).ok())
                .ok_or_else(|| format!("faces[{idx}] 存在非法顶点索引 {v}"))?;
            verts.push(u);
        }
        faces.push(verts);
    }
    Ok(faces)
}

fn parse_u32_list(
    object: &Map<String, Value>,
    array_key: &str,
    base64_key: &str,
) -> Result<Vec<u32>, String> {
    if let Some(val) = object.get(array_key) {
        let arr = val
            .as_array()
            .ok_or_else(|| format!("{array_key} 必须是 u32 数组"))?;
        let mut out = Vec::with_capacity(arr.len());
        for (i, item) in arr.iter().enumerate() {
            let u = item
                .as_u64()
                .and_then(|n| u32::try_from(n).ok())
                .ok_or_else(|| format!("{array_key}[{i}] 不是合法非负整数"))?;
            out.push(u);
        }
        return Ok(out);
    }
    if object.contains_key(base64_key) {
        return decode_u32_field(object, base64_key);
    }
    Err(format!("mesh.create 缺少 {array_key} 或 {base64_key}"))
}

fn parse_vec3_list(
    object: &Map<String, Value>,
    array_key: &str,
    base64_key: &str,
) -> Result<Vec<[f64; 3]>, String> {
    if let Some(val) = object.get(array_key) {
        return parse_vec3_json(val, array_key);
    }
    if let Some(encoded) = object.get(base64_key).and_then(Value::as_str) {
        let bytes = base64::decode(encoded).map_err(|err| format!("{base64_key} {err}"))?;
        let precision = object
            .get("precision")
            .and_then(Value::as_str)
            .unwrap_or("f32");
        return match precision {
            "f64" => decode_f64_vec3_bytes(&bytes, base64_key),
            _ => decode_f32_vec3_bytes(&bytes, base64_key),
        };
    }
    Err(format!("mesh.create 缺少 {array_key} 或 {base64_key}"))
}

fn parse_optional_vec3_list(
    object: &Map<String, Value>,
    array_key: &str,
    base64_key: &str,
) -> Result<Option<Vec<[f64; 3]>>, String> {
    if object.contains_key(array_key) || object.contains_key(base64_key) {
        parse_vec3_list(object, array_key, base64_key).map(Some)
    } else {
        Ok(None)
    }
}

fn parse_vec3_json(value: &Value, key: &str) -> Result<Vec<[f64; 3]>, String> {
    let arr = value
        .as_array()
        .ok_or_else(|| format!("{key} 必须是数组"))?;
    if arr.is_empty() {
        return Ok(Vec::new());
    }
    if arr[0].is_array() {
        let mut out = Vec::with_capacity(arr.len());
        for (i, item) in arr.iter().enumerate() {
            let triple = item
                .as_array()
                .filter(|t| t.len() == 3)
                .ok_or_else(|| format!("{key}[{i}] 必须是长度为 3 的数组"))?;
            let x = triple[0]
                .as_f64()
                .ok_or_else(|| format!("{key}[{i}][0] 必须是有限数"))?;
            let y = triple[1]
                .as_f64()
                .ok_or_else(|| format!("{key}[{i}][1] 必须是有限数"))?;
            let z = triple[2]
                .as_f64()
                .ok_or_else(|| format!("{key}[{i}][2] 必须是有限数"))?;
            out.push([x, y, z]);
        }
        return Ok(out);
    }
    if arr.len() % 3 != 0 {
        return Err(format!("{key} 扁平数组长度必须是 3 的倍数"));
    }
    let mut out = Vec::with_capacity(arr.len() / 3);
    for chunk in arr.chunks_exact(3) {
        let x = chunk[0]
            .as_f64()
            .ok_or_else(|| format!("{key} 包含非数字元素"))?;
        let y = chunk[1]
            .as_f64()
            .ok_or_else(|| format!("{key} 包含非数字元素"))?;
        let z = chunk[2]
            .as_f64()
            .ok_or_else(|| format!("{key} 包含非数字元素"))?;
        out.push([x, y, z]);
    }
    Ok(out)
}
