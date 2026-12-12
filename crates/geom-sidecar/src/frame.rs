//! `geom-sidecar --model --frame` 长度前缀二进制帧传输（ADR-0001 阶段二路线 A）。
//!
//! 帧格式（16 字节对齐头，全小端）：
//! ```text
//! [0..4]   magic    = b"BIOF"
//! [4]      version  = 1
//! [5]      flags    = 0（bit 0 = 存在二进制块）
//! [6..8]   reserved = 0
//! [8..12]  meta_len : u32 LE（UTF-8 JSON 元数据长度）
//! [12..16] bin_len  : u32 LE（紧随对齐填充后的原始二进制块长度）
//! [..]     meta     : [u8; meta_len]
//! [..]     pad      : 0..3 字节零填充，保证 bin 起始偏移按 4 字节对齐
//! [..]     bin      : [u8; bin_len]（f32 / u32 小端紧凑数组）
//! ```
//!
//! Node 侧可直接按 4 字节边界对 `Buffer` 切片生成 `Float32Array` / `Uint32Array`，
//! 避免百万级浮点文本格式化与 `JSON.parse` 分配开销。

use std::io::{self, Read, Write};

use geom_core::math::Point3;
use serde_json::{json, Map, Value};

use crate::model::surface_shape::MeshParts;

pub(crate) const FRAME_MAGIC: [u8; 4] = *b"BIOF";
pub(crate) const FRAME_VERSION: u8 = 1;
pub(crate) const FRAME_HEADER_LEN: usize = 16;

const MAX_META_BYTES: usize = 64 * 1024 * 1024;
const MAX_BIN_BYTES: usize = 512 * 1024 * 1024;

/// 一条已采样的边界边折线及其相邻面索引（JSON 与二进制帧共用）。
pub(crate) struct EdgePolylineData {
    pub(crate) points: Vec<Point3>,
    pub(crate) face_ids: Vec<usize>,
}

/// 统一的 `tessellate` 计算产物，按会话传输模式转成 JSON 或二进制帧。
pub(crate) struct TessellateOutput {
    pub(crate) op: String,
    pub(crate) id: String,
    pub(crate) flat: bool,
    pub(crate) mesh: MeshParts,
    pub(crate) edges: Option<Vec<EdgePolylineData>>,
    pub(crate) face_count: usize,
    pub(crate) seam_count: Option<usize>,
}

/// 待写入 stdout 的帧（JSON 响应元信息 + 可选小端二进制缓冲区）。
pub(crate) struct FramePayload {
    pub(crate) meta: Value,
    pub(crate) bin: Vec<u8>,
}

impl FramePayload {
    pub(crate) fn json(meta: Value) -> Self {
        Self {
            meta,
            bin: Vec::new(),
        }
    }
}

impl TessellateOutput {
    pub(crate) fn into_json(self) -> Value {
        let edges_json = self.edges.map(|list| {
            list.into_iter()
                .map(|edge| {
                    json!({
                        "points": edge.points,
                        "faceIds": edge.face_ids,
                    })
                })
                .collect()
        });
        self.mesh.to_json(
            &self.op,
            &self.id,
            self.flat,
            edges_json,
            self.face_count,
            self.seam_count,
        )
    }

    pub(crate) fn into_binary_frame(self) -> FramePayload {
        let pos_floats = self.mesh.positions.len() * 3;
        let norm_floats = self.mesh.normals.len() * 3;
        let index_ints = self.mesh.indices.len() * 3;
        let face_tri_ints = self.mesh.face_of_triangle.len();
        let edge_point_floats: usize = self
            .edges
            .as_ref()
            .map(|list| list.iter().map(|edge| edge.points.len() * 3).sum())
            .unwrap_or(0);

        let total_words = pos_floats + norm_floats + index_ints + face_tri_ints + edge_point_floats;
        let mut bin = Vec::with_capacity(total_words * 4);

        for p in &self.mesh.positions {
            bin.extend_from_slice(&(p.x as f32).to_le_bytes());
            bin.extend_from_slice(&(p.y as f32).to_le_bytes());
            bin.extend_from_slice(&(p.z as f32).to_le_bytes());
        }
        for n in &self.mesh.normals {
            bin.extend_from_slice(&(n.x as f32).to_le_bytes());
            bin.extend_from_slice(&(n.y as f32).to_le_bytes());
            bin.extend_from_slice(&(n.z as f32).to_le_bytes());
        }
        for tri in &self.mesh.indices {
            bin.extend_from_slice(&tri[0].to_le_bytes());
            bin.extend_from_slice(&tri[1].to_le_bytes());
            bin.extend_from_slice(&tri[2].to_le_bytes());
        }
        for &face in &self.mesh.face_of_triangle {
            let face_u32 = u32::try_from(face).unwrap_or(u32::MAX);
            bin.extend_from_slice(&face_u32.to_le_bytes());
        }
        let mut meta_edges = None;
        if let Some(list) = &self.edges {
            let mut items = Vec::with_capacity(list.len());
            for edge in list {
                for p in &edge.points {
                    bin.extend_from_slice(&(p.x as f32).to_le_bytes());
                    bin.extend_from_slice(&(p.y as f32).to_le_bytes());
                    bin.extend_from_slice(&(p.z as f32).to_le_bytes());
                }
                items.push(json!({
                    "pointCount": edge.points.len(),
                    "faceIds": edge.face_ids,
                }));
            }
            meta_edges = Some(Value::Array(items));
        }

        let mut map = Map::new();
        map.insert("ok".to_string(), Value::Bool(true));
        map.insert("op".to_string(), Value::String(self.op));
        map.insert("id".to_string(), Value::String(self.id));
        map.insert("faceCount".to_string(), json!(self.face_count));
        if let Some(seam_count) = self.seam_count {
            map.insert("seamCount".to_string(), json!(seam_count));
        }
        if let Some(edges) = meta_edges {
            map.insert("edges".to_string(), edges);
        }
        map.insert(
            "binaryMesh".to_string(),
            json!({
                "positionsFloats": pos_floats,
                "normalsFloats": norm_floats,
                "indicesInts": index_ints,
                "faceOfTriangleInts": face_tri_ints,
                "edgePointFloats": edge_point_floats,
            }),
        );
        FramePayload {
            meta: Value::Object(map),
            bin,
        }
    }
}

#[inline]
pub(crate) fn align4_pad(len: usize) -> usize {
    (4 - (len % 4)) % 4
}

/// 从字节流读取一帧；在帧首遇干净 EOF 时返回 `Ok(None)`。
pub(crate) fn read_frame<R: Read + ?Sized>(
    reader: &mut R,
) -> io::Result<Option<(Vec<u8>, Vec<u8>)>> {
    let mut header = [0u8; FRAME_HEADER_LEN];
    let mut first = [0u8; 1];
    match reader.read(&mut first)? {
        0 => return Ok(None),
        1 => header[0] = first[0],
        _ => unreachable!(),
    }
    reader.read_exact(&mut header[1..])?;
    if header[0..4] != FRAME_MAGIC {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("二进制帧 magic 非法：{:?}", &header[0..4]),
        ));
    }
    if header[4] != FRAME_VERSION {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("不支持的二进制帧版本：{}", header[4]),
        ));
    }
    let meta_len = u32::from_le_bytes(header[8..12].try_into().unwrap()) as usize;
    let bin_len = u32::from_le_bytes(header[12..16].try_into().unwrap()) as usize;
    if meta_len == 0 || meta_len > MAX_META_BYTES {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("二进制帧 meta_len={meta_len} 越界"),
        ));
    }
    if bin_len > MAX_BIN_BYTES {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("二进制帧 bin_len={bin_len} 越界"),
        ));
    }
    let mut meta = vec![0u8; meta_len];
    reader.read_exact(&mut meta)?;
    let pad = align4_pad(meta_len);
    if pad > 0 {
        let mut scratch = [0u8; 3];
        reader.read_exact(&mut scratch[..pad])?;
    }
    let mut bin = vec![0u8; bin_len];
    if bin_len > 0 {
        reader.read_exact(&mut bin)?;
    }
    Ok(Some((meta, bin)))
}

/// 将一帧按 16 字节头 + meta + 4 字节对齐填充 + bin 写入输出流并立即 flush。
pub(crate) fn write_frame(out: &mut impl Write, meta: &Value, bin: &[u8]) -> io::Result<()> {
    let meta_bytes = serde_json::to_vec(meta).map_err(io::Error::other)?;
    let meta_len = u32::try_from(meta_bytes.len())
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "meta_len 溢出 u32"))?;
    let bin_len = u32::try_from(bin.len())
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "bin_len 溢出 u32"))?;
    let flags: u8 = if bin.is_empty() { 0 } else { 1 };
    let mut header = [0u8; FRAME_HEADER_LEN];
    header[0..4].copy_from_slice(&FRAME_MAGIC);
    header[4] = FRAME_VERSION;
    header[5] = flags;
    header[8..12].copy_from_slice(&meta_len.to_le_bytes());
    header[12..16].copy_from_slice(&bin_len.to_le_bytes());
    out.write_all(&header)?;
    out.write_all(&meta_bytes)?;
    let pad = align4_pad(meta_bytes.len());
    if pad > 0 {
        out.write_all(&[0u8; 3][..pad])?;
    }
    if !bin.is_empty() {
        out.write_all(bin)?;
    }
    out.flush()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn frame_roundtrip_maintains_four_byte_alignment() {
        let meta = json!({"ok": true, "op": "tessellate", "a": 1});
        // meta JSON 字节数可能不是 4 的倍数，验证 pad 补齐后流长度保持 4 字节对齐。
        let payload = vec![1u8, 2, 3, 4, 5, 6, 7, 8];
        let mut wire = Vec::new();
        write_frame(&mut wire, &meta, &payload).expect("write_frame");
        assert_eq!(wire.len() % 4, 0, "总帧长应按 4 字节对齐");
        let mut cursor = Cursor::new(&wire);
        let (decoded_meta, decoded_bin) = read_frame(&mut cursor)
            .expect("read_frame")
            .expect("some frame");
        let parsed: Value = serde_json::from_slice(&decoded_meta).expect("json");
        assert_eq!(parsed, meta);
        assert_eq!(decoded_bin, payload);
        assert!(read_frame(&mut cursor).expect("eof").is_none());
    }

    #[test]
    fn reject_corrupt_magic_and_version() {
        let bad = [
            b'X', b'I', b'O', b'F', 1, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, b'{', b'}',
        ];
        let mut cursor = Cursor::new(&bad);
        assert!(read_frame(&mut cursor).is_err());
    }

    #[test]
    fn tessellate_output_packs_exact_le_typed_arrays() {
        let out = TessellateOutput {
            op: "tessellate".to_string(),
            id: "b1".to_string(),
            flat: true,
            mesh: MeshParts {
                positions: vec![Point3::new(1.0, 2.0, 3.0), Point3::new(4.0, 5.0, 6.0)],
                normals: vec![
                    geom_core::math::Vec3::new(0.0, 0.0, 1.0),
                    geom_core::math::Vec3::new(0.0, 0.0, 1.0),
                ],
                indices: vec![[0, 1, 0]],
                face_of_triangle: vec![2],
            },
            edges: Some(vec![EdgePolylineData {
                points: vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
                face_ids: vec![0, 2],
            }]),
            face_count: 6,
            seam_count: None,
        };
        let frame = out.into_binary_frame();
        assert_eq!(frame.meta["binaryMesh"]["positionsFloats"], 6);
        assert_eq!(frame.meta["binaryMesh"]["normalsFloats"], 6);
        assert_eq!(frame.meta["binaryMesh"]["indicesInts"], 3);
        assert_eq!(frame.meta["binaryMesh"]["faceOfTriangleInts"], 1);
        assert_eq!(frame.meta["binaryMesh"]["edgePointFloats"], 6);
        // 6 + 6 + 3 + 1 + 6 = 22 个 4 字节数 = 88 字节
        assert_eq!(frame.bin.len(), 88);
    }
}
