use serde::{Deserialize, Serialize};

use crate::tri_cache::TriCache;
use crate::validate::{validate_poly_mesh, PolyError};

/// 多边形面数统计（按边数分类）。
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PolyCounts {
    pub vertex_count: usize,
    pub face_count: usize,
    pub triangle_face_count: usize,
    pub quad_face_count: usize,
    pub ngon_face_count: usize,
    pub corner_count: usize,
}

/// 一等公民多边形网格：CSR 面表（支持任意 `3..=N` 边）+ 可选逐角法向。
///
/// 拓扑连通锚定在共享的 `positions` 索引（`face_vertices`）；`Weld`/`Unweld` 只影响
/// `corner_normals` 及渲染展开，不割裂半边邻接。
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PolyMesh {
    pub positions: Vec<[f64; 3]>,
    pub face_offsets: Vec<u32>,
    pub face_vertices: Vec<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub corner_normals: Option<Vec<[f64; 3]>>,
}

impl PolyMesh {
    /// 由共享顶点与面列表构造 `PolyMesh`，创建即校验不变量。
    pub fn from_faces(positions: Vec<[f64; 3]>, faces: &[Vec<u32>]) -> Result<Self, PolyError> {
        let mut face_offsets = Vec::with_capacity(faces.len() + 1);
        let mut face_vertices = Vec::new();
        face_offsets.push(0);
        for face in faces {
            face_vertices.extend_from_slice(face);
            let next = u32::try_from(face_vertices.len())
                .map_err(|_| PolyError::InvalidOffsets("面顶点总数超出 u32 上限".to_owned()))?;
            face_offsets.push(next);
        }
        Self::from_csr(positions, face_offsets, face_vertices, None)
    }

    /// 由原始 CSR 缓冲与可选逐角法向构造并校验。
    pub fn from_csr(
        positions: Vec<[f64; 3]>,
        face_offsets: Vec<u32>,
        face_vertices: Vec<u32>,
        corner_normals: Option<Vec<[f64; 3]>>,
    ) -> Result<Self, PolyError> {
        let mesh = Self {
            positions,
            face_offsets,
            face_vertices,
            corner_normals,
        };
        validate_poly_mesh(&mesh)?;
        Ok(mesh)
    }

    /// 附加或替换逐角法向（长度必须等于 `face_vertices.len()`）。
    pub fn with_corner_normals(mut self, corner_normals: Vec<[f64; 3]>) -> Result<Self, PolyError> {
        self.corner_normals = Some(corner_normals);
        validate_poly_mesh(&self)?;
        Ok(self)
    }

    pub fn face_count(&self) -> usize {
        self.face_offsets.len().saturating_sub(1)
    }

    /// 第 `face_idx` 面的起始角偏移（在 `face_vertices` / `corner_normals` 中）。
    pub fn face_start(&self, face_idx: usize) -> Option<usize> {
        self.face_offsets.get(face_idx).map(|&v| v as usize)
    }

    /// 第 `face_idx` 面的顶点索引切片。
    pub fn face_slice(&self, face_idx: usize) -> Option<&[u32]> {
        let start = *self.face_offsets.get(face_idx)? as usize;
        let end = *self.face_offsets.get(face_idx + 1)? as usize;
        self.face_vertices.get(start..end)
    }

    /// 统计三边 / 四边 / N-gon（>=5 边）面数。
    pub fn counts(&self) -> PolyCounts {
        let faces = self.face_count();
        let mut tri = 0usize;
        let mut quad = 0usize;
        let mut ngon = 0usize;
        for f in 0..faces {
            if let Some(slice) = self.face_slice(f) {
                match slice.len() {
                    3 => tri += 1,
                    4 => quad += 1,
                    n if n >= 5 => ngon += 1,
                    _ => {}
                }
            }
        }
        PolyCounts {
            vertex_count: self.positions.len(),
            face_count: faces,
            triangle_face_count: tri,
            quad_face_count: quad,
            ngon_face_count: ngon,
            corner_count: self.face_vertices.len(),
        }
    }

    /// 计算轴对齐包围盒 `[min, max]`；空顶点返回 `None`。
    pub fn bounds(&self) -> Option<([f64; 3], [f64; 3])> {
        let first = *self.positions.first()?;
        let mut min = first;
        let mut max = first;
        for &p in &self.positions[1..] {
            for k in 0..3 {
                if p[k] < min[k] {
                    min[k] = p[k];
                }
                if p[k] > max[k] {
                    max[k] = p[k];
                }
            }
        }
        Some((min, max))
    }

    /// 基于 `TriCache` 积分总表面积。
    pub fn area(&self) -> Result<f64, PolyError> {
        let cache = TriCache::build(self)?;
        let mut total = 0.0_f64;
        for &[ia, ib, ic] in &cache.indices {
            let a = self.positions[ia as usize];
            let b = self.positions[ib as usize];
            let c = self.positions[ic as usize];
            let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
            let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
            let cr = [
                ab[1] * ac[2] - ab[2] * ac[1],
                ab[2] * ac[0] - ab[0] * ac[2],
                ab[0] * ac[1] - ab[1] * ac[0],
            ];
            total += 0.5 * (cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]).sqrt();
        }
        Ok(total)
    }

    /// 基于 `TriCache` 计算有向闭合体积绝对值（闭合网格精确）。
    pub fn signed_volume(&self) -> Result<f64, PolyError> {
        let cache = TriCache::build(self)?;
        let mut sum = 0.0_f64;
        for &[ia, ib, ic] in &cache.indices {
            let a = self.positions[ia as usize];
            let b = self.positions[ib as usize];
            let c = self.positions[ic as usize];
            let cross = [
                b[1] * c[2] - b[2] * c[1],
                b[2] * c[0] - b[0] * c[2],
                b[0] * c[1] - b[1] * c[0],
            ];
            sum += a[0] * cross[0] + a[1] * cross[1] + a[2] * cross[2];
        }
        Ok(sum / 6.0)
    }
}
