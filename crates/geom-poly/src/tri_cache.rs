use std::collections::HashSet;

use crate::polymesh::PolyMesh;
use crate::validate::{validate_poly_mesh, PolyError};

/// 由 `PolyMesh` 派生的渲染/射线/线框缓存。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TriCache {
    pub indices: Vec<[u32; 3]>,
    pub face_of_triangle: Vec<u32>,
    /// 唯一无向多边形真实边（不含内部三角化对角线），供 M1 多边形线框绘制。
    pub poly_edges: Vec<[u32; 2]>,
}

/// 渲染展开缓冲（支持保留 `corner_normals` 折痕硬边）。
#[derive(Debug, Clone, PartialEq)]
pub struct RenderMeshBuffers {
    pub positions: Vec<[f64; 3]>,
    pub normals: Vec<[f64; 3]>,
    pub indices: Vec<[u32; 3]>,
    pub face_of_triangle: Vec<u32>,
}

impl TriCache {
    pub fn build(mesh: &PolyMesh) -> Result<Self, PolyError> {
        validate_poly_mesh(mesh)?;
        let f_count = mesh.face_count();
        let mut indices = Vec::with_capacity(f_count * 2);
        let mut face_of_triangle = Vec::with_capacity(f_count * 2);
        let mut seen_edges: HashSet<(u32, u32)> = HashSet::new();
        let mut poly_edges = Vec::new();

        for face_idx in 0..f_count {
            let slice = mesh.face_slice(face_idx).unwrap_or(&[]);
            let arity = slice.len();
            for i in 0..arity {
                let u = slice[i];
                let v = slice[(i + 1) % arity];
                let key = if u < v { (u, v) } else { (v, u) };
                if seen_edges.insert(key) {
                    poly_edges.push([key.0, key.1]);
                }
            }
            let f_u32 = face_idx as u32;
            match arity {
                3 => {
                    indices.push([slice[0], slice[1], slice[2]]);
                    face_of_triangle.push(f_u32);
                }
                4 => {
                    let (t1, t2) = triangulate_quad(&mesh.positions, slice);
                    indices.push(t1);
                    indices.push(t2);
                    face_of_triangle.push(f_u32);
                    face_of_triangle.push(f_u32);
                }
                _ => {
                    let tris = triangulate_ngon(&mesh.positions, slice);
                    for tri in tris {
                        indices.push(tri);
                        face_of_triangle.push(f_u32);
                    }
                }
            }
        }

        Ok(Self {
            indices,
            face_of_triangle,
            poly_edges,
        })
    }

    pub fn hash_u64(&self) -> u64 {
        tri_cache_hash_u64(&self.indices)
    }

    /// 展开为渲染级缓冲：存在 `corner_normals` 时按 `(face, corner)` 拆分顶点以保持硬边；
    /// 否则直接按面法向展开或共享顶点并计算平均法向。
    pub fn expand_render_buffers(&self, mesh: &PolyMesh) -> Result<RenderMeshBuffers, PolyError> {
        validate_poly_mesh(mesh)?;
        if let Some(cn) = &mesh.corner_normals {
            // 每张面各角独立展开，保持硬边折痕与精确 corner_normals。
            let mut out_pos = Vec::with_capacity(mesh.face_vertices.len());
            let mut out_norm = Vec::with_capacity(mesh.face_vertices.len());
            let mut out_idx = Vec::with_capacity(self.indices.len());
            let mut face_vert_to_corner = Vec::with_capacity(mesh.face_count());
            for f in 0..mesh.face_count() {
                let start = mesh.face_offsets[f] as usize;
                let end = mesh.face_offsets[f + 1] as usize;
                face_vert_to_corner.push((start, end));
            }
            for (t_idx, &[a, b, c]) in self.indices.iter().enumerate() {
                let f_idx = self.face_of_triangle[t_idx] as usize;
                let (start, end) = face_vert_to_corner[f_idx];
                let slice = &mesh.face_vertices[start..end];
                let ca = corner_offset(slice, a).unwrap_or(0) + start;
                let cb = corner_offset(slice, b).unwrap_or(0) + start;
                let cc = corner_offset(slice, c).unwrap_or(0) + start;
                let base = out_pos.len() as u32;
                for &corner in &[ca, cb, cc] {
                    let v = mesh.face_vertices[corner] as usize;
                    out_pos.push(mesh.positions[v]);
                    out_norm.push(cn[corner]);
                }
                out_idx.push([base, base + 1, base + 2]);
            }
            return Ok(RenderMeshBuffers {
                positions: out_pos,
                normals: out_norm,
                indices: out_idx,
                face_of_triangle: self.face_of_triangle.clone(),
            });
        }

        // 无 corner_normals 时共享位置顶点并累加平滑面积加权法向。
        let mut normals = vec![[0.0_f64; 3]; mesh.positions.len()];
        for &[ia, ib, ic] in &self.indices {
            let a = mesh.positions[ia as usize];
            let b = mesh.positions[ib as usize];
            let c = mesh.positions[ic as usize];
            let cr = cross3(sub3(b, a), sub3(c, a));
            for &idx in &[ia, ib, ic] {
                normals[idx as usize][0] += cr[0];
                normals[idx as usize][1] += cr[1];
                normals[idx as usize][2] += cr[2];
            }
        }
        for n in &mut normals {
            let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            if len > 1e-12 {
                n[0] /= len;
                n[1] /= len;
                n[2] /= len;
            } else {
                *n = [0.0, 0.0, 1.0];
            }
        }
        Ok(RenderMeshBuffers {
            positions: mesh.positions.clone(),
            normals,
            indices: self.indices.clone(),
            face_of_triangle: self.face_of_triangle.clone(),
        })
    }
}

/// 确定性 64 位 FNV-1a 哈希（与 TypeScript 侧 `triCacheHash` 同算法，按小端 u32 顺序喂入）。
pub fn tri_cache_hash_u64(indices: &[[u32; 3]]) -> u64 {
    let mut hash: u64 = 0xcbf2_9ce4_8422_2325;
    for tri in indices {
        for &v in tri {
            for b in v.to_le_bytes() {
                hash ^= b as u64;
                hash = hash.wrapping_mul(0x0100_0000_01b3);
            }
        }
    }
    hash
}

fn corner_offset(slice: &[u32], target: u32) -> Option<usize> {
    slice.iter().position(|&v| v == target)
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm3(v: [f64; 3]) -> Option<[f64; 3]> {
    let l = dot3(v, v).sqrt();
    if l > 1e-12 {
        Some([v[0] / l, v[1] / l, v[2] / l])
    } else {
        None
    }
}

fn newell_basis(positions: &[[f64; 3]], face: &[u32]) -> Option<([f64; 3], [f64; 3], [f64; 3])> {
    let n = face.len();
    let mut normal = [0.0_f64; 3];
    let mut origin = [0.0_f64; 3];
    for i in 0..n {
        let p = positions[face[i] as usize];
        let q = positions[face[(i + 1) % n] as usize];
        origin[0] += p[0];
        origin[1] += p[1];
        origin[2] += p[2];
        normal[0] += (p[1] - q[1]) * (p[2] + q[2]);
        normal[1] += (p[2] - q[2]) * (p[0] + q[0]);
        normal[2] += (p[0] - q[0]) * (p[1] + q[1]);
    }
    origin[0] /= n as f64;
    origin[1] /= n as f64;
    origin[2] /= n as f64;
    let w = norm3(normal)?;
    let hint = if w[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let u = norm3(cross3(hint, w))?;
    let v = cross3(w, u);
    Some((origin, u, v))
}

fn project_face_2d(positions: &[[f64; 3]], face: &[u32]) -> Option<Vec<[f64; 2]>> {
    let (origin, u, v) = newell_basis(positions, face)?;
    let mut pts: Vec<[f64; 2]> = face
        .iter()
        .map(|&idx| {
            let d = sub3(positions[idx as usize], origin);
            [dot3(d, u), dot3(d, v)]
        })
        .collect();
    // 确保 2D 有向面积为正（CCW）以统一耳切判断。
    let mut signed_area = 0.0_f64;
    for i in 0..pts.len() {
        let a = pts[i];
        let b = pts[(i + 1) % pts.len()];
        signed_area += a[0] * b[1] - b[0] * a[1];
    }
    if signed_area < 0.0 {
        for p in &mut pts {
            p[0] = -p[0];
        }
    }
    Some(pts)
}

fn cross2(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

fn point_in_tri2(p: [f64; 2], a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> bool {
    let c1 = cross2(a, b, p);
    let c2 = cross2(b, c, p);
    let c3 = cross2(c, a, p);
    c1 >= -1e-12 && c2 >= -1e-12 && c3 >= -1e-12
}

/// 四边形智能对角线剖分：避开凹角翻转，优先选较短且正朝向的对角线。
fn triangulate_quad(positions: &[[f64; 3]], face: &[u32]) -> ([u32; 3], [u32; 3]) {
    let (a, b, c, d) = (face[0], face[1], face[2], face[3]);
    if let Some(pts) = project_face_2d(positions, face) {
        let ac_valid =
            cross2(pts[0], pts[1], pts[2]) > 1e-12 && cross2(pts[0], pts[2], pts[3]) > 1e-12;
        let bd_valid =
            cross2(pts[1], pts[2], pts[3]) > 1e-12 && cross2(pts[1], pts[3], pts[0]) > 1e-12;
        if ac_valid && !bd_valid {
            return ([a, b, c], [a, c, d]);
        }
        if bd_valid && !ac_valid {
            return ([b, c, d], [b, d, a]);
        }
    }
    let dac = dot3(
        sub3(positions[c as usize], positions[a as usize]),
        sub3(positions[c as usize], positions[a as usize]),
    );
    let dbd = dot3(
        sub3(positions[d as usize], positions[b as usize]),
        sub3(positions[d as usize], positions[b as usize]),
    );
    if dbd + 1e-12 < dac {
        ([b, c, d], [b, d, a])
    } else {
        ([a, b, c], [a, c, d])
    }
}

/// 通用 `N >= 5` 多边形耳切三角化（保留绕序，退化共线时回退扇形剖分）。
fn triangulate_ngon(positions: &[[f64; 3]], face: &[u32]) -> Vec<[u32; 3]> {
    let n = face.len();
    let Some(pts) = project_face_2d(positions, face) else {
        return (1..n - 1)
            .map(|i| [face[0], face[i], face[i + 1]])
            .collect();
    };
    let mut ring: Vec<usize> = (0..n).collect();
    let mut tris = Vec::with_capacity(n - 2);
    let mut guard = 0usize;
    let max_iters = n * n + 4;

    while ring.len() > 3 && guard < max_iters {
        guard += 1;
        let len = ring.len();
        let mut clipped = false;
        for i in 0..len {
            let prev = ring[(i + len - 1) % len];
            let curr = ring[i];
            let next = ring[(i + 1) % len];
            if cross2(pts[prev], pts[curr], pts[next]) <= 1e-12 {
                continue;
            }
            let has_inside = ring.iter().copied().any(|other| {
                other != prev
                    && other != curr
                    && other != next
                    && point_in_tri2(pts[other], pts[prev], pts[curr], pts[next])
            });
            if !has_inside {
                tris.push([face[prev], face[curr], face[next]]);
                ring.remove(i);
                clipped = true;
                break;
            }
        }
        if !clipped {
            // 退化自交/共线回退：按当前环扇形补齐剩余三角，保证永不死循环或丢面。
            for k in 1..ring.len() - 1 {
                tris.push([face[ring[0]], face[ring[k]], face[ring[k + 1]]]);
            }
            return tris;
        }
    }
    if ring.len() == 3 {
        tris.push([face[ring[0]], face[ring[1]], face[ring[2]]]);
    }
    tris
}
