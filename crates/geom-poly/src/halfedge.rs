use std::collections::{BTreeSet, HashMap};

use crate::polymesh::PolyMesh;
use crate::validate::{validate_poly_mesh, PolyError};

/// 网格拓扑统计快照（用于编辑不变量检查与 Euler 示性数校验）。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PolyTopologyStats {
    pub used_vertex_count: usize,
    pub face_count: usize,
    pub undirected_edge_count: usize,
    pub boundary_edge_count: usize,
    pub interior_manifold_edge_count: usize,
    pub non_manifold_edge_count: usize,
    pub inverted_shared_edge_count: usize,
    pub euler_characteristic: isize,
}

/// 惰性构造的多边形半边邻接索引。
///
/// 始终按**共享位置顶点索引**（而非劈分角法向）建立边邻接，保证 `Weld`/`Unweld`
/// 后相邻面的拓扑连通性不丢失。
#[derive(Debug, Clone)]
pub struct PolyHalfEdge {
    used_vertex_count: usize,
    face_count: usize,
    /// `(min(u,v), max(u,v))` -> 命中该无向边的 `(face_idx, forward: bool)` 列表
    edges: HashMap<(u32, u32), Vec<(usize, bool)>>,
    vertex_faces: Vec<Vec<usize>>,
}

impl PolyHalfEdge {
    pub fn build(mesh: &PolyMesh) -> Result<Self, PolyError> {
        validate_poly_mesh(mesh)?;
        let f_count = mesh.face_count();
        let mut used_vertices = BTreeSet::new();
        let mut edges: HashMap<(u32, u32), Vec<(usize, bool)>> = HashMap::new();
        let mut vertex_faces = vec![Vec::new(); mesh.positions.len()];

        for face in 0..f_count {
            let slice = mesh.face_slice(face).unwrap_or(&[]);
            let arity = slice.len();
            for i in 0..arity {
                let u = slice[i];
                let v = slice[(i + 1) % arity];
                used_vertices.insert(u);
                vertex_faces[u as usize].push(face);
                let (key, forward) = if u < v {
                    ((u, v), true)
                } else {
                    ((v, u), false)
                };
                edges.entry(key).or_default().push((face, forward));
            }
        }

        Ok(Self {
            used_vertex_count: used_vertices.len(),
            face_count: f_count,
            edges,
            vertex_faces,
        })
    }

    pub fn stats(&self) -> PolyTopologyStats {
        let mut boundary = 0usize;
        let mut interior_manifold = 0usize;
        let mut non_manifold = 0usize;
        let mut inverted = 0usize;

        for refs in self.edges.values() {
            match refs.len() {
                1 => boundary += 1,
                2 => {
                    interior_manifold += 1;
                    if refs[0].1 == refs[1].1 {
                        inverted += 1;
                    }
                }
                _ => non_manifold += 1,
            }
        }

        let v = self.used_vertex_count as isize;
        let e = self.edges.len() as isize;
        let f = self.face_count as isize;

        PolyTopologyStats {
            used_vertex_count: self.used_vertex_count,
            face_count: self.face_count,
            undirected_edge_count: self.edges.len(),
            boundary_edge_count: boundary,
            interior_manifold_edge_count: interior_manifold,
            non_manifold_edge_count: non_manifold,
            inverted_shared_edge_count: inverted,
            euler_characteristic: v - e + f,
        }
    }

    /// 返回与给定无向边相邻的面与朝向信息 `(face_idx, forward: u < v)`。
    pub fn edge_halfedges(&self, u: u32, v: u32) -> &[(usize, bool)] {
        let key = if u < v { (u, v) } else { (v, u) };
        self.edges.get(&key).map(Vec::as_slice).unwrap_or(&[])
    }

    /// 遍历全部无向边及其关联面条目。
    pub(crate) fn iter_edges(&self) -> impl Iterator<Item = ((u32, u32), &[(usize, bool)])> {
        self.edges
            .iter()
            .map(|(&edge, refs)| (edge, refs.as_slice()))
    }

    /// 返回与给定无向边相邻的面索引列表。
    pub fn edge_faces(&self, u: u32, v: u32) -> Vec<usize> {
        let key = if u < v { (u, v) } else { (v, u) };
        self.edges
            .get(&key)
            .map(|list| list.iter().map(|&(f, _)| f).collect())
            .unwrap_or_default()
    }

    /// 返回共享顶点 `v` 的面索引列表。
    pub fn vertex_faces(&self, v: u32) -> &[usize] {
        self.vertex_faces
            .get(v as usize)
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }

    /// 返回与 `face` 共享至少一条边的邻居面（去重有序）。
    pub fn face_neighbors(&self, mesh: &PolyMesh, face: usize) -> Vec<usize> {
        let mut out = BTreeSet::new();
        if let Some(slice) = mesh.face_slice(face) {
            let n = slice.len();
            for i in 0..n {
                let u = slice[i];
                let v = slice[(i + 1) % n];
                for other in self.edge_faces(u, v) {
                    if other != face {
                        out.insert(other);
                    }
                }
            }
        }
        out.into_iter().collect()
    }
}
