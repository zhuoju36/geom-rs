//! `geom-poly`：多边形网格内核（ADR-0069 M0a）。
//!
//! 以 CSR 面表（`face_offsets` + `face_vertices`）作为三角 / 四边 / 任意 `N`-gon
//! （`N >= 3`）的唯一真拓扑，区分几何位置顶点（半边拓扑连通）与逐角法向
//! （`corner_normals`，支撑硬边/折痕而不撕裂邻接），并按需派生渲染与拾取用的
//! `TriCache`（含 `face_of_triangle` 与边界线框索引）。

#![forbid(unsafe_code)]

pub mod halfedge;
pub mod io;
pub mod ops;
pub mod ops_m3;
pub mod polymesh;
pub mod tri_cache;
pub mod validate;

pub use halfedge::{PolyHalfEdge, PolyTopologyStats};
pub use io::{parse_obj, parse_ply, write_obj, write_ply};
pub use ops::{
    delete_faces, explode_mesh, extrude_faces, join_meshes, merge_faces, transform_subobjects,
    unweld_edges, unweld_mesh, weld_mesh, PolyTransformSpec, RotateSpec, ScaleSpec,
    SubObjectTarget,
};
pub use ops_m3::{
    collapse_edge, knife_cut_plane, loop_cut, split_face_by_plane, split_face_by_vertices,
};
pub use polymesh::{PolyCounts, PolyMesh};
pub use tri_cache::{tri_cache_hash_u64, RenderMeshBuffers, TriCache};
pub use validate::{validate_poly_mesh, PolyError};
