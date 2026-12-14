use std::collections::{HashMap, HashSet};

use crate::halfedge::PolyHalfEdge;
use crate::ops::{add3, compact_poly_mesh, dot3, fail, newell_normal, normalize3, scale3, sub3};
use crate::polymesh::PolyMesh;
use crate::validate::{validate_poly_mesh, PolyError};

#[inline]
fn lerp3(a: [f64; 3], b: [f64; 3], t: f64) -> [f64; 3] {
    add3(a, scale3(sub3(b, a), t))
}

#[inline]
fn edge_key(a: u32, b: u32) -> (u32, u32) {
    if a < b {
        (a, b)
    } else {
        (b, a)
    }
}

/// M3 算子 1a：沿指定面 `face_idx` 内的两个非相邻顶点切分多边形面。
pub fn split_face_by_vertices(
    mesh: &PolyMesh,
    face_idx: u32,
    va: u32,
    vb: u32,
) -> Result<PolyMesh, PolyError> {
    validate_poly_mesh(mesh)?;
    let f_idx = face_idx as usize;
    let slice = mesh.face_slice(f_idx).ok_or_else(|| {
        fail(format!(
            "面索引 {face_idx} 越界（总面数 {}）",
            mesh.face_count()
        ))
    })?;
    let n = slice.len();
    let Some(pos_a) = slice.iter().position(|&v| v == va) else {
        return Err(fail(format!("顶点 {va} 不属于面 {face_idx}")));
    };
    let Some(pos_b) = slice.iter().position(|&v| v == vb) else {
        return Err(fail(format!("顶点 {vb} 不属于面 {face_idx}")));
    };
    if pos_a == pos_b || (pos_a + 1) % n == pos_b || (pos_b + 1) % n == pos_a {
        return Err(fail("split_face 需要指定同一个多边形面内两个不相邻的顶点"));
    }

    let (i0, i1) = if pos_a < pos_b {
        (pos_a, pos_b)
    } else {
        (pos_b, pos_a)
    };
    let face1: Vec<u32> = slice[i0..=i1].to_vec();
    let mut face2: Vec<u32> = Vec::with_capacity(n - face1.len() + 2);
    face2.extend_from_slice(&slice[i1..]);
    face2.extend_from_slice(&slice[..=i0]);

    let mut next_faces = Vec::with_capacity(mesh.face_count() + 1);
    let mut face_cn = mesh.corner_normals.as_ref().map(|_| Vec::new());

    for f in 0..mesh.face_count() {
        if f == f_idx {
            if let (Some(dst), Some(src)) = (&mut face_cn, &mesh.corner_normals) {
                let start = mesh.face_offsets[f] as usize;
                let mut cn1 = Vec::with_capacity(face1.len());
                cn1.extend_from_slice(&src[start + i0..=start + i1]);
                let mut cn2 = Vec::with_capacity(face2.len());
                cn2.extend_from_slice(&src[start + i1..start + n]);
                cn2.extend_from_slice(&src[start..=start + i0]);
                dst.push(cn1);
                dst.push(cn2);
            }
            next_faces.push(face1.clone());
            next_faces.push(face2.clone());
            continue;
        }
        let start = mesh.face_offsets[f] as usize;
        let end = mesh.face_offsets[f + 1] as usize;
        next_faces.push(mesh.face_vertices[start..end].to_vec());
        if let (Some(dst), Some(src)) = (&mut face_cn, &mesh.corner_normals) {
            dst.push(src[start..end].to_vec());
        }
    }

    compact_poly_mesh(mesh.positions.clone(), next_faces, face_cn)
}

/// M3 算子 1b：按切割平面剖分指定单张多边形面，并在共享边自动插点消除 T-junction。
pub fn split_face_by_plane(
    mesh: &PolyMesh,
    face_idx: u32,
    plane_origin: [f64; 3],
    plane_normal: [f64; 3],
) -> Result<PolyMesh, PolyError> {
    knife_cut_plane(mesh, plane_origin, plane_normal, Some(&[face_idx]))
}

/// M3 算子 2：按切割平面剖分全网或指定子面集（`knife_cut` 平面切分，共享边自动插点防 T-junction）。
pub fn knife_cut_plane(
    mesh: &PolyMesh,
    plane_origin: [f64; 3],
    plane_normal: [f64; 3],
    target_faces: Option<&[u32]>,
) -> Result<PolyMesh, PolyError> {
    validate_poly_mesh(mesh)?;
    if !plane_origin.iter().all(|c| c.is_finite()) {
        return Err(fail("切割平面原点包含非有限数"));
    }
    let unit_n = normalize3(plane_normal).ok_or_else(|| fail("切割平面法向长度不能为 0"))?;

    let scope: HashSet<usize> = match target_faces {
        Some(list) => {
            if list.is_empty() {
                return Err(fail("target_faces 不能为空"));
            }
            let mut set = HashSet::with_capacity(list.len());
            for &f in list {
                let idx = f as usize;
                if idx >= mesh.face_count() {
                    return Err(fail(format!("面索引 {f} 越界")));
                }
                set.insert(idx);
            }
            set
        }
        None => (0..mesh.face_count()).collect(),
    };

    const EPS: f64 = 1e-8;
    let mut positions = mesh.positions.clone();
    let signed_dist: Vec<f64> = positions
        .iter()
        .map(|&p| {
            let d = dot3(sub3(p, plane_origin), unit_n);
            if d.abs() <= EPS {
                0.0
            } else {
                d
            }
        })
        .collect();

    // 在待切割面集的跨平面边上创建唯一共享中点（同步写入所有相邻面，绝不产生 T-junction）。
    let mut edge_split_v: HashMap<(u32, u32), u32> = HashMap::new();
    for &f in &scope {
        let slice = mesh.face_slice(f).unwrap_or(&[]);
        let arity = slice.len();
        for i in 0..arity {
            let u = slice[i];
            let v = slice[(i + 1) % arity];
            let du = signed_dist[u as usize];
            let dv = signed_dist[v as usize];
            if (du > 0.0 && dv < 0.0) || (du < 0.0 && dv > 0.0) {
                let key = edge_key(u, v);
                if let std::collections::hash_map::Entry::Vacant(slot) = edge_split_v.entry(key) {
                    let t = du / (du - dv);
                    let p_new = lerp3(positions[u as usize], positions[v as usize], t);
                    let new_idx = u32::try_from(positions.len())
                        .map_err(|_| fail("切分后顶点数超出 u32 上限"))?;
                    positions.push(p_new);
                    slot.insert(new_idx);
                }
            }
        }
    }

    let dist_of = |v: u32| -> f64 {
        let idx = v as usize;
        if idx < signed_dist.len() {
            signed_dist[idx]
        } else {
            0.0
        }
    };

    let mut next_faces: Vec<Vec<u32>> = Vec::with_capacity(mesh.face_count() + scope.len());
    let mut face_cn = mesh.corner_normals.as_ref().map(|_| Vec::new());
    let mut split_count = 0usize;

    for f in 0..mesh.face_count() {
        let start = mesh.face_offsets[f] as usize;
        let end = mesh.face_offsets[f + 1] as usize;
        let slice = &mesh.face_vertices[start..end];
        let arity = slice.len();

        let mut aug = Vec::with_capacity(arity + 2);
        let mut aug_cn = Vec::with_capacity(arity + 2);

        for i in 0..arity {
            let u = slice[i];
            let v = slice[(i + 1) % arity];
            aug.push(u);
            if let Some(src) = &mesh.corner_normals {
                aug_cn.push(src[start + i]);
            }
            if let Some(&mid_v) = edge_split_v.get(&edge_key(u, v)) {
                aug.push(mid_v);
                if let Some(src) = &mesh.corner_normals {
                    let nu = src[start + i];
                    let nv = src[start + ((i + 1) % arity)];
                    aug_cn.push(normalize3(add3(nu, nv)).unwrap_or(nu));
                }
            }
        }

        if !scope.contains(&f) {
            next_faces.push(aug);
            if let Some(dst) = &mut face_cn {
                dst.push(aug_cn);
            }
            continue;
        }

        let has_pos = aug.iter().any(|&v| dist_of(v) > 0.0);
        let has_neg = aug.iter().any(|&v| dist_of(v) < 0.0);
        if !has_pos || !has_neg {
            next_faces.push(aug);
            if let Some(dst) = &mut face_cn {
                dst.push(aug_cn);
            }
            continue;
        }

        // 统计零点（切割交叉点）；简单单次穿越恰好有两个隔离交点，构成两侧闭合环。
        let zero_positions: Vec<usize> = aug
            .iter()
            .enumerate()
            .filter_map(|(idx, &v)| if dist_of(v) == 0.0 { Some(idx) } else { None })
            .collect();

        if zero_positions.len() != 2 {
            // 若凹多边形多次往返跨平面或切过共线边界，拒绝复杂自交切分而非产生坏面。
            return Err(fail(format!(
                "面 {f} 与切割平面存在 {} 个交叉零点，当前 M3 仅支持简单单穿越平面切分",
                zero_positions.len()
            )));
        }

        let i0 = zero_positions[0];
        let i1 = zero_positions[1];
        let k = aug.len();
        if (i0 + 1) % k == i1 || (i1 + 1) % k == i0 {
            return Err(fail(format!("面 {f} 切割交点相邻，无法形成有效二分多边形")));
        }

        let ring1: Vec<u32> = aug[i0..=i1].to_vec();
        let mut ring2: Vec<u32> = Vec::with_capacity(k - ring1.len() + 2);
        ring2.extend_from_slice(&aug[i1..]);
        ring2.extend_from_slice(&aug[..=i0]);

        if ring1.len() >= 3 && ring2.len() >= 3 {
            split_count += 1;
            if let Some(dst) = &mut face_cn {
                let mut cn1 = Vec::with_capacity(ring1.len());
                cn1.extend_from_slice(&aug_cn[i0..=i1]);
                let mut cn2 = Vec::with_capacity(ring2.len());
                cn2.extend_from_slice(&aug_cn[i1..]);
                cn2.extend_from_slice(&aug_cn[..=i0]);
                dst.push(cn1);
                dst.push(cn2);
            }
            next_faces.push(ring1);
            next_faces.push(ring2);
        } else {
            next_faces.push(aug);
            if let Some(dst) = &mut face_cn {
                dst.push(aug_cn);
            }
        }
    }

    if split_count == 0 {
        return Err(fail("切割平面未将任何目标面剖分为两部分"));
    }

    let out = compact_poly_mesh(positions, next_faces, face_cn)?;
    let he = PolyHalfEdge::build(&out)?;
    if he.stats().non_manifold_edge_count > 0 {
        return Err(fail("切分结果出现非流形边，已拒绝"));
    }
    Ok(out)
}

#[derive(Clone, Copy)]
struct QuadStep {
    face: usize,
    left0: u32,
    right0: u32,
    left1: u32,
    right1: u32,
    edge0_key: (u32, u32),
    edge1_key: (u32, u32),
}

fn orient_quad_for_entry(face: &[u32], left0: u32, right0: u32) -> Option<(u32, u32)> {
    // 返回与边 (left0, right0) 相对的 (left1, right1)（保持绕序一致不扭曲）。
    if face.len() != 4 {
        return None;
    }
    for i in 0..4 {
        let a = face[i];
        let b = face[(i + 1) % 4];
        let c = face[(i + 2) % 4];
        let d = face[(i + 3) % 4];
        if a == left0 && b == right0 {
            return Some((d, c));
        }
        if b == left0 && a == right0 {
            return Some((c, d));
        }
    }
    None
}

/// M3 算子 3：四边面循环切分（Loop Cut），沿四边环带按比例 `factor` 切分，边界与非四边端自动对齐防 T-junction。
pub fn loop_cut(mesh: &PolyMesh, start_edge: [u32; 2], factor: f64) -> Result<PolyMesh, PolyError> {
    validate_poly_mesh(mesh)?;
    if !factor.is_finite() || factor <= 1e-6 || factor >= 1.0 - 1e-6 {
        return Err(fail(
            "loop_cut 的切分比例 factor 必须严格落在 (0, 1) 区间内",
        ));
    }
    let u0 = start_edge[0];
    let v0 = start_edge[1];
    if u0 == v0 || (u0 as usize) >= mesh.positions.len() || (v0 as usize) >= mesh.positions.len() {
        return Err(fail(format!("起始边 ({u0}, {v0}) 无效或越界")));
    }

    let he = PolyHalfEdge::build(mesh)?;
    let start_key = edge_key(u0, v0);
    let start_refs = he.edge_halfedges(u0, v0);
    if start_refs.is_empty() {
        return Err(fail(format!("网格中不存在边 ({u0}, {v0})")));
    }
    if start_refs.len() > 2 {
        return Err(fail("起始边为非流形边，拒绝 Loop Cut"));
    }

    let quad_faces_on_start: Vec<usize> = start_refs
        .iter()
        .map(|&(f, _)| f)
        .filter(|&f| mesh.face_slice(f).map(|s| s.len() == 4).unwrap_or(false))
        .collect();
    if quad_faces_on_start.is_empty() {
        return Err(fail("起始边未邻接任何四边面（quad），无法执行 Loop Cut"));
    }

    let mut visited_faces: HashSet<usize> = HashSet::new();
    let mut forward_steps: Vec<QuadStep> = Vec::new();
    let mut backward_steps: Vec<QuadStep> = Vec::new();

    let walk_dir = |first_face: Option<usize>,
                    init_left: u32,
                    init_right: u32,
                    visited: &mut HashSet<usize>|
     -> Result<(Vec<QuadStep>, bool), PolyError> {
        let mut steps = Vec::new();
        let Some(mut cur_face) = first_face else {
            return Ok((steps, false));
        };
        let mut cur_left = init_left;
        let mut cur_right = init_right;
        let mut cur_key = edge_key(cur_left, cur_right);
        let mut closed = false;

        while visited.insert(cur_face) {
            let slice = mesh.face_slice(cur_face).unwrap_or(&[]);
            let Some((next_left, next_right)) = orient_quad_for_entry(slice, cur_left, cur_right)
            else {
                visited.remove(&cur_face);
                break;
            };
            let next_key = edge_key(next_left, next_right);
            steps.push(QuadStep {
                face: cur_face,
                left0: cur_left,
                right0: cur_right,
                left1: next_left,
                right1: next_right,
                edge0_key: cur_key,
                edge1_key: next_key,
            });
            if next_key == start_key {
                closed = true;
                break;
            }
            let refs = he.edge_halfedges(next_left, next_right);
            if refs.len() > 2 {
                return Err(fail("Loop Cut 途中遇到非流形边，已拒绝"));
            }
            let next_face = refs.iter().map(|&(f, _)| f).find(|&f| f != cur_face);
            let Some(nf) = next_face else {
                break;
            };
            if mesh.face_slice(nf).map(|s| s.len()).unwrap_or(0) != 4 {
                break;
            }
            cur_face = nf;
            cur_left = next_left;
            cur_right = next_right;
            cur_key = next_key;
        }
        Ok((steps, closed))
    };

    let (fwd, fwd_closed) = walk_dir(Some(quad_faces_on_start[0]), u0, v0, &mut visited_faces)?;
    forward_steps.extend(fwd);

    if !fwd_closed {
        let other_face = start_refs.iter().map(|&(f, _)| f).find(|&f| {
            f != quad_faces_on_start[0] && mesh.face_slice(f).map(|s| s.len() == 4).unwrap_or(false)
        });
        let (bwd, _) = walk_dir(other_face, v0, u0, &mut visited_faces)?;
        backward_steps.extend(bwd);
    }

    let mut positions = mesh.positions.clone();
    let mut split_edge_mid: HashMap<(u32, u32), u32> = HashMap::new();
    let mut quad_splits: HashMap<usize, (Vec<u32>, Vec<u32>)> = HashMap::new();

    let mut register_mid = |left: u32, right: u32, t: f64| -> Result<u32, PolyError> {
        let key = edge_key(left, right);
        if let Some(&v) = split_edge_mid.get(&key) {
            return Ok(v);
        }
        let mid_idx =
            u32::try_from(positions.len()).map_err(|_| fail("Loop Cut 后顶点数超出 u32 上限"))?;
        positions.push(lerp3(
            positions[left as usize],
            positions[right as usize],
            t,
        ));
        split_edge_mid.insert(key, mid_idx);
        Ok(mid_idx)
    };

    for (steps, t) in [(&forward_steps, factor), (&backward_steps, 1.0 - factor)] {
        for step in steps {
            let m0 = register_mid(step.left0, step.right0, t)?;
            let m1 = register_mid(step.left1, step.right1, t)?;
            // 保持与原 quad 相同绕序：若 (left0 -> right0) 在原 quad 中同向，则拆成两张同向 quad。
            let slice = mesh.face_slice(step.face).unwrap_or(&[]);
            let forward_winding = slice
                .windows(2)
                .any(|w| w[0] == step.left0 && w[1] == step.right0)
                || (slice[3] == step.left0 && slice[0] == step.right0);
            let (q1, q2) = if forward_winding {
                (
                    vec![step.left0, m0, m1, step.left1],
                    vec![m0, step.right0, step.right1, m1],
                )
            } else {
                (
                    vec![step.left1, m1, m0, step.left0],
                    vec![m1, step.right1, step.right0, m0],
                )
            };
            quad_splits.insert(step.face, (q1, q2));
            let _ = (step.edge0_key, step.edge1_key);
        }
    }

    if quad_splits.is_empty() {
        return Err(fail("未找到可切分的四边面环带"));
    }

    let mut next_faces = Vec::with_capacity(mesh.face_count() + quad_splits.len());
    let mut face_cn = mesh.corner_normals.as_ref().map(|_| Vec::new());

    for f in 0..mesh.face_count() {
        if let Some((q1, q2)) = quad_splits.get(&f) {
            if let Some(dst) = &mut face_cn {
                let n1 = newell_normal(&positions, q1);
                let n2 = newell_normal(&positions, q2);
                dst.push(vec![n1; 4]);
                dst.push(vec![n2; 4]);
            }
            next_faces.push(q1.clone());
            next_faces.push(q2.clone());
            continue;
        }
        // 非切分面（例如非四边端帽）若共享被切边，同样插点以避免 T-junction。
        let start = mesh.face_offsets[f] as usize;
        let end = mesh.face_offsets[f + 1] as usize;
        let slice = &mesh.face_vertices[start..end];
        let arity = slice.len();
        let mut updated = Vec::with_capacity(arity + 2);
        let mut updated_cn = Vec::with_capacity(arity + 2);
        for i in 0..arity {
            let u = slice[i];
            let v = slice[(i + 1) % arity];
            updated.push(u);
            if let Some(src) = &mesh.corner_normals {
                updated_cn.push(src[start + i]);
            }
            if let Some(&m) = split_edge_mid.get(&edge_key(u, v)) {
                updated.push(m);
                if let Some(src) = &mesh.corner_normals {
                    let nu = src[start + i];
                    let nv = src[start + ((i + 1) % arity)];
                    updated_cn.push(normalize3(add3(nu, nv)).unwrap_or(nu));
                }
            }
        }
        next_faces.push(updated);
        if let Some(dst) = &mut face_cn {
            dst.push(updated_cn);
        }
    }

    let out = compact_poly_mesh(positions, next_faces, face_cn)?;
    let he_out = PolyHalfEdge::build(&out)?;
    if he_out.stats().non_manifold_edge_count > 0 {
        return Err(fail("Loop Cut 结果产生非流形边，已拒绝"));
    }
    Ok(out)
}

/// M3 算子 4：边坍缩（`collapse_edge`），强制校验 Link Condition 防非流形与坍缩退化。
pub fn collapse_edge(
    mesh: &PolyMesh,
    edge: [u32; 2],
    keep_factor: f64,
) -> Result<PolyMesh, PolyError> {
    validate_poly_mesh(mesh)?;
    if !keep_factor.is_finite() || !(0.0..=1.0).contains(&keep_factor) {
        return Err(fail("collapse_edge 的 keep_factor 必须在 [0, 1] 内"));
    }
    let u = edge[0];
    let v = edge[1];
    if u == v || (u as usize) >= mesh.positions.len() || (v as usize) >= mesh.positions.len() {
        return Err(fail(format!("待坍缩边 ({u}, {v}) 无效或越界")));
    }

    let he = PolyHalfEdge::build(mesh)?;
    let refs = he.edge_halfedges(u, v);
    if refs.is_empty() {
        return Err(fail(format!("网格中不存在边 ({u}, {v})")));
    }
    if refs.len() > 2 {
        return Err(fail("待坍缩边本身为非流形边，已拒绝"));
    }

    let neighbors_of = |vertex: u32| -> HashSet<u32> {
        let mut set = HashSet::new();
        for &f in he.vertex_faces(vertex) {
            let slice = mesh.face_slice(f).unwrap_or(&[]);
            let n = slice.len();
            for i in 0..n {
                if slice[i] == vertex {
                    set.insert(slice[(i + n - 1) % n]);
                    set.insert(slice[(i + 1) % n]);
                }
            }
        }
        set
    };

    // 拓扑 Link Condition 检查：若 u,v 的公共邻接点未完全落在 incident 邻接三角形对顶点上，
    // 坍缩将制造双边重复或非流形鳍面。
    let nu = neighbors_of(u);
    let nv = neighbors_of(v);
    let common: HashSet<u32> = nu.intersection(&nv).copied().collect();

    let mut tri_apices: HashSet<u32> = HashSet::new();
    let mut incident_faces: HashSet<usize> = HashSet::new();
    for &(f, _) in refs {
        incident_faces.insert(f);
        let slice = mesh.face_slice(f).unwrap_or(&[]);
        if slice.len() == 3 {
            for &w in slice {
                if w != u && w != v {
                    tri_apices.insert(w);
                }
            }
        }
    }

    // 检查所有公共邻顶点是否正好由坍缩边两侧的三角形对顶点解释（否则触发 Link Condition 失败）。
    if common.iter().any(|w| !tri_apices.contains(w)) {
        return Err(fail(
            "边坍缩违反拓扑 Link Condition（会导致非流形捏点或重复边），已拒绝",
        ));
    }

    // 坍缩后每个被影响的四边面降为三边，若存在不跨共享边的邻面退化到 <3 个顶点则拒绝。
    let mut positions = mesh.positions.clone();
    positions[u as usize] = lerp3(positions[u as usize], positions[v as usize], keep_factor);

    let mut next_faces = Vec::with_capacity(mesh.face_count());
    let mut face_cn = mesh.corner_normals.as_ref().map(|_| Vec::new());
    let mut seen_face_tuples: HashSet<Vec<u32>> = HashSet::with_capacity(mesh.face_count());

    for f in 0..mesh.face_count() {
        let start = mesh.face_offsets[f] as usize;
        let end = mesh.face_offsets[f + 1] as usize;
        let slice = &mesh.face_vertices[start..end];
        let contains_u = slice.contains(&u);
        let contains_v = slice.contains(&v);

        if contains_u && contains_v && slice.len() == 3 {
            // 邻接三角形直接随着边 (u, v) 坍缩消除。
            continue;
        }

        let mut updated = Vec::with_capacity(slice.len());
        let mut updated_cn = Vec::with_capacity(slice.len());
        for (ci, &w) in slice.iter().enumerate() {
            let mapped = if w == v { u } else { w };
            if !updated.contains(&mapped) {
                updated.push(mapped);
                if let Some(src) = &mesh.corner_normals {
                    updated_cn.push(src[start + ci]);
                }
            }
        }
        if updated.len() < 3 {
            return Err(fail(format!(
                "边坍缩会使面 {f} 退化为 {} 边形，已拒绝",
                updated.len()
            )));
        }
        let mut sorted = updated.clone();
        sorted.sort_unstable();
        if !seen_face_tuples.insert(sorted) {
            return Err(fail("边坍缩会导致重叠面或零体积扁平壳，已拒绝"));
        }
        if (contains_u || contains_v) && face_cn.is_some() {
            let n = newell_normal(&positions, &updated);
            updated_cn = vec![n; updated.len()];
        }
        next_faces.push(updated);
        if let Some(dst) = &mut face_cn {
            dst.push(updated_cn);
        }
    }

    let out = compact_poly_mesh(positions, next_faces, face_cn)?;
    let he_out = PolyHalfEdge::build(&out)?;
    if he_out.stats().non_manifold_edge_count > 0 {
        return Err(fail("边坍缩后产生非流形边，已拒绝"));
    }
    Ok(out)
}
