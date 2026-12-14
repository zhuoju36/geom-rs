use std::collections::{BTreeSet, HashMap, HashSet, VecDeque};

use crate::halfedge::PolyHalfEdge;
use crate::polymesh::PolyMesh;
use crate::validate::{validate_poly_mesh, PolyError};

/// 局部旋转描述（过 `origin`，绕 `axis` 旋转 `angle_rad` 弧度）。
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RotateSpec {
    pub origin: [f64; 3],
    pub axis: [f64; 3],
    pub angle_rad: f64,
}

/// 局部缩放描述（以 `origin` 为中心，支持各向异性 `[sx, sy, sz]`）。
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ScaleSpec {
    pub origin: [f64; 3],
    pub factors: [f64; 3],
}

/// 多边形子对象或整网变换描述（顺序：先 scale，再 rotate，最后 translate）。
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PolyTransformSpec {
    pub translate: Option<[f64; 3]>,
    pub rotate: Option<RotateSpec>,
    pub scale: Option<ScaleSpec>,
}

/// 变换/编辑作用的子对象集合。
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SubObjectTarget {
    All,
    Vertices(Vec<u32>),
    Edges(Vec<[u32; 2]>),
    Faces(Vec<u32>),
}

#[inline]
pub(crate) fn fail(msg: impl Into<String>) -> PolyError {
    PolyError::OperationFailed(msg.into())
}

pub(crate) fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub(crate) fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub(crate) fn scale3(v: [f64; 3], s: f64) -> [f64; 3] {
    [v[0] * s, v[1] * s, v[2] * s]
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(crate) fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn norm3(v: [f64; 3]) -> f64 {
    dot3(v, v).sqrt()
}

pub(crate) fn normalize3(v: [f64; 3]) -> Option<[f64; 3]> {
    let len = norm3(v);
    if len > 1e-12 && len.is_finite() {
        Some([v[0] / len, v[1] / len, v[2] / len])
    } else {
        None
    }
}

fn rotate_vec_rodrigues(v: [f64; 3], unit_axis: [f64; 3], angle_rad: f64) -> [f64; 3] {
    let (s, c) = angle_rad.sin_cos();
    let k_dot_v = dot3(unit_axis, v);
    let k_cross_v = cross3(unit_axis, v);
    [
        v[0] * c + k_cross_v[0] * s + unit_axis[0] * k_dot_v * (1.0 - c),
        v[1] * c + k_cross_v[1] * s + unit_axis[1] * k_dot_v * (1.0 - c),
        v[2] * c + k_cross_v[2] * s + unit_axis[2] * k_dot_v * (1.0 - c),
    ]
}

fn apply_transform_point(p: [f64; 3], spec: &PolyTransformSpec) -> Result<[f64; 3], PolyError> {
    let mut cur = p;
    if let Some(scale) = &spec.scale {
        if !scale.origin.iter().all(|c| c.is_finite())
            || !scale.factors.iter().all(|c| c.is_finite() && *c != 0.0)
        {
            return Err(fail("缩放参数无效或比例为 0"));
        }
        cur = [
            scale.origin[0] + (cur[0] - scale.origin[0]) * scale.factors[0],
            scale.origin[1] + (cur[1] - scale.origin[1]) * scale.factors[1],
            scale.origin[2] + (cur[2] - scale.origin[2]) * scale.factors[2],
        ];
    }
    if let Some(rot) = &spec.rotate {
        if !rot.origin.iter().all(|c| c.is_finite()) || !rot.angle_rad.is_finite() {
            return Err(fail("旋转中心或角度无效"));
        }
        let axis = normalize3(rot.axis).ok_or_else(|| fail("旋转轴向量长度不能为 0"))?;
        let rel = sub3(cur, rot.origin);
        cur = add3(rot.origin, rotate_vec_rodrigues(rel, axis, rot.angle_rad));
    }
    if let Some(delta) = &spec.translate {
        if !delta.iter().all(|c| c.is_finite()) {
            return Err(fail("平移向量包含非有限数"));
        }
        cur = add3(cur, *delta);
    }
    Ok(cur)
}

pub(crate) fn newell_normal(positions: &[[f64; 3]], face: &[u32]) -> [f64; 3] {
    let mut acc = [0.0_f64; 3];
    let n = face.len();
    for i in 0..n {
        let p = positions[face[i] as usize];
        let q = positions[face[(i + 1) % n] as usize];
        acc[0] += (p[1] - q[1]) * (p[2] + q[2]);
        acc[1] += (p[2] - q[2]) * (p[0] + q[0]);
        acc[2] += (p[0] - q[0]) * (p[1] + q[1]);
    }
    normalize3(acc).unwrap_or([0.0, 0.0, 1.0])
}

fn newell_area_vector(positions: &[[f64; 3]], face: &[u32]) -> [f64; 3] {
    let mut acc = [0.0_f64; 3];
    let n = face.len();
    for i in 0..n {
        let p = positions[face[i] as usize];
        let q = positions[face[(i + 1) % n] as usize];
        acc[0] += (p[1] - q[1]) * (p[2] + q[2]);
        acc[1] += (p[2] - q[2]) * (p[0] + q[0]);
        acc[2] += (p[0] - q[0]) * (p[1] + q[1]);
    }
    scale3(acc, 0.5)
}

fn dihedral_angle_deg(n1: [f64; 3], n2: [f64; 3]) -> f64 {
    let cos_theta = dot3(n1, n2).clamp(-1.0, 1.0);
    cos_theta.acos().to_degrees()
}

fn unique_valid_faces(mesh: &PolyMesh, faces: &[u32]) -> Result<BTreeSet<usize>, PolyError> {
    if faces.is_empty() {
        return Err(fail("面选择列表不能为空"));
    }
    let f_count = mesh.face_count();
    let mut set = BTreeSet::new();
    for &f in faces {
        let idx = f as usize;
        if idx >= f_count {
            return Err(fail(format!("面索引 {f} 越界（总面数 {f_count}）")));
        }
        set.insert(idx);
    }
    Ok(set)
}

pub(crate) fn compact_poly_mesh(
    positions: Vec<[f64; 3]>,
    faces: Vec<Vec<u32>>,
    face_corner_normals: Option<Vec<Vec<[f64; 3]>>>,
) -> Result<PolyMesh, PolyError> {
    if faces.is_empty() {
        return Err(fail("结果网格至少保留 1 个有效面"));
    }
    let mut used = vec![false; positions.len()];
    for face in &faces {
        for &v in face {
            if let Some(slot) = used.get_mut(v as usize) {
                *slot = true;
            }
        }
    }
    let mut remap = vec![u32::MAX; positions.len()];
    let mut next_positions = Vec::new();
    for (old_idx, is_used) in used.iter().enumerate() {
        if *is_used {
            let new_idx =
                u32::try_from(next_positions.len()).map_err(|_| fail("顶点数超出 u32 上限"))?;
            remap[old_idx] = new_idx;
            next_positions.push(positions[old_idx]);
        }
    }

    let mut face_offsets = Vec::with_capacity(faces.len() + 1);
    let mut face_vertices = Vec::new();
    let mut corner_normals = face_corner_normals.as_ref().map(|_| Vec::new());
    face_offsets.push(0);

    for (f_idx, face) in faces.into_iter().enumerate() {
        for v in face {
            face_vertices.push(remap[v as usize]);
        }
        if let (Some(cn_out), Some(src)) = (&mut corner_normals, &face_corner_normals) {
            if let Some(face_cn) = src.get(f_idx) {
                cn_out.extend_from_slice(face_cn);
            }
        }
        let end = u32::try_from(face_vertices.len()).map_err(|_| fail("面角总数超出 u32 上限"))?;
        face_offsets.push(end);
    }

    PolyMesh::from_csr(next_positions, face_offsets, face_vertices, corner_normals)
}

fn split_corner_normals_by_angle(
    mesh: &PolyMesh,
    he: &PolyHalfEdge,
    angle_threshold_deg: f64,
    smooth_strict_lt: bool,
    force_some: bool,
) -> Result<Option<Vec<[f64; 3]>>, PolyError> {
    let f_count = mesh.face_count();
    let face_normals: Vec<[f64; 3]> = (0..f_count)
        .map(|f| newell_normal(&mesh.positions, mesh.face_slice(f).unwrap_or(&[])))
        .collect();

    // 预计算每个顶点处相邻面之间的连通组（仅跨满足角度条件的内部边连通）。
    let mut corner_normals = vec![[0.0_f64; 3]; mesh.face_vertices.len()];
    let mut has_any_crease = false;

    for v_idx in 0..mesh.positions.len() {
        let incident = he.vertex_faces(v_idx as u32);
        if incident.is_empty() {
            continue;
        }
        let incident_set: HashSet<usize> = incident.iter().copied().collect();
        // 构建当前顶点关联面之间允许平滑跨越的邻接图。
        let mut adj: HashMap<usize, Vec<usize>> = HashMap::new();
        for &f in incident {
            let slice = mesh.face_slice(f).unwrap_or(&[]);
            let arity = slice.len();
            for i in 0..arity {
                let u = slice[i];
                let v = slice[(i + 1) % arity];
                if u != v_idx as u32 && v != v_idx as u32 {
                    continue;
                }
                for &(other_f, _) in he.edge_halfedges(u, v) {
                    if other_f != f && incident_set.contains(&other_f) {
                        let angle = dihedral_angle_deg(face_normals[f], face_normals[other_f]);
                        let smooth = if smooth_strict_lt {
                            angle + 1e-6 < angle_threshold_deg
                        } else {
                            angle <= angle_threshold_deg + 1e-6
                        };
                        if smooth {
                            adj.entry(f).or_default().push(other_f);
                        }
                    }
                }
            }
        }

        let mut visited: HashSet<usize> = HashSet::new();
        let mut vertex_group_normals = Vec::new();
        for &start_f in incident {
            if !visited.insert(start_f) {
                continue;
            }
            let mut group = vec![start_f];
            let mut queue = VecDeque::from([start_f]);
            while let Some(cur) = queue.pop_front() {
                if let Some(neighbors) = adj.get(&cur) {
                    for &next_f in neighbors {
                        if visited.insert(next_f) {
                            group.push(next_f);
                            queue.push_back(next_f);
                        }
                    }
                }
            }
            let mut sum = [0.0_f64; 3];
            for &gf in &group {
                sum = add3(sum, face_normals[gf]);
            }
            let avg = normalize3(sum).unwrap_or(face_normals[start_f]);
            vertex_group_normals.push((group, avg));
        }

        if vertex_group_normals.len() > 1 {
            has_any_crease = true;
        }

        for (group, avg) in vertex_group_normals {
            for f in group {
                let start = mesh.face_offsets[f] as usize;
                let end = mesh.face_offsets[f + 1] as usize;
                for c in start..end {
                    if mesh.face_vertices[c] == v_idx as u32 {
                        corner_normals[c] = avg;
                    }
                }
            }
        }
    }

    if !force_some && !has_any_crease {
        Ok(None)
    } else {
        Ok(Some(corner_normals))
    }
}

fn recompute_face_corner_normals(mesh: &PolyMesh) -> Vec<[f64; 3]> {
    let mut out = vec![[0.0_f64; 3]; mesh.face_vertices.len()];
    for f in 0..mesh.face_count() {
        let start = mesh.face_offsets[f] as usize;
        let end = mesh.face_offsets[f + 1] as usize;
        let n = newell_normal(&mesh.positions, &mesh.face_vertices[start..end]);
        for item in &mut out[start..end] {
            *item = n;
        }
    }
    out
}

/// M2 算子 1：变换子对象（顶点 / 边 / 面）或整张网格，保持半边拓扑连通不撕裂。
pub fn transform_subobjects(
    mesh: &PolyMesh,
    target: &SubObjectTarget,
    spec: &PolyTransformSpec,
) -> Result<PolyMesh, PolyError> {
    validate_poly_mesh(mesh)?;
    let v_count = mesh.positions.len();
    let f_count = mesh.face_count();
    let mut touched = BTreeSet::new();

    match target {
        SubObjectTarget::All => {
            for idx in 0..v_count {
                touched.insert(idx);
            }
        }
        SubObjectTarget::Vertices(verts) => {
            if verts.is_empty() {
                return Err(fail("顶点选择列表不能为空"));
            }
            for &v in verts {
                if (v as usize) >= v_count {
                    return Err(fail(format!("顶点索引 {v} 越界（总顶点数 {v_count}）")));
                }
                touched.insert(v as usize);
            }
        }
        SubObjectTarget::Edges(edges) => {
            if edges.is_empty() {
                return Err(fail("边选择列表不能为空"));
            }
            for &[a, b] in edges {
                if (a as usize) >= v_count || (b as usize) >= v_count || a == b {
                    return Err(fail(format!("边 ({a}, {b}) 无效或越界")));
                }
                touched.insert(a as usize);
                touched.insert(b as usize);
            }
        }
        SubObjectTarget::Faces(faces) => {
            let face_set = unique_valid_faces(mesh, faces)?;
            for f in face_set {
                for &v in mesh.face_slice(f).unwrap_or(&[]) {
                    touched.insert(v as usize);
                }
            }
        }
    }

    let mut positions = mesh.positions.clone();
    for idx in touched {
        positions[idx] = apply_transform_point(positions[idx], spec)?;
    }

    let mut result = PolyMesh {
        positions,
        face_offsets: mesh.face_offsets.clone(),
        face_vertices: mesh.face_vertices.clone(),
        corner_normals: mesh.corner_normals.clone(),
    };

    // 若原有逐角法向，同步刷新受影响面的法向以保持几何真实。
    if let Some(existing_cn) = &mesh.corner_normals {
        let mut next_cn = existing_cn.clone();
        if matches!(target, SubObjectTarget::All) && spec.scale.is_none() {
            if let Some(rot) = &spec.rotate {
                let axis = normalize3(rot.axis).ok_or_else(|| fail("旋转轴向量长度不能为 0"))?;
                for cn in &mut next_cn {
                    *cn = rotate_vec_rodrigues(*cn, axis, rot.angle_rad);
                }
            }
        } else {
            let mut dirty_faces: Vec<(usize, usize, [f64; 3])> = Vec::new();
            for f in 0..f_count {
                let start = result.face_offsets[f] as usize;
                let end = result.face_offsets[f + 1] as usize;
                let n = newell_normal(&result.positions, &result.face_vertices[start..end]);
                if result.face_vertices[start..end]
                    .iter()
                    .any(|&v| match target {
                        SubObjectTarget::All => true,
                        _ => result.positions[v as usize] != mesh.positions[v as usize],
                    })
                {
                    dirty_faces.push((start, end, n));
                }
            }
            for (start, end, n) in dirty_faces {
                for cn in &mut next_cn[start..end] {
                    *cn = n;
                }
            }
        }
        result.corner_normals = Some(next_cn);
    }

    validate_poly_mesh(&result)?;
    Ok(result)
}

/// M2 算子 2：挤出指定多边形面（保持选区内部共享边，周围边界边生成四边侧壁）。
pub fn extrude_faces(
    mesh: &PolyMesh,
    faces: &[u32],
    vector: Option<[f64; 3]>,
    distance: Option<f64>,
) -> Result<PolyMesh, PolyError> {
    validate_poly_mesh(mesh)?;
    let selected = unique_valid_faces(mesh, faces)?;
    let he = PolyHalfEdge::build(mesh)?;

    // 计算位移向量：显式 vector 优先，否则按选区面积加权法向 * distance。
    let offset = match (vector, distance) {
        (Some(v), _) => {
            if !v.iter().all(|c| c.is_finite()) || norm3(v) <= 1e-12 {
                return Err(fail("挤出位移向量不能为零向量或非有限值"));
            }
            v
        }
        (None, Some(d)) => {
            if !d.is_finite() || d.abs() <= 1e-12 {
                return Err(fail("挤出距离必须为非零有限数"));
            }
            let mut sum_area_vec = [0.0_f64; 3];
            for &f in &selected {
                let slice = mesh.face_slice(f).unwrap_or(&[]);
                sum_area_vec = add3(sum_area_vec, newell_area_vector(&mesh.positions, slice));
            }
            let dir = normalize3(sum_area_vec)
                .ok_or_else(|| fail("选区法向退化，无法确定挤出方向（请改用显式方向向量）"))?;
            scale3(dir, d)
        }
        (None, None) => return Err(fail("extrude_face 需要指定 vector 或 distance")),
    };

    // 检查选中区域边流形性，收集区域外边界有向半边 (u, v)。
    let mut boundary_edges: Vec<(u32, u32)> = Vec::new();
    let mut lifted_map: HashMap<u32, u32> = HashMap::new();
    let mut positions = mesh.positions.clone();

    for &f in &selected {
        let slice = mesh.face_slice(f).unwrap_or(&[]);
        let arity = slice.len();
        for i in 0..arity {
            let u = slice[i];
            let v = slice[(i + 1) % arity];
            let refs = he.edge_halfedges(u, v);
            if refs.len() > 2 {
                return Err(fail(format!("选区边界包含非流形边 ({u}, {v})，拒绝挤出")));
            }
            let has_other_selected = refs
                .iter()
                .any(|&(other_f, _)| other_f != f && selected.contains(&other_f));
            if !has_other_selected {
                boundary_edges.push((u, v));
            }
            if let std::collections::hash_map::Entry::Vacant(slot) = lifted_map.entry(u) {
                let new_idx = u32::try_from(positions.len())
                    .map_err(|_| fail("挤出后顶点数超出 u32 上限"))?;
                positions.push(add3(positions[u as usize], offset));
                slot.insert(new_idx);
            }
        }
    }

    let mut next_faces: Vec<Vec<u32>> =
        Vec::with_capacity(mesh.face_count() + boundary_edges.len());
    for f in 0..mesh.face_count() {
        let slice = mesh.face_slice(f).unwrap_or(&[]);
        if selected.contains(&f) {
            next_faces.push(slice.iter().map(|v| lifted_map[v]).collect());
        } else {
            next_faces.push(slice.to_vec());
        }
    }
    for (u, v) in boundary_edges {
        let u_top = lifted_map[&u];
        let v_top = lifted_map[&v];
        next_faces.push(vec![u, v, v_top, u_top]);
    }

    let had_cn = mesh.corner_normals.is_some();
    let out = compact_poly_mesh(positions, next_faces, None)?;
    if had_cn {
        let cn = recompute_face_corner_normals(&out);
        out.with_corner_normals(cn)
    } else {
        Ok(out)
    }
}

/// M2 算子 3：删除多边形面，保留其余 `3..=N` 面片与孤立顶点清理。
pub fn delete_faces(mesh: &PolyMesh, faces: &[u32]) -> Result<PolyMesh, PolyError> {
    validate_poly_mesh(mesh)?;
    let remove = unique_valid_faces(mesh, faces)?;
    if remove.len() >= mesh.face_count() {
        return Err(fail(format!(
            "不能删除全部 {} 个面，至少保留 1 个多边形面",
            mesh.face_count()
        )));
    }

    let mut next_faces = Vec::with_capacity(mesh.face_count() - remove.len());
    let mut face_cn = mesh.corner_normals.as_ref().map(|_| Vec::new());

    for f in 0..mesh.face_count() {
        if remove.contains(&f) {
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

/// M2 算子 4：将多个相邻单连通面合并为单一多边形（N-gon）。
pub fn merge_faces(mesh: &PolyMesh, faces: &[u32]) -> Result<PolyMesh, PolyError> {
    validate_poly_mesh(mesh)?;
    let selected = unique_valid_faces(mesh, faces)?;
    if selected.len() < 2 {
        return Err(fail("合并多边形面至少需要选中 2 个相邻面"));
    }
    let he = PolyHalfEdge::build(mesh)?;

    // 验证选中集合连通且内部共享边全部成对相反（无非流形/翻面共享边）。
    let first = *selected.iter().next().unwrap();
    let mut visited = HashSet::from([first]);
    let mut queue = VecDeque::from([first]);
    while let Some(cur) = queue.pop_front() {
        for other in he.face_neighbors(mesh, cur) {
            if selected.contains(&other) && visited.insert(other) {
                queue.push_back(other);
            }
        }
    }
    if visited.len() != selected.len() {
        return Err(fail("选中面不连通，无法合并为单一多边形面"));
    }

    // 收集选区外边界有向半边 (u -> v)。
    let mut boundary_next: HashMap<u32, Vec<u32>> = HashMap::new();
    let mut boundary_edge_count = 0usize;

    for &f in &selected {
        let slice = mesh.face_slice(f).unwrap_or(&[]);
        let arity = slice.len();
        for i in 0..arity {
            let u = slice[i];
            let v = slice[(i + 1) % arity];
            let refs = he.edge_halfedges(u, v);
            let selected_refs: Vec<(usize, bool)> = refs
                .iter()
                .copied()
                .filter(|&(of, _)| selected.contains(&of))
                .collect();
            match selected_refs.len() {
                1 => {
                    boundary_next.entry(u).or_default().push(v);
                    boundary_edge_count += 1;
                }
                2 => {
                    if selected_refs[0].1 == selected_refs[1].1 {
                        return Err(fail(format!(
                            "内部共享边 ({u}, {v}) 朝向相反冲突，无法直接合并"
                        )));
                    }
                }
                _ => {
                    return Err(fail(format!(
                        "选区内部存在非流形共享边 ({u}, {v})，无法合并"
                    )));
                }
            }
        }
    }

    if boundary_edge_count < 3 {
        return Err(fail("选区为闭合壳（外边界为空），无法合并为单一面"));
    }

    // 验证边界每个顶点出度/入度均为 1，且仅构成单一简单闭环（无内洞/捏点）。
    for (&u, nexts) in &boundary_next {
        if nexts.len() != 1 {
            return Err(fail(format!(
                "选区边界在顶点 {u} 处存在分叉或孤立环，无法合并为单一简单多边形"
            )));
        }
    }

    let start_v = *boundary_next.keys().min().unwrap();
    let mut ring = Vec::with_capacity(boundary_edge_count);
    let mut cur = start_v;
    let mut seen_ring = HashSet::new();
    loop {
        if !seen_ring.insert(cur) {
            return Err(fail("合并边界环存在自交/内洞，无法合并为单一多边形"));
        }
        ring.push(cur);
        let Some(nexts) = boundary_next.get(&cur) else {
            return Err(fail("合并边界环断裂，拓扑不完整"));
        };
        cur = nexts[0];
        if cur == start_v {
            break;
        }
    }

    if ring.len() != boundary_edge_count {
        return Err(fail(
            "选中面区域包含多个独立边界环或内洞，无法合并为单一简单多边形",
        ));
    }
    if ring.len() < 3 {
        return Err(fail("合并后环边数少于 3"));
    }

    let mut next_faces = Vec::with_capacity(mesh.face_count() - selected.len() + 1);
    let mut face_cn = mesh.corner_normals.as_ref().map(|_| Vec::new());

    for f in 0..mesh.face_count() {
        if selected.contains(&f) {
            if f == first {
                if let Some(dst) = &mut face_cn {
                    let n = newell_normal(&mesh.positions, &ring);
                    dst.push(vec![n; ring.len()]);
                }
                next_faces.push(ring.clone());
            }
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

/// M2 算子 5：合并多张多边形网格为一张复合网格（可选按容差焊接重合顶点）。
pub fn join_meshes(
    meshes: &[PolyMesh],
    weld_tolerance: Option<f64>,
) -> Result<PolyMesh, PolyError> {
    if meshes.is_empty() {
        return Err(fail("join 至少需要提供 1 个多边形网格"));
    }
    for m in meshes {
        validate_poly_mesh(m)?;
    }

    let any_cn = meshes.iter().any(|m| m.corner_normals.is_some());
    let mut positions = Vec::new();
    let mut faces = Vec::new();
    let mut face_cn: Option<Vec<Vec<[f64; 3]>>> = if any_cn { Some(Vec::new()) } else { None };

    for m in meshes {
        let base_v =
            u32::try_from(positions.len()).map_err(|_| fail("合并后顶点数超出 u32 上限"))?;
        positions.extend_from_slice(&m.positions);
        for f in 0..m.face_count() {
            let start = m.face_offsets[f] as usize;
            let end = m.face_offsets[f + 1] as usize;
            let slice = &m.face_vertices[start..end];
            faces.push(slice.iter().map(|&v| v + base_v).collect());
            if let Some(dst) = &mut face_cn {
                if let Some(src_cn) = &m.corner_normals {
                    dst.push(src_cn[start..end].to_vec());
                } else {
                    let n = newell_normal(&m.positions, slice);
                    dst.push(vec![n; slice.len()]);
                }
            }
        }
    }

    let combined = compact_poly_mesh(positions, faces, face_cn)?;
    if let Some(tol) = weld_tolerance {
        if !tol.is_finite() || tol < 0.0 {
            return Err(fail("weld_tolerance 必须是非负有限数"));
        }
        if tol > 0.0 {
            return weld_vertices_within_tolerance(&combined, tol);
        }
    }
    Ok(combined)
}

/// M2 算子 6：炸开网格为独立壳体（先按拓扑连通分量与未焊接折痕拆壳；或按 `by_faces=true` 拆成单面）。
pub fn explode_mesh(mesh: &PolyMesh, by_faces: bool) -> Result<Vec<PolyMesh>, PolyError> {
    validate_poly_mesh(mesh)?;
    let f_count = mesh.face_count();
    if f_count == 0 {
        return Err(fail("空网格无法炸开"));
    }

    if by_faces {
        let mut out = Vec::with_capacity(f_count);
        for f in 0..f_count {
            let start = mesh.face_offsets[f] as usize;
            let end = mesh.face_offsets[f + 1] as usize;
            let face_verts = mesh.face_vertices[start..end].to_vec();
            let cn = mesh
                .corner_normals
                .as_ref()
                .map(|src| vec![src[start..end].to_vec()]);
            out.push(compact_poly_mesh(
                mesh.positions.clone(),
                vec![face_verts],
                cn,
            )?);
        }
        return Ok(out);
    }

    let he = PolyHalfEdge::build(mesh)?;
    let mut adj = vec![Vec::<usize>::new(); f_count];
    for ((u, v), refs) in he.iter_edges() {
        if refs.len() != 2 {
            continue;
        }
        let f0 = refs[0].0;
        let f1 = refs[1].0;
        if let Some(cn) = &mesh.corner_normals {
            if !edge_corners_match(mesh, cn, f0, f1, u, v) {
                continue;
            }
        }
        adj[f0].push(f1);
        adj[f1].push(f0);
    }

    let mut visited = vec![false; f_count];
    let mut shells: Vec<Vec<usize>> = Vec::new();
    for start_f in 0..f_count {
        if visited[start_f] {
            continue;
        }
        visited[start_f] = true;
        let mut shell = vec![start_f];
        let mut queue = VecDeque::from([start_f]);
        while let Some(cur) = queue.pop_front() {
            for &next_f in &adj[cur] {
                if !visited[next_f] {
                    visited[next_f] = true;
                    shell.push(next_f);
                    queue.push_back(next_f);
                }
            }
        }
        shell.sort_unstable();
        shells.push(shell);
    }

    if shells.len() <= 1 {
        return Err(fail(
            "该网格仅包含 1 个连续焊接壳体，无法继续炸开（请先 Unweld 或传 byFaces=true）",
        ));
    }

    let mut out = Vec::with_capacity(shells.len());
    for shell in shells {
        let mut faces = Vec::with_capacity(shell.len());
        let mut cn = mesh.corner_normals.as_ref().map(|_| Vec::new());
        for f in shell {
            let start = mesh.face_offsets[f] as usize;
            let end = mesh.face_offsets[f + 1] as usize;
            faces.push(mesh.face_vertices[start..end].to_vec());
            if let (Some(dst), Some(src)) = (&mut cn, &mesh.corner_normals) {
                dst.push(src[start..end].to_vec());
            }
        }
        out.push(compact_poly_mesh(mesh.positions.clone(), faces, cn)?);
    }
    Ok(out)
}

fn edge_corners_match(
    mesh: &PolyMesh,
    cn: &[[f64; 3]],
    f0: usize,
    f1: usize,
    u: u32,
    v: u32,
) -> bool {
    let find_n = |f: usize, vert: u32| -> Option<[f64; 3]> {
        let start = mesh.face_offsets[f] as usize;
        let end = mesh.face_offsets[f + 1] as usize;
        for c in start..end {
            if mesh.face_vertices[c] == vert {
                return Some(cn[c]);
            }
        }
        None
    };
    let (Some(nu0), Some(nu1), Some(nv0), Some(nv1)) =
        (find_n(f0, u), find_n(f1, u), find_n(f0, v), find_n(f1, v))
    else {
        return false;
    };
    dot3(nu0, nu1) > 1.0 - 1e-5 && dot3(nv0, nv1) > 1.0 - 1e-5
}

fn weld_vertices_within_tolerance(mesh: &PolyMesh, tolerance: f64) -> Result<PolyMesh, PolyError> {
    let inv = 1.0 / tolerance.max(1e-9);
    let mut cell_map: HashMap<(i64, i64, i64), Vec<usize>> = HashMap::new();
    let mut remap = Vec::with_capacity(mesh.positions.len());
    let mut new_positions: Vec<[f64; 3]> = Vec::new();
    let tol_sq = tolerance * tolerance;

    for &p in &mesh.positions {
        let gx = (p[0] * inv).round() as i64;
        let gy = (p[1] * inv).round() as i64;
        let gz = (p[2] * inv).round() as i64;
        let mut matched = None;
        'search: for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(candidates) = cell_map.get(&(gx + dx, gy + dy, gz + dz)) {
                        for &cand in candidates {
                            let d = sub3(p, new_positions[cand]);
                            if dot3(d, d) <= tol_sq {
                                matched = Some(cand);
                                break 'search;
                            }
                        }
                    }
                }
            }
        }
        let target_idx = match matched {
            Some(c) => c,
            None => {
                let c = new_positions.len();
                new_positions.push(p);
                cell_map.entry((gx, gy, gz)).or_default().push(c);
                c
            }
        };
        remap.push(target_idx as u32);
    }

    let mut next_faces = Vec::new();
    let mut next_cn = mesh.corner_normals.as_ref().map(|_| Vec::new());

    for f in 0..mesh.face_count() {
        let start = mesh.face_offsets[f] as usize;
        let end = mesh.face_offsets[f + 1] as usize;
        let mut cleaned_face = Vec::with_capacity(end - start);
        let mut cleaned_cn = Vec::with_capacity(end - start);
        let mut seen = HashSet::new();

        for c in start..end {
            let rv = remap[mesh.face_vertices[c] as usize];
            if seen.insert(rv) {
                cleaned_face.push(rv);
                if let Some(src_cn) = &mesh.corner_normals {
                    cleaned_cn.push(src_cn[c]);
                }
            }
        }
        if cleaned_face.len() >= 3 {
            next_faces.push(cleaned_face);
            if let Some(dst) = &mut next_cn {
                dst.push(cleaned_cn);
            }
        }
    }

    compact_poly_mesh(new_positions, next_faces, next_cn)
}

/// M2 算子 7：按几何容差 + 二面角阈值焊接（`angle_deg` 以内平滑，超角保留折痕）。
pub fn weld_mesh(mesh: &PolyMesh, angle_deg: f64, tolerance: f64) -> Result<PolyMesh, PolyError> {
    validate_poly_mesh(mesh)?;
    if !angle_deg.is_finite() || !(0.0..=180.0).contains(&angle_deg) {
        return Err(fail("weld angle_deg 必须在 [0, 180] 度范围内"));
    }
    if !tolerance.is_finite() || tolerance < 0.0 {
        return Err(fail("weld tolerance 必须是非负有限数"));
    }

    let welded_geo = if tolerance > 0.0 {
        weld_vertices_within_tolerance(mesh, tolerance)?
    } else {
        mesh.clone()
    };
    let he = PolyHalfEdge::build(&welded_geo)?;
    let cn = split_corner_normals_by_angle(&welded_geo, &he, angle_deg, false, false)?;
    Ok(PolyMesh {
        positions: welded_geo.positions,
        face_offsets: welded_geo.face_offsets,
        face_vertices: welded_geo.face_vertices,
        corner_normals: cn,
    })
}

/// M2 算子 8：按角度拆分折痕法向（仅生成 `corner_normals`，绝不复制位置顶点、绝不撕裂半边邻接）。
pub fn unweld_mesh(mesh: &PolyMesh, angle_deg: f64) -> Result<PolyMesh, PolyError> {
    validate_poly_mesh(mesh)?;
    if !angle_deg.is_finite() || !(0.0..=180.0).contains(&angle_deg) {
        return Err(fail("unweld angle_deg 必须在 [0, 180] 度范围内"));
    }
    let he = PolyHalfEdge::build(mesh)?;
    let cn = split_corner_normals_by_angle(mesh, &he, angle_deg, true, true)?;
    Ok(PolyMesh {
        positions: mesh.positions.clone(),
        face_offsets: mesh.face_offsets.clone(),
        face_vertices: mesh.face_vertices.clone(),
        corner_normals: cn,
    })
}

/// M2 算子 8b：沿指定无向边拆分折痕法向（同样保持 `positions` 与半边连通完全不变）。
pub fn unweld_edges(mesh: &PolyMesh, crease_edges: &[[u32; 2]]) -> Result<PolyMesh, PolyError> {
    validate_poly_mesh(mesh)?;
    if crease_edges.is_empty() {
        return Err(fail("unweld_edges 需要至少指定一条边"));
    }
    let v_count = mesh.positions.len();
    let mut creased_set: HashSet<(u32, u32)> = HashSet::with_capacity(crease_edges.len());
    for &[a, b] in crease_edges {
        if (a as usize) >= v_count || (b as usize) >= v_count || a == b {
            return Err(fail(format!("边 ({a}, {b}) 无效或越界")));
        }
        creased_set.insert(if a < b { (a, b) } else { (b, a) });
    }

    let he = PolyHalfEdge::build(mesh)?;
    let f_count = mesh.face_count();
    let face_normals: Vec<[f64; 3]> = (0..f_count)
        .map(|f| newell_normal(&mesh.positions, mesh.face_slice(f).unwrap_or(&[])))
        .collect();
    let mut corner_normals = vec![[0.0_f64; 3]; mesh.face_vertices.len()];

    for v_idx in 0..v_count {
        let incident = he.vertex_faces(v_idx as u32);
        if incident.is_empty() {
            continue;
        }
        let incident_set: HashSet<usize> = incident.iter().copied().collect();
        let mut adj: HashMap<usize, Vec<usize>> = HashMap::new();
        for &f in incident {
            let slice = mesh.face_slice(f).unwrap_or(&[]);
            let arity = slice.len();
            for i in 0..arity {
                let u = slice[i];
                let v = slice[(i + 1) % arity];
                if u != v_idx as u32 && v != v_idx as u32 {
                    continue;
                }
                let key = if u < v { (u, v) } else { (v, u) };
                if creased_set.contains(&key) {
                    continue;
                }
                for &(other_f, _) in he.edge_halfedges(u, v) {
                    if other_f != f && incident_set.contains(&other_f) {
                        adj.entry(f).or_default().push(other_f);
                    }
                }
            }
        }
        let mut visited = HashSet::new();
        for &start_f in incident {
            if !visited.insert(start_f) {
                continue;
            }
            let mut group = vec![start_f];
            let mut queue = VecDeque::from([start_f]);
            while let Some(cur) = queue.pop_front() {
                if let Some(neighbors) = adj.get(&cur) {
                    for &next_f in neighbors {
                        if visited.insert(next_f) {
                            group.push(next_f);
                            queue.push_back(next_f);
                        }
                    }
                }
            }
            let mut sum = [0.0_f64; 3];
            for &gf in &group {
                sum = add3(sum, face_normals[gf]);
            }
            let avg = normalize3(sum).unwrap_or(face_normals[start_f]);
            for f in group {
                let start = mesh.face_offsets[f] as usize;
                let end = mesh.face_offsets[f + 1] as usize;
                for c in start..end {
                    if mesh.face_vertices[c] == v_idx as u32 {
                        corner_normals[c] = avg;
                    }
                }
            }
        }
    }

    Ok(PolyMesh {
        positions: mesh.positions.clone(),
        face_offsets: mesh.face_offsets.clone(),
        face_vertices: mesh.face_vertices.clone(),
        corner_normals: Some(corner_normals),
    })
}
