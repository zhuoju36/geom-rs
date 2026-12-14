use crate::polymesh::PolyMesh;
use crate::validate::PolyError;

/// 从 Wavefront OBJ 解析任意边数多边形网格（`3..=N`，不强制三角化）。
///
/// 若 `f` 行带 `v/vt/vn` 且提供 `vn`，同步恢复 `corner_normals` 以保留硬边折痕。
pub fn parse_obj(text: &str) -> Result<PolyMesh, PolyError> {
    let mut positions: Vec<[f64; 3]> = Vec::new();
    let mut normals_pool: Vec<[f64; 3]> = Vec::new();
    let mut face_offsets: Vec<u32> = vec![0];
    let mut face_vertices: Vec<u32> = Vec::new();
    let mut corner_normal_indices: Vec<Option<usize>> = Vec::new();
    let mut any_normal = false;

    for (line_idx, raw_line) in text.lines().enumerate() {
        let line_no = line_idx + 1;
        let line = raw_line.split('#').next().unwrap_or("").trim();
        if line.is_empty() {
            continue;
        }
        let mut parts = line.split_whitespace();
        let Some(tag) = parts.next() else {
            continue;
        };
        match tag {
            "v" => {
                let coords: Vec<f64> = parts
                    .take(3)
                    .map(|s| s.parse::<f64>())
                    .collect::<Result<_, _>>()
                    .map_err(|_| {
                        PolyError::ParseError(format!("OBJ 第 {line_no} 行顶点坐标无效"))
                    })?;
                if coords.len() < 3 {
                    return Err(PolyError::ParseError(format!(
                        "OBJ 第 {line_no} 行顶点不足 3 维"
                    )));
                }
                positions.push([coords[0], coords[1], coords[2]]);
            }
            "vn" => {
                let coords: Vec<f64> = parts
                    .take(3)
                    .map(|s| s.parse::<f64>())
                    .collect::<Result<_, _>>()
                    .map_err(|_| PolyError::ParseError(format!("OBJ 第 {line_no} 行法向无效")))?;
                if coords.len() < 3 {
                    return Err(PolyError::ParseError(format!(
                        "OBJ 第 {line_no} 行法向不足 3 维"
                    )));
                }
                normals_pool.push([coords[0], coords[1], coords[2]]);
            }
            "f" => {
                let tokens: Vec<&str> = parts.collect();
                if tokens.len() < 3 {
                    return Err(PolyError::ParseError(format!(
                        "OBJ 第 {line_no} 行面不足 3 顶点"
                    )));
                }
                for token in tokens {
                    let mut segs = token.split('/');
                    let v_raw = segs.next().unwrap_or("");
                    let v_idx = resolve_obj_index(v_raw, positions.len(), line_no, "顶点")?;
                    face_vertices.push(v_idx as u32);
                    let _vt = segs.next();
                    if let Some(vn_raw) = segs.next().filter(|s| !s.is_empty()) {
                        let vn_idx =
                            resolve_obj_index(vn_raw, normals_pool.len(), line_no, "法向")?;
                        corner_normal_indices.push(Some(vn_idx));
                        any_normal = true;
                    } else {
                        corner_normal_indices.push(None);
                    }
                }
                let next = u32::try_from(face_vertices.len())
                    .map_err(|_| PolyError::ParseError("OBJ 面顶点总数超出 u32 上限".to_owned()))?;
                face_offsets.push(next);
            }
            _ => {}
        }
    }

    let corner_normals = if any_normal {
        let mut list = Vec::with_capacity(corner_normal_indices.len());
        for (i, opt) in corner_normal_indices.into_iter().enumerate() {
            let idx = opt.ok_or_else(|| {
                PolyError::ParseError(format!("OBJ 第 {i} 角缺失法向索引，混用带/不带 vn 的面"))
            })?;
            list.push(normals_pool[idx]);
        }
        Some(list)
    } else {
        None
    };

    PolyMesh::from_csr(positions, face_offsets, face_vertices, corner_normals)
}

fn resolve_obj_index(
    raw: &str,
    len: usize,
    line_no: usize,
    kind: &str,
) -> Result<usize, PolyError> {
    let signed: isize = raw.parse().map_err(|_| {
        PolyError::ParseError(format!("OBJ 第 {line_no} 行{kind}索引 '{raw}' 非法"))
    })?;
    let zero_based = if signed > 0 {
        signed - 1
    } else if signed < 0 {
        (len as isize) + signed
    } else {
        return Err(PolyError::ParseError(format!(
            "OBJ 第 {line_no} 行{kind}索引不能为 0"
        )));
    };
    if zero_based < 0 || (zero_based as usize) >= len {
        return Err(PolyError::ParseError(format!(
            "OBJ 第 {line_no} 行{kind}索引 {raw} 越界（共 {len} 项）"
        )));
    }
    Ok(zero_based as usize)
}

/// 写出保真多边形 OBJ（保留三边/四边/N-gon 原始面表；若带 `corner_normals` 则写出 `vn` 与 `f v//vn`）。
pub fn write_obj(mesh: &PolyMesh) -> Result<String, PolyError> {
    crate::validate::validate_poly_mesh(mesh)?;
    let mut out = String::from("# geom-poly OBJ (tri/quad/n-gon preserved)\n");
    for &[x, y, z] in &mesh.positions {
        out.push_str(&format!("v {} {} {}\n", fmt_f64(x), fmt_f64(y), fmt_f64(z)));
    }
    if let Some(cn) = &mesh.corner_normals {
        for &[nx, ny, nz] in cn {
            out.push_str(&format!(
                "vn {} {} {}\n",
                fmt_f64(nx),
                fmt_f64(ny),
                fmt_f64(nz)
            ));
        }
        for f in 0..mesh.face_count() {
            let start = mesh.face_offsets[f] as usize;
            let end = mesh.face_offsets[f + 1] as usize;
            out.push('f');
            for (local_i, &raw_v) in mesh.face_vertices[start..end].iter().enumerate() {
                let v = raw_v + 1;
                let vn = start + local_i + 1;
                out.push_str(&format!(" {v}//{vn}"));
            }
            out.push('\n');
        }
    } else {
        for f in 0..mesh.face_count() {
            let slice = mesh.face_slice(f).unwrap_or(&[]);
            out.push('f');
            for &v in slice {
                out.push_str(&format!(" {}", v + 1));
            }
            out.push('\n');
        }
    }
    Ok(out)
}

/// 从 ASCII PLY 解析多边形网格（`property list ... vertex_indices` 原样读入三/四/N-gon）。
pub fn parse_ply(text: &str) -> Result<PolyMesh, PolyError> {
    let mut lines = text.lines().enumerate();
    let mut vertex_count: Option<usize> = None;
    let mut face_count: Option<usize> = None;
    let mut current_element: Option<&str> = None;
    let mut header_ended = false;

    for (line_idx, raw) in &mut lines {
        let line = raw.trim();
        if line_idx == 0 && line != "ply" {
            return Err(PolyError::ParseError("PLY 首行必须是 'ply'".to_owned()));
        }
        if line == "end_header" {
            header_ended = true;
            break;
        }
        if let Some(rest) = line.strip_prefix("format ") {
            if !rest.starts_with("ascii ") {
                return Err(PolyError::ParseError(format!(
                    "geom-poly 当前仅支持 ASCII PLY（收到 {rest}）"
                )));
            }
        } else if let Some(rest) = line.strip_prefix("element ") {
            let mut it = rest.split_whitespace();
            let name = it.next().unwrap_or("");
            let count: usize = it.next().and_then(|s| s.parse().ok()).ok_or_else(|| {
                PolyError::ParseError(format!("PLY 第 {} 行 element 计数无效", line_idx + 1))
            })?;
            if name == "vertex" {
                vertex_count = Some(count);
                current_element = Some("vertex");
            } else if name == "face" {
                face_count = Some(count);
                current_element = Some("face");
            } else {
                current_element = None;
            }
        } else {
            let _ = current_element;
        }
    }

    if !header_ended {
        return Err(PolyError::ParseError("PLY 缺少 end_header".to_owned()));
    }
    let v_count = vertex_count.unwrap_or(0);
    let f_count = face_count.unwrap_or(0);

    let mut positions = Vec::with_capacity(v_count);
    while positions.len() < v_count {
        let (line_idx, raw) = lines
            .next()
            .ok_or_else(|| PolyError::ParseError("PLY 顶点数据提前结束".to_owned()))?;
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            continue;
        }
        let coords: Vec<f64> = trimmed
            .split_whitespace()
            .take(3)
            .map(|s| s.parse::<f64>())
            .collect::<Result<_, _>>()
            .map_err(|_| {
                PolyError::ParseError(format!("PLY 第 {} 行顶点解析失败", line_idx + 1))
            })?;
        if coords.len() < 3 {
            return Err(PolyError::ParseError(format!(
                "PLY 第 {} 行顶点不足 3 维",
                line_idx + 1
            )));
        }
        positions.push([coords[0], coords[1], coords[2]]);
    }

    let mut face_offsets = Vec::with_capacity(f_count + 1);
    let mut face_vertices = Vec::with_capacity(f_count * 4);
    face_offsets.push(0);
    let mut read_faces = 0usize;
    while read_faces < f_count {
        let (line_idx, raw) = lines
            .next()
            .ok_or_else(|| PolyError::ParseError("PLY 面数据提前结束".to_owned()))?;
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            continue;
        }
        let mut nums = trimmed.split_whitespace();
        let n_str = nums.next().unwrap_or("");
        let n: usize = n_str.parse().map_err(|_| {
            PolyError::ParseError(format!("PLY 第 {} 行面顶点数无效", line_idx + 1))
        })?;
        if n < 3 {
            return Err(PolyError::ParseError(format!(
                "PLY 第 {} 行面顶点数 {n} < 3",
                line_idx + 1
            )));
        }
        for _ in 0..n {
            let tok = nums.next().ok_or_else(|| {
                PolyError::ParseError(format!("PLY 第 {} 行面索引不足", line_idx + 1))
            })?;
            let idx: u32 = tok.parse().map_err(|_| {
                PolyError::ParseError(format!("PLY 第 {} 行顶点索引无效", line_idx + 1))
            })?;
            face_vertices.push(idx);
        }
        let next = u32::try_from(face_vertices.len())
            .map_err(|_| PolyError::ParseError("PLY 面顶点总数超出 u32 上限".to_owned()))?;
        face_offsets.push(next);
        read_faces += 1;
    }

    PolyMesh::from_csr(positions, face_offsets, face_vertices, None)
}

/// 写出 ASCII PLY（保留三边/四边/N-gon 多边形面表）。
pub fn write_ply(mesh: &PolyMesh) -> Result<String, PolyError> {
    crate::validate::validate_poly_mesh(mesh)?;
    let mut out = String::new();
    out.push_str("ply\nformat ascii 1.0\n");
    out.push_str("comment geom-poly tri/quad/n-gon preserved\n");
    out.push_str(&format!("element vertex {}\n", mesh.positions.len()));
    out.push_str("property float x\nproperty float y\nproperty float z\n");
    out.push_str(&format!("element face {}\n", mesh.face_count()));
    out.push_str("property list uchar uint vertex_indices\nend_header\n");
    for &[x, y, z] in &mesh.positions {
        out.push_str(&format!("{} {} {}\n", fmt_f64(x), fmt_f64(y), fmt_f64(z)));
    }
    for f in 0..mesh.face_count() {
        let slice = mesh.face_slice(f).unwrap_or(&[]);
        out.push_str(&format!("{}", slice.len()));
        for &v in slice {
            out.push_str(&format!(" {v}"));
        }
        out.push('\n');
    }
    Ok(out)
}

fn fmt_f64(v: f64) -> String {
    if v == 0.0 {
        return "0".to_owned();
    }
    let s = format!("{v:.9}");
    if s.contains('.') {
        let trimmed = s.trim_end_matches('0').trim_end_matches('.');
        if trimmed == "-0" {
            "0".to_owned()
        } else {
            trimmed.to_owned()
        }
    } else {
        s
    }
}
