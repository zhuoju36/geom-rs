use std::fmt;

use crate::polymesh::PolyMesh;

/// `geom-poly` 校验与读写错误。
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PolyError {
    NonFinitePosition(usize),
    InvalidOffsets(String),
    InvalidFaceArity {
        face: usize,
        arity: usize,
    },
    IndexOutOfBounds {
        face: usize,
        corner: usize,
        vertex: u32,
        vertex_count: usize,
    },
    DuplicateVertexInFace {
        face: usize,
        vertex: u32,
    },
    InvalidCornerNormals(String),
    ParseError(String),
    OperationFailed(String),
}

impl fmt::Display for PolyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonFinitePosition(v) => write!(f, "顶点 {v} 包含非有限坐标"),
            Self::InvalidOffsets(msg) => write!(f, "无效的 face_offsets：{msg}"),
            Self::InvalidFaceArity { face, arity } => {
                write!(f, "第 {face} 个面有 {arity} 个角，至少需要 3 个顶点")
            }
            Self::IndexOutOfBounds {
                face,
                corner,
                vertex,
                vertex_count,
            } => write!(
                f,
                "第 {face} 个面第 {corner} 角顶点索引 {vertex} 越界（总顶点数 {vertex_count}）"
            ),
            Self::DuplicateVertexInFace { face, vertex } => {
                write!(f, "第 {face} 个面内重复引用同一顶点 {vertex}")
            }
            Self::InvalidCornerNormals(msg) => write!(f, "无效的逐角法向：{msg}"),
            Self::ParseError(msg) => write!(f, "解析网格失败：{msg}"),
            Self::OperationFailed(msg) => write!(f, "{msg}"),
        }
    }
}

impl std::error::Error for PolyError {}

/// 严格校验 `PolyMesh` 面表与可选逐角法向不变量（支持任意 `N >= 3` 边面）。
pub fn validate_poly_mesh(mesh: &PolyMesh) -> Result<(), PolyError> {
    for (idx, &pos) in mesh.positions.iter().enumerate() {
        if !pos.iter().all(|c| c.is_finite()) {
            return Err(PolyError::NonFinitePosition(idx));
        }
    }
    if mesh.face_offsets.is_empty() {
        return Err(PolyError::InvalidOffsets(
            "face_offsets 不能为空（0 个面时至少为 [0]）".to_owned(),
        ));
    }
    if mesh.face_offsets[0] != 0 {
        return Err(PolyError::InvalidOffsets(format!(
            "face_offsets[0] 必须为 0，实际 {}",
            mesh.face_offsets[0]
        )));
    }
    let last = *mesh.face_offsets.last().unwrap_or(&0) as usize;
    if last != mesh.face_vertices.len() {
        return Err(PolyError::InvalidOffsets(format!(
            "face_offsets 末项 {last} 与 face_vertices 长度 {} 不一致",
            mesh.face_vertices.len()
        )));
    }

    let v_count = mesh.positions.len();
    let f_count = mesh.face_offsets.len() - 1;
    let mut seen: Vec<u32> = Vec::new();
    for face in 0..f_count {
        let start = mesh.face_offsets[face] as usize;
        let end = mesh.face_offsets[face + 1] as usize;
        if end < start {
            return Err(PolyError::InvalidOffsets(format!(
                "face_offsets[{}]={} 小于前项 {}",
                face + 1,
                end,
                start
            )));
        }
        let arity = end - start;
        if arity < 3 {
            return Err(PolyError::InvalidFaceArity { face, arity });
        }
        seen.clear();
        for (offset, &v) in mesh.face_vertices[start..end].iter().enumerate() {
            if (v as usize) >= v_count {
                return Err(PolyError::IndexOutOfBounds {
                    face,
                    corner: offset,
                    vertex: v,
                    vertex_count: v_count,
                });
            }
            if seen.contains(&v) {
                return Err(PolyError::DuplicateVertexInFace { face, vertex: v });
            }
            seen.push(v);
        }
    }

    if let Some(normals) = &mesh.corner_normals {
        if normals.len() != mesh.face_vertices.len() {
            return Err(PolyError::InvalidCornerNormals(format!(
                "长度 {} 必须等于角总数 {}",
                normals.len(),
                mesh.face_vertices.len()
            )));
        }
        for (idx, n) in normals.iter().enumerate() {
            if !n.iter().all(|c| c.is_finite()) {
                return Err(PolyError::InvalidCornerNormals(format!(
                    "第 {idx} 角法向包含非有限数"
                )));
            }
            let len_sq = n[0] * n[0] + n[1] * n[1] + n[2] * n[2];
            if len_sq <= 1e-24 {
                return Err(PolyError::InvalidCornerNormals(format!(
                    "第 {idx} 角法向为零向量"
                )));
            }
        }
    }

    Ok(())
}
