//! 网格数据结构、面积/包围盒、顶点焊接与法向。

use std::collections::HashMap;
use std::time::Duration;

use geom_core::math::{Box3, Point3, Vec3};

/// 三角网格：`indices` 三个一组，逆时针（右手）为正面。
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Mesh {
    pub positions: Vec<Point3>,
    /// 与 `positions` 同长的顶点法向。
    pub normals: Vec<Vec3>,
    pub indices: Vec<[u32; 3]>,
}

impl Mesh {
    pub fn triangle_count(&self) -> usize {
        self.indices.len()
    }

    pub fn vertex_count(&self) -> usize {
        self.positions.len()
    }

    pub fn is_empty(&self) -> bool {
        self.indices.is_empty()
    }

    pub fn bounds(&self) -> Option<Box3> {
        Box3::from_points(&self.positions)
    }

    /// 三角形面积和。
    pub fn area(&self) -> f64 {
        self.indices
            .iter()
            .map(|triangle| self.triangle_area(*triangle))
            .sum()
    }

    /// `[i]` 号三角形的面积。
    pub fn triangle_area(&self, triangle: [u32; 3]) -> f64 {
        let a = self.positions[triangle[0] as usize];
        let b = self.positions[triangle[1] as usize];
        let c = self.positions[triangle[2] as usize];
        let cross = (b - a).cross(c - a);
        0.5 * cross.length()
    }

    /// `[i]` 号三角形的单位法向；退化时返回 `None`。
    pub fn triangle_normal(&self, triangle: [u32; 3]) -> Option<Vec3> {
        let a = self.positions[triangle[0] as usize];
        let b = self.positions[triangle[1] as usize];
        let c = self.positions[triangle[2] as usize];
        (b - a).cross(c - a).normalized()
    }

    /// 三角形顶点倒序（翻转朝向）。
    pub fn flip_triangle(&mut self, index: usize) {
        self.indices[index].swap(1, 2);
    }

    /// 所有三角形朝外/与顶点法向一致时重算法向（面积加权）。
    pub fn recompute_normals(&mut self) {
        let mut accumulated = vec![Vec3::ZERO; self.positions.len()];
        for triangle in &self.indices {
            let a = self.positions[triangle[0] as usize];
            let b = self.positions[triangle[1] as usize];
            let c = self.positions[triangle[2] as usize];
            let cross = (b - a).cross(c - a);
            for index in triangle {
                accumulated[*index as usize] += cross;
            }
        }
        self.normals = accumulated
            .into_iter()
            .map(|normal| normal.normalized().unwrap_or(Vec3::Z))
            .collect();
    }

    /// 按空间哈希把距离不超过 `tolerance` 的顶点合并；返回合并掉的顶点数。
    ///
    /// 焊接后删除含重复下标的三角形，并重算法向。
    pub fn weld(&mut self, tolerance: f64) -> usize {
        if tolerance <= 0.0 || self.positions.is_empty() {
            return 0;
        }
        let cell = tolerance.max(1e-12);
        let mut buckets: HashMap<(i64, i64, i64), Vec<u32>> = HashMap::new();
        let mut remap: Vec<u32> = Vec::with_capacity(self.positions.len());
        let mut merged_positions: Vec<Point3> = Vec::new();
        let mut merged_count = 0usize;
        for point in &self.positions {
            let key = (
                (point.x / cell).floor() as i64,
                (point.y / cell).floor() as i64,
                (point.z / cell).floor() as i64,
            );
            let mut found = None;
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        if let Some(candidates) = buckets.get(&(key.0 + dx, key.1 + dy, key.2 + dz))
                        {
                            for candidate in candidates {
                                let other = merged_positions[*candidate as usize];
                                if other.distance_to(*point) <= tolerance {
                                    found = Some(*candidate);
                                    break;
                                }
                            }
                        }
                        if found.is_some() {
                            break;
                        }
                    }
                    if found.is_some() {
                        break;
                    }
                }
                if found.is_some() {
                    break;
                }
            }
            match found {
                Some(candidate) => {
                    remap.push(candidate);
                    merged_count += 1;
                }
                None => {
                    let candidate = merged_positions.len() as u32;
                    merged_positions.push(*point);
                    buckets.entry(key).or_default().push(candidate);
                    remap.push(candidate);
                }
            }
        }
        if merged_count == 0 {
            return 0;
        }
        self.positions = merged_positions;
        let mut indices = Vec::with_capacity(self.indices.len());
        for triangle in &self.indices {
            let a = remap[triangle[0] as usize];
            let b = remap[triangle[1] as usize];
            let c = remap[triangle[2] as usize];
            if a != b && b != c && a != c {
                indices.push([a, b, c]);
            }
        }
        self.indices = indices;
        self.recompute_normals();
        merged_count
    }
}

/// 单面三角化统计。
#[derive(Clone, Debug, PartialEq)]
pub struct FaceStats {
    pub face: usize,
    /// 基础（未细分）参数三角形数。
    pub base_triangles: usize,
    /// 最终保留的 3D 三角形数。
    pub triangles: usize,
    /// 被跳过的面给出原因。
    pub skipped: bool,
    pub reason: Option<String>,
}

/// 整体三角化统计。
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MeshStats {
    pub faces: usize,
    pub tessellated_faces: usize,
    pub skipped_faces: usize,
    pub base_triangles: usize,
    pub triangles: usize,
    pub vertices: usize,
    pub welded_vertices: usize,
    /// 全局细分级别（`1→4` 的轮数）。
    pub refinement_level: u32,
    pub elapsed: Duration,
}

/// 三角化选项（对应 `tessellate(brep, {deflection, angle, maxTriangles})`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TessellationOptions {
    /// 弦高误差上限（模型单位）。
    pub deflection: f64,
    /// 相邻三角形法向夹角上限（弧度）。
    pub angle: f64,
    /// 三角形总数上限；细分级别会按此预算回退。
    pub max_triangles: usize,
    /// 顶点焊接容差；缺省由 Brep 容差与包围盒尺寸推导。
    pub weld_tolerance: Option<f64>,
}

impl Default for TessellationOptions {
    fn default() -> Self {
        Self {
            deflection: 0.01,
            angle: 0.35,
            max_triangles: 1_000_000,
            weld_tolerance: None,
        }
    }
}

/// 三角化结果：网格 + 统计 + 逐面状态 + 警告。
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TessellationResult {
    pub mesh: Mesh,
    pub stats: MeshStats,
    pub face_stats: Vec<FaceStats>,
    pub warnings: Vec<String>,
}

impl TessellationResult {
    /// 是否所有面都成功三角化。
    pub fn is_complete(&self) -> bool {
        self.stats.skipped_faces == 0
    }
}
