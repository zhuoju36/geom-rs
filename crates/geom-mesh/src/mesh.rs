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

/// T 型接缝（zipper）：把一个落在边界边内部的顶点插入该边所在三角形。
///
/// 自适应细分会让相邻三角形/相邻面在共享边上取不同细分级别：一侧有额外顶点
/// （T 顶点），另一侧仍是整段边，焊接后表现为“洞”（边界边）。这里**不删除**
/// 任何三角形，只把 T 顶点插入对面三角形的边内部（原三角形二分），直到没有
/// 顶点落在边界边内部。插入的点与细侧共用同一个顶点，因此缝合后边严格成对。
impl Mesh {
    /// 返回插入的 T 顶点次数。
    pub fn stitch_t_junctions(&mut self, tolerance: f64) -> usize {
        if tolerance <= 0.0 || self.indices.len() < 2 {
            return 0;
        }
        let (min, max) = self.positions.iter().fold(
            (
                Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
                Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
            ),
            |(min, max), point| {
                (
                    Point3::new(min.x.min(point.x), min.y.min(point.y), min.z.min(point.z)),
                    Point3::new(max.x.max(point.x), max.y.max(point.y), max.z.max(point.z)),
                )
            },
        );
        let diagonal = (max - min).length().max(1.0);
        let cell = (diagonal / 64.0).max(tolerance * 8.0);
        let mut inserted = 0usize;
        // 每轮每个三角形最多插入一个 T 顶点；嵌套深度有限，轮数有上限。
        for _round in 0..64 {
            let mut edge_tris: HashMap<(u32, u32), Vec<usize>> =
                HashMap::with_capacity(self.indices.len() * 2);
            for (index, triangle) in self.indices.iter().enumerate() {
                for (a, b) in edge_pairs(*triangle) {
                    edge_tris.entry(ordered(a, b)).or_default().push(index);
                }
            }
            // 边界顶点空间网格：候选 T 顶点必然是某条边界边的端点。
            let mut grid: HashMap<(i64, i64, i64), Vec<u32>> = HashMap::new();
            for (edge, tris) in &edge_tris {
                if tris.len() != 1 {
                    continue;
                }
                for vertex in [edge.0, edge.1] {
                    let point = self.positions[vertex as usize];
                    let bucket = grid.entry(cell_of(point, cell)).or_default();
                    if !bucket.contains(&vertex) {
                        bucket.push(vertex);
                    }
                }
            }
            let mut insertions: HashMap<usize, (u32, u32, u32)> = HashMap::new();
            for (edge, tris) in &edge_tris {
                if tris.len() != 1 {
                    continue;
                }
                let triangle_index = tris[0];
                if insertions.contains_key(&triangle_index) {
                    continue;
                }
                let a = self.positions[edge.0 as usize];
                let b = self.positions[edge.1 as usize];
                let length = a.distance_to(b);
                if length <= 2.0 * tolerance {
                    continue;
                }
                let steps = ((length / cell).ceil() as usize).clamp(1, 128);
                'candidate: for step in 0..=steps {
                    let t = step as f64 / steps as f64;
                    let base = cell_of(a.lerp(b, t), cell);
                    for dx in -1..=1 {
                        for dy in -1..=1 {
                            for dz in -1..=1 {
                                let Some(candidates) =
                                    grid.get(&(base.0 + dx, base.1 + dy, base.2 + dz))
                                else {
                                    continue;
                                };
                                for candidate in candidates {
                                    if *candidate == edge.0 || *candidate == edge.1 {
                                        continue;
                                    }
                                    let point = self.positions[*candidate as usize];
                                    if point.distance_to(a) <= tolerance
                                        || point.distance_to(b) <= tolerance
                                    {
                                        continue;
                                    }
                                    if point_segment_distance(point, a, b) <= tolerance {
                                        insertions
                                            .insert(triangle_index, (edge.0, edge.1, *candidate));
                                        break 'candidate;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if insertions.is_empty() {
                break;
            }
            let mut indices = Vec::with_capacity(self.indices.len() + insertions.len());
            for (index, triangle) in self.indices.iter().enumerate() {
                let Some((a, b, w)) = insertions.get(&index) else {
                    indices.push(*triangle);
                    continue;
                };
                let split = |first: u32, second: u32, other: u32| -> ([u32; 3], [u32; 3]) {
                    ([first, *w, other], [*w, second, other])
                };
                let mut found = false;
                for position in 0..3 {
                    let first = triangle[position];
                    let second = triangle[(position + 1) % 3];
                    if (first == *a && second == *b) || (first == *b && second == *a) {
                        let (left, right) = split(first, second, triangle[(position + 2) % 3]);
                        indices.push(left);
                        indices.push(right);
                        found = true;
                        break;
                    }
                }
                if !found {
                    indices.push(*triangle);
                }
            }
            inserted += insertions.len();
            self.indices = indices;
        }
        inserted
    }
}

fn ordered(a: u32, b: u32) -> (u32, u32) {
    if a < b {
        (a, b)
    } else {
        (b, a)
    }
}

fn edge_pairs(triangle: [u32; 3]) -> [(u32, u32); 3] {
    [
        (triangle[0], triangle[1]),
        (triangle[1], triangle[2]),
        (triangle[2], triangle[0]),
    ]
}

fn cell_of(point: Point3, cell: f64) -> (i64, i64, i64) {
    (
        (point.x / cell).floor() as i64,
        (point.y / cell).floor() as i64,
        (point.z / cell).floor() as i64,
    )
}

fn point_segment_distance(point: Point3, a: Point3, b: Point3) -> f64 {
    let direction = b - a;
    let length_squared = direction.dot(direction);
    if !length_squared.is_finite() || length_squared == 0.0 {
        return point.distance_to(a);
    }
    let t = ((point - a).dot(direction) / length_squared).clamp(0.0, 1.0);
    point.distance_to(a + direction * t)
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
    /// T 型接缝缝合时插入的顶点数。
    pub stitched_vertices: usize,
    /// 自适应细分达到的最大二分深度（`1→4` 时代为全局 K 轮数）。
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stitch_t_junctions_rejects_invalid_inputs() {
        let mut empty = Mesh::default();
        assert_eq!(empty.stitch_t_junctions(1e-6), 0);

        let mut single = Mesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
            normals: Vec::new(),
            indices: vec![[0, 1, 2]],
        };
        assert_eq!(single.stitch_t_junctions(1e-6), 0);
        assert_eq!(single.stitch_t_junctions(0.0), 0);
    }

    #[test]
    fn stitch_t_junctions_splits_triangle_at_boundary_vertex() {
        // 大三角形 ABC 的 AB 边内部有来自相邻小三角形的 T 顶点 M。
        let mut mesh = Mesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0), // A = 0
                Point3::new(2.0, 0.0, 0.0), // B = 1
                Point3::new(0.0, 2.0, 0.0), // C = 2
                Point3::new(1.0, 0.0, 0.0), // M = 3
                Point3::new(1.0, 1.0, 0.0), // D = 4
            ],
            normals: Vec::new(),
            indices: vec![[0, 1, 2], [0, 3, 4], [3, 1, 4]],
        };
        let before = mesh.triangle_count();
        let inserted = mesh.stitch_t_junctions(1e-9);
        assert!(inserted >= 1, "应至少插入一次 T 顶点：{inserted}");
        assert_eq!(mesh.positions.len(), 5, "缝合不新增空间顶点");
        assert!(mesh.triangle_count() > before);
        // 原先的 AB 边界边被 M 拆成两条，A/M/B 都参与三角化。
        for vertex in [0u32, 1, 3] {
            assert!(mesh.indices.iter().flatten().any(|index| *index == vertex));
        }
    }
}
