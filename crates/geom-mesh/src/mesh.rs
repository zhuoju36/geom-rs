//! 网格数据结构、面积/包围盒、顶点焊接与法向。

use std::time::Duration;

use geom_core::math::{Box3, Point3, Vec3};

use crate::edgetris::{insert_edge_triangle, EdgeTris};
use crate::fasthash::{edge_key32, fx_map_with_capacity, FxHashMap};
use crate::parallel;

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
        self.weld_with_threads(tolerance, parallel::available_threads())
            .merged
    }

    /// 焊接的可并行实现，返回（合并掉的顶点数、因重复下标删除的三角形数）。
    ///
    /// **语义与顺序贪心逐位一致**：先用全部顶点建空间网格，并行地为每个顶点
    /// 收集“更早且距离 ≤ tolerance”的候选顶点（按原扫描顺序：27 邻格 → 格内
    /// 下标升序），再按顶点顺序做贪心决策（候选里第一个仍是“代表”的顶点
    /// 吸收当前点）。代表只可能是更早的顶点，因此候选集与顺序执行时桶里的
    /// 内容等价，输出与线程数无关。
    ///
    /// 退化输入（候选对爆炸/顶点很少）自动回退到顺序路径。
    pub(crate) fn weld_with_threads(&mut self, tolerance: f64, threads: usize) -> WeldOutcome {
        self.weld_with_threads_and_faces(tolerance, threads, None)
    }

    pub(crate) fn weld_with_threads_and_faces(
        &mut self,
        tolerance: f64,
        threads: usize,
        face_of_triangle: Option<&mut Vec<usize>>,
    ) -> WeldOutcome {
        if tolerance <= 0.0 || self.positions.is_empty() {
            return WeldOutcome::default();
        }
        let count = self.positions.len();
        let threads = parallel::clamp_threads(threads).min((count / WELD_POINTS_PER_THREAD).max(1));
        if threads <= 1 || count < MIN_PARALLEL_WELD_VERTICES {
            return self.weld_serial_and_faces(tolerance, face_of_triangle);
        }
        let cell = tolerance.max(1e-12);
        let grid = VertexGrid::new(&self.positions, cell);
        // 一次并行扫描：每段按顶点顺序收集 (顶点, 候选) 对；段内顶点升序、
        // 段间按顶点区间排列，因此拼接后天然按顶点分组（不需要先统计再填充，
        // 少一整轮 27 邻格探测与一次线程创建）。
        let per_segment_cap = MAX_WELD_PAIRS / threads.max(1) + 1;
        let segments: Vec<CandidateSegment> =
            parallel::parallel_ranges(count, threads, |start, end| {
                let mut segment: Vec<u32> = Vec::new();
                let mut counts: Vec<u32> = vec![0; end - start];
                let mut overflow = false;
                for point in start..end {
                    let before = segment.len();
                    grid.for_each_candidate(&self.positions, point, tolerance, |candidate| {
                        segment.push(candidate)
                    });
                    counts[point - start] = (segment.len() - before) as u32;
                    if segment.len() > per_segment_cap {
                        overflow = true;
                        break;
                    }
                }
                CandidateSegment {
                    counts,
                    candidates: segment,
                    overflow,
                }
            });
        let mut pairs: Vec<u32> = Vec::new();
        let mut offsets: Vec<usize> = Vec::with_capacity(count + 1);
        offsets.push(0);
        for segment in &segments {
            if segment.overflow {
                // 退化输入（大量重合点）：并行候选表过大，回退顺序路径。
                return self.weld_serial_and_faces(tolerance, face_of_triangle);
            }
            for count in &segment.counts {
                offsets.push(offsets[offsets.len() - 1] + *count as usize);
            }
        }
        let total = *offsets.last().expect("offsets 非空");
        if total > MAX_WELD_PAIRS {
            return self.weld_serial_and_faces(tolerance, face_of_triangle);
        }
        pairs.reserve(total);
        for segment in segments {
            pairs.extend_from_slice(&segment.candidates);
        }
        // 顺序决策：完全复刻“按顶点顺序贪心、取扫描顺序里第一个代表”的语义。
        let mut representative: Vec<u32> = (0..count as u32).collect();
        let mut remap: Vec<u32> = vec![0; count];
        let mut merged_positions: Vec<Point3> = Vec::with_capacity(count);
        let mut merged = 0usize;
        for point in 0..count {
            let mut chosen: Option<u32> = None;
            for &candidate in &pairs[offsets[point]..offsets[point + 1]] {
                if representative[candidate as usize] == candidate {
                    chosen = Some(candidate);
                    break;
                }
            }
            match chosen {
                Some(candidate) => {
                    remap[point] = remap[candidate as usize];
                    representative[point] = candidate;
                    merged += 1;
                }
                None => {
                    remap[point] = merged_positions.len() as u32;
                    merged_positions.push(self.positions[point]);
                }
            }
        }
        self.apply_weld(&merged_positions, &remap, merged, face_of_triangle)
    }

    /// 顺序贪心焊接（参考实现，也是小模型/退化输入的路径）。
    fn weld_serial_and_faces(
        &mut self,
        tolerance: f64,
        face_of_triangle: Option<&mut Vec<usize>>,
    ) -> WeldOutcome {
        let cell = tolerance.max(1e-12);
        let mut buckets: FxHashMap<(i64, i64, i64), Vec<u32>> = FxHashMap::default();
        let mut remap: Vec<u32> = Vec::with_capacity(self.positions.len());
        let mut merged_positions: Vec<Point3> = Vec::new();
        let mut merged = 0usize;
        for point in &self.positions {
            let key = cell_of(*point, cell);
            let mut found = None;
            'search: for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        let Some(candidates) = buckets.get(&(key.0 + dx, key.1 + dy, key.2 + dz))
                        else {
                            continue;
                        };
                        for candidate in candidates {
                            let other = merged_positions[*candidate as usize];
                            if other.distance_to(*point) <= tolerance {
                                found = Some(*candidate);
                                break 'search;
                            }
                        }
                    }
                }
            }
            match found {
                Some(candidate) => {
                    remap.push(candidate);
                    merged += 1;
                }
                None => {
                    let candidate = merged_positions.len() as u32;
                    merged_positions.push(*point);
                    buckets.entry(key).or_default().push(candidate);
                    remap.push(candidate);
                }
            }
        }
        self.apply_weld(&merged_positions, &remap, merged, face_of_triangle)
    }

    /// 用映射表重写顶点/三角形并重算法向；`merged == 0` 时保持网格原样。
    fn apply_weld(
        &mut self,
        merged_positions: &[Point3],
        remap: &[u32],
        merged: usize,
        face_of_triangle: Option<&mut Vec<usize>>,
    ) -> WeldOutcome {
        if merged == 0 {
            return WeldOutcome::default();
        }
        self.positions = merged_positions.to_vec();
        let mut indices = Vec::with_capacity(self.indices.len());
        let mut next_faces = face_of_triangle
            .as_ref()
            .map(|faces| Vec::with_capacity(faces.len()));
        let mut dropped = 0usize;
        for (tri_idx, triangle) in self.indices.iter().enumerate() {
            let a = remap[triangle[0] as usize];
            let b = remap[triangle[1] as usize];
            let c = remap[triangle[2] as usize];
            if a != b && b != c && a != c {
                indices.push([a, b, c]);
                if let (Some(out_faces), Some(in_faces)) =
                    (next_faces.as_mut(), face_of_triangle.as_ref())
                {
                    if let Some(&face) = in_faces.get(tri_idx) {
                        out_faces.push(face);
                    }
                }
            } else {
                dropped += 1;
            }
        }
        self.indices = indices;
        if let (Some(faces), Some(out_faces)) = (face_of_triangle, next_faces) {
            *faces = out_faces;
        }
        self.recompute_normals();
        WeldOutcome { merged, dropped }
    }
}

/// 焊接结果：合并掉的顶点数、因重复下标（a==b 等）删除的三角形数。
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct WeldOutcome {
    pub(crate) merged: usize,
    pub(crate) dropped: usize,
}

/// 并行焊接的最小顶点数（低于此值线程开销大于收益）。
pub(crate) const MIN_PARALLEL_WELD_VERTICES: usize = 2048;

/// 并行焊接每线程的目标顶点数（线数量 / 该值 = 线程数上限）。
const WELD_POINTS_PER_THREAD: usize = 2048;

/// 一段顶点区间的候选收集结果（并行焊接的一次扫描）。
struct CandidateSegment {
    /// 该段内每个顶点收集到的候选数（与顶点一一对应）。
    counts: Vec<u32>,
    /// 按顶点顺序拼接的候选顶点下标。
    candidates: Vec<u32>,
    /// 候选数超过上限（退化输入），需要回退顺序路径。
    overflow: bool,
}

/// 并行焊接的候选对上限（防御退化输入导致的内存爆炸）。
const MAX_WELD_PAIRS: usize = 16_000_000;

/// 顶点空间网格：格子 → 顶点下标的单链表（插入顺序 = 顶点下标顺序）。
///
/// 用“头/尾 + next 数组”而不是 `HashMap<cell, Vec<u32>>`：避免每个占用格子
/// 一次 Vec 分配，并且能同时 O(1) 追加与按插入顺序遍历。
struct VertexGrid {
    cell: f64,
    heads: FxHashMap<(i64, i64, i64), (u32, u32)>,
    next: Vec<u32>,
}

impl VertexGrid {
    fn new(positions: &[Point3], cell: f64) -> Self {
        let mut heads: FxHashMap<(i64, i64, i64), (u32, u32)> =
            fx_map_with_capacity(positions.len());
        let mut next: Vec<u32> = vec![u32::MAX; positions.len()];
        for (index, point) in positions.iter().enumerate() {
            let key = cell_of(*point, cell);
            let index = index as u32;
            match heads.get_mut(&key) {
                Some((_, tail)) => {
                    next[*tail as usize] = index;
                    *tail = index;
                }
                None => {
                    heads.insert(key, (index, index));
                }
            }
        }
        Self { cell, heads, next }
    }

    /// 按顺序贪心的扫描顺序（27 邻格、格内下标升序）访问候选。
    #[inline]
    fn for_each_candidate<F: FnMut(u32)>(
        &self,
        positions: &[Point3],
        point: usize,
        tolerance: f64,
        mut visit: F,
    ) {
        let key = cell_of(positions[point], self.cell);
        let point_position = positions[point];
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some((head, _)) = self.heads.get(&(key.0 + dx, key.1 + dy, key.2 + dz))
                    else {
                        continue;
                    };
                    let mut cursor = *head;
                    while cursor != u32::MAX {
                        // 只考虑更早的顶点（贪心焊接的顺序性）。
                        if (cursor as usize) < point
                            && positions[cursor as usize].distance_to(point_position) <= tolerance
                        {
                            visit(cursor);
                        }
                        cursor = self.next[cursor as usize];
                    }
                }
            }
        }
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
        self.stitch_t_junctions_with_faces(tolerance, None)
    }

    pub(crate) fn stitch_t_junctions_with_faces(
        &mut self,
        tolerance: f64,
        mut face_of_triangle: Option<&mut Vec<usize>>,
    ) -> usize {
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
            // 边表用“内联 2 槽 + 溢出 Vec”的快速表：百万级三角形时省掉每个
            // 边一次 Vec 分配，哈希也从 SipHash 换成内部 FxHash（只影响桶位置，
            // 查找语义不变）。
            let mut edge_tris: FxHashMap<u64, EdgeTris> =
                fx_map_with_capacity(self.indices.len() * 2);
            for (index, triangle) in self.indices.iter().enumerate() {
                for (a, b) in edge_pairs(*triangle) {
                    insert_edge_triangle(&mut edge_tris, edge_key32(a, b), index);
                }
            }
            // 边界边（只被一个三角形使用）是 T 接缝缝合的输入。这里先收集成
            // `(边键, 相邻三角形)` 并按边键升序排序再遍历（M-2）：
            // `FxHashMap` 的迭代顺序是 std 内部实现细节（随 hashbrown 版本、
            // 平台与容量变化），而下面的“先到先得”插入与候选扫描顺序都会
            // 决定哪个 T 顶点先被插入。排序键 `edge_key32` 只由输入顶点下标
            // （无向对的 min/max）决定，与哈希值和插入顺序无关，因此遍历
            // 顺序跨工具链/平台稳定。
            let mut boundary_edges: Vec<(u64, u32)> = Vec::new();
            for (edge, tris) in &edge_tris {
                if tris.len() == 1 {
                    boundary_edges.push((*edge, tris.first()));
                }
            }
            boundary_edges.sort_unstable_by_key(|(edge, _)| *edge);
            // 边界顶点空间网格：候选 T 顶点必然是某条边界边的端点。
            // 桶内顶点顺序由上面的确定性边序决定（边键升序、每条边小下标在前）。
            let mut grid: FxHashMap<(i64, i64, i64), Vec<u32>> = FxHashMap::default();
            for (edge, _) in &boundary_edges {
                for vertex in [(*edge >> 32) as u32, (*edge & 0xffff_ffff) as u32] {
                    let point = self.positions[vertex as usize];
                    let bucket = grid.entry(cell_of(point, cell)).or_default();
                    if !bucket.contains(&vertex) {
                        bucket.push(vertex);
                    }
                }
            }
            let mut insertions: FxHashMap<u32, (u32, u32, u32)> = FxHashMap::default();
            for (edge, triangle_index) in &boundary_edges {
                let triangle_index = *triangle_index;
                if insertions.contains_key(&triangle_index) {
                    continue;
                }
                // 键是无向顶点对（高 32 位是小者），还原成有向边两端。
                let first = (*edge >> 32) as u32;
                let second = (*edge & 0xffff_ffff) as u32;
                let a = self.positions[first as usize];
                let b = self.positions[second as usize];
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
                                    if *candidate == first || *candidate == second {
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
                                            .insert(triangle_index, (first, second, *candidate));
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
            let mut next_faces = face_of_triangle
                .as_ref()
                .map(|faces| Vec::with_capacity(faces.len() + insertions.len()));
            for (index, triangle) in self.indices.iter().enumerate() {
                let face = face_of_triangle
                    .as_ref()
                    .and_then(|faces| faces.get(index).copied());
                let Some((a, b, w)) = insertions.get(&(index as u32)) else {
                    indices.push(*triangle);
                    if let (Some(out_faces), Some(face)) = (next_faces.as_mut(), face) {
                        out_faces.push(face);
                    }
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
                        if let (Some(out_faces), Some(face)) = (next_faces.as_mut(), face) {
                            out_faces.push(face);
                            out_faces.push(face);
                        }
                        found = true;
                        break;
                    }
                }
                if !found {
                    indices.push(*triangle);
                    if let (Some(out_faces), Some(face)) = (next_faces.as_mut(), face) {
                        out_faces.push(face);
                    }
                }
            }
            inserted += insertions.len();
            self.indices = indices;
            if let (Some(faces), Some(out_faces)) = (face_of_triangle.as_deref_mut(), next_faces) {
                *faces = out_faces;
            }
        }
        inserted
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
    /// 最终三角形数是否超过 [`TessellationOptions::max_triangles`]。
    ///
    /// `max_triangles` 只约束自适应**细分**：基础三角形（以及焊接/接缝缝合带来
    /// 的增删）本身可能就超过预算，此时网格不会为了“满足预算”删减三角形，
    /// 只置该标志并在 [`TessellationResult::warnings`] 里写一条警告，
    /// 供程序化调用方判定“这次三角化超出了请求的预算”。
    pub over_budget: bool,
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

/// 三角化结果：网格 + 逐三角形所属面索引 + 统计 + 逐面状态 + 警告。
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TessellationResult {
    pub mesh: Mesh,
    /// 与 `mesh.indices` 等长：每个三角形对应的 `Brep::faces` 下标。
    pub face_of_triangle: Vec<usize>,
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

    /// 并行焊接（候选并行 + 顺序贪心决策）必须与顺序参考逐位一致。
    ///
    /// 点集刻意超过并行阈值（2048）：成簇重复点检验“先出现者为代表”，
    /// 稀疏点检验 27 邻格查找不会跨簇误合并。
    #[test]
    fn parallel_weld_matches_serial_bitwise() {
        let mut positions = Vec::new();
        // 70×70 网格，间距 3e-5（远大于容差 1e-6，不应合并）。
        for i in 0..70usize {
            for j in 0..70usize {
                positions.push(Point3::new(i as f64 * 3e-5, j as f64 * 3e-5, 0.0));
            }
        }
        // 再追加 200 个“间距半个容差”的重复点，必须焊到先出现的点上。
        for index in 0..200usize {
            let origin = positions[index];
            positions.push(Point3::new(origin.x + 5e-7, origin.y, origin.z));
        }
        assert!(positions.len() >= MIN_PARALLEL_WELD_VERTICES);
        let indices: Vec<[u32; 3]> = (0..positions.len() as u32 - 2)
            .map(|index| [index, index + 1, index + 2])
            .collect();
        let mut serial = Mesh {
            positions: positions.clone(),
            normals: Vec::new(),
            indices: indices.clone(),
        };
        let mut parallel = Mesh {
            positions,
            normals: Vec::new(),
            indices,
        };
        let serial_outcome = serial.weld_with_threads(1e-6, 1);
        let parallel_outcome = parallel.weld_with_threads(1e-6, 8);
        assert_eq!(serial_outcome, parallel_outcome, "焊接统计不一致");
        assert!(serial_outcome.merged >= 200, "重复点应被焊接");
        assert_eq!(serial.positions, parallel.positions, "焊接顶点不一致");
        assert_eq!(serial.indices, parallel.indices, "焊接索引不一致");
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

    #[test]
    fn mesh_accessors_normals_flip_and_non_positive_weld() {
        let mut empty = Mesh::default();
        assert!(empty.is_empty());
        assert!(empty.bounds().is_none());
        assert_eq!(empty.weld(0.0), 0);
        assert_eq!(empty.weld(-1.0), 0);

        let positions_only = Mesh {
            positions: vec![Point3::ORIGIN],
            normals: Vec::new(),
            indices: Vec::new(),
        };
        assert!(positions_only.is_empty());
        assert!(positions_only.bounds().is_some());

        // 两个共边直角三角形组成折角（XY 平面 + XZ 平面），共享边 (0, 1)。
        // 三角形 0：[0, 1, 2] 面积 0.5，法向 +Z；三角形 1：[0, 3, 1] 面积 1.0，法向 +Y。
        let mut mesh = Mesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0), // 0：共享顶点
                Point3::new(1.0, 0.0, 0.0), // 1：共享顶点
                Point3::new(0.0, 1.0, 0.0), // 2：仅三角形 0
                Point3::new(0.0, 0.0, 2.0), // 3：仅三角形 1
                Point3::new(1.0, 0.0, 0.0), // 4：孤立点（检验默认 Vec3::Z）
            ],
            normals: Vec::new(),
            indices: vec![[0, 1, 2], [0, 3, 1]],
        };
        assert!(!mesh.is_empty());
        let bounds = mesh.bounds().expect("非空网格应有包围盒");
        assert_eq!(bounds.min, Point3::new(0.0, 0.0, 0.0));
        assert_eq!(bounds.max, Point3::new(1.0, 1.0, 2.0));

        assert_eq!(mesh.triangle_normal([0, 1, 2]), Some(Vec3::Z));
        assert_eq!(mesh.triangle_normal([0, 3, 1]), Some(Vec3::Y));
        assert_eq!(mesh.triangle_normal([0, 0, 1]), None);

        mesh.recompute_normals();
        assert_eq!(mesh.normals.len(), mesh.positions.len());
        // 共享顶点 0 与 1 的面积加权法向：1*(0,0,1) + 2*(0,1,0) = (0, 2, 1) 单位化。
        let expected_shared = Vec3::new(0.0, 2.0, 1.0).normalized().unwrap();
        assert!(mesh.normals[0].distance_to(expected_shared) < 1e-12);
        assert!(mesh.normals[1].distance_to(expected_shared) < 1e-12);
        assert!(mesh.normals[2].distance_to(Vec3::Z) < 1e-12);
        assert!(mesh.normals[3].distance_to(Vec3::Y) < 1e-12);
        assert_eq!(mesh.normals[4], Vec3::Z);

        // flip_triangle 翻转绕向并反向法向。
        mesh.flip_triangle(0);
        assert_eq!(mesh.indices[0], [0, 2, 1]);
        assert_eq!(mesh.triangle_normal(mesh.indices[0]), Some(-Vec3::Z));

        // 闭合四面体：所有顶点法向应严格朝外（与质心到顶点方向点积 > 0）。
        let mut tetra = Mesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(0.0, 0.0, 1.0),
            ],
            normals: Vec::new(),
            indices: vec![[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]],
        };
        tetra.recompute_normals();
        let centroid = Point3::new(0.25, 0.25, 0.25);
        for (pos, normal) in tetra.positions.iter().zip(tetra.normals.iter()) {
            assert!(
                (*pos - centroid).dot(*normal) > 0.0,
                "顶点法向未朝外：pos={pos:?}, normal={normal:?}"
            );
        }

        // weld(0.0) / weld(-1.0) 不修改网格。
        let before = tetra.clone();
        assert_eq!(tetra.weld(0.0), 0);
        assert_eq!(tetra.weld(-1.0), 0);
        assert_eq!(tetra, before);
    }

    #[test]
    fn weld_with_threads_falls_back_cleanly_on_large_coincident_cluster() {
        // 6000 个重合顶点在 8 线程下触发 per_segment_cap (> 2_000_001) 回退到串行路径。
        let count = 6000usize;
        let positions = vec![Point3::new(1.0, 2.0, 3.0); count];
        let indices = vec![[0, 1, 2], [3, 4, 5]];
        let mut serial = Mesh {
            positions: positions.clone(),
            normals: Vec::new(),
            indices: indices.clone(),
        };
        let mut parallel = Mesh {
            positions,
            normals: Vec::new(),
            indices,
        };
        let serial_outcome = serial.weld_with_threads(1e-6, 1);
        let parallel_outcome = parallel.weld_with_threads(1e-6, 8);
        assert_eq!(serial_outcome, parallel_outcome);
        assert_eq!(parallel_outcome.merged, count - 1);
        assert_eq!(parallel_outcome.dropped, 2);
        assert_eq!(parallel.positions.len(), 1);
        assert!(parallel.indices.is_empty());
        assert_eq!(serial, parallel);
    }

    #[test]
    fn weld_and_stitch_preserve_face_of_triangle_alignment() {
        // 退化三角形被焊接剔除时，face_of_triangle 必须同步删除对应下标。
        let mut mesh = Mesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(0.0, 0.0, 1e-8),
                Point3::new(1.0, 0.0, 0.0),
            ],
            normals: Vec::new(),
            indices: vec![[0, 3, 4], [0, 1, 2]],
        };
        let mut faces = vec![7usize, 3usize];
        let outcome = mesh.weld_with_threads_and_faces(1e-6, 1, Some(&mut faces));
        assert_eq!(outcome.dropped, 1);
        assert_eq!(mesh.indices.len(), 1);
        assert_eq!(faces, vec![3usize]);

        // T 型接缝二分原三角形时，两个子三角形都必须继承原面号。
        let mut tmesh = Mesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(0.0, 2.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, -1.0, 0.0),
            ],
            normals: Vec::new(),
            indices: vec![[0, 1, 2], [0, 4, 3], [3, 4, 1]],
        };
        let mut tfaces = vec![5usize, 9usize, 9usize];
        let inserted = tmesh.stitch_t_junctions_with_faces(1e-6, Some(&mut tfaces));
        assert_eq!(inserted, 1);
        assert_eq!(tmesh.indices.len(), tfaces.len());
        assert_eq!(tfaces.iter().filter(|&&f| f == 5).count(), 2);
        assert_eq!(tfaces.iter().filter(|&&f| f == 9).count(), 2);
    }
}
