//! B-Rep 三角化主流程：逐面参数域三角化 → 边界面积收敛 → 自适应细分 →
//! 3D 映射/定向 → 焊接 → T 型接缝缝合。
//!
//! 自适应细分取代了 M2-A 的“全局 K 轮 1→4”：
//! - 每张面的基础三角形按**实际 3D 弦高/法向误差**估计所需细分级别；
//! - 用一个全局优先队列从误差最大的三角形开始二分（长边二分），同时把共享
//!   该边的邻接三角形一起二分，**面内保持共形**（无 T 接缝）；
//! - 受 `maxTriangles` 预算约束：误差达标或预算用尽即停。
//!
//! 相邻面在同一拓扑边上的细分级别可以不同（各自按曲率），跨面的 T 顶点由
//! [`Mesh::stitch_t_junctions`] 缝合；边界点使用拓扑边规范 3D 采样，因此两侧
//! 的边界顶点逐字节相同，焊接后没有裸边。
//!
//! 边界面积：`refine_edge_samples_for_area` 先按“曲线-弦面积亏欠”细分边界，
//! 避免 378 m 大面因边界弦高产生 1e-4 量级的面积系统偏差。

use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap, HashSet};
use std::time::Instant;

use geom_core::math::{Box3, Point2, Point3, Vec3};
use geom_core::{Brep, Surface};
use geom_nurbs::{evaluate_surface, surface_normal};

use crate::mesh::{FaceStats, Mesh, TessellationOptions, TessellationResult};
use crate::parallel;
use crate::trim::{build_edge_samples, extract_face, refine_edge_samples_for_area, ParamFace};

/// 单个三角形允许的最大二分深度（防止病态误差估计无限细分；预算也会兜底）。
const MAX_LEVEL: u8 = 14;

/// 三角化整个 Brep。
///
/// 不可三角化的面会被跳过并记录在 `face_stats` / `warnings`；不会为失败面伪造网格。
///
/// P4 起内部按 face 并行（见 [`crate::parallel`]）：并行度由可用核数决定，
/// 小模型/单面模型自动保持串行。输出与串行路径逐位一致。
pub fn tessellate(brep: &Brep, options: TessellationOptions) -> TessellationResult {
    tessellate_with_threads(brep, options, parallel::available_threads())
}

/// 三角化实现：`threads` 为并行度上限（`1` = 全串行参考路径）。
///
/// `threads` 只在内部/测试使用；公共入口 [`tessellate`] 用可用核数。
pub(crate) fn tessellate_with_threads(
    brep: &Brep,
    options: TessellationOptions,
    threads: usize,
) -> TessellationResult {
    match tessellate_impl(brep, options, threads) {
        Ok(result) => result,
        Err(BudgetOverflow) => {
            // 按面并行细分到收敛会越过 maxTriangles：串行全局队列会在预算处
            // 截断，语义不同。丢弃并行结果，用全串行参考路径重跑一次——只有
            // 预算真正受限时才会发生（正常 LOD 预算/测试用例），保证逐位一致。
            match tessellate_impl(brep, options, 1) {
                Ok(result) => result,
                Err(BudgetOverflow) => unreachable!("串行参考路径不会返回预算溢出"),
            }
        }
    }
}

/// 预算溢出信号：并行按面细分到收敛后的总数超过 `maxTriangles`。
struct BudgetOverflow;

fn tessellate_impl(
    brep: &Brep,
    options: TessellationOptions,
    threads: usize,
) -> Result<TessellationResult, BudgetOverflow> {
    let threads = parallel::clamp_threads(threads);
    let started = Instant::now();
    let mut result = TessellationResult::default();
    result.stats.faces = brep.faces.len();
    let scale = brep_scale(brep).max(1e-12);
    let deflection = if options.deflection.is_finite() && options.deflection > 0.0 {
        options.deflection
    } else {
        1e-3 * scale
    };
    let angle = if options.angle.is_finite() && options.angle > 0.0 {
        options.angle
    } else {
        0.35
    };
    // 粗档（deflection 较大）下弦高/法向准则会把面积误差留在 1e-4 附近：
    // 面积是二次量，对弦高误差比长度更敏感（#3 coarse 1.66e-4 的根因）。
    // 对粗档请求把有效 deflection 再收紧 20%；细档（≤0.02）完全不受影响，
    // 因此不改变细档性能与既有基线。含闭合边的 Brep（#8/#13 的圆管+端盖）
    // 走规则接缝网格，面积本身按边界采样收敛，不参与这个粗档收紧。
    let has_closed_edge = brep
        .edges
        .iter()
        .any(|edge| edge.vertex_start.is_some() && edge.vertex_start == edge.vertex_end);
    let deflection = if deflection > 0.02 && !has_closed_edge {
        deflection * 0.8
    } else {
        deflection
    };

    // 1) 每条拓扑边只采样一次：相邻面共用同一批 3D 边界点（水密关键）。
    //    边采样/边面积收敛本身按 edge 独立，但总量很小（332 例合计 <2 ms），
    //    保持串行，避免为极小的边集起线程。
    let mut edge_samples = build_edge_samples(brep, deflection);
    let mut warnings: Vec<String> = Vec::new();
    let mut face_stats: Vec<FaceStats> = Vec::with_capacity(brep.faces.len());
    // 首遍提取保持串行：它的结果（基础三角形数）用来判断后续阶段值不值得并行，
    // 小模型因此完全不付线程开销。
    let mut attempts = extract_all(brep, deflection, &edge_samples, scale);
    let initial_base: usize = attempts
        .iter()
        .filter_map(|attempt| attempt.as_ref().ok())
        .map(|plan| plan.triangles.len())
        .sum();
    // 2) 边界面积收敛：边界折线的弦高会造成 O(deflection × 周长) 的面积系统
    //    偏差（#0 小面 4e-3、378 m 大面 1.5e-4）。按“曲线-弦面积亏欠”细分边界，
    //    目标是总面积的 2e-5（远小于 1e-4 判定线），再重新提取面计划。
    let area_estimate: f64 = attempts
        .iter()
        .filter_map(|attempt| attempt.as_ref().ok())
        .map(base_area)
        .sum();
    if refine_edge_samples_for_area(brep, &mut edge_samples, area_estimate, 5e-4, 2e-5) {
        // 边界采样变化后必须重提取；这是面级独立工作，按 face 并行（小模型串行）。
        let extract_threads =
            parallel::work_stage_threads(threads, initial_base, parallel::MIN_FACE_BASE_TRIANGLES);
        attempts = if extract_threads > 1 {
            extract_all_parallel(brep, deflection, &edge_samples, scale, extract_threads)
        } else {
            extract_all(brep, deflection, &edge_samples, scale)
        };
    }
    let mut plans: Vec<Option<ParamFace>> = Vec::with_capacity(brep.faces.len());
    for (face_index, attempt) in attempts.into_iter().enumerate() {
        match attempt {
            Ok(plan) => {
                // 自动修复记录（pcurve 与拓扑不一致后按 3D 边反投影重建参数环）
                // 逐条透传到 warnings，便于逐 face/trim 追溯，不静默修复。
                for repair in &plan.repairs {
                    warnings.push(repair.clone());
                }
                plans.push(Some(plan));
            }
            Err(reason) => {
                warnings.push(reason.clone());
                face_stats.push(FaceStats {
                    face: face_index,
                    base_triangles: 0,
                    triangles: 0,
                    skipped: true,
                    reason: Some(reason),
                });
                plans.push(None);
            }
        }
    }
    let legacy = !brep.flags.topology_complete;
    if legacy {
        // 旧 faces-only 行：沿用全局 K 轮 1→4（与 M2-A 行为一致）。
        let initial_total: usize = plans
            .iter()
            .flatten()
            .map(|plan| plan.triangles.len())
            .sum();
        let mut refinement = 0u32;
        for plan in plans.iter().flatten() {
            refinement = refinement.max(required_level(plan, deflection, angle));
        }
        let budget = options.max_triangles.max(1);
        while refinement > 0
            && initial_total.saturating_mul(4usize.saturating_pow(refinement)) > budget
        {
            refinement -= 1;
        }
        for plan in plans.iter_mut().flatten() {
            for _ in 0..refinement {
                refine_round(
                    &mut plan.vertices,
                    &mut plan.triangles,
                    &mut plan.boundary_3d,
                    &mut plan.boundary_segments,
                );
            }
        }
        result.stats.refinement_level = refinement;
    }
    let base_total: usize = plans
        .iter()
        .flatten()
        .map(|plan| plan.triangles.len())
        .sum();
    result.stats.base_triangles = base_total;

    // 4) 逐面建立自适应细分状态。
    //
    // 每个顶点的 3D 位置/法向/折痕探测彼此独立，可以跨面展平成一批求值任务；
    // 小模型（基础三角形数低于阈值）仍逐面串行。误差原因按 face/顶点下标
    // 确定性产生，与串行路径相同。
    let face_threads = parallel::face_stage_threads(threads, brep.faces.len(), base_total);
    let total_vertices: usize = plans.iter().flatten().map(|plan| plan.vertices.len()).sum();
    let state_threads =
        parallel::work_stage_threads(threads, total_vertices, parallel::MIN_STATE_VERTICES);
    let (mut states, state_errors) = build_states(plans, state_threads);
    for (face_index, error) in state_errors.into_iter().enumerate() {
        let Some(reason) = error else { continue };
        let message = format!("face[{face_index}] 3D 求值失败：{reason}");
        warnings.push(message.clone());
        face_stats.push(FaceStats {
            face: face_index,
            base_triangles: 0,
            triangles: 0,
            skipped: true,
            reason: Some(message),
        });
    }

    // 5) 自适应细分：从误差最大的三角形开始长边二分，受 maxTriangles 约束。
    //
    // 串行路径是一个**跨面全局**优先队列；P4 在“预算不受限”时改为按面并行
    // 各自二分到收敛（每面内部的出队顺序与全局队列在同一面上的子序列完全
    // 相同），只有预算会被触及时才回退到下面的全局串行队列，保证逐位一致。
    let budget = options.max_triangles.max(1);
    let mut refined_in_parallel = false;
    if !legacy && face_threads > 1 && base_total < budget {
        // 按面并行 refine（所有权直接移动，不复制初始状态）。若总数仍 <= 预算，
        // 则结果与串行全局队列一致；否则返回溢出信号，由外层整条流水线改用
        // 串行路径重跑（预算截断的精确语义）。
        let (extra, trial_states, trial_warnings) =
            refine_faces_in_parallel(states, face_threads, deflection, angle);
        if base_total.saturating_add(extra) <= budget {
            states = trial_states;
            warnings.extend(trial_warnings);
            refined_in_parallel = true;
        } else {
            return Err(BudgetOverflow);
        }
    }
    let mut heap: BinaryHeap<RefineEntry> = BinaryHeap::new();
    if !legacy && !refined_in_parallel {
        for (face_index, state) in states.iter_mut().enumerate() {
            let Some(state) = state else { continue };
            for triangle_index in 0..state.triangles.len() {
                if state.triangles[triangle_index].is_none() {
                    continue;
                }
                match state.triangle_score(triangle_index, deflection, angle) {
                    Ok(score) => heap.push(RefineEntry {
                        score,
                        face: face_index,
                        triangle: triangle_index,
                    }),
                    Err(reason) => warnings.push(format!(
                        "face[{face_index}] 三角形 {triangle_index} 误差估计失败：{reason}"
                    )),
                }
            }
        }
    }
    let mut triangle_count = base_total;
    while !legacy && !refined_in_parallel && triangle_count < budget {
        let Some(entry) = heap.pop() else { break };
        // 堆按误差从大到小：队首误差 <= 1 表示全部达标。
        if entry.score <= 1.0 {
            break;
        }
        let Some(state) = states[entry.face].as_mut() else {
            continue;
        };
        if state.triangles[entry.triangle].is_none() {
            continue; // 已随邻接三角形一起被二分（过期条目）
        }
        match state.split_triangle(entry.triangle) {
            Ok(children) if !children.is_empty() => {
                triangle_count += children.len();
                for child in children {
                    match state.triangle_score(child, deflection, angle) {
                        Ok(score) => heap.push(RefineEntry {
                            score,
                            face: entry.face,
                            triangle: child,
                        }),
                        Err(reason) => warnings.push(format!(
                            "face[{}] 子三角形 {child} 误差估计失败：{reason}",
                            entry.face
                        )),
                    }
                }
            }
            Ok(_) => {}
            Err(reason) => warnings.push(format!(
                "face[{}] 三角形 {} 细分失败：{reason}",
                entry.face, entry.triangle
            )),
        }
    }
    if !legacy {
        result.stats.refinement_level = states
            .iter()
            .flatten()
            .map(FaceRefinement::max_level)
            .max()
            .unwrap_or(0) as u32;
    }

    // 6) 映射到 3D、按曲面法向定向。
    //
    // 三角形定向只依赖本面数据，可以跨面展平成一批任务并行；每个三角形的
    // 3D 顶点偏移由面前缀和提前确定，合并顺序仍是 face → 三角形下标，因此
    // 顶点/索引与串行逐位相同。单面大模型（如 378 m 大面）也能受益。
    let final_triangles: usize = states
        .iter()
        .flatten()
        .map(|state| state.triangles.iter().filter(|slot| slot.is_some()).count())
        .sum();
    let map_threads = parallel::map_stage_threads(threads, final_triangles);
    let (positions, indices, mapped_stats) = map_faces(states, map_threads);
    result.stats.tessellated_faces = mapped_stats.len();
    face_stats.extend(mapped_stats);

    // 7) 焊接 + T 型接缝缝合 + 法向。
    let mut mesh = Mesh {
        positions,
        normals: Vec::new(),
        indices,
    };
    let weld_tolerance = options
        .weld_tolerance
        .unwrap_or_else(|| (brep.tolerance * 10.0).max(1e-9 * scale));
    let welded = mesh.weld(weld_tolerance);
    let stitched = mesh.stitch_t_junctions(weld_tolerance);
    mesh.recompute_normals();

    result.stats.skipped_faces = face_stats.iter().filter(|stats| stats.skipped).count();
    result.stats.triangles = mesh.indices.len();
    result.stats.vertices = mesh.positions.len();
    result.stats.welded_vertices = welded;
    result.stats.stitched_vertices = stitched;
    result.stats.elapsed = started.elapsed();
    result.face_stats.extend(face_stats);
    result.face_stats.sort_by_key(|stats| stats.face);
    result.warnings.extend(warnings);
    result.mesh = mesh;
    Ok(result)
}

/// 提取所有面的参数域三角化计划；失败面返回 `None`（原因在返回值里）。
fn extract_all(
    brep: &Brep,
    deflection: f64,
    edge_samples: &[Option<crate::trim::EdgeSamples>],
    scale: f64,
) -> Vec<Result<ParamFace, String>> {
    (0..brep.faces.len())
        .map(|face_index| extract_face(brep, face_index, deflection, edge_samples, scale))
        .collect()
}

/// 面级并行提取：结果按 face 下标排列，与 [`extract_all`] 逐位一致。
fn extract_all_parallel(
    brep: &Brep,
    deflection: f64,
    edge_samples: &[Option<crate::trim::EdgeSamples>],
    scale: f64,
    threads: usize,
) -> Vec<Result<ParamFace, String>> {
    let faces: Vec<usize> = (0..brep.faces.len()).collect();
    parallel::parallel_map_ref(&faces, threads, |&face_index| {
        extract_face(brep, face_index, deflection, edge_samples, scale)
    })
}

/* ─────────────────── 面级并行：状态建立 / 自适应细分 / 3D 映射 ─────────────────── */

/// 单个顶点的 3D 位置、法向与折痕标记。
type VertexData = (Point3, Option<Vec3>, bool);

/// 求一个顶点的 3D 数据。只读曲面，可安全并行。
fn vertex_setup(
    surface: &Surface,
    uv: Point2,
    u_span: f64,
    v_span: f64,
    boundary: Option<Point3>,
) -> Result<VertexData, String> {
    let point = match boundary {
        Some(point) => point,
        None => evaluate_surface(surface, uv.x, uv.y).map_err(|error| error.to_string())?,
    };
    let normal = surface_normal(surface, uv.x, uv.y).ok().flatten();
    let crease = vertex_has_crease(surface, uv, u_span, v_span);
    Ok((point, normal, crease))
}

/// 建立逐面自适应细分状态。
///
/// `threads > 1` 时把每个面的顶点求值展平成一批 (face, vertex) 任务并行；
/// 失败原因取**最小顶点下标**（与串行“遇到第一个失败顶点即返回”一致），按
/// face 下标写回，调用方按 face 顺序消费，保证 warning 顺序确定。
fn build_states(
    plans: Vec<Option<ParamFace>>,
    threads: usize,
) -> (Vec<Option<FaceRefinement>>, Vec<Option<String>>) {
    let mut errors: Vec<Option<String>> = (0..plans.len()).map(|_| None).collect();
    if threads <= 1 {
        let mut states = Vec::with_capacity(plans.len());
        for (face_index, plan) in plans.into_iter().enumerate() {
            let Some(plan) = plan else {
                states.push(None);
                continue;
            };
            match FaceRefinement::new(plan) {
                Ok(state) => states.push(Some(state)),
                Err(reason) => {
                    errors[face_index] = Some(reason);
                    states.push(None);
                }
            }
        }
        return (states, errors);
    }

    let mut spans: Vec<(f64, f64)> = Vec::with_capacity(plans.len());
    let mut jobs: Vec<(usize, usize)> = Vec::new();
    for (face_index, plan) in plans.iter().enumerate() {
        match plan {
            Some(plan) => {
                spans.push(uv_spans(&plan.vertices));
                for vertex in 0..plan.vertices.len() {
                    jobs.push((face_index, vertex));
                }
            }
            None => spans.push((0.0, 0.0)),
        }
    }
    let results: Vec<Result<VertexData, String>> =
        parallel::parallel_map_ref(&jobs, threads, |&(face_index, vertex)| {
            let plan = plans[face_index].as_ref().expect("顶点任务指向已跳过的面");
            let (u_span, v_span) = spans[face_index];
            let boundary = plan.boundary_3d.get(vertex).copied().flatten();
            vertex_setup(
                &plan.surface,
                plan.vertices[vertex],
                u_span,
                v_span,
                boundary,
            )
        });

    let mut states = Vec::with_capacity(plans.len());
    let mut cursor = 0usize;
    for (face_index, plan) in plans.into_iter().enumerate() {
        let Some(plan) = plan else {
            states.push(None);
            continue;
        };
        let count = plan.vertices.len();
        let mut data: Vec<VertexData> = Vec::with_capacity(count);
        let mut reason: Option<String> = None;
        for offset in 0..count {
            match &results[cursor + offset] {
                Ok(value) => data.push(*value),
                Err(error) => {
                    if reason.is_none() {
                        reason = Some(format!("顶点 {offset} 曲面求值失败：{error}"));
                    }
                }
            }
        }
        cursor += count;
        if let Some(reason) = reason {
            errors[face_index] = Some(reason);
            states.push(None);
        } else {
            let ParamFace {
                surface,
                vertices,
                triangles,
                boundary_3d,
                boundary_segments,
                boundary_locked,
                orientation,
                ..
            } = plan;
            states.push(Some(FaceRefinement::assemble(
                surface,
                vertices,
                boundary_3d,
                boundary_segments,
                boundary_locked,
                triangles,
                orientation,
                data,
            )));
        }
    }
    (states, errors)
}

/// 单面优先队列条目。与全局队列在**同一面**上的子序列一致：
/// 分数降序，同分按三角形下标升序。
struct FaceRefineEntry {
    score: f64,
    triangle: usize,
}

impl PartialEq for FaceRefineEntry {
    fn eq(&self, other: &Self) -> bool {
        self.score == other.score && self.triangle == other.triangle
    }
}

impl Eq for FaceRefineEntry {}

impl PartialOrd for FaceRefineEntry {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for FaceRefineEntry {
    fn cmp(&self, other: &Self) -> Ordering {
        self.score
            .partial_cmp(&other.score)
            .unwrap_or(Ordering::Equal)
            .then_with(|| other.triangle.cmp(&self.triangle))
    }
}

/// 按面并行地把每个面细分到收敛（所有三角形 score <= 1），返回新增三角形总数。
///
/// 每个面的出队顺序与串行全局队列在该面上的子序列完全相同（分数只依赖该面
/// 自身状态，跨面互不影响），因此在**预算不截断**时逐面结果与串行一致。
fn refine_faces_in_parallel(
    states: Vec<Option<FaceRefinement>>,
    threads: usize,
    deflection: f64,
    angle: f64,
) -> (usize, Vec<Option<FaceRefinement>>, Vec<String>) {
    let jobs: Vec<(usize, Option<FaceRefinement>)> = states.into_iter().enumerate().collect();
    let results = parallel::parallel_map_owned(jobs, threads, |(face_index, state)| match state {
        Some(mut state) => {
            let (added, warnings) = state.refine_to_exhaustion(face_index, deflection, angle);
            (added, Some(state), warnings)
        }
        None => (0, None, Vec::new()),
    });
    let mut added = 0usize;
    let mut warnings: Vec<String> = Vec::new();
    let mut states = Vec::with_capacity(results.len());
    for (face_added, state, mut face_warnings) in results {
        added += face_added;
        states.push(state);
        warnings.append(&mut face_warnings);
    }
    (added, states, warnings)
}

/// 3D 映射阶段的单面数据（已压实顶点表 + 面内顶点偏移）。
struct FaceMesh {
    face: usize,
    surface: Surface,
    orientation: f64,
    base_triangles: usize,
    positions: Vec<Point3>,
    normals: Vec<Option<Vec3>>,
    uvs: Vec<Point2>,
    triangles: Vec<[usize; 3]>,
    /// 本面第一个顶点在全局 `positions` 里的下标（= 前面各面顶点数之和）。
    offset: u32,
}

/// 单三角形的退化剔除与定向；返回 `None` 表示该三角形被丢弃。
///
/// 这里是串行/并行共用的**唯一**实现，浮点表达式与 P4 之前逐位相同。
fn orient_triangle(
    surface: &Surface,
    orientation: f64,
    positions: &[Point3],
    normals: &[Option<Vec3>],
    uvs: &[Point2],
    triangle: [usize; 3],
    offset: u32,
) -> Option<[u32; 3]> {
    let a = positions[triangle[0]];
    let b = positions[triangle[1]];
    let c = positions[triangle[2]];
    let cross = (b - a).cross(c - a);
    // 只丢弃严格退化（面积恰为 0 / 非有限）的三角形；小面积三角形必须
    // 保留，否则会在水密曲面上凿洞。
    let squared = cross.length();
    if !squared.is_finite() || squared == 0.0 {
        return None;
    }
    let geometric_normal = cross.normalized()?;
    // 朝向优先用三角形 UV 质心处的曲面法向：折痕处顶点法向来自相邻面片，
    // 混用会让折痕两侧三角形被翻到不同方向（网格绕向不一致）。质心法向
    // 始终取同一个 S_u×S_v 符号，跨折痕仍然一致。
    let centroid = Point2::new(
        (uvs[triangle[0]].x + uvs[triangle[1]].x + uvs[triangle[2]].x) / 3.0,
        (uvs[triangle[0]].y + uvs[triangle[1]].y + uvs[triangle[2]].y) / 3.0,
    );
    let mut accumulated = Vec3::ZERO;
    let mut has_normal = false;
    for vertex in triangle {
        if let Some(normal) = normals[vertex] {
            accumulated += normal;
            has_normal = true;
        }
    }
    // 外法向 = orientation × 曲面参数法向（S_u × S_v）。orientation 已合并
    // UV 环方向与 Face.reversed；不能再单独按 face.reversed 取反。
    let desired = surface_normal(surface, centroid.x, centroid.y)
        .ok()
        .flatten()
        .or_else(|| {
            if has_normal {
                accumulated.normalized()
            } else {
                None
            }
        })
        .map(|normal| normal * orientation)?;
    let mut index = [
        offset + triangle[0] as u32,
        offset + triangle[1] as u32,
        offset + triangle[2] as u32,
    ];
    if geometric_normal.dot(desired) < 0.0 {
        index.swap(1, 2);
    }
    Some(index)
}

/// 把各面细分状态映射成全局网格。
///
/// `threads > 1` 时把 (面, 三角形) 展平成一批定向任务并行；结果仍按
/// “面顺序 → 三角形下标”合并，顶点偏移由面前缀和确定，因此与串行逐位相同。
fn map_faces(
    states: Vec<Option<FaceRefinement>>,
    threads: usize,
) -> (Vec<Point3>, Vec<[u32; 3]>, Vec<FaceStats>) {
    let mut meshes: Vec<FaceMesh> = Vec::new();
    let mut offset = 0u32;
    for (face_index, state) in states.into_iter().enumerate() {
        let Some(state) = state else { continue };
        let base_triangles = state.base_triangles;
        let surface = state.surface.clone();
        let orientation = state.orientation;
        let (positions, normals, uvs, triangles) = state.into_mesh();
        let face_offset = offset;
        offset += positions.len() as u32;
        meshes.push(FaceMesh {
            face: face_index,
            surface,
            orientation,
            base_triangles,
            positions,
            normals,
            uvs,
            triangles,
            offset: face_offset,
        });
    }

    let total_triangles: usize = meshes.iter().map(|mesh| mesh.triangles.len()).sum();
    let mut results: Vec<Option<[u32; 3]>> = Vec::with_capacity(total_triangles);
    if threads > 1 && total_triangles > 1 {
        let mut jobs: Vec<(usize, usize)> = Vec::with_capacity(total_triangles);
        for (mesh_index, mesh) in meshes.iter().enumerate() {
            for triangle_index in 0..mesh.triangles.len() {
                jobs.push((mesh_index, triangle_index));
            }
        }
        results = parallel::parallel_map_ref(&jobs, threads, |&(mesh_index, triangle_index)| {
            let mesh = &meshes[mesh_index];
            orient_triangle(
                &mesh.surface,
                mesh.orientation,
                &mesh.positions,
                &mesh.normals,
                &mesh.uvs,
                mesh.triangles[triangle_index],
                mesh.offset,
            )
        });
    } else {
        for mesh in &meshes {
            for triangle in &mesh.triangles {
                results.push(orient_triangle(
                    &mesh.surface,
                    mesh.orientation,
                    &mesh.positions,
                    &mesh.normals,
                    &mesh.uvs,
                    *triangle,
                    mesh.offset,
                ));
            }
        }
    }

    // 合并：顶点按面顺序追加，三角形按下标顺序追加存活项。
    let mut positions: Vec<Point3> =
        Vec::with_capacity(meshes.iter().map(|mesh| mesh.positions.len()).sum());
    let mut indices: Vec<[u32; 3]> = Vec::with_capacity(total_triangles);
    let mut stats: Vec<FaceStats> = Vec::with_capacity(meshes.len());
    let mut cursor = 0usize;
    for mesh in meshes {
        let mut kept = 0usize;
        for triangle in 0..mesh.triangles.len() {
            if let Some(index) = results[cursor + triangle] {
                indices.push(index);
                kept += 1;
            }
        }
        cursor += mesh.triangles.len();
        positions.extend(mesh.positions);
        stats.push(FaceStats {
            face: mesh.face,
            base_triangles: mesh.base_triangles,
            triangles: kept,
            skipped: false,
            reason: None,
        });
    }
    (positions, indices, stats)
}

/// 基础三角化（未细分）的 3D 面积之和：用作边界面积收敛的目标尺度。
fn base_area(plan: &ParamFace) -> f64 {
    let mut area = 0.0;
    for triangle in &plan.triangles {
        let mut points = [Point3::ORIGIN; 3];
        let mut valid = true;
        for (slot, vertex) in triangle.iter().enumerate() {
            if let Some(point) = plan.boundary_3d.get(*vertex).copied().flatten() {
                points[slot] = point;
                continue;
            }
            match evaluate_surface(
                &plan.surface,
                plan.vertices[*vertex].x,
                plan.vertices[*vertex].y,
            ) {
                Ok(point) => points[slot] = point,
                Err(_) => {
                    valid = false;
                    break;
                }
            }
        }
        if valid {
            area += 0.5
                * (points[1] - points[0])
                    .cross(points[2] - points[0])
                    .length();
        }
    }
    area
}

/* ───────────────────────── 自适应细分 ───────────────────────── */

/// 优先队列条目：score = max(弦高/deflection, 法向夹角/angle)。
struct RefineEntry {
    score: f64,
    face: usize,
    triangle: usize,
}

impl PartialEq for RefineEntry {
    fn eq(&self, other: &Self) -> bool {
        self.score == other.score && self.face == other.face && self.triangle == other.triangle
    }
}

impl Eq for RefineEntry {}

impl PartialOrd for RefineEntry {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for RefineEntry {
    fn cmp(&self, other: &Self) -> Ordering {
        // 最大堆：score 大者优先；同分按 face/triangle 稳定排序，保证可重复。
        self.score
            .partial_cmp(&other.score)
            .unwrap_or(Ordering::Equal)
            .then_with(|| other.face.cmp(&self.face))
            .then_with(|| other.triangle.cmp(&self.triangle))
    }
}

/// 一条待细分边的中点数据（uv / 3D / 弦高 / 法向 / 已生成顶点）。
#[derive(Clone)]
struct Midpoint {
    uv: Point2,
    point: Point3,
    boundary: bool,
    chord_error: f64,
    normal: Option<Vec3>,
    vertex: Option<usize>,
}

/// 单张面的自适应细分状态。
///
/// 顶点表只增不减；三角形用 `Option` 标记存活，二分把 1 个三角形换成 2 个。
/// 共享边的中点顶点只生成一次（`midpoints` 缓存），两侧三角形共用同一顶点，
/// 因此面内二分是共形的。
#[derive(Clone)]
pub(crate) struct FaceRefinement {
    surface: Surface,
    uv: Vec<Point2>,
    point3: Vec<Point3>,
    boundary_3d: Vec<Option<Point3>>,
    boundary_segments: HashSet<(usize, usize)>,
    /// 含闭合边（circle seam）的面：边界采样固定，不参与自适应二分。
    boundary_locked: bool,
    normals: Vec<Option<Vec3>>,
    /// 顶点是否落在曲面的切向不连续处（折线轮廓拐角 / 3dm 面内折痕）。
    ///
    /// 这种结构不连续无法靠细分消除，角度准则在折痕附近会一直 >1，把三角形
    /// 逼到 `MAX_LEVEL`；带折痕顶点的三角形只按弦高准则细分。
    crease: Vec<bool>,
    triangles: Vec<Option<[usize; 3]>>,
    levels: Vec<u8>,
    edge_tris: HashMap<(usize, usize), Vec<usize>>,
    midpoints: HashMap<(usize, usize), Midpoint>,
    /// 基础（未细分）三角形数，用于统计。
    base_triangles: usize,
    /// 面外法向相对 `S_u × S_v` 的符号（见 `ParamFace::orientation`）。
    orientation: f64,
}

impl FaceRefinement {
    /// 串行路径：逐顶点求值后装配（并行路径见 [`build_states`]）。
    pub(crate) fn new(plan: ParamFace) -> Result<Self, String> {
        let ParamFace {
            surface,
            vertices,
            triangles,
            boundary_3d,
            boundary_segments,
            boundary_locked,
            orientation,
            ..
        } = plan;
        let (u_span, v_span) = uv_spans(&vertices);
        let mut data: Vec<VertexData> = Vec::with_capacity(vertices.len());
        for (index, uv) in vertices.iter().enumerate() {
            let boundary = boundary_3d.get(index).copied().flatten();
            let value = vertex_setup(&surface, *uv, u_span, v_span, boundary)
                .map_err(|error| format!("顶点 {index} 曲面求值失败：{error}"))?;
            data.push(value);
        }
        Ok(Self::assemble(
            surface,
            vertices,
            boundary_3d,
            boundary_segments,
            boundary_locked,
            triangles,
            orientation,
            data,
        ))
    }

    /// 用已求好的逐顶点数据装配面状态（串行/并行两条路径共用）。
    #[allow(clippy::too_many_arguments)]
    fn assemble(
        surface: Surface,
        uv: Vec<Point2>,
        boundary_3d: Vec<Option<Point3>>,
        boundary_segments: HashSet<(usize, usize)>,
        boundary_locked: bool,
        triangles: Vec<[usize; 3]>,
        orientation: f64,
        data: Vec<VertexData>,
    ) -> Self {
        let mut point3 = Vec::with_capacity(uv.len());
        let mut normals = Vec::with_capacity(uv.len());
        let mut crease = Vec::with_capacity(uv.len());
        for (point, normal, is_crease) in data {
            point3.push(point);
            normals.push(normal);
            crease.push(is_crease);
        }
        let base_triangles = triangles.len();
        let mut edge_tris: HashMap<(usize, usize), Vec<usize>> =
            HashMap::with_capacity(triangles.len() * 2);
        for (index, triangle) in triangles.iter().enumerate() {
            for (a, b) in edge_pairs(*triangle) {
                edge_tris.entry(ordered(a, b)).or_default().push(index);
            }
        }
        Self {
            surface,
            uv,
            point3,
            boundary_3d,
            boundary_segments,
            boundary_locked,
            normals,
            crease,
            triangles: triangles.into_iter().map(Some).collect(),
            levels: vec![0; base_triangles],
            edge_tris,
            midpoints: HashMap::new(),
            base_triangles,
            orientation,
        }
    }

    /// 把本面细分到收敛（所有存活三角形 score <= 1）。
    ///
    /// 出队顺序与串行全局优先队列在本面上的子序列一致：分数降序、同分按
    /// 三角形下标升序。预算由调用方统一判定（这里不设上限）。
    fn refine_to_exhaustion(
        &mut self,
        face_index: usize,
        deflection: f64,
        angle: f64,
    ) -> (usize, Vec<String>) {
        let mut warnings: Vec<String> = Vec::new();
        let mut heap: BinaryHeap<FaceRefineEntry> = BinaryHeap::new();
        for triangle_index in 0..self.triangles.len() {
            if self.triangles[triangle_index].is_none() {
                continue;
            }
            match self.triangle_score(triangle_index, deflection, angle) {
                Ok(score) => heap.push(FaceRefineEntry {
                    score,
                    triangle: triangle_index,
                }),
                Err(reason) => warnings.push(format!(
                    "face[{face_index}] 三角形 {triangle_index} 误差估计失败：{reason}"
                )),
            }
        }
        let mut added = 0usize;
        while let Some(entry) = heap.pop() {
            // 堆按误差从大到小：队首误差 <= 1 表示本面全部达标。
            if entry.score <= 1.0 {
                break;
            }
            if self.triangles[entry.triangle].is_none() {
                continue; // 已随邻接三角形一起被二分（过期条目）
            }
            match self.split_triangle(entry.triangle) {
                Ok(children) if !children.is_empty() => {
                    added += children.len();
                    for child in children {
                        match self.triangle_score(child, deflection, angle) {
                            Ok(score) => heap.push(FaceRefineEntry {
                                score,
                                triangle: child,
                            }),
                            Err(reason) => warnings.push(format!(
                                "face[{face_index}] 子三角形 {child} 误差估计失败：{reason}"
                            )),
                        }
                    }
                }
                Ok(_) => {}
                Err(reason) => warnings.push(format!(
                    "face[{face_index}] 三角形 {} 细分失败：{reason}",
                    entry.triangle
                )),
            }
        }
        (added, warnings)
    }

    fn edge_length(&self, a: usize, b: usize) -> f64 {
        self.point3[a].distance_to(self.point3[b])
    }

    fn max_level(&self) -> u8 {
        self.triangles
            .iter()
            .enumerate()
            .filter(|(_, triangle)| triangle.is_some())
            .map(|(index, _)| self.levels[index])
            .max()
            .unwrap_or(0)
    }

    /// 这条边是否是“两侧共享同一条拓扑边”的裁剪边界：两端都有规范 3D。
    ///
    /// 这类边的离散点在 `build_edge_samples` 里由拓扑边统一采样，相邻面逐点
    /// 相同；细分时**不允许**再按 3D 长边二分，否则两侧会各自插入不同的弦中点，
    /// 在曲率边界上彼此偏离 sagitta 量级，焊接/zipper 都无法把它们配成对
    /// （#13 接缝圆边 272 条边界边的直接原因）。边界的弦高由边界采样容差与
    /// 面积收敛负责，内部自适应只细化非边界边。
    fn is_shared_boundary(&self, a: usize, b: usize) -> bool {
        self.boundary_locked && {
            let key = ordered(a, b);
            self.boundary_segments.contains(&key)
                && self.boundary_3d[a].is_some()
                && self.boundary_3d[b].is_some()
        }
    }

    /// 取/算一条边的中点数据（不落顶点表，可安全用于误差估计）。
    fn edge_info(&mut self, a: usize, b: usize) -> Result<&Midpoint, String> {
        let key = ordered(a, b);
        if !self.midpoints.contains_key(&key) {
            let uv = Point2::new(
                0.5 * (self.uv[a].x + self.uv[b].x),
                0.5 * (self.uv[a].y + self.uv[b].y),
            );
            // 只有两端都有规范 3D 的裁剪边界段才用弦中点；旧 faces-only 行
            // （无拓扑、boundary_3d 全空）必须按曲面求值，否则大面片的弦中点
            // 会离开曲面（周期面尤其明显）。
            let is_boundary = self.boundary_segments.contains(&key)
                && self.boundary_3d[a].is_some()
                && self.boundary_3d[b].is_some();
            let (point, boundary, chord_error) = if is_boundary {
                // 裁剪边界中点取规范弦中点：相邻面共享同一条拓扑边，两侧算出
                // 的 3D 点完全一致；边界精度已由面积收敛单独保证。
                let point = self.point3[a].lerp(self.point3[b], 0.5);
                (point, true, 0.0)
            } else {
                let point = evaluate_surface(&self.surface, uv.x, uv.y)
                    .map_err(|error| format!("细分中点曲面求值失败：{error}"))?;
                let chord_middle = self.point3[a].lerp(self.point3[b], 0.5);
                (point, false, point.distance_to(chord_middle))
            };
            // 中点法向用两端插值：只用于误差指标，值不需要精确到曲面法向，
            // 这样每次细分少一次 NURBS 法向求值（大面细分的主要开销）。
            let normal = match (self.normals[a], self.normals[b]) {
                (Some(na), Some(nb)) => (na + nb).normalized(),
                _ => None,
            };
            self.midpoints.insert(
                key,
                Midpoint {
                    uv,
                    point,
                    boundary,
                    chord_error,
                    normal,
                    vertex: None,
                },
            );
        }
        Ok(self.midpoints.get(&key).expect("刚插入的中点"))
    }

    /// 把中点数据落成顶点（共享边只落一次）。
    fn materialize(&mut self, a: usize, b: usize) -> Result<usize, String> {
        let key = ordered(a, b);
        let info = self.edge_info(a, b)?;
        if let Some(vertex) = info.vertex {
            return Ok(vertex);
        }
        let uv = info.uv;
        let point = info.point;
        let boundary = info.boundary;
        let normal = info.normal;
        let vertex = self.uv.len();
        self.uv.push(uv);
        self.point3.push(point);
        self.boundary_3d
            .push(if boundary { Some(point) } else { None });
        self.normals.push(normal);
        // 细分中点不在基础折痕上时按光滑顶点处理；落在折痕上的中点所在三角形
        // 至少还有一个折痕端点，角度准则仍会被跳过。
        self.crease.push(false);
        if let Some(info) = self.midpoints.get_mut(&key) {
            info.vertex = Some(vertex);
        }
        if boundary {
            self.boundary_segments.remove(&key);
            self.boundary_segments.insert(ordered(a, vertex));
            self.boundary_segments.insert(ordered(vertex, b));
        }
        Ok(vertex)
    }

    /// 三角形误差评分：`max(弦高/deflection, 法向夹角/angle)`，>1 需要细分。
    fn triangle_score(
        &mut self,
        triangle_index: usize,
        deflection: f64,
        angle: f64,
    ) -> Result<f64, String> {
        let Some([a, b, c]) = self.triangles[triangle_index] else {
            return Ok(0.0);
        };
        if self.levels[triangle_index] >= MAX_LEVEL {
            return Ok(0.0);
        }
        let mut score = 0.0_f64;
        for (u, v) in [(a, b), (b, c), (c, a)] {
            let info = self.edge_info(u, v)?;
            score = score.max(info.chord_error / deflection);
        }
        let normal_a = self.normals[a];
        let normal_b = self.normals[b];
        let normal_c = self.normals[c];
        // 折痕（切向不连续）无法靠细分消除：带折痕顶点的三角形只看弦高。
        let smooth = !self.crease[a] && !self.crease[b] && !self.crease[c];
        if smooth {
            if let (Some(na), Some(nb), Some(nc)) = (normal_a, normal_b, normal_c) {
                let mut max_angle = 0.0_f64;
                for (x, y) in [(na, nb), (nb, nc), (nc, na)] {
                    max_angle = max_angle.max(x.dot(y).clamp(-1.0, 1.0).acos());
                }
                score = score.max(max_angle / angle);
            }
        }
        Ok(score)
    }

    /// 从最长边二分三角形，并把共享该边的邻接三角形一起二分（面内共形）。
    ///
    /// 返回新生成的三角形下标；空表示未细分。
    fn split_triangle(&mut self, triangle_index: usize) -> Result<Vec<usize>, String> {
        let Some([a, b, c]) = self.triangles[triangle_index] else {
            return Ok(Vec::new());
        };
        if self.levels[triangle_index] >= MAX_LEVEL {
            return Ok(Vec::new());
        }
        // 最长边（按 3D 长度）二分；跨面共享的裁剪边界不参与，保证两侧边界
        // 折线始终是同一批规范采样点（共形由共享边二分维护）。
        let candidates = [
            (a, b, self.edge_length(a, b)),
            (b, c, self.edge_length(b, c)),
            (c, a, self.edge_length(c, a)),
        ];
        let selected = candidates
            .iter()
            .filter(|(x, y, _)| !self.is_shared_boundary(*x, *y))
            .max_by(|left, right| left.2.partial_cmp(&right.2).unwrap_or(Ordering::Equal));
        let Some((u, v)) = selected.map(|entry| (entry.0, entry.1)) else {
            return Ok(Vec::new());
        };

        let midpoint = self.materialize(u, v)?;
        let adjacent = self
            .edge_tris
            .get(&ordered(u, v))
            .cloned()
            .unwrap_or_default();
        let mut children = Vec::new();
        for neighbor in adjacent {
            if self.triangles[neighbor].is_none() {
                continue;
            }
            if let Some(ids) = self.split_at_edge(neighbor, u, v, midpoint) {
                children.extend(ids);
            }
        }
        Ok(children)
    }

    /// 在 `(u, v)` 边处把三角形对半拆开。
    fn split_at_edge(
        &mut self,
        triangle_index: usize,
        u: usize,
        v: usize,
        midpoint: usize,
    ) -> Option<[usize; 2]> {
        let triangle = self.triangles[triangle_index]?;
        for position in 0..3 {
            let first = triangle[position];
            let second = triangle[(position + 1) % 3];
            if ordered(first, second) != ordered(u, v) {
                continue;
            }
            let other = triangle[(position + 2) % 3];
            let level = self.levels[triangle_index].saturating_add(1).min(MAX_LEVEL);
            // 删除旧三角形及其边记录。
            self.triangles[triangle_index] = None;
            for (a, b) in edge_pairs(triangle) {
                let key = ordered(a, b);
                if let Some(list) = self.edge_tris.get_mut(&key) {
                    list.retain(|index| *index != triangle_index);
                    if list.is_empty() {
                        self.edge_tris.remove(&key);
                    }
                }
            }
            let left = self.push_triangle([first, midpoint, other], level);
            let right = self.push_triangle([midpoint, second, other], level);
            return Some([left, right]);
        }
        None
    }

    fn push_triangle(&mut self, triangle: [usize; 3], level: u8) -> usize {
        let index = self.triangles.len();
        self.triangles.push(Some(triangle));
        self.levels.push(level);
        for (a, b) in edge_pairs(triangle) {
            self.edge_tris.entry(ordered(a, b)).or_default().push(index);
        }
        index
    }

    /// 收集存活的三角形并压实顶点表（返回 3D 位置、法向、三角形）。
    fn into_mesh(self) -> CompressedFace {
        let mut remap = vec![usize::MAX; self.uv.len()];
        let mut positions = Vec::new();
        let mut normals = Vec::new();
        let mut uvs = Vec::new();
        let mut triangles = Vec::with_capacity(self.triangles.len());
        for triangle in self.triangles.into_iter().flatten() {
            let mut mapped = [0usize; 3];
            for (slot, vertex) in triangle.iter().enumerate() {
                if remap[*vertex] == usize::MAX {
                    remap[*vertex] = positions.len();
                    positions.push(self.point3[*vertex]);
                    normals.push(self.normals[*vertex]);
                    uvs.push(self.uv[*vertex]);
                }
                mapped[slot] = remap[*vertex];
            }
            triangles.push(mapped);
        }
        (positions, normals, uvs, triangles)
    }
}

/// 顶点 UV 的两个方向跨度（用于折痕探测的偏移量）。
fn uv_spans(vertices: &[Point2]) -> (f64, f64) {
    let mut umin = f64::INFINITY;
    let mut umax = f64::NEG_INFINITY;
    let mut vmin = f64::INFINITY;
    let mut vmax = f64::NEG_INFINITY;
    for point in vertices {
        umin = umin.min(point.x);
        umax = umax.max(point.x);
        vmin = vmin.min(point.y);
        vmax = vmax.max(point.y);
    }
    let u_span = if umax.is_finite() {
        (umax - umin).abs()
    } else {
        0.0
    };
    let v_span = if vmax.is_finite() {
        (vmax - vmin).abs()
    } else {
        0.0
    };
    (u_span, v_span)
}

/// 顶点是否位于曲面法向的结构性跳变处。
///
/// 在 UV 两个方向各偏移一个很小的量（跨度的 1e-6，至少 1e-9）后比较法向：
/// 光滑曲面偏移后的法向只变一个小角度；折线轮廓拐角 / C0 折痕在任意小偏移
/// 下都会跳到相邻面法向（典型 90°）。阈值 0.05 rad（光滑曲面 1e-6 偏移的
/// 法向变化远小于此）。
fn vertex_has_crease(surface: &Surface, uv: Point2, u_span: f64, v_span: f64) -> bool {
    let delta_u = (1e-6 * u_span).max(1e-9);
    let delta_v = (1e-6 * v_span).max(1e-9);
    let mut normals: Vec<Vec3> = Vec::with_capacity(5);
    for (du, dv) in [
        (0.0, 0.0),
        (-delta_u, 0.0),
        (delta_u, 0.0),
        (0.0, -delta_v),
        (0.0, delta_v),
    ] {
        if let Ok(Some(normal)) = surface_normal(surface, uv.x + du, uv.y + dv) {
            normals.push(normal);
        }
    }
    if normals.len() < 2 {
        return false;
    }
    let mut worst = 0.0_f64;
    for i in 0..normals.len() {
        for j in (i + 1)..normals.len() {
            worst = worst.max(normals[i].dot(normals[j]).clamp(-1.0, 1.0).acos());
        }
    }
    worst > 0.05
}

/// `into_mesh` 压缩后的面网格：3D 位置、顶点法向、UV、三角形。
type CompressedFace = (Vec<Point3>, Vec<Option<Vec3>>, Vec<Point2>, Vec<[usize; 3]>);

fn ordered(a: usize, b: usize) -> (usize, usize) {
    if a < b {
        (a, b)
    } else {
        (b, a)
    }
}

fn edge_pairs(triangle: [usize; 3]) -> [(usize, usize); 3] {
    [
        (triangle[0], triangle[1]),
        (triangle[1], triangle[2]),
        (triangle[2], triangle[0]),
    ]
}

/* ─────────────── 旧 faces-only 路径：全局 K 轮 1→4 均匀细分 ─────────────── */

/// 老 faces-only 行（没有 edges/vertices）没有规范 3D 边界可共享，周期面接缝
/// 也无法靠拓扑配对；这条路径沿用 M2-A 的“全局 K 轮 1→4”，行为与第一轮一致。
/// 有完整拓扑的 3D 行才走上面的自适应细分。
fn required_level(plan: &ParamFace, deflection: f64, angle: f64) -> u32 {
    let ([umin, umax], [vmin, vmax]) = plan.bbox();
    if !(umax > umin && vmax > vmin) {
        return 0;
    }
    let mut level = 0u32;
    if plan.base_max_edge > 0.0 {
        let (second_u, second_v) = second_derivative_estimates(plan);
        let second = second_u.max(second_v);
        if second > 1e-14 {
            // 弦高 ≈ |S''| h² / 8，解 h。
            let step = 0.3 * (8.0 * deflection / second).sqrt();
            if step > 0.0 && plan.base_max_edge > step {
                level = level.max(ceil_log2(plan.base_max_edge / step));
            }
        }
        let normal_angle = max_normal_angle(plan);
        if normal_angle > angle {
            level = level.max(ceil_log2(normal_angle / angle));
        }
    }
    level.min(10)
}

fn ceil_log2(value: f64) -> u32 {
    if value <= 1.0 {
        0
    } else {
        value.log2().ceil().clamp(0.0, 10.0) as u32
    }
}

/// 用中心差商估计 `max(|S_uu|, |S_vv|)`。
fn second_derivative_estimates(plan: &ParamFace) -> (f64, f64) {
    let ([umin, umax], [vmin, vmax]) = plan.bbox();
    let h_u = 0.05 * (umax - umin);
    let h_v = 0.05 * (vmax - vmin);
    let mut max_u = 0.0_f64;
    let mut max_v = 0.0_f64;
    let samples = 5;
    for i in 1..samples {
        for j in 1..samples {
            let u = umin + (umax - umin) * i as f64 / samples as f64;
            let v = vmin + (vmax - vmin) * j as f64 / samples as f64;
            let Ok(center) = evaluate_surface(&plan.surface, u, v) else {
                continue;
            };
            if h_u > 1e-12 {
                if let (Ok(left), Ok(right)) = (
                    evaluate_surface(&plan.surface, u - h_u, v),
                    evaluate_surface(&plan.surface, u + h_u, v),
                ) {
                    let second =
                        (right.to_vec3() - center.to_vec3() * 2.0 + left.to_vec3()) / (h_u * h_u);
                    max_u = max_u.max(second.length());
                }
            }
            if h_v > 1e-12 {
                if let (Ok(lower), Ok(upper)) = (
                    evaluate_surface(&plan.surface, u, v - h_v),
                    evaluate_surface(&plan.surface, u, v + h_v),
                ) {
                    let second =
                        (upper.to_vec3() - center.to_vec3() * 2.0 + lower.to_vec3()) / (h_v * h_v);
                    max_v = max_v.max(second.length());
                }
            }
        }
    }
    (max_u, max_v)
}

/// 采样网格上相邻法向的最大夹角，用于角度准则。
fn max_normal_angle(plan: &ParamFace) -> f64 {
    let ([umin, umax], [vmin, vmax]) = plan.bbox();
    let samples = 4;
    let mut normals = Vec::with_capacity((samples + 1) * (samples + 1));
    for i in 0..=samples {
        for j in 0..=samples {
            let u = umin + (umax - umin) * i as f64 / samples as f64;
            let v = vmin + (vmax - vmin) * j as f64 / samples as f64;
            normals.push(surface_normal(&plan.surface, u, v).ok().flatten());
        }
    }
    let mut max_angle = 0.0_f64;
    let stride = samples + 1;
    for i in 0..=samples {
        for j in 0..=samples {
            let index = i * stride + j;
            if let Some(current) = normals[index] {
                for (di, dj) in [(1usize, 0usize), (0, 1)] {
                    let (ni, nj) = (i + di, j + dj);
                    if ni > samples || nj > samples {
                        continue;
                    }
                    if let Some(other) = normals[ni * stride + nj] {
                        let angle = current.dot(other).clamp(-1.0, 1.0).acos();
                        max_angle = max_angle.max(angle);
                    }
                }
            }
        }
    }
    max_angle
}

/// 一轮 `1→4` 细分（旧路径；边界段用规范 3D 弦中点）。
fn refine_round(
    vertices: &mut Vec<Point2>,
    triangles: &mut Vec<[usize; 3]>,
    boundary_3d: &mut Vec<Option<Point3>>,
    boundary_segments: &mut HashSet<(usize, usize)>,
) {
    let mut midpoints: HashMap<(usize, usize), usize> = HashMap::new();
    let mut next_vertices = vertices.clone();
    let mut next_boundary = boundary_3d.clone();
    let mut next_segments = HashSet::with_capacity(boundary_segments.len() * 2);
    let mut next_triangles = Vec::with_capacity(triangles.len() * 4);
    for triangle in triangles.iter() {
        let ab = uv_midpoint(
            vertices,
            boundary_3d,
            boundary_segments,
            &mut midpoints,
            &mut next_vertices,
            &mut next_boundary,
            &mut next_segments,
            triangle[0],
            triangle[1],
        );
        let bc = uv_midpoint(
            vertices,
            boundary_3d,
            boundary_segments,
            &mut midpoints,
            &mut next_vertices,
            &mut next_boundary,
            &mut next_segments,
            triangle[1],
            triangle[2],
        );
        let ca = uv_midpoint(
            vertices,
            boundary_3d,
            boundary_segments,
            &mut midpoints,
            &mut next_vertices,
            &mut next_boundary,
            &mut next_segments,
            triangle[2],
            triangle[0],
        );
        next_triangles.push([triangle[0], ab, ca]);
        next_triangles.push([ab, triangle[1], bc]);
        next_triangles.push([ca, bc, triangle[2]]);
        next_triangles.push([ab, bc, ca]);
    }
    *vertices = next_vertices;
    *triangles = next_triangles;
    *boundary_3d = next_boundary;
    *boundary_segments = next_segments;
}

#[allow(clippy::too_many_arguments)]
fn uv_midpoint(
    vertices: &[Point2],
    boundary_3d: &[Option<Point3>],
    boundary_segments: &HashSet<(usize, usize)>,
    cache: &mut HashMap<(usize, usize), usize>,
    next_vertices: &mut Vec<Point2>,
    next_boundary: &mut Vec<Option<Point3>>,
    next_segments: &mut HashSet<(usize, usize)>,
    a: usize,
    b: usize,
) -> usize {
    let key = if a < b { (a, b) } else { (b, a) };
    if let Some(index) = cache.get(&key) {
        return *index;
    }
    let point = Point2::new(
        0.5 * (vertices[a].x + vertices[b].x),
        0.5 * (vertices[a].y + vertices[b].y),
    );
    let index = next_vertices.len();
    next_vertices.push(point);
    let is_boundary = boundary_segments.contains(&key);
    let point_3d = if is_boundary {
        match (boundary_3d[a], boundary_3d[b]) {
            (Some(left), Some(right)) => Some(left.lerp(right, 0.5)),
            _ => None,
        }
    } else {
        None
    };
    next_boundary.push(point_3d);
    if is_boundary {
        next_segments.insert((a.min(index), a.max(index)));
        next_segments.insert((b.min(index), b.max(index)));
    }
    cache.insert(key, index);
    index
}

/* ───────────────────────── 尺度 ───────────────────────── */

fn brep_scale(brep: &Brep) -> f64 {
    let mut box3 = Box3::new(Point3::ORIGIN, Point3::ORIGIN);
    let mut has_point = false;
    let mut add = |point: Point3| {
        if point.is_finite() {
            if has_point {
                box3 = box3.union_point(point);
            } else {
                box3 = Box3::new(point, point);
                has_point = true;
            }
        }
    };
    for vertex in &brep.vertices {
        add(vertex.point);
    }
    for surface in &brep.surfaces {
        match surface {
            Surface::Plane(plane) => add(plane.origin),
            Surface::Cylinder(cylinder) => add(cylinder.origin),
            Surface::Cone(cone) => add(cone.apex),
            Surface::Sphere(sphere) => add(sphere.center),
            Surface::Torus(torus) => add(torus.center),
            Surface::Nurbs(nurbs) => {
                for row in &nurbs.control_points {
                    for point in row {
                        add(*point);
                    }
                }
            }
            Surface::Revolution(revolution) => add(revolution.axis_origin),
            Surface::Extrusion(_) => {}
        }
    }
    for curve in &brep.curves {
        if let geom_core::Curve::Nurbs(nurbs) = curve {
            for point in &nurbs.control_points {
                add(*point);
            }
        }
    }
    if !has_point {
        return 1.0;
    }
    let size = box3.size();
    size.length().max(1e-9)
}

#[cfg(test)]
#[path = "tessellate_parallel_tests.rs"]
mod parallel_tests;
