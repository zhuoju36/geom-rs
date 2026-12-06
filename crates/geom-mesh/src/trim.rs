//! 面参数域环提取、带孔三角化（耳切 + 桥接）、周期展开与接缝焊接。
//!
//! 拓扑完整的 Brep（带 edges/vertices）走“共享拓扑边采样”路径：
//! 1. 每条拓扑边只按 3D 边曲线自适应采样一次，端点强制吸附到拓扑顶点；
//! 2. 同一拓扑边的两个 trim 共用这批 3D 采样点，参数域位置由各自 pcurve
//!    的弧长参数对应得到，因此相邻面在共享边上的 3D 顶点逐一相同；
//! 3. 细分时边界新点取规范折线弦中点，两侧细分结果仍然一致。
//!
//! 没有拓扑信息的旧行（faces-only）继续按 2D pcurve 独立采样。2D pcurve 与
//! 曲面/拓扑端点明显不一致时，平面/圆柱/圆锥/球/圆环面用 3D 反投影重建参数
//! 环；其它曲面显式跳过并报告，不静默留洞。

use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};

use geom_core::curve::Curve;
use geom_core::{Brep, LoopKind, Point2, Point3, Surface};

use geom_nurbs::evaluate_surface;

/// trim 重建结果：参数域点列、规范 3D 点列、可选的自动修复说明。
type TrimSampling = (Vec<Point2>, Vec<Point3>, Option<String>);

/// 共线点压缩结果：保留点下标 + “保留点对 → 链内点”。
type CompactedLoop = (Vec<usize>, HashMap<(usize, usize), Vec<usize>>);

/// 一条拓扑边的规范 3D 采样（同一条边的两个 trim 共用）。
#[derive(Clone, Debug)]
pub(crate) struct EdgeSamples {
    /// 沿边自身方向（vertex_start → vertex_end）的 3D 采样点，首尾为拓扑顶点。
    pub points: Vec<Point3>,
    /// 与 `points` 一一对应的 3D 曲线参数。
    pub params: Vec<f64>,
}

/// 一张面的参数域三角化计划。
#[derive(Clone, Debug)]
pub(crate) struct ParamFace {
    pub surface: Surface,
    pub reversed: bool,
    /// 合并孔洞/桥接后的参数域多边形（含桥接重复点）。
    pub vertices: Vec<Point2>,
    pub triangles: Vec<[usize; 3]>,
    /// 与 `vertices` 同长：边界采样点的规范 3D 位置。
    ///
    /// 有值时映射阶段直接使用该点（而不是曲面求值），从而保证相邻面共享边
    /// 上的顶点逐字节相同，焊接后无裸边。
    pub boundary_3d: Vec<Option<Point3>>,
    /// 参数域多边形的相邻点对（无向）；细分时这些边用弦中点保持两侧一致。
    pub boundary_segments: HashSet<(usize, usize)>,
    /// 基础三角形的最大参数域边长（旧 faces-only 路径估计细分级别用）。
    pub base_max_edge: f64,
    /// 边界是否锁定：含闭合边（circle seam）的面，其端部圆边与相邻面共用
    /// 同一批规范采样点，细分时不能再按 3D 长边二分，否则两侧插入的弦中点
    /// 在曲率上彼此偏离，焊接无法配对。其它面保持原有“边界也参与自适应细分”
    /// 的行为（对开放面/普通闭合面的面积精度很重要）。
    pub boundary_locked: bool,
    /// 自动修复记录（例如 pcurve 与拓扑不一致后按 3D 反投影重建参数环）。
    pub repairs: Vec<String>,
}

impl ParamFace {
    pub fn bbox(&self) -> ([f64; 2], [f64; 2]) {
        let mut umin = f64::INFINITY;
        let mut umax = f64::NEG_INFINITY;
        let mut vmin = f64::INFINITY;
        let mut vmax = f64::NEG_INFINITY;
        for point in &self.vertices {
            umin = umin.min(point.x);
            umax = umax.max(point.x);
            vmin = vmin.min(point.y);
            vmax = vmax.max(point.y);
        }
        ([umin, umax], [vmin, vmax])
    }
}

/* ───────────────────────── 拓扑边规范采样 ───────────────────────── */

/// 为所有拓扑边生成规范 3D 采样。无法求值的边返回 `None`，由消费方回退到
/// 2D pcurve 路径。
pub(crate) fn build_edge_samples(brep: &Brep, chord_tolerance: f64) -> Vec<Option<EdgeSamples>> {
    let tolerance = chord_tolerance.max(1e-12);
    brep.edges
        .iter()
        .map(|edge| {
            let curve = brep.curves.get(edge.curve)?;
            let domain = edge.domain.or_else(|| curve_domain_any(curve))?;
            if !(domain[0].is_finite() && domain[1].is_finite()) || domain[0] == domain[1] {
                return None;
            }
            let t0 = domain[0];
            let t1 = domain[1];
            let p0 = curve_point_3d(curve, t0).ok()?;
            let p1 = curve_point_3d(curve, t1).ok()?;
            // 端点以拓扑顶点为准：tolerant vertex 下 3D 边曲线端点可能与顶点
            // 相差一个顶点容差；统一吸附后共享该顶点的所有面才会真正焊上。
            let start = edge
                .vertex_start
                .and_then(|index| brep.vertices.get(index))
                .map_or(p0, |vertex| vertex.point);
            let end = edge
                .vertex_end
                .and_then(|index| brep.vertices.get(index))
                .map_or(p1, |vertex| vertex.point);
            let mut params = vec![t0];
            let mut points = vec![start];
            sample_edge_segment(
                curve,
                t0,
                p0,
                t1,
                p1,
                tolerance,
                0,
                &mut params,
                &mut points,
            )
            .ok()?;
            if let Some(last) = points.last_mut() {
                *last = end;
            }
            if points.len() < 2 {
                return None;
            }
            Some(EdgeSamples { points, params })
        })
        .collect()
}

#[allow(clippy::too_many_arguments)]
fn sample_edge_segment(
    curve: &Curve,
    start: f64,
    point_start: Point3,
    end: f64,
    point_end: Point3,
    tolerance: f64,
    depth: usize,
    params: &mut Vec<f64>,
    points: &mut Vec<Point3>,
) -> Result<(), String> {
    let middle = 0.5 * (start + end);
    let point_middle = curve_point_3d(curve, middle)?;
    let chord_middle = point_start.lerp(point_end, 0.5);
    let deviation = point_middle.distance_to(chord_middle);
    if deviation <= tolerance || depth >= 20 || points.len() >= 1_000_000 {
        params.push(end);
        points.push(point_end);
        return Ok(());
    }
    sample_edge_segment(
        curve,
        start,
        point_start,
        middle,
        point_middle,
        tolerance,
        depth + 1,
        params,
        points,
    )?;
    sample_edge_segment(
        curve,
        middle,
        point_middle,
        end,
        point_end,
        tolerance,
        depth + 1,
        params,
        points,
    )
}

/* ───────────────────── 边界面积收敛（弦-曲线亏欠） ───────────────────── */

/// 按“曲线-弦面积亏欠”细分拓扑边采样，让边界面积误差收敛到 `area_tolerance`。
///
/// 一段弦与曲线之间的面积亏欠约为 `2/3 * sagitta * chord_length`；弦高
/// `sagitta ∝ (段长)^2`，所以细分一段可把它的亏欠降到 1/4。这里给每段按长度
/// 分配总配额，只细分亏欠超过配额的段，迭代到总亏欠达标。
///
/// 只有亏欠超过 `trigger_ratio × area_estimate` 时才动手：多数实体的边界亏欠
/// 远小于判定线，没必要加密（反而会让耳切扇形更细长）。这是**提高面积精度**
/// 的手段：边界折线更贴近真实边界曲线，不是跳过/删除任何面或三角形。
///
/// 返回 `true` 表示采样被修改（调用方需要重新提取面计划）。
pub(crate) fn refine_edge_samples_for_area(
    brep: &Brep,
    samples: &mut [Option<EdgeSamples>],
    area_estimate: f64,
    trigger_ratio: f64,
    target_ratio: f64,
) -> bool {
    if !area_estimate.is_finite() || area_estimate == 0.0 {
        return false;
    }
    let trigger = trigger_ratio.max(0.0) * area_estimate;
    let target = (target_ratio.max(0.0) * area_estimate).max(f64::MIN_POSITIVE);
    if total_boundary_area_deficit(brep, samples) <= trigger {
        return false;
    }
    let mut refined_any = false;
    for _iteration in 0..24 {
        let mut edge_lengths = vec![0.0_f64; samples.len()];
        let mut total_length = 0.0_f64;
        for (edge_index, sample) in samples.iter().enumerate() {
            let Some(sample) = sample else { continue };
            let mut length = 0.0;
            for index in 1..sample.points.len() {
                length += sample.points[index - 1].distance_to(sample.points[index]);
            }
            edge_lengths[edge_index] = length;
            total_length += length;
        }
        if !total_length.is_finite() || total_length == 0.0 {
            return refined_any;
        }
        let mut changed = false;
        for (edge_index, sample) in samples.iter_mut().enumerate() {
            let Some(sample) = sample else { continue };
            if sample.points.len() < 2 {
                continue;
            }
            let Some(edge) = brep.edges.get(edge_index) else {
                continue;
            };
            let Some(curve) = brep.curves.get(edge.curve) else {
                continue;
            };
            let count = sample.points.len();
            let mut points = Vec::with_capacity(count * 2);
            let mut params = Vec::with_capacity(count * 2);
            for index in 0..count {
                points.push(sample.points[index]);
                params.push(sample.params[index]);
                if index + 1 == count {
                    continue;
                }
                let chord = sample.points[index].distance_to(sample.points[index + 1]);
                if chord <= 0.0 {
                    continue;
                }
                let middle = 0.5 * (sample.params[index] + sample.params[index + 1]);
                let curve_point = match curve_point_3d(curve, middle) {
                    Ok(point) => point,
                    Err(_) => continue,
                };
                let chord_middle = sample.points[index].lerp(sample.points[index + 1], 0.5);
                let sagitta = curve_point.distance_to(chord_middle);
                let deficit = (2.0 / 3.0) * sagitta * chord;
                let quota = target * chord / total_length;
                if deficit > quota {
                    points.push(curve_point);
                    params.push(middle);
                    changed = true;
                }
            }
            if points.len() > count {
                sample.points = points;
                sample.params = params;
                refined_any = true;
            }
        }
        if !changed {
            return refined_any;
        }
    }
    refined_any
}

/// 当前采样下边界折线的“曲线-弦面积亏欠”之和（面积单位）。
pub(crate) fn total_boundary_area_deficit(brep: &Brep, samples: &[Option<EdgeSamples>]) -> f64 {
    let mut total = 0.0;
    for (edge_index, sample) in samples.iter().enumerate() {
        let Some(sample) = sample else { continue };
        let Some(edge) = brep.edges.get(edge_index) else {
            continue;
        };
        let Some(curve) = brep.curves.get(edge.curve) else {
            continue;
        };
        for index in 1..sample.points.len() {
            let chord = sample.points[index - 1].distance_to(sample.points[index]);
            if chord <= 0.0 {
                continue;
            }
            let middle = 0.5 * (sample.params[index - 1] + sample.params[index]);
            let Ok(curve_point) = curve_point_3d(curve, middle) else {
                continue;
            };
            let chord_middle = sample.points[index - 1].lerp(sample.points[index], 0.5);
            total += (2.0 / 3.0) * curve_point.distance_to(chord_middle) * chord;
        }
    }
    total
}

/* ───────────────────────── 面提取 ───────────────────────── */

/// 从 Brep 提取一张面的参数域三角化计划；不可处理时返回可读原因。
pub(crate) fn extract_face(
    brep: &Brep,
    face_index: usize,
    chord_tolerance: f64,
    edge_samples: &[Option<EdgeSamples>],
    scale: f64,
) -> Result<ParamFace, String> {
    let face = brep
        .faces
        .get(face_index)
        .ok_or_else(|| format!("faces[{face_index}] 越界"))?;
    let surface = brep
        .surfaces
        .get(face.surface)
        .ok_or_else(|| format!("faces[{face_index}].surface 索引 {} 越界", face.surface))?
        .clone();

    // 闭合圆边（circle seam）模式：单 outer 环、4 条 trim，其中第 0/2 条是同一
    // 条开放边的正反两遍，第 1/3 条是两条闭合圆边。这种面的参数域是一个矩形，
    // 两条“边”实际上在 3D 里重合（接缝），两条“侧边”是完整的端部圆。
    let seam_pattern = face.loops.len() == 1 && {
        let loop_ = brep.loops.get(face.loops[0]);
        loop_.is_some_and(|loop_| {
            if loop_.trims.len() != 4 {
                return false;
            }
            let edges: Vec<Option<usize>> = loop_
                .trims
                .iter()
                .map(|trim| brep.trims.get(*trim).and_then(|trim| trim.edge))
                .collect();
            let (Some(e0), Some(e1), Some(e2), Some(e3)) = (edges[0], edges[1], edges[2], edges[3])
            else {
                return false;
            };
            let closed = |edge: usize| {
                brep.edges.get(edge).is_some_and(|edge| {
                    edge.vertex_start.is_some() && edge.vertex_start == edge.vertex_end
                })
            };
            e0 == e2 && e1 != e3 && closed(e1) && closed(e3)
        })
    };
    // 闭合边 trim 建环：能建规则网格就直接返回，绕过耳切。
    if seam_pattern {
        if let Some(plan) = extract_seam_face(
            brep,
            face_index,
            &surface,
            edge_samples,
            scale,
            chord_tolerance,
        ) {
            return Ok(plan);
        }
    }
    // 含闭合边的面锁定边界采样；闭合边两侧必须共用同一批规范点。
    let boundary_locked = face.loops.iter().any(|loop_index| {
        brep.loops.get(*loop_index).is_some_and(|loop_| {
            loop_.trims.iter().any(|trim| {
                brep.trims
                    .get(*trim)
                    .and_then(|trim| trim.edge)
                    .and_then(|edge| brep.edges.get(edge))
                    .is_some_and(|edge| {
                        edge.vertex_start.is_some() && edge.vertex_start == edge.vertex_end
                    })
            })
        })
    });
    let mut outer: Option<(Vec<Point2>, Vec<Option<Point3>>)> = None;
    let mut inner: Vec<(Vec<Point2>, Vec<Option<Point3>>)> = Vec::new();
    let mut repairs: Vec<String> = Vec::new();
    for (position, loop_index) in face.loops.iter().enumerate() {
        let loop_ = brep.loops.get(*loop_index).ok_or_else(|| {
            format!("faces[{face_index}].loops[{position}] 索引 {loop_index} 越界")
        })?;
        let mut points: Vec<Point2> = Vec::new();
        let mut boundary: Vec<Option<Point3>> = Vec::new();
        for (trim_position, trim_index) in loop_.trims.iter().enumerate() {
            let trim = brep
                .trims
                .get(*trim_index)
                .ok_or_else(|| format!("loops 引用的 trim {trim_index} 越界"))?;
            // 有拓扑边时走规范采样；缺 edge/采样失败才回退到 2D pcurve。
            if let Some(edge_index) = trim.edge {
                if let Some(samples) = edge_samples.get(edge_index).and_then(|item| item.as_ref()) {
                    let (uvs, points_3d, repair) = sample_trim_from_edge(
                        brep,
                        &surface,
                        *trim_index,
                        samples,
                        scale,
                        chord_tolerance,
                    )
                    .map_err(|reason| {
                        format!(
                            "face[{face_index}] loop[{position}] trim[{trim_position}]: {reason}"
                        )
                    })?;
                    if let Some(reason) = repair {
                        repairs.push(format!(
                            "face[{face_index}] loop[{position}] trim[{trim_position}]：{reason}"
                        ));
                    }
                    // 环连通性校正：闭合边（circle seam）首尾是同一个拓扑顶点，
                    // trim_start_point 没有方向信息，可能取反。用上一段链尾点判断：
                    // 若本段末点更贴近链尾，则整段反向，保证参数域环是简单多边形。
                    let (mut uvs, mut points_3d) = (uvs, points_3d);
                    if let (Some(previous), Some(first), Some(last)) = (
                        boundary.last().copied().flatten(),
                        points_3d.first().copied(),
                        points_3d.last().copied(),
                    ) {
                        if previous.distance_to(last) + 1e-12 < previous.distance_to(first)
                            && first.distance_to(last) > (brep.tolerance * 8.0).max(1e-9 * scale)
                        {
                            uvs.reverse();
                            points_3d.reverse();
                        }
                    }
                    let dedup = 1e-9 * scale.max(1.0);
                    for (uv, point) in uvs.into_iter().zip(points_3d) {
                        push_boundary_unique(&mut points, &mut boundary, uv, Some(point), dedup);
                    }
                    continue;
                }
            }
            let curve_index = trim.curve_2d.ok_or_else(|| {
                format!(
                    "face[{face_index}] loop[{position}] trim[{trim_position}] 缺 curve2d，M2-A 跳过"
                )
            })?;
            let curve = brep
                .curves
                .get(curve_index)
                .ok_or_else(|| format!("trim 的 curve2d 索引 {curve_index} 越界"))?;
            let mut samples = sample_trim_curve(curve, &surface, chord_tolerance)?;
            if curve.reversed() {
                samples.reverse();
            }
            for point in samples {
                push_boundary_unique(&mut points, &mut boundary, point, None, 0.0);
            }
        }
        if points.len() < 3 {
            return Err(format!(
                "face[{face_index}] loop[{position}] 采样后不足 3 个点"
            ));
        }
        // 环首尾闭合：有规范 3D 时按 3D 去重（tolerant vertex 的 2D 端点可能
        // 相差一个容差）；否则按参数域距离。
        let closed = match (
            boundary.first().copied().flatten(),
            boundary.last().copied().flatten(),
        ) {
            (Some(first), Some(last)) => {
                first.distance_to(last) <= (brep.tolerance * 4.0).max(1e-9 * scale)
            }
            _ => distance2(points[0], *points.last().unwrap()) <= 1e-9,
        };
        if closed {
            points.pop();
            boundary.pop();
        }
        simplify_loop(&mut points, &mut boundary, scale);
        if points.len() < 3 {
            return Err(format!(
                "face[{face_index}] loop[{position}] 去重后不足 3 个点"
            ));
        }
        let area = signed_area(&points);
        if area.abs() < 1e-14 {
            return Err(format!(
                "face[{face_index}] loop[{position}] 面积退化（{area}）"
            ));
        }
        match loop_.kind {
            LoopKind::Outer => {
                if area < 0.0 {
                    points.reverse();
                    boundary.reverse();
                }
                if outer.replace((points, boundary)).is_some() {
                    return Err(format!("face[{face_index}] 有多个 outer 环"));
                }
            }
            LoopKind::Inner => {
                if area > 0.0 {
                    points.reverse();
                    boundary.reverse();
                }
                inner.push((points, boundary));
            }
        }
    }

    let (mut outer_points, mut outer_boundary) =
        outer.ok_or_else(|| format!("face[{face_index}] 缺 outer 环"))?;
    // 孔洞必须在 outer 内部；否则桥接会生成自交多边形，直接跳过该面。
    for (index, (hole, _)) in inner.iter().enumerate() {
        if !point_in_polygon(hole[0], &outer_points) {
            return Err(format!(
                "face[{face_index}] inner 环 {index} 不在 outer 内，M2-A 跳过"
            ));
        }
    }
    for (hole, hole_boundary) in &inner {
        bridge_hole(&mut outer_points, &mut outer_boundary, hole, hole_boundary);
    }
    // 通用路径：参数域耳切。共线链展开会保留全部边界点（必要时补内部扇心），
    // 因此返回的顶点数可能大于多边形点数，边界 3D 需要补齐 None。
    let boundary_count = outer_points.len();
    let (vertices, triangles) = ear_clip(&outer_points)
        .map_err(|message| format!("face[{face_index}] 参数域耳切失败：{message}"))?;
    // 耳切可能为展开共线链补一个内部扇心顶点（无规范 3D）；边界点之外补 None。
    if outer_boundary.len() < vertices.len() {
        outer_boundary.resize(vertices.len(), None);
    }
    // 多边形所有相邻点对都是裁剪边界（含孔桥）；扇心/内部点不算边界。
    // 细分时边界边用弦中点，保证相邻面逐点一致。
    let mut boundary_segments = HashSet::with_capacity(boundary_count);
    for index in 0..boundary_count {
        let next = (index + 1) % boundary_count;
        boundary_segments.insert((index.min(next), index.max(next)));
    }
    let base_max_edge = triangles
        .iter()
        .map(|triangle| {
            let a = vertices[triangle[0]];
            let b = vertices[triangle[1]];
            let c = vertices[triangle[2]];
            distance2(a, b).max(distance2(b, c)).max(distance2(c, a))
        })
        .fold(0.0_f64, f64::max);

    Ok(ParamFace {
        surface,
        reversed: face.reversed,
        vertices,
        triangles,
        boundary_3d: outer_boundary,
        boundary_segments,
        boundary_locked,
        base_max_edge,
        repairs,
    })
}

/* ───────────────────────── trim 规范采样 ───────────────────────── */

/// 用拓扑边的规范 3D 采样点重建一条 trim 的参数点列。
///
/// - 方向：以 `trim_start_point` 为准，必要时反转边采样；
/// - 参数域：优先用 2D pcurve 的弧长参数对应（同一条边两侧 pcurve 参数化
///   可以不同）；pcurve 与拓扑端点明显不一致时改用解析反投影。
fn sample_trim_from_edge(
    brep: &Brep,
    surface: &Surface,
    trim_index: usize,
    samples: &EdgeSamples,
    scale: f64,
    chord_tolerance: f64,
) -> Result<TrimSampling, String> {
    let trim = &brep.trims[trim_index];
    let curve_index = trim
        .curve_2d
        .ok_or_else(|| "缺 curve2d（有 edge 但无法映射参数域）".to_string())?;
    let curve = brep
        .curves
        .get(curve_index)
        .ok_or_else(|| format!("trim 的 curve2d 索引 {curve_index} 越界"))?;
    let domain = curve_domain_any(curve).ok_or_else(|| "2D pcurve 无法确定参数域".to_string())?;
    if !(domain[0].is_finite() && domain[1].is_finite()) || domain[0] >= domain[1] {
        return Err(format!(
            "2D pcurve 参数域非法：[{}, {}]",
            domain[0], domain[1]
        ));
    }
    let uv0 = curve_point_2d(curve, domain[0])?;
    let uv1 = curve_point_2d(curve, domain[1])?;
    let surface_start = evaluate_surface(surface, uv0.x, uv0.y)
        .map_err(|error| format!("trim 起点曲面求值失败：{error}"))?;
    let surface_end = evaluate_surface(surface, uv1.x, uv1.y)
        .map_err(|error| format!("trim 终点曲面求值失败：{error}"))?;

    let mut points = samples.points.clone();
    let mut params = samples.params.clone();
    if points.len() < 2 {
        return Err("拓扑边采样不足 2 点".to_string());
    }
    // trim 的循环方向：trim_start_point 与规范采样首/尾比较。
    let reverse = match brep.trim_start_point(trim_index) {
        Some(start) => start.distance_to(*points.last().unwrap()) < start.distance_to(points[0]),
        None => {
            surface_start.distance_to(*points.last().unwrap())
                < surface_start.distance_to(points[0])
        }
    };
    if reverse {
        points.reverse();
        params.reverse();
    }
    let canonical_start = points[0];
    let canonical_end = *points.last().unwrap();
    let mismatch = surface_start
        .distance_to(canonical_start)
        .max(surface_end.distance_to(canonical_end));
    let tolerance = endpoint_mismatch_tolerance(brep, trim, scale);
    // 一般 NURBS 面不在这里判：闭合边（circle seam）首尾是同一个拓扑顶点，
    // 端点判据没有方向信息，容易误判；NURBS 的一致性交给下面的面内检查。
    if mismatch > tolerance && !matches!(surface, Surface::Nurbs(_)) {
        // 数据自相矛盾（例如平面 pcurve 与曲面差一个单位换算）：用 3D 边
        // 反投影重建参数环，能修则修；不支持的曲面显式失败。
        if let Some(uvs) = project_points_to_surface(surface, &points, 1e-6 * scale.max(1.0)) {
            return Ok((
                uvs,
                points,
                Some(format!(
                    "2D pcurve 与拓扑端点偏差 {mismatch:.3e}（容差 {tolerance:.3e}），已按 3D 边反投影重建参数环"
                )),
            ));
        }
        return Err(format!(
            "2D pcurve 与拓扑端点不一致（最大 {mismatch:.3e} > 容差 {tolerance:.3e}），曲面不支持反投影"
        ));
    }

    // 2D pcurve 自适应采样 → 3D 折线 → 按弧长把规范点映射到参数域。
    let mut poly_uv = sample_trim_curve(curve, surface, chord_tolerance)?;
    let mut poly_3d = Vec::with_capacity(poly_uv.len());
    for uv in &poly_uv {
        poly_3d.push(
            evaluate_surface(surface, uv.x, uv.y)
                .map_err(|error| format!("trim 采样点曲面求值失败：{error}"))?,
        );
    }
    if poly_uv.len() >= 2 {
        let first = poly_3d[0];
        if first.distance_to(canonical_end) < first.distance_to(canonical_start) {
            poly_uv.reverse();
            poly_3d.reverse();
        }
    }
    // 闭合边（circle seam）：首尾是同一个拓扑顶点，端点判据没有方向信息。
    // 若 pcurve 的后继采样点更贴近规范采样的“链尾”，说明 pcurve 走向与边
    // 自身参数方向相反；此时必须反转规范采样，否则 map_by_arc_length 会把
    // 圆上一整圈点按相反方向摊到 pcurve 上（内点错位达 0.48），触发不必要的
    // 3D 反投影，参数域环也会在接缝处失去共线/共点结构（#13 接缝圆边）。
    let closed_edge =
        points[0].distance_to(*points.last().unwrap()) <= (brep.tolerance * 4.0).max(1e-9 * scale);
    if closed_edge && poly_3d.len() >= 2 && points.len() >= 3 {
        let second = poly_3d[1];
        if second.distance_to(points[1]) > second.distance_to(points[points.len() - 2]) {
            points.reverse();
            params.reverse();
        }
    }
    let uvs = map_by_arc_length(&points, &poly_uv, &poly_3d);
    // 面内一致性检查：端点一致不代表整条 pcurve 与 3D 边一致（#13 的 pcurve
    // 尺度错配端点恰好重合）。内部点偏差超限时按 3D 边反投影重建参数环。
    let interior_tolerance =
        endpoint_mismatch_tolerance(brep, trim, scale).max(20.0 * chord_tolerance);
    if let Some(mismatch) = interior_mismatch(surface, &points, &uvs) {
        if mismatch > interior_tolerance {
            if let Some(projected) =
                project_points_to_surface(surface, &points, 1e-6 * scale.max(1.0))
            {
                return Ok((
                    projected,
                    points,
                    Some(format!(
                        "2D pcurve 面内偏差 {mismatch:.3e}（容差 {interior_tolerance:.3e}），已按 3D 边反投影重建参数环"
                    )),
                ));
            }
            return Err(format!(
                "2D pcurve 面内偏差 {mismatch:.3e} > 容差 {interior_tolerance:.3e}，曲面不支持反投影"
            ));
        }
    }
    Ok((uvs, points, None))
}

/// 面内一致性：均匀取内部点，比较曲面求值与规范 3D 边点的最大偏差。
fn interior_mismatch(surface: &Surface, canonical: &[Point3], uvs: &[Point2]) -> Option<f64> {
    if canonical.len() < 3 || uvs.len() != canonical.len() {
        return None;
    }
    let steps = 9usize.min(canonical.len() - 2);
    let mut worst = 0.0_f64;
    for step in 1..=steps {
        let index = canonical.len() * step / (steps + 1);
        if index == 0 || index + 1 >= canonical.len() {
            continue;
        }
        let point = evaluate_surface(surface, uvs[index].x, uvs[index].y).ok()?;
        worst = worst.max(point.distance_to(canonical[index]));
    }
    Some(worst)
}

/// 端点不一致容差：合法数据里 trim 端点偏差应在顶点/trim 容差量级内。
fn endpoint_mismatch_tolerance(brep: &Brep, trim: &geom_core::Trim, scale: f64) -> f64 {
    let mut tolerance = trim.tolerance.max(brep.tolerance).max(1e-12);
    if let Some(edge) = trim.edge.and_then(|index| brep.edges.get(index)) {
        for vertex in [edge.vertex_start, edge.vertex_end].into_iter().flatten() {
            if let Some(vertex) = brep.vertices.get(vertex) {
                tolerance = tolerance.max(vertex.tolerance);
            }
        }
    }
    (tolerance * 4.0).max(1e-9 * scale)
}

/// 把规范 3D 点按弧长比例映射到 2D pcurve 折线上。
fn map_by_arc_length(canonical: &[Point3], uv: &[Point2], points_3d: &[Point3]) -> Vec<Point2> {
    if canonical.is_empty() {
        return Vec::new();
    }
    if uv.is_empty() {
        return vec![Point2::new(0.0, 0.0); canonical.len()];
    }
    if uv.len() == 1 {
        return vec![uv[0]; canonical.len()];
    }
    let mut uv_lengths = vec![0.0_f64; uv.len()];
    for index in 1..uv.len() {
        uv_lengths[index] =
            uv_lengths[index - 1] + points_3d[index - 1].distance_to(points_3d[index]);
    }
    let mut canon_lengths = vec![0.0_f64; canonical.len()];
    for index in 1..canonical.len() {
        canon_lengths[index] =
            canon_lengths[index - 1] + canonical[index - 1].distance_to(canonical[index]);
    }
    let uv_total = uv_lengths[uv.len() - 1];
    let canon_total = canon_lengths[canonical.len() - 1];
    let mut result = Vec::with_capacity(canonical.len());
    let mut segment = 0usize;
    for length in &canon_lengths {
        let target = if canon_total > 0.0 {
            length / canon_total * uv_total
        } else {
            0.0
        };
        while segment + 2 < uv.len() && uv_lengths[segment + 1] < target {
            segment += 1;
        }
        let span = uv_lengths[segment + 1] - uv_lengths[segment];
        let local = if span > 0.0 {
            ((target - uv_lengths[segment]) / span).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let a = uv[segment];
        let b = uv[segment + 1];
        result.push(Point2::new(
            a.x + (b.x - a.x) * local,
            a.y + (b.y - a.y) * local,
        ));
    }
    if let (Some(first), Some(last)) = (uv.first(), uv.last()) {
        result[0] = *first;
        let last_index = result.len() - 1;
        result[last_index] = *last;
    }
    result
}

/* ───────────────────────── 3D 反投影 ───────────────────────── */

const TAU: f64 = std::f64::consts::TAU;

/// 3D 边反投影到曲面参数域；不支持的曲面/不收敛时返回 `None`（消费方显式失败）。
fn project_points_to_surface(
    surface: &Surface,
    points: &[Point3],
    tolerance: f64,
) -> Option<Vec<Point2>> {
    match surface {
        Surface::Plane(plane) => {
            let x_axis = plane.x_axis;
            let y_axis = plane.y_axis();
            let xx = x_axis.dot(x_axis);
            let yy = y_axis.dot(y_axis);
            if xx <= 0.0 || yy <= 0.0 {
                return None;
            }
            Some(
                points
                    .iter()
                    .map(|point| {
                        let offset = *point - plane.origin;
                        Point2::new(offset.dot(x_axis) / xx, offset.dot(y_axis) / yy)
                    })
                    .collect(),
            )
        }
        Surface::Cylinder(cylinder) if cylinder.radius.abs() > 0.0 => {
            let axis = unit(cylinder.axis)?;
            let x_axis = unit(cylinder.x_axis)?;
            let y_axis = axis.cross(x_axis);
            let mut u_values = Vec::with_capacity(points.len());
            let mut v_values = Vec::with_capacity(points.len());
            for point in points {
                let offset = *point - cylinder.origin;
                let v = offset.dot(axis);
                let radial = offset - axis * v;
                u_values.push(radial.dot(y_axis).atan2(radial.dot(x_axis)));
                v_values.push(v);
            }
            unwrap_periodic(&mut u_values, TAU);
            Some(zip_uv(&u_values, &v_values))
        }
        Surface::Cone(cone) => {
            let axis = unit(cone.axis)?;
            let x_axis = unit(cone.x_axis)?;
            let y_axis = axis.cross(x_axis);
            let mut u_values = Vec::with_capacity(points.len());
            let mut v_values = Vec::with_capacity(points.len());
            for point in points {
                let offset = *point - cone.apex;
                let v = offset.dot(axis);
                let radial = offset - axis * v;
                u_values.push(radial.dot(y_axis).atan2(radial.dot(x_axis)));
                v_values.push(v);
            }
            unwrap_periodic(&mut u_values, TAU);
            Some(zip_uv(&u_values, &v_values))
        }
        Surface::Sphere(sphere) if sphere.radius.abs() > 0.0 => {
            let mut u_values = Vec::with_capacity(points.len());
            let mut v_values = Vec::with_capacity(points.len());
            for point in points {
                let offset = *point - sphere.center;
                let v = (offset.z / sphere.radius).clamp(-1.0, 1.0).asin();
                u_values.push(offset.y.atan2(offset.x));
                v_values.push(v);
            }
            unwrap_periodic(&mut u_values, TAU);
            Some(zip_uv(&u_values, &v_values))
        }
        Surface::Torus(torus) if torus.minor_radius.abs() > 0.0 => {
            let axis = unit(torus.axis)?;
            let x_axis = unit(torus.x_axis)?;
            let y_axis = axis.cross(x_axis);
            let mut u_values = Vec::with_capacity(points.len());
            let mut v_values = Vec::with_capacity(points.len());
            for point in points {
                let offset = *point - torus.center;
                let h = offset.dot(axis);
                let radial = offset - axis * h;
                let u = radial.dot(y_axis).atan2(radial.dot(x_axis));
                let radial_length = radial.length();
                let v = h.atan2(radial_length - torus.major_radius);
                u_values.push(u);
                v_values.push(v);
            }
            unwrap_periodic(&mut u_values, TAU);
            unwrap_periodic(&mut v_values, TAU);
            Some(zip_uv(&u_values, &v_values))
        }
        // 一般 NURBS 面：逐点 Newton 反投影（沿边点列热启动）。
        Surface::Nurbs(_) => project_points_nurbs(surface, points, tolerance),
        _ => None,
    }
}

/// 一般 NURBS 面反投影：粗网格找初值 + 沿边点列热启动的 Gauss-Newton。
///
/// 只依赖 `geom_nurbs` 已有的求值/偏导接口（不在本 crate 里改 NURBS 内核）。
fn project_points_nurbs(
    surface: &Surface,
    points: &[Point3],
    tolerance: f64,
) -> Option<Vec<Point2>> {
    let (u_range, v_range) = geom_nurbs::surface_domain(surface)?;
    if !(u_range[0].is_finite()
        && u_range[1].is_finite()
        && v_range[0].is_finite()
        && v_range[1].is_finite()
        && u_range[1] > u_range[0]
        && v_range[1] > v_range[0])
    {
        return None;
    }
    let tolerance = tolerance.max(1e-12);
    let mut result = Vec::with_capacity(points.len());
    let mut warm_start: Option<Point2> = None;
    for (index, point) in points.iter().enumerate() {
        let guess = match warm_start {
            Some(uv) => uv,
            None => coarse_grid_guess(surface, *point, u_range, v_range),
        };
        let mut uv = newton_project(surface, *point, guess, u_range, v_range);
        if uv.is_none() {
            // 热启动失败时退回粗网格初值重试。
            uv = newton_project(
                surface,
                *point,
                coarse_grid_guess(surface, *point, u_range, v_range),
                u_range,
                v_range,
            );
        }
        let uv = uv?;
        let point_ok = evaluate_surface(surface, uv.x, uv.y)
            .map(|surface_point| surface_point.distance_to(*point) <= tolerance)
            .unwrap_or(false);
        if !point_ok {
            // 端点必须落在曲面上（拓扑顶点在曲面上），内部点容差可放宽 4 倍。
            let relaxed = tolerance * 4.0;
            let ok = evaluate_surface(surface, uv.x, uv.y)
                .map(|surface_point| surface_point.distance_to(*point) <= relaxed)
                .unwrap_or(false);
            if !ok {
                return None;
            }
        }
        warm_start = Some(uv);
        if index + 1 == points.len() {
            // 闭合边（端点同一顶点）时首尾必须一致。
            if let Some(first) = result.first().copied() {
                if points[0].distance_to(*point) <= tolerance.max(1e-9) {
                    result.push(first);
                    continue;
                }
            }
        }
        result.push(uv);
    }
    Some(result)
}

/// 粗网格初值：在参数域 9×9 节点里取离目标最近的点。
fn coarse_grid_guess(
    surface: &Surface,
    point: Point3,
    u_range: [f64; 2],
    v_range: [f64; 2],
) -> Point2 {
    let mut best = Point2::new(
        0.5 * (u_range[0] + u_range[1]),
        0.5 * (v_range[0] + v_range[1]),
    );
    let mut best_distance = f64::INFINITY;
    for i in 0..=8 {
        for j in 0..=8 {
            let u = u_range[0] + (u_range[1] - u_range[0]) * i as f64 / 8.0;
            let v = v_range[0] + (v_range[1] - v_range[0]) * j as f64 / 8.0;
            if let Ok(surface_point) = evaluate_surface(surface, u, v) {
                let distance = surface_point.distance_to(point);
                if distance < best_distance {
                    best_distance = distance;
                    best = Point2::new(u, v);
                }
            }
        }
    }
    best
}

/// Gauss-Newton 反投影（带参数域夹取）。
fn newton_project(
    surface: &Surface,
    point: Point3,
    start: Point2,
    u_range: [f64; 2],
    v_range: [f64; 2],
) -> Option<Point2> {
    let mut uv = Point2::new(
        start.x.clamp(u_range[0], u_range[1]),
        start.y.clamp(v_range[0], v_range[1]),
    );
    let mut best_distance = f64::INFINITY;
    for _ in 0..64 {
        let partials = geom_nurbs::surface_derivatives(surface, uv.x, uv.y).ok()?;
        let residual = partials.point - point;
        let distance = residual.length();
        if distance <= 1e-12 {
            return Some(uv);
        }
        if distance > best_distance * 8.0 {
            break; // 发散，保留当前结果由调用方判据决定
        }
        best_distance = best_distance.min(distance);
        let gradient = Point2::new(residual.dot(partials.du), residual.dot(partials.dv));
        let a = partials.du.dot(partials.du);
        let b = partials.du.dot(partials.dv);
        let c = partials.dv.dot(partials.dv);
        let determinant = a * c - b * b;
        if !determinant.is_finite() || determinant.abs() <= 1e-30 {
            break;
        }
        let step_u = (-gradient.x * c + b * gradient.y) / determinant;
        let step_v = (b * gradient.x - a * gradient.y) / determinant;
        // 限制单步幅度，避免跳出发散。
        let scale_u = (u_range[1] - u_range[0]) * 0.25;
        let scale_v = (v_range[1] - v_range[0]) * 0.25;
        let step_u = step_u.clamp(-scale_u, scale_u);
        let step_v = step_v.clamp(-scale_v, scale_v);
        let next = Point2::new(
            (uv.x + step_u).clamp(u_range[0], u_range[1]),
            (uv.y + step_v).clamp(v_range[0], v_range[1]),
        );
        let moved = distance2(next, uv);
        uv = next;
        if moved <= 1e-14 * (1.0 + uv.x.abs() + uv.y.abs()) {
            break;
        }
    }
    Some(uv)
}

fn zip_uv(u_values: &[f64], v_values: &[f64]) -> Vec<Point2> {
    u_values
        .iter()
        .zip(v_values)
        .map(|(u, v)| Point2::new(*u, *v))
        .collect()
}

fn unit(value: geom_core::Vec3) -> Option<geom_core::Vec3> {
    value.normalized()
}

/// 周期参数序列展开，避免 0/2π 处出现 2π 跳变。
fn unwrap_periodic(values: &mut [f64], period: f64) {
    for index in 1..values.len() {
        let previous = values[index - 1];
        let mut current = values[index];
        while current - previous > 0.5 * period {
            current -= period;
        }
        while previous - current > 0.5 * period {
            current += period;
        }
        values[index] = current;
    }
}

/* ───────────────────────── pcurve 采样 ───────────────────────── */

fn sample_trim_curve(
    curve: &Curve,
    surface: &Surface,
    chord_tolerance: f64,
) -> Result<Vec<Point2>, String> {
    let domain = curve_domain_any(curve).ok_or_else(|| "2D pcurve 无法确定参数域".to_string())?;
    if !(domain[0].is_finite() && domain[1].is_finite()) || domain[0] >= domain[1] {
        return Err(format!(
            "2D pcurve 参数域非法：[{}, {}]",
            domain[0], domain[1]
        ));
    }
    let uv0 = curve_point_2d(curve, domain[0])?;
    let uv1 = curve_point_2d(curve, domain[1])?;
    let p0 = evaluate_surface(surface, uv0.x, uv0.y)
        .map_err(|error| format!("trim 起点曲面求值失败：{error}"))?;
    let p1 = evaluate_surface(surface, uv1.x, uv1.y)
        .map_err(|error| format!("trim 终点曲面求值失败：{error}"))?;
    let tolerance = chord_tolerance.max(1e-12);
    let mut points = vec![uv0];
    sample_segment(
        curve,
        surface,
        domain[0],
        p0,
        domain[1],
        uv1,
        p1,
        tolerance,
        0,
        &mut points,
    )?;
    Ok(points)
}

#[allow(clippy::too_many_arguments)]
fn sample_segment(
    curve: &Curve,
    surface: &Surface,
    start: f64,
    point_start: Point3,
    end: f64,
    uv_end: Point2,
    point_end: Point3,
    tolerance: f64,
    depth: usize,
    points: &mut Vec<Point2>,
) -> Result<(), String> {
    let middle = 0.5 * (start + end);
    let uv_middle = curve_point_2d(curve, middle)?;
    let point_middle = evaluate_surface(surface, uv_middle.x, uv_middle.y)
        .map_err(|error| format!("trim 中点曲面求值失败：{error}"))?;
    let chord_middle = point_start.lerp(point_end, 0.5);
    let deviation = point_middle.distance_to(chord_middle);
    if deviation <= tolerance || depth >= 20 || points.len() >= 1_000_000 {
        points.push(uv_end);
        return Ok(());
    }
    sample_segment(
        curve,
        surface,
        start,
        point_start,
        middle,
        uv_middle,
        point_middle,
        tolerance,
        depth + 1,
        points,
    )?;
    sample_segment(
        curve,
        surface,
        middle,
        point_middle,
        end,
        uv_end,
        point_end,
        tolerance,
        depth + 1,
        points,
    )?;
    Ok(())
}

fn curve_domain_any(curve: &Curve) -> Option<[f64; 2]> {
    match curve {
        Curve::Line(_) => Some([0.0, 1.0]),
        Curve::Arc(arc) => Some([arc.start_angle, arc.end_angle]),
        Curve::Ellipse(ellipse) => Some([ellipse.start_angle, ellipse.end_angle]),
        Curve::Polyline(_) => Some([0.0, 1.0]),
        Curve::PolyCurve(polycurve) => polycurve.domain(),
        Curve::Nurbs(nurbs) => geom_nurbs::curve_domain(nurbs).ok(),
    }
}

fn curve_point_2d(curve: &Curve, parameter: f64) -> Result<Point2, String> {
    match curve {
        Curve::Line(line) => {
            let t = parameter.clamp(0.0, 1.0);
            let point = line.start.lerp(line.end, t);
            Ok(Point2::new(point.x, point.y))
        }
        Curve::Arc(arc) => {
            let point = arc.point_at(parameter);
            Ok(Point2::new(point.x, point.y))
        }
        Curve::Polyline(polyline) => {
            if polyline.points.is_empty() {
                return Err("折线没有点".to_string());
            }
            if polyline.points.len() == 1 {
                return Ok(Point2::new(polyline.points[0].x, polyline.points[0].y));
            }
            let segments = polyline.points.len() - 1;
            let scaled = parameter.clamp(0.0, 1.0) * segments as f64;
            let index = (scaled.floor() as usize).min(segments - 1);
            let local = scaled - index as f64;
            let point = polyline.points[index].lerp(polyline.points[index + 1], local);
            Ok(Point2::new(point.x, point.y))
        }
        Curve::Ellipse(_) | Curve::PolyCurve(_) => {
            let point = geom_nurbs::evaluate_any(curve, parameter)
                .map_err(|error| format!("2D pcurve 求值失败：{error}"))?;
            Ok(Point2::new(point.x, point.y))
        }
        Curve::Nurbs(nurbs) => {
            let point = geom_nurbs::evaluate(nurbs, parameter)
                .map_err(|error| format!("2D pcurve 求值失败：{error}"))?;
            Ok(Point2::new(point.x, point.y))
        }
    }
}

fn curve_point_3d(curve: &Curve, parameter: f64) -> Result<Point3, String> {
    match curve {
        Curve::Line(line) => {
            let t = parameter.clamp(0.0, 1.0);
            Ok(line.start.lerp(line.end, t))
        }
        Curve::Arc(arc) => Ok(arc.point_at(parameter)),
        Curve::Polyline(polyline) => {
            if polyline.points.is_empty() {
                return Err("折线没有点".to_string());
            }
            if polyline.points.len() == 1 {
                return Ok(polyline.points[0]);
            }
            let segments = polyline.points.len() - 1;
            let scaled = parameter.clamp(0.0, 1.0) * segments as f64;
            let index = (scaled.floor() as usize).min(segments - 1);
            let local = scaled - index as f64;
            Ok(polyline.points[index].lerp(polyline.points[index + 1], local))
        }
        Curve::Ellipse(_) | Curve::PolyCurve(_) => geom_nurbs::evaluate_any(curve, parameter)
            .map_err(|error| format!("3D 边曲线求值失败：{error}")),
        Curve::Nurbs(nurbs) => geom_nurbs::evaluate(nurbs, parameter)
            .map_err(|error| format!("3D 边曲线求值失败：{error}")),
    }
}

/* ───────────────────────── 环工具 ───────────────────────── */

/// 删除环内的重复点（loop 闭合/退化 pcurve 产生的同一点）。
///
/// **不做** 3D 共线删除：规范采样点由拓扑边全局共享，而“共线”是环内局部
/// 判定——一条拓扑边端点两侧若接另一条共线边，三张面看到的邻点不同，会
/// 出现“一侧删、一侧留”的 T 型接缝（#12/#15）。规范采样点只在
/// [`build_edge_samples`] 里按边统一简化，环内不再二次删除。
/// 没有规范 3D 的旧行（faces-only）仍按 2D 共线压缩，保持 M2-A 行为。
fn simplify_loop(points: &mut Vec<Point2>, boundary: &mut Vec<Option<Point3>>, scale: f64) {
    if points.len() <= 3 {
        return;
    }
    let parameter_scale = points
        .iter()
        .map(|point| point.x.abs().max(point.y.abs()))
        .fold(1.0_f64, f64::max);
    let tolerance_2d = 1e-10 * parameter_scale;
    let tolerance_3d = 1e-9 * scale.max(1.0);
    let canonical = boundary.iter().any(Option::is_some);
    let mut changed = true;
    while changed && points.len() > 3 {
        changed = false;
        let mut index = 0;
        while points.len() > 3 && index < points.len() {
            let count = points.len();
            let previous = (index + count - 1) % count;
            let current = index;
            let next = (index + 1) % count;
            let duplicate = distance2(points[previous], points[current]) <= 1e-15;
            let remove = if canonical {
                // 有规范 3D：只删“同一个 3D 点”的重复（容差取焊接量级），
                // 绝不按共线删——那会打破共享边的两侧对称性。
                match (boundary[previous], boundary[current]) {
                    (Some(a), Some(b)) => duplicate || a.distance_to(b) <= tolerance_3d,
                    _ => duplicate,
                }
            } else {
                let collinear = {
                    let direction = sub(points[next], points[previous]);
                    let length = (direction.x * direction.x + direction.y * direction.y).sqrt();
                    if length <= 1e-15 {
                        true
                    } else {
                        (cross2(sub(points[current], points[previous]), direction) / length).abs()
                            <= tolerance_2d
                    }
                };
                duplicate || collinear
            };
            if remove {
                points.remove(current);
                boundary.remove(current);
                changed = true;
            } else {
                index += 1;
            }
        }
    }
}

fn push_boundary_unique(
    points: &mut Vec<Point2>,
    boundary: &mut Vec<Option<Point3>>,
    point: Point2,
    point_3d: Option<Point3>,
    tolerance_3d: f64,
) {
    // 3D 相同即视为同一点（即使参数域端点差一个顶点容差）。
    if let (Some(last), Some(current)) = (boundary.last().copied().flatten(), point_3d) {
        if last.distance_to(current) <= tolerance_3d {
            return;
        }
    }
    if points
        .last()
        .map_or(true, |last| distance2(*last, point) > 1e-9)
    {
        points.push(point);
        boundary.push(point_3d);
    } else if boundary.last().is_some_and(Option::is_none) && point_3d.is_some() {
        // 同一参数位置：升级为规范 3D。
        if let Some(last) = boundary.last_mut() {
            *last = point_3d;
        }
    }
}

fn distance2(a: Point2, b: Point2) -> f64 {
    let dx = a.x - b.x;
    let dy = a.y - b.y;
    (dx * dx + dy * dy).sqrt()
}

/// 有符号面积（逆时针为正）。
pub(crate) fn signed_area(points: &[Point2]) -> f64 {
    let mut area = 0.0;
    for index in 0..points.len() {
        let current = points[index];
        let next = points[(index + 1) % points.len()];
        area += current.x * next.y - next.x * current.y;
    }
    0.5 * area
}

/// 射线法点在多边形内（边界行为不保证，用于孔洞包含检查）。
pub(crate) fn point_in_polygon(point: Point2, polygon: &[Point2]) -> bool {
    let mut inside = false;
    let count = polygon.len();
    for index in 0..count {
        let a = polygon[index];
        let b = polygon[(index + 1) % count];
        if (a.y > point.y) != (b.y > point.y) {
            let x = a.x + (point.y - a.y) / (b.y - a.y) * (b.x - a.x);
            if point.x < x {
                inside = !inside;
            }
        }
    }
    inside
}

/* ───────────────────────── 孔洞桥接 + 耳切 ───────────────────────── */

fn bridge_hole(
    polygon: &mut Vec<Point2>,
    boundary: &mut Vec<Option<Point3>>,
    hole: &[Point2],
    hole_boundary: &[Option<Point3>],
) {
    // 选孔洞最右点作为桥接起点。
    let mut hole_index = 0;
    for (index, point) in hole.iter().enumerate() {
        if point.x > hole[hole_index].x
            || (point.x == hole[hole_index].x && point.y > hole[hole_index].y)
        {
            hole_index = index;
        }
    }
    let anchor = hole[hole_index];
    let mut order: Vec<usize> = (0..polygon.len()).collect();
    order.sort_by(|left, right| {
        distance2(polygon[*left], anchor)
            .partial_cmp(&distance2(polygon[*right], anchor))
            .unwrap_or(Ordering::Equal)
    });
    let mut chosen = order.first().copied().unwrap_or(0);
    for candidate in order {
        if bridge_visible(polygon, candidate, anchor, hole, hole_index) {
            chosen = candidate;
            break;
        }
    }
    let mut merged = Vec::with_capacity(polygon.len() + hole.len() + 2);
    let mut merged_boundary = Vec::with_capacity(polygon.len() + hole.len() + 2);
    merged.extend_from_slice(&polygon[..=chosen]);
    merged_boundary.extend_from_slice(&boundary[..=chosen]);
    merged.extend_from_slice(&hole[hole_index..]);
    merged_boundary.extend_from_slice(&hole_boundary[hole_index..]);
    merged.extend_from_slice(&hole[..=hole_index]);
    merged_boundary.extend_from_slice(&hole_boundary[..=hole_index]);
    merged.push(polygon[chosen]);
    merged_boundary.push(boundary[chosen]);
    merged.extend_from_slice(&polygon[chosen + 1..]);
    merged_boundary.extend_from_slice(&boundary[chosen + 1..]);
    *polygon = merged;
    *boundary = merged_boundary;
}

fn bridge_visible(
    polygon: &[Point2],
    outer_index: usize,
    anchor: Point2,
    hole: &[Point2],
    hole_index: usize,
) -> bool {
    let target = polygon[outer_index];
    // 桥线不能穿过 outer 的边（排除与 target 相邻的两条边）。
    let count = polygon.len();
    for index in 0..count {
        let next = (index + 1) % count;
        if index == outer_index || next == outer_index {
            continue;
        }
        if segments_properly_intersect(anchor, target, polygon[index], polygon[next]) {
            return false;
        }
    }
    // 也不能穿过孔洞自身的边（排除与 anchor 相邻的两条边）。
    let hole_count = hole.len();
    for index in 0..hole_count {
        let next = (index + 1) % hole_count;
        if index == hole_index || next == hole_index {
            continue;
        }
        if segments_properly_intersect(anchor, target, hole[index], hole[next]) {
            return false;
        }
    }
    true
}

fn segments_properly_intersect(a: Point2, b: Point2, c: Point2, d: Point2) -> bool {
    let d1 = cross2(sub(c, a), sub(b, a));
    let d2 = cross2(sub(d, a), sub(b, a));
    let d3 = cross2(sub(a, c), sub(d, c));
    let d4 = cross2(sub(b, c), sub(d, c));
    (d1 * d2 < 0.0) && (d3 * d4 < 0.0)
}

fn cross2(a: Point2, b: Point2) -> f64 {
    a.x * b.y - a.y * b.x
}

fn sub(a: Point2, b: Point2) -> Point2 {
    Point2::new(a.x - b.x, a.y - b.y)
}

fn ear_clip(points: &[Point2]) -> Result<(Vec<Point2>, Vec<[usize; 3]>), String> {
    if points.len() < 3 {
        return Err(format!("多边形只有 {} 个点", points.len()));
    }
    let scale = points
        .iter()
        .map(|point| point.x.abs().max(point.y.abs()))
        .fold(1.0_f64, f64::max);
    let epsilon = 1e-13 * scale * scale;
    // 参数域共线点先压缩成“链”，在简化多边形上做耳切，再把链作为扇形插回。
    // 这样参数域直线（例如侧面的直 pcurve）上的 3D 曲线采样点不会被耳切
    // 静默丢掉，两侧边界仍然逐点一致。
    let (reduced, chains) = compact_collinear(points, 1e-9 * scale);
    if reduced.len() < 3 {
        return Err(format!("共线点压缩后只剩 {} 个点", reduced.len()));
    }
    if reduced.len() == points.len() {
        return ear_clip_simple(points, epsilon);
    }
    let reduced_points: Vec<Point2> = reduced.iter().map(|index| points[*index]).collect();
    let (_, local_triangles) = ear_clip_simple(&reduced_points, epsilon)?;
    // 展开链时需要为“展开多边形”补一个内部扇心顶点；返回的顶点表因此可能比
    // 输入长（扇心没有规范 3D，调用方补 None）。
    let mut vertices = points.to_vec();
    let mut triangles = Vec::with_capacity(local_triangles.len() + chains.len());
    for triangle in local_triangles {
        emit_with_chains(
            [
                reduced[triangle[0]],
                reduced[triangle[1]],
                reduced[triangle[2]],
            ],
            &chains,
            &mut vertices,
            &mut triangles,
        );
    }
    Ok((vertices, triangles))
}

/// 闭合边 trim 的规则网格计划（参数域矩形 + 两条 3D 重合的接缝边）。
///
/// #13/#8 的管面：outer 环由 4 条 trim 组成——接缝边的正反两遍 + 两条端部
/// 闭合圆边。参数域是矩形，但接缝两行在 3D 里是同一条曲线。耳切会在矩形上
/// 生成跨越半个环面的长对角线弦，自适应细分收敛慢、面积系统性偏大；这里直接
/// 建规则网格：接缝两行共用同一批规范 3D 点（焊接后成对），两条端部圆边沿用
/// 拓扑边规范采样（与端盖/相邻管逐点相同），内部点按曲面求值。
fn extract_seam_face(
    brep: &Brep,
    face_index: usize,
    surface: &Surface,
    edge_samples: &[Option<EdgeSamples>],
    scale: f64,
    chord_tolerance: f64,
) -> Option<ParamFace> {
    let face = brep.faces.get(face_index)?;
    let loop_ = brep.loops.get(*face.loops.first()?)?;
    let trims: Vec<usize> = loop_.trims.clone();
    if trims.len() != 4 {
        return None;
    }
    let mut repairs: Vec<String> = Vec::new();
    let mut sampled: Vec<(Vec<Point2>, Vec<Point3>)> = Vec::with_capacity(4);
    for (position, trim_index) in trims.iter().enumerate() {
        let trim = brep.trims.get(*trim_index)?;
        let edge = trim.edge?;
        let samples = edge_samples.get(edge)?.as_ref()?;
        let (uvs, points, repair) =
            sample_trim_from_edge(brep, surface, *trim_index, samples, scale, chord_tolerance)
                .ok()?;
        if let Some(reason) = repair {
            repairs.push(format!(
                "face[{face_index}] loop[0] trim[{position}]：{reason}"
            ));
        }
        if uvs.len() < 2 || points.len() != uvs.len() {
            return None;
        }
        sampled.push((uvs, points));
    }
    let tolerance = 1e-7 * scale.max(1.0);
    // 接缝 trim（0/2）沿 u 展开：0 号正向、2 号反向，统一成 u 递增。
    let (mut seam_u, mut seam_forward) = sampled[0].clone();
    if seam_u.first()?.x > seam_u.last()?.x {
        seam_u.reverse();
        seam_forward.reverse();
    }
    let (mut seam_back, mut seam_backward) = sampled[2].clone();
    if seam_back.first()?.x > seam_back.last()?.x {
        seam_back.reverse();
        seam_backward.reverse();
    }
    // 端部圆 trim（1/3）沿 v 展开：统一成 v 递增。
    let (mut circle_right, mut right_points) = sampled[1].clone();
    if circle_right.first()?.y > circle_right.last()?.y {
        circle_right.reverse();
        right_points.reverse();
    }
    let (mut circle_left, mut left_points) = sampled[3].clone();
    if circle_left.first()?.y > circle_left.last()?.y {
        circle_left.reverse();
        left_points.reverse();
    }
    // 2D 必须是矩形：接缝两行 v 相同、端部圆两列 u 相同。
    let vmin = circle_left.first()?.y;
    let vmax = circle_left.last()?.y;
    let umin = seam_u.first()?.x;
    let umax = seam_u.last()?.x;
    if !(vmax > vmin && umax > umin) {
        return None;
    }
    for point in &seam_u {
        if (point.y - vmin).abs() > tolerance {
            return None;
        }
    }
    for point in &seam_back {
        if (point.y - vmax).abs() > tolerance {
            return None;
        }
    }
    for point in &circle_right {
        if (point.x - umax).abs() > tolerance {
            return None;
        }
    }
    for point in &circle_left {
        if (point.x - umin).abs() > tolerance {
            return None;
        }
    }
    // 接缝正反两遍必须落在同一批 u 上（同一拓扑边的规范采样）。
    if seam_u.len() != seam_back.len() {
        return None;
    }
    for index in 0..seam_u.len() {
        if (seam_u[index].x - seam_back[index].x).abs() > tolerance {
            return None;
        }
        if seam_forward[index].distance_to(seam_backward[index]) > 1e-6 {
            return None;
        }
    }
    // 两条端部圆边的参数化必须一致，才能共用同一组网格行。
    if circle_left.len() != circle_right.len() {
        return None;
    }
    let mut v_values: Vec<f64> = Vec::with_capacity(circle_right.len());
    for index in 0..circle_right.len() {
        if (circle_right[index].y - circle_left[index].y).abs() > tolerance {
            return None;
        }
        v_values.push(circle_right[index].y);
    }
    let mut u_values: Vec<f64> = seam_u.iter().map(|point| point.x).collect();
    for index in 1..u_values.len() {
        if u_values[index] <= u_values[index - 1] {
            return None;
        }
    }
    // 接缝两行是同一张面的内部接缝（不与其它面共享），可以按索引抽稀，减少
    // 网格行数；抽稀只影响沿管长方向的弦高，端部圆列（与端盖共享）保持不变。
    const MAX_SEAM_ROWS: usize = 32;
    if u_values.len() > MAX_SEAM_ROWS {
        let step = u_values.len().div_ceil(MAX_SEAM_ROWS);
        let mut sampled_u = Vec::with_capacity(MAX_SEAM_ROWS + 1);
        let mut index = 0;
        while index + step < u_values.len() {
            sampled_u.push(u_values[index]);
            index += step;
        }
        sampled_u.push(*u_values.last().expect("非空"));
        // 抽稀后重新对齐两行接缝的 3D 点（两行来自同一条边的正反采样）。
        let mut forward = Vec::with_capacity(sampled_u.len());
        let mut backward = Vec::with_capacity(sampled_u.len());
        let mut cursor = 0usize;
        for target in &sampled_u {
            while cursor < u_values.len() && u_values[cursor] < *target - tolerance {
                cursor += 1;
            }
            if cursor >= u_values.len() {
                return None;
            }
            forward.push(seam_forward[cursor]);
            backward.push(seam_backward[cursor]);
        }
        u_values = sampled_u;
        seam_forward = forward;
        seam_backward = backward;
    }
    for index in 1..v_values.len() {
        if v_values[index] <= v_values[index - 1] {
            return None;
        }
    }
    // 行/列两端的 3D 必须落在同一个拓扑顶点上。
    let corner_tolerance = 1e-6 * scale.max(1.0);
    if seam_forward[0].distance_to(left_points[0]) > corner_tolerance
        || seam_forward[seam_forward.len() - 1].distance_to(right_points[0]) > corner_tolerance
    {
        return None;
    }
    let nu = u_values.len() - 1;
    let nv = v_values.len() - 1;
    let width = nv + 1;
    let mut vertices = Vec::with_capacity((nu + 1) * width);
    let mut boundary_3d = Vec::with_capacity((nu + 1) * width);
    for i in 0..=nu {
        for j in 0..=nv {
            let u = u_values[i];
            let v = v_values[j];
            vertices.push(Point2::new(u, v));
            let point_3d = if j == 0 {
                Some(seam_forward[i])
            } else if j == nv {
                Some(seam_backward[i])
            } else if i == 0 {
                Some(left_points[j])
            } else if i == nu {
                Some(right_points[j])
            } else {
                evaluate_surface(surface, u, v).ok()
            };
            point_3d?;
            boundary_3d.push(point_3d);
        }
    }
    let index = |i: usize, j: usize| i * width + j;
    let mut triangles = Vec::with_capacity(2 * nu * nv);
    for i in 0..nu {
        for j in 0..nv {
            let a = index(i, j);
            let b = index(i + 1, j);
            let c = index(i + 1, j + 1);
            let d = index(i, j + 1);
            triangles.push([a, b, c]);
            triangles.push([a, c, d]);
        }
    }
    let mut boundary_segments = HashSet::with_capacity(2 * (nu + nv));
    for i in 0..nu {
        for j in [0, nv] {
            let a = index(i, j);
            let b = index(i + 1, j);
            boundary_segments.insert((a.min(b), a.max(b)));
        }
    }
    for j in 0..nv {
        for i in [0, nu] {
            let a = index(i, j);
            let b = index(i, j + 1);
            boundary_segments.insert((a.min(b), a.max(b)));
        }
    }
    let base_max_edge = triangles
        .iter()
        .map(|triangle| {
            distance2(vertices[triangle[0]], vertices[triangle[1]])
                .max(distance2(vertices[triangle[1]], vertices[triangle[2]]))
                .max(distance2(vertices[triangle[2]], vertices[triangle[0]]))
        })
        .fold(0.0_f64, f64::max);
    Some(ParamFace {
        surface: surface.clone(),
        reversed: face.reversed,
        vertices,
        triangles,
        boundary_3d,
        boundary_segments,
        boundary_locked: true,
        base_max_edge,
        repairs,
    })
}

/// 把参数域上共线的连续点压缩成链：返回保留点下标和“保留点对 → 链内点”。
fn compact_collinear(points: &[Point2], distance_tolerance: f64) -> CompactedLoop {
    let count = points.len();
    let mut keep = vec![true; count];
    for index in 0..count {
        let previous = points[(index + count - 1) % count];
        let current = points[index];
        let next = points[(index + 1) % count];
        let direction = sub(next, previous);
        let length = (direction.x * direction.x + direction.y * direction.y).sqrt();
        if length <= 1e-15 {
            keep[index] = false;
            continue;
        }
        let distance = cross2(sub(current, previous), direction).abs() / length;
        let between = dot2(sub(current, previous), sub(current, next)) <= 0.0;
        if distance <= distance_tolerance && between {
            keep[index] = false;
        }
    }
    let kept: Vec<usize> = (0..count).filter(|index| keep[*index]).collect();
    if kept.len() < 3 {
        return ((0..count).collect(), HashMap::new());
    }
    let mut chains = HashMap::new();
    for position in 0..kept.len() {
        let start = kept[position];
        let end = kept[(position + 1) % kept.len()];
        let mut chain = Vec::new();
        let mut index = (start + 1) % count;
        while index != end {
            chain.push(index);
            index = (index + 1) % count;
        }
        if !chain.is_empty() {
            chains.insert((start, end), chain);
        }
    }
    (kept, chains)
}

/// 把耳切三角形中被压缩的共线链全部展开后再扇形三角化，链上边界点全部保留。
///
/// 旧实现只展开“命中的第一条链”就返回。闭合圆边（circle seam）的参数域
/// 矩形四条边都是共线链、压缩后只剩四个角，于是每个耳切三角形有两条边是链，
/// 第二条链（整整一个圆）被静默丢弃——闭合边接缝无法与邻面配对，还会让
/// 两个耳切三角形在环面上反向卷绕（#8/#13 的过覆盖与边界边来源）。
///
/// 这里按三角形走向把三条边上的链依次插入，得到“展开多边形”。链点按定义
/// 与简化边共线（`compact_collinear` 的距离容差 1e-9·scale），展开多边形与
/// 简化三角形区域一致。扇心取简化三角形的重心：重心严格在三角形内部，
/// 任何“扇心 + 链上相邻两点”的三角形参数域面积都 > 0。不能用某个角点做
/// 扇心——角点落在相邻两条链的直线上，会生成参数域零面积、3D 却有面积的
/// 退化三角形（端盖圆盘扇形），既丢边界又让自适应细分无法收敛。
fn emit_with_chains(
    triangle: [usize; 3],
    chains: &HashMap<(usize, usize), Vec<usize>>,
    vertices: &mut Vec<Point2>,
    out: &mut Vec<[usize; 3]>,
) {
    // 按三角形的三条边收集“带方向的链点”。
    let mut edge_chains: [Option<Vec<usize>>; 3] = [None, None, None];
    for corner in 0..3 {
        let start = triangle[corner];
        let end = triangle[(corner + 1) % 3];
        if let Some(chain) = chains.get(&(start, end)) {
            edge_chains[corner] = Some(chain.clone());
        } else if let Some(chain) = chains.get(&(end, start)) {
            edge_chains[corner] = Some(chain.iter().rev().copied().collect());
        }
    }
    let chain_count = edge_chains.iter().filter(|chain| chain.is_some()).count();
    if chain_count == 0 {
        out.push(triangle);
        return;
    }
    if chain_count == 1 {
        // 只有一条边是共线链：沿用“从对角顶点扇形展开”的经典做法，三角形
        // 都是非退化且贴近曲面；这类面（普通矩形环）的面积精度最好。
        let corner = edge_chains
            .iter()
            .position(|chain| chain.is_some())
            .expect("已确认恰有一条链");
        let start = triangle[corner];
        let end = triangle[(corner + 1) % 3];
        let opposite = triangle[(corner + 2) % 3];
        let chain = edge_chains[corner].as_ref().expect("已确认有链");
        let mut previous = start;
        for point in chain {
            out.push([previous, *point, opposite]);
            previous = *point;
        }
        out.push([previous, end, opposite]);
        return;
    }
    // 多条边是链（矩形环压缩后每个耳切三角形两条边都是链）：从内部扇心展开。
    let mut polygon: Vec<usize> = Vec::new();
    for corner in 0..3 {
        polygon.push(triangle[corner]);
        if let Some(chain) = &edge_chains[corner] {
            polygon.extend(chain.iter().copied());
        }
    }
    let center = vertices.len();
    vertices.push(Point2::new(
        (vertices[triangle[0]].x + vertices[triangle[1]].x + vertices[triangle[2]].x) / 3.0,
        (vertices[triangle[0]].y + vertices[triangle[1]].y + vertices[triangle[2]].y) / 3.0,
    ));
    for index in 0..polygon.len() {
        out.push([center, polygon[index], polygon[(index + 1) % polygon.len()]]);
    }
}

fn dot2(a: Point2, b: Point2) -> f64 {
    a.x * b.x + a.y * b.y
}

fn ear_clip_simple(
    points: &[Point2],
    epsilon: f64,
) -> Result<(Vec<Point2>, Vec<[usize; 3]>), String> {
    if points.len() < 3 {
        return Err(format!("多边形只有 {} 个点", points.len()));
    }
    let mut remaining: Vec<usize> = (0..points.len()).collect();
    let mut triangles = Vec::with_capacity(points.len().saturating_sub(2));
    let mut guard = 0usize;
    let guard_limit = points.len() * points.len() * 4 + 64;
    while remaining.len() > 3 {
        guard += 1;
        if guard > guard_limit {
            return Err("耳切迭代次数超限".to_string());
        }
        let count = remaining.len();
        let mut clipped = false;
        for position in 0..count {
            let previous = remaining[(position + count - 1) % count];
            let current = remaining[position];
            let next = remaining[(position + 1) % count];
            let cross = cross2(
                sub(points[current], points[previous]),
                sub(points[next], points[current]),
            );
            if cross <= epsilon {
                continue;
            }
            let mut contains = false;
            for candidate in &remaining {
                if *candidate == previous || *candidate == current || *candidate == next {
                    continue;
                }
                if point_in_triangle(
                    points[*candidate],
                    points[previous],
                    points[current],
                    points[next],
                    epsilon,
                ) {
                    contains = true;
                    break;
                }
            }
            if contains {
                continue;
            }
            triangles.push([previous, current, next]);
            remaining.remove(position);
            clipped = true;
            break;
        }
        if clipped {
            continue;
        }
        // 没有耳朵：删掉共线/重复点后重试。
        let mut removed = false;
        for position in 0..count {
            let previous = remaining[(position + count - 1) % count];
            let current = remaining[position];
            let next = remaining[(position + 1) % count];
            let cross = cross2(
                sub(points[current], points[previous]),
                sub(points[next], points[current]),
            );
            if cross.abs() <= epsilon || distance2(points[current], points[next]) <= 1e-12 {
                remaining.remove(position);
                removed = true;
                break;
            }
        }
        if !removed {
            return Err(format!("耳切在剩余 {} 个点时卡住", remaining.len()));
        }
    }
    if remaining.len() == 3 {
        let triangle = [remaining[0], remaining[1], remaining[2]];
        let area = cross2(
            sub(points[triangle[1]], points[triangle[0]]),
            sub(points[triangle[2]], points[triangle[0]]),
        );
        if area.abs() > epsilon {
            triangles.push(triangle);
        }
    }
    // 统一成逆时针。
    for triangle in &mut triangles {
        let area = cross2(
            sub(points[triangle[1]], points[triangle[0]]),
            sub(points[triangle[2]], points[triangle[0]]),
        );
        if area < 0.0 {
            triangle.swap(1, 2);
        }
    }
    Ok((points.to_vec(), triangles))
}

fn point_in_triangle(point: Point2, a: Point2, b: Point2, c: Point2, epsilon: f64) -> bool {
    let d1 = cross2(sub(b, a), sub(point, a));
    let d2 = cross2(sub(c, b), sub(point, b));
    let d3 = cross2(sub(a, c), sub(point, c));
    d1 > epsilon && d2 > epsilon && d3 > epsilon
}

#[cfg(test)]
mod tests;
