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

use std::borrow::Cow;
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};

use geom_core::curve::{Curve, PolylineCurve};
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
    /// 面自身的反向标志（原始 `Face.reversed`；已并入 `orientation`，保留供
    /// 定向断言/调试读取）。
    #[allow(dead_code)]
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
    /// 面外法向相对曲面参数法向 `S_u × S_v` 的符号（`+1`/`-1`）。
    ///
    /// 由 UV 环方向 × `Face.reversed` 得到，与 geom-ops 的
    /// `face_orientation_sign` 同口径。不能用“曲面法向 = 外法向”代替：construct
    /// 的端盖/周期面允许曲面法向指向实体内部，靠环方向定号。
    pub orientation: f64,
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
            // 折线边直接在**折点**采样：折线参数按线段数均分，拐点参数不一定
            // 是 1/2 的整数幂；用自适应二分会在拐点两侧堆出大量 dyadic 点、却
            // 永远不落在拐点上，把折痕推进某个网格单元内部（法向跳变无法靠细分
            // 消除，会一路顶到 MAX_LEVEL）。控制点就是折线的精确规范采样。
            if let Curve::Polyline(polyline) = curve {
                if domain == [0.0, 1.0] {
                    let points = polyline.effective_points();
                    if points.len() < 2 {
                        return None;
                    }
                    let segments = points.len() - 1;
                    let mut points = points;
                    points[0] = start;
                    if let Some(last) = points.last_mut() {
                        *last = end;
                    }
                    let params = (0..=segments)
                        .map(|index| t0 + (t1 - t0) * index as f64 / segments as f64)
                        .collect();
                    return Some(EdgeSamples { points, params });
                }
            }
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

/// 识别“接缝四边形”并返回重排后的 trim 下标 `[接缝 a, 横向 a, 接缝 b, 横向 b]`。
///
/// 条件：单 outer 环 + 恰好 4 条 trim，且存在一对**对边共用同一个拓扑边**
/// （同一 3D 曲线在参数域里正反两遍）。这是 construct / 3dm 表达周期曲面的
/// 标准方式：参数域在该方向首末重合，几何上是一条接缝。
///
/// 两个方向都闭合（闭合轮廓整周 revolve）时两对边各自共用一条边，这里取
/// `(0, 2)` 这一对；另一对作为横向边界，若其采样在 3D 退化（轮廓贴轴的端面
/// 圆），[`extract_seam_face`] 会按曲率补中间采样。
fn seam_quad(brep: &Brep, face: &geom_core::Face) -> Option<[usize; 4]> {
    if face.loops.len() != 1 {
        return None;
    }
    let loop_ = brep.loops.get(*face.loops.first()?)?;
    if loop_.kind != LoopKind::Outer || loop_.trims.len() != 4 {
        return None;
    }
    let edges: Vec<Option<usize>> = loop_
        .trims
        .iter()
        .map(|trim| brep.trims.get(*trim).and_then(|trim| trim.edge))
        .collect();
    for (a, b, c, d) in [(0usize, 2usize, 1usize, 3usize), (1, 3, 0, 2)] {
        if edges[a].is_some() && edges[a] == edges[b] {
            return Some([
                loop_.trims[a],
                loop_.trims[c],
                loop_.trims[b],
                loop_.trims[d],
            ]);
        }
    }
    None
}

/// 非周期“四边面”拓扑：单 outer 环 + 4 条 trim + 四条**不同**的拓扑边。
///
/// 开放轮廓 extrude（半圆弧等）的侧面就是这种结构：参数域仍是矩形，但两条
/// 轮廓边不是同一条接缝（没有共用边），所以 [`seam_quad`] 认不出来，旧代码
/// 退回耳切。耳切会在矩形上生成跨越整条弧长的长对角线，开放半圆弧
/// `extrude_surface` 的三角化面积因此系统性偏大（K5 修复前 +5.2%）。
///
/// 返回 loop 顺序的 4 个 trim 下标；对边共享同一条边的周期接缝交给
/// [`seam_quad`]，这里显式拒绝。
fn open_quad(brep: &Brep, face: &geom_core::Face) -> Option<[usize; 4]> {
    if face.loops.len() != 1 {
        return None;
    }
    let loop_ = brep.loops.get(*face.loops.first()?)?;
    if loop_.kind != LoopKind::Outer || loop_.trims.len() != 4 {
        return None;
    }
    let edges: Vec<Option<usize>> = loop_
        .trims
        .iter()
        .map(|trim| brep.trims.get(*trim).and_then(|trim| trim.edge))
        .collect();
    let edges: Vec<usize> = edges.into_iter().collect::<Option<Vec<_>>>()?;
    // 任一对边共享同一条拓扑边都是周期接缝（含两个方向都闭的情况），
    // 不属于本路径；未共享才说明这是普通的开放四边面。
    if edges[0] == edges[2] || edges[1] == edges[3] {
        return None;
    }
    Some([
        loop_.trims[0],
        loop_.trims[1],
        loop_.trims[2],
        loop_.trims[3],
    ])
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

    // 周期/闭合方向接缝模式：单 outer 环、4 条 trim，其中**一对对边是同一个
    // 拓扑边**（同一 3D 曲线正反两遍），另一对对边是这个矩形参数域的横向边界。
    // 参数域矩形在该方向首末重合（圆柱面 u=0/2π、闭合轮廓 extrude 的 v=0/v1、
    // 闭合轮廓 revolve 的 u 与 v），耳切会生成跨越整周的长对角线弦，面积与
    // 细分都会失控；这里直接按拓扑建规则网格，绕过耳切。
    //
    // tolerate 两个方向都闭合（闭合轮廓整周 revolve：两对对边各自共用一条边）
    // 与“接缝方向退化成一个点”（轮廓贴轴的圆柱/圆锥端面圆）两种情况。
    if let Some(quad) = seam_quad(brep, face) {
        if let Some(plan) = extract_seam_face(
            brep,
            face_index,
            &surface,
            edge_samples,
            scale,
            chord_tolerance,
            quad,
        ) {
            return Ok(plan);
        }
    }
    // 非周期四边面（开放轮廓 extrude / 放样侧面）：四条 trim 是不同拓扑边，
    // 参数域仍然是矩形。耳切会生成横跨整条弧长的对角线，弦高不随局部细分
    // 正常收敛、面积系统性偏大；这里按四条边界轨迹直接建规则网格，边界逐点
    // 用规范 3D 采样，内部按曲面求值。条件不成立（斜边、对边采样不匹配）时
    // 返回 None，保持原有耳切行为。
    if let Some(plan) = extract_quad_face(
        brep,
        face_index,
        &surface,
        edge_samples,
        scale,
        chord_tolerance,
    ) {
        return Ok(plan);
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
    let mut outer_sign = 0.0_f64;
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
                outer_sign = area.signum();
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

    // 环方向优先由原始 pcurve 求（采样环在闭合单 trim 时会被方向校正拉平，
    // 端盖两侧会得到同一符号）；失败才用采样多边形面积兜底。
    let loop_sign = loop_uv_orientation(brep, face).unwrap_or(outer_sign);
    let orientation = loop_sign * if face.reversed { -1.0 } else { 1.0 };
    Ok(ParamFace {
        surface,
        reversed: face.reversed,
        orientation,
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

    // Extrusion / Revolution 的接缝/轮廓 pcurve 是 UV 直线，边参数与曲面参数
    // 只差一个仿射刻度（轮廓参数/旋转角；贴轴退化圆边的参数是 0..1）。这时
    // 规范点的 UV 直接由边参数线性映射到 pcurve 的变化坐标：
    // - 避免“自适应折线 + 弧长”插值落不到非 dyadic 折点（例如 1/3），把折痕
    //   推进网格单元内部，造成面积系统偏差；
    // - 退化圆边（3D 缩成一点）的弧长为 0，弧长插值本来也退化了。
    if matches!(surface, Surface::Extrusion(_) | Surface::Revolution(_))
        && matches!(curve, Curve::Line(_))
        && points.len() == params.len()
        && points.len() >= 2
    {
        let uv_start = curve_point_2d(curve, domain[0])?;
        let uv_end = curve_point_2d(curve, domain[1])?;
        let uv_tolerance = 1e-9 * scale.max(1.0);
        let along_u = (uv_start.y - uv_end.y).abs() <= uv_tolerance
            && (uv_start.x - uv_end.x).abs() > uv_tolerance;
        let along_v = (uv_start.x - uv_end.x).abs() <= uv_tolerance
            && (uv_start.y - uv_end.y).abs() > uv_tolerance;
        let first_param = *params.first().expect("points 非空");
        let last_param = *params.last().expect("points 非空");
        let param_span = last_param - first_param;
        if (along_u || along_v) && param_span.abs() > 1e-12 {
            // 方向：闭合边首末点是同一个拓扑顶点，端点比较没有方向信息；而
            // 轮廓在接缝处常有 90° 折角，单点方向点积也会退化成 0。这里在
            // pcurve 上取几个内部比例点，看它们 3D 落点更靠近规范点列的前段
            // 还是后段，按多数票决定。
            let domain_span = domain[1] - domain[0];
            let last_index = (points.len() - 1) as f64;
            let mut forward_votes = 0i32;
            let mut backward_votes = 0i32;
            for fraction in [0.2_f64, 0.35, 0.65, 0.8] {
                let probe_uv = curve_point_2d(curve, domain[0] + domain_span * fraction)?;
                let probe_point = evaluate_surface(surface, probe_uv.x, probe_uv.y)
                    .map_err(|error| format!("trim 采样点曲面求值失败：{error}"))?;
                let nearest = points
                    .iter()
                    .enumerate()
                    .min_by(|left, right| {
                        left.1
                            .distance_to(probe_point)
                            .partial_cmp(&right.1.distance_to(probe_point))
                            .unwrap_or(Ordering::Equal)
                    })
                    .map(|(index, _)| index)
                    .unwrap_or(0) as f64
                    / last_index;
                if (nearest - fraction).abs() <= (nearest - (1.0 - fraction)).abs() {
                    forward_votes += 1;
                } else {
                    backward_votes += 1;
                }
            }
            let forward = forward_votes >= backward_votes;
            let uvs: Vec<Point2> = params
                .iter()
                .map(|parameter| {
                    let fraction = (parameter - first_param) / param_span;
                    if along_u {
                        let (from, to) = if forward {
                            (uv_start.x, uv_end.x)
                        } else {
                            (uv_end.x, uv_start.x)
                        };
                        Point2::new(from + (to - from) * fraction, uv_start.y)
                    } else {
                        let (from, to) = if forward {
                            (uv_start.y, uv_end.y)
                        } else {
                            (uv_end.y, uv_start.y)
                        };
                        Point2::new(uv_start.x, from + (to - from) * fraction)
                    }
                })
                .collect();
            // 验证直映射：若边参数与曲面参数并非仿射对应（例如外部 3dm 的
            // 任意 pcurve），保留通用弧长映射，避免静默错位。
            let valid = points.iter().zip(uvs.iter()).all(|(point, uv)| {
                evaluate_surface(surface, uv.x, uv.y)
                    .map(|mapped| mapped.distance_to(*point) <= 1e-6 * scale.max(1.0))
                    .unwrap_or(false)
            });
            if valid {
                return Ok((uvs, points, None));
            }
        }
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

/// 折线求值点列（含闭合段）；首末点已重合或未闭合时借用原存储，不复制。
fn polyline_points_for_eval(polyline: &PolylineCurve) -> Cow<'_, [Point3]> {
    let needs_closure = polyline.closed
        && polyline
            .points
            .first()
            .zip(polyline.points.last())
            .is_some_and(|(first, last)| first.distance_to(*last) > 0.0);
    if needs_closure {
        Cow::Owned(polyline.effective_points())
    } else {
        Cow::Borrowed(polyline.points.as_slice())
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
            // 折线的求值点列必须含闭合段（`closed` 时补回首点），否则与
            // `geom_nurbs::evaluate_any` 的曲面参数化错位（revolve/extrude
            // 的横向 pcurve 会让整条边少一段）。
            let points = polyline_points_for_eval(polyline);
            if points.is_empty() {
                return Err("折线没有点".to_string());
            }
            if points.len() == 1 {
                return Ok(Point2::new(points[0].x, points[0].y));
            }
            let segments = points.len() - 1;
            let scaled = parameter.clamp(0.0, 1.0) * segments as f64;
            let index = (scaled.floor() as usize).min(segments - 1);
            let local = scaled - index as f64;
            let point = points[index].lerp(points[index + 1], local);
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
            // 同 2D 路径：含闭合段，保证与曲面求值同口径。
            let points = polyline_points_for_eval(polyline);
            if points.is_empty() {
                return Err("折线没有点".to_string());
            }
            if points.len() == 1 {
                return Ok(points[0]);
            }
            let segments = points.len() - 1;
            let scaled = parameter.clamp(0.0, 1.0) * segments as f64;
            let index = (scaled.floor() as usize).min(segments - 1);
            let local = scaled - index as f64;
            Ok(points[index].lerp(points[index + 1], local))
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

/// 周期/闭合接缝面的规则网格计划。
///
/// `quad = [seam_a, trans_a, seam_b, trans_b]`：`seam_a` / `seam_b` 是共用同一条
/// 拓扑边的两遍（参数域里位于横向参数的两端），`trans_a` / `trans_b` 是另一对
/// 对边（沿接缝参数方向的两端）。网格沿接缝方向（i）与横向（j）建规则四边形：
/// 接缝两行共用同一批规范 3D 点（焊接后成对），横向两端沿用拓扑边规范采样
/// （与端盖/相邻面逐点相同），内部点按曲面求值。
///
/// 两个方向都闭合（闭合轮廓整周 revolve）时，接缝方向与横向都可能退化成一个
/// 点（轮廓贴轴的端面圆）；对退化方向按曲面二阶导 + 面积目标补中间采样，
/// 用曲面求值而不是规范边点，避免整周只剩两个端点。
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
fn extract_seam_face(
    brep: &Brep,
    face_index: usize,
    surface: &Surface,
    edge_samples: &[Option<EdgeSamples>],
    scale: f64,
    chord_tolerance: f64,
    quad: [usize; 4],
) -> Option<ParamFace> {
    let face = brep.faces.get(face_index)?;
    // 直接调用（单元测试/内部复用）时也要求确实是单 outer 环、4 条 trim 的
    // 接缝布局，且 quad 引用的 trim 属于该环。
    if face.loops.len() != 1 {
        return None;
    }
    let loop_ = brep.loops.get(*face.loops.first()?)?;
    if loop_.kind != LoopKind::Outer
        || loop_.trims.len() != 4
        || !quad.iter().all(|trim| loop_.trims.contains(trim))
    {
        return None;
    }
    let mut repairs: Vec<String> = Vec::new();
    let mut sampled: Vec<(Vec<Point2>, Vec<Point3>)> = Vec::with_capacity(4);
    for (position, trim_index) in quad.iter().enumerate() {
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
    let tolerance_uv = 1e-6 * scale.max(1.0);
    let tolerance_3d = 1e-6 * scale.max(1.0);
    let probe = uv_bounds(&sampled);

    // 接缝 trim：UV 轨迹沿一个坐标轴变化（另一个坐标恒定）；这个变化轴就是
    // 网格 i 方向，横向 trim 必须沿另一个轴变化。
    let (seam_axis, seam_values_a, seam_const_a) = uv_track(&sampled[0].0, tolerance_uv)?;
    let (seam_axis_b, seam_values_b, seam_const_b) = uv_track(&sampled[2].0, tolerance_uv)?;
    if seam_axis != seam_axis_b {
        return None;
    }
    let trans_axis = 1 - seam_axis;
    let (trans_axis_a, trans_values_a, trans_const_a) = uv_track(&sampled[1].0, tolerance_uv)?;
    let (trans_axis_b, trans_values_b, trans_const_b) = uv_track(&sampled[3].0, tolerance_uv)?;
    if trans_axis_a != trans_axis || trans_axis_b != trans_axis {
        return None;
    }

    // 统一成“变化坐标递增”，UV 点/3D 点同步反向。
    let mut seam_values_a = seam_values_a;
    let mut seam_values_b = seam_values_b;
    let mut trans_values_a = trans_values_a;
    let mut trans_values_b = trans_values_b;
    let (mut seam_uv_a, mut seam_pts_a) = sampled[0].clone();
    let (mut seam_uv_b, mut seam_pts_b) = sampled[2].clone();
    let (mut trans_uv_a, mut trans_pts_a) = sampled[1].clone();
    let (mut trans_uv_b, mut trans_pts_b) = sampled[3].clone();
    ensure_increasing(&mut seam_values_a, &mut seam_uv_a, &mut seam_pts_a)?;
    ensure_increasing(&mut seam_values_b, &mut seam_uv_b, &mut seam_pts_b)?;
    ensure_increasing(&mut trans_values_a, &mut trans_uv_a, &mut trans_pts_a)?;
    ensure_increasing(&mut trans_values_b, &mut trans_uv_b, &mut trans_pts_b)?;

    if seam_pts_a.len() != seam_pts_b.len() || trans_pts_a.len() != trans_pts_b.len() {
        return None;
    }
    // 接缝两遍必须是同一条 3D 曲线（同一批规范采样点）。接缝在构造侧是闭合
    // 轮廓/整周旋转，同一拓扑边可能以相反的规范方向落到两条 trim 上：先按
    // 端点距离选方向，把 B 对到 A 的 3D 顺序。UV 参数序列统一用 A 的。
    let forward_cost = seam_pts_a.first()?.distance_to(*seam_pts_b.first()?)
        + seam_pts_a.last()?.distance_to(*seam_pts_b.last()?);
    let backward_cost = seam_pts_a.first()?.distance_to(*seam_pts_b.last()?)
        + seam_pts_a.last()?.distance_to(*seam_pts_b.first()?);
    if backward_cost < forward_cost {
        seam_pts_b.reverse();
    }
    for index in 0..seam_pts_a.len() {
        if seam_pts_a[index].distance_to(seam_pts_b[index]) > tolerance_3d {
            return None;
        }
    }
    // 横向两端是**不同**曲线（extrude 的上下两个轮廓圆、revolve 的端部圆弧、
    // loft 的首尾截面），不能要求 3D 点重合；参数化按弧长映射到各自曲线时，
    // 两条不同半径的截面会有微小刻度差（loft 圆 1.0 vs 1.5 约 3e-5），因此只
    // 要求站点一一对应、首末刻度一致到跨度的 2%。
    let trans_span = trans_values_a.last().copied().unwrap_or(0.0)
        - trans_values_a.first().copied().unwrap_or(0.0);
    let trans_tolerance = tolerance_uv.max(0.02 * trans_span.abs());
    if (trans_values_a.first().copied().unwrap_or(0.0)
        - trans_values_b.first().copied().unwrap_or(0.0))
    .abs()
        > trans_tolerance
        || (trans_values_a.last().copied().unwrap_or(0.0)
            - trans_values_b.last().copied().unwrap_or(0.0))
        .abs()
            > trans_tolerance
    {
        return None;
    }

    // 退化方向：接缝/横向边界在 3D 里缩成一个点（轮廓贴轴的端面圆、圆柱/圆锥
    // 端心），但参数域仍有跨度。规范采样只有两个重合端点，必须按曲面弯曲补
    // 中间点；否则整周网格只有两个端点、三角形退化。
    let mut s_values = seam_values_a.clone();
    let mut t_values = trans_values_a.clone();
    let seam_synth =
        track_is_degenerate(&seam_pts_a, scale) && track_span(&s_values) > tolerance_uv;
    let trans_synth =
        track_is_degenerate(&trans_pts_a, scale) && track_span(&t_values) > tolerance_uv;
    if seam_synth {
        let range = [s_values[0], *s_values.last()?];
        s_values = synthesize_track_values(surface, seam_axis, range, probe, chord_tolerance);
    }
    if trans_synth {
        let range = [t_values[0], *t_values.last()?];
        t_values = synthesize_track_values(surface, trans_axis, range, probe, chord_tolerance);
    }
    // 整周旋转 + 闭合轮廓：横向（旋转角）两端落在同一条端面圆上，横向本身
    // 是周期方向，但规范采样来自“端面圆”这一条拓扑边，数量只按弦高、不按
    // 面积收敛（外半径圆甚至只是网格内部行）。这里用曲率/面积目标重采样横向，
    // 边界两列改为曲面求值，焊接后仍逐点重合。
    let trans_shared = quad[1] != quad[3]
        && brep.trims.get(quad[1]).and_then(|trim| trim.edge).is_some()
        && brep.trims.get(quad[1]).and_then(|trim| trim.edge)
            == brep.trims.get(quad[3]).and_then(|trim| trim.edge);
    let mut trans_regenerated = false;
    if !trans_synth && trans_shared && matches!(surface, Surface::Revolution(_)) {
        let range = [t_values[0], *t_values.last()?];
        let refined = synthesize_track_values(surface, trans_axis, range, probe, chord_tolerance);
        if refined.len() > t_values.len() {
            t_values = refined;
            trans_regenerated = true;
        }
    }
    // 接缝方向样本来自接缝曲线自身；直纹面（loft / extrude）沿接缝方向
    // 3D 是线性的，但“横向弯曲 × 接缝跨度”会让单元对角线偏离曲面。这时
    // 接缝曲线的 2 个样本不够，按对角线弦高均匀加密（仅样本很少时做）。
    let mut seam_regenerated = false;
    if !seam_synth && s_values.len() <= 8 {
        let refined =
            refine_seam_samples(surface, seam_axis, &s_values, &t_values, chord_tolerance);
        if refined.len() != s_values.len() {
            s_values = refined;
            seam_regenerated = true;
        }
    }

    // 接缝两遍分别落在横向坐标的两端，横向两遍分别落在接缝坐标的两端。
    let nv = t_values.len().checked_sub(1)?;
    let nu = s_values.len().checked_sub(1)?;
    let close = |left: f64, right: f64| (left - right).abs() <= tolerance_uv * 4.0;
    let j_a = if close(seam_const_a, t_values[0]) {
        0
    } else if close(seam_const_a, t_values[nv]) {
        nv
    } else {
        return None;
    };
    let j_b = if j_a == 0 { nv } else { 0 };
    let i_a = if close(trans_const_a, s_values[0]) {
        0
    } else if close(trans_const_a, s_values[nu]) {
        nu
    } else {
        return None;
    };
    let i_b = if i_a == 0 { nu } else { 0 };
    // 两条接缝/横向 trim 必须分别落在两端，不能都落在同一端（隐含矩形假设）。
    if !close(seam_const_b, t_values[j_b]) || !close(trans_const_b, s_values[i_b]) {
        return None;
    }
    let seam_j0_pts = if j_a == 0 { &seam_pts_a } else { &seam_pts_b };
    let seam_j1_pts = if j_b == 0 { &seam_pts_a } else { &seam_pts_b };
    let trans_i0_pts = if i_a == 0 { &trans_pts_a } else { &trans_pts_b };
    let trans_i1_pts = if i_b == 0 { &trans_pts_a } else { &trans_pts_b };

    // 四角必须成对重合（同一拓扑顶点的不同表达）。
    let corners = [
        (seam_j0_pts.first()?, trans_i0_pts.first()?),
        (seam_j0_pts.last()?, trans_i1_pts.first()?),
        (seam_j1_pts.first()?, trans_i0_pts.last()?),
        (seam_j1_pts.last()?, trans_i1_pts.last()?),
    ];
    for (left, right) in corners {
        if left.distance_to(*right) > tolerance_3d {
            return None;
        }
    }

    // 接缝两行是同一张面的内部接缝（不与其它面共享），可以按索引抽稀；抽稀
    // 只影响沿接缝方向的弦高，横向端点列（与端盖/相邻面共享）保持不变。
    let mut seam_j0_pts = seam_j0_pts.clone();
    let mut seam_j1_pts = seam_j1_pts.clone();
    const MAX_SEAM_ROWS: usize = 32;
    if !seam_synth && !seam_regenerated && s_values.len() > MAX_SEAM_ROWS {
        let step = s_values.len().div_ceil(MAX_SEAM_ROWS);
        let mut kept_values = Vec::with_capacity(MAX_SEAM_ROWS + 1);
        let mut kept_j0 = Vec::with_capacity(MAX_SEAM_ROWS + 1);
        let mut kept_j1 = Vec::with_capacity(MAX_SEAM_ROWS + 1);
        let mut index = 0usize;
        while index + step < s_values.len() {
            kept_values.push(s_values[index]);
            kept_j0.push(seam_j0_pts[index]);
            kept_j1.push(seam_j1_pts[index]);
            index += step;
        }
        kept_values.push(*s_values.last()?);
        kept_j0.push(*seam_j0_pts.last()?);
        kept_j1.push(*seam_j1_pts.last()?);
        s_values = kept_values;
        seam_j0_pts = kept_j0;
        seam_j1_pts = kept_j1;
    }
    let nu = s_values.len().checked_sub(1)?;
    let nv = t_values.len().checked_sub(1)?;
    if nu == 0 || nv == 0 {
        return None;
    }
    // 面外法向符号：用原始 UV 环方向（沿 loop 顺序取各 trim 的有向起点），
    // 再乘 `Face.reversed`。与 construct 的端盖/期面定号一致。
    let loop_sign = loop_uv_orientation(brep, face).unwrap_or(1.0);
    let orientation = loop_sign * if face.reversed { -1.0 } else { 1.0 };
    let width = nv + 1;
    let mut vertices = Vec::with_capacity((nu + 1) * width);
    let mut boundary_3d: Vec<Option<Point3>> = Vec::with_capacity((nu + 1) * width);
    for i in 0..=nu {
        for j in 0..=nv {
            let uv = if seam_axis == 0 {
                Point2::new(s_values[i], t_values[j])
            } else {
                Point2::new(t_values[j], s_values[i])
            };
            vertices.push(uv);
            let canonical = if j == 0 || j == nv {
                if seam_synth || seam_regenerated {
                    None
                } else if j == 0 {
                    seam_j0_pts.get(i).copied()
                } else {
                    seam_j1_pts.get(i).copied()
                }
            } else if i == 0 || i == nu {
                if trans_synth || trans_regenerated {
                    None
                } else if i == 0 {
                    trans_i0_pts.get(j).copied()
                } else {
                    trans_i1_pts.get(j).copied()
                }
            } else {
                None
            };
            let point = match canonical {
                Some(point) => Some(point),
                None => evaluate_surface(surface, uv.x, uv.y).ok(),
            };
            boundary_3d.push(point);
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
        orientation,
        vertices,
        triangles,
        boundary_3d,
        boundary_segments,
        boundary_locked: true,
        base_max_edge,
        repairs,
    })
}

/// 非周期四边面的规则网格提取：`[s 边 a, t 边 a, s 边 b, t 边 b]`。
///
/// 与 [`extract_seam_face`] 的区别只在拓扑来源：接缝面的两条 s 边是**同一条**
/// 曲线（参数域首末重合），这里的四条边是四条不同曲线（开放轮廓 extrude 的
/// 两条轮廓边、两条纵向直边；放样曲面的两条截面边、两条侧边）。参数域仍是
/// 矩形，因此可以按两条 s 轨迹的采样列 × 两条 t 轨迹的采样行建张量网格：
///
/// - 四条边界用各自拓扑边的规范 3D 采样，逐点与相邻面一致；
/// - 内部顶点按曲面求值（不是弦中点），避免网格单元内部偏离曲面；
/// - 网格三角形不再跨整条弧长，面积误差由边界采样（面积收敛）和内部弦高
///   （自适应细分）共同控制。
///
/// 只在对边采样一一对应时启用：两条 s 轨迹的参数值必须逐点相同，两条 t 轨迹
/// 同理。开放轮廓 extrude 的 profile 与平移曲线、放样的同拓扑截面满足这个
/// 条件；不满足（例如方-圆放样）时返回 `None`，回退耳切，行为不变。
fn extract_quad_face(
    brep: &Brep,
    face_index: usize,
    surface: &Surface,
    edge_samples: &[Option<EdgeSamples>],
    scale: f64,
    chord_tolerance: f64,
) -> Option<ParamFace> {
    let face = brep.faces.get(face_index)?;
    let quad = open_quad(brep, face)?;
    let mut repairs: Vec<String> = Vec::new();
    let mut sampled: Vec<(Vec<Point2>, Vec<Point3>)> = Vec::with_capacity(4);
    for (position, trim_index) in quad.iter().enumerate() {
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

    let tolerance_uv = 1e-6 * scale.max(1.0);
    let tolerance_3d = 1e-6 * scale.max(1.0);
    // 对边必须沿同一坐标轴变化、且是矩形的两条对边：s 边（0/2）沿 s 轴，
    // t 边（1/3）沿正交轴。斜边/一般裁剪多边形在这里失败，回退耳切。
    let (s_axis, mut s_values_a, s_const_a) = uv_track(&sampled[0].0, tolerance_uv)?;
    let (s_axis_b, mut s_values_b, s_const_b) = uv_track(&sampled[2].0, tolerance_uv)?;
    if s_axis != s_axis_b {
        return None;
    }
    let t_axis = 1 - s_axis;
    let (t_axis_a, mut t_values_a, t_const_a) = uv_track(&sampled[1].0, tolerance_uv)?;
    let (t_axis_b, mut t_values_b, t_const_b) = uv_track(&sampled[3].0, tolerance_uv)?;
    if t_axis_a != t_axis || t_axis_b != t_axis {
        return None;
    }

    // 统一成“变化坐标递增”，UV 点/3D 点同步反向。
    let (mut s_uv_a, mut s_pts_a) = sampled[0].clone();
    let (mut s_uv_b, mut s_pts_b) = sampled[2].clone();
    let (mut t_uv_a, mut t_pts_a) = sampled[1].clone();
    let (mut t_uv_b, mut t_pts_b) = sampled[3].clone();
    ensure_increasing(&mut s_values_a, &mut s_uv_a, &mut s_pts_a)?;
    ensure_increasing(&mut s_values_b, &mut s_uv_b, &mut s_pts_b)?;
    ensure_increasing(&mut t_values_a, &mut t_uv_a, &mut t_pts_a)?;
    ensure_increasing(&mut t_values_b, &mut t_uv_b, &mut t_pts_b)?;
    if s_values_a.len() != s_values_b.len() || t_values_a.len() != t_values_b.len() {
        return None;
    }
    let s_span = track_span(&s_values_a);
    let t_span = track_span(&t_values_a);
    if s_span <= tolerance_uv || t_span <= tolerance_uv {
        return None;
    }

    // 对边采样必须一一对应（参数值逐点相同）：否则无法共用列/行，落回耳切。
    let same_values = |left: &[f64], right: &[f64]| {
        left.len() == right.len()
            && left
                .iter()
                .zip(right)
                .all(|(a, b)| (a - b).abs() <= tolerance_uv)
    };
    if !same_values(&s_values_a, &s_values_b) || !same_values(&t_values_a, &t_values_b) {
        return None;
    }

    // 哪条 s 边落在 t 的哪一端（决定规则网格的行），哪条 t 边落在 s 的哪一端
    // （决定列）。对边分别落在两端才构成矩形。
    let (t_start, t_end) = (*t_values_a.first()?, *t_values_a.last()?);
    let (s_start, s_end) = (*s_values_a.first()?, *s_values_a.last()?);
    let close = |left: f64, right: f64| (left - right).abs() <= tolerance_uv;
    let row_a_at_start = close(s_const_a, t_start) && close(s_const_b, t_end);
    let row_a_at_end = close(s_const_a, t_end) && close(s_const_b, t_start);
    if !row_a_at_start && !row_a_at_end {
        return None;
    }
    let col_a_at_start = close(t_const_a, s_start) && close(t_const_b, s_end);
    let col_a_at_end = close(t_const_a, s_end) && close(t_const_b, s_start);
    if !col_a_at_start && !col_a_at_end {
        return None;
    }
    let (row_start, row_end) = if row_a_at_start {
        (&s_pts_a, &s_pts_b)
    } else {
        (&s_pts_b, &s_pts_a)
    };
    let (col_start, col_end) = if col_a_at_start {
        (&t_pts_a, &t_pts_b)
    } else {
        (&t_pts_b, &t_pts_a)
    };

    // 四角必须成对重合（同一拓扑顶点的不同表达）。
    let corners = [
        (row_start.first()?, col_start.first()?),
        (row_start.last()?, col_end.first()?),
        (row_end.first()?, col_start.last()?),
        (row_end.last()?, col_end.last()?),
    ];
    for (left, right) in corners {
        if left.distance_to(*right) > tolerance_3d {
            return None;
        }
    }

    let ni = s_values_a.len().checked_sub(1)?;
    let nj = t_values_a.len().checked_sub(1)?;
    if ni == 0 || nj == 0 {
        return None;
    }
    let loop_sign = loop_uv_orientation(brep, face).unwrap_or(1.0);
    let orientation = loop_sign * if face.reversed { -1.0 } else { 1.0 };
    // 顶点按 [i][j] 展开：i 沿 s（两条 s 边行的方向），j 沿 t。
    let width = nj + 1;
    let mut vertices = Vec::with_capacity((ni + 1) * width);
    let mut boundary_3d: Vec<Option<Point3>> = Vec::with_capacity((ni + 1) * width);
    for (i, s_value) in s_values_a.iter().enumerate() {
        for (j, t_value) in t_values_a.iter().enumerate() {
            let uv = if s_axis == 0 {
                Point2::new(*s_value, *t_value)
            } else {
                Point2::new(*t_value, *s_value)
            };
            vertices.push(uv);
            // 四条边界优先用规范 3D 采样（与相邻面逐点一致）；角点取行侧，
            // 上面的角点校验保证列侧完全相同。内部顶点按曲面求值。
            let canonical = if j == 0 {
                row_start.get(i).copied()
            } else if j == nj {
                row_end.get(i).copied()
            } else if i == 0 {
                col_start.get(j).copied()
            } else if i == ni {
                col_end.get(j).copied()
            } else {
                None
            };
            match canonical {
                Some(point) => boundary_3d.push(Some(point)),
                None => {
                    let point = evaluate_surface(surface, uv.x, uv.y).ok()?;
                    boundary_3d.push(Some(point));
                }
            }
        }
    }
    let index = |i: usize, j: usize| i * width + j;
    let mut triangles = Vec::with_capacity(2 * ni * nj);
    for i in 0..ni {
        for j in 0..nj {
            let a = index(i, j);
            let b = index(i + 1, j);
            let c = index(i + 1, j + 1);
            let d = index(i, j + 1);
            triangles.push([a, b, c]);
            triangles.push([a, c, d]);
        }
    }
    let mut boundary_segments = HashSet::with_capacity(2 * (ni + nj));
    for i in 0..ni {
        for j in [0, nj] {
            let a = index(i, j);
            let b = index(i + 1, j);
            boundary_segments.insert((a.min(b), a.max(b)));
        }
    }
    for j in 0..nj {
        for i in [0, ni] {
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
        orientation,
        vertices,
        triangles,
        boundary_3d,
        boundary_segments,
        // 四条边界都是规范采样（共享边/开放边一致），细分时锁定边界，
        // 内部只按弦高细化；与接缝网格同一约定。
        boundary_locked: true,
        base_max_edge,
        repairs,
    })
}

/// 沿接缝方向均匀加密，直到网格单元对角线（a→c）弦高不超过目标的 0.5 倍。
///
/// 接缝方向若本身是直线（loft 的直纹、extrude 的平移方向），接缝边只需要
/// 两个端点；但曲面在横向弯曲，单元对角线跨过接缝方向时会偏离曲面。加密
/// 只影响底模，不改变已有规范边界点。
fn refine_seam_samples(
    surface: &Surface,
    seam_axis: usize,
    s_values: &[f64],
    t_values: &[f64],
    chord_tolerance: f64,
) -> Vec<f64> {
    let mut values = s_values.to_vec();
    let target = 0.5 * chord_tolerance.max(1e-12);
    let to_uv = |s: f64, t: f64| {
        if seam_axis == 0 {
            Point2::new(s, t)
        } else {
            Point2::new(t, s)
        }
    };
    for _ in 0..6 {
        if values.len() < 2 || t_values.len() < 2 {
            break;
        }
        let mut worst = 0.0_f64;
        for i in 0..values.len() - 1 {
            for j in 0..t_values.len() - 1 {
                let (s0, s1) = (values[i], values[i + 1]);
                let (t0, t1) = (t_values[j], t_values[j + 1]);
                let evaluate = |s: f64, t: f64| {
                    let uv = to_uv(s, t);
                    evaluate_surface(surface, uv.x, uv.y).ok()
                };
                let (Some(a), Some(c)) = (evaluate(s0, t0), evaluate(s1, t1)) else {
                    continue;
                };
                let uv_mid = to_uv(0.5 * (s0 + s1), 0.5 * (t0 + t1));
                if let Ok(middle) = evaluate_surface(surface, uv_mid.x, uv_mid.y) {
                    worst = worst.max(middle.distance_to(a.lerp(c, 0.5)));
                }
            }
        }
        if worst <= target {
            break;
        }
        let mut refined = Vec::with_capacity(values.len() * 2 - 1);
        for index in 0..values.len() - 1 {
            refined.push(values[index]);
            refined.push(0.5 * (values[index] + values[index + 1]));
        }
        refined.push(*values.last().expect("非空"));
        values = refined;
    }
    values
}

/// UV 环方向（`+1` 逆时针 / `-1` 顺时针）：沿 loop 顺序取每条 trim 的
/// pcurve 有向起点，组成四边形/多边形求有符号面积。取不到 pcurve 时返回 `None`。
fn loop_uv_orientation(brep: &Brep, face: &geom_core::Face) -> Option<f64> {
    let loop_ = brep.loops.get(*face.loops.first()?)?;
    // 沿环顺序把每条 pcurve 采样成折线（闭合单 trim 环也要铺开成多边形），
    // 再求有符号面积；方向取 pcurve 的使用方向（`reversed` 时反向）。
    const SAMPLES_PER_TRIM: usize = 32;
    let mut points = Vec::new();
    for trim_index in &loop_.trims {
        let trim = brep.trims.get(*trim_index)?;
        let curve = brep.curves.get(trim.curve_2d?)?;
        let domain = curve_domain_any(curve)?;
        for step in 0..SAMPLES_PER_TRIM {
            let fraction = step as f64 / SAMPLES_PER_TRIM as f64;
            let parameter = if curve.reversed() {
                domain[1] + (domain[0] - domain[1]) * fraction
            } else {
                domain[0] + (domain[1] - domain[0]) * fraction
            };
            points.push(curve_point_2d(curve, parameter).ok()?);
        }
    }
    (points.len() >= 3).then(|| signed_area(&points).signum())
}

/// 二维 UV 轨迹的方向分析：返回（变化轴, 变化坐标序列, 恒定坐标）。
///
/// 只接受“沿一个坐标轴单调变化、另一个坐标恒定”的轨迹；其它（例如斜线）
/// 返回 `None`，调用方回退到耳切路径。
fn uv_track(points: &[Point2], tolerance: f64) -> Option<(usize, Vec<f64>, f64)> {
    if points.len() < 2 {
        return None;
    }
    let mut xmin = f64::INFINITY;
    let mut xmax = f64::NEG_INFINITY;
    let mut ymin = f64::INFINITY;
    let mut ymax = f64::NEG_INFINITY;
    for point in points {
        xmin = xmin.min(point.x);
        xmax = xmax.max(point.x);
        ymin = ymin.min(point.y);
        ymax = ymax.max(point.y);
    }
    let x_range = xmax - xmin;
    let y_range = ymax - ymin;
    if y_range <= tolerance && x_range > tolerance {
        Some((
            0,
            points.iter().map(|point| point.x).collect(),
            0.5 * (ymin + ymax),
        ))
    } else if x_range <= tolerance && y_range > tolerance {
        Some((
            1,
            points.iter().map(|point| point.y).collect(),
            0.5 * (xmin + xmax),
        ))
    } else {
        None
    }
}

/// 把轨迹统一成变化坐标递增；UV 点与 3D 点同步反向。
fn ensure_increasing(
    values: &mut Vec<f64>,
    uvs: &mut Vec<Point2>,
    points: &mut Vec<Point3>,
) -> Option<()> {
    if values.len() < 2 || uvs.len() != values.len() || points.len() != values.len() {
        return None;
    }
    let increasing = values.windows(2).all(|window| window[1] >= window[0]);
    let decreasing = values.windows(2).all(|window| window[1] <= window[0]);
    if decreasing {
        values.reverse();
        uvs.reverse();
        points.reverse();
    } else if !increasing {
        return None;
    }
    // 闭合曲线首末重复点：去掉连续重复参数，保留最后一个（v=1 端点）。
    let mut index = 1;
    while index < values.len() {
        if (values[index] - values[index - 1]).abs() <= 1e-12 {
            values.remove(index);
            uvs.remove(index);
            points.remove(index);
        } else {
            index += 1;
        }
    }
    (values.len() >= 2).then_some(())
}

fn track_span(values: &[f64]) -> f64 {
    values.last().copied().unwrap_or(0.0) - values.first().copied().unwrap_or(0.0)
}

/// 轨迹的 3D 采样是否退化成一个点（容差按模型尺度）。
fn track_is_degenerate(points: &[Point3], scale: f64) -> bool {
    let tolerance = 1e-9 * scale.max(1.0);
    let Some(first) = points.first().copied() else {
        return true;
    };
    points
        .iter()
        .all(|point| point.distance_to(first) <= tolerance)
}

/// 四个 trim 的 UV 包围盒（曲面参数域矩形）。
fn uv_bounds(sampled: &[(Vec<Point2>, Vec<Point3>)]) -> ([f64; 2], [f64; 2]) {
    let mut umin = f64::INFINITY;
    let mut umax = f64::NEG_INFINITY;
    let mut vmin = f64::INFINITY;
    let mut vmax = f64::NEG_INFINITY;
    for (uvs, _) in sampled {
        for point in uvs {
            umin = umin.min(point.x);
            umax = umax.max(point.x);
            vmin = vmin.min(point.y);
            vmax = vmax.max(point.y);
        }
    }
    ([umin, umax], [vmin, vmax])
}

/// 退化方向按曲面二阶导 + 面积目标补中间采样。
///
/// - 弦高准则：`delta = 0.3 * sqrt(8 * deflection / |S_tt|)`（与旧 faces-only
///   路径 `required_level` 同口径，多留 0.3 安全系数）；
/// - 面积准则：单段参数步长不超过跨度的 0.4%，对应多边形面积相对亏欠
///   ≈ `(2π·0.004)²/6 ≈ 1e-4`，只靠网格底模就低于 1e-3 判定线；
/// - 上限 4096 段，避免病态输入把三角形数推高。
fn synthesize_track_values(
    surface: &Surface,
    axis: usize,
    range: [f64; 2],
    bounds: ([f64; 2], [f64; 2]),
    chord_tolerance: f64,
) -> Vec<f64> {
    let span = range[1] - range[0];
    if !span.is_finite() || span <= 0.0 {
        return vec![range[0], range[1]];
    }
    let second = max_second_derivative(surface, axis, bounds);
    let chord_step = if second.is_finite() && second > 0.0 {
        0.3 * (8.0 * chord_tolerance.max(1e-12) / second).sqrt()
    } else {
        span
    };
    let area_step = 0.004 * span;
    // 接缝方向退化时网格会形成极坐标扇：扇区对角线（极点→下一列）的弦高约
    // `|S_tt|·delta/4`。取 `delta = 2·deflection/|S_tt|`（再留 2 倍余量），
    // 让基础网格自身就满足 deflection，避免极区三角形被自适应反复二分。
    let diagonal_step = if second.is_finite() && second > 0.0 {
        2.0 * chord_tolerance / second
    } else {
        span
    };
    let step = chord_step
        .min(area_step)
        .min(diagonal_step)
        .max(span / 4096.0)
        .max(1e-12);
    let count = ((span / step).ceil() as usize).clamp(1, 4096);
    (0..=count)
        .map(|index| range[0] + span * index as f64 / count as f64)
        .collect()
}

/// 曲面沿 `axis` 方向的最大二阶导模长（中心差商，5×5 采样）。
fn max_second_derivative(surface: &Surface, axis: usize, bounds: ([f64; 2], [f64; 2])) -> f64 {
    let ([umin, umax], [vmin, vmax]) = bounds;
    let span = if axis == 0 { umax - umin } else { vmax - vmin };
    let h = 0.05 * span;
    if !(h.is_finite() && h > 1e-12) || !(umax > umin && vmax > vmin) {
        return 0.0;
    }
    let samples = 5usize;
    let mut max = 0.0_f64;
    for i in 1..samples {
        for j in 1..samples {
            let u = umin + (umax - umin) * i as f64 / samples as f64;
            let v = vmin + (vmax - vmin) * j as f64 / samples as f64;
            let second = (|| -> Option<f64> {
                let center = evaluate_surface(surface, u, v).ok()?;
                let (left, right) = if axis == 0 {
                    (
                        evaluate_surface(surface, u - h, v).ok()?,
                        evaluate_surface(surface, u + h, v).ok()?,
                    )
                } else {
                    (
                        evaluate_surface(surface, u, v - h).ok()?,
                        evaluate_surface(surface, u, v + h).ok()?,
                    )
                };
                Some((right.to_vec3() - center.to_vec3() * 2.0 + left.to_vec3()).length() / (h * h))
            })();
            if let Some(value) = second {
                max = max.max(value);
            }
        }
    }
    max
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
