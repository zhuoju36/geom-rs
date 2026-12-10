//! 面级编辑（M4.1）：trim / untrim / split / join / explode / 面内孔。
//!
//! 设计约定：
//! - 所有算子是**不可变**的：返回新的 `Brep`，不修改输入；
//! - 输入/输出的几何都落在曲面参数域 `(u, v)` 上：环先采样成 UV 多边形，
//!   2D 多边形布尔（线段求交 + 环拼接）得到结果区域，再按曲面求值重建 3D 边；
//! - 生成的外环在 UV 内逆时针、内环顺时针；`face.reversed` 原样保留；
//! - trim/split/hole 会重建边的拓扑（新 curve/edge/vertex/trim），split 的切割
//!   边由两张面**共享**（同一 edge，两张 trim 方向相反）；
//! - 每个算子结束前按活跃拓扑重建 `shells` 并重算 `flags.closed/solid`，再调用
//!   `Brep::validate`：拓扑不合法就报错，不返回伪造拓扑，也不允许 flags 与
//!   shells 矛盾；
//! - 面编辑不重铺相邻面：trim/开孔/split/join 重建出的新边界会成为裸边，结果
//!   显式开放（flags 与 `shells[].closed` 同步为 false）；`untrim` 精确恢复
//!   trim 历史里的原环时壳重新闭合；
//! - 限制：UV 环不能跨周期 seam；trim 会丢弃原内环（孔请用 [`add_hole`]）；
//!   join 要求共享边逐段一致（split 往返、同源面满足）。

use std::collections::HashMap;

use geom_core::brep::{
    Brep, Face, FaceAttributes, Loop, LoopKind, NaturalDomain, Shell, Trim, TrimHistory, Vertex,
};
use geom_core::curve::{ArcCurve, Curve, PolylineCurve};
use geom_core::math::{Point3, Vec3};
use geom_core::Surface;
use geom_nurbs::evaluate_any;

use crate::curve::curve_is_closed;
use crate::error::{OpsError, OpsResult};
use crate::surface_edit::{
    closed_uv_polygon, curve_to_uv_curve, face_area, face_natural_domain, face_outer_uv_loop,
    face_uv_loops, natural_domain_from_polygon, project_curve_to_surface, sample_surface_segment,
    ProjectionOptions,
};
use crate::uv::{
    clean_polygon, dedupe_polygon, distance, lerp, point_in_polygon, polygon_area,
    polygon_boundary_distance, polygons_cross_transversally, segment_cross, signed_area, sub,
    uv_to_point3, Uv,
};

/* ───────────────────────── 公共类型 ───────────────────────── */

/// 裁剪输入：3D 曲线（先投影到面）或已有 UV 折线。
#[derive(Clone, Debug, PartialEq)]
pub enum TrimCurve {
    /// 3D 曲线；必须落在曲面上（投影残差 ≤ `TrimOptions::tolerance`）。
    Curve3d(Curve),
    /// 已有 UV 折线（不重复首点；开放折线，首尾必须不同）。
    Uv(Vec<Uv>),
}

/// 裁剪后保留切割线哪一侧。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TrimSide {
    /// 沿裁剪曲线**前进方向**看，保留左侧区域。
    Left,
    /// 沿裁剪曲线**前进方向**看，保留右侧区域。
    Right,
}

/// trim 选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TrimOptions {
    pub side: TrimSide,
    /// 3D 曲线投影残差上限（模型单位）。
    pub tolerance: f64,
    /// 曲线采样/UV 布尔容差。
    pub chord_tolerance: f64,
}

impl Default for TrimOptions {
    fn default() -> Self {
        Self {
            side: TrimSide::Right,
            tolerance: 1e-6,
            chord_tolerance: 1e-6,
        }
    }
}

/// untrim 结果报告。
#[derive(Clone, Debug, PartialEq)]
pub struct UntrimReport {
    pub brep: Brep,
    pub face: usize,
    pub natural_domain: NaturalDomain,
    /// untrim 前的面积。
    pub area_before: f64,
    /// untrim 后的面积（自然域）。
    pub area_after: f64,
    /// 是否用 trim 历史里的原环精确恢复（否则用自然矩形域重建）。
    pub restored_from_history: bool,
}

/// 等参线切割方向。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplitDirection {
    U,
    V,
}

/// split 输入。
#[derive(Clone, Debug, PartialEq)]
pub enum SplitSpec {
    /// 沿 `u = parameter` 或 `v = parameter` 的等参线切割。
    Isoparametric {
        direction: SplitDirection,
        parameter: f64,
    },
    Curve3d(Curve),
    Uv(Vec<Uv>),
}

/// split 选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SplitOptions {
    pub tolerance: f64,
    pub chord_tolerance: f64,
}

impl Default for SplitOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-6,
            chord_tolerance: 1e-6,
        }
    }
}

/// split 结果报告。
#[derive(Clone, Debug, PartialEq)]
pub struct SplitReport {
    pub brep: Brep,
    /// 第一张面：原 face 索引。
    pub face_a: usize,
    /// 第二张面（追加在 faces 末尾）。
    pub face_b: usize,
    /// 两张面共享的切割边索引。
    pub shared_edge: usize,
}

/// join 结果报告。
#[derive(Clone, Debug, PartialEq)]
pub struct JoinReport {
    pub brep: Brep,
    /// 合并后的面索引（取两张面里较小的索引）。
    pub face: usize,
    /// 合并前两张面的面积之和。
    pub area_before: f64,
    /// 合并后的面积。
    pub area_after: f64,
}

/// 孔选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HoleOptions {
    pub tolerance: f64,
    pub chord_tolerance: f64,
}

impl Default for HoleOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-6,
            chord_tolerance: 1e-6,
        }
    }
}

/* ───────────────────────── 通用工具 ───────────────────────── */

fn push_curve(brep: &mut Brep, curve: Curve) -> usize {
    let index = brep.curves.len();
    brep.curves.push(curve);
    index
}

fn push_vertex(brep: &mut Brep, point: Point3) -> usize {
    let index = brep.vertices.len();
    brep.vertices.push(Vertex {
        point,
        tolerance: brep.tolerance,
    });
    index
}

fn polyline_curve(points: Vec<Point3>, closed: bool) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points,
        closed,
    })
}

fn uv_polyline_curve(points: &[Uv], closed: bool) -> Curve {
    polyline_curve(
        points.iter().map(|point| uv_to_point3(*point)).collect(),
        closed,
    )
}

fn validate_result(brep: &Brep, operation: &'static str) -> OpsResult<()> {
    brep.validate().map_err(|errors| {
        OpsError::new(
            operation,
            format!("{operation} 生成的 Brep 未通过拓扑校验，已放弃结果：\n{errors}"),
        )
    })
}

/// 面编辑后的拓扑同步：按**活跃拓扑**重建 shells，并重算 flags。
///
/// 面编辑（trim/untrim/split/join/hole）只改目标面的 loop/trim/edge，不会重铺
/// 相邻面；因此结果可能变开放（新边界/孔边界/旧边界只被一侧使用）。本函数
/// 不做缝合，只保证拓扑自洽、不伪造闭合：
///
/// - 活跃引用只走 `faces → loops → trims → edges`；trim 历史里的孤儿
///   loop/trim/edge 不参与，否则 trim→untrim 恢复原环后会误判开放；
/// - 面按共享 edge 的连通分量归入 shell（同一 shell 的既有面仍归在一起）；
/// - `shell.closed` = 壳内每个面都有活跃 edge，且每条活跃 edge 恰好被 2 条
///   活跃 trim 使用（水密）；
/// - `flags.closed` = 所有 shell 都 closed（没有 shell 时为 false）；
/// - `flags.solid` = `flags.closed`：面编辑的输入是实体/闭合壳，全壳闭合即
///   实体（`validate` 只要求 solid ⇒ closed，这里给出更强的一致结果）。
fn synchronize_face_edit_topology(brep: &mut Brep) {
    if brep.shells.is_empty() {
        // 旧式单面 Brep（topology_complete=false）没有 shell：面编辑结果只能
        // 是开放曲面，保持 flags 一致地置 false，不凭空造壳。
        brep.flags.closed = false;
        brep.flags.solid = false;
        return;
    }
    let face_count = brep.faces.len();
    if face_count == 0 {
        brep.shells.clear();
        brep.flags.closed = false;
        brep.flags.solid = false;
        return;
    }

    // 活跃 edge 使用次数 + 每张面的活跃 edge 列表。
    let mut edge_uses = vec![0usize; brep.edges.len()];
    let mut face_edges: Vec<Vec<usize>> = vec![Vec::new(); face_count];
    for (face_index, face) in brep.faces.iter().enumerate() {
        for loop_index in &face.loops {
            let Some(loop_) = brep.loops.get(*loop_index) else {
                continue;
            };
            for trim_index in &loop_.trims {
                let Some(trim) = brep.trims.get(*trim_index) else {
                    continue;
                };
                let Some(edge) = trim.edge else {
                    continue;
                };
                if let Some(slot) = edge_uses.get_mut(edge) {
                    *slot += 1;
                    face_edges[face_index].push(edge);
                }
            }
        }
    }

    let mut parent: Vec<usize> = (0..face_count).collect();
    fn find(parent: &mut [usize], mut index: usize) -> usize {
        while parent[index] != index {
            parent[index] = parent[parent[index]];
            index = parent[index];
        }
        index
    }
    fn union(parent: &mut [usize], a: usize, b: usize) {
        let root_a = find(parent, a);
        let root_b = find(parent, b);
        if root_a != root_b {
            parent[root_b] = root_a;
        }
    }

    // 原有的 shell 分组先并起来：既有 shell 里的面仍应属于同一个壳。
    for shell in &brep.shells {
        let mut first = None;
        for face in &shell.faces {
            if *face >= face_count {
                continue;
            }
            match first {
                Some(root) => union(&mut parent, root, *face),
                None => first = Some(*face),
            }
        }
    }
    // 共享 edge 的面属于同一个壳（split 追加的新面靠这条规则并入原壳）。
    let mut edge_owner: HashMap<usize, usize> = HashMap::new();
    for (face_index, edges) in face_edges.iter().enumerate() {
        for edge in edges {
            if let Some(owner) = edge_owner.get(edge) {
                union(&mut parent, *owner, face_index);
            } else {
                edge_owner.insert(*edge, face_index);
            }
        }
    }

    let mut shell_of_root: HashMap<usize, usize> = HashMap::new();
    let mut shells: Vec<Shell> = Vec::new();
    for face_index in 0..face_count {
        let root = find(&mut parent, face_index);
        let shell_index = *shell_of_root.entry(root).or_insert_with(|| {
            shells.push(Shell {
                faces: Vec::new(),
                closed: false,
            });
            shells.len() - 1
        });
        shells[shell_index].faces.push(face_index);
    }
    for shell in &mut shells {
        let mut closed = true;
        let mut active_edge_total = 0usize;
        for face in &shell.faces {
            if face_edges[*face].is_empty() {
                // 面没有任何活跃 edge：无法证明它参与了闭合壳。
                closed = false;
            }
            for edge in &face_edges[*face] {
                active_edge_total += 1;
                if edge_uses[*edge] != 2 {
                    closed = false;
                }
            }
        }
        shell.closed = closed && active_edge_total > 0;
    }
    let all_closed = !shells.is_empty() && shells.iter().all(|shell| shell.closed);
    brep.shells = shells;
    brep.flags.closed = all_closed;
    brep.flags.solid = all_closed;
}

/// 记录面的自然域与 trim 历史。
fn record_face_attributes(
    brep: &mut Brep,
    face_index: usize,
    natural_domain: NaturalDomain,
    history: Option<Vec<Vec<usize>>>,
) {
    brep.ensure_face_attributes();
    let existing = brep.face_attributes[face_index].clone();
    let previous_history = existing.trim_history.clone();
    let original_loops = match (&previous_history, history) {
        (Some(previous), _) if !previous.original_loops.is_empty() => {
            previous.original_loops.clone()
        }
        (_, Some(loops)) => loops,
        _ => Vec::new(),
    };
    brep.face_attributes[face_index] = FaceAttributes {
        natural_domain: Some(natural_domain),
        trim_history: Some(TrimHistory {
            original_loops,
            natural_domain: Some(natural_domain),
        }),
    };
}

fn set_natural_domain(brep: &mut Brep, face_index: usize, domain: NaturalDomain) {
    brep.ensure_face_attributes();
    let mut attributes = brep.face_attributes[face_index].clone();
    attributes.natural_domain = Some(domain);
    attributes.trim_history = None;
    brep.face_attributes[face_index] = attributes;
}

/* ───────────────────────── 2D 切割 ───────────────────────── */

/// 切割线投影/清洗成开放 UV 折线。
fn cut_polyline(
    curve: &TrimCurve,
    surface: &Surface,
    tolerance: f64,
    chord_tolerance: f64,
) -> OpsResult<Vec<Uv>> {
    let closed_tolerance = chord_tolerance.max(tolerance) * 10.0;
    if let TrimCurve::Curve3d(curve3d) = curve {
        if curve_is_closed(curve3d, closed_tolerance)? {
            return Err(OpsError::new(
                "trim.closed-curve",
                "裁剪曲线是闭合环；面内孔请用 add_hole，trim 只接受开放切割线",
            ));
        }
    }
    let points: Vec<Uv> = match curve {
        TrimCurve::Uv(points) => {
            if points.len() >= 2 && distance(points[0], *points.last().unwrap()) <= closed_tolerance
            {
                return Err(OpsError::new(
                    "trim.closed-curve",
                    "裁剪 UV 折线首尾重合（闭合环）；面内孔请用 add_hole",
                ));
            }
            points.clone()
        }
        TrimCurve::Curve3d(curve3d) => {
            let report = project_curve_to_surface(
                curve3d,
                surface,
                &ProjectionOptions {
                    tolerance,
                    chord_tolerance,
                    ..ProjectionOptions::default()
                },
            )?;
            report.uv_points()
        }
    };
    let points = dedupe_polygon(&points, chord_tolerance.max(1e-12) * 0.1);
    if points.len() < 2 {
        return Err(OpsError::new(
            "trim.cut-curve",
            "裁剪曲线投影后少于 2 个 UV 点",
        ));
    }
    let simplified = crate::uv::simplify_open_polyline(&points, chord_tolerance.max(1e-12));
    if std::env::var("GEOM_OPS_DEBUG").is_ok() {
        let tail: Vec<Uv> = points.iter().rev().take(8).rev().copied().collect();
        eprintln!(
            "[dbg-cut] pts={} tail={tail:?} simplified={simplified:?}",
            points.len()
        );
    }
    if simplified.len() < 2 {
        return Err(OpsError::new("trim.cut-curve", "裁剪曲线简化后退化"));
    }
    Ok(simplified)
}

/// 一次切割在环上的交叉点。
#[derive(Clone, Copy, Debug)]
struct RingCross {
    /// 切割折线段下标。
    cut_segment: usize,
    /// 切割折线段内参数。
    cut_parameter: f64,
    /// 环边下标。
    edge: usize,
    /// 环边内参数。
    edge_parameter: f64,
    point: Uv,
}

/// 用开放折线把简单多边形切成两块，并返回（切割线左侧、右侧、切割链）。
fn split_polygon_by_cut(
    polygon: &[Uv],
    cut: &[Uv],
    tolerance: f64,
) -> OpsResult<(Vec<Uv>, Vec<Uv>, Vec<Uv>)> {
    let polygon = clean_polygon(polygon, tolerance);
    if polygon.len() < 3 {
        return Err(OpsError::new("trim.polygon", "面外环退化，无法裁剪"));
    }
    if cut.len() < 2 {
        return Err(OpsError::new("trim.cut-curve", "切割线少于 2 个点"));
    }
    let mut crosses: Vec<RingCross> = Vec::new();
    for cut_segment in 0..cut.len() - 1 {
        for edge in 0..polygon.len() {
            let next = (edge + 1) % polygon.len();
            if let Some(hit) = segment_cross(
                cut[cut_segment],
                cut[cut_segment + 1],
                polygon[edge],
                polygon[next],
                tolerance,
            ) {
                crosses.push(RingCross {
                    cut_segment,
                    cut_parameter: hit.t,
                    edge,
                    edge_parameter: hit.s,
                    point: hit.point,
                });
            }
        }
    }
    // 去重：同一点可能因为切割线穿过环顶点/同段重复命中而出现多次。
    crosses.sort_by(|first, second| {
        (first.cut_segment as f64 + first.cut_parameter)
            .partial_cmp(&(second.cut_segment as f64 + second.cut_parameter))
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let mut unique: Vec<RingCross> = Vec::new();
    for cross in crosses {
        if unique.last().map_or(true, |last| {
            distance(last.point, cross.point) > tolerance * 10.0
        }) {
            unique.push(cross);
        }
    }
    if unique.len() < 2 {
        return Err(OpsError::new(
            "trim.no-intersection",
            format!(
                "裁剪曲线与面外环没有足够的交点（实际 {} 个，需要 2 个）",
                unique.len()
            ),
        ));
    }
    if unique.len() > 2 {
        return Err(OpsError::new(
            "trim.multiple-intersections",
            format!(
                "裁剪曲线与面外环有 {} 个交点（多分支），M4.1 只支持 2 个交点的简单裁剪",
                unique.len()
            ),
        ));
    }
    let first = unique[0];
    let second = unique[1];

    // 切割链：A → B（沿切割线方向，包含中间顶点）。
    let mut chain = vec![first.point];
    for (vertex, point) in cut
        .iter()
        .enumerate()
        .take(second.cut_segment + 1)
        .skip(first.cut_segment + 1)
    {
        if vertex < second.cut_segment || second.cut_parameter > 0.0 {
            chain.push(*point);
        }
    }
    chain.push(second.point);
    let chain = crate::uv::simplify_open_polyline(
        &dedupe_polygon(&chain, tolerance * 0.1),
        tolerance * 0.1,
    );
    if chain.len() < 2 {
        return Err(OpsError::new(
            "trim.cut-chain",
            "切割链退化（交点重合），无法构造裁剪边界",
        ));
    }

    // 把交点插入环（按边内参数排序）。
    let mut ring: Vec<Uv> = Vec::with_capacity(polygon.len() + 2);
    for (edge, point) in polygon.iter().enumerate() {
        ring.push(*point);
        let mut on_edge: Vec<&RingCross> =
            unique.iter().filter(|cross| cross.edge == edge).collect();
        on_edge.sort_by(|first, second| {
            first
                .edge_parameter
                .partial_cmp(&second.edge_parameter)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        for cross in on_edge {
            if ring
                .last()
                .map_or(true, |last| distance(*last, cross.point) > tolerance * 0.1)
            {
                ring.push(cross.point);
            }
        }
    }
    let ring = dedupe_polygon(&ring, tolerance * 0.1);
    let index_a = find_ring_point(&ring, first.point, tolerance * 10.0)
        .ok_or_else(|| OpsError::new("trim.ring", "交点 A 没有落入重建后的环"))?;
    let index_b = find_ring_point(&ring, second.point, tolerance * 10.0)
        .ok_or_else(|| OpsError::new("trim.ring", "交点 B 没有落入重建后的环"))?;
    if index_a == index_b {
        return Err(OpsError::new(
            "trim.intersection-degenerate",
            "两个交点落在环的同一位置，无法裁剪",
        ));
    }
    let arc_a = cyclic_arc(&ring, index_a, index_b);
    let arc_b = cyclic_arc(&ring, index_b, index_a);
    let reversed_chain: Vec<Uv> = chain.iter().rev().copied().collect();

    // 方案 1：A→B 沿外环，B→A 沿切割链。
    let mut forward = arc_a;
    if reversed_chain.len() > 2 {
        forward.extend_from_slice(&reversed_chain[1..reversed_chain.len() - 1]);
    }
    // 方案 2：B→A 沿外环，A→B 沿切割链。
    let mut backward = arc_b;
    if chain.len() > 2 {
        backward.extend_from_slice(&chain[1..chain.len() - 1]);
    }
    let forward = clean_polygon(&forward, tolerance * 0.1);
    let backward = clean_polygon(&backward, tolerance * 0.1);
    if forward.len() < 3 || backward.len() < 3 {
        return Err(OpsError::new(
            "trim.result",
            "裁剪得到的面区域退化（少于 3 个顶点）",
        ));
    }

    // 用切割链左侧探针判定两块区域。
    let scale = polygon_scale(&polygon);
    let probe_epsilon = (scale * 1e-6).max(tolerance * 100.0);
    let mut sides: Option<(Vec<Uv>, Vec<Uv>)> = None;
    for factor in [1.0, 10.0, 100.0] {
        if let Some(probe) = left_probe(&chain, probe_epsilon * factor) {
            let in_forward = point_in_polygon(probe, &forward);
            let in_backward = point_in_polygon(probe, &backward);
            if in_forward != in_backward {
                sides = Some(if in_forward {
                    (forward.clone(), backward.clone())
                } else {
                    (backward.clone(), forward.clone())
                });
                break;
            }
        }
    }
    let Some((left, right)) = sides else {
        return Err(OpsError::new(
            "trim.side-ambiguous",
            "无法判定切割线左侧/右侧区域（可能相切或数值退化）",
        ));
    };
    Ok((left, right, chain))
}

fn find_ring_point(ring: &[Uv], point: Uv, tolerance: f64) -> Option<usize> {
    ring.iter()
        .position(|candidate| distance(*candidate, point) <= tolerance)
}

/// 环上从 `start` 到 `end` 的闭合弧（含两端）。
fn cyclic_arc(ring: &[Uv], start: usize, end: usize) -> Vec<Uv> {
    let mut result = Vec::new();
    let mut index = start;
    loop {
        result.push(ring[index]);
        if index == end {
            break;
        }
        index = (index + 1) % ring.len();
    }
    result
}

fn polygon_scale(polygon: &[Uv]) -> f64 {
    match crate::uv::bounding_box(polygon) {
        Some((minimum, maximum)) => distance(minimum, maximum).max(1.0),
        None => 1.0,
    }
}

/// 切割链左侧一点（取最长线段的中点沿左法向偏移）。
fn left_probe(chain: &[Uv], epsilon: f64) -> Option<Uv> {
    if chain.len() < 2 {
        return None;
    }
    let mut best = 0usize;
    let mut best_length = -1.0;
    for index in 0..chain.len() - 1 {
        let length = distance(chain[index], chain[index + 1]);
        if length > best_length {
            best_length = length;
            best = index;
        }
    }
    if best_length <= 0.0 {
        return None;
    }
    let direction = sub(chain[best + 1], chain[best]);
    let length = crate::uv::norm(direction);
    if length <= 0.0 {
        return None;
    }
    let normal = [-direction[1] / length, direction[0] / length];
    let middle = lerp(chain[best], chain[best + 1], 0.5);
    Some([
        middle[0] + normal[0] * epsilon,
        middle[1] + normal[1] * epsilon,
    ])
}

/* ───────────────────────── 边/环构建 ───────────────────────── */

fn normalise_orientation(polygon: &mut [Uv], kind: LoopKind) {
    match kind {
        LoopKind::Outer => crate::uv::make_counter_clockwise(polygon),
        LoopKind::Inner => crate::uv::make_clockwise(polygon),
    }
}

/// 一段 3D 边界：2D 曲线 + 3D 曲线 + 边 + trim。
fn push_boundary_segment(
    brep: &mut Brep,
    surface: &Surface,
    from: Uv,
    to: Uv,
    chord_tolerance: f64,
    tolerance: f64,
) -> OpsResult<usize> {
    let curve_2d = push_curve(brep, uv_polyline_curve(&[from, to], false));
    let mut points_3d = sample_surface_segment(surface, from, to, chord_tolerance)?;
    points_3d = dedupe_points_3d(&points_3d, tolerance * 1e-3);
    if points_3d.len() < 2 {
        return Err(OpsError::new(
            "trim.boundary",
            "边界段 3D 采样后退化（曲面求值点重合）",
        ));
    }
    let curve_3d = push_curve(brep, polyline_curve(points_3d.clone(), false));
    let vertex_start = push_vertex(brep, points_3d[0]);
    let vertex_end = push_vertex(brep, *points_3d.last().unwrap());
    let edge = brep.edges.len();
    brep.edges.push(geom_core::Edge {
        curve: curve_3d,
        vertex_start: Some(vertex_start),
        vertex_end: Some(vertex_end),
        tolerance: brep.tolerance,
        domain: None,
    });
    let trim = brep.trims.len();
    brep.trims.push(Trim {
        curve_2d: Some(curve_2d),
        curve_3d: Some(curve_3d),
        edge: Some(edge),
        reversed: false,
        tolerance,
        start: None,
        end: None,
    });
    Ok(trim)
}

fn dedupe_points_3d(points: &[Point3], tolerance: f64) -> Vec<Point3> {
    let mut result: Vec<Point3> = Vec::new();
    for point in points {
        if result
            .last()
            .map_or(true, |last| last.distance_to(*point) > tolerance)
        {
            result.push(*point);
        }
    }
    result
}

/// split 时两张面共享的切割边。
struct SharedCut {
    chain: Vec<Uv>,
    edge: usize,
    curve_3d: usize,
}

fn build_shared_cut(
    brep: &mut Brep,
    surface: &Surface,
    chain: &[Uv],
    chord_tolerance: f64,
    tolerance: f64,
) -> OpsResult<SharedCut> {
    let mut points_3d: Vec<Point3> = Vec::new();
    for window in chain.windows(2) {
        let segment = sample_surface_segment(surface, window[0], window[1], chord_tolerance)?;
        for point in segment {
            if points_3d
                .last()
                .map_or(true, |last| last.distance_to(point) > tolerance * 1e-3)
            {
                points_3d.push(point);
            }
        }
    }
    if points_3d.len() < 2 {
        return Err(OpsError::new(
            "split.shared-edge",
            "共享切割边的 3D 采样退化",
        ));
    }
    let curve_3d = push_curve(brep, polyline_curve(points_3d.clone(), false));
    let vertex_start = push_vertex(brep, points_3d[0]);
    let vertex_end = push_vertex(brep, *points_3d.last().unwrap());
    let edge = brep.edges.len();
    brep.edges.push(geom_core::Edge {
        curve: curve_3d,
        vertex_start: Some(vertex_start),
        vertex_end: Some(vertex_end),
        tolerance: brep.tolerance,
        domain: None,
    });
    Ok(SharedCut {
        chain: chain.to_vec(),
        edge,
        curve_3d,
    })
}

fn add_shared_trim(brep: &mut Brep, shared: &SharedCut, forward: bool, tolerance: f64) -> usize {
    let usage: Vec<Uv> = if forward {
        shared.chain.clone()
    } else {
        shared.chain.iter().rev().copied().collect()
    };
    let curve_2d = push_curve(brep, uv_polyline_curve(&usage, false));
    let trim = brep.trims.len();
    brep.trims.push(Trim {
        curve_2d: Some(curve_2d),
        curve_3d: Some(shared.curve_3d),
        edge: Some(shared.edge),
        reversed: !forward,
        tolerance,
        start: None,
        end: None,
    });
    trim
}

/// 共享链在多边形里的连续出现位置。
fn find_shared_run(polygon: &[Uv], chain: &[Uv], tolerance: f64) -> Option<(usize, bool)> {
    if chain.len() < 2 || polygon.len() < chain.len() {
        return None;
    }
    for forward in [true, false] {
        let reference: Vec<Uv> = if forward {
            chain.to_vec()
        } else {
            chain.iter().rev().copied().collect()
        };
        for start in 0..polygon.len() {
            let mut matches = true;
            for (offset, expected) in reference.iter().enumerate() {
                let candidate = polygon[(start + offset) % polygon.len()];
                if distance(candidate, *expected) > tolerance {
                    matches = false;
                    break;
                }
            }
            if matches {
                return Some((start, forward));
            }
        }
    }
    None
}

fn rotate_left(polygon: &mut [Uv], start: usize) {
    let length = polygon.len();
    polygon.rotate_left(start % length);
}

/// 由 UV 多边形构建一个环（可选注入共享切割边）。
fn build_loop_from_polygon(
    brep: &mut Brep,
    surface: &Surface,
    polygon: &[Uv],
    kind: LoopKind,
    shared: Option<&SharedCut>,
    chord_tolerance: f64,
    tolerance: f64,
) -> OpsResult<usize> {
    let mut polygon = clean_polygon(polygon, tolerance);
    if polygon.len() < 3 {
        return Err(OpsError::new("trim.result", "结果环少于 3 个顶点"));
    }
    normalise_orientation(&mut polygon, kind);
    let mut trims = Vec::new();
    let mut start_segment = 0usize;
    if let Some(shared) = shared {
        let (start, forward) = find_shared_run(&polygon, &shared.chain, tolerance * 10.0)
            .ok_or_else(|| {
                OpsError::new(
                    "split.shared-edge",
                    "结果环里找不到共享切割链（参数多边形与切割链不一致）",
                )
            })?;
        rotate_left(&mut polygon, start);
        let segments = shared.chain.len() - 1;
        if segments >= polygon.len() {
            return Err(OpsError::new(
                "split.shared-edge",
                "共享切割链覆盖了整个环，面退化",
            ));
        }
        trims.push(add_shared_trim(brep, shared, forward, tolerance));
        start_segment = segments;
    }
    for segment in start_segment..polygon.len() {
        let from = polygon[segment];
        let to = polygon[(segment + 1) % polygon.len()];
        trims.push(push_boundary_segment(
            brep,
            surface,
            from,
            to,
            chord_tolerance,
            tolerance,
        )?);
    }
    if trims.is_empty() {
        return Err(OpsError::new("trim.result", "结果环没有 trim"));
    }
    let loop_index = brep.loops.len();
    brep.loops.push(Loop { kind, trims });
    Ok(loop_index)
}

/// 由 UV 多边形构建一个**独立**外环（没有共享切割边）。
///
/// 供 [`crate::surface_shape::planar_face_from_polygon`] 复用：平面多边形建面
/// 与 trim/join 的环构造必须走同一条 3D/2D 曲线生成路径，否则 3D 边与 pcurve
/// 会在接缝处出现微小错位。
pub(crate) fn build_standalone_loop(
    brep: &mut Brep,
    surface: &Surface,
    polygon: &[Uv],
    kind: LoopKind,
    chord_tolerance: f64,
    tolerance: f64,
) -> OpsResult<usize> {
    build_loop_from_polygon(
        brep,
        surface,
        polygon,
        kind,
        None,
        chord_tolerance,
        tolerance,
    )
}

/// 构建完整面（单个外环 + 可选内环）。
#[allow(clippy::too_many_arguments)]
fn build_face(
    brep: &mut Brep,
    surface_index: usize,
    surface: &Surface,
    outer: &[Uv],
    inner: &[Vec<Uv>],
    surface_reversed: bool,
    shared: Option<&SharedCut>,
    chord_tolerance: f64,
    tolerance: f64,
) -> OpsResult<usize> {
    let outer_loop = build_loop_from_polygon(
        brep,
        surface,
        outer,
        LoopKind::Outer,
        shared,
        chord_tolerance,
        tolerance,
    )?;
    let mut loops = vec![outer_loop];
    for hole in inner {
        loops.push(build_loop_from_polygon(
            brep,
            surface,
            hole,
            LoopKind::Inner,
            None,
            chord_tolerance,
            tolerance,
        )?);
    }
    let face_index = brep.faces.len();
    brep.faces.push(Face {
        surface: surface_index,
        loops,
        reversed: surface_reversed,
    });
    Ok(face_index)
}

/* ───────────────────────── trim / untrim ───────────────────────── */

/// 闭合裁剪曲线在 UV 平面的多边形（若输入是闭合环）。
///
/// 闭合裁剪按“区域”解释：`TrimSide::Left` 保留区域内部（结果面 = 区域），
/// `TrimSide::Right` 保留区域外部（区域变成面的内环）。闭合曲线必须完全在
/// 面内且与外环有间隙；跨越外环的闭合布尔留到 M4.3。
fn closed_trim_polygon(
    curve: &TrimCurve,
    surface: &Surface,
    tolerance: f64,
    chord_tolerance: f64,
) -> OpsResult<Option<Vec<Uv>>> {
    let closed_tolerance = tolerance.max(chord_tolerance) * 10.0;
    let mut points = match curve {
        TrimCurve::Curve3d(curve3d) => {
            if !curve_is_closed(curve3d, closed_tolerance)? {
                return Ok(None);
            }
            project_curve_to_surface(
                curve3d,
                surface,
                &ProjectionOptions {
                    tolerance,
                    chord_tolerance,
                    ..ProjectionOptions::default()
                },
            )?
            .uv_points()
        }
        TrimCurve::Uv(points) => {
            if points.len() < 2 || distance(points[0], *points.last().unwrap()) > closed_tolerance {
                return Ok(None);
            }
            points.clone()
        }
    };
    points = dedupe_polygon(&points, chord_tolerance.max(1e-12));
    while points.len() > 1 && distance(points[0], *points.last().unwrap()) <= chord_tolerance {
        points.pop();
    }
    let points = clean_polygon(&points, chord_tolerance.max(1e-12));
    if points.len() < 3 {
        return Err(OpsError::new(
            "trim.closed-degenerate",
            "闭合裁剪曲线投影后不足 3 个 UV 点",
        ));
    }
    Ok(Some(points))
}

/// 用开放曲线裁剪面，保留 [`TrimOptions::side`] 指定的一侧。
///
/// 返回新的 `Brep`（原面被替换；原环/边对象保留为孤儿以支持 untrim 恢复）。
/// 失败情形：无交点、交点多于 2 个（多分支）、切割曲线闭合、切割线相切、
/// 结果退化、拓扑校验失败。
pub fn trim_face(
    brep: &Brep,
    face_index: usize,
    curve: &TrimCurve,
    options: &TrimOptions,
) -> OpsResult<Brep> {
    let face = brep.faces.get(face_index).ok_or_else(|| {
        OpsError::new(
            "face.index",
            format!(
                "面索引 {face_index} 越界（faces 表长度 {}）",
                brep.faces.len()
            ),
        )
    })?;
    let surface_index = face.surface;
    let surface =
        brep.surfaces.get(surface_index).cloned().ok_or_else(|| {
            OpsError::new("face.surface", format!("面 {face_index} 的曲面索引越界"))
        })?;
    if face.loops.len() != 1 {
        return Err(OpsError::new(
            "trim.inner-loops",
            format!(
                "面 {face_index} 带内环（{} 个环），M4.1 trim 只支持无孔面；请先 untrim 或用 add_hole 重新加孔",
                face.loops.len()
            ),
        ));
    }
    let tolerance = options.tolerance.max(1e-12);
    let chord_tolerance = options.chord_tolerance.max(1e-12);
    let natural = face_natural_domain(brep, face_index, chord_tolerance)?;
    let original_loops = vec![face.loops.clone()];
    let outer = face_outer_uv_loop(brep, face_index, chord_tolerance)?.points;

    // 闭合裁剪：按区域解释 Left=保留内部、Right=保留外部（内环）。
    if let Some(region) = closed_trim_polygon(curve, &surface, tolerance, chord_tolerance)? {
        let region_tolerance = chord_tolerance.max(tolerance);
        if !point_in_polygon(region[0], &outer) {
            return Err(OpsError::new(
                "trim.closed-outside",
                "闭合裁剪曲线不在面外环内部",
            ));
        }
        if polygons_cross_transversally(&region, &outer, region_tolerance) {
            return Err(OpsError::new(
                "trim.closed-crosses-outer",
                "闭合裁剪曲线跨越面外环；M4.1 暂不支持闭合曲线与面的交/差布尔",
            ));
        }
        let clearance = polygon_boundary_distance(&region, &outer);
        if clearance <= region_tolerance {
            return Err(OpsError::new(
                "trim.closed-tangent-outer",
                format!("闭合裁剪曲线与外环相切/间隙过小（最小距离 {clearance}）"),
            ));
        }
        let mut brep = brep.clone();
        let surface = brep
            .surfaces
            .get(surface_index)
            .cloned()
            .ok_or_else(|| OpsError::new("face.surface", "面曲面索引越界"))?;
        match options.side {
            TrimSide::Left => {
                let outer_loop = build_loop_from_polygon(
                    &mut brep,
                    &surface,
                    &region,
                    LoopKind::Outer,
                    None,
                    chord_tolerance,
                    tolerance,
                )?;
                brep.faces[face_index].loops = vec![outer_loop];
            }
            TrimSide::Right => {
                let inner_loop = build_loop_from_polygon(
                    &mut brep,
                    &surface,
                    &region,
                    LoopKind::Inner,
                    None,
                    chord_tolerance,
                    tolerance,
                )?;
                brep.faces[face_index].loops.push(inner_loop);
            }
        }
        record_face_attributes(&mut brep, face_index, natural, Some(original_loops));
        synchronize_face_edit_topology(&mut brep);
        validate_result(&brep, "trim")?;
        return Ok(brep);
    }

    let cut = cut_polyline(curve, &surface, tolerance, chord_tolerance)?;
    let (left, right, _) = split_polygon_by_cut(&outer, &cut, chord_tolerance)?;
    let polygon = match options.side {
        TrimSide::Left => left,
        TrimSide::Right => right,
    };

    let mut brep = brep.clone();
    let new_loop = build_loop_from_polygon(
        &mut brep,
        &surface,
        &polygon,
        LoopKind::Outer,
        None,
        chord_tolerance,
        tolerance,
    )?;
    brep.faces[face_index].loops = vec![new_loop];
    record_face_attributes(&mut brep, face_index, natural, Some(original_loops));
    synchronize_face_edit_topology(&mut brep);
    validate_result(&brep, "trim")?;
    Ok(brep)
}

/// 恢复面到自然域：去掉内环与裁剪，保留底层曲面。
///
/// 优先用 trim 历史里的原外环精确恢复；否则用自然域矩形重建。两者都不可用时
/// 报 `untrim.no-domain`。
pub fn untrim_face(brep: &Brep, face_index: usize, tolerance: f64) -> OpsResult<UntrimReport> {
    let face = brep.faces.get(face_index).ok_or_else(|| {
        OpsError::new(
            "face.index",
            format!(
                "面索引 {face_index} 越界（faces 表长度 {}）",
                brep.faces.len()
            ),
        )
    })?;
    let chord_tolerance = (tolerance * 1e-3).max(1e-6);
    let area_before = face_area(brep, face_index, tolerance)?;
    let natural = face_natural_domain(brep, face_index, chord_tolerance)?;
    let history_outer = brep
        .face_attributes(face_index)
        .and_then(|attributes| attributes.trim_history.as_ref())
        .and_then(|history| {
            history
                .original_loops
                .iter()
                .flatten()
                .copied()
                .find(|loop_index| {
                    brep.loops
                        .get(*loop_index)
                        .map(|loop_| loop_.kind == LoopKind::Outer)
                        .unwrap_or(false)
                })
        });

    let surface_index = face.surface;
    let reversed = face.reversed;
    let mut brep = brep.clone();
    let surface = brep
        .surfaces
        .get(surface_index)
        .cloned()
        .ok_or_else(|| OpsError::new("face.surface", "面曲面索引越界"))?;
    let restored_from_history;
    let new_loop = if let Some(loop_index) = history_outer {
        restored_from_history = true;
        loop_index
    } else {
        restored_from_history = false;
        let polygon = vec![
            [natural.u[0], natural.v[0]],
            [natural.u[1], natural.v[0]],
            [natural.u[1], natural.v[1]],
            [natural.u[0], natural.v[1]],
        ];
        build_loop_from_polygon(
            &mut brep,
            &surface,
            &polygon,
            LoopKind::Outer,
            None,
            chord_tolerance,
            tolerance,
        )?
    };
    brep.faces[face_index].loops = vec![new_loop];
    brep.faces[face_index].reversed = reversed;
    brep.faces[face_index].surface = surface_index;
    set_natural_domain(&mut brep, face_index, natural);
    synchronize_face_edit_topology(&mut brep);
    validate_result(&brep, "untrim")?;
    let area_after = face_area(&brep, face_index, tolerance)?;
    Ok(UntrimReport {
        brep,
        face: face_index,
        natural_domain: natural,
        area_before,
        area_after,
        restored_from_history,
    })
}

/* ───────────────────────── split ───────────────────────── */

/// 按等参线或投影曲线把一张面切成两张，返回共享切割边的两张面。
pub fn split_face(
    brep: &Brep,
    face_index: usize,
    spec: &SplitSpec,
    options: &SplitOptions,
) -> OpsResult<SplitReport> {
    let face = brep.faces.get(face_index).ok_or_else(|| {
        OpsError::new(
            "face.index",
            format!(
                "面索引 {face_index} 越界（faces 表长度 {}）",
                brep.faces.len()
            ),
        )
    })?;
    let surface_index = face.surface;
    let reversed = face.reversed;
    let surface =
        brep.surfaces.get(surface_index).cloned().ok_or_else(|| {
            OpsError::new("face.surface", format!("面 {face_index} 的曲面索引越界"))
        })?;
    if face.loops.len() != 1 {
        return Err(OpsError::new(
            "split.inner-loops",
            format!("面 {face_index} 带内环，M4.1 split 只支持无孔面"),
        ));
    }
    let tolerance = options.tolerance.max(1e-12);
    let chord_tolerance = options.chord_tolerance.max(1e-12);
    let outer = face_outer_uv_loop(brep, face_index, chord_tolerance)?.points;
    let cut = match spec {
        SplitSpec::Isoparametric {
            direction,
            parameter,
        } => isoparametric_cut(&outer, *direction, *parameter, chord_tolerance)?,
        SplitSpec::Curve3d(curve) => cut_polyline(
            &TrimCurve::Curve3d(curve.clone()),
            &surface,
            tolerance,
            chord_tolerance,
        )?,
        SplitSpec::Uv(points) => cut_polyline(
            &TrimCurve::Uv(points.clone()),
            &surface,
            tolerance,
            chord_tolerance,
        )?,
    };
    let (left, right, chain) = split_polygon_by_cut(&outer, &cut, chord_tolerance)?;
    if left.len() < 3 || right.len() < 3 {
        return Err(OpsError::new(
            "split.degenerate",
            "切割得到的面少于 3 个顶点",
        ));
    }
    let domain_left = natural_domain_from_polygon(&left)
        .ok_or_else(|| OpsError::new("split.domain", "切割得到的面域退化（左侧）"))?;
    let domain_right = natural_domain_from_polygon(&right)
        .ok_or_else(|| OpsError::new("split.domain", "切割得到的面域退化（右侧）"))?;

    let mut brep = brep.clone();
    let shared = build_shared_cut(&mut brep, &surface, &chain, chord_tolerance, tolerance)?;
    let appended_a = build_face(
        &mut brep,
        surface_index,
        &surface,
        &left,
        &[],
        reversed,
        Some(&shared),
        chord_tolerance,
        tolerance,
    )?;
    let appended_b = build_face(
        &mut brep,
        surface_index,
        &surface,
        &right,
        &[],
        reversed,
        Some(&shared),
        chord_tolerance,
        tolerance,
    )?;
    // 把追加的两张面搬回目标位置：原面被第一张替换，第二张追加到末尾。
    let face_a_object = brep.faces.remove(appended_a);
    let face_b_index = if appended_b > appended_a {
        appended_b - 1
    } else {
        appended_b
    };
    let face_b_object = brep.faces.remove(face_b_index);
    brep.faces[face_index] = face_a_object;
    let face_b_result = brep.faces.len();
    brep.faces.push(face_b_object);
    brep.ensure_face_attributes();
    brep.face_attributes[face_index] = FaceAttributes {
        natural_domain: Some(domain_left),
        trim_history: None,
    };
    brep.face_attributes[face_b_result] = FaceAttributes {
        natural_domain: Some(domain_right),
        trim_history: None,
    };
    synchronize_face_edit_topology(&mut brep);
    validate_result(&brep, "split")?;
    Ok(SplitReport {
        brep,
        face_a: face_index,
        face_b: face_b_result,
        shared_edge: shared.edge,
    })
}

fn isoparametric_cut(
    polygon: &[Uv],
    direction: SplitDirection,
    parameter: f64,
    tolerance: f64,
) -> OpsResult<Vec<Uv>> {
    if !parameter.is_finite() {
        return Err(OpsError::new("split.parameter", "等参线参数必须是有限数"));
    }
    let (minimum, maximum) = crate::uv::bounding_box(polygon)
        .ok_or_else(|| OpsError::new("split.polygon", "面外环为空，无法做等参线切割"))?;
    let (low, high, margin) = match direction {
        SplitDirection::U => (minimum[0], maximum[0], (maximum[1] - minimum[1]).max(1.0)),
        SplitDirection::V => (minimum[1], maximum[1], (maximum[0] - minimum[0]).max(1.0)),
    };
    let span = high - low;
    if span <= 0.0 || !span.is_finite() {
        return Err(OpsError::new(
            "split.parameter-range",
            "面在该方向上的参数范围退化，无法切割",
        ));
    }
    let epsilon = (span * 1e-9).max(tolerance);
    if parameter <= low + epsilon || parameter >= high - epsilon {
        return Err(OpsError::new(
            "split.parameter-range",
            format!("等参线参数 {parameter} 必须严格位于面参数范围 ({low}, {high}) 内"),
        ));
    }
    let cut = match direction {
        SplitDirection::U => vec![
            [parameter, minimum[1] - margin],
            [parameter, maximum[1] + margin],
        ],
        SplitDirection::V => vec![
            [minimum[0] - margin, parameter],
            [maximum[0] + margin, parameter],
        ],
    };
    Ok(cut)
}

/* ───────────────────────── join ───────────────────────── */

/// 合并共边、同曲面的两张面。
pub fn join_faces(brep: &Brep, a: usize, b: usize, tolerance: f64) -> OpsResult<JoinReport> {
    if a == b {
        return Err(OpsError::new("join.same-face", "不能把面与自身合并"));
    }
    let face_a = brep
        .faces
        .get(a)
        .ok_or_else(|| OpsError::new("face.index", format!("面索引 {a} 越界")))?;
    let face_b = brep
        .faces
        .get(b)
        .ok_or_else(|| OpsError::new("face.index", format!("面索引 {b} 越界")))?;
    let surface_a = brep
        .surfaces
        .get(face_a.surface)
        .ok_or_else(|| OpsError::new("face.surface", format!("面 {a} 的曲面索引越界")))?;
    let surface_b = brep
        .surfaces
        .get(face_b.surface)
        .ok_or_else(|| OpsError::new("face.surface", format!("面 {b} 的曲面索引越界")))?;
    if surface_a != surface_b {
        return Err(OpsError::new(
            "join.surface-mismatch",
            "join 要求两张面使用同一底层曲面（M4.1 不支持重新拟合曲面）",
        ));
    }
    if face_a.reversed != face_b.reversed {
        return Err(OpsError::new(
            "join.orientation",
            "join 要求两张面方向一致（face.reversed 不同）",
        ));
    }
    if face_a.loops.len() != 1 || face_b.loops.len() != 1 {
        return Err(OpsError::new(
            "join.inner-loops",
            "join 只支持无孔面（内环会让共享边判定歧义）",
        ));
    }
    let chord_tolerance = (tolerance * 1e-3).max(1e-6);
    let polygon_a = face_outer_uv_loop(brep, a, chord_tolerance)?.points;
    let polygon_b = face_outer_uv_loop(brep, b, chord_tolerance)?.points;
    let merged = merge_along_shared_chain(&polygon_a, &polygon_b, tolerance)?;
    let area_before = face_area(brep, a, tolerance)? + face_area(brep, b, tolerance)?;
    let merged_area = polygon_area(&merged);
    let scale = polygon_scale(&merged).max(1.0);
    let area_tolerance = (area_before.abs().max(1.0) * 1e-8).max(tolerance * scale * 8.0);
    if (merged_area - area_before).abs() > area_tolerance {
        return Err(OpsError::new(
            "join.area-mismatch",
            format!(
                "合并后面积 {merged_area} 与两张面面积和 {area_before} 不一致（差 {}，容差 {area_tolerance}）",
                (merged_area - area_before).abs()
            ),
        ));
    }

    let surface_index = face_a.surface;
    let reversed = face_a.reversed;
    let mut brep = brep.clone();
    let surface = brep
        .surfaces
        .get(surface_index)
        .cloned()
        .ok_or_else(|| OpsError::new("face.surface", "面曲面索引越界"))?;
    let new_loop = build_loop_from_polygon(
        &mut brep,
        &surface,
        &merged,
        LoopKind::Outer,
        None,
        chord_tolerance,
        tolerance,
    )?;
    let merged_domain = natural_domain_from_polygon(&merged)
        .ok_or_else(|| OpsError::new("join.domain", "合并后的面域退化，无法记录自然域"))?;
    let keep = a.min(b);
    let remove = a.max(b);
    brep.faces[keep].loops = vec![new_loop];
    brep.faces[keep].surface = surface_index;
    brep.faces[keep].reversed = reversed;
    remove_face(&mut brep, remove)?;
    set_natural_domain(&mut brep, keep, merged_domain);
    synchronize_face_edit_topology(&mut brep);
    validate_result(&brep, "join")?;
    let area_after = face_area(&brep, keep, tolerance)?;
    Ok(JoinReport {
        brep,
        face: keep,
        area_before,
        area_after,
    })
}

/// 沿反向重合的连续边链合并两个 CCW 多边形。
fn merge_along_shared_chain(first: &[Uv], second: &[Uv], tolerance: f64) -> OpsResult<Vec<Uv>> {
    let mut first = clean_polygon(first, tolerance);
    let mut second = clean_polygon(second, tolerance);
    if first.len() < 3 || second.len() < 3 {
        return Err(OpsError::new("join.polygon", "面外环少于 3 个点"));
    }
    crate::uv::make_counter_clockwise(&mut first);
    crate::uv::make_counter_clockwise(&mut second);
    let scale = polygon_scale(&first).max(polygon_scale(&second)).max(1.0);
    let match_tolerance = tolerance.max(scale * 1e-9);

    let mut shared: Vec<(usize, usize)> = Vec::new();
    for i in 0..first.len() {
        let a0 = first[i];
        let a1 = first[(i + 1) % first.len()];
        for j in 0..second.len() {
            let b0 = second[j];
            let b1 = second[(j + 1) % second.len()];
            if distance(a0, b1) <= match_tolerance && distance(a1, b0) <= match_tolerance {
                shared.push((i, j));
            }
        }
    }
    if shared.is_empty() {
        return Err(OpsError::new(
            "join.no-shared-edge",
            "两张面没有方向相反的重合边（G0 容差内），无法合并",
        ));
    }
    shared.sort_by_key(|(i, _)| *i);
    // 共享边必须在 first 上连续、在 second 上也连续（方向相反）。
    let n = first.len();
    let m = second.len();
    let (i0, j0) = shared[0];
    for (position, (i, j)) in shared.iter().enumerate() {
        let expected_i = (i0 + position) % n;
        let expected_j = (j0 + m - position) % m;
        if *i != expected_i || *j != expected_j {
            return Err(OpsError::new(
                "join.multiple-shared-chains",
                "共享边不是一段连续边链（多段/跳跃），M4.1 不支持",
            ));
        }
    }
    let count = shared.len();
    if count >= n || count >= m {
        return Err(OpsError::new(
            "join.shared-edge",
            "共享边覆盖了整张面，合并退化",
        ));
    }
    let start_b = (j0 + 1) % m;
    let count_b = m - count + 1;
    let start_a = (i0 + count + 1) % n;
    let count_a = n - count - 1;
    let mut merged: Vec<Uv> = Vec::with_capacity(count_a + count_b);
    for step in 0..count_b {
        merged.push(second[(start_b + step) % m]);
    }
    for step in 0..count_a {
        merged.push(first[(start_a + step) % n]);
    }
    let merged = clean_polygon(&merged, tolerance);
    if merged.len() < 3 {
        return Err(OpsError::new("join.result", "合并后多边形少于 3 个顶点"));
    }
    Ok(merged)
}

/// 从 Brep 删除一个面（同步收缩附加属性表与 shell 引用）。
fn remove_face(brep: &mut Brep, index: usize) -> OpsResult<()> {
    if index >= brep.faces.len() {
        return Err(OpsError::new(
            "face.index",
            format!("面索引 {index} 越界（faces 表长度 {}）", brep.faces.len()),
        ));
    }
    brep.faces.remove(index);
    if !brep.face_attributes.is_empty() {
        if index < brep.face_attributes.len() {
            brep.face_attributes.remove(index);
        }
        brep.face_attributes
            .resize(brep.faces.len(), FaceAttributes::default());
    }
    for shell in &mut brep.shells {
        shell.faces.retain(|face| *face != index);
        for face in &mut shell.faces {
            if *face > index {
                *face -= 1;
            }
        }
    }
    brep.shells.retain(|shell| !shell.faces.is_empty());
    if brep.shells.is_empty() {
        brep.flags.closed = false;
        brep.flags.solid = false;
    } else {
        brep.flags.closed = brep.shells.iter().all(|shell| shell.closed);
        brep.flags.solid = brep.flags.solid && brep.flags.closed;
    }
    Ok(())
}

/* ───────────────────────── explode ───────────────────────── */

/// 把 Brep 拆成每面一个独立、自包含的单面 Brep。
///
/// 每个结果 Brep 会重映射 surface/curve/trim/loop/edge/vertex 索引，跳过与其它
/// 面的共享；`trim_history` 因环下标已失效而清空，`naturalDomain` 保留。
pub fn explode(brep: &Brep) -> OpsResult<Vec<Brep>> {
    let mut result = Vec::with_capacity(brep.faces.len());
    for face_index in 0..brep.faces.len() {
        result.push(extract_face(brep, face_index)?);
    }
    Ok(result)
}

fn extract_face(brep: &Brep, face_index: usize) -> OpsResult<Brep> {
    let face = brep.faces.get(face_index).ok_or_else(|| {
        OpsError::new(
            "face.index",
            format!(
                "面索引 {face_index} 越界（faces 表长度 {}）",
                brep.faces.len()
            ),
        )
    })?;
    let surface = brep
        .surfaces
        .get(face.surface)
        .ok_or_else(|| OpsError::new("face.surface", format!("面 {face_index} 的曲面索引越界")))?;
    let mut extracted = Brep::new(brep.tolerance);
    extracted.flags.topology_complete = true;
    extracted.flags.solid = false;
    extracted.flags.closed = false;
    extracted.flags.periodic_u = brep.flags.periodic_u;
    extracted.flags.periodic_v = brep.flags.periodic_v;
    extracted.surfaces.push(surface.clone());

    let mut curve_map: HashMap<usize, usize> = HashMap::new();
    let mut vertex_map: HashMap<usize, usize> = HashMap::new();
    let mut edge_map: HashMap<usize, usize> = HashMap::new();
    let map_curve = |brep: &Brep,
                     extracted: &mut Brep,
                     map: &mut HashMap<usize, usize>,
                     index: usize|
     -> OpsResult<usize> {
        if let Some(mapped) = map.get(&index) {
            return Ok(*mapped);
        }
        let curve = brep
            .curves
            .get(index)
            .cloned()
            .ok_or_else(|| OpsError::new("curve.index", format!("曲线索引 {index} 越界")))?;
        let mapped = extracted.curves.len();
        extracted.curves.push(curve);
        map.insert(index, mapped);
        Ok(mapped)
    };
    let map_vertex = |brep: &Brep,
                      extracted: &mut Brep,
                      map: &mut HashMap<usize, usize>,
                      index: usize|
     -> OpsResult<usize> {
        if let Some(mapped) = map.get(&index) {
            return Ok(*mapped);
        }
        let vertex = brep
            .vertices
            .get(index)
            .cloned()
            .ok_or_else(|| OpsError::new("vertex.index", format!("顶点索引 {index} 越界")))?;
        let mapped = extracted.vertices.len();
        extracted.vertices.push(vertex);
        map.insert(index, mapped);
        Ok(mapped)
    };
    let map_edge = |brep: &Brep,
                    extracted: &mut Brep,
                    map: &mut HashMap<usize, usize>,
                    curve_map: &mut HashMap<usize, usize>,
                    vertex_map: &mut HashMap<usize, usize>,
                    index: usize|
     -> OpsResult<usize> {
        if let Some(mapped) = map.get(&index) {
            return Ok(*mapped);
        }
        let edge = brep
            .edges
            .get(index)
            .cloned()
            .ok_or_else(|| OpsError::new("edge.index", format!("边索引 {index} 越界")))?;
        let curve = map_curve(brep, extracted, curve_map, edge.curve)?;
        let vertex_start = edge
            .vertex_start
            .map(|vertex| map_vertex(brep, extracted, vertex_map, vertex))
            .transpose()?;
        let vertex_end = edge
            .vertex_end
            .map(|vertex| map_vertex(brep, extracted, vertex_map, vertex))
            .transpose()?;
        let mapped = extracted.edges.len();
        extracted.edges.push(geom_core::Edge {
            curve,
            vertex_start,
            vertex_end,
            tolerance: edge.tolerance,
            domain: edge.domain,
        });
        map.insert(index, mapped);
        Ok(mapped)
    };

    let mut loops = Vec::with_capacity(face.loops.len());
    for (position, loop_index) in face.loops.iter().enumerate() {
        let loop_ = brep.loops.get(*loop_index).ok_or_else(|| {
            OpsError::new(
                "face.loop",
                format!("faces[{face_index}].loops[{position}] 索引 {loop_index} 越界"),
            )
        })?;
        let mut trim_indices = Vec::with_capacity(loop_.trims.len());
        for trim_index in &loop_.trims {
            let trim = brep.trims.get(*trim_index).cloned().ok_or_else(|| {
                OpsError::new("trim.index", format!("trim 索引 {trim_index} 越界"))
            })?;
            let curve_2d = trim
                .curve_2d
                .map(|index| map_curve(brep, &mut extracted, &mut curve_map, index))
                .transpose()?;
            let curve_3d = trim
                .curve_3d
                .map(|index| map_curve(brep, &mut extracted, &mut curve_map, index))
                .transpose()?;
            let edge = trim
                .edge
                .map(|index| {
                    map_edge(
                        brep,
                        &mut extracted,
                        &mut edge_map,
                        &mut curve_map,
                        &mut vertex_map,
                        index,
                    )
                })
                .transpose()?;
            let mapped = extracted.trims.len();
            extracted.trims.push(Trim {
                curve_2d,
                curve_3d,
                edge,
                reversed: trim.reversed,
                tolerance: trim.tolerance,
                start: trim.start,
                end: trim.end,
            });
            trim_indices.push(mapped);
        }
        loops.push(Loop {
            kind: loop_.kind,
            trims: trim_indices,
        });
    }
    extracted.faces.push(Face {
        surface: 0,
        loops: (0..loops.len()).collect(),
        reversed: face.reversed,
    });
    extracted.loops = loops;
    let natural = brep
        .face_attributes(face_index)
        .and_then(|attributes| attributes.natural_domain);
    if let Some(domain) = natural {
        extracted.ensure_face_attributes();
        extracted.face_attributes[0] = FaceAttributes {
            natural_domain: Some(domain),
            trim_history: None,
        };
    }
    extracted.shells.push(Shell {
        faces: vec![0],
        closed: false,
    });
    validate_result(&extracted, "explode")?;
    Ok(extracted)
}

/* ───────────────────────── hole ───────────────────────── */

/// 在面内加一个闭合曲线孔（曲线必须落在曲面上、完全在面内且与外环有间隙）。
///
/// 孔环的 2D pcurve 尽量保持原曲线类型（平面上的 Line/Arc/Polyline/NURBS 走
/// 仿射精确映射），因此面积可以精确对拍（例如完整圆孔 = `πr²`）。
pub fn add_hole(
    brep: &Brep,
    face_index: usize,
    curve: &Curve,
    options: &HoleOptions,
) -> OpsResult<Brep> {
    let face = brep.faces.get(face_index).ok_or_else(|| {
        OpsError::new(
            "face.index",
            format!(
                "面索引 {face_index} 越界（faces 表长度 {}）",
                brep.faces.len()
            ),
        )
    })?;
    let surface = brep
        .surfaces
        .get(face.surface)
        .ok_or_else(|| OpsError::new("face.surface", format!("面 {face_index} 的曲面索引越界")))?;
    let tolerance = options.tolerance.max(1e-12);
    let chord_tolerance = options.chord_tolerance.max(1e-12);
    if !curve_is_closed(curve, chord_tolerance.max(tolerance))? {
        return Err(OpsError::new(
            "hole.not-closed",
            "孔曲线首尾不闭合（距离超过容差），M4.1 只支持闭合孔",
        ));
    }
    let natural = face_natural_domain(brep, face_index, chord_tolerance)?;
    let loops = face_uv_loops(brep, face_index, chord_tolerance)?;
    let outer = loops
        .iter()
        .find(|loop_| loop_.kind == LoopKind::Outer)
        .ok_or_else(|| OpsError::new("hole.outer", "面没有外环，无法加孔"))?;
    let inner_polygons: Vec<&Vec<Uv>> = loops
        .iter()
        .filter(|loop_| loop_.kind == LoopKind::Inner)
        .map(|loop_| &loop_.points)
        .collect();

    let uv_curve = curve_to_uv_curve(
        curve,
        surface,
        &ProjectionOptions {
            tolerance,
            chord_tolerance,
            ..ProjectionOptions::default()
        },
    )?;
    let natural_hole_points = closed_uv_polygon(
        &crate::surface_edit::sample_pcurve(&uv_curve, chord_tolerance)?,
        tolerance,
    );
    if natural_hole_points.len() < 3 {
        return Err(OpsError::new(
            "hole.degenerate",
            "孔曲线投影后不足 3 个 UV 点",
        ));
    }
    // 内环必须顺时针：若 pcurve 自然方向为逆时针，则翻转使用方向（同时记录到
    // curve2d.reversed 与 trim.reversed，保证 2D/3D 两个消费口径一致）。
    let natural_counter_clockwise = signed_area(&natural_hole_points) > 0.0;
    let uv_curve = if natural_counter_clockwise {
        crate::curve::reverse_curve(&uv_curve)?
    } else {
        uv_curve
    };
    let hole_points = if natural_counter_clockwise {
        let mut reversed = natural_hole_points.clone();
        reversed.reverse();
        reversed
    } else {
        natural_hole_points.clone()
    };
    let hole_tolerance = tolerance.max(polygon_scale(&outer.points) * 1e-9);

    // 孔必须在面内，且与外环/已有内环不相交、不相切。
    if !point_in_polygon(hole_points[0], &outer.points) {
        return Err(OpsError::new("hole.outside-outer", "孔曲线不在面外环内部"));
    }
    // 相交判定：孔边界有横向穿越，或存在明确在面外的孔顶点。
    // （只做端点接触的孔视为相切，由下面的间隙检查报 hole.tangent-outer。）
    let outside_vertex = hole_points.iter().any(|point| {
        !point_in_polygon(*point, &outer.points)
            && crate::surface_edit::distance_point_to_uv_polyline(*point, &outer.points)
                > hole_tolerance
    });
    if outside_vertex || polygons_cross_transversally(&hole_points, &outer.points, hole_tolerance) {
        return Err(OpsError::new(
            "hole.intersects-outer",
            "孔曲线与面外环相交，孔必须完全在面内",
        ));
    }
    if point_in_polygon(outer.points[0], &hole_points) {
        return Err(OpsError::new(
            "hole.encloses-outer",
            "孔曲线包围了整个面，不是合法内孔",
        ));
    }
    let clearance = polygon_boundary_distance(&hole_points, &outer.points);
    if clearance <= hole_tolerance {
        return Err(OpsError::new(
            "hole.tangent-outer",
            format!("孔曲线与外环相切/间隙过小（最小距离 {clearance} ≤ 容差 {hole_tolerance}）"),
        ));
    }
    for existing in inner_polygons {
        if polygons_cross_transversally(&hole_points, existing, hole_tolerance) {
            return Err(OpsError::new("hole.overlaps-inner", "孔曲线与已有内环相交"));
        }
        let gap = polygon_boundary_distance(&hole_points, existing);
        if gap <= hole_tolerance {
            return Err(OpsError::new(
                "hole.tangent-inner",
                format!("孔曲线与已有内环相切/间隙过小（最小距离 {gap}）"),
            ));
        }
    }

    let mut brep = brep.clone();
    let uv_curve_index = push_curve(&mut brep, uv_curve);
    let curve_domain = geom_nurbs::any_domain(curve)
        .ok_or_else(|| OpsError::new("hole.curve", "孔曲线参数域非法"))?;
    let directed_start = evaluate_any(curve, curve_domain[0])?;
    let directed_end = evaluate_any(curve, curve_domain[1])?;
    let curve_3d_index = push_curve(&mut brep, curve.clone());
    let vertex_start = push_vertex(&mut brep, directed_start);
    let vertex_end = push_vertex(&mut brep, directed_end);
    let edge = brep.edges.len();
    brep.edges.push(geom_core::Edge {
        curve: curve_3d_index,
        vertex_start: Some(vertex_start),
        vertex_end: Some(vertex_end),
        tolerance: brep.tolerance,
        domain: None,
    });
    let trim = brep.trims.len();
    brep.trims.push(Trim {
        curve_2d: Some(uv_curve_index),
        curve_3d: Some(curve_3d_index),
        edge: Some(edge),
        reversed: natural_counter_clockwise,
        tolerance,
        start: None,
        end: None,
    });
    let inner_loop = brep.loops.len();
    brep.loops.push(Loop {
        kind: LoopKind::Inner,
        trims: vec![trim],
    });
    brep.faces[face_index].loops.push(inner_loop);
    // 加孔只补自然域，不清 trim 历史：带孔面仍可用历史外环 untrim（随后丢掉孔）。
    brep.ensure_face_attributes();
    let mut attributes = brep.face_attributes[face_index].clone();
    if attributes.natural_domain.is_none() {
        attributes.natural_domain = Some(natural);
    }
    brep.face_attributes[face_index] = attributes;
    synchronize_face_edit_topology(&mut brep);
    validate_result(&brep, "hole")?;
    Ok(brep)
}

/// 便捷：在面内加一个 3D 圆孔（圆心 + 法向 + 半径）。
///
/// 内部构造完整圆弧（`[0, 2π]`）后调用 [`add_hole`]；圆必须落在曲面上，
/// 且完全在面内、与外环有间隙，否则返回 `hole.*` 错误。
pub fn add_circle_hole(
    brep: &Brep,
    face_index: usize,
    center: Point3,
    normal: Vec3,
    radius: f64,
    options: &HoleOptions,
) -> OpsResult<Brep> {
    if !radius.is_finite() || radius <= 0.0 {
        return Err(OpsError::new(
            "hole.radius",
            format!("孔半径必须是有限正数，实际为 {radius}"),
        ));
    }
    let normal = normal
        .normalized()
        .ok_or_else(|| OpsError::new("hole.normal", "孔法向不能是零向量"))?;
    let helper = if normal.x.abs() < 0.9 {
        Vec3::X
    } else {
        Vec3::Y
    };
    let x_axis = normal
        .cross(helper)
        .normalized()
        .ok_or_else(|| OpsError::new("hole.normal", "孔法向退化，无法构造圆平面"))?;
    let curve = Curve::Arc(ArcCurve {
        reversed: false,
        center,
        radius,
        normal,
        x_axis,
        start_angle: 0.0,
        end_angle: std::f64::consts::TAU,
    });
    add_hole(brep, face_index, &curve, options)
}

/* ─────────────── 兼容导出：`face_area` 在表面模块 ─────────────── */
