//! M5.4 面缝合与开口边界封盖：`sew_faces` / `cap_boundaries`。
//!
//! ## sew_faces / sew_faces_open
//!
//! 把若干（各自可能开放、也可能闭合的）Brep **合并成一张 B-rep**，再按几何配对
//! 共享边：
//!
//! - 只配对**边界边**（合并后使用次数 = 1 的 edge）；使用次数 2 的 edge 视为
//!   已缝合的内部边，使用次数 > 2 显式报 `sew.non-manifold`；
//! - 配对要求两边端点/四分之一/中点/三点采样在 `tolerance` 内、且**使用方向相反**
//!   （闭合壳的定向必要条件）；方向相同报 `sew.direction`；端点贴合但曲线形状
//!   超出容差报 `sew.g0`；端点也不贴合（但足够近）报 `sew.gap`；完全不贴合报
//!   `sew.not-closed`；
//! - 配对后两条 trim 统一引用一条 edge/curve，第二张面的 trim 方向按“与第一张
//!   面相反”重写，顶点/边做压缩合并；
//! - [`sew_faces`] 要求结果水密（每条 edge 恰好两条 trim）、`naked_edges = 0`，
//!   否则显式错误；成功时按共享边连通性重建 shells（`closed = true`）并 `validate`。
//! - [`sew_faces_open`] 是同一算法的**开放壳**版本：能配对的边界边照常合并，
//!   配不上的边界原样保留（`naked_edges` 可能非空），shells 标记 `closed = false`。
//!   供 BREP 快照的 `capture_faces` 使用（选区可能不含闭合壳）。
//!
//! 限制：边界边必须 **1:1 几何对应**（同一条边不能被一侧拆成两段，也不支持
//! 重新参数化/裁剪过的边）；不做 T 型节点分裂。配对的采样口径是“按各自自然
//! 参数域的 0/¼/½/¾/1 点”，因此两段边应当来自同一几何/参数化（geom-ops 构造
//! 出来的半边天然满足）。
//!
//! ## cap_boundaries
//!
//! 找出开放边界（活跃面引用下使用次数 = 1 的 edge），按顶点连通性串成环；每个
//! 环拟合平面：
//!
//! - 共面（所有采样点离面距离 ≤ `tolerance`）→ 生成平面 face，边界 trim 方向
//!   与原面**相反**（保证壳定向一致），加入结果；
//! - 非共面/非平面 → `cap.unsupported`（曲面盖留给后续）；
//! - 嵌套共面边界（孔盖）→ `cap.unsupported`（M5.4 只做每个开口独立平面盖）；
//! - 没有开放边界时是恒等操作（清理孤立 trim/环后返回）；
//! - 覆盖一个或多个平面开口；输出 `naked_edges = 0`、重建 shell 并 `validate`。
//!
//! ### 采样口径（P1 性能修复）
//!
//! 平面拟合、包围盒和共面判断只需要**轮廓尺度**的信息，因此边界采样按曲线类型
//! 取解析特征点（直线端点、折线顶点、圆弧/椭圆自然域 17 等分点、复合曲线逐段），
//! 不再按 `tolerance * 1e-3` 的弦高把整圆打成十万级折线；只有没有解析特征点的
//! NURBS 边界退化为**尺度相关**弦高 `max(tolerance*1e-3, scale*1e-6)`。最终 cap
//! 面的 trim/pcurve 仍由**原解析曲线**映射得到，cap 几何不因采样变粗而改变。
//!
//! 定向前用环在 `(x_axis, y_axis)` 基里的有符号面积把法向校正为“外环逆时针”，
//! 因此法向符号（进而体积符号/壳定向）与采样密度无关。
//!
//! 输入若带有 `trimHistory`，由于索引/拓扑会被本模块改写，输出**清空**
//! trimHistory（保留 `naturalDomain`），避免留下失效的环引用。
//!
//! ## M6.1 曲面盖
//!
//! 非平面开口若能被识别为**周期解析曲面的补片**（球面/旋转面，UV 域为矩形、
//! v 两端退化成球极/锥顶点、u 方向半开区间），`cap_boundaries` 生成同曲面的
//! 补片 face 并复用开口边界 edge；补成完整球面等闭合实体（`naked_edges = 0`）。
//! 其它非平面开口（半圆柱 u 端开弧、任意自由曲面边界）显式 `cap.unsupported`，
//! 不伪造曲面盖。封盖前会合并重合顶点并删除退化极点 trim，因此
//! `revolve_surface` 的部分旋转输出（球面片/球缺）也可直接封盖。
//!
//! 限制：边界 edge 必须带 `vertexStart/vertexEnd`（geom-ops 构造的 Brep 满足）；
//! 非轴向对称的曲面盖、孔盖（嵌套边界）不支持，显式报错。

use std::collections::BTreeMap;

use geom_core::brep::{Brep, FaceAttributes, LoopKind, NaturalDomain, Trim};
use geom_core::curve::Curve;
use geom_core::math::{Point3, Vec3};
use geom_core::surface::PlaneSurface;
use geom_core::{Edge, Face, Loop, Surface, Vertex};
use geom_nurbs::{any_domain, evaluate_any, evaluate_surface};

use crate::construct::{
    curve_scale, fit_plane, naked_edges, sample_curve_points, uv_line, validate_constructed,
    validate_solid, CONSTRUCT_TOLERANCE,
};
use crate::curve::reverse_curve;
use crate::error::{OpsError, OpsResult};
use crate::surface_edit::{
    curve_to_uv_curve, natural_domain_from_polygon, sample_pcurve, ProjectionOptions,
};
use crate::uv::{distance, point_in_polygon, signed_area, Uv};

/// 边界缝合的采样点数（自然参数域 0/¼/½/¾/1）。
const MATCH_SAMPLES: usize = 5;

/* ───────────────────────── 公共选项 ───────────────────────── */

/// `cap_boundaries` 选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CapOptions {
    /// 共面容差（模型单位）。
    pub tolerance: f64,
}

impl Default for CapOptions {
    fn default() -> Self {
        Self {
            tolerance: CONSTRUCT_TOLERANCE,
        }
    }
}

impl CapOptions {
    pub fn new(tolerance: f64) -> Self {
        Self { tolerance }
    }
}

impl From<f64> for CapOptions {
    fn from(tolerance: f64) -> Self {
        Self { tolerance }
    }
}

impl From<&CapOptions> for CapOptions {
    fn from(options: &CapOptions) -> Self {
        *options
    }
}

/* ───────────────────────── sew_faces ───────────────────────── */

/// 把多个 Brep 的边界按容差配对缝合成一个闭合实体。
///
/// 成功输出：一个（或多个连通分量的）闭合 shell，`naked_edges = 0`，已 `validate`。
/// 失败路径：空输入、非法容差、非流形、方向冲突、G0 超差、间隙超差、仍有
/// 未配对边界（不闭合）都会返回稳定错误码（见模块文档）。
pub fn sew_faces(faces: &[Brep], tolerance: f64) -> OpsResult<Brep> {
    sew_faces_impl(faces, tolerance, true)
}

/// 同 [`sew_faces`]，但**允许结果保留开放边界**（不要求水密）。
///
/// 能按容差配对的边界边照常合并成内部边，配不上的边界保持原样；壳一律标记
/// `closed = false`、`flags.closed = false`、`flags.solid = false`，`naked_edges`
/// 如实非空，**不伪造闭合**。非法输入仍显式报错（空输入 / 非法容差 / 无 edge /
/// 非流形），但不报 `sew.direction` / `sew.g0` / `sew.gap` / `sew.not-closed`
/// 这类“必须配满”的错误——开放壳的剩余边界是合法结果。
///
/// 用于 BREP 快照 `capture_faces`：`explode` 取出的面子集重新缝合后天然可能是
/// 开放壳（例如单位盒只取 2 个相邻面）。
pub fn sew_faces_open(faces: &[Brep], tolerance: f64) -> OpsResult<Brep> {
    sew_faces_impl(faces, tolerance, false)
}

/// `sew_faces` / `sew_faces_open` 的唯一实现。
fn sew_faces_impl(faces: &[Brep], tolerance: f64, require_closed: bool) -> OpsResult<Brep> {
    if faces.is_empty() {
        return Err(OpsError::new("sew.empty", "sew_faces 至少需要 1 个 Brep"));
    }
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(OpsError::new(
            "sew.tolerance",
            format!("缝合容差必须是有限正数，实际 {tolerance}"),
        ));
    }
    if faces.iter().any(|brep| brep.faces.is_empty()) {
        return Err(OpsError::new(
            "sew.empty",
            "sew_faces 的输入 Brep 不能没有面",
        ));
    }
    for brep in faces {
        validate_edge_and_vertex_indices(brep, "sew.topology")?;
    }

    let (mut merged, face_part) = merge_parts(faces, tolerance)?;
    prune_unreferenced(&mut merged);
    if merged.edges.is_empty() {
        return Err(OpsError::new(
            "sew.topology",
            "输入 Brep 没有 edge（topology 不完整），无法按共享边缝合",
        ));
    }
    let trim_face = trim_face_map(&merged)?;
    let mut trim_part = vec![usize::MAX; merged.trims.len()];
    for (trim, face) in trim_face.iter().enumerate() {
        if let Some(face) = face {
            if let Some(part) = face_part.get(*face) {
                trim_part[trim] = *part;
            }
        }
    }

    let (usage, using_trims) = edge_usage(&merged);
    let boundary: Vec<usize> = usage
        .iter()
        .enumerate()
        .filter(|(_, count)| **count == 1)
        .map(|(edge, _)| edge)
        .collect();
    if let Some((edge, count)) = usage.iter().enumerate().find(|(_, count)| **count > 2) {
        return Err(OpsError::new(
            "sew.non-manifold",
            format!("合并后 edge {edge} 被 {count} 条 trim 使用（>2），非流形，无法缝合"),
        ));
    }

    if boundary.is_empty() {
        // 已经水密：直接清理并返回（若仍有 count=1 的边则上面已不在 boundary 判空，
        // 这里只可能是全部 count=2）。
        compact_edges_and_vertices(&mut merged);
        // 合并后没有任何 count=1 的边：输入本身已经水密（与 require_closed 无关）。
        rebuild_shells(&mut merged, true)?;
        validate_solid(&merged, "sew")?;
        return Ok(merged);
    }

    let scale = merged_scale(&merged).max(tolerance * 100.0);
    let uses: Vec<EdgeUse> = boundary
        .iter()
        .map(|edge| {
            let trim = using_trims[*edge][0];
            EdgeUse::new(
                &merged,
                *edge,
                trim,
                *trim_part.get(trim).unwrap_or(&usize::MAX),
            )?
            .ok_or_else(|| {
                OpsError::new(
                    "sew.topology",
                    format!("边界 edge {edge} 的 trim 缺少 curve3d/edge 关联"),
                )
            })
        })
        .collect::<OpsResult<Vec<_>>>()?;

    let pairs = match_boundaries(&uses, tolerance, scale, require_closed)?;
    apply_pairs(&mut merged, &uses, &pairs);
    compact_edges_and_vertices(&mut merged);
    merge_duplicate_vertices(&mut merged, tolerance);
    compact_edges_and_vertices(&mut merged);

    let (usage, _) = edge_usage(&merged);
    if require_closed {
        if let Some((edge, count)) = usage.iter().enumerate().find(|(_, count)| **count != 2) {
            return Err(OpsError::new(
                "sew.not-closed",
                format!(
                    "缝合后 edge {edge} 使用次数为 {count}（水密实体要求恰好 2）；拒绝伪造闭合"
                ),
            ));
        }
        rebuild_shells(&mut merged, true)?;
        validate_solid(&merged, "sew")?;
    } else {
        // 开放壳：配对后仍可能留下 1 次的边界（合法）；>2 次说明非流形，必须拒绝。
        if let Some((edge, count)) = usage.iter().enumerate().find(|(_, count)| **count > 2) {
            return Err(OpsError::new(
                "sew.non-manifold",
                format!("缝合后 edge {edge} 被 {count} 条 trim 使用（>2），非流形"),
            ));
        }
        rebuild_shells(&mut merged, false)?;
        validate_constructed(&merged, "sew")?;
    }
    Ok(merged)
}

/* ───────────────────────── cap_boundaries ───────────────────────── */

/// 给开放边界加**平面**盖。
///
/// 每个开放边界环单独生成一张平面 face；共面性、方向、非流形、孔盖等检查失败
/// 都会显式报错。没有开放边界时返回清理后的等价格（幂等）。
pub fn cap_boundaries(brep: &Brep, options: impl Into<CapOptions>) -> OpsResult<Brep> {
    let options = options.into();
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(OpsError::new(
            "cap.tolerance",
            format!("封盖容差必须是有限正数，实际 {}", options.tolerance),
        ));
    }
    validate_edge_and_vertex_indices(brep, "cap.topology")?;
    let mut work = brep.clone();
    prune_unreferenced(&mut work);
    if work.faces.is_empty() {
        return Err(OpsError::new("cap.empty", "输入 Brep 没有面，无法封盖"));
    }
    if work.edges.is_empty() {
        return Err(OpsError::new(
            "cap.topology",
            "输入 Brep 没有 edge（topology 不完整），无法识别开放边界",
        ));
    }
    // 周期旋转曲面在部分角度下会在极点/接缝处留下“同一点、不同 vertex 索引”
    // 的重复顶点；先合并，边界串接才能按几何顶点配对。
    merge_duplicate_vertices(&mut work, options.tolerance);
    // 周期曲面的退化极点/轴端边（3D 上是一个点、在 face 环里用一次）不是真正
    // 的开口：从环里删除这些 trim，交给 prune 清理。否则它们会让边界串接的
    // 顶点入射数变成 4（同一顶点是一个自环边的两个端点），导致 cap.boundary。
    remove_degenerate_boundary_trims(&mut work, options.tolerance)?;
    prune_unreferenced(&mut work);
    if work.edges.is_empty() {
        rebuild_shells(&mut work, true)?;
        validate_solid(&work, "cap")?;
        return Ok(work);
    }

    let (usage, using_trims) = edge_usage(&work);
    if let Some((edge, count)) = usage.iter().enumerate().find(|(_, count)| **count > 2) {
        return Err(OpsError::new(
            "cap.non-manifold",
            format!("edge {edge} 被 {count} 条 trim 使用（>2），非流形，拒绝封盖"),
        ));
    }
    let boundary: Vec<usize> = usage
        .iter()
        .enumerate()
        .filter(|(_, count)| **count == 1)
        .map(|(edge, _)| edge)
        .collect();
    if boundary.is_empty() {
        // 已闭合：清理后重建 shell，验证并返回。
        rebuild_shells(&mut work, true)?;
        validate_solid(&work, "cap")?;
        return Ok(work);
    }

    let loops = chain_boundary_loops(&work, &boundary, &using_trims)?;
    let trim_face = trim_face_map(&work)?;
    let mut planar_plans: Vec<LoopPlan> = Vec::new();
    let mut surface_plans: Vec<SurfaceCapPlan> = Vec::new();
    for loop_ in &loops {
        match LoopPlan::analyze(&work, loop_, options.tolerance) {
            Ok(plan) => planar_plans.push(plan),
            Err(error) if error.code == "cap.unsupported" => {
                let plan = plan_axisymmetric_surface_cap(
                    &work,
                    loop_,
                    &using_trims,
                    &trim_face,
                    options.tolerance,
                )?;
                match plan {
                    Some(plan) => surface_plans.push(plan),
                    None => {
                        return Err(OpsError::new(
                            "cap.unsupported",
                            format!(
                                "开口边界非平面，且不是球面/柱面/圆锥面可封盖边界：{}（M6.1 曲面盖只支持周期解析曲面的补片）",
                                error.message
                            ),
                        ))
                    }
                }
            }
            Err(error) => return Err(error),
        }
    }
    reject_nested_coplanar(&planar_plans)?;

    for plan in &planar_plans {
        add_planar_cap_face(&mut work, plan, options.tolerance)?;
    }
    for plan in &surface_plans {
        add_surface_cap_face(&mut work, plan, options.tolerance)?;
    }
    compact_edges_and_vertices(&mut work);

    let (usage, _) = edge_usage(&work);
    if let Some((edge, count)) = usage.iter().enumerate().find(|(_, count)| **count != 2) {
        return Err(OpsError::new(
            "cap.not-watertight",
            format!("封盖后 edge {edge} 使用次数为 {count}（水密实体要求恰好 2）；拒绝伪造闭合"),
        ));
    }
    rebuild_shells(&mut work, true)?;
    validate_solid(&work, "cap")?;
    let naked = naked_edges(&work);
    if !naked.is_empty() {
        return Err(OpsError::new(
            "cap.not-watertight",
            format!("封盖后仍存在裸边：{naked:?}"),
        ));
    }
    Ok(work)
}

/* ───────────────────────── 曲面盖（M6.1） ───────────────────────── */

/// 矩形面环的 UV 边分类。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum CapSide {
    U0,
    U1,
    V0,
    V1,
}

/// 曲面盖计划：同一个周期解析曲面（球面/旋转面）的补片。
struct SurfaceCapPlan {
    surface: Surface,
    natural_domain: NaturalDomain,
    trims: Vec<SurfaceCapTrim>,
    face_reversed: bool,
}

struct SurfaceCapTrim {
    curve2d: Curve,
    edge: usize,
    edge_curve: usize,
    reversed: bool,
}

/// 非平面开口的曲面盖：只处理“周期解析曲面的整体补片”这一可严格证明的情形。
///
/// 适用条件（全部满足才返回 `Some`）：
/// - 开口 loop 的全部 edge 属于同一个面，且该面只有一个 outer loop、没有内环；
/// - 该面的底层曲面是 {@link Surface::Sphere} 或 {@link Surface::Revolution}；
/// - 面的 UV 域是一个矩形，宽 `0 < Δu < period`，loop 恰由 4 条边组成
///   （u=u0/u1 两条生成线 + v=v0/v1 两条边界）；
/// - v=v0/v1 两条边**退化为点**（旋转面剖线端点在轴上，如球极/锥顶）：
///   只有这时补片才与开口共享同样的 v 边，能复用原 edge 保持水密；
/// - u 是周期方向，补片取 `[u1, u0+period]`。
///
/// 其它非平面开口（例如半圆柱的 u 端开弧、锥面 u 端开弧）没有可共享 v 边的
/// 补片，返回 `None` 由调用方显式 `cap.unsupported`，不伪造几何。
fn plan_axisymmetric_surface_cap(
    brep: &Brep,
    loop_edges: &[LoopEdge],
    using_trims: &[Vec<usize>],
    trim_face: &[Option<usize>],
    tolerance: f64,
) -> OpsResult<Option<SurfaceCapPlan>> {
    if loop_edges.is_empty() {
        return Ok(None);
    }
    let Some(face_index) = common_boundary_face(loop_edges, using_trims, trim_face) else {
        return Ok(None);
    };
    let face = &brep.faces[face_index];
    if face.loops.len() != 1 {
        return Ok(None);
    }
    let loop_ = &brep.loops[face.loops[0]];
    if loop_.kind != LoopKind::Outer {
        return Ok(None);
    }
    let mut face_edges = Vec::with_capacity(loop_.trims.len());
    for trim_index in &loop_.trims {
        let Some(trim) = brep.trims.get(*trim_index) else {
            return Ok(None);
        };
        let Some(edge) = trim.edge else {
            return Ok(None);
        };
        face_edges.push(edge);
    }
    if face_edges.len() != loop_edges.len() {
        return Ok(None);
    }
    let mut sorted_face = face_edges.clone();
    sorted_face.sort_unstable();
    let mut sorted_loop: Vec<usize> = loop_edges.iter().map(|item| item.edge).collect();
    sorted_loop.sort_unstable();
    if sorted_face != sorted_loop {
        return Ok(None);
    }

    let Some(surface) = brep.surfaces.get(face.surface) else {
        return Ok(None);
    };
    if !matches!(surface, Surface::Sphere(_) | Surface::Revolution(_)) {
        return Ok(None);
    }
    let Some((surface_u, _)) = surface.natural_domain() else {
        return Ok(None);
    };
    let period = surface_u[1] - surface_u[0];
    if !period.is_finite() || period <= 0.0 {
        return Ok(None);
    }

    // 面的 u/v 矩形域：优先记录的自然域，否则从 UV 环包围盒推导。
    let mut input_polygon: Vec<Uv> = Vec::new();
    let mut trim_points: Vec<(usize, Vec<Uv>)> = Vec::with_capacity(loop_.trims.len());
    for trim_index in &loop_.trims {
        let points = cap_trim_uv_points(brep, *trim_index, surface, tolerance)?;
        if points.len() < 2 {
            return Ok(None);
        }
        append_uv_chain(&mut input_polygon, &points, tolerance);
        trim_points.push((*trim_index, points));
    }
    if input_polygon.len() < 3 {
        return Ok(None);
    }
    let (minimum, maximum) = match crate::uv::bounding_box(&input_polygon) {
        Some(bounds) => bounds,
        None => return Ok(None),
    };
    let recorded = brep.face_natural_domain(face_index);
    let (u_range, v_range) = match recorded {
        Some(domain) if domain.is_valid() => (domain.u, domain.v),
        _ => ([minimum[0], maximum[0]], [minimum[1], maximum[1]]),
    };
    let (u0, u1) = (u_range[0], u_range[1]);
    let (v0, v1) = (v_range[0], v_range[1]);
    let width = u1 - u0;
    let side_tolerance = tolerance.max(1e-9);
    if width <= side_tolerance || width >= period - side_tolerance {
        return Ok(None);
    }

    // 每条 trim 归到矩形的一侧；要求恰好 4 条边各占一侧。
    let mut sides: [Option<(usize, bool)>; 4] = [None; 4];
    for (trim_index, points) in &trim_points {
        let trim = &brep.trims[*trim_index];
        let Some(edge) = trim.edge else {
            return Ok(None);
        };
        let side = classify_cap_side(points, u0, u1, v0, v1, side_tolerance);
        let Some(side) = side else {
            return Ok(None);
        };
        let slot = match side {
            CapSide::U0 => 0,
            CapSide::U1 => 1,
            CapSide::V0 => 2,
            CapSide::V1 => 3,
        };
        if sides[slot].replace((edge, trim.reversed)).is_some() {
            return Ok(None);
        }
    }
    // u 两侧必须存在；v 两侧可以缺省（球极/锥顶处退化成一个点，环里没有独立边）。
    if sides[0].is_none() || sides[1].is_none() {
        return Ok(None);
    }
    // v 边界必须退化为点：有边时检查边曲线；无边时检查曲面在 v 端的整条边退化。
    for (position, v_value) in [(2usize, v0), (3usize, v1)] {
        match sides[position] {
            Some((edge, _)) => {
                let Some(edge_object) = brep.edges.get(edge) else {
                    return Ok(None);
                };
                let Some(curve) = brep.curves.get(edge_object.curve) else {
                    return Ok(None);
                };
                if !curve_is_degenerate(curve, tolerance)? {
                    return Ok(None);
                }
            }
            None => {
                if !surface_side_is_degenerate(surface, u0, u1, v_value, tolerance)? {
                    return Ok(None);
                }
            }
        }
    }
    let side_map: Vec<(CapSide, usize)> = [
        (CapSide::U0, sides[0]),
        (CapSide::U1, sides[1]),
        (CapSide::V0, sides[2]),
        (CapSide::V1, sides[3]),
    ]
    .into_iter()
    .filter_map(|(side, entry)| entry.map(|(edge, _)| (side, edge)))
    .collect();

    // 补片域 [u1, u0+period] × [v0, v1]。
    let (u_left, u_right) = (u1, u0 + period);
    let mut cap_trims: Vec<SurfaceCapTrim> = Vec::with_capacity(loop_edges.len());
    let mut cap_polygon: Vec<Uv> = Vec::new();
    for item in loop_edges {
        let Some((side, _)) = side_map.iter().find(|(_, edge)| *edge == item.edge) else {
            return Ok(None);
        };
        let (first_uv, second_uv) = match side {
            CapSide::U0 => ([u_right, v0], [u_right, v1]),
            CapSide::U1 => ([u_left, v0], [u_left, v1]),
            CapSide::V0 => ([u_left, v0], [u_right, v0]),
            CapSide::V1 => ([u_left, v1], [u_right, v1]),
        };
        let start_point = brep
            .vertices
            .get(item.cap_start_vertex)
            .map(|vertex| vertex.point);
        let first_point = evaluate_surface(surface, first_uv[0], first_uv[1])?;
        let second_point = evaluate_surface(surface, second_uv[0], second_uv[1])?;
        let (start_uv, end_uv) = match start_point {
            Some(point) if second_point.distance_to(point) < first_point.distance_to(point) => {
                (second_uv, first_uv)
            }
            _ => (first_uv, second_uv),
        };
        let curve2d = uv_line(start_uv, end_uv);
        let points = sample_pcurve(&curve2d, side_tolerance.max(tolerance * 1e-3))?;
        append_uv_chain(&mut cap_polygon, &points, tolerance);
        let Some(edge_object) = brep.edges.get(item.edge) else {
            return Ok(None);
        };
        cap_trims.push(SurfaceCapTrim {
            curve2d,
            edge: item.edge,
            edge_curve: edge_object.curve,
            reversed: item.cap_reversed_vs_curve,
        });
    }
    if cap_polygon.len() < 3 {
        return Ok(None);
    }
    let input_signed = signed_area(&input_polygon);
    let cap_signed = signed_area(&cap_polygon);
    if input_signed.abs() <= 1e-12 * input_polygon.len() as f64
        || cap_signed.abs() <= 1e-12 * cap_polygon.len() as f64
    {
        return Ok(None);
    }
    let input_orientation = input_signed.signum() * if face.reversed { -1.0 } else { 1.0 };
    let face_reversed = (cap_signed.signum() * input_orientation) < 0.0;

    Ok(Some(SurfaceCapPlan {
        surface: surface.clone(),
        natural_domain: NaturalDomain::new([u_left, u_right], [v0, v1]),
        trims: cap_trims,
        face_reversed,
    }))
}

fn common_boundary_face(
    loop_edges: &[LoopEdge],
    using_trims: &[Vec<usize>],
    trim_face: &[Option<usize>],
) -> Option<usize> {
    let mut face_index: Option<usize> = None;
    for item in loop_edges {
        let trim = *using_trims.get(item.edge)?.first()?;
        let face = (*trim_face.get(trim)?)?;
        match face_index {
            None => face_index = Some(face),
            Some(existing) if existing == face => {}
            Some(_) => return None,
        }
    }
    face_index
}

/// 单条 trim 在面使用方向上的 UV 点列（优先记录好的 2D pcurve）。
fn cap_trim_uv_points(
    brep: &Brep,
    trim_index: usize,
    surface: &Surface,
    tolerance: f64,
) -> OpsResult<Vec<Uv>> {
    let trim = brep
        .trims
        .get(trim_index)
        .ok_or_else(|| OpsError::new("cap.topology", format!("trim {trim_index} 越界")))?;
    let chord = tolerance.max(1e-9) * 1e-3;
    if let Some(curve_index) = trim.curve_2d {
        let curve = brep.curves.get(curve_index).ok_or_else(|| {
            OpsError::new("cap.topology", format!("trim {trim_index} curve2d 越界"))
        })?;
        let mut points = sample_pcurve(curve, chord)?;
        if curve.reversed() {
            points.reverse();
        }
        return Ok(points);
    }
    let curve_index = trim.curve_3d.ok_or_else(|| {
        OpsError::new(
            "cap.topology",
            format!("trim {trim_index} 没有 pcurve/3D 曲线"),
        )
    })?;
    let curve = brep
        .curves
        .get(curve_index)
        .ok_or_else(|| OpsError::new("cap.topology", format!("trim {trim_index} curve3d 越界")))?;
    let options = ProjectionOptions {
        tolerance: tolerance.max(1e-9),
        chord_tolerance: chord.max(1e-9),
        require_on_surface: true,
        intersection_seeds: false,
        ..ProjectionOptions::default()
    };
    let mapped = curve_to_uv_curve(curve, surface, &options)?;
    let mut points = sample_pcurve(&mapped, chord.max(1e-9))?;
    if trim.reversed {
        points.reverse();
    }
    Ok(points)
}

fn classify_cap_side(
    points: &[Uv],
    u0: f64,
    u1: f64,
    v0: f64,
    v1: f64,
    tolerance: f64,
) -> Option<CapSide> {
    if points
        .iter()
        .all(|point| (point[0] - u0).abs() <= tolerance)
    {
        return Some(CapSide::U0);
    }
    if points
        .iter()
        .all(|point| (point[0] - u1).abs() <= tolerance)
    {
        return Some(CapSide::U1);
    }
    if points
        .iter()
        .all(|point| (point[1] - v0).abs() <= tolerance)
    {
        return Some(CapSide::V0);
    }
    if points
        .iter()
        .all(|point| (point[1] - v1).abs() <= tolerance)
    {
        return Some(CapSide::V1);
    }
    None
}

fn append_uv_chain(polygon: &mut Vec<Uv>, points: &[Uv], tolerance: f64) {
    for point in points {
        if polygon
            .last()
            .is_some_and(|last| distance(*last, *point) <= tolerance.max(1e-12))
        {
            continue;
        }
        polygon.push(*point);
    }
}

/// 曲面 `v = value` 整条参数边是否退化成一个点（球极/锥顶）。
fn surface_side_is_degenerate(
    surface: &Surface,
    u0: f64,
    u1: f64,
    value: f64,
    tolerance: f64,
) -> OpsResult<bool> {
    let start = evaluate_surface(surface, u0, value)?;
    let threshold = tolerance.max(1e-9) * 10.0;
    for index in 1..=8 {
        let u = u0 + (u1 - u0) * index as f64 / 8.0;
        if evaluate_surface(surface, u, value)?.distance_to(start) > threshold {
            return Ok(false);
        }
    }
    Ok(true)
}

fn curve_is_degenerate(curve: &Curve, tolerance: f64) -> OpsResult<bool> {
    let Some(domain) = any_domain(curve) else {
        return Ok(false);
    };
    let start = evaluate_any(curve, domain[0])?;
    let threshold = tolerance.max(1e-9) * 10.0;
    for index in 1..=8 {
        let parameter = domain[0] + (domain[1] - domain[0]) * index as f64 / 8.0;
        if evaluate_any(curve, parameter)?.distance_to(start) > threshold {
            return Ok(false);
        }
    }
    Ok(true)
}

/// 追加曲面盖 face：复用开口边界 edge，pcurve 为新生成的 UV 直线。
fn add_surface_cap_face(brep: &mut Brep, plan: &SurfaceCapPlan, tolerance: f64) -> OpsResult<()> {
    let surface_index = append_surface(brep, plan.surface.clone());
    let mut trims = Vec::with_capacity(plan.trims.len());
    for item in &plan.trims {
        let curve_2d = append_curve(brep, item.curve2d.clone());
        let trim = Trim {
            curve_2d: Some(curve_2d),
            curve_3d: Some(item.edge_curve),
            edge: Some(item.edge),
            reversed: item.reversed,
            tolerance: tolerance.max(CONSTRUCT_TOLERANCE),
            start: None,
            end: None,
        };
        trims.push(append_trim(brep, trim));
    }
    let loop_index = append_loop(brep, LoopKind::Outer, trims);
    let face = brep.faces.len();
    brep.faces.push(geom_core::Face {
        surface: surface_index,
        loops: vec![loop_index],
        reversed: plan.face_reversed,
    });
    brep.ensure_face_attributes();
    brep.face_attributes[face] = FaceAttributes {
        natural_domain: Some(plan.natural_domain),
        trim_history: None,
    };
    Ok(())
}

/* ───────────────────────── 合并输入 Brep ───────────────────────── */

/// 合并多个 Brep 的表；返回 `(merged, face_part)`。
fn merge_parts(sources: &[Brep], tolerance: f64) -> OpsResult<(Brep, Vec<usize>)> {
    let mut merged = Brep::new(tolerance);
    merged.flags.topology_complete = true;
    let mut face_part: Vec<usize> = Vec::new();
    for (part, source) in sources.iter().enumerate() {
        let surface_offset = merged.surfaces.len();
        let curve_offset = merged.curves.len();
        let vertex_offset = merged.vertices.len();
        let edge_offset = merged.edges.len();
        let trim_offset = merged.trims.len();
        let loop_offset = merged.loops.len();

        merged.surfaces.extend(source.surfaces.iter().cloned());
        merged.curves.extend(source.curves.iter().cloned());
        // 曲线附加属性（源参数域）按曲线下标并行拷贝。
        let mut curve_attributes = source.curve_attributes.clone();
        curve_attributes.resize(source.curves.len(), Default::default());
        merged.curve_attributes.extend(curve_attributes);

        merged
            .vertices
            .extend(source.vertices.iter().map(|vertex| Vertex {
                point: vertex.point,
                tolerance: vertex.tolerance.max(tolerance),
            }));

        for edge in &source.edges {
            merged.edges.push(Edge {
                curve: edge.curve + curve_offset,
                vertex_start: edge.vertex_start.map(|index| index + vertex_offset),
                vertex_end: edge.vertex_end.map(|index| index + vertex_offset),
                tolerance: edge.tolerance.max(tolerance),
                domain: edge.domain,
            });
        }
        for trim in &source.trims {
            merged.trims.push(Trim {
                curve_2d: trim.curve_2d.map(|index| index + curve_offset),
                curve_3d: trim.curve_3d.map(|index| index + curve_offset),
                edge: trim.edge.map(|index| index + edge_offset),
                reversed: trim.reversed,
                tolerance: trim.tolerance.max(tolerance),
                start: None,
                end: None,
            });
        }
        for loop_ in &source.loops {
            merged.loops.push(Loop {
                kind: loop_.kind,
                trims: loop_
                    .trims
                    .iter()
                    .map(|index| index + trim_offset)
                    .collect(),
            });
        }
        for (face_index, face) in source.faces.iter().enumerate() {
            merged.faces.push(Face {
                surface: face.surface + surface_offset,
                loops: face.loops.iter().map(|index| index + loop_offset).collect(),
                reversed: face.reversed,
            });
            face_part.push(part);
            let mut attributes = source
                .face_attributes
                .get(face_index)
                .cloned()
                .unwrap_or_default();
            if let Some(history) = &mut attributes.trim_history {
                for group in &mut history.original_loops {
                    for loop_index in group.iter_mut() {
                        *loop_index += loop_offset;
                    }
                }
            }
            merged.face_attributes.push(attributes);
        }
    }
    Ok((merged, face_part))
}

/* ───────────────────────── 拓扑统计/清理 ───────────────────────── */

/// trim → 所属面（只统计 faces 的 loops 引用；孤立 trim 返回 `None`）。
fn trim_face_map(brep: &Brep) -> OpsResult<Vec<Option<usize>>> {
    let mut map = vec![None; brep.trims.len()];
    for (face_index, face) in brep.faces.iter().enumerate() {
        for loop_index in &face.loops {
            let loop_ = brep.loops.get(*loop_index).ok_or_else(|| {
                OpsError::new(
                    "topology.loop",
                    format!("面 {face_index} 引用的环 {loop_index} 越界"),
                )
            })?;
            for trim_index in &loop_.trims {
                if *trim_index >= brep.trims.len() {
                    return Err(OpsError::new(
                        "topology.trim",
                        format!("环 {loop_index} 引用的 trim {trim_index} 越界"),
                    ));
                }
                map[*trim_index] = Some(face_index);
            }
        }
    }
    Ok(map)
}

/// edge 使用次数 + 每条 edge 的 trim 列表（只统计活跃面引用的 trim）。
fn edge_usage(brep: &Brep) -> (Vec<usize>, Vec<Vec<usize>>) {
    let mut counts = vec![0usize; brep.edges.len()];
    let mut trims = vec![Vec::new(); brep.edges.len()];
    for (trim_index, trim) in brep.trims.iter().enumerate() {
        if let Some(edge) = trim.edge {
            if edge < counts.len() {
                counts[edge] += 1;
                trims[edge].push(trim_index);
            }
        }
    }
    (counts, trims)
}

/// 只保留被面引用的环/trim（以及 trimHistory 引用的环），并压缩 edge/vertex。
///
/// 本算子会改写拓扑，`trimHistory` 里保存的旧环下标随时可能失效；为不留下
/// 悬空引用，这里统一清空 trimHistory（保留 naturalDomain）。
fn prune_unreferenced(brep: &mut Brep) {
    let mut loop_keep = vec![false; brep.loops.len()];
    for face in &brep.faces {
        for loop_index in &face.loops {
            if let Some(slot) = loop_keep.get_mut(*loop_index) {
                *slot = true;
            }
        }
    }
    let mut trim_keep = vec![false; brep.trims.len()];
    for (loop_index, loop_) in brep.loops.iter().enumerate() {
        if !loop_keep[loop_index] {
            continue;
        }
        for trim_index in &loop_.trims {
            if let Some(slot) = trim_keep.get_mut(*trim_index) {
                *slot = true;
            }
        }
    }

    let mut trim_map = vec![usize::MAX; brep.trims.len()];
    let mut trims = Vec::new();
    for (index, trim) in brep.trims.iter().enumerate() {
        if trim_keep[index] {
            trim_map[index] = trims.len();
            trims.push(trim.clone());
        }
    }
    let mut loop_map = vec![usize::MAX; brep.loops.len()];
    let mut loops = Vec::new();
    for (index, loop_) in brep.loops.iter().enumerate() {
        if !loop_keep[index] {
            continue;
        }
        loop_map[index] = loops.len();
        loops.push(Loop {
            kind: loop_.kind,
            trims: loop_
                .trims
                .iter()
                .filter_map(|trim| {
                    let mapped = trim_map[*trim];
                    (mapped != usize::MAX).then_some(mapped)
                })
                .collect(),
        });
    }
    for face in &mut brep.faces {
        face.loops = face
            .loops
            .iter()
            .filter_map(|loop_index| {
                let mapped = loop_map[*loop_index];
                (mapped != usize::MAX).then_some(mapped)
            })
            .collect();
    }
    brep.trims = trims;
    brep.loops = loops;
    // trimHistory 失效，清空；naturalDomain 保留。
    for attributes in &mut brep.face_attributes {
        attributes.trim_history = None;
    }
    compact_edges_and_vertices(brep);
}

/// 校验输入 Brep 的 trim.edge 与 edge.vertex_* 索引不越界，避免后续压缩时静默丢弃或越界 panic。
fn validate_edge_and_vertex_indices(brep: &Brep, code: &'static str) -> OpsResult<()> {
    for (index, trim) in brep.trims.iter().enumerate() {
        if let Some(edge) = trim.edge {
            if edge >= brep.edges.len() {
                return Err(OpsError::new(
                    code,
                    format!(
                        "trim {index} 引用了越界 edge 索引 {edge}（edges.len() = {}）",
                        brep.edges.len()
                    ),
                ));
            }
        }
    }
    for (index, edge) in brep.edges.iter().enumerate() {
        for vertex in [edge.vertex_start, edge.vertex_end].into_iter().flatten() {
            if vertex >= brep.vertices.len() {
                return Err(OpsError::new(
                    code,
                    format!(
                        "edge {index} 引用了越界 vertex 索引 {vertex}（vertices.len() = {}）",
                        brep.vertices.len()
                    ),
                ));
            }
        }
    }
    Ok(())
}

/// 删除没有被 trim 引用的 edge、没有被 edge 引用的 vertex，并重映射引用。
fn compact_edges_and_vertices(brep: &mut Brep) {
    let mut edge_keep = vec![false; brep.edges.len()];
    for trim in &brep.trims {
        if let Some(edge) = trim.edge {
            if let Some(slot) = edge_keep.get_mut(edge) {
                *slot = true;
            }
        }
    }
    let mut edge_map = vec![usize::MAX; brep.edges.len()];
    let mut edges = Vec::new();
    for (index, edge) in brep.edges.iter().enumerate() {
        if edge_keep[index] {
            edge_map[index] = edges.len();
            edges.push(edge.clone());
        }
    }
    for trim in &mut brep.trims {
        if let Some(edge) = trim.edge {
            let mapped = edge_map.get(edge).copied().unwrap_or(usize::MAX);
            if mapped == usize::MAX {
                trim.edge = None;
            } else {
                trim.edge = Some(mapped);
                trim.curve_3d = edges[mapped].curve.into();
            }
        }
    }
    brep.edges = edges;

    let mut vertex_keep = vec![false; brep.vertices.len()];
    for edge in &brep.edges {
        for vertex in [edge.vertex_start, edge.vertex_end].into_iter().flatten() {
            if let Some(slot) = vertex_keep.get_mut(vertex) {
                *slot = true;
            }
        }
    }
    let mut vertex_map = vec![usize::MAX; brep.vertices.len()];
    let mut vertices = Vec::new();
    for (index, vertex) in brep.vertices.iter().enumerate() {
        if vertex_keep[index] {
            vertex_map[index] = vertices.len();
            vertices.push(vertex.clone());
        }
    }
    for edge in &mut brep.edges {
        edge.vertex_start = edge
            .vertex_start
            .and_then(|vertex| vertex_map.get(vertex).copied().filter(|&m| m != usize::MAX));
        edge.vertex_end = edge
            .vertex_end
            .and_then(|vertex| vertex_map.get(vertex).copied().filter(|&m| m != usize::MAX));
    }
    brep.vertices = vertices;

    if brep.face_attributes.len() != brep.faces.len() {
        brep.face_attributes
            .resize(brep.faces.len(), FaceAttributes::default());
    }
    if brep.curve_attributes.len() != brep.curves.len() {
        brep.curve_attributes
            .resize(brep.curves.len(), Default::default());
    }
}

/// 按共享边的连通性重建 shells，并置 `closed/solid`。
fn rebuild_shells(brep: &mut Brep, closed: bool) -> OpsResult<()> {
    let trim_face = trim_face_map(brep)?;
    let mut parent: Vec<usize> = (0..brep.faces.len()).collect();
    fn find(parent: &mut [usize], index: usize) -> usize {
        let mut root = index;
        while parent[root] != root {
            root = parent[root];
        }
        let mut current = index;
        while parent[current] != current {
            let next = parent[current];
            parent[current] = root;
            current = next;
        }
        root
    }
    let (_, using_trims) = edge_usage(brep);
    for trims in using_trims.iter() {
        if trims.len() != 2 {
            continue;
        }
        let first = trim_face[trims[0]].ok_or_else(|| {
            OpsError::new(
                "topology.trim",
                format!("trim {} 不属于任何面，无法重建 shell", trims[0]),
            )
        })?;
        let second = trim_face[trims[1]].ok_or_else(|| {
            OpsError::new(
                "topology.trim",
                format!("trim {} 不属于任何面，无法重建 shell", trims[1]),
            )
        })?;
        let root_first = find(&mut parent, first);
        let root_second = find(&mut parent, second);
        if root_first != root_second {
            parent[root_second] = root_first;
        }
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for face in 0..brep.faces.len() {
        let root = find(&mut parent, face);
        groups.entry(root).or_default().push(face);
    }
    brep.shells = groups
        .into_values()
        .map(|faces| geom_core::brep::Shell { faces, closed })
        .collect();
    brep.flags.topology_complete = true;
    brep.flags.closed = closed;
    brep.flags.solid = closed;
    Ok(())
}

/// 把坐标在 `tolerance` 内重合的顶点合并成同一个顶点（“合并顶点”）。
///
/// 配对只统一了共享 edge 的顶点；相邻边界边的角点仍可能各存一份同坐标顶点。
/// 这里做一次全局按容差合并，再交给 `compact_edges_and_vertices` 压缩。
fn merge_duplicate_vertices(brep: &mut Brep, tolerance: f64) {
    let mut canonical = Vec::with_capacity(brep.vertices.len());
    let mut kept: Vec<usize> = Vec::new();
    for (index, vertex) in brep.vertices.iter().enumerate() {
        let existing = kept.iter().copied().find(|candidate| {
            brep.vertices[*candidate].point.distance_to(vertex.point) <= tolerance
        });
        match existing {
            Some(candidate) => canonical.push(candidate),
            None => {
                kept.push(index);
                canonical.push(index);
            }
        }
    }
    for edge in &mut brep.edges {
        edge.vertex_start = edge.vertex_start.map(|vertex| canonical[vertex]);
        edge.vertex_end = edge.vertex_end.map(|vertex| canonical[vertex]);
    }
}

fn merged_scale(brep: &Brep) -> f64 {
    let mut minimum = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut maximum = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    let mut count = 0usize;
    for vertex in &brep.vertices {
        minimum = Point3::new(
            minimum.x.min(vertex.point.x),
            minimum.y.min(vertex.point.y),
            minimum.z.min(vertex.point.z),
        );
        maximum = Point3::new(
            maximum.x.max(vertex.point.x),
            maximum.y.max(vertex.point.y),
            maximum.z.max(vertex.point.z),
        );
        count += 1;
    }
    if count == 0 {
        1.0
    } else {
        (maximum - minimum).length().max(1e-12)
    }
}

/* ───────────────────────── sew：边配对 ───────────────────────── */

/// 边界边的一次使用（edge + 唯一 trim + 自然方向采样）。
struct EdgeUse {
    edge: usize,
    trim: usize,
    part: usize,
    /// 自然参数域上 0/¼/½/¾/1 的采样点。
    natural: [Point3; MATCH_SAMPLES],
    /// trim 使用方向是否与曲线自然方向相反。
    reversed: bool,
}

impl EdgeUse {
    fn new(brep: &Brep, edge: usize, trim: usize, part: usize) -> OpsResult<Option<Self>> {
        let Some(edge_object) = brep.edges.get(edge) else {
            return Ok(None);
        };
        let Some(curve) = brep.curves.get(edge_object.curve) else {
            return Ok(None);
        };
        let Some(domain) = any_domain(curve) else {
            return Ok(None);
        };
        if !domain[0].is_finite() || !domain[1].is_finite() || domain[1] <= domain[0] {
            return Ok(None);
        }
        let mut samples = Vec::with_capacity(MATCH_SAMPLES);
        for index in 0..MATCH_SAMPLES {
            let fraction = index as f64 / (MATCH_SAMPLES - 1) as f64;
            samples.push(evaluate_any(
                curve,
                domain[0] + (domain[1] - domain[0]) * fraction,
            )?);
        }
        let natural: [Point3; MATCH_SAMPLES] = match samples.try_into() {
            Ok(value) => value,
            Err(_) => return Ok(None),
        };
        Ok(Some(Self {
            edge,
            trim,
            part,
            natural,
            reversed: brep.trims[trim].reversed,
        }))
    }

    /// 按 trim 使用方向的采样（`reversed` 时倒序）。
    fn effective(&self, index: usize) -> Point3 {
        if self.reversed {
            self.natural[MATCH_SAMPLES - 1 - index]
        } else {
            self.natural[index]
        }
    }
}

/// 配对结果：`(第一个 use 下标, 第二个 use 下标)`。
type Pair = (usize, usize);

fn match_boundaries(
    uses: &[EdgeUse],
    tolerance: f64,
    scale: f64,
    require_closed: bool,
) -> OpsResult<Vec<Pair>> {
    let count = uses.len();
    let mut opposite_candidates: Vec<(f64, Pair)> = Vec::new();
    for first in 0..count {
        for second in (first + 1)..count {
            if uses[first].part == uses[second].part {
                continue;
            }
            let opposite = effective_score(&uses[first], &uses[second]);
            if opposite <= tolerance {
                opposite_candidates.push((opposite, (first, second)));
            }
        }
    }
    opposite_candidates.sort_by(|left, right| {
        left.0
            .partial_cmp(&right.0)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let mut paired = vec![false; count];
    let mut pairs = Vec::new();
    for (_, (first, second)) in opposite_candidates {
        if paired[first] || paired[second] {
            continue;
        }
        paired[first] = true;
        paired[second] = true;
        pairs.push((first, second));
    }

    if !require_closed {
        // 开放壳：配不上的边界保持开放（合法），不报“必须配满”的错误。
        return Ok(pairs);
    }

    // 未配对：方向冲突 / G0 超差 / 间隙 / 不闭合。
    let search_radius = (scale * 1e-2).max(tolerance * 100.0);
    for index in 0..count {
        if paired[index] {
            continue;
        }
        let mut same_direction = false;
        let mut shape_mismatch: Option<f64> = None;
        let mut nearest = f64::INFINITY;
        let mut direction_mismatch: Option<f64> = None;
        for other in 0..count {
            if other == index || uses[index].part == uses[other].part {
                continue;
            }
            let same = same_score(&uses[index], &uses[other]);
            let opposite = effective_score(&uses[index], &uses[other]);
            let endpoints = endpoint_distance(&uses[index], &uses[other]);
            let shape = same.min(opposite);
            nearest = nearest.min(endpoints);
            if same <= tolerance {
                same_direction = true;
            } else if endpoints <= tolerance && shape > tolerance {
                shape_mismatch = Some(shape);
                direction_mismatch = Some(opposite);
            }
        }
        if same_direction {
            return Err(OpsError::new(
                "sew.direction",
                format!(
                    "边界 edge {} 与相邻 piece 的边界同向重合（闭合壳要求方向相反），拒绝缝合",
                    uses[index].edge
                ),
            ));
        }
        if let Some(deviation) = shape_mismatch {
            return Err(OpsError::new(
                "sew.g0",
                format!(
                    "边界 edge {} 端点贴合但曲线形状在容差外（最大采样偏差 {deviation}，容差 {tolerance}；反向偏差 {:?}）",
                    uses[index].edge, direction_mismatch
                ),
            ));
        }
        if nearest <= search_radius {
            return Err(OpsError::new(
                "sew.gap",
                format!(
                    "边界 edge {} 找不到容差内配对（最近端点距离 {nearest} > 容差 {tolerance}）；请增大容差或修正间隙",
                    uses[index].edge
                ),
            ));
        }
        return Err(OpsError::new(
            "sew.not-closed",
            format!(
                "边界 edge {} 没有可配对的边界（最近端点距离 {nearest}）；输入不是可缝合的开口壳",
                uses[index].edge
            ),
        ));
    }
    Ok(pairs)
}

/// 按 trim 使用方向比较：同向/反向的最大采样偏差。
fn effective_score(first: &EdgeUse, second: &EdgeUse) -> f64 {
    let mut opposite = 0.0_f64;
    for index in 0..MATCH_SAMPLES {
        opposite = opposite.max(
            first
                .effective(index)
                .distance_to(second.effective(MATCH_SAMPLES - 1 - index)),
        );
    }
    opposite
}

fn same_score(first: &EdgeUse, second: &EdgeUse) -> f64 {
    let mut same = 0.0_f64;
    for index in 0..MATCH_SAMPLES {
        same = same.max(first.effective(index).distance_to(second.effective(index)));
    }
    same
}

/// 只按几何端点集合比较（方向无关）；返回 4 个端点组合里的最小值。
fn endpoint_distance(first: &EdgeUse, second: &EdgeUse) -> f64 {
    let a0 = first.natural[0];
    let a1 = first.natural[MATCH_SAMPLES - 1];
    let b0 = second.natural[0];
    let b1 = second.natural[MATCH_SAMPLES - 1];
    (a0.distance_to(b0) + a1.distance_to(b1)).min(a0.distance_to(b1) + a1.distance_to(b0)) * 0.5
}

fn apply_pairs(brep: &mut Brep, uses: &[EdgeUse], pairs: &[Pair]) {
    for (first, second) in pairs {
        let canonical = &uses[*first];
        let other = &uses[*second];
        // 规范边 = 第一侧的 edge/curve；第二侧 trim 的方向必须与第一侧相反。
        let canonical_curve = brep.edges[canonical.edge].curve;
        let canonical_reversed = brep.trims[canonical.trim].reversed;
        let trim = &mut brep.trims[other.trim];
        trim.edge = Some(canonical.edge);
        trim.curve_3d = Some(canonical_curve);
        trim.reversed = !canonical_reversed;
        trim.start = None;
        trim.end = None;
    }
}

/* ───────────────────────── cap：边界环串接 ───────────────────────── */

/// 边界环上的一条边使用方向（与已有面相反，即 cap 的遍历方向）。
#[derive(Clone, Copy, Debug)]
struct LoopEdge {
    edge: usize,
    cap_start_vertex: usize,
    cap_end_vertex: usize,
    cap_reversed_vs_curve: bool,
    curve: usize,
}

/// 删除“退化边界 trim”：边界边在 3D 上是一个点（起止端点重合、曲线退化）。
///
/// 这类边是周期曲面极点/轴端的参数表示，不是可封盖的开口；把它们从所属
/// 环里删除后，剩余边仍应闭合。每个环至少保留 2 条 trim，否则不删（保守）。
fn remove_degenerate_boundary_trims(brep: &mut Brep, tolerance: f64) -> OpsResult<usize> {
    let (usage, using_trims) = edge_usage(brep);
    let mut loop_of_trim = vec![usize::MAX; brep.trims.len()];
    for (loop_index, loop_) in brep.loops.iter().enumerate() {
        for trim in &loop_.trims {
            if let Some(slot) = loop_of_trim.get_mut(*trim) {
                *slot = loop_index;
            }
        }
    }
    let threshold = tolerance.max(1e-9) * 10.0;
    let mut candidates: Vec<(usize, usize)> = Vec::new();
    for (edge_index, count) in usage.iter().enumerate() {
        if *count != 1 {
            continue;
        }
        let edge = &brep.edges[edge_index];
        let Some(trim_index) = using_trims[edge_index].first().copied() else {
            continue;
        };
        let Some(loop_index) = loop_of_trim.get(trim_index).copied() else {
            continue;
        };
        if loop_index == usize::MAX {
            continue;
        }
        let (Some(start), Some(end)) = (
            edge.vertex_start.and_then(|index| brep.vertices.get(index)),
            edge.vertex_end.and_then(|index| brep.vertices.get(index)),
        ) else {
            continue;
        };
        if start.point.distance_to(end.point) > threshold {
            continue;
        }
        let Some(curve) = brep.curves.get(edge.curve) else {
            continue;
        };
        if !curve_is_degenerate(curve, tolerance)? {
            continue;
        }
        candidates.push((trim_index, loop_index));
    }
    if candidates.is_empty() {
        return Ok(0);
    }
    // 按环检查保留数量，删除后至少 2 条 trim。
    let mut per_loop: std::collections::BTreeMap<usize, Vec<usize>> =
        std::collections::BTreeMap::new();
    for (trim_index, loop_index) in &candidates {
        per_loop.entry(*loop_index).or_default().push(*trim_index);
    }
    let mut removable: std::collections::BTreeSet<usize> = std::collections::BTreeSet::new();
    for (loop_index, trims) in per_loop {
        let Some(loop_) = brep.loops.get(loop_index) else {
            continue;
        };
        if loop_.trims.len() <= trims.len() + 1 {
            continue;
        }
        removable.extend(trims);
    }
    if removable.is_empty() {
        return Ok(0);
    }
    for loop_ in brep.loops.iter_mut() {
        loop_.trims.retain(|trim| !removable.contains(trim));
    }
    Ok(removable.len())
}

fn chain_boundary_loops(
    brep: &Brep,
    boundary: &[usize],
    using_trims: &[Vec<usize>],
) -> OpsResult<Vec<Vec<LoopEdge>>> {
    let mut edges: Vec<LoopEdge> = Vec::with_capacity(boundary.len());
    for edge_index in boundary {
        let edge = brep
            .edges
            .get(*edge_index)
            .ok_or_else(|| OpsError::new("cap.topology", format!("边界 edge {edge_index} 越界")))?;
        let (Some(vertex_start), Some(vertex_end)) = (edge.vertex_start, edge.vertex_end) else {
            return Err(OpsError::new(
                "cap.vertices",
                format!("边界 edge {edge_index} 缺少 vertexStart/vertexEnd，无法串接边界环"),
            ));
        };
        let trims = &using_trims[*edge_index];
        if trims.len() != 1 {
            return Err(OpsError::new(
                "cap.boundary",
                format!("边界 edge {edge_index} 的 trim 数 {} != 1", trims.len()),
            ));
        }
        let trim_index = trims[0];
        let trim = &brep.trims[trim_index];
        let trim_reversed_to_edge = trim.reversed ^ edge.reversed_relative_to_curve();
        let (existing_start, existing_end) = if trim_reversed_to_edge {
            (vertex_end, vertex_start)
        } else {
            (vertex_start, vertex_end)
        };
        edges.push(LoopEdge {
            edge: *edge_index,
            cap_start_vertex: existing_end,
            cap_end_vertex: existing_start,
            cap_reversed_vs_curve: !trim.reversed,
            curve: edge.curve,
        });
    }

    // 顶点 → 边界边使用入射表。每条闭合自环边在同一个顶点上贡献两次入射。
    let mut incident: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (index, item) in edges.iter().enumerate() {
        incident
            .entry(item.cap_start_vertex)
            .or_default()
            .push(index);
        incident.entry(item.cap_end_vertex).or_default().push(index);
    }
    for (vertex, list) in &incident {
        if list.len() != 2 {
            return Err(OpsError::new(
                "cap.boundary",
                format!(
                    "边界顶点 {vertex} 关联 {} 条边界边使用（开放边界应恰好 2，非流形/断链）",
                    list.len()
                ),
            ));
        }
    }

    let mut used = vec![false; edges.len()];
    let mut loops: Vec<Vec<LoopEdge>> = Vec::new();
    for start in 0..edges.len() {
        if used[start] {
            continue;
        }
        let first = edges[start];
        if first.cap_start_vertex == first.cap_end_vertex {
            used[start] = true;
            loops.push(vec![first]);
            continue;
        }
        let mut current = start;
        let mut loop_edges = Vec::new();
        loop {
            used[current] = true;
            loop_edges.push(edges[current]);
            let next_vertex = edges[current].cap_end_vertex;
            if next_vertex == first.cap_start_vertex {
                break;
            }
            let candidates = incident.get(&next_vertex).ok_or_else(|| {
                OpsError::new(
                    "cap.boundary",
                    format!("边界在顶点 {next_vertex} 断开，无法闭合环"),
                )
            })?;
            let next_index = candidates
                .iter()
                .copied()
                .find(|index| !used[*index] && edges[*index].cap_start_vertex == next_vertex)
                .ok_or_else(|| {
                    OpsError::new(
                        "cap.boundary",
                        format!("边界在顶点 {next_vertex} 找不到方向一致的后续边"),
                    )
                })?;
            current = next_index;
        }
        loops.push(loop_edges);
    }
    if used.iter().any(|flag| !flag) {
        return Err(OpsError::new(
            "cap.boundary",
            "边界串接后仍有未使用边（存在多个断开的边界分量）",
        ));
    }
    Ok(loops)
}

/// 解析边界曲线的特征采样点数：沿自然参数域取 `0/1/16/…/16/16` 共 17 点。
///
/// P1 性能修复：旧实现用 `chord = (tolerance*1e-3).max(1e-9)` 做自适应折线化，
/// `tol=1e-6` 时每环约 13.1 万点（单次 16.3M 分配 / 586 MB），但这些点只用于
/// `fit_plane`、包围盒和共面判断，随后就被丢弃——最终 cap 的 trim 仍是解析
/// 曲线。拟合平面由任意 3 个不共线点即可确定，采样点本身又**落在曲线上**，
/// 再小的弦高也换不到平面精度；只有“相邻采样点之间的起伏”检测分辨率与间距
/// 有关，17 点对解析曲线（圆弧/椭圆）已足够：整圆必含四个四分点，包围盒与
/// 解析值一致，共面判断的偏差采样覆盖率为 `cos(π/16) ≈ 0.98`。
const FEATURE_SAMPLES: usize = 17;

/// 没有解析特征点的曲线（NURBS）的弦高下限系数：`scale * 1e-6`。
///
/// 关键在**尺度相关**而不是容差相关：采样点数随模型尺寸收敛，不会随
/// `tolerance` 趋近 1e-9 而无界增长。
const NURBS_CHORD_SCALE: f64 = 1e-6;

/// 一个边界环的平面盖计划。
struct LoopPlan {
    edges: Vec<LoopEdge>,
    origin: Point3,
    normal: Vec3,
    x_axis: Vec3,
    points: Vec<Point3>,
    polygon_uv: Vec<Uv>,
    natural_domain: geom_core::NaturalDomain,
}

/// 采集一条边界曲线用于平面拟合/共面判断的采样点（**自然参数方向**）。
///
/// 解析曲线（直线/圆弧/椭圆/折线/复合曲线）直接给出几何特征点，不随
/// `tolerance` 加密；只有 NURBS 退化为尺度相关弦高的自适应折线化。
fn boundary_samples(curve: &Curve, tolerance: f64) -> OpsResult<Vec<Point3>> {
    let mut points = Vec::new();
    collect_boundary_samples(curve, tolerance, &mut points)?;
    Ok(points)
}

fn collect_boundary_samples(
    curve: &Curve,
    tolerance: f64,
    points: &mut Vec<Point3>,
) -> OpsResult<()> {
    match curve {
        Curve::Line(line) => {
            points.push(line.start);
            points.push(line.end);
            Ok(())
        }
        Curve::Polyline(_) => {
            // 折线的几何就是它的顶点（`sample_curve_points` 对折线即返回顶点，
            // 闭合时补上首点），不存在“加密提高精度”。
            points.extend(sample_curve_points(curve, tolerance)?);
            Ok(())
        }
        Curve::Arc(_) | Curve::Ellipse(_) => {
            let domain = any_domain(curve)
                .ok_or_else(|| OpsError::new("cap.topology", "边界曲线参数域非法，无法采样"))?;
            for index in 0..FEATURE_SAMPLES {
                let fraction = index as f64 / (FEATURE_SAMPLES - 1) as f64;
                let parameter = domain[0] + (domain[1] - domain[0]) * fraction;
                let point = evaluate_any(curve, parameter)?;
                if !point.is_finite() {
                    return Err(OpsError::new(
                        "cap.topology",
                        "边界曲线在特征参数处给出非有限点（曲线退化/参数域非法）",
                    ));
                }
                points.push(point);
            }
            Ok(())
        }
        Curve::PolyCurve(polycurve) => {
            for segment in &polycurve.segments {
                collect_boundary_samples(segment, tolerance, points)?;
            }
            Ok(())
        }
        Curve::Nurbs(_) => {
            let scale = curve_scale(curve)?;
            let chord = (tolerance * 1e-3).max(scale * NURBS_CHORD_SCALE).max(1e-12);
            points.extend(sample_curve_points(curve, chord)?);
            Ok(())
        }
    }
}

impl LoopPlan {
    fn analyze(brep: &Brep, loop_edges: &[LoopEdge], tolerance: f64) -> OpsResult<Self> {
        let mut points: Vec<Point3> = Vec::new();
        for item in loop_edges {
            let curve = brep.curves.get(item.curve).ok_or_else(|| {
                OpsError::new(
                    "cap.topology",
                    format!("边界 edge {} 的曲线越界", item.edge),
                )
            })?;
            let samples = boundary_samples(curve, tolerance)?;
            if samples.is_empty() {
                continue;
            }
            if item.cap_reversed_vs_curve {
                points.extend(samples.iter().rev().copied());
            } else {
                points.extend(samples.iter().copied());
            }
        }
        if points.len() < 3 {
            return Err(OpsError::new(
                "cap.degenerate",
                "边界环采样点少于 3 个，无法生成平面盖",
            ));
        }
        let (origin, fitted_normal, _) = fit_plane(&points)
            .map_err(|_| OpsError::new("cap.unsupported", "边界环退化/共线，无法确定封盖平面"))?;
        let mut normal = fitted_normal
            .normalized()
            .ok_or_else(|| OpsError::new("cap.unsupported", "边界环平面法向退化，无法封盖"))?;
        // 平面基：优先用第一段方向投影，退化时用任意垂直向量。
        // 该投影对法向取正负不敏感，因此可以先定基再定向。
        let x_axis = loop_edges
            .first()
            .and_then(|item| {
                let curve = brep.curves.get(item.curve)?;
                let domain = any_domain(curve)?;
                let samples = [
                    evaluate_any(curve, domain[0]).ok()?,
                    evaluate_any(curve, domain[1]).ok()?,
                ];
                let direction = samples[1] - samples[0];
                (direction - normal * normal.dot(direction)).normalized()
            })
            .unwrap_or_else(|| arbitrary_perpendicular(normal));

        // 壳定向：cap 的 pcurve 环必须是“外环”（在 (x_axis, y_axis) 基里逆时针），
        // 否则体积符号/壳定向会跟着翻。`fit_plane` 的法向符号由“最远点/最宽垂直
        // 方向”决定，采样集变化可能让它翻转；这里用有符号面积显式校正，保证结果
        // 与采样密度无关（解析/尺度相关采样都成立）。
        let project = |axis: Vec3| -> Vec<Uv> {
            points
                .iter()
                .map(|point| {
                    let relative = *point - origin;
                    [relative.dot(x_axis), relative.dot(axis)]
                })
                .collect()
        };
        let mut polygon_uv = project(normal.cross(x_axis));
        if crate::uv::signed_area(&polygon_uv) < 0.0 {
            normal = -normal;
            polygon_uv = project(normal.cross(x_axis));
        }

        let mut max_deviation = 0.0_f64;
        for point in &points {
            max_deviation = max_deviation.max((*point - origin).dot(normal).abs());
        }
        let planar_tolerance = tolerance.max(1e-9);
        if max_deviation > planar_tolerance {
            return Err(OpsError::new(
                "cap.unsupported",
                format!(
                    "边界非共面（最大离面距离 {max_deviation} > 容差 {planar_tolerance}），曲面盖留后续"
                ),
            ));
        }
        let natural_domain = natural_domain_from_polygon(&polygon_uv)
            .ok_or_else(|| OpsError::new("cap.degenerate", "边界环投影到平面后包围盒退化"))?;
        Ok(Self {
            edges: loop_edges.to_vec(),
            origin,
            normal,
            x_axis,
            points,
            polygon_uv,
            natural_domain,
        })
    }
}

fn reject_nested_coplanar(plans: &[LoopPlan]) -> OpsResult<()> {
    for first in 0..plans.len() {
        for second in (first + 1)..plans.len() {
            let a = &plans[first];
            let b = &plans[second];
            if a.normal.dot(b.normal).abs() < 1.0 - 1e-6 {
                continue;
            }
            if (b.origin - a.origin).dot(a.normal).abs() > 1e-6 {
                continue;
            }
            // 把 b 的采样点投影到 a 的平面基，检查两个环是否互相嵌套。
            let y_axis = a.normal.cross(a.x_axis);
            let b_polygon: Vec<Uv> = b
                .points
                .iter()
                .map(|point| {
                    let relative = *point - a.origin;
                    [relative.dot(a.x_axis), relative.dot(y_axis)]
                })
                .collect();
            if b_polygon.len() < 3 {
                continue;
            }
            let a_inside_b = a
                .polygon_uv
                .iter()
                .any(|point| point_in_polygon(*point, &b_polygon));
            let b_inside_a = b_polygon
                .iter()
                .any(|point| point_in_polygon(*point, &a.polygon_uv));
            if a_inside_b || b_inside_a {
                return Err(OpsError::new(
                    "cap.unsupported",
                    "检测到嵌套共面边界（孔盖），M5.4 只支持每个开口独立平面盖",
                ));
            }
        }
    }
    Ok(())
}

fn add_planar_cap_face(brep: &mut Brep, plan: &LoopPlan, tolerance: f64) -> OpsResult<()> {
    let plane = PlaneSurface {
        origin: plan.origin,
        normal: plan.normal,
        x_axis: plan.x_axis,
    };
    let surface = Surface::Plane(plane.clone());
    let surface_index = append_surface(brep, surface.clone());
    let options = ProjectionOptions {
        tolerance: tolerance.max(1e-9),
        chord_tolerance: tolerance.max(1e-9),
        require_on_surface: true,
        intersection_seeds: false,
        ..ProjectionOptions::default()
    };
    let mut trims = Vec::with_capacity(plan.edges.len());
    let mut pcurve_points: Vec<Uv> = Vec::new();
    // pcurve 采样只用于求自然域包围盒，且 pcurve 本身保持解析曲线；这里同样
    // 不能按封盖容差加密：tol=1e-9 时 chord=1e-9 会让整圆 pcurve 采出几十万点
    // （P1 修复前 tol=1e-9 单次 200 ms）。改用与封盖尺度相关的弦高，点数与容差
    // 无关；自然域包围盒的相对精度仍为 1e-6 量级。
    let plane_scale = crate::uv::bounding_box(&plan.polygon_uv)
        .map(|(minimum, maximum)| {
            let delta = [maximum[0] - minimum[0], maximum[1] - minimum[1]];
            (delta[0] * delta[0] + delta[1] * delta[1]).sqrt()
        })
        .unwrap_or(1.0)
        .max(1e-12);
    let pcurve_chord = (plane_scale * NURBS_CHORD_SCALE).max(1e-12);
    for item in &plan.edges {
        let curve = brep.curves.get(item.curve).cloned().ok_or_else(|| {
            OpsError::new("cap.topology", format!("边界曲线 {} 越界", item.curve))
        })?;
        let mapped = curve_to_uv_curve(&curve, &surface, &options)?;
        let mapped = if item.cap_reversed_vs_curve {
            reverse_curve(&mapped)?
        } else {
            mapped
        };
        pcurve_points.extend(sample_pcurve(&mapped, pcurve_chord)?);
        let curve_2d = append_curve(brep, mapped);
        let trim = append_trim(
            brep,
            Trim {
                curve_2d: Some(curve_2d),
                curve_3d: Some(item.curve),
                edge: Some(item.edge),
                reversed: item.cap_reversed_vs_curve,
                tolerance: tolerance.max(CONSTRUCT_TOLERANCE),
                start: None,
                end: None,
            },
        );
        trims.push(trim);
    }
    let natural_domain = natural_domain_from_polygon(&pcurve_points)
        .or(Some(plan.natural_domain))
        .ok_or_else(|| OpsError::new("cap.degenerate", "封盖自然域退化"))?;
    let loop_index = append_loop(brep, LoopKind::Outer, trims);
    let face = append_face(brep, surface_index, vec![loop_index]);
    brep.ensure_face_attributes();
    brep.face_attributes[face] = FaceAttributes {
        natural_domain: Some(natural_domain),
        trim_history: None,
    };
    Ok(())
}

/* ───────────────────────── 手工追加拓扑对象 ───────────────────────── */

fn append_surface(brep: &mut Brep, surface: Surface) -> usize {
    let index = brep.surfaces.len();
    brep.surfaces.push(surface);
    index
}

fn append_curve(brep: &mut Brep, curve: Curve) -> usize {
    let index = brep.curves.len();
    brep.curves.push(curve);
    if brep.curve_attributes.len() < brep.curves.len() {
        brep.curve_attributes
            .resize(brep.curves.len(), Default::default());
    }
    index
}

fn append_trim(brep: &mut Brep, trim: Trim) -> usize {
    let index = brep.trims.len();
    brep.trims.push(trim);
    index
}

fn append_loop(brep: &mut Brep, kind: LoopKind, trims: Vec<usize>) -> usize {
    let index = brep.loops.len();
    brep.loops.push(Loop { kind, trims });
    index
}

fn append_face(brep: &mut Brep, surface: usize, loops: Vec<usize>) -> usize {
    let index = brep.faces.len();
    brep.faces.push(Face {
        surface,
        loops,
        reversed: false,
    });
    index
}

fn arbitrary_perpendicular(normal: Vec3) -> Vec3 {
    let helper = if normal.x.abs() <= normal.y.abs() && normal.x.abs() <= normal.z.abs() {
        Vec3::X
    } else if normal.y.abs() <= normal.z.abs() {
        Vec3::Y
    } else {
        Vec3::Z
    };
    let perpendicular = helper - normal * normal.dot(helper);
    perpendicular.normalized().unwrap_or(Vec3::X)
}

/* ───────────────────────── 模块内小测试 ───────────────────────── */

#[cfg(test)]
mod tests {
    use super::{
        chain_boundary_loops, compact_edges_and_vertices, edge_usage, prune_unreferenced, LoopPlan,
        FEATURE_SAMPLES,
    };
    use geom_core::brep::{Brep, Face, Loop, LoopKind, Trim};
    use geom_core::curve::{ArcCurve, Curve, PolylineCurve};
    use geom_core::math::{Point3, Vec3};
    use geom_core::surface::{PlaneSurface, Surface};

    /// 一条完整圆弧构成的开口圆柱侧面（半径 2、高 5）。
    fn open_cylinder() -> Brep {
        let profile = Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius: 2.0,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::TAU,
        });
        crate::extrude_surface(&profile, Vec3::new(0.0, 0.0, 5.0)).expect("开口圆柱侧面")
    }

    /// 边界环（两个整圆）。
    fn cap_loops(brep: &Brep) -> Vec<Vec<super::LoopEdge>> {
        let (usage, using_trims) = edge_usage(brep);
        let boundary: Vec<usize> = usage
            .iter()
            .enumerate()
            .filter(|(_, count)| **count == 1)
            .map(|(edge, _)| edge)
            .collect();
        chain_boundary_loops(brep, &boundary, &using_trims).expect("边界环串接")
    }

    /// 一个单面矩形（4 条边各被一条 trim 使用）。
    fn single_quad() -> Brep {
        let mut brep = Brep::new(1e-6);
        brep.flags.topology_complete = true;
        let surface = PlaneSurface {
            origin: Point3::ORIGIN,
            normal: geom_core::Vec3::Z,
            x_axis: geom_core::Vec3::X,
        };
        brep.surfaces.push(Surface::Plane(surface));
        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ];
        for (index, corner) in corners.iter().enumerate() {
            brep.vertices.push(geom_core::Vertex {
                point: *corner,
                tolerance: 1e-6,
            });
            brep.curves.push(Curve::Polyline(PolylineCurve {
                reversed: false,
                points: vec![*corner, corners[(index + 1) % 4]],
                closed: false,
            }));
        }
        for index in 0..4 {
            brep.edges.push(geom_core::Edge {
                curve: index,
                vertex_start: Some(index),
                vertex_end: Some((index + 1) % 4),
                tolerance: 1e-6,
                domain: None,
            });
        }
        for index in 0..4 {
            brep.trims.push(Trim {
                curve_2d: None,
                curve_3d: Some(index),
                edge: Some(index),
                reversed: false,
                tolerance: 1e-6,
                start: None,
                end: None,
            });
        }
        brep.loops.push(Loop {
            kind: LoopKind::Outer,
            trims: vec![0, 1, 2, 3],
        });
        brep.faces.push(Face {
            surface: 0,
            loops: vec![0],
            reversed: false,
        });
        brep
    }

    #[test]
    fn edge_usage_counts_boundary_once() {
        let brep = single_quad();
        let (counts, trims) = edge_usage(&brep);
        assert_eq!(counts, vec![1, 1, 1, 1]);
        assert!(trims.iter().all(|list| list.len() == 1));
    }

    #[test]
    fn prune_and_compact_drops_orphan_trim_and_edge() {
        let mut brep = single_quad();
        // 追加一条孤立 trim + edge（不被任何面引用）。
        brep.curves.push(Curve::Polyline(PolylineCurve {
            reversed: false,
            points: vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)],
            closed: false,
        }));
        brep.edges.push(geom_core::Edge {
            curve: 4,
            vertex_start: Some(0),
            vertex_end: Some(1),
            tolerance: 1e-6,
            domain: None,
        });
        brep.trims.push(Trim {
            curve_2d: None,
            curve_3d: Some(4),
            edge: Some(4),
            reversed: false,
            tolerance: 1e-6,
            start: None,
            end: None,
        });
        assert_eq!(brep.trims.len(), 5);
        prune_unreferenced(&mut brep);
        assert_eq!(brep.trims.len(), 4);
        assert_eq!(brep.edges.len(), 4);
        compact_edges_and_vertices(&mut brep);
        assert_eq!(brep.vertices.len(), 4);
    }

    /// 结构性性能断言：cap 平面拟合的采样点数**与容差无关**且保持在特征点量级。
    ///
    /// P0 的根因是 `tolerance*1e-3` 弦高在 tol=1e-6 时让每环采 131 073 点、
    /// 单次 16.3M 次分配/586 MB。这里不依赖墙钟，直接约束点数上界：解析边界
    /// （直线/圆弧/椭圆/折线/复合曲线）最多 `FEATURE_SAMPLES × 边数` 点。
    #[test]
    fn cap_plan_sampling_is_bounded_and_tolerance_independent() {
        let sheet = open_cylinder();
        let loops = cap_loops(&sheet);
        assert_eq!(loops.len(), 2, "开口圆柱应有 2 个边界环");
        let mut counts = Vec::new();
        for tolerance in [1e-3_f64, 1e-6, 1e-9] {
            for loop_ in &loops {
                let plan = LoopPlan::analyze(&sheet, loop_, tolerance).expect("平面盖计划");
                assert!(
                    plan.points.len() <= FEATURE_SAMPLES * loop_.len(),
                    "每环采样点数必须 ≤ 特征点数×边数：{} > {}×{}",
                    plan.points.len(),
                    FEATURE_SAMPLES,
                    loop_.len()
                );
                assert!(
                    plan.points.len() < 1_000,
                    "解析边界不应退化为密集采样：{} 点",
                    plan.points.len()
                );
                counts.push(plan.points.len());
            }
        }
        assert!(
            counts.iter().all(|count| *count == counts[0]),
            "采样点数必须与容差无关：{counts:?}"
        );
    }
}
