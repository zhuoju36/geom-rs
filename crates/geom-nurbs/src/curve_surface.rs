//! 曲线-曲面求交（M4.0）。
//!
//! 目标：对 `geom_core::Curve`（Line/Arc/Polyline/Nurbs）与
//! `geom_core::Surface`（NURBS + 全部解析曲面）给出**可解释**的离散交点。
//!
//! 算法分三步：
//! 1. **粗筛**：曲线自适应折线化；曲面在参数域上切成 `(u, v)` 网格单元，
//!    每个单元用 3×3 采样点 + 导数上界扩张成保守 AABB，再对单元建 BVH。
//!    曲线折线段 AABB 查 BVH 得到候选单元；平面没有曲率，直接用折线段与
//!    平面的符号距离过零/近零做候选（无需网格）。
//! 2. **精化**：以候选 `(t, u, v)` 为初值解 `F(t,u,v) = C(t) - S(u,v) = 0`。
//!    雅可比 `J = [C'(t), -S_u, -S_v]`，先用带主元的 3×3 Newton；矩阵近奇异
//!    时退化为 Levenberg–Marquardt（`JᵀJ + λI`），仍然只接受残差达标的解。
//! 3. **判定/去重**：残差 ≤ `tolerance` 才报告；相切/奇异（曲线切向落在切平面内）
//!    标 `transverse = false`，不伪造交点。未收敛的候选跳过并计入 warning；
//!    对近距失败候选再做一次「点到曲面距离」的 1D 极小化，只有最小距离
//!    ≤ `tolerance` 才接受为相切接触——这是相切（Jacobian 奇异、3D Newton
//!    无法沿零空间移动）的主要补偿路径。
//!
//! 已知限制：
//! - 曲线整体落在曲面上（重合）不返回离散点，只给 warning；
//! - 部分重合/自交曲面、极端相切（距离略大于容差）只能跳过；
//! - 只处理曲线-曲面，不含曲面-曲面（M4.3）。

use std::f64::consts::TAU;

use geom_core::math::{Point3, Vec3};
use geom_core::{Curve, NurbsCurve, Surface};

use crate::basis::nonzero_spans;
use crate::curve::{
    adaptive_polyline, curve_domain, derivatives, evaluate, to_nurbs, CurvePolyline,
    PolylineOptions,
};
use crate::error::NurbsError;
use crate::surface::{
    evaluate_surface, is_periodic, surface_derivatives, surface_domain, validate_surface,
};

/* ───────────────────────────── 公共类型 ───────────────────────────── */

/// 求交失败原因。所有变体都可读，且区分曲线/曲面/选项问题。
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum IntersectError {
    /// 曲线自身非法（结点/权重/退化几何等）。
    Curve(NurbsError),
    /// 曲面自身非法（轴为零、权重非法、参数域缺失等）。
    Surface(NurbsError),
    /// 选项非法。
    InvalidOptions(String),
}

impl std::fmt::Display for IntersectError {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Curve(error) => write!(formatter, "curve: {error}"),
            Self::Surface(error) => write!(formatter, "surface: {error}"),
            Self::InvalidOptions(message) => write!(formatter, "options: {message}"),
        }
    }
}

impl std::error::Error for IntersectError {}

/// 曲线-曲面求交选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IntersectOptions {
    /// 接受的 3D 残差（模型单位）。默认 `1e-9`。
    pub tolerance: f64,
    /// Newton 收敛容差。默认 `1e-10`。
    pub convergence_tolerance: f64,
    /// 参数收敛/去重容差（相对参数域跨度）。默认 `1e-8`。
    pub parameter_tolerance: f64,
    /// 折线化弦高（只影响粗筛初值，不影响最终精度）。默认 `1e-3`。
    pub polyline_chord_tolerance: f64,
    /// Newton/LM 最大迭代次数。默认 `64`。
    pub max_iterations: usize,
    /// 解析/NURBS 曲面每个方向的基础网格数。默认 `6`（周期方向 ×2）。
    pub surface_samples: usize,
    /// 网格单元总数上限（控制建 BVH 的开销）。默认 `1024`。
    pub max_surface_cells: usize,
    /// 粗筛候选数上限。默认 `50000`。
    pub max_candidates: usize,
    /// 横截判定阈值：`|C'(t)·n| / (|C'||n|)` 小于该值视为相切。默认 `1e-6`。
    pub transverse_threshold: f64,
    /// 是否在 3D Newton 失败后做相切（距离极小化）补充搜索。默认 `true`。
    pub tangency_search: bool,
}

impl Default for IntersectOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-9,
            convergence_tolerance: 1e-10,
            parameter_tolerance: 1e-8,
            polyline_chord_tolerance: 1e-3,
            max_iterations: 64,
            surface_samples: 6,
            max_surface_cells: 1024,
            max_candidates: 50_000,
            transverse_threshold: 1e-6,
            tangency_search: true,
        }
    }
}

/// 一个曲线-曲面交点。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CurveSurfaceHit {
    /// 曲线参数 `t`（周期曲线已绕回一个周期内）。
    pub t: f64,
    /// 曲面 u 参数（周期方向已绕回）。
    pub u: f64,
    /// 曲面 v 参数。
    pub v: f64,
    /// 交点（取曲线上的求值点）。
    pub point: Point3,
    /// 单位曲线切向量；奇异点为 `ZERO`。
    pub curve_tangent: Vec3,
    /// 单位曲面法向；参数退化处为 `ZERO`。
    pub surface_normal: Vec3,
    /// 是否横截相交。相切/雅可比近奇异时为 `false`。
    pub transverse: bool,
    /// 3D 残差 `|C(t) - S(u,v)|`。
    pub residual: f64,
    /// 精化迭代次数。
    pub iterations: usize,
    /// 是否达到 `convergence_tolerance` 与参数收敛；相切补偿路径可能为 `false`。
    pub converged: bool,
}

/// 带诊断信息的求交结果。
#[derive(Clone, Debug, PartialEq)]
pub struct IntersectReport {
    /// 交点（按曲线参数升序）。
    pub hits: Vec<CurveSurfaceHit>,
    /// 可读 warning：重合、候选超限、未收敛候选等。
    pub warnings: Vec<String>,
    /// 实际尝试的初始候选数。
    pub candidates: usize,
}

/// 曲线-曲面求交。
///
/// 返回按 `t` 升序的交点；无交点返回空 `Vec`。诊断信息用
/// [`intersect_curve_surface_report`]。
pub fn intersect_curve_surface(
    curve: &Curve,
    surface: &Surface,
    options: &IntersectOptions,
) -> Result<Vec<CurveSurfaceHit>, IntersectError> {
    Ok(intersect_curve_surface_report(curve, surface, options)?.hits)
}

/// 曲线-曲面求交（含 warning/候选数）。
pub fn intersect_curve_surface_report(
    curve: &Curve,
    surface: &Surface,
    options: &IntersectOptions,
) -> Result<IntersectReport, IntersectError> {
    validate_options(options)?;
    let nurbs = to_nurbs(curve).map_err(IntersectError::Curve)?;
    let domain = curve_domain(&nurbs).map_err(IntersectError::Curve)?;
    if domain[1] <= domain[0] {
        return Err(IntersectError::Curve(NurbsError::new(
            "curve.domain",
            "曲线参数域长度必须为正",
        )));
    }
    // 批量入口：NURBS 控制网/权重完整校验一次；再求一次偏导，把「轴为零」等
    // 解析曲面问题在候选生成前暴露。循环内单点求值不再重复整网格扫描（P2）。
    validate_surface(surface).map_err(IntersectError::Surface)?;
    surface_derivatives(surface, 0.0, 0.0).map_err(IntersectError::Surface)?;

    let polyline_options = PolylineOptions {
        chord_tolerance: options
            .polyline_chord_tolerance
            .max(options.tolerance)
            .max(1e-12),
        angle_tolerance: 0.35,
        max_depth: 22,
        min_segments: 1,
    };
    let polyline = adaptive_polyline(&nurbs, polyline_options).map_err(IntersectError::Curve)?;
    let mut warnings = Vec::new();
    if polyline.points.len() < 2 {
        return Ok(IntersectReport {
            hits: Vec::new(),
            warnings,
            candidates: 0,
        });
    }
    let scale = polyline_scale(&polyline);

    let plane = match surface {
        Surface::Plane(plane) => Some(PlaneFrame::new(plane)?),
        _ => None,
    };
    let grid = match &plane {
        Some(_) => None,
        None => Some(SurfaceGrid::build(surface, &polyline, options, scale)?),
    };
    let space = match (&grid, &plane) {
        (Some(grid), _) => ParamSpace {
            u_bounds: grid.u_bounds,
            v_bounds: grid.v_bounds,
            periodic_u: is_periodic(surface).0,
            periodic_v: is_periodic(surface).1,
        },
        (None, Some(frame)) => plane_param_space(frame, &polyline, options, scale),
        (None, None) => {
            return Err(IntersectError::Surface(NurbsError::new(
                "surface.parameters",
                "无法为曲面建立候选参数范围",
            )))
        }
    };

    let periodic = nurbs.periodic;
    let problem = Problem {
        curve: &nurbs,
        surface,
        polyline: &polyline,
        options,
        curve_domain: domain,
        curve_periodic: periodic,
        scale,
        plane,
        grid,
        space,
    };

    if problem.curve_lies_on_surface()? {
        warnings.push("曲线整体位于曲面上（重合），离散交点不唯一，未返回交点".to_string());
        return Ok(IntersectReport {
            hits: Vec::new(),
            warnings,
            candidates: 0,
        });
    }

    let (candidates, capped) = problem.collect_candidates();
    if capped {
        warnings.push(format!(
            "候选数超过上限 {}，其余候选已跳过",
            options.max_candidates
        ));
    }
    let candidate_count = candidates.len();
    let mut hits = Vec::new();
    let mut failed = 0usize;
    let mut tangency_attempts = 0usize;
    for candidate in &candidates {
        match problem.refine(candidate.t, candidate.u, candidate.v) {
            RefineOutcome::Hit(hit) => hits.push(hit),
            RefineOutcome::Rejected { residual } => {
                let mut accepted = false;
                if options.tangency_search && residual <= problem.contact_gate() {
                    tangency_attempts += 1;
                    if let Some(hit) = problem.refine_tangency(candidate) {
                        hits.push(hit);
                        accepted = true;
                    }
                }
                if !accepted {
                    failed += 1;
                }
            }
            RefineOutcome::Failed => failed += 1,
        }
    }
    if failed > 0 {
        warnings.push(format!(
            "{failed} 个候选未收敛/残差超限，已跳过（不伪造交点）"
        ));
    }
    let hits = problem.dedupe_and_sort(hits);
    if tangency_attempts > 0 && hits.iter().any(|hit| !hit.transverse) {
        warnings.push(format!(
            "{tangency_attempts} 个候选经相切/奇异补偿，命中标记 transverse=false"
        ));
    }
    Ok(IntersectReport {
        hits,
        warnings,
        candidates: candidate_count,
    })
}

/* ───────────────────────────── 选项校验 ───────────────────────────── */

fn validate_options(options: &IntersectOptions) -> Result<(), IntersectError> {
    let positive = |value: f64| value.is_finite() && value > 0.0;
    for (name, value) in [
        ("tolerance", options.tolerance),
        ("convergence_tolerance", options.convergence_tolerance),
        ("parameter_tolerance", options.parameter_tolerance),
        ("polyline_chord_tolerance", options.polyline_chord_tolerance),
        ("transverse_threshold", options.transverse_threshold),
    ] {
        if !positive(value) {
            return Err(IntersectError::InvalidOptions(format!(
                "{name} 必须是有限正数，实际为 {value}"
            )));
        }
    }
    if options.transverse_threshold >= 1.0 {
        return Err(IntersectError::InvalidOptions(
            "transverse_threshold 必须小于 1".to_string(),
        ));
    }
    if options.max_iterations == 0 {
        return Err(IntersectError::InvalidOptions(
            "max_iterations 必须 >= 1".to_string(),
        ));
    }
    if options.surface_samples < 2 {
        return Err(IntersectError::InvalidOptions(
            "surface_samples 必须 >= 2".to_string(),
        ));
    }
    if options.max_surface_cells < 4 {
        return Err(IntersectError::InvalidOptions(
            "max_surface_cells 必须 >= 4".to_string(),
        ));
    }
    if options.max_candidates == 0 {
        return Err(IntersectError::InvalidOptions(
            "max_candidates 必须 >= 1".to_string(),
        ));
    }
    Ok(())
}

/* ───────────────────────────── 基础几何 ───────────────────────────── */

#[derive(Clone, Copy, Debug)]
pub(crate) struct Aabb {
    pub(crate) min: [f64; 3],
    pub(crate) max: [f64; 3],
}

impl Aabb {
    pub(crate) fn empty() -> Self {
        Self {
            min: [f64::INFINITY; 3],
            max: [f64::NEG_INFINITY; 3],
        }
    }

    pub(crate) fn from_point(point: Point3) -> Self {
        Self {
            min: point.to_array(),
            max: point.to_array(),
        }
    }

    pub(crate) fn from_points(points: &[Point3]) -> Option<Self> {
        let mut bounds = Self::empty();
        for point in points {
            bounds = bounds.union(Self::from_point(*point));
        }
        bounds.is_finite().then_some(bounds)
    }

    pub(crate) fn from_two(a: Point3, b: Point3) -> Self {
        Self::from_point(a).union(Self::from_point(b))
    }

    pub(crate) fn union(self, other: Self) -> Self {
        Self {
            min: [
                self.min[0].min(other.min[0]),
                self.min[1].min(other.min[1]),
                self.min[2].min(other.min[2]),
            ],
            max: [
                self.max[0].max(other.max[0]),
                self.max[1].max(other.max[1]),
                self.max[2].max(other.max[2]),
            ],
        }
    }

    pub(crate) fn expand(self, margin: f64) -> Self {
        Self {
            min: [
                self.min[0] - margin,
                self.min[1] - margin,
                self.min[2] - margin,
            ],
            max: [
                self.max[0] + margin,
                self.max[1] + margin,
                self.max[2] + margin,
            ],
        }
    }

    pub(crate) fn overlaps(self, other: Self) -> bool {
        self.min[0] <= other.max[0]
            && self.max[0] >= other.min[0]
            && self.min[1] <= other.max[1]
            && self.max[1] >= other.min[1]
            && self.min[2] <= other.max[2]
            && self.max[2] >= other.min[2]
    }

    pub(crate) fn is_finite(self) -> bool {
        self.min
            .iter()
            .chain(self.max.iter())
            .all(|value| value.is_finite())
    }

    pub(crate) fn longest_axis(self) -> usize {
        let extents = [
            self.max[0] - self.min[0],
            self.max[1] - self.min[1],
            self.max[2] - self.min[2],
        ];
        let mut axis = 0;
        for index in 1..3 {
            if extents[index] > extents[axis] {
                axis = index;
            }
        }
        axis
    }

    pub(crate) fn center_axis(self, axis: usize) -> f64 {
        0.5 * (self.min[axis] + self.max[axis])
    }
}

/* ───────────────────────────── BVH ───────────────────────────── */

const BVH_LEAF_SIZE: usize = 8;

enum BvhNode {
    Leaf {
        bbox: Aabb,
        start: usize,
        end: usize,
    },
    Branch {
        bbox: Aabb,
        left: usize,
        right: usize,
    },
}

impl BvhNode {
    fn bbox(&self) -> Aabb {
        match self {
            Self::Leaf { bbox, .. } | Self::Branch { bbox, .. } => *bbox,
        }
    }
}

/// 轴对齐包围盒 BVH。只用于粗筛，不追求最优树形。
///
/// M5.0 起对 `surface_surface` 的 patch 剔除复用（`pub(crate)`）。
pub(crate) struct Bvh {
    nodes: Vec<BvhNode>,
    order: Vec<usize>,
    boxes: Vec<Aabb>,
    root: Option<usize>,
}

impl Bvh {
    pub(crate) fn build(boxes: Vec<Aabb>) -> Self {
        let count = boxes.len();
        let mut tree = Self {
            nodes: Vec::new(),
            order: (0..count).collect(),
            boxes,
            root: None,
        };
        if count > 0 {
            let mut order = std::mem::take(&mut tree.order);
            let root = tree.build_node(&mut order, 0);
            tree.order = order;
            tree.root = Some(root);
        }
        tree
    }

    fn build_node(&mut self, order: &mut [usize], start: usize) -> usize {
        let mut bbox = Aabb::empty();
        for index in order.iter() {
            bbox = bbox.union(self.boxes[*index]);
        }
        if order.len() <= BVH_LEAF_SIZE {
            let node = self.nodes.len();
            self.nodes.push(BvhNode::Leaf {
                bbox,
                start,
                end: start + order.len(),
            });
            return node;
        }
        let axis = bbox.longest_axis();
        let (left, right) = order.split_at_mut(order.len() / 2);
        left.sort_by(|a, b| {
            self.boxes[*a]
                .center_axis(axis)
                .total_cmp(&self.boxes[*b].center_axis(axis))
        });
        right.sort_by(|a, b| {
            self.boxes[*a]
                .center_axis(axis)
                .total_cmp(&self.boxes[*b].center_axis(axis))
        });
        // split_at_mut 后的右半段在原始切片里紧接左半段：分别递归排序即可。
        let left_node = self.build_node(left, start);
        let right_node = self.build_node(right, start + left.len());
        let node = self.nodes.len();
        self.nodes.push(BvhNode::Branch {
            bbox,
            left: left_node,
            right: right_node,
        });
        node
    }

    pub(crate) fn query(&self, query: Aabb, out: &mut Vec<usize>) {
        let Some(root) = self.root else {
            return;
        };
        let mut stack = vec![root];
        while let Some(index) = stack.pop() {
            let node = &self.nodes[index];
            if !node.bbox().overlaps(query) {
                continue;
            }
            match node {
                BvhNode::Leaf { start, end, .. } => {
                    out.extend_from_slice(&self.order[*start..*end]);
                }
                BvhNode::Branch { left, right, .. } => {
                    stack.push(*left);
                    stack.push(*right);
                }
            }
        }
    }

    /// 射线-包围盒 BVH 查询：把叶子索引追加到 `out`（顺序不确定，可能重复仅
    /// 当同一叶子被多个分支命中——本实现每个叶子只归属一个父分支，不会重复）。
    ///
    /// `direction` 应为**单位向量**；`max_distance` 为 `None` 时视为无穷远。
    pub(crate) fn query_ray(
        &self,
        origin: Point3,
        direction: Vec3,
        max_distance: Option<f64>,
        out: &mut Vec<usize>,
    ) {
        let Some(root) = self.root else {
            return;
        };
        let tmax = max_distance
            .filter(|value| value.is_finite() && *value >= 0.0)
            .unwrap_or(f64::INFINITY);
        let mut stack = vec![root];
        while let Some(index) = stack.pop() {
            let node = &self.nodes[index];
            if !ray_hits_aabb(node.bbox(), origin, direction, tmax) {
                continue;
            }
            match node {
                BvhNode::Leaf { start, end, .. } => {
                    out.extend_from_slice(&self.order[*start..*end]);
                }
                BvhNode::Branch { left, right, .. } => {
                    stack.push(*left);
                    stack.push(*right);
                }
            }
        }
    }
}

/// 射线（`t ∈ [0, tmax]`）是否与 AABB 相交（slab 法）。
pub(crate) fn ray_hits_aabb(bounds: Aabb, origin: Point3, direction: Vec3, tmax: f64) -> bool {
    let mut near = 0.0f64;
    let mut far = tmax;
    let origins = origin.to_array();
    let directions = direction.to_array();
    for axis in 0..3 {
        let o = origins[axis];
        let d = directions[axis];
        if d.abs() <= 1e-300 {
            if o < bounds.min[axis] || o > bounds.max[axis] {
                return false;
            }
            continue;
        }
        let inverse = 1.0 / d;
        let mut first = (bounds.min[axis] - o) * inverse;
        let mut second = (bounds.max[axis] - o) * inverse;
        if first > second {
            std::mem::swap(&mut first, &mut second);
        }
        near = near.max(first);
        far = far.min(second);
        if near > far {
            return false;
        }
    }
    true
}

/* ───────────────────────────── 曲面网格 ───────────────────────────── */

#[derive(Clone, Copy, Debug)]
struct SurfaceCell {
    bbox: Aabb,
    center_u: f64,
    center_v: f64,
    center_point: Point3,
}

struct SurfaceGrid {
    u_bounds: [f64; 2],
    v_bounds: [f64; 2],
    cells: Vec<SurfaceCell>,
    tree: Bvh,
}

impl SurfaceGrid {
    fn build(
        surface: &Surface,
        polyline: &CurvePolyline,
        options: &IntersectOptions,
        scale: f64,
    ) -> Result<Self, IntersectError> {
        let (u_bounds, v_bounds) = surface_parameter_bounds(surface, polyline, options, scale)?;
        let (u_count, v_count) = grid_counts(surface, u_bounds, v_bounds, options);
        let mut cells = Vec::with_capacity(u_count * v_count);
        for iu in 0..u_count {
            let u0 = lerp(u_bounds[0], u_bounds[1], iu as f64 / u_count as f64);
            let u1 = lerp(u_bounds[0], u_bounds[1], (iu + 1) as f64 / u_count as f64);
            for iv in 0..v_count {
                let v0 = lerp(v_bounds[0], v_bounds[1], iv as f64 / v_count as f64);
                let v1 = lerp(v_bounds[0], v_bounds[1], (iv + 1) as f64 / v_count as f64);
                cells.push(build_cell(surface, u0, u1, v0, v1, scale)?);
            }
        }
        let boxes: Vec<Aabb> = cells.iter().map(|cell| cell.bbox).collect();
        let tree = Bvh::build(boxes);
        Ok(Self {
            u_bounds,
            v_bounds,
            cells,
            tree,
        })
    }

    fn query(&self, query: Aabb, out: &mut Vec<usize>) {
        self.tree.query(query, out);
    }
}

fn build_cell(
    surface: &Surface,
    u0: f64,
    u1: f64,
    v0: f64,
    v1: f64,
    scale: f64,
) -> Result<SurfaceCell, IntersectError> {
    // 5×5 采样求 AABB；单元内任一点到最近采样点的参数距离不超过 1/(2(n-1))，
    // 用中值定理 + 一阶导上界得到保守扩张。对平面/双线性面片该扩张只剩
    // 很小的余量（远小于按整格导数积分的粗略上界），避免 BVH 候选爆炸。
    const SAMPLES_PER_AXIS: usize = 5;
    let mut samples = Vec::with_capacity(SAMPLES_PER_AXIS * SAMPLES_PER_AXIS);
    let step = 1.0 / (SAMPLES_PER_AXIS - 1) as f64;
    for iu in 0..SAMPLES_PER_AXIS {
        let u = lerp(u0, u1, iu as f64 * step);
        for iv in 0..SAMPLES_PER_AXIS {
            let v = lerp(v0, v1, iv as f64 * step);
            samples.push(evaluate_surface(surface, u, v).map_err(IntersectError::Surface)?);
        }
    }
    let bbox = Aabb::from_points(&samples).ok_or_else(|| {
        IntersectError::Surface(NurbsError::new(
            "surface.evaluation",
            "曲面网格单元采样点非有限",
        ))
    })?;
    let mut max_du: f64 = 0.0;
    let mut max_dv: f64 = 0.0;
    for iu in 0..3 {
        let u = lerp(u0, u1, iu as f64 * 0.5);
        for iv in 0..3 {
            let v = lerp(v0, v1, iv as f64 * 0.5);
            let partials = surface_derivatives(surface, u, v).map_err(IntersectError::Surface)?;
            max_du = max_du.max(partials.du.length());
            max_dv = max_dv.max(partials.dv.length());
        }
    }
    // 2 倍安全系数，覆盖 3×3 导数采样对单元内部导数的低估。
    let margin = 2.0 * 0.5 * step * (max_du * (u1 - u0) + max_dv * (v1 - v0)) + scale * 1e-12;
    let (center_u, center_v) = (lerp(u0, u1, 0.5), lerp(v0, v1, 0.5));
    let center_point =
        evaluate_surface(surface, center_u, center_v).map_err(IntersectError::Surface)?;
    Ok(SurfaceCell {
        bbox: bbox.expand(margin),
        center_u,
        center_v,
        center_point,
    })
}

fn grid_counts(
    surface: &Surface,
    u_bounds: [f64; 2],
    v_bounds: [f64; 2],
    options: &IntersectOptions,
) -> (usize, usize) {
    let base = options.surface_samples.max(2);
    let (periodic_u, periodic_v) = is_periodic(surface);
    let mut u_count = if periodic_u { base * 2 } else { base };
    let mut v_count = if periodic_v { base * 2 } else { base };
    if let Surface::Nurbs(nurbs) = surface {
        let spans_u =
            nonzero_spans(&nurbs.knots_u, nurbs.degree_u, nurbs.control_points.len()).len();
        let spans_v = nonzero_spans(
            &nurbs.knots_v,
            nurbs.degree_v,
            nurbs.control_points.first().map_or(0, Vec::len),
        )
        .len();
        u_count = (spans_u * 2).clamp(base, base * 4);
        v_count = (spans_v * 2).clamp(base, base * 4);
    }
    // 参数域很窄的方向不需要同样多的网格。
    let span_u = u_bounds[1] - u_bounds[0];
    let span_v = v_bounds[1] - v_bounds[0];
    if span_v > 0.0 && span_u / span_v > 64.0 {
        u_count = (u_count * 2).min(base * 8);
    } else if span_u > 0.0 && span_v / span_u > 64.0 {
        v_count = (v_count * 2).min(base * 8);
    }
    while u_count * v_count > options.max_surface_cells {
        if u_count >= v_count {
            u_count = (u_count / 2).max(2);
        } else {
            v_count = (v_count / 2).max(2);
        }
        if u_count == 2 && v_count == 2 {
            break;
        }
    }
    (u_count.max(2), v_count.max(2))
}

/// 为曲面建立候选参数范围：优先用自然参数域；无界方向从曲线折线点反推。
fn surface_parameter_bounds(
    surface: &Surface,
    polyline: &CurvePolyline,
    options: &IntersectOptions,
    scale: f64,
) -> Result<([f64; 2], [f64; 2]), IntersectError> {
    let margin = options.polyline_chord_tolerance * 2.0 + options.tolerance * 10.0 + scale * 1e-9;
    let natural = surface_domain(surface);
    let mut u_bounds = natural.map(|domain| domain.0).unwrap_or([0.0, 0.0]);
    let mut v_bounds = natural.map(|domain| domain.1).unwrap_or([0.0, 0.0]);
    let (u_bounded, v_bounded) = natural.map_or((false, false), |domain| {
        (
            domain.0[0].is_finite() && domain.0[1].is_finite(),
            domain.1[0].is_finite() && domain.1[1].is_finite(),
        )
    });

    let points = &polyline.points;
    let projected_range = |project: &dyn Fn(Point3) -> f64| -> [f64; 2] {
        let mut range = [f64::INFINITY, f64::NEG_INFINITY];
        for point in points {
            let value = project(*point);
            if value.is_finite() {
                range[0] = range[0].min(value);
                range[1] = range[1].max(value);
            }
        }
        range
    };
    let expand =
        |range: [f64; 2], margin: f64| -> [f64; 2] { [range[0] - margin, range[1] + margin] };

    match surface {
        Surface::Plane(plane) => {
            let x = plane.x_axis;
            let y = plane.y_axis();
            let x2 = x.dot(x);
            let y2 = y.dot(y);
            if x2 <= 0.0 || y2 <= 0.0 {
                return Err(IntersectError::Surface(NurbsError::new(
                    "surface.plane-axes",
                    "平面的 x_axis/y_axis 不能是零向量",
                )));
            }
            let origin = plane.origin;
            u_bounds = expand(
                projected_range(&|point| (point - origin).dot(x) / x2),
                margin,
            );
            v_bounds = expand(
                projected_range(&|point| (point - origin).dot(y) / y2),
                margin,
            );
        }
        Surface::Cylinder(cylinder) => {
            let axis = cylinder.axis.normalized().ok_or_else(cylinder_axis_error)?;
            let origin = cylinder.origin;
            u_bounds = [0.0, TAU];
            v_bounds = expand(
                projected_range(&move |point| (point - origin).dot(axis)),
                margin,
            );
        }
        Surface::Cone(cone) => {
            let axis = cone.axis.normalized().ok_or_else(cylinder_axis_error)?;
            let apex = cone.apex;
            u_bounds = [0.0, TAU];
            v_bounds = expand(
                projected_range(&move |point| (point - apex).dot(axis)),
                margin,
            );
        }
        Surface::Extrusion(extrusion) => {
            let vector = extrusion.vector;
            let length_squared = vector.dot(vector);
            if length_squared <= 0.0 || !length_squared.is_finite() {
                return Err(IntersectError::Surface(NurbsError::new(
                    "surface.extrusion-vector",
                    "拉伸曲面的拉伸向量不能是零向量",
                )));
            }
            let direction = vector / length_squared;
            let profile_domain = crate::curve::any_domain(&extrusion.profile).ok_or_else(|| {
                IntersectError::Surface(NurbsError::new(
                    "surface.profile",
                    "拉伸曲面轮廓曲线参数域非法",
                ))
            })?;
            let mut profile_min = f64::INFINITY;
            let mut profile_max = f64::NEG_INFINITY;
            for index in 0..=32 {
                let v = lerp(profile_domain[0], profile_domain[1], index as f64 / 32.0);
                let point = crate::curve::evaluate_any(&extrusion.profile, v)
                    .map_err(IntersectError::Curve)?;
                let value = point.to_vec3().dot(direction);
                profile_min = profile_min.min(value);
                profile_max = profile_max.max(value);
            }
            let projected = projected_range(&move |point| point.to_vec3().dot(direction));
            u_bounds = expand(
                [projected[0] - profile_max, projected[1] - profile_min],
                margin,
            );
            v_bounds = expand(profile_domain, margin);
        }
        _ => {
            if !u_bounded || !v_bounded {
                return Err(IntersectError::Surface(NurbsError::new(
                    "surface.domain",
                    "曲面参数域无界，无法建立候选网格",
                )));
            }
        }
    }

    if !u_bounds[0].is_finite()
        || !u_bounds[1].is_finite()
        || !v_bounds[0].is_finite()
        || !v_bounds[1].is_finite()
    {
        return Err(IntersectError::Surface(NurbsError::new(
            "surface.domain",
            "候选参数范围必须有限",
        )));
    }
    Ok((u_bounds, v_bounds))
}

fn cylinder_axis_error() -> IntersectError {
    IntersectError::Surface(NurbsError::new(
        "surface.axis",
        "圆柱/圆锥轴不能是零向量或非有限向量",
    ))
}

fn plane_param_space(
    frame: &PlaneFrame,
    polyline: &CurvePolyline,
    options: &IntersectOptions,
    scale: f64,
) -> ParamSpace {
    let margin = options.polyline_chord_tolerance * 2.0 + options.tolerance * 10.0 + scale * 1e-9;
    let mut u_bounds = [f64::INFINITY, f64::NEG_INFINITY];
    let mut v_bounds = [f64::INFINITY, f64::NEG_INFINITY];
    for point in &polyline.points {
        let (u, v) = frame.params(*point);
        u_bounds[0] = u_bounds[0].min(u);
        u_bounds[1] = u_bounds[1].max(u);
        v_bounds[0] = v_bounds[0].min(v);
        v_bounds[1] = v_bounds[1].max(v);
    }
    ParamSpace {
        u_bounds: [u_bounds[0] - margin, u_bounds[1] + margin],
        v_bounds: [v_bounds[0] - margin, v_bounds[1] + margin],
        periodic_u: false,
        periodic_v: false,
    }
}

/* ───────────────────────────── 参数空间 ───────────────────────────── */

#[derive(Clone, Copy, Debug)]
struct ParamSpace {
    u_bounds: [f64; 2],
    v_bounds: [f64; 2],
    periodic_u: bool,
    periodic_v: bool,
}

impl ParamSpace {
    fn normalize_u(&self, value: f64) -> f64 {
        normalize_parameter(value, self.u_bounds, self.periodic_u)
    }

    fn normalize_v(&self, value: f64) -> f64 {
        normalize_parameter(value, self.v_bounds, self.periodic_v)
    }

    fn u_scale(&self) -> f64 {
        (self.u_bounds[1] - self.u_bounds[0]).abs().max(1.0)
    }

    fn v_scale(&self) -> f64 {
        (self.v_bounds[1] - self.v_bounds[0]).abs().max(1.0)
    }
}

fn normalize_parameter(value: f64, range: [f64; 2], periodic: bool) -> f64 {
    if !range[0].is_finite() || !range[1].is_finite() {
        return value;
    }
    if periodic {
        let period = range[1] - range[0];
        if period > 0.0 {
            return range[0] + (value - range[0]).rem_euclid(period);
        }
    }
    value.clamp(range[0], range[1])
}

fn parameter_distance(a: f64, b: f64, range: [f64; 2], periodic: bool) -> f64 {
    let span = (range[1] - range[0]).abs();
    if periodic && span > 0.0 {
        let difference = (a - b).rem_euclid(span);
        difference.min(span - difference)
    } else {
        (a - b).abs()
    }
}

/* ───────────────────────────── 平面坐标系 ───────────────────────────── */

#[derive(Clone, Copy, Debug)]
struct PlaneFrame {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    normal: Vec3,
    x_squared: f64,
    y_squared: f64,
}

impl PlaneFrame {
    fn new(plane: &geom_core::PlaneSurface) -> Result<Self, IntersectError> {
        let normal = plane.normal.normalized().ok_or_else(|| {
            IntersectError::Surface(NurbsError::new(
                "surface.plane-normal",
                "平面法向不能是零向量或非有限向量",
            ))
        })?;
        let x = plane.x_axis;
        let y = plane.y_axis();
        let x_squared = x.dot(x);
        let y_squared = y.dot(y);
        if x_squared <= 0.0 || y_squared <= 0.0 || !x.is_finite() || !y.is_finite() {
            return Err(IntersectError::Surface(NurbsError::new(
                "surface.plane-axes",
                "平面的 x_axis/y_axis 不能是零向量或非有限向量",
            )));
        }
        Ok(Self {
            origin: plane.origin,
            x,
            y,
            normal,
            x_squared,
            y_squared,
        })
    }

    fn params(&self, point: Point3) -> (f64, f64) {
        let relative = point - self.origin;
        (
            relative.dot(self.x) / self.x_squared,
            relative.dot(self.y) / self.y_squared,
        )
    }

    fn signed_distance(&self, point: Point3) -> f64 {
        (point - self.origin).dot(self.normal)
    }
}

/* ───────────────────────────── 求交主状态 ───────────────────────────── */

#[derive(Clone, Copy, Debug)]
struct Candidate {
    t: f64,
    u: f64,
    v: f64,
}

struct Problem<'a> {
    curve: &'a NurbsCurve,
    surface: &'a Surface,
    polyline: &'a CurvePolyline,
    options: &'a IntersectOptions,
    curve_domain: [f64; 2],
    curve_periodic: bool,
    scale: f64,
    plane: Option<PlaneFrame>,
    grid: Option<SurfaceGrid>,
    space: ParamSpace,
}

#[derive(Clone, Copy, Debug)]
struct State {
    curve_point: Point3,
    curve_tangent: Vec3,
    surface_du: Vec3,
    surface_dv: Vec3,
    difference: Vec3,
    residual: f64,
}

enum RefineOutcome {
    Hit(CurveSurfaceHit),
    Rejected { residual: f64 },
    Failed,
}

impl<'a> Problem<'a> {
    /* ---------- 候选生成 ---------- */

    fn collect_candidates(&self) -> (Vec<Candidate>, bool) {
        let mut candidates = Vec::new();
        let mut capped = false;
        let limit = self.options.max_candidates;
        match (&self.grid, &self.plane) {
            (Some(grid), _) => {
                let margin = self.options.polyline_chord_tolerance * 1.5
                    + self.options.tolerance * 10.0
                    + self.scale * 1e-12;
                let parameters = &self.polyline.parameters;
                let points = &self.polyline.points;
                'outer: for index in 0..points.len().saturating_sub(1) {
                    let a = points[index];
                    let b = points[index + 1];
                    let query = Aabb::from_two(a, b).expand(margin);
                    let mut cells = Vec::new();
                    grid.query(query, &mut cells);
                    for cell_index in cells {
                        let cell = &grid.cells[cell_index];
                        if !cell.bbox.overlaps(query) {
                            continue;
                        }
                        let t = project_on_segment(
                            cell.center_point,
                            a,
                            b,
                            parameters[index],
                            parameters[index + 1],
                        );
                        candidates.push(Candidate {
                            t,
                            u: cell.center_u,
                            v: cell.center_v,
                        });
                        if candidates.len() >= limit {
                            capped = true;
                            break 'outer;
                        }
                    }
                }
            }
            (None, Some(frame)) => {
                let parameters = &self.polyline.parameters;
                let points = &self.polyline.points;
                let threshold = (self.options.polyline_chord_tolerance * 4.0)
                    .max(self.options.tolerance * 100.0)
                    .max(self.scale * 1e-9);
                'outer: for index in 0..points.len().saturating_sub(1) {
                    let a = points[index];
                    let b = points[index + 1];
                    let (start, end) = (parameters[index], parameters[index + 1]);
                    let da = frame.signed_distance(a);
                    let db = frame.signed_distance(b);
                    if da.abs() <= threshold && db.abs() <= threshold {
                        // 两端都贴着平面：多半是共面重合，交给重合检测；这里仍给候选。
                        for (point, t) in [(a, start), (b, end)] {
                            let (u, v) = frame.params(point);
                            candidates.push(Candidate { t, u, v });
                            if candidates.len() >= limit {
                                capped = true;
                                break 'outer;
                            }
                        }
                    } else if da * db < 0.0 {
                        let fraction = da / (da - db);
                        let t = start + (end - start) * fraction;
                        let point = a.lerp(b, fraction);
                        let (u, v) = frame.params(point);
                        candidates.push(Candidate { t, u, v });
                        if candidates.len() >= limit {
                            capped = true;
                            break;
                        }
                    } else {
                        if da.abs() <= threshold {
                            let (u, v) = frame.params(a);
                            candidates.push(Candidate { t: start, u, v });
                            if candidates.len() >= limit {
                                capped = true;
                                break 'outer;
                            }
                        }
                        if db.abs() <= threshold {
                            let (u, v) = frame.params(b);
                            candidates.push(Candidate { t: end, u, v });
                            if candidates.len() >= limit {
                                capped = true;
                                break 'outer;
                            }
                        }
                    }
                }
            }
            (None, None) => {}
        }
        (candidates, capped)
    }

    /* ---------- Newton / LM 精化 ---------- */

    fn evaluate_state(&self, t: f64, u: f64, v: f64) -> Result<State, NurbsError> {
        let values = derivatives(self.curve, t, 1)?;
        let partials = surface_derivatives(self.surface, u, v)?;
        let curve_point = Point3::new(values[0].x, values[0].y, values[0].z);
        let difference = values[0] - partials.point.to_vec3();
        Ok(State {
            curve_point,
            curve_tangent: values[1],
            surface_du: partials.du,
            surface_dv: partials.dv,
            difference,
            residual: difference.length(),
        })
    }

    fn normalize_t(&self, value: f64) -> f64 {
        normalize_parameter(value, self.curve_domain, self.curve_periodic)
    }

    fn relative_step(&self, old: (f64, f64, f64), new: (f64, f64, f64)) -> f64 {
        let t_scale = (self.curve_domain[1] - self.curve_domain[0]).abs().max(1.0);
        (parameter_distance(old.0, new.0, self.curve_domain, self.curve_periodic) / t_scale)
            .max(
                parameter_distance(old.1, new.1, self.space.u_bounds, self.space.periodic_u)
                    / self.space.u_scale(),
            )
            .max(
                parameter_distance(old.2, new.2, self.space.v_bounds, self.space.periodic_v)
                    / self.space.v_scale(),
            )
    }

    fn advance(
        &self,
        current: (f64, f64, f64),
        delta: [f64; 3],
    ) -> Option<((f64, f64, f64), State, f64)> {
        let next = (
            self.normalize_t(current.0 + delta[0]),
            self.space.normalize_u(current.1 + delta[1]),
            self.space.normalize_v(current.2 + delta[2]),
        );
        let state = self.evaluate_state(next.0, next.1, next.2).ok()?;
        let step = self.relative_step(current, next);
        Some((next, state, step))
    }

    fn refine(&self, t0: f64, u0: f64, v0: f64) -> RefineOutcome {
        let mut current = (
            self.normalize_t(t0),
            self.space.normalize_u(u0),
            self.space.normalize_v(v0),
        );
        let mut best: Option<(f64, f64, f64, State)> = None;
        let mut last_step = f64::INFINITY;
        let mut converged = false;
        let mut iterations = 0;
        for _ in 0..self.options.max_iterations {
            let state = match self.evaluate_state(current.0, current.1, current.2) {
                Ok(state) => state,
                Err(_) => return RefineOutcome::Failed,
            };
            if best
                .as_ref()
                .map_or(true, |(_, _, _, compare)| state.residual < compare.residual)
            {
                best = Some((current.0, current.1, current.2, state));
            }
            if state.residual <= self.options.convergence_tolerance
                && last_step <= self.options.parameter_tolerance
            {
                converged = true;
                break;
            }
            let j0 = state.curve_tangent;
            let j1 = -state.surface_du;
            let j2 = -state.surface_dv;
            let f = state.difference;
            let mut accepted = None;
            if let Some(delta) = solve_linear3(
                [[j0.x, j1.x, j2.x], [j0.y, j1.y, j2.y], [j0.z, j1.z, j2.z]],
                [-f.x, -f.y, -f.z],
            ) {
                if delta.iter().all(|value| value.is_finite()) {
                    if let Some(candidate) = self.advance(current, delta) {
                        if candidate.1.residual < state.residual {
                            accepted = Some(candidate);
                        }
                    }
                }
            }
            if accepted.is_none() {
                let mut lambda = 1e-8_f64;
                for _ in 0..10 {
                    if let Some(delta) = solve_lm_step(j0, j1, j2, f, lambda) {
                        if let Some(candidate) = self.advance(current, delta) {
                            if candidate.1.residual < state.residual {
                                accepted = Some(candidate);
                                break;
                            }
                        }
                    }
                    lambda *= 10.0;
                }
            }
            match accepted {
                Some((next, new_state, step)) => {
                    current = next;
                    last_step = step;
                    iterations += 1;
                    if new_state.residual <= self.options.convergence_tolerance
                        && step <= self.options.parameter_tolerance
                    {
                        best = Some((next.0, next.1, next.2, new_state));
                        converged = true;
                        break;
                    }
                }
                None => break,
            }
        }
        if let Ok(state) = self.evaluate_state(current.0, current.1, current.2) {
            if best
                .as_ref()
                .map_or(true, |(_, _, _, compare)| state.residual < compare.residual)
            {
                best = Some((current.0, current.1, current.2, state));
            }
        }
        let Some((t, u, v, state)) = best else {
            return RefineOutcome::Failed;
        };
        if state.residual > self.options.tolerance {
            return RefineOutcome::Rejected {
                residual: state.residual,
            };
        }
        RefineOutcome::Hit(self.make_hit(t, u, v, state, iterations, converged))
    }

    fn make_hit(
        &self,
        t: f64,
        u: f64,
        v: f64,
        state: State,
        iterations: usize,
        converged: bool,
    ) -> CurveSurfaceHit {
        let normal = state
            .surface_du
            .cross(state.surface_dv)
            .normalized()
            .unwrap_or(Vec3::ZERO);
        let tangent = state.curve_tangent.normalized().unwrap_or(Vec3::ZERO);
        let transverse = tangent.length_squared() > 0.0
            && normal.length_squared() > 0.0
            && tangent.dot(normal).abs() > self.options.transverse_threshold;
        CurveSurfaceHit {
            t: self.normalize_t(t),
            u: self.space.normalize_u(u),
            v: self.space.normalize_v(v),
            point: state.curve_point,
            curve_tangent: tangent,
            surface_normal: normal,
            transverse,
            residual: state.residual,
            iterations,
            converged,
        }
    }

    /* ---------- 相切补偿 ---------- */

    fn contact_gate(&self) -> f64 {
        (self.options.polyline_chord_tolerance * 100.0)
            .max(self.options.tolerance * 100.0)
            .max(self.scale * 0.05)
    }

    fn refine_tangency(&self, candidate: &Candidate) -> Option<CurveSurfaceHit> {
        let [start, end] = self.segment_bounds(candidate.t);
        let (t, u, v, distance) = self.distance_minimum(start, end, candidate.t)?;
        if distance > self.options.tolerance {
            return None;
        }
        if let RefineOutcome::Hit(hit) = self.refine(t, u, v) {
            return Some(hit);
        }
        let state = self.evaluate_state(t, u, v).ok()?;
        let mut hit = self.make_hit(t, u, v, state, 0, false);
        // 3D Newton 在奇点无法收敛；距离已 ≤ 容差，这里按非横截接触报告。
        hit.transverse = false;
        hit.converged = false;
        Some(hit)
    }

    fn segment_bounds(&self, t: f64) -> [f64; 2] {
        let parameters = &self.polyline.parameters;
        for window in parameters.windows(2) {
            if t >= window[0] - 1e-12 && t <= window[1] + 1e-12 {
                return [window[0], window[1]];
            }
        }
        [
            *parameters.first().unwrap_or(&self.curve_domain[0]),
            *parameters.last().unwrap_or(&self.curve_domain[1]),
        ]
    }

    fn distance_at(&self, t: f64) -> Option<(f64, f64, f64, f64)> {
        let point = evaluate(self.curve, t).ok()?;
        let (u, v, distance) = self.project_to_surface(point).ok()?;
        Some((t, u, v, distance))
    }

    /// 在 `[start, end]` 上对「曲线点到曲面距离」做粗采样 + 黄金分割极小化。
    fn distance_minimum(&self, start: f64, end: f64, seed: f64) -> Option<(f64, f64, f64, f64)> {
        if end <= start {
            return None;
        }
        let count = 11usize;
        let mut values = Vec::with_capacity(count);
        for index in 0..count {
            let t = start + (end - start) * index as f64 / (count - 1) as f64;
            values.push(self.distance_at(t)?);
        }
        if let Some(seeded) = self.distance_at(seed) {
            values.push(seeded);
        }
        let mut best = *values.iter().min_by(|a, b| a.3.total_cmp(&b.3))?;
        let mut bracket = [start, end];
        let mut best_index = 0usize;
        for (index, value) in values.iter().enumerate().take(count) {
            if value.3 == best.3 {
                best_index = index;
                break;
            }
        }
        if count >= 2 {
            let left = if best_index == 0 {
                start
            } else {
                start + (end - start) * (best_index - 1) as f64 / (count - 1) as f64
            };
            let right = if best_index + 1 >= count {
                end
            } else {
                start + (end - start) * (best_index + 1) as f64 / (count - 1) as f64
            };
            bracket = [left, right];
        }
        if best.3 > self.contact_gate() {
            return Some(best);
        }

        let inv_phi = (5.0_f64.sqrt() - 1.0) / 2.0;
        let (mut a, mut b) = (bracket[0], bracket[1]);
        let mut c = b - inv_phi * (b - a);
        let mut d = a + inv_phi * (b - a);
        let mut at_c = self.distance_at(c)?;
        let mut at_d = self.distance_at(d)?;
        if at_c.3 < best.3 {
            best = at_c;
        }
        if at_d.3 < best.3 {
            best = at_d;
        }
        for _ in 0..64 {
            if at_c.3 < at_d.3 {
                b = d;
                d = c;
                at_d = at_c;
                c = b - inv_phi * (b - a);
                at_c = self.distance_at(c)?;
                if at_c.3 < best.3 {
                    best = at_c;
                }
            } else {
                a = c;
                c = d;
                at_c = at_d;
                d = a + inv_phi * (b - a);
                at_d = self.distance_at(d)?;
                if at_d.3 < best.3 {
                    best = at_d;
                }
            }
            if (b - a).abs() <= 1e-13 * (end - start).abs().max(1e-12) {
                break;
            }
        }
        Some(best)
    }

    /* ---------- 点到曲面距离 ---------- */

    fn project_to_surface(&self, point: Point3) -> Result<(f64, f64, f64), NurbsError> {
        if let Some(frame) = &self.plane {
            let (u, v) = frame.params(point);
            return Ok((u, v, frame.signed_distance(point).abs()));
        }
        match self.surface {
            Surface::Cylinder(cylinder) => {
                let axis = cylinder
                    .axis
                    .normalized()
                    .ok_or_else(|| NurbsError::new("surface.axis", "圆柱轴不能是零向量"))?;
                let x_axis = cylinder
                    .x_axis
                    .normalized()
                    .ok_or_else(|| NurbsError::new("surface.axis", "圆柱 x 轴不能是零向量"))?;
                let y_axis = axis.cross(x_axis);
                let relative = point - cylinder.origin;
                let axial = relative.dot(axis);
                let radial = relative - axis * axial;
                let length = radial.length();
                let u = if length > 0.0 {
                    radial.dot(y_axis).atan2(radial.dot(x_axis)).rem_euclid(TAU)
                } else {
                    0.0
                };
                Ok((u, axial, (length - cylinder.radius).abs()))
            }
            Surface::Sphere(sphere) => {
                let relative = point - sphere.center;
                let length = relative.length();
                let u = relative.y.atan2(relative.x).rem_euclid(TAU);
                let v = if sphere.radius > 0.0 {
                    (relative.z / sphere.radius).clamp(-1.0, 1.0).asin()
                } else {
                    0.0
                };
                Ok((u, v, (length - sphere.radius).abs()))
            }
            _ => self.numeric_projection(point),
        }
    }

    fn numeric_projection(&self, point: Point3) -> Result<(f64, f64, f64), NurbsError> {
        let samples = 6usize;
        let mut best = (0.0, 0.0, f64::INFINITY);
        for iu in 0..=samples {
            let u = lerp(
                self.space.u_bounds[0],
                self.space.u_bounds[1],
                iu as f64 / samples as f64,
            );
            for iv in 0..=samples {
                let v = lerp(
                    self.space.v_bounds[0],
                    self.space.v_bounds[1],
                    iv as f64 / samples as f64,
                );
                let sample = evaluate_surface(self.surface, u, v)?;
                let distance = sample.distance_to(point);
                if distance < best.2 {
                    best = (u, v, distance);
                }
            }
        }
        let (mut u, mut v) = (best.0, best.1);
        for _ in 0..40 {
            let partials = surface_derivatives(self.surface, u, v)?;
            let difference = partials.point - point;
            let a = partials.du.dot(partials.du);
            let b = partials.du.dot(partials.dv);
            let c = partials.dv.dot(partials.dv);
            let f1 = partials.du.dot(difference);
            let f2 = partials.dv.dot(difference);
            let determinant = a * c - b * b;
            if !determinant.is_finite() || determinant.abs() <= 1e-18 * (a * c).max(1e-300) {
                break;
            }
            let step_u = (-f1 * c + f2 * b) / determinant;
            let step_v = (-f2 * a + f1 * b) / determinant;
            if !step_u.is_finite() || !step_v.is_finite() {
                break;
            }
            let next_u = self.space.normalize_u(u + step_u);
            let next_v = self.space.normalize_v(v + step_v);
            let step = (next_u - u).abs().max((next_v - v).abs());
            u = next_u;
            v = next_v;
            if step <= 1e-13 {
                break;
            }
        }
        let sample = evaluate_surface(self.surface, u, v)?;
        Ok((u, v, sample.distance_to(point)))
    }

    /* ---------- 重合检测 ---------- */

    fn curve_lies_on_surface(&self) -> Result<bool, IntersectError> {
        let count = 17usize;
        let tolerance = (self.options.tolerance * 10.0).max(self.scale * 1e-8);
        for index in 0..count {
            let t = lerp(
                self.curve_domain[0],
                self.curve_domain[1],
                index as f64 / (count - 1) as f64,
            );
            let point = evaluate(self.curve, t).map_err(IntersectError::Curve)?;
            let (_, _, distance) = self
                .project_to_surface(point)
                .map_err(IntersectError::Surface)?;
            if distance > tolerance {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /* ---------- 去重/排序 ---------- */

    fn spatial_tolerance(&self) -> f64 {
        (self.options.tolerance * 10.0).max(self.scale * 1e-9)
    }

    fn same_hit(&self, a: &CurveSurfaceHit, b: &CurveSurfaceHit) -> bool {
        let point_close = a.point.distance_to(b.point) <= self.spatial_tolerance();
        let parameter_tolerance = self.options.parameter_tolerance * 10.0;
        let parameters_close = parameter_distance(a.t, b.t, self.curve_domain, self.curve_periodic)
            <= parameter_tolerance * (self.curve_domain[1] - self.curve_domain[0]).abs().max(1.0)
            && parameter_distance(a.u, b.u, self.space.u_bounds, self.space.periodic_u)
                <= parameter_tolerance * self.space.u_scale()
            && parameter_distance(a.v, b.v, self.space.v_bounds, self.space.periodic_v)
                <= parameter_tolerance * self.space.v_scale();
        point_close || parameters_close
    }

    fn dedupe_and_sort(&self, mut hits: Vec<CurveSurfaceHit>) -> Vec<CurveSurfaceHit> {
        hits.sort_by(|a, b| a.t.total_cmp(&b.t));
        let mut unique: Vec<CurveSurfaceHit> = Vec::new();
        for hit in hits {
            if let Some(existing) = unique.iter_mut().find(|other| self.same_hit(other, &hit)) {
                if better_hit(&hit, existing) {
                    *existing = hit;
                }
            } else {
                unique.push(hit);
            }
        }
        unique.sort_by(|a, b| a.t.total_cmp(&b.t));
        unique
    }
}

fn better_hit(candidate: &CurveSurfaceHit, current: &CurveSurfaceHit) -> bool {
    if candidate.converged != current.converged {
        return candidate.converged;
    }
    if candidate.transverse != current.transverse {
        return candidate.transverse;
    }
    candidate.residual < current.residual
}

/* ───────────────────────────── 线性代数 ───────────────────────────── */

/// 3×3 线性方程组（部分主元高斯消元）。
fn solve_linear3(matrix: [[f64; 3]; 3], rhs: [f64; 3]) -> Option<[f64; 3]> {
    let scale = matrix
        .iter()
        .flatten()
        .chain(rhs.iter())
        .map(|value| value.abs())
        .fold(0.0_f64, f64::max);
    if !scale.is_finite() || scale <= 1e-300 {
        return None;
    }
    let mut augmented = [[0.0_f64; 4]; 3];
    for row in 0..3 {
        for column in 0..3 {
            augmented[row][column] = matrix[row][column];
        }
        augmented[row][3] = rhs[row];
    }
    for column in 0..3 {
        let mut pivot = column;
        for row in column + 1..3 {
            if augmented[row][column].abs() > augmented[pivot][column].abs() {
                pivot = row;
            }
        }
        if augmented[pivot][column].abs() <= 1e-14 * scale {
            return None;
        }
        if pivot != column {
            augmented.swap(pivot, column);
        }
        let pivot_value = augmented[column][column];
        for row in column + 1..3 {
            let factor = augmented[row][column] / pivot_value;
            for k in column..4 {
                augmented[row][k] -= factor * augmented[column][k];
            }
        }
    }
    let mut solution = [0.0_f64; 3];
    for row in (0..3).rev() {
        let mut sum = augmented[row][3];
        for k in row + 1..3 {
            sum -= augmented[row][k] * solution[k];
        }
        solution[row] = sum / augmented[row][row];
    }
    if solution.iter().all(|value| value.is_finite()) {
        Some(solution)
    } else {
        None
    }
}

/// Levenberg–Marquardt 步：`(JᵀJ + λ·trace/3·I) δ = -JᵀF`。
fn solve_lm_step(j0: Vec3, j1: Vec3, j2: Vec3, f: Vec3, lambda: f64) -> Option<[f64; 3]> {
    let a = j0.dot(j0);
    let b = j0.dot(j1);
    let c = j0.dot(j2);
    let d = j1.dot(j1);
    let e = j1.dot(j2);
    let g = j2.dot(j2);
    let trace = a + d + g;
    if !trace.is_finite() || trace <= 1e-300 {
        return None;
    }
    let damping = lambda * trace / 3.0;
    solve_linear3(
        [
            [a + damping, b, c],
            [b, d + damping, e],
            [c, e, g + damping],
        ],
        [-j0.dot(f), -j1.dot(f), -j2.dot(f)],
    )
}

/* ───────────────────────────── 杂项 ───────────────────────────── */

fn lerp(a: f64, b: f64, fraction: f64) -> f64 {
    a + (b - a) * fraction
}

fn polyline_scale(polyline: &CurvePolyline) -> f64 {
    let mut bounds = Aabb::empty();
    for point in &polyline.points {
        bounds = bounds.union(Aabb::from_point(*point));
    }
    if !bounds.is_finite() {
        return 1.0;
    }
    let size = [
        bounds.max[0] - bounds.min[0],
        bounds.max[1] - bounds.min[1],
        bounds.max[2] - bounds.min[2],
    ];
    (size[0] * size[0] + size[1] * size[1] + size[2] * size[2])
        .sqrt()
        .max(1e-12)
}

/// 把空间点投影到折线段上，返回折线参数。
fn project_on_segment(
    point: Point3,
    a: Point3,
    b: Point3,
    start_parameter: f64,
    end_parameter: f64,
) -> f64 {
    let direction = b - a;
    let length_squared = direction.dot(direction);
    if length_squared <= 0.0 {
        return start_parameter;
    }
    let fraction = ((point - a).dot(direction) / length_squared).clamp(0.0, 1.0);
    start_parameter + (end_parameter - start_parameter) * fraction
}
