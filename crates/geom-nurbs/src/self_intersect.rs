//! P5：曲线自交检测（同一曲线在不同参数处经过同一点）。
//!
//! 目标：对 [`geom_core::Curve`]（Line/Arc/Ellipse/Polyline/PolyCurve/NURBS）
//! 找到**自交点**（零维），输出统一的
//! [`crate::intersect_types::IntersectionReport`]：`curves` 恒为空，
//! `points` 里 `parameter_a < parameter_b` 是同一曲线上的两个参数。
//!
//! 算法（复用现有设施，不新写大算法）：
//! 1. [`to_nurbs`] 把任意曲线转成单张量 NURBS，按
//!    [`crate::adaptive_polyline`]（弦高 + 切向角双准则）自适应折线化；
//!    弦高按曲线尺度取 `1e-5 × 尺度`，只影响粗筛，不影响最终精度。输入本身
//!    是 [`geom_core::Curve::Polyline`] 时直接取其顶点（折线每段弦高偏差为 0，
//!    与自适应折线化结果一致），避免大折线逐点求值的 O(n²) 结构校验；
//! 2. 对折线段建 [`crate::curve_surface::Bvh`]（复用 M5.0 的 BVH，本模块只
//!    读取它，不修改其行为）；每段 AABB 按 `2 × 弦高 + tolerance` 膨胀后查询，
//!    只保留**非相邻**线段对（相邻 = 共端点；闭环时首段与末段也算相邻）；
//! 3. 候选对用 [`crate::intersect_curves`] 精化：把两段对应的参数区间用
//!    [`crate::split`] 切成子曲线，子曲线保留原参数值，交点的 `(u, v)` 就是
//!    原曲线的两个参数；子曲线精化失败（相切时 2×2 Newton 雅可比奇异）再退到
//!    距离极小化的 Levenberg–Marquardt（与 `curve_surface` 的相切补偿同思路），
//!    只有残差 `|C(a) - C(b)| <= tolerance` 才接受；
//! 4. 参数去重（同一 `(a, b)` 容差内合并）、排除闭环接缝（参数域两端同一点）、
//!    按 `(a, b)` 升序输出；
//! 5. 相切自触（两处切向平行）标 `transverse = false` 并给 warning；折线段
//!    之间**沿自身重合**（共线且投影区间重叠）只给 warning，不伪造无穷多点。
//!
//! 已知限制：
//! - 只检测**折线粗筛能覆盖**的自交：环路直径小于 `1e-5 × 曲线尺度` 的极小
//!   自交可能漏报；
//! - 相切/近重自触依赖距离极小化，极端病态（切向几乎平行且间隙略大于
//!   `tolerance`）会跳过，不伪造交点；
//! - 完全重合的区间只给 warning（按折线段重合判定），不返回连续重合段；
//! - 闭环接缝（参数 0 与 1 同一点）按契约不算自交，直接排除。

use geom_core::{Curve, NurbsCurve, Point3};

use crate::curve::{
    adaptive_polyline, curve_domain, derivatives, evaluate, is_closed, to_nurbs, CurvePolyline,
    PolylineOptions,
};
use crate::curve_surface::{Aabb, Bvh};
use crate::error::{NurbsError, NurbsResult};
use crate::intersect::{closest_segment_parameters, intersect_curves, IntersectionOptions};
use crate::intersect_types::{IntersectionPoint, IntersectionReport};
use crate::knot::split;

/// 自交检测选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SelfIntersectOptions {
    /// 接受的 3D 残差 `|C(a) - C(b)|`（模型单位）。默认 `1e-9`。
    pub tolerance: f64,
}

impl Default for SelfIntersectOptions {
    fn default() -> Self {
        Self { tolerance: 1e-9 }
    }
}

/// 相切判定：两处单位切向的叉积模长小于该值视为平行（相切自触）。
const TRANSVERSE_THRESHOLD: f64 = 1e-6;
/// 参数去重容差（相对参数域跨度）。
const PARAMETER_TOLERANCE: f64 = 1e-7;
/// 空间去重容差（相对曲线尺度）的下限。
const SPATIAL_TOLERANCE_SCALE: f64 = 1e-9;
/// 粗筛折线弦高（相对曲线尺度）。
const POLYLINE_CHORD_SCALE: f64 = 1e-5;
/// 候选对上限（防止近重合曲线把内存/时间打爆）。
const MAX_CANDIDATES: usize = 100_000;
/// 距离极小化（相切补偿）最大迭代次数。
const MAX_REFINE_ITERATIONS: usize = 64;

/// 一条曲线上的自交检测。
///
/// 返回统一报告：`curves` 恒为空；`points` 每个自交点只出现一次，
/// `parameter_a < parameter_b`（同一曲线上的两个参数），`point` 取参数
/// `parameter_a` 处的求值点（与 `parameter_b` 处的点残差 ≤ `tolerance`）。
///
/// 判定规则：
/// - **相切自触**：两处切向平行（单位叉积模长 ≤ `1e-6`）→
///   `transverse = false`，并追加一条 `"相切自触..."` warning；
/// - **闭环接缝**：闭合曲线参数域两端映射同一点，按契约不算自交，不报告；
/// - **完全重合区间**（曲线沿自身重叠）：只追加 `"曲线沿自身重合..."` warning，
///   不伪造无穷多点；
/// - 同一自交点由多个候选折线段对命中时按参数/坐标去重，只报一次。
///
/// 错误：`tolerance` 非有限正数返回 `self-intersect.tolerance`；曲线结构非法
/// 时透传 `to_nurbs` / `curve_domain` 的 `curve.*` 错误码。
pub fn curve_self_intersections(
    curve: &Curve,
    options: &SelfIntersectOptions,
) -> NurbsResult<IntersectionReport> {
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(NurbsError::new(
            "self-intersect.tolerance",
            format!("自交检测容差必须是有限正数，实际为 {}", options.tolerance),
        ));
    }

    // 任意曲线 → 单张量 NURBS：折线化与 split/求导都只需一种表示。
    let nurbs = to_nurbs(curve)?;
    let domain = curve_domain(&nurbs)?;
    if domain[1] <= domain[0] {
        return Err(NurbsError::new(
            "self-intersect.domain",
            format!("曲线参数域长度必须为正，实际为 {domain:?}"),
        ));
    }

    // 用控制点包围盒估计尺度（不做导数零点细化，避免大曲线上的额外开销）。
    // `Polyline` 本身已经逐段线性：自适应折线化的结果就是它自己的顶点
    // （弦高偏差恒为 0），直接取 `effective_points` 与均分参数，既保持
    // 同一参数口径，又避开「每次求值都全量校验结点/控制点」的 O(n²)。
    let scale_hint = control_scale(&nurbs);
    let chord_tolerance = (scale_hint * POLYLINE_CHORD_SCALE).max(options.tolerance);
    let (polyline, discretization_chord) = match curve {
        Curve::Polyline(polyline) => (
            direct_polyline(polyline)?,
            // 折线段本身就是精确几何，粗筛不需要额外弦高余量。
            0.0,
        ),
        _ => {
            let sampled = adaptive_polyline(
                &nurbs,
                PolylineOptions {
                    chord_tolerance,
                    angle_tolerance: 0.35,
                    max_depth: 22,
                    min_segments: 1,
                },
            )?;
            (sampled, chord_tolerance)
        }
    };
    if polyline.points.len() < 2 {
        return Ok(IntersectionReport::default());
    }
    let scale = polyline_scale(&polyline).max(scale_hint);
    let spatial_tolerance = (scale * SPATIAL_TOLERANCE_SCALE).max(options.tolerance);
    let closed = is_closed(&nurbs, spatial_tolerance)?;

    Problem {
        nurbs: &nurbs,
        polyline: &polyline,
        domain,
        options,
        scale,
        closed,
        chord_tolerance: discretization_chord,
        spatial_tolerance,
    }
    .run()
}

struct Problem<'a> {
    nurbs: &'a NurbsCurve,
    polyline: &'a CurvePolyline,
    domain: [f64; 2],
    options: &'a SelfIntersectOptions,
    scale: f64,
    closed: bool,
    chord_tolerance: f64,
    spatial_tolerance: f64,
}

/// 一次成功的精化。
struct RefinedHit {
    a: f64,
    b: f64,
    point: Point3,
    residual: f64,
}

impl Problem<'_> {
    fn run(&self) -> NurbsResult<IntersectionReport> {
        let points = &self.polyline.points;
        let parameters = &self.polyline.parameters;
        let segment_count = points.len() - 1;
        if segment_count == 0 {
            return Ok(IntersectionReport::default());
        }

        // 段 AABB 查 BVH；膨胀量覆盖折线弦高：真实交点离两条弦都不超过弦高，
        // 两边各留一个弦高即可保证包含。
        let margin = 2.0 * self.chord_tolerance + self.options.tolerance;
        let boxes: Vec<Aabb> = (0..segment_count)
            .map(|index| Aabb::from_two(points[index], points[index + 1]))
            .collect();
        let tree = Bvh::build(boxes.clone());

        let mut warnings: Vec<String> = Vec::new();
        let mut overlap_pairs = 0usize;
        let mut first_overlap: Option<[f64; 2]> = None;
        let mut capped = false;
        let mut candidate_count = 0usize;
        let mut hits: Vec<RefinedHit> = Vec::new();

        'segments: for first in 0..segment_count {
            let mut candidates: Vec<usize> = Vec::new();
            tree.query(boxes[first].expand(margin), &mut candidates);
            candidates.sort_unstable();
            candidates.dedup();
            for &second in &candidates {
                if second <= first {
                    // 每对只处理一次（i < j）。
                    continue;
                }
                if self.adjacent(first, second, segment_count) {
                    continue;
                }
                // BVH 按叶子返回（叶子含最多 8 段），这里再逐对做精确 AABB 判定，
                // 避免同叶子内的非重叠线段进入昂贵的精化。
                if !boxes[first].expand(margin).overlaps(boxes[second]) {
                    continue;
                }
                if candidate_count >= MAX_CANDIDATES {
                    capped = true;
                    break 'segments;
                }
                candidate_count += 1;

                let a0 = parameters[first];
                let a1 = parameters[first + 1];
                let b0 = parameters[second];
                let b1 = parameters[second + 1];

                if self.segments_overlap(
                    points[first],
                    points[first + 1],
                    points[second],
                    points[second + 1],
                ) {
                    overlap_pairs += 1;
                    if first_overlap.is_none() {
                        first_overlap = Some([a0, b1]);
                    }
                    // 重合区间不精化：避免在整段重合上伪造大量交点。
                    continue;
                }

                if let Some(hit) = self.refine(a0, a1, b0, b1)? {
                    hits.push(hit);
                }
            }
        }
        if capped {
            warnings.push(format!(
                "候选对超过上限 {MAX_CANDIDATES}，其余候选已跳过（结果只覆盖已处理部分）"
            ));
        }
        if overlap_pairs > 0 {
            let interval = first_overlap.unwrap_or(self.domain);
            warnings.push(format!(
                "曲线沿自身重合：{overlap_pairs} 对候选折线段共线重合（例如参数区间 [{}, {}] 附近），重合区间不返回离散交点",
                interval[0], interval[1]
            ));
        }

        let hits = self.dedupe(hits);
        let mut reported = Vec::with_capacity(hits.len());
        for hit in hits {
            let transverse = self.is_transverse(hit.a, hit.b)?;
            if !transverse {
                warnings.push(format!(
                    "相切自触：参数 [{}, {}] 处两段切向平行（transverse=false），坐标 ({}, {}, {})",
                    hit.a, hit.b, hit.point.x, hit.point.y, hit.point.z
                ));
            }
            reported.push(IntersectionPoint {
                point: hit.point,
                parameter_a: hit.a,
                parameter_b: hit.b,
                transverse,
            });
        }
        Ok(IntersectionReport {
            curves: Vec::new(),
            points: reported,
            warnings,
        })
    }

    /// 相邻折线段：共端点；闭环时首段与末段也相邻（接缝两侧）。
    fn adjacent(&self, first: usize, second: usize, segment_count: usize) -> bool {
        if second == first + 1 {
            return true;
        }
        self.closed && first == 0 && second + 1 == segment_count
    }

    /// 两段折线是否**共线重合**（沿自身重叠，而不是单个交点）。
    ///
    /// 判据：两段的四个端点到对方所在直线的距离都不超过空间容差，且投影区间
    /// 重叠长度超过容差。单个横截交点或不共线的近距段不满足该判据。
    fn segments_overlap(&self, a0: Point3, a1: Point3, b0: Point3, b1: Point3) -> bool {
        let tolerance = (self.scale * SPATIAL_TOLERANCE_SCALE).max(self.options.tolerance);
        let direction = a1 - a0;
        let length = direction.length();
        if length <= tolerance {
            return false;
        }
        let unit = match direction.normalized() {
            Some(unit) => unit,
            None => return false,
        };
        let line_distance = |point: Point3| ((point - a0) - unit * unit.dot(point - a0)).length();
        if line_distance(b0) > tolerance
            || line_distance(b1) > tolerance
            || line_distance(a1) > tolerance
        {
            // a0 在直线上；a1 与 b 端点都要贴线。
            return false;
        }
        let project = |point: Point3| unit.dot(point - a0);
        let (b_min, b_max) = {
            let first = project(b0);
            let second = project(b1);
            (first.min(second), first.max(second))
        };
        let overlap = b_max.min(length) - b_min.max(0.0);
        overlap > tolerance
    }

    /// 精化一个候选对：先复现 `intersect_curves`（子曲线），失败/残差超限时
    /// 退到距离极小化（相切补偿）。只接受残差 ≤ `tolerance` 的解。
    fn refine(&self, a0: f64, a1: f64, b0: f64, b1: f64) -> NurbsResult<Option<RefinedHit>> {
        // 线段最近点参数作为两种精化的初值。
        let (s, t, _distance) = closest_segment_parameters(
            self.evaluate_at(a0),
            self.evaluate_at(a1),
            self.evaluate_at(b0),
            self.evaluate_at(b1),
        );
        let seed_a = a0 + (a1 - a0) * s;
        let seed_b = b0 + (b1 - b0) * t;

        if let Some(hit) = self.refine_subcurves(a0, a1, b0, b1)? {
            return Ok(Some(hit));
        }
        if let Some(hit) = self.refine_distance(seed_a, seed_b, [a0, a1], [b0, b1])? {
            return Ok(Some(hit));
        }
        Ok(None)
    }

    /// 用 `intersect_curves` 在两段子曲线上精化。
    fn refine_subcurves(
        &self,
        a0: f64,
        a1: f64,
        b0: f64,
        b1: f64,
    ) -> NurbsResult<Option<RefinedHit>> {
        let first = match sub_curve(self.nurbs, a0, a1, self.domain) {
            Ok(curve) => curve,
            // 分裂失败（参数落在端点/重结点）不算错误：交给距离极小化。
            Err(_) => return Ok(None),
        };
        let second = match sub_curve(self.nurbs, b0, b1, self.domain) {
            Ok(curve) => curve,
            Err(_) => return Ok(None),
        };
        let local_length = 0.5 * ((a1 - a0) + (b1 - b0)) * self.scale;
        let options = IntersectionOptions {
            tolerance: self.options.tolerance,
            parameter_tolerance: 1e-9,
            polyline_chord_tolerance: (local_length * 1e-3).max(self.options.tolerance),
            max_iterations: 48,
        };
        let hits = match intersect_curves(&first, &second, options) {
            Ok(hits) => hits,
            Err(_) => return Ok(None),
        };
        let mut best: Option<RefinedHit> = None;
        for hit in hits {
            let hit = self.verify(hit.u, hit.v)?;
            if let Some(hit) = hit {
                let better = match &best {
                    Some(current) => hit.residual < current.residual,
                    None => true,
                };
                if better {
                    best = Some(hit);
                }
            }
        }
        Ok(best)
    }

    /// 距离极小化（Levenberg–Marquardt）：相切自触时 `intersect_curves` 的
    /// 2×2 雅可比奇异，这里用阻尼最小二乘沿两参数窗口搜索最近点，最近距离
    /// 为 0（≤ tolerance）即相切接触。
    fn refine_distance(
        &self,
        seed_a: f64,
        seed_b: f64,
        window_a: [f64; 2],
        window_b: [f64; 2],
    ) -> NurbsResult<Option<RefinedHit>> {
        let mut a = seed_a.clamp(window_a[0], window_a[1]);
        let mut b = seed_b.clamp(window_b[0], window_b[1]);
        let mut damping = 1e-4_f64;
        for _ in 0..MAX_REFINE_ITERATIONS {
            let first = derivatives(self.nurbs, a, 1)?;
            let second = derivatives(self.nurbs, b, 1)?;
            let difference = first[0] - second[0];
            let residual = difference.length();
            if residual <= self.options.tolerance {
                return Ok(self.verified_hit(a, b, residual));
            }
            let (tangent_a, tangent_b) = (first[1], second[1]);
            let a11 = tangent_a.dot(tangent_a);
            let a12 = -tangent_a.dot(tangent_b);
            let a22 = tangent_b.dot(tangent_b);
            let g1 = tangent_a.dot(difference);
            let g2 = -tangent_b.dot(difference);
            let mut accepted = false;
            for _ in 0..8 {
                let scale = a11.max(a22).max(1e-300);
                let h11 = a11 + (damping + 1e-12) * scale;
                let h22 = a22 + (damping + 1e-12) * scale;
                let determinant = h11 * h22 - a12 * a12;
                if !determinant.is_finite() || determinant.abs() <= 1e-300 {
                    damping = (damping * 10.0).min(1e12);
                    continue;
                }
                let step_a = (-g1 * h22 + g2 * a12) / determinant;
                let step_b = (-g2 * h11 + g1 * a12) / determinant;
                if !step_a.is_finite() || !step_b.is_finite() {
                    damping = (damping * 10.0).min(1e12);
                    continue;
                }
                let next_a = (a + step_a).clamp(window_a[0], window_a[1]);
                let next_b = (b + step_b).clamp(window_b[0], window_b[1]);
                let next_residual =
                    evaluate(self.nurbs, next_a)?.distance_to(evaluate(self.nurbs, next_b)?);
                if next_residual < residual {
                    a = next_a;
                    b = next_b;
                    damping = (damping * 0.3).max(1e-12);
                    accepted = true;
                    break;
                }
                damping = (damping * 10.0).min(1e12);
            }
            if !accepted {
                break;
            }
        }
        let residual = evaluate(self.nurbs, a)?.distance_to(evaluate(self.nurbs, b)?);
        if residual <= self.options.tolerance {
            Ok(self.verified_hit(a, b, residual))
        } else {
            Ok(None)
        }
    }

    /// 在**原曲线**上复核参数对：残差 ≤ tolerance、参数顺序 `a < b`、排除接缝
    /// 与相邻参数（同一处参数不算自交）。
    fn verify(&self, a: f64, b: f64) -> NurbsResult<Option<RefinedHit>> {
        let point_a = evaluate(self.nurbs, a)?;
        let point_b = evaluate(self.nurbs, b)?;
        let residual = point_a.distance_to(point_b);
        Ok(self.verified_hit(a, b, residual))
    }

    fn verified_hit(&self, a: f64, b: f64, residual: f64) -> Option<RefinedHit> {
        if !a.is_finite() || !b.is_finite() || residual > self.options.tolerance {
            return None;
        }
        let (a, b) = if a <= b { (a, b) } else { (b, a) };
        let span = (self.domain[1] - self.domain[0]).abs().max(1.0);
        let parameter_tolerance = PARAMETER_TOLERANCE * span;
        if b - a <= parameter_tolerance {
            // 同一参数附近：不是两个不同参数处的自交。
            return None;
        }
        if self.closed {
            let near_start = (a - self.domain[0]).abs() <= parameter_tolerance;
            let near_end = (self.domain[1] - b).abs() <= parameter_tolerance;
            if near_start && near_end {
                // 闭环接缝：参数 0 与 1 同一点，按契约不算自交。
                return None;
            }
        }
        let point = evaluate(self.nurbs, a).ok()?;
        Some(RefinedHit {
            a,
            b,
            point,
            residual,
        })
    }

    fn is_transverse(&self, a: f64, b: f64) -> NurbsResult<bool> {
        let first = derivatives(self.nurbs, a, 1)?;
        let second = derivatives(self.nurbs, b, 1)?;
        let (tangent_a, tangent_b) = (first[1], second[1]);
        let (length_a, length_b) = (tangent_a.length(), tangent_b.length());
        if length_a <= 1e-15 || length_b <= 1e-15 {
            // 参数退化（尖点/零速点）：无法确认横截，按相切处理。
            return Ok(false);
        }
        let sine = tangent_a.cross(tangent_b).length() / (length_a * length_b);
        Ok(sine > TRANSVERSE_THRESHOLD)
    }

    fn dedupe(&self, mut hits: Vec<RefinedHit>) -> Vec<RefinedHit> {
        hits.sort_by(|left, right| {
            left.a
                .total_cmp(&right.a)
                .then_with(|| left.b.total_cmp(&right.b))
        });
        let span = (self.domain[1] - self.domain[0]).abs().max(1.0);
        let parameter_tolerance = PARAMETER_TOLERANCE * span * 10.0;
        let mut unique: Vec<RefinedHit> = Vec::new();
        for hit in hits {
            let duplicate = unique.iter().position(|existing| {
                let parameters_close = (existing.a - hit.a).abs() <= parameter_tolerance
                    && (existing.b - hit.b).abs() <= parameter_tolerance;
                let points_close = existing.point.distance_to(hit.point) <= self.spatial_tolerance;
                parameters_close || points_close
            });
            match duplicate {
                Some(index) => {
                    if hit.residual < unique[index].residual {
                        unique[index] = hit;
                    }
                }
                None => unique.push(hit),
            }
        }
        unique.sort_by(|left, right| {
            left.a
                .total_cmp(&right.a)
                .then_with(|| left.b.total_cmp(&right.b))
        });
        unique
    }

    fn evaluate_at(&self, parameter: f64) -> Point3 {
        evaluate(self.nurbs, parameter).unwrap_or(Point3::ORIGIN)
    }
}

/// 从 NURBS 里切出参数区间 `[start, end]` 的子曲线；参数值保持不变。
fn sub_curve(
    curve: &NurbsCurve,
    start: f64,
    end: f64,
    domain: [f64; 2],
) -> NurbsResult<NurbsCurve> {
    let epsilon = 1e-12 * (domain[1] - domain[0]).abs().max(1.0);
    let mut current = curve.clone();
    if start > domain[0] + epsilon {
        current = split(curve, start)?.1;
    }
    if end < domain[1] - epsilon {
        current = split(&current, end)?.0;
    }
    curve_domain(&current)?;
    Ok(current)
}

/// 折线曲线的精确离散：顶点就是折线点，参数按线段数均分。
///
/// 与 [`crate::adaptive_polyline`] 对折线 NURBS 的输出一致（每段弦高偏差为 0，
/// 无需细分），但避免了对大折线逐点求值的全量结构校验。
fn direct_polyline(polyline: &geom_core::PolylineCurve) -> NurbsResult<CurvePolyline> {
    let points = polyline.effective_points();
    if points.len() < 2 {
        return Err(NurbsError::new(
            "curve.degenerate",
            "折线少于 2 个点，无法离散自交检测",
        ));
    }
    let segments = points.len() - 1;
    let parameters = (0..points.len())
        .map(|index| index as f64 / segments as f64)
        .collect();
    Ok(CurvePolyline { parameters, points })
}

/// 控制点包围盒对角线长度（尺度估计；权重不参与，只用于相对弦高）。
fn control_scale(curve: &NurbsCurve) -> f64 {
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    for point in &curve.control_points {
        let coordinates = point.to_array();
        for axis in 0..3 {
            min[axis] = min[axis].min(coordinates[axis]);
            max[axis] = max[axis].max(coordinates[axis]);
        }
    }
    let diagonal =
        ((max[0] - min[0]).powi(2) + (max[1] - min[1]).powi(2) + (max[2] - min[2]).powi(2)).sqrt();
    if diagonal.is_finite() && diagonal > 0.0 {
        diagonal
    } else {
        1.0
    }
}

/// 折线包围盒对角线长度（>0 的有限值）。
fn polyline_scale(polyline: &CurvePolyline) -> f64 {
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    for point in &polyline.points {
        let coordinates = point.to_array();
        for axis in 0..3 {
            min[axis] = min[axis].min(coordinates[axis]);
            max[axis] = max[axis].max(coordinates[axis]);
        }
    }
    let diagonal =
        ((max[0] - min[0]).powi(2) + (max[1] - min[1]).powi(2) + (max[2] - min[2]).powi(2)).sqrt();
    if diagonal.is_finite() && diagonal > 0.0 {
        diagonal
    } else {
        1.0
    }
}
