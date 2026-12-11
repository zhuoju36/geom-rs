//! 曲线-曲线求交（P1：折线区间初值 + Newton 精化）。
//!
//! 算法：
//! 1. 两条曲线各自自适应折线化，折线段两两做 AABB 剪枝 + 线段最近点；
//! 2. 最近距离小于阈值的候选，以线段参数为初值解 2×2 Newton 方程组
//!    `(C1-C2)·C1' = 0`、`(C1-C2)·C2' = 0`；
//! 3. 残差小于 `tolerance` 才接受；同一交点的重复候选按参数去重。
//!
//! 已知限制：横截相交可靠；相切/重合（交线）只能给出采样点附近的近似命中，
//! 不保证完整枚举。M2-B 若需要稳健求交，应换成细分曲线/Bezier clipping。

use geom_core::{NurbsCurve, Point3};

use crate::curve::{adaptive_polyline, curve_domain, derivatives, evaluate, PolylineOptions};
use crate::error::{NurbsError, NurbsResult};

/// 求交选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IntersectionOptions {
    /// 接受交点的 3D 距离残差。
    pub tolerance: f64,
    /// 参数去重容差（相对参数域长度）。
    pub parameter_tolerance: f64,
    /// 折线化弦高（初值精度）；一般取 `tolerance` 的 10–100 倍。
    pub polyline_chord_tolerance: f64,
    /// Newton 最大迭代次数。
    pub max_iterations: usize,
}

impl Default for IntersectionOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-6,
            parameter_tolerance: 1e-9,
            polyline_chord_tolerance: 1e-3,
            max_iterations: 48,
        }
    }
}

/// 一个曲线-曲线交点。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CurveCurveHit {
    /// 第一条曲线的参数。
    pub u: f64,
    /// 第二条曲线的参数。
    pub v: f64,
    /// 第一条曲线上的点。
    pub point_a: Point3,
    /// 第二条曲线上的点。
    pub point_b: Point3,
    /// 两点距离（应 <= tolerance）。
    pub distance: f64,
    /// Newton 迭代次数。
    pub iterations: usize,
}

/// 求两条曲线的交点（P1 近似）。
pub fn intersect_curves(
    first: &NurbsCurve,
    second: &NurbsCurve,
    options: IntersectionOptions,
) -> NurbsResult<Vec<CurveCurveHit>> {
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(NurbsError::new(
            "intersect.tolerance",
            format!("曲线求交容差必须是有限正数，实际为 {}", options.tolerance),
        ));
    }
    let first_domain = curve_domain(first)?;
    let second_domain = curve_domain(second)?;
    let polyline_options = PolylineOptions {
        chord_tolerance: options.polyline_chord_tolerance.max(options.tolerance),
        angle_tolerance: 0.5,
        max_depth: 18,
        min_segments: 1,
    };
    let first_polyline = adaptive_polyline(first, polyline_options)?;
    let second_polyline = adaptive_polyline(second, polyline_options)?;
    let candidate_distance = options.tolerance.max(1e-12)
        + 2.0 * options.polyline_chord_tolerance.max(options.tolerance);

    let mut hits: Vec<CurveCurveHit> = Vec::new();
    for first_index in 0..first_polyline.points.len().saturating_sub(1) {
        let a0 = first_polyline.points[first_index];
        let a1 = first_polyline.points[first_index + 1];
        let (a_min, a_max) = segment_box(a0, a1);
        for second_index in 0..second_polyline.points.len().saturating_sub(1) {
            let b0 = second_polyline.points[second_index];
            let b1 = second_polyline.points[second_index + 1];
            let (b_min, b_max) = segment_box(b0, b1);
            if !boxes_overlap(a_min, a_max, b_min, b_max, candidate_distance) {
                continue;
            }
            let (s, t, distance) = closest_segment_parameters(a0, a1, b0, b1);
            if distance > candidate_distance {
                continue;
            }
            let u0 = first_polyline.parameters[first_index];
            let u1 = first_polyline.parameters[first_index + 1];
            let v0 = second_polyline.parameters[second_index];
            let v1 = second_polyline.parameters[second_index + 1];
            let mut u = u0 + (u1 - u0) * s;
            let mut v = v0 + (v1 - v0) * t;
            let mut iterations = 0;
            if let Some((refined_u, refined_v, count)) =
                newton_refine(first, second, u, v, first_domain, second_domain, &options)?
            {
                u = refined_u;
                v = refined_v;
                iterations = count;
            } else {
                // Newton 未收敛时保留线段最近点作为近似（仍要求残差合格）。
                u = u.clamp(first_domain[0], first_domain[1]);
                v = v.clamp(second_domain[0], second_domain[1]);
            }
            let point_a = evaluate(first, u)?;
            let point_b = evaluate(second, v)?;
            let residual = point_a.distance_to(point_b);
            if residual > options.tolerance {
                continue;
            }
            let duplicate = hits.iter().any(|hit| {
                same_parameter(hit.u, u, first_domain, options.parameter_tolerance)
                    && same_parameter(hit.v, v, second_domain, options.parameter_tolerance)
            });
            if !duplicate {
                hits.push(CurveCurveHit {
                    u,
                    v,
                    point_a,
                    point_b,
                    distance: residual,
                    iterations,
                });
            }
        }
    }
    hits.sort_by(|left, right| left.u.total_cmp(&right.u));
    Ok(hits)
}

fn same_parameter(a: f64, b: f64, domain: [f64; 2], tolerance: f64) -> bool {
    let scale = (domain[1] - domain[0]).abs().max(1.0);
    (a - b).abs() <= tolerance * scale
}

fn segment_box(a: Point3, b: Point3) -> (Point3, Point3) {
    (
        Point3::new(a.x.min(b.x), a.y.min(b.y), a.z.min(b.z)),
        Point3::new(a.x.max(b.x), a.y.max(b.y), a.z.max(b.z)),
    )
}

fn boxes_overlap(min_a: Point3, max_a: Point3, min_b: Point3, max_b: Point3, margin: f64) -> bool {
    min_a.x <= max_b.x + margin
        && max_a.x + margin >= min_b.x
        && min_a.y <= max_b.y + margin
        && max_a.y + margin >= min_b.y
        && min_a.z <= max_b.z + margin
        && max_a.z + margin >= min_b.z
}

/// 3D 两线段最近点参数 `(s, t)` 与距离。
pub(crate) fn closest_segment_parameters(
    p1: Point3,
    q1: Point3,
    p2: Point3,
    q2: Point3,
) -> (f64, f64, f64) {
    let d1 = q1 - p1;
    let d2 = q2 - p2;
    let r = p1 - p2;
    let a = d1.dot(d1);
    let e = d2.dot(d2);
    let f = d2.dot(r);
    let epsilon = 1e-30;
    let (mut s, mut t);
    if a <= epsilon && e <= epsilon {
        return (0.0, 0.0, p1.distance_to(p2));
    }
    if a <= epsilon {
        s = 0.0;
        t = (f / e).clamp(0.0, 1.0);
    } else {
        let c = d1.dot(r);
        if e <= epsilon {
            t = 0.0;
            s = (-c / a).clamp(0.0, 1.0);
        } else {
            let b = d1.dot(d2);
            let denominator = a * e - b * b;
            s = if denominator.abs() > epsilon {
                ((b * f - c * e) / denominator).clamp(0.0, 1.0)
            } else {
                0.0
            };
            t = (b * s + f) / e;
            if t < 0.0 {
                t = 0.0;
                s = (-c / a).clamp(0.0, 1.0);
            } else if t > 1.0 {
                t = 1.0;
                s = ((b - c) / a).clamp(0.0, 1.0);
            }
        }
    }
    let point_a = p1 + d1 * s;
    let point_b = p2 + d2 * t;
    (s, t, point_a.distance_to(point_b))
}

#[allow(clippy::too_many_arguments)]
fn newton_refine(
    first: &NurbsCurve,
    second: &NurbsCurve,
    mut u: f64,
    mut v: f64,
    first_domain: [f64; 2],
    second_domain: [f64; 2],
    options: &IntersectionOptions,
) -> NurbsResult<Option<(f64, f64, usize)>> {
    let first_scale = (first_domain[1] - first_domain[0]).abs().max(1.0);
    let second_scale = (second_domain[1] - second_domain[0]).abs().max(1.0);
    for iteration in 0..options.max_iterations {
        let first_values = derivatives(first, u, 2)?;
        let second_values = derivatives(second, v, 2)?;
        let difference = first_values[0] - second_values[0];
        let first_tangent = first_values[1];
        let second_tangent = second_values[1];
        let f1 = difference.dot(first_tangent);
        let f2 = difference.dot(second_tangent);
        let j11 = first_tangent.dot(first_tangent) + difference.dot(first_values[2]);
        let j12 = -first_tangent.dot(second_tangent);
        let j21 = first_tangent.dot(second_tangent);
        let j22 = -second_tangent.dot(second_tangent) + difference.dot(second_values[2]);
        let determinant = j11 * j22 - j12 * j21;
        if !determinant.is_finite() || determinant.abs() < 1e-18 {
            return Ok(None);
        }
        let delta_u = (j22 * f1 - j12 * f2) / determinant;
        let delta_v = (j11 * f2 - j21 * f1) / determinant;
        if !delta_u.is_finite() || !delta_v.is_finite() {
            return Ok(None);
        }
        u = (u - delta_u).clamp(first_domain[0], first_domain[1]);
        v = (v - delta_v).clamp(second_domain[0], second_domain[1]);
        if (delta_u / first_scale).abs() <= options.parameter_tolerance
            && (delta_v / second_scale).abs() <= options.parameter_tolerance
        {
            return Ok(Some((u, v, iteration + 1)));
        }
    }
    let point_a = evaluate(first, u)?;
    let point_b = evaluate(second, v)?;
    if point_a.distance_to(point_b) <= options.tolerance.max(1e-9) * 10.0 {
        Ok(Some((u, v, options.max_iterations)))
    } else {
        Ok(None)
    }
}

/// 便捷：两条曲线交点的 `(u, v)` 列表。
pub fn intersection_parameters(
    first: &NurbsCurve,
    second: &NurbsCurve,
    options: IntersectionOptions,
) -> NurbsResult<Vec<(f64, f64)>> {
    intersect_curves(first, second, options)
        .map(|hits| hits.into_iter().map(|hit| (hit.u, hit.v)).collect())
}
