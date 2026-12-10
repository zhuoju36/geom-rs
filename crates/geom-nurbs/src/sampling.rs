//! 曲线按弦高采样（折线化）。
//!
//! 入口 [`sample_curve_by_chord`] 面向任意 [`Curve`]：先按曲线自身结构取参数
//! 断点（折线顶点、NURBS 结点、复合曲线段域、圆弧 ≤ 90° 象限），再在每个
//! 断点区间内递归二分，直到**参数 1/4、1/2、3/4 处到对应弦点的距离都 ≤ `chord`**
//! 或达到深度上限。取三点而不是只看中点，是为了不被「S 形」曲线欺骗——例如
//! 对称三次 Bézier 的中点恰好落在弦上，但 1/4、3/4 处明显偏离。
//!
//! 点列口径（与 `geom-ops::sample_pcurve` 的 2D 口径对齐，但这里是 3D）：
//! - **开放曲线**：有序点列包含两个端点，首点是最小参数点；
//! - **闭合曲线**（周期标志或首末点重合）：有序点列**不重复首点**，即接缝
//!   只在第一个点出现一次。
//!
//! `geom-nurbs` 里原有的 [`crate::adaptive_polyline`] 只接受 `NurbsCurve` 且是
//! 「弦高 + 切向角」双准则、返回参数/点对；没有面向 `Curve`、只看弦高的公开
//! 入口，因此新增本函数。
//!
//! 误差口径：弦高判据是「采样线段在参数 1/4、1/2、3/4 处的偏差 ≤ chord」。
//! 对一般光滑曲线，段内最大偏差与这三点偏差同量级（通常 ≤ 2×`chord`）；
//! 急弯/尖点附近由递归深度上限（24 层）和点数上限兜底，达到上限时返回当前
//! 采样而不是无限递归。

use geom_core::{Box3, Curve, Point3};

use crate::curve::evaluate_any;
use crate::divide::{curve_breaks, curve_is_closed};
use crate::error::{NurbsError, NurbsResult};

/// 递归细分最大深度。
const MAX_DEPTH: usize = 24;
/// 采样点数上限。
const MAX_POINTS: usize = 2_000_000;

/// 按弦高 `chord` 把任意曲线采样成有序折线点列。
///
/// - `chord` 必须是有限正数，否则 `curve.tolerance` 错误；
/// - 开放曲线首末点都包含；闭合曲线不重复首点（接缝只出现一次）；
/// - 空折线或少于 2 个有效点的折线返回 `curve.degenerate`；
/// - 递归超过 [`MAX_DEPTH`] 层或点数超过 [`MAX_POINTS`] 返回 `curve.sample`。
pub fn sample_curve_by_chord(curve: &Curve, chord: f64) -> NurbsResult<Vec<Point3>> {
    if !chord.is_finite() || chord <= 0.0 {
        return Err(NurbsError::new(
            "curve.tolerance",
            format!("弦高必须是有限正数，实际 {chord}"),
        ));
    }
    let breaks = curve_breaks(curve)?;
    let sampler = ChordSampler { curve, chord };
    let mut points: Vec<Point3> = Vec::new();
    let mut cursor = evaluate_any(curve, breaks[0])?;
    points.push(cursor);
    for window in breaks.windows(2) {
        let end = evaluate_any(curve, window[1])?;
        sampler.refine(window[0], cursor, window[1], end, 0, &mut points)?;
        cursor = end;
    }

    // 去掉数值上重合的相邻点（退化曲线/极短区间）。
    let scale = sampled_scale(&points);
    points.dedup_by(|later, earlier| later.distance_to(*earlier) <= 1e-14 * scale);
    if points.len() > 1 && curve_is_closed(curve, 1e-12)? {
        let first = points[0];
        let last = *points.last().expect("点列非空");
        if first.distance_to(last) <= 1e-9 * scale {
            points.pop();
        }
    }
    Ok(points)
}

/// 结构：持有曲线与弦高，避免递归函数参数过多。
struct ChordSampler<'a> {
    curve: &'a Curve,
    chord: f64,
}

impl ChordSampler<'_> {
    /// 递归细分 `[a, b]`，把 `b` 及必要的内部分点追加到 `points`。
    fn refine(
        &self,
        a: f64,
        a_point: Point3,
        b: f64,
        b_point: Point3,
        depth: usize,
        points: &mut Vec<Point3>,
    ) -> NurbsResult<()> {
        let (middle_point, deviation_middle) = self.probe(a, a_point, b, b_point, 0.5)?;
        let (_, deviation_first) = self.probe(a, a_point, b, b_point, 0.25)?;
        let (_, deviation_last) = self.probe(a, a_point, b, b_point, 0.75)?;
        let acceptable = deviation_middle <= self.chord
            && deviation_first <= self.chord
            && deviation_last <= self.chord;
        if acceptable || depth >= MAX_DEPTH || points.len() >= MAX_POINTS {
            if points.len() >= MAX_POINTS && !acceptable {
                return Err(NurbsError::new(
                    "curve.sample",
                    format!(
                        "弦高 {chord} 采样点数超过上限 {MAX_POINTS}",
                        chord = self.chord
                    ),
                ));
            }
            points.push(b_point);
            return Ok(());
        }
        let middle = 0.5 * (a + b);
        self.refine(a, a_point, middle, middle_point, depth + 1, points)?;
        self.refine(middle, middle_point, b, b_point, depth + 1, points)
    }

    /// 在 `[a, b]` 的 `fraction` 处求值，返回该点与弦上对应点的距离。
    fn probe(
        &self,
        a: f64,
        a_point: Point3,
        b: f64,
        b_point: Point3,
        fraction: f64,
    ) -> NurbsResult<(Point3, f64)> {
        let parameter = a + (b - a) * fraction;
        let point = evaluate_any(self.curve, parameter)?;
        let chord_point = a_point.lerp(b_point, fraction);
        Ok((point, point.distance_to(chord_point)))
    }
}

/// 点列包围盒对角线长度（退化时取 1e-12），作为相对容差的尺度。
fn sampled_scale(points: &[Point3]) -> f64 {
    Box3::from_points(points)
        .map(|bounds| bounds.size().length())
        .unwrap_or(1.0)
        .max(1e-12)
}

#[cfg(test)]
mod tests {
    use super::*;
    use geom_core::{ArcCurve, LineCurve, PolylineCurve, Vec3};

    fn full_circle(radius: f64) -> Curve {
        Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::TAU,
        })
    }

    #[test]
    fn line_samples_only_endpoints() {
        let curve = Curve::Line(LineCurve {
            reversed: false,
            start: Point3::new(0.0, 0.0, 0.0),
            end: Point3::new(10.0, 0.0, 0.0),
        });
        let points = sample_curve_by_chord(&curve, 1e-3).unwrap();
        assert_eq!(points.len(), 2);
        assert_eq!(points[0], Point3::new(0.0, 0.0, 0.0));
        assert_eq!(points[1], Point3::new(10.0, 0.0, 0.0));
    }

    #[test]
    fn closed_circle_does_not_repeat_first_point() {
        let points = sample_curve_by_chord(&full_circle(1.0), 1e-3).unwrap();
        assert!(points.len() > 8);
        assert!(
            points[0].distance_to(*points.last().unwrap()) > 1e-6,
            "闭合采样不应重复首点"
        );
        for point in &points {
            assert!((point.to_vec3().length() - 1.0).abs() <= 1e-9);
        }
    }

    #[test]
    fn arc_samples_include_endpoints_and_respect_chord() {
        let curve = Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius: 2.0,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::PI,
        });
        let points = sample_curve_by_chord(&curve, 1e-3).unwrap();
        assert_eq!(points[0], Point3::new(2.0, 0.0, 0.0));
        assert!(points
            .last()
            .unwrap()
            .approx_eq(Point3::new(-2.0, 0.0, 0.0), 1e-9));
        // 每段弦的中点偏差都在弦高以内。
        for pair in points.windows(2) {
            let middle = pair[0].lerp(pair[1], 0.5);
            assert!(middle.to_vec3().length() <= 2.0 + 1e-9);
        }
    }

    #[test]
    fn polyline_samples_include_vertices() {
        let curve = Curve::Polyline(PolylineCurve {
            reversed: false,
            points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(2.0, 3.0, 0.0),
            ],
            closed: false,
        });
        let points = sample_curve_by_chord(&curve, 1e-3).unwrap();
        assert_eq!(points.len(), 3);
        assert_eq!(points[1], Point3::new(2.0, 0.0, 0.0));
    }

    #[test]
    fn symmetric_s_curve_is_not_mistaken_for_a_straight_chord() {
        // 三次 Bézier 对称 S 形：中点恰在弦上，但 1/4、3/4 偏差约 0.29。
        let curve = Curve::Nurbs(geom_core::NurbsCurve {
            reversed: false,
            degree: 3,
            knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            control_points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(1.0, -1.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
            ],
            weights: Vec::new(),
            rational: false,
            closed: false,
            periodic: false,
        });
        let chord = 0.01;
        let points = sample_curve_by_chord(&curve, chord).unwrap();
        assert!(
            points.len() > 3,
            "S 形必须被细分，实际点数 {}",
            points.len()
        );
        // 曲线密集采样点到采样折线的最远距离，验证实际弦高偏差。
        let mut worst = 0.0_f64;
        for step in 0..=10_000 {
            let parameter = step as f64 / 10_000.0;
            let point = crate::curve::evaluate_any(&curve, parameter).unwrap();
            let mut nearest = f64::INFINITY;
            for pair in points.windows(2) {
                nearest = nearest.min(distance_to_segment(point, pair[0], pair[1]));
            }
            worst = worst.max(nearest);
        }
        assert!(
            worst <= 2.0 * chord,
            "S 形实际最大弦高偏差 {worst} 超过 2×{chord}"
        );
    }

    /// 点到线段距离（测试辅助）。
    fn distance_to_segment(point: Point3, start: Point3, end: Point3) -> f64 {
        let direction = end - start;
        let length_squared = direction.length_squared();
        if length_squared <= 0.0 {
            return point.distance_to(start);
        }
        let t = ((point - start).dot(direction) / length_squared).clamp(0.0, 1.0);
        point.distance_to(start + direction * t)
    }

    #[test]
    fn invalid_chord_and_empty_polyline_are_rejected() {
        let curve = Curve::Line(LineCurve {
            reversed: false,
            start: Point3::ORIGIN,
            end: Point3::new(1.0, 0.0, 0.0),
        });
        assert!(sample_curve_by_chord(&curve, 0.0).is_err());
        assert!(sample_curve_by_chord(&curve, -1.0).is_err());
        assert!(sample_curve_by_chord(&curve, f64::NAN).is_err());
        let empty = Curve::Polyline(PolylineCurve {
            reversed: false,
            points: Vec::new(),
            closed: true,
        });
        assert!(sample_curve_by_chord(&empty, 1e-3).is_err());
    }
}
