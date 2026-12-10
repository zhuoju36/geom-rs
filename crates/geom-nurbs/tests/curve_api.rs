//! 曲线公开 API 验收测试：过点插值、三点弧、紧包围盒、等弧长等分、弦高采样。
//!
//! 约定：紧盒与 100k 密集采样盒逐面对拍（≤ 1e-6 m）；插值点用最近点投影
//! 验证「曲线经过每个点」（≤ 1e-9 m）；等分点用解析圆/直线对拍弦长与余数。

use std::f64::consts::{FRAC_PI_4, PI, TAU};

use geom_core::{
    ArcCurve, Box3, Curve, EllipseCurve, LineCurve, NurbsCurve, Point3, PolyCurve, PolylineCurve,
    Vec3,
};
use geom_nurbs::{
    arc_from_three_points, arc_length_any, curve_bounds, divide_curve_by_count,
    divide_curve_by_distance, interpolate_points, sample_curve_by_chord, ProjectionOptions,
};

fn evaluate_dense(curve: &Curve, samples: usize) -> Vec<Point3> {
    let domain = curve.natural_domain().unwrap();
    (0..=samples)
        .map(|step| {
            let parameter = domain[0] + (domain[1] - domain[0]) * step as f64 / samples as f64;
            geom_nurbs::evaluate_any(curve, parameter).unwrap()
        })
        .collect()
}

fn dense_bounds(curve: &Curve, samples: usize) -> Box3 {
    Box3::from_points(&evaluate_dense(curve, samples)).unwrap()
}

fn assert_boxes_close(actual: Box3, expected: Box3, tolerance: f64) {
    let pairs = [
        (actual.min.x, expected.min.x),
        (actual.min.y, expected.min.y),
        (actual.min.z, expected.min.z),
        (actual.max.x, expected.max.x),
        (actual.max.y, expected.max.y),
        (actual.max.z, expected.max.z),
    ];
    for (actual, expected) in pairs {
        assert!(
            (actual - expected).abs() <= tolerance,
            "紧盒面 {actual} 与 100k 采样盒面 {expected} 偏差超过 {tolerance}"
        );
    }
}

fn line(start: Point3, end: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start,
        end,
    })
}

fn full_circle(radius: f64) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    })
}

/* ───────────────────────── 1. 过点插值样条 ───────────────────────── */

#[test]
fn interpolate_open_curve_passes_through_every_point() {
    let points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 1.5, 0.0),
        Point3::new(2.5, 2.0, 1.0),
        Point3::new(4.0, 0.5, 2.0),
        Point3::new(5.0, -1.0, 0.0),
        Point3::new(7.0, 0.0, 1.0),
    ];
    let curve = interpolate_points(&points, false).unwrap();
    assert_eq!(curve.degree, 3);
    assert!(!curve.periodic && !curve.closed);
    for point in points {
        let projection =
            geom_nurbs::closest_point(&curve, point, ProjectionOptions::default()).unwrap();
        assert!(
            projection.distance <= 1e-9,
            "插值点 {point:?} 到曲线距离 {}",
            projection.distance
        );
    }
}

#[test]
fn interpolate_closed_curve_is_periodic_and_through_every_point() {
    // 非均匀弦长（半径 2 的圆上取点）验证弦长参数化。
    let points: Vec<Point3> = [0.0_f64, 0.7, 1.9, 3.1, 4.4, 5.5]
        .iter()
        .map(|angle| Point3::new(2.0 * angle.cos(), 2.0 * angle.sin(), 0.0))
        .collect();
    let curve = interpolate_points(&points, true).unwrap();
    assert!(curve.periodic && curve.closed);
    let domain = geom_nurbs::curve_domain(&curve).unwrap();
    let start = geom_nurbs::evaluate(&curve, domain[0]).unwrap();
    let end = geom_nurbs::evaluate(&curve, domain[1]).unwrap();
    assert!(
        start.distance_to(end) <= 1e-12,
        "周期曲线首尾必须相接：{start:?} vs {end:?}"
    );
    for point in points {
        let projection =
            geom_nurbs::closest_point(&curve, point, ProjectionOptions::default()).unwrap();
        assert!(
            projection.distance <= 1e-9,
            "插值点 {point:?} 到周期曲线距离 {}",
            projection.distance
        );
    }
}

#[test]
fn interpolate_minimal_point_counts_lower_the_degree() {
    let open_three = interpolate_points(
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
        ],
        false,
    )
    .unwrap();
    assert_eq!(open_three.degree, 2);

    let open_four = interpolate_points(
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
            Point3::new(2.0, 2.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
        ],
        false,
    )
    .unwrap();
    assert_eq!(open_four.degree, 3);

    let closed_three = interpolate_points(
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
        ],
        true,
    )
    .unwrap();
    assert_eq!(closed_three.degree, 2);
    assert!(closed_three.periodic);
    let domain = geom_nurbs::curve_domain(&closed_three).unwrap();
    let start = geom_nurbs::evaluate(&closed_three, domain[0]).unwrap();
    let end = geom_nurbs::evaluate(&closed_three, domain[1]).unwrap();
    assert!(start.distance_to(end) <= 1e-12);
    for point in [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(1.0, 2.0, 0.0),
    ] {
        let projection =
            geom_nurbs::closest_point(&closed_three, point, ProjectionOptions::default()).unwrap();
        assert!(projection.distance <= 1e-9, "{}", projection.distance);
    }
}

#[test]
fn interpolate_rejects_degenerate_inputs() {
    assert!(interpolate_points(&[], false).is_err());
    assert!(interpolate_points(&[Point3::ORIGIN], false).is_err());
    assert!(interpolate_points(&[Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)], true).is_err());
    assert!(interpolate_points(
        &[
            Point3::ORIGIN,
            Point3::ORIGIN,
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        ],
        false
    )
    .is_err());
    assert!(interpolate_points(
        &[
            Point3::ORIGIN,
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(f64::NAN, 0.0, 0.0),
        ],
        false
    )
    .is_err());
}

/* ───────────────────────── 2. 三点圆弧 ───────────────────────── */

#[test]
fn arc_from_three_points_matches_analytic_circle() {
    let start = Point3::new(1.0, 0.0, 0.0);
    let through = Point3::new(0.0, 1.0, 0.0);
    let end = Point3::new(-1.0, 0.0, 0.0);
    let arc = arc_from_three_points(start, through, end).unwrap();
    assert!(arc.center.approx_eq(Point3::ORIGIN, 1e-12));
    assert!((arc.radius - 1.0).abs() <= 1e-12);
    assert!(arc.normal.approx_eq(Vec3::Z, 1e-12));
    assert!((arc.end_angle - PI).abs() <= 1e-12, "{}", arc.end_angle);
    assert!(arc.point_at(arc.start_angle).distance_to(start) <= 1e-12);
    assert!(arc.point_at(arc.end_angle).distance_to(end) <= 1e-12);
    // through 落在弧上：角度 π/2，参数在扫角范围内。
    let through_angle = 0.5 * PI;
    assert!((0.0..=arc.end_angle).contains(&through_angle));
    assert!(arc.point_at(through_angle).distance_to(through) <= 1e-12);
}

#[test]
fn arc_from_three_points_requires_arc_containing_through() {
    // A→B→C 逆时针是大弧（3π/2）；劣弧不经过 through。
    let arc = arc_from_three_points(
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, -1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    assert!((arc.end_angle - 1.5 * PI).abs() <= 1e-12);
    let through = Point3::new(0.0, -1.0, 0.0);
    assert!(arc.point_at(0.5 * PI).distance_to(through) <= 1e-12);
}

#[test]
fn arc_from_three_points_rejects_collinear_and_coincident() {
    assert!(arc_from_three_points(
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
    )
    .is_err());
    assert!(arc_from_three_points(
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
    )
    .is_err());
    assert!(arc_from_three_points(
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
    )
    .is_err());
}

/* ───────────────────────── 3. 曲线紧盒 ───────────────────────── */

#[test]
fn curve_bounds_match_dense_sampling_for_all_curve_kinds() {
    let line_curve = line(Point3::new(-1.0, 0.0, 2.0), Point3::new(3.0, 4.0, -2.0));
    assert_boxes_close(
        curve_bounds(&line_curve).unwrap(),
        dense_bounds(&line_curve, 100_000),
        1e-9,
    );

    let polyline_curve = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, -1.0, 0.0),
            Point3::new(2.0, 3.0, 1.0),
            Point3::new(-1.0, 3.0, 1.0),
        ],
        closed: true,
    });
    assert_boxes_close(
        curve_bounds(&polyline_curve).unwrap(),
        dense_bounds(&polyline_curve, 100_000),
        1e-9,
    );

    let arc_curve = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::new(1.0, 2.0, 0.0),
        radius: 2.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: -FRAC_PI_4,
        end_angle: TAU - FRAC_PI_4,
    });
    assert_boxes_close(
        curve_bounds(&arc_curve).unwrap(),
        dense_bounds(&arc_curve, 100_000),
        1e-6,
    );

    let ellipse = Curve::Ellipse(EllipseCurve {
        reversed: false,
        center: Point3::new(1.0, -2.0, 0.5),
        normal: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: 3.0,
        minor_radius: 1.5,
        start_angle: 0.3,
        end_angle: 0.3 + TAU,
    });
    assert_boxes_close(
        curve_bounds(&ellipse).unwrap(),
        dense_bounds(&ellipse, 100_000),
        1e-6,
    );

    let polycurve = Curve::PolyCurve(
        PolyCurve::new(
            vec![
                line(Point3::ORIGIN, Point3::new(2.0, 0.0, 0.0)),
                Curve::Arc(ArcCurve {
                    reversed: false,
                    center: Point3::new(2.0, 0.0, 0.0),
                    radius: 1.0,
                    normal: Vec3::Z,
                    x_axis: Vec3::X,
                    start_angle: 0.0,
                    end_angle: FRAC_PI_4,
                }),
            ],
            Vec::new(),
        )
        .unwrap(),
    );
    assert_boxes_close(
        curve_bounds(&polycurve).unwrap(),
        dense_bounds(&polycurve, 100_000),
        1e-6,
    );
}

#[test]
fn nurbs_bounds_are_tight_and_smaller_than_control_hull() {
    // 三次 Bezier：控制点 y 最大 10，曲线最大 y = 7.5。
    let nurbs = NurbsCurve {
        reversed: false,
        degree: 3,
        knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
        ],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    };
    let curve = Curve::Nurbs(nurbs.clone());
    let tight = curve_bounds(&curve).unwrap();
    let control_hull = Box3::from_points(&nurbs.control_points).unwrap();
    assert!(
        tight.max.y < control_hull.max.y - 1.0,
        "紧盒 y 上界 {} 必须明显小于控制点盒 {}",
        tight.max.y,
        control_hull.max.y
    );
    assert!((tight.max.y - 7.5).abs() <= 1e-6);
    assert_boxes_close(tight, dense_bounds(&curve, 100_000), 1e-6);

    // 有理圆（精确 NURBS 圆）同样给出紧盒。
    let rational_circle = Curve::Nurbs(geom_nurbs::to_nurbs(&full_circle(2.0)).unwrap());
    let rational_bounds = curve_bounds(&rational_circle).unwrap();
    assert!((rational_bounds.min.x + 2.0).abs() <= 1e-6);
    assert!((rational_bounds.max.x - 2.0).abs() <= 1e-6);
    assert!((rational_bounds.min.y + 2.0).abs() <= 1e-6);
    assert!((rational_bounds.max.y - 2.0).abs() <= 1e-6);
    assert_boxes_close(
        rational_bounds,
        dense_bounds(&rational_circle, 100_000),
        1e-6,
    );

    // 周期插值曲线同样要与密集采样一致。
    let points: Vec<Point3> = [0.0_f64, 1.0, 2.4, 3.7, 5.0]
        .iter()
        .map(|angle| Point3::new(1.5 * angle.cos(), angle.sin(), 0.25 * angle))
        .collect();
    let periodic = Curve::Nurbs(interpolate_points(&points, true).unwrap());
    assert_boxes_close(
        curve_bounds(&periodic).unwrap(),
        dense_bounds(&periodic, 100_000),
        1e-6,
    );
}

/* ───────────────────────── 4. 等弧长等分 ───────────────────────── */

#[test]
fn divide_full_circle_by_count_has_equal_chords() {
    let radius = 3.0;
    let expected_chord = 2.0 * radius * (PI / 8.0).sin();
    for tolerance in [1e-6, 1e-9, 1e-12] {
        let points = divide_curve_by_count(&full_circle(radius), 8, tolerance).unwrap();
        assert_eq!(points.len(), 8);
        for index in 0..points.len() {
            let next = points[(index + 1) % points.len()];
            let chord = points[index].distance_to(next);
            assert!(
                (chord - expected_chord).abs() <= tolerance,
                "容差 {tolerance} 下第 {index} 段弦长 {chord} 与解析值 {expected_chord} 偏差超限"
            );
        }
    }
}

#[test]
fn divide_point_counts_follow_open_and_closed_conventions() {
    // 开放：N−1 个内部分点，不含端点。
    let open = line(Point3::new(0.0, 0.0, 0.0), Point3::new(10.0, 0.0, 0.0));
    let interior = divide_curve_by_count(&open, 5, 1e-9).unwrap();
    assert_eq!(interior.len(), 4);
    assert!(interior[0].x > 0.0 && interior[3].x < 10.0);

    // 闭合：N 个点，接缝只出现一次。
    let closed = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(4.0, 0.0, 0.0),
            Point3::new(4.0, 4.0, 0.0),
            Point3::new(0.0, 4.0, 0.0),
        ],
        closed: true,
    });
    let points = divide_curve_by_count(&closed, 8, 1e-9).unwrap();
    assert_eq!(points.len(), 8);
    let seam_count = points
        .iter()
        .filter(|point| point.approx_eq(Point3::ORIGIN, 1e-12))
        .count();
    assert_eq!(seam_count, 1, "接缝点应只出现一次");
}

#[test]
fn divide_by_distance_reports_remainder() {
    let (points, remainder) = divide_curve_by_distance(
        &line(Point3::ORIGIN, Point3::new(10.0, 0.0, 0.0)),
        3.0,
        1e-9,
    )
    .unwrap();
    assert_eq!(points.len(), 4);
    for (index, point) in points.iter().enumerate() {
        assert!((point.x - 3.0 * index as f64).abs() <= 1e-9);
    }
    assert!((remainder - 1.0).abs() <= 1e-9);

    // 弧长恰好整除时余数为 0（周长 8π，间距 π/2 的 16 倍）。
    let (circle_points, circle_remainder) =
        divide_curve_by_distance(&full_circle(4.0), 0.5 * PI, 1e-9).unwrap();
    assert!(circle_points.len() >= 2);
    assert!(
        circle_remainder.abs() <= 1e-6,
        "整除时余数应接近 0，实际 {circle_remainder}"
    );
}

#[test]
fn divide_rejects_invalid_arguments() {
    let curve = line(Point3::ORIGIN, Point3::new(10.0, 0.0, 0.0));
    assert!(divide_curve_by_count(&curve, 0, 1e-9).is_err());
    assert!(divide_curve_by_count(&curve, 1, 1e-9).is_err());
    assert!(divide_curve_by_count(&curve, 4, 0.0).is_err());
    assert!(divide_curve_by_count(&curve, 4, f64::NAN).is_err());
    assert!(divide_curve_by_distance(&curve, 0.0, 1e-9).is_err());
    assert!(divide_curve_by_distance(&curve, -2.0, 1e-9).is_err());
    assert!(divide_curve_by_distance(&curve, f64::INFINITY, 1e-9).is_err());
    assert!(divide_curve_by_distance(&curve, 2.0, f64::NEG_INFINITY).is_err());
}

/* ───────────────────────── 5. 弦高采样 ───────────────────────── */

#[test]
fn sample_open_curve_contains_both_endpoints() {
    let arc = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius: 2.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: PI,
    });
    let points = sample_curve_by_chord(&arc, 1e-3).unwrap();
    assert!(points.len() > 4);
    assert!(points[0].approx_eq(Point3::new(2.0, 0.0, 0.0), 1e-9));
    assert!(points
        .last()
        .unwrap()
        .approx_eq(Point3::new(-2.0, 0.0, 0.0), 1e-9));
    assert!(arc_length_any(&arc, 1e-9).unwrap() > 0.0);
}

#[test]
fn sample_closed_curve_does_not_repeat_first_point() {
    let points = sample_curve_by_chord(&full_circle(1.0), 1e-3).unwrap();
    assert!(points.len() > 8);
    assert!(
        points[0].distance_to(*points.last().unwrap()) > 1e-6,
        "闭合曲线采样不应重复首点"
    );
    // 每段弦的中点都在圆内且弦高可被粗界验证：弦长 ≤ 2·chord 的平方根界。
    for pair in points.windows(2) {
        let middle = pair[0].lerp(pair[1], 0.5);
        assert!(
            middle.to_vec3().length() <= 1.0,
            "弦中点必须落在圆内（直线弦在圆内）"
        );
    }
}

#[test]
fn sample_rejects_invalid_chord() {
    let curve = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    assert!(sample_curve_by_chord(&curve, 0.0).is_err());
    assert!(sample_curve_by_chord(&curve, -1.0).is_err());
    assert!(sample_curve_by_chord(&curve, f64::NAN).is_err());
}
