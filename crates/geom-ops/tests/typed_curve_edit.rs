//! R1 类型化曲线的编辑测试：join → PolyCurve、split/trim 保型、offset 类型化。
//!
//! 断言口径：长度用几何（NURBS 转换或解析式）核验；类型用 `matches!` 核验；
//! 跨度/端点用总参数域求值核验。所有失败分支都断言稳定错误码。

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use geom_core::{ArcCurve, Curve, EllipseCurve, LineCurve, Point3, PolylineCurve, Vec3};

use geom_nurbs::{any_domain, evaluate_any, polycurve as polycurve_ops, to_nurbs};

use geom_ops::{
    curve_domain, curve_evaluate, curve_is_periodic, extend_curve, join_curves,
    offset_curve_with_options, reverse_curve, split_curve, trim_curve, CurveEnd, ExtendMode,
    OffsetOptions, OffsetSide, TrimMode,
};

/* ───────────────────────────── 构造器 ───────────────────────────── */

fn line(start: Point3, end: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start,
        end,
    })
}

fn arc(center: Point3, radius: f64, start: f64, end: f64) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center,
        radius,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: start,
        end_angle: end,
    })
}

fn ellipse(major: f64, minor: f64, start: f64, end: f64) -> Curve {
    Curve::Ellipse(EllipseCurve {
        reversed: false,
        center: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: major,
        minor_radius: minor,
        start_angle: start,
        end_angle: end,
    })
}

fn polyline(points: Vec<Point3>) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points,
        closed: false,
    })
}

/// 直线 `(0,0)->(1,0)` 接单位圆弧 `(1,0)->(0,1)`，接点 G0。
fn line_arc_polycurve() -> Curve {
    let first = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let second = arc(Point3::ORIGIN, 1.0, 0.0, FRAC_PI_2);
    Curve::PolyCurve(polycurve_ops::make_polycurve(vec![first, second], 1e-9).unwrap())
}

fn curve_length(curve: &Curve) -> f64 {
    geom_nurbs::arc_length_any(curve, 1e-12).unwrap()
}

fn planar_options() -> OffsetOptions {
    OffsetOptions {
        plane_normal: Some(Vec3::Z),
        ..OffsetOptions::default()
    }
}

/* ───────────────────────────── join ───────────────────────────── */

#[test]
fn join_line_arc_returns_polycurve_with_types_preserved() {
    let first = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let second = arc(Point3::ORIGIN, 1.0, 0.0, FRAC_PI_2);
    let joined = join_curves(&first, &second, 1e-9).unwrap();
    let Curve::PolyCurve(polycurve) = &joined else {
        panic!("join 应返回 PolyCurve，实际 {joined:?}");
    };
    assert_eq!(polycurve.segments.len(), 2);
    assert!(matches!(polycurve.segments[0], Curve::Line(_)));
    assert!(matches!(polycurve.segments[1], Curve::Arc(_)));
    assert_eq!(
        polycurve.continuity,
        vec![geom_core::PolyCurveContinuity::G0]
    );
    assert_eq!(
        polycurve.segment_domains,
        vec![[0.0, 1.0], [1.0, 1.0 + FRAC_PI_2]]
    );
    assert!((curve_length(&joined) - (1.0 + FRAC_PI_2)).abs() < 1e-10);
    assert!(curve_evaluate(&joined, 1.0)
        .unwrap()
        .approx_eq(Point3::new(1.0, 0.0, 0.0), 1e-12));
    assert!(curve_evaluate(&joined, 1.0 + FRAC_PI_4)
        .unwrap()
        .approx_eq(Point3::new(FRAC_PI_4.cos(), FRAC_PI_4.sin(), 0.0), 1e-12));
}

#[test]
fn join_collinear_lines_marks_g1() {
    let first = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let second = line(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
    let joined = join_curves(&first, &second, 1e-9).unwrap();
    let Curve::PolyCurve(polycurve) = &joined else {
        panic!("join 应返回 PolyCurve");
    };
    assert_eq!(
        polycurve.continuity,
        vec![geom_core::PolyCurveContinuity::G1]
    );
    assert!((curve_length(&joined) - 2.0).abs() < 1e-12);
    assert!(curve_evaluate(&joined, 1.0)
        .unwrap()
        .approx_eq(Point3::new(1.0, 0.0, 0.0), 1e-12));
}

#[test]
fn join_line_ellipse_keeps_both_segment_types() {
    let first = line(Point3::ORIGIN, Point3::new(3.0, 0.0, 0.0));
    let second = ellipse(3.0, 2.0, 0.0, TAU);
    let joined = join_curves(&first, &second, 1e-9).unwrap();
    let Curve::PolyCurve(polycurve) = &joined else {
        panic!("join 应返回 PolyCurve");
    };
    assert!(matches!(polycurve.segments[0], Curve::Line(_)));
    assert!(matches!(polycurve.segments[1], Curve::Ellipse(_)));
    let domain = curve_domain(&joined).unwrap();
    // 椭圆扫角 2π。
    assert!((domain[1] - (1.0 + TAU)).abs() < 1e-12);
    assert!(curve_evaluate(&joined, 1.0)
        .unwrap()
        .approx_eq(Point3::new(3.0, 0.0, 0.0), 1e-12));
    assert!(curve_evaluate(&joined, domain[1])
        .unwrap()
        .approx_eq(Point3::new(3.0, 0.0, 0.0), 1e-10));
}

/* ───────────────────────────── split / trim ───────────────────────────── */

#[test]
fn split_polycurve_inside_segment_preserves_parameter_values() {
    let polycurve = line_arc_polycurve();
    let (left, right) = split_curve(&polycurve, 0.4).unwrap();
    let Curve::PolyCurve(left_poly) = &left else {
        panic!("左段应是 PolyCurve");
    };
    assert_eq!(left_poly.segments.len(), 1);
    assert!(matches!(left_poly.segments[0], Curve::Line(_)));
    let Curve::PolyCurve(right_poly) = &right else {
        panic!("右段应是 PolyCurve");
    };
    assert_eq!(right_poly.segments.len(), 2);
    assert!(matches!(right_poly.segments[0], Curve::Line(_)));
    assert!(matches!(right_poly.segments[1], Curve::Arc(_)));
    // 右侧总参数域保留原值：从 0.4 开始。
    assert!((curve_domain(&right).unwrap()[0] - 0.4).abs() < 1e-12);
    assert!(curve_evaluate(&right, 0.4)
        .unwrap()
        .approx_eq(Point3::new(0.4, 0.0, 0.0), 1e-12));
    assert!(curve_evaluate(&right, 1.0)
        .unwrap()
        .approx_eq(Point3::new(1.0, 0.0, 0.0), 1e-12));
}

#[test]
fn split_polycurve_at_segment_boundary() {
    let polycurve = line_arc_polycurve();
    let (left, right) = split_curve(&polycurve, 1.0).unwrap();
    let Curve::PolyCurve(left_poly) = &left else {
        panic!("左段应是 PolyCurve");
    };
    let Curve::PolyCurve(right_poly) = &right else {
        panic!("右段应是 PolyCurve");
    };
    assert_eq!(left_poly.segments.len(), 1);
    assert_eq!(right_poly.segments.len(), 1);
    assert!(matches!(left_poly.segments[0], Curve::Line(_)));
    assert!(matches!(right_poly.segments[0], Curve::Arc(_)));
    assert!((curve_domain(&right).unwrap()[0] - 1.0).abs() < 1e-12);
}

#[test]
fn trim_polycurve_keep_across_segments() {
    let polycurve = line_arc_polycurve();
    let pieces = trim_curve(&polycurve, 0.5, 1.0 + FRAC_PI_4, TrimMode::Keep).unwrap();
    assert_eq!(pieces.len(), 1);
    let piece = &pieces[0];
    let Curve::PolyCurve(polycurve) = piece else {
        panic!("保型 trim 应返回 PolyCurve，实际 {piece:?}");
    };
    assert_eq!(polycurve.segments.len(), 2);
    assert!((curve_domain(piece).unwrap()[0] - 0.5).abs() < 1e-12);
    assert!(
        (curve_length(piece) - (0.5 + FRAC_PI_4)).abs() < 1e-10,
        "length = {}",
        curve_length(piece)
    );
    assert!(curve_evaluate(piece, 0.5)
        .unwrap()
        .approx_eq(Point3::new(0.5, 0.0, 0.0), 1e-12));
}

#[test]
fn trim_polycurve_remove_interior_returns_two_polycurves() {
    let polycurve = line_arc_polycurve();
    let pieces = trim_curve(&polycurve, 0.5, 1.5, TrimMode::Remove).unwrap();
    assert_eq!(pieces.len(), 2);
    for piece in &pieces {
        assert!(
            matches!(piece, Curve::PolyCurve(_)),
            "余下片段应保持 PolyCurve，实际 {piece:?}"
        );
    }
    let total: f64 = pieces.iter().map(curve_length).sum();
    let expected = (1.0 + FRAC_PI_2) - 1.0;
    assert!((total - expected).abs() < 1e-10, "total = {total}");
}

#[test]
fn split_and_trim_ellipse_keep_type() {
    let curve = ellipse(3.0, 2.0, 0.0, TAU);
    let (left, right) = split_curve(&curve, 1.0).unwrap();
    match (&left, &right) {
        (Curve::Ellipse(left), Curve::Ellipse(right)) => {
            assert!((left.start_angle - 0.0).abs() < 1e-12);
            assert!((left.end_angle - 1.0).abs() < 1e-12);
            assert!((right.start_angle - 1.0).abs() < 1e-12);
            assert!((right.end_angle - TAU).abs() < 1e-12);
        }
        other => panic!("椭圆 split 应保型，实际 {other:?}"),
    }
    let pieces = trim_curve(&curve, 0.5, 2.0, TrimMode::Keep).unwrap();
    assert_eq!(pieces.len(), 1);
    match &pieces[0] {
        Curve::Ellipse(piece) => {
            assert!((piece.start_angle - 0.5).abs() < 1e-12);
            assert!((piece.end_angle - 2.0).abs() < 1e-12);
        }
        other => panic!("椭圆 trim 应保型，实际 {other:?}"),
    }
}

#[test]
fn trim_full_circle_wraps_across_period() {
    let circle = arc(Point3::ORIGIN, 1.0, 0.0, TAU);
    assert!(curve_is_periodic(&circle));
    let pieces = trim_curve(&circle, 3.5, 0.5, TrimMode::Keep).unwrap();
    assert_eq!(pieces.len(), 2);
    for piece in &pieces {
        assert!(matches!(piece, Curve::Arc(_)));
    }
    let total: f64 = pieces.iter().map(curve_length).sum();
    let expected = (TAU - 3.5) + 0.5;
    assert!((total - expected).abs() < 1e-10, "total = {total}");
    let removed = trim_curve(&circle, 3.5, 0.5, TrimMode::Remove).unwrap();
    assert_eq!(removed.len(), 1);
    assert!((curve_length(&removed[0]) - 3.0).abs() < 1e-10);
}

#[test]
fn trim_full_ellipse_wraps_across_period() {
    let curve = ellipse(3.0, 2.0, 0.0, TAU);
    assert!(curve_is_periodic(&curve));
    let pieces = trim_curve(&curve, 5.0, 1.0, TrimMode::Keep).unwrap();
    assert_eq!(pieces.len(), 2);
    for piece in &pieces {
        assert!(matches!(piece, Curve::Ellipse(_)));
    }
}

/* ───────────────────────────── offset ───────────────────────────── */

#[test]
fn offset_line_and_arc_stay_analytic_and_typed() {
    let line_curve = line(Point3::ORIGIN, Point3::new(4.0, 0.0, 0.0));
    let report =
        offset_curve_with_options(&line_curve, OffsetSide::Left, 0.5, &planar_options()).unwrap();
    assert!(!report.is_approximate);
    match &report.curve {
        Curve::Line(offset) => {
            assert!(offset.start.approx_eq(Point3::new(0.0, 0.5, 0.0), 1e-12));
            assert!(offset.end.approx_eq(Point3::new(4.0, 0.5, 0.0), 1e-12));
        }
        other => panic!("直线 offset 应保型，实际 {other:?}"),
    }

    let arc_curve = arc(Point3::ORIGIN, 2.0, 0.0, PI);
    let report =
        offset_curve_with_options(&arc_curve, OffsetSide::Left, 0.5, &planar_options()).unwrap();
    assert!(!report.is_approximate);
    match &report.curve {
        Curve::Arc(offset) => {
            assert!((offset.radius - 1.5).abs() < 1e-12);
            assert!((offset.start_angle - 0.0).abs() < 1e-12);
            assert!((offset.end_angle - PI).abs() < 1e-12);
        }
        other => panic!("圆弧 offset 应保型，实际 {other:?}"),
    }
}

#[test]
fn offset_circular_ellipse_is_analytic() {
    let circle = ellipse(2.0, 2.0, 0.0, TAU);
    let report =
        offset_curve_with_options(&circle, OffsetSide::Right, 0.5, &planar_options()).unwrap();
    assert!(!report.is_approximate);
    assert_eq!(report.max_error, 0.0);
    match &report.curve {
        Curve::Ellipse(offset) => {
            assert!((offset.major_radius - 2.5).abs() < 1e-12);
            assert!((offset.minor_radius - 2.5).abs() < 1e-12);
        }
        other => panic!("圆（椭圆特例）offset 应保型，实际 {other:?}"),
    }
}

#[test]
fn offset_noncircular_ellipse_is_explicitly_approximate() {
    let curve = ellipse(3.0, 2.0, 0.0, TAU);
    let report =
        offset_curve_with_options(&curve, OffsetSide::Right, 0.2, &planar_options()).unwrap();
    assert!(report.is_approximate, "非圆椭圆偏移不是椭圆，必须标记近似");
    assert!(matches!(report.curve, Curve::Nurbs(_)));
    assert!(report.max_error < 1e-3, "max_error = {}", report.max_error);
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.contains("椭圆")),
        "应显式说明椭圆偏移为近似：{:?}",
        report.warnings
    );
    assert!(report.length_after > report.length_before);
}

#[test]
fn offset_polycurve_collinear_segments_stay_polycurve() {
    let first = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let second = line(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
    let polycurve =
        Curve::PolyCurve(polycurve_ops::make_polycurve(vec![first, second], 1e-9).unwrap());
    let report =
        offset_curve_with_options(&polycurve, OffsetSide::Left, 0.2, &planar_options()).unwrap();
    assert!(!report.is_approximate);
    let Curve::PolyCurve(offset) = &report.curve else {
        panic!("PolyCurve offset 应保持 PolyCurve，实际 {:?}", report.curve);
    };
    assert_eq!(offset.segments.len(), 2);
    assert!(offset
        .segments
        .iter()
        .all(|segment| matches!(segment, Curve::Line(_))));
    assert_eq!(offset.continuity, vec![geom_core::PolyCurveContinuity::G1]);
    assert!((report.length_after - 2.0).abs() < 1e-12);
    // 整条曲线平移到 y = 0.2。
    let domain = any_domain(&report.curve).unwrap();
    for step in 0..=10 {
        let parameter = domain[0] + (domain[1] - domain[0]) * step as f64 / 10.0;
        let point = evaluate_any(&report.curve, parameter).unwrap();
        assert!((point.y - 0.2).abs() < 1e-12, "point = {point:?}");
    }
}

#[test]
fn offset_polycurve_corner_gap_is_explicit_error() {
    let polycurve = line_arc_polycurve();
    // 直线与圆弧的偏移方向不同，逐段偏移后接点不再相接 → 显式报错，不硬转。
    match offset_curve_with_options(&polycurve, OffsetSide::Left, 0.2, &planar_options()) {
        Err(error) => assert_eq!(error.code, "offset.polycurve-gap"),
        Ok(report) => panic!("期望 offset.polycurve-gap，实际 {:?}", report.curve),
    }
}

/* ───────────────────────────── reverse / extend ───────────────────────────── */

#[test]
fn reverse_flips_reversed_flag_for_typed_curves() {
    let curve = line_arc_polycurve();
    let reversed = reverse_curve(&curve).unwrap();
    assert!(reversed.reversed());
    // 几何不变：同参数求值一致。
    assert!(curve_evaluate(&curve, 0.5)
        .unwrap()
        .approx_eq(curve_evaluate(&reversed, 0.5).unwrap(), 1e-12));

    let ellipse_curve = ellipse(3.0, 2.0, 0.0, TAU);
    let reversed = reverse_curve(&ellipse_curve).unwrap();
    assert!(matches!(&reversed, Curve::Ellipse(ellipse) if ellipse.reversed));
}

#[test]
fn extend_polycurve_produces_nurbs_with_expected_length() {
    let polycurve = line_arc_polycurve();
    let extended = extend_curve(&polycurve, 0.5, CurveEnd::End, ExtendMode::Tangent).unwrap();
    assert!(matches!(extended, Curve::Nurbs(_)));
    let expected = 1.0 + FRAC_PI_2 + 0.5;
    assert!(
        (curve_length(&extended) - expected).abs() < 1e-9,
        "length = {}",
        curve_length(&extended)
    );
    // 圆弧终点 (0,1)、切向 (-1,0)：延伸端点应为 (-0.5, 1)。
    let end = curve_domain(&extended).unwrap()[1];
    assert!(curve_evaluate(&extended, end)
        .unwrap()
        .approx_eq(Point3::new(-0.5, 1.0, 0.0), 1e-9));
}

/* ───────────────────────────── 类型化往返 ───────────────────────────── */

#[test]
fn joined_polycurve_to_nurbs_is_geometry_exact() {
    let joined = join_curves(
        &line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)),
        &arc(Point3::ORIGIN, 1.0, 0.0, FRAC_PI_2),
        1e-9,
    )
    .unwrap();
    let nurbs = to_nurbs(&joined).unwrap();
    let domain = geom_nurbs::curve_domain(&nurbs).unwrap();
    let mut max_distance = 0.0_f64;
    for step in 0..=200 {
        let parameter = domain[0] + (domain[1] - domain[0]) * step as f64 / 200.0;
        let point = geom_nurbs::evaluate(&nurbs, parameter).unwrap();
        let projection = polycurve_ops::closest_point(
            match &joined {
                Curve::PolyCurve(polycurve) => polycurve,
                _ => unreachable!(),
            },
            point,
            Default::default(),
        )
        .unwrap();
        max_distance = max_distance.max(projection.distance);
    }
    assert!(max_distance < 1e-9, "max distance = {max_distance}");
}

#[test]
fn trim_does_not_change_geometry_for_polyline() {
    // Polyline 是既有类型，trim 后保持 Polyline（回归：新类型没破坏旧路径）。
    let curve = polyline(vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
    ]);
    let pieces = trim_curve(&curve, 0.25, 0.75, TrimMode::Keep).unwrap();
    assert_eq!(pieces.len(), 1);
    assert!(matches!(pieces[0], Curve::Polyline(_)));
    assert!((curve_length(&pieces[0]) - 1.0).abs() < 1e-12);
}

#[test]
fn polycurve_join_keeps_ellipse_type() {
    let first = line(Point3::ORIGIN, Point3::new(3.0, 0.0, 0.0));
    let second = ellipse(3.0, 2.0, 0.0, TAU);
    let joined = join_curves(&first, &second, 1e-9).unwrap();
    let Curve::PolyCurve(polycurve) = &joined else {
        panic!("join 应返回 PolyCurve");
    };
    assert_eq!(polycurve.segments.len(), 2);
    assert!(matches!(polycurve.segments[0], Curve::Line(_)));
    assert!(matches!(polycurve.segments[1], Curve::Ellipse(_)));
    assert!((curve_length(&joined) - (3.0 + curve_length(&second))).abs() < 1e-9);
}
