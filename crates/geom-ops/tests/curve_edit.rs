//! M4.0 曲线编辑测试：split / trim / join / extend / reverse。
//!
//! 长度一律用 `geom_nurbs::arc_length` 对转换后的 NURBS 计算；断言给出实际值。

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use geom_core::curve::{ArcCurve, Curve, LineCurve, NurbsCurve, PolylineCurve};
use geom_core::{Point3, Vec3};

use geom_nurbs::{arc_length, arc_length_between, derivatives, to_nurbs};

use geom_ops::{
    curve_domain, curve_evaluate, curve_is_closed, curve_is_periodic, curve_tangent, extend_curve,
    join_curves, reverse_curve, safe_domain, split_curve, trim_curve, CurveEnd, ExtendMode,
    OpsError, TrimMode,
};

/* ───────────────────────────── 构造器 ───────────────────────────── */

fn line(start: Point3, end: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start,
        end,
    })
}

fn arc(center: Point3, radius: f64, a: f64, b: f64) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center,
        radius,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: a,
        end_angle: b,
    })
}

fn polyline(points: Vec<Point3>) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points,
        closed: false,
    })
}

fn rational_circle(radius: f64) -> Curve {
    let w = FRAC_PI_4.cos();
    let points = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
        control_points: points
            .iter()
            .map(|(x, y)| Point3::new(x * radius, y * radius, 0.0))
            .collect(),
        weights: vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
        rational: true,
        closed: true,
        periodic: true,
    })
}

fn curve_length(curve: &Curve) -> f64 {
    arc_length(&to_nurbs(curve).unwrap(), 1e-12).unwrap()
}

fn nurbs_of(curve: &Curve) -> NurbsCurve {
    to_nurbs(curve).unwrap()
}

/* ───────────────────────────── split ───────────────────────────── */

#[test]
fn split_line_preserves_length_and_endpoints() {
    let curve = line(Point3::ORIGIN, Point3::new(4.0, 0.0, 0.0));
    let (left, right) = split_curve(&curve, 0.25).unwrap();
    assert!((curve_length(&left) - 1.0).abs() < 1e-12);
    assert!((curve_length(&right) - 3.0).abs() < 1e-12);
    let total = curve_length(&left) + curve_length(&right);
    assert!((total - 4.0).abs() < 1e-12, "total = {total}");
    assert!(matches!(left, Curve::Line(_)) && matches!(right, Curve::Line(_)));
    assert_ne!(curve_evaluate(&left, 1.0).unwrap(), Point3::ORIGIN);
    assert!(curve_evaluate(&left, 1.0)
        .unwrap()
        .approx_eq(Point3::new(1.0, 0.0, 0.0), 1e-15));
    assert!(curve_evaluate(&right, 0.0)
        .unwrap()
        .approx_eq(Point3::new(1.0, 0.0, 0.0), 1e-15));
}

#[test]
fn split_arc_preserves_length_and_split_point() {
    let curve = arc(Point3::ORIGIN, 2.0, 0.0, PI);
    let (left, right) = split_curve(&curve, FRAC_PI_2).unwrap();
    let expected = 2.0 * PI;
    let total = curve_length(&left) + curve_length(&right);
    assert!((total - expected).abs() < 1e-11, "total = {total}");
    assert!(curve_evaluate(&left, FRAC_PI_2)
        .unwrap()
        .approx_eq(Point3::new(0.0, 2.0, 0.0), 1e-12));
    assert!(curve_evaluate(&right, FRAC_PI_2)
        .unwrap()
        .approx_eq(Point3::new(0.0, 2.0, 0.0), 1e-12));
    assert!(matches!(left, Curve::Arc(_)) && matches!(right, Curve::Arc(_)));
}

#[test]
fn split_closed_nurbs_circle_preserves_length() {
    let curve = rational_circle(1.0);
    let (left, right) = split_curve(&curve, 1.5).unwrap();
    let total = curve_length(&left) + curve_length(&right);
    assert!((total - 2.0 * PI).abs() < 1e-10, "total = {total}");
    for piece in [&left, &right] {
        assert!(matches!(piece, Curve::Nurbs(_)));
        let domain = curve_domain(piece).unwrap();
        for value in [domain[0], domain[1]] {
            let point = curve_evaluate(piece, value).unwrap();
            assert!((point.to_vec3().length() - 1.0).abs() < 1e-10);
        }
    }
    assert!((curve_domain(&left).unwrap()[1] - 1.5).abs() < 1e-12);
    assert!((curve_domain(&right).unwrap()[0] - 1.5).abs() < 1e-12);
}

#[test]
fn split_polyline_keeps_vertex_and_lengths() {
    let curve = polyline(vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
    ]);
    let (left, right) = split_curve(&curve, 0.25).unwrap();
    assert!((curve_length(&left) - 0.5).abs() < 1e-12);
    assert!((curve_length(&right) - 1.5).abs() < 1e-12);
    match (&left, &right) {
        (Curve::Polyline(a), Curve::Polyline(b)) => {
            assert_eq!(a.points.len(), 2);
            assert_eq!(b.points.len(), 3);
        }
        other => panic!("期望折线片段，实际 {other:?}"),
    }
}

#[test]
fn split_rejects_endpoint_and_out_of_domain() {
    let curve = line(Point3::ORIGIN, Point3::new(2.0, 0.0, 0.0));
    for parameter in [0.0, 1.0, -0.1, 1.1, f64::NAN] {
        assert!(
            split_curve(&curve, parameter).is_err(),
            "参数 {parameter} 应报错"
        );
    }
    let circular = arc(Point3::ORIGIN, 1.0, 0.0, PI);
    assert!(split_curve(&circular, 0.0).is_err());
    assert!(split_curve(&circular, PI).is_err());
}

/* ───────────────────────────── trim ───────────────────────────── */

#[test]
fn trim_keep_line_length_and_endpoints() {
    let curve = line(Point3::ORIGIN, Point3::new(4.0, 0.0, 0.0));
    let pieces = trim_curve(&curve, 0.25, 0.75, TrimMode::Keep).unwrap();
    assert_eq!(pieces.len(), 1);
    assert!((curve_length(&pieces[0]) - 2.0).abs() < 1e-12);
    assert!(curve_evaluate(&pieces[0], 0.0)
        .unwrap()
        .approx_eq(Point3::new(1.0, 0.0, 0.0), 1e-12));
    assert!(curve_evaluate(&pieces[0], 1.0)
        .unwrap()
        .approx_eq(Point3::new(3.0, 0.0, 0.0), 1e-12));
}

#[test]
fn trim_keep_arc_length() {
    let curve = arc(Point3::ORIGIN, 2.0, 0.0, PI);
    let pieces = trim_curve(&curve, FRAC_PI_4, 3.0 * FRAC_PI_4, TrimMode::Keep).unwrap();
    assert_eq!(pieces.len(), 1);
    let expected = 2.0 * (FRAC_PI_2);
    assert!((curve_length(&pieces[0]) - expected).abs() < 1e-10);
    assert!(matches!(pieces[0], Curve::Arc(_)));
}

#[test]
fn trim_keep_polyline_length() {
    let curve = polyline(vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
    ]);
    let pieces = trim_curve(&curve, 0.25, 0.75, TrimMode::Keep).unwrap();
    assert_eq!(pieces.len(), 1);
    assert!((curve_length(&pieces[0]) - 1.0).abs() < 1e-12);
}

#[test]
fn trim_remove_interior_returns_two_pieces() {
    let curve = line(Point3::ORIGIN, Point3::new(4.0, 0.0, 0.0));
    let pieces = trim_curve(&curve, 0.25, 0.5, TrimMode::Remove).unwrap();
    assert_eq!(pieces.len(), 2);
    let lengths: Vec<f64> = pieces.iter().map(curve_length).collect();
    assert!((lengths[0] - 1.0).abs() < 1e-12, "{lengths:?}");
    assert!((lengths[1] - 2.0).abs() < 1e-12, "{lengths:?}");
    let kept = lengths.iter().sum::<f64>();
    assert!((kept - 3.0).abs() < 1e-12);
}

#[test]
fn trim_remove_whole_returns_empty() {
    let curve = line(Point3::ORIGIN, Point3::new(4.0, 0.0, 0.0));
    let pieces = trim_curve(&curve, 0.0, 1.0, TrimMode::Remove).unwrap();
    assert!(pieces.is_empty(), "pieces = {pieces:?}");
}

#[test]
fn trim_wrap_on_closed_curve() {
    let curve = rational_circle(1.0);
    let nurbs = nurbs_of(&curve);
    let expected = arc_length_between(&nurbs, 3.5, 4.0, 1e-12).unwrap()
        + arc_length_between(&nurbs, 0.0, 0.5, 1e-12).unwrap();
    let pieces = trim_curve(&curve, 3.5, 0.5, TrimMode::Keep).unwrap();
    assert_eq!(pieces.len(), 2, "跨周期应返回两段");
    let total: f64 = pieces.iter().map(curve_length).sum();
    assert!(
        (total - expected).abs() < 1e-10,
        "total = {total}, expected = {expected}"
    );

    let removed = trim_curve(&curve, 3.5, 0.5, TrimMode::Remove).unwrap();
    assert_eq!(removed.len(), 1);
    let kept = curve_length(&removed[0]);
    let expected_kept = arc_length_between(&nurbs, 0.5, 3.5, 1e-12).unwrap();
    assert!((kept - expected_kept).abs() < 1e-10);
}

#[test]
fn trim_rejects_out_of_domain_and_zero_interval() {
    let curve = line(Point3::ORIGIN, Point3::new(2.0, 0.0, 0.0));
    assert!(trim_curve(&curve, -0.1, 0.5, TrimMode::Keep).is_err());
    assert!(trim_curve(&curve, 0.5, 1.2, TrimMode::Keep).is_err());
    assert!(trim_curve(&curve, 0.5, 0.5, TrimMode::Keep).is_err());
    assert!(trim_curve(&curve, 0.8, 0.2, TrimMode::Keep).is_err());
}

/* ───────────────────────────── join ───────────────────────────── */

#[test]
fn join_two_lines_g0() {
    let first = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let second = line(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 1.0, 0.0));
    let joined = join_curves(&first, &second, 1e-9).unwrap();
    let domain = curve_domain(&joined).unwrap();
    assert!((domain[0] - 0.0).abs() < 1e-12);
    assert!((domain[1] - 2.0).abs() < 1e-12, "domain = {domain:?}");
    assert!(curve_evaluate(&joined, 0.0)
        .unwrap()
        .approx_eq(Point3::ORIGIN, 1e-12));
    assert!(curve_evaluate(&joined, 2.0)
        .unwrap()
        .approx_eq(Point3::new(2.0, 1.0, 0.0), 1e-12));
    assert!(curve_evaluate(&joined, 0.5)
        .unwrap()
        .approx_eq(Point3::new(0.5, 0.0, 0.0), 1e-12));
    assert!(curve_evaluate(&joined, 1.5)
        .unwrap()
        .approx_eq(Point3::new(1.5, 0.5, 0.0), 1e-12));
    let total = curve_length(&joined);
    assert!(
        (total - (1.0 + 2.0_f64.sqrt())).abs() < 1e-12,
        "total = {total}"
    );
    // G0 端点误差 < 1e-9。
    let joint = curve_evaluate(&joined, 1.0).unwrap();
    assert!(joint.approx_eq(Point3::new(1.0, 0.0, 0.0), 1e-9));
}

#[test]
fn join_rejects_gap_and_periodic() {
    let first = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let gap = line(Point3::new(1.1, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
    match join_curves(&first, &gap, 1e-6) {
        Err(OpsError { code, .. }) => assert_eq!(code, "join.gap"),
        other => panic!("期望 join.gap，实际 {other:?}"),
    }
    // 圆弧起点在 (2,0)，与直线端点 (1,0) 有 1 单位间隙：R1 起 join 先查
    // 端点相接（G0），不再有“次数相同”这一前置门槛。
    let circular = arc(Point3::new(1.0, 0.0, 0.0), 1.0, 0.0, PI);
    match join_curves(&first, &circular, 1e-6) {
        Err(OpsError { code, .. }) => assert_eq!(code, "join.gap"),
        other => panic!("期望 join.gap，实际 {other:?}"),
    }
    let circle = rational_circle(1.0);
    let second_line = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    match join_curves(&circle, &second_line, 1e-6) {
        Err(OpsError { code, .. }) => assert_eq!(code, "join.periodic"),
        other => panic!("期望 join.periodic，实际 {other:?}"),
    }
}

/* ───────────────────────────── extend ───────────────────────────── */

#[test]
fn extend_end_by_tangent() {
    let curve = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let extended = extend_curve(&curve, 0.5, CurveEnd::End, ExtendMode::Tangent).unwrap();
    let nurbs = nurbs_of(&extended);
    let domain = curve_domain(&extended).unwrap();
    assert!((domain[0] - 0.0).abs() < 1e-12);
    assert!((domain[1] - 2.0).abs() < 1e-12, "domain = {domain:?}");
    assert!(curve_evaluate(&extended, domain[0])
        .unwrap()
        .approx_eq(Point3::ORIGIN, 1e-12));
    let end = curve_evaluate(&extended, domain[1]).unwrap();
    assert!(
        end.approx_eq(Point3::new(1.5, 0.0, 0.0), 1e-12),
        "end = {end:?}"
    );
    let length = curve_length(&extended);
    assert!((length - 1.5).abs() < 1e-12, "length = {length}");
    // 接点 G1：两侧单位切向一致。
    let before = derivatives(&nurbs, 1.0 - 1e-4, 1).unwrap()[1]
        .normalized()
        .unwrap();
    let after = derivatives(&nurbs, 1.0 + 1e-4, 1).unwrap()[1]
        .normalized()
        .unwrap();
    assert!(
        before.dot(after) > 1.0 - 1e-9,
        "tangent discontinuity: {before:?} vs {after:?}"
    );
}

#[test]
fn extend_start_by_tangent() {
    let curve = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let extended = extend_curve(&curve, 0.5, CurveEnd::Start, ExtendMode::Tangent).unwrap();
    let domain = curve_domain(&extended).unwrap();
    assert!((domain[0] + 1.0).abs() < 1e-12, "domain = {domain:?}");
    assert!((domain[1] - 1.0).abs() < 1e-12);
    let start = curve_evaluate(&extended, domain[0]).unwrap();
    assert!(
        start.approx_eq(Point3::new(-0.5, 0.0, 0.0), 1e-12),
        "start = {start:?}"
    );
    assert!((curve_length(&extended) - 1.5).abs() < 1e-12);
    let nurbs = nurbs_of(&extended);
    let before = derivatives(&nurbs, -1e-4, 1).unwrap()[1]
        .normalized()
        .unwrap();
    let after = derivatives(&nurbs, 1e-4, 1).unwrap()[1]
        .normalized()
        .unwrap();
    assert!(before.dot(after) > 1.0 - 1e-9);
}

#[test]
fn extend_end_by_curvature_on_arc() {
    // 270° 圆弧（clamped 有理二次 NURBS）端点在 (0,-1)，切向 (1,0)，曲率 1。
    let curve = arc(Point3::ORIGIN, 1.0, 0.0, 3.0 * FRAC_PI_2);
    let extended = extend_curve(&curve, 0.2, CurveEnd::End, ExtendMode::Curvature).unwrap();
    let domain = curve_domain(&extended).unwrap();
    let end = curve_evaluate(&extended, domain[1]).unwrap();
    // 端点应落在密切圆上：角度 3π/2 + 0.2。
    let angle = 3.0 * FRAC_PI_2 + 0.2;
    let expected = Point3::new(angle.cos(), angle.sin(), 0.0);
    let error = end.distance_to(expected);
    println!("curvature extend end={end:?} expected={expected:?} error={error:.3e}");
    assert!(error < 1e-3, "endpoint error = {error}");
    assert!(
        (end.to_vec3().length() - 1.0).abs() < 1e-3,
        "radius = {}",
        end.to_vec3().length()
    );
    // 接点 G1：新段首个控制点沿端点切向。
    let nurbs = nurbs_of(&extended);
    let before = derivatives(&nurbs, 4.71238898038469 - 1e-4, 1).unwrap()[1]
        .normalized()
        .unwrap();
    let after = derivatives(&nurbs, 4.71238898038469 + 1e-4, 1).unwrap()[1]
        .normalized()
        .unwrap();
    println!("curvature tangent dot = {}", before.dot(after));
    assert!(before.dot(after) > 1.0 - 1e-6);
}

#[test]
fn extend_curvature_on_straight_line_falls_back_to_tangent() {
    let curve = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let extended = extend_curve(&curve, 0.5, CurveEnd::End, ExtendMode::Curvature).unwrap();
    let domain = curve_domain(&extended).unwrap();
    let end = curve_evaluate(&extended, domain[1]).unwrap();
    assert!(
        end.approx_eq(Point3::new(1.5, 0.0, 0.0), 1e-12),
        "end = {end:?}"
    );
}

#[test]
fn extend_rejects_bad_length_and_periodic_curve() {
    let curve = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    for length in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(extend_curve(&curve, length, CurveEnd::End, ExtendMode::Tangent).is_err());
    }
    let circle = rational_circle(1.0);
    match extend_curve(&circle, 0.1, CurveEnd::End, ExtendMode::Tangent) {
        Err(OpsError { code, .. }) => assert_eq!(code, "extend.curve"),
        other => panic!("期望 extend.curve，实际 {other:?}"),
    }
}

/* ───────────────────────────── reverse / 查询 ───────────────────────────── */

#[test]
fn reverse_twice_round_trips_and_swaps_directed_endpoints() {
    let curve = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let reversed = reverse_curve(&curve).unwrap();
    assert!(reversed.reversed());
    assert!(reversed
        .directed_start()
        .unwrap()
        .approx_eq(Point3::new(1.0, 0.0, 0.0), 1e-15));
    assert!(reversed
        .directed_end()
        .unwrap()
        .approx_eq(Point3::ORIGIN, 1e-15));
    let round_trip = reverse_curve(&reversed).unwrap();
    assert_eq!(round_trip, curve);
}

#[test]
fn domain_periodic_closed_and_evaluation_queries() {
    let circle = rational_circle(2.0);
    assert_eq!(curve_domain(&circle).unwrap(), [0.0, 4.0]);
    assert!(curve_is_periodic(&circle));
    assert!(curve_is_closed(&circle, 1e-9).unwrap());
    let start = curve_evaluate(&circle, 0.0).unwrap();
    assert!(start.approx_eq(Point3::new(2.0, 0.0, 0.0), 1e-12));

    let plain = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    assert!(!curve_is_periodic(&plain));
    assert!(!curve_is_closed(&plain, 1e-9).unwrap());
    assert_eq!(
        curve_domain(&arc(Point3::ORIGIN, 1.0, 0.5, 1.5)).unwrap(),
        [0.5, 1.5]
    );

    let bad = Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    });
    assert!(curve_domain(&bad).is_err());
    assert_eq!(safe_domain(&bad), None);
    assert_eq!(safe_domain(&plain), Some([0.0, 1.0]));
    assert_eq!(safe_domain(&circle), Some([0.0, 4.0]));
}

#[test]
fn curve_tangent_matches_analytic_derivatives() {
    let seg = line(Point3::new(1.0, 2.0, 3.0), Point3::new(4.0, 6.0, 3.0));
    let tan = curve_tangent(&seg, 0.5).expect("直线切向");
    assert!(tan.distance_to(Vec3::new(3.0, 4.0, 0.0)) < 1e-12);

    let quarter = arc(Point3::ORIGIN, 2.0, 0.0, FRAC_PI_2);
    let tan_start = curve_tangent(&quarter, 0.0).expect("圆弧起点切向");
    let tan_mid = curve_tangent(&quarter, FRAC_PI_4).expect("圆弧中点切向");
    assert!(tan_start.distance_to(Vec3::new(0.0, 2.0, 0.0)) < 1e-12);
    assert!(
        tan_mid.distance_to(Vec3::new(
            -2.0 * FRAC_PI_4.sin(),
            2.0 * FRAC_PI_4.cos(),
            0.0
        )) < 1e-12
    );

    assert!(curve_tangent(&seg, f64::NAN).is_err());
}

#[test]
fn extend_curve_reports_tangent_curvature_and_invalid_nurbs_errors() {
    // 1) extend.tangent：二次 Bezier 前两个控制点重合导致起点切向为零。
    let zero_tangent = Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        control_points: vec![Point3::ORIGIN, Point3::ORIGIN, Point3::new(2.0, 0.0, 0.0)],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    });
    let err = extend_curve(&zero_tangent, 1.0, CurveEnd::Start, ExtendMode::Tangent).unwrap_err();
    assert_eq!(err.code, "extend.tangent");

    // 2) extend.curvature：极小首切向使 speed_squared^2 下溢为 0，曲率向量归一化失败。
    let underflow_curvature = Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        control_points: vec![
            Point3::ORIGIN,
            Point3::new(1e-90, 0.0, 0.0),
            Point3::new(0.0, 1e-10, 0.0),
        ],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    });
    let err = extend_curve(
        &underflow_curvature,
        1.0,
        CurveEnd::Start,
        ExtendMode::Curvature,
    )
    .unwrap_err();
    assert_eq!(err.code, "extend.curvature");

    // 3) degree == 0 与非正权重在 to_nurbs/curve_domain 阶段先被拦截（curve.degree / curve.weights）。
    let deg0 = Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 0,
        knots: vec![0.0, 1.0],
        control_points: vec![Point3::ORIGIN],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    });
    assert_eq!(
        extend_curve(&deg0, 1.0, CurveEnd::End, ExtendMode::Tangent)
            .unwrap_err()
            .code,
        "curve.degree"
    );

    let bad_weight = Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)],
        weights: vec![1.0, 0.0],
        rational: true,
        closed: false,
        periodic: false,
    });
    assert_eq!(
        extend_curve(&bad_weight, 1.0, CurveEnd::End, ExtendMode::Tangent)
            .unwrap_err()
            .code,
        "curve.weights"
    );
}
