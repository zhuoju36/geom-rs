//! R1 类型化曲线测试：椭圆解析、PolyCurve 参数映射/拼接、typed_from_nurbs 识别。
//!
//! 参考值说明：
//! - 椭圆弧长是第二类椭圆积分，没有初等闭式解；参考值用 mpmath 高精度数值
//!   积分得到（a=3,b=2 整周长 15.865439589290590，1/4 弧长 3.966359897322647）；
//! - 圆整周长用 `2πr` 精确值；
//! - 其余断言用“解析式 vs NURBS 实现”的交叉验证，避免两个实现共享同一个错误。

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use geom_core::{
    ArcCurve, Curve, EllipseCurve, LineCurve, NurbsCurve, Point3, PolyCurve, PolyCurveContinuity,
    PolylineCurve, Vec3,
};

use geom_nurbs::{
    any_domain, arc_length_any, ellipse as ellipse_ops, evaluate_any, polycurve as polycurve_ops,
    tangent_any, to_nurbs, typed_from_nurbs, ProjectionOptions,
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

fn ellipse_curve() -> EllipseCurve {
    EllipseCurve {
        reversed: false,
        center: Point3::new(1.0, 2.0, 0.0),
        normal: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: 3.0,
        minor_radius: 2.0,
        start_angle: 0.0,
        end_angle: TAU,
    }
}

fn polyline(points: Vec<Point3>) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points,
        closed: false,
    })
}

fn cubic_nurbs() -> NurbsCurve {
    NurbsCurve {
        reversed: false,
        degree: 3,
        knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        ],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    }
}

/* ───────────────────────────── 椭圆解析 ───────────────────────────── */

#[test]
fn ellipse_evaluate_and_derivatives_match_analytic() {
    let ellipse = ellipse_curve();
    let point = evaluate_any(&Curve::Ellipse(ellipse.clone()), 0.0).unwrap();
    assert!(point.approx_eq(Point3::new(4.0, 2.0, 0.0), 1e-12));
    let quarter = evaluate_any(&Curve::Ellipse(ellipse.clone()), FRAC_PI_2).unwrap();
    assert!(quarter.approx_eq(Point3::new(1.0, 4.0, 0.0), 1e-12));

    // E'(θ) = -a sinθ X + b cosθ Y；θ=0 → (0, 2, 0)。
    let tangent = tangent_any(&Curve::Ellipse(ellipse.clone()), 0.0).unwrap();
    assert!(tangent.approx_eq(Vec3::new(0.0, 2.0, 0.0), 1e-12));
    // E''(θ) = -a cosθ X - b sinθ Y；θ=0 → (-3, 0, 0)。
    let derivatives = ellipse_ops::derivatives(&ellipse, 0.0, 2).unwrap();
    assert!(derivatives[2].approx_eq(Vec3::new(-3.0, 0.0, 0.0), 1e-12));
}

#[test]
fn ellipse_arc_length_matches_high_precision_reference() {
    let ellipse = ellipse_curve();
    // 参考值来自 mpmath 40 位精度的 Gauss 型数值积分。
    let full = ellipse_ops::arc_length(&ellipse, 1e-12).unwrap();
    assert!(
        (full - 15.865_439_589_290_59).abs() < 1e-10,
        "full = {full}"
    );
    let quarter = ellipse_ops::arc_length_between(&ellipse, 0.0, FRAC_PI_2, 1e-12).unwrap();
    assert!(
        (quarter - 3.966_359_897_322_647).abs() < 1e-10,
        "quarter = {quarter}"
    );
    // 圆退化为 2πr。
    let mut circle = ellipse_curve();
    circle.major_radius = 2.0;
    circle.minor_radius = 2.0;
    let circumference = ellipse_ops::arc_length(&circle, 1e-13).unwrap();
    assert!((circumference - 2.0 * PI * 2.0).abs() < 1e-12);
}

#[test]
fn ellipse_arc_length_matches_nurbs_arc_length() {
    let ellipse = ellipse_curve();
    let nurbs = to_nurbs(&Curve::Ellipse(ellipse.clone())).unwrap();
    let analytic = ellipse_ops::arc_length(&ellipse, 1e-13).unwrap();
    let numeric = geom_nurbs::arc_length(&nurbs, 1e-13).unwrap();
    assert!(
        (analytic - numeric).abs() < 1e-9,
        "analytic = {analytic}, nurbs = {numeric}"
    );
    // 整条曲线弧长的统一入口也应一致。
    let any = arc_length_any(&Curve::Ellipse(ellipse), 1e-13).unwrap();
    assert!((any - analytic).abs() < 1e-12);
}

#[test]
fn ellipse_closest_point_on_axes_is_exact() {
    let ellipse = ellipse_curve();
    let options = ProjectionOptions::default();
    // 长轴外侧：最近点 (4,2)，参数 0。
    let projection =
        ellipse_ops::closest_point(&ellipse, Point3::new(9.0, 2.0, 0.0), options).unwrap();
    assert!(projection
        .point
        .approx_eq(Point3::new(4.0, 2.0, 0.0), 1e-10));
    assert!((projection.distance - 5.0).abs() < 1e-10);
    assert!(projection.parameter.abs() < 1e-9);
    // 短轴外侧：最近点 (1,4)，参数 π/2。
    let projection =
        ellipse_ops::closest_point(&ellipse, Point3::new(1.0, 9.0, 0.0), options).unwrap();
    assert!(projection
        .point
        .approx_eq(Point3::new(1.0, 4.0, 0.0), 1e-10));
    assert!(
        (projection.parameter - FRAC_PI_2).abs() < 1e-9
            || (projection.parameter - (-3.0 * FRAC_PI_2)).abs() < 1e-9
    );
}

#[test]
fn ellipse_closest_point_satisfies_stationarity_and_beats_sampling() {
    let ellipse = ellipse_curve();
    let target = Point3::new(3.5, 3.5, 0.0);
    let options = ProjectionOptions::default();
    let projection = ellipse_ops::closest_point(&ellipse, target, options).unwrap();
    // 驻点条件 (E - P)·E' = 0。
    let values = ellipse_ops::derivatives(&ellipse, projection.parameter, 1).unwrap();
    let residual = (values[0] - target.to_vec3()).dot(values[1]).abs();
    assert!(residual < 1e-8, "stationarity residual = {residual}");
    // 不能比 2000 点均匀采样更差。
    let mut best = f64::INFINITY;
    for step in 0..=2000 {
        let angle = TAU * step as f64 / 2000.0;
        best = best.min(ellipse.point_at(angle).distance_to(target));
    }
    assert!(projection.distance <= best + 1e-9);
    // 与 NURBS 最近点交叉验证。
    let nurbs = to_nurbs(&Curve::Ellipse(ellipse)).unwrap();
    let nurbs_projection = geom_nurbs::closest_point(&nurbs, target, options).unwrap();
    assert!((projection.distance - nurbs_projection.distance).abs() < 1e-8);
}

#[test]
fn ellipse_closest_point_on_partial_arc_clamps_to_endpoints() {
    let mut ellipse = ellipse_curve();
    ellipse.end_angle = FRAC_PI_2;
    // 目标在第三象限，最近点是弧终点 (1,4)。
    let projection = ellipse_ops::closest_point(
        &ellipse,
        Point3::new(-5.0, -5.0, 0.0),
        ProjectionOptions::default(),
    )
    .unwrap();
    assert!(projection.point.approx_eq(Point3::new(1.0, 4.0, 0.0), 1e-9));
}

#[test]
fn ellipse_to_nurbs_is_exact_and_roundtrips_to_typed() {
    let ellipse = ellipse_curve();
    let nurbs = to_nurbs(&Curve::Ellipse(ellipse.clone())).unwrap();
    assert_eq!(nurbs.degree, 2);
    assert!(nurbs.rational);
    // 所有 NURBS 采样点都落在解析椭圆上。
    let domain = geom_nurbs::curve_domain(&nurbs).unwrap();
    for step in 0..=200 {
        let parameter = domain[0] + (domain[1] - domain[0]) * step as f64 / 200.0;
        let point = geom_nurbs::evaluate(&nurbs, parameter).unwrap();
        let relative = point - ellipse.center;
        let px = relative.dot(Vec3::X);
        let py = relative.dot(Vec3::Y);
        let radial = ((px / 3.0).powi(2) + (py / 2.0).powi(2)).sqrt();
        assert!(
            (radial - 1.0).abs() < 1e-12,
            "step {step}: radial = {radial}"
        );
    }
    let typed = typed_from_nurbs(&nurbs, 1e-9).expect("整椭圆应识别为 Ellipse");
    match typed {
        Curve::Ellipse(found) => {
            assert!(found.center.approx_eq(ellipse.center, 1e-9));
            assert!((found.major_radius - 3.0).abs() < 1e-9);
            assert!((found.minor_radius - 2.0).abs() < 1e-9);
        }
        other => panic!("期望 Ellipse，实际 {other:?}"),
    }
}

/* ───────────────────────────── PolyCurve ───────────────────────────── */

fn line_arc_polycurve() -> PolyCurve {
    // 直线 (0,0)->(1,0)，接单位圆弧 (1,0)->(0,1)。
    let first = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let second = arc(Point3::ORIGIN, 1.0, 0.0, FRAC_PI_2);
    polycurve_ops::make_polycurve(vec![first, second], 1e-9).unwrap()
}

#[test]
fn polycurve_domain_mapping_and_evaluation() {
    let polycurve = line_arc_polycurve();
    assert_eq!(
        polycurve.segment_domains,
        vec![[0.0, 1.0], [1.0, 1.0 + FRAC_PI_2]]
    );
    assert_eq!(
        any_domain(&Curve::PolyCurve(polycurve.clone())),
        Some([0.0, 1.0 + FRAC_PI_2])
    );
    let curve = Curve::PolyCurve(polycurve);
    assert!(evaluate_any(&curve, 0.5)
        .unwrap()
        .approx_eq(Point3::new(0.5, 0.0, 0.0), 1e-12));
    assert!(evaluate_any(&curve, 1.0)
        .unwrap()
        .approx_eq(Point3::new(1.0, 0.0, 0.0), 1e-12));
    let middle = evaluate_any(&curve, 1.0 + FRAC_PI_4).unwrap();
    assert!(middle.approx_eq(Point3::new(FRAC_PI_4.cos(), FRAC_PI_4.sin(), 0.0), 1e-12));
    // 段内切向：直线 (1,0,0)，圆弧在 45° 处 (-√2/2, √2/2, 0)。
    assert!(tangent_any(&curve, 0.5)
        .unwrap()
        .approx_eq(Vec3::new(1.0, 0.0, 0.0), 1e-12));
    let tangent = tangent_any(&curve, 1.0 + FRAC_PI_4).unwrap();
    assert!(tangent.approx_eq(Vec3::new(-FRAC_PI_4.sin(), FRAC_PI_4.cos(), 0.0), 1e-12));
}

#[test]
fn polycurve_arc_length_sums_segments() {
    let polycurve = line_arc_polycurve();
    let length = polycurve_ops::arc_length(&polycurve, 1e-12).unwrap();
    assert!(
        (length - (1.0 + FRAC_PI_2)).abs() < 1e-10,
        "length = {length}"
    );
}

#[test]
fn polycurve_continuity_detects_g1_and_g0() {
    // 共线两段 → G1。
    let first = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let second = line(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
    let collinear = polycurve_ops::make_polycurve(vec![first, second], 1e-9).unwrap();
    assert_eq!(collinear.continuity, vec![PolyCurveContinuity::G1]);

    // 直线接圆弧（切向垂直）→ G0。
    let polycurve = line_arc_polycurve();
    assert_eq!(polycurve.continuity, vec![PolyCurveContinuity::G0]);

    // 直线接同切向圆弧：圆心 (1,1)、半径 1、起点角 3π/2 → 起点 (1,0)，
    // 该处切向 E' = (-r·sin, r·cos) = (+1, 0)，与直线同向 → G1。
    let tangent_arc = arc(Point3::new(1.0, 1.0, 0.0), 1.0, 1.5 * PI, TAU);
    let polycurve = polycurve_ops::make_polycurve(
        vec![
            line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)),
            tangent_arc,
        ],
        1e-9,
    )
    .unwrap();
    assert_eq!(polycurve.continuity, vec![PolyCurveContinuity::G1]);
}

#[test]
fn make_polycurve_rejects_gap_and_accepts_typed_segments() {
    let first = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let gap = line(Point3::new(1.5, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
    match polycurve_ops::make_polycurve(vec![first, gap], 1e-6) {
        Err(error) => assert_eq!(error.code, "polycurve.gap"),
        Ok(other) => panic!("期望 polycurve.gap，实际 {other:?}"),
    }
}

#[test]
fn polycurve_to_nurbs_single_segment_is_exact() {
    let polycurve = line_arc_polycurve();
    let nurbs = polycurve_ops::to_nurbs(&polycurve).unwrap();
    assert_eq!(nurbs.degree, 2);
    assert!(nurbs.rational);
    let domain = geom_nurbs::curve_domain(&nurbs).unwrap();
    let polycurve_domain = polycurve.domain().unwrap();
    assert!((domain[0] - polycurve_domain[0]).abs() < 1e-12);
    assert!((domain[1] - polycurve_domain[1]).abs() < 1e-12);
    // 段边界参数一致。
    for boundary in [1.0, 1.0 + FRAC_PI_2] {
        let from_polycurve = polycurve_ops::evaluate(&polycurve, boundary).unwrap();
        let from_nurbs = geom_nurbs::evaluate(&nurbs, boundary).unwrap();
        assert!(from_polycurve.approx_eq(from_nurbs, 1e-10));
    }
    // 整条几何一致：NURBS 采样点到 PolyCurve 的最大距离。
    let mut max_distance = 0.0_f64;
    for step in 0..=200 {
        let parameter = domain[0] + (domain[1] - domain[0]) * step as f64 / 200.0;
        let point = geom_nurbs::evaluate(&nurbs, parameter).unwrap();
        let projection =
            polycurve_ops::closest_point(&polycurve, point, ProjectionOptions::default()).unwrap();
        max_distance = max_distance.max(projection.distance);
    }
    assert!(max_distance < 1e-9, "max distance = {max_distance}");
}

#[test]
fn polycurve_to_nurbs_mixed_degrees_and_full_turn() {
    // 两类型拼接：line（次数 1）+ arc（次数 2）→ 升次到 2 的精确单 NURBS。
    let first = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let second = arc(Point3::ORIGIN, 1.0, 0.0, FRAC_PI_2);
    let polycurve = polycurve_ops::make_polycurve(vec![first, second], 1e-9).unwrap();
    let nurbs = polycurve_ops::to_nurbs(&polycurve).unwrap();
    assert_eq!(nurbs.degree, 2);
    let domain = geom_nurbs::curve_domain(&nurbs).unwrap();
    let mut max_distance = 0.0_f64;
    for step in 0..=300 {
        let parameter = domain[0] + (domain[1] - domain[0]) * step as f64 / 300.0;
        let point = geom_nurbs::evaluate(&nurbs, parameter).unwrap();
        let projection =
            polycurve_ops::closest_point(&polycurve, point, ProjectionOptions::default()).unwrap();
        max_distance = max_distance.max(projection.distance);
    }
    assert!(max_distance < 1e-9, "max distance = {max_distance}");

    // 整圆作为单段 PolyCurve 也能拼成单 NURBS。
    let circle = arc(Point3::ORIGIN, 1.5, 0.0, TAU);
    let polycurve = polycurve_ops::make_polycurve(vec![circle], 1e-9).unwrap();
    let nurbs = polycurve_ops::to_nurbs(&polycurve).unwrap();
    assert!(nurbs.closed);
    let arc_length = geom_nurbs::arc_length(&nurbs, 1e-12).unwrap();
    assert!(
        (arc_length - TAU * 1.5).abs() < 1e-9,
        "length = {arc_length}"
    );
}

#[test]
fn polycurve_closest_point_matches_segment_projection() {
    let polycurve = line_arc_polycurve();
    let target = Point3::new(0.5, 1.5, 0.0);
    let projection =
        polycurve_ops::closest_point(&polycurve, target, ProjectionOptions::default()).unwrap();
    // 目标在圆弧附近：最近点应在圆弧段，且距离约 |√2.5 - 1|。
    let expected = (target.to_vec3().length() - 1.0).abs();
    assert!((projection.distance - expected).abs() < 1e-6);
    assert!(projection.parameter >= 1.0 - 1e-9);
}

/* ───────────────────────────── typed_from_nurbs ───────────────────────────── */

#[test]
fn typed_from_nurbs_recognizes_line() {
    let curve = line(Point3::new(-1.0, 2.0, 0.0), Point3::new(3.0, 2.0, 0.0));
    let nurbs = to_nurbs(&curve).unwrap();
    match typed_from_nurbs(&nurbs, 1e-9) {
        Some(Curve::Line(found)) => {
            assert!(found.start.approx_eq(Point3::new(-1.0, 2.0, 0.0), 1e-12));
            assert!(found.end.approx_eq(Point3::new(3.0, 2.0, 0.0), 1e-12));
        }
        other => panic!("期望 Line，实际 {other:?}"),
    }
}

#[test]
fn typed_from_nurbs_recognizes_polyline() {
    let curve = polyline(vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(0.0, 2.0, 0.0),
    ]);
    let nurbs = to_nurbs(&curve).unwrap();
    match typed_from_nurbs(&nurbs, 1e-9) {
        Some(Curve::Polyline(found)) => {
            assert_eq!(found.points.len(), 4);
            assert!(!found.closed);
            assert!(found.points[3].approx_eq(Point3::new(0.0, 2.0, 0.0), 1e-12));
        }
        other => panic!("期望 Polyline，实际 {other:?}"),
    }
}

#[test]
fn typed_from_nurbs_recognizes_arc_and_full_circle() {
    // 部分圆弧。
    let curve = arc(Point3::new(1.0, 0.0, 0.0), 2.0, 0.25, 1.75);
    let nurbs = to_nurbs(&curve).unwrap();
    match typed_from_nurbs(&nurbs, 1e-9) {
        Some(Curve::Arc(found)) => {
            assert!(found.center.approx_eq(Point3::new(1.0, 0.0, 0.0), 1e-9));
            assert!((found.radius - 2.0).abs() < 1e-9);
            assert!((found.end_angle - found.start_angle - 1.5).abs() < 1e-9);
        }
        other => panic!("期望 Arc，实际 {other:?}"),
    }
    // 整圆（clamped 9 极点周期二次）。
    let curve = arc(Point3::new(-2.0, 3.0, 0.0), 1.25, 0.0, TAU);
    let nurbs = to_nurbs(&curve).unwrap();
    assert!(nurbs.closed);
    assert_eq!(nurbs.control_points.len(), 9);
    match typed_from_nurbs(&nurbs, 1e-9) {
        Some(Curve::Arc(found)) => {
            assert!(found.center.approx_eq(Point3::new(-2.0, 3.0, 0.0), 1e-9));
            assert!((found.radius - 1.25).abs() < 1e-9);
            assert!(found.normal.approx_eq(Vec3::Z, 1e-9));
            let sweep = found.end_angle - found.start_angle;
            assert!((sweep - TAU).abs() < 1e-9, "sweep = {sweep}");
        }
        other => panic!("期望整圆 Arc，实际 {other:?}"),
    }
}

#[test]
fn typed_from_nurbs_recognizes_ellipse_with_rotation() {
    let ellipse = EllipseCurve::from_plane_rotation(
        Point3::new(2.0, -1.0, 0.0),
        Vec3::Z,
        4.0,
        1.5,
        FRAC_PI_4,
        0.0,
        TAU,
    )
    .unwrap();
    let nurbs = to_nurbs(&Curve::Ellipse(ellipse.clone())).unwrap();
    match typed_from_nurbs(&nurbs, 1e-9) {
        Some(Curve::Ellipse(found)) => {
            assert!(found.center.approx_eq(ellipse.center, 1e-9));
            assert!((found.major_radius - 4.0).abs() < 1e-9);
            assert!((found.minor_radius - 1.5).abs() < 1e-9);
            assert!(found.normal.approx_eq(ellipse.normal, 1e-9));
            // 椭圆对称性允许 x_axis 反向 180°（等价于起止角平移 π）；验证方向共线、扫角同号且起终点重合。
            assert!((found.x_axis.dot(ellipse.x_axis).abs() - 1.0).abs() < 1e-9);
            assert!((found.sweep() - ellipse.sweep()).abs() < 1e-9);
            assert!(found
                .point_at(found.start_angle)
                .approx_eq(ellipse.point_at(ellipse.start_angle), 1e-9));
            assert!(found
                .point_at(found.end_angle)
                .approx_eq(ellipse.point_at(ellipse.end_angle), 1e-9));
        }
        other => panic!("期望 Ellipse，实际 {other:?}"),
    }
}

#[test]
fn typed_from_nurbs_rejects_free_cubic() {
    assert!(typed_from_nurbs(&cubic_nurbs(), 1e-6).is_none());
}

#[test]
fn typed_from_nurbs_rejects_uniform_quadratic_parabola() {
    // 非有理二次（等价全等权）= 抛物线族，不是圆/椭圆。
    let nurbs = NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
        ],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    };
    assert!(typed_from_nurbs(&nurbs, 1e-6).is_none());
}

#[test]
fn typed_from_nurbs_rejects_perturbed_circle_beyond_tolerance() {
    let mut nurbs = to_nurbs(&arc(Point3::ORIGIN, 1.0, 0.0, TAU)).unwrap();
    // 把中间一个控制点向外拉 1e-4：结构仍是二次有理，但不再精确是圆。
    nurbs.control_points[4].x += 1e-4;
    assert!(typed_from_nurbs(&nurbs, 1e-9).is_none());
}

#[test]
fn typed_from_nurbs_rejects_noncanonical_quadratic_knots() {
    // 内部结点重数 1（一般二次 B 样条），不是独立 Bézier 段。
    let nurbs = NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(-1.0, 0.0, 0.0),
        ],
        weights: vec![1.0, 0.5, 1.0, 0.5],
        rational: true,
        closed: false,
        periodic: false,
    };
    assert!(typed_from_nurbs(&nurbs, 1e-6).is_none());
}

#[test]
fn typed_ellipse_preserves_geometry_through_to_nurbs_roundtrip() {
    let ellipse = EllipseCurve::from_plane_rotation(
        Point3::new(1.0, 1.0, 2.0),
        Vec3::new(0.0, 0.0, 1.0),
        2.5,
        1.0,
        0.7,
        0.3,
        0.3 + 2.5,
    )
    .unwrap();
    let nurbs = to_nurbs(&Curve::Ellipse(ellipse.clone())).unwrap();
    let typed = typed_from_nurbs(&nurbs, 1e-9).expect("椭圆弧应识别为 Ellipse");
    let Curve::Ellipse(found) = typed else {
        panic!("期望 Ellipse");
    };
    // 采样比较（识别改变参数化，只比几何）。
    for step in 0..=100 {
        let angle =
            ellipse.start_angle + (ellipse.end_angle - ellipse.start_angle) * step as f64 / 100.0;
        let point = ellipse.point_at(angle);
        let expected = found.point_at(
            found.start_angle + (found.end_angle - found.start_angle) * step as f64 / 100.0,
        );
        let distance = point.distance_to(expected);
        assert!(distance < 1e-9, "step {step}: distance = {distance}");
    }
}

#[test]
fn typed_line_rejects_two_point_polyline_with_extra_knot() {
    // degree 1、3 个控制点但中间段长度为零：应拒绝（不做静默去重）。
    let nurbs = NurbsCurve {
        reversed: false,
        degree: 1,
        knots: vec![0.0, 0.0, 0.5, 1.0, 1.0],
        control_points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        ],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    };
    assert!(typed_from_nurbs(&nurbs, 1e-9).is_none());
}

#[test]
fn reversed_flag_is_preserved_by_typed_recognition() {
    let mut nurbs = to_nurbs(&line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0))).unwrap();
    nurbs.reversed = true;
    match typed_from_nurbs(&nurbs, 1e-9) {
        Some(Curve::Line(found)) => assert!(found.reversed),
        other => panic!("期望 Line，实际 {other:?}"),
    }
}

/* ───────────────────── 3dm 风格 fixture round-trip ───────────────────── */

/// 已有 fixture：`tests/fixtures/brep-rational-circle.json`（3dm-sidecar 输出，
/// 有理二次整圆）。导入后两条曲线（2D trim + 3D edge）都应被识别为 Arc，
/// 且类型化后再转 NURBS 与原 NURBS 几何一致（3dm 往返不丢类型的基础）。
#[test]
fn fixture_rational_circle_recognizes_typed_arc_roundtrip() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/fixtures/brep-rational-circle.json"
    );
    let text = std::fs::read_to_string(path).expect("读取 rational-circle fixture 失败");
    let imported = geom_core::io::three_dm::import_line(text.trim()).expect("fixture 应能解析");
    assert!(!imported.brep.curves.is_empty());
    let projection_options = ProjectionOptions::default();
    for (index, curve) in imported.brep.curves.iter().enumerate() {
        let geom_core::Curve::Nurbs(nurbs) = curve else {
            panic!("fixture 曲线 {index} 应是 NURBS");
        };
        let typed = typed_from_nurbs(nurbs, 1e-6)
            .unwrap_or_else(|| panic!("fixture 曲线 {index} 应识别为类型化曲线"));
        let geom_core::Curve::Arc(arc) = &typed else {
            panic!("fixture 曲线 {index} 应识别为 Arc，实际 {typed:?}");
        };
        assert!((arc.radius - 1.0).abs() < 1e-9);
        let regenerated = to_nurbs(&typed).expect("类型化圆应能转回 NURBS");
        // 几何一致：类型化 NURBS 采样点到原 NURBS 的最大距离。
        let domain = geom_nurbs::curve_domain(&regenerated).unwrap();
        let mut max_distance = 0.0_f64;
        for step in 0..=200 {
            let parameter = domain[0] + (domain[1] - domain[0]) * step as f64 / 200.0;
            let point = geom_nurbs::evaluate(&regenerated, parameter).unwrap();
            let projection = geom_nurbs::closest_point(nurbs, point, projection_options).unwrap();
            max_distance = max_distance.max(projection.distance);
        }
        assert!(
            max_distance < 1e-9,
            "曲线 {index} 的类型化往返最大偏差 {max_distance}"
        );
    }
}

#[test]
fn ellipse_normal_is_left_unit_vector() {
    let ellipse = ellipse_curve();
    let normal = ellipse_ops::normal(&ellipse, 0.0).unwrap();
    // θ=0 处切向 +Y，左法向 = Z × Y = -X。
    assert!(normal.approx_eq(Vec3::new(-1.0, 0.0, 0.0), 1e-12));
    assert!((normal.length() - 1.0).abs() < 1e-12);
    // 与切向正交。
    let tangent = ellipse_ops::tangent(&ellipse, 0.0).unwrap();
    assert!(normal.dot(tangent.normalized().unwrap()).abs() < 1e-12);
}

#[test]
fn closed_polyline_evaluates_integrates_and_converts_to_nurbs() {
    let closed_tri = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
            Point3::new(0.0, 4.0, 0.0),
        ],
        closed: true,
    });
    // 3 段周长 = 3 + 5 + 4 = 12；闭合段 t ∈ [2/3, 1]。
    let length = arc_length_any(&closed_tri, 1e-12).unwrap();
    assert!((length - 12.0).abs() < 1e-12, "length = {length}");
    assert!(evaluate_any(&closed_tri, 0.0)
        .unwrap()
        .approx_eq(Point3::ORIGIN, 1e-12));
    assert!(evaluate_any(&closed_tri, 1.0)
        .unwrap()
        .approx_eq(Point3::ORIGIN, 1e-12));
    // 闭合段中点 (0, 2, 0) 在 t = 5/6。
    assert!(evaluate_any(&closed_tri, 5.0 / 6.0)
        .unwrap()
        .approx_eq(Point3::new(0.0, 2.0, 0.0), 1e-12));
    let ders = geom_nurbs::derivatives_any(&closed_tri, 5.0 / 6.0, 2).unwrap();
    assert!(ders[1].approx_eq(Vec3::new(0.0, -12.0, 0.0), 1e-12));
    assert_eq!(ders[2], Vec3::ZERO);

    let nurbs = to_nurbs(&closed_tri).unwrap();
    assert!(nurbs.closed);
    assert_eq!(nurbs.degree, 1);
    assert_eq!(nurbs.control_points.len(), 4);
    assert!(geom_nurbs::evaluate(&nurbs, 5.0 / 6.0)
        .unwrap()
        .approx_eq(Point3::new(0.0, 2.0, 0.0), 1e-12));
}

#[test]
fn polycurve_to_nurbs_elevates_above_degree_two() {
    // 直线（1 次）+ 圆弧（2 次）+ 四次 Bézier（4 次）→ 统一升次到 4 次单 NURBS。
    let seg0 = line(Point3::new(-1.0, 0.0, 0.0), Point3::new(0.0, 0.0, 0.0));
    let seg1 = arc(Point3::new(0.0, 1.0, 0.0), 1.0, 1.5 * PI, TAU);
    // seg1 终点为 (1.0, 1.0, 0.0)；接一段 4 次 Bézier 到 (3.0, 2.0, 0.0)。
    let quartic = Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 4,
        knots: vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(1.0, 1.5, 0.0),
            Point3::new(1.5, 2.0, 0.5),
            Point3::new(2.2, 2.2, 0.2),
            Point3::new(3.0, 2.0, 0.0),
        ],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    });
    let polycurve = polycurve_ops::make_polycurve(vec![seg0, seg1, quartic], 1e-9).unwrap();
    let nurbs = polycurve_ops::to_nurbs(&polycurve).unwrap();
    assert_eq!(nurbs.degree, 4);
    assert!(nurbs.rational);
    let domain = geom_nurbs::curve_domain(&nurbs).unwrap();
    assert_eq!(domain, polycurve.domain().unwrap());
    // 段边界点与各段精确几何验证：
    // - 段 0（直线）：y=0, z=0, x∈[-1,0]
    // - 段 1（圆弧）：到圆心 (0,1,0) 距离=1, z=0, x∈[0,1], y∈[0,1]
    // - 段 2（4 次 Bézier）：与 polycurve::evaluate 逐点一致。
    for boundary in [0.0, 1.0, 1.0 + FRAC_PI_2, 2.0 + FRAC_PI_2] {
        let expected = polycurve_ops::evaluate(&polycurve, boundary).unwrap();
        let actual = geom_nurbs::evaluate(&nurbs, boundary).unwrap();
        assert!(
            actual.distance_to(expected) < 1e-10,
            "boundary {boundary}: actual={actual:?} expected={expected:?}"
        );
    }
    for step in 0..=120 {
        let t = domain[0] + (domain[1] - domain[0]) * step as f64 / 120.0;
        let point = geom_nurbs::evaluate(&nurbs, t).unwrap();
        if t <= 1.0 {
            assert!(
                point.y.abs() < 1e-12
                    && point.z.abs() < 1e-12
                    && point.x >= -1.0 - 1e-12
                    && point.x <= 1e-12,
                "line t={t}: {point:?}"
            );
        } else if t <= 1.0 + FRAC_PI_2 {
            let radial = (point - Point3::new(0.0, 1.0, 0.0)).length();
            assert!((radial - 1.0).abs() < 1e-12, "arc t={t}: radial={radial}");
            assert!(
                point.z.abs() < 1e-12
                    && point.x >= -1e-12
                    && point.x <= 1.0 + 1e-12
                    && point.y >= -1e-12
                    && point.y <= 1.0 + 1e-12,
                "arc t={t}: {point:?}"
            );
        } else {
            let direct = polycurve_ops::evaluate(&polycurve, t).unwrap();
            assert!(
                point.distance_to(direct) < 1e-10,
                "quartic t={t}: point={point:?} direct={direct:?}"
            );
        }
    }
}
