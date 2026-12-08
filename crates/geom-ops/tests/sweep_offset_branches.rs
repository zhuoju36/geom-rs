//! 覆盖率补测：`geom-ops::sweep` / `offset` 的参数校验、退化标架、轨道
//! 域错误与 NURBS/椭圆近似分支。

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use geom_core::curve::{
    ArcCurve, Curve, EllipseCurve, LineCurve, NurbsCurve, PolyCurve, PolylineCurve,
};
use geom_core::{Point3, Vec3};

use geom_ops::{
    offset_curve, offset_curve_with_options, rail_revolve, sweep1, sweep2, OffsetOptions,
    OffsetSide, RailRevolveOptions, SweepOptions,
};

/* ───────────────────────── 构造器 ───────────────────────── */

fn line(start: Point3, end: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start,
        end,
    })
}

fn circle_xy(center: Point3, radius: f64) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center,
        radius,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    })
}

fn arc_xy(center: Point3, radius: f64, start: f64, end: f64) -> Curve {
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

fn polyline(points: Vec<[f64; 3]>, closed: bool) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points: points
            .into_iter()
            .map(|point| Point3::new(point[0], point[1], point[2]))
            .collect(),
        closed,
    })
}

fn ellipse(center: Point3, major: f64, minor: f64) -> Curve {
    Curve::Ellipse(EllipseCurve {
        reversed: false,
        center,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: major,
        minor_radius: minor,
        start_angle: 0.0,
        end_angle: TAU,
    })
}

fn nurbs_line(start: Point3, end: Point3) -> Curve {
    Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![start, end],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    })
}

fn error_code(result: geom_ops::OpsResult<geom_core::Brep>) -> &'static str {
    match result {
        Ok(_) => "ok",
        Err(error) => error.code,
    }
}

/* ───────────────────────── sweep ───────────────────────── */

#[test]
fn sweep_tolerance_up_and_rail_domain_errors() {
    let profile = circle_xy(Point3::ORIGIN, 0.5);
    let rail = line(Point3::new(0.0, -1.0, 0.0), Point3::new(0.0, 1.0, 0.0));

    // 容差非法。
    for tolerance in [0.0, f64::NAN, f64::INFINITY] {
        let options = SweepOptions {
            tolerance,
            ..SweepOptions::default()
        };
        assert_eq!(
            error_code(sweep1(&profile, &rail, &options)),
            "sweep.tolerance"
        );
        assert_eq!(
            error_code(sweep2(&profile, &rail, &rail, &options)),
            "sweep.tolerance"
        );
    }

    // up 向量必须是有限非零。
    for up in [Vec3::ZERO, Vec3::new(f64::NAN, 0.0, 0.0)] {
        let options = SweepOptions {
            up: Some(up),
            ..SweepOptions::default()
        };
        assert_eq!(error_code(sweep1(&profile, &rail, &options)), "sweep.up");
    }

    // 轨道 NURBS 结点非法：参数域不可用。
    let broken_rail = Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    });
    // 轨道自身结点非法时在 curve_scale 阶段即报曲线域错误。
    assert_eq!(
        error_code(sweep1(&profile, &broken_rail, &SweepOptions::default())),
        "construct.curve-domain"
    );

    // 零扫掠角圆弧轨道：参数域长度为 0。
    let zero_arc = arc_xy(Point3::ORIGIN, 1.0, 0.5, 0.5);
    assert_eq!(
        error_code(sweep1(&profile, &zero_arc, &SweepOptions::default())),
        "sweep.rail-domain"
    );
}

#[test]
fn sweep1_arbitrary_perpendicular_and_up_parallel() {
    // 轨道沿 Y / 沿 Z：覆盖 arbitrary_perpendicular 的两个分支。
    let profile = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    for rail in [
        line(Point3::new(0.0, -1.0, 0.0), Point3::new(0.0, 1.0, 0.0)),
        line(Point3::new(0.0, 0.0, -1.0), Point3::new(0.0, 0.0, 1.0)),
    ] {
        let brep =
            sweep1(&profile, &rail, &SweepOptions::default()).expect("开放 profile 扫掠曲面");
        assert!(!brep.flags.solid);
    }

    // up 与轨道切向平行：标架退化。
    let rail = line(Point3::new(-1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
    let options = SweepOptions {
        up: Some(Vec3::X),
        ..SweepOptions::default()
    };
    assert_eq!(
        error_code(sweep1(&profile, &rail, &options)),
        "sweep.degenerate-frame"
    );
}

#[test]
fn sweep2_degenerate_and_attachment_errors() {
    // 闭合 profile 必须经过两条轨道起点（M5.3）；圆心在原点的圆不经过。
    let closed_profile = circle_xy(Point3::ORIGIN, 0.5);
    let rail1 = line(Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
    let rail2 = line(Point3::new(0.0, 1.0, 0.0), Point3::new(2.0, 1.0, 0.0));
    assert_eq!(
        error_code(sweep2(
            &closed_profile,
            &rail1,
            &rail2,
            &SweepOptions::default()
        )),
        "sweep2.closed-attachment"
    );

    // 开放 profile 端点未贴合轨道起点。
    let profile = line(Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0));
    let far_rail2 = line(Point3::new(0.0, 5.0, 0.0), Point3::new(2.0, 5.0, 0.0));
    assert_eq!(
        error_code(sweep2(
            &profile,
            &rail1,
            &far_rail2,
            &SweepOptions::default()
        )),
        "sweep2.attachment"
    );

    // 两条轨道在中途相交：先出现弦方向翻转/弦长退化，必须显式报错。
    let crossing = line(Point3::new(0.0, 1.0, 0.0), Point3::new(2.0, -1.0, 0.0));
    let code = error_code(sweep2(
        &profile,
        &rail1,
        &crossing,
        &SweepOptions::default(),
    ));
    assert!(
        code == "sweep2.degenerate" || code == "sweep2.flip",
        "实际 {code}"
    );
}

#[test]
fn rail_revolve_validation_errors() {
    let profile = polyline(
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 0.0, 2.0],
            [0.0, 0.0, 2.0],
        ],
        true,
    );
    let rail = line(Point3::new(2.0, 0.0, 1.0), Point3::new(3.0, 0.0, 1.0));

    // 轴起点非有限 / 轴为零。
    for origin in [Point3::new(f64::NAN, 0.0, 0.0), Point3::ORIGIN] {
        let axis = if origin == Point3::ORIGIN {
            Vec3::ZERO
        } else {
            Vec3::Z
        };
        assert_eq!(
            error_code(rail_revolve(
                &profile,
                &rail,
                origin,
                axis,
                &RailRevolveOptions::default()
            )),
            "rail-revolve.axis"
        );
    }

    // 容差非法。
    for tolerance in [0.0, f64::NAN] {
        let options = RailRevolveOptions {
            tolerance,
            ..RailRevolveOptions::default()
        };
        assert_eq!(
            error_code(rail_revolve(
                &profile,
                &rail,
                Point3::ORIGIN,
                Vec3::Z,
                &options
            )),
            "rail-revolve.tolerance"
        );
    }

    // profile 整体落在轴上。
    let on_axis = polyline(vec![[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]], true);
    assert_eq!(
        error_code(rail_revolve(
            &on_axis,
            &rail,
            Point3::ORIGIN,
            Vec3::Z,
            &RailRevolveOptions::default()
        )),
        "rail-revolve.profile-degenerate"
    );

    // profile 穿过轴。
    let cross_axis = polyline(
        vec![
            [-1.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 0.0, 1.0],
            [-1.0, 0.0, 1.0],
        ],
        true,
    );
    assert_eq!(
        error_code(rail_revolve(
            &cross_axis,
            &rail,
            Point3::ORIGIN,
            Vec3::Z,
            &RailRevolveOptions::default()
        )),
        "rail-revolve.cross-axis"
    );
}

/* ───────────────────────── offset ───────────────────────── */

#[test]
fn offset_distance_tolerance_and_plane_errors() {
    let line_curve = line(Point3::ORIGIN, Point3::new(2.0, 0.0, 0.0));
    for distance in [0.0, -1.0, f64::NAN] {
        assert_eq!(
            offset_curve(&line_curve, OffsetSide::Left, distance)
                .unwrap_err()
                .code,
            "offset.distance"
        );
    }
    for tolerance in [0.0, f64::NAN] {
        let options = OffsetOptions {
            tolerance,
            ..OffsetOptions::default()
        };
        assert_eq!(
            offset_curve_with_options(&line_curve, OffsetSide::Left, 1.0, &options)
                .unwrap_err()
                .code,
            "offset.tolerance"
        );
    }

    // 指定平面法向为零向量。
    let options = OffsetOptions {
        plane_normal: Some(Vec3::ZERO),
        ..OffsetOptions::default()
    };
    assert_eq!(
        offset_curve_with_options(&line_curve, OffsetSide::Left, 1.0, &options)
            .unwrap_err()
            .code,
        "offset.plane"
    );

    // Z 方向直线 + 法向 Z：曲线离开该平面，只能显式报 unsupported。
    let vertical = line(Point3::ORIGIN, Point3::new(0.0, 0.0, 1.0));
    let options = OffsetOptions {
        plane_normal: Some(Vec3::Z),
        ..OffsetOptions::default()
    };
    assert_eq!(
        offset_curve_with_options(&vertical, OffsetSide::Left, 1.0, &options)
            .unwrap_err()
            .code,
        "offset.unsupported"
    );

    // 圆弧 / 椭圆法向退化。
    let bad_arc = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius: 1.0,
        normal: Vec3::ZERO,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: FRAC_PI_2,
    });
    // 零法向圆弧在 NURBS 转换阶段即被拒绝。
    assert_eq!(
        offset_curve(&bad_arc, OffsetSide::Left, 0.2)
            .unwrap_err()
            .code,
        "curve.arc-normal"
    );
    let bad_ellipse = Curve::Ellipse(EllipseCurve {
        reversed: false,
        center: Point3::ORIGIN,
        normal: Vec3::ZERO,
        x_axis: Vec3::X,
        major_radius: 2.0,
        minor_radius: 1.0,
        start_angle: 0.0,
        end_angle: TAU,
    });
    assert_eq!(
        offset_curve(&bad_ellipse, OffsetSide::Left, 0.2)
            .unwrap_err()
            .code,
        "ellipse.normal"
    );
}

#[test]
fn offset_line_arc_and_ellipse_branches() {
    // 直线：左右各偏 1，长度不变，面积 None（非闭合）。直线共线、平面法向
    // 必须由调用方给出。
    let line_curve = line(Point3::ORIGIN, Point3::new(2.0, 0.0, 0.0));
    let plane_options = OffsetOptions {
        plane_normal: Some(Vec3::Z),
        ..OffsetOptions::default()
    };
    for side in [OffsetSide::Left, OffsetSide::Right] {
        let report = offset_curve_with_options(&line_curve, side, 1.0, &plane_options).unwrap();
        assert!((report.length_after - 2.0).abs() < 1e-12);
        assert!(report.area_before.is_none());
        assert!(report.area_after.is_none());
        assert!(!report.is_approximate);
        assert_eq!(report.max_error, 0.0);
    }

    // 圆弧：Left 缩小、Right 放大；整圆面积解析。
    let arc = arc_xy(Point3::ORIGIN, 1.0, 0.0, TAU);
    let left = offset_curve(&arc, OffsetSide::Left, 0.5).unwrap();
    match &left.curve {
        Curve::Arc(mapped) => {
            assert!((mapped.radius - 0.5).abs() < 1e-12);
        }
        other => panic!("期望 Arc，实际 {other:?}"),
    }
    assert!((left.area_after.unwrap() - PI * 0.25).abs() < 1e-12);
    let right = offset_curve(&arc, OffsetSide::Right, 0.5).unwrap();
    match &right.curve {
        Curve::Arc(mapped) => {
            assert!((mapped.radius - 1.5).abs() < 1e-12);
        }
        other => panic!("期望 Arc，实际 {other:?}"),
    }
    // 半径不足。
    assert_eq!(
        offset_curve(&arc, OffsetSide::Left, 2.0).unwrap_err().code,
        "offset.radius"
    );

    // 平面法向与圆弧法向相反：左右互换（Left 变大）。
    let options = OffsetOptions {
        plane_normal: Some(Vec3::new(0.0, 0.0, -1.0)),
        ..OffsetOptions::default()
    };
    let flipped = offset_curve_with_options(&arc, OffsetSide::Left, 0.5, &options).unwrap();
    match &flipped.curve {
        Curve::Arc(mapped) => assert!((mapped.radius - 1.5).abs() < 1e-12),
        other => panic!("期望 Arc，实际 {other:?}"),
    }

    // 圆（长短轴相等）的椭圆偏移保持椭圆类型；半径不足报错。
    let circle = ellipse(Point3::ORIGIN, 1.0, 1.0);
    let mapped = offset_curve(&circle, OffsetSide::Right, 0.5).unwrap();
    match &mapped.curve {
        Curve::Ellipse(mapped) => assert!((mapped.major_radius - 1.5).abs() < 1e-12),
        other => panic!("期望 Ellipse，实际 {other:?}"),
    }
    assert_eq!(
        offset_curve(&circle, OffsetSide::Left, 2.0)
            .unwrap_err()
            .code,
        "offset.radius"
    );

    // 非圆椭圆：采样 + B 样条拟合，显式标记近似。
    let elongated = ellipse(Point3::ORIGIN, 2.0, 0.5);
    let report = offset_curve(&elongated, OffsetSide::Right, 0.1).unwrap();
    assert!(report.is_approximate);
    assert!(matches!(report.curve, Curve::Nurbs(_)));
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.contains("椭圆")),
        "warnings = {:?}",
        report.warnings
    );
}

#[test]
fn offset_polyline_branches() {
    // 闭合方形的内/外偏移：面积解析。
    let square = polyline(
        vec![
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 2.0, 0.0],
            [0.0, 2.0, 0.0],
        ],
        true,
    );
    let inward = offset_curve(&square, OffsetSide::Left, 0.5).unwrap();
    assert!((inward.area_before.unwrap() - 4.0).abs() < 1e-12);
    assert!(
        (inward.area_after.unwrap() - 1.0).abs() < 1e-9,
        "area = {:?}",
        inward.area_after
    );
    let outward = offset_curve(&square, OffsetSide::Right, 0.5).unwrap();
    assert!((outward.area_after.unwrap() - 9.0).abs() < 1e-9);

    // 开放折线：面积 None；自动推断法向使外侧两段各延长 0.2（2.0 -> 2.4），指定 +Z 法向时向内缩短（2.0 -> 1.6）。
    let open = polyline(
        vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        false,
    );
    let report = offset_curve(&open, OffsetSide::Left, 0.2).unwrap();
    assert!(report.area_before.is_none());
    assert!(
        (report.length_after - 2.4).abs() < 1e-9,
        "length_after = {}",
        report.length_after
    );
    let explicit_z = OffsetOptions {
        plane_normal: Some(Vec3::Z),
        ..OffsetOptions::default()
    };
    let report_z = offset_curve_with_options(&open, OffsetSide::Left, 0.2, &explicit_z).unwrap();
    assert!(
        (report_z.length_after - 1.6).abs() < 1e-9,
        "length_after(Z) = {}",
        report_z.length_after
    );

    // 零长度段。
    let duplicated = polyline(
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ],
        false,
    );
    let error = offset_curve(&duplicated, OffsetSide::Left, 0.1).unwrap_err();
    assert_eq!(error.code, "offset.degenerate");

    // 闭合折线唯一顶点不足（指定平面法向以跳过共线拟合）。
    let two_point_closed = polyline(vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], true);
    let options = OffsetOptions {
        plane_normal: Some(Vec3::Z),
        ..OffsetOptions::default()
    };
    assert_eq!(
        offset_curve_with_options(&two_point_closed, OffsetSide::Left, 0.1, &options)
            .unwrap_err()
            .code,
        "offset.degenerate"
    );

    // 向内偏移超过短边半宽（4×1 矩形左偏 1）：自交或方向翻转。
    let thin = polyline(
        vec![
            [0.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
            [4.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ],
        true,
    );
    let error = offset_curve(&thin, OffsetSide::Left, 1.0).unwrap_err();
    assert!(
        error.code == "offset.self-intersection" || error.code == "offset.degenerate",
        "实际 {}",
        error.code
    );
}

#[test]
fn offset_polycurve_branches() {
    // 折线 + 圆弧的复合曲线：逐段偏移并检查接点。
    let polycurve = Curve::PolyCurve(
        PolyCurve::new(
            vec![
                line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)),
                arc_xy(Point3::new(1.0, 1.0, 0.0), 1.0, -FRAC_PI_2, 0.0),
                line(Point3::new(2.0, 1.0, 0.0), Point3::new(2.0, 2.0, 0.0)),
            ],
            Vec::new(),
        )
        .expect("复合曲线"),
    );
    let report = offset_curve(&polycurve, OffsetSide::Left, 0.1).unwrap();
    assert!(matches!(report.curve, Curve::PolyCurve(_)));
    let expected_polycurve_len = 2.0 + std::f64::consts::FRAC_PI_2 * 1.1;
    assert!(
        (report.length_after - expected_polycurve_len).abs() < 1e-9,
        "length_after = {} vs {expected_polycurve_len}",
        report.length_after
    );
    let explicit_z = OffsetOptions {
        plane_normal: Some(Vec3::Z),
        ..OffsetOptions::default()
    };
    let report_z =
        offset_curve_with_options(&polycurve, OffsetSide::Left, 0.1, &explicit_z).unwrap();
    let expected_inner_len = 2.0 + std::f64::consts::FRAC_PI_2 * 0.9;
    assert!(
        (report_z.length_after - expected_inner_len).abs() < 1e-9,
        "length_after(Z) = {} vs {expected_inner_len}",
        report_z.length_after
    );

    // 90° 折角逐段偏移后接点分离：显式报 gap，不做“缝合”。
    let corner = Curve::PolyCurve(
        PolyCurve::new(
            vec![
                line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)),
                line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)),
            ],
            Vec::new(),
        )
        .expect("折角复合曲线"),
    );
    let error = offset_curve(&corner, OffsetSide::Left, 0.1).unwrap_err();
    assert_eq!(error.code, "offset.polycurve-gap");

    // 闭合复合曲线偏移过大：自交。
    let square_polycurve = Curve::PolyCurve(PolyCurve {
        reversed: false,
        segments: vec![
            line(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)),
            line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)),
            line(Point3::new(1.0, 1.0, 0.0), Point3::new(0.0, 1.0, 0.0)),
            line(Point3::new(0.0, 1.0, 0.0), Point3::new(0.0, 0.0, 0.0)),
        ],
        segment_domains: vec![[0.0, 1.0], [1.0, 2.0], [2.0, 3.0], [3.0, 4.0]],
        continuity: Vec::new(),
        closed: true,
    });
    // 闭合复合曲线的 90° 折角逐段偏移后接点分离（不做斜接/自交裁剪）。
    let error = offset_curve(&square_polycurve, OffsetSide::Right, 0.6).unwrap_err();
    assert_eq!(error.code, "offset.polycurve-gap");
}

#[test]
fn offset_nurbs_branches() {
    // 开放 NURBS：采样 + 拟合近似。
    let bezier = Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        control_points: vec![
            Point3::ORIGIN,
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
        ],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    });
    let report = offset_curve(&bezier, OffsetSide::Left, 0.1).unwrap();
    assert!(report.is_approximate);
    assert!(matches!(report.curve, Curve::Nurbs(_)));
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.contains("NURBS 偏移")),
        "warnings = {:?}",
        report.warnings
    );
    assert!(report.area_after.is_none(), "开放曲线没有面积");

    // 闭合 NURBS 圆：偏移结果仍是闭合曲线，面积/周长符合 r=0.9。
    let nurbs_circle = geom_nurbs::to_nurbs(&circle_xy(Point3::ORIGIN, 1.0)).unwrap();
    let report = offset_curve(&Curve::Nurbs(nurbs_circle), OffsetSide::Left, 0.1).unwrap();
    assert!((report.area_before.unwrap() - std::f64::consts::PI).abs() < 1e-4);
    assert!(
        (report.area_after.unwrap() - std::f64::consts::PI * 0.81).abs() < 1e-3,
        "area_after = {:?}",
        report.area_after
    );
    assert!(
        (report.length_after - std::f64::consts::TAU * 0.9).abs() < 1e-3,
        "length_after = {}",
        report.length_after
    );

    // 切向与平面法向平行：无法确定偏移方向。
    let vertical = nurbs_line(Point3::ORIGIN, Point3::new(0.0, 0.0, 1.0));
    let options = OffsetOptions {
        plane_normal: Some(Vec3::Z),
        ..OffsetOptions::default()
    };
    assert_eq!(
        offset_curve_with_options(&vertical, OffsetSide::Left, 0.1, &options)
            .unwrap_err()
            .code,
        "offset.unsupported"
    );
}
