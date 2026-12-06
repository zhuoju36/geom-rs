//! 覆盖率补测：R7 重参数化/规范域的未覆盖分支。
//!
//! 重点：非法目标域、无界/近似域比较、Line/Polyline 的 RebuildNurbs、
//! PolyCurve 段域映射与非法状态、曲面（NURBS/旋转/拉伸/解析）的 Identity /
//! SurfaceDomain / unsupported 三条路径。所有几何断言都直接对拍求值点。

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use geom_core::curve::{
    ArcCurve, Curve, EllipseCurve, LineCurve, NurbsCurve, PolyCurve, PolyCurveContinuity,
    PolylineCurve,
};
use geom_core::surface::{
    CylinderSurface, ExtrusionSurface, NurbsSurface, PlaneSurface, RevolutionSurface,
    SphereSurface, TorusSurface,
};
use geom_core::{Point3, Surface, Vec3};

use geom_nurbs::{
    any_domain, domain_is_natural, evaluate_any, evaluate_surface, normalize_domain,
    normalize_surface_domain, reparameterize_curve, reparameterize_curve_with_plan,
    reparameterize_surface, reparameterize_surface_with_plan, surface_domain,
    surface_domain_is_natural, ReparameterizePlan,
};

/* ───────────────────────── 构造器 ───────────────────────── */

fn line(start: Point3, end: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start,
        end,
    })
}

fn unit_line() -> Curve {
    line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0))
}

fn arc_curve(a: f64, b: f64) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::new(1.0, 0.0, 0.0),
        radius: 1.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: a,
        end_angle: b,
    })
}

fn ellipse_curve(a: f64, b: f64) -> Curve {
    Curve::Ellipse(EllipseCurve {
        reversed: false,
        center: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: 2.0,
        minor_radius: 1.0,
        start_angle: a,
        end_angle: b,
    })
}

fn bezier() -> NurbsCurve {
    NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![2.0, 2.0, 2.0, 5.0, 5.0, 5.0],
        control_points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
        ],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    }
}

fn bilinear_patch() -> Surface {
    Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![2.0, 2.0, 3.0, 3.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
            vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    })
}

fn cylinder() -> Surface {
    Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius: 1.0,
    })
}

fn sphere() -> Surface {
    Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius: 1.0,
    })
}

fn torus() -> Surface {
    Surface::Torus(TorusSurface {
        center: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: 2.0,
        minor_radius: 0.5,
    })
}

fn plane() -> Surface {
    Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
    })
}

fn revolution() -> Surface {
    Surface::Revolution(RevolutionSurface {
        curve: line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 2.0)),
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: None,
        v_domain: None,
    })
}

fn extrusion() -> Surface {
    Surface::Extrusion(ExtrusionSurface {
        profile: line(Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)),
        vector: Vec3::X,
        u_domain: None,
        v_domain: None,
    })
}

/* ───────────────────────── 策略名 ───────────────────────── */

#[test]
fn plan_names_cover_every_variant() {
    let (_, identity) = reparameterize_curve_with_plan(&unit_line(), [0.0, 1.0]).unwrap();
    assert_eq!(identity, ReparameterizePlan::Identity);
    assert_eq!(identity.name(), "identity");

    let (_, knot) = reparameterize_curve_with_plan(&Curve::Nurbs(bezier()), [-1.0, 4.0]).unwrap();
    assert_eq!(knot, ReparameterizePlan::KnotAffine);
    assert_eq!(knot.name(), "knot-affine");

    let (_, rebuild) = reparameterize_curve_with_plan(&unit_line(), [10.0, 20.0]).unwrap();
    assert_eq!(rebuild, ReparameterizePlan::RebuildNurbs);
    assert_eq!(rebuild.name(), "rebuild-nurbs");

    let polycurve = Curve::PolyCurve(
        PolyCurve::new(
            vec![
                unit_line(),
                line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)),
            ],
            Vec::new(),
        )
        .unwrap(),
    );
    let (_, segments) = reparameterize_curve_with_plan(&polycurve, [0.0, 4.0]).unwrap();
    assert_eq!(segments, ReparameterizePlan::SegmentDomains);
    assert_eq!(segments.name(), "segment-domains");

    let (_, surface_domain) =
        reparameterize_surface_with_plan(&revolution(), [0.0, 1.0], [0.0, 1.0]).unwrap();
    assert_eq!(surface_domain, ReparameterizePlan::SurfaceDomain);
    assert_eq!(surface_domain.name(), "surface-domain");
}

/* ───────────────────────── 非法目标域 ───────────────────────── */

#[test]
fn invalid_target_domains_are_rejected_with_codes() {
    let curve = unit_line();
    for (label, target) in [
        ("NaN", [f64::NAN, 1.0]),
        ("正无穷", [0.0, f64::INFINITY]),
        ("相等", [1.0, 1.0]),
        ("逆序", [2.0, 1.0]),
    ] {
        let error = reparameterize_curve(&curve, target).unwrap_err();
        assert_eq!(error.code, "reparameterize.domain", "{label}: {error:?}");
        assert!(
            error.message.contains("有限且递增"),
            "{label}: {}",
            error.message
        );
    }
}

#[test]
fn curve_without_valid_natural_domain_is_rejected_early() {
    // 结点数不匹配：any_domain 返回 None，重参数化必须在任何映射前失败。
    let broken = Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    });
    assert_eq!(any_domain(&broken), None);
    let error = reparameterize_curve(&broken, [0.0, 1.0]).unwrap_err();
    assert_eq!(error.code, "reparameterize.domain");

    // 段数/段域数不一致的 PolyCurve 同样视为“自身参数域非法”。
    let mismatched = Curve::PolyCurve(PolyCurve {
        reversed: false,
        segments: vec![unit_line()],
        segment_domains: Vec::new(),
        continuity: Vec::new(),
        closed: false,
    });
    assert_eq!(any_domain(&mismatched), None);
    let error = reparameterize_curve(&mismatched, [0.0, 2.0]).unwrap_err();
    assert_eq!(error.code, "reparameterize.domain");
}

#[test]
fn nearly_equal_domain_is_identity_under_tolerance() {
    // 线：[0,1] vs [1e-13, 1]：差小于 1e-12 → Identity（不做无意义的结点仿射）。
    let (mapped, plan) = reparameterize_curve_with_plan(&unit_line(), [1e-13, 1.0]).unwrap();
    assert_eq!(plan, ReparameterizePlan::Identity);
    assert_eq!(mapped, unit_line());

    // NURBS 域跨度大（[2,5]）：容差按尺度放大到 5e-12，仍判 Identity。
    let nurbs = Curve::Nurbs(bezier());
    let (mapped, plan) = reparameterize_curve_with_plan(&nurbs, [2.0, 5.0 + 1e-13]).unwrap();
    assert_eq!(plan, ReparameterizePlan::Identity);
    assert_eq!(mapped, nurbs);
}

/* ───────────────────────── 类型化曲线 ───────────────────────── */

#[test]
fn typed_curves_are_natural_and_normalize_is_identity() {
    for curve in [
        unit_line(),
        Curve::Polyline(PolylineCurve {
            reversed: false,
            points: vec![
                Point3::ORIGIN,
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
            ],
            closed: false,
        }),
        arc_curve(0.0, FRAC_PI_2),
        ellipse_curve(0.0, PI),
    ] {
        assert!(domain_is_natural(&curve), "类型化曲线应在规范域：{curve:?}");
        let normalized = normalize_domain(&curve).unwrap();
        assert_eq!(normalized, curve, "规范域曲线归一必须原样返回");
    }
}

#[test]
fn polyline_reparameterize_rebuilds_linear_nurbs_and_preserves_geometry() {
    let polyline = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            Point3::ORIGIN,
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
        ],
        closed: false,
    });
    let (mapped, plan) = reparameterize_curve_with_plan(&polyline, [0.0, 2.0]).unwrap();
    assert_eq!(plan, ReparameterizePlan::RebuildNurbs);
    assert!(matches!(mapped, Curve::Nurbs(_)), "折线换域后应变成 NURBS");
    assert_eq!(any_domain(&mapped), Some([0.0, 2.0]));
    // 折线折点 t=0.5 在新区间对应 t=1；几何逐点一致。
    for step in 0..=8 {
        let t = step as f64 / 8.0;
        let expected = evaluate_any(&polyline, t).unwrap();
        let actual = evaluate_any(&mapped, 2.0 * t).unwrap();
        assert!(actual.distance_to(expected) <= 1e-12, "step {step}");
    }
    // 折角在 t=1 处：重建后仍是精确分段线性（折点误差应为 0）。
    let corner = evaluate_any(&mapped, 1.0).unwrap();
    assert!(corner.distance_to(Point3::new(1.0, 0.0, 0.0)) <= 1e-12);
}

#[test]
fn polycurve_invalid_states_are_detected() {
    // 段域数不匹配 → 非规范域。
    let mismatched = Curve::PolyCurve(PolyCurve {
        reversed: false,
        segments: vec![unit_line()],
        segment_domains: Vec::new(),
        continuity: Vec::new(),
        closed: false,
    });
    assert!(!domain_is_natural(&mismatched));

    // 段自然域长度为 0（零角度圆弧）→ 非规范域。
    let degenerate_arc = arc_curve(0.0, 0.0);
    let zero_span = Curve::PolyCurve(PolyCurve {
        reversed: false,
        segments: vec![unit_line(), degenerate_arc],
        segment_domains: vec![[0.0, 1.0], [1.0, 1.0]],
        continuity: Vec::new(),
        closed: false,
    });
    assert!(!domain_is_natural(&zero_span));

    // 非规范域 + 接点连续性数量非法：PolyCurve::new 失败 → normalize 报错。
    let broken_continuity = Curve::PolyCurve(PolyCurve {
        reversed: false,
        segments: vec![unit_line()],
        segment_domains: vec![[3.0, 4.0]],
        continuity: vec![PolyCurveContinuity::G0, PolyCurveContinuity::G1],
        closed: false,
    });
    assert!(!domain_is_natural(&broken_continuity));
    let error = normalize_domain(&broken_continuity).unwrap_err();
    assert_eq!(error.code, "normalize.polycurve");
}

#[test]
fn polycurve_reparameterize_keeps_reversed_flag_and_continuity() {
    // 反向复合曲线：重参数化后 reversed/closed/continuity 都必须保留。
    let polycurve = PolyCurve::new(
        vec![
            unit_line(),
            line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)),
        ],
        vec![PolyCurveContinuity::G1],
    )
    .expect("复合曲线构造");
    let polycurve = Curve::PolyCurve(PolyCurve {
        reversed: true,
        closed: false,
        ..polycurve
    });
    let before = any_domain(&polycurve).unwrap();
    let (mapped, plan) = reparameterize_curve_with_plan(&polycurve, [0.0, 8.0]).unwrap();
    assert_eq!(plan, ReparameterizePlan::SegmentDomains);
    let Curve::PolyCurve(mapped_poly) = &mapped else {
        panic!("期望 PolyCurve");
    };
    assert!(mapped_poly.reversed, "reversed 必须保留");
    assert_eq!(mapped_poly.continuity, vec![PolyCurveContinuity::G1]);
    assert_eq!(mapped_poly.domain(), Some([0.0, 8.0]));
    // 段域等比缩放：两段各占一半。
    assert!((mapped_poly.segment_domains[0][1] - 4.0).abs() < 1e-12);
    assert!((mapped_poly.segment_domains[1][0] - 4.0).abs() < 1e-12);
    for step in 0..=8 {
        let t = step as f64 / 8.0;
        let expected = evaluate_any(&polycurve, before[0] + t * (before[1] - before[0])).unwrap();
        let actual = evaluate_any(&mapped, t * 8.0).unwrap();
        assert!(actual.distance_to(expected) <= 1e-12, "step {step}");
    }
}

/* ───────────────────────── 曲面：NURBS ───────────────────────── */

#[test]
fn nurbs_surface_identity_and_affine_roundtrip() {
    let surface = bilinear_patch();
    // 结点域本来就是 [2,3]×[0,1]：目标等于当前域 → Identity，原样返回。
    let (same, plan) = reparameterize_surface_with_plan(&surface, [2.0, 3.0], [0.0, 1.0]).unwrap();
    assert_eq!(plan, ReparameterizePlan::Identity);
    assert_eq!(same, surface);

    // 双方向换域：几何逐点一致。
    let (mapped, plan) =
        reparameterize_surface_with_plan(&surface, [0.0, 2.0], [-1.0, 1.0]).unwrap();
    assert_eq!(plan, ReparameterizePlan::KnotAffine);
    assert_eq!(surface_domain(&mapped), Some(([0.0, 2.0], [-1.0, 1.0])));
    assert!(!surface_domain_is_natural(&mapped));
    for i in 0..=4 {
        for j in 0..=4 {
            let u = 2.0 + i as f64 / 4.0;
            let v = j as f64 / 4.0;
            let expected = evaluate_surface(&surface, u, v).unwrap();
            let actual = evaluate_surface(&mapped, 2.0 * (u - 2.0), 2.0 * v - 1.0).unwrap();
            assert!(actual.distance_to(expected) <= 1e-12, "{i},{j}");
        }
    }
    // 归一：回到 [0,1]×[0,1]。
    let normalized = normalize_surface_domain(&mapped).unwrap();
    assert_eq!(surface_domain(&normalized), Some(([0.0, 1.0], [0.0, 1.0])));
    assert!(surface_domain_is_natural(&normalized));

    // 非法目标域：u 为 NaN、v 逆序，分别点名。
    let error = reparameterize_surface(&surface, [f64::NAN, 1.0], [0.0, 1.0]).unwrap_err();
    assert_eq!(error.code, "reparameterize.u-domain");
    let error = reparameterize_surface(&surface, [0.0, 1.0], [1.0, 0.0]).unwrap_err();
    assert_eq!(error.code, "reparameterize.v-domain");
}

#[test]
fn nurbs_surface_with_invalid_knots_is_rejected() {
    let broken = Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)],
            vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    });
    let error = reparameterize_surface(&broken, [0.0, 1.0], [0.0, 1.0]).unwrap_err();
    assert_eq!(error.code, "reparameterize.surface");
}

/* ───────────────────────── 曲面：旋转 / 拉伸 ───────────────────────── */

#[test]
fn revolution_domain_branches() {
    let surface = revolution();
    assert!(surface_domain_is_natural(&surface));
    assert_eq!(surface_domain(&surface), Some(([0.0, TAU], [0.0, 1.0])));

    // 目标等于自然域 → Identity。
    let (same, plan) = reparameterize_surface_with_plan(&surface, [0.0, TAU], [0.0, 1.0]).unwrap();
    assert_eq!(plan, ReparameterizePlan::Identity);
    assert_eq!(same, surface);

    // 换域 → SurfaceDomain；求值映射保几何。
    let mapped = reparameterize_surface(&surface, [0.0, 1.0], [0.0, 2.0]).unwrap();
    assert!(!surface_domain_is_natural(&mapped));
    assert_eq!(surface_domain(&mapped), Some(([0.0, 1.0], [0.0, 2.0])));
    let expected = evaluate_surface(&surface, FRAC_PI_2, 0.25).unwrap();
    let actual = evaluate_surface(&mapped, 0.25, 0.5).unwrap();
    assert!(actual.distance_to(expected) <= 1e-12);
    // 归一清空显式域，回到默认推导。
    let normalized = normalize_surface_domain(&mapped).unwrap();
    assert_eq!(surface_domain(&normalized), Some(([0.0, TAU], [0.0, 1.0])));
    assert!(surface_domain_is_natural(&normalized));

    // 非法目标域。
    let error = reparameterize_surface(&surface, [0.0, 0.0], [0.0, 1.0]).unwrap_err();
    assert_eq!(error.code, "reparameterize.u-domain");
}

#[test]
fn extrusion_domain_branches() {
    let surface = extrusion();
    // 默认：u 无界、v=轮廓自然域 → 视为规范域。
    assert!(surface_domain_is_natural(&surface));
    assert_eq!(
        surface_domain(&surface),
        Some(([f64::NEG_INFINITY, f64::INFINITY], [0.0, 1.0]))
    );

    // 显式有限 u 域：非规范，换域后 u=0.5 对应半个 vector。
    let explicit = reparameterize_surface(&surface, [0.0, 1.0], [0.0, 1.0]).unwrap();
    assert!(!surface_domain_is_natural(&explicit));
    assert_eq!(surface_domain(&explicit), Some(([0.0, 1.0], [0.0, 1.0])));
    let point = evaluate_surface(&explicit, 0.5, 0.25).unwrap();
    assert!(point.distance_to(Point3::new(0.5, 0.25, 0.0)) <= 1e-12);

    // 默认域（u 无界）换到有限域：方向正确、几何不变。
    let mapped = reparameterize_surface(&surface, [0.0, 2.0], [0.0, 2.0]).unwrap();
    let expected = evaluate_surface(&surface, 0.25, 0.25).unwrap();
    let actual = evaluate_surface(&mapped, 0.5, 0.5).unwrap();
    assert!(actual.distance_to(expected) <= 1e-12);

    // 归一：清空显式域。
    let normalized = normalize_surface_domain(&mapped).unwrap();
    assert!(surface_domain_is_natural(&normalized));
    assert_eq!(normalized, surface);

    // 非法目标域（v 逆序）。
    let error = reparameterize_surface(&surface, [0.0, 1.0], [2.0, 1.0]).unwrap_err();
    assert_eq!(error.code, "reparameterize.v-domain");
}

/* ───────────────────────── 曲面：解析曲面 ───────────────────────── */

#[test]
fn analytic_surfaces_identity_or_explicitly_unsupported() {
    // 平面没有可存储的参数域（natural_domain = None）：任何目标域都 unsupported。
    assert_eq!(plane().natural_domain(), None);
    assert!(surface_domain_is_natural(&plane()));
    assert_eq!(normalize_surface_domain(&plane()).unwrap(), plane());
    let error = reparameterize_surface(&plane(), [0.0, 1.0], [0.0, 1.0]).unwrap_err();
    assert_eq!(error.code, "reparameterize.unsupported");
    assert!(error.message.contains("plane"), "{}", error.message);

    // 圆柱/圆锥/球/环：目标等于自然域 → Identity；否则 unsupported。
    for surface in [cylinder(), sphere(), torus()] {
        let (u, v) = surface.natural_domain().unwrap();
        let (same, plan) = reparameterize_surface_with_plan(&surface, u, v).unwrap();
        assert_eq!(plan, ReparameterizePlan::Identity, "{}", surface.kind());
        assert_eq!(same, surface);
        assert!(surface_domain_is_natural(&surface));

        let error =
            reparameterize_surface(&surface, [u[0] + 1.0, u[1] + 1.0], [v[0] + 1.0, v[1] + 1.0])
                .unwrap_err();
        assert_eq!(
            error.code,
            "reparameterize.unsupported",
            "{}",
            surface.kind()
        );
    }

    // 圆柱 v 方向无界：目标 ±∞ 按位相等 → Identity（不能走容差，∞-∞ 是 NaN）。
    let cylinder = cylinder();
    let (u, v) = cylinder.natural_domain().unwrap();
    assert_eq!(v, [f64::NEG_INFINITY, f64::INFINITY]);
    let (same, plan) =
        reparameterize_surface_with_plan(&cylinder, u, [f64::NEG_INFINITY, f64::INFINITY]).unwrap();
    assert_eq!(plan, ReparameterizePlan::Identity);
    assert_eq!(same, cylinder);

    // 球 v 域有限：换到 [-π, π] → unsupported。
    let error = reparameterize_surface(&sphere(), [0.0, TAU], [-PI, PI]).unwrap_err();
    assert_eq!(error.code, "reparameterize.unsupported");
}
