//! R7：域查询/重参数化/Surface 周期接缝 的集成回归。
//!
//! 单测在 `reparam`/`surface`/`knot` 模块内；这里覆盖跨模块口径：
//! `Surface::natural_domain` ↔ `geom_nurbs::surface_domain` 一致、
//! 周期 NURBS 跨 seam 求值、trim 后的 PolyCurve 段域仍可重参数化。

use std::f64::consts::{FRAC_PI_2, TAU};

use geom_core::surface::{ExtrusionSurface, RevolutionSurface};
use geom_core::{Curve, LineCurve, NurbsCurve, Point3, PolyCurve, Surface, Vec3};

use geom_nurbs::{
    any_domain, domain_is_natural, evaluate_any, normalize_domain, reparameterize_curve,
    reparameterize_surface, surface_domain, surface_domain_is_natural,
};

fn line(start: Point3, end: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start,
        end,
    })
}

fn periodic_circle() -> NurbsCurve {
    let weight = std::f64::consts::FRAC_PI_4.cos();
    NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
        control_points: vec![
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(-1.0, 1.0, 0.0),
            Point3::new(-1.0, 0.0, 0.0),
            Point3::new(-1.0, -1.0, 0.0),
            Point3::new(0.0, -1.0, 0.0),
            Point3::new(1.0, -1.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        ],
        weights: vec![1.0, weight, 1.0, weight, 1.0, weight, 1.0, weight, 1.0],
        rational: true,
        closed: true,
        periodic: true,
    }
}

#[test]
fn surface_domain_query_matches_core_and_stays_consistent_after_reparameterize() {
    let revolution = Surface::Revolution(RevolutionSurface {
        curve: line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 2.0)),
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: None,
        v_domain: None,
    });
    // 两处查询同一个口径。
    assert_eq!(surface_domain(&revolution), revolution.natural_domain());
    assert_eq!(surface_domain(&revolution), Some(([0.0, TAU], [0.0, 1.0])));
    assert_eq!(revolution.periodic(), (true, false));
    assert_eq!(revolution.seam(), (Some(0.0), None));
    assert!(surface_domain_is_natural(&revolution));

    // 重参数化后域改为 [0,1]×[0,2]，周期/接缝事实不变。
    let mapped = reparameterize_surface(&revolution, [0.0, 1.0], [0.0, 2.0]).unwrap();
    assert_eq!(surface_domain(&mapped), Some(([0.0, 1.0], [0.0, 2.0])));
    assert_eq!(mapped.periodic(), (true, false));
    assert_eq!(mapped.seam(), (Some(0.0), None));
    assert!(!surface_domain_is_natural(&mapped));

    // 规整回默认域。
    let normalized = geom_nurbs::normalize_surface_domain(&mapped).unwrap();
    assert_eq!(surface_domain(&normalized), Some(([0.0, TAU], [0.0, 1.0])));
    assert!(surface_domain_is_natural(&normalized));
}

#[test]
fn extrusion_explicit_domain_maps_to_curve_parameter() {
    let extrusion = Surface::Extrusion(ExtrusionSurface {
        profile: line(Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)),
        vector: Vec3::X,
        u_domain: Some([0.0, 1.0]),
        v_domain: None,
    });
    assert_eq!(surface_domain(&extrusion), Some(([0.0, 1.0], [0.0, 1.0])));
    // 有限 u 域映射到 vector 比例：u=0.5 → 0.5·vector。
    let point = geom_nurbs::evaluate_surface(&extrusion, 0.5, 0.25).unwrap();
    assert!(point.distance_to(Point3::new(0.5, 0.25, 0.0)) <= 1e-12);
    // 重参数化 u 到 [0,2]：u=1 仍是 vector 的中点。
    let mapped = reparameterize_surface(&extrusion, [0.0, 2.0], [0.0, 1.0]).unwrap();
    let point = geom_nurbs::evaluate_surface(&mapped, 1.0, 0.25).unwrap();
    assert!(point.distance_to(Point3::new(0.5, 0.25, 0.0)) <= 1e-12);
}

#[test]
fn periodic_nurbs_curve_wraps_and_reparameterizes_across_seam() {
    let circle = Curve::Nurbs(periodic_circle());
    assert_eq!(any_domain(&circle), Some([0.0, 4.0]));
    assert!(circle.is_periodic());

    // seam（参数域起点）两侧连续。
    let before = evaluate_any(&circle, 4.0 - 1e-9).unwrap();
    let after = evaluate_any(&circle, 1e-9).unwrap();
    assert!(before.distance_to(after) <= 1e-6);

    // 重参数化到 [-1,3]：几何逐点不变，跨 seam 仍按新周期回绕。
    let mapped = reparameterize_curve(&circle, [-1.0, 3.0]).unwrap();
    assert_eq!(any_domain(&mapped), Some([-1.0, 3.0]));
    for step in 0..16 {
        let t = step as f64 * 0.25;
        let expected = evaluate_any(&circle, t).unwrap();
        let actual = evaluate_any(&mapped, t - 1.0).unwrap();
        assert!(actual.distance_to(expected) <= 1e-12, "t={t}");
    }
    // 新周期 4：t 与 t+4 同点。
    let a = evaluate_any(&mapped, -0.5).unwrap();
    let b = evaluate_any(&mapped, 3.5).unwrap();
    assert!(a.distance_to(b) <= 1e-12);
}

#[test]
fn trimmed_polycurve_segment_domains_survive_reparameterize_and_normalize() {
    // 父 PolyCurve 的段域被人为平移到 [3, 3+1+π/2]（模拟 trim 保留父参数）。
    let arc = Curve::Arc(geom_core::ArcCurve {
        reversed: false,
        center: Point3::new(1.0, 0.0, 0.0),
        radius: 1.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: FRAC_PI_2,
    });
    let polycurve = Curve::PolyCurve(
        PolyCurve::from_segments_with_domains(
            vec![line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)), arc],
            vec![[3.0, 4.0], [4.0, 4.0 + FRAC_PI_2]],
            Vec::new(),
            false,
        )
        .unwrap(),
    );
    assert!(!domain_is_natural(&polycurve));
    let normalized = normalize_domain(&polycurve).unwrap();
    assert!(domain_is_natural(&normalized));
    assert_eq!(any_domain(&normalized), Some([0.0, 1.0 + FRAC_PI_2]));

    // 归一前后求值点按参数映射一一对应（几何不变）。
    let before = any_domain(&polycurve).unwrap();
    for step in 0..=8 {
        let t = step as f64 / 8.0;
        let expected = evaluate_any(&polycurve, before[0] + t * (before[1] - before[0])).unwrap();
        let actual = evaluate_any(&normalized, t * (1.0 + FRAC_PI_2)).unwrap();
        assert!(actual.distance_to(expected) <= 1e-12, "step {step}");
    }
}
