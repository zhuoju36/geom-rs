//! M4.0 曲线-曲面求交测试：解析对拍、相切/端点、NURBS、错误路径与粗筛性能。
//!
//! 约定：解析对拍给出实测残差/参数误差，断言上界写死在测试里，便于回归定位。

use std::f64::consts::{FRAC_PI_4, PI, TAU};
use std::time::Instant;

use geom_core::curve::{ArcCurve, Curve, LineCurve, NurbsCurve, PolylineCurve};
use geom_core::surface::{
    ConeSurface, CylinderSurface, ExtrusionSurface, NurbsSurface, PlaneSurface, RevolutionSurface,
    SphereSurface, Surface, TorusSurface,
};
use geom_core::{Point3, Vec3};

use geom_nurbs::{
    arc_length, evaluate, evaluate_any, intersect_curve_surface, intersect_curve_surface_report,
    to_nurbs, IntersectError, IntersectOptions,
};

/* ───────────────────────────── 构造器 ───────────────────────────── */

fn options() -> IntersectOptions {
    IntersectOptions {
        tolerance: 1e-9,
        ..IntersectOptions::default()
    }
}

fn line_curve(start: Point3, end: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start,
        end,
    })
}

fn arc_curve(center: Point3, radius: f64, normal: Vec3, x_axis: Vec3, a: f64, b: f64) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center,
        radius,
        normal,
        x_axis,
        start_angle: a,
        end_angle: b,
    })
}

fn polyline_curve(points: Vec<Point3>) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points,
        closed: false,
    })
}

fn quadratic_bezier(points: [Point3; 3]) -> Curve {
    Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        control_points: points.to_vec(),
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    })
}

fn plane_z(height: f64) -> Surface {
    Surface::Plane(PlaneSurface {
        origin: Point3::new(0.0, 0.0, height),
        normal: Vec3::Z,
        x_axis: Vec3::X,
    })
}

fn cylinder_z(radius: f64) -> Surface {
    Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius,
    })
}

fn cylinder_x(radius: f64) -> Surface {
    Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::X,
        x_axis: Vec3::Z,
        radius,
    })
}

fn sphere(radius: f64) -> Surface {
    Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius,
    })
}

fn bilinear_patch() -> Surface {
    Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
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

fn rational_circle(radius: f64) -> NurbsCurve {
    let w = FRAC_PI_4.cos(); // √2/2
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
    NurbsCurve {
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
    }
}

/// 有理整圆沿 z 拉伸成圆柱面（u 方向有理圆，v 方向线性）。
fn rational_cylinder_surface(radius: f64, height: f64) -> Surface {
    let circle = rational_circle(radius);
    let weights = circle.weights.clone();
    let control_points: Vec<Vec<Point3>> = circle
        .control_points
        .iter()
        .map(|point| {
            vec![
                Point3::new(point.x, point.y, 0.0),
                Point3::new(point.x, point.y, height),
            ]
        })
        .collect();
    let weights_grid: Vec<Vec<f64>> = weights
        .iter()
        .map(|weight| vec![*weight, *weight])
        .collect();
    Surface::Nurbs(NurbsSurface {
        degree_u: 2,
        degree_v: 1,
        knots_u: circle.knots.clone(),
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points,
        weights: weights_grid,
        rational: true,
        periodic_u: true,
        periodic_v: false,
    })
}

/* ───────────────────────────── 直线-平面 ───────────────────────────── */

#[test]
fn line_plane_oblique_hits_at_known_parameters() {
    let curve = line_curve(Point3::new(0.2, 0.3, -1.0), Point3::new(0.2, 0.3, 1.0));
    let hits = intersect_curve_surface(&curve, &plane_z(0.0), &options()).unwrap();
    assert_eq!(hits.len(), 1, "hits = {hits:?}");
    let hit = hits[0];
    assert!((hit.t - 0.5).abs() < 1e-10, "t = {}", hit.t);
    assert!((hit.u - 0.2).abs() < 1e-10, "u = {}", hit.u);
    assert!((hit.v - 0.3).abs() < 1e-10, "v = {}", hit.v);
    assert!(hit.residual < 1e-12, "residual = {}", hit.residual);
    assert!(hit.transverse);
    assert!(hit.point.approx_eq(Point3::new(0.2, 0.3, 0.0), 1e-10));
    println!(
        "line-plane: t={:.15} u={:.15} v={:.15} residual={:.3e}",
        hit.t, hit.u, hit.v, hit.residual
    );
}

#[test]
fn line_plane_parallel_returns_no_hits() {
    let curve = line_curve(Point3::new(-2.0, 0.0, 1.0), Point3::new(2.0, 0.0, 1.0));
    let report = intersect_curve_surface_report(&curve, &plane_z(0.0), &options()).unwrap();
    assert!(report.hits.is_empty(), "hits = {:?}", report.hits);
    assert!(
        report.warnings.is_empty(),
        "warnings = {:?}",
        report.warnings
    );
}

#[test]
fn line_plane_coplanar_warns_without_fake_hits() {
    let curve = line_curve(Point3::new(-1.0, -2.0, 0.0), Point3::new(1.0, 0.5, 0.0));
    let report = intersect_curve_surface_report(&curve, &plane_z(0.0), &options()).unwrap();
    assert!(
        report.hits.is_empty(),
        "共面直线不应伪造交点: {:?}",
        report.hits
    );
    assert_eq!(report.warnings.len(), 1);
    assert!(
        report.warnings[0].contains("重合"),
        "warning = {}",
        report.warnings[0]
    );
}

#[test]
fn line_plane_endpoint_hit_is_reported() {
    let curve = line_curve(Point3::new(0.0, 0.0, 1.0), Point3::new(0.0, 0.0, 0.0));
    let hits = intersect_curve_surface(&curve, &plane_z(0.0), &options()).unwrap();
    assert_eq!(hits.len(), 1, "hits = {hits:?}");
    assert!((hits[0].t - 1.0).abs() < 1e-9, "t = {}", hits[0].t);
    assert!(hits[0].point.approx_eq(Point3::ORIGIN, 1e-9));
    assert!(hits[0].transverse);
}

/* ───────────────────────────── 直线-圆柱/球/圆环 ───────────────────────────── */

#[test]
fn line_cylinder_two_hits() {
    let curve = line_curve(Point3::new(-2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
    let hits = intersect_curve_surface(&curve, &cylinder_z(1.0), &options()).unwrap();
    assert_eq!(hits.len(), 2, "hits = {hits:?}");
    let xs: Vec<f64> = hits.iter().map(|hit| hit.point.x).collect();
    assert!((xs[0] + 1.0).abs() < 1e-9, "xs = {xs:?}");
    assert!((xs[1] - 1.0).abs() < 1e-9, "xs = {xs:?}");
    for hit in &hits {
        assert!(hit.residual < 1e-9);
        assert!((hit.point.to_vec3().y).abs() < 1e-9);
        assert!(hit.transverse);
        let radius = (hit.point.x * hit.point.x + hit.point.y * hit.point.y).sqrt();
        assert!((radius - 1.0).abs() < 1e-9, "radius = {radius}");
    }
    assert!((hits[0].u - PI).abs() < 1e-8, "u = {}", hits[0].u);
    assert!((hits[1].u - 0.0).abs() < 1e-8 || (hits[1].u - TAU).abs() < 1e-8);
}

#[test]
fn line_sphere_zero_one_two_hits() {
    // 0：偏置 2 > 半径 1。
    let offset = line_curve(Point3::new(-2.0, 2.0, 0.0), Point3::new(2.0, 2.0, 0.0));
    let hits = intersect_curve_surface(&offset, &sphere(1.0), &options()).unwrap();
    assert!(hits.is_empty(), "hits = {hits:?}");

    // 1：切于 (0,1,0)，标 non-transverse。
    let tangent = line_curve(Point3::new(-2.0, 1.0, 0.0), Point3::new(2.0, 1.0, 0.0));
    let hits = intersect_curve_surface(&tangent, &sphere(1.0), &options()).unwrap();
    assert_eq!(hits.len(), 1, "tangent hits = {hits:?}");
    assert!(hits[0].point.approx_eq(Point3::new(0.0, 1.0, 0.0), 1e-7));
    assert!(!hits[0].transverse, "切点必须标 non-transverse");
    assert!(hits[0].residual < 1e-9);

    // 2：穿心。
    let through = line_curve(Point3::new(-2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
    let hits = intersect_curve_surface(&through, &sphere(1.0), &options()).unwrap();
    assert_eq!(hits.len(), 2, "hits = {hits:?}");
    let (mut seen_pos, mut seen_neg) = (false, false);
    for hit in &hits {
        assert!((hit.point.to_vec3().length() - 1.0).abs() < 1e-9);
        assert!(hit.point.y.abs() < 1e-9 && hit.point.z.abs() < 1e-9);
        assert!(hit.transverse);
        if (hit.point.x - 1.0).abs() < 1e-9 {
            seen_pos = true;
        } else if (hit.point.x + 1.0).abs() < 1e-9 {
            seen_neg = true;
        }
    }
    assert!(seen_pos && seen_neg, "应同时命中 x=±1：{hits:?}");
}

#[test]
fn arc_cylinder_two_known_hits() {
    // 圆弧在 z=0 平面、半径 2：与半径 1、轴为 X 的圆柱交于 θ=π/6、5π/6。
    let curve = arc_curve(Point3::ORIGIN, 2.0, Vec3::Z, Vec3::X, 0.0, PI);
    let hits = intersect_curve_surface(&curve, &cylinder_x(1.0), &options()).unwrap();
    assert_eq!(hits.len(), 2, "hits = {hits:?}");
    let expected = 3.0_f64.sqrt();
    let (mut seen_pos, mut seen_neg) = (false, false);
    for hit in &hits {
        assert!((hit.point.y - 1.0).abs() < 1e-8, "point = {:?}", hit.point);
        assert!(
            (hit.point.x.abs() - expected).abs() < 1e-8,
            "x = {}",
            hit.point.x
        );
        if (hit.point.x - expected).abs() < 1e-8 {
            seen_pos = true;
        } else if (hit.point.x + expected).abs() < 1e-8 {
            seen_neg = true;
        }
        assert!(hit.point.z.abs() < 1e-9);
        assert!(hit.residual < 1e-9);
        assert!(hit.transverse);
    }
    assert!(seen_pos && seen_neg, "应同时命中 ±√3：{hits:?}");
    println!(
        "arc-cylinder hits: ({:.12},{:.12}) ({:.12},{:.12})",
        hits[0].point.x, hits[0].point.y, hits[1].point.x, hits[1].point.y
    );
}

#[test]
fn line_torus_four_hits() {
    let torus = Surface::Torus(TorusSurface {
        center: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: 2.0,
        minor_radius: 0.5,
    });
    let curve = line_curve(Point3::new(-5.0, 0.0, 0.0), Point3::new(5.0, 0.0, 0.0));
    let hits = intersect_curve_surface(&curve, &torus, &options()).unwrap();
    assert_eq!(hits.len(), 4, "hits = {hits:?}");
    let expected = [-2.5, -1.5, 1.5, 2.5];
    for (hit, value) in hits.iter().zip(expected.iter()) {
        assert!((hit.point.x - value).abs() < 1e-7, "x = {}", hit.point.x);
        assert!(hit.point.y.abs() < 1e-7 && hit.point.z.abs() < 1e-7);
    }
}

/* ───────────────────────────── 圆锥/旋转/拉伸 ───────────────────────────── */

#[test]
fn line_cone_two_hits() {
    let cone = Surface::Cone(ConeSurface {
        apex: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        half_angle: PI / 4.0,
    });
    let curve = line_curve(Point3::new(-2.0, 0.0, 1.0), Point3::new(2.0, 0.0, 1.0));
    let hits = intersect_curve_surface(&curve, &cone, &options()).unwrap();
    assert_eq!(hits.len(), 2, "hits = {hits:?}");
    let (mut seen_pos, mut seen_neg) = (false, false);
    for hit in &hits {
        assert!(
            (hit.point.x.abs() - 1.0).abs() < 1e-8,
            "x = {}",
            hit.point.x
        );
        if (hit.point.x - 1.0).abs() < 1e-8 {
            seen_pos = true;
        } else if (hit.point.x + 1.0).abs() < 1e-8 {
            seen_neg = true;
        }
        assert!((hit.v - 1.0).abs() < 1e-8, "v = {}", hit.v);
    }
    assert!(seen_pos && seen_neg, "应同时命中 x=±1：{hits:?}");
}

#[test]
fn line_revolution_surface_two_hits() {
    let profile = line_curve(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 2.0));
    let surface = Surface::Revolution(RevolutionSurface {
        curve: profile,
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: None,
        v_domain: None,
    });
    let curve = line_curve(Point3::new(-2.0, 0.0, 1.0), Point3::new(2.0, 0.0, 1.0));
    let hits = intersect_curve_surface(&curve, &surface, &options()).unwrap();
    assert_eq!(hits.len(), 2, "hits = {hits:?}");
    let (mut seen_pos, mut seen_neg) = (false, false);
    for hit in &hits {
        assert!((hit.point.x.abs() - 1.0).abs() < 1e-8);
        assert!((hit.point.z - 1.0).abs() < 1e-8, "z = {}", hit.point.z);
        if (hit.point.x - 1.0).abs() < 1e-8 {
            seen_pos = true;
        } else if (hit.point.x + 1.0).abs() < 1e-8 {
            seen_neg = true;
        }
    }
    assert!(seen_pos && seen_neg, "应同时命中 x=±1：{hits:?}");
}

#[test]
fn line_extrusion_surface_hits_in_parameter_domain() {
    let profile = line_curve(Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0));
    let surface = Surface::Extrusion(ExtrusionSurface {
        profile,
        vector: Vec3::X,
        u_domain: None,
        v_domain: None,
    });
    let curve = line_curve(Point3::new(0.5, 0.5, -1.0), Point3::new(0.5, 0.5, 1.0));
    let hits = intersect_curve_surface(&curve, &surface, &options()).unwrap();
    assert_eq!(hits.len(), 1, "hits = {hits:?}");
    assert!((hits[0].u - 0.5).abs() < 1e-8, "u = {}", hits[0].u);
    assert!((hits[0].v - 0.5).abs() < 1e-8, "v = {}", hits[0].v);
}

/* ───────────────────────────── NURBS 曲线-NURBS 曲面 ───────────────────────────── */

#[test]
fn quadratic_bezier_hits_bilinear_nurbs_surface() {
    // z(t) = 2t - 1 → 交 z=0 于 t=0.5，x=0.5；曲面参数 (u,v)=(0.5,0)。
    let curve = quadratic_bezier([
        Point3::new(0.0, 0.0, -1.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 0.0, 1.0),
    ]);
    let hits = intersect_curve_surface(&curve, &bilinear_patch(), &options()).unwrap();
    assert_eq!(hits.len(), 1, "hits = {hits:?}");
    let hit = hits[0];
    assert!((hit.t - 0.5).abs() < 1e-9, "t = {:.15}", hit.t);
    assert!((hit.u - 0.5).abs() < 1e-9, "u = {:.15}", hit.u);
    assert!(hit.v.abs() < 1e-9, "v = {:.15}", hit.v);
    assert!(hit.residual < 1e-10, "residual = {:.3e}", hit.residual);
    assert!(hit.transverse);
}

#[test]
fn line_hits_rational_nurbs_cylinder_at_known_parameters() {
    let surface = rational_cylinder_surface(1.0, 2.0);
    let curve = line_curve(Point3::new(-2.0, 0.0, 1.0), Point3::new(2.0, 0.0, 1.0));
    let hits = intersect_curve_surface(&curve, &surface, &options()).unwrap();
    assert_eq!(hits.len(), 2, "hits = {hits:?}");
    let mut x_values: Vec<f64> = hits.iter().map(|hit| hit.point.x).collect();
    x_values.sort_by(f64::total_cmp);
    assert!((x_values[0] + 1.0).abs() < 1e-7, "x = {x_values:?}");
    assert!((x_values[1] - 1.0).abs() < 1e-7, "x = {x_values:?}");
    for hit in &hits {
        assert!((hit.v - 0.5).abs() < 1e-7, "v = {:.15}", hit.v);
        assert!(hit.residual < 1e-8);
    }
    let u_values: Vec<f64> = hits.iter().map(|hit| hit.u).collect();
    let has_zero = u_values
        .iter()
        .any(|u| u.abs() < 1e-6 || (*u - TAU).abs() < 1e-6);
    let has_two = u_values.iter().any(|u| (*u - 2.0).abs() < 1e-6);
    assert!(has_zero && has_two, "u = {u_values:?}");
}

#[test]
fn polyline_curve_crosses_plane() {
    let curve = polyline_curve(vec![
        Point3::new(-1.0, 0.0, 1.0),
        Point3::new(1.0, 0.0, -1.0),
    ]);
    let hits = intersect_curve_surface(&curve, &plane_z(0.0), &options()).unwrap();
    assert_eq!(hits.len(), 1, "hits = {hits:?}");
    assert!(hits[0].point.approx_eq(Point3::ORIGIN, 1e-9));
    assert!((hits[0].t - 0.5).abs() < 1e-9);
}

/* ───────────────────────────── 相切 ───────────────────────────── */

#[test]
fn quadratic_bezier_tangent_to_plane() {
    // z(t) = (2t-1)^2，在 t=0.5 与 z=0 相切；(x,y)=(0.5,0)。
    let curve = quadratic_bezier([
        Point3::new(0.0, 0.0, 1.0),
        Point3::new(0.5, 0.0, -1.0),
        Point3::new(1.0, 0.0, 1.0),
    ]);
    let report = intersect_curve_surface_report(&curve, &plane_z(0.0), &options()).unwrap();
    assert_eq!(report.hits.len(), 1, "hits = {:?}", report.hits);
    let hit = report.hits[0];
    assert!((hit.t - 0.5).abs() < 1e-7, "t = {:.15}", hit.t);
    assert!(hit.point.approx_eq(Point3::new(0.5, 0.0, 0.0), 1e-6));
    assert!(!hit.transverse, "切点必须 transverse=false");
    assert!(hit.residual < 1e-9, "residual = {:.3e}", hit.residual);
    println!(
        "tangent bezier: t={:.15} point={:?} residual={:.3e} transverse={}",
        hit.t, hit.point, hit.residual, hit.transverse
    );
}

/* ───────────────────────────── 精度 ───────────────────────────── */

#[test]
fn precision_residual_and_parameter_error() {
    // 斜交直线穿过平面：解析解 t=0.4、u=0.3、v=-0.2。
    let curve = line_curve(Point3::new(0.1, -0.5, 0.7), Point3::new(0.6, 0.25, -0.7));
    let hits = intersect_curve_surface(&curve, &plane_z(0.0), &options()).unwrap();
    assert_eq!(hits.len(), 1);
    let hit = hits[0];
    let expected_t = 0.7 / 1.4;
    assert!(
        (hit.t - expected_t).abs() < 1e-8,
        "t error = {}",
        (hit.t - expected_t).abs()
    );
    let point = evaluate_any(&curve, hit.t).unwrap();
    assert!(
        (point - hit.point).length() < 1e-12,
        "point error = {}",
        (point - hit.point).length()
    );
    let surface = plane_z(0.0);
    let surface_point = geom_nurbs::evaluate_surface(&surface, hit.u, hit.v).unwrap();
    let residual = hit.point.distance_to(surface_point);
    assert!(residual < 1e-9, "residual = {residual:.3e}");
    println!(
        "precision: residual={:.3e} t_err={:.3e}",
        residual,
        (hit.t - expected_t).abs()
    );
}

/* ───────────────────────────── 错误路径 ───────────────────────────── */

#[test]
fn invalid_curve_and_options_produce_errors() {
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
    match intersect_curve_surface(&bad, &plane_z(0.0), &options()) {
        Err(IntersectError::Curve(_)) => {}
        other => panic!("期望 Curve 错误，实际 {other:?}"),
    }
    let curve = line_curve(Point3::new(0.0, 0.0, -1.0), Point3::new(0.0, 0.0, 1.0));
    let bad_options = IntersectOptions {
        tolerance: 0.0,
        ..IntersectOptions::default()
    };
    match intersect_curve_surface(&curve, &plane_z(0.0), &bad_options) {
        Err(IntersectError::InvalidOptions(_)) => {}
        other => panic!("期望 InvalidOptions，实际 {other:?}"),
    }

    let broken_plane = Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::ZERO,
        x_axis: Vec3::X,
    });
    match intersect_curve_surface(&curve, &broken_plane, &options()) {
        Err(IntersectError::Surface(_)) => {}
        other => panic!("期望 Surface 错误，实际 {other:?}"),
    }
}

/* ───────────────────────────── 转换器 ───────────────────────────── */

#[test]
fn arc_conversion_matches_analytic_radius_and_length() {
    let arc = arc_curve(Point3::new(1.0, 2.0, 3.0), 1.5, Vec3::Z, Vec3::X, 0.3, 2.4);
    let nurbs = to_nurbs(&arc).unwrap();
    assert!(nurbs.rational);
    for step in 0..=40 {
        let t = nurbs.knots[nurbs.degree]
            + (nurbs.knots[nurbs.control_points.len()] - nurbs.knots[nurbs.degree]) * step as f64
                / 40.0;
        let point = evaluate(&nurbs, t).unwrap();
        let radius = (point - Point3::new(1.0, 2.0, 3.0)).length();
        assert!((radius - 1.5).abs() < 1e-12, "radius = {radius}");
        assert!((point.z - 3.0).abs() < 1e-12);
    }
    let length = arc_length(&nurbs, 1e-12).unwrap();
    let expected = 1.5 * (2.4 - 0.3);
    assert!((length - expected).abs() < 1e-11, "length = {length}");
}

/* ───────────────────────────── 性能（1k 候选） ───────────────────────────── */

#[test]
fn performance_one_thousand_candidates() {
    // 折线曲线 200 段，每段穿过 z=0 的 NURBS 双线性面片；BVH 粗筛产生
    // 约 1.5k 候选（≥1k），用来观察「网格 + BVH + Newton」整条链路的耗时。
    let segments = 200usize;
    let mut points = Vec::with_capacity(segments + 1);
    for index in 0..=segments {
        let x = index as f64 / segments as f64;
        let z = if index % 2 == 0 { -1.0 } else { 1.0 };
        points.push(Point3::new(x, 0.5, z));
    }
    let curve = polyline_curve(points);
    let start = Instant::now();
    let report = intersect_curve_surface_report(&curve, &bilinear_patch(), &options()).unwrap();
    let elapsed = start.elapsed();
    assert!(
        report.candidates >= 1000,
        "候选数 {} 不足 1k，基准失去意义",
        report.candidates
    );
    assert_eq!(
        report.hits.len(),
        segments,
        "hits = {}, candidates = {}",
        report.hits.len(),
        report.candidates
    );
    println!(
        "perf(1k+ candidates): candidates={} hits={} elapsed={:?}",
        report.candidates,
        report.hits.len(),
        elapsed
    );
    let budget = if cfg!(debug_assertions) { 15.0 } else { 1.0 };
    assert!(
        elapsed.as_secs_f64() < budget,
        "1k 候选耗时 {elapsed:?} 超过 {budget} s"
    );
}

#[test]
fn performance_typical_single_pairs_under_10ms() {
    // 典型单对曲线-曲面：解析平面/圆柱/球各跑 100 次，取最优。
    let cases: Vec<(&str, Curve, Surface)> = vec![
        (
            "line-plane",
            line_curve(Point3::new(0.2, 0.3, -1.0), Point3::new(0.2, 0.3, 1.0)),
            plane_z(0.0),
        ),
        (
            "line-cylinder",
            line_curve(Point3::new(-2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)),
            cylinder_z(1.0),
        ),
        (
            "line-sphere",
            line_curve(Point3::new(-2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)),
            sphere(1.0),
        ),
    ];
    let budget = if cfg!(debug_assertions) { 0.1 } else { 0.01 };
    for (name, curve, surface) in cases {
        let iterations = 100;
        let start = Instant::now();
        let mut best = f64::INFINITY;
        for _ in 0..iterations {
            let one = Instant::now();
            let hits = intersect_curve_surface(&curve, &surface, &options()).unwrap();
            best = best.min(one.elapsed().as_secs_f64());
            assert!(!hits.is_empty(), "{name} 应有交点");
        }
        let average = start.elapsed().as_secs_f64() / f64::from(iterations);
        println!(
            "perf typical {name}: avg = {:.3} ms, best = {:.3} ms",
            average * 1000.0,
            best * 1000.0
        );
        // 取单次最优值并区分 debug/release 阈值，规避 debug 构建及测试并发抖动；release 实测
        // 见 docs/m4a-report.md（直线-平面 0.014 ms、圆柱 0.94 ms、球 0.37 ms）。
        assert!(
            best < budget,
            "{name} 单次最优 {:.3} ms 超过 {:.1} ms",
            best * 1000.0,
            budget * 1000.0
        );
    }
}
