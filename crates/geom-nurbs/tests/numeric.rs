//! geom-nurbs 数值测试：解析对拍、差商、弧长/面积、折线、投影、分裂/求交。
//!
//! 约定：解析对拍误差写到注释里；所有断言给出实际差值，便于回归定位。

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use geom_core::surface::{
    ConeSurface, CylinderSurface, ExtrusionSurface, NurbsSurface, PlaneSurface, RevolutionSurface,
    SphereSurface, Surface, TorusSurface,
};
use geom_core::{Curve, NurbsCurve, Point3, PolylineCurve, Vec3};

use geom_nurbs::curve::{derivatives_any, is_closed};
use geom_nurbs::intersect::intersection_parameters;
use geom_nurbs::knot::{endpoints, insert_knot};
use geom_nurbs::surface::normalize_parameters;
use geom_nurbs::{
    adaptive_polyline, arc_length, closest_point, curve_domain, derivatives, evaluate,
    insert_knot_times, intersect_curves, split, surface_derivatives, surface_normal, CurvePolyline,
    IntersectionOptions, NurbsResult, PolylineOptions, ProjectionOptions,
};

/* ───────────────────────── 构造器 ───────────────────────── */

fn line(start: Point3, end: Point3) -> NurbsCurve {
    NurbsCurve {
        reversed: false,
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![start, end],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    }
}

fn rational_circle(radius: f64) -> NurbsCurve {
    let w = std::f64::consts::FRAC_PI_4.cos(); // √2/2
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

fn bilinear_surface() -> NurbsSurface {
    NurbsSurface {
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
    }
}

/* ───────────────────────── 曲线求值/导数 ───────────────────────── */

#[test]
fn line_evaluation_derivative_and_length() {
    let curve = line(Point3::new(1.0, 2.0, 3.0), Point3::new(4.0, 6.0, 3.0));
    let point = evaluate(&curve, 0.25).unwrap();
    assert!((point - Point3::new(1.75, 3.0, 3.0)).length() < 1e-15);
    let ders = derivatives(&curve, 0.5, 2).unwrap();
    assert!((ders[1] - Vec3::new(3.0, 4.0, 0.0)).length() < 1e-14);
    assert!(ders[2].length() < 1e-14);
    let length = arc_length(&curve, 1e-13).unwrap();
    assert!((length - 5.0).abs() < 1e-13, "length = {length}");
}

#[test]
fn rational_circle_matches_cos_sin_to_1e_12() {
    let radius = 2.0;
    let curve = rational_circle(radius);
    // 四次有理二次弧的解析参数映射：tan(θ/2)=Y/(D+X)；用它独立算期望点。
    for (span, start_angle) in (0..4)
        .map(|index| (index, index as f64 * FRAC_PI_2))
        .collect::<Vec<_>>()
    {
        for step in 0..=16 {
            let t = step as f64 / 16.0;
            let w = std::f64::consts::FRAC_PI_4.cos();
            let (x, y, d) = {
                let one_minus = 1.0 - t;
                let x = one_minus * one_minus + 2.0 * w * t * one_minus;
                let y = 2.0 * w * t * one_minus + t * t;
                let d = one_minus * one_minus + 2.0 * w * t * one_minus + t * t;
                (x, y, d)
            };
            let theta = start_angle + 2.0 * (y / (d + x)).atan();
            let expected = Point3::new(radius * theta.cos(), radius * theta.sin(), 0.0);
            let parameter = span as f64 + t;
            let actual = evaluate(&curve, parameter).unwrap();
            let error = (actual - expected).length();
            assert!(
                error < 1e-12,
                "span={span} t={t}: error={error}, actual={actual:?}"
            );
            // 半径恰好等于 r（有理圆的关键性质）。
            assert!(
                (actual.to_vec3().length() - radius).abs() < 1e-12,
                "radius error = {}",
                (actual.to_vec3().length() - radius).abs()
            );
        }
    }
}

#[test]
fn rational_circle_known_quarter_points() {
    let curve = rational_circle(1.0);
    let expected = [
        (0.0, Point3::new(1.0, 0.0, 0.0)),
        (1.0, Point3::new(0.0, 1.0, 0.0)),
        (2.0, Point3::new(-1.0, 0.0, 0.0)),
        (3.0, Point3::new(0.0, -1.0, 0.0)),
        (4.0, Point3::new(1.0, 0.0, 0.0)),
    ];
    for (parameter, target) in expected {
        let actual = evaluate(&curve, parameter).unwrap();
        assert!(
            (actual - target).length() < 1e-12,
            "u={parameter}: {actual:?} != {target:?}"
        );
    }
    // 参数 0.5 处是 45° 点，验证有理二次弧的中点性质。
    let middle = evaluate(&curve, 0.5).unwrap();
    assert!(
        (middle
            - Point3::new(
                std::f64::consts::FRAC_PI_4.cos(),
                std::f64::consts::FRAC_PI_4.cos(),
                0.0
            ))
        .length()
            < 1e-12,
        "{middle:?}"
    );
}

#[test]
fn rational_circle_derivatives_match_finite_difference() {
    let curve = rational_circle(1.5);
    let h = 1e-4;
    for parameter in [0.1, 0.37, 0.9, 1.4, 2.2, 3.7] {
        let ders = derivatives(&curve, parameter, 2).unwrap();
        let plus = evaluate(&curve, parameter + h).unwrap();
        let minus = evaluate(&curve, parameter - h).unwrap();
        let finite_first = (plus - minus) / (2.0 * h);
        assert!(
            (ders[1] - finite_first).length() < 5e-8,
            "first derivative at {parameter}: {} vs {}",
            ders[1],
            finite_first
        );
        let second_finite = (plus.to_vec3() - ders[0] * 2.0 + minus.to_vec3()) / (h * h);
        assert!(
            (ders[2] - second_finite).length() < 1e-6,
            "second derivative at {parameter}: {} vs {}",
            ders[2],
            second_finite
        );
    }
}

#[test]
fn rational_circle_arc_length_is_two_pi_r() {
    let radius = 3.0;
    let curve = rational_circle(radius);
    let length = arc_length(&curve, 1e-12).unwrap();
    let expected = TAU * radius;
    println!(
        "circle arc length: actual={length:.15}, expected={expected:.15}, error={:.3e}",
        (length - expected).abs()
    );
    assert!(
        (length - expected).abs() < 1e-12,
        "length = {length}, expected = {expected}"
    );
}

#[test]
fn periodic_circle_wraps_parameter() {
    let curve = rational_circle(1.0);
    let direct = evaluate(&curve, 1.25).unwrap();
    for wrapped in [-2.75, 5.25, 9.25] {
        let actual = evaluate(&curve, wrapped).unwrap();
        assert!(
            (actual - direct).length() < 1e-12,
            "u={wrapped}: {actual:?} != {direct:?}"
        );
    }
}

/* ───────────────────────── 最近点/折线化 ───────────────────────── */

#[test]
fn closest_point_on_circle() {
    let curve = rational_circle(2.0);
    let target = Point3::new(3.0, 0.0, 0.0);
    let projection = closest_point(&curve, target, ProjectionOptions::default()).unwrap();
    // 最近点是 (2,0,0)，参数 0 或 4（周期等价）。
    assert!((projection.distance - 1.0).abs() < 1e-10);
    let expected = Point3::new(2.0, 0.0, 0.0);
    assert!((projection.point - expected).length() < 1e-10);
    let wrapped = projection.parameter.rem_euclid(4.0);
    assert!(wrapped < 1e-6 || (4.0 - wrapped) < 1e-6);
}

#[test]
fn closest_point_on_segment() {
    let curve = line(Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
    let projection = closest_point(
        &curve,
        Point3::new(0.4, 3.0, 0.0),
        ProjectionOptions::default(),
    )
    .unwrap();
    assert!((projection.parameter - 0.2).abs() < 1e-10);
    assert!((projection.distance - 3.0).abs() < 1e-12);
}

#[test]
fn adaptive_polyline_respects_chord_tolerance() {
    let curve = rational_circle(1.0);
    let options = PolylineOptions {
        chord_tolerance: 1e-3,
        angle_tolerance: 0.2,
        max_depth: 24,
        min_segments: 1,
    };
    let polyline = adaptive_polyline(&curve, options).unwrap();
    assert!(polyline.len() >= 16, "segment count = {}", polyline.len());
    // 在曲线上密集采样，检查到折线的距离不超过容差（留 20% 余量）。
    let mut worst = 0.0_f64;
    for step in 0..=4000 {
        let parameter = 4.0 * step as f64 / 4000.0;
        let point = evaluate(&curve, parameter).unwrap();
        worst = worst.max(distance_to_polyline(point, &polyline));
    }
    assert!(worst <= 1.2e-3, "worst deviation = {worst}");
    assert!(
        (polyline.length() - TAU).abs() < 1e-3,
        "length err = {}",
        (polyline.length() - TAU).abs()
    );
}

#[test]
fn adaptive_polyline_keeps_endpoints() {
    let curve = rational_circle(1.5);
    let polyline = adaptive_polyline(
        &curve,
        PolylineOptions {
            chord_tolerance: 1e-2,
            ..PolylineOptions::default()
        },
    )
    .unwrap();
    assert_eq!(polyline.parameters.len(), polyline.points.len());
    let start = evaluate(&curve, 0.0).unwrap();
    let end = evaluate(&curve, 4.0).unwrap();
    assert!((polyline.points[0] - start).length() < 1e-12);
    assert!((*polyline.points.last().unwrap() - end).length() < 1e-12);
}

fn distance_to_polyline(point: Point3, polyline: &CurvePolyline) -> f64 {
    let mut best = f64::INFINITY;
    for pair in polyline.points.windows(2) {
        best = best.min(point_segment_distance(point, pair[0], pair[1]));
    }
    best
}

fn point_segment_distance(point: Point3, a: Point3, b: Point3) -> f64 {
    let direction = b - a;
    let denominator = direction.dot(direction);
    if denominator <= 0.0 {
        return point.distance_to(a);
    }
    let t = ((point - a).dot(direction) / denominator).clamp(0.0, 1.0);
    point.distance_to(a + direction * t)
}

/* ───────────────────────── 结点插入/分裂 ───────────────────────── */

#[test]
fn knot_insertion_preserves_geometry() {
    let curve = rational_circle(1.25);
    let inserted = insert_knot_times(&curve, 0.25, 2).unwrap();
    assert_eq!(
        inserted.control_points.len(),
        curve.control_points.len() + 2
    );
    assert_eq!(inserted.knots.len(), curve.knots.len() + 2);
    let [start, end] = curve_domain(&curve).unwrap();
    let [inserted_start, inserted_end] = curve_domain(&inserted).unwrap();
    assert!((start - inserted_start).abs() < 1e-14);
    assert!((end - inserted_end).abs() < 1e-14);
    for step in 0..=200 {
        let parameter = start + (end - start) * step as f64 / 200.0;
        let a = evaluate(&curve, parameter).unwrap();
        let b = evaluate(&inserted, parameter).unwrap();
        assert!((a - b).length() < 1e-12);
    }
}

#[test]
fn split_preserves_geometry_and_length() {
    let curve = rational_circle(2.5);
    let (left, right) = split(&curve, 1.5).unwrap();
    assert!(curve_domain(&left).unwrap()[1] <= 1.5 + 1e-12);
    assert!(curve_domain(&right).unwrap()[0] >= 1.5 - 1e-12);
    for step in 0..=100 {
        let parameter = 0.0 + 1.5 * step as f64 / 100.0;
        let a = evaluate(&curve, parameter).unwrap();
        let b = evaluate(&left, parameter).unwrap();
        assert!((a - b).length() < 1e-11);
    }
    for step in 0..=100 {
        let parameter = 1.5 + 2.5 * step as f64 / 100.0;
        let a = evaluate(&curve, parameter).unwrap();
        let b = evaluate(&right, parameter).unwrap();
        assert!((a - b).length() < 1e-11);
    }
    let total = arc_length(&left, 1e-12).unwrap() + arc_length(&right, 1e-12).unwrap();
    assert!((total - TAU * 2.5).abs() < 1e-11, "total = {total}");
}

#[test]
fn split_at_existing_knot_keeps_rational_geometry() {
    // 参数 2 已是二重结点（= degree），分裂不需要再插入。
    let curve = rational_circle(1.0);
    let (left, right) = split(&curve, 2.0).unwrap();
    assert!(left.rational && right.rational);
    assert_eq!(left.weights.len(), left.control_points.len());
    assert_eq!(right.weights.len(), right.control_points.len());
    for step in 0..=100 {
        let parameter = 2.0 * step as f64 / 100.0;
        let point = evaluate(&left, parameter).unwrap();
        assert!((point.to_vec3().length() - 1.0).abs() < 1e-12);
    }
    for step in 0..=100 {
        let parameter = 2.0 + 2.0 * step as f64 / 100.0;
        let point = evaluate(&right, parameter).unwrap();
        assert!((point.to_vec3().length() - 1.0).abs() < 1e-12);
    }
}

/* ───────────────────────── 曲面求值/偏导/面积 ───────────────────────── */

#[test]
fn plane_evaluation_partials_normal_and_area() {
    let surface = Surface::Plane(PlaneSurface {
        origin: Point3::new(1.0, -2.0, 3.0),
        normal: Vec3::Z,
        x_axis: Vec3::X,
    });
    let partials = surface_derivatives(&surface, 2.0, -1.5).unwrap();
    assert!((partials.point - Point3::new(3.0, -3.5, 3.0)).length() < 1e-15);
    assert!((partials.du - Vec3::X).length() < 1e-15);
    assert!((partials.dv - Vec3::Y).length() < 1e-15);
    let normal = surface_normal(&surface, 0.0, 0.0).unwrap().unwrap();
    assert!((normal - Vec3::Z).length() < 1e-15);
    let area = geom_nurbs::area(&surface, Some([0.0, 2.0]), Some([0.0, 3.0]), 1e-12).unwrap();
    assert!((area - 6.0).abs() < 1e-12, "area = {area}");
}

#[test]
fn bilinear_nurbs_surface_matches_bilinear_formula() {
    let nurbs = bilinear_surface();
    let surface = Surface::Nurbs(nurbs);
    for (u, v) in [(0.0, 0.0), (0.25, 0.75), (1.0, 1.0), (0.5, 0.5)] {
        let point = geom_nurbs::evaluate_surface(&surface, u, v).unwrap();
        let expected = Point3::new(u, v, 0.0);
        assert!((point - expected).length() < 1e-14);
        let partials = surface_derivatives(&surface, u, v).unwrap();
        assert!((partials.du - Vec3::X).length() < 1e-14);
        assert!((partials.dv - Vec3::Y).length() < 1e-14);
    }
    let area = geom_nurbs::area(&surface, None, None, 1e-12).unwrap();
    assert!((area - 1.0).abs() < 1e-12, "area = {area}");
}

#[test]
fn sphere_area_and_normal_match_analytic() {
    let surface = Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius: 2.0,
    });
    let area = geom_nurbs::area(&surface, None, None, 1e-10).unwrap();
    let expected = 4.0 * PI * 4.0;
    println!(
        "sphere area: actual={area:.12}, expected={expected:.12}, rel={:.3e}",
        (area - expected).abs() / expected
    );
    assert!(
        (area - expected).abs() / expected < 1e-10,
        "area = {area}, expected = {expected}"
    );
    let normal = surface_normal(&surface, 0.0, 0.0).unwrap().unwrap();
    assert!((normal - Vec3::X).length() < 1e-12);
    let normal = surface_normal(&surface, 1.0, 0.0).unwrap().unwrap();
    assert!((normal - Vec3::new(1.0f64.cos(), 1.0f64.sin(), 0.0)).length() < 1e-12);
}

#[test]
fn torus_area_matches_analytic() {
    let major = 3.0;
    let minor = 0.5;
    let surface = Surface::Torus(TorusSurface {
        center: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: major,
        minor_radius: minor,
    });
    let area = geom_nurbs::area(&surface, None, None, 1e-9).unwrap();
    let expected = 4.0 * PI * PI * major * minor;
    println!(
        "torus area: actual={area:.12}, expected={expected:.12}, rel={:.3e}",
        (area - expected).abs() / expected
    );
    assert!(
        (area - expected).abs() / expected < 1e-9,
        "area = {area}, expected = {expected}"
    );
    let normal = surface_normal(&surface, 0.0, 0.0).unwrap().unwrap();
    assert!((normal - Vec3::X).length() < 1e-12);
}

#[test]
fn cylinder_area_matches_analytic() {
    let radius = 1.5;
    let height = 4.0;
    let surface = Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius,
    });
    let area = geom_nurbs::area(&surface, None, Some([0.0, height]), 1e-10).unwrap();
    let expected = TAU * radius * height;
    assert!(
        (area - expected).abs() / expected < 1e-10,
        "area = {area}, expected = {expected}"
    );
    let partials = surface_derivatives(&surface, 0.0, 0.0).unwrap();
    assert!((partials.point - Point3::new(radius, 0.0, 0.0)).length() < 1e-14);
    assert!((partials.dv - Vec3::Z).length() < 1e-14);
}

#[test]
fn revolution_and_extrusion_profile_evaluation() {
    let profile = NurbsCurve {
        reversed: false,
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![Point3::new(0.0, 0.0, 1.0), Point3::new(0.0, 0.0, 3.0)],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    };
    let revolution = Surface::Revolution(RevolutionSurface {
        curve: geom_core::Curve::Nurbs(profile.clone()),
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: None,
        v_domain: None,
    });
    // 轮廓在 z 轴上，旋转退化为线段；面积应为 0。
    let point = geom_nurbs::evaluate_surface(&revolution, 0.7, 0.5).unwrap();
    assert!((point - Point3::new(0.0, 0.0, 2.0)).length() < 1e-12);

    let extrusion = Surface::Extrusion(ExtrusionSurface {
        profile: geom_core::Curve::Nurbs(profile),
        vector: Vec3::new(2.0, 0.0, 0.0),
        u_domain: None,
        v_domain: None,
    });
    let point = geom_nurbs::evaluate_surface(&extrusion, 0.5, 0.5).unwrap();
    assert!((point - Point3::new(1.0, 0.0, 2.0)).length() < 1e-12);
}

/* ───────────────────────── 曲线求交 ───────────────────────── */

#[test]
fn line_line_intersection() {
    let first = line(Point3::new(-1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
    let second = line(Point3::new(0.0, -1.0, 0.0), Point3::new(0.0, 1.0, 0.0));
    let hits = intersect_curves(
        &first,
        &second,
        IntersectionOptions {
            tolerance: 1e-9,
            polyline_chord_tolerance: 1e-9,
            ..IntersectionOptions::default()
        },
    )
    .unwrap();
    assert_eq!(hits.len(), 1, "hits = {hits:?}");
    assert!((hits[0].u - 0.5).abs() < 1e-9);
    assert!((hits[0].v - 0.5).abs() < 1e-9);
    assert!(hits[0].point_a.to_vec3().length() < 1e-9);
}

#[test]
fn line_circle_intersection_gives_two_points() {
    let circle = rational_circle(1.0);
    let horizontal = line(Point3::new(-2.0, 0.5, 0.0), Point3::new(2.0, 0.5, 0.0));
    let hits = intersect_curves(
        &horizontal,
        &circle,
        IntersectionOptions {
            tolerance: 1e-9,
            polyline_chord_tolerance: 1e-4,
            ..IntersectionOptions::default()
        },
    )
    .unwrap();
    assert_eq!(hits.len(), 2, "hits = {hits:?}");
    let half = (1.0f64 - 0.25).sqrt();
    let (mut seen_pos, mut seen_neg) = (false, false);
    for hit in &hits {
        let x = hit.point_a.x;
        assert!((x.abs() - half).abs() < 1e-7, "x = {x}, expected ±{half}");
        if (x - half).abs() < 1e-7 {
            seen_pos = true;
        } else if (x + half).abs() < 1e-7 {
            seen_neg = true;
        }
        assert!((hit.point_a.y - 0.5).abs() < 1e-7);
        assert!(hit.distance < 1e-9, "residual = {}", hit.distance);
        println!(
            "line-circle hit: x={:.12}, residual={:.3e}",
            x, hit.distance
        );
    }
    assert!(seen_pos && seen_neg, "应同时命中 ±{half}：{hits:?}");
}

#[test]
fn circle_circle_intersection_accuracy() {
    let a = rational_circle(1.0);
    let mut b = rational_circle(1.0);
    // 把第二个圆平移到 (1, 0)：交点应为 (0.5, ±√3/2)。
    for point in &mut b.control_points {
        point.x += 1.0;
    }
    let hits = intersect_curves(
        &a,
        &b,
        IntersectionOptions {
            tolerance: 1e-9,
            polyline_chord_tolerance: 1e-4,
            ..IntersectionOptions::default()
        },
    )
    .unwrap();
    assert_eq!(hits.len(), 2, "hits = {hits:?}");
    let expected_y = 3.0f64.sqrt() / 2.0;
    let (mut seen_pos, mut seen_neg) = (false, false);
    for hit in &hits {
        assert!((hit.point_a.x - 0.5).abs() < 1e-7, "{:?}", hit.point_a);
        assert!(
            (hit.point_a.y.abs() - expected_y).abs() < 1e-7,
            "{:?}",
            hit.point_a
        );
        if (hit.point_a.y - expected_y).abs() < 1e-7 {
            seen_pos = true;
        } else if (hit.point_a.y + expected_y).abs() < 1e-7 {
            seen_neg = true;
        }
        assert!(hit.distance < 1e-9);
        assert!(hit.iterations <= 48);
        println!(
            "circle-circle hit: ({:.12},{:.12}) residual={:.3e} iters={}",
            hit.point_a.x, hit.point_a.y, hit.distance, hit.iterations
        );
    }
    assert!(seen_pos && seen_neg, "应同时命中 ±{expected_y}：{hits:?}");
}

/* ───────────────────────── 错误路径 ───────────────────────── */

#[test]
fn rejects_bad_knot_count_and_split_at_endpoint() {
    let bad = NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    };
    assert_eq!(evaluate(&bad, 0.0).unwrap_err().code, "curve.degree");
    let good = rational_circle(1.0);
    assert_eq!(split(&good, 0.0).unwrap_err().code, "split.parameter");
    assert_eq!(split(&good, 4.0).unwrap_err().code, "split.parameter");
}

/* ───────────────────────── 有理 3dm fixture ───────────────────────── */

#[test]
fn rational_circle_fixture_imports_euclidean_and_evaluates() -> NurbsResult<()> {
    let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/brep-rational-circle.json");
    let text = std::fs::read_to_string(&path).expect("读不到有理圆 fixture");
    let imported = geom_core::io::three_dm::import_line(text.trim()).expect("fixture 应能导入");
    imported.brep.validate().expect("fixture 应通过校验");

    // topology.curves[0] 是 3D 边曲线；控制点已从齐次坐标除回欧氏坐标。
    let curve = match &imported.brep.curves[0] {
        geom_core::Curve::Nurbs(curve) => curve,
        other => panic!("期望 NURBS 曲线，实际 {}", other.kind()),
    };
    assert!(curve.rational);
    assert_eq!(curve.control_points[0], Point3::new(1.0, 0.0, 0.0));
    assert!((curve.control_points[1] - Point3::new(1.0, 1.0, 0.0)).length() < 1e-15);
    assert_eq!(curve.weights.len(), 9);

    let length = arc_length(curve, 1e-12)?;
    assert!((length - TAU).abs() < 1e-11, "length = {length}");
    for step in 0..=64 {
        let parameter = 4.0 * step as f64 / 64.0;
        let point = evaluate(curve, parameter)?;
        assert!(
            (point.to_vec3().length() - 1.0).abs() < 1e-12,
            "u={parameter} radius = {}",
            point.to_vec3().length()
        );
    }
    Ok(())
}

#[test]
fn rational_nurbs_cylinder_surface_matches_analytic() {
    // u 方向是有理二次整圆，v 方向线性拉伸到 z=2：解析上是以原点为轴、
    // 半径 1、高 2 的圆柱面。
    let radius = 1.0;
    let circle = rational_circle(radius);
    let weights = circle.weights.clone();
    let mut control_points = Vec::new();
    for point in &circle.control_points {
        control_points.push(vec![
            Point3::new(point.x, point.y, 0.0),
            Point3::new(point.x, point.y, 2.0),
        ]);
    }
    let weights_grid: Vec<Vec<f64>> = weights
        .iter()
        .map(|weight| vec![*weight, *weight])
        .collect();
    let surface = Surface::Nurbs(NurbsSurface {
        degree_u: 2,
        degree_v: 1,
        knots_u: circle.knots.clone(),
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points,
        weights: weights_grid,
        rational: true,
        periodic_u: true,
        periodic_v: false,
    });

    // 四条 u 等参线在整数参数处落在坐标轴方向，z 随 v 线性。
    for (parameter, (x, y)) in [
        (0.0, (1.0, 0.0)),
        (1.0, (0.0, 1.0)),
        (2.0, (-1.0, 0.0)),
        (3.0, (0.0, -1.0)),
    ] {
        for v in [0.0, 0.5, 1.0] {
            let point = geom_nurbs::evaluate_surface(&surface, parameter, v).unwrap();
            let expected = Point3::new(radius * x, radius * y, 2.0 * v);
            assert!(
                (point - expected).length() < 1e-12,
                "u={parameter} v={v}: {point:?} != {expected:?}"
            );
        }
    }

    // 偏导 vs 差商（u 方向用曲线参数，v 方向线性）。
    let h = 1e-4;
    for (u, v) in [(0.3, 0.25), (1.7, 0.75), (3.2, 0.4)] {
        let partials = surface_derivatives(&surface, u, v).unwrap();
        let plus = geom_nurbs::evaluate_surface(&surface, u + h, v).unwrap();
        let minus = geom_nurbs::evaluate_surface(&surface, u - h, v).unwrap();
        let finite = (plus - minus) / (2.0 * h);
        assert!(
            (partials.du - finite).length() < 1e-7,
            "u={u}: du={:?} finite={finite:?}",
            partials.du
        );
        assert!(
            (partials.dv - Vec3::new(0.0, 0.0, 2.0)).length() < 1e-12,
            "v={v}: dv={:?}",
            partials.dv
        );
        let normal = surface_normal(&surface, u, v).unwrap().unwrap();
        let radial = Vec3::new(partials.point.x, partials.point.y, 0.0)
            .normalized()
            .unwrap();
        assert!((normal - radial).length() < 1e-12);
    }

    let area = geom_nurbs::area(&surface, None, None, 1e-10).unwrap();
    let expected = TAU * radius * 2.0;
    println!(
        "rational cylinder area: actual={area:.12}, expected={expected:.12}, rel={:.3e}",
        (area - expected).abs() / expected
    );
    assert!((area - expected).abs() / expected < 1e-10);
}

#[test]
fn curve_is_closed_endpoints_and_insert_knot_single() {
    let open = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    assert!(!is_closed(&open, 1e-9).unwrap());
    assert_eq!(
        endpoints(&open).unwrap(),
        (Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0))
    );

    let circle = rational_circle(1.0);
    assert!(is_closed(&circle, 1e-9).unwrap());
    let (start, end) = endpoints(&circle).unwrap();
    assert!(start.distance_to(Point3::new(1.0, 0.0, 0.0)) < 1e-12);
    assert!(end.distance_to(Point3::new(1.0, 0.0, 0.0)) < 1e-12);

    // 接近闭合的曲线随容差判定。
    let near_closed = NurbsCurve {
        reversed: false,
        degree: 1,
        knots: vec![0.0, 0.0, 0.5, 1.0, 1.0],
        control_points: vec![
            Point3::ORIGIN,
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1e-3, 0.0),
        ],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    };
    assert!(!is_closed(&near_closed, 1e-4).unwrap());
    assert!(is_closed(&near_closed, 1e-2).unwrap());

    // 单次结点插入保持几何不变。
    let inserted = insert_knot(&circle, 0.5).unwrap();
    assert_eq!(inserted.knots.len(), circle.knots.len() + 1);
    assert_eq!(
        inserted.control_points.len(),
        circle.control_points.len() + 1
    );
    for step in 0..=32 {
        let u = 4.0 * step as f64 / 32.0;
        let expected = evaluate(&circle, u).unwrap();
        let actual = evaluate(&inserted, u).unwrap();
        assert!(actual.distance_to(expected) < 1e-12, "u={u}");
    }
}

#[test]
fn insert_knot_times_and_endpoints_error_paths() {
    let curve = line(Point3::ORIGIN, Point3::new(2.0, 0.0, 0.0));
    // 超出参数域。
    assert_eq!(
        insert_knot_times(&curve, -0.1, 1).unwrap_err().code,
        "knot.domain"
    );
    assert_eq!(
        insert_knot_times(&curve, 1.1, 1).unwrap_err().code,
        "knot.domain"
    );
    // 非有限参数。
    assert_eq!(
        insert_knot_times(&curve, f64::NAN, 1).unwrap_err().code,
        "knot.parameter"
    );
    assert_eq!(
        insert_knot_times(&curve, f64::INFINITY, 1)
            .unwrap_err()
            .code,
        "knot.parameter"
    );
    // 超过次数允许的重数（degree=1 时最多插到 1）。
    assert_eq!(
        insert_knot_times(&curve, 0.5, 2).unwrap_err().code,
        "knot.multiplicity"
    );
    // 端点现有重数=degree+1=2，即使 times=0 也触发 multiplicity 错误。
    assert_eq!(
        insert_knot_times(&curve, 0.0, 0).unwrap_err().code,
        "knot.multiplicity"
    );
    // 非法曲线在 endpoints 报错。
    let mut bad = curve;
    bad.degree = 0;
    assert_eq!(endpoints(&bad).unwrap_err().code, "curve.degree");
}

#[test]
fn derivatives_any_high_order_across_polyline_and_nurbs() {
    // Polyline 2 段：order=3 时二阶/三阶导数为零，一阶导数按段数缩放。
    let poly = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            Point3::ORIGIN,
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
        ],
        closed: false,
    });
    let ders0 = derivatives_any(&poly, 0.25, 3).unwrap();
    assert_eq!(ders0.len(), 4);
    assert!(ders0[0].approx_eq(Vec3::new(0.5, 0.0, 0.0), 1e-12));
    assert!(ders0[1].approx_eq(Vec3::new(2.0, 0.0, 0.0), 1e-12));
    assert_eq!(ders0[2], Vec3::ZERO);
    assert_eq!(ders0[3], Vec3::ZERO);

    let ders1 = derivatives_any(&poly, 0.75, 3).unwrap();
    assert!(ders1[0].approx_eq(Vec3::new(1.0, 1.0, 0.0), 1e-12));
    assert!(ders1[1].approx_eq(Vec3::new(0.0, 4.0, 0.0), 1e-12));
    assert_eq!(ders1[2], Vec3::ZERO);
    assert_eq!(ders1[3], Vec3::ZERO);

    // 三次 NURBS 曲线：order=3 导数与有限差分对拍。
    let cubic = NurbsCurve {
        reversed: false,
        degree: 3,
        knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
            Point3::new(2.0, -1.0, 1.0),
            Point3::new(3.0, 1.0, 2.0),
        ],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    };
    let curve = Curve::Nurbs(cubic.clone());
    let u = 0.4;
    let ders = derivatives_any(&curve, u, 3).unwrap();
    assert_eq!(ders.len(), 4);
    assert_eq!(ders, derivatives(&cubic, u, 3).unwrap());
    let h = 1e-4;
    let d2_plus = derivatives(&cubic, u + h, 2).unwrap()[2];
    let d2_minus = derivatives(&cubic, u - h, 2).unwrap()[2];
    let finite_d3 = (d2_plus - d2_minus) / (2.0 * h);
    assert!(
        (ders[3] - finite_d3).length() < 1e-8,
        "d3={:?} vs finite={finite_d3:?}",
        ders[3]
    );
}

#[test]
fn intersect_curves_disjoint_skew_tangent_and_parameters_helper() {
    let options = IntersectionOptions {
        tolerance: 1e-8,
        polyline_chord_tolerance: 1e-5,
        ..IntersectionOptions::default()
    };
    // 1. 平行不相交（2D disjoint）。
    let a = line(Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
    let b = line(Point3::new(0.0, 1.0, 0.0), Point3::new(2.0, 1.0, 0.0));
    assert!(intersect_curves(&a, &b, options).unwrap().is_empty());

    // 2. 3D 异面（skew，XY 投影相交但 z 相距 1）。
    let skew_a = line(Point3::new(-1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
    let skew_b = line(Point3::new(0.0, -1.0, 1.0), Point3::new(0.0, 1.0, 1.0));
    assert!(intersect_curves(&skew_a, &skew_b, options)
        .unwrap()
        .is_empty());

    // 3. 直线相切单位圆于 (0, 1, 0)：相切奇异处 Newton 附近可能产生若干邻近近似命中，
    //    但全部命中都必须落在切点 (0, 1, 0) 容差邻域内，且至少有一个精确命中。
    let circle = rational_circle(1.0);
    let tangent_line = line(Point3::new(-2.0, 1.0, 0.0), Point3::new(2.0, 1.0, 0.0));
    let tangent_opts = IntersectionOptions {
        tolerance: 1e-4,
        polyline_chord_tolerance: 1e-5,
        ..IntersectionOptions::default()
    };
    let hits = intersect_curves(&tangent_line, &circle, tangent_opts).unwrap();
    assert!(!hits.is_empty(), "相切应至少命中切点");
    assert!(
        hits.iter()
            .any(|hit| hit.point_a.approx_eq(Point3::new(0.0, 1.0, 0.0), 1e-6)),
        "hits = {hits:?}"
    );
    for hit in &hits {
        assert!(
            hit.point_a.approx_eq(Point3::new(0.0, 1.0, 0.0), 1e-4),
            "hit = {hit:?}"
        );
        assert!(hit.distance <= tangent_opts.tolerance);
    }

    // 4. intersection_parameters 便捷包装与 intersect_curves 一致。
    let horizontal = line(Point3::new(-2.0, 0.5, 0.0), Point3::new(2.0, 0.5, 0.0));
    let full_hits = intersect_curves(&horizontal, &circle, options).unwrap();
    let params = intersection_parameters(&horizontal, &circle, options).unwrap();
    assert_eq!(params.len(), full_hits.len());
    for ((u, v), hit) in params.iter().zip(full_hits.iter()) {
        assert!((u - hit.u).abs() < 1e-15);
        assert!((v - hit.v).abs() < 1e-15);
    }
}

#[test]
fn surface_normalize_parameters_wraps_periodic_and_clamps_bounded() {
    // 有理圆柱：periodic_u=true ([0,4])，periodic_v=false ([0,1])。
    let circle = rational_circle(1.0);
    let weights = circle.weights.clone();
    let control_points: Vec<Vec<Point3>> = circle
        .control_points
        .iter()
        .map(|point| {
            vec![
                Point3::new(point.x, point.y, 0.0),
                Point3::new(point.x, point.y, 2.0),
            ]
        })
        .collect();
    let weights_grid: Vec<Vec<f64>> = weights.iter().map(|w| vec![*w, *w]).collect();
    let nurbs_cyl = Surface::Nurbs(NurbsSurface {
        degree_u: 2,
        degree_v: 1,
        knots_u: circle.knots,
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points,
        weights: weights_grid,
        rational: true,
        periodic_u: true,
        periodic_v: false,
    });
    let (u, v) = normalize_parameters(&nurbs_cyl, -0.75, 1.5);
    assert!((u - 3.25).abs() < 1e-12, "u = {u}");
    assert!((v - 1.0).abs() < 1e-12, "v = {v}");

    // 周期 NURBS 曲面越界 u 自动回绕求值与求导。
    let wrapped_pt = geom_nurbs::evaluate_surface(&nurbs_cyl, -0.75, 0.5).unwrap();
    let base_pt = geom_nurbs::evaluate_surface(&nurbs_cyl, 3.25, 0.5).unwrap();
    assert!(wrapped_pt.distance_to(base_pt) < 1e-12);
    let wrapped_plus = geom_nurbs::evaluate_surface(&nurbs_cyl, 7.25, 0.5).unwrap();
    assert!(wrapped_plus.distance_to(base_pt) < 1e-12);
    let wrapped_der = surface_derivatives(&nurbs_cyl, -0.75, 0.5).unwrap();
    let base_der = surface_derivatives(&nurbs_cyl, 3.25, 0.5).unwrap();
    assert!((wrapped_der.du - base_der.du).length() < 1e-12);

    // 球面：u 周期 [0, 2π]，v 夹到 [-π/2, π/2]。
    let sphere = Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius: 1.0,
    });
    let (su, sv) = normalize_parameters(&sphere, -FRAC_PI_2, PI);
    assert!((su - 1.5 * PI).abs() < 1e-12, "su = {su}");
    assert!((sv - FRAC_PI_2).abs() < 1e-12, "sv = {sv}");
}

#[test]
fn surface_area_covers_cone_revolution_extrusion_and_error_branches() {
    // 1. 圆锥台（v ∈ [1, 3]，半角 π/4 → r0=1, r1=3, slant=2√2）：面积 = π(r0+r1)·slant = 8√2 π。
    let cone = Surface::Cone(ConeSurface {
        apex: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        half_angle: std::f64::consts::FRAC_PI_4,
    });
    let cone_area = geom_nurbs::area(&cone, Some([0.0, TAU]), Some([1.0, 3.0]), 1e-9).unwrap();
    let expected_cone = 8.0 * 2.0_f64.sqrt() * PI;
    assert!(
        (cone_area - expected_cone).abs() / expected_cone < 1e-9,
        "cone_area = {cone_area}, expected = {expected_cone}"
    );

    // 2. 旋转面：线段 (1,0,0)->(1,0,2) 绕 Z 轴整圈 → 面积 = 2π·1·2 = 4π。
    let rev = Surface::Revolution(RevolutionSurface {
        curve: Curve::Line(geom_core::LineCurve {
            reversed: false,
            start: Point3::new(1.0, 0.0, 0.0),
            end: Point3::new(1.0, 0.0, 2.0),
        }),
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: None,
        v_domain: None,
    });
    let rev_area = geom_nurbs::area(&rev, None, None, 1e-9).unwrap();
    assert!((rev_area - 4.0 * PI).abs() < 1e-8, "rev_area = {rev_area}");

    // 3. 拉伸面：长 3 线段沿 Z 方向拉伸 4 → 面积 = 12。
    let ext = Surface::Extrusion(ExtrusionSurface {
        profile: Curve::Line(geom_core::LineCurve {
            reversed: false,
            start: Point3::ORIGIN,
            end: Point3::new(3.0, 0.0, 0.0),
        }),
        vector: Vec3::new(0.0, 0.0, 4.0),
        u_domain: Some([0.0, 1.0]),
        v_domain: None,
    });
    let ext_area = geom_nurbs::area(&ext, None, None, 1e-9).unwrap();
    assert!((ext_area - 12.0).abs() < 1e-10, "ext_area = {ext_area}");

    // 4. 退化零轴旋转面：area 必须传播 surface_derivatives 错误，不得静默吞错返回 0.0。
    let degenerate_rev = Surface::Revolution(RevolutionSurface {
        curve: Curve::Line(geom_core::LineCurve {
            reversed: false,
            start: Point3::new(1.0, 0.0, 0.0),
            end: Point3::new(1.0, 0.0, 2.0),
        }),
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::ZERO,
        u_domain: None,
        v_domain: None,
    });
    assert_eq!(
        surface_derivatives(&degenerate_rev, 0.0, 0.5)
            .unwrap_err()
            .code,
        "surface.axis"
    );
    assert_eq!(
        geom_nurbs::area(&degenerate_rev, None, None, 1e-9)
            .unwrap_err()
            .code,
        "surface.axis"
    );

    // 5. 错误分支：无界方向缺范围、非递增范围、非有限范围。
    let plane = Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
    });
    assert_eq!(
        geom_nurbs::area(&plane, None, Some([0.0, 1.0]), 1e-6)
            .unwrap_err()
            .code,
        "surface.area-domain"
    );
    assert_eq!(
        geom_nurbs::area(&plane, Some([1.0, 1.0]), Some([0.0, 1.0]), 1e-6)
            .unwrap_err()
            .code,
        "surface.area-domain"
    );
    assert_eq!(
        geom_nurbs::area(&plane, Some([0.0, f64::NAN]), Some([0.0, 1.0]), 1e-6)
            .unwrap_err()
            .code,
        "surface.area-domain"
    );
}

#[test]
fn surface_normal_returns_none_at_singular_points() {
    let cone = Surface::Cone(ConeSurface {
        apex: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        half_angle: std::f64::consts::FRAC_PI_4,
    });
    assert_eq!(surface_normal(&cone, 0.0, 0.0).unwrap(), None);
    // 非奇异处（v = 1）法向为单位向量。
    let regular = surface_normal(&cone, 0.0, 1.0).unwrap().unwrap();
    assert!((regular.length() - 1.0).abs() < 1e-12);

    // 球面南北极 (v = ±π/2) 处虽有浮点余量 cos(π/2)≈6.12e-17，surface_normal 应识别奇异点并返回 None。
    let sphere = Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius: 1.0,
    });
    assert_eq!(surface_normal(&sphere, 0.5, FRAC_PI_2).unwrap(), None);
    assert_eq!(surface_normal(&sphere, 0.5, -FRAC_PI_2).unwrap(), None);
}

#[test]
fn nan_inf_knots_and_non_positive_tolerances_are_rejected() {
    // 1. curve_domain 拒绝 NaN / Inf 结点。
    let nan_knot_curve = NurbsCurve {
        reversed: false,
        degree: 1,
        knots: vec![0.0, f64::NAN, 1.0, 1.0],
        control_points: vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    };
    assert_eq!(
        curve_domain(&nan_knot_curve).unwrap_err().code,
        "curve.knot-finite"
    );

    let inf_knot_curve = NurbsCurve {
        reversed: false,
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, f64::INFINITY],
        control_points: vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    };
    assert_eq!(
        curve_domain(&inf_knot_curve).unwrap_err().code,
        "curve.knot-finite"
    );

    // 2. validate_surface 校验 NURBS 结点有限性与单调性。
    let nan_surface = Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, f64::NAN, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, f64::INFINITY],
        control_points: vec![
            vec![Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)],
            vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    });
    assert_eq!(
        geom_nurbs::surface::validate_surface(&nan_surface)
            .unwrap_err()
            .code,
        "surface.knot-finite"
    );

    // 3. arc_length / area / is_closed / intersect_curves 拒绝负/零/NaN 容差。
    let seg = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    assert_eq!(arc_length(&seg, -1.0).unwrap_err().code, "curve.tolerance");
    assert_eq!(arc_length(&seg, 0.0).unwrap_err().code, "curve.tolerance");
    assert_eq!(
        arc_length(&seg, f64::NAN).unwrap_err().code,
        "curve.tolerance"
    );

    let patch = Surface::Nurbs(bilinear_surface());
    assert_eq!(
        geom_nurbs::area(&patch, None, None, -1.0).unwrap_err().code,
        "surface.tolerance"
    );
    assert_eq!(
        geom_nurbs::area(&patch, None, None, 0.0).unwrap_err().code,
        "surface.tolerance"
    );
    assert_eq!(
        geom_nurbs::area(&patch, None, None, f64::NAN)
            .unwrap_err()
            .code,
        "surface.tolerance"
    );

    assert_eq!(is_closed(&seg, -1.0).unwrap_err().code, "curve.tolerance");
    assert_eq!(
        is_closed(&seg, f64::NAN).unwrap_err().code,
        "curve.tolerance"
    );

    let bad_opts = IntersectionOptions {
        tolerance: -1.0,
        ..IntersectionOptions::default()
    };
    assert_eq!(
        intersect_curves(&seg, &seg, bad_opts).unwrap_err().code,
        "intersect.tolerance"
    );
    let nan_opts = IntersectionOptions {
        tolerance: f64::NAN,
        ..IntersectionOptions::default()
    };
    assert_eq!(
        intersect_curves(&seg, &seg, nan_opts).unwrap_err().code,
        "intersect.tolerance"
    );

    // 4. insert_knot_times 对域内参数 times=0 返回错误。
    assert_eq!(
        insert_knot_times(&seg, 0.5, 0).unwrap_err().code,
        "knot.times"
    );
}
