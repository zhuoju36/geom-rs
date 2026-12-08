//! M4.3 曲面-曲面求交集成测试：解析对拍（点/半径/长度/参数）、相切/重合/
//! 平行为 warning、NURBS 显式 unsupported。
//!
//! 约定：每个采样点都重新用 `(u1,v1)/(u2,v2)` 求两张曲面并检查距离；
//! 解析曲线同时检查半径/方向/闭环与长度上界，避免只对“点数”做弱断言。

use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_4, PI, TAU};

use geom_core::surface::{
    ConeSurface, CylinderSurface, NurbsSurface, PlaneSurface, SphereSurface, Surface, TorusSurface,
};
use geom_core::{Point3, Vec3};

use geom_nurbs::{
    evaluate_surface, intersect_surface_surface, supports_surface_surface, SsAnalytic, SsCurveKind,
    SsOptions, SsResult,
};

/* ───────────────────────────── 构造器 ───────────────────────────── */

fn options() -> SsOptions {
    SsOptions::default()
}

fn plane(origin: Point3, normal: Vec3, x_axis: Vec3) -> Surface {
    Surface::Plane(PlaneSurface {
        origin,
        normal,
        x_axis,
    })
}

fn xy_plane(height: f64) -> Surface {
    plane(Point3::new(0.0, 0.0, height), Vec3::Z, Vec3::X)
}

fn cylinder(origin: Point3, axis: Vec3, x_axis: Vec3, radius: f64) -> Surface {
    Surface::Cylinder(CylinderSurface {
        origin,
        axis,
        x_axis,
        radius,
    })
}

fn cone(apex: Point3, axis: Vec3, x_axis: Vec3, half_angle: f64) -> Surface {
    Surface::Cone(ConeSurface {
        apex,
        axis,
        x_axis,
        half_angle,
    })
}

fn sphere(center: Point3, radius: f64) -> Surface {
    Surface::Sphere(SphereSurface { center, radius })
}

fn torus(center: Point3, axis: Vec3, x_axis: Vec3, major: f64, minor: f64) -> Surface {
    Surface::Torus(TorusSurface {
        center,
        axis,
        x_axis,
        major_radius: major,
        minor_radius: minor,
    })
}

fn z_cylinder(radius: f64) -> Surface {
    cylinder(Point3::ORIGIN, Vec3::Z, Vec3::X, radius)
}

/* ───────────────────────────── 断言工具 ───────────────────────────── */

/// 每个采样点的参数重新求值后必须与记录的 3D 点一致，且两曲面距离在容差内。
fn assert_curve_on_surfaces(first: &Surface, second: &Surface, result: &SsResult, tolerance: f64) {
    for curve in &result.curves {
        assert!(!curve.points.is_empty(), "交线不应为空点列");
        assert!(
            curve.max_distance <= tolerance,
            "max_distance = {} 超过容差 {tolerance}",
            curve.max_distance
        );
        for sample in &curve.points {
            let point1 =
                evaluate_surface(first, sample.u1, sample.v1).expect("第一张曲面参数应可求值");
            let point2 =
                evaluate_surface(second, sample.u2, sample.v2).expect("第二张曲面参数应可求值");
            assert!(
                point1.distance_to(sample.point) < 1e-10,
                "记录的 point 与 P1(u1,v1) 不一致"
            );
            assert!(
                point1.distance_to(point2) <= tolerance,
                "sample |P1-P2| = {} 超过容差",
                point1.distance_to(point2)
            );
            assert!(sample.distance <= tolerance);
            assert!(curve.length.is_finite() && curve.length >= 0.0);
        }
    }
}

fn warning_prefix(result: &SsResult, prefix: &str) -> bool {
    result
        .warnings
        .iter()
        .any(|warning| warning.starts_with(prefix))
}

fn only_curve(result: &SsResult) -> &geom_nurbs::IntersectionCurve {
    assert_eq!(
        result.curves.len(),
        1,
        "期望恰好 1 条交线，实际 {}",
        result.curves.len()
    );
    &result.curves[0]
}

fn circle_of(curve: &geom_nurbs::IntersectionCurve) -> (Point3, Vec3, f64) {
    match curve.analytic {
        Some(SsAnalytic::Circle {
            center,
            normal,
            radius,
        }) => (center, normal, radius),
        other => panic!("期望圆解析描述，实际 {other:?}"),
    }
}

fn polyline_length(points: &[Point3], closed: bool) -> f64 {
    let mut total = 0.0;
    for window in points.windows(2) {
        total += window[0].distance_to(window[1]);
    }
    if closed && points.len() > 1 {
        total += points[0].distance_to(points[points.len() - 1]);
    }
    total
}

/* ───────────────────────────── plane-plane ───────────────────────────── */

#[test]
fn plane_plane_perpendicular_is_a_line() {
    let first = plane(Point3::ORIGIN, Vec3::X, Vec3::Y); // x = 0
    let second = xy_plane(1.0); // z = 1
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported);
    assert!(
        result.warnings.is_empty(),
        "warnings: {:?}",
        result.warnings
    );
    let curve = only_curve(&result);
    assert_eq!(curve.kind, SsCurveKind::Line);
    assert!(!curve.bounded);
    let Some(SsAnalytic::Line { origin, direction }) = curve.analytic else {
        panic!("期望直线解析描述");
    };
    assert!(origin.distance_to(Point3::new(0.0, 0.0, 1.0)) < 1e-12);
    assert!(direction.cross(Vec3::Y).length() < 1e-12, "交线方向应为 ±Y");
    assert_curve_on_surfaces(&first, &second, &result, 1e-10);
}

#[test]
fn plane_plane_parallel_and_coincident_warn_without_curves() {
    let parallel = intersect_surface_surface(&xy_plane(0.0), &xy_plane(2.0), &options());
    assert!(parallel.supported);
    assert!(parallel.curves.is_empty());
    assert!(warning_prefix(&parallel, "parallel"));

    let coincident = intersect_surface_surface(&xy_plane(0.0), &xy_plane(0.0), &options());
    assert!(coincident.supported);
    assert!(coincident.curves.is_empty());
    assert!(warning_prefix(&coincident, "coincident"));
}

/* ───────────────────────── plane-cylinder ───────────────────────── */

#[test]
fn plane_cylinder_perpendicular_is_circle() {
    let first = z_cylinder(2.0);
    let second = xy_plane(0.5);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported);
    let curve = only_curve(&result);
    assert_eq!(curve.kind, SsCurveKind::Circle);
    assert!(curve.closed);
    let (center, normal, radius) = circle_of(curve);
    assert!((radius - 2.0).abs() < 1e-12);
    assert!(center.distance_to(Point3::new(0.0, 0.0, 0.5)) < 1e-12);
    assert!(normal.cross(Vec3::Z).length() < 1e-12);
    // 长度对拍：周长 2πr。
    assert!((curve.length - TAU * 2.0).abs() / (TAU * 2.0) < 1e-4);
    assert_curve_on_surfaces(&first, &second, &result, 1e-10);
}

#[test]
fn plane_cylinder_oblique_is_ellipse_with_analytic_axes() {
    let angle = FRAC_PI_3; // 斜截 30°
    let normal = Vec3::new(0.0, angle.sin(), angle.cos());
    let first = z_cylinder(1.0);
    let second = plane(Point3::ORIGIN, normal, Vec3::X);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported);
    let curve = only_curve(&result);
    assert_eq!(curve.kind, SsCurveKind::Ellipse);
    assert!(curve.closed);
    let Some(SsAnalytic::Ellipse {
        center,
        normal: ellipse_normal,
        major_direction,
        major_radius,
        minor_radius,
    }) = curve.analytic
    else {
        panic!("期望椭圆解析描述");
    };
    assert!(center.distance_to(Point3::ORIGIN) < 1e-12);
    assert!(ellipse_normal.cross(normal).length() < 1e-12);
    // 半短轴 = 半径 1；半长轴 = r / cos(30°) = 2/√3。
    assert!((minor_radius - 1.0).abs() < 1e-12);
    assert!((major_radius - 1.0 / angle.cos()).abs() < 1e-12);
    assert!(major_direction.length().is_finite());

    // 长度对拍：用解析椭圆参数做 10000 点数值弧长。
    let minor_direction = normal.cross(major_direction);
    let mut analytic_length = 0.0;
    let mut previous = center + major_direction * major_radius + minor_direction * 0.0;
    for index in 1..=10000 {
        let parameter = TAU * index as f64 / 10000.0;
        let point = center
            + major_direction * (major_radius * parameter.cos())
            + minor_direction * (minor_radius * parameter.sin());
        analytic_length += previous.distance_to(point);
        previous = point;
    }
    assert!(
        (curve.length - analytic_length).abs() / analytic_length < 1e-4,
        "椭圆长度 {} vs {}",
        curve.length,
        analytic_length
    );
    assert_curve_on_surfaces(&first, &second, &result, 1e-10);
}

#[test]
fn plane_cylinder_parallel_axis_gives_two_generators() {
    let first = z_cylinder(1.0);
    let second = plane(Point3::new(0.5, 0.0, 0.0), Vec3::X, Vec3::Y);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported);
    assert_eq!(result.curves.len(), 2);
    for curve in &result.curves {
        assert_eq!(curve.kind, SsCurveKind::Line);
        let Some(SsAnalytic::Line { origin, direction }) = curve.analytic else {
            panic!("期望直线");
        };
        assert!((origin.x - 0.5).abs() < 1e-12);
        assert!(direction.cross(Vec3::Z).length() < 1e-12);
        // 母线在圆柱上：到轴距离 = 半径。
        let radial = Vec3::new(origin.x, origin.y, 0.0);
        assert!((radial.length() - 1.0).abs() < 1e-12);
    }
    assert_curve_on_surfaces(&first, &second, &result, 1e-10);
}

#[test]
fn plane_cylinder_tangent_line_warns() {
    let first = z_cylinder(1.0);
    let second = plane(Point3::new(1.0, 0.0, 0.0), Vec3::X, Vec3::Y);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported);
    assert_eq!(result.curves.len(), 1, "相切应只有一条母线");
    assert!(warning_prefix(&result, "tangent"));
    assert!(warning_prefix(&result, "tangential"));
    assert_curve_on_surfaces(&first, &second, &result, 1e-10);
}

#[test]
fn plane_cylinder_too_far_has_no_intersection() {
    let first = z_cylinder(1.0);
    let second = plane(Point3::new(2.0, 0.0, 0.0), Vec3::X, Vec3::Y);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported);
    assert!(result.curves.is_empty());
    assert!(warning_prefix(&result, "parallel"));
}

/* ───────────────────────── plane-sphere / sphere-sphere ───────────────────────── */

#[test]
fn plane_sphere_circle_radius_and_tangent() {
    let first = sphere(Point3::ORIGIN, 2.0);
    let second = xy_plane(1.0);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported);
    let curve = only_curve(&result);
    let (center, normal, radius) = circle_of(curve);
    assert!(center.distance_to(Point3::new(0.0, 0.0, 1.0)) < 1e-12);
    assert!((radius - 3.0_f64.sqrt()).abs() < 1e-12);
    assert!(normal.cross(Vec3::Z).length() < 1e-12);
    assert!(curve.closed);
    assert_curve_on_surfaces(&first, &second, &result, 1e-10);

    // 过球心 → 大圆。
    let great = intersect_surface_surface(&first, &xy_plane(0.0), &options());
    let great_curve = only_curve(&great);
    let (_, _, great_radius) = circle_of(great_curve);
    assert!((great_radius - 2.0).abs() < 1e-12);

    // 相切 → warning，不伪造曲线。
    let tangent = intersect_surface_surface(&first, &xy_plane(2.0), &options());
    assert!(tangent.supported);
    assert!(tangent.curves.is_empty());
    assert!(warning_prefix(&tangent, "tangent"));
}

#[test]
fn sphere_sphere_intersection_circle() {
    let first = sphere(Point3::ORIGIN, 2.0);
    let second = sphere(Point3::new(2.0, 0.0, 0.0), 2.0);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported);
    let curve = only_curve(&result);
    let (center, normal, radius) = circle_of(curve);
    assert!(center.distance_to(Point3::new(1.0, 0.0, 0.0)) < 1e-12);
    assert!((radius - 3.0_f64.sqrt()).abs() < 1e-12);
    assert!(normal.cross(Vec3::X).length() < 1e-12);
    assert_curve_on_surfaces(&first, &second, &result, 1e-10);
}

#[test]
fn sphere_sphere_degenerate_cases_warn() {
    let unit = sphere(Point3::ORIGIN, 1.0);
    let disjoint =
        intersect_surface_surface(&unit, &sphere(Point3::new(5.0, 0.0, 0.0), 1.0), &options());
    assert!(disjoint.curves.is_empty());
    assert!(warning_prefix(&disjoint, "no-intersection"));

    let tangent =
        intersect_surface_surface(&unit, &sphere(Point3::new(2.0, 0.0, 0.0), 1.0), &options());
    assert!(tangent.curves.is_empty());
    assert!(warning_prefix(&tangent, "tangent"));

    let coincident = intersect_surface_surface(&unit, &sphere(Point3::ORIGIN, 1.0), &options());
    assert!(coincident.curves.is_empty());
    assert!(warning_prefix(&coincident, "coincident"));

    let contained =
        intersect_surface_surface(&unit, &sphere(Point3::new(0.25, 0.0, 0.0), 0.5), &options());
    assert!(contained.curves.is_empty());
    assert!(warning_prefix(&contained, "no-intersection"));
}

/* ───────────────────────── plane-cone ───────────────────────── */

#[test]
fn plane_cone_perpendicular_is_circle() {
    let first = cone(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::X,
        std::f64::consts::FRAC_PI_4,
    );
    let second = xy_plane(1.0);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported);
    let curve = only_curve(&result);
    assert_eq!(curve.kind, SsCurveKind::Conic);
    assert!(curve.closed);
    assert!((curve.length - TAU).abs() / TAU < 1e-3);
    // 平面 z=1、半顶角 45° → 半径 = 1。
    for sample in &curve.points {
        let radial = (sample.point.x * sample.point.x + sample.point.y * sample.point.y).sqrt();
        assert!((radial - 1.0).abs() < 1e-10);
        assert!((sample.point.z - 1.0).abs() < 1e-10);
    }
    assert_curve_on_surfaces(&first, &second, &result, 1e-10);
}

#[test]
fn plane_cone_through_apex_gives_two_generators() {
    let first = cone(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::X,
        std::f64::consts::FRAC_PI_4,
    );
    let second = plane(Point3::ORIGIN, Vec3::X, Vec3::Y);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported);
    assert_eq!(result.curves.len(), 2);
    for curve in &result.curves {
        assert_eq!(curve.kind, SsCurveKind::Line);
        assert!(curve.points[0].point.distance_to(Point3::ORIGIN) < 1e-12);
    }
    assert_curve_on_surfaces(&first, &second, &result, 1e-10);
}

#[test]
fn plane_cone_unbounded_hyperbola_is_truncated_with_warning() {
    // 平面 x = 1（平行于轴但偏置）：与双叶圆锥交于双曲线。
    let first = cone(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::X,
        std::f64::consts::FRAC_PI_4,
    );
    let second = plane(Point3::new(1.0, 0.0, 0.0), Vec3::X, Vec3::Y);
    let result = intersect_surface_surface(
        &first,
        &second,
        &SsOptions {
            max_extent: 100.0,
            ..options()
        },
    );
    assert!(result.supported);
    assert!(warning_prefix(&result, "unbounded"));
    assert!(!result.curves.is_empty());
    for curve in &result.curves {
        assert!(!curve.closed);
        for sample in &curve.points {
            assert!((sample.point.x - 1.0).abs() < 1e-10);
            assert!(sample.point.z.abs() <= 100.0 + 1e-6);
        }
    }
    assert_curve_on_surfaces(&first, &second, &result, 1e-10);
}

/* ───────────────────────── plane-torus ───────────────────────── */

#[test]
fn plane_torus_perpendicular_gives_two_circles() {
    let first = torus(Point3::ORIGIN, Vec3::Z, Vec3::X, 3.0, 1.0);
    let second = xy_plane(0.0);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported);
    assert_eq!(result.curves.len(), 2, "warnings: {:?}", result.warnings);
    let mut radii: Vec<f64> = result
        .curves
        .iter()
        .map(|curve| {
            assert!(curve.closed);
            let first_point = curve.points[0].point;
            (first_point.x * first_point.x + first_point.y * first_point.y).sqrt()
        })
        .collect();
    radii.sort_by(|left, right| left.total_cmp(right));
    assert!((radii[0] - 2.0).abs() < 1e-10);
    assert!((radii[1] - 4.0).abs() < 1e-10);
    assert_curve_on_surfaces(&first, &second, &result, 1e-10);
}

#[test]
fn plane_torus_offset_plane_gives_two_circles() {
    let first = torus(Point3::ORIGIN, Vec3::Z, Vec3::X, 3.0, 1.0);
    let second = xy_plane(0.5);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported);
    assert_eq!(result.curves.len(), 2);
    let mut radii: Vec<f64> = result
        .curves
        .iter()
        .map(|curve| {
            let point = curve.points[0].point;
            (point.x * point.x + point.y * point.y).sqrt()
        })
        .collect();
    radii.sort_by(|left, right| left.total_cmp(right));
    // z = 0.5 → sin v = 0.5 → v = π/6, 5π/6 → 半径 3 ± √3/2。
    assert!((radii[0] - (3.0 - (3.0_f64.sqrt() / 2.0))).abs() < 1e-9);
    assert!((radii[1] - (3.0 + (3.0_f64.sqrt() / 2.0))).abs() < 1e-9);
    assert_curve_on_surfaces(&first, &second, &result, 1e-10);
}

#[test]
fn plane_torus_tangent_single_circle_not_duplicated() {
    let first = torus(Point3::ORIGIN, Vec3::Z, Vec3::X, 3.0, 1.0);
    let second = xy_plane(1.0);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported);
    assert_eq!(
        result.curves.len(),
        1,
        "相切平面应只给 1 条交线（不能把两支追踪成重复圆）：{:?}",
        result.warnings
    );
    let curve = &result.curves[0];
    assert!(curve.closed);
    let point = curve.points[0].point;
    let radial = (point.x * point.x + point.y * point.y).sqrt();
    assert!((radial - 3.0).abs() < 1e-9, "相切圆半径 {radial}");
    assert!((point.z - 1.0).abs() < 1e-9);
    assert_curve_on_surfaces(&first, &second, &result, 1e-10);
}

/* ───────────────────────── cylinder-cylinder ───────────────────────── */

#[test]
fn cylinder_cylinder_coaxial_cases() {
    let first = z_cylinder(1.0);
    let equal = intersect_surface_surface(&first, &z_cylinder(1.0), &options());
    assert!(equal.curves.is_empty());
    assert!(warning_prefix(&equal, "coincident"));

    let different = intersect_surface_surface(&first, &z_cylinder(2.0), &options());
    assert!(different.curves.is_empty());
    assert!(warning_prefix(&different, "no-intersection"));

    let offset = intersect_surface_surface(
        &first,
        &cylinder(Point3::new(0.0, 0.0, 5.0), Vec3::Z, Vec3::X, 1.0),
        &options(),
    );
    assert!(
        warning_prefix(&offset, "coincident"),
        "同一轴线不同 z 仍是同轴"
    );
}

#[test]
fn cylinder_cylinder_parallel_axes_give_two_lines() {
    let first = z_cylinder(1.0);
    let second = cylinder(Point3::new(1.5, 0.0, 0.0), Vec3::Z, Vec3::X, 1.0);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported);
    assert_eq!(result.curves.len(), 2, "warnings: {:?}", result.warnings);
    for curve in &result.curves {
        assert_eq!(curve.kind, SsCurveKind::Line);
        let Some(SsAnalytic::Line { direction, .. }) = curve.analytic else {
            panic!("期望直线");
        };
        assert!(direction.cross(Vec3::Z).length() < 1e-12);
    }
    assert_curve_on_surfaces(&first, &second, &result, 1e-10);

    // 轴距 = 半径和 → 相切一条母线。
    let tangent = intersect_surface_surface(
        &first,
        &cylinder(Point3::new(2.0, 0.0, 0.0), Vec3::Z, Vec3::X, 1.0),
        &options(),
    );
    assert_eq!(tangent.curves.len(), 1);
    assert!(warning_prefix(&tangent, "tangent"));

    // 轴距过大 → 无交。
    let disjoint = intersect_surface_surface(
        &first,
        &cylinder(Point3::new(3.0, 0.0, 0.0), Vec3::Z, Vec3::X, 1.0),
        &options(),
    );
    assert!(disjoint.curves.is_empty());
    assert!(warning_prefix(&disjoint, "no-intersection"));
}

#[test]
fn cylinder_cylinder_crossing_axes_sampled_curves() {
    let first = z_cylinder(1.0);
    let second = cylinder(Point3::ORIGIN, Vec3::X, Vec3::Y, 1.0);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported);
    assert!(!result.curves.is_empty(), "warnings: {:?}", result.warnings);
    assert!(warning_prefix(&result, "approximate"));
    for curve in &result.curves {
        assert!(curve.approximate);
        assert!(curve.analytic.is_none());
        assert!(curve.points.len() >= 32, "点数 {}", curve.points.len());
    }
    assert_curve_on_surfaces(&first, &second, &result, 1e-10);
    // 两圆柱面在交线两端相切（u = ±π/2），应有 tangential warning。
    assert!(warning_prefix(&result, "tangential"));
}

#[test]
fn swapping_surface_order_keeps_geometry_and_parameters_consistent() {
    // (surface_a, surface_b, expected_line_dot): plane-plane 交换后法向叉积反向（-1），
    // plane-cylinder 平行交线沿圆柱轴同向（+1）。
    let pairs: [(Surface, Surface, f64); 7] = [
        (
            plane(Point3::new(0.0, 0.0, 0.5), Vec3::Z, Vec3::X),
            z_cylinder(2.0),
            0.0,
        ),
        (
            plane(Point3::new(0.0, 0.0, 1.0), Vec3::Z, Vec3::X),
            sphere(Point3::ORIGIN, 2.0),
            0.0,
        ),
        (
            sphere(Point3::ORIGIN, 2.0),
            sphere(Point3::new(2.0, 0.0, 0.0), 2.0),
            0.0,
        ),
        (
            xy_plane(0.5),
            torus(Point3::ORIGIN, Vec3::Z, Vec3::X, 3.0, 1.0),
            0.0,
        ),
        (
            z_cylinder(1.0),
            cylinder(Point3::ORIGIN, Vec3::X, Vec3::Y, 1.0),
            0.0,
        ),
        (
            plane(Point3::ORIGIN, Vec3::Z, Vec3::X),
            plane(Point3::ORIGIN, Vec3::X, Vec3::Y),
            -1.0,
        ),
        (
            plane(Point3::new(0.5, 0.0, 0.0), Vec3::X, Vec3::Y),
            z_cylinder(1.0),
            1.0,
        ),
    ];
    for (first, second, expected_line_dot) in pairs {
        let forward = intersect_surface_surface(&first, &second, &options());
        let backward = intersect_surface_surface(&second, &first, &options());
        assert_eq!(forward.curves.len(), backward.curves.len());
        assert_curve_on_surfaces(&first, &second, &forward, 1e-10);
        assert_curve_on_surfaces(&second, &first, &backward, 1e-10);
        for (a, b) in forward.curves.iter().zip(&backward.curves) {
            assert_eq!(a.kind, b.kind);
            assert_eq!(a.closed, b.closed);
            match (a.analytic, b.analytic) {
                (
                    Some(SsAnalytic::Circle {
                        center: ca,
                        radius: ra,
                        ..
                    }),
                    Some(SsAnalytic::Circle {
                        center: cb,
                        radius: rb,
                        ..
                    }),
                ) => {
                    assert!(ca.distance_to(cb) < 1e-12);
                    assert!((ra - rb).abs() < 1e-12);
                }
                (
                    Some(SsAnalytic::Line {
                        origin: oa,
                        direction: da,
                    }),
                    Some(SsAnalytic::Line {
                        origin: ob,
                        direction: db,
                    }),
                ) => {
                    assert!(oa.distance_to(ob) < 1e-12);
                    assert!(
                        (da.dot(db) - expected_line_dot).abs() < 1e-12,
                        "da={da:?}, db={db:?}, expected_dot={expected_line_dot}"
                    );
                }
                (None, None) => {}
                other => panic!("解析描述类型不一致：{other:?}"),
            }
        }
    }
}

/* ───────────────────────── 支持矩阵与回退 ───────────────────────── */

#[test]
fn support_matrix_all_surface_pairs_are_supported() {
    // M5.0 起解析闭式对 + 一般曲面数值组合全部进入支持矩阵。
    let surfaces = [
        plane(Point3::ORIGIN, Vec3::Z, Vec3::X),
        z_cylinder(1.0),
        sphere(Point3::ORIGIN, 1.0),
        cone(Point3::ORIGIN, Vec3::Z, Vec3::X, FRAC_PI_4),
        torus(Point3::ORIGIN, Vec3::Z, Vec3::X, 2.0, 0.5),
        Surface::Revolution(geom_core::surface::RevolutionSurface {
            curve: geom_core::Curve::Line(geom_core::curve::LineCurve {
                reversed: false,
                start: Point3::new(1.0, 0.0, 0.0),
                end: Point3::new(1.0, 0.0, 1.0),
            }),
            axis_origin: Point3::ORIGIN,
            axis_direction: Vec3::Z,
            u_domain: None,
            v_domain: None,
        }),
        Surface::Extrusion(geom_core::surface::ExtrusionSurface {
            profile: geom_core::Curve::Line(geom_core::curve::LineCurve {
                reversed: false,
                start: Point3::new(-1.0, 0.0, 0.0),
                end: Point3::new(1.0, 0.0, 0.0),
            }),
            vector: Vec3::Z,
            u_domain: Some([0.0, 1.0]),
            v_domain: None,
        }),
        Surface::Nurbs(NurbsSurface {
            degree_u: 1,
            degree_v: 1,
            knots_u: vec![0.0, 0.0, 1.0, 1.0],
            knots_v: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![
                vec![Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)],
                vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
            ],
            weights: Vec::new(),
            rational: false,
            periodic_u: false,
            periodic_v: false,
        }),
    ];
    for (index, first) in surfaces.iter().enumerate() {
        for (other, second) in surfaces.iter().enumerate() {
            assert!(
                supports_surface_surface(first, second),
                "第 {index}×{other} 组合应被 M5.0 支持"
            );
        }
    }
}

#[test]
fn nurbs_pairs_use_numeric_kernel_and_are_supported() {
    let nurbs = Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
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
    // z = 0.5 平面与 z = 0 patch 无交，但组合必须被支持（不再 unsupported）。
    let plane_side = intersect_surface_surface(&xy_plane(0.5), &nurbs, &options());
    assert!(plane_side.supported);
    assert!(plane_side.curves.is_empty());
    assert!(warning_prefix(&plane_side, "no-intersection"));
    assert!(!warning_prefix(&plane_side, "unsupported"));

    let nurbs_pair = intersect_surface_surface(&nurbs, &nurbs, &options());
    assert!(nurbs_pair.supported);
    assert!(nurbs_pair.curves.is_empty());
    // 同一张 patch 与自身重合 → coincident，不伪造曲线。
    assert!(warning_prefix(&nurbs_pair, "coincident"));
}

#[test]
fn closed_and_line_curves_report_sane_tangent_error() {
    // 横截交线：切向应几乎完全落在两张曲面切平面内。
    let first = z_cylinder(1.0);
    let second = xy_plane(0.0);
    let result = intersect_surface_surface(&first, &second, &options());
    let curve = only_curve(&result);
    assert!(
        curve.tangent_error < 1e-6,
        "tangent_error = {}",
        curve.tangent_error
    );
    assert!(
        curve.surface_normal_angle > FRAC_PI_2 - 1e-6,
        "横截交线的法向夹角应接近 π/2，实际 {}",
        curve.surface_normal_angle
    );
    let uv = curve.uv_on_first();
    assert_eq!(uv.len(), curve.points.len());
    assert!(uv
        .iter()
        .all(|value| value[0].is_finite() && value[1].is_finite()));
    let uv2 = curve.uv_on_second();
    assert_eq!(uv2.len(), curve.points.len());
    assert_eq!(curve.point_list().len(), curve.points.len());
}

#[test]
fn curve_length_matches_closed_circle_polyline() {
    let first = sphere(Point3::ORIGIN, 1.0);
    let second = sphere(Point3::new(0.0, 0.0, 1.0), 1.0);
    let result = intersect_surface_surface(&first, &second, &options());
    let curve = only_curve(&result);
    let polyline = polyline_length(&curve.point_list(), curve.closed);
    assert!((curve.length - polyline).abs() < 1e-12);
    // 两单位球心距 1 → 交圆半径 √3/2，周长 ≈ 2π·0.866。
    let (_, _, radius) = circle_of(curve);
    assert!((radius - (3.0_f64.sqrt() / 2.0)).abs() < 1e-12);
    assert!((curve.length - TAU * radius).abs() / (TAU * radius) < 1e-4);
}

#[test]
fn coincident_and_parallel_never_fabricate_curves() {
    // 参数化“重合”的若干组合：一律空曲线 + warning。
    let pairs = [
        (
            plane(Point3::ORIGIN, Vec3::Z, Vec3::X),
            plane(Point3::new(1.0, 2.0, 0.0), Vec3::Z, Vec3::X),
        ),
        (z_cylinder(1.0), z_cylinder(1.0)),
        (sphere(Point3::ORIGIN, 1.0), sphere(Point3::ORIGIN, 1.0)),
    ];
    for (first, second) in pairs {
        let result = intersect_surface_surface(&first, &second, &options());
        assert!(result.supported);
        assert!(result.curves.is_empty());
        assert!(
            warning_prefix(&result, "coincident"),
            "warnings: {:?}",
            result.warnings
        );
    }
    let _ = PI;
}

#[test]
fn ss_curve_kind_as_str_matches_expected_names() {
    assert_eq!(SsCurveKind::Line.as_str(), "line");
    assert_eq!(SsCurveKind::Circle.as_str(), "circle");
    assert_eq!(SsCurveKind::Ellipse.as_str(), "ellipse");
    assert_eq!(SsCurveKind::Conic.as_str(), "conic");
    assert_eq!(SsCurveKind::Sampled.as_str(), "sampled");
}
