//! M5.0 一般曲面 S-S 求交集成测试：NURBS/NURBS、NURBS/解析、
//! Revolution/Extrusion 组合；解析对拍、闭环/开链、多分支、相切/重合、
//! 参数域截断、退化与性能。
//!
//! 约定：
//! - 每个采样点都用 `(u1,v1)/(u2,v2)` 重新求两张曲面，断言 `|P1-P2| < 1e-8`
//!   且记录的 `point` 与 `P1` 一致；
//! - 数值闭曲线保留“末点 = 首点”的重复采样，首尾距离断言 `< 1e-8`；
//! - 解析对拍用解析曲面自身参数与曲线长度做独立参照，不只看点数。

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};
use std::time::Instant;

use geom_core::curve::LineCurve;
use geom_core::surface::{
    CylinderSurface, ExtrusionSurface, NurbsSurface, PlaneSurface, RevolutionSurface,
    SphereSurface, Surface, TorusSurface,
};
use geom_core::{Curve, NurbsCurve, Point3, Vec3};

use geom_nurbs::{
    evaluate_surface, intersect_surface_surface, supports_surface_surface, SsCurveKind, SsOptions,
    SsResult,
};

const TOLERANCE: f64 = 1e-8;

fn options() -> SsOptions {
    SsOptions::default()
}

/* ───────────────────────── 构造器：解析曲面 ───────────────────────── */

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

/* ───────────────────────── 构造器：NURBS 等价曲面 ───────────────────────── */

/// 有理整圆（u 参数域 [0,4]，4 段 90°，9 个控制点）。返回 (x,y) 控制多边形与权重。
fn circle_control(radius: f64) -> (Vec<(f64, f64)>, Vec<f64>) {
    let cosine = FRAC_PI_4.cos();
    let polygon = [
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
    let weights = vec![1.0, cosine, 1.0, cosine, 1.0, cosine, 1.0, cosine, 1.0];
    (
        polygon
            .iter()
            .map(|(x, y)| (x * radius, y * radius))
            .collect(),
        weights,
    )
}

const CIRCLE_KNOTS: [f64; 12] = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];

fn nurbs_circle_curve(radius: f64, height: f64) -> NurbsCurve {
    let (polygon, weights) = circle_control(radius);
    NurbsCurve {
        reversed: false,
        degree: 2,
        knots: CIRCLE_KNOTS.to_vec(),
        control_points: polygon
            .iter()
            .map(|(x, y)| Point3::new(*x, *y, height))
            .collect(),
        weights,
        rational: true,
        closed: true,
        periodic: true,
    }
}

/// 有理二次 NURBS 圆柱（u 整周 4 段 × v 线性 1 段，v ∈ [v0, v1]）。
fn nurbs_cylinder_frame(
    origin: Point3,
    axis: Vec3,
    x_axis: Vec3,
    radius: f64,
    v0: f64,
    v1: f64,
) -> Surface {
    let axis = axis.normalized().unwrap();
    let x_axis = (x_axis - axis * axis.dot(x_axis)).normalized().unwrap();
    let y_axis = axis.cross(x_axis);
    let (polygon, weights) = circle_control(radius);
    let control_points = polygon
        .iter()
        .map(|(x, y)| {
            let radial = x_axis * *x + y_axis * *y;
            vec![origin + radial + axis * v0, origin + radial + axis * v1]
        })
        .collect();
    let weight_rows = weights
        .iter()
        .map(|weight| vec![*weight, *weight])
        .collect();
    Surface::Nurbs(NurbsSurface {
        degree_u: 2,
        degree_v: 1,
        knots_u: CIRCLE_KNOTS.to_vec(),
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points,
        weights: weight_rows,
        rational: true,
        periodic_u: true,
        periodic_v: false,
    })
}

fn nurbs_cylinder_z(radius: f64, z0: f64, z1: f64) -> Surface {
    nurbs_cylinder_frame(Point3::ORIGIN, Vec3::Z, Vec3::X, radius, z0, z1)
}

/// 标准有理 biquadratic 球（u 整周 4 段 × v 南北极 2 段，8 个 patch）。
///
/// 张量积形式：`S = U(u) ⊗ (ρ(v), z(v))`，u 方向用有理整圆控制多边形（含角点
/// `(1,1)`），v 方向用经线半圆的两段 90° 有理二次弧（角点 `(1,±1)`）。
fn nurbs_sphere(center: Point3, radius: f64) -> Surface {
    let cosine = FRAC_PI_4.cos();
    let (polygon, longitude_weights) = circle_control(1.0);
    let meridian = [
        (0.0, -1.0, 1.0),
        (1.0, -1.0, cosine),
        (1.0, 0.0, 1.0),
        (1.0, 1.0, cosine),
        (0.0, 1.0, 1.0),
    ];
    let mut control_points = Vec::with_capacity(polygon.len());
    let mut weights = Vec::with_capacity(polygon.len());
    for (index, (x, y)) in polygon.iter().enumerate() {
        let row = meridian
            .iter()
            .map(|(radial, height, _)| {
                Point3::new(
                    center.x + radius * x * radial,
                    center.y + radius * y * radial,
                    center.z + radius * height,
                )
            })
            .collect::<Vec<_>>();
        control_points.push(row);
        weights.push(
            meridian
                .iter()
                .map(|(_, _, weight)| longitude_weights[index] * weight)
                .collect::<Vec<_>>(),
        );
    }
    Surface::Nurbs(NurbsSurface {
        degree_u: 2,
        degree_v: 2,
        knots_u: CIRCLE_KNOTS.to_vec(),
        knots_v: vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
        control_points,
        weights,
        rational: true,
        periodic_u: true,
        periodic_v: false,
    })
}

/// 有理 biquadratic NURBS 圆环（u 大圆 × v 管截面，16 个 patch）。
fn nurbs_torus(major: f64, minor: f64) -> Surface {
    let cosine = FRAC_PI_4.cos();
    let (major_polygon, major_weights) = circle_control(1.0);
    // 管截面圆（圆心 (R,0)、半径 r）的 4 段 90° 有理二次弧控制多边形。
    let minor_profile = [
        (major + minor, 0.0, 1.0),
        (major + minor, minor, cosine),
        (major, minor, 1.0),
        (major - minor, minor, cosine),
        (major - minor, 0.0, 1.0),
        (major - minor, -minor, cosine),
        (major, -minor, 1.0),
        (major + minor, -minor, cosine),
        (major + minor, 0.0, 1.0),
    ];
    let control_points = major_polygon
        .iter()
        .map(|(x, y)| {
            minor_profile
                .iter()
                .map(|(radial, height, _)| Point3::new(radial * x, radial * y, *height))
                .collect::<Vec<_>>()
        })
        .collect();
    let weights = major_weights
        .iter()
        .map(|major_weight| {
            minor_profile
                .iter()
                .map(|(_, _, minor_weight)| major_weight * minor_weight)
                .collect::<Vec<_>>()
        })
        .collect();
    Surface::Nurbs(NurbsSurface {
        degree_u: 2,
        degree_v: 2,
        knots_u: CIRCLE_KNOTS.to_vec(),
        knots_v: CIRCLE_KNOTS.to_vec(),
        control_points,
        weights,
        rational: true,
        periodic_u: true,
        periodic_v: true,
    })
}

/// 双线性 NURBS 平面片：`P(u,v) = origin + u·u_dir + v·v_dir`。
fn nurbs_plane_patch(origin: Point3, u_dir: Vec3, v_dir: Vec3) -> Surface {
    let control_points = vec![
        vec![origin, origin + v_dir],
        vec![origin + u_dir, origin + u_dir + v_dir],
    ];
    Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points,
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    })
}

/* ───────────────────────── 构造器：旋转 / 拉伸 ───────────────────────── */

fn revolution(profile: Curve, axis_origin: Point3, axis_direction: Vec3) -> Surface {
    Surface::Revolution(RevolutionSurface {
        curve: profile,
        axis_origin,
        axis_direction,
        u_domain: None,
        v_domain: None,
    })
}

fn extrusion(profile: Curve, vector: Vec3, u_domain: Option<[f64; 2]>) -> Surface {
    Surface::Extrusion(ExtrusionSurface {
        profile,
        vector,
        u_domain,
        v_domain: None,
    })
}

fn revolution_cylinder(radius: f64, z0: f64, z1: f64) -> Surface {
    revolution(
        Curve::Line(LineCurve {
            reversed: false,
            start: Point3::new(radius, 0.0, z0),
            end: Point3::new(radius, 0.0, z1),
        }),
        Point3::ORIGIN,
        Vec3::Z,
    )
}

fn extrusion_cylinder(radius: f64, height: f64) -> Surface {
    extrusion(
        Curve::Nurbs(nurbs_circle_curve(radius, 0.0)),
        Vec3::new(0.0, 0.0, height),
        Some([0.0, 1.0]),
    )
}

/* ───────────────────────── 断言工具 ───────────────────────── */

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
        "期望恰好 1 条交线，实际 {}：{:?}",
        result.curves.len(),
        result.warnings
    );
    &result.curves[0]
}

/// 每个采样点重新求两张曲面：点一致、残差 ≤ tolerance、记录值自洽。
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
                "记录的 point 与 P1(u1,v1) 不一致：{}",
                point1.distance_to(sample.point)
            );
            assert!(
                point1.distance_to(point2) <= tolerance,
                "sample |P1-P2| = {} 超过容差 {tolerance}",
                point1.distance_to(point2)
            );
            assert!(sample.distance <= tolerance);
            assert!(sample.distance.is_finite());
        }
        assert!(curve.length.is_finite() && curve.length >= 0.0);
        if curve.closed {
            assert!(
                curve.points[0]
                    .point
                    .distance_to(curve.points[curve.points.len() - 1].point)
                    < 1e-8,
                "闭环首尾距离 {} >= 1e-8",
                curve.points[0]
                    .point
                    .distance_to(curve.points[curve.points.len() - 1].point)
            );
            assert!(curve.bounded, "闭环必须 bounded=true");
        }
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

/* ───────────────────────── NURBS × 解析平面 ───────────────────────── */

#[test]
fn nurbs_plane_meets_analytic_plane_in_line() {
    let first = nurbs_plane_patch(
        Point3::new(0.0, 0.0, 0.5),
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(0.0, 2.0, 0.0),
    );
    let second = plane(Point3::new(1.0, 0.0, 0.0), Vec3::X, Vec3::Y); // x = 1
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported, "warnings: {:?}", result.warnings);
    let curve = only_curve(&result);
    assert_eq!(curve.kind, SsCurveKind::Sampled);
    assert!(curve.approximate);
    assert!(curve.analytic.is_none());
    assert!(!curve.closed);
    assert!(!curve.bounded, "端点落在 patch 边界 → bounded=false");
    assert_curve_on_surfaces(&first, &second, &result, TOLERANCE);
    for sample in &curve.points {
        assert!((sample.point.x - 1.0).abs() < 1e-9);
        assert!((sample.point.z - 0.5).abs() < 1e-9);
    }
    assert!(
        (curve.length - 2.0).abs() < 1e-3,
        "length = {}",
        curve.length
    );
}

#[test]
fn swapping_numeric_surface_order_keeps_geometry() {
    let first = nurbs_plane_patch(
        Point3::new(0.0, 0.0, 0.5),
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(0.0, 2.0, 0.0),
    );
    let second = plane(Point3::new(1.0, 0.0, 0.0), Vec3::X, Vec3::Y);
    let forward = intersect_surface_surface(&first, &second, &options());
    let backward = intersect_surface_surface(&second, &first, &options());
    assert_eq!(forward.curves.len(), backward.curves.len());
    assert_curve_on_surfaces(&second, &first, &backward, TOLERANCE);
    assert!(
        (forward.curves[0].length - backward.curves[0].length).abs() < 1e-9,
        "交换顺序后长度不一致"
    );
    // 参数归属随曲面顺序交换：forward 的 (u1,v1) 是 NURBS 参数，
    // backward 的 (u1,v1) 是平面参数。
    // 平面 x=1（normal=X, xAxis=Y）的参数化：u = y，v = z。
    let forward_uv = forward.curves[0].uv_on_second();
    for value in forward_uv {
        assert!((value[1] - 0.5).abs() < 1e-9, "平面 v(=z) 应恒为 0.5");
    }
    // 交换顺序后，平面是“第一张曲面”，其参数仍在 uv_on_first 中。
    let backward_uv = backward.curves[0].uv_on_first();
    for value in backward_uv {
        assert!((value[1] - 0.5).abs() < 1e-9, "交换后平面 v(=z) 应恒为 0.5");
    }
}

#[test]
fn parallel_nurbs_planes_have_no_intersection() {
    let first = nurbs_plane_patch(
        Point3::new(0.0, 0.0, 0.5),
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(0.0, 2.0, 0.0),
    );
    let second = nurbs_plane_patch(
        Point3::new(0.0, 0.0, 1.5),
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(0.0, 2.0, 0.0),
    );
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported);
    assert!(result.curves.is_empty());
    assert!(
        warning_prefix(&result, "no-intersection")
            || warning_prefix(&result, "coincident")
            || warning_prefix(&result, "tangent"),
        "warnings: {:?}",
        result.warnings
    );
}

/* ───────────────────────── NURBS 圆柱 × 平面（解析对拍） ───────────────────────── */

#[test]
fn nurbs_cylinder_meets_plane_in_circle() {
    let first = nurbs_cylinder_z(1.0, -2.0, 2.0);
    let second = xy_plane(0.5);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported, "warnings: {:?}", result.warnings);
    let curve = only_curve(&result);
    assert!(curve.closed);
    assert!(curve.approximate);
    assert_curve_on_surfaces(&first, &second, &result, TOLERANCE);
    assert!(
        (curve.length - TAU).abs() / TAU < 1e-3,
        "圆周长度 {} vs {}",
        curve.length,
        TAU
    );
    for sample in &curve.points {
        let radial = (sample.point.x * sample.point.x + sample.point.y * sample.point.y).sqrt();
        assert!((radial - 1.0).abs() < 1e-8);
        assert!((sample.point.z - 0.5).abs() < 1e-8);
    }
    // 闭环首尾一致（数值闭环保留重复首点）。
    assert!(
        curve.points[0]
            .point
            .distance_to(curve.points[curve.points.len() - 1].point)
            < 1e-8
    );
}

#[test]
fn nurbs_cylinder_circle_matches_analytic_pair_result() {
    let analytic_cylinder = cylinder(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0);
    let analytic_plane = xy_plane(0.5);
    let analytic = intersect_surface_surface(&analytic_cylinder, &analytic_plane, &options());
    let analytic_curve = only_curve(&analytic);
    let Some(geom_nurbs::SsAnalytic::Circle {
        center,
        normal,
        radius,
    }) = analytic_curve.analytic
    else {
        panic!("解析圆柱×平面应给圆解析描述");
    };
    assert!((radius - 1.0).abs() < 1e-12);
    assert!(center.distance_to(Point3::new(0.0, 0.0, 0.5)) < 1e-12);
    assert!(normal.cross(Vec3::Z).length() < 1e-12);

    let nurbs_cylinder_surface = nurbs_cylinder_z(1.0, -2.0, 2.0);
    let numeric = intersect_surface_surface(&nurbs_cylinder_surface, &analytic_plane, &options());
    let numeric_curve = only_curve(&numeric);
    assert!(numeric_curve.closed);
    assert_curve_on_surfaces(
        &nurbs_cylinder_surface,
        &analytic_plane,
        &numeric,
        TOLERANCE,
    );
    assert!(
        (numeric_curve.length - TAU * radius).abs() / (TAU * radius) < 1e-3,
        "数值长度 {} vs 解析 {}",
        numeric_curve.length,
        TAU * radius
    );
    // 数值曲线所有点到解析圆心的距离都应为 radius。
    for sample in &numeric_curve.points {
        assert!((sample.point.distance_to(center) - radius).abs() < 1e-8);
    }
}

#[test]
fn nurbs_plane_cuts_cylinder_into_two_lines() {
    // 平面 y = 0 与圆柱 x²+y²=1 交于 x=±1 两条母线（多分支开链）。
    let nurbs_plane_surface = nurbs_plane_patch(
        Point3::new(-2.0, 0.0, -2.0),
        Vec3::new(4.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 4.0),
    );
    let nurbs_cylinder_surface = nurbs_cylinder_z(1.0, -2.0, 2.0);
    let result =
        intersect_surface_surface(&nurbs_plane_surface, &nurbs_cylinder_surface, &options());
    assert!(result.supported, "warnings: {:?}", result.warnings);
    assert_eq!(result.curves.len(), 2, "warnings: {:?}", result.warnings);
    assert_curve_on_surfaces(
        &nurbs_plane_surface,
        &nurbs_cylinder_surface,
        &result,
        TOLERANCE,
    );
    let mut xs: Vec<f64> = result
        .curves
        .iter()
        .map(|curve| curve.points[0].point.x)
        .collect();
    xs.sort_by(|a, b| a.total_cmp(b));
    assert!((xs[0] + 1.0).abs() < 1e-6, "x = {}", xs[0]);
    assert!((xs[1] - 1.0).abs() < 1e-6, "x = {}", xs[1]);
    for curve in &result.curves {
        assert!(!curve.closed);
        assert!(!curve.bounded);
    }
}

/* ───────────────────────── NURBS 球 × 平面 / 球 × 球 ───────────────────────── */

#[test]
fn nurbs_sphere_meets_plane_in_circle() {
    let first = nurbs_sphere(Point3::ORIGIN, 1.0);
    let second = xy_plane(0.5);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported, "warnings: {:?}", result.warnings);
    let curve = only_curve(&result);
    assert!(curve.closed);
    assert_curve_on_surfaces(&first, &second, &result, TOLERANCE);
    let expected_radius = (1.0_f64 - 0.25).sqrt();
    assert!(
        (curve.length - TAU * expected_radius).abs() / (TAU * expected_radius) < 1e-3,
        "length = {}",
        curve.length
    );
    for sample in &curve.points {
        let radial = (sample.point.x * sample.point.x + sample.point.y * sample.point.y).sqrt();
        assert!((radial - expected_radius).abs() < 1e-8);
        assert!((sample.point.z - 0.5).abs() < 1e-8);
    }
}

#[test]
fn nurbs_spheres_intersect_in_circle_matching_analytic() {
    let analytic_first = sphere(Point3::ORIGIN, 1.0);
    let analytic_second = sphere(Point3::new(1.0, 0.0, 0.0), 1.0);
    let analytic = intersect_surface_surface(&analytic_first, &analytic_second, &options());
    let analytic_curve = only_curve(&analytic);
    let expected_radius = (3.0_f64).sqrt() / 2.0;
    // 解析圆是 256 点采样，折线长度略小于 2πr（相对误差 ~1e-5）。
    assert!((analytic_curve.length - TAU * expected_radius).abs() / (TAU * expected_radius) < 1e-4);

    let first = nurbs_sphere(Point3::ORIGIN, 1.0);
    let second = nurbs_sphere(Point3::new(1.0, 0.0, 0.0), 1.0);
    let numeric = intersect_surface_surface(&first, &second, &options());
    assert!(numeric.supported, "warnings: {:?}", numeric.warnings);
    assert_eq!(numeric.curves.len(), 1, "warnings: {:?}", numeric.warnings);
    assert_curve_on_surfaces(&first, &second, &numeric, TOLERANCE);
    let curve = &numeric.curves[0];
    assert!(curve.closed);
    assert!(
        (curve.length - analytic_curve.length).abs() / analytic_curve.length < 1e-3,
        "数值圆周长 {} vs 解析 {}",
        curve.length,
        analytic_curve.length
    );
    for sample in &curve.points {
        assert!((sample.point.distance_to(Point3::ORIGIN) - 1.0).abs() < 1e-8);
        assert!((sample.point.distance_to(Point3::new(1.0, 0.0, 0.0)) - 1.0).abs() < 1e-8);
        // 交线平面 x = 0.5。
        assert!((sample.point.x - 0.5).abs() < 1e-8);
    }
}

/* ───────────────────────── NURBS 圆柱 × NURBS 圆柱（闭环/多分支） ───────────────────────── */

#[test]
fn two_nurbs_cylinders_crossing_axes_give_two_closed_loops() {
    let first = nurbs_cylinder_z(1.0, -2.0, 2.0);
    // 沿 X 轴的圆柱：径向基 Y/Z。
    let second = nurbs_cylinder_frame(Point3::ORIGIN, Vec3::X, Vec3::Y, 1.0, -2.0, 2.0);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported, "warnings: {:?}", result.warnings);
    assert_eq!(
        result.curves.len(),
        2,
        "两圆柱交线应为 2 支闭环：warnings: {:?}",
        result.warnings
    );
    assert_curve_on_surfaces(&first, &second, &result, TOLERANCE);
    for curve in &result.curves {
        assert!(curve.closed, "每支应为闭环");
        assert!(curve.approximate);
        // 交线是平面 x=±z 内的椭圆，半轴 √2 与 1 → 周长（Ramanujan）≈ 7.6403956；
        // 离散 marching 弦长实测 ≈ 7.63659（受步长弦高差限制）。
        assert!(
            (curve.length - 7.6403956).abs() < 5e-3,
            "length = {}",
            curve.length
        );
    }
}

/* ───────────────────────── NURBS 圆环 × 平面（多分支） ───────────────────────── */

#[test]
fn nurbs_torus_meets_plane_in_two_circles() {
    let first = nurbs_torus(3.0, 1.0);
    let second = xy_plane(0.0);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported, "warnings: {:?}", result.warnings);
    assert_eq!(
        result.curves.len(),
        2,
        "平面过环心应得 2 条交线：warnings: {:?}",
        result.warnings
    );
    assert_curve_on_surfaces(&first, &second, &result, TOLERANCE);
    let mut radii: Vec<f64> = result
        .curves
        .iter()
        .map(|curve| {
            let point = curve.points[0].point;
            (point.x * point.x + point.y * point.y).sqrt()
        })
        .collect();
    radii.sort_by(|a, b| a.total_cmp(b));
    assert!((radii[0] - 2.0).abs() < 1e-6, "radii = {radii:?}");
    assert!((radii[1] - 4.0).abs() < 1e-6, "radii = {radii:?}");
}

#[test]
fn analytic_torus_meets_nurbs_plane_in_two_circles() {
    // 反向组合：解析圆环 × NURBS 平面片（数值内核统一处理）。
    let first = torus(Point3::ORIGIN, Vec3::Z, Vec3::X, 3.0, 1.0);
    let second = nurbs_plane_patch(
        Point3::new(-5.0, -5.0, 0.0),
        Vec3::new(10.0, 0.0, 0.0),
        Vec3::new(0.0, 10.0, 0.0),
    );
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported, "warnings: {:?}", result.warnings);
    assert_eq!(result.curves.len(), 2, "warnings: {:?}", result.warnings);
    assert_curve_on_surfaces(&first, &second, &result, TOLERANCE);
    let mut radii: Vec<f64> = result
        .curves
        .iter()
        .map(|curve| {
            let point = curve.points[0].point;
            (point.x * point.x + point.y * point.y).sqrt()
        })
        .collect();
    radii.sort_by(|a, b| a.total_cmp(b));
    assert!((radii[0] - 2.0).abs() < 1e-6, "radii = {radii:?}");
    assert!((radii[1] - 4.0).abs() < 1e-6, "radii = {radii:?}");
}

/* ───────────────────────── 圆柱 × 球（旧矩阵之外的解析对） ───────────────────────── */

#[test]
fn cylinder_sphere_is_supported_and_matches_nurbs_version() {
    let analytic_cylinder_surface = cylinder(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0);
    let analytic_sphere_surface = sphere(Point3::new(0.5, 0.0, 0.0), 1.2);
    let analytic = intersect_surface_surface(
        &analytic_cylinder_surface,
        &analytic_sphere_surface,
        &options(),
    );
    assert!(analytic.supported, "warnings: {:?}", analytic.warnings);
    assert!(
        supports_surface_surface(&analytic_cylinder_surface, &analytic_sphere_surface),
        "cylinder-sphere 应被 M5.0 支持"
    );
    assert!(
        !analytic.curves.is_empty(),
        "warnings: {:?}",
        analytic.warnings
    );
    assert_curve_on_surfaces(
        &analytic_cylinder_surface,
        &analytic_sphere_surface,
        &analytic,
        1e-7,
    );
    let analytic_lengths: Vec<f64> = analytic.curves.iter().map(|c| c.length).collect();

    let nurbs_cylinder_surface = nurbs_cylinder_z(1.0, -3.0, 3.0);
    let nurbs_sphere_surface = nurbs_sphere(Point3::new(0.5, 0.0, 0.0), 1.2);
    let numeric =
        intersect_surface_surface(&nurbs_cylinder_surface, &nurbs_sphere_surface, &options());
    assert!(numeric.supported, "warnings: {:?}", numeric.warnings);
    assert!(
        !numeric.curves.is_empty(),
        "warnings: {:?}",
        numeric.warnings
    );
    assert_curve_on_surfaces(
        &nurbs_cylinder_surface,
        &nurbs_sphere_surface,
        &numeric,
        TOLERANCE,
    );
    let numeric_lengths: Vec<f64> = numeric.curves.iter().map(|c| c.length).collect();
    assert_eq!(numeric_lengths.len(), analytic_lengths.len());
    let mut analytic_total: f64 = analytic_lengths.iter().sum();
    let mut numeric_total: f64 = numeric_lengths.iter().sum();
    analytic_total = analytic_total.max(1e-12);
    numeric_total = numeric_total.max(1e-12);
    assert!(
        (analytic_total - numeric_total).abs() / analytic_total < 1e-4,
        "总长度 {} vs {}",
        analytic_total,
        numeric_total
    );
}

/* ───────────────────────── 开链 / 参数域边界 ───────────────────────── */

#[test]
fn open_chain_truncated_at_patch_boundary_is_bounded_false() {
    // 球面 z=0 大圆（半径 1）与 NURBS 平面片 y∈[0,0.3] 的交线是两段开弧。
    let first = nurbs_plane_patch(
        Point3::new(-2.0, 0.0, 0.0),
        Vec3::new(4.0, 0.0, 0.0),
        Vec3::new(0.0, 0.3, 0.0),
    );
    let second = sphere(Point3::ORIGIN, 1.0);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported, "warnings: {:?}", result.warnings);
    assert_eq!(result.curves.len(), 2, "warnings: {:?}", result.warnings);
    assert_curve_on_surfaces(&first, &second, &result, TOLERANCE);
    for curve in &result.curves {
        assert!(!curve.closed);
        assert!(!curve.bounded, "端点落在 patch 参数域边界应 bounded=false");
        assert!(
            warning_prefix(&result, "truncated") || warning_prefix(&result, "unbounded"),
            "warnings: {:?}",
            result.warnings
        );
        // 端点都在 y ∈ {0, 0.3} 的裁剪边界上。
        for end in [curve.points.first().unwrap(), curve.points.last().unwrap()] {
            assert!(
                (end.point.y - 0.0).abs() < 1e-7 || (end.point.y - 0.3).abs() < 1e-7,
                "endpoint y = {}",
                end.point.y
            );
            assert!((end.point.z).abs() < 1e-8);
        }
    }
}

/* ───────────────────────── 相切 / 重合 / 无交 ───────────────────────── */

#[test]
fn tangent_nurbs_plane_and_sphere_warn_without_curves() {
    let nurbs_plane_surface = nurbs_plane_patch(
        Point3::new(-2.0, -2.0, 1.0),
        Vec3::new(4.0, 0.0, 0.0),
        Vec3::new(0.0, 4.0, 0.0),
    );
    let sphere_surface = sphere(Point3::ORIGIN, 1.0);
    let result = intersect_surface_surface(&nurbs_plane_surface, &sphere_surface, &options());
    assert!(result.supported);
    assert!(result.curves.is_empty(), "相切不得伪造曲线");
    assert!(
        warning_prefix(&result, "tangent")
            || warning_prefix(&result, "tangential")
            || warning_prefix(&result, "degenerate"),
        "warnings: {:?}",
        result.warnings
    );
}

#[test]
fn coincident_nurbs_planes_warn_without_curves() {
    let first = nurbs_plane_patch(
        Point3::new(0.0, 0.0, 0.5),
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(0.0, 2.0, 0.0),
    );
    let second = first.clone();
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported);
    assert!(result.curves.is_empty(), "重合面不得伪造曲线");
    assert!(
        warning_prefix(&result, "coincident"),
        "warnings: {:?}",
        result.warnings
    );
}

#[test]
fn disjoint_nurbs_and_sphere_report_no_intersection() {
    let nurbs_plane_surface = nurbs_plane_patch(
        Point3::new(-1.0, -1.0, 0.0),
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(0.0, 2.0, 0.0),
    );
    let sphere_surface = sphere(Point3::new(0.0, 0.0, 10.0), 1.0);
    let result = intersect_surface_surface(&nurbs_plane_surface, &sphere_surface, &options());
    assert!(result.supported);
    assert!(result.curves.is_empty());
    assert!(
        warning_prefix(&result, "no-intersection"),
        "warnings: {:?}",
        result.warnings
    );
}

/* ───────────────────────── 旋转 / 拉伸组合 ───────────────────────── */

#[test]
fn revolution_cylinder_meets_plane_in_circle() {
    let first = revolution_cylinder(1.0, -2.0, 2.0);
    let second = xy_plane(0.5);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported, "warnings: {:?}", result.warnings);
    let curve = only_curve(&result);
    assert!(curve.closed, "warnings: {:?}", result.warnings);
    assert_curve_on_surfaces(&first, &second, &result, TOLERANCE);
    assert!((curve.length - TAU).abs() / TAU < 1e-3);
}

#[test]
fn extrusion_cylinder_meets_plane_in_circle() {
    let first = extrusion_cylinder(1.0, 2.0);
    let second = xy_plane(1.0);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported, "warnings: {:?}", result.warnings);
    let curve = only_curve(&result);
    assert!(curve.closed, "warnings: {:?}", result.warnings);
    assert_curve_on_surfaces(&first, &second, &result, TOLERANCE);
    assert!((curve.length - TAU).abs() / TAU < 1e-3);
}

#[test]
fn unbounded_extrusion_meets_plane_in_bounded_circle() {
    // 拉伸 u 方向无界（圆柱），平面 z=0.5 的交线仍是有限圆。
    let first = extrusion(
        Curve::Nurbs(nurbs_circle_curve(1.0, 0.0)),
        Vec3::new(0.0, 0.0, 1.0),
        None,
    );
    let second = xy_plane(0.5);
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported, "warnings: {:?}", result.warnings);
    let curve = only_curve(&result);
    assert!(curve.closed, "warnings: {:?}", result.warnings);
    assert_curve_on_surfaces(&first, &second, &result, TOLERANCE);
    assert!((curve.length - TAU).abs() / TAU < 2e-3);
}

#[test]
fn extrusion_cylinder_meets_nurbs_plane_in_circle() {
    let first = extrusion_cylinder(1.0, 2.0);
    let second = nurbs_plane_patch(
        Point3::new(-1.5, -1.5, 1.0),
        Vec3::new(3.0, 0.0, 0.0),
        Vec3::new(0.0, 3.0, 0.0),
    );
    let result = intersect_surface_surface(&first, &second, &options());
    assert!(result.supported, "warnings: {:?}", result.warnings);
    let curve = only_curve(&result);
    assert!(curve.closed, "warnings: {:?}", result.warnings);
    assert_curve_on_surfaces(&first, &second, &result, TOLERANCE);
    assert!((curve.length - TAU).abs() / TAU < 1e-3);
}

/* ───────────────────────── 退化输入 ───────────────────────── */

#[test]
fn collapsed_nurbs_patch_is_handled_with_warning() {
    // 所有控制点重合 → 曲面塌缩成一点；不得 panic / 死循环 / 伪造曲线。
    let control_points = vec![
        vec![Point3::ORIGIN, Point3::ORIGIN],
        vec![Point3::ORIGIN, Point3::ORIGIN],
    ];
    let collapsed = Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points,
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    });
    let result = intersect_surface_surface(&collapsed, &xy_plane(0.0), &options());
    assert!(result.supported);
    assert!(result.curves.is_empty());
    assert!(
        warning_prefix(&result, "degenerate")
            || warning_prefix(&result, "no-intersection")
            || warning_prefix(&result, "tangent"),
        "warnings: {:?}",
        result.warnings
    );
}

#[test]
fn line_like_nurbs_patch_zero_normal_does_not_crash() {
    // v 方向控制点相同 → S_v = 0、法向为零；曲面退化成一条线段。
    let line_like = Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![Point3::new(-1.0, 0.0, 0.0), Point3::new(-1.0, 0.0, 0.0)],
            vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    });
    let result = intersect_surface_surface(&line_like, &xy_plane(0.0), &options());
    assert!(result.supported);
    // 整条线段都在平面上 → 重合；不得伪造一条“曲线”。
    assert!(result.curves.is_empty(), "退化线面不得伪造交线");
}

/* ───────────────────────── 更高次数 / 内部结点 ───────────────────────── */

#[test]
fn bicubic_nurbs_patch_meets_plane() {
    // 双三次 patch：z 随 u 线性增长，与 z=0.5 的交线是一段沿 v 的开链。
    let mut control_points = Vec::new();
    for i in 0..4 {
        let u = i as f64 * 2.0 / 3.0;
        let z = 0.2 + 0.3 * u;
        control_points.push(vec![
            Point3::new(u, 0.0, z),
            Point3::new(u, 2.0, z),
            Point3::new(u, 2.0, z + 0.001),
            Point3::new(u, 0.0, z + 0.001),
        ]);
    }
    let patch = Surface::Nurbs(NurbsSurface {
        degree_u: 3,
        degree_v: 3,
        knots_u: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        control_points,
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    });
    let result = intersect_surface_surface(&patch, &xy_plane(0.5), &options());
    assert!(result.supported, "warnings: {:?}", result.warnings);
    let curve = only_curve(&result);
    assert!(!curve.closed);
    assert_curve_on_surfaces(&patch, &xy_plane(0.5), &result, TOLERANCE);
    for sample in &curve.points {
        assert!((sample.point.z - 0.5).abs() < 1e-8);
    }
}

#[test]
fn nurbs_surface_with_interior_knot_spans_decomposes_correctly() {
    // u 方向两个 span 的双线性曲面（内部结点重数 1 = 次数 1）。
    let patch = Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 2.0, 2.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
            vec![Point3::new(1.0, 0.0, 0.5), Point3::new(1.0, 1.0, 0.5)],
            vec![Point3::new(2.0, 0.0, 0.0), Point3::new(2.0, 1.0, 0.0)],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    });
    let result = intersect_surface_surface(&patch, &xy_plane(0.25), &options());
    assert!(result.supported, "warnings: {:?}", result.warnings);
    // z(u) 先升后降：z=0.25 在两个 span 各交出一条平行线，共 2 支。
    assert_eq!(result.curves.len(), 2, "warnings: {:?}", result.warnings);
    assert_curve_on_surfaces(&patch, &xy_plane(0.25), &result, TOLERANCE);
    let mut xs = Vec::new();
    for curve in &result.curves {
        for sample in &curve.points {
            assert!((sample.point.z - 0.25).abs() < 1e-8);
        }
        xs.push(curve.points[0].point.x);
    }
    xs.sort_by(|a, b| a.total_cmp(b));
    assert!((xs[0] - 0.5).abs() < 1e-6, "x = {xs:?}");
    assert!((xs[1] - 1.5).abs() < 1e-6, "x = {xs:?}");
}

/* ───────────────────────── 精度 / 闭环一致性 ───────────────────────── */

#[test]
fn all_numeric_samples_respect_tolerance() {
    let pairs: Vec<(&str, Surface, Surface)> = vec![
        (
            "nurbs-cylinder/plane",
            nurbs_cylinder_z(1.0, -2.0, 2.0),
            xy_plane(0.5),
        ),
        (
            "nurbs-sphere/plane",
            nurbs_sphere(Point3::ORIGIN, 1.0),
            xy_plane(0.5),
        ),
        (
            "nurbs-sphere/nurbs-sphere",
            nurbs_sphere(Point3::ORIGIN, 1.0),
            nurbs_sphere(Point3::new(1.0, 0.0, 0.0), 1.0),
        ),
        (
            "analytic-cylinder/sphere",
            cylinder(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0),
            sphere(Point3::new(0.5, 0.0, 0.0), 1.2),
        ),
        (
            "revolution/plane",
            revolution_cylinder(1.0, -2.0, 2.0),
            xy_plane(0.5),
        ),
        (
            "extrusion/plane",
            extrusion_cylinder(1.0, 2.0),
            xy_plane(0.5),
        ),
    ];
    for (name, first, second) in pairs {
        let result = intersect_surface_surface(&first, &second, &options());
        assert!(result.supported, "{name}: {:?}", result.warnings);
        assert!(!result.curves.is_empty(), "{name}: {:?}", result.warnings);
        for curve in &result.curves {
            assert!(
                curve.max_distance < TOLERANCE,
                "{name}: max_distance = {}",
                curve.max_distance
            );
            // 数值曲线的离散切向由相邻采样差得到，误差量级 ~ 步长/曲率半径；
            // 实测 nurbs-cylinder/plane tangent_error ≈ 0.0429 rad。
            assert!(
                curve.tangent_error < 0.05,
                "{name}: tangent_error = {}",
                curve.tangent_error
            );
            for sample in &curve.points {
                assert!(sample.distance < TOLERANCE, "{name}: {}", sample.distance);
            }
        }
        assert_curve_on_surfaces(&first, &second, &result, TOLERANCE);
    }
}

#[test]
fn closed_numeric_curves_are_closed_to_machine_precision() {
    let first = nurbs_sphere(Point3::ORIGIN, 1.0);
    let second = nurbs_sphere(Point3::new(1.0, 0.0, 0.0), 1.0);
    let result = intersect_surface_surface(&first, &second, &options());
    let curve = only_curve(&result);
    assert!(curve.closed);
    let head = curve.points.first().unwrap();
    let tail = curve.points.last().unwrap();
    assert!(
        head.point.distance_to(tail.point) < 1e-8,
        "闭环首尾距离 {}",
        head.point.distance_to(tail.point)
    );
    assert!((head.u1 - tail.u1).abs() < 1e-12);
    assert!((head.v1 - tail.v1).abs() < 1e-12);
    assert!((head.u2 - tail.u2).abs() < 1e-12);
    assert!((head.v2 - tail.v2).abs() < 1e-12);
    // 长度与折线一致（重复首点贡献 0）。
    let polyline = polyline_length(&curve.point_list(), curve.closed);
    assert!((curve.length - polyline).abs() < 1e-12);
}

/* ───────────────────────── 错误 / 选项 ───────────────────────── */

#[test]
fn invalid_options_are_rejected() {
    let first = nurbs_cylinder_z(1.0, -2.0, 2.0);
    let second = xy_plane(0.5);
    let cases: Vec<(&str, SsOptions)> = vec![
        (
            "tolerance",
            SsOptions {
                tolerance: 0.0,
                ..options()
            },
        ),
        (
            "step_size",
            SsOptions {
                step_size: -1.0,
                ..options()
            },
        ),
        (
            "max_iterations",
            SsOptions {
                max_iterations: 0,
                ..options()
            },
        ),
        (
            "max_patches",
            SsOptions {
                max_patches: 0,
                ..options()
            },
        ),
        (
            "dedupe",
            SsOptions {
                dedupe: 0.0,
                ..options()
            },
        ),
        (
            "tangent_tolerance",
            SsOptions {
                tangent_tolerance: f64::NAN,
                ..options()
            },
        ),
    ];
    for (name, case) in cases {
        let result = intersect_surface_surface(&first, &second, &case);
        assert!(!result.supported, "{name} 应被拒绝");
        assert!(result.curves.is_empty());
        assert!(
            warning_prefix(&result, "invalid-options"),
            "{name}: warnings: {:?}",
            result.warnings
        );
    }
}

#[test]
fn invalid_nurbs_geometry_is_rejected() {
    // 权重非法（<=0）的 NURBS 曲面应给 invalid-surface，而不是 panic。
    let bad = Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)],
            vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ],
        weights: vec![vec![1.0, 0.0], vec![1.0, 1.0]],
        rational: true,
        periodic_u: false,
        periodic_v: false,
    });
    let result = intersect_surface_surface(&bad, &xy_plane(0.5), &options());
    assert!(!result.supported);
    assert!(warning_prefix(&result, "invalid-surface"));
    assert!(result.curves.is_empty());
}

/* ───────────────────────── 性能 ───────────────────────── */

#[test]
fn performance_typical_nurbs_pair_under_budget() {
    let first = nurbs_cylinder_z(1.0, -2.0, 2.0);
    let second = xy_plane(0.5);
    let iterations = 3;
    let mut best = f64::INFINITY;
    for _ in 0..iterations {
        let start = Instant::now();
        let result = intersect_surface_surface(&first, &second, &options());
        best = best.min(start.elapsed().as_secs_f64());
        assert!(!result.curves.is_empty());
    }
    let threshold = if cfg!(debug_assertions) { 5.0 } else { 0.1 };
    println!(
        "perf typical nurbs-cylinder/plane: best = {:.3} ms",
        best * 1000.0
    );
    assert!(
        best < threshold,
        "典型单对最优耗时 {:.3} ms 超过 {threshold} s",
        best * 1000.0
    );
}

#[test]
fn performance_two_nurbs_spheres_under_budget() {
    let first = nurbs_sphere(Point3::ORIGIN, 1.0);
    let second = nurbs_sphere(Point3::new(1.0, 0.0, 0.0), 1.0);
    let iterations = 3;
    let mut best = f64::INFINITY;
    for _ in 0..iterations {
        let start = Instant::now();
        let result = intersect_surface_surface(&first, &second, &options());
        best = best.min(start.elapsed().as_secs_f64());
        assert_eq!(result.curves.len(), 1, "warnings: {:?}", result.warnings);
    }
    let threshold = if cfg!(debug_assertions) { 10.0 } else { 0.1 };
    println!(
        "perf typical nurbs-sphere/nurbs-sphere: best = {:.3} ms",
        best * 1000.0
    );
    assert!(
        best < threshold,
        "NURBS 球-球最优耗时 {:.3} ms 超过 {threshold} s",
        best * 1000.0
    );
}

/* ───────────────────────── 结果结构 ───────────────────────── */

#[test]
fn numeric_result_reports_sampled_kind_and_parameters() {
    let first = nurbs_cylinder_z(1.0, -2.0, 2.0);
    let second = xy_plane(0.5);
    let result = intersect_surface_surface(&first, &second, &options());
    let curve = only_curve(&result);
    assert_eq!(curve.kind, SsCurveKind::Sampled);
    assert!(curve.approximate);
    assert!(curve.analytic.is_none());
    let uv_first = curve.uv_on_first();
    let uv_second = curve.uv_on_second();
    assert_eq!(uv_first.len(), curve.points.len());
    assert_eq!(uv_second.len(), curve.points.len());
    assert!(uv_first
        .iter()
        .all(|value| value[0].is_finite() && value[1].is_finite()));
    assert!(uv_second
        .iter()
        .all(|value| value[0].is_finite() && value[1].is_finite()));
    assert!(curve.surface_normal_angle > FRAC_PI_4);
    // 圆柱-水平面横截：法向夹角应接近 π/2。
    assert!(curve.surface_normal_angle > FRAC_PI_2 - 1e-3);
    let _ = torus(Point3::ORIGIN, Vec3::Z, Vec3::X, 2.0, 0.5);
}
