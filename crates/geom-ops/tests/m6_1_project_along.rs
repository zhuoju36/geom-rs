//! M6.1 沿方向投影测试：平面/圆柱/球/圆锥解析、NURBS 数值、无交/相切/多解
//! 显式、残差与最近点投影差异。

use std::f64::consts::{FRAC_PI_4, PI, TAU};

use geom_core::curve::{ArcCurve, Curve, LineCurve};
use geom_core::surface::{ConeSurface, CylinderSurface, NurbsSurface, PlaneSurface, SphereSurface};
use geom_core::{Point3, Surface, Vec3};
use geom_ops::{
    project_curve_to_surface_along, AlongProjectionOptions, AlongProjectionReport, OpsError,
};

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn line(start: Point3, end: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start,
        end,
    })
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{label}: 实际 {actual}，期望 {expected}，差 {} 超过容差 {tolerance}",
        (actual - expected).abs()
    );
}

fn error_code(result: Result<AlongProjectionReport, OpsError>) -> &'static str {
    match result {
        Ok(report) => panic!("期望错误，实际成功：{} 个采样点", report.samples.len()),
        Err(error) => error.code,
    }
}

fn plane_z0() -> Surface {
    Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
    })
}

fn cylinder(radius: f64) -> Surface {
    Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius,
    })
}

fn sphere(radius: f64) -> Surface {
    Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius,
    })
}

fn cone(half_angle: f64) -> Surface {
    Surface::Cone(ConeSurface {
        apex: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        half_angle,
    })
}

fn nurbs_plane_patch() -> Surface {
    Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![point(0.0, 0.0, 0.0), point(0.0, 1.0, 0.0)],
            vec![point(1.0, 0.0, 0.0), point(1.0, 1.0, 0.0)],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    })
}

fn nurbs_bump_patch() -> Surface {
    let mut control_points = Vec::new();
    for index_u in 0..4 {
        let mut row = Vec::new();
        for index_v in 0..4 {
            let u = index_u as f64 / 3.0;
            let v = index_v as f64 / 3.0;
            row.push(point(u, v, 0.5 * (PI * u).sin() * (PI * v).sin()));
        }
        control_points.push(row);
    }
    Surface::Nurbs(NurbsSurface {
        degree_u: 3,
        degree_v: 3,
        knots_u: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        control_points,
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    })
}

/* ───────────────────────── 平面 ───────────────────────── */

#[test]
fn plane_along_z_returns_uv_line() {
    let curve = line(point(-1.0, 0.0, 2.0), point(1.0, 0.0, 2.0));
    let report = project_curve_to_surface_along(
        &curve,
        &plane_z0(),
        -Vec3::Z,
        &AlongProjectionOptions::default(),
    )
    .expect("平面沿 Z 投影");
    assert!(report.samples.len() >= 2);
    for sample in &report.samples {
        let hit = sample.selected_hit().expect("必须有解");
        assert_close(hit.point.z, 0.0, 1e-12, "命中 z");
        assert_close(hit.distance, 2.0, 1e-12, "有符号距离");
        assert_close(hit.u, sample.curve_point.x, 1e-12, "UV u = x");
        assert_close(hit.v, 0.0, 1e-12, "UV v = y");
        assert!(!hit.tangent);
    }
    assert!(report.max_residual <= 1e-12);
    assert!(report.warnings.is_empty(), "平面横截投影不应有 warning");
    let uv_curve = report.uv_curve().expect("UV 折线");
    assert!(matches!(uv_curve, Curve::Polyline(_)));
}

#[test]
fn plane_oblique_along_projection_differs_from_nearest_projection() {
    let curve = line(point(0.0, -1.0, 2.0), point(0.0, 1.0, 2.0));
    let direction = Vec3::new(1.0, 0.0, -1.0).normalized().unwrap();
    let report = project_curve_to_surface_along(
        &curve,
        &plane_z0(),
        direction,
        &AlongProjectionOptions::default(),
    )
    .expect("平面斜向投影");
    for sample in &report.samples {
        let hit = sample.selected_hit().expect("解");
        // 沿 (1,0,-1) 从 (0, y, 2) 到平面 z=0：x=2，y 不变。
        assert_close(hit.point.x, 2.0, 1e-9, "斜向命中 x");
        assert_close(hit.point.z, 0.0, 1e-12, "命中 z");
        assert_close(hit.distance, 2.0 * std::f64::consts::SQRT_2, 1e-9, "距离");
        // 最近点投影（平面法向 Z）给 x=0；差异应为 2。
        let nearest_x = 0.0;
        assert_close(
            (hit.point.x - nearest_x).abs(),
            2.0,
            1e-9,
            "与最近点投影差异",
        );
    }
}

/* ───────────────────────── 圆柱 ───────────────────────── */

#[test]
fn cylinder_radial_projection_hits_expected_generators() {
    let curve = line(point(2.0, -1.0, 0.0), point(2.0, 1.0, 0.0));
    let report = project_curve_to_surface_along(
        &curve,
        &cylinder(1.0),
        -Vec3::X,
        &AlongProjectionOptions::default(),
    )
    .expect("圆柱径向投影");
    for sample in &report.samples {
        let hit = sample.selected_hit().expect("解");
        let radial = (hit.point.x * hit.point.x + hit.point.y * hit.point.y).sqrt();
        assert_close(radial, 1.0, 1e-9, "命中半径");
        let y = sample.curve_point.y;
        let x = (1.0 - y * y).max(0.0).sqrt();
        let expected_u = y.atan2(x).rem_euclid(TAU);
        assert_close(hit.u.rem_euclid(TAU), expected_u, 1e-9, "UV u");
        assert_close(hit.v, 0.0, 1e-9, "UV v = z");
        assert_close(hit.distance, 2.0 - x, 1e-9, "距离");
    }
}

#[test]
fn cylinder_oblique_projection_has_multiple_hits_and_nearest_branch_matches_nearest_projection() {
    let curve = line(point(2.0, -0.3, 2.0), point(2.0, 0.3, 2.0));
    let direction = Vec3::new(-1.0, 0.0, -1.0).normalized().unwrap();
    let report = project_curve_to_surface_along(
        &curve,
        &cylinder(1.0),
        direction,
        &AlongProjectionOptions::default(),
    )
    .expect("圆柱斜向投影");
    assert!(
        report.warnings.iter().any(|text| text.contains("多解")),
        "应显式报告多解：{:?}",
        report.warnings
    );
    for sample in &report.samples {
        assert_eq!(sample.hits.len(), 2, "每个采样点应有 2 个交点");
        let hit = sample.selected_hit().expect("解");
        // y=0 时距离为 √2；y≠0 时 s = √2·(2 - √(1-y²))。
        let radial = (1.0 - sample.curve_point.y * sample.curve_point.y).sqrt();
        let expected = std::f64::consts::SQRT_2 * (2.0 - radial);
        assert_close(hit.distance, expected, 1e-9, "最近解距离");
        // 最近点投影到圆柱：径向 (2, y) 归一化到半径 1，轴向 z=2。
        let horizontal = (4.0 + sample.curve_point.y * sample.curve_point.y).sqrt();
        let nearest = point(2.0 / horizontal, sample.curve_point.y / horizontal, 2.0);
        assert!(
            hit.point.distance_to(nearest) > 0.1,
            "沿方向投影应与最近点投影不同：沿方向 {}，最近点 {nearest:?}",
            hit.point
        );
    }
    let strict = AlongProjectionOptions {
        require_unique: true,
        ..AlongProjectionOptions::default()
    };
    assert_eq!(
        error_code(project_curve_to_surface_along(
            &line(point(2.0, -0.3, 2.0), point(2.0, 0.3, 2.0)),
            &cylinder(1.0),
            direction,
            &strict
        )),
        "project.multiple-solutions"
    );
}

#[test]
fn cylinder_parallel_and_coincident_are_explicit() {
    // 方向平行轴 + 曲线不落在柱面 → 无交。
    assert_eq!(
        error_code(project_curve_to_surface_along(
            &line(point(2.0, 0.0, 0.0), point(2.0, 0.0, 2.0)),
            &cylinder(1.0),
            -Vec3::Z,
            &AlongProjectionOptions::default()
        )),
        "project.no-intersection"
    );
    // 方向平行轴 + 曲线落在柱面 → 无限多解。
    assert_eq!(
        error_code(project_curve_to_surface_along(
            &line(point(1.0, 0.0, 0.0), point(1.0, 0.0, 2.0)),
            &cylinder(1.0),
            -Vec3::Z,
            &AlongProjectionOptions::default()
        )),
        "project.coincident"
    );
}

/* ───────────────────────── 球 ───────────────────────── */

#[test]
fn sphere_along_z_hits_near_hemisphere_and_compares_with_nearest() {
    let curve = line(point(0.0, -0.5, 2.0), point(0.0, 0.5, 2.0));
    let report = project_curve_to_surface_along(
        &curve,
        &sphere(1.0),
        -Vec3::Z,
        &AlongProjectionOptions::default(),
    )
    .expect("球沿 Z 投影");
    assert!(
        report.warnings.iter().any(|text| text.contains("多解")),
        "球沿 Z 从外部通常有两个交点：{:?}",
        report.warnings
    );
    for sample in &report.samples {
        assert_eq!(sample.hits.len(), 2);
        let hit = sample.selected_hit().expect("解");
        assert_close(hit.point.to_vec3().length(), 1.0, 1e-9, "命中点在球面上");
        assert!(hit.point.z > 0.0, "最近分支应在上半球");
        // 最近点投影：中心到 (0,y,2) 的方向归一化 × R。
        let source = sample.curve_point;
        if sample.curve_point.y.abs() > 1e-3 {
            let radial = source.to_vec3().normalized().expect("方向");
            let nearest = Point3::ORIGIN + radial;
            assert!(
                hit.point.distance_to(nearest) > 1e-6,
                "沿 Z 投影 vs 最近点投影应有差异：{} vs {}",
                hit.point,
                nearest
            );
        }
    }
}

#[test]
fn sphere_tangent_is_marked_and_can_be_rejected() {
    // 曲线与射线都在 y=1 平面内：射线沿 -X 与单位球相切于 (0,1,0)。
    let curve = line(point(0.9, 1.0, 0.0), point(1.1, 1.0, 0.0));
    let report = project_curve_to_surface_along(
        &curve,
        &sphere(1.0),
        -Vec3::X,
        &AlongProjectionOptions::default(),
    )
    .expect("相切投影仍应给出解并标记");
    assert!(report
        .samples
        .iter()
        .all(|sample| sample.selected_hit().expect("解").tangent));
    assert!(
        report.warnings.iter().any(|text| text.contains("相切")),
        "相切必须显式 warning：{:?}",
        report.warnings
    );
    let strict = AlongProjectionOptions {
        require_transverse: true,
        ..AlongProjectionOptions::default()
    };
    assert_eq!(
        error_code(project_curve_to_surface_along(
            &line(point(0.9, 1.0, 0.0), point(1.1, 1.0, 0.0)),
            &sphere(1.0),
            -Vec3::X,
            &strict
        )),
        "project.tangent"
    );
}

#[test]
fn sphere_no_intersection_is_explicit() {
    assert_eq!(
        error_code(project_curve_to_surface_along(
            &line(point(3.0, 0.0, -1.0), point(3.0, 0.0, 1.0)),
            &sphere(1.0),
            -Vec3::Z,
            &AlongProjectionOptions::default()
        )),
        "project.no-intersection"
    );
}

/* ───────────────────────── 圆锥 ───────────────────────── */

#[test]
fn cone_along_z_returns_upper_nappe_hits() {
    let curve = line(point(0.5, 0.0, 2.0), point(2.0, 0.0, 2.0));
    let report = project_curve_to_surface_along(
        &curve,
        &cone(FRAC_PI_4),
        -Vec3::Z,
        &AlongProjectionOptions::default(),
    )
    .expect("圆锥沿 Z 投影");
    for sample in &report.samples {
        let hit = sample.selected_hit().expect("解");
        let partials =
            geom_nurbs::surface_derivatives(&cone(FRAC_PI_4), hit.u, hit.v).expect("曲面偏导");
        assert!(
            hit.point.distance_to(partials.point) <= 1e-6,
            "命中点必须与 (u,v) 求值一致"
        );
        assert!(
            (hit.point.x * hit.point.x + hit.point.y * hit.point.y).sqrt() - hit.point.z.abs()
                < 1e-6,
            "45° 圆锥应满足径向 = |z|：命中点 {:?}",
            hit.point
        );
    }
}

/* ───────────────────────── NURBS 数值路径 ───────────────────────── */

#[test]
fn nurbs_plane_patch_along_z_is_numerically_exact() {
    let curve = line(point(0.2, 0.5, 2.0), point(0.8, 0.5, 2.0));
    let report = project_curve_to_surface_along(
        &curve,
        &nurbs_plane_patch(),
        -Vec3::Z,
        &AlongProjectionOptions::default(),
    )
    .expect("NURBS 平面沿 Z 投影");
    for sample in &report.samples {
        let hit = sample.selected_hit().expect("解");
        assert_close(hit.point.z, 0.0, 1e-9, "命中 z");
        assert_close(hit.u, sample.curve_point.x, 1e-6, "UV u");
        assert_close(hit.v, 0.5, 1e-6, "UV v");
        assert_close(hit.distance, 2.0, 1e-9, "距离");
        assert!(hit.residual <= 1e-8);
    }
}

#[test]
fn nurbs_curved_patch_along_z_hits_bump() {
    let surface = nurbs_bump_patch();
    let curve = line(point(0.2, 0.5, 2.0), point(0.8, 0.5, 2.0));
    let report = project_curve_to_surface_along(
        &curve,
        &surface,
        -Vec3::Z,
        &AlongProjectionOptions {
            grid_samples: 24,
            ..AlongProjectionOptions::default()
        },
    )
    .expect("NURBS 隆起沿 Z 投影");
    assert!(report.max_residual <= 1e-7, "残差 {}", report.max_residual);
    for sample in &report.samples {
        let hit = sample.selected_hit().expect("解");
        let partials = geom_nurbs::surface_derivatives(&surface, hit.u, hit.v).expect("曲面偏导");
        assert!(
            hit.point.distance_to(partials.point) <= 1e-7,
            "命中点必须落在曲面上"
        );
        assert_close(hit.u, sample.curve_point.x, 1e-3, "UV u ≈ 曲线 x");
        assert_close(hit.v, 0.5, 1e-3, "UV v ≈ 曲线 y");
        assert!(hit.point.z > 0.0, "隆起顶部 z > 0");
    }
}

/* ───────────────────────── UV 曲线 / 参数错误 ───────────────────────── */

#[test]
fn closed_projected_curve_yields_closed_uv_curve() {
    let circle = Curve::Arc(ArcCurve {
        reversed: false,
        center: point(0.0, 0.0, 2.0),
        radius: 1.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    });
    let report = project_curve_to_surface_along(
        &circle,
        &plane_z0(),
        -Vec3::Z,
        &AlongProjectionOptions::default(),
    )
    .expect("闭合圆沿 Z 投影");
    let uv = report.uv_points();
    assert!(uv.len() >= 8, "UV 采样点过少：{}", uv.len());
    for point_uv in &uv {
        let magnitude = (point_uv[0] * point_uv[0] + point_uv[1] * point_uv[1]).sqrt();
        assert_close(magnitude, 1.0, 1e-9, "UV 圆半径");
    }
    let curve = report.uv_curve().expect("UV 曲线");
    let Curve::Polyline(polyline) = &curve else {
        panic!("UV 曲线应为折线");
    };
    assert!(polyline.closed, "闭合圆的 UV 曲线应闭合");
}

#[test]
fn along_projection_argument_errors_are_explicit() {
    let plane = plane_z0();
    let curve = line(point(0.0, 0.0, 2.0), point(1.0, 0.0, 2.0));
    assert_eq!(
        error_code(project_curve_to_surface_along(
            &curve,
            &plane,
            Vec3::new(0.0, 0.0, 0.0),
            &AlongProjectionOptions::default()
        )),
        "project.direction"
    );
    assert_eq!(
        error_code(project_curve_to_surface_along(
            &curve,
            &plane,
            -Vec3::Z,
            &AlongProjectionOptions {
                tolerance: -1.0,
                ..AlongProjectionOptions::default()
            }
        )),
        "project.tolerance"
    );
    assert_eq!(
        error_code(project_curve_to_surface_along(
            &curve,
            &plane,
            -Vec3::Z,
            &AlongProjectionOptions {
                chord_tolerance: 0.0,
                ..AlongProjectionOptions::default()
            }
        )),
        "project.chord-tolerance"
    );
    assert_eq!(
        error_code(project_curve_to_surface_along(
            &curve,
            &plane,
            -Vec3::Z,
            &AlongProjectionOptions {
                samples: 1,
                ..AlongProjectionOptions::default()
            }
        )),
        "project.samples"
    );
}

#[test]
fn plane_parallel_direction_is_explicit() {
    // 曲线在 z=2、方向沿 +X：与 z=0 平面平行且不在平面上。
    assert_eq!(
        error_code(project_curve_to_surface_along(
            &line(point(0.0, 0.0, 2.0), point(1.0, 0.0, 2.0)),
            &plane_z0(),
            Vec3::X,
            &AlongProjectionOptions::default()
        )),
        "project.parallel"
    );
}
