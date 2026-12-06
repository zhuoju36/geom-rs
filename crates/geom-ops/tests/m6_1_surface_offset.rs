//! M6.1 曲面 offset 测试：解析保型对拍（平面/圆柱/球/环/锥）、NURBS 采样拟合
//! 误差与报告、自交/退化/参数域错误路径、输出单面 Brep 的面积/包围盒。

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use geom_core::curve::{Curve, LineCurve};
use geom_core::surface::{
    ConeSurface, CylinderSurface, ExtrusionSurface, NurbsSurface, PlaneSurface, RevolutionSurface,
    SphereSurface, TorusSurface,
};
use geom_core::{Point3, Surface, Vec3};
use geom_nurbs::evaluate_surface;
use geom_ops::{
    face_area, naked_edges, offset_surface, offset_surface_default, offset_surface_report,
    offset_surface_with_options, OpsError, SurfaceOffsetOptions,
};

fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{label}: 实际 {actual}，期望 {expected}，差 {} 超过容差 {tolerance}",
        (actual - expected).abs()
    );
}

fn error_code(result: Result<geom_core::Brep, OpsError>) -> &'static str {
    match result {
        Ok(brep) => panic!("期望错误，实际成功：面数 {}", brep.faces.len()),
        Err(error) => error.code,
    }
}

fn report_error_code(result: Result<geom_ops::SurfaceOffsetReport, OpsError>) -> &'static str {
    match result {
        Ok(report) => panic!("期望错误，实际成功：{:?}", report.surface.kind()),
        Err(error) => error.code,
    }
}

fn bbox(surface: &Surface, domain: ([f64; 2], [f64; 2])) -> [Point3; 2] {
    let (u, v) = domain;
    let mut minimum = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut maximum = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for index_u in 0..=24 {
        let u_value = u[0] + (u[1] - u[0]) * index_u as f64 / 24.0;
        for index_v in 0..=24 {
            let v_value = v[0] + (v[1] - v[0]) * index_v as f64 / 24.0;
            let point = evaluate_surface(surface, u_value, v_value).expect("曲面求值");
            minimum = Point3::new(
                minimum.x.min(point.x),
                minimum.y.min(point.y),
                minimum.z.min(point.z),
            );
            maximum = Point3::new(
                maximum.x.max(point.x),
                maximum.y.max(point.y),
                maximum.z.max(point.z),
            );
        }
    }
    [minimum, maximum]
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

fn torus(major: f64, minor: f64) -> Surface {
    Surface::Torus(TorusSurface {
        center: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: major,
        minor_radius: minor,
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

fn plane(normal: Vec3, origin: Point3) -> Surface {
    Surface::Plane(PlaneSurface {
        origin,
        normal,
        x_axis: Vec3::X,
    })
}

/* ───────────────────────── 平面 ───────────────────────── */

#[test]
fn plane_offset_is_analytic_and_preserves_domain() {
    let surface = plane(Vec3::Z, Point3::ORIGIN);
    let domain = ([-1.0, 1.0], [-1.0, 1.0]);
    let options = SurfaceOffsetOptions {
        domain: Some(domain),
        ..SurfaceOffsetOptions::default()
    };
    let report = offset_surface_report(&surface, 2.0, &options).expect("平面 offset");
    assert!(!report.is_approximate);
    assert_eq!(report.max_error, 0.0);
    assert_eq!(report.surface.kind(), "plane");
    assert_eq!(report.domain, domain);
    let Surface::Plane(offset) = &report.surface else {
        panic!("平面 offset 必须保持 plane 类型");
    };
    assert_eq!(offset.origin, Point3::new(0.0, 0.0, 2.0));
    assert_eq!(offset.normal, Vec3::Z);
    // 单面 Brep：1 面、4 trim、开放。
    assert_eq!(report.brep.faces.len(), 1);
    assert_eq!(report.brep.trims.len(), 4);
    report.brep.validate().expect("输出 Brep 必须通过校验");
    assert!(!report.brep.flags.closed && !report.brep.flags.solid);
    // 面积 = 2×2。
    assert_close(
        face_area(&report.brep, 0, 1e-10).unwrap(),
        4.0,
        1e-9,
        "面积",
    );
    // 边界在 z=2。
    let [minimum, maximum] = bbox(&report.surface, domain);
    assert_close(minimum.z, 2.0, 1e-12, "最小 z");
    assert_close(maximum.z, 2.0, 1e-12, "最大 z");
}

#[test]
fn plane_offset_negative_distance_moves_along_negative_normal() {
    let surface = plane(Vec3::Z, Point3::new(0.0, 0.0, 5.0));
    let options = SurfaceOffsetOptions {
        domain: Some(([0.0, 2.0], [0.0, 3.0])),
        ..SurfaceOffsetOptions::default()
    };
    let report = offset_surface_report(&surface, -1.5, &options).expect("负距离 offset");
    let Surface::Plane(offset) = &report.surface else {
        panic!("平面 offset 必须保持 plane 类型");
    };
    assert_close(offset.origin.z, 3.5, 1e-12, "origin z");
    assert_close(
        face_area(&report.brep, 0, 1e-10).unwrap(),
        6.0,
        1e-9,
        "面积",
    );
}

/* ───────────────────────── 圆柱 ───────────────────────── */

#[test]
fn cylinder_offset_changes_radius_and_area() {
    let surface = cylinder(2.0);
    let domain = ([0.0, TAU], [0.0, 3.0]);
    let options = SurfaceOffsetOptions {
        domain: Some(domain),
        ..SurfaceOffsetOptions::default()
    };
    let report = offset_surface_report(&surface, 0.5, &options).expect("圆柱 offset");
    assert!(!report.is_approximate);
    let Surface::Cylinder(offset) = &report.surface else {
        panic!("圆柱 offset 必须保持 cylinder 类型");
    };
    assert_close(offset.radius, 2.5, 1e-12, "半径");
    assert_eq!(offset.origin, Point3::ORIGIN);
    assert_eq!(offset.axis, Vec3::Z);
    assert_close(
        face_area(&report.brep, 0, 1e-10).unwrap(),
        TAU * 2.5 * 3.0,
        1e-7,
        "圆柱侧面积",
    );
    let [minimum, maximum] = bbox(&report.surface, domain);
    assert_close(maximum.x, 2.5, 1e-9, "x 半径");
    assert_close(minimum.x, -2.5, 1e-9, "x 半径");
    assert_close(minimum.z, 0.0, 1e-12, "z 下界");
    assert_close(maximum.z, 3.0, 1e-12, "z 上界");
}

#[test]
fn cylinder_offset_inward_and_radius_error() {
    let surface = cylinder(2.0);
    let options = SurfaceOffsetOptions {
        domain: Some(([0.0, TAU], [0.0, 1.0])),
        ..SurfaceOffsetOptions::default()
    };
    let report = offset_surface_report(&surface, -1.0, &options).expect("内偏");
    let Surface::Cylinder(offset) = &report.surface else {
        panic!("圆柱");
    };
    assert_close(offset.radius, 1.0, 1e-12, "内偏半径");
    assert_eq!(
        error_code(offset_surface_default(&surface, -2.5)),
        "offset.radius",
        "半径不足必须显式报错"
    );
}

/* ───────────────────────── 球 ───────────────────────── */

#[test]
fn sphere_offset_is_analytic_full_area() {
    let surface = sphere(1.0);
    let domain = ([0.0, TAU], [-FRAC_PI_2, FRAC_PI_2]);
    let options = SurfaceOffsetOptions {
        domain: Some(domain),
        ..SurfaceOffsetOptions::default()
    };
    let report = offset_surface_report(&surface, 0.5, &options).expect("球 offset");
    assert!(!report.is_approximate);
    let Surface::Sphere(offset) = &report.surface else {
        panic!("球 offset 必须保持 sphere 类型");
    };
    assert_close(offset.radius, 1.5, 1e-12, "半径");
    assert_close(
        face_area(&report.brep, 0, 1e-9).unwrap(),
        4.0 * PI * 1.5 * 1.5,
        1e-5,
        "球面积",
    );
    let [minimum, maximum] = bbox(&report.surface, domain);
    assert_close(minimum.x, -1.5, 1e-9, "x 下界");
    assert_close(maximum.z, 1.5, 1e-9, "z 上界");
}

#[test]
fn sphere_offset_radius_insufficient_is_explicit() {
    assert_eq!(
        error_code(offset_surface_default(&sphere(1.0), -1.0)),
        "offset.radius"
    );
    assert_eq!(
        report_error_code(offset_surface_report(
            &sphere(1.0),
            -1.0,
            &SurfaceOffsetOptions::default()
        )),
        "offset.radius"
    );
}

/* ───────────────────────── 圆环 ───────────────────────── */

#[test]
fn torus_offset_changes_minor_radius() {
    let surface = torus(3.0, 1.0);
    let domain = ([0.0, TAU], [0.0, TAU]);
    let options = SurfaceOffsetOptions {
        domain: Some(domain),
        ..SurfaceOffsetOptions::default()
    };
    let report = offset_surface_report(&surface, 0.25, &options).expect("环 offset");
    let Surface::Torus(offset) = &report.surface else {
        panic!("环 offset 必须保持 torus 类型");
    };
    assert_close(offset.major_radius, 3.0, 1e-12, "主半径不变");
    assert_close(offset.minor_radius, 1.25, 1e-12, "管半径");
    assert_close(
        face_area(&report.brep, 0, 1e-9).unwrap(),
        4.0 * PI * PI * 3.0 * 1.25,
        1e-4,
        "环面积",
    );
    let [minimum, maximum] = bbox(&report.surface, domain);
    assert_close(maximum.z, 1.25, 1e-9, "z 上界");
    assert_close(maximum.x, 4.25, 1e-9, "x 上界");
    assert_close(minimum.x, -4.25, 1e-9, "x 下界");
}

#[test]
fn torus_offset_self_intersection_is_explicit() {
    // 管半径 2.5 + 1.0 >= 主半径 3.0 → spindle torus，显式拒绝。
    assert_eq!(
        error_code(offset_surface_default(&torus(3.0, 2.5), 1.0)),
        "offset.self-intersection"
    );
    assert_eq!(
        error_code(offset_surface_default(&torus(3.0, 1.0), -1.5)),
        "offset.radius"
    );
}

/* ───────────────────────── 圆锥 ───────────────────────── */

#[test]
fn cone_offset_keeps_half_angle_and_shifts_apex() {
    let surface = cone(std::f64::consts::FRAC_PI_4);
    let domain = ([0.0, TAU], [0.5, 2.0]);
    let options = SurfaceOffsetOptions {
        domain: Some(domain),
        ..SurfaceOffsetOptions::default()
    };
    let report = offset_surface_report(&surface, 1.0, &options).expect("锥 offset");
    let Surface::Cone(offset) = &report.surface else {
        panic!("锥 offset 必须保持 cone 类型");
    };
    assert_close(
        offset.half_angle,
        std::f64::consts::FRAC_PI_4,
        1e-12,
        "半顶角",
    );
    // 沿外法向（径向 + 斜向）偏移 d：顶点沿 -axis 平移 d/sin(α)。
    assert_close(offset.apex.x, 0.0, 1e-12, "apex x");
    assert_close(offset.apex.y, 0.0, 1e-12, "apex y");
    assert_close(
        offset.apex.z,
        -1.0 / (0.5 * std::f64::consts::SQRT_2),
        1e-12,
        "apex z",
    );
    // 单叶锥台侧面积：π tanα (v0+v1)(v1-v0)/cosα，α = π/4；v 先按 offset 平移。
    let half = std::f64::consts::FRAC_PI_4;
    let shift = 1.0 * half.cos() * half.cos() / half.sin();
    let expected = PI * 1.0 * ((0.5 + shift) + (2.0 + shift)) * (2.0 - 0.5) / half.cos();
    assert_close(
        face_area(&report.brep, 0, 1e-7).unwrap(),
        expected,
        1e-5,
        "锥面积",
    );
    // 几何对拍：输出曲面在 (u, v + shift) 处必须等于输入曲面点沿单位法向偏移 d。
    assert_close(report.domain.1[0], 0.5 + shift, 1e-12, "输出 v 下界平移");
    assert_close(report.domain.1[1], 2.0 + shift, 1e-12, "输出 v 上界平移");
    for (u, v) in [(0.3, 0.5), (1.2, 1.25), (2.0, 1.9)] {
        let partials = geom_nurbs::surface_derivatives(&surface, u, v).expect("输入偏导");
        let normal = partials.du.cross(partials.dv).normalized().expect("法向");
        let expected_point = partials.point + normal * 1.0;
        let actual = evaluate_surface(&report.surface, u, v + shift).expect("输出求值");
        assert!(
            actual.distance_to(expected_point) <= 1e-9,
            "锥面 offset 几何不符：参数 ({u}, {v}) 实际 {actual:?} 期望 {expected_point:?}"
        );
    }
}

#[test]
fn cone_inward_offset_past_apex_is_self_intersection() {
    let surface = cone(std::f64::consts::FRAC_PI_4);
    let options = SurfaceOffsetOptions {
        domain: Some(([0.0, TAU], [0.5, 2.0])),
        ..SurfaceOffsetOptions::default()
    };
    // 半角 45°、窗口最小 v=0.5：d=-1 时 v 平移 -0.707，最小 v 变负 → 越过顶点。
    assert_eq!(
        report_error_code(offset_surface_report(&surface, -1.0, &options)),
        "offset.self-intersection"
    );
    // d=-0.3 不越过顶点，仍应成功。
    let report = offset_surface_report(&surface, -0.3, &options).expect("小幅内偏");
    assert!(!report.is_approximate);
    let half = std::f64::consts::FRAC_PI_4;
    let shift = -0.3 * half.cos() * half.cos() / half.sin();
    assert_close(report.domain.1[0], 0.5 + shift, 1e-12, "内偏 v 下界");
}

#[test]
fn cone_offset_rejects_negative_nappe_domain() {
    let surface = cone(std::f64::consts::FRAC_PI_4);
    let options = SurfaceOffsetOptions {
        domain: Some(([0.0, TAU], [-0.5, 0.5])),
        ..SurfaceOffsetOptions::default()
    };
    assert_eq!(
        report_error_code(offset_surface_report(&surface, 1.0, &options)),
        "offset.cone-nappe"
    );
}

/* ───────────────────────── 参数/距离错误 ───────────────────────── */

#[test]
fn surface_offset_argument_errors_are_explicit() {
    let options = SurfaceOffsetOptions::default();
    assert_eq!(
        report_error_code(offset_surface_report(
            &plane(Vec3::Z, Point3::ORIGIN),
            0.0,
            &options
        )),
        "offset.distance"
    );
    assert_eq!(
        report_error_code(offset_surface_report(
            &plane(Vec3::Z, Point3::ORIGIN),
            f64::NAN,
            &options
        )),
        "offset.distance"
    );
    let bad_tolerance = SurfaceOffsetOptions {
        tolerance: 0.0,
        ..SurfaceOffsetOptions::default()
    };
    assert_eq!(
        report_error_code(offset_surface_report(
            &plane(Vec3::Z, Point3::ORIGIN),
            1.0,
            &bad_tolerance
        )),
        "offset.tolerance"
    );
    let bad_samples = SurfaceOffsetOptions {
        samples_u: 2,
        ..SurfaceOffsetOptions::default()
    };
    assert_eq!(
        report_error_code(offset_surface_report(
            &plane(Vec3::Z, Point3::ORIGIN),
            1.0,
            &bad_samples
        )),
        "offset.samples"
    );
    let bad_domain = SurfaceOffsetOptions {
        domain: Some(([1.0, 0.0], [0.0, 1.0])),
        ..SurfaceOffsetOptions::default()
    };
    assert_eq!(
        report_error_code(offset_surface_report(
            &plane(Vec3::Z, Point3::ORIGIN),
            1.0,
            &bad_domain
        )),
        "offset.domain"
    );
}

/* ───────────────────────── NURBS / 一般曲面拟合 ───────────────────────── */

fn bilinear_plane_nurbs() -> Surface {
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

#[test]
fn nurbs_plane_offset_fits_with_tiny_error() {
    let surface = bilinear_plane_nurbs();
    let domain = ([0.0, 1.0], [0.0, 1.0]);
    let options = SurfaceOffsetOptions {
        domain: Some(domain),
        ..SurfaceOffsetOptions::default()
    };
    let report = offset_surface_report(&surface, 1.0, &options).expect("NURBS 平面 offset");
    assert!(report.is_approximate, "NURBS offset 必须标记为近似");
    assert!(report.warnings.iter().any(|text| text.contains("近似")));
    assert!(
        report.max_error < 1e-9,
        "平面 NURBS 拟合应当精确，实际 max_error = {}",
        report.max_error
    );
    assert_eq!(report.surface.kind(), "nurbs");
    assert_close(
        face_area(&report.brep, 0, 1e-9).unwrap(),
        1.0,
        1e-6,
        "拟合平面面积",
    );
    for (u, v) in [(0.0, 0.0), (0.3, 0.7), (1.0, 1.0)] {
        let point = evaluate_surface(&report.surface, u, v).expect("拟合曲面求值");
        assert_close(point.z, 1.0, 1e-9, "偏移平面的 z");
    }
}

fn curved_nurbs_patch() -> Surface {
    // 4×4 双三次控制网：z = 0.5·sin(πx)·sin(πy) 类型的隆起（近似采样控制点）。
    let mut control_points = Vec::new();
    for index_u in 0..4 {
        let mut row = Vec::new();
        for index_v in 0..4 {
            let u = index_u as f64 / 3.0;
            let v = index_v as f64 / 3.0;
            let z = 0.5 * (PI * u).sin() * (PI * v).sin();
            row.push(Point3::new(u, v, z));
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

#[test]
fn nurbs_curved_offset_reports_error_and_matches_normal_offsets() {
    let surface = curved_nurbs_patch();
    let domain = ([0.0, 1.0], [0.0, 1.0]);
    let distance = 0.05;
    let options = SurfaceOffsetOptions {
        domain: Some(domain),
        samples_u: 13,
        samples_v: 13,
        ..SurfaceOffsetOptions::default()
    };
    let report = offset_surface_report(&surface, distance, &options).expect("NURBS 曲面 offset");
    assert!(report.is_approximate);
    assert!(
        report.max_error < 5e-4,
        "拟合误差过大：{}",
        report.max_error
    );
    report.brep.validate().expect("输出 Brep 校验");
    assert_eq!(report.brep.faces.len(), 1);
    assert_eq!(
        naked_edges(&report.brep).len(),
        4,
        "单面开放 Brep 有 4 条裸边"
    );

    // 独立口径：拟合曲面点 vs 原曲面点 + 单位法向 × distance。
    let mut worst = 0.0_f64;
    for index_u in 0..=11 {
        let u = index_u as f64 / 11.0;
        for index_v in 0..=11 {
            let v = index_v as f64 / 11.0;
            let partials = geom_nurbs::surface_derivatives(&surface, u, v).expect("原曲面偏导");
            let normal = partials.du.cross(partials.dv).normalized().expect("法向");
            let expected = partials.point + normal * distance;
            let actual = evaluate_surface(&report.surface, u, v).expect("拟合曲面求值");
            worst = worst.max(actual.distance_to(expected));
        }
    }
    assert!(
        worst <= report.max_error + 1e-9,
        "独立检查偏差 {worst} 不应超过报告误差 {}",
        report.max_error
    );
}

#[test]
fn revolution_offset_uses_numeric_fit_and_detects_fold() {
    // 直线母线绕 z 轴整周 = 圆柱面（解析类型是 Revolution），走数值拟合路径。
    let surface = Surface::Revolution(RevolutionSurface {
        curve: Curve::Line(LineCurve {
            reversed: false,
            start: Point3::new(1.0, 0.0, 0.0),
            end: Point3::new(1.0, 0.0, 2.0),
        }),
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: None,
        v_domain: None,
    });
    let domain = ([0.0, TAU], [0.0, 1.0]);
    let options = SurfaceOffsetOptions {
        domain: Some(domain),
        samples_u: 17,
        samples_v: 9,
        ..SurfaceOffsetOptions::default()
    };
    let report = offset_surface_report(&surface, 0.5, &options).expect("旋转面 offset");
    assert!(report.is_approximate);
    // 圆柱半径 1 → 1.5；拟合点应在半径 1.5 附近。
    let point = evaluate_surface(&report.surface, 0.0, 0.5).expect("拟合曲面");
    assert_close(point.x, 1.5, 1e-3, "拟合半径");
    // 向内超过曲率半径（1）→ 必须检测到折叠，而不是输出自交面。
    assert_eq!(
        report_error_code(offset_surface_report(&surface, -1.2, &options)),
        "offset.self-intersection"
    );
}

#[test]
fn extrusion_offset_requires_finite_domain() {
    let surface = Surface::Extrusion(ExtrusionSurface {
        profile: Curve::Line(LineCurve {
            reversed: false,
            start: Point3::new(0.0, 0.0, 1.0),
            end: Point3::new(0.0, 1.0, 1.0),
        }),
        vector: Vec3::Z,
        u_domain: None,
        v_domain: None,
    });
    assert_eq!(
        report_error_code(offset_surface_report(
            &surface,
            0.5,
            &SurfaceOffsetOptions::default()
        )),
        "offset.domain"
    );
}

#[test]
fn surface_offset_with_options_matches_report_brep() {
    // 规范签名：offset_surface(surface, distance, options) 返回 Brep。
    let signature_brep = offset_surface(
        &plane(Vec3::Z, Point3::ORIGIN),
        1.0,
        &SurfaceOffsetOptions {
            domain: Some(([0.0, 1.0], [0.0, 1.0])),
            ..SurfaceOffsetOptions::default()
        },
    )
    .expect("三参数 offset_surface");
    assert_eq!(signature_brep.faces.len(), 1);
    let surface = sphere(2.0);
    let options = SurfaceOffsetOptions {
        domain: Some(([0.0, TAU], [-FRAC_PI_2, FRAC_PI_2])),
        ..SurfaceOffsetOptions::default()
    };
    let brep = offset_surface_with_options(&surface, 0.25, &options).expect("球 offset");
    let report = offset_surface_report(&surface, 0.25, &options).expect("球 offset 报告");
    assert_eq!(brep, report.brep);
    // 无显式 domain 时也给出带 warning 的默认窗口（平面）。
    let default_report = offset_surface_report(
        &plane(Vec3::Z, Point3::ORIGIN),
        1.0,
        &SurfaceOffsetOptions::default(),
    )
    .expect("默认平面窗口");
    assert!(default_report
        .warnings
        .iter()
        .any(|text| text.contains("默认")));
    assert_eq!(default_report.domain, ([-1.0, 1.0], [-1.0, 1.0]));
}
