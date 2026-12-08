//! M5.4 pipe_curve 测试：解析体积/面积、渐变、闭合环面、错误路径。

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use geom_core::curve::{ArcCurve, Curve, LineCurve, PolylineCurve};
use geom_core::{Brep, Point3, Vec3};
use geom_ops::{
    edge_trim_counts, naked_edges, pipe_curve, solid_area, solid_volume, ClosedMode, OpsResult,
    PipeOptions,
};

/* ───────────────────────── 辅助构造 ───────────────────────── */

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

fn polyline(points: Vec<Point3>, closed: bool) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points,
        closed,
    })
}

fn arc(
    center: Point3,
    radius: f64,
    normal: Vec3,
    x_axis: Vec3,
    start_angle: f64,
    end_angle: f64,
) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center,
        radius,
        normal,
        x_axis,
        start_angle,
        end_angle,
    })
}

fn ellipse(center: Point3, major: f64, minor: f64, start: f64, end: f64) -> Curve {
    Curve::Ellipse(geom_core::EllipseCurve {
        reversed: false,
        center,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: major,
        minor_radius: minor,
        start_angle: start,
        end_angle: end,
    })
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{label}: 实际 {actual}，期望 {expected}，差 {} 超过容差 {tolerance}",
        (actual - expected).abs()
    );
}

fn assert_close_relative(actual: f64, expected: f64, relative: f64, label: &str) {
    let tolerance = expected.abs().max(1e-12) * relative;
    assert_close(actual, expected, tolerance, label);
}

fn assert_watertight(brep: &Brep) {
    brep.validate().expect("Brep::validate 必须通过");
    let naked = naked_edges(brep);
    assert!(naked.is_empty(), "存在裸边：{naked:?}");
    assert!(edge_trim_counts(brep).iter().all(|count| *count == 2));
    assert!(!brep.shells.is_empty(), "实体必须有 shell");
    assert!(brep.shells.iter().all(|shell| shell.closed));
    assert!(brep.flags.closed && brep.flags.solid);
}

fn assert_open_surface(brep: &Brep) {
    brep.validate().expect("Brep::validate 必须通过");
    assert!(!brep.flags.closed && !brep.flags.solid);
    assert!(!naked_edges(brep).is_empty(), "开放曲面应有裸边");
}

fn error_code(result: OpsResult<Brep>) -> &'static str {
    match result {
        Ok(brep) => panic!("期望错误，实际成功：faces={}", brep.faces.len()),
        Err(error) => error.code,
    }
}

/// Simpson 数值弧长（椭圆参数 `P(t) = (a cos t, b sin t)`）。
fn ellipse_arc_length(major: f64, minor: f64, start: f64, end: f64) -> f64 {
    let steps = 20_000;
    let step = (end - start) / steps as f64;
    let speed = |t: f64| (major * major * t.sin().powi(2) + minor * minor * t.cos().powi(2)).sqrt();
    let mut total = speed(start) + speed(end);
    for index in 1..steps {
        let weight = if index % 2 == 0 { 2.0 } else { 4.0 };
        total += weight * speed(start + step * index as f64);
    }
    total * step / 3.0
}

/* ───────────────────────── 直线管道 ───────────────────────── */

#[test]
fn pipe_line_is_exact_cylinder() {
    let rail = line(point(0.0, 0.0, 0.0), point(0.0, 0.0, 3.0));
    let brep = pipe_curve(&rail, 2.0, &PipeOptions::default()).expect("圆柱管道");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, PI * 4.0 * 3.0, 1e-9, "圆柱体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, TAU * 2.0 * 3.0 + TAU * 4.0, 1e-9, "圆柱面积");
}

#[test]
fn pipe_line_without_caps_is_open_sheet() {
    let rail = line(point(0.0, 0.0, 0.0), point(0.0, 0.0, 3.0));
    let options = PipeOptions {
        caps: false,
        ..PipeOptions::default()
    };
    let brep = pipe_curve(&rail, 2.0, &options).expect("开放圆管");
    assert_open_surface(&brep);
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, TAU * 2.0 * 3.0, 1e-9, "圆管侧面积");
}

#[test]
fn pipe_collinear_polyline_equals_cylinder() {
    let rail = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(0.0, 0.0, 1.0),
            point(0.0, 0.0, 3.0),
        ],
        false,
    );
    let brep = pipe_curve(&rail, 1.0, &PipeOptions::default()).expect("共线折线圆柱");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, PI * 3.0, 1e-9, "折线管道体积");
}

/* ───────────────────────── 圆弧 / 环面 ───────────────────────── */

#[test]
fn pipe_open_arc_with_caps_is_torus_segment() {
    let radius = 5.0;
    let rail = arc(Point3::ORIGIN, radius, Vec3::Z, Vec3::X, 0.0, FRAC_PI_2);
    let brep = pipe_curve(&rail, 1.0, &PipeOptions::default()).expect("圆弧管道");
    assert_watertight(&brep);
    let length = radius * FRAC_PI_2;
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, PI * length, 1e-9, "环面扇段体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, TAU * length + TAU, 1e-9, "环面扇段面积");
}

#[test]
fn pipe_full_circle_is_exact_torus() {
    let radius = 3.0;
    let rail = arc(Point3::ORIGIN, radius, Vec3::Z, Vec3::X, 0.0, TAU);
    let brep = pipe_curve(&rail, 1.0, &PipeOptions::default()).expect("闭合圆轨道环面");
    assert_watertight(&brep);
    // 整周环面只有 1 张面（侧面 + 两个退化边界盘合在 RevolutionSurface 中）。
    assert_eq!(brep.faces.len(), 1);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 2.0 * PI * PI * radius, 1e-9, "环面体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, 4.0 * PI * PI * radius, 1e-9, "环面面积");
}

#[test]
fn pipe_full_circle_caps_flag_is_ignored() {
    let rail = arc(Point3::ORIGIN, 3.0, Vec3::Z, Vec3::X, 0.0, TAU);
    let options = PipeOptions {
        caps: false,
        ..PipeOptions::default()
    };
    let brep = pipe_curve(&rail, 1.0, &options).expect("闭合轨道 caps=false");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 2.0 * PI * PI * 3.0, 1e-9, "闭合轨道体积");
}

/* ───────────────────────── 半径渐变 ───────────────────────── */

#[test]
fn pipe_radius_gradient_is_exact_frustum() {
    let length = 4.0;
    let rail = line(Point3::ORIGIN, point(0.0, 0.0, length));
    let options = PipeOptions {
        radius_end: Some(2.0),
        ..PipeOptions::default()
    };
    let brep = pipe_curve(&rail, 1.0, &options).expect("渐变圆台管");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    let expected = PI * length / 3.0 * (1.0 + 2.0 + 4.0);
    assert_close(volume, expected, 1e-9, "圆台体积");
    let slant = (length * length + 1.0).sqrt();
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(
        area,
        PI * (1.0 + 2.0) * slant + PI * 1.0 + PI * 4.0,
        1e-9,
        "圆台面积",
    );
}

#[test]
fn pipe_radius_gradient_without_caps_matches_lateral_area() {
    let length = 4.0;
    let rail = line(Point3::ORIGIN, point(0.0, 0.0, length));
    let options = PipeOptions {
        caps: false,
        radius_end: Some(2.0),
        ..PipeOptions::default()
    };
    let brep = pipe_curve(&rail, 1.0, &options).expect("渐变圆台侧面");
    assert_open_surface(&brep);
    let slant = (length * length + 1.0).sqrt();
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, PI * 3.0 * slant, 1e-9, "圆台侧面积");
}

/* ───────────────────────── 一般曲线（采样路径） ───────────────────────── */

#[test]
fn pipe_ellipse_open_matches_pappus_volume_and_area() {
    let rail = ellipse(Point3::ORIGIN, 3.0, 1.0, 0.0, TAU);
    // 椭圆是闭合曲线：用 ClosedMode::Closed 明确闭合（这是闭合管，无端盖）。
    let options = PipeOptions {
        closed: ClosedMode::Closed,
        ..PipeOptions::default()
    };
    let brep = pipe_curve(&rail, 0.25, &options).expect("闭合椭圆管道");
    assert_watertight(&brep);
    let length = ellipse_arc_length(3.0, 1.0, 0.0, TAU);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    // 管道体积 = 截面积 × 中心线长度（Pappus/散度定理，无自交时）。
    assert_close_relative(volume, PI * 0.25 * 0.25 * length, 2e-3, "椭圆环体积");
    let area = solid_area(&brep, 5e-3).expect("面积");
    assert_close_relative(area, TAU * 0.25 * length, 2e-3, "椭圆环侧面积");
}

#[test]
fn pipe_ellipse_open_arc_with_caps_has_expected_volume() {
    let rail = ellipse(Point3::ORIGIN, 3.0, 1.0, 0.0, FRAC_PI_2);
    let brep = pipe_curve(&rail, 0.2, &PipeOptions::default()).expect("椭圆弧管道");
    assert_watertight(&brep);
    let length = ellipse_arc_length(3.0, 1.0, 0.0, FRAC_PI_2);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close_relative(volume, PI * 0.04 * length, 2e-3, "椭圆弧管道体积");
    let area = solid_area(&brep, 5e-3).expect("面积");
    assert_close_relative(
        area,
        TAU * 0.2 * length + TAU * 0.04,
        3e-3,
        "椭圆弧管道面积",
    );
}

#[test]
fn pipe_higher_density_changes_generic_volume_slightly() {
    let rail = ellipse(Point3::ORIGIN, 3.0, 1.0, 0.0, FRAC_PI_2);
    let coarse = pipe_curve(
        &rail,
        0.2,
        &PipeOptions {
            tolerance: 1e-3,
            ..PipeOptions::default()
        },
    )
    .expect("粗采样");
    let fine = pipe_curve(
        &rail,
        0.2,
        &PipeOptions {
            tolerance: 1e-6,
            ..PipeOptions::default()
        },
    )
    .expect("细采样");
    let coarse_volume = solid_volume(&coarse, 1e-9).expect("粗体积");
    let fine_volume = solid_volume(&fine, 1e-9).expect("细体积");
    assert!(
        (coarse_volume - fine_volume).abs() <= fine_volume.abs() * 5e-3,
        "粗/细采样体积差过大：{coarse_volume} vs {fine_volume}"
    );
}

#[test]
fn pipe_open_arc_without_caps_is_lateral_sheet() {
    let radius = 5.0;
    let rail = arc(Point3::ORIGIN, radius, Vec3::Z, Vec3::X, 0.0, FRAC_PI_2);
    let options = PipeOptions {
        caps: false,
        ..PipeOptions::default()
    };
    let brep = pipe_curve(&rail, 1.0, &options).expect("圆弧管道侧面");
    assert_open_surface(&brep);
    let area = solid_area(&brep, 1e-9).expect("侧面积");
    assert_close(area, TAU * 1.0 * radius * FRAC_PI_2, 1e-9, "圆弧管道侧面积");
}

#[test]
fn pipe_nurbs_circle_rail_is_detected_as_exact_torus() {
    // 把整圆转成 NURBS 再喂给 pipe_curve：数值圆检测应命中并走精确环面路径。
    let circle = arc(Point3::ORIGIN, 3.0, Vec3::Z, Vec3::X, 0.0, TAU);
    let nurbs = geom_nurbs::to_nurbs(&circle).expect("整圆转 NURBS");
    let rail = Curve::Nurbs(nurbs);
    let brep = pipe_curve(&rail, 1.0, &PipeOptions::default()).expect("NURBS 整圆环面");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 2.0 * PI * PI * 3.0, 1e-9, "NURBS 整圆环面体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, 4.0 * PI * PI * 3.0, 1e-9, "NURBS 整圆环面面积");
}

#[test]
fn pipe_curved_gradient_matches_high_density() {
    let rail = arc(Point3::ORIGIN, 5.0, Vec3::Z, Vec3::X, 0.0, FRAC_PI_2);
    let coarse = pipe_curve(
        &rail,
        0.3,
        &PipeOptions {
            radius_end: Some(0.8),
            tolerance: 1e-3,
            ..PipeOptions::default()
        },
    )
    .expect("粗采样渐变弯管");
    let fine = pipe_curve(
        &rail,
        0.3,
        &PipeOptions {
            radius_end: Some(0.8),
            tolerance: 1e-6,
            ..PipeOptions::default()
        },
    )
    .expect("细采样渐变弯管");
    assert_watertight(&coarse);
    assert_watertight(&fine);
    let coarse_volume = solid_volume(&coarse, 1e-9).expect("粗体积");
    let fine_volume = solid_volume(&fine, 1e-9).expect("细体积");
    assert!(
        (coarse_volume - fine_volume).abs() <= fine_volume.abs() * 5e-3,
        "粗/细采样渐变体积差过大：{coarse_volume} vs {fine_volume}"
    );
}

#[test]
fn pipe_gradient_arc_crossing_curvature_center_errors() {
    let rail = arc(Point3::ORIGIN, 1.0, Vec3::Z, Vec3::X, 0.0, FRAC_PI_2);
    let options = PipeOptions {
        radius_end: Some(2.0),
        ..PipeOptions::default()
    };
    assert_eq!(
        error_code(pipe_curve(&rail, 0.3, &options)),
        "pipe.self-intersection"
    );
}

/* ───────────────────────── 错误路径 ───────────────────────── */

#[test]
fn pipe_rejects_invalid_radius_and_tolerance() {
    let rail = line(Point3::ORIGIN, point(0.0, 0.0, 1.0));
    assert_eq!(
        error_code(pipe_curve(&rail, 0.0, &PipeOptions::default())),
        "pipe.radius"
    );
    assert_eq!(
        error_code(pipe_curve(&rail, -1.0, &PipeOptions::default())),
        "pipe.radius"
    );
    assert_eq!(
        error_code(pipe_curve(&rail, f64::NAN, &PipeOptions::default())),
        "pipe.radius"
    );
    assert_eq!(
        error_code(pipe_curve(
            &rail,
            1.0,
            &PipeOptions {
                radius_end: Some(0.0),
                ..PipeOptions::default()
            }
        )),
        "pipe.radius-end"
    );
    assert_eq!(
        error_code(pipe_curve(
            &rail,
            1.0,
            &PipeOptions {
                tolerance: 0.0,
                ..PipeOptions::default()
            }
        )),
        "pipe.tolerance"
    );
}

#[test]
fn pipe_rejects_degenerate_rail() {
    let zero_line = line(point(1.0, 2.0, 3.0), point(1.0, 2.0, 3.0));
    assert_eq!(
        error_code(pipe_curve(&zero_line, 1.0, &PipeOptions::default())),
        "pipe.rail-degenerate"
    );
    let zero_polyline = polyline(
        vec![
            point(1.0, 2.0, 3.0),
            point(1.0, 2.0, 3.0),
            point(1.0, 2.0, 3.0),
        ],
        false,
    );
    assert_eq!(
        error_code(pipe_curve(&zero_polyline, 1.0, &PipeOptions::default())),
        "pipe.rail-degenerate"
    );
}

#[test]
fn pipe_rejects_sharp_bend_that_crosses_curvature_center() {
    let rail = arc(Point3::ORIGIN, 1.0, Vec3::Z, Vec3::X, 0.0, FRAC_PI_2);
    assert_eq!(
        error_code(pipe_curve(&rail, 2.0, &PipeOptions::default())),
        "pipe.self-intersection"
    );
    // 临界：弯曲半径 == 管半径。
    assert_eq!(
        error_code(pipe_curve(&rail, 1.0, &PipeOptions::default())),
        "pipe.self-intersection"
    );
}

#[test]
fn pipe_rejects_polyline_corner_as_sharp() {
    let rail = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(0.0, 0.0, 2.0),
            point(2.0, 0.0, 2.0),
        ],
        false,
    );
    assert_eq!(
        error_code(pipe_curve(&rail, 0.5, &PipeOptions::default())),
        "pipe.sharp-corner"
    );
}

#[test]
fn pipe_closed_mode_errors_are_explicit() {
    let full_circle = arc(Point3::ORIGIN, 3.0, Vec3::Z, Vec3::X, 0.0, TAU);
    let open_mode = PipeOptions {
        closed: ClosedMode::Open,
        ..PipeOptions::default()
    };
    assert_eq!(
        error_code(pipe_curve(&full_circle, 1.0, &open_mode)),
        "pipe.closed-rail"
    );
    let open_line = line(Point3::ORIGIN, point(0.0, 0.0, 2.0));
    let closed_mode = PipeOptions {
        closed: ClosedMode::Closed,
        ..PipeOptions::default()
    };
    assert_eq!(
        error_code(pipe_curve(&open_line, 1.0, &closed_mode)),
        "pipe.open-rail"
    );
}

#[test]
fn pipe_closed_gradient_requires_matching_seam_radius() {
    let rail = arc(Point3::ORIGIN, 3.0, Vec3::Z, Vec3::X, 0.0, TAU);
    let options = PipeOptions {
        radius_end: Some(2.0),
        ..PipeOptions::default()
    };
    assert_eq!(
        error_code(pipe_curve(&rail, 1.0, &options)),
        "pipe.seam-radius"
    );
}

#[test]
fn pipe_rejects_up_parallel_to_tangent() {
    let rail = line(Point3::ORIGIN, point(0.0, 0.0, 2.0));
    let options = PipeOptions {
        up: Some(Vec3::Z),
        ..PipeOptions::default()
    };
    assert_eq!(error_code(pipe_curve(&rail, 1.0, &options)), "pipe.up");
}

#[test]
fn pipe_up_option_is_accepted_for_sampled_curve() {
    let rail = ellipse(Point3::ORIGIN, 2.0, 1.0, 0.0, FRAC_PI_2);
    let options = PipeOptions {
        up: Some(Vec3::Z),
        ..PipeOptions::default()
    };
    let radius = 0.2;
    let brep = pipe_curve(&rail, radius, &options).expect("up 模式椭圆管道");
    assert_watertight(&brep);
    let length = geom_nurbs::arc_length(&geom_nurbs::to_nurbs(&rail).unwrap(), 1e-12).unwrap();
    let expected_volume = PI * radius * radius * length;
    let expected_area = TAU * radius * length + 2.0 * PI * radius * radius;
    let volume = solid_volume(&brep, 1e-9).unwrap();
    let area = solid_area(&brep, 1e-9).unwrap();
    assert!(
        (volume - expected_volume).abs() <= expected_volume * 1e-3,
        "椭圆轨道管道体积 {volume} vs Pappus {expected_volume}"
    );
    assert!(
        (area - expected_area).abs() <= expected_area * 1e-3,
        "椭圆轨道管道面积 {area} vs Pappus {expected_area}"
    );
}
