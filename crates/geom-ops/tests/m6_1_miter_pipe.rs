//! M6.1 miter 折线管道测试：直角/斜角/多弯头体积与面积对拍、水密、开放面、
//! 以及闭合/渐变/过短/反向等显式错误路径。

use std::f64::consts::{PI, TAU};

use geom_core::curve::{ArcCurve, Curve, LineCurve, PolylineCurve};
use geom_core::{Brep, Point3, Vec3};
use geom_ops::{
    edge_trim_counts, naked_edges, pipe_curve, pipe_curve_mitered, solid_area, solid_volume,
    ClosedMode, OpsError, PipeOptions,
};

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn polyline(points: Vec<Point3>, closed: bool) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points,
        closed,
    })
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{label}: 实际 {actual}，期望 {expected}，差 {} 超过容差 {tolerance}",
        (actual - expected).abs()
    );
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

fn error_code(result: Result<Brep, OpsError>) -> &'static str {
    match result {
        Ok(brep) => panic!("期望错误，实际成功：面数 {}", brep.faces.len()),
        Err(error) => error.code,
    }
}

fn miter_options() -> PipeOptions {
    PipeOptions::default()
}

/* ───────────────────────── 直角弯头 ───────────────────────── */

#[test]
fn miter_right_angle_matches_analytic_volume_and_area() {
    let radius = 0.5;
    let rail = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
        ],
        false,
    );
    let pipe = pipe_curve_mitered(&rail, radius, &miter_options()).expect("直角 miter 管道");
    assert_watertight(&pipe);
    assert_eq!(pipe.faces.len(), 4, "2 段侧片 + 2 个端盖");
    // 斜接平面过折点：每段体积仍是 πr²·L，总长 4。
    let expected_volume = PI * radius * radius * 4.0;
    assert_close(
        solid_volume(&pipe, 1e-9).expect("体积"),
        expected_volume,
        1e-6,
        "直角弯头体积",
    );
    let expected_area = TAU * radius * 4.0 + 2.0 * PI * radius * radius;
    assert_close(
        solid_area(&pipe, 1e-9).expect("面积"),
        expected_area,
        1e-5,
        "直角弯头面积",
    );
}

#[test]
fn miter_oblique_bend_matches_analytic() {
    let radius = 0.4;
    let turn = PI / 3.0; // 60° 折角
    let rail = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0 + 2.0 * turn.cos(), 2.0 * turn.sin(), 0.0),
        ],
        false,
    );
    let pipe = pipe_curve_mitered(&rail, radius, &miter_options()).expect("斜角 miter");
    assert_watertight(&pipe);
    assert_close(
        solid_volume(&pipe, 1e-9).unwrap(),
        PI * radius * radius * 4.0,
        1e-6,
        "斜角弯头体积",
    );
    assert_close(
        solid_area(&pipe, 1e-9).unwrap(),
        TAU * radius * 4.0 + 2.0 * PI * radius * radius,
        1e-5,
        "斜角弯头面积",
    );
}

#[test]
fn miter_multi_bend_is_watertight_and_analytic() {
    let radius = 0.3;
    let rail = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
            point(4.0, 2.0, 0.0),
        ],
        false,
    );
    let pipe = pipe_curve_mitered(&rail, radius, &miter_options()).expect("双弯 miter");
    assert_watertight(&pipe);
    assert_eq!(pipe.faces.len(), 5, "3 段侧片 + 2 个端盖");
    assert_close(
        solid_volume(&pipe, 1e-9).unwrap(),
        PI * radius * radius * 6.0,
        1e-6,
        "双弯体积",
    );
    assert_close(
        solid_area(&pipe, 1e-9).unwrap(),
        TAU * radius * 6.0 + 2.0 * PI * radius * radius,
        1e-5,
        "双弯面积",
    );
}

/* ───────────────────────── 默认路径 / 开放面 ───────────────────────── */

#[test]
fn default_pipe_curve_keeps_sharp_corner_error() {
    let rail = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
        ],
        false,
    );
    assert_eq!(
        error_code(pipe_curve(&rail, 0.5, &miter_options())),
        "pipe.sharp-corner",
        "无 miter 时必须保持显式拒绝"
    );
}

#[test]
fn mitered_open_sheet_has_no_caps_and_correct_lateral_area() {
    let radius = 0.5;
    let rail = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
        ],
        false,
    );
    let options = PipeOptions {
        caps: false,
        ..PipeOptions::default()
    };
    let pipe = pipe_curve_mitered(&rail, radius, &options).expect("开放 miter 面");
    pipe.validate().expect("开放面校验");
    assert_eq!(pipe.faces.len(), 2, "只有 2 段侧片");
    assert_eq!(naked_edges(&pipe).len(), 2, "两个开放端圆");
    assert!(!pipe.flags.closed);
    assert_close(
        solid_area(&pipe, 1e-9).unwrap(),
        TAU * radius * 4.0,
        1e-5,
        "侧面积",
    );
}

#[test]
fn mitered_collinear_polyline_matches_plain_cylinder() {
    let rail = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(4.0, 0.0, 0.0),
        ],
        false,
    );
    let mitered = pipe_curve_mitered(&rail, 0.5, &miter_options()).expect("共线 miter 委托");
    let plain = pipe_curve(&rail, 0.5, &miter_options()).expect("普通圆柱");
    assert_watertight(&mitered);
    assert_watertight(&plain);
    assert_close(
        solid_volume(&mitered, 1e-9).unwrap(),
        solid_volume(&plain, 1e-9).unwrap(),
        1e-9,
        "共线委托体积",
    );
}

/* ───────────────────────── 错误路径 ───────────────────────── */

#[test]
fn miter_closed_polyline_is_explicit() {
    let rail = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
            point(0.0, 2.0, 0.0),
        ],
        true,
    );
    assert_eq!(
        error_code(pipe_curve_mitered(&rail, 0.5, &miter_options())),
        "pipe.miter-closed"
    );
}

#[test]
fn miter_varying_radius_is_explicit() {
    let rail = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
        ],
        false,
    );
    let options = PipeOptions {
        radius_end: Some(1.0),
        ..PipeOptions::default()
    };
    assert_eq!(
        error_code(pipe_curve_mitered(&rail, 0.5, &options)),
        "pipe.miter-radius"
    );
}

#[test]
fn miter_too_short_segment_is_explicit() {
    // 直角、半径 1、第一段只有 0.1：斜接面会切到起点之前。
    let rail = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(0.1, 0.0, 0.0),
            point(0.1, 2.0, 0.0),
        ],
        false,
    );
    assert_eq!(
        error_code(pipe_curve_mitered(&rail, 1.0, &miter_options())),
        "pipe.miter-short"
    );
}

#[test]
fn miter_near_reversal_is_explicit() {
    let rail = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(0.001, 0.0, 0.0),
        ],
        false,
    );
    assert_eq!(
        error_code(pipe_curve_mitered(&rail, 0.5, &miter_options())),
        "pipe.miter-degenerate"
    );
}

#[test]
fn miter_closed_mode_and_options_and_delegation() {
    let radius = 0.5;
    let open_bent = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
        ],
        false,
    );
    let auto_options = PipeOptions {
        closed: ClosedMode::Auto,
        ..PipeOptions::default()
    };
    let auto_brep = pipe_curve_mitered(&open_bent, radius, &auto_options).expect("Auto + 开放折线");
    assert_watertight(&auto_brep);
    assert_close(
        solid_volume(&auto_brep, 1e-9).unwrap(),
        PI * radius * radius * 4.0,
        1e-6,
        "Auto miter 体积",
    );

    // ClosedMode::Closed 用于开放折线必须报错 pipe.open-rail。
    let closed_mode = PipeOptions {
        closed: ClosedMode::Closed,
        ..PipeOptions::default()
    };
    assert_eq!(
        error_code(pipe_curve_mitered(&open_bent, radius, &closed_mode)),
        "pipe.open-rail"
    );

    // ClosedMode::Open 用于闭合折线必须报错 pipe.closed-rail。
    let closed_bent = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
            point(0.0, 2.0, 0.0),
        ],
        true,
    );
    let open_mode = PipeOptions {
        closed: ClosedMode::Open,
        ..PipeOptions::default()
    };
    assert_eq!(
        error_code(pipe_curve_mitered(&closed_bent, radius, &open_mode)),
        "pipe.closed-rail"
    );

    // options.up 与起点切向平行时报错 pipe.up。
    let parallel_up = PipeOptions {
        up: Some(Vec3::X),
        ..PipeOptions::default()
    };
    assert_eq!(
        error_code(pipe_curve_mitered(&open_bent, radius, &parallel_up)),
        "pipe.up"
    );

    // 非 Polyline 轨道（Line / Arc）直接委托给 pipe_curve，结果逐值一致。
    let line_rail = Curve::Line(LineCurve {
        reversed: false,
        start: Point3::ORIGIN,
        end: point(0.0, 0.0, 3.0),
    });
    let line_miter = pipe_curve_mitered(&line_rail, radius, &miter_options()).expect("Line 委托");
    let line_plain = pipe_curve(&line_rail, radius, &miter_options()).expect("Line 普通");
    assert_watertight(&line_miter);
    assert_close(
        solid_volume(&line_miter, 1e-9).unwrap(),
        solid_volume(&line_plain, 1e-9).unwrap(),
        1e-12,
        "Line 委托体积",
    );

    let arc_rail = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius: 2.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: std::f64::consts::FRAC_PI_2,
    });
    let arc_miter = pipe_curve_mitered(&arc_rail, radius, &miter_options()).expect("Arc 委托");
    let arc_plain = pipe_curve(&arc_rail, radius, &miter_options()).expect("Arc 普通");
    assert_watertight(&arc_miter);
    assert_close(
        solid_volume(&arc_miter, 1e-9).unwrap(),
        solid_volume(&arc_plain, 1e-9).unwrap(),
        1e-12,
        "Arc 委托体积",
    );
}

#[test]
fn miter_handles_duplicate_vertices_collinear_bends_and_non_planar_3d_rail() {
    let radius = 0.4;

    // 含连续重复点的折角折线：自动去重后仍正常构造斜接管道。
    let dup_bent = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
        ],
        false,
    );
    let dup_pipe =
        pipe_curve_mitered(&dup_bent, radius, &miter_options()).expect("重复点去重 miter");
    assert_watertight(&dup_pipe);
    assert_eq!(dup_pipe.faces.len(), 4);
    assert_close(
        solid_volume(&dup_pipe, 1e-9).unwrap(),
        PI * radius * radius * 4.0,
        1e-6,
        "重复点去重体积",
    );

    // 全部点重合的退化折线报错 pipe.rail-degenerate。
    let all_same = polyline(
        vec![
            point(1.0, 1.0, 1.0),
            point(1.0, 1.0, 1.0),
            point(1.0, 1.0, 1.0),
        ],
        false,
    );
    assert_eq!(
        error_code(pipe_curve_mitered(&all_same, radius, &miter_options())),
        "pipe.rail-degenerate"
    );

    // 共线分段 + 90° 弯头：3 段侧片 + 2 个端盖。
    let collinear_plus_bend = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(1.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
        ],
        false,
    );
    let col_pipe =
        pipe_curve_mitered(&collinear_plus_bend, radius, &miter_options()).expect("共线+直角");
    assert_watertight(&col_pipe);
    assert_eq!(col_pipe.faces.len(), 5);
    assert_close(
        solid_volume(&col_pipe, 1e-9).unwrap(),
        PI * radius * radius * 4.0,
        1e-6,
        "共线+直角体积",
    );
    assert_close(
        solid_area(&col_pipe, 1e-9).unwrap(),
        TAU * radius * 4.0 + 2.0 * PI * radius * radius,
        1e-5,
        "共线+直角面积",
    );

    // 非平面三维多弯头折线（X -> Y -> Z 三个正交方向）。
    let spatial = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
            point(2.0, 2.0, 2.0),
        ],
        false,
    );
    let spatial_pipe =
        pipe_curve_mitered(&spatial, radius, &miter_options()).expect("三维非平面多弯头");
    assert_watertight(&spatial_pipe);
    assert_eq!(spatial_pipe.faces.len(), 5);
    assert_close(
        solid_volume(&spatial_pipe, 1e-9).unwrap(),
        PI * radius * radius * 6.0,
        1e-6,
        "三维多弯头体积",
    );
    assert_close(
        solid_area(&spatial_pipe, 1e-9).unwrap(),
        TAU * radius * 6.0 + 2.0 * PI * radius * radius,
        1e-5,
        "三维多弯头面积",
    );
}
