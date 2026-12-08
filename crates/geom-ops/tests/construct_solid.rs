//! M4.2 构造曲面 / 封盖实体测试。
//!
//! 精度断言一律对解析值：长方体体积 `w·h·d`、面积 `2(wh+wd+hd)`；圆柱
//! `πr²h` / `2πrh+2πr²`；半圆柱体积减半、端盖为矩形；圆锥 `πr²h/3` /
//! `πrL+πr²`；棱柱侧面积 = 周长 × 高。

use std::f64::consts::{PI, TAU};

use geom_core::curve::{ArcCurve, Curve, LineCurve, PolylineCurve};
use geom_core::{Point3, Vec3};

use geom_ops::{
    edge_trim_counts, extrude_solid, extrude_surface, loft_solid, loft_surface,
    loft_surface_with_options, naked_edges, revolve_solid, revolve_surface, solid_area,
    solid_volume, LoftOptions,
};

/* ───────────────────────── 构造器/断言 ───────────────────────── */

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// xy 平面里的闭合矩形（逆时针，从原点开始）。
fn rect_xy(width: f64, height: f64, z: f64) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, z),
            point(width, 0.0, z),
            point(width, height, z),
            point(0.0, height, z),
        ],
        closed: true,
    })
}

/// xz 平面里的闭合矩形（`x` 为半径方向、`z` 为轴向），绕 z 轴旋转用。
fn rect_xz(radius: f64, height: f64) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(radius, 0.0, 0.0),
            point(radius, 0.0, height),
            point(0.0, 0.0, height),
        ],
        closed: true,
    })
}

/// xz 平面里的直角三角形（直角边在轴上）：底边半径 R、高 H。
fn triangle_xz(radius: f64, height: f64) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(radius, 0.0, 0.0),
            point(0.0, 0.0, height),
        ],
        closed: true,
    })
}

fn za_axis() -> (Point3, Vec3) {
    (Point3::ORIGIN, Vec3::Z)
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{label}: 实际 {actual}，期望 {expected}，差 {} 超过容差 {tolerance}",
        (actual - expected).abs()
    );
}

fn assert_watertight(brep: &geom_core::Brep) {
    brep.validate().expect("Brep::validate 必须通过");
    assert!(
        naked_edges(brep).is_empty(),
        "存在裸边（edge 使用次数 != 2）：{:?}",
        naked_edges(brep)
    );
    let counts = edge_trim_counts(brep);
    assert!(counts.iter().all(|count| *count == 2));
    assert!(!brep.shells.is_empty(), "实体必须有 shell");
    assert!(
        brep.shells.iter().all(|shell| shell.closed),
        "实体 shell 必须闭合"
    );
    assert!(brep.flags.closed && brep.flags.solid);
}

/* ───────────────────────── extrude ───────────────────────── */

#[test]
fn extrude_solid_box_volume_and_area() {
    let profile = rect_xy(2.0, 3.0, 0.0);
    let brep = extrude_solid(&profile, Vec3::new(0.0, 0.0, 4.0)).expect("拉伸长方体");
    assert_watertight(&brep);
    assert_eq!(brep.counts().surfaces, 3);
    assert_eq!(brep.counts().faces, 3);
    // 闭合 profile 用一条闭合边表示 4 条底/顶边，纵向棱边合并成一条 seam edge。
    assert_eq!(brep.counts().edges, 3);
    assert_eq!(brep.shells.len(), 1);
    assert_eq!(brep.shells[0].faces.len(), 3);

    // 体积 2×3×4 = 24，面积 2(6+8+12) = 52。
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 24.0, 1e-9, "长方体体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, 52.0, 1e-9, "长方体面积");
}

#[test]
fn extrude_surface_is_open_sheet_with_four_trims() {
    let profile = rect_xy(2.0, 3.0, 0.0);
    let brep = extrude_surface(&profile, Vec3::new(0.0, 0.0, 4.0)).expect("拉伸曲面");
    brep.validate().expect("validate");
    assert!(!brep.flags.solid && !brep.flags.closed);
    assert!(brep.shells.is_empty());
    assert_eq!(brep.faces.len(), 1);
    assert_eq!(brep.loops.len(), 1);
    assert_eq!(brep.loops[0].trims.len(), 4);
    assert_eq!(brep.trims.len(), 4);
    // 侧面积 = 周长 × 高 = 10 × 4 = 40。
    let area = geom_ops::face_area(&brep, 0, 1e-9).expect("面积");
    assert_close(area, 40.0, 1e-9, "拉伸侧面积");
    assert_close(
        solid_area(&brep, 1e-9).expect("开放片面积"),
        40.0,
        1e-9,
        "拉伸片 solid_area",
    );
    assert!(!naked_edges(&brep).is_empty(), "开放拉伸面应有裸边");
    assert_eq!(solid_volume(&brep, 1e-9).unwrap_err().code, "volume.open");
}

#[test]
fn extrude_open_profile_surface_and_errors() {
    // 开放 profile：长度 5 的直线，拉伸 2 → 面积 10。
    let profile = Curve::Line(LineCurve {
        reversed: false,
        start: point(0.0, 0.0, 0.0),
        end: point(5.0, 0.0, 0.0),
    });
    let brep = extrude_surface(&profile, Vec3::new(0.0, 0.0, 2.0)).expect("开放 profile 拉伸");
    brep.validate().expect("validate");
    assert_eq!(brep.trims.len(), 4);
    let area = geom_ops::face_area(&brep, 0, 1e-9).expect("面积");
    assert_close(area, 10.0, 1e-9, "开放 profile 拉伸面积");
    assert_close(
        solid_area(&brep, 1e-9).expect("开放片 solid_area"),
        10.0,
        1e-9,
        "开放 profile solid_area",
    );
    assert_eq!(naked_edges(&brep).len(), 4);
    assert_eq!(solid_volume(&brep, 1e-9).unwrap_err().code, "volume.open");

    // 开放 profile 封盖 → 显式错误。
    let error = extrude_solid(&profile, Vec3::new(0.0, 0.0, 2.0)).unwrap_err();
    assert_eq!(error.code, "extrude.open-profile");
    // 零向量 → 显式错误。
    let error = extrude_solid(&rect_xy(2.0, 3.0, 0.0), Vec3::ZERO).unwrap_err();
    assert_eq!(error.code, "extrude.vector");
}

#[test]
fn extrude_self_intersecting_profile_is_rejected() {
    // “8”字形（蝴蝶结）自交轮廓。
    let profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(0.0, 2.0, 0.0),
        ],
        closed: true,
    });
    let error = extrude_solid(&profile, Vec3::new(0.0, 0.0, 1.0)).unwrap_err();
    assert_eq!(error.code, "profile.self-intersection");
}

/* ───────────────────────── revolve ───────────────────────── */

#[test]
fn revolve_full_cylinder_volume_and_area() {
    let (origin, axis) = za_axis();
    let profile = rect_xz(2.0, 5.0);
    let brep = revolve_solid(&profile, origin, axis, TAU).expect("圆柱");
    assert_watertight(&brep);
    // 整周：单张面（无端盖），闭合 shell。
    assert_eq!(brep.faces.len(), 1);
    assert_eq!(brep.shells[0].faces.len(), 1);

    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, PI * 4.0 * 5.0, 1e-9, "圆柱体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, TAU * 2.0 * 5.0 + TAU * 4.0, 1e-9, "圆柱面积");
}

#[test]
fn revolve_half_cylinder_volume_halves_and_caps_are_rectangles() {
    let (origin, axis) = za_axis();
    let profile = rect_xz(2.0, 5.0);
    let brep = revolve_solid(&profile, origin, axis, PI).expect("半圆柱");
    assert_watertight(&brep);
    // 部分角度：侧面 + 2 个平面端盖。
    assert_eq!(brep.faces.len(), 3);
    assert_eq!(brep.shells[0].faces.len(), 3);

    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, PI * 4.0 * 5.0 / 2.0, 1e-9, "半圆柱体积");
    // 面积 = 半个柱面 πrh + 两个半圆端盖 πr² + 两个矩形端盖 2rh。
    let expected = PI * 2.0 * 5.0 + PI * 4.0 + 2.0 * 2.0 * 5.0;
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, expected, 1e-9, "半圆柱面积");
}

#[test]
fn revolve_cone_volume_and_lateral_area() {
    let (origin, axis) = za_axis();
    let profile = triangle_xz(2.0, 3.0);
    let brep = revolve_solid(&profile, origin, axis, TAU).expect("圆锥");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, PI * 4.0 * 3.0 / 3.0, 1e-9, "圆锥体积");
    // 侧面 + 底圆面积；侧面积 = πrL。
    let slant = (4.0_f64 + 9.0).sqrt();
    let total = PI * 2.0 * slant + PI * 4.0;
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, total, 1e-9, "圆锥总面积");
    assert_close(area - PI * 2.0 * 2.0, PI * 2.0 * slant, 1e-9, "圆锥侧面积");
}

#[test]
fn revolve_surface_half_sheet_and_error_paths() {
    let (origin, axis) = za_axis();
    let profile = rect_xz(2.0, 5.0);
    let brep = revolve_surface(&profile, origin, axis, PI).expect("半周旋转曲面");
    brep.validate().expect("validate");
    assert!(!brep.flags.solid && !brep.flags.closed);
    assert_eq!(brep.faces.len(), 1);
    assert_eq!(brep.trims.len(), 4);
    // 半周侧面积 = πrh + πr²（柱面 + 两个半圆盘面）。
    let area = geom_ops::face_area(&brep, 0, 1e-9).expect("面积");
    let expected_area = PI * 2.0 * 5.0 + PI * 4.0;
    assert_close(area, expected_area, 1e-9, "半周旋转面积");
    assert_close(
        solid_area(&brep, 1e-9).expect("半周旋转 solid_area"),
        expected_area,
        1e-9,
        "半周旋转 solid_area",
    );
    assert!(!naked_edges(&brep).is_empty(), "半周旋转开放面应有裸边");
    assert_eq!(solid_volume(&brep, 1e-9).unwrap_err().code, "volume.open");

    // 角度边界：0 / 超过 2π。
    assert_eq!(
        revolve_solid(&profile, origin, axis, 0.0).unwrap_err().code,
        "revolve.angle"
    );
    assert_eq!(
        revolve_solid(&profile, origin, axis, TAU + 0.1)
            .unwrap_err()
            .code,
        "revolve.angle"
    );
    // 轴与 profile 不共面：profile 在 z=1 平面内的圆（垂直于轴）。
    let circle = Curve::Arc(ArcCurve {
        reversed: false,
        center: point(0.0, 0.0, 1.0),
        radius: 1.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    });
    let error = revolve_solid(&circle, origin, axis, PI).unwrap_err();
    assert!(
        error.code == "revolve.coplanar" || error.code == "revolve.cross-axis",
        "不共面轴应报错，实际 {}",
        error.code
    );
    // 开放 profile 实体 → 显式错误。
    let open = Curve::Line(LineCurve {
        reversed: false,
        start: point(1.0, 0.0, 0.0),
        end: point(2.0, 0.0, 1.0),
    });
    assert_eq!(
        revolve_solid(&open, origin, axis, PI).unwrap_err().code,
        "revolve.open-profile"
    );
}

#[test]
fn revolve_surface_open_profile_matches_frustum_lateral_area() {
    let (origin, axis) = za_axis();
    // 母线：(1,0,0) → (2,0,2)，绕 z 轴整周 = 圆台侧面。
    let profile = Curve::Line(LineCurve {
        reversed: false,
        start: point(1.0, 0.0, 0.0),
        end: point(2.0, 0.0, 2.0),
    });
    let brep = revolve_surface(&profile, origin, axis, TAU).expect("圆台侧面");
    brep.validate().expect("validate");
    assert_eq!(brep.faces.len(), 1);
    assert_eq!(brep.trims.len(), 4);
    // 侧面积 = π(r1 + r2)·L，L = √((2-1)² + 2²) = √5。
    let slant = 5.0_f64.sqrt();
    let area = geom_ops::face_area(&brep, 0, 1e-9).expect("圆台侧面积");
    assert_close(area, PI * 3.0 * slant, 1e-9, "圆台侧面积");

    // 部分角度（π）：开放 profile 的 4 条边界互不重合，面积按角度比例。
    let half = revolve_surface(&profile, origin, axis, PI).expect("半周圆台");
    half.validate().expect("validate");
    assert_eq!(half.trims.len(), 4);
    let area = geom_ops::face_area(&half, 0, 1e-9).expect("半周圆台侧面积");
    assert_close(area, PI * 3.0 * slant / 2.0, 1e-9, "半周圆台侧面积");
}

#[test]
fn revolve_full_annulus_cylinder_has_correct_volume_and_area() {
    let (origin, axis) = za_axis();
    // 完整空心圆柱：r ∈ [1, 2]、z ∈ [0, 3]，整周无端盖。
    let profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(1.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 0.0, 3.0),
            point(1.0, 0.0, 3.0),
        ],
        closed: true,
    });
    let brep = revolve_solid(&profile, origin, axis, TAU).expect("空心圆柱");
    assert_watertight(&brep);
    assert_eq!(brep.faces.len(), 1);
    // 体积 π(R² - r²)h = 9π；面积 2πh(R + r) + 2π(R² - r²) = 24π。
    assert_close(
        solid_volume(&brep, 1e-9).unwrap(),
        9.0 * PI,
        1e-9,
        "空心圆柱体积",
    );
    assert_close(
        solid_area(&brep, 1e-9).unwrap(),
        24.0 * PI,
        1e-9,
        "空心圆柱面积",
    );
}

#[test]
fn revolve_annulus_sector_is_watertight_with_analytic_mass_properties() {
    let (origin, axis) = za_axis();
    // 不接触轴的闭合矩形：r ∈ [1, 2]、z ∈ [0, 3]，绕 z 轴转 π/2。
    let profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(1.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 0.0, 3.0),
            point(1.0, 0.0, 3.0),
        ],
        closed: true,
    });
    let brep = revolve_solid(&profile, origin, axis, PI / 2.0).expect("圆环扇段");
    assert_watertight(&brep);
    assert_eq!(brep.faces.len(), 3);
    // 体积 = α · A · 形心半径 = (π/2) · 3 · 1.5 = 2.25π。
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 2.25 * PI, 1e-9, "圆环扇段体积");
    // 面积 = 外柱面 3π + 内柱面 1.5π + 上下环面 1.5π + 两个矩形端盖 6。
    let expected = 3.0 * PI + 1.5 * PI + 1.5 * PI + 6.0;
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, expected, 1e-9, "圆环扇段面积");
}

/* ───────────────────────── loft ───────────────────────── */

#[test]
fn loft_solid_prism_volume_and_area() {
    let bottom = rect_xy(2.0, 3.0, 0.0);
    let top = rect_xy(2.0, 3.0, 4.0);
    let brep = loft_solid(&[bottom.clone(), top.clone()]).expect("直纹棱柱");
    assert_watertight(&brep);
    assert_eq!(brep.faces.len(), 3);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 24.0, 1e-9, "棱柱体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, 52.0, 1e-9, "棱柱面积");

    // 曲面版本：只有 1 张面，侧面积 = 周长 × 高 = 40。
    let surface = loft_surface(&[bottom, top]).expect("直纹曲面");
    surface.validate().expect("validate");
    assert_eq!(surface.faces.len(), 1);
    assert_eq!(surface.trims.len(), 4);
    let area = geom_ops::face_area(&surface, 0, 1e-9).expect("侧面积");
    assert_close(area, 40.0, 1e-9, "直纹侧面积");
}

#[test]
fn loft_point_count_mismatch_and_resample() {
    let bottom = rect_xy(2.0, 3.0, 0.0);
    // 三角形（4 个站点，含闭合点）与矩形（5 个站点）不匹配。
    let top = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 4.0),
            point(2.0, 0.0, 4.0),
            point(0.0, 3.0, 4.0),
        ],
        closed: true,
    });
    let error = loft_surface(&[bottom, top.clone()]).unwrap_err();
    assert_eq!(error.code, "loft.point-count");

    // 显式重采样后可构造。
    let options = LoftOptions {
        resample: Some(16),
        ..LoftOptions::default()
    };
    let brep =
        loft_surface_with_options(&[rect_xy(2.0, 3.0, 0.0), top], &options).expect("重采样 loft");
    brep.validate().expect("validate");
    assert_eq!(brep.faces.len(), 1);

    // 截面数不足。
    assert_eq!(
        loft_surface(&[rect_xy(1.0, 1.0, 0.0)]).unwrap_err().code,
        "loft.section-count"
    );
}

#[test]
fn loft_three_sections_auto_direction_and_volume() {
    // 三个等高矩形（中间截面故意反向）→ 自动对齐方向后的棱柱。
    let bottom = rect_xy(2.0, 3.0, 0.0);
    let middle = rect_xy(2.0, 3.0, 1.5);
    // 反向矩形（顺时针）：loft 应自动翻转到与前一截面同向。
    let mut reversed_points = Vec::new();
    for (x, y) in [(0.0, 3.0), (2.0, 3.0), (2.0, 0.0), (0.0, 0.0)] {
        reversed_points.push(point(x, y, 3.0));
    }
    let top = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: reversed_points,
        closed: true,
    });
    let brep = loft_solid(&[bottom, middle, top]).expect("三截面棱柱");
    assert_watertight(&brep);
    assert_eq!(brep.faces.len(), 3);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 2.0 * 3.0 * 3.0, 1e-9, "三截面棱柱体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, 2.0 * 6.0 + 10.0 * 3.0, 1e-9, "三截面棱柱面积");
}

/* ───────────────────────── 性能 ───────────────────────── */

#[test]
fn construct_operations_run_under_five_milliseconds() {
    use std::time::Instant;

    let profile = rect_xy(2.0, 3.0, 0.0);
    let (origin, axis) = za_axis();
    let revolve_profile = rect_xz(2.0, 5.0);
    let top = rect_xy(2.0, 3.0, 4.0);

    // 预热（首次调用有分配/分支预测成本）。
    let warm_ex = extrude_solid(&profile, Vec3::new(0.0, 0.0, 4.0)).unwrap();
    assert_watertight(&warm_ex);
    let warm_rev = revolve_solid(&revolve_profile, origin, axis, TAU).unwrap();
    assert_watertight(&warm_rev);
    let warm_loft = loft_solid(&[profile.clone(), top.clone()]).unwrap();
    assert_watertight(&warm_loft);

    let timer = Instant::now();
    let ex_brep = extrude_solid(&profile, Vec3::new(0.0, 0.0, 4.0)).unwrap();
    let extrude = timer.elapsed();
    assert_watertight(&ex_brep);
    assert_close(
        solid_volume(&ex_brep, 1e-9).unwrap(),
        24.0,
        1e-9,
        "extrude 体积",
    );

    let timer = Instant::now();
    let rev_brep = revolve_solid(&revolve_profile, origin, axis, TAU).unwrap();
    let revolve = timer.elapsed();
    assert_watertight(&rev_brep);
    assert_close(
        solid_volume(&rev_brep, 1e-9).unwrap(),
        PI * 4.0 * 5.0,
        1e-9,
        "revolve 体积",
    );

    let timer = Instant::now();
    let loft_brep = loft_solid(&[profile, top]).unwrap();
    let loft = timer.elapsed();
    assert_watertight(&loft_brep);
    assert_close(
        solid_volume(&loft_brep, 1e-9).unwrap(),
        24.0,
        1e-9,
        "loft 体积",
    );

    println!("extrude {extrude:?}, revolve {revolve:?}, loft {loft:?}");
    if !cfg!(debug_assertions) {
        assert!(extrude.as_secs_f64() < 0.005, "extrude 耗时 {extrude:?}");
        assert!(revolve.as_secs_f64() < 0.005, "revolve 耗时 {revolve:?}");
        assert!(loft.as_secs_f64() < 0.005, "loft 耗时 {loft:?}");
    }
}
