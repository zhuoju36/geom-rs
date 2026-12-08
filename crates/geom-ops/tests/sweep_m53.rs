//! M5.3 高级扫掠测试：闭合轨道 sweep1、sweep2 闭合截面、rail_revolve
//! 径向缩放/扭转、自交检测与非法选项。
//!
//! 精度断言优先对解析值：
//! - 圆沿闭合圆轨道 = 环面：`V = 2π²Rr²`、`A = 4π²Rr`；
//! - 矩形沿闭合圆轨道 = 等截面闭合管：`V ≈ A·2πR`；
//! - sweep2 双平行直线轨 + 直径闭合截面 = 圆柱：`πr²L`、`2πrL + 2πr²`；
//! - sweep2 两条同心闭合轨 + 闭合截面 = 环面；
//! - rail_revolve 径向缩放扇形：`V = ∫½·k_r(θ)²·h·dθ`（解析积分）；
//! - sweep1 扭转保持截面积 ⇒ 体积不变；线性缩放 ⇒ `∫A(s(z))dz`。

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use geom_core::curve::{ArcCurve, Curve, LineCurve, PolylineCurve};
use geom_core::{Brep, Point3, Vec3};

use geom_ops::{
    edge_trim_counts, naked_edges, rail_revolve, solid_area, solid_volume, sweep1, sweep2,
    ClosedRailPolicy, RailRevolveOptions, SweepOptions,
};

/* ───────────────────────── 构造器 ───────────────────────── */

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

/// XY 平面里的整圆（法向 z）。
fn circle_xy(center: Point3, radius: f64) -> Curve {
    arc(center, radius, Vec3::Z, Vec3::X, 0.0, TAU)
}

/// 垂直于轨道起点切向的圆截面（环面/管）。
fn circle_around(center: Point3, normal: Vec3, radius: f64) -> Curve {
    let helper = if normal.x.abs() <= normal.y.abs() && normal.x.abs() <= normal.z.abs() {
        Vec3::X
    } else if normal.y.abs() <= normal.z.abs() {
        Vec3::Y
    } else {
        Vec3::Z
    };
    let x_axis = (helper - normal * normal.dot(helper))
        .normalized()
        .expect("截面基向量");
    arc(center, radius, normal, x_axis, 0.0, TAU)
}

/// 垂直轨道平面的矩形（闭合截面）。
fn rect_around(center: Point3, x_axis: Vec3, y_axis: Vec3, half_x: f64, half_y: f64) -> Curve {
    let corners = [
        center - x_axis * half_x - y_axis * half_y,
        center + x_axis * half_x - y_axis * half_y,
        center + x_axis * half_x + y_axis * half_y,
        center - x_axis * half_x + y_axis * half_y,
    ];
    polyline(corners.to_vec(), true)
}

/// XZ 平面里的闭合矩形（x 为径向、z 为轴向）。
fn rect_xz(radius: f64, height: f64) -> Curve {
    polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(radius, 0.0, 0.0),
            point(radius, 0.0, height),
            point(0.0, 0.0, height),
        ],
        true,
    )
}

/// XZ 平面里的直角三角形（直角边在轴上，旋转得圆锥）。
fn triangle_xz(radius: f64, height: f64) -> Curve {
    polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(radius, 0.0, 0.0),
            point(0.0, 0.0, height),
        ],
        true,
    )
}

/// 半径 R 的闭合折线轨道（N 边形，其外角 < 45°）。
fn closed_polygon_rail(radius: f64, sides: usize) -> Curve {
    let points = (0..sides)
        .map(|index| {
            let angle = TAU * index as f64 / sides as f64;
            point(radius * angle.cos(), radius * angle.sin(), 0.0)
        })
        .collect();
    polyline(points, true)
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{label}: 实际 {actual}，期望 {expected}，差 {} 超过容差 {tolerance}",
        (actual - expected).abs()
    );
}

/// 相对误差断言（解析值对拍首选）。
fn assert_relative(actual: f64, expected: f64, relative: f64, label: &str) {
    let allowed = (expected.abs() * relative).max(1e-12);
    assert!(
        (actual - expected).abs() <= allowed,
        "{label}: 实际 {actual}，期望 {expected}，相对误差 {} 超过 {relative}",
        (actual - expected).abs() / expected.abs().max(1e-300)
    );
}

fn assert_watertight(brep: &Brep) {
    brep.validate().expect("Brep::validate 必须通过");
    let naked = naked_edges(brep);
    assert!(naked.is_empty(), "存在裸边：{naked:?}");
    assert!(edge_trim_counts(brep).iter().all(|count| *count == 2));
    assert!(!brep.shells.is_empty(), "实体必须有 shell");
    assert!(brep.flags.closed && brep.flags.solid);
}

fn error_code(result: geom_ops::OpsResult<Brep>) -> &'static str {
    match result {
        Ok(brep) => panic!("期望错误，实际成功：faces={}", brep.faces.len()),
        Err(error) => error.code,
    }
}

/* ───────────────────────── sweep1：闭合轨道 ───────────────────────── */

#[test]
fn sweep1_circle_profile_on_closed_circle_rail_is_torus() {
    let radius = 3.0;
    let tube = 0.5;
    let rail = circle_xy(Point3::ORIGIN, radius);
    let profile = circle_around(point(radius, 0.0, 0.0), Vec3::Y, tube);
    let brep = sweep1(&profile, &rail, &SweepOptions::default()).expect("环面扫掠");
    assert_watertight(&brep);
    // 闭合轨道 + 闭合截面：单张侧面、没有端盖、没有重复 seam。
    assert_eq!(brep.faces.len(), 1);
    assert_eq!(brep.shells.len(), 1);
    // 环面解析值：V = 2π²Rr²，A = 4π²Rr；48 站直纹近似误差 O((2π/48)²)。
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_relative(
        volume,
        2.0 * PI * PI * radius * tube * tube,
        5e-3,
        "环面体积",
    );
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_relative(area, 4.0 * PI * PI * radius * tube, 1.5e-2, "环面面积");
}

#[test]
fn sweep1_closed_rail_rectangle_profile_is_watertight_tube() {
    let radius = 3.0;
    let rail = circle_xy(Point3::ORIGIN, radius);
    let profile = rect_around(point(radius, 0.0, 0.0), Vec3::X, Vec3::Z, 0.5, 0.25);
    let brep = sweep1(&profile, &rail, &SweepOptions::default()).expect("闭合矩形管");
    assert_watertight(&brep);
    assert_eq!(brep.faces.len(), 1, "闭合轨道不做端盖");
    // 等截面闭合管：V ≈ A·L，A = 1×0.5，L = 2πR。
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_relative(volume, 0.5 * TAU * radius, 5e-3, "闭合管体积");
}

#[test]
fn sweep1_closed_rail_open_profile_is_seamless_tube_surface() {
    let radius = 2.0;
    let height = 3.0;
    let rail = circle_xy(Point3::ORIGIN, radius);
    let profile = line(
        point(radius, 0.0, -height * 0.5),
        point(radius, 0.0, height * 0.5),
    );
    let brep = sweep1(&profile, &rail, &SweepOptions::default()).expect("闭合管面");
    brep.validate().expect("validate");
    assert!(!brep.flags.closed && !brep.flags.solid);
    assert_eq!(brep.faces.len(), 1);
    // u 方向闭合：没有重复 seam；开放 profile 留下两条环形边界边。
    assert_eq!(brep.trims.len(), 4);
    assert_eq!(naked_edges(&brep).len(), 2);
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_relative(area, TAU * radius * height, 1e-2, "闭合管面面积");
}

#[test]
fn sweep1_closed_nurbs_rail_is_torus() {
    let radius = 2.5;
    let tube = 0.4;
    let arc_rail = circle_xy(Point3::ORIGIN, radius);
    let nurbs = geom_nurbs::to_nurbs(&arc_rail).expect("圆弧转 NURBS");
    assert!(nurbs.closed, "整圆 NURBS 应标记闭合");
    let rail = Curve::Nurbs(nurbs);
    let profile = circle_around(point(radius, 0.0, 0.0), Vec3::Y, tube);
    let brep = sweep1(&profile, &rail, &SweepOptions::default()).expect("闭合 NURBS 轨道");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_relative(
        volume,
        2.0 * PI * PI * radius * tube * tube,
        5e-3,
        "NURBS 环面体积",
    );
}

#[test]
fn sweep1_closed_polyline_rail_is_watertight_tube() {
    let radius = 3.0;
    let tube = 0.3;
    let rail = closed_polygon_rail(radius, 48);
    let profile = circle_around(point(radius, 0.0, 0.0), Vec3::Y, tube);
    let brep = sweep1(&profile, &rail, &SweepOptions::default()).expect("闭合折线轨道");
    assert_watertight(&brep);
    assert_eq!(brep.faces.len(), 1);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    // 48 边形的周长略短于圆，再叠加顶点转折引起的体积差；给 3% 容差。
    assert_relative(
        volume,
        2.0 * PI * PI * radius * tube * tube,
        3e-2,
        "折线环面体积",
    );
}

#[test]
fn sweep1_nonplanar_closed_nurbs_rail_closes_seam() {
    let sides = 24;
    let radius = 4.0;
    let points: Vec<Point3> = (0..sides)
        .map(|index| {
            let angle = TAU * index as f64 / sides as f64;
            point(
                radius * angle.cos(),
                radius * angle.sin(),
                0.5 * (2.0 * angle).sin(),
            )
        })
        .collect();
    let base = polyline(points.clone(), true);
    let nurbs = geom_nurbs::to_nurbs(&base).expect("闭合 3D 折线转 NURBS");
    let rail = Curve::Nurbs(nurbs);
    let start = points[0];
    let tangent = (points[1] - points[0]).normalized().expect("切向");
    let profile = circle_around(start, tangent, 0.3);
    let brep = sweep1(&profile, &rail, &SweepOptions::default()).expect("非平面闭合 NURBS 轨道");
    assert_watertight(&brep);
    // 接缝严格闭合：u=0 与 u=1 的截线逐点重合。
    let surface = match &brep.surfaces[0] {
        geom_core::Surface::Nurbs(surface) => surface.clone(),
        other => panic!("期望 NURBS 侧面，实际 {}", other.kind()),
    };
    let domain = surface.knot_domain().expect("曲面参数域");
    for index in 0..=8 {
        let v = domain.1[0] + (domain.1[1] - domain.1[0]) * index as f64 / 8.0;
        let first = geom_nurbs::evaluate_surface(
            &geom_core::Surface::Nurbs(surface.clone()),
            domain.0[0],
            v,
        )
        .expect("u=0 求值");
        let last = geom_nurbs::evaluate_surface(
            &geom_core::Surface::Nurbs(surface.clone()),
            domain.0[1],
            v,
        )
        .expect("u=1 求值");
        assert!(
            first.distance_to(last) <= 1e-9,
            "闭合轨道接缝在 v={v} 处错位：{:?} vs {:?}",
            first,
            last
        );
    }
    let length = geom_nurbs::arc_length(&geom_nurbs::to_nurbs(&rail).unwrap(), 1e-12).unwrap();
    let expected_volume = PI * 0.3 * 0.3 * length;
    let expected_area = TAU * 0.3 * length;
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(
        volume,
        expected_volume,
        expected_volume * 2e-2,
        "三维闭合轨道管体积",
    );
    assert_close(
        area,
        expected_area,
        expected_area * 2e-2,
        "三维闭合轨道管面积",
    );
}

#[test]
fn sweep1_closed_rail_up_mode_is_watertight() {
    let radius = 2.0;
    let rail = circle_xy(Point3::ORIGIN, radius);
    let profile = rect_around(point(radius, 0.0, 0.0), Vec3::X, Vec3::Z, 0.4, 0.2);
    let options = SweepOptions {
        up: Some(Vec3::Z),
        ..SweepOptions::default()
    };
    let brep = sweep1(&profile, &rail, &options).expect("up 模式闭合轨道");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    // Pappus：截面 0.8×0.4=0.32，周长 2.4，质心半径 R=2.0（采样插值误差 < 1e-2）。
    let expected_volume = TAU * radius * (0.8 * 0.4);
    let expected_area = TAU * radius * 2.4;
    assert_close(
        volume,
        expected_volume,
        expected_volume * 1e-2,
        "up 闭合方管体积",
    );
    assert_close(area, expected_area, expected_area * 1e-2, "up 闭合方管面积");
}

#[test]
fn sweep1_closed_rail_requires_zero_twist_and_unit_scale() {
    let radius = 2.0;
    let rail = circle_xy(Point3::ORIGIN, radius);
    let profile = circle_around(point(radius, 0.0, 0.0), Vec3::Y, 0.3);
    let twist = SweepOptions {
        twist: 0.5,
        ..SweepOptions::default()
    };
    assert_eq!(
        error_code(sweep1(&profile, &rail, &twist)),
        "sweep.closed-twist"
    );
    let scale = SweepOptions {
        scale: 0.5,
        ..SweepOptions::default()
    };
    assert_eq!(
        error_code(sweep1(&profile, &rail, &scale)),
        "sweep.closed-scale"
    );
}

#[test]
fn sweep1_closed_rail_sharp_corner_is_reported() {
    let rail = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
            point(0.0, 2.0, 0.0),
        ],
        true,
    );
    let profile = circle_xy(Point3::ORIGIN, 0.2);
    assert_eq!(
        error_code(sweep1(&profile, &rail, &SweepOptions::default())),
        "sweep.sharp-corner"
    );
}

#[test]
fn sweep_closed_rail_reject_policy_keeps_m44_error() {
    let rail = circle_xy(Point3::ORIGIN, 2.0);
    let profile = circle_around(point(2.0, 0.0, 0.0), Vec3::Y, 0.3);
    let options = SweepOptions {
        closed: ClosedRailPolicy::Reject,
        ..SweepOptions::default()
    };
    assert_eq!(
        error_code(sweep1(&profile, &rail, &options)),
        "sweep.closed-rail"
    );
    let rail2 = circle_xy(point(4.0, 0.0, 0.0), 1.0);
    assert_eq!(
        error_code(sweep2(&profile, &rail, &rail2, &options)),
        "sweep2.closed-rail"
    );
}

#[test]
fn sweep1_closed_rail_profile_crossing_curvature_center_is_reported() {
    let radius = 1.0;
    let rail = circle_xy(Point3::ORIGIN, radius);
    let profile = circle_around(point(radius, 0.0, 0.0), Vec3::Y, 2.0);
    assert_eq!(
        error_code(sweep1(&profile, &rail, &SweepOptions::default())),
        "sweep.self-intersection"
    );
}

/* ───────────────────────── sweep1：twist / scale / 自交 ───────────────────────── */

#[test]
fn sweep1_twist_on_straight_rail_preserves_volume() {
    let height = 3.0;
    let rail = line(Point3::ORIGIN, point(0.0, 0.0, height));
    let profile = rect_around(Point3::ORIGIN, Vec3::X, Vec3::Y, 1.0, 0.5);
    let options = SweepOptions {
        twist: FRAC_PI_2,
        ..SweepOptions::default()
    };
    let brep = sweep1(&profile, &rail, &options).expect("扭转棱柱");
    assert_watertight(&brep);
    // 每站是刚体旋转：截面积不变 ⇒ V = A·h = (2×1)·3。
    // 直轨在 twist 下细分 48 站；站间直纹插值带来 O((twist/47)²) 的收缩。
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 2.0 * height, 5e-3, "扭转棱柱体积");
    // 末站截面绕 z 轴扭转 90°：首个角点 (-1, -0.5, 3) → (0.5, -1, 3)。
    let expected = point(0.5, -1.0, height);
    assert!(
        brep.vertices
            .iter()
            .any(|vertex| vertex.point.approx_eq(expected, 1e-9)),
        "扭转后的角点 {expected} 缺失"
    );
}

#[test]
fn sweep1_scale_taper_volume() {
    let height = 2.0;
    let rail = line(Point3::ORIGIN, point(0.0, 0.0, height));
    // 半边长 1 的正方形，面积 4；终端 scale = 0.5 ⇒ s(z) = 1 − z/4。
    let profile = rect_around(Point3::ORIGIN, Vec3::X, Vec3::Y, 1.0, 1.0);
    let options = SweepOptions {
        scale: 0.5,
        ..SweepOptions::default()
    };
    let brep = sweep1(&profile, &rail, &options).expect("线性缩放");
    assert_watertight(&brep);
    // V = ∫ A0·s(z)² dz = 4·∫₀²(1−z/4)²dz = 4·(14/12) = 14/3。
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 14.0 / 3.0, 1e-9, "线性缩放体积");
    // profile 首角点 (-1, -1, 0) 在终端缩到 (-0.5, -0.5, 2)。
    let expected = point(-0.5, -0.5, height);
    assert!(
        brep.vertices
            .iter()
            .any(|vertex| vertex.point.approx_eq(expected, 1e-9)),
        "缩放后的角点 {expected} 缺失"
    );
}

#[test]
fn sweep1_invalid_options_are_rejected() {
    let profile = circle_xy(Point3::ORIGIN, 0.5);
    let rail = line(Point3::ORIGIN, point(0.0, 0.0, 2.0));
    for stations in [0usize, 1, 4097] {
        let options = SweepOptions {
            stations,
            ..SweepOptions::default()
        };
        assert_eq!(
            error_code(sweep1(&profile, &rail, &options)),
            "sweep.stations"
        );
        assert_eq!(
            error_code(sweep2(
                &line(Point3::ORIGIN, point(1.0, 0.0, 0.0)),
                &rail,
                &line(point(1.0, 0.0, 0.0), point(1.0, 0.0, 2.0)),
                &options
            )),
            "sweep.stations"
        );
    }
    for scale in [0.0, -1.0, f64::NAN] {
        let options = SweepOptions {
            scale,
            ..SweepOptions::default()
        };
        assert_eq!(error_code(sweep1(&profile, &rail, &options)), "sweep.scale");
    }
    for twist in [f64::NAN, f64::INFINITY] {
        let options = SweepOptions {
            twist,
            ..SweepOptions::default()
        };
        assert_eq!(error_code(sweep1(&profile, &rail, &options)), "sweep.twist");
    }
}

#[test]
fn sweep1_rail_crossing_is_rejected() {
    // Gerono 双纽线的一段：在原点自交（t = π/2 与 3π/2），顶点转角均 < 45°。
    let sides = 64;
    let points: Vec<Point3> = (0..=sides)
        .map(|index| {
            let t = 7.0 * std::f64::consts::PI / 4.0 * index as f64 / sides as f64;
            point(2.0 * t.cos(), 2.0 * t.sin() * t.cos(), 0.0)
        })
        .collect();
    let rail = polyline(points, false);
    let start = geom_nurbs::evaluate_any(&rail, 0.0).expect("起点");
    let tangent = geom_nurbs::tangent_any(&rail, 0.0).expect("切向");
    let profile = circle_around(start, tangent.normalized().expect("单位切向"), 0.2);
    assert_eq!(
        error_code(sweep1(&profile, &rail, &SweepOptions::default())),
        "sweep.self-intersection"
    );
}

#[test]
fn sweep1_degenerate_step_is_rejected() {
    let profile = circle_xy(Point3::ORIGIN, 0.2);
    let rail = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0 + 1e-9, 0.0, 0.0),
            point(4.0, 0.0, 0.0),
        ],
        false,
    );
    assert_eq!(
        error_code(sweep1(&profile, &rail, &SweepOptions::default())),
        "sweep.degenerate-step"
    );
}

#[test]
fn sweep1_self_intersecting_profile_is_rejected() {
    // 蝴蝶结轮廓（闭合、平面、自交）。
    let profile = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(1.0, 1.0, 0.0),
            point(1.0, 0.0, 0.0),
            point(0.0, 1.0, 0.0),
        ],
        true,
    );
    let rail = line(Point3::ORIGIN, point(0.0, 0.0, 2.0));
    assert_eq!(
        error_code(sweep1(&profile, &rail, &SweepOptions::default())),
        "profile.self-intersection"
    );
}

/* ───────────────────────── sweep2：闭合截面 ───────────────────────── */

/// 直径贴合两条平行轨（沿 z）的闭合圆：截面平面垂直于扫掠方向（XY 平面）。
fn cylinder_profile(radius: f64) -> Curve {
    circle_xy(point(radius, 0.0, 0.0), radius)
}

#[test]
fn sweep2_closed_profile_parallel_rails_is_cylinder() {
    let radius = 1.0;
    let length = 4.0;
    let profile = cylinder_profile(radius);
    let rail1 = line(Point3::ORIGIN, point(0.0, 0.0, length));
    let rail2 = line(
        point(2.0 * radius, 0.0, 0.0),
        point(2.0 * radius, 0.0, length),
    );
    let brep =
        sweep2(&profile, &rail1, &rail2, &SweepOptions::default()).expect("闭合截面双轨扫掠");
    assert_watertight(&brep);
    assert_eq!(brep.faces.len(), 3, "侧面 + 两个平面端盖");
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_relative(volume, PI * radius * radius * length, 1e-6, "双轨圆柱体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_relative(
        area,
        TAU * radius * length + 2.0 * PI * radius * radius,
        5e-3,
        "双轨圆柱面积",
    );
}

#[test]
fn sweep2_closed_profile_concentric_closed_rails_is_torus() {
    let major = 3.0;
    let tube = 1.0;
    let profile = circle_around(point(major, 0.0, 0.0), Vec3::Y, tube);
    let rail1 = circle_xy(Point3::ORIGIN, major - tube);
    let rail2 = circle_xy(Point3::ORIGIN, major + tube);
    let brep = sweep2(&profile, &rail1, &rail2, &SweepOptions::default()).expect("闭合双轨环面");
    assert_watertight(&brep);
    assert_eq!(brep.faces.len(), 1, "两条闭合轨道不做端盖");
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_relative(
        volume,
        2.0 * PI * PI * major * tube * tube,
        3e-3,
        "双轨环面体积",
    );
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_relative(area, 4.0 * PI * PI * major * tube, 2e-2, "双轨环面面积");
}

#[test]
fn sweep2_open_profile_closed_rails_is_seamless_annulus_surface() {
    let rail1 = circle_xy(Point3::ORIGIN, 2.0);
    let rail2 = circle_xy(Point3::ORIGIN, 4.0);
    let profile = line(point(2.0, 0.0, 0.0), point(4.0, 0.0, 0.0));
    let brep = sweep2(&profile, &rail1, &rail2, &SweepOptions::default()).expect("闭合轨道环带");
    brep.validate().expect("validate");
    assert!(!brep.flags.closed && !brep.flags.solid);
    assert_eq!(brep.faces.len(), 1);
    assert_eq!(naked_edges(&brep).len(), 2);
    // 平面环带：A = π(R² − r²)；48 站折线带来 <1% 的弧化误差。
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_relative(area, PI * (16.0 - 4.0), 1e-2, "环带面积");
}

#[test]
fn sweep2_closed_mismatched_rails_are_rejected() {
    let profile = line(Point3::ORIGIN, point(2.0, 0.0, 0.0));
    let rail1 = line(Point3::ORIGIN, point(0.0, 0.0, 3.0));
    let rail2 = circle_xy(point(2.0, 0.0, 0.0), 1.0);
    assert_eq!(
        error_code(sweep2(&profile, &rail1, &rail2, &SweepOptions::default())),
        "sweep2.closed-mismatch"
    );
}

#[test]
fn sweep2_closed_attachment_must_pass_through_both_rail_starts() {
    let rail1 = line(Point3::ORIGIN, point(0.0, 0.0, 3.0));
    let rail2 = line(point(2.0, 0.0, 0.0), point(2.0, 0.0, 3.0));
    // 半径 0.5 的圆不经过两条轨道起点 (0,0,0)/(2,0,0)。
    let profile = circle_xy(point(1.0, 0.0, 0.0), 0.5);
    assert_eq!(
        error_code(sweep2(&profile, &rail1, &rail2, &SweepOptions::default())),
        "sweep2.closed-attachment"
    );
}

#[test]
fn sweep2_sweep1_only_options_are_rejected() {
    let profile = line(Point3::ORIGIN, point(1.0, 0.0, 0.0));
    let rail1 = line(Point3::ORIGIN, point(0.0, 0.0, 3.0));
    let rail2 = line(point(1.0, 0.0, 0.0), point(1.0, 0.0, 3.0));
    for options in [
        SweepOptions {
            up: Some(Vec3::Z),
            ..SweepOptions::default()
        },
        SweepOptions {
            twist: 0.1,
            ..SweepOptions::default()
        },
        SweepOptions {
            scale: 0.5,
            ..SweepOptions::default()
        },
    ] {
        assert_eq!(
            error_code(sweep2(&profile, &rail1, &rail2, &options)),
            "sweep2.option"
        );
    }
}

/* ───────────────────────── rail_revolve：径向缩放 / 扭转 ───────────────────────── */

#[test]
fn rail_revolve_radial_scale_partial_is_analytic_sector() {
    let profile = rect_xz(1.0, 1.0);
    // 轴向坐标恒为 1；径向 2 → 4 ⇒ k_r 从 1 线性到 2。
    let rail = line(point(2.0, 0.0, 1.0), point(4.0, 0.0, 1.0));
    let options = RailRevolveOptions {
        angle: FRAC_PI_2,
        radial_scale: true,
        ..RailRevolveOptions::default()
    };
    let brep = rail_revolve(&profile, &rail, Point3::ORIGIN, Vec3::Z, &options).expect("径向缩放");
    assert_watertight(&brep);
    // V = ∫₀^{π/2} ½·k_r(θ)²·1 dθ，k_r = 1 + θ/(π/2) ⇒ 7π/12。
    // 48 站直纹近似带来 <1e-3 的弧化误差。
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 7.0 * PI / 12.0, 1e-3, "径向缩放扇区体积");

    // 关掉 radial_scale（默认）时 rail 径向变化被忽略 ⇒ 1/4 圆柱 π/4。
    let plain = rail_revolve(
        &profile,
        &rail,
        Point3::ORIGIN,
        Vec3::Z,
        &RailRevolveOptions {
            angle: FRAC_PI_2,
            ..RailRevolveOptions::default()
        },
    )
    .expect("默认仅轴向缩放");
    let plain_volume = solid_volume(&plain, 1e-9).expect("体积");
    assert_close(plain_volume, PI / 4.0, 1e-3, "四分之一圆柱体积");
}

#[test]
fn rail_revolve_radial_scale_full_turn_waist_is_analytic() {
    let profile = rect_xz(1.0, 1.0);
    // 径向 2 → 1 → 2（k_r 1 → 0.5 → 1），轴向恒为 1；整周闭合。
    let rail = polyline(
        vec![
            point(2.0, 0.0, 1.0),
            point(1.0, 0.0, 1.0),
            point(2.0, 0.0, 1.0),
        ],
        false,
    );
    let options = RailRevolveOptions {
        radial_scale: true,
        ..RailRevolveOptions::default()
    };
    let brep =
        rail_revolve(&profile, &rail, Point3::ORIGIN, Vec3::Z, &options).expect("整周径向腰部");
    assert_watertight(&brep);
    assert_eq!(brep.faces.len(), 1, "整周旋转无端盖");
    // V = ∫₀^{2π} ½·k_r(θ)² dθ = π·∫₀¹ k_r(f)² df = π·(7/12)。
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 7.0 * PI / 12.0, 1e-2, "整周腰部体积");
}

#[test]
fn rail_revolve_twist_partial_extends_sector() {
    let profile = rect_xz(1.0, 1.0);
    // 恒定轴向/径向（radial_scale = false）：退化为普通圆柱，附加 45° 扭转。
    let rail = line(point(2.0, 0.0, 1.0), point(3.0, 0.0, 1.0));
    let options = RailRevolveOptions {
        angle: FRAC_PI_2,
        twist: std::f64::consts::FRAC_PI_4,
        ..RailRevolveOptions::default()
    };
    let brep = rail_revolve(&profile, &rail, Point3::ORIGIN, Vec3::Z, &options).expect("扭转扇区");
    assert_watertight(&brep);
    assert_eq!(brep.faces.len(), 3, "部分角度 + 两个端盖");
    // 实际扫掠角 3π/4：V = (3π/4)/(2π)·πr²h = 3π/8。
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 3.0 * PI / 8.0, 1e-3, "扭转扇区体积");
    // 末站端盖在 135° 平面：角点 (1, 0, 1) 旋转到 (−√2/2, √2/2, 1)。
    let half_sqrt_two = 2.0_f64.sqrt() / 2.0;
    let expected = point(-half_sqrt_two, half_sqrt_two, 1.0);
    let found = brep.curves.iter().any(|curve| match curve {
        Curve::Nurbs(nurbs) => nurbs
            .control_points
            .iter()
            .any(|point| point.approx_eq(expected, 1e-9)),
        _ => false,
    });
    assert!(found, "扭转后的端盖角点 {expected} 缺失");
}

#[test]
fn rail_revolve_partial_constant_scaling_is_sector() {
    // 部分角度 + 恒定缩放：不能用整周解析旋转曲面，走 NURBS 站网也应得到 1/4 圆柱。
    let profile = rect_xz(1.0, 2.0);
    let rail = line(point(2.0, 0.0, 1.0), point(3.0, 0.0, 1.0));
    let options = RailRevolveOptions {
        angle: FRAC_PI_2,
        ..RailRevolveOptions::default()
    };
    let brep =
        rail_revolve(&profile, &rail, Point3::ORIGIN, Vec3::Z, &options).expect("部分角度圆柱");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, PI * 2.0 / 4.0, 1e-3, "部分圆柱体积");
}

#[test]
fn rail_revolve_radial_cone_sector_volume() {
    let profile = triangle_xz(1.0, 2.0);
    let rail = line(point(2.0, 0.0, 1.0), point(4.0, 0.0, 1.0));
    let options = RailRevolveOptions {
        angle: FRAC_PI_2,
        radial_scale: true,
        ..RailRevolveOptions::default()
    };
    let brep =
        rail_revolve(&profile, &rail, Point3::ORIGIN, Vec3::Z, &options).expect("径向缩放圆锥");
    assert_watertight(&brep);
    // 圆锥截面绕轴的体积因子 ∫ r dA = R²H/6 = 1/3；
    // V = (1/3)·∫ k_r² dθ = (1/3)·(π/2)·(7/3) = 7π/18。
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 7.0 * PI / 18.0, 1e-3, "径向缩放圆锥体积");
}

#[test]
fn rail_revolve_twist_and_radial_errors() {
    let profile = rect_xz(1.0, 1.0);
    let rail = line(point(2.0, 0.0, 1.0), point(3.0, 0.0, 1.0));
    let axis = Vec3::Z;

    // 整周 + twist：接缝重叠。
    let full_twist = RailRevolveOptions {
        twist: 0.5,
        ..RailRevolveOptions::default()
    };
    assert_eq!(
        error_code(rail_revolve(
            &profile,
            &rail,
            Point3::ORIGIN,
            axis,
            &full_twist
        )),
        "rail-revolve.twist"
    );
    // angle + twist 超出 (0, 2π]。
    let negative = RailRevolveOptions {
        angle: FRAC_PI_2,
        twist: -PI,
        ..RailRevolveOptions::default()
    };
    assert_eq!(
        error_code(rail_revolve(
            &profile,
            &rail,
            Point3::ORIGIN,
            axis,
            &negative
        )),
        "rail-revolve.twist"
    );
    let non_finite = RailRevolveOptions {
        angle: FRAC_PI_2,
        twist: f64::NAN,
        ..RailRevolveOptions::default()
    };
    assert_eq!(
        error_code(rail_revolve(
            &profile,
            &rail,
            Point3::ORIGIN,
            axis,
            &non_finite
        )),
        "rail-revolve.twist"
    );

    // 径向缩放要求 rail 起点离轴：rail 起点在轴上。
    let on_axis = line(point(0.0, 0.0, 1.0), point(2.0, 0.0, 1.0));
    let radial = RailRevolveOptions {
        radial_scale: true,
        ..RailRevolveOptions::default()
    };
    assert_eq!(
        error_code(rail_revolve(
            &profile,
            &on_axis,
            Point3::ORIGIN,
            axis,
            &radial
        )),
        "rail-revolve.rail-radial"
    );
    // 整周径向缩放首末不一致。
    let rising = line(point(2.0, 0.0, 1.0), point(4.0, 0.0, 1.0));
    assert_eq!(
        error_code(rail_revolve(
            &profile,
            &rising,
            Point3::ORIGIN,
            axis,
            &radial
        )),
        "rail-revolve.seam"
    );
}

/* ───────────────────────── 性能 ───────────────────────── */

#[test]
fn sweep_m53_operations_are_fast() {
    use std::time::Instant;

    let torus_profile = circle_around(point(3.0, 0.0, 0.0), Vec3::Y, 0.5);
    let torus_rail = circle_xy(Point3::ORIGIN, 3.0);
    let sweep2_profile = cylinder_profile(1.0);
    let sweep2_rail1 = line(Point3::ORIGIN, point(0.0, 0.0, 4.0));
    let sweep2_rail2 = line(point(2.0, 0.0, 0.0), point(2.0, 0.0, 4.0));
    let radial_profile = rect_xz(1.0, 1.0);
    let radial_rail = line(point(2.0, 0.0, 1.0), point(4.0, 0.0, 1.0));
    let radial_options = RailRevolveOptions {
        angle: FRAC_PI_2,
        radial_scale: true,
        ..RailRevolveOptions::default()
    };
    let torus = sweep1(&torus_profile, &torus_rail, &SweepOptions::default()).unwrap();
    assert_watertight(&torus);
    let cyl = sweep2(
        &sweep2_profile,
        &sweep2_rail1,
        &sweep2_rail2,
        &SweepOptions::default(),
    )
    .unwrap();
    assert_watertight(&cyl);
    let radial = rail_revolve(
        &radial_profile,
        &radial_rail,
        Point3::ORIGIN,
        Vec3::Z,
        &radial_options,
    )
    .unwrap();
    assert_watertight(&radial);

    let iterations = 5;
    let measure = |label: &str, mut call: Box<dyn FnMut() -> Brep>| {
        let start = Instant::now();
        for _ in 0..iterations {
            let result = call();
            assert!(!result.faces.is_empty());
        }
        let per_call = start.elapsed().as_secs_f64() * 1000.0 / iterations as f64;
        if !cfg!(debug_assertions) {
            let threshold = 10.0;
            assert!(
                per_call < threshold,
                "{label} 平均 {per_call:.3} ms，超过 {threshold} ms"
            );
        }
        println!("{label}：{per_call:.3} ms/call（{iterations} 次平均）");
    };
    measure(
        "sweep1 环面（闭合圆轨道）",
        Box::new(|| sweep1(&torus_profile, &torus_rail, &SweepOptions::default()).unwrap()),
    );
    measure(
        "sweep2 闭合截面圆柱",
        Box::new(|| {
            sweep2(
                &sweep2_profile,
                &sweep2_rail1,
                &sweep2_rail2,
                &SweepOptions::default(),
            )
            .unwrap()
        }),
    );
    measure(
        "rail_revolve 径向缩放",
        Box::new(|| {
            rail_revolve(
                &radial_profile,
                &radial_rail,
                Point3::ORIGIN,
                Vec3::Z,
                &radial_options,
            )
            .unwrap()
        }),
    );
}
