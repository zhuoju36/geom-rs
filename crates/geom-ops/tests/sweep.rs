//! M4.4 sweep1 / sweep2 / rail revolve 测试。
//!
//! 精度断言优先对解析值：圆沿直线扫掠 = 圆柱（`πr²h` / `2πrh+2πr²`）；矩形沿
//! 圆弧扫掠 = 等截面管（体积 `A·L`，面积 = 周长·L + 两端盖）；rail revolve 在
//! 恒定轴向缩放下退化为普通旋转（圆柱 `πr²h`、圆锥 `πr²h/3`）。

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use geom_core::curve::{ArcCurve, Curve, LineCurve, PolylineCurve};
use geom_core::{Brep, Point3, Vec3};

use geom_ops::{
    edge_trim_counts, naked_edges, rail_revolve, solid_area, solid_volume, sweep1, sweep2,
    ClosedRailPolicy, RailRevolveOptions, SweepOptions,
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

/// XY 平面里的闭合圆（法向 z）。
fn circle_xy(center: Point3, radius: f64) -> Curve {
    arc(center, radius, Vec3::Z, Vec3::X, 0.0, TAU)
}

/// 垂直于轨道起点切向的矩形（用于圆弧轨道扫掠）。
fn rect_around(center: Point3, x_axis: Vec3, y_axis: Vec3, half_x: f64, half_y: f64) -> Curve {
    let corners = [
        center - x_axis * half_x - y_axis * half_y,
        center + x_axis * half_x - y_axis * half_y,
        center + x_axis * half_x + y_axis * half_y,
        center - x_axis * half_x + y_axis * half_y,
    ];
    polyline(corners.to_vec(), true)
}

/// XZ 平面里的闭合矩形（`x` 为径向、`z` 为轴向），绕 z 轴旋转用。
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

/// XZ 平面里的直角三角形（直角边在轴上）。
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
    assert!(brep.flags.closed && brep.flags.solid);
}

fn assert_open_surface(brep: &Brep) {
    brep.validate().expect("Brep::validate 必须通过");
    assert!(!brep.flags.closed && !brep.flags.solid);
    assert_eq!(brep.counts().faces, 1);
    assert_eq!(brep.trims.len(), 4);
}

fn error_code(result: geom_ops::OpsResult<Brep>) -> &'static str {
    match result {
        Ok(brep) => panic!("期望错误，实际成功：faces={}", brep.faces.len()),
        Err(error) => error.code,
    }
}

/* ───────────────────────── sweep1 ───────────────────────── */

#[test]
fn sweep1_circle_along_line_is_cylinder() {
    let profile = circle_xy(Point3::ORIGIN, 2.0);
    let rail = line(Point3::ORIGIN, point(0.0, 0.0, 3.0));
    let brep = sweep1(&profile, &rail, &SweepOptions::default()).expect("圆柱扫掠");
    assert_watertight(&brep);
    assert_eq!(brep.counts().faces, 3);
    assert_eq!(brep.shells.len(), 1);
    assert_eq!(brep.shells[0].faces.len(), 3);
    // 圆柱：V = πr²h = 12π；A = 2πrh + 2πr² = 12π + 8π = 20π。
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, PI * 4.0 * 3.0, 1e-6, "圆柱体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    // 侧面是有理 NURBS：面面积走 UV 三角 Gauss（M4.1 既有口径），相对误差 ~1e-4。
    assert_close(area, PI * (2.0 * 2.0 * 3.0 + 2.0 * 4.0), 5e-3, "圆柱面积");
}

#[test]
fn sweep1_rect_along_arc_is_constant_section_tube() {
    let radius = 5.0;
    let rail = arc(Point3::ORIGIN, radius, Vec3::Z, Vec3::X, 0.0, FRAC_PI_2);
    // 起点切向 +Y，截面在 XZ 平面：1 × 0.5 的矩形。
    let profile = rect_around(point(radius, 0.0, 0.0), Vec3::X, Vec3::Z, 0.5, 0.25);
    let brep = sweep1(&profile, &rail, &SweepOptions::default()).expect("圆弧管扫掠");
    assert_watertight(&brep);
    let length = radius * FRAC_PI_2;
    // 等截面管：体积 = 截面面积 × 弧长；面积 = 周长 × 弧长 + 2 个端盖。
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 0.5 * length, 2e-3, "圆弧管体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, 3.0 * length + 2.0 * 0.5, 2e-2, "圆弧管面积");
}

#[test]
fn sweep1_open_profile_gives_surface() {
    let profile = line(Point3::ORIGIN, point(1.0, 0.0, 0.0));
    let rail = line(Point3::ORIGIN, point(0.0, 0.0, 2.0));
    let brep = sweep1(&profile, &rail, &SweepOptions::default()).expect("开放扫掠曲面");
    assert_open_surface(&brep);
    // 结果恰好是 XZ 平面上的 1 × 2 矩形。
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, 2.0, 1e-9, "开放扫掠面积");
    assert!(!naked_edges(&brep).is_empty(), "开放曲面应有裸边");
}

#[test]
fn sweep1_user_up_vector_matches_parallel_transport_on_straight_rail() {
    let profile = circle_xy(point(1.0, 0.0, 0.0), 1.0);
    let rail = line(point(1.0, 0.0, 0.0), point(1.0, 0.0, 2.0));
    let options = SweepOptions {
        up: Some(Vec3::X),
        ..SweepOptions::default()
    };
    let brep = sweep1(&profile, &rail, &options).expect("up 模式圆柱");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, PI * 2.0, 1e-6, "up 模式体积");
}

#[test]
fn sweep1_rejects_errors() {
    let circle = circle_xy(Point3::ORIGIN, 1.0);
    let options = SweepOptions::default();

    // 闭合轨道：默认 Auto 已支持（M5.3）；显式 Reject 保留 M4.4 的错误行为。
    let closed_rail = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
            point(0.0, 2.0, 0.0),
        ],
        true,
    );
    let reject_options = SweepOptions {
        closed: ClosedRailPolicy::Reject,
        ..SweepOptions::default()
    };
    assert_eq!(
        error_code(sweep1(&circle, &closed_rail, &reject_options)),
        "sweep.closed-rail"
    );

    // 90° 尖角轨道。
    let sharp = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(0.0, 0.0, 2.0),
            point(2.0, 0.0, 2.0),
        ],
        false,
    );
    assert_eq!(
        error_code(sweep1(&circle, &sharp, &options)),
        "sweep.sharp-corner"
    );

    // 切向退化（折线首段长度为 0）。
    let degenerate = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(0.0, 0.0, 0.0),
            point(0.0, 0.0, 2.0),
        ],
        false,
    );
    assert_eq!(
        error_code(sweep1(&circle, &degenerate, &options)),
        "sweep.degenerate-frame"
    );

    // up 与切向平行。
    let straight = line(Point3::ORIGIN, point(0.0, 0.0, 2.0));
    let parallel_up = SweepOptions {
        up: Some(Vec3::Z),
        ..SweepOptions::default()
    };
    assert_eq!(
        error_code(sweep1(&circle, &straight, &parallel_up)),
        "sweep.degenerate-frame"
    );

    // 半径 2 的截面绕半径 1 的圆弧扫掠：越过曲率中心。
    let tight_rail = arc(Point3::ORIGIN, 1.0, Vec3::Z, Vec3::X, 0.0, FRAC_PI_2);
    let big_profile = rect_around(point(1.0, 0.0, 0.0), Vec3::X, Vec3::Z, 2.0, 0.2);
    assert_eq!(
        error_code(sweep1(&big_profile, &tight_rail, &options)),
        "sweep.self-intersection"
    );

    // 非平面闭合轮廓。
    let non_planar = polyline(
        vec![
            point(0.0, 0.0, 0.0),
            point(1.0, 0.0, 0.0),
            point(1.0, 1.0, 0.5),
            point(0.0, 1.0, 0.0),
        ],
        true,
    );
    assert_eq!(
        error_code(sweep1(&non_planar, &straight, &options)),
        "profile.non-planar"
    );
}

/* ───────────────────────── sweep2 ───────────────────────── */

#[test]
fn sweep2_parallel_straight_rails_is_flat_rectangle() {
    let profile = line(Point3::ORIGIN, point(2.0, 0.0, 0.0));
    let rail1 = line(Point3::ORIGIN, point(0.0, 0.0, 4.0));
    let rail2 = line(point(2.0, 0.0, 0.0), point(2.0, 0.0, 4.0));
    let brep = sweep2(&profile, &rail1, &rail2, &SweepOptions::default()).expect("双轨扫掠");
    assert_open_surface(&brep);
    // 两轨平行 ⇒ 扫掠是 XZ 平面上的 2 × 4 矩形。
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, 8.0, 1e-9, "双轨扫掠面积");
    let corners = [
        point(0.0, 0.0, 0.0),
        point(2.0, 0.0, 0.0),
        point(0.0, 0.0, 4.0),
        point(2.0, 0.0, 4.0),
    ];
    for corner in corners {
        assert!(
            brep.vertices
                .iter()
                .any(|vertex| vertex.point.approx_eq(corner, 1e-9)),
            "缺少角点 {corner}"
        );
    }
}

#[test]
fn sweep2_endpoints_follow_both_rails() {
    let profile = line(Point3::ORIGIN, point(2.0, 0.0, 0.0));
    // rail1 起点 (0,0,0)：圆心 (0,2,0)、半径 2 的四分之一圆弧。
    let rail1 = arc(point(0.0, 2.0, 0.0), 2.0, Vec3::Z, Vec3::X, -FRAC_PI_2, 0.0);
    // rail2 起点必须贴合 profile 终点 (2,0,0)。
    let rail2 = line(point(2.0, 0.0, 0.0), point(2.0, 0.0, 3.0));
    let brep = sweep2(&profile, &rail1, &rail2, &SweepOptions::default()).expect("曲直双轨");
    brep.validate().expect("validate");
    assert!(!brep.flags.closed);
    // 两个起点站与两个终点站都在 vertices 里。
    let corners = [
        point(0.0, 0.0, 0.0),
        point(2.0, 0.0, 0.0),
        point(2.0, 2.0, 0.0),
        point(2.0, 0.0, 3.0),
    ];
    for corner in corners {
        assert!(
            brep.vertices
                .iter()
                .any(|vertex| vertex.point.approx_eq(corner, 1e-6)),
            "缺少端点 {corner}"
        );
    }
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert!(area > 1.0, "面积应大于 0，实际 {area}");
}

#[test]
fn sweep2_rejects_errors() {
    let profile = line(Point3::ORIGIN, point(1.0, 0.0, 0.0));
    let rail1 = line(Point3::ORIGIN, point(0.0, 0.0, 4.0));
    let options = SweepOptions::default();

    // 端点不贴合第二条轨道。
    let detached = line(point(3.0, 0.0, 0.0), point(3.0, 0.0, 4.0));
    assert_eq!(
        error_code(sweep2(&profile, &rail1, &detached, &options)),
        "sweep2.attachment"
    );

    // 闭合截面必须经过两条轨道起点（M5.3）：圆不过 (1,0,0) ⇒ 贴合错误。
    let circle = circle_xy(Point3::ORIGIN, 1.0);
    let rail2 = line(point(1.0, 0.0, 0.0), point(1.0, 0.0, 4.0));
    assert_eq!(
        error_code(sweep2(&circle, &rail1, &rail2, &options)),
        "sweep2.closed-attachment"
    );

    // 两轨在末站相交 ⇒ 弦长退化。
    let crossing = line(point(1.0, 0.0, 0.0), point(0.0, 0.0, 4.0));
    assert_eq!(
        error_code(sweep2(&profile, &rail1, &crossing, &options)),
        "sweep2.degenerate"
    );
}

/* ───────────────────────── rail revolve ───────────────────────── */

fn constant_axial_rail(radius: f64, axial: f64) -> Curve {
    line(point(radius, 0.0, axial), point(radius + 1.0, 0.0, axial))
}

#[test]
fn rail_revolve_constant_rail_is_cylinder() {
    let profile = rect_xz(1.0, 2.0);
    let rail = constant_axial_rail(2.0, 1.0);
    let brep = rail_revolve(
        &profile,
        &rail,
        Point3::ORIGIN,
        Vec3::Z,
        &RailRevolveOptions::default(),
    )
    .expect("恒定轴向缩放的轨道旋转");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, PI * 1.0 * 2.0, 1e-6, "轨道旋转圆柱体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(
        area,
        PI * (2.0 * 1.0 * 2.0 + 2.0 * 1.0),
        1e-6,
        "轨道旋转圆柱面积",
    );
}

#[test]
fn rail_revolve_constant_rail_is_cone() {
    let profile = triangle_xz(1.0, 2.0);
    let rail = constant_axial_rail(3.0, 1.0);
    let brep = rail_revolve(
        &profile,
        &rail,
        Point3::ORIGIN,
        Vec3::Z,
        &RailRevolveOptions::default(),
    )
    .expect("轨道旋转圆锥");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, PI * 2.0 / 3.0, 1e-6, "圆锥体积");
    let slant = (1.0_f64 + 4.0).sqrt();
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, PI * slant + PI, 1e-6, "圆锥面积");
}

#[test]
fn rail_revolve_partial_angle_with_axial_scaling() {
    let profile = rect_xz(1.0, 1.0);
    // rail 轴向坐标 1 → 2：沿轴放大 2 倍（部分角度，接缝不要求闭合）。
    let rail = line(point(2.0, 0.0, 1.0), point(2.0, 0.0, 2.0));
    let options = RailRevolveOptions {
        angle: FRAC_PI_2,
        ..RailRevolveOptions::default()
    };
    let brep =
        rail_revolve(&profile, &rail, Point3::ORIGIN, Vec3::Z, &options).expect("部分角度轴向缩放");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    // 圆柱坐标积分：∫_0^{π/2} (1/2) * (1 + θ/(π/2)) dθ = 3π/8（采样曲面近似误差 < 1e-3）。
    assert_close(volume, 3.0 * PI / 8.0, 1e-3, "部分角度轴向缩放体积");
    // 端盖仍在两个旋转角平面上。
    assert_eq!(brep.counts().faces, 3);
}

#[test]
fn rail_revolve_waist_full_turn_closes() {
    let profile = rect_xz(1.0, 2.0);
    // 整周 rail 回到同一轴向坐标：中间缩放到 0.5 形成「腰」。
    let rail = polyline(
        vec![
            point(2.0, 0.0, 1.0),
            point(2.0, 0.0, 0.5),
            point(2.0, 0.0, 1.0),
        ],
        false,
    );
    let brep = rail_revolve(
        &profile,
        &rail,
        Point3::ORIGIN,
        Vec3::Z,
        &RailRevolveOptions::default(),
    )
    .expect("整周腰部旋转");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    // 腰部把轴向尺寸压到 0.5，体积应小于直圆柱 2π。
    assert!(
        volume > 0.0 && volume < PI * 2.0,
        "腰部体积应在 (0, 2π) 内，实际 {volume}"
    );
    assert_eq!(brep.counts().faces, 1);
}

#[test]
fn rail_revolve_rejects_errors() {
    let profile = rect_xz(1.0, 2.0);
    let options = RailRevolveOptions::default();

    // rail 起点轴向坐标为 0。
    let zero_rail = line(point(2.0, 0.0, 0.0), point(3.0, 0.0, 0.0));
    assert_eq!(
        error_code(rail_revolve(
            &profile,
            &zero_rail,
            Point3::ORIGIN,
            Vec3::Z,
            &options
        )),
        "rail-revolve.rail-axial"
    );

    // 整周但 rail 首末轴向缩放不一致。
    let rising_rail = line(point(2.0, 0.0, 1.0), point(2.0, 0.0, 2.0));
    assert_eq!(
        error_code(rail_revolve(
            &profile,
            &rising_rail,
            Point3::ORIGIN,
            Vec3::Z,
            &options
        )),
        "rail-revolve.seam"
    );

    // profile 与轴不共面（把 profile 平移到 y = 1）。
    let shifted = polyline(
        vec![
            point(0.0, 1.0, 0.0),
            point(1.0, 1.0, 0.0),
            point(1.0, 1.0, 2.0),
            point(0.0, 1.0, 2.0),
        ],
        true,
    );
    let constant = constant_axial_rail(4.0, 1.0);
    assert_eq!(
        error_code(rail_revolve(
            &shifted,
            &constant,
            Point3::ORIGIN,
            Vec3::Z,
            &options
        )),
        "rail-revolve.coplanar"
    );

    // 非法角度。
    let bad_angle = RailRevolveOptions {
        angle: 0.0,
        ..RailRevolveOptions::default()
    };
    assert_eq!(
        error_code(rail_revolve(
            &profile,
            &constant,
            Point3::ORIGIN,
            Vec3::Z,
            &bad_angle
        )),
        "rail-revolve.angle"
    );
}

/* ───────────────────────── 性能 ───────────────────────── */

#[test]
fn sweep_operations_are_fast() {
    use std::time::Instant;

    let profile = circle_xy(Point3::ORIGIN, 2.0);
    let rail = line(Point3::ORIGIN, point(0.0, 0.0, 3.0));
    let arc_rail = arc(Point3::ORIGIN, 5.0, Vec3::Z, Vec3::X, 0.0, FRAC_PI_2);
    let arc_profile = rect_around(point(5.0, 0.0, 0.0), Vec3::X, Vec3::Z, 0.5, 0.25);
    let revolve_profile = rect_xz(1.0, 2.0);
    let revolve_rail = line(point(2.0, 0.0, 1.0), point(3.0, 0.0, 1.0));
    let revolve_options = RailRevolveOptions::default();
    let initial = sweep1(&profile, &rail, &SweepOptions::default()).unwrap();
    assert_watertight(&initial);
    let initial_arc = sweep1(&arc_profile, &arc_rail, &SweepOptions::default()).unwrap();
    assert_watertight(&initial_arc);
    let initial_revolve = rail_revolve(
        &revolve_profile,
        &revolve_rail,
        Point3::ORIGIN,
        Vec3::Z,
        &revolve_options,
    )
    .unwrap();
    assert_watertight(&initial_revolve);

    let iterations = 10;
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
        "sweep1 圆沿直线（圆柱）",
        Box::new(|| sweep1(&profile, &rail, &SweepOptions::default()).unwrap()),
    );
    measure(
        "sweep1 矩形沿圆弧",
        Box::new(|| sweep1(&arc_profile, &arc_rail, &SweepOptions::default()).unwrap()),
    );
    measure(
        "rail_revolve 恒定轴向（圆柱）",
        Box::new(|| {
            rail_revolve(
                &revolve_profile,
                &revolve_rail,
                Point3::ORIGIN,
                Vec3::Z,
                &revolve_options,
            )
            .unwrap()
        }),
    );
}
