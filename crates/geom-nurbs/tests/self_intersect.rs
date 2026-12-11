//! P5 曲线自交检测测试。
//!
//! 约定：几何期望值尽量取解析值（8 字形交点在原点、圆/波浪无自交），参数断言
//! 只要求 `a < b` 与坐标误差；性能测试按 debug/release 分别给预算，参考
//! `tests/curve_surface.rs` 的 `perf` 写法。

use std::f64::consts::TAU;
use std::time::Instant;

use geom_core::{Curve, NurbsCurve, Point3, PolylineCurve};

use geom_nurbs::{curve_self_intersections, evaluate, interpolate_points, SelfIntersectOptions};

/* ───────────────────────────── 构造器 ───────────────────────────── */

/// 标准 4 段有理二次整圆（参数域 0..4，周期）。
fn rational_circle(radius: f64) -> NurbsCurve {
    let weight = std::f64::consts::FRAC_PI_4.cos(); // √2/2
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
        weights: vec![1.0, weight, 1.0, weight, 1.0, weight, 1.0, weight, 1.0],
        rational: true,
        closed: true,
        periodic: true,
    }
}

/// Gerono 双纽线（8 字形）：`(cos t, sin(2t)/2)`，`t = π/2` 与 `3π/2` 都在原点。
/// 采样点包含这两个参数，因此周期插值样条**精确**经过原点两次。
fn figure_eight() -> NurbsCurve {
    let count = 256usize;
    let points: Vec<Point3> = (0..count)
        .map(|index| {
            let t = TAU * index as f64 / count as f64;
            Point3::new(t.cos(), 0.5 * (2.0 * t).sin(), 0.0)
        })
        .collect();
    interpolate_points(&points, true).expect("8 字形周期插值应成功")
}

/// 闭合波浪曲线 `r(θ) = 1 + 0.05·cos(5θ)`：光滑、无自交。
fn closed_wavy() -> NurbsCurve {
    let count = 200usize;
    let points: Vec<Point3> = (0..count)
        .map(|index| {
            let theta = TAU * index as f64 / count as f64;
            let radius = 1.0 + 0.05 * (5.0 * theta).cos();
            Point3::new(radius * theta.cos(), radius * theta.sin(), 0.0)
        })
        .collect();
    interpolate_points(&points, true).expect("闭合波浪曲线插值应成功")
}

/// 相切自触曲线（五次 Bézier，参数 `u ∈ [0, 1]`）：
///
/// 取参数曲线 `x(t) = t²`、`y(t) = t⁵ - 2t³ + t`，`t = -1.5 + 3u`。
/// 因为 `x` 是偶函数、`y` 是奇函数，`t = ±1` 映射到同一点 `(1, 0)`；又
/// `y'(±1) = 5t⁴ - 6t² + 1 = 0`，两处切向都水平——正是**相切自触**。
/// 控制点由幂基转 Bézier 基精确得到。
fn tangent_self_touch() -> NurbsCurve {
    let x = [
        9.0 / 4.0,
        9.0 / 20.0,
        -9.0 / 20.0,
        -9.0 / 20.0,
        9.0 / 20.0,
        9.0 / 4.0,
    ];
    let y = [
        -75.0 / 32.0,
        171.0 / 32.0,
        -1479.0 / 160.0,
        1479.0 / 160.0,
        -171.0 / 32.0,
        75.0 / 32.0,
    ];
    let control_points = x
        .iter()
        .zip(y.iter())
        .map(|(x, y)| Point3::new(*x, *y, 0.0))
        .collect();
    NurbsCurve {
        reversed: false,
        degree: 5,
        knots: vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        control_points,
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    }
}

fn polyline_curve(points: Vec<Point3>, closed: bool) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points,
        closed,
    })
}

fn options() -> SelfIntersectOptions {
    SelfIntersectOptions::default()
}

/* ───────────────────────────── 8 字形 ───────────────────────────── */

#[test]
fn figure_eight_has_exactly_one_transverse_self_intersection_at_origin() {
    let curve = figure_eight();
    let report =
        curve_self_intersections(&Curve::Nurbs(curve.clone()), &options()).expect("自交检测应成功");

    assert_eq!(
        report.points.len(),
        1,
        "8 字形应恰好一个自交点，实际 {:#?}",
        report.points
    );
    let hit = report.points[0];
    assert!(
        hit.parameter_a < hit.parameter_b,
        "参数应满足 a < b：{} vs {}",
        hit.parameter_a,
        hit.parameter_b
    );
    assert!(hit.transverse, "8 字形交点是横截的");

    let point_a = evaluate(&curve, hit.parameter_a).unwrap();
    let point_b = evaluate(&curve, hit.parameter_b).unwrap();
    assert!(
        point_a.distance_to(Point3::ORIGIN) <= 1e-9,
        "交点坐标应在原点，实际 {point_a:?}（误差 {:e}）",
        point_a.distance_to(Point3::ORIGIN)
    );
    assert!(point_b.distance_to(point_a) <= 1e-9);
    assert!(
        report.warnings.is_empty(),
        "横截自交不应有 warning：{:?}",
        report.warnings
    );
}

/* ───────────────────────────── 圆 / 波浪 ───────────────────────────── */

#[test]
fn closed_circle_has_no_self_intersection() {
    let curve = Curve::Nurbs(rational_circle(2.0));
    let report = curve_self_intersections(&curve, &options()).expect("自交检测应成功");
    assert!(
        report.points.is_empty(),
        "圆不应有自交点，实际 {:?}",
        report.points
    );
    assert!(report.warnings.is_empty(), "{:?}", report.warnings);
}

#[test]
fn closed_wavy_curve_has_no_self_intersection() {
    let curve = Curve::Nurbs(closed_wavy());
    let report = curve_self_intersections(&curve, &options()).expect("自交检测应成功");
    assert!(
        report.points.is_empty(),
        "闭合波浪曲线不应有自交点，实际 {:?}",
        report.points
    );
    assert!(report.warnings.is_empty(), "{:?}", report.warnings);
}

/* ───────────────────────────── 相切自触 ───────────────────────────── */

#[test]
fn tangent_self_touch_is_flagged_transverse_false_with_warning() {
    let curve = tangent_self_touch();
    let report =
        curve_self_intersections(&Curve::Nurbs(curve), &options()).expect("自交检测应成功");

    assert_eq!(
        report.points.len(),
        1,
        "相切自触应恰好一个点，实际 {:#?}",
        report.points
    );
    let hit = report.points[0];
    assert!(
        !hit.transverse,
        "相切自触必须标 transverse=false，实际 {hit:?}"
    );
    assert!(hit.parameter_a < hit.parameter_b);
    // 相切点按残差 `tolerance = 1e-9` 接受；相切处两分支只以二次量分离，
    // 因此参数/坐标残差到 `sqrt(tolerance)` 量级，这里按 1e-6 断言。
    assert!(
        hit.point.distance_to(Point3::new(1.0, 0.0, 0.0)) <= 1e-6,
        "相切点应在 (1, 0, 0)，实际 {:?}",
        hit.point
    );
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.contains("相切")),
        "应有相切 warning：{:?}",
        report.warnings
    );
}

/* ───────────────────────────── 接缝 ───────────────────────────── */

#[test]
fn closed_seam_parameter_zero_and_one_is_not_self_intersection() {
    // 闭合折线三角形：参数 0 与 1 都在 (0, 0)，但接缝不算自交。
    let curve = polyline_curve(
        vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(0.0, 2.0, 0.0),
        ],
        true,
    );
    let report = curve_self_intersections(&curve, &options()).expect("自交检测应成功");
    assert!(
        report.points.is_empty(),
        "闭环接缝不应报自交，实际 {:?}",
        report.points
    );
}

/* ───────────────────────────── 重合区间 ───────────────────────────── */

#[test]
fn overlapping_interval_reports_warning_without_infinite_points() {
    // 先沿 x 轴 0 → 3，绕一个小竖段回到 x 轴，再沿 x 轴 3 → -1：
    // 第 0 段与第 3 段沿 x 轴 [0, 3] 完全重合（非相邻段对）。
    let curve = polyline_curve(
        vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
            Point3::new(3.0, 1.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
            Point3::new(-1.0, 0.0, 0.0),
        ],
        false,
    );
    let report = curve_self_intersections(&curve, &options()).expect("自交检测应成功");
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.contains("重合")),
        "重合区间应给 warning：{:?}",
        report.warnings
    );
    assert!(
        report.points.len() <= 2,
        "重合区间不应伪造大量交点，实际 {} 个：{:?}",
        report.points.len(),
        report.points
    );
}

/* ───────────────────────────── 性能 ───────────────────────────── */

#[test]
fn ten_thousand_point_curve_is_fast() {
    // 10 000 条折线段的波浪曲线：x ∈ [0, 200]，波长 20，振幅 5，无自交。
    let count = 10_000usize;
    let points: Vec<Point3> = (0..=count)
        .map(|index| {
            let x = 200.0 * index as f64 / count as f64;
            let y = 5.0 * (TAU * x / 20.0).sin();
            Point3::new(x, y, 0.0)
        })
        .collect();
    let curve = polyline_curve(points, false);

    let start = Instant::now();
    let report = curve_self_intersections(&curve, &options()).expect("自交检测应成功");
    let elapsed = start.elapsed();
    assert!(
        report.points.is_empty(),
        "波浪曲线不应有自交点，实际 {} 个",
        report.points.len()
    );
    println!("perf(10k points): elapsed = {:?}", elapsed);

    // 与仓库现有性能测试一致：debug 构建给更宽预算，release 断言 50 ms。
    let budget = if cfg!(debug_assertions) { 2.0 } else { 0.05 };
    assert!(
        elapsed.as_secs_f64() < budget,
        "10k 点自交检测耗时 {elapsed:?} 超过 {budget} s"
    );
}

/* ───────────────────────────── 选项/错误 ───────────────────────────── */

#[test]
fn invalid_tolerance_is_rejected() {
    let curve = Curve::Nurbs(rational_circle(1.0));
    for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let error = curve_self_intersections(&curve, &SelfIntersectOptions { tolerance })
            .expect_err("非法容差应报错");
        assert_eq!(error.code, "self-intersect.tolerance", "{error}");
    }
}
