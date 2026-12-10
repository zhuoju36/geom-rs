//! P0 统一求交出口测试：`curve_curve_report` / `curve_surface_report` /
//! `surface_surface_report` 与旧函数逐一对拍。
//!
//! 对拍约定：适配器只做类型搬运，因此旧/新输出的**数量必须相等、坐标必须
//! 逐位相等**（`Point3` 的 `PartialEq` 是逐字段精确比较）；参数与
//! `transverse` 同样逐位比较。这是"不改行为"的直接证据，容忍误差不参与
//! 新旧对比（只在解析期望值上使用 1e-7 量级容差）。

use std::f64::consts::PI;

use geom_core::curve::{ArcCurve, Curve, LineCurve, NurbsCurve};
use geom_core::surface::{PlaneSurface, SphereSurface, Surface};
use geom_core::{Point3, Vec3};

use geom_nurbs::intersect_types::{
    curve_curve_report, curve_surface_report, surface_surface_report, IntersectionPoint,
};
use geom_nurbs::{
    intersect_curve_surface, intersect_curve_surface_report, intersect_curves,
    intersect_surface_surface, IntersectOptions, IntersectionOptions, SsOptions,
};

/* ───────────────────────────── 构造器 ───────────────────────────── */

/// 标准 4 段有理二次整圆（参数域 0..4），与 `tests/numeric.rs` 同一构造。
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

fn line_curve(start: Point3, end: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start,
        end,
    })
}

fn arc_curve(center: Point3, radius: f64, normal: Vec3, x_axis: Vec3, a: f64, b: f64) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center,
        radius,
        normal,
        x_axis,
        start_angle: a,
        end_angle: b,
    })
}

fn plane(origin: Point3, normal: Vec3, x_axis: Vec3) -> Surface {
    Surface::Plane(PlaneSurface {
        origin,
        normal,
        x_axis,
    })
}

fn xy_plane(z: f64) -> Surface {
    plane(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X)
}

fn sphere(center: Point3, radius: f64) -> Surface {
    Surface::Sphere(SphereSurface { center, radius })
}

fn curve_surface_options() -> IntersectOptions {
    IntersectOptions {
        tolerance: 1e-9,
        ..IntersectOptions::default()
    }
}

fn curve_curve_options() -> IntersectionOptions {
    IntersectionOptions {
        tolerance: 1e-9,
        polyline_chord_tolerance: 1e-4,
        ..IntersectionOptions::default()
    }
}

/* ───────────────────────── 曲线-曲线 ───────────────────────── */

#[test]
fn curve_curve_report_two_equal_circles_matches_legacy() {
    // 两个等半径圆（r = 2），圆心距 2 → 交点 (1, ±√3, 0)。
    let first = rational_circle(2.0);
    let mut second = rational_circle(2.0);
    for point in &mut second.control_points {
        point.x += 2.0;
    }
    let options = curve_curve_options();

    let legacy = intersect_curves(&first, &second, options).expect("旧曲线-曲线求交应成功");
    let report = curve_curve_report(&first, &second, options);

    assert_eq!(legacy.len(), 2, "旧输出应有两个交点：{legacy:?}");
    assert_eq!(report.points.len(), legacy.len(), "点数必须与旧输出一致");
    assert!(report.curves.is_empty(), "曲线-曲线不产生交线");
    assert!(
        report.warnings.is_empty(),
        "warnings = {:?}",
        report.warnings
    );

    let expected_y = 3.0f64.sqrt();
    for (index, (new, old)) in report.points.iter().zip(legacy.iter()).enumerate() {
        // 逐位相等：适配器直接搬运旧字段，不做任何数值加工。
        assert_eq!(new.point, old.point_a, "第 {index} 个交点坐标必须逐位相等");
        assert_eq!(new.parameter_a, old.u, "第 {index} 个交点 u 参数必须相等");
        assert_eq!(new.parameter_b, old.v, "第 {index} 个交点 v 参数必须相等");
        assert!(
            new.parameter_a.is_finite() && new.parameter_b.is_finite(),
            "参数必须有限：{new:?}"
        );
        assert!(new.transverse, "旧输出无相切判定，契约填 true");
        // 独立的解析期望值校验（不是新旧对比）。
        assert!((new.point.x - 1.0).abs() < 1e-7, "x = {}", new.point.x);
        assert!(
            (new.point.y.abs() - expected_y).abs() < 1e-7,
            "y = {}，期望 ±{expected_y}",
            new.point.y
        );
    }
}

/* ───────────────────────── 曲线-曲面 ───────────────────────── */

/// 旧/新曲线-曲面输出逐点对拍：数量、坐标、参数、`transverse`、warning 全等。
fn assert_curve_surface_matches_legacy(curve: &Curve, surface: &Surface) -> Vec<IntersectionPoint> {
    let options = curve_surface_options();
    let legacy = intersect_curve_surface(curve, surface, &options).expect("旧曲线-曲面求交应成功");
    let legacy_report = intersect_curve_surface_report(curve, surface, &options)
        .expect("旧曲线-曲面求交报告应成功");
    let report = curve_surface_report(curve, surface, &options);

    assert_eq!(report.points.len(), legacy.len(), "点数必须与旧输出一致");
    assert_eq!(
        report.points.len(),
        legacy_report.hits.len(),
        "点数必须与旧报告一致"
    );
    assert!(report.curves.is_empty(), "曲线-曲面不产生交线");
    assert_eq!(
        report.warnings, legacy_report.warnings,
        "warning 必须原样收集"
    );

    for (index, (new, old)) in report.points.iter().zip(legacy.iter()).enumerate() {
        assert_eq!(new.point, old.point, "第 {index} 个交点坐标必须逐位相等");
        assert_eq!(new.parameter_a, old.t, "第 {index} 个交点 t 必须相等");
        assert_eq!(new.parameter_b, old.u, "第 {index} 个交点 u 必须相等");
        assert_eq!(
            new.transverse, old.transverse,
            "第 {index} 个交点 transverse 必须相等"
        );
    }
    report.points
}

#[test]
fn curve_surface_report_half_circle_and_line_match_legacy() {
    // 半圆：XY 平面内 r = 2、扫角 0..π；与平面 x = 0 相交于 (0, 2, 0)。
    let half_circle = arc_curve(Point3::ORIGIN, 2.0, Vec3::Z, Vec3::X, 0.0, PI);
    let x_zero = plane(Point3::ORIGIN, Vec3::X, Vec3::Y);
    let arc_points = assert_curve_surface_matches_legacy(&half_circle, &x_zero);
    assert_eq!(arc_points.len(), 1, "半圆与 x=0 平面应恰有 1 个交点");
    assert!((arc_points[0].point.x).abs() < 1e-10);
    assert!((arc_points[0].point.y - 2.0).abs() < 1e-10);
    assert!((arc_points[0].point.z).abs() < 1e-10);

    // 直线：z 从 -1 到 1，与 z = 0 平面相交于 (0.2, 0.3, 0)。
    let line = line_curve(Point3::new(0.2, 0.3, -1.0), Point3::new(0.2, 0.3, 1.0));
    let line_points = assert_curve_surface_matches_legacy(&line, &xy_plane(0.0));
    assert_eq!(line_points.len(), 1);
    assert!(line_points[0]
        .point
        .approx_eq(Point3::new(0.2, 0.3, 0.0), 1e-10));
    assert!(line_points[0].transverse);
}

#[test]
fn curve_surface_report_collects_legacy_warnings() {
    // 共面直线：旧实现只给 "重合" warning、不给伪交点；新报告必须一致。
    let line = line_curve(Point3::new(-1.0, -2.0, 0.0), Point3::new(1.0, 0.5, 0.0));
    let options = curve_surface_options();
    let legacy =
        intersect_curve_surface_report(&line, &xy_plane(0.0), &options).expect("共面直线不应报错");
    let report = curve_surface_report(&line, &xy_plane(0.0), &options);

    assert!(
        report.points.is_empty(),
        "不应伪造交点：{:?}",
        report.points
    );
    assert_eq!(report.warnings, legacy.warnings);
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.contains("重合")),
        "warnings = {:?}",
        report.warnings
    );
}

/* ───────────────────────── 曲面-曲面 ───────────────────────── */

#[test]
fn surface_surface_report_plane_plane_is_one_open_line() {
    let first = plane(Point3::ORIGIN, Vec3::X, Vec3::Y); // x = 0
    let second = xy_plane(1.0); // z = 1
    let options = SsOptions::default();

    let legacy = intersect_surface_surface(&first, &second, &options);
    let report = surface_surface_report(&first, &second, &options);

    assert_eq!(legacy.curves.len(), 1, "旧输出应恰有 1 条交线");
    assert_eq!(report.curves.len(), 1, "新输出应恰有 1 条交线");
    assert!(report.points.is_empty(), "曲面-曲面只出一维交线");

    let new_curve = &report.curves[0];
    let old_curve = &legacy.curves[0];
    assert!(!new_curve.closed, "plane-plane 交线是开直线");
    assert!(!new_curve.approximate, "plane-plane 是闭式解");
    assert_eq!(new_curve.analytic, Some("line"));
    assert_eq!(new_curve.provenance, None, "适配器不臆造来源下标");
    // 逐位相等：old.point_list() 是旧点列的精确副本。
    assert_eq!(new_curve.points, old_curve.point_list());
    assert_eq!(report.warnings, legacy.warnings);
    assert!(new_curve.points.len() >= 2, "直线至少两个采样点");
}

#[test]
fn surface_surface_report_plane_sphere_is_one_closed_circle() {
    let ball = sphere(Point3::ORIGIN, 2.0);
    let cutting = xy_plane(1.0); // 交圆半径 √(4-1) = √3
    let options = SsOptions::default();

    let legacy = intersect_surface_surface(&ball, &cutting, &options);
    let report = surface_surface_report(&ball, &cutting, &options);

    assert_eq!(legacy.curves.len(), 1);
    assert_eq!(report.curves.len(), 1);

    let new_curve = &report.curves[0];
    let old_curve = &legacy.curves[0];
    assert!(new_curve.closed, "plane-sphere 交线是闭环");
    assert!(!new_curve.approximate, "plane-sphere 是闭式圆");
    assert_eq!(new_curve.analytic, Some("circle"));
    assert_eq!(new_curve.provenance, None);
    assert_eq!(new_curve.points, old_curve.point_list());
    assert_eq!(report.warnings, legacy.warnings);

    let radius = 3.0f64.sqrt();
    for point in &new_curve.points {
        assert!(
            (point.z - 1.0).abs() < 1e-12,
            "圆上点应在 z = 1 平面：z = {}",
            point.z
        );
        let distance = (point.x * point.x + point.y * point.y).sqrt();
        assert!(
            (distance - radius).abs() < 1e-9,
            "半径 = {distance}，期望 {radius}"
        );
    }
}

/* ───────────────────────── 错误路径（全函数契约） ───────────────────────── */

#[test]
fn report_adapters_are_total_and_surface_errors_in_warnings() {
    let first = line_curve(Point3::new(-1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));

    // 1. 曲线-曲线：非法容差旧 API 返回 Err；适配器不 panic，错误进 warning。
    let curve_curve = curve_curve_report(
        &rational_circle(1.0),
        &rational_circle(2.0),
        IntersectionOptions {
            tolerance: -1.0,
            ..IntersectionOptions::default()
        },
    );
    assert!(curve_curve.points.is_empty() && curve_curve.curves.is_empty());
    assert!(
        curve_curve
            .warnings
            .iter()
            .any(|warning| warning.starts_with("error: ")),
        "warnings = {:?}",
        curve_curve.warnings
    );

    // 2. 曲线-曲面：同一契约。
    let curve_surface = curve_surface_report(
        &first,
        &xy_plane(0.0),
        &IntersectOptions {
            tolerance: -1.0,
            ..IntersectOptions::default()
        },
    );
    assert!(curve_surface.points.is_empty() && curve_surface.curves.is_empty());
    assert!(
        curve_surface
            .warnings
            .iter()
            .any(|warning| warning.starts_with("error: ")),
        "warnings = {:?}",
        curve_surface.warnings
    );

    // 3. 曲面-曲面：旧 API 不返回 Err，而是 supported = false + warning；
    //    统一报告不保留 supported，原因仍在 warnings 里。
    let surface_surface = surface_surface_report(
        &xy_plane(0.0),
        &xy_plane(1.0),
        &SsOptions {
            tolerance: -1.0,
            ..SsOptions::default()
        },
    );
    assert!(surface_surface.curves.is_empty());
    assert!(
        surface_surface
            .warnings
            .iter()
            .any(|warning| warning.starts_with("invalid-options:")),
        "warnings = {:?}",
        surface_surface.warnings
    );
}
