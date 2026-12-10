//! P2 曲线×实体 + P3 曲面×实体验收。
//!
//! 实体统一是 `geom_ops::box_solid(ORIGIN, (1, 1, 1))`：中心在原点、
//! 六个面为 x/y/z = ±0.5 的单位立方体。
//!
//! P2（`curve_solid_report`）：
//! - 直线 −Z→+Z 过中心：2 个交点 (0, 0, ±0.5)，全部 `transverse=true`；
//! - 直线与棱相切（只碰棱、不进实体）：1 个交点，`transverse=false`；
//! - 直线整段在实体内：0 个交点；
//! - 圆弧穿过立方体：≥2 个交点且都在实体表面上（距离 ≤ 1e-9）。
//!
//! P3（`surface_solid_report`）：
//! - 平面 z = 0 × 立方体：1 条闭环、4 个角点；
//! - 圆柱面（轴 z、r=0.3）× 立方体：≥2 条曲线段；
//! - 球面 r=2 包住立方体：0 条曲线；
//! - 曲面完全在实体内部（球面 r=0.1）：0 条曲线。
//!
//! 另外覆盖 `intersect.solid-open` 与 `intersect.solid-tolerance` 两个错误码。

use geom_adv::intersect_solid::{curve_solid_report, surface_solid_report, SolidIntersectOptions};
use geom_core::brep::Brep;
use geom_core::curve::{ArcCurve, Curve, LineCurve};
use geom_core::math::{Point3, Vec3};
use geom_core::surface::{CylinderSurface, PlaneSurface, SphereSurface, Surface};
use geom_ops::box_solid;

const TOLERANCE: f64 = 1e-9;

fn options() -> SolidIntersectOptions {
    SolidIntersectOptions::default()
}

fn unit_cube() -> Brep {
    box_solid(Point3::ORIGIN, Vec3::new(1.0, 1.0, 1.0)).expect("单位立方体应可构造")
}

fn line(start: Point3, end: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start,
        end,
    })
}

/// 点到立方体边界（6 个面矩形）的距离；点在表面时为 0。
fn cube_boundary_distance(point: Point3) -> f64 {
    let coordinates = [point.x, point.y, point.z];
    let mut best = f64::INFINITY;
    for axis in 0..3 {
        let others_inside = (0..3)
            .filter(|other| *other != axis)
            .all(|other| coordinates[other].abs() <= 0.5 + 1e-12);
        if others_inside {
            best = best.min((coordinates[axis].abs() - 0.5).abs());
        }
    }
    best
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{label}: 实际 {actual}，期望 {expected}，差 {} 超过容差 {tolerance}",
        (actual - expected).abs()
    );
}

/* ───────────────────────── P2：曲线 × 实体 ───────────────────────── */

#[test]
fn line_through_cube_center_reports_entry_and_exit_points() {
    let solid = unit_cube();
    let curve = line(Point3::new(0.0, 0.0, -2.0), Point3::new(0.0, 0.0, 2.0));
    let report = curve_solid_report(&curve, &solid, &options()).expect("直线×立方体");
    assert!(report.curves.is_empty(), "曲线×实体不产生交线");
    assert_eq!(report.points.len(), 2, "过中心的直线应进入/穿出各一次");
    let mut z_values: Vec<f64> = report.points.iter().map(|hit| hit.point.z).collect();
    z_values.sort_by(f64::total_cmp);
    assert_close(z_values[0], -0.5, TOLERANCE, "进入点 z");
    assert_close(z_values[1], 0.5, TOLERANCE, "穿出点 z");
    for hit in &report.points {
        assert_close(hit.point.x, 0.0, TOLERANCE, "交点 x");
        assert_close(hit.point.y, 0.0, TOLERANCE, "交点 y");
        assert!(hit.transverse, "穿入/穿出应为横截交点");
    }
    // 参数升序：−Z 端先出现。
    assert!(
        report.points[0].parameter_a < report.points[1].parameter_a,
        "交点应按曲线参数升序"
    );
}

#[test]
fn line_tangent_to_edge_reports_single_non_transverse_point() {
    let solid = unit_cube();
    // 过棱点 (0.5, 0.5, 0)、方向 (1, −1, 0)：只在该棱点接触实体，
    // 棱两侧都在体外。
    let curve = line(Point3::new(-0.5, 1.5, 0.0), Point3::new(1.5, -0.5, 0.0));
    let report = curve_solid_report(&curve, &solid, &options()).expect("相切直线×立方体");
    assert_eq!(report.points.len(), 1, "棱相切只应有一个交点");
    let hit = report.points[0];
    assert_close(hit.point.x, 0.5, TOLERANCE, "切点 x");
    assert_close(hit.point.y, 0.5, TOLERANCE, "切点 y");
    assert_close(hit.point.z, 0.0, TOLERANCE, "切点 z");
    assert!(!hit.transverse, "棱相切不是横截交点");
}

#[test]
fn line_inside_cube_reports_no_points() {
    let solid = unit_cube();
    let curve = line(Point3::new(0.0, 0.0, -0.4), Point3::new(0.0, 0.0, 0.4));
    let report = curve_solid_report(&curve, &solid, &options()).expect("体内直线×立方体");
    assert!(report.points.is_empty(), "整段在体内的直线不应有交点");
    assert!(report.curves.is_empty());
}

#[test]
fn arc_through_cube_reports_points_on_boundary() {
    let solid = unit_cube();
    // 半径 0.6 的整圆落在 z = 0 平面内，穿出 x/y = ±0.5 的四面墙。
    let curve = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius: 0.6,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: std::f64::consts::TAU,
    });
    let report = curve_solid_report(&curve, &solid, &options()).expect("圆弧×立方体");
    assert!(
        report.points.len() >= 2,
        "穿过立方体的圆弧至少 2 个交点，实际 {}",
        report.points.len()
    );
    for hit in &report.points {
        let distance = cube_boundary_distance(hit.point);
        assert!(
            distance <= TOLERANCE,
            "交点 {:?} 到实体表面距离 {distance} 超过 {TOLERANCE}",
            hit.point
        );
    }
    // z 恒为 0（圆弧所在平面），交点在 x/y = ±0.5 的墙面上；都是真实穿越。
    for hit in &report.points {
        assert_close(hit.point.z, 0.0, TOLERANCE, "圆弧交点 z");
        let on_wall = (hit.point.x.abs() - 0.5).abs() <= TOLERANCE
            || (hit.point.y.abs() - 0.5).abs() <= TOLERANCE;
        assert!(on_wall, "圆弧交点 {:?} 不在 ±0.5 墙面上", hit.point);
        assert!(hit.transverse, "圆弧穿墙应为横截交点");
    }
}

/* ───────────────────────── P3：曲面 × 实体 ───────────────────────── */

fn plane_z0() -> Surface {
    Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
    })
}

#[test]
fn plane_through_cube_returns_single_closed_loop_with_four_corners() {
    let solid = unit_cube();
    let report = surface_solid_report(&plane_z0(), &solid, &options()).expect("平面×立方体");
    assert!(report.points.is_empty(), "曲面×实体不产生离散交点");
    assert_eq!(report.curves.len(), 1, "z=0 × 立方体应拼成 1 条闭环");
    let curve = &report.curves[0];
    assert!(curve.closed, "平面与立方体的交线是闭环");
    assert_eq!(curve.points.len(), 4, "闭环应只有 4 个角点");
    for point in &curve.points {
        assert_close(point.z, 0.0, TOLERANCE, "闭环点 z");
        assert_close(point.x.abs(), 0.5, TOLERANCE, "闭环点 |x|");
        assert_close(point.y.abs(), 0.5, TOLERANCE, "闭环点 |y|");
    }
    let provenance = curve.provenance.expect("应有实体面来源");
    assert!(provenance.0 < solid.faces.len(), "来源面下标应合法");
}

#[test]
fn cylinder_through_cube_returns_at_least_two_curve_segments() {
    let solid = unit_cube();
    let cylinder = Surface::Cylinder(CylinderSurface {
        origin: Point3::new(0.0, 0.0, -0.5),
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius: 0.3,
    });
    let report = surface_solid_report(&cylinder, &solid, &options()).expect("圆柱面×立方体");
    assert!(
        report.curves.len() >= 2,
        "圆柱面与立方体应至少有 2 条曲线段，实际 {}",
        report.curves.len()
    );
    for curve in &report.curves {
        assert!(!curve.points.is_empty(), "曲线段不能为空");
        assert!(curve.provenance.is_some(), "每条曲线都应有面来源");
        for point in &curve.points {
            // 圆柱面 r=0.3 与顶/底面的交线：z = ±0.5 且 x² + y² = 0.09。
            assert_close(point.z.abs(), 0.5, TOLERANCE, "圆柱交线 z");
            let radius = point.x.hypot(point.y);
            assert_close(radius, 0.3, TOLERANCE, "圆柱交线半径");
        }
    }
    let closed = report.curves.iter().filter(|curve| curve.closed).count();
    assert!(closed >= 2, "顶/底面的圆应为闭环，实际 {closed}");
}

#[test]
fn sphere_enclosing_cube_returns_no_curves() {
    let solid = unit_cube();
    let sphere = Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius: 2.0,
    });
    let report = surface_solid_report(&sphere, &solid, &options()).expect("球面×立方体");
    assert!(
        report.curves.is_empty(),
        "半径 2 的球面在立方体外，不应有交线（实际 {} 条）",
        report.curves.len()
    );
}

#[test]
fn surface_inside_solid_returns_no_curves() {
    let solid = unit_cube();
    let sphere = Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius: 0.1,
    });
    let report = surface_solid_report(&sphere, &solid, &options()).expect("体内球面×立方体");
    assert!(
        report.curves.is_empty(),
        "完全在实体内部的曲面不应有交线（实际 {} 条）",
        report.curves.len()
    );
}

/* ───────────────────────── 错误码 ───────────────────────── */

#[test]
fn open_solid_is_rejected() {
    let mut solid = unit_cube();
    solid.faces.pop();
    let curve = line(Point3::new(0.0, 0.0, -2.0), Point3::new(0.0, 0.0, 2.0));
    let error = curve_solid_report(&curve, &solid, &options()).expect_err("开口实体必须被拒绝");
    assert_eq!(error.code, "intersect.solid-open");
    let error =
        surface_solid_report(&plane_z0(), &solid, &options()).expect_err("开口实体必须被拒绝");
    assert_eq!(error.code, "intersect.solid-open");
}

#[test]
fn invalid_tolerance_is_rejected() {
    let solid = unit_cube();
    let curve = line(Point3::new(0.0, 0.0, -2.0), Point3::new(0.0, 0.0, 2.0));
    for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let options = SolidIntersectOptions {
            tolerance,
            allow_numeric: true,
        };
        let error = curve_solid_report(&curve, &solid, &options).expect_err("非法容差必须被拒绝");
        assert_eq!(error.code, "intersect.solid-tolerance");
        let error =
            surface_solid_report(&plane_z0(), &solid, &options).expect_err("非法容差必须被拒绝");
        assert_eq!(error.code, "intersect.solid-tolerance");
    }
}

/// 只得到数值（非闭式）交线时，`allow_numeric = false` 必须显式拒绝。
///
/// 用一张双线性 NURBS 平面片 z = 0（[-1, 1]²）穿过立方体：NURBS × plane
/// 走 S-S 数值内核，交线是 `approximate = true` 的采样表示。
#[test]
fn numeric_curve_requires_allow_numeric() {
    let solid = unit_cube();
    let patch = Surface::Nurbs(geom_core::surface::NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![Point3::new(-1.0, -1.0, 0.0), Point3::new(-1.0, 1.0, 0.0)],
            vec![Point3::new(1.0, -1.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ],
        weights: vec![],
        rational: false,
        periodic_u: false,
        periodic_v: false,
    });
    let strict = SolidIntersectOptions {
        tolerance: 1e-9,
        allow_numeric: false,
    };
    let error = surface_solid_report(&patch, &solid, &strict).expect_err("数值交线默认拒绝");
    assert_eq!(error.code, "intersect.solid-numeric");

    let report = surface_solid_report(&patch, &solid, &options()).expect("允许数值交线");
    assert!(!report.curves.is_empty(), "允许数值时应返回交线");
    assert!(
        report.curves.iter().all(|curve| curve.approximate),
        "数值交线的 approximate 必须为 true"
    );
}
