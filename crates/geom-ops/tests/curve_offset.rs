//! M4.2 曲线 offset 测试：平面曲线左右偏移、解析曲线保型、NURBS 拟合精度、
//! 以及非平面/自交/距离越界等错误路径。

use std::f64::consts::{PI, TAU};

use geom_core::curve::{ArcCurve, Curve, LineCurve, NurbsCurve, PolylineCurve};
use geom_core::{Point3, Vec3};

use geom_ops::{
    curve_domain, curve_evaluate, offset_curve, offset_curve_with_options, OffsetOptions,
    OffsetSide,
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

fn rectangle_xy(width: f64, height: f64) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(width, 0.0, 0.0),
            point(width, height, 0.0),
            point(0.0, height, 0.0),
        ],
        closed: true,
    })
}

fn circle_xy(radius: f64) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    })
}

fn cubic_nurbs(control_points: Vec<Point3>) -> Curve {
    let count = control_points.len();
    let degree = 3;
    let mut knots = vec![0.0; degree + 1];
    for index in 1..(count - degree) {
        knots.push(index as f64 / (count - degree) as f64);
    }
    knots.extend(std::iter::repeat(1.0).take(degree + 1));
    Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree,
        knots,
        control_points,
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    })
}

fn with_plane(normal: Vec3) -> OffsetOptions {
    OffsetOptions {
        plane_normal: Some(normal),
        ..OffsetOptions::default()
    }
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{label}: 实际 {actual}，期望 {expected}，差 {} 超过容差 {tolerance}",
        (actual - expected).abs()
    );
}

/* ───────────────────────── 直线 ───────────────────────── */

#[test]
fn line_offset_left_and_right_keep_length_exactly() {
    let curve = line(point(0.0, 0.0, 0.0), point(4.0, 0.0, 0.0));
    let options = with_plane(Vec3::Z);

    let left = offset_curve_with_options(&curve, OffsetSide::Left, 1.0, &options).unwrap();
    assert!(!left.is_approximate);
    assert_eq!(left.max_error, 0.0);
    assert_close(left.length_before, 4.0, 1e-12, "直线原长");
    assert_close(left.length_after, 4.0, 1e-12, "直线左偏长度");
    match &left.curve {
        Curve::Line(offset) => {
            assert!(offset.start.approx_eq(point(0.0, 1.0, 0.0), 1e-12));
            assert!(offset.end.approx_eq(point(4.0, 1.0, 0.0), 1e-12));
        }
        other => panic!("直线偏移应保持 Line，实际 {}", other.kind()),
    }

    let right = offset_curve_with_options(&curve, OffsetSide::Right, 1.0, &options).unwrap();
    match &right.curve {
        Curve::Line(offset) => {
            assert!(offset.start.approx_eq(point(0.0, -1.0, 0.0), 1e-12));
            assert!(offset.end.approx_eq(point(4.0, -1.0, 0.0), 1e-12));
        }
        other => panic!("直线偏移应保持 Line，实际 {}", other.kind()),
    }
    assert_eq!(left.area_before, None);
    assert_eq!(right.area_after, None);
}

/* ───────────────────────── 圆 / 圆弧 ───────────────────────── */

#[test]
fn circle_offset_radius_length_and_area() {
    let curve = circle_xy(2.0);
    let left = offset_curve(&curve, OffsetSide::Left, 0.5).unwrap();
    assert!(!left.is_approximate);
    // 左偏（逆时针圆）半径减小：2 - 0.5 = 1.5。
    match &left.curve {
        Curve::Arc(arc) => assert_close(arc.radius, 1.5, 1e-12, "左偏圆半径"),
        other => panic!("圆偏移应保持 Arc，实际 {}", other.kind()),
    }
    assert_close(left.length_before, TAU * 2.0, 1e-12, "圆原周长");
    assert_close(left.length_after, TAU * 1.5, 1e-12, "左偏圆周长");
    assert_close(left.area_before.unwrap(), PI * 4.0, 1e-12, "圆原面积");
    assert_close(
        left.area_after.unwrap(),
        PI * 1.5 * 1.5,
        1e-12,
        "左偏圆面积",
    );

    let right = offset_curve(&curve, OffsetSide::Right, 0.5).unwrap();
    match &right.curve {
        Curve::Arc(arc) => assert_close(arc.radius, 2.5, 1e-12, "右偏圆半径"),
        other => panic!("圆偏移应保持 Arc，实际 {}", other.kind()),
    }
    assert_close(right.length_after, TAU * 2.5, 1e-12, "右偏圆周长");
    assert_close(
        right.area_after.unwrap(),
        PI * 2.5 * 2.5,
        1e-12,
        "右偏圆面积",
    );
}

#[test]
fn partial_arc_offset_length_scales_with_radius() {
    // 90° 圆弧，左偏后半径 2 - 0.5 = 1.5，长度 = r·π/2。
    let curve = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius: 2.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: PI / 2.0,
    });
    let report = offset_curve(&curve, OffsetSide::Left, 0.5).unwrap();
    assert_close(report.length_before, 2.0 * PI / 2.0, 1e-12, "圆弧原长");
    assert_close(report.length_after, 1.5 * PI / 2.0, 1e-12, "圆弧偏移长度");
    assert_eq!(report.area_before, None);
    assert_eq!(report.area_after, None);
}

#[test]
fn circle_offset_beyond_radius_is_rejected() {
    let curve = circle_xy(1.0);
    let error = offset_curve(&curve, OffsetSide::Left, 1.0).unwrap_err();
    assert_eq!(error.code, "offset.radius");
}

/* ───────────────────────── 矩形 / 折线 ───────────────────────── */

#[test]
fn rectangle_offset_area_and_perimeter_match_analytic() {
    let curve = rectangle_xy(2.0, 3.0);
    let inward = offset_curve(&curve, OffsetSide::Left, 0.5).unwrap();
    assert!(!inward.is_approximate);
    assert_close(inward.area_before.unwrap(), 6.0, 1e-12, "矩形原面积");
    // 左偏（逆时针闭合轮廓）= 内缩 0.5：1 × 2。
    assert_close(inward.area_after.unwrap(), 2.0, 1e-12, "内缩矩形面积");
    assert_close(inward.length_after, 6.0, 1e-12, "内缩矩形周长");

    let outward = offset_curve(&curve, OffsetSide::Right, 0.5).unwrap();
    // 右偏 = 外扩 0.5：3 × 4。
    assert_close(outward.area_after.unwrap(), 12.0, 1e-12, "外扩矩形面积");
    assert_close(outward.length_after, 14.0, 1e-12, "外扩矩形周长");
}

#[test]
fn rectangle_offset_too_large_reports_self_intersection() {
    let curve = rectangle_xy(2.0, 3.0);
    // 内缩 1.0 正好把 2 宽压成 0；再大就会自交。
    let error = offset_curve(&curve, OffsetSide::Left, 1.2).unwrap_err();
    assert!(
        error.code == "offset.self-intersection" || error.code == "offset.degenerate",
        "超量内缩应显式报自交/退化，实际 {}",
        error.code
    );
}

#[test]
fn open_polyline_offset_keeps_type_and_length() {
    // L 形开放折线：(0,0) → (4,0) → (4,3)，左偏 1。左转的左侧是内角，
    // 斜接（miter）后两段各被切掉 1：3 + 2 = 5。
    let curve = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(4.0, 0.0, 0.0),
            point(4.0, 3.0, 0.0),
        ],
        closed: false,
    });
    let report = offset_curve_with_options(&curve, OffsetSide::Left, 1.0, &with_plane(Vec3::Z))
        .expect("开放折线偏移");
    assert!(!report.is_approximate);
    assert_close(report.length_before, 7.0, 1e-12, "L 形原长");
    assert_close(report.length_after, 5.0, 1e-12, "L 形内角偏移长度");
    assert!(matches!(report.curve, Curve::Polyline(_)));
}

/* ───────────────────────── NURBS ───────────────────────── */

#[test]
fn nurbs_collinear_offset_reports_small_error() {
    // 三次 NURBS 的共线控制点 = 直线段（长度 3），偏移后仍应为直线。
    let curve = cubic_nurbs(vec![
        point(0.0, 0.0, 0.0),
        point(1.0, 0.0, 0.0),
        point(2.0, 0.0, 0.0),
        point(3.0, 0.0, 0.0),
    ]);
    let options = OffsetOptions {
        plane_normal: Some(Vec3::Z),
        samples: 32,
        ..OffsetOptions::default()
    };
    let report = offset_curve_with_options(&curve, OffsetSide::Left, 0.5, &options).unwrap();
    assert!(report.is_approximate);
    assert!(matches!(report.curve, Curve::Nurbs(_)));
    assert!(
        report.max_error < 1e-3,
        "直线 NURBS 偏移偏差应很小，实际 {}",
        report.max_error
    );
    assert_close(report.length_after, 3.0, 1e-3, "NURBS 直线偏移长度");
    // 偏移后的曲线应在 y≈0.5 的直线上。
    let domain = curve_domain(&report.curve).unwrap();
    for fraction in [0.0, 0.25, 0.5, 0.75, 1.0] {
        let parameter = domain[0] + (domain[1] - domain[0]) * fraction;
        let value = curve_evaluate(&report.curve, parameter).unwrap();
        assert_close(value.y, 0.5, 1e-3, "NURBS 偏移 y 坐标");
    }
}

#[test]
fn nurbs_curved_offset_is_approximate_and_bounded() {
    let curve = cubic_nurbs(vec![
        point(0.0, 0.0, 0.0),
        point(1.0, 2.0, 0.0),
        point(3.0, 2.0, 0.0),
        point(4.0, 0.0, 0.0),
    ]);
    let options = OffsetOptions {
        plane_normal: Some(Vec3::Z),
        samples: 48,
        ..OffsetOptions::default()
    };
    let report = offset_curve_with_options(&curve, OffsetSide::Right, 0.5, &options).unwrap();
    assert!(report.is_approximate);
    assert!(report.max_error.is_finite());
    assert!(
        report.max_error < 1e-2,
        "NURBS 偏移最大偏差应较小，实际 {}",
        report.max_error
    );
    assert!(
        report.length_after.is_finite()
            && report.length_after > report.length_before * 0.4
            && report.length_after < report.length_before * 1.6,
        "NURBS 偏移长度应在合理范围：{} vs {}",
        report.length_after,
        report.length_before
    );
    // 几何正确性：偏移曲线上的点到原曲线的最近距离应为 0.5。
    let original = match &curve {
        Curve::Nurbs(nurbs) => nurbs.clone(),
        _ => unreachable!(),
    };
    let offset_nurbs = match &report.curve {
        Curve::Nurbs(nurbs) => nurbs.clone(),
        _ => unreachable!(),
    };
    let domain = curve_domain(&report.curve).unwrap();
    let projection = geom_nurbs::ProjectionOptions::default();
    for fraction in [0.05, 0.2, 0.4, 0.6, 0.8, 0.95] {
        let parameter = domain[0] + (domain[1] - domain[0]) * fraction;
        let sample = curve_evaluate(&report.curve, parameter).unwrap();
        let hit = geom_nurbs::closest_point(&original, sample, projection).unwrap();
        assert_close(hit.distance, 0.5, 2e-2, "NURBS 偏移点到原曲线距离");
    }
    let _ = offset_nurbs;
}

/* ───────────────────────── 错误路径 ───────────────────────── */

#[test]
fn non_planar_curve_offset_is_unsupported() {
    // 四点非共面（任意三点总能共面，必须用至少 4 个点验证平面性）。
    let curve = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(1.0, 0.0, 0.0),
            point(1.0, 1.0, 0.0),
            point(0.5, 0.5, 1.0),
        ],
        closed: false,
    });
    let error = offset_curve(&curve, OffsetSide::Left, 0.5).unwrap_err();
    assert_eq!(error.code, "offset.unsupported");
    assert!(error.message.contains("3D"));
}

#[test]
fn invalid_offset_distance_is_rejected() {
    let curve = line(point(0.0, 0.0, 0.0), point(1.0, 0.0, 0.0));
    assert_eq!(
        offset_curve(&curve, OffsetSide::Left, 0.0)
            .unwrap_err()
            .code,
        "offset.distance"
    );
    assert_eq!(
        offset_curve(&curve, OffsetSide::Left, -1.0)
            .unwrap_err()
            .code,
        "offset.distance"
    );
    assert_eq!(
        offset_curve(&curve, OffsetSide::Left, f64::NAN)
            .unwrap_err()
            .code,
        "offset.distance"
    );
}
