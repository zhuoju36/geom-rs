//! 覆盖率补测 D：`geom_nurbs::polycurve` 剩余分支。
//!
//! 重点：结构校验的每一条错误码、段参数映射边界、切线/导数链式缩放、
//! 最近点（低采样 + 圆心退化分母）、接点连续性错误、空/嵌套/闭合/reversed、
//! 以及 `to_nurbs` 的周期/clamped/接点不连续错误与结点分解的两条路径。

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};

use geom_core::curve::{ArcCurve, LineCurve, NurbsCurve, PolylineCurve};
use geom_core::{Curve, Point3, PolyCurve, PolyCurveContinuity, Vec3};

use geom_nurbs::polycurve as pc;
use geom_nurbs::ProjectionOptions;
use geom_nurbs::{evaluate_any, tangent_any};

/* ───────────────────────── 构造器 ───────────────────────── */

fn line(start: Point3, end: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start,
        end,
    })
}

fn arc(center: Point3, radius: f64, a: f64, b: f64) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center,
        radius,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: a,
        end_angle: b,
    })
}

fn broken_nurbs() -> Curve {
    // degree 0：结构非法，`any_domain` 返回 None。
    Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 0,
        knots: vec![0.0, 0.0],
        control_points: vec![Point3::ORIGIN],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    })
}

fn unclamped_nurbs() -> Curve {
    // 端点重数不足 degree+1，结构合法但不是 clamped。
    Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 1,
        knots: vec![0.0, 1.0, 2.0, 3.0],
        control_points: vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    })
}

fn periodic_circle() -> Curve {
    let w = FRAC_PI_4.cos();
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
    Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
        control_points: points
            .iter()
            .map(|(x, y)| Point3::new(*x, *y, 0.0))
            .collect(),
        weights: vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
        rational: true,
        closed: true,
        periodic: true,
    })
}

fn empty_polycurve() -> PolyCurve {
    PolyCurve {
        reversed: false,
        segments: Vec::new(),
        segment_domains: Vec::new(),
        continuity: Vec::new(),
        closed: false,
    }
}

/// 直线 (0,0,0)→(1,0,0) + 单位圆弧 (1,0)→(0,1)，全局域 `[0, 1+π/2]`。
fn line_arc_polycurve() -> PolyCurve {
    pc::make_polycurve(
        vec![
            line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)),
            arc(Point3::ORIGIN, 1.0, 0.0, FRAC_PI_2),
        ],
        1e-9,
    )
    .unwrap()
}

/* ───────────────────────── 结构校验 ───────────────────────── */

#[test]
fn empty_polycurve_is_rejected_everywhere() {
    let empty = empty_polycurve();
    assert_eq!(pc::validate(&empty).unwrap_err().code, "polycurve.empty");
    assert_eq!(pc::domain(&empty).unwrap_err().code, "polycurve.empty");
    assert_eq!(
        pc::segment_at(&empty, 0.0).unwrap_err().code,
        "polycurve.empty"
    );
    assert_eq!(
        pc::arc_length(&empty, 1e-9).unwrap_err().code,
        "polycurve.empty"
    );
    assert_eq!(pc::to_nurbs(&empty).unwrap_err().code, "polycurve.empty");
    assert_eq!(
        pc::polycurve_continuity(&empty, 1e-9).unwrap_err().code,
        "polycurve.empty"
    );
    assert_eq!(
        pc::closest_point(&empty, Point3::ORIGIN, ProjectionOptions::default())
            .unwrap_err()
            .code,
        "polycurve.empty"
    );
    assert_eq!(
        pc::make_polycurve(Vec::new(), 1e-9).unwrap_err().code,
        "polycurve.empty"
    );
}

#[test]
fn mismatched_segment_and_continuity_counts_are_rejected() {
    let first = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let second = line(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));

    let domains_mismatch = PolyCurve {
        reversed: false,
        segments: vec![first.clone()],
        segment_domains: vec![[0.0, 1.0], [1.0, 2.0]],
        continuity: Vec::new(),
        closed: false,
    };
    assert_eq!(
        pc::validate(&domains_mismatch).unwrap_err().code,
        "polycurve.domains"
    );

    let continuity_mismatch = PolyCurve {
        reversed: false,
        segments: vec![first, second],
        segment_domains: vec![[0.0, 1.0], [1.0, 2.0]],
        continuity: vec![PolyCurveContinuity::G0, PolyCurveContinuity::G1],
        closed: false,
    };
    assert_eq!(
        pc::validate(&continuity_mismatch).unwrap_err().code,
        "polycurve.continuity"
    );
}

#[test]
fn invalid_segment_domains_are_rejected_with_specific_codes() {
    let segment = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));

    let nan_domain = PolyCurve {
        reversed: false,
        segments: vec![segment.clone()],
        segment_domains: vec![[0.0, f64::NAN]],
        continuity: Vec::new(),
        closed: false,
    };
    assert_eq!(
        pc::validate(&nan_domain).unwrap_err().code,
        "polycurve.domain"
    );

    let reversed_domain = PolyCurve {
        reversed: false,
        segments: vec![segment.clone()],
        segment_domains: vec![[1.0, 0.0]],
        continuity: Vec::new(),
        closed: false,
    };
    assert_eq!(
        pc::validate(&reversed_domain).unwrap_err().code,
        "polycurve.domain"
    );

    let gap = PolyCurve {
        reversed: false,
        segments: vec![
            line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)),
            line(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)),
        ],
        segment_domains: vec![[0.0, 1.0], [2.0, 3.0]],
        continuity: vec![PolyCurveContinuity::G0],
        closed: false,
    };
    assert_eq!(pc::validate(&gap).unwrap_err().code, "polycurve.domain-gap");

    // 段自然参数域非法：任何曲线都拒。
    let natural_invalid = PolyCurve {
        reversed: false,
        segments: vec![broken_nurbs()],
        segment_domains: vec![[0.0, 1.0]],
        continuity: Vec::new(),
        closed: false,
    };
    assert_eq!(
        pc::validate(&natural_invalid).unwrap_err().code,
        "polycurve.segment-domain"
    );

    // 自然参数域长度为零：起止角相同的圆弧（any_domain 合法但跨度为 0）。
    let zero_span = PolyCurve {
        reversed: false,
        segments: vec![arc(Point3::ORIGIN, 1.0, 1.0, 1.0)],
        segment_domains: vec![[0.0, 1.0]],
        continuity: Vec::new(),
        closed: false,
    };
    assert_eq!(
        pc::validate(&zero_span).unwrap_err().code,
        "polycurve.segment-domain"
    );

    // 自然参数域非有限：NaN 起止角。
    let nan_span = PolyCurve {
        reversed: false,
        segments: vec![arc(Point3::ORIGIN, 1.0, f64::NAN, f64::NAN)],
        segment_domains: vec![[0.0, 1.0]],
        continuity: Vec::new(),
        closed: false,
    };
    assert_eq!(
        pc::validate(&nan_span).unwrap_err().code,
        "polycurve.segment-domain"
    );
}

/* ───────────────────────── 段参数映射 ───────────────────────── */

#[test]
fn segment_at_rejects_non_finite_and_out_of_domain_parameters() {
    let polycurve = line_arc_polycurve();
    assert_eq!(
        pc::segment_at(&polycurve, f64::NAN).unwrap_err().code,
        "polycurve.parameter"
    );
    assert_eq!(
        pc::segment_at(&polycurve, -0.5).unwrap_err().code,
        "polycurve.parameter"
    );
    assert_eq!(
        pc::segment_at(&polycurve, 1e9).unwrap_err().code,
        "polycurve.parameter"
    );
    // 边界参数合法：起点在段 0、终点在最后一段。
    assert_eq!(pc::segment_at(&polycurve, 0.0).unwrap().0, 0);
    assert_eq!(pc::segment_at(&polycurve, 1.0 + FRAC_PI_2).unwrap().0, 1);
}

#[test]
fn tangent_and_derivatives_apply_chain_scale() {
    let polycurve = line_arc_polycurve();
    // 直线段切向 (1,0,0)，全局域跨度=自然域跨度 → 比例 1。
    let tangent = pc::tangent(&polycurve, 0.5).unwrap();
    assert!(tangent.approx_eq(Vec3::X, 1e-12), "tangent = {tangent:?}");

    // 圆弧 45° 处切向 (-√2/2, √2/2, 0)。
    let tangent = pc::tangent(&polycurve, 1.0 + FRAC_PI_4).unwrap();
    assert!(tangent.approx_eq(Vec3::new(-FRAC_PI_4.sin(), FRAC_PI_4.cos(), 0.0), 1e-12));

    // 直线二阶导数为 0；圆弧二阶导数非零。
    let line_derivatives = pc::derivatives(&polycurve, 0.5, 2).unwrap();
    assert!(line_derivatives[2].approx_eq(Vec3::ZERO, 1e-12));
    let arc_derivatives = pc::derivatives(&polycurve, 1.0 + FRAC_PI_4, 2).unwrap();
    assert!(arc_derivatives[2].length() > 0.5);

    // 切线/导数底层与通用曲线 API 一致。
    assert!(tangent_any(&Curve::PolyCurve(polycurve.clone()), 0.5)
        .unwrap()
        .approx_eq(Vec3::X, 1e-12));
}

/* ───────────────────────── 最近点边界 ───────────────────────── */

#[test]
fn closest_point_rejects_non_finite_target() {
    let polycurve = line_arc_polycurve();
    assert_eq!(
        pc::closest_point(
            &polycurve,
            Point3::new(f64::NAN, 0.0, 0.0),
            ProjectionOptions::default()
        )
        .unwrap_err()
        .code,
        "polycurve.target"
    );
}

#[test]
fn closest_point_clamps_low_samples_and_handles_center_degeneracy() {
    let polycurve = line_arc_polycurve();
    // samples_per_span=1 被抬到下限 8。
    let low_samples = ProjectionOptions {
        samples_per_span: 1,
        ..ProjectionOptions::default()
    };
    let projection =
        pc::closest_point(&polycurve, Point3::new(0.5, 0.5, 0.0), low_samples).unwrap();
    assert!(projection.distance <= 0.5 + 1e-9);

    // 目标在圆弧圆心：Newton 分母 |C'|²+(C-P)·C'' 退化为 0，必须提前 break，
    // 结果仍应落在直线起点（距离 0）。
    let center =
        pc::closest_point(&polycurve, Point3::ORIGIN, ProjectionOptions::default()).unwrap();
    assert!(center.distance < 1e-12, "distance = {}", center.distance);
    assert!(center.point.approx_eq(Point3::ORIGIN, 1e-12));
}

#[test]
fn closest_point_on_closed_circle_and_nested_polycurve() {
    // 闭合整圆单段。
    let circle = pc::make_polycurve(vec![arc(Point3::ORIGIN, 1.0, 0.0, TAU)], 1e-9).unwrap();
    assert!(circle.closed, "整圆 PolyCurve 应标记 closed");
    assert!((pc::arc_length(&circle, 1e-12).unwrap() - TAU).abs() < 1e-10);
    let projection = pc::closest_point(
        &circle,
        Point3::new(2.0, 0.0, 0.0),
        ProjectionOptions::default(),
    )
    .unwrap();
    assert!((projection.distance - 1.0).abs() < 1e-9);
    assert!(projection.point.approx_eq(Point3::new(1.0, 0.0, 0.0), 1e-9));

    // 嵌套：外层 PolyCurve 只含一个内层 PolyCurve 段。
    let inner = line_arc_polycurve();
    let outer = PolyCurve::new(vec![Curve::PolyCurve(inner.clone())], Vec::new()).unwrap();
    assert_eq!(outer.segment_domains.len(), 1);
    let outer_domain = pc::domain(&outer).unwrap();
    let inner_domain = pc::domain(&inner).unwrap();
    assert!(
        (outer_domain[1] - outer_domain[0] - (inner_domain[1] - inner_domain[0])).abs() < 1e-12
    );
    for parameter in [0.0, 0.3, 0.7, 1.2, 2.0] {
        let outer_point = pc::evaluate(&outer, parameter).unwrap();
        let inner_point = pc::evaluate(&inner, parameter).unwrap();
        assert!(outer_point.approx_eq(inner_point, 1e-12));
    }
    assert!(
        (pc::arc_length(&outer, 1e-12).unwrap() - pc::arc_length(&inner, 1e-12).unwrap()).abs()
            < 1e-10
    );
    let nested_projection = pc::closest_point(
        &outer,
        Point3::new(0.5, 0.5, 0.0),
        ProjectionOptions::default(),
    )
    .unwrap();
    assert!(nested_projection.distance <= 0.5 + 1e-9);
    let nested_nurbs = pc::to_nurbs(&outer).unwrap();
    assert!(geom_nurbs::curve_domain(&nested_nurbs)
        .unwrap()
        .iter()
        .zip(outer_domain.iter())
        .all(|(a, b)| (a - b).abs() < 1e-12));
}

/* ───────────────────────── 接点连续性 ───────────────────────── */

#[test]
fn junction_continuity_validates_tolerance_and_domains() {
    let first = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let second = line(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
    assert_eq!(
        pc::junction_continuity(&first, &second, f64::NAN)
            .unwrap_err()
            .code,
        "polycurve.tolerance"
    );
    assert_eq!(
        pc::junction_continuity(&first, &second, -1.0)
            .unwrap_err()
            .code,
        "polycurve.tolerance"
    );

    // 任一段自然域非法。
    assert_eq!(
        pc::junction_continuity(&broken_nurbs(), &second, 1e-9)
            .unwrap_err()
            .code,
        "polycurve.domain"
    );
    assert_eq!(
        pc::junction_continuity(&first, &broken_nurbs(), 1e-9)
            .unwrap_err()
            .code,
        "polycurve.domain"
    );

    // 端点超差。
    let gap = line(Point3::new(1.5, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
    assert_eq!(
        pc::junction_continuity(&first, &gap, 1e-6)
            .unwrap_err()
            .code,
        "polycurve.gap"
    );

    // 两端切向都为零：退化圆弧（半径 0）+ 零长直线 → 只能 G0。
    let zero_arc = arc(Point3::ORIGIN, 0.0, 0.0, 1.0);
    let zero_line = line(Point3::ORIGIN, Point3::ORIGIN);
    assert_eq!(
        pc::junction_continuity(&zero_arc, &zero_line, 1e-9).unwrap(),
        PolyCurveContinuity::G0
    );

    // G1：共线同向。
    assert_eq!(
        pc::junction_continuity(&first, &second, 1e-9).unwrap(),
        PolyCurveContinuity::G1
    );
}

#[test]
fn polycurve_continuity_checks_every_junction() {
    let collinear = pc::make_polycurve(
        vec![
            line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)),
            line(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)),
        ],
        1e-9,
    )
    .unwrap();
    assert_eq!(
        pc::polycurve_continuity(&collinear, 1e-9).unwrap(),
        vec![PolyCurveContinuity::G1]
    );

    let line_arc = line_arc_polycurve();
    assert_eq!(
        pc::polycurve_continuity(&line_arc, 1e-9).unwrap(),
        vec![PolyCurveContinuity::G0]
    );
}

#[test]
fn make_polycurve_construct_failure_is_reported() {
    // 单段非法曲线：没有接点检查，`PolyCurve::new` 失败 → polycurve.construct。
    assert_eq!(
        pc::make_polycurve(vec![broken_nurbs()], 1e-9)
            .unwrap_err()
            .code,
        "polycurve.construct"
    );
}

/* ───────────────────────── to_nurbs ───────────────────────── */

#[test]
fn to_nurbs_rejects_periodic_and_unclamped_segments() {
    let periodic = PolyCurve::new(vec![periodic_circle()], Vec::new()).unwrap();
    assert_eq!(
        pc::to_nurbs(&periodic).unwrap_err().code,
        "polycurve.periodic-segment"
    );

    let unclamped = PolyCurve::new(vec![unclamped_nurbs()], Vec::new()).unwrap();
    assert_eq!(
        pc::to_nurbs(&unclamped).unwrap_err().code,
        "polycurve.clamped"
    );
}

#[test]
fn to_nurbs_rejects_geometric_junction_gap() {
    // 段域首尾相接（validate 通过），但几何端点不相接 → 拼接时显式报错。
    let polycurve = PolyCurve {
        reversed: false,
        segments: vec![
            line(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)),
            line(Point3::new(5.0, 0.0, 0.0), Point3::new(6.0, 0.0, 0.0)),
        ],
        segment_domains: vec![[0.0, 1.0], [1.0, 2.0]],
        continuity: vec![PolyCurveContinuity::G0],
        closed: false,
    };
    assert_eq!(
        pc::to_nurbs(&polycurve).unwrap_err().code,
        "polycurve.junction"
    );
}

#[test]
fn to_nurbs_decomposes_internal_knots_and_elevates() {
    // degree 2、内部结点 0.5 重数 1 < 2：必须插入一次结点拆成两条 Bézier。
    let quadratic = NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
        ],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    };
    let polycurve = PolyCurve::new(vec![Curve::Nurbs(quadratic)], Vec::new()).unwrap();
    let nurbs = pc::to_nurbs(&polycurve).unwrap();
    assert_eq!(nurbs.degree, 2);
    assert_eq!(nurbs.control_points.len(), 5, "2 spans × 2 + 1");
    assert!(!nurbs.rational);
    assert!(nurbs.weights.is_empty());
    for step in 0..=32 {
        let parameter = step as f64 / 32.0;
        let expected = pc::evaluate(&polycurve, parameter).unwrap();
        let actual = geom_nurbs::evaluate(&nurbs, parameter).unwrap();
        assert!(
            expected.approx_eq(actual, 1e-10),
            "t={parameter}: {expected:?} vs {actual:?}"
        );
    }

    // 内部结点重数已 = degree：不再插入，但仍拆成 2 个 span。
    let presplit = NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
            Point3::new(4.0, 0.0, 0.0),
        ],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    };
    let polycurve = PolyCurve::new(vec![Curve::Nurbs(presplit)], Vec::new()).unwrap();
    let nurbs = pc::to_nurbs(&polycurve).unwrap();
    assert_eq!(nurbs.control_points.len(), 5);
}

#[test]
fn to_nurbs_multi_segment_non_rational_keeps_degree_one() {
    // 两段共线直线：不升次、非有理，输出权重为空（覆盖非有理还原分支）。
    let polycurve = pc::make_polycurve(
        vec![
            line(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)),
            line(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)),
        ],
        1e-9,
    )
    .unwrap();
    let nurbs = pc::to_nurbs(&polycurve).unwrap();
    assert_eq!(nurbs.degree, 1);
    assert!(!nurbs.rational);
    assert!(nurbs.weights.is_empty());
    assert_eq!(nurbs.control_points.len(), 3);
    assert_eq!(nurbs.knots, vec![0.0, 0.0, 1.0, 2.0, 2.0]);
    for parameter in [0.0, 0.25, 1.0, 1.75, 2.0] {
        let expected = pc::evaluate(&polycurve, parameter).unwrap();
        let actual = geom_nurbs::evaluate(&nurbs, parameter).unwrap();
        assert!(expected.approx_eq(actual, 1e-12));
    }
}

#[test]
fn to_nurbs_preserves_reversed_and_closed_flags() {
    let mut polycurve = line_arc_polycurve();
    polycurve.reversed = true;
    polycurve.closed = true;
    let nurbs = pc::to_nurbs(&polycurve).unwrap();
    assert!(nurbs.reversed);
    assert!(nurbs.closed);
    assert!(nurbs.rational);
    // 反向标志只记录拓扑，不改变几何采样。
    let expected = pc::evaluate(&polycurve, 0.4).unwrap();
    let actual = geom_nurbs::evaluate(&nurbs, 0.4).unwrap();
    assert!(expected.approx_eq(actual, 1e-10));
}

/* ───────────────────────── 单段折线 / 空段边界 ───────────────────────── */

#[test]
fn single_point_polyline_segment_has_zero_tangent() {
    // 单点折线：all_domain 仍是 [0,1]，但 evaluate 恒为同一点、切向为零。
    let point_curve = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![Point3::new(3.0, 4.0, 5.0)],
        closed: false,
    });
    let polycurve = PolyCurve::new(vec![point_curve], Vec::new()).unwrap();
    assert!(pc::evaluate(&polycurve, 0.5)
        .unwrap()
        .approx_eq(Point3::new(3.0, 4.0, 5.0), 1e-12));
    assert!(pc::tangent(&polycurve, 0.5)
        .unwrap()
        .approx_eq(Vec3::ZERO, 1e-12));
    assert!((pc::arc_length(&polycurve, 1e-9).unwrap()).abs() < 1e-12);
    // 通用曲线 API 也必须能求值（避免空段 panic）。
    assert!(evaluate_any(&Curve::PolyCurve(polycurve), 0.25)
        .unwrap()
        .approx_eq(Point3::new(3.0, 4.0, 5.0), 1e-12));
}

#[test]
fn closest_point_near_segment_junctions_converges_on_both_sides() {
    let polycurve = line_arc_polycurve();
    let corner_polycurve = pc::make_polycurve(
        vec![
            line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)),
            line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 2.0, 0.0)),
        ],
        1e-9,
    )
    .unwrap();

    for (name, curve, junction) in [
        ("g1_line_arc", &polycurve, 1.0),
        ("c0_corner", &corner_polycurve, 1.0),
    ] {
        for offset in [-0.05, -0.005, -1e-4, 0.0, 1e-4, 0.005, 0.05, 0.095] {
            let t = junction + offset;
            let on_curve = pc::evaluate(curve, t).unwrap();
            let projection =
                pc::closest_point(curve, on_curve, ProjectionOptions::default()).unwrap();
            assert!(
                projection.distance < 1e-11,
                "{name} t={t}: distance={}, projected_t={}",
                projection.distance,
                projection.parameter
            );
            assert!(
                (projection.parameter - t).abs() < 1e-10,
                "{name} t={t}: projected_t={}",
                projection.parameter
            );
        }
    }
}
