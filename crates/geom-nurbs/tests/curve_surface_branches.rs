//! 覆盖率补测：曲线-曲面求交的解析/数值 / 相切 / 重合 / 候选 / 错误分支。
//!
//! 断言口径与 `tests/curve_surface.rs` 一致：残差、参数、法向、transverse 与
//! warning 都直接断言，不因“补覆盖”而放宽。

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use geom_core::curve::{ArcCurve, Curve, EllipseCurve, LineCurve, NurbsCurve, PolylineCurve};
use geom_core::surface::{
    ConeSurface, CylinderSurface, ExtrusionSurface, NurbsSurface, PlaneSurface, RevolutionSurface,
    SphereSurface, Surface, TorusSurface,
};
use geom_core::{Point3, Vec3};

use geom_nurbs::{
    intersect_curve_surface, intersect_curve_surface_report, IntersectError, IntersectOptions,
};

/* ───────────────────────── 构造器 ───────────────────────── */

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

fn plane_z(height: f64) -> Surface {
    Surface::Plane(PlaneSurface {
        origin: Point3::new(0.0, 0.0, height),
        normal: Vec3::Z,
        x_axis: Vec3::X,
    })
}

fn cylinder_z(radius: f64) -> Surface {
    Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius,
    })
}

fn sphere(radius: f64) -> Surface {
    Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius,
    })
}

fn torus(major: f64, minor: f64) -> Surface {
    Surface::Torus(TorusSurface {
        center: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: major,
        minor_radius: minor,
    })
}

fn options() -> IntersectOptions {
    IntersectOptions {
        tolerance: 1e-9,
        ..IntersectOptions::default()
    }
}

/// 有理整圆（周期 NURBS，参数域 `[0, 4]`）。
fn periodic_circle(radius: f64) -> NurbsCurve {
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
    NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
        control_points: points
            .iter()
            .map(|(x, y)| Point3::new(x * radius, y * radius, 0.0))
            .collect(),
        weights: vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
        rational: true,
        closed: true,
        periodic: true,
    }
}

/// 抛物柱面 `S(u, v) = (2u-1, v, (2u-1)^2)`：z=0 平面在 u=1/2 处相切。
fn parabolic_patch() -> Surface {
    Surface::Nurbs(NurbsSurface {
        degree_u: 2,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![Point3::new(-1.0, 0.0, 1.0), Point3::new(-1.0, 1.0, 1.0)],
            vec![Point3::new(0.0, 0.0, -1.0), Point3::new(0.0, 1.0, -1.0)],
            vec![Point3::new(1.0, 0.0, 1.0), Point3::new(1.0, 1.0, 1.0)],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    })
}

fn bilinear_patch() -> Surface {
    Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
            vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    })
}

/* ───────────────────────── 选项校验 ───────────────────────── */

#[test]
fn invalid_reference_options_are_rejected_with_field_names() {
    let curve = line(Point3::new(0.0, 0.0, -1.0), Point3::new(0.0, 0.0, 1.0));
    let surface = plane_z(0.0);
    let cases: Vec<(&str, IntersectOptions)> = vec![
        (
            "tolerance",
            IntersectOptions {
                tolerance: f64::NAN,
                ..options()
            },
        ),
        (
            "convergence_tolerance",
            IntersectOptions {
                convergence_tolerance: 0.0,
                ..options()
            },
        ),
        (
            "parameter_tolerance",
            IntersectOptions {
                parameter_tolerance: -1.0,
                ..options()
            },
        ),
        (
            "polyline_chord_tolerance",
            IntersectOptions {
                polyline_chord_tolerance: f64::INFINITY,
                ..options()
            },
        ),
        (
            "transverse_threshold",
            IntersectOptions {
                transverse_threshold: 0.0,
                ..options()
            },
        ),
        (
            "transverse_threshold",
            IntersectOptions {
                transverse_threshold: 1.0,
                ..options()
            },
        ),
        (
            "max_iterations",
            IntersectOptions {
                max_iterations: 0,
                ..options()
            },
        ),
        (
            "surface_samples",
            IntersectOptions {
                surface_samples: 1,
                ..options()
            },
        ),
        (
            "max_surface_cells",
            IntersectOptions {
                max_surface_cells: 3,
                ..options()
            },
        ),
        (
            "max_candidates",
            IntersectOptions {
                max_candidates: 0,
                ..options()
            },
        ),
    ];
    for (field, bad) in cases {
        match intersect_curve_surface(&curve, &surface, &bad) {
            Err(IntersectError::InvalidOptions(message)) => {
                assert!(
                    message.contains(field),
                    "警告应点名非法字段 {field}，实际 {message}"
                );
            }
            other => panic!("{field} 非法时期望 InvalidOptions，实际 {other:?}"),
        }
    }
}

/* ───────────────────────── 曲线/曲面的错误路径 ───────────────────────── */

#[test]
fn degenerate_typed_curves_surface_as_curve_errors() {
    // 起止点重合的直线：to_nurbs 显式拒绝，而不是返回空交点集。
    let degenerate_line = line(Point3::new(1.0, 2.0, 3.0), Point3::new(1.0, 2.0, 3.0));
    match intersect_curve_surface(&degenerate_line, &plane_z(0.0), &options()) {
        Err(IntersectError::Curve(error)) => assert_eq!(error.code, "curve.degenerate"),
        other => panic!("退化直线期望 Curve 错误，实际 {other:?}"),
    }

    // 单点折线：折线 < 2 点。
    let single = polyline(vec![Point3::new(0.0, 0.0, 0.0)], false);
    match intersect_curve_surface(&single, &plane_z(0.0), &options()) {
        Err(IntersectError::Curve(error)) => assert_eq!(error.code, "curve.degenerate"),
        other => panic!("单点折线期望 Curve 错误，实际 {other:?}"),
    }

    // 结点向量长度错误的 NURBS。
    let broken = Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    });
    match intersect_curve_surface(&broken, &plane_z(0.0), &options()) {
        Err(IntersectError::Curve(error)) => assert_eq!(error.code, "curve.degree"),
        other => panic!("坏结点 NURBS 期望 Curve 错误，实际 {other:?}"),
    }

    // 结点域长度为 0 的曲线：候选生成前必须显式报错，而不是返回空交点。
    let zero_domain = Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 1,
        knots: vec![0.0, 0.0, 0.0, 0.0],
        control_points: vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    });
    match intersect_curve_surface(&zero_domain, &plane_z(0.0), &options()) {
        Err(IntersectError::Curve(error)) => {
            assert!(
                error.code == "curve.domain" || error.code == "curve.knot-count",
                "零长度域的曲线错误码 = {}",
                error.code
            );
        }
        other => panic!("零长度域的曲线期望 Curve 错误，实际 {other:?}"),
    }
}

#[test]
fn invalid_surfaces_surface_as_surface_errors() {
    let curve = line(Point3::new(0.0, 0.0, -1.0), Point3::new(0.0, 0.0, 1.0));
    let broken: Vec<(&str, Surface)> = vec![
        (
            "cylinder-axis",
            Surface::Cylinder(CylinderSurface {
                origin: Point3::ORIGIN,
                axis: Vec3::ZERO,
                x_axis: Vec3::X,
                radius: 1.0,
            }),
        ),
        (
            "cylinder-x-axis",
            Surface::Cylinder(CylinderSurface {
                origin: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::ZERO,
                radius: 1.0,
            }),
        ),
        (
            "cone-axis",
            Surface::Cone(ConeSurface {
                apex: Point3::ORIGIN,
                axis: Vec3::ZERO,
                x_axis: Vec3::X,
                half_angle: FRAC_PI_2 / 2.0,
            }),
        ),
        (
            "torus-axis",
            Surface::Torus(TorusSurface {
                center: Point3::ORIGIN,
                axis: Vec3::ZERO,
                x_axis: Vec3::X,
                major_radius: 2.0,
                minor_radius: 0.5,
            }),
        ),
        (
            "plane-normal",
            Surface::Plane(PlaneSurface {
                origin: Point3::ORIGIN,
                normal: Vec3::ZERO,
                x_axis: Vec3::X,
            }),
        ),
        (
            "plane-x-axis",
            Surface::Plane(PlaneSurface {
                origin: Point3::ORIGIN,
                normal: Vec3::Z,
                x_axis: Vec3::ZERO,
            }),
        ),
        (
            "extrusion-vector",
            Surface::Extrusion(ExtrusionSurface {
                profile: line(Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)),
                vector: Vec3::ZERO,
                u_domain: None,
                v_domain: None,
            }),
        ),
    ];
    for (label, surface) in broken {
        match intersect_curve_surface(&curve, &surface, &options()) {
            Err(IntersectError::Surface(error)) => {
                assert!(!error.code.is_empty(), "{label} 必须带错误码");
            }
            other => panic!("{label} 期望 Surface 错误，实际 {other:?}"),
        }
    }
}

/* ───────────────────────── 候选生成分支 ───────────────────────── */

#[test]
fn far_away_line_has_zero_candidates_and_no_fake_hits() {
    // 直线与圆柱面完全没有几何重叠：BVH 粗筛应返回 0 候选。
    let curve = line(Point3::new(-2.0, 5.0, 0.0), Point3::new(2.0, 5.0, 0.0));
    let report = intersect_curve_surface_report(&curve, &cylinder_z(1.0), &options()).unwrap();
    assert!(report.hits.is_empty(), "hits = {:?}", report.hits);
    assert_eq!(report.candidates, 0, "远离曲面的直线不应产生候选");
    assert!(
        report.warnings.is_empty(),
        "warnings = {:?}",
        report.warnings
    );
}

#[test]
fn partially_coplanar_polyline_still_finds_transverse_crossing() {
    // 第一段贴面（两端都在 z=0），第二段穿面：既覆盖“两端贴平面”候选分支，
    // 又必须只报一个真实横截交点，不伪造贴面段的点。
    let curve = polyline(
        vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, -1.0),
        ],
        false,
    );
    let report = intersect_curve_surface_report(&curve, &plane_z(0.0), &options()).unwrap();
    assert!(!report.warnings.iter().any(|w| w.contains("重合")));
    assert!(
        report
            .hits
            .iter()
            .any(|hit| { hit.point.approx_eq(Point3::new(1.0, 0.0, 0.0), 1e-9) && hit.transverse }),
        "应命中折线折点 (1,0,0)，hits = {:?}",
        report.hits
    );
    // 部分贴面时重合检测返回 false：贴面段的离散命中允许出现（都是真实落在
    // 平面上的点），但不得出现残差超限的伪造交点。
    for hit in &report.hits {
        assert!(
            hit.point.z.abs() < 1e-9,
            "命中点必须在平面上：{:?}",
            hit.point
        );
        assert!(hit.residual < 1e-9, "residual = {}", hit.residual);
    }
}

#[test]
fn candidate_cap_warning_is_reported_without_fake_hits() {
    let curve = line(Point3::new(-2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
    let capped = IntersectOptions {
        max_candidates: 1,
        ..options()
    };
    let report = intersect_curve_surface_report(&curve, &cylinder_z(1.0), &capped).unwrap();
    assert_eq!(report.candidates, 1, "候选数应被上限截断");
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.contains("候选数超过上限")),
        "warnings = {:?}",
        report.warnings
    );
    for hit in &report.hits {
        assert!((hit.point.to_vec3().length() - 1.0).abs() < 1e-7);
    }
}

#[test]
fn coarse_grid_limits_still_find_known_line_cylinder_hits() {
    // surface_samples=2 + max_surface_cells=4：触发参数域收窄循环，仍要精确命中。
    let curve = line(Point3::new(-2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
    let coarse = IntersectOptions {
        surface_samples: 2,
        max_surface_cells: 4,
        ..options()
    };
    let hits = intersect_curve_surface(&curve, &cylinder_z(1.0), &coarse).unwrap();
    assert_eq!(hits.len(), 2, "hits = {hits:?}");
    let (mut seen_pos, mut seen_neg) = (false, false);
    for hit in &hits {
        assert!(
            (hit.point.x.abs() - 1.0).abs() < 1e-7,
            "x = {}",
            hit.point.x
        );
        if (hit.point.x - 1.0).abs() < 1e-7 {
            seen_pos = true;
        } else if (hit.point.x + 1.0).abs() < 1e-7 {
            seen_neg = true;
        }
        assert!(hit.residual < 1e-7, "residual = {}", hit.residual);
    }
    assert!(seen_pos && seen_neg, "应同时命中 x=±1：{hits:?}");
}

#[test]
fn long_extrusion_hits_exercise_parameter_bounds() {
    // 拉伸向量（长度 100）远大于轮廓跨度：u/v 参数域比例悬殊，覆盖网格数调整
    // 与拉伸曲面的候选参数范围推导。
    let surface = Surface::Extrusion(ExtrusionSurface {
        profile: line(Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)),
        vector: Vec3::new(100.0, 0.0, 0.0),
        u_domain: None,
        v_domain: None,
    });
    let curve = line(Point3::new(50.0, 0.5, -1.0), Point3::new(50.0, 0.5, 1.0));
    let hits = intersect_curve_surface(&curve, &surface, &options()).unwrap();
    assert_eq!(hits.len(), 1, "hits = {hits:?}");
    assert!((hits[0].u - 0.5).abs() < 1e-7, "u = {}", hits[0].u);
    assert!((hits[0].v - 0.5).abs() < 1e-7, "v = {}", hits[0].v);
    assert!(hits[0].transverse);
}

#[test]
fn scaled_plane_axes_map_parameters_faithfully() {
    // normal 取 2·Z、y_axis=normal×x=2·Y：参数必须除以轴长平方（u=1, v=0.25）。
    let surface = Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::new(0.0, 0.0, 2.0),
        x_axis: Vec3::X,
    });
    let curve = line(Point3::new(1.0, 1.0, -1.0), Point3::new(1.0, 1.0, 1.0));
    let hits = intersect_curve_surface(&curve, &surface, &options()).unwrap();
    assert_eq!(hits.len(), 1, "hits = {hits:?}");
    assert!((hits[0].u - 1.0).abs() < 1e-9, "u = {}", hits[0].u);
    // y_axis = normal × x_axis = 2·Y：曲面上 y=2v → 命中 y=1 对应 v=0.5。
    assert!((hits[0].v - 0.5).abs() < 1e-9, "v = {}", hits[0].v);
    assert!(hits[0].point.approx_eq(Point3::new(1.0, 1.0, 0.0), 1e-9));
}

/* ───────────────────────── 重合 / 周期 ───────────────────────── */

#[test]
fn curve_on_cylinder_warns_and_returns_no_hits() {
    // 半径 1 的圆弧正好落在半径 1 的圆柱面上：只能给重合 warning。
    let curve = arc(Point3::ORIGIN, 1.0, 0.0, PI);
    let report = intersect_curve_surface_report(&curve, &cylinder_z(1.0), &options()).unwrap();
    assert!(report.hits.is_empty(), "hits = {:?}", report.hits);
    assert_eq!(report.warnings.len(), 1, "warnings = {:?}", report.warnings);
    assert!(
        report.warnings[0].contains("重合"),
        "{}",
        report.warnings[0]
    );
    assert_eq!(report.candidates, 0);
}

#[test]
fn curve_on_nurbs_patch_warns_and_returns_no_hits() {
    let curve = line(Point3::new(0.2, 0.5, 0.0), Point3::new(0.8, 0.5, 0.0));
    let report = intersect_curve_surface_report(&curve, &bilinear_patch(), &options()).unwrap();
    assert!(report.hits.is_empty(), "hits = {:?}", report.hits);
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.contains("重合")),
        "warnings = {:?}",
        report.warnings
    );
}

#[test]
fn periodic_nurbs_circle_crosses_vertical_plane_and_wraps_parameters() {
    // 周期圆（参数域 [0,4]）与平面 x=0 交于 (0,±1,0)；参数必须回绕到域内。
    let surface = Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::X,
        x_axis: Vec3::Y,
    });
    let curve = Curve::Nurbs(periodic_circle(1.0));
    let hits = intersect_curve_surface(&curve, &surface, &options()).unwrap();
    assert_eq!(hits.len(), 2, "hits = {hits:?}");
    let (mut seen_pos, mut seen_neg) = (false, false);
    for hit in &hits {
        assert!(hit.point.x.abs() < 1e-8, "point = {:?}", hit.point);
        assert!(
            (hit.point.y.abs() - 1.0).abs() < 1e-8,
            "point = {:?}",
            hit.point
        );
        if (hit.point.y - 1.0).abs() < 1e-8 {
            seen_pos = true;
        } else if (hit.point.y + 1.0).abs() < 1e-8 {
            seen_neg = true;
        }
        assert!(hit.point.z.abs() < 1e-9);
        assert!(hit.t >= 0.0 && hit.t <= 4.0, "t = {}", hit.t);
        // 平面 x_axis = Y：u 就是命中点 y 坐标（非周期方向，允许 [-1, 1]）。
        assert!(
            (hit.u - hit.point.y).abs() < 1e-8,
            "u = {}，y = {}",
            hit.u,
            hit.point.y
        );
        assert!(hit.residual < 1e-9);
        assert!(hit.transverse);
    }
    assert!(seen_pos && seen_neg, "应同时命中 y=±1：{hits:?}");
    // 圆参数域跨度 4：两个交点把圆分成两半，参数差应约为 2。
    let delta = (hits[0].t - hits[1].t).abs();
    assert!((delta - 2.0).abs() < 1e-6, "t 差 = {delta}");
}

/* ───────────────────────── 相切 / 相切补偿 ───────────────────────── */

#[test]
fn line_tangent_to_torus_is_reported_as_non_transverse() {
    // y=0、z=0.5 的直线切于圆环（major=2, minor=0.5）管顶：两个相切接触点。
    let curve = line(Point3::new(-5.0, 0.0, 0.5), Point3::new(5.0, 0.0, 0.5));
    let report = intersect_curve_surface_report(&curve, &torus(2.0, 0.5), &options()).unwrap();
    assert_eq!(report.hits.len(), 2, "hits = {:?}", report.hits);
    let (mut seen_pos, mut seen_neg) = (false, false);
    for hit in &report.hits {
        assert!(
            (hit.point.x.abs() - 2.0).abs() < 1e-5,
            "x = {}",
            hit.point.x
        );
        if (hit.point.x - 2.0).abs() < 1e-5 {
            seen_pos = true;
        } else if (hit.point.x + 2.0).abs() < 1e-5 {
            seen_neg = true;
        }
        assert!(hit.point.y.abs() < 1e-7 && (hit.point.z - 0.5).abs() < 1e-7);
        assert!(!hit.transverse, "相切命中必须 transverse=false：{hit:?}");
        assert!(hit.residual < 1e-7, "residual = {}", hit.residual);
    }
    assert!(seen_pos && seen_neg, "应同时命中 x=±2：{:?}", report.hits);
}

#[test]
fn line_tangent_to_nurbs_paraboloid_uses_numeric_distance_search() {
    // 抛物柱面 z=(2u-1)^2 在 u=1/2 处与 z=0 平面相切；直线落在该切平面内，
    // 只在 (0, v, 0) 处接触。数值曲面（非解析）走“点到曲面距离”极小化。
    let curve = line(Point3::new(-2.0, 0.5, 0.0), Point3::new(2.0, 0.5, 0.0));
    let report = intersect_curve_surface_report(&curve, &parabolic_patch(), &options()).unwrap();
    assert_eq!(report.hits.len(), 1, "hits = {:?}", report.hits);
    let hit = report.hits[0];
    assert!(
        hit.point.approx_eq(Point3::new(0.0, 0.5, 0.0), 1e-5),
        "point = {:?}",
        hit.point
    );
    assert!(!hit.transverse, "切点必须 transverse=false");
    assert!(hit.residual < 1e-7, "residual = {}", hit.residual);
    assert!((hit.u - 0.5).abs() < 1e-5, "u = {}", hit.u);
    assert!((hit.v - 0.5).abs() < 1e-5, "v = {}", hit.v);
}

#[test]
fn tangent_line_without_tangency_search_reports_skipped_candidates() {
    // 关掉相切补偿、并把迭代压到 1 次 + 极严残差：候选无法收敛，只能显式
    // warning，不允许伪造 transverse 交点。
    let curve = line(Point3::new(-2.0, 0.5, 0.0), Point3::new(2.0, 0.5, 0.0));
    let hard = IntersectOptions {
        tolerance: 1e-14,
        convergence_tolerance: 1e-16,
        max_iterations: 1,
        tangency_search: false,
        ..options()
    };
    let report = intersect_curve_surface_report(&curve, &parabolic_patch(), &hard).unwrap();
    assert!(report.hits.is_empty(), "hits = {:?}", report.hits);
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.contains("未收敛") && warning.contains("不伪造")),
        "warnings = {:?}",
        report.warnings
    );
}

#[test]
fn line_tangent_to_cylinder_is_non_transverse() {
    // y=1 的直线沿 x 方向擦过半径 1 的圆柱：相切点 (0,1,0)。
    let curve = line(Point3::new(-2.0, 1.0, 0.0), Point3::new(2.0, 1.0, 0.0));
    let report = intersect_curve_surface_report(&curve, &cylinder_z(1.0), &options()).unwrap();
    assert_eq!(report.hits.len(), 1, "hits = {:?}", report.hits);
    let hit = report.hits[0];
    assert!(
        hit.point.approx_eq(Point3::new(0.0, 1.0, 0.0), 1e-6),
        "point = {:?}",
        hit.point
    );
    assert!(!hit.transverse);
    assert!(hit.residual < 1e-7);
}

/* ───────────────────────── 多解 / 去重 ───────────────────────── */

#[test]
fn polyline_touching_plane_at_vertex_dedupes_to_one_hit() {
    // 折线 V 形：两段各给一个候选，但都收敛到同一个顶点交点；去重后只能剩 1 个。
    let curve = polyline(
        vec![
            Point3::new(-1.0, 0.0, 1.0),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 1.0),
        ],
        false,
    );
    let report = intersect_curve_surface_report(&curve, &plane_z(0.0), &options()).unwrap();
    assert_eq!(report.hits.len(), 1, "hits = {:?}", report.hits);
    assert!(report.hits[0].point.approx_eq(Point3::ORIGIN, 1e-9));
    assert!(report.hits[0].transverse);
    assert!(report.candidates >= 2, "candidates = {}", report.candidates);
}

#[test]
fn quadratic_bezier_multi_crossing_is_sorted_by_t() {
    // 二次 Bézier 控制的 z 使曲线两次穿过 z=0，且 t 未必等距：验证排序去重。
    let curve = Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(0.0, 0.0, -1.0),
            Point3::new(2.0, 0.0, 2.0),
            Point3::new(1.0, 0.0, -1.0),
        ],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    });
    let hits = intersect_curve_surface(&curve, &plane_z(0.0), &options()).unwrap();
    assert_eq!(hits.len(), 2, "hits = {hits:?}");
    assert!(hits[0].t < hits[1].t, "t 必须升序：{hits:?}");
    for hit in &hits {
        assert!(hit.point.z.abs() < 1e-9, "point = {:?}", hit.point);
        assert!(hit.residual < 1e-10);
        assert!(hit.transverse);
    }
}

/* ───────────────────────── 显式域 / 其它曲面 ───────────────────────── */

#[test]
fn revolution_with_explicit_domains_hits_expected_parameters() {
    let profile = line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 2.0));
    let surface = Surface::Revolution(RevolutionSurface {
        curve: profile,
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: Some([0.0, 1.0]),
        v_domain: Some([0.0, 2.0]),
    });
    let curve = line(Point3::new(-2.0, 0.0, 1.0), Point3::new(2.0, 0.0, 1.0));
    let hits = intersect_curve_surface(&curve, &surface, &options()).unwrap();
    assert_eq!(hits.len(), 2, "hits = {hits:?}");
    for hit in &hits {
        // v 域 [0,2] 映射到 z∈[0,2]：命中 z=1 → v=1。
        assert!((hit.v - 1.0).abs() < 1e-7, "v = {}", hit.v);
        // u 域 [0,1] 映射整周：|x|=1 的两点对应 u=0.25 / 0.75。
        let angle = hit.point.y.atan2(hit.point.x).rem_euclid(TAU);
        let expected = angle / TAU;
        assert!(
            (hit.u - expected).abs() < 1e-6,
            "u = {}，期望 {}",
            hit.u,
            expected
        );
    }
}

#[test]
fn extrusion_with_explicit_u_domain_maps_fraction() {
    let surface = Surface::Extrusion(ExtrusionSurface {
        profile: line(Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)),
        vector: Vec3::new(4.0, 0.0, 0.0),
        u_domain: Some([0.0, 1.0]),
        v_domain: Some([0.0, 1.0]),
    });
    let curve = line(Point3::new(2.0, 0.5, -1.0), Point3::new(2.0, 0.5, 1.0));
    let hits = intersect_curve_surface(&curve, &surface, &options()).unwrap();
    assert_eq!(hits.len(), 1, "hits = {hits:?}");
    assert!((hits[0].u - 0.5).abs() < 1e-9, "u = {}", hits[0].u);
    assert!((hits[0].v - 0.5).abs() < 1e-9, "v = {}", hits[0].v);
    assert!(hits[0].point.approx_eq(Point3::new(2.0, 0.5, 0.0), 1e-9));
}

#[test]
fn ellipse_and_polycurve_curves_intersect_plane() {
    // 椭圆（类型化曲线 → NURBS）穿过水平面：y 方向扫描，z 由 start/end 参数决定。
    // 用垂直于椭圆的平面更稳：椭圆在 z=0 平面内，与 z=-0.5 无交 → 0 交点。
    let ellipse = Curve::Ellipse(EllipseCurve {
        reversed: false,
        center: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: 2.0,
        minor_radius: 1.0,
        start_angle: 0.0,
        end_angle: TAU,
    });
    let report = intersect_curve_surface_report(&ellipse, &plane_z(-0.5), &options()).unwrap();
    assert!(report.hits.is_empty(), "hits = {:?}", report.hits);

    // 半椭圆（z=0 平面内）与 x=0 的竖直平面：交于 (0, ±1, 0) 中的 +1。
    let surface = Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::X,
        x_axis: Vec3::Y,
    });
    let half_ellipse = Curve::Ellipse(EllipseCurve {
        reversed: false,
        center: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: 2.0,
        minor_radius: 1.0,
        start_angle: 0.0,
        end_angle: PI,
    });
    let hits = intersect_curve_surface(&half_ellipse, &surface, &options()).unwrap();
    assert_eq!(hits.len(), 1, "hits = {hits:?}");
    assert!(
        hits[0].point.approx_eq(Point3::new(0.0, 1.0, 0.0), 1e-7),
        "point = {:?}",
        hits[0].point
    );

    // PolyCurve（直线 + 圆弧）穿过平面：分别穿过直线段（z=-0.5）与圆弧段（x=0）。
    let polycurve = Curve::PolyCurve(
        geom_core::PolyCurve::new(
            vec![
                line(Point3::new(-1.0, 0.0, -1.0), Point3::new(-1.0, 0.0, 0.0)),
                arc(Point3::new(0.0, 0.0, 0.0), 1.0, PI, TAU),
            ],
            Vec::new(),
        )
        .unwrap(),
    );
    let hits = intersect_curve_surface(&polycurve, &plane_z(-0.5), &options()).unwrap();
    assert_eq!(hits.len(), 1, "hits = {hits:?}");
    assert!(
        hits[0].point.approx_eq(Point3::new(-1.0, 0.0, -0.5), 1e-7),
        "point = {:?}",
        hits[0].point
    );

    let hits = intersect_curve_surface(&polycurve, &surface, &options()).unwrap();
    assert_eq!(hits.len(), 1, "hits = {hits:?}");
    assert!(
        hits[0].point.approx_eq(Point3::new(0.0, -1.0, 0.0), 1e-7),
        "point = {:?}",
        hits[0].point
    );

    // 立面 PolyCurve（直线 + xz 平面圆弧）横截穿过 z=0 平面两次。
    let vertical_polycurve = Curve::PolyCurve(
        geom_core::PolyCurve::new(
            vec![
                line(Point3::new(-1.0, 0.0, -1.0), Point3::new(-1.0, 0.0, 0.0)),
                Curve::Arc(geom_core::ArcCurve {
                    reversed: false,
                    center: Point3::ORIGIN,
                    radius: 1.0,
                    normal: Vec3::Y,
                    x_axis: Vec3::X,
                    start_angle: PI,
                    end_angle: PI + 1.5 * PI,
                }),
            ],
            Vec::new(),
        )
        .unwrap(),
    );
    let hits = intersect_curve_surface(&vertical_polycurve, &plane_z(0.0), &options()).unwrap();
    assert_eq!(hits.len(), 2, "hits = {hits:?}");
    assert!(
        hits[0].point.approx_eq(Point3::new(-1.0, 0.0, 0.0), 1e-7),
        "hit[0] = {:?}",
        hits[0].point
    );
    assert!(
        hits[1].point.approx_eq(Point3::new(1.0, 0.0, 0.0), 1e-7),
        "hit[1] = {:?}",
        hits[1].point
    );
}

#[test]
fn transverse_threshold_controls_tangency_classification() {
    // 斜交直线的 |tangent·normal| ≈ 0.707；阈值提到 0.9 时同一交点必须被判非横截。
    let curve = line(Point3::new(0.0, 0.0, -1.0), Point3::new(1.0, 0.0, 1.0));
    let normal = intersect_curve_surface(&curve, &plane_z(0.0), &options()).unwrap();
    assert_eq!(normal.len(), 1);
    assert!(normal[0].transverse);

    let strict = IntersectOptions {
        transverse_threshold: 0.9,
        ..options()
    };
    let hits = intersect_curve_surface(&curve, &plane_z(0.0), &strict).unwrap();
    assert_eq!(hits.len(), 1);
    assert!(
        !hits[0].transverse,
        "阈值 0.9 时 0.707 的夹角必须判 non-transverse"
    );
    // 交点本身与残差不随判定阈值改变。
    assert!(hits[0].point.approx_eq(normal[0].point, 1e-12));
    assert!((hits[0].t - normal[0].t).abs() < 1e-12);
}

#[test]
fn cone_and_sphere_hit_normals_are_unit_and_consistent() {
    let cone = Surface::Cone(ConeSurface {
        apex: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        half_angle: PI / 4.0,
    });
    let curve = line(Point3::new(-2.0, 0.0, 2.0), Point3::new(2.0, 0.0, 2.0));
    let hits = intersect_curve_surface(&curve, &cone, &options()).unwrap();
    assert_eq!(hits.len(), 2, "hits = {hits:?}");
    for hit in &hits {
        assert!((hit.surface_normal.length() - 1.0).abs() < 1e-9);
        assert!((hit.curve_tangent.length() - 1.0).abs() < 1e-9);
        assert!(hit.transverse);
        // 圆锥半角 45°：命中点 z=2 → 半径 2。
        let radial_length = (hit.point.x * hit.point.x + hit.point.y * hit.point.y).sqrt();
        assert!((radial_length - 2.0).abs() < 1e-7);
    }

    // 球内穿心直线：法向应沿命中点方向（径向）。
    let hits = intersect_curve_surface(
        &line(Point3::new(-2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)),
        &sphere(1.0),
        &options(),
    )
    .unwrap();
    assert_eq!(hits.len(), 2);
    for hit in &hits {
        let radial = hit.point.to_vec3().normalized().unwrap();
        assert!(
            (hit.surface_normal - radial).length() < 1e-7,
            "normal = {:?}, radial = {radial:?}",
            hit.surface_normal
        );
        assert!((hit.surface_normal.length() - 1.0).abs() < 1e-9);
    }
}

#[test]
fn closed_polyline_closing_segment_hits_plane() {
    // 闭合三角形折线：points 不重复首点，闭合段从 (1,0,1) 回到 (1,0,-1)，穿过 z=0。
    let closed_poly = Curve::Polyline(geom_core::PolylineCurve {
        reversed: false,
        points: vec![
            Point3::new(-1.0, 0.0, -1.0),
            Point3::new(-1.0, 0.0, 1.0),
            Point3::new(1.0, 0.0, 1.0),
        ],
        closed: true,
    });
    let hits = intersect_curve_surface(&closed_poly, &plane_z(0.0), &options()).unwrap();
    assert_eq!(hits.len(), 2, "hits = {hits:?}");
    assert!(hits[0].point.approx_eq(Point3::new(-1.0, 0.0, 0.0), 1e-9));
    assert!(hits[1].point.approx_eq(Point3::new(0.0, 0.0, 0.0), 1e-9));
    assert!((hits[0].t - 1.0 / 6.0).abs() < 1e-9, "t0 = {}", hits[0].t);
    assert!((hits[1].t - 5.0 / 6.0).abs() < 1e-9, "t1 = {}", hits[1].t);
}
