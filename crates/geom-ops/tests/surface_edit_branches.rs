//! 覆盖率补测：`geom-ops::surface_edit` 的解析/数值投影、UV 环、自然域与
//! 面积积分分支。
//!
//! 断言口径：解析面积用闭式解（矩形/圆/圆柱 `R·ΔuΔv`），数值面积用高密度
//! 参考积分对拍；错误路径只断言稳定错误码，不伪造几何。

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use geom_core::brep::{Brep, Face, FaceAttributes, Loop, LoopKind, NaturalDomain, Trim};
use geom_core::curve::{
    ArcCurve, Curve, EllipseCurve, LineCurve, NurbsCurve, PolyCurve, PolylineCurve,
};
use geom_core::surface::{
    ConeSurface, CylinderSurface, ExtrusionSurface, NurbsSurface, PlaneSurface, RevolutionSurface,
    SphereSurface, TorusSurface,
};
use geom_core::{Point3, Surface, Vec3};

use geom_ops::surface_edit::{
    closed_uv_polygon, distance_point_to_uv_polyline, FULL_TURN, HALF_TURN, MAX_LATITUDE,
    MIN_LATITUDE,
};
use geom_ops::uv::point_in_polygon;
use geom_ops::{
    curve_to_uv_curve, face_area, face_natural_domain, face_outer_uv_loop, face_uv_loops,
    natural_domain_from_polygon, project_curve_to_surface, sample_pcurve, sample_surface_segment,
    ProjectionOptions, Uv,
};

/* ───────────────────────── 曲面 ───────────────────────── */

fn plane_xy() -> Surface {
    Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
    })
}

fn cylinder(radius: f64) -> Surface {
    Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius,
    })
}

fn cone(half_angle: f64) -> Surface {
    Surface::Cone(ConeSurface {
        apex: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        half_angle,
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

/// 抛物柱面 `S(u, v) = (2u-1, v, (2u-1)^2)`。
fn curved_patch() -> Surface {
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

/* ───────────────────────── 曲线 ───────────────────────── */

fn line3(start: Point3, end: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start,
        end,
    })
}

fn line2(a: Uv, b: Uv) -> Curve {
    line3(Point3::new(a[0], a[1], 0.0), Point3::new(b[0], b[1], 0.0))
}

fn arc2(center: Uv, radius: f64, start: f64, end: f64) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::new(center[0], center[1], 0.0),
        radius,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: start,
        end_angle: end,
    })
}

fn circle2(center: Uv, radius: f64) -> Curve {
    arc2(center, radius, 0.0, TAU)
}

fn polyline2(points: &[Uv], closed: bool) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points: points
            .iter()
            .map(|point| Point3::new(point[0], point[1], 0.0))
            .collect(),
        closed,
    })
}

fn square_loop(min: Uv, max: Uv) -> Vec<Curve> {
    vec![
        line2(min, [max[0], min[1]]),
        line2([max[0], min[1]], max),
        line2(max, [min[0], max[1]]),
        line2([min[0], max[1]], min),
    ]
}

/* ───────────────────────── Brep 构造器 ───────────────────────── */

/// 用 2D pcurve 构造一个面（每个环是若干条曲线，按顺序拼接）。
fn face_brep(surface: Surface, loops: Vec<(LoopKind, Vec<Curve>)>) -> Brep {
    let mut brep = Brep::new(1e-9);
    brep.surfaces.push(surface);
    let mut loop_indices = Vec::with_capacity(loops.len());
    for (kind, curves) in loops {
        let mut trims = Vec::with_capacity(curves.len());
        for curve in curves {
            let curve_index = brep.curves.len();
            brep.curves.push(curve);
            let trim_index = brep.trims.len();
            brep.trims.push(Trim {
                curve_2d: Some(curve_index),
                curve_3d: None,
                edge: None,
                reversed: false,
                tolerance: 1e-9,
                start: None,
                end: None,
            });
            trims.push(trim_index);
        }
        loop_indices.push(brep.loops.len());
        brep.loops.push(Loop { kind, trims });
    }
    brep.faces.push(Face {
        surface: 0,
        loops: loop_indices,
        reversed: false,
    });
    brep
}

/// 只用 3D 边曲线（无 pcurve）构造一个面：强制走投影路径。
fn face_brep_3d(surface: Surface, curves: Vec<Curve>) -> Brep {
    let mut brep = Brep::new(1e-9);
    brep.surfaces.push(surface);
    let mut trims = Vec::with_capacity(curves.len());
    for curve in curves {
        let curve_index = brep.curves.len();
        brep.curves.push(curve);
        let trim_index = brep.trims.len();
        brep.trims.push(Trim {
            curve_2d: None,
            curve_3d: Some(curve_index),
            edge: None,
            reversed: false,
            tolerance: 1e-9,
            start: None,
            end: None,
        });
        trims.push(trim_index);
    }
    let loop_index = brep.loops.len();
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims,
    });
    brep.faces.push(Face {
        surface: 0,
        loops: vec![loop_index],
        reversed: false,
    });
    brep
}

fn rectangle_brep(surface: Surface, min: Uv, max: Uv) -> Brep {
    face_brep(surface, vec![(LoopKind::Outer, square_loop(min, max))])
}

/* ───────────────────────── 曲线投影：解析曲面 ───────────────────────── */

#[test]
fn analytic_projection_is_exact_on_all_analytic_surfaces() {
    // 圆柱：半径 2、z=1.5 的整圆。
    let report = project_curve_to_surface(
        &circle_on_plane(Point3::new(0.0, 0.0, 1.5), 2.0),
        &cylinder(2.0),
        &ProjectionOptions::default(),
    )
    .unwrap();
    assert!(
        report.max_residual < 1e-9,
        "residual = {}",
        report.max_residual
    );
    for sample in &report.samples {
        assert!((sample.v - 1.5).abs() < 1e-9, "v = {}", sample.v);
        let radius = (sample.point.x.powi(2) + sample.point.y.powi(2)).sqrt();
        assert!((radius - 2.0).abs() < 1e-9);
    }

    // 圆锥（半角 45°）：z=2、半径 2 的整圆恰在锥面上，v = 2。
    let report = project_curve_to_surface(
        &circle_on_plane(Point3::new(0.0, 0.0, 2.0), 2.0),
        &cone(FRAC_PI_2 / 2.0),
        &ProjectionOptions::default(),
    )
    .unwrap();
    assert!(
        report.max_residual < 1e-9,
        "residual = {}",
        report.max_residual
    );
    for sample in &report.samples {
        assert!((sample.v - 2.0).abs() < 1e-9, "v = {}", sample.v);
    }

    // 球：z=0 的赤道圆。
    let report = project_curve_to_surface(
        &circle_on_plane(Point3::ORIGIN, 1.0),
        &sphere(1.0),
        &ProjectionOptions::default(),
    )
    .unwrap();
    assert!(report.max_residual < 1e-9);
    for sample in &report.samples {
        assert!(sample.v.abs() < 1e-9, "v = {}", sample.v);
        let expected = sample.point.y.atan2(sample.point.x).rem_euclid(TAU);
        let difference = (sample.u - expected).abs();
        let circular = difference.min((TAU - difference).abs());
        assert!(circular < 1e-9, "u = {}，expected = {expected}", sample.u);
    }

    // 圆环：管顶（z = minor）半径 = major 的圆，v = π/2。
    let report = project_curve_to_surface(
        &circle_on_plane(Point3::new(0.0, 0.0, 0.5), 2.0),
        &torus(2.0, 0.5),
        &ProjectionOptions::default(),
    )
    .unwrap();
    assert!(report.max_residual < 1e-9);
    for sample in &report.samples {
        assert!((sample.v - FRAC_PI_2).abs() < 1e-9, "v = {}", sample.v);
    }

    // 平面：采样点 u/v 就是投影坐标。
    let curve = line3(Point3::new(0.2, 0.3, 0.0), Point3::new(0.8, 0.5, 0.0));
    let report =
        project_curve_to_surface(&curve, &plane_xy(), &ProjectionOptions::default()).unwrap();
    for sample in &report.samples {
        assert!((sample.u - sample.point.x).abs() < 1e-12);
        assert!((sample.v - sample.point.y).abs() < 1e-12);
    }
}

fn circle_on_plane(center: Point3, radius: f64) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center,
        radius,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    })
}

#[test]
fn analytic_projection_error_paths() {
    let options = ProjectionOptions::default();
    let curve = line3(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
    let cases: Vec<(&'static str, Surface, &'static str)> = vec![
        (
            "plane-axes",
            Surface::Plane(PlaneSurface {
                origin: Point3::ORIGIN,
                normal: Vec3::Z,
                x_axis: Vec3::Z,
            }),
            "project.plane-axes",
        ),
        (
            "cylinder-axis",
            Surface::Cylinder(CylinderSurface {
                origin: Point3::ORIGIN,
                axis: Vec3::ZERO,
                x_axis: Vec3::X,
                radius: 1.0,
            }),
            "cylinder.axis",
        ),
        (
            "cylinder-x-axis",
            Surface::Cylinder(CylinderSurface {
                origin: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::ZERO,
                radius: 1.0,
            }),
            "cylinder.xAxis",
        ),
        (
            "cone-axis",
            Surface::Cone(ConeSurface {
                apex: Point3::ORIGIN,
                axis: Vec3::ZERO,
                x_axis: Vec3::X,
                half_angle: FRAC_PI_2 / 2.0,
            }),
            "cone.axis",
        ),
        (
            "cone-x-axis",
            Surface::Cone(ConeSurface {
                apex: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::ZERO,
                half_angle: FRAC_PI_2 / 2.0,
            }),
            "cone.xAxis",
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
            "torus.axis",
        ),
        (
            "torus-x-axis",
            Surface::Torus(TorusSurface {
                center: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::ZERO,
                major_radius: 2.0,
                minor_radius: 0.5,
            }),
            "torus.xAxis",
        ),
    ];
    for (label, surface, code) in cases {
        let error = project_curve_to_surface(&curve, &surface, &options).unwrap_err();
        assert_eq!(error.code, code, "{label}: {error}");
    }

    // 球心 / 圆柱轴 / 圆锥顶点 / 圆环轴上的点：解析反解返回 None，必须报错。
    let through_center = line3(Point3::new(-1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
    let error = project_curve_to_surface(&through_center, &sphere(1.0), &options).unwrap_err();
    assert_eq!(error.code, "project.surface");

    let axis_line = line3(Point3::new(0.0, 0.0, -1.0), Point3::new(0.0, 0.0, 1.0));
    for surface in [cylinder(1.0), cone(FRAC_PI_2), torus(2.0, 0.5)] {
        let error = project_curve_to_surface(&axis_line, &surface, &options).unwrap_err();
        assert_eq!(error.code, "project.surface", "{}", surface.kind());
    }
}

/* ───────────────────────── 曲线投影：数值曲面 ───────────────────────── */

#[test]
fn numeric_projection_uses_seeds_and_reports_hits() {
    // 曲线落在双线性面片上：数值反解 + C-S 诊断（无横截命中）。
    let curve = line3(Point3::new(0.2, 0.5, 0.0), Point3::new(0.8, 0.5, 0.0));
    let report =
        project_curve_to_surface(&curve, &bilinear_patch(), &ProjectionOptions::default()).unwrap();
    assert!(report.max_residual < 1e-9);
    for sample in &report.samples {
        assert!((sample.u - sample.point.x).abs() < 1e-7);
        assert!((sample.v - 0.5).abs() < 1e-7);
    }

    // 横截曲线：C-S 命中作为 Newton 种子写进报告。
    let crossing = line3(Point3::new(0.5, 0.5, -1.0), Point3::new(0.5, 0.5, 1.0));
    let report = project_curve_to_surface(
        &crossing,
        &bilinear_patch(),
        &ProjectionOptions {
            require_on_surface: false,
            ..ProjectionOptions::default()
        },
    )
    .unwrap();
    assert!(!report.intersection_hits.is_empty(), "应记录 C-S 命中");
    let hit = report.intersection_hits[0];
    assert!((hit.u - 0.5).abs() < 1e-6, "hit.u = {}", hit.u);
    assert!((hit.v - 0.5).abs() < 1e-6, "hit.v = {}", hit.v);
    assert!(report.max_residual > 1e-6, "不在面上时残差应非零");
}

#[test]
fn numeric_projection_revolution_and_extrusion() {
    // 旋转曲面：轮廓在 x=1、z∈[0,2] 的直线上；同一条线落在曲面上（u=0）。
    let revolution = Surface::Revolution(RevolutionSurface {
        curve: line3(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 2.0)),
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: None,
        v_domain: None,
    });
    let curve = line3(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 2.0));
    let report =
        project_curve_to_surface(&curve, &revolution, &ProjectionOptions::default()).unwrap();
    assert!(
        report.max_residual < 1e-8,
        "residual = {}",
        report.max_residual
    );
    // 落在曲面上 → C-S 给重合 warning，不返回离散命中。
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.contains("重合")),
        "warnings = {:?}",
        report.warnings
    );

    // 拉伸曲面（u 无界）：曲线落在面片上，u 由投影点反推。
    let extrusion = Surface::Extrusion(ExtrusionSurface {
        profile: line3(Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)),
        vector: Vec3::X,
        u_domain: None,
        v_domain: None,
    });
    let curve = line3(Point3::new(0.2, 0.5, 0.0), Point3::new(0.8, 0.5, 0.0));
    let report =
        project_curve_to_surface(&curve, &extrusion, &ProjectionOptions::default()).unwrap();
    assert!(
        report.max_residual < 1e-8,
        "residual = {}",
        report.max_residual
    );
    for sample in &report.samples {
        assert!((sample.u - sample.point.x).abs() < 1e-7, "u = {}", sample.u);
        assert!((sample.v - 0.5).abs() < 1e-7, "v = {}", sample.v);
    }

    // 拉伸曲面显式有限 u 域：u=0.5 对应一半 vector。
    let bounded = Surface::Extrusion(ExtrusionSurface {
        profile: line3(Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)),
        vector: Vec3::new(2.0, 0.0, 0.0),
        u_domain: Some([0.0, 1.0]),
        v_domain: Some([0.0, 1.0]),
    });
    let curve = line3(Point3::new(1.0, 0.25, 0.0), Point3::new(1.0, 0.75, 0.0));
    let report = project_curve_to_surface(&curve, &bounded, &ProjectionOptions::default()).unwrap();
    assert!(report.max_residual < 1e-8);
    for sample in &report.samples {
        assert!((sample.u - 0.5).abs() < 1e-7, "u = {}", sample.u);
    }
}

#[test]
fn projection_options_and_domain_errors() {
    let curve = line3(Point3::new(0.2, 0.5, 0.0), Point3::new(0.8, 0.5, 0.0));
    for tolerance in [-1.0, f64::NAN, f64::INFINITY] {
        let error = project_curve_to_surface(
            &curve,
            &plane_xy(),
            &ProjectionOptions {
                tolerance,
                ..ProjectionOptions::default()
            },
        )
        .unwrap_err();
        assert_eq!(error.code, "project.tolerance", "tolerance = {tolerance}");
    }

    // 拉伸向量为零：无法推导 u 域。
    let zero_vector = Surface::Extrusion(ExtrusionSurface {
        profile: line3(Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)),
        vector: Vec3::ZERO,
        u_domain: None,
        v_domain: None,
    });
    let error =
        project_curve_to_surface(&curve, &zero_vector, &ProjectionOptions::default()).unwrap_err();
    assert_eq!(error.code, "project.surface-domain");

    // 旋转曲面 u 方向无界：不是拉伸曲面，无法推导。
    let unbounded_u = Surface::Revolution(RevolutionSurface {
        curve: line3(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 2.0)),
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: Some([f64::NEG_INFINITY, f64::INFINITY]),
        v_domain: None,
    });
    let error =
        project_curve_to_surface(&curve, &unbounded_u, &ProjectionOptions::default()).unwrap_err();
    assert_eq!(error.code, "project.surface-domain");

    // 旋转曲面 v 方向无界：M4.1 不支持数值反解。
    let unbounded_v = Surface::Revolution(RevolutionSurface {
        curve: line3(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 2.0)),
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: None,
        v_domain: Some([0.0, f64::INFINITY]),
    });
    let error =
        project_curve_to_surface(&curve, &unbounded_v, &ProjectionOptions::default()).unwrap_err();
    assert_eq!(error.code, "project.surface-domain");

    // NURBS 结点域非法：surface_domain 返回 None。
    let broken_nurbs = Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)],
            vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    });
    let error =
        project_curve_to_surface(&curve, &broken_nurbs, &ProjectionOptions::default()).unwrap_err();
    assert_eq!(error.code, "project.surface-domain");

    // 拉伸曲面轮廓参数域非法：u 域推导失败（v 方向回退 [0,1] 不报错）。
    let broken_profile = Surface::Extrusion(ExtrusionSurface {
        profile: Curve::Nurbs(NurbsCurve {
            reversed: false,
            degree: 2,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)],
            weights: Vec::new(),
            rational: false,
            closed: false,
            periodic: false,
        }),
        vector: Vec3::X,
        u_domain: None,
        v_domain: None,
    });
    let error = project_curve_to_surface(&curve, &broken_profile, &ProjectionOptions::default())
        .unwrap_err();
    assert_eq!(error.code, "project.surface-domain");

    // 拉伸曲面采样点投影完全重合：u 域推导失败。
    let degenerate_points = Surface::Extrusion(ExtrusionSurface {
        profile: line3(Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)),
        vector: Vec3::X,
        u_domain: None,
        v_domain: None,
    });
    let along_z = line3(Point3::new(0.0, 0.5, -1.0), Point3::new(0.0, 0.5, 1.0));
    let error =
        project_curve_to_surface(&along_z, &degenerate_points, &ProjectionOptions::default())
            .unwrap_err();
    assert_eq!(error.code, "project.surface-domain");
}

/* ───────────────────────── 曲线 → UV pcurve ───────────────────────── */

#[test]
fn curve_to_uv_curve_maps_each_curve_type_on_isometric_plane() {
    let options = ProjectionOptions::default();
    let plane = plane_xy();

    let mapped = curve_to_uv_curve(
        &line3(Point3::new(1.0, 2.0, 0.0), Point3::new(3.0, 5.0, 0.0)),
        &plane,
        &options,
    )
    .unwrap();
    match mapped {
        Curve::Line(line) => {
            assert!((line.start.x - 1.0).abs() < 1e-12 && (line.start.y - 2.0).abs() < 1e-12);
            assert!((line.end.x - 3.0).abs() < 1e-12 && (line.end.y - 5.0).abs() < 1e-12);
        }
        other => panic!("直线 pcurve 应保持 Line，实际 {other:?}"),
    }

    let polyline = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
        ],
        closed: true,
    });
    let mapped = curve_to_uv_curve(&polyline, &plane, &options).unwrap();
    match &mapped {
        Curve::Polyline(mapped) => {
            assert!(mapped.closed, "闭合折线映射后应闭合");
            // 闭合重复点被去掉。
            assert_eq!(mapped.points.len(), 3);
        }
        other => panic!("折线 pcurve 应保持 Polyline，实际 {other:?}"),
    }

    let arc = CircleOrArc::arc(Point3::new(1.0, 2.0, 0.0), 0.5, 0.0, FRAC_PI_2);
    let mapped = curve_to_uv_curve(&arc, &plane, &options).unwrap();
    match mapped {
        Curve::Arc(mapped) => {
            assert!((mapped.center.x - 1.0).abs() < 1e-12);
            assert!((mapped.center.y - 2.0).abs() < 1e-12);
            assert!((mapped.radius - 0.5).abs() < 1e-12);
            assert!((mapped.end_angle - FRAC_PI_2).abs() < 1e-12);
        }
        other => panic!("圆弧 pcurve 应保持 Arc，实际 {other:?}"),
    }

    let ellipse = Curve::Ellipse(EllipseCurve {
        reversed: false,
        center: Point3::new(1.0, 1.0, 0.0),
        normal: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: 2.0,
        minor_radius: 1.0,
        start_angle: 0.0,
        end_angle: PI,
    });
    let mapped = curve_to_uv_curve(&ellipse, &plane, &options).unwrap();
    match mapped {
        Curve::Ellipse(mapped) => {
            assert!((mapped.center.x - 1.0).abs() < 1e-12);
            assert!((mapped.center.y - 1.0).abs() < 1e-12);
            assert!((mapped.major_radius - 2.0).abs() < 1e-12);
            assert!((mapped.x_axis.x - 1.0).abs() < 1e-12);
        }
        other => panic!("椭圆 pcurve 应保持 Ellipse，实际 {other:?}"),
    }

    let nurbs = Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
        ],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    });
    let mapped = curve_to_uv_curve(&nurbs, &plane, &options).unwrap();
    match mapped {
        Curve::Nurbs(mapped) => {
            assert_eq!(mapped.control_points.len(), 3);
            assert!((mapped.control_points[1].x - 1.0).abs() < 1e-12);
            assert!((mapped.control_points[1].y - 1.0).abs() < 1e-12);
        }
        other => panic!("NURBS pcurve 应保持 Nurbs，实际 {other:?}"),
    }

    let polycurve = Curve::PolyCurve(
        PolyCurve::new(
            vec![
                line3(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)),
                CircleOrArc::arc(Point3::new(1.0, 1.0, 0.0), 1.0, -FRAC_PI_2, 0.0),
            ],
            Vec::new(),
        )
        .unwrap(),
    );
    let mapped = curve_to_uv_curve(&polycurve, &plane, &options).unwrap();
    match mapped {
        Curve::PolyCurve(mapped) => {
            assert_eq!(mapped.segments.len(), 2);
            assert!(!mapped.continuity.is_empty(), "应记录段间连续性");
        }
        other => panic!("复合曲线 pcurve 应保持 PolyCurve，实际 {other:?}"),
    }
}

/// 小工具：避免用例里重复写 ArcCurve 字段。
struct CircleOrArc;
impl CircleOrArc {
    fn arc(center: Point3, radius: f64, start: f64, end: f64) -> Curve {
        Curve::Arc(ArcCurve {
            reversed: false,
            center,
            radius,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: start,
            end_angle: end,
        })
    }
}

#[test]
fn curve_to_uv_curve_falls_back_to_sampled_polyline() {
    let options = ProjectionOptions::default();

    // 平面轴被缩放（x_axis 长 2）：非等距映射 → 采样折线。
    let scaled_plane = Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::new(2.0, 0.0, 0.0),
    });
    let mapped = curve_to_uv_curve(
        &line3(Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 1.0, 0.0)),
        &scaled_plane,
        &options,
    )
    .unwrap();
    assert!(matches!(mapped, Curve::Polyline(_)));

    // 非等距平面上的圆弧/椭圆：只能投影采样（参数域保持为折线）。
    let scaled_arc = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::new(1.0, 1.0, 0.0),
        radius: 0.5,
        normal: Vec3::new(0.0, 0.0, 2.0),
        x_axis: Vec3::new(2.0, 0.0, 0.0),
        start_angle: 0.0,
        end_angle: FRAC_PI_2,
    });
    let mapped = curve_to_uv_curve(&scaled_arc, &scaled_plane, &options).unwrap();
    assert!(matches!(mapped, Curve::Polyline(_)));

    // 椭圆法向与平面反向：镜像不能直接复参数角 → 采样。
    let mirrored = Curve::Ellipse(EllipseCurve {
        reversed: false,
        center: Point3::ORIGIN,
        normal: Vec3::new(0.0, 0.0, -1.0),
        x_axis: Vec3::X,
        major_radius: 1.0,
        minor_radius: 0.5,
        start_angle: 0.0,
        end_angle: PI,
    });
    let mapped = curve_to_uv_curve(&mirrored, &scaled_plane, &options).unwrap();
    assert!(matches!(mapped, Curve::Polyline(_)));

    // 椭圆的 x_axis 非单位长：走投影采样。
    let scaled_ellipse = Curve::Ellipse(EllipseCurve {
        reversed: false,
        center: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::new(2.0, 0.0, 0.0),
        major_radius: 1.0,
        minor_radius: 0.5,
        start_angle: 0.0,
        end_angle: PI,
    });
    let mapped = curve_to_uv_curve(&scaled_ellipse, &scaled_plane, &options).unwrap();
    assert!(matches!(mapped, Curve::Polyline(_)));

    // NURBS 曲面（数值反解）：任意曲线都退化为采样折线。
    let mapped = curve_to_uv_curve(
        &line3(Point3::new(0.2, 0.5, 0.0), Point3::new(0.8, 0.5, 0.0)),
        &bilinear_patch(),
        &options,
    )
    .unwrap();
    assert!(matches!(mapped, Curve::Polyline(_)));

    // 闭合曲线投影到数值曲面：闭合标记 + 去重复点。
    let circle = CircleOrArc::arc(Point3::new(0.5, 0.5, 0.0), 0.2, 0.0, TAU);
    let mapped = curve_to_uv_curve(&circle, &bilinear_patch(), &options).unwrap();
    match mapped {
        Curve::Polyline(mapped) => assert!(mapped.closed),
        other => panic!("闭合曲线应得到闭合折线，实际 {other:?}"),
    }
}

#[test]
fn curve_to_uv_curve_degenerate_inputs_are_rejected() {
    let options = ProjectionOptions::default();

    // 垂直于平面的直线：两个端点投影到同一点。
    let perpendicular = line3(Point3::new(1.0, 1.0, -1.0), Point3::new(1.0, 1.0, 1.0));
    let error = curve_to_uv_curve(&perpendicular, &plane_xy(), &options).unwrap_err();
    assert_eq!(error.code, "trim.degenerate-projection");

    // 单点折线：参数域内不足 2 个点。
    let single = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![Point3::new(1.0, 1.0, 0.0)],
        closed: false,
    });
    let error = curve_to_uv_curve(&single, &plane_xy(), &options).unwrap_err();
    assert!(
        error.code == "trim.degenerate-projection" || error.code == "trim.pcurve",
        "实际 {}",
        error.code
    );

    // 零扫掠角圆弧。
    let zero_sweep = CircleOrArc::arc(Point3::ORIGIN, 1.0, 1.0, 1.0);
    let error = curve_to_uv_curve(&zero_sweep, &plane_xy(), &options).unwrap_err();
    assert!(
        error.code == "trim.arc" || error.code == "curve.degenerate",
        "实际 {}",
        error.code
    );
}

/* ───────────────────────── UV 环 ───────────────────────── */

#[test]
fn face_uv_loops_reports_outer_and_inner_loops() {
    let brep = face_brep(
        plane_xy(),
        vec![
            (LoopKind::Outer, square_loop([0.0, 0.0], [2.0, 3.0])),
            (LoopKind::Inner, vec![circle2([1.0, 1.5], 0.5)]),
        ],
    );
    let loops = face_uv_loops(&brep, 0, 1e-9).unwrap();
    assert_eq!(loops.len(), 2);
    assert_eq!(loops[0].kind, LoopKind::Outer);
    assert_eq!(loops[1].kind, LoopKind::Inner);
    assert_eq!(loops[0].points.len(), 4);
    assert!(
        loops[1].points.len() > 8,
        "圆采样点 = {}",
        loops[1].points.len()
    );
    assert_eq!(loops[0].trims.len(), 4);
    // 内环按使用方向应保持逆时针（面积符号与 kind 无关，这里只检查非零）。
    let inner_area = geom_ops::uv::polygon_area(&loops[1].points);
    assert!(
        (inner_area - PI * 0.25).abs() < 5e-3,
        "inner_area = {inner_area}"
    );

    let outer = face_outer_uv_loop(&brep, 0, 1e-9).unwrap();
    assert_eq!(outer.kind, LoopKind::Outer);
    assert_eq!(outer.points.len(), 4);
}

#[test]
fn face_uv_loops_uses_3d_curves_when_pcurve_missing() {
    let brep = face_brep_3d(
        plane_xy(),
        vec![
            line3(Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)),
            line3(Point3::new(2.0, 0.0, 0.0), Point3::new(2.0, 1.0, 0.0)),
            line3(Point3::new(2.0, 1.0, 0.0), Point3::new(0.0, 1.0, 0.0)),
            line3(Point3::new(0.0, 1.0, 0.0), Point3::new(0.0, 0.0, 0.0)),
        ],
    );
    let loops = face_uv_loops(&brep, 0, 1e-9).unwrap();
    assert_eq!(loops.len(), 1);
    assert_eq!(loops[0].points.len(), 4);
    let area = geom_ops::uv::polygon_area(&loops[0].points);
    assert!((area - 2.0).abs() < 1e-6, "area = {area}");
}

#[test]
fn face_uv_loops_handles_reversed_curves() {
    // 2D pcurve 的 reversed 直接反转点列。
    let mut brep = face_brep(
        plane_xy(),
        vec![(LoopKind::Outer, square_loop([0.0, 0.0], [2.0, 1.0]))],
    );
    // 环中的边整体反向：trim 顺序反转 + 每条曲线 reversed，点列绕向翻转。
    for trim in &mut brep.trims {
        trim.reversed = true;
        if let Some(index) = trim.curve_2d {
            if let Curve::Line(line) = &mut brep.curves[index] {
                line.reversed = true;
            }
        }
    }
    brep.loops[0].trims.reverse();
    let loops = face_uv_loops(&brep, 0, 1e-9).unwrap();
    assert_eq!(loops[0].points.len(), 4);
    // 反向环的绕向必须与原环相反。
    assert!(
        geom_ops::uv::signed_area(&loops[0].points) < 0.0,
        "points = {:?}",
        loops[0].points
    );

    // 3D trim 的 reversed 同样反转投影点列。
    let mut brep = face_brep_3d(
        plane_xy(),
        vec![
            line3(Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)),
            line3(Point3::new(2.0, 0.0, 0.0), Point3::new(2.0, 1.0, 0.0)),
            line3(Point3::new(2.0, 1.0, 0.0), Point3::new(0.0, 1.0, 0.0)),
            line3(Point3::new(0.0, 1.0, 0.0), Point3::new(0.0, 0.0, 0.0)),
        ],
    );
    brep.loops[0].trims.reverse();
    for trim in &mut brep.trims {
        trim.reversed = true;
    }
    let loops = face_uv_loops(&brep, 0, 1e-9).unwrap();
    assert_eq!(loops[0].points.len(), 4);
    assert!(geom_ops::uv::signed_area(&loops[0].points) < 0.0);
}

#[test]
fn face_uv_loops_error_paths_are_stable() {
    // face 索引越界。
    let empty = Brep::new(1e-9);
    let error = face_uv_loops(&empty, 0, 1e-9).unwrap_err();
    assert_eq!(error.code, "face.index");

    // surface 索引越界。
    let mut brep = rectangle_brep(plane_xy(), [0.0, 0.0], [1.0, 1.0]);
    brep.faces[0].surface = 7;
    let error = face_uv_loops(&brep, 0, 1e-9).unwrap_err();
    assert_eq!(error.code, "face.surface");

    // loop 索引越界。
    let mut brep = rectangle_brep(plane_xy(), [0.0, 0.0], [1.0, 1.0]);
    brep.faces[0].loops[0] = 9;
    let error = face_uv_loops(&brep, 0, 1e-9).unwrap_err();
    assert_eq!(error.code, "face.loop");

    // trim 索引越界。
    let mut brep = rectangle_brep(plane_xy(), [0.0, 0.0], [1.0, 1.0]);
    brep.loops[0].trims[0] = 9;
    let error = face_uv_loops(&brep, 0, 1e-9).unwrap_err();
    assert_eq!(error.code, "trim.index");

    // curve_2d 索引越界。
    let mut brep = rectangle_brep(plane_xy(), [0.0, 0.0], [1.0, 1.0]);
    brep.trims[0].curve_2d = Some(42);
    let error = face_uv_loops(&brep, 0, 1e-9).unwrap_err();
    assert_eq!(error.code, "trim.curve2d");

    // curve_3d 索引越界。
    let mut brep = face_brep_3d(
        plane_xy(),
        vec![line3(
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        )],
    );
    brep.trims[0].curve_3d = Some(42);
    let error = face_uv_loops(&brep, 0, 1e-9).unwrap_err();
    assert_eq!(error.code, "trim.curve3d");

    // trim 既没有 2D 也没有 3D 曲线。
    let mut brep = rectangle_brep(plane_xy(), [0.0, 0.0], [1.0, 1.0]);
    brep.trims[0].curve_2d = None;
    let error = face_uv_loops(&brep, 0, 1e-9).unwrap_err();
    assert_eq!(error.code, "trim.no-uv");

    // 只有一条直线 trim 的环：首尾相距 1，必须报不闭合（不当作退化环）。
    let single_line = face_brep(
        plane_xy(),
        vec![(LoopKind::Outer, vec![line2([0.0, 0.0], [1.0, 0.0])])],
    );
    let error = face_uv_loops(&single_line, 0, 1e-9).unwrap_err();
    assert_eq!(error.code, "loop.not-closed");

    // 首尾不闭合（最后一条线没回到起点）。
    let not_closed = face_brep(
        plane_xy(),
        vec![(
            LoopKind::Outer,
            vec![
                line2([0.0, 0.0], [2.0, 0.0]),
                line2([2.0, 0.0], [2.0, 1.0]),
                line2([2.0, 1.0], [0.0, 2.0]),
            ],
        )],
    );
    let error = face_uv_loops(&not_closed, 0, 1e-9).unwrap_err();
    assert_eq!(error.code, "loop.not-closed");

    // 没有 outer 环。
    let inner_only = face_brep(
        plane_xy(),
        vec![(LoopKind::Inner, square_loop([0.0, 0.0], [1.0, 1.0]))],
    );
    let error = face_outer_uv_loop(&inner_only, 0, 1e-9).unwrap_err();
    assert_eq!(error.code, "face.outer-loop");

    // 空环。
    let empty_loop = face_brep(plane_xy(), vec![(LoopKind::Outer, Vec::new())]);
    let error = face_uv_loops(&empty_loop, 0, 1e-9).unwrap_err();
    assert_eq!(error.code, "loop.degenerate");

    // 2D pcurve 采样不足 2 点：退化直线导致 to_nurbs 报错。
    let mut brep = rectangle_brep(plane_xy(), [0.0, 0.0], [1.0, 1.0]);
    brep.curves[0] = line2([0.5, 0.5], [0.5, 0.5]);
    let error = face_uv_loops(&brep, 0, 1e-9).unwrap_err();
    assert_eq!(error.code, "curve.degenerate");
}

/* ───────────────────────── 自然域 ───────────────────────── */

#[test]
fn face_natural_domain_prefers_recorded_then_bbox() {
    // 无记录 + 平面（两方向无界）→ 外环包围盒。
    let brep = rectangle_brep(plane_xy(), [1.0, 2.0], [4.0, 6.0]);
    let domain = face_natural_domain(&brep, 0, 1e-9).unwrap();
    assert_eq!(domain.u, [1.0, 4.0]);
    assert_eq!(domain.v, [2.0, 6.0]);

    // 圆柱 u 有限（[0,2π]）、v 无界 → v 取外环包围盒。
    let brep = rectangle_brep(cylinder(2.0), [0.5, 1.0], [2.0, 3.0]);
    let domain = face_natural_domain(&brep, 0, 1e-9).unwrap();
    assert_eq!(domain.u, [0.0, TAU]);
    assert_eq!(domain.v, [1.0, 3.0]);

    // NURBS 曲面两方向都有限 → 直接用曲面结点域。
    let brep = rectangle_brep(bilinear_patch(), [0.2, 0.2], [0.8, 0.8]);
    let domain = face_natural_domain(&brep, 0, 1e-9).unwrap();
    assert_eq!(domain.u, [0.0, 1.0]);
    assert_eq!(domain.v, [0.0, 1.0]);

    // 有记录且有效 → 优先记录。
    let mut brep = rectangle_brep(plane_xy(), [0.0, 0.0], [1.0, 1.0]);
    brep.set_face_attributes(
        0,
        FaceAttributes {
            natural_domain: Some(NaturalDomain::new([-2.0, 3.0], [-1.0, 5.0])),
            trim_history: None,
        },
    );
    assert_eq!(face_natural_domain(&brep, 0, 1e-9).unwrap().u, [-2.0, 3.0]);

    // 有记录但非法（逆序）→ 显式报错，不静默改用包围盒。
    let mut brep = rectangle_brep(plane_xy(), [0.0, 0.0], [1.0, 1.0]);
    brep.set_face_attributes(
        0,
        FaceAttributes {
            natural_domain: Some(NaturalDomain::new([3.0, -2.0], [-1.0, 5.0])),
            trim_history: None,
        },
    );
    let error = face_natural_domain(&brep, 0, 1e-9).unwrap_err();
    assert_eq!(error.code, "natural-domain.invalid");

    // face 索引越界。
    let error = face_natural_domain(&Brep::new(1e-9), 0, 1e-9).unwrap_err();
    assert_eq!(error.code, "face.index");
}

#[test]
fn natural_domain_from_polygon_and_polygon_helpers() {
    let triangle = [[0.0, 0.0], [2.0, 0.0], [0.0, 3.0]];
    let domain = natural_domain_from_polygon(&triangle).unwrap();
    assert_eq!(domain.u, [0.0, 2.0]);
    assert_eq!(domain.v, [0.0, 3.0]);
    assert_eq!(natural_domain_from_polygon(&[]), None);
    // 共线：包围盒退化（v 高度 0）→ 非法域。
    assert_eq!(
        natural_domain_from_polygon(&[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]]),
        None
    );

    // 闭合 UV 折线：去重 + 退化（面积 0）返回空。
    let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
    assert_eq!(closed_uv_polygon(&square, 1e-12).len(), 4);
    assert!(closed_uv_polygon(&[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]], 1e-12).is_empty());
    assert_eq!(closed_uv_polygon(&[[0.0, 0.0], [1.0, 0.0]], 1e-12).len(), 2);

    // 点到 UV 折线距离：空/单点返回无穷远。
    assert_eq!(
        distance_point_to_uv_polyline([0.5, 0.5], &[[0.0, 0.0]]),
        f64::INFINITY
    );
    let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let distance = distance_point_to_uv_polyline([0.5, 0.5], &square);
    assert!((distance - 0.5).abs() < 1e-12, "distance = {distance}");

    // 常量与球面纬度一致。
    assert!((FULL_TURN - TAU).abs() < 1e-15);
    assert!((HALF_TURN - PI).abs() < 1e-15);
    assert!((MIN_LATITUDE + FRAC_PI_2).abs() < 1e-15);
    assert!((MAX_LATITUDE - FRAC_PI_2).abs() < 1e-15);
}

/* ───────────────────────── 面积：解析路径 ───────────────────────── */

#[test]
fn face_area_plane_and_cylinder_with_holes_are_analytic() {
    // 平面矩形 2×3，内环圆孔半径 0.5。
    let brep = face_brep(
        plane_xy(),
        vec![
            (LoopKind::Outer, square_loop([0.0, 0.0], [2.0, 3.0])),
            (LoopKind::Inner, vec![circle2([1.0, 1.5], 0.5)]),
        ],
    );
    let area = face_area(&brep, 0, 1e-9).unwrap();
    let expected = 6.0 - PI * 0.25;
    assert!((area - expected).abs() < 1e-9, "area = {area}");

    // 圆柱面：R·ΔuΔv - R·πr²。
    let brep = face_brep(
        cylinder(2.0),
        vec![
            (LoopKind::Outer, square_loop([0.0, 0.0], [PI, 3.0])),
            (LoopKind::Inner, vec![circle2([1.0, 1.0], 0.25)]),
        ],
    );
    let area = face_area(&brep, 0, 1e-9).unwrap();
    let expected = 2.0 * (PI * 3.0 - PI * 0.25 * 0.25);
    assert!((area - expected).abs() < 1e-8, "area = {area}");
}

#[test]
fn face_area_green_integral_covers_all_pcurve_types() {
    // 圆弧（标准基）：πr²。
    let brep = face_brep(
        plane_xy(),
        vec![(LoopKind::Outer, vec![circle2([1.0, 2.0], 0.75)])],
    );
    let area = face_area(&brep, 0, 1e-9).unwrap();
    assert!((area - PI * 0.75 * 0.75).abs() < 1e-9, "arc area = {area}");

    // 椭圆：πab。
    let ellipse = Curve::Ellipse(EllipseCurve {
        reversed: false,
        center: Point3::new(1.0, 1.0, 0.0),
        normal: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: 2.0,
        minor_radius: 0.5,
        start_angle: 0.0,
        end_angle: TAU,
    });
    let brep = face_brep(plane_xy(), vec![(LoopKind::Outer, vec![ellipse])]);
    let area = face_area(&brep, 0, 1e-9).unwrap();
    assert!((area - PI * 1.0).abs() < 1e-7, "ellipse area = {area}");

    // 非标准轴圆弧：回退到 NURBS Green 积分。
    let rotated_arc = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::new(2.0, 1.0, 0.0),
        radius: 0.5,
        normal: Vec3::Z,
        x_axis: Vec3::Y,
        start_angle: 0.0,
        end_angle: TAU,
    });
    let brep = face_brep(plane_xy(), vec![(LoopKind::Outer, vec![rotated_arc])]);
    let area = face_area(&brep, 0, 1e-9).unwrap();
    assert!((area - PI * 0.25).abs() < 1e-6, "rotated arc area = {area}");

    // NURBS 圆：结点分片 + 自适应 Simpson。
    let nurbs_circle = geom_nurbs::to_nurbs(&circle2([0.0, 0.0], 2.0)).unwrap();
    let brep = face_brep(
        plane_xy(),
        vec![(LoopKind::Outer, vec![Curve::Nurbs(nurbs_circle)])],
    );
    let area = face_area(&brep, 0, 1e-9).unwrap();
    assert!((area - PI * 4.0).abs() < 1e-7, "nurbs area = {area}");

    // PolyCurve 方形：逐段 Green 积分。
    let polycurve = Curve::PolyCurve(
        PolyCurve::new(
            vec![
                line2([0.0, 0.0], [2.0, 0.0]),
                line2([2.0, 0.0], [2.0, 3.0]),
                line2([2.0, 3.0], [0.0, 3.0]),
                line2([0.0, 3.0], [0.0, 0.0]),
            ],
            Vec::new(),
        )
        .unwrap(),
    );
    let brep = face_brep(plane_xy(), vec![(LoopKind::Outer, vec![polycurve])]);
    let area = face_area(&brep, 0, 1e-9).unwrap();
    assert!((area - 6.0).abs() < 1e-9, "polycurve area = {area}");

    // 闭合 Polyline：自动补首点成环。
    let polyline = polyline2(&[[0.0, 0.0], [2.0, 0.0], [2.0, 3.0], [0.0, 3.0]], true);
    let brep = face_brep(plane_xy(), vec![(LoopKind::Outer, vec![polyline])]);
    let area = face_area(&brep, 0, 1e-9).unwrap();
    assert!((area - 6.0).abs() < 1e-9, "polyline area = {area}");

    // 反向曲线：usage 方向取负，面积仍取绝对值。
    let reversed_circle = {
        let mut curve = circle2([0.0, 0.0], 1.0);
        if let Curve::Arc(arc) = &mut curve {
            arc.reversed = true;
        }
        curve
    };
    let brep = face_brep(plane_xy(), vec![(LoopKind::Outer, vec![reversed_circle])]);
    let area = face_area(&brep, 0, 1e-9).unwrap();
    assert!((area - PI).abs() < 1e-7, "reversed area = {area}");
}

#[test]
fn face_area_with_3d_only_loop_projects_boundary() {
    let brep = face_brep_3d(
        plane_xy(),
        vec![
            line3(Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)),
            line3(Point3::new(2.0, 0.0, 0.0), Point3::new(2.0, 3.0, 0.0)),
            line3(Point3::new(2.0, 3.0, 0.0), Point3::new(0.0, 3.0, 0.0)),
            line3(Point3::new(0.0, 3.0, 0.0), Point3::new(0.0, 0.0, 0.0)),
        ],
    );
    let area = face_area(&brep, 0, 1e-9).unwrap();
    assert!((area - 6.0).abs() < 1e-8, "area = {area}");

    // 3D trim 反向：点列反转，面积不变。
    let mut brep = face_brep_3d(
        plane_xy(),
        vec![
            line3(Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)),
            line3(Point3::new(2.0, 0.0, 0.0), Point3::new(2.0, 3.0, 0.0)),
            line3(Point3::new(2.0, 3.0, 0.0), Point3::new(0.0, 3.0, 0.0)),
            line3(Point3::new(0.0, 3.0, 0.0), Point3::new(0.0, 0.0, 0.0)),
        ],
    );
    // 统一反向的使用方向：trim 顺序与曲线方向同时反转，仍是同一闭合环。
    brep.loops[0].trims.reverse();
    for trim in &mut brep.trims {
        trim.reversed = true;
    }
    let area = face_area(&brep, 0, 1e-9).unwrap();
    assert!((area - 6.0).abs() < 1e-8, "reversed area = {area}");
}

#[test]
fn face_area_error_paths() {
    // face 索引越界。
    let error = face_area(&Brep::new(1e-9), 0, 1e-9).unwrap_err();
    assert_eq!(error.code, "face.index");

    // surface 索引越界。
    let mut brep = rectangle_brep(plane_xy(), [0.0, 0.0], [1.0, 1.0]);
    brep.faces[0].surface = 3;
    assert_eq!(face_area(&brep, 0, 1e-9).unwrap_err().code, "face.surface");

    // loop 索引越界（解析平面路径）。
    let mut brep = rectangle_brep(plane_xy(), [0.0, 0.0], [1.0, 1.0]);
    brep.faces[0].loops[0] = 5;
    assert_eq!(face_area(&brep, 0, 1e-9).unwrap_err().code, "face.loop");

    // 环内 trim 索引越界。
    let mut brep = rectangle_brep(plane_xy(), [0.0, 0.0], [1.0, 1.0]);
    brep.loops[0].trims[0] = 5;
    assert_eq!(face_area(&brep, 0, 1e-9).unwrap_err().code, "trim.index");

    // curve_2d 索引越界。
    let mut brep = rectangle_brep(plane_xy(), [0.0, 0.0], [1.0, 1.0]);
    brep.trims[0].curve_2d = Some(9);
    assert_eq!(face_area(&brep, 0, 1e-9).unwrap_err().code, "trim.curve2d");

    // 3D 曲线索引越界。
    let mut brep = face_brep_3d(
        plane_xy(),
        vec![line3(
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        )],
    );
    brep.trims[0].curve_3d = Some(9);
    assert_eq!(face_area(&brep, 0, 1e-9).unwrap_err().code, "trim.curve3d");

    // trim 没有 2D/3D 曲线。
    let mut brep = rectangle_brep(plane_xy(), [0.0, 0.0], [1.0, 1.0]);
    brep.trims[0].curve_2d = None;
    assert_eq!(face_area(&brep, 0, 1e-9).unwrap_err().code, "trim.no-uv");
}

/* ───────────────────────── 面积：数值路径 ───────────────────────── */

/// 高密度中点积分参考（仅测试用）：对 UV 多边形内的 |S_u × S_v| 积分。
fn reference_uv_area(surface: &Surface, polygon: &[Uv], samples: usize) -> f64 {
    let mut min = [f64::INFINITY; 2];
    let mut max = [f64::NEG_INFINITY; 2];
    for point in polygon {
        min[0] = min[0].min(point[0]);
        min[1] = min[1].min(point[1]);
        max[0] = max[0].max(point[0]);
        max[1] = max[1].max(point[1]);
    }
    let du = (max[0] - min[0]) / samples as f64;
    let dv = (max[1] - min[1]) / samples as f64;
    let mut total = 0.0;
    for i in 0..samples {
        for j in 0..samples {
            let u = min[0] + (i as f64 + 0.5) * du;
            let v = min[1] + (j as f64 + 0.5) * dv;
            if !point_in_polygon([u, v], polygon) {
                continue;
            }
            let partials = geom_nurbs::surface_derivatives(surface, u, v).unwrap();
            total += partials.du.cross(partials.dv).length() * du * dv;
        }
    }
    total
}

#[test]
fn face_area_nurbs_rectangle_and_curved_subdivision() {
    // 双线性面片：单位正方形，4×4 Gauss 已精确 → fast path。
    let brep = rectangle_brep(bilinear_patch(), [0.0, 0.0], [1.0, 1.0]);
    let area = face_area(&brep, 0, 1e-9).unwrap();
    assert!((area - 1.0).abs() < 1e-12, "area = {area}");

    // 抛物柱面：闭式面积 4∫₀¹√(1+4w²)dw。
    let expected = {
        let w = 1.0_f64;
        let primitive = 0.5 * w * (1.0 + 4.0 * w * w).sqrt() + 0.25 * (2.0 * w).asinh();
        2.0 * primitive
    };
    let brep = rectangle_brep(curved_patch(), [0.0, 0.0], [1.0, 1.0]);
    let area = face_area(&brep, 0, 1e-12).unwrap();
    assert!(
        (area - expected).abs() < 1e-7,
        "area = {area}, expected = {expected}"
    );
}

#[test]
fn face_area_adaptive_tolerance_two_levels() {
    let expected = {
        let w = 1.0_f64;
        let primitive = 0.5 * w * (1.0 + 4.0 * w * w).sqrt() + 0.25 * (2.0 * w).asinh();
        2.0 * primitive
    };
    let brep = rectangle_brep(curved_patch(), [0.0, 0.0], [1.0, 1.0]);
    let coarse = face_area(&brep, 0, 1e-2).unwrap();
    let fine = face_area(&brep, 0, 1e-12).unwrap();
    assert!((coarse - expected).abs() < 1e-2, "coarse = {coarse}");
    assert!((fine - expected).abs() < 1e-7, "fine = {fine}");
    assert!((coarse - fine).abs() < 1e-2);
}

#[test]
fn face_area_nurbs_with_hole_uses_triangle_adaptive_path() {
    // 抛物柱面上带一个近似圆孔（八边形，避免依赖 pcurve 类型）：非矩形单元
    // 必须走耳切 + 自适应三角形积分。
    let hole_points: Vec<Uv> = (0..8)
        .map(|index| {
            let angle = TAU * index as f64 / 8.0;
            [0.5 + 0.2 * angle.cos(), 0.5 + 0.2 * angle.sin()]
        })
        .collect();
    let mut hole_loop = Vec::with_capacity(8);
    for index in 0..8 {
        hole_loop.push(line2(hole_points[index], hole_points[(index + 1) % 8]));
    }
    let brep = face_brep(
        curved_patch(),
        vec![
            (LoopKind::Outer, square_loop([0.0, 0.0], [1.0, 1.0])),
            (LoopKind::Inner, hole_loop),
        ],
    );
    let area = face_area(&brep, 0, 1e-8).unwrap();
    let outer_polygon = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let expected_outer = reference_uv_area(&curved_patch(), &outer_polygon, 400);
    let expected_hole = reference_uv_area(&curved_patch(), &hole_points, 200);
    let expected = expected_outer - expected_hole;
    assert!(
        (area - expected).abs() < 5e-3,
        "area = {area}, expected = {expected}"
    );
    // 带孔面积必须严格小于整面。
    let whole = face_area(
        &rectangle_brep(curved_patch(), [0.0, 0.0], [1.0, 1.0]),
        0,
        1e-8,
    )
    .unwrap();
    assert!(area < whole);
}

/* ───────────────────────── 采样辅助 ───────────────────────── */

#[test]
fn sample_surface_segment_and_pcurve_sampling() {
    // 圆柱上的 UV 直线在 3D 是圆弧：采样点必须都落在圆柱面上且弦高受控。
    let segments = sample_surface_segment(&cylinder(2.0), [0.0, 0.0], [PI, 3.0], 1e-4).unwrap();
    assert!(segments.len() >= 3, "segments = {}", segments.len());
    for point in &segments {
        let radius = (point.x * point.x + point.y * point.y).sqrt();
        assert!((radius - 2.0).abs() < 1e-9, "point = {point:?}");
    }
    // 起点/终点精确。
    assert!(segments[0].approx_eq(Point3::new(2.0, 0.0, 0.0), 1e-12));
    assert!(segments
        .last()
        .unwrap()
        .approx_eq(Point3::new(-2.0, 0.0, 3.0), 1e-9));

    // 零长度 UV 段：仍返回两个重合端点，不 panic。
    let degenerate = sample_surface_segment(&cylinder(2.0), [0.5, 1.0], [0.5, 1.0], 1e-6).unwrap();
    assert_eq!(degenerate.len(), 2);

    // 2D pcurve 采样：直线只需两端点。
    let pcurve = line2([0.0, 0.0], [3.0, 4.0]);
    // 直线结点域 [0,1] 分成 2 个非零区间：采样含端点 + 区间端点。
    let points = sample_pcurve(&pcurve, 1e-9).unwrap();
    assert_eq!(points.len(), 3);
    assert_eq!(points[0], [0.0, 0.0]);
    assert_eq!(points[1], [1.5, 2.0]);
    assert_eq!(points[2], [3.0, 4.0]);

    // 圆弧 pcurve：弦高细分给出 >2 点。
    let circle = circle2([0.0, 0.0], 1.0);
    let points = sample_pcurve(&circle, 1e-6).unwrap();
    assert!(points.len() > 8, "points = {}", points.len());
    for point in &points {
        let radius = (point[0] * point[0] + point[1] * point[1]).sqrt();
        assert!((radius - 1.0).abs() < 1e-9);
    }
}

#[test]
fn isometric_plane_ellipse_fallback_does_not_recurse() {
    // 回归：等距平面快路遇到非单位 xAxis/镜像椭圆会回退到数值投影；
    // 旧实现 sampled_curve_to_uv 重入 curve_to_uv_curve，形成无限递归。
    let surface = plane_xy();
    let cases = [
        EllipseCurve {
            reversed: false,
            center: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::new(2.0, 0.0, 0.0),
            major_radius: 1.0,
            minor_radius: 0.5,
            start_angle: 0.0,
            end_angle: TAU,
        },
        EllipseCurve {
            reversed: false,
            center: Point3::ORIGIN,
            normal: -Vec3::Z,
            x_axis: Vec3::X,
            major_radius: 1.0,
            minor_radius: 0.5,
            start_angle: 0.0,
            end_angle: TAU,
        },
    ];
    for ellipse in cases {
        let uv = curve_to_uv_curve(
            &Curve::Ellipse(ellipse),
            &surface,
            &ProjectionOptions::default(),
        )
        .expect("回退数值投影应返回 UV 折线，而不是递归崩溃");
        match uv {
            Curve::Polyline(polyline) => {
                assert!(polyline.points.len() >= 2);
                assert!(polyline
                    .points
                    .iter()
                    .all(|p| p.x.is_finite() && p.y.is_finite() && p.z.is_finite()));
            }
            other => panic!("预期 Polyline，得到 {other:?}"),
        }
    }
}
