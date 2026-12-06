//! `trim.rs` 内部函数的白盒补测：拓扑边采样、面积收敛、参数环重建、
//! 3D 反投影、环工具、带孔耳切与接缝规则网格。
//!
//! 这些函数是 `pub(crate)`，集成测试只能间接覆盖；这里直接构造 Brep/曲线/
//! 曲面，补正常路径之外的退化、错误与边界分支。不修改任何算法。

#![allow(clippy::float_cmp)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use geom_core::brep::{Edge, Face, Loop, Trim, Vertex};
use geom_core::curve::{ArcCurve, EllipseCurve, LineCurve, NurbsCurve, PolyCurve, PolylineCurve};
use geom_core::surface::{
    ConeSurface, CylinderSurface, ExtrusionSurface, NurbsSurface, PlaneSurface, RevolutionSurface,
    SphereSurface, TorusSurface,
};
use geom_core::Vec3;

use super::*;

/* ───────────────────────── 构造辅助 ───────────────────────── */

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn close(a: f64, b: f64, tolerance: f64) -> bool {
    (a - b).abs() <= tolerance
}

fn line3(start: Point3, end: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start,
        end,
    })
}

fn line2(start: Point2, end: Point2) -> Curve {
    line3(p3(start.x, start.y, 0.0), p3(end.x, end.y, 0.0))
}

fn plane() -> Surface {
    Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
    })
}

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

fn empty_polycurve() -> Curve {
    Curve::PolyCurve(PolyCurve {
        reversed: false,
        segments: Vec::new(),
        segment_domains: Vec::new(),
        continuity: Vec::new(),
        closed: false,
    })
}

fn single_segment_polycurve(start: Point3, end: Point3) -> Curve {
    Curve::PolyCurve(PolyCurve {
        reversed: false,
        segments: vec![line3(start, end)],
        segment_domains: vec![[0.0, 1.0]],
        continuity: Vec::new(),
        closed: false,
    })
}

fn invalid_nurbs() -> Curve {
    // 次数 0：结构非法，curve_domain / evaluate 都返回错误。
    Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 0,
        knots: vec![0.0, 1.0],
        control_points: vec![Point3::ORIGIN],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    })
}

fn flat_nurbs_surface() -> Surface {
    Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![p3(0.0, 0.0, 0.0), p3(0.0, 1.0, 0.0)],
            vec![p3(1.0, 0.0, 0.0), p3(1.0, 1.0, 0.0)],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    })
}

/// 空的拓扑三件套：一个平面面、一条外环、若干 trim。
fn empty_face_brep(surface: Surface) -> Brep {
    let mut brep = Brep::new(1e-6);
    brep.surfaces.push(surface);
    brep.faces.push(Face {
        surface: 0,
        loops: vec![0],
        reversed: false,
    });
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims: Vec::new(),
    });
    brep
}

fn push_trim(brep: &mut Brep, curve_2d: Option<usize>, edge: Option<usize>) -> usize {
    let index = brep.trims.len();
    brep.trims.push(Trim {
        curve_2d,
        curve_3d: None,
        edge,
        reversed: false,
        tolerance: 1e-6,
        start: None,
        end: None,
    });
    index
}

/// 四边形外环（参数域），每个 trim 是一条直线 pcurve。
fn add_polygon_loop(brep: &mut Brep, kind: LoopKind, points: &[(f64, f64)]) -> usize {
    let mut trims = Vec::with_capacity(points.len());
    for index in 0..points.len() {
        let a = p2(points[index].0, points[index].1);
        let b = p2(
            points[(index + 1) % points.len()].0,
            points[(index + 1) % points.len()].1,
        );
        let curve = brep.curves.len();
        brep.curves.push(line2(a, b));
        trims.push(push_trim(brep, Some(curve), None));
    }
    let loop_index = brep.loops.len();
    brep.loops.push(Loop { kind, trims });
    loop_index
}

fn square_polygon() -> Vec<(f64, f64)> {
    vec![(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
}

/* ───────────────────── 拓扑边规范采样 ───────────────────── */

#[test]
fn sample_edge_segment_handles_flat_zero_length_and_depth_limit() {
    let line = line3(Point3::ORIGIN, p3(1.0, 0.0, 0.0));
    let mut params = Vec::new();
    let mut points = Vec::new();
    sample_edge_segment(
        &line,
        0.0,
        Point3::ORIGIN,
        1.0,
        p3(1.0, 0.0, 0.0),
        1e-6,
        0,
        &mut params,
        &mut points,
    )
    .unwrap();
    assert_eq!(params, vec![1.0]);
    assert_eq!(points, vec![p3(1.0, 0.0, 0.0)]);

    // 零长段：首尾同参数同点（曲线中点与端点一致），只推进终点。
    let mut params = Vec::new();
    let mut points = Vec::new();
    sample_edge_segment(
        &line,
        0.5,
        p3(0.5, 0.0, 0.0),
        0.5,
        p3(0.5, 0.0, 0.0),
        1e-6,
        0,
        &mut params,
        &mut points,
    )
    .unwrap();
    assert_eq!(params, vec![0.5]);
    assert_eq!(points, vec![p3(0.5, 0.0, 0.0)]);

    // 深度上限直接收尾，避免病态曲线无限细分。
    let mut params = Vec::new();
    let mut points = Vec::new();
    sample_edge_segment(
        &line,
        0.0,
        Point3::ORIGIN,
        1.0,
        p3(1.0, 0.0, 0.0),
        0.0,
        20,
        &mut params,
        &mut points,
    )
    .unwrap();
    assert_eq!(points.len(), 1);

    // 曲线求值失败向上传播。
    let mut params = Vec::new();
    let mut points = Vec::new();
    assert!(sample_edge_segment(
        &invalid_nurbs(),
        0.0,
        Point3::ORIGIN,
        1.0,
        p3(1.0, 0.0, 0.0),
        1e-6,
        0,
        &mut params,
        &mut points,
    )
    .is_err());

    // 圆弧：紧公差触发递归细分，参数与点一一对应且保留首尾。
    let quarter = arc(Point3::ORIGIN, 1.0, 0.0, FRAC_PI_2);
    let mut params = Vec::new();
    let mut points = vec![arc_point(&quarter, 0.0)];
    sample_edge_segment(
        &quarter,
        0.0,
        arc_point(&quarter, 0.0),
        FRAC_PI_2,
        arc_point(&quarter, FRAC_PI_2),
        1e-4,
        0,
        &mut params,
        &mut points,
    )
    .unwrap();
    assert!(points.len() > 2, "圆弧应被细分为多点：{points:?}");
    assert_eq!(params.len(), points.len() - 1);
    assert_eq!(points.last().copied(), Some(arc_point(&quarter, FRAC_PI_2)));
}

/// 直接调用 `ArcCurve::point_at`（测试内构造的圆弧）。
fn arc_point(curve: &Curve, parameter: f64) -> Point3 {
    curve_point_3d(curve, parameter).unwrap()
}

#[test]
fn build_edge_samples_covers_error_and_snapping_paths() {
    let mut brep = Brep::new(1e-6);
    let line = line3(p3(1.0, 2.0, 3.0), p3(4.0, 5.0, 6.0));
    brep.curves.push(line);
    brep.curves.push(empty_polycurve());
    brep.curves.push(invalid_nurbs());
    brep.vertices.push(Vertex {
        point: p3(10.0, 0.0, 0.0),
        tolerance: 1e-6,
    });
    brep.vertices.push(Vertex {
        point: p3(20.0, 0.0, 0.0),
        tolerance: 1e-6,
    });

    let push_edge = |brep: &mut Brep,
                     curve: usize,
                     start: Option<usize>,
                     end: Option<usize>,
                     domain: Option<[f64; 2]>| {
        brep.edges.push(Edge {
            curve,
            vertex_start: start,
            vertex_end: end,
            tolerance: 1e-6,
            domain,
        });
    };
    // 0：正常边，端点吸附到拓扑顶点。
    push_edge(&mut brep, 0, Some(0), Some(1), Some([0.0, 1.0]));
    // 1：曲线索引越界。
    push_edge(&mut brep, 99, None, None, Some([0.0, 1.0]));
    // 2：曲线无自然域（空复合曲线）。
    push_edge(&mut brep, 1, None, None, None);
    // 3：非有限参数域。
    push_edge(&mut brep, 0, None, None, Some([0.0, f64::NAN]));
    // 4：退化为零区间。
    push_edge(&mut brep, 0, None, None, Some([0.5, 0.5]));
    // 5：求值失败（次数 0 的 NURBS）。
    push_edge(&mut brep, 2, None, None, None);
    // 6：递减参数域，采样按边方向反走。
    push_edge(&mut brep, 0, Some(1), Some(0), Some([1.0, 0.0]));

    let samples = build_edge_samples(&brep, f64::NAN);
    assert_eq!(samples.len(), brep.edges.len());
    let normal = samples[0].as_ref().unwrap();
    assert_eq!(normal.points.first().copied(), Some(p3(10.0, 0.0, 0.0)));
    assert_eq!(normal.points.last().copied(), Some(p3(20.0, 0.0, 0.0)));
    assert_eq!(normal.params.len(), normal.points.len());
    assert!(samples[1].is_none());
    assert!(samples[2].is_none());
    assert!(samples[3].is_none());
    assert!(samples[4].is_none());
    assert!(samples[5].is_none());
    let reversed = samples[6].as_ref().unwrap();
    assert_eq!(reversed.points.first().copied(), Some(p3(20.0, 0.0, 0.0)));
    assert_eq!(reversed.points.last().copied(), Some(p3(10.0, 0.0, 0.0)));
    assert!(reversed.params[0] > *reversed.params.last().unwrap());
}

/* ───────────────────── 边界面积收敛 ───────────────────── */

fn arc_edge_brep() -> Brep {
    let mut brep = Brep::new(1e-6);
    brep.curves.push(arc(Point3::ORIGIN, 1.0, 0.0, FRAC_PI_2));
    brep.edges.push(Edge {
        curve: 0,
        vertex_start: None,
        vertex_end: None,
        tolerance: 1e-6,
        domain: Some([0.0, FRAC_PI_2]),
    });
    brep
}

#[test]
fn refine_edge_samples_rejects_invalid_estimates_and_converges() {
    let brep = arc_edge_brep();
    let mut samples = build_edge_samples(&brep, 100.0);
    assert_eq!(samples[0].as_ref().unwrap().points.len(), 2);

    // 面积估计非有限 / 为零：直接放弃。
    assert!(!refine_edge_samples_for_area(
        &brep,
        &mut samples,
        f64::NAN,
        0.0,
        0.0
    ));
    assert!(!refine_edge_samples_for_area(
        &brep,
        &mut samples,
        0.0,
        0.0,
        0.0
    ));
    // 亏欠低于触发线：不细分。
    assert!(!refine_edge_samples_for_area(
        &brep,
        &mut samples,
        1.0e9,
        0.5,
        0.1
    ));
    assert_eq!(samples[0].as_ref().unwrap().points.len(), 2);

    // 目标配额很紧：首轮细分，第二轮达标即停。
    assert!(refine_edge_samples_for_area(
        &brep,
        &mut samples,
        1.0,
        0.0,
        0.1
    ));
    let refined = samples[0].as_ref().unwrap();
    assert!(refined.points.len() > 2);
    assert_eq!(refined.params.len(), refined.points.len());
    // 已达标后再调用不改变采样。
    let before = refined.points.clone();
    assert!(!refine_edge_samples_for_area(
        &brep,
        &mut samples,
        1.0,
        0.0,
        100.0
    ));
    assert_eq!(samples[0].as_ref().unwrap().points, before);
}

#[test]
fn refine_edge_samples_skips_unusable_samples_and_nonfinite_lengths() {
    let mut brep = arc_edge_brep();
    // 采样含 NaN 点：总长非有限，函数提前返回。
    let mut nan_samples = vec![Some(EdgeSamples {
        points: vec![p3(f64::NAN, 0.0, 0.0), p3(1.0, 0.0, 0.0)],
        params: vec![0.0, 1.0],
    })];
    assert!(!refine_edge_samples_for_area(
        &brep,
        &mut nan_samples,
        1.0,
        0.0,
        0.0
    ));

    // 采样条数多于边表、单点采样、零长弦：都被跳过。
    let mut scratch = vec![
        Some(EdgeSamples {
            points: vec![Point3::ORIGIN],
            params: vec![0.0],
        }),
        None,
        Some(EdgeSamples {
            points: vec![Point3::ORIGIN, Point3::ORIGIN],
            params: vec![0.0, 0.5],
        }),
    ];
    assert!(!refine_edge_samples_for_area(
        &brep,
        &mut scratch,
        1.0,
        0.0,
        0.0
    ));

    // 曲线索引失效：内层循环 continue，不细分。
    brep.edges[0].curve = 99;
    let mut samples = vec![Some(EdgeSamples {
        points: vec![p3(1.0, 0.0, 0.0), p3(0.0, 1.0, 0.0)],
        params: vec![0.0, 0.5],
    })];
    assert!(!refine_edge_samples_for_area(
        &brep,
        &mut samples,
        1.0,
        0.0,
        0.1
    ));
}

#[test]
fn total_boundary_area_deficit_skips_invalid_edges_and_counts_arcs() {
    let mut brep = arc_edge_brep();
    let samples = build_edge_samples(&brep, 100.0);
    let deficit = total_boundary_area_deficit(&brep, &samples);
    assert!(deficit > 0.0, "四分之一圆弧的弦亏欠应为正：{deficit}");

    assert_eq!(total_boundary_area_deficit(&brep, &[]), 0.0);
    assert_eq!(
        total_boundary_area_deficit(
            &brep,
            &[
                None,
                Some(EdgeSamples {
                    points: vec![Point3::ORIGIN],
                    params: vec![0.0],
                })
            ]
        ),
        0.0
    );
    // 零长弦被跳过。
    assert_eq!(
        total_boundary_area_deficit(
            &brep,
            &[Some(EdgeSamples {
                points: vec![Point3::ORIGIN, Point3::ORIGIN],
                params: vec![0.0, 1.0],
            })]
        ),
        0.0
    );
    // 曲线索引失效 / 求值失败都按 0 计。
    brep.edges[0].curve = 99;
    assert_eq!(total_boundary_area_deficit(&brep, &samples), 0.0);
}

/* ───────────────────── 弧长映射 / 周期展开 ───────────────────── */

#[test]
fn map_by_arc_length_handles_empty_single_and_degenerate_inputs() {
    assert!(map_by_arc_length(&[], &[p2(0.0, 0.0)], &[Point3::ORIGIN]).is_empty());
    assert_eq!(
        map_by_arc_length(&[Point3::ORIGIN], &[], &[]),
        vec![p2(0.0, 0.0)]
    );
    assert_eq!(
        map_by_arc_length(
            &[Point3::ORIGIN, p3(1.0, 0.0, 0.0)],
            &[p2(2.0, 3.0)],
            &[Point3::ORIGIN]
        ),
        vec![p2(2.0, 3.0), p2(2.0, 3.0)]
    );

    // 规范点总长为零：目标全为 0；首末仍由 pcurve 端点覆盖。
    let same = map_by_arc_length(
        &[Point3::ORIGIN, Point3::ORIGIN],
        &[p2(0.0, 0.0), p2(1.0, 0.0)],
        &[Point3::ORIGIN, Point3::ORIGIN],
    );
    assert_eq!(same, vec![p2(0.0, 0.0), p2(1.0, 0.0)]);

    // 中间段零长（重复 3D 点）时局部比例取 0。
    let uv = [p2(0.0, 0.0), p2(1.0, 0.0), p2(2.0, 0.0)];
    let points_3d = [Point3::ORIGIN, p3(1.0, 0.0, 0.0), p3(1.0, 0.0, 0.0)];
    let canonical = [Point3::ORIGIN, p3(0.5, 0.0, 0.0), p3(1.0, 0.0, 0.0)];
    let mapped = map_by_arc_length(&canonical, &uv, &points_3d);
    assert_eq!(mapped, vec![p2(0.0, 0.0), p2(0.5, 0.0), p2(2.0, 0.0)]);
}

#[test]
fn unwrap_periodic_folds_both_directions_and_keeps_finite_values() {
    let mut values = [0.1, 6.2];
    unwrap_periodic(&mut values, TAU);
    assert!(close(values[1], 6.2 - TAU, 1e-12), "{values:?}");

    let mut values = [0.1, -6.2];
    unwrap_periodic(&mut values, TAU);
    assert!(close(values[1], -6.2 + TAU, 1e-12), "{values:?}");

    let mut values = [1.0, 1.5, 2.0];
    unwrap_periodic(&mut values, TAU);
    assert_eq!(values, [1.0, 1.5, 2.0]);

    // 空序列 / 单元素不做任何事。
    let mut empty: [f64; 0] = [];
    unwrap_periodic(&mut empty, TAU);

    assert_eq!(
        zip_uv(&[1.0, 2.0], &[3.0, 4.0]),
        vec![p2(1.0, 3.0), p2(2.0, 4.0)]
    );
    // zip 截断到较短长度。
    assert_eq!(zip_uv(&[1.0, 2.0], &[3.0]), vec![p2(1.0, 3.0)]);
    assert_eq!(unit(Vec3::ZERO), None);
    assert_eq!(unit(Vec3::X * 2.0), Some(Vec3::X));
}

/* ───────────────────── 3D 反投影 ───────────────────── */

#[test]
fn project_points_plane_degenerate_axes_and_success() {
    let surface = plane();
    let projected = project_points_to_surface(&surface, &[p3(1.0, 2.0, 0.0)], 1e-9).unwrap();
    assert_eq!(projected, vec![p2(1.0, 2.0)]);

    // 零 xAxis：x 轴长度平方为 0，无法建立参数基。
    let degenerate_x = Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::ZERO,
    });
    assert_eq!(
        project_points_to_surface(&degenerate_x, &[Point3::ORIGIN], 1e-9),
        None
    );
    // 零 normal：y = normal × x 退化。
    let degenerate_normal = Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::ZERO,
        x_axis: Vec3::X,
    });
    assert_eq!(
        project_points_to_surface(&degenerate_normal, &[Point3::ORIGIN], 1e-9),
        None
    );
}

#[test]
fn project_points_analytic_surfaces_roundtrip_and_guards() {
    // 圆柱：u = 极角，v = 轴向高度。
    let cylinder = Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius: 1.0,
    });
    let points = [p3(1.0, 0.0, 2.0), p3(0.0, 1.0, -1.0)];
    let projected = project_points_to_surface(&cylinder, &points, 1e-9).unwrap();
    for (uv, point) in projected.iter().zip(points) {
        let evaluated = evaluate_surface(&cylinder, uv.x, uv.y).unwrap();
        assert!(
            evaluated.distance_to(point) <= 1e-9,
            "{uv:?} -> {evaluated:?}"
        );
    }
    // 半径 0 / 轴退化为零：不支持反投影。
    let zero_radius = Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius: 0.0,
    });
    assert_eq!(
        project_points_to_surface(&zero_radius, &[Point3::ORIGIN], 1e-9),
        None
    );
    let zero_axis = Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::ZERO,
        x_axis: Vec3::X,
        radius: 1.0,
    });
    assert_eq!(
        project_points_to_surface(&zero_axis, &[Point3::ORIGIN], 1e-9),
        None
    );

    // 圆锥：v 为沿轴距离，径向 = v·tan(halfAngle)。
    let cone = Surface::Cone(ConeSurface {
        apex: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        half_angle: 0.5,
    });
    let v = 2.0;
    let radial = v * cone_half_angle_tan(0.5);
    let cone_point = p3(radial * 0.3_f64.cos(), radial * 0.3_f64.sin(), v);
    let uv = project_points_to_surface(&cone, &[cone_point], 1e-9).unwrap()[0];
    assert!(close(uv.x, 0.3, 1e-9), "{uv:?}");
    assert!(close(uv.y, v, 1e-9), "{uv:?}");
    let zero_axis_cone = Surface::Cone(ConeSurface {
        apex: Point3::ORIGIN,
        axis: Vec3::ZERO,
        x_axis: Vec3::X,
        half_angle: 0.5,
    });
    assert_eq!(
        project_points_to_surface(&zero_axis_cone, &[cone_point], 1e-9),
        None
    );

    // 球：u = 方位角，v = 纬度。
    let sphere = Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius: 1.0,
    });
    let sphere_point = p3(
        0.5_f64.cos() * 0.4_f64.cos(),
        0.5_f64.cos() * 0.4_f64.sin(),
        0.5_f64.sin(),
    );
    let uv = project_points_to_surface(&sphere, &[sphere_point], 1e-9).unwrap()[0];
    assert!(close(uv.x, 0.4, 1e-9), "{uv:?}");
    assert!(close(uv.y, 0.5, 1e-9), "{uv:?}");
    let zero_radius_sphere = Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius: 0.0,
    });
    assert_eq!(
        project_points_to_surface(&zero_radius_sphere, &[Point3::ORIGIN], 1e-9),
        None
    );

    // 圆环：u = 环向角，v = 管截面角。
    let torus = Surface::Torus(TorusSurface {
        center: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: 2.0,
        minor_radius: 0.5,
    });
    let (u, v) = (0.3_f64, 0.6_f64);
    let radial = 2.0 + 0.5 * v.cos();
    let torus_point = p3(radial * u.cos(), radial * u.sin(), 0.5 * v.sin());
    let uv = project_points_to_surface(&torus, &[torus_point], 1e-9).unwrap()[0];
    assert!(close(uv.x, u, 1e-9), "{uv:?}");
    assert!(close(uv.y, v, 1e-9), "{uv:?}");
    let zero_minor = Surface::Torus(TorusSurface {
        center: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: 2.0,
        minor_radius: 0.0,
    });
    assert_eq!(
        project_points_to_surface(&zero_minor, &[torus_point], 1e-9),
        None
    );
    let zero_axis_torus = Surface::Torus(TorusSurface {
        center: Point3::ORIGIN,
        axis: Vec3::ZERO,
        x_axis: Vec3::X,
        major_radius: 2.0,
        minor_radius: 0.5,
    });
    assert_eq!(
        project_points_to_surface(&zero_axis_torus, &[torus_point], 1e-9),
        None
    );

    // 旋转/拉伸曲面不在反投影支持范围。
    let revolution = Surface::Revolution(RevolutionSurface {
        curve: line3(p3(1.0, 0.0, 0.0), p3(1.0, 0.0, 1.0)),
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: None,
        v_domain: None,
    });
    assert_eq!(
        project_points_to_surface(&revolution, &[p3(1.0, 0.0, 0.0)], 1e-9),
        None
    );
    let extrusion = Surface::Extrusion(ExtrusionSurface {
        profile: line3(Point3::ORIGIN, p3(0.0, 1.0, 0.0)),
        vector: Vec3::X,
        u_domain: Some([0.0, 1.0]),
        v_domain: None,
    });
    assert_eq!(
        project_points_to_surface(&extrusion, &[Point3::ORIGIN], 1e-9),
        None
    );
}

fn cone_half_angle_tan(half_angle: f64) -> f64 {
    half_angle.tan()
}

#[test]
fn project_points_nurbs_covers_warm_start_closed_edge_and_failures() {
    let surface = flat_nurbs_surface();
    let points = [p3(0.25, 0.75, 0.0), p3(0.5, 0.5, 0.0)];
    let projected = project_points_to_surface(&surface, &points, 1e-9).unwrap();
    assert_eq!(projected.len(), 2);
    assert!(close(projected[0].x, 0.25, 1e-9), "{projected:?}");
    assert!(close(projected[0].y, 0.75, 1e-9), "{projected:?}");
    assert!(close(projected[1].x, 0.5, 1e-9), "{projected:?}");

    // 闭合边：首尾同一点时参数也强制一致。
    let closed = [p3(0.2, 0.3, 0.0), p3(0.5, 0.4, 0.0), p3(0.2, 0.3, 0.0)];
    let projected = project_points_to_surface(&surface, &closed, 1e-9).unwrap();
    assert_eq!(projected.first(), projected.last());

    // 结点不足以确定域。
    let invalid = Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: Vec::new(),
        knots_v: Vec::new(),
        control_points: Vec::new(),
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    });
    assert_eq!(
        project_points_to_surface(&invalid, &[Point3::ORIGIN], 1e-9),
        None
    );
    // 结点域反向（U[p] > U[n+1]）：参数域非法。
    let reversed_domain = Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![1.0, 1.0, 0.0, 0.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![p3(0.0, 0.0, 0.0), p3(0.0, 1.0, 0.0)],
            vec![p3(1.0, 0.0, 0.0), p3(1.0, 1.0, 0.0)],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    });
    assert_eq!(
        project_points_to_surface(&reversed_domain, &[Point3::ORIGIN], 1e-9),
        None
    );

    // 点离曲面太远（超过 4 倍容差）。
    assert_eq!(
        project_points_to_surface(&surface, &[p3(0.5, 0.5, 10.0)], 1e-9),
        None
    );

    // 直接覆盖 Newton 迭代：起点夹取、收敛与退化（行列式为 0）分支。
    let u_range = [0.0, 1.0];
    let v_range = [0.0, 1.0];
    let uv = newton_project(&surface, p3(0.4, 0.6, 0.0), p2(9.0, -9.0), u_range, v_range).unwrap();
    assert!(close(uv.x, 0.4, 1e-9), "{uv:?}");
    assert!(close(uv.y, 0.6, 1e-9), "{uv:?}");

    let collapsed = Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![Point3::ORIGIN, Point3::ORIGIN],
            vec![Point3::ORIGIN, Point3::ORIGIN],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    });
    // 偏导退化时提前退出，返回当前（夹取后的）参数。
    let uv = newton_project(
        &collapsed,
        p3(1.0, 1.0, 0.0),
        p2(0.5, 0.5),
        u_range,
        v_range,
    )
    .unwrap();
    assert!(uv.is_finite());
    // 非有限参数：求值失败向上返回 None。
    assert_eq!(
        newton_project(
            &surface,
            p3(0.5, 0.5, 0.0),
            p2(f64::NAN, 0.5),
            u_range,
            v_range
        ),
        None
    );

    // 粗网格初值落在参数域内。
    let guess = coarse_grid_guess(&surface, p3(0.9, 0.1, 0.0), u_range, v_range);
    assert!((0.0..=1.0).contains(&guess.x));
    assert!((0.0..=1.0).contains(&guess.y));
}

/* ───────────────────── 曲线求值辅助 ───────────────────── */

#[test]
fn curve_domain_any_and_point_helpers_cover_all_variants() {
    let line = line3(Point3::ORIGIN, p3(2.0, 2.0, 0.0));
    assert_eq!(curve_domain_any(&line), Some([0.0, 1.0]));
    // Line 参数夹到 [0,1]。
    assert_eq!(curve_point_2d(&line, 0.5).unwrap(), p2(1.0, 1.0));
    assert_eq!(curve_point_2d(&line, -1.0).unwrap(), p2(0.0, 0.0));
    assert_eq!(curve_point_2d(&line, 9.0).unwrap(), p2(2.0, 2.0));
    assert_eq!(curve_point_3d(&line, 0.5).unwrap(), p3(1.0, 1.0, 0.0));

    let quarter = arc(Point3::ORIGIN, 1.0, 0.0, FRAC_PI_2);
    assert_eq!(curve_domain_any(&quarter), Some([0.0, FRAC_PI_2]));
    assert_eq!(curve_point_2d(&quarter, 0.0).unwrap(), p2(1.0, 0.0));
    assert_eq!(curve_point_3d(&quarter, 0.0).unwrap(), p3(1.0, 0.0, 0.0));

    let ellipse = Curve::Ellipse(EllipseCurve {
        reversed: false,
        center: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: 2.0,
        minor_radius: 1.0,
        start_angle: 0.0,
        end_angle: FRAC_PI_2,
    });
    assert_eq!(curve_domain_any(&ellipse), Some([0.0, FRAC_PI_2]));
    assert_eq!(curve_point_2d(&ellipse, 0.0).unwrap(), p2(2.0, 0.0));
    let ellipse_top = curve_point_3d(&ellipse, FRAC_PI_2).unwrap();
    assert!(ellipse_top.distance_to(p3(0.0, 1.0, 0.0)) <= 1e-12);

    let polyline = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![Point3::ORIGIN, p3(1.0, 0.0, 0.0), p3(2.0, 0.0, 0.0)],
        closed: false,
    });
    assert_eq!(curve_domain_any(&polyline), Some([0.0, 1.0]));
    assert_eq!(curve_point_2d(&polyline, 0.5).unwrap(), p2(1.0, 0.0));
    assert_eq!(curve_point_2d(&polyline, 9.0).unwrap(), p2(2.0, 0.0));
    assert_eq!(curve_point_3d(&polyline, 0.25).unwrap(), p3(0.5, 0.0, 0.0));

    // 单点折线：所有参数都返回该点。
    let single = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![p3(3.0, 4.0, 0.0)],
        closed: false,
    });
    assert_eq!(curve_point_2d(&single, 0.5).unwrap(), p2(3.0, 4.0));
    assert_eq!(curve_point_3d(&single, 0.5).unwrap(), p3(3.0, 4.0, 0.0));

    // 空折线：求值错误。
    let empty_polyline = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: Vec::new(),
        closed: false,
    });
    assert!(curve_point_2d(&empty_polyline, 0.0).is_err());
    assert!(curve_point_3d(&empty_polyline, 0.0).is_err());

    let polycurve = single_segment_polycurve(Point3::ORIGIN, p3(2.0, 2.0, 0.0));
    assert_eq!(curve_domain_any(&polycurve), Some([0.0, 1.0]));
    assert_eq!(curve_point_2d(&polycurve, 0.5).unwrap(), p2(1.0, 1.0));
    assert_eq!(curve_point_3d(&polycurve, 0.5).unwrap(), p3(1.0, 1.0, 0.0));
    assert_eq!(curve_domain_any(&empty_polycurve()), None);

    let nurbs = Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![Point3::ORIGIN, p3(2.0, 0.0, 0.0)],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    });
    assert_eq!(curve_domain_any(&nurbs), Some([0.0, 1.0]));
    assert_eq!(curve_point_2d(&nurbs, 0.5).unwrap(), p2(1.0, 0.0));
    assert_eq!(curve_point_3d(&nurbs, 0.5).unwrap(), p3(1.0, 0.0, 0.0));

    // 结构非法：域与求值都返回错误。
    let invalid = invalid_nurbs();
    assert_eq!(curve_domain_any(&invalid), None);
    assert!(curve_point_2d(&invalid, 0.5).is_err());
    assert!(curve_point_3d(&invalid, 0.5).is_err());
}

/* ───────────────────── 环工具 ───────────────────── */

#[test]
fn simplify_loop_removes_collinear_and_duplicate_vertices() {
    // 点数 <= 3 直接返回。
    let mut points = vec![p2(0.0, 0.0), p2(1.0, 0.0), p2(0.0, 1.0)];
    let mut boundary = vec![None; 3];
    simplify_loop(&mut points, &mut boundary, 1.0);
    assert_eq!(points.len(), 3);

    // 无规范 3D：删除共线中点与重复点。
    let mut points = vec![
        p2(0.0, 0.0),
        p2(0.5, 0.0),
        p2(1.0, 0.0),
        p2(1.0, 1.0),
        p2(0.0, 1.0),
    ];
    let mut boundary = vec![None; 5];
    simplify_loop(&mut points, &mut boundary, 1.0);
    assert_eq!(points.len(), 4);
    assert_eq!(boundary.len(), 4);

    let mut points = vec![
        p2(0.0, 0.0),
        p2(0.0, 0.0),
        p2(1.0, 0.0),
        p2(1.0, 1.0),
        p2(0.0, 1.0),
    ];
    let mut boundary = vec![None; 5];
    simplify_loop(&mut points, &mut boundary, 1.0);
    assert_eq!(points.len(), 4);

    // 前后邻点重合（零方向）：中间点被当成共线删除。
    let mut points = vec![p2(0.0, 0.0), p2(1.0, 0.0), p2(0.0, 0.0), p2(0.0, 1.0)];
    let mut boundary = vec![None; 4];
    simplify_loop(&mut points, &mut boundary, 1.0);
    assert_eq!(points.len(), 3);

    // 有规范 3D：只按“同一个 3D 点”去重，共线的不同 3D 点保留。
    let a = p3(0.0, 0.0, 0.0);
    let b = p3(1.0, 0.0, 0.0);
    let c = p3(1.0, 1.0, 0.0);
    let d = p3(0.0, 1.0, 0.0);
    let mut points = vec![p2(0.0, 0.0), p2(1.0, 0.0), p2(1.0, 1.0), p2(0.0, 1.0)];
    let mut boundary = vec![Some(a), Some(a), Some(c), Some(d)];
    simplify_loop(&mut points, &mut boundary, 1.0);
    assert_eq!(points.len(), 3);

    let mut points = vec![
        p2(0.0, 0.0),
        p2(0.5, 0.0),
        p2(1.0, 0.0),
        p2(1.0, 1.0),
        p2(0.0, 1.0),
    ];
    let mut boundary = vec![Some(a), Some(c), Some(b), Some(c), Some(d)];
    simplify_loop(&mut points, &mut boundary, 1.0);
    assert_eq!(points.len(), 5, "规范 3D 下不按 2D 共线删除");

    // 混合：2D 重复点即使没有 3D 也删除。
    let mut points = vec![
        p2(0.0, 0.0),
        p2(1.0, 0.0),
        p2(1.0, 0.0),
        p2(1.0, 1.0),
        p2(0.0, 1.0),
    ];
    let mut boundary = vec![Some(a), Some(b), None, Some(c), Some(d)];
    simplify_loop(&mut points, &mut boundary, 1.0);
    assert_eq!(points.len(), 4);
    assert_eq!(boundary.len(), 4);
}

#[test]
fn push_boundary_unique_dedups_by_3d_and_upgrades_none() {
    let mut points = Vec::new();
    let mut boundary = Vec::new();
    push_boundary_unique(&mut points, &mut boundary, p2(0.0, 0.0), None, 0.0);
    assert_eq!(points, vec![p2(0.0, 0.0)]);
    assert_eq!(boundary, vec![None]);

    // 同一 2D 位置：把 None 升级成规范 3D，不新增点。
    let a = p3(0.0, 0.0, 0.0);
    push_boundary_unique(&mut points, &mut boundary, p2(0.0, 0.0), Some(a), 0.0);
    assert_eq!(points.len(), 1);
    assert_eq!(boundary, vec![Some(a)]);

    // 3D 相同：即使 2D 不同也视为同一点。
    push_boundary_unique(&mut points, &mut boundary, p2(0.5, 0.0), Some(a), 1e-9);
    assert_eq!(points.len(), 1);

    // 不同点正常追加。
    let c = p3(1.0, 0.0, 0.0);
    push_boundary_unique(&mut points, &mut boundary, p2(1.0, 0.0), Some(c), 1e-9);
    assert_eq!(points.len(), 2);
    assert_eq!(boundary, vec![Some(a), Some(c)]);

    // 2D 重复但没有新 3D：保留既有规范 3D。
    push_boundary_unique(&mut points, &mut boundary, p2(1.0, 0.0), None, 1e-9);
    assert_eq!(points.len(), 2);
    assert_eq!(boundary, vec![Some(a), Some(c)]);
}

#[test]
fn signed_area_and_point_in_polygon_boundaries() {
    let ccw = square_polygon();
    assert!(close(
        signed_area(&[p2(0.0, 0.0), p2(1.0, 0.0), p2(1.0, 1.0), p2(0.0, 1.0)]),
        1.0,
        1e-12
    ));
    let cw: Vec<Point2> = ccw.iter().rev().map(|(x, y)| p2(*x, *y)).collect();
    assert!(signed_area(&cw) < 0.0);
    assert_eq!(
        signed_area(&[p2(0.0, 0.0), p2(1.0, 0.0), p2(2.0, 0.0)]),
        0.0
    );

    let polygon: Vec<Point2> = ccw.iter().map(|(x, y)| p2(*x, *y)).collect();
    assert!(point_in_polygon(p2(0.5, 0.5), &polygon));
    assert!(!point_in_polygon(p2(2.0, 2.0), &polygon));
    assert!(!point_in_polygon(p2(-1.0, 0.5), &polygon));
}

/* ───────────────────── 共线压缩 / 耳切 ───────────────────── */

#[test]
fn compact_collinear_builds_chains_and_handles_short_kept_sets() {
    // 纯矩形：四个角都保留，没有链。
    let rectangle = [p2(0.0, 0.0), p2(1.0, 0.0), p2(1.0, 1.0), p2(0.0, 1.0)];
    let (kept, chains) = compact_collinear(&rectangle, 1e-9);
    assert_eq!(kept, vec![0, 1, 2, 3]);
    assert!(chains.is_empty());

    // 每条边带一个中点：中点被压进 4 条链。
    let with_midpoints = [
        p2(0.0, 0.0),
        p2(0.5, 0.0),
        p2(1.0, 0.0),
        p2(1.0, 0.5),
        p2(1.0, 1.0),
        p2(0.5, 1.0),
        p2(0.0, 1.0),
        p2(0.0, 0.5),
    ];
    let (kept, chains) = compact_collinear(&with_midpoints, 1e-9);
    assert_eq!(kept, vec![0, 2, 4, 6]);
    assert_eq!(chains.len(), 4);
    assert_eq!(chains.get(&(0, 2)), Some(&vec![1]));
    assert_eq!(chains.get(&(6, 0)), Some(&vec![7]));

    // 前后邻点重合导致零方向：该点被删除；保留点不足 3 时退回并放弃链。
    let self_touch = [p2(0.0, 0.0), p2(1.0, 0.0), p2(0.0, 0.0), p2(0.5, 0.5)];
    let (kept, chains) = compact_collinear(&self_touch, 1e-9);
    assert_eq!(kept, vec![0, 1, 2, 3]);
    assert!(chains.is_empty());

    // 全部共线：保留点不足 3，返回原下标、无链。
    let collinear = [p2(0.0, 0.0), p2(1.0, 0.0), p2(2.0, 0.0), p2(3.0, 0.0)];
    let (kept, chains) = compact_collinear(&collinear, 1e-9);
    assert_eq!(kept, vec![0, 1, 2, 3]);
    assert!(chains.is_empty());
}

#[test]
fn emit_with_chains_covers_no_single_and_multi_chain_paths() {
    let mut vertices = vec![p2(0.0, 0.0), p2(1.0, 0.0), p2(0.0, 1.0), p2(0.5, 0.0)];
    let mut out = Vec::new();
    emit_with_chains([0, 1, 2], &HashMap::new(), &mut vertices, &mut out);
    assert_eq!(out, vec![[0, 1, 2]]);

    // 恰有一条链：从对角顶点扇形展开。
    let mut chains = HashMap::new();
    chains.insert((0, 1), vec![3]);
    let mut vertices = vec![p2(0.0, 0.0), p2(1.0, 0.0), p2(0.0, 1.0), p2(0.5, 0.0)];
    let mut out = Vec::new();
    emit_with_chains([0, 1, 2], &chains, &mut vertices, &mut out);
    assert_eq!(out, vec![[0, 3, 2], [3, 1, 2]]);

    // 反向存储的链也能按三角形走向取反。
    let mut chains = HashMap::new();
    chains.insert((1, 0), vec![3]);
    let mut vertices = vec![p2(0.0, 0.0), p2(1.0, 0.0), p2(0.0, 1.0), p2(0.5, 0.0)];
    let mut out = Vec::new();
    emit_with_chains([0, 1, 2], &chains, &mut vertices, &mut out);
    assert_eq!(out, vec![[0, 3, 2], [3, 1, 2]]);

    // 两条链：补一个内部扇心并扇形展开。
    let mut chains = HashMap::new();
    chains.insert((0, 1), vec![3]);
    chains.insert((1, 2), vec![4]);
    let mut vertices = vec![
        p2(0.0, 0.0),
        p2(1.0, 0.0),
        p2(0.0, 1.0),
        p2(0.5, 0.0),
        p2(0.5, 0.5),
    ];
    let mut out = Vec::new();
    emit_with_chains([0, 1, 2], &chains, &mut vertices, &mut out);
    assert_eq!(out.len(), 5);
    assert_eq!(out[0][0], 5, "扇心下标应是追加的第 6 个顶点");
    assert!(vertices.len() == 6);
}

#[test]
fn ear_clip_expands_collinear_chains_and_covers_errors() {
    assert!(ear_clip(&[p2(0.0, 0.0), p2(1.0, 0.0)]).is_err());

    // 纯矩形：走 ear_clip_simple。
    let (vertices, triangles) =
        ear_clip(&[p2(0.0, 0.0), p2(1.0, 0.0), p2(1.0, 1.0), p2(0.0, 1.0)]).unwrap();
    assert_eq!(vertices.len(), 4);
    assert_eq!(triangles.len(), 2);

    // 每条边带中点：两条链的三角形走“内部扇心”展开，所有边界点保留。
    let (vertices, triangles) = ear_clip(&[
        p2(0.0, 0.0),
        p2(0.5, 0.0),
        p2(1.0, 0.0),
        p2(1.0, 0.5),
        p2(1.0, 1.0),
        p2(0.5, 1.0),
        p2(0.0, 1.0),
        p2(0.0, 0.5),
    ])
    .unwrap();
    assert_eq!(vertices.len(), 10, "8 个边界点 + 2 个扇心");
    for index in 0..8 {
        assert!(
            triangles.iter().any(|triangle| triangle.contains(&index)),
            "边界点 {index} 应出现在三角形中"
        );
    }
    let area: f64 = triangles
        .iter()
        .map(|triangle| {
            let a = vertices[triangle[0]];
            let b = vertices[triangle[1]];
            let c = vertices[triangle[2]];
            0.5 * cross2(sub(b, a), sub(c, a))
        })
        .sum();
    assert!(close(area, 1.0, 1e-12), "展开后面积应保持 1：{area}");

    // 只有一条边是链：走经典扇形展开。
    let (vertices, triangles) =
        ear_clip(&[p2(0.0, 0.0), p2(0.5, 0.0), p2(1.0, 0.0), p2(0.0, 1.0)]).unwrap();
    assert_eq!(vertices.len(), 4);
    assert_eq!(triangles.len(), 2);

    // 全共线：压缩后保留点不足，ear_clip_simple 也退化为空三角形集。
    let (_, triangles) =
        ear_clip(&[p2(0.0, 0.0), p2(1.0, 0.0), p2(2.0, 0.0), p2(3.0, 0.0)]).unwrap();
    assert!(triangles.is_empty());
}

#[test]
fn ear_clip_simple_removes_degenerate_points_and_normalizes_orientation() {
    assert!(ear_clip_simple(&[p2(0.0, 0.0), p2(1.0, 0.0)], 1e-13).is_err());

    // 带共线点的凸多边形：可正常完成耳切。
    let (_, triangles) = ear_clip_simple(
        &[
            p2(0.0, 0.0),
            p2(1.0, 0.0),
            p2(2.0, 0.0),
            p2(2.0, 1.0),
            p2(0.0, 1.0),
        ],
        1e-13,
    )
    .unwrap();
    assert!(!triangles.is_empty());

    // 顺时针输入没有“耳朵”（调用方 extract_face 会先把环转成逆时针）；
    // 这里锁定当前行为：卡住时返回可读错误而不是 panic。
    let points = [p2(0.0, 0.0), p2(0.0, 1.0), p2(1.0, 1.0), p2(1.0, 0.0)];
    let error = ear_clip_simple(&points, 1e-13).unwrap_err();
    assert!(error.contains("卡住"), "{error}");

    // 逆时针输入：输出三角形保持逆时针。
    let points = [p2(0.0, 0.0), p2(1.0, 0.0), p2(1.0, 1.0), p2(0.0, 1.0)];
    let (vertices, triangles) = ear_clip_simple(&points, 1e-13).unwrap();
    assert_eq!(triangles.len(), 2);
    for triangle in &triangles {
        let a = vertices[triangle[0]];
        let b = vertices[triangle[1]];
        let c = vertices[triangle[2]];
        assert!(cross2(sub(b, a), sub(c, a)) > 0.0);
    }

    // 点是否在三角形内（严格内部）。
    assert!(point_in_triangle(
        p2(0.25, 0.25),
        p2(0.0, 0.0),
        p2(1.0, 0.0),
        p2(0.0, 1.0),
        1e-13
    ));
    assert!(!point_in_triangle(
        p2(1.0, 1.0),
        p2(0.0, 0.0),
        p2(1.0, 0.0),
        p2(0.0, 1.0),
        1e-13
    ));
}

#[test]
fn bridge_hole_and_visibility_helpers() {
    // 标准可见桥接：合并后长度 = outer + hole + 2。
    let mut polygon: Vec<Point2> = square_polygon().iter().map(|(x, y)| p2(*x, *y)).collect();
    let mut boundary = vec![None; polygon.len()];
    let hole = [p2(0.25, 0.25), p2(0.5, 0.25), p2(0.5, 0.5), p2(0.25, 0.5)];
    let hole_boundary = vec![None; 4];
    bridge_hole(&mut polygon, &mut boundary, &hole, &hole_boundary);
    assert_eq!(polygon.len(), 4 + 4 + 2);
    assert_eq!(boundary.len(), polygon.len());

    // 孔洞边挡住桥线时返回不可见。
    let outer = [p2(0.0, 0.0), p2(4.0, 0.0), p2(4.0, 4.0), p2(0.0, 4.0)];
    let hole = [p2(1.0, 1.0), p2(2.0, 1.0), p2(2.0, 2.0), p2(1.0, 2.0)];
    // anchor = 孔洞最右点 (2,1)，目标 (0,4)：桥线穿过孔洞上边。
    assert!(!bridge_visible(&outer, 3, hole[1], &hole, 1));

    // 相邻边被排除：目标与 anchor 相邻时不因自身边判为不可见。
    assert!(bridge_visible(&outer, 1, hole[1], &hole, 1));

    // 凹多边形：桥线穿过外侧非相邻边 -> 不可见。
    let concave = [
        p2(0.0, 0.0),
        p2(4.0, 0.0),
        p2(4.0, 4.0),
        p2(3.0, 4.0),
        p2(3.0, 1.0),
        p2(1.0, 1.0),
        p2(1.0, 4.0),
        p2(0.0, 4.0),
    ];
    let small_hole = [p2(0.5, 2.0), p2(0.8, 2.0), p2(0.8, 2.5), p2(0.5, 2.5)];
    assert!(!bridge_visible(&concave, 2, p2(0.5, 3.5), &small_hole, 0));

    // 两线段严格相交 / 不相交。
    assert!(segments_properly_intersect(
        p2(0.0, 0.0),
        p2(1.0, 1.0),
        p2(0.0, 1.0),
        p2(1.0, 0.0)
    ));
    assert!(!segments_properly_intersect(
        p2(0.0, 0.0),
        p2(1.0, 0.0),
        p2(0.0, 1.0),
        p2(1.0, 1.0)
    ));
}

/* ───────────────────── 面提取 ───────────────────── */

fn polygon_brep(outer: &[(f64, f64)], inners: &[Vec<(f64, f64)>], reversed: bool) -> Brep {
    let mut brep = Brep::new(1e-6);
    brep.flags.topology_complete = false;
    brep.surfaces.push(plane());
    let mut loops = vec![add_polygon_loop(&mut brep, LoopKind::Outer, outer)];
    for hole in inners {
        loops.push(add_polygon_loop(&mut brep, LoopKind::Inner, hole));
    }
    brep.faces.push(Face {
        surface: 0,
        loops,
        reversed,
    });
    brep
}

fn param_triangle_area(plan: &ParamFace) -> f64 {
    plan.triangles
        .iter()
        .map(|triangle| {
            let a = plan.vertices[triangle[0]];
            let b = plan.vertices[triangle[1]];
            let c = plan.vertices[triangle[2]];
            0.5 * cross2(sub(b, a), sub(c, a))
        })
        .sum()
}

#[test]
fn extract_face_reports_invalid_indices_and_degenerate_loops() {
    // 面索引越界。
    let error = extract_face(&Brep::default(), 0, 0.01, &[], 1.0).unwrap_err();
    assert!(error.contains("越界"), "{error}");

    // 曲面索引越界。
    let mut brep = empty_face_brep(plane());
    brep.faces[0].surface = 9;
    let error = extract_face(&brep, 0, 0.01, &[], 1.0).unwrap_err();
    assert!(error.contains("surface 索引"), "{error}");

    // 环索引越界。
    let mut brep = empty_face_brep(plane());
    brep.faces[0].loops = vec![99];
    let error = extract_face(&brep, 0, 0.01, &[], 1.0).unwrap_err();
    assert!(error.contains("loops[0]"), "{error}");

    // trim 索引越界。
    let mut brep = empty_face_brep(plane());
    brep.loops[0].trims = vec![99];
    let error = extract_face(&brep, 0, 0.01, &[], 1.0).unwrap_err();
    assert!(error.contains("trim 99"), "{error}");

    // 缺 curve2d 且没有拓扑边。
    let mut brep = empty_face_brep(plane());
    let trim = push_trim(&mut brep, None, None);
    brep.loops[0].trims = vec![trim];
    let error = extract_face(&brep, 0, 0.01, &[], 1.0).unwrap_err();
    assert!(error.contains("缺 curve2d"), "{error}");

    // curve2d 索引越界。
    let mut brep = empty_face_brep(plane());
    let trim = push_trim(&mut brep, Some(5), None);
    brep.loops[0].trims = vec![trim];
    let error = extract_face(&brep, 0, 0.01, &[], 1.0).unwrap_err();
    assert!(error.contains("curve2d 索引"), "{error}");

    // 采样后不足 3 个点。
    let mut brep = empty_face_brep(plane());
    let curve = brep.curves.len();
    brep.curves.push(line2(p2(0.0, 0.0), p2(1.0, 0.0)));
    let trim = push_trim(&mut brep, Some(curve), None);
    brep.loops[0].trims = vec![trim];
    let error = extract_face(&brep, 0, 0.01, &[], 1.0).unwrap_err();
    assert!(error.contains("不足 3 个点"), "{error}");

    // pcurve 求值失败：sample_trim_curve 的错误从 extract_face 向上传播。
    let mut brep = empty_face_brep(plane());
    let curve = brep.curves.len();
    brep.curves.push(Curve::Polyline(PolylineCurve {
        reversed: false,
        points: Vec::new(),
        closed: false,
    }));
    let trim = push_trim(&mut brep, Some(curve), None);
    brep.loops[0].trims = vec![trim];
    let error = extract_face(&brep, 0, 0.01, &[], 1.0).unwrap_err();
    assert!(error.contains("折线没有点"), "{error}");

    // 三点共线：面积退化。
    let mut brep = Brep::new(1e-6);
    brep.surfaces.push(plane());
    let loop_index = add_polygon_loop(
        &mut brep,
        LoopKind::Outer,
        &[(0.0, 0.0), (1.0, 0.0), (2.0, 0.0)],
    );
    brep.faces.push(Face {
        surface: 0,
        loops: vec![loop_index],
        reversed: false,
    });
    let error = extract_face(&brep, 0, 0.01, &[], 1.0).unwrap_err();
    assert!(error.contains("面积退化"), "{error}");

    // 缺 outer 环。
    let brep = polygon_brep(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0)], &[], false);
    let mut inner_only = brep.clone();
    inner_only.loops[0].kind = LoopKind::Inner;
    let error = extract_face(&inner_only, 0, 0.01, &[], 1.0).unwrap_err();
    assert!(error.contains("缺 outer 环"), "{error}");

    // 多个 outer 环。
    let mut brep = polygon_brep(&square_polygon(), &[], false);
    let second = add_polygon_loop(
        &mut brep,
        LoopKind::Outer,
        &[(2.0, 2.0), (3.0, 2.0), (3.0, 3.0), (2.0, 3.0)],
    );
    brep.faces[0].loops.push(second);
    let error = extract_face(&brep, 0, 0.01, &[], 1.0).unwrap_err();
    assert!(error.contains("多个 outer"), "{error}");

    // inner 环不在 outer 内。
    let brep = polygon_brep(
        &square_polygon(),
        &[vec![(2.0, 2.0), (3.0, 2.0), (3.0, 3.0), (2.0, 3.0)]],
        false,
    );
    let error = extract_face(&brep, 0, 0.01, &[], 1.0).unwrap_err();
    assert!(error.contains("不在 outer 内"), "{error}");
}

#[test]
fn extract_face_legacy_square_with_hole_keeps_area_and_boundary() {
    let square = polygon_brep(&square_polygon(), &[], false);
    let plan = extract_face(&square, 0, 0.01, &[], 1.0).unwrap();
    assert_eq!(plan.triangles.len(), 2);
    assert_eq!(plan.vertices.len(), 4);
    assert_eq!(plan.boundary_segments.len(), 4);
    assert_eq!(plan.boundary_3d.len(), plan.vertices.len());
    assert!(plan.boundary_3d.iter().all(Option::is_none));
    assert!(!plan.boundary_locked);
    assert!(plan.repairs.is_empty());
    assert!(plan.base_max_edge > 0.0);
    assert!(close(param_triangle_area(&plan), 1.0, 1e-12));

    // 带孔：桥接后边界段 = outer 4 + inner 4 + 桥 2，面积 = 9 - 1。
    let holed = polygon_brep(
        &[(0.0, 0.0), (3.0, 0.0), (3.0, 3.0), (0.0, 3.0)],
        &[vec![(1.0, 1.0), (2.0, 1.0), (2.0, 2.0), (1.0, 2.0)]],
        true,
    );
    let plan = extract_face(&holed, 0, 0.01, &[], 1.0).unwrap();
    assert!(plan.reversed);
    assert_eq!(plan.boundary_segments.len(), 10);
    assert!(close(param_triangle_area(&plan), 8.0, 1e-12));

    // outer 顺时针 / inner 逆时针：提取时统一方向，最终三角形面积仍为正。
    let reversed = polygon_brep(
        &[(0.0, 0.0), (0.0, 1.0), (1.0, 1.0), (1.0, 0.0)],
        &[vec![(0.25, 0.25), (0.75, 0.25), (0.75, 0.75), (0.25, 0.75)]],
        false,
    );
    let plan = extract_face(&reversed, 0, 0.01, &[], 1.0).unwrap();
    assert!(close(param_triangle_area(&plan), 1.0 - 0.25, 1e-12));
    for triangle in &plan.triangles {
        let a = plan.vertices[triangle[0]];
        let b = plan.vertices[triangle[1]];
        let c = plan.vertices[triangle[2]];
        assert!(cross2(sub(b, a), sub(c, a)) > 0.0);
    }
}

fn topology_square_brep() -> Brep {
    let mut brep = Brep::new(1e-6);
    brep.flags.topology_complete = true;
    brep.surfaces.push(plane());
    let corners = [
        p3(0.0, 0.0, 0.0),
        p3(1.0, 0.0, 0.0),
        p3(1.0, 1.0, 0.0),
        p3(0.0, 1.0, 0.0),
    ];
    let uv = [p2(0.0, 0.0), p2(1.0, 0.0), p2(1.0, 1.0), p2(0.0, 1.0)];
    for corner in corners {
        brep.vertices.push(Vertex {
            point: corner,
            tolerance: 1e-6,
        });
    }
    for index in 0..4 {
        let next = (index + 1) % 4;
        let curve_3d = brep.curves.len();
        brep.curves.push(line3(corners[index], corners[next]));
        brep.edges.push(Edge {
            curve: curve_3d,
            vertex_start: Some(index),
            vertex_end: Some(next),
            tolerance: 1e-6,
            domain: Some([0.0, 1.0]),
        });
        let curve_2d = brep.curves.len();
        brep.curves.push(line2(uv[index], uv[next]));
        brep.trims.push(Trim {
            curve_2d: Some(curve_2d),
            curve_3d: Some(curve_3d),
            edge: Some(index),
            reversed: false,
            tolerance: 1e-6,
            start: None,
            end: None,
        });
    }
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims: vec![0, 1, 2, 3],
    });
    brep.faces.push(Face {
        surface: 0,
        loops: vec![0],
        reversed: false,
    });
    brep
}

#[test]
fn extract_face_uses_shared_edge_samples_and_projects_mismatched_pcurves() {
    let brep = topology_square_brep();
    let samples = build_edge_samples(&brep, 1e-3);
    assert_eq!(samples.len(), 4);
    let plan = extract_face(&brep, 0, 1e-3, &samples, 1.0).unwrap();
    assert_eq!(plan.vertices.len(), 4);
    assert_eq!(plan.triangles.len(), 2);
    assert_eq!(plan.boundary_3d.len(), 4);
    assert!(plan.boundary_3d.iter().all(Option::is_some));
    // 非周期四边面（4 条不同拓扑边、参数域矩形）现在走规则网格（K5），
    // 四条边界都是规范采样，细分时锁定边界；不再是耳切 + 可细分边界。
    assert!(plan.boundary_locked);
    assert!(plan.repairs.is_empty());
    assert!(close(param_triangle_area(&plan), 1.0, 1e-12));

    // pcurve 终点与拓扑端点差一个单位：按 3D 边反投影重建参数环并记录修复。
    let mut repaired = topology_square_brep();
    let bad_curve = repaired.curves.len();
    repaired.curves.push(line2(p2(0.0, 0.0), p2(2.0, 0.0)));
    repaired.trims[0].curve_2d = Some(bad_curve);
    let samples = build_edge_samples(&repaired, 1e-3);
    let plan = extract_face(&repaired, 0, 1e-3, &samples, 1.0).unwrap();
    assert_eq!(plan.repairs.len(), 1, "{:?}", plan.repairs);
    assert!(plan.repairs[0].contains("反投影"), "{:?}", plan.repairs);

    // 曲面不支持反投影：显式失败而不是伪造环。
    let mut unsupported = topology_square_brep();
    unsupported.surfaces[0] = Surface::Revolution(RevolutionSurface {
        curve: line3(p3(1.0, 0.0, 0.0), p3(1.0, 0.0, 1.0)),
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: None,
        v_domain: None,
    });
    let baseline_samples = build_edge_samples(&topology_square_brep(), 1e-3);
    let error = extract_face(&unsupported, 0, 1e-3, &baseline_samples, 1.0).unwrap_err();
    assert!(error.contains("不支持反投影"), "{error}");
}

/* ───────────────────── trim 规范采样 ───────────────────── */

fn trim_edge_fixture(
    surface: Surface,
    curve_2d: Option<Curve>,
    samples: EdgeSamples,
    start: Option<Point3>,
) -> (Brep, EdgeSamples) {
    let mut brep = Brep::new(1e-6);
    brep.surfaces.push(surface);
    let curve_index = curve_2d.map(|curve| {
        brep.curves.push(curve);
        brep.curves.len() - 1
    });
    brep.trims.push(Trim {
        curve_2d: curve_index,
        curve_3d: None,
        edge: Some(0),
        reversed: false,
        tolerance: 1e-6,
        start,
        end: None,
    });
    brep.edges.push(Edge {
        curve: 0,
        vertex_start: None,
        vertex_end: None,
        tolerance: 1e-6,
        domain: Some([0.0, 1.0]),
    });
    (brep, samples)
}

fn two_point_samples(start: Point3, end: Point3) -> EdgeSamples {
    EdgeSamples {
        points: vec![start, end],
        params: vec![0.0, 1.0],
    }
}

#[test]
fn sample_trim_from_edge_reports_missing_and_invalid_pcurves() {
    let samples = two_point_samples(Point3::ORIGIN, p3(1.0, 0.0, 0.0));

    let (brep, samples) = trim_edge_fixture(plane(), None, samples.clone(), None);
    let error = sample_trim_from_edge(&brep, &plane(), 0, &samples, 1.0, 0.01).unwrap_err();
    assert!(error.contains("缺 curve2d"), "{error}");

    // curve2d 索引越界。
    let mut brep = Brep::new(1e-6);
    brep.surfaces.push(plane());
    brep.trims.push(Trim {
        curve_2d: Some(9),
        curve_3d: None,
        edge: Some(0),
        reversed: false,
        tolerance: 1e-6,
        start: None,
        end: None,
    });
    let error = sample_trim_from_edge(&brep, &plane(), 0, &samples, 1.0, 0.01).unwrap_err();
    assert!(error.contains("curve2d 索引"), "{error}");

    // pcurve 无自然域。
    let (brep, samples) =
        trim_edge_fixture(plane(), Some(empty_polycurve()), samples.clone(), None);
    let error = sample_trim_from_edge(&brep, &plane(), 0, &samples, 1.0, 0.01).unwrap_err();
    assert!(error.contains("无法确定参数域"), "{error}");

    // pcurve 参数域递减。
    let decreasing = arc(p3(0.0, 0.0, 0.0), 1.0, 1.0, 0.0);
    let (brep, samples) = trim_edge_fixture(plane(), Some(decreasing), samples.clone(), None);
    let error = sample_trim_from_edge(&brep, &plane(), 0, &samples, 1.0, 0.01).unwrap_err();
    assert!(error.contains("参数域非法"), "{error}");

    // pcurve 求值失败（空折线）。
    let empty_polyline = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: Vec::new(),
        closed: false,
    });
    let (brep, samples) = trim_edge_fixture(plane(), Some(empty_polyline), samples.clone(), None);
    let error = sample_trim_from_edge(&brep, &plane(), 0, &samples, 1.0, 0.01).unwrap_err();
    assert!(error.contains("折线没有点"), "{error}");

    // 曲面求值失败（pcurve 端点为 NaN）。
    let nan_curve = line2(p2(f64::NAN, 0.0), p2(1.0, 0.0));
    let (brep, samples) = trim_edge_fixture(plane(), Some(nan_curve), samples.clone(), None);
    let error = sample_trim_from_edge(&brep, &plane(), 0, &samples, 1.0, 0.01).unwrap_err();
    assert!(error.contains("曲面求值失败"), "{error}");

    // 拓扑边采样不足 2 点。
    let short = EdgeSamples {
        points: vec![Point3::ORIGIN],
        params: vec![0.0],
    };
    let (brep, _) = trim_edge_fixture(
        plane(),
        Some(line2(p2(0.0, 0.0), p2(1.0, 0.0))),
        short,
        None,
    );
    let error = sample_trim_from_edge(
        &brep,
        &plane(),
        0,
        &EdgeSamples {
            points: vec![Point3::ORIGIN],
            params: vec![0.0],
        },
        1.0,
        0.01,
    )
    .unwrap_err();
    assert!(error.contains("不足 2 点"), "{error}");
}

#[test]
fn sample_trim_from_edge_repairs_endpoint_and_interior_mismatch() {
    // 端点不一致：平面支持反投影，返回修复说明。
    let samples = two_point_samples(Point3::ORIGIN, p3(1.0, 0.0, 0.0));
    let (brep, samples) = trim_edge_fixture(
        plane(),
        Some(line2(p2(0.0, 0.0), p2(2.0, 0.0))),
        samples,
        None,
    );
    let (uvs, points, repair) =
        sample_trim_from_edge(&brep, &plane(), 0, &samples, 1.0, 0.01).unwrap();
    assert_eq!(points, vec![Point3::ORIGIN, p3(1.0, 0.0, 0.0)]);
    assert!(close(uvs[1].x, 1.0, 1e-12));
    assert!(repair.is_some());
    assert!(repair.unwrap().contains("端点偏差"));

    // 面内不一致：端点一致但 pcurve 是弦、3D 边是圆弧，按 3D 反投影修复。
    let quarter = arc(Point3::ORIGIN, 1.0, 0.0, FRAC_PI_2);
    let mut points = Vec::new();
    let mut params = Vec::new();
    for step in 0..=4 {
        let t = FRAC_PI_2 * step as f64 / 4.0;
        points.push(curve_point_3d(&quarter, t).unwrap());
        params.push(t);
    }
    let samples = EdgeSamples { points, params };
    let (brep, samples) = trim_edge_fixture(
        plane(),
        Some(line2(p2(1.0, 0.0), p2(0.0, 1.0))),
        samples,
        None,
    );
    let (uvs, _, repair) = sample_trim_from_edge(&brep, &plane(), 0, &samples, 1.0, 0.01).unwrap();
    let repair = repair.expect("面内偏差应触发反投影修复");
    assert!(repair.contains("面内偏差"), "{repair}");
    assert!(close(uvs[2].x, (PI / 4.0).cos(), 1e-9));

    // 不支持的曲面：显式错误。
    let revolution = Surface::Revolution(RevolutionSurface {
        curve: line3(p3(1.0, 0.0, 0.0), p3(1.0, 0.0, 1.0)),
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: None,
        v_domain: None,
    });
    let samples = two_point_samples(p3(1.0, 0.0, 0.0), p3(0.5, 0.5, 0.0));
    let (brep, samples) = trim_edge_fixture(
        revolution.clone(),
        Some(line2(p2(0.0, 0.0), p2(2.0, 0.0))),
        samples,
        None,
    );
    let error = sample_trim_from_edge(&brep, &revolution, 0, &samples, 1.0, 0.01).unwrap_err();
    assert!(error.contains("不支持反投影"), "{error}");
}

#[test]
fn sample_trim_from_edge_flips_closed_edge_direction() {
    let cylinder = Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius: 1.0,
    });
    // 规范采样顺时针（角度递减），pcurve 从 0 到 2π（逆时针）。
    let angles = [0.0, -FRAC_PI_2, -PI, -3.0 * FRAC_PI_2, -TAU];
    let points: Vec<Point3> = angles
        .iter()
        .map(|angle| p3(angle.cos(), angle.sin(), 0.0))
        .collect();
    let samples = EdgeSamples {
        points,
        params: vec![0.0, 0.25, 0.5, 0.75, 1.0],
    };
    let (brep, samples) = trim_edge_fixture(
        cylinder.clone(),
        Some(line2(p2(0.0, 0.0), p2(TAU, 0.0))),
        samples,
        None,
    );
    let (uvs, points, repair) =
        sample_trim_from_edge(&brep, &cylinder, 0, &samples, 1.0, 0.01).unwrap();
    assert!(repair.is_none(), "{repair:?}");
    assert_eq!(points.len(), 5);
    assert!(points[1].y > 0.9, "闭合边应翻转成逆时针：{points:?}");
    assert_eq!(uvs.len(), 5);
}

#[test]
fn interior_mismatch_guards_and_endpoint_tolerance_math() {
    let surface = plane();
    assert_eq!(
        interior_mismatch(
            &surface,
            &[Point3::ORIGIN, p3(1.0, 0.0, 0.0)],
            &[p2(0.0, 0.0)]
        ),
        None
    );
    assert_eq!(
        interior_mismatch(&surface, &[Point3::ORIGIN, p3(1.0, 0.0, 0.0)], &[]),
        None
    );
    // 参数非有限：曲面求值失败，返回 None。
    assert_eq!(
        interior_mismatch(
            &surface,
            &[Point3::ORIGIN, p3(1.0, 0.0, 0.0), p3(0.0, 1.0, 0.0)],
            &[p2(0.0, 0.0), p2(f64::NAN, 0.0), p2(0.0, 1.0)]
        ),
        None
    );
    let mismatch = interior_mismatch(
        &surface,
        &[Point3::ORIGIN, p3(0.5, 0.0, 0.0), p3(0.0, 1.0, 0.0)],
        &[p2(0.0, 0.0), p2(0.5, 0.0), p2(0.0, 1.0)],
    )
    .unwrap();
    assert!(mismatch <= 1e-12);

    // 端点容差：trim 容差、边顶点容差、scale 下限取最大。
    let mut brep = Brep::new(1e-6);
    let mut trim = Trim {
        curve_2d: None,
        curve_3d: None,
        edge: None,
        reversed: false,
        tolerance: 1e-3,
        start: None,
        end: None,
    };
    assert!(close(
        endpoint_mismatch_tolerance(&brep, &trim, 1.0),
        4e-3,
        1e-15
    ));

    brep.vertices.push(Vertex {
        point: Point3::ORIGIN,
        tolerance: 0.1,
    });
    brep.edges.push(Edge {
        curve: 0,
        vertex_start: Some(0),
        vertex_end: Some(0),
        tolerance: 1e-6,
        domain: None,
    });
    trim.edge = Some(0);
    assert!(close(
        endpoint_mismatch_tolerance(&brep, &trim, 1.0),
        0.4,
        1e-12
    ));
    assert!(close(
        endpoint_mismatch_tolerance(&brep, &trim, 1e9),
        1.0,
        1e-12
    ));
}

/* ───────────────────── 闭合边接缝规则网格 ───────────────────── */

/// 把圆柱面参数化成“u = 管长、v = 圆角”的拉伸曲面：
/// `S(u,v) = (1 + u, cos v, sin v)`，v=0 与 v=2π 是同一条 3D 接缝。
fn seam_brep() -> Brep {
    let mut brep = Brep::new(1e-6);
    brep.flags.topology_complete = true;
    brep.surfaces.push(Surface::Extrusion(ExtrusionSurface {
        profile: arc(Point3::ORIGIN, 1.0, 0.0, TAU),
        vector: Vec3::X,
        u_domain: Some([0.0, 1.0]),
        v_domain: None,
    }));
    brep.vertices.push(Vertex {
        point: p3(1.0, 0.0, 0.0),
        tolerance: 1e-6,
    });
    brep.vertices.push(Vertex {
        point: p3(2.0, 0.0, 0.0),
        tolerance: 1e-6,
    });
    // 四条 trim 的 2D pcurve（u ∈ [0,1]，v ∈ [0,2π]）。
    let pcurves = [
        line2(p2(0.0, 0.0), p2(1.0, 0.0)),
        line2(p2(1.0, 0.0), p2(1.0, TAU)),
        line2(p2(1.0, TAU), p2(0.0, TAU)),
        line2(p2(0.0, TAU), p2(0.0, 0.0)),
    ];
    for pcurve in pcurves {
        brep.curves.push(pcurve);
    }
    // 边表只在 seam_pattern 里用于 closed(e1)/closed(e3) 判定。
    brep.edges.push(Edge {
        curve: 0,
        vertex_start: Some(0),
        vertex_end: Some(1),
        tolerance: 1e-6,
        domain: Some([0.0, 1.0]),
    });
    brep.edges.push(Edge {
        curve: 1,
        vertex_start: Some(1),
        vertex_end: Some(1),
        tolerance: 1e-6,
        domain: Some([0.0, TAU]),
    });
    brep.edges.push(Edge {
        curve: 2,
        vertex_start: Some(0),
        vertex_end: Some(0),
        tolerance: 1e-6,
        domain: Some([0.0, TAU]),
    });
    let trims = [
        (0usize, 0usize, Some(p3(1.0, 0.0, 0.0))),
        (1, 1, None),
        (2, 0, Some(p3(2.0, 0.0, 0.0))),
        (3, 2, None),
    ];
    for (curve_2d, edge, start) in trims {
        brep.trims.push(Trim {
            curve_2d: Some(curve_2d),
            curve_3d: None,
            edge: Some(edge),
            reversed: false,
            tolerance: 1e-6,
            start,
            end: None,
        });
    }
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims: vec![0, 1, 2, 3],
    });
    brep.faces.push(Face {
        surface: 0,
        loops: vec![0],
        reversed: true,
    });
    brep
}

fn seam_edge_samples(steps: usize) -> Vec<Option<EdgeSamples>> {
    let mut right_points = Vec::with_capacity(steps + 1);
    let mut left_points = Vec::with_capacity(steps + 1);
    let mut params = Vec::with_capacity(steps + 1);
    for step in 0..=steps {
        let v = TAU * step as f64 / steps as f64;
        right_points.push(p3(1.0 + v.cos(), v.sin(), 0.0));
        left_points.push(p3(v.cos(), v.sin(), 0.0));
        params.push(v);
    }
    vec![
        Some(EdgeSamples {
            points: vec![p3(1.0, 0.0, 0.0), p3(2.0, 0.0, 0.0)],
            params: vec![0.0, 1.0],
        }),
        Some(EdgeSamples {
            points: right_points,
            params: params.clone(),
        }),
        Some(EdgeSamples {
            points: left_points,
            params,
        }),
    ]
}

#[test]
fn extract_seam_face_builds_regular_grid_and_falls_back() {
    let brep = seam_brep();
    let surface = brep.surfaces[0].clone();
    let samples = seam_edge_samples(8);

    let plan = extract_seam_face(&brep, 0, &surface, &samples, 1.0, 0.01, [0, 1, 2, 3])
        .expect("闭合边接缝应建规则网格");
    // 横向固定 8 段；接缝方向按单元对角线弦高自适应加密，网格必须是
    // (nu+1)×(nv+1) 顶点的规则四边形剖分。
    let nv = 8usize;
    assert_eq!(plan.vertices.len() % (nv + 1), 0);
    let nu = plan.vertices.len() / (nv + 1) - 1;
    assert!(nu >= 1);
    assert_eq!(plan.triangles.len(), 2 * nu * nv);
    assert!(plan.reversed);
    assert!(plan.boundary_locked);
    assert!(plan.boundary_3d.iter().all(Option::is_some));
    assert_eq!(plan.boundary_segments.len(), 2 * (nu + nv));
    assert!(plan.base_max_edge > 0.0);
    assert!(plan.repairs.is_empty());
    // 接缝两行（j=0 / j=nv）在 3D 里是同一批点（闭合轮廓首末点数值上可差 1e-16）。
    let width = nv + 1;
    for i in 0..=nu {
        let left = plan.boundary_3d[i * width].expect("接缝行有 3D");
        let right = plan.boundary_3d[i * width + nv].expect("接缝行有 3D");
        assert!(left.distance_to(right) <= 1e-9, "{left:?} vs {right:?}");
    }

    // 经 extract_face 的 seam 分支也应得到同一计划（同样的规则网格结构）。
    let plan = extract_face(&brep, 0, 0.01, &samples, 1.0).unwrap();
    let nu = plan.vertices.len() / (nv + 1) - 1;
    assert_eq!(plan.triangles.len(), 2 * nu * nv);
    assert!(plan.boundary_locked);

    // seam 计划失败（缺采样）时回退到通用 2D pcurve 路径，并锁定闭合边边界。
    let empty = vec![None; 3];
    let plan = extract_face(&brep, 0, 0.01, &empty, 1.0).unwrap();
    assert!(plan.boundary_locked);
    assert!(plan.boundary_3d.iter().all(Option::is_none));
    assert_eq!(plan.triangles.len(), 2);

    // 直接调用：缺采样 / 缺 trim / 缺边 / 采样条数不一致都返回 None。
    assert!(extract_seam_face(&brep, 0, &surface, &[], 1.0, 0.01, [0, 1, 2, 3]).is_none());

    let mut missing_first = samples.clone();
    missing_first[0] = None;
    assert!(
        extract_seam_face(&brep, 0, &surface, &missing_first, 1.0, 0.01, [0, 1, 2, 3]).is_none()
    );

    let mut truncated = brep.clone();
    truncated.loops[0].trims.pop();
    let truncated_samples = seam_edge_samples(8);
    assert!(extract_seam_face(
        &truncated,
        0,
        &surface,
        &truncated_samples,
        1.0,
        0.01,
        [0, 1, 2, 3]
    )
    .is_none());

    // 两条端部圆的采样条数不同（保留首尾、删掉中间一点）：无法共用网格行。
    let mut uneven = seam_edge_samples(8);
    let mut left = uneven[2].clone().unwrap();
    left.points.remove(4);
    left.params.remove(4);
    uneven[2] = Some(left);
    assert!(extract_seam_face(&brep, 0, &surface, &uneven, 1.0, 0.01, [0, 1, 2, 3]).is_none());
}

/* ───────────────────── 接缝网格的防御分支 ───────────────────── */

fn seam_variant(mutate: impl FnOnce(&mut Brep)) -> Brep {
    let mut brep = seam_brep();
    mutate(&mut brep);
    brep
}

#[test]
fn extract_seam_face_reverses_rows_and_guards_rectangle_shape() {
    let surface = seam_brep().surfaces[0].clone();
    let samples = seam_edge_samples(8);

    // 0 号接缝 trim 反向（u 递减）：规则网格内部把整行反转后仍应成功。
    let reversed_seam = seam_variant(|brep| {
        brep.curves[0] = line2(p2(1.0, 0.0), p2(0.0, 0.0));
        brep.trims[0].start = Some(p3(2.0, 0.0, 0.0));
    });
    let plan = extract_seam_face(
        &reversed_seam,
        0,
        &surface,
        &samples,
        1.0,
        0.01,
        [0, 1, 2, 3],
    )
    .expect("反向接缝行应被规整");
    let nv = 8usize;
    let nu = plan.vertices.len() / (nv + 1) - 1;
    assert_eq!(plan.triangles.len(), 2 * nu * nv);

    // 端部圆 trim 反向（v 递减）：右列反转后仍应成功。
    let reversed_circle = seam_variant(|brep| {
        brep.curves[1] = line2(p2(1.0, TAU), p2(1.0, 0.0));
    });
    assert!(extract_seam_face(
        &reversed_circle,
        0,
        &surface,
        &samples,
        1.0,
        0.01,
        [0, 1, 2, 3]
    )
    .is_some());

    // 端部圆退化成一点：vmin == vmax，矩形条件不成立。
    let collapsed_circle = seam_variant(|brep| {
        brep.curves[3] = line2(p2(0.0, 0.0), p2(0.0, 0.0));
    });
    assert!(extract_seam_face(
        &collapsed_circle,
        0,
        &surface,
        &samples,
        1.0,
        0.01,
        [0, 1, 2, 3]
    )
    .is_none());

    // 接缝行落在 v=2π（3D 位置与 v=0 相同）：与端部圆给出的 vmin 不一致。
    let shifted_seam = seam_variant(|brep| {
        brep.curves[0] = line2(p2(0.0, TAU), p2(1.0, TAU));
    });
    assert!(extract_seam_face(
        &shifted_seam,
        0,
        &surface,
        &samples,
        1.0,
        0.01,
        [0, 1, 2, 3]
    )
    .is_none());

    // 第二条接缝行落在 v=0：与 vmax 不一致。
    let shifted_back = seam_variant(|brep| {
        brep.curves[2] = line2(p2(1.0, 0.0), p2(0.0, 0.0));
        brep.trims[2].start = Some(p3(2.0, 0.0, 0.0));
    });
    assert!(extract_seam_face(
        &shifted_back,
        0,
        &surface,
        &samples,
        1.0,
        0.01,
        [0, 1, 2, 3]
    )
    .is_none());

    // 端部圆采样在参数上重复最后一个点：v 序列不再严格递增。
    let mut duplicated = Vec::new();
    for step in 0..=8 {
        let v = if step == 7 {
            TAU
        } else {
            TAU * step as f64 / 8.0
        };
        duplicated.push(v);
    }
    let mut duplicate_samples = seam_edge_samples(8);
    for edge in [1usize, 2] {
        let mut sample = duplicate_samples[edge].clone().unwrap();
        for (point, v) in sample.points.iter_mut().zip(&duplicated) {
            if edge == 1 {
                *point = p3(1.0 + v.cos(), v.sin(), 0.0);
            } else {
                *point = p3(v.cos(), v.sin(), 0.0);
            }
        }
        sample.params = duplicated.clone();
        duplicate_samples[edge] = Some(sample);
    }
    // 第 7、8 个点参数相同：闭合曲线的重复闭合点会被去重后继续建网格
    //（过去直接拒绝；去重只发生在连续重复参数处，不会掩盖真实条数不一致）。
    let brep = seam_brep();
    assert!(extract_seam_face(
        &brep,
        0,
        &surface,
        &duplicate_samples,
        1.0,
        0.01,
        [0, 1, 2, 3]
    )
    .is_some());
}

#[test]
fn sample_trim_from_edge_reports_unsupported_interior_mismatch() {
    // 端点一致、内部不一致，但曲面不支持反投影：显式错误。
    let revolution = Surface::Revolution(RevolutionSurface {
        curve: line3(p3(1.0, 0.0, 0.0), p3(1.0, 0.0, 1.0)),
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: None,
        v_domain: None,
    });
    // 曲面点 S(u,v) = (cos u, sin u, v)。
    let samples = EdgeSamples {
        points: vec![
            p3(1.0, 0.0, 0.0),
            p3(1.0, 0.0, 0.2),
            p3(0.955_336_458_807_157, 0.295_520_208_018_697, 0.5),
            p3(1.0, 0.0, 0.8),
            p3(1.0, 0.0, 1.0),
        ],
        params: vec![0.0, 0.2, 0.5, 0.8, 1.0],
    };
    let (brep, samples) = trim_edge_fixture(
        revolution.clone(),
        Some(line2(p2(0.0, 0.0), p2(0.0, 1.0))),
        samples,
        None,
    );
    let error = sample_trim_from_edge(&brep, &revolution, 0, &samples, 1.0, 0.01).unwrap_err();
    assert!(error.contains("面内偏差"), "{error}");
    assert!(error.contains("不支持反投影"), "{error}");
}

#[test]
fn sample_trim_curve_rejects_invalid_domain() {
    let decreasing = arc(p3(0.0, 0.0, 0.0), 1.0, 1.0, 0.0);
    let error = sample_trim_curve(&decreasing, &plane(), 0.01).unwrap_err();
    assert!(error.contains("参数域非法"), "{error}");
}

#[test]
fn extract_face_corrects_trim_direction_from_previous_boundary_point() {
    // 把第二条 trim 的 start 写成边的“终点”：规范采样先反向，
    // extract_face 再按上一段链尾把它纠正回环方向。
    let mut brep = topology_square_brep();
    brep.trims[1].start = Some(p3(1.0, 1.0, 0.0));
    let samples = build_edge_samples(&brep, 1e-3);
    let plan = extract_face(&brep, 0, 1e-3, &samples, 1.0).unwrap();
    assert_eq!(plan.triangles.len(), 2);
    assert!(plan.boundary_3d.iter().all(Option::is_some));
    assert_eq!(plan.repairs.len(), 1, "{:?}", plan.repairs);
    assert!(plan.repairs[0].contains("反投影"), "{:?}", plan.repairs);
}

#[test]
fn extract_seam_face_records_projection_repairs() {
    // 用平面替代拉伸曲面：pcurve 端点与 3D 采样不一致时走平面反投影，
    // 修复说明在矩形条件失败前就已记录（覆盖 seam 的 repairs 分支）。
    let mut brep = seam_brep();
    brep.surfaces[0] = plane();
    let surface = brep.surfaces[0].clone();
    let samples = seam_edge_samples(8);
    assert!(extract_seam_face(&brep, 0, &surface, &samples, 1.0, 0.01, [0, 1, 2, 3]).is_none());
}
