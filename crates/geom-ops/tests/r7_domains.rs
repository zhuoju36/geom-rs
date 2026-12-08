//! R7：参数域语义回归——split/trim/join 的域保持、面自然域、构造实体的域可查询。
//!
//! 断言一律用**父参数区间**和**求值点**，不比“看起来差不多”的数字：
//! - 能保参数的类型（NURBS/Arc/PolyCurve）结果域必须是父域的子区间；
//! - 不能保参数的类型（Line/Polyline）用 [`CurveDomainMap`] 显式记录映射；
//! - join 摊平 PolyCurve 后 `segmentDomains` 保留每段原区间长度。

use std::f64::consts::{FRAC_PI_2, TAU};

use geom_core::brep::{Brep, Face, Loop, LoopKind, Trim};
use geom_core::curve::{ArcCurve, Curve, LineCurve, NurbsCurve, PolyCurve, PolylineCurve};
use geom_core::surface::{PlaneSurface, RevolutionSurface};
use geom_core::{Point3, Surface, Vec3};

use geom_ops::{
    curve_domain, curve_evaluate, extrude_solid, face_area, face_natural_domain, join_curves,
    revolve_solid, split_curve, split_curve_with_domains, split_face, trim_curve,
    trim_curve_with_domains, trim_face, untrim_face, SplitDirection, SplitOptions, SplitSpec,
    TrimCurve, TrimMode, TrimOptions, TrimSide,
};

/* ───────────────────────── 构造器 ───────────────────────── */

fn line(start: Point3, end: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start,
        end,
    })
}

fn polyline(points: Vec<Point3>) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points,
        closed: false,
    })
}

fn arc_xy(center: Point3, radius: f64, start: f64, end: f64) -> Curve {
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

/// 一条次数 2、参数域 `[2, 5]` 的 NURBS 曲线。
fn shifted_nurbs() -> Curve {
    Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![2.0, 2.0, 2.0, 5.0, 5.0, 5.0],
        control_points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
        ],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    })
}

fn xy_plane() -> Surface {
    Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
    })
}

fn line2(start: [f64; 2], end: [f64; 2]) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start: Point3::new(start[0], start[1], 0.0),
        end: Point3::new(end[0], end[1], 0.0),
    })
}

fn push_uv_line_loop(brep: &mut Brep, points: &[[f64; 2]]) -> usize {
    let mut trims = Vec::with_capacity(points.len());
    for index in 0..points.len() {
        let start = points[index];
        let end = points[(index + 1) % points.len()];
        let curve_index = brep.curves.len();
        brep.curves.push(line2(start, end));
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
    let loop_index = brep.loops.len();
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims,
    });
    loop_index
}

fn plane_rectangle_brep(u: f64, v: f64) -> Brep {
    let mut brep = Brep::new(1e-9);
    brep.flags.topology_complete = false;
    brep.surfaces.push(xy_plane());
    let loop_index = push_uv_line_loop(&mut brep, &[[0.0, 0.0], [u, 0.0], [u, v], [0.0, v]]);
    brep.faces.push(Face {
        surface: 0,
        loops: vec![loop_index],
        reversed: false,
    });
    brep
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    let difference = (actual - expected).abs();
    assert!(
        difference <= tolerance,
        "{label}: 实际 {actual}，期望 {expected}，差 {difference} > {tolerance}"
    );
}

/* ───────────────────── split 域语义 ───────────────────── */

#[test]
fn split_nurbs_keeps_parent_domain_subintervals() {
    let curve = shifted_nurbs();
    let (left, right) = split_curve(&curve, 3.5).unwrap();
    assert_eq!(curve_domain(&left).unwrap(), [2.0, 3.5]);
    assert_eq!(curve_domain(&right).unwrap(), [3.5, 5.0]);

    // 两段在父参数处求值必须逐点一致（域是父域的子区间，不是重新归一化）。
    for step in 0..=10 {
        let parent = 2.0 + step as f64 * 0.3;
        let original = geom_nurbs::evaluate_any(&curve, parent).unwrap();
        let piece = if parent <= 3.5 {
            geom_nurbs::evaluate_any(&left, parent).unwrap()
        } else {
            geom_nurbs::evaluate_any(&right, parent).unwrap()
        };
        assert!(
            original.distance_to(piece) <= 1e-12,
            "父参数 {parent} 处两段求值不一致"
        );
    }

    // mapped API 的仿射映射是恒等（NURBS 保参数）。
    let (left, right) = split_curve_with_domains(&curve, 3.5).unwrap();
    assert!(left.map.is_identity());
    assert!(right.map.is_identity());
    assert_close(left.map.to_source(2.5), 2.5, 1e-15, "NURBS 左段映射");
}

#[test]
fn split_line_records_parent_interval_even_though_domain_resets() {
    let curve = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let (left, right) = split_curve_with_domains(&curve, 0.3).unwrap();
    // 子段是 Line，自然域仍是 [0,1]。
    assert_eq!(curve_domain(&left.curve).unwrap(), [0.0, 1.0]);
    assert_eq!(curve_domain(&right.curve).unwrap(), [0.0, 1.0]);
    // 映射记录父区间 [0,0.3] / [0.3,1]。
    assert_close(left.map.to_source(1.0), 0.3, 1e-15, "左段终点");
    assert_close(right.map.to_source(0.0), 0.3, 1e-15, "右段起点");
    assert_close(right.map.to_source(1.0), 1.0, 1e-15, "右段终点");
    // 端点几何对应。
    let split_point = curve_evaluate(&curve, 0.3).unwrap();
    assert!(
        curve_evaluate(&left.curve, 1.0)
            .unwrap()
            .distance_to(split_point)
            <= 1e-15
    );
}

/* ───────────────────── trim 域语义 ───────────────────── */

#[test]
fn trim_nurbs_keeps_kept_interval() {
    let curve = shifted_nurbs();
    let kept = trim_curve(&curve, 2.5, 4.0, TrimMode::Keep).unwrap();
    assert_eq!(kept.len(), 1);
    assert_eq!(curve_domain(&kept[0]).unwrap(), [2.5, 4.0]);
    assert!(
        curve_evaluate(&kept[0], 3.0)
            .unwrap()
            .distance_to(curve_evaluate(&curve, 3.0).unwrap())
            <= 1e-15,
        "trim 后求值点必须与父曲线同参数一致"
    );

    let mapped = trim_curve_with_domains(&curve, 2.5, 4.0, TrimMode::Keep).unwrap();
    assert_eq!(mapped.len(), 1);
    assert!(mapped[0].map.is_identity());

    // Remove 得到两侧区间，各自保留父参数。
    let removed = trim_curve_with_domains(&curve, 2.5, 4.0, TrimMode::Remove).unwrap();
    assert_eq!(removed.len(), 2);
    assert_eq!(removed[0].map.source_domain, [2.0, 2.5]);
    assert_eq!(removed[1].map.source_domain, [4.0, 5.0]);
    assert_eq!(curve_domain(&removed[0].curve).unwrap(), [2.0, 2.5]);
    assert_eq!(curve_domain(&removed[1].curve).unwrap(), [4.0, 5.0]);
}

#[test]
fn trim_polyline_and_line_expose_mapping_to_parent_parameters() {
    let curve = polyline(vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(2.0, 1.0, 0.0),
    ]);
    let mapped = trim_curve_with_domains(&curve, 0.2, 0.7, TrimMode::Keep).unwrap();
    assert_eq!(mapped.len(), 1);
    // 折线子段自然域 [0,1]，映射回父参数 [0.2, 0.7]。
    assert_eq!(curve_domain(&mapped[0].curve).unwrap(), [0.0, 1.0]);
    assert_close(mapped[0].map.to_source(0.0), 0.2, 1e-15, "折线子段起点");
    assert_close(mapped[0].map.to_source(1.0), 0.7, 1e-15, "折线子段终点");
    let expected_start = curve_evaluate(&curve, 0.2).unwrap();
    assert!(
        curve_evaluate(&mapped[0].curve, 0.0)
            .unwrap()
            .distance_to(expected_start)
            <= 1e-15
    );
}

/* ───────────────────── join 域语义 ───────────────────── */

#[test]
fn join_flattens_polycurve_and_records_segment_domains() {
    let first = polyline(vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)]);
    let second = arc_xy(Point3::new(1.0, 1.0, 0.0), 1.0, -FRAC_PI_2, 0.0);
    // 让第二段起点 = 第一段终点（1,0）：arc 从 -90° 到 0°。
    let polycurve = Curve::PolyCurve(PolyCurve::new(vec![first, second], Vec::new()).unwrap());
    let third = line(Point3::new(2.0, 1.0, 0.0), Point3::new(3.0, 1.0, 0.0));
    assert!(
        curve_evaluate(&polycurve, curve_domain(&polycurve).unwrap()[1])
            .unwrap()
            .distance_to(Point3::new(2.0, 1.0, 0.0))
            <= 1e-12
    );
    let joined = join_curves(&polycurve, &third, 1e-9).unwrap();
    let Curve::PolyCurve(joined) = &joined else {
        panic!("join 结果应为 PolyCurve");
    };
    // PolyCurve 输入被摊平：line + arc + line = 3 段。
    assert_eq!(joined.segments.len(), 3);
    assert_eq!(joined.segment_domains.len(), 3);
    // 区间长度保留原段参数跨度（line 1、arc π/2、line 1）。
    assert_close(
        joined.segment_domains[0][1] - joined.segment_domains[0][0],
        1.0,
        1e-15,
        "段 0 跨度",
    );
    assert_close(
        joined.segment_domains[1][1] - joined.segment_domains[1][0],
        FRAC_PI_2,
        1e-15,
        "段 1 跨度",
    );
    assert_close(
        joined.segment_domains[2][1] - joined.segment_domains[2][0],
        1.0,
        1e-15,
        "段 2 跨度",
    );
    // 首尾相接、整体从 0 起。
    assert_eq!(joined.segment_domains[0][0], 0.0);
    assert_close(
        joined.segment_domains[2][1],
        2.0 + FRAC_PI_2,
        1e-15,
        "总域终点",
    );
}

/* ───────────────────── 面自然域 ───────────────────── */

#[test]
fn trim_face_keeps_natural_domain_and_untrim_restores_it() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    let before = face_natural_domain(&brep, 0, 1e-9).unwrap();
    assert_eq!(before.u, [0.0, 4.0]);
    assert_eq!(before.v, [0.0, 3.0]);

    let cut = polyline(vec![
        Point3::new(2.0, 3.0, 0.0),
        Point3::new(2.0, 1.5, 0.0),
        Point3::new(4.0, 1.5, 0.0),
    ]);
    let trimmed = trim_face(
        &brep,
        0,
        &TrimCurve::Curve3d(cut),
        &TrimOptions {
            side: TrimSide::Right,
            ..TrimOptions::default()
        },
    )
    .unwrap();
    let after = face_natural_domain(&trimmed, 0, 1e-9).unwrap();
    assert_eq!(after, before, "trim 后自然域必须保持父曲面域");
    assert_close(
        face_area(&trimmed, 0, 1e-9).unwrap(),
        9.0,
        1e-12,
        "L 形面积",
    );

    let report = untrim_face(&trimmed, 0, 1e-9).unwrap();
    assert_eq!(report.natural_domain, before);
    assert_eq!(
        face_natural_domain(&report.brep, 0, 1e-9).unwrap(),
        before,
        "untrim 后自然域回到原域"
    );
}

#[test]
fn split_face_halves_keep_parent_natural_domain() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    let expected = face_natural_domain(&brep, 0, 1e-9).unwrap();
    let split = split_face(
        &brep,
        0,
        &SplitSpec::Isoparametric {
            direction: SplitDirection::U,
            parameter: 2.0,
        },
        &SplitOptions::default(),
    )
    .unwrap();
    split.brep.validate().unwrap();
    assert_eq!(split.brep.faces.len(), 2);
    // 两半各自记录自己的参数域：左半 u∈[0,2]、右半 u∈[2,4]；v 保持父域，
    // 两者并集 = split 前的父曲面自然域（不伪造、也不丢父域信息）。
    let left = face_natural_domain(&split.brep, split.face_a, 1e-9).expect("左半应有可查询自然域");
    let right = face_natural_domain(&split.brep, split.face_b, 1e-9).expect("右半应有可查询自然域");
    assert_close(left.u[0], expected.u[0], 1e-12, "左半 u 起点");
    assert_close(left.u[1], 2.0, 1e-9, "左半 u 终点");
    assert_close(right.u[0], 2.0, 1e-9, "右半 u 起点");
    assert_close(right.u[1], expected.u[1], 1e-12, "右半 u 终点");
    assert_eq!(left.v, expected.v);
    assert_eq!(right.v, expected.v);
    assert_close(
        face_area(&split.brep, split.face_a, 1e-9).unwrap(),
        6.0,
        1e-12,
        "左半面积",
    );
    assert_close(
        face_area(&split.brep, split.face_b, 1e-9).unwrap(),
        6.0,
        1e-12,
        "右半面积",
    );
}

/* ───────────────────── 构造实体的域可查询 ───────────────────── */

fn rect_xy(width: f64, height: f64, z: f64) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            Point3::new(0.0, 0.0, z),
            Point3::new(width, 0.0, z),
            Point3::new(width, height, z),
            Point3::new(0.0, height, z),
        ],
        closed: true,
    })
}

fn rect_xz(width: f64, height: f64) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(width, 0.0, 0.0),
            Point3::new(width, 0.0, height),
            Point3::new(0.0, 0.0, height),
        ],
        closed: true,
    })
}

#[test]
fn constructed_solids_faces_have_queryable_natural_domains() {
    let extruded = extrude_solid(&rect_xy(2.0, 3.0, 0.0), Vec3::new(0.0, 0.0, 4.0)).unwrap();
    for face in 0..extruded.faces.len() {
        let domain = face_natural_domain(&extruded, face, 1e-9)
            .unwrap_or_else(|error| panic!("拉伸实体 face {face} 应有自然域：{error}"));
        assert!(domain.is_valid(), "face {face} 自然域非法：{domain:?}");
        // 域内取中点必须落在实体面上（[0,2]×[0,3]×[0,4] 表面，不伪造域）。
        let u = 0.5 * (domain.u[0] + domain.u[1]);
        let v = 0.5 * (domain.v[0] + domain.v[1]);
        let surface = &extruded.surfaces[extruded.faces[face].surface];
        let pt = geom_nurbs::evaluate_surface(surface, u, v)
            .unwrap_or_else(|error| panic!("face {face} 自然域中点求值失败：{error}"));
        assert!(
            pt.x >= -1e-9
                && pt.x <= 2.0 + 1e-9
                && pt.y >= -1e-9
                && pt.y <= 3.0 + 1e-9
                && pt.z >= -1e-9
                && pt.z <= 4.0 + 1e-9,
            "face {face} 中点 {pt:?} 越出实体包围盒"
        );
        let on_boundary = pt.x.abs() < 1e-9
            || (pt.x - 2.0).abs() < 1e-9
            || pt.y.abs() < 1e-9
            || (pt.y - 3.0).abs() < 1e-9
            || pt.z.abs() < 1e-9
            || (pt.z - 4.0).abs() < 1e-9;
        assert!(on_boundary, "face {face} 中点 {pt:?} 未落在实体表面上");
        assert!(geom_nurbs::surface_normal(surface, u, v).unwrap().is_some());
    }

    let revolved = revolve_solid(&rect_xz(2.0, 5.0), Point3::ORIGIN, Vec3::Z, TAU).unwrap();
    for face in 0..revolved.faces.len() {
        let domain = face_natural_domain(&revolved, face, 1e-9)
            .unwrap_or_else(|error| panic!("旋转实体 face {face} 应有自然域：{error}"));
        assert!(domain.is_valid(), "face {face} 自然域非法：{domain:?}");
        // 旋转实体的 u 是一个整周期（u 方向周期/接缝 = 0）。
        assert_close(domain.u[0], 0.0, 1e-12, "旋转实体 u 起点");
        assert!(
            (domain.u_span() - TAU).abs() < 1e-9,
            "face {face} u 应为一个整周期，实际 {}",
            domain.u_span()
        );
        let surface = &revolved.surfaces[revolved.faces[face].surface];
        assert!(surface.periodic().0, "旋转实体 u 应周期");
        assert_eq!(surface.seam().0, Some(0.0), "旋转实体 u 接缝 = 0");
        let u = 0.5 * (domain.u[0] + domain.u[1]);
        let v = 0.5 * (domain.v[0] + domain.v[1]);
        let pt = geom_nurbs::evaluate_surface(surface, u, v).expect("旋转面中点求值");
        let radial = (pt.x * pt.x + pt.y * pt.y).sqrt();
        assert!(
            radial <= 2.0 + 1e-9 && pt.z >= -1e-9 && pt.z <= 5.0 + 1e-9,
            "旋转面 {face} 中点 {pt:?} 越界"
        );
        let on_cylinder_boundary =
            (radial - 2.0).abs() < 1e-9 || pt.z.abs() < 1e-9 || (pt.z - 5.0).abs() < 1e-9;
        assert!(
            on_cylinder_boundary,
            "旋转面 {face} 中点 {pt:?} (r={radial}) 未落在圆柱表面上"
        );
    }
}

/* ───────────────────── 曲面域（旋转/拉伸）对应 ───────────────────── */

#[test]
fn revolution_surface_domain_and_periodic_seam() {
    let surface = Surface::Revolution(RevolutionSurface {
        curve: line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 2.0)),
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: None,
        v_domain: None,
    });
    let info = surface.domain_info();
    assert_eq!(info.natural, Some(([0.0, TAU], [0.0, 1.0])));
    assert!(info.periodic_u);
    assert!(!info.periodic_v);
    assert_eq!(info.seam_u, Some(0.0));
    assert_eq!(info.seam_v, None);
    // 跨 seam：u=2π 与 u=0 求值同一点。
    let start = geom_nurbs::evaluate_surface(&surface, 0.0, 0.5).unwrap();
    let end = geom_nurbs::evaluate_surface(&surface, TAU, 0.5).unwrap();
    assert!(start.distance_to(end) <= 1e-12);
    let wrapped = geom_nurbs::evaluate_surface(&surface, TAU + 0.25, 0.5).unwrap();
    let base = geom_nurbs::evaluate_surface(&surface, 0.25, 0.5).unwrap();
    assert!(wrapped.distance_to(base) <= 1e-12);
    // 曲面求值域与曲线域一致（v 端点）。
    let bottom = geom_nurbs::evaluate_surface(&surface, 0.0, 0.0).unwrap();
    assert!(bottom.distance_to(Point3::new(1.0, 0.0, 0.0)) <= 1e-12);
    let top = geom_nurbs::evaluate_surface(&surface, 0.0, 1.0).unwrap();
    assert!(top.distance_to(Point3::new(1.0, 0.0, 2.0)) <= 1e-12);
}

#[test]
fn periodic_nurbs_curve_wraps_across_seam() {
    // 有理整圆（periodic），结点域 [0,4]；u + 周期应回到同一点。
    // 有理二次整圆的四段权值：cos(π/4)。
    let weight = std::f64::consts::FRAC_PI_4.cos();
    let circle = Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
        control_points: vec![
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(-1.0, 1.0, 0.0),
            Point3::new(-1.0, 0.0, 0.0),
            Point3::new(-1.0, -1.0, 0.0),
            Point3::new(0.0, -1.0, 0.0),
            Point3::new(1.0, -1.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        ],
        weights: vec![1.0, weight, 1.0, weight, 1.0, weight, 1.0, weight, 1.0],
        rational: true,
        closed: true,
        periodic: true,
    });
    let domain = curve_domain(&circle).unwrap();
    assert_eq!(domain, [0.0, 4.0]);
    for step in 0..16 {
        let t = step as f64 * 0.17;
        let a = geom_nurbs::evaluate_any(&circle, t).unwrap();
        let b = geom_nurbs::evaluate_any(&circle, t + 4.0).unwrap();
        assert!(a.distance_to(b) <= 1e-12, "周期 t={t}");
    }
    // 曲线求值不伪造：整圆在参数域端点是同一点。
    assert!(
        geom_nurbs::evaluate_any(&circle, 0.0)
            .unwrap()
            .distance_to(geom_nurbs::evaluate_any(&circle, 4.0).unwrap())
            <= 1e-12
    );
    // 供参考的解析半径（只验证点落在单位圆上，不比对参数化）。
    for step in 0..32 {
        let t = step as f64 * 0.125;
        let point = geom_nurbs::evaluate_any(&circle, t).unwrap();
        assert!((point.x.hypot(point.y) - 1.0).abs() <= 1e-12);
    }
}

#[test]
fn face_domain_uses_surface_natural_domain_when_not_recorded() {
    // 没有 faceAttributes 的平面矩形：由外环包围盒推导，且 trim 后保持。
    let brep = plane_rectangle_brep(4.0, 3.0);
    let domain = face_natural_domain(&brep, 0, 1e-9).unwrap();
    assert!(domain.is_valid());
    assert_close(domain.u_span(), 4.0, 1e-12, "u 跨度");
    assert_close(domain.v_span(), 3.0, 1e-12, "v 跨度");
    assert!(matches!(brep.surfaces[0], Surface::Plane(_)));
}
