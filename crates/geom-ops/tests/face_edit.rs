//! M4.1 面编辑测试：trim / untrim / split / join / explode / 面内孔。
//!
//! 精度断言一律对解析面积：平面矩形/多边形用 shoelace，圆柱用 `R·Δu·Δv`，
//! 圆孔用 `πr²`。所有结果同时跑 `Brep::validate`，失败不伪造拓扑。

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use geom_core::brep::{Brep, Face, Loop, LoopKind, Trim};
use geom_core::curve::{ArcCurve, Curve, LineCurve, PolylineCurve};
use geom_core::surface::{CylinderSurface, PlaneSurface};
use geom_core::{Point3, Surface, Vec3};

use geom_ops::{
    add_circle_hole, add_hole, explode, face_area, join_faces, split_face, trim_face, untrim_face,
    HoleOptions, SplitDirection, SplitOptions, SplitSpec, TrimCurve, TrimOptions, TrimSide,
};

/* ───────────────────────── 构造器 ───────────────────────── */

fn xy_plane() -> Surface {
    Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
    })
}

fn zone_cylinder(radius: f64) -> Surface {
    Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius,
    })
}

fn line2(start: [f64; 2], end: [f64; 2]) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start: Point3::new(start[0], start[1], 0.0),
        end: Point3::new(end[0], end[1], 0.0),
    })
}

fn polyline3(points: Vec<[f64; 3]>) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points: points
            .into_iter()
            .map(|point| Point3::new(point[0], point[1], point[2]))
            .collect(),
        closed: false,
    })
}

/// 用 2D 直线 pcurve 压一个环（不建 edge/vertex，保持 fixture 最小）。
fn push_uv_line_loop(brep: &mut Brep, kind: LoopKind, points: &[[f64; 2]]) -> usize {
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
    brep.loops.push(Loop { kind, trims });
    loop_index
}

/// 平面矩形面 `[0, u] × [0, v]`。
fn plane_rectangle_brep(u: f64, v: f64) -> Brep {
    let mut brep = Brep::new(1e-9);
    brep.flags.topology_complete = false;
    brep.surfaces.push(xy_plane());
    let loop_index = push_uv_line_loop(
        &mut brep,
        LoopKind::Outer,
        &[[0.0, 0.0], [u, 0.0], [u, v], [0.0, v]],
    );
    brep.faces.push(Face {
        surface: 0,
        loops: vec![loop_index],
        reversed: false,
    });
    brep
}

/// 圆柱面上参数矩形面 `u ∈ [0, u_max]`、`v ∈ [0, height]`。
fn cylinder_rectangle_brep(radius: f64, u_max: f64, height: f64) -> Brep {
    let mut brep = Brep::new(1e-9);
    brep.flags.topology_complete = false;
    brep.surfaces.push(zone_cylinder(radius));
    let loop_index = push_uv_line_loop(
        &mut brep,
        LoopKind::Outer,
        &[[0.0, 0.0], [u_max, 0.0], [u_max, height], [0.0, height]],
    );
    brep.faces.push(Face {
        surface: 0,
        loops: vec![loop_index],
        reversed: false,
    });
    brep
}

fn circle_on_plane(center: [f64; 3], radius: f64) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::new(center[0], center[1], center[2]),
        radius,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    })
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    let difference = (actual - expected).abs();
    assert!(
        difference <= tolerance,
        "{label}: 实际 {actual}，期望 {expected}，差 {difference} > {tolerance}"
    );
}

/* ───────────────────────── trim ───────────────────────── */

#[test]
fn plane_rectangle_trim_to_l_shape_has_analytic_area() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    assert_close(face_area(&brep, 0, 1e-9).unwrap(), 12.0, 1e-12, "原始矩形");

    // 切掉右上角 2×1.5 的方块：L 形面积 = 12 - 3 = 9。
    let cut = polyline3(vec![[2.0, 3.0, 0.0], [2.0, 1.5, 0.0], [4.0, 1.5, 0.0]]);
    let trimmed = trim_face(
        &brep,
        0,
        &TrimCurve::Curve3d(cut),
        &TrimOptions {
            side: TrimSide::Right,
            ..TrimOptions::default()
        },
    )
    .expect("L 形 trim 应成功");
    trimmed.validate().expect("trim 结果拓扑应合法");
    assert_eq!(trimmed.faces.len(), 1);
    assert_eq!(trimmed.faces[0].loops.len(), 1);
    assert_close(
        face_area(&trimmed, 0, 1e-9).unwrap(),
        9.0,
        1e-12,
        "L 形面积",
    );

    // 左/右两侧面积互补，且总和 = 原面积。
    let other_side = trim_face(
        &brep,
        0,
        &TrimCurve::Curve3d(polyline3(vec![
            [2.0, 3.0, 0.0],
            [2.0, 1.5, 0.0],
            [4.0, 1.5, 0.0],
        ])),
        &TrimOptions {
            side: TrimSide::Left,
            ..TrimOptions::default()
        },
    )
    .unwrap();
    let left_area = face_area(&other_side, 0, 1e-9).unwrap();
    assert_close(left_area, 3.0, 1e-12, "被切掉的角");
    assert_close(left_area + 9.0, 12.0, 1e-12, "两侧面积和");
}

#[test]
fn trim_by_closed_region_keeps_inside_or_outside() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    let circle = circle_on_plane([2.0, 1.5, 0.0], 0.5);
    // Left：保留圆内部（结果面 = 圆区域）。
    let inside = trim_face(
        &brep,
        0,
        &TrimCurve::Curve3d(circle.clone()),
        &TrimOptions {
            side: TrimSide::Left,
            ..TrimOptions::default()
        },
    )
    .expect("闭合曲线保留内部应成功");
    inside.validate().expect("闭合 trim 结果拓扑应合法");
    assert_eq!(inside.faces[0].loops.len(), 1);
    let inside_area = face_area(&inside, 0, 1e-9).unwrap();
    assert!(
        (inside_area - PI * 0.25).abs() < 1e-4,
        "圆区域面积 {inside_area}，期望 {}",
        PI * 0.25
    );

    // Right：保留圆外部（圆变成内环）。
    let outside = trim_face(
        &brep,
        0,
        &TrimCurve::Curve3d(circle),
        &TrimOptions {
            side: TrimSide::Right,
            ..TrimOptions::default()
        },
    )
    .expect("闭合曲线保留外部应成功");
    outside.validate().expect("带内环 trim 拓扑应合法");
    assert_eq!(outside.faces[0].loops.len(), 2);
    let outside_area = face_area(&outside, 0, 1e-9).unwrap();
    assert!(
        (outside_area - (12.0 - PI * 0.25)).abs() < 1e-4,
        "圆外区域面积 {outside_area}"
    );

    // 闭合曲线完全在面外：可读错误。
    let error = trim_face(
        &brep,
        0,
        &TrimCurve::Curve3d(circle_on_plane([-2.0, 1.5, 0.0], 0.5)),
        &TrimOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "trim.closed-outside");
}

#[test]
fn trim_accepts_existing_uv_polyline() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    let uv_cut = vec![[2.0, 0.0], [2.0, 3.0]];
    let trimmed = trim_face(
        &brep,
        0,
        &TrimCurve::Uv(uv_cut),
        &TrimOptions {
            side: TrimSide::Left,
            ..TrimOptions::default()
        },
    )
    .expect("UV 折线 trim 应成功");
    // 左侧是 u ∈ [0, 2] 的矩形。
    assert_close(
        face_area(&trimmed, 0, 1e-9).unwrap(),
        6.0,
        1e-12,
        "UV 切割面积",
    );
}

#[test]
fn cylinder_trim_matches_analytic_area() {
    let radius = 2.0;
    let height = 3.0;
    let brep = cylinder_rectangle_brep(radius, FRAC_PI_2, height);
    assert_close(
        face_area(&brep, 0, 1e-9).unwrap(),
        radius * FRAC_PI_2 * height,
        1e-12,
        "圆柱原始面积",
    );

    // 在 v = 1.5 处用圆柱面上的圆弧横切：UV 里是水平直线，面积精确。
    let cut = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::new(0.0, 0.0, 1.5),
        radius,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: FRAC_PI_2,
    });
    let trimmed = trim_face(
        &brep,
        0,
        &TrimCurve::Curve3d(cut),
        &TrimOptions {
            side: TrimSide::Left,
            ..TrimOptions::default()
        },
    )
    .expect("圆柱面 trim 应成功");
    trimmed.validate().expect("圆柱 trim 拓扑应合法");
    assert_close(
        face_area(&trimmed, 0, 1e-9).unwrap(),
        radius * FRAC_PI_2 * 1.5,
        1e-10,
        "圆柱下半面积",
    );
}

#[test]
fn trim_reports_readable_failures() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    // 完全在面内的短切割线：0 个交点。
    let error = trim_face(
        &brep,
        0,
        &TrimCurve::Curve3d(polyline3(vec![[1.0, 1.0, 0.0], [2.0, 1.0, 0.0]])),
        &TrimOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "trim.no-intersection");

    // 穿过整个面的直线只产生 2 个交点，合法；但一条拐折线穿出再穿入会产生 4 个
    // 交点（多分支），应被拒绝。
    let zigzag = polyline3(vec![
        [0.5, -1.0, 0.0],
        [0.5, 4.0, 0.0],
        [3.0, 4.0, 0.0],
        [3.0, -1.0, 0.0],
    ]);
    let error = trim_face(
        &brep,
        0,
        &TrimCurve::Curve3d(zigzag),
        &TrimOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "trim.multiple-intersections");

    // 不落在曲面上的曲线：投影残差超限。
    let error = trim_face(
        &brep,
        0,
        &TrimCurve::Curve3d(polyline3(vec![[2.0, 3.0, 1.0], [2.0, 0.0, 1.0]])),
        &TrimOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "project.off-surface");
}

/* ───────────────────────── untrim ───────────────────────── */

#[test]
fn untrim_restores_natural_domain_and_area() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    let cut = polyline3(vec![[2.0, 3.0, 0.0], [2.0, 1.5, 0.0], [4.0, 1.5, 0.0]]);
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
    assert_close(face_area(&trimmed, 0, 1e-9).unwrap(), 9.0, 1e-12, "trim 后");

    let report = untrim_face(&trimmed, 0, 1e-9).expect("untrim 应成功");
    report.brep.validate().expect("untrim 结果拓扑应合法");
    assert!(report.restored_from_history, "应走历史环精确恢复");
    assert_eq!(report.natural_domain.u, [0.0, 4.0]);
    assert_eq!(report.natural_domain.v, [0.0, 3.0]);
    assert_close(report.area_before, 9.0, 1e-12, "untrim 前面积");
    assert_close(report.area_after, 12.0, 1e-12, "untrim 后面积");
    assert_close(
        face_area(&report.brep, 0, 1e-9).unwrap(),
        12.0,
        1e-12,
        "untrim 后重算面积",
    );
    // 再 trim 一次仍能工作（untrim 后历史已清空并有自然域）。
    let again = trim_face(
        &report.brep,
        0,
        &TrimCurve::Uv(vec![[2.0, 0.0], [2.0, 3.0]]),
        &TrimOptions {
            side: TrimSide::Left,
            ..TrimOptions::default()
        },
    )
    .unwrap();
    assert_close(face_area(&again, 0, 1e-9).unwrap(), 6.0, 1e-12, "再次 trim");
}

#[test]
fn untrim_without_history_uses_natural_domain_rectangle() {
    // 面没有 trim 历史也没有自然域记录：用曲面自然域/外环包围盒推导。
    let brep = plane_rectangle_brep(4.0, 3.0);
    let report = untrim_face(&brep, 0, 1e-9).expect("无历史也应能推导自然域");
    assert_eq!(report.natural_domain.u, [0.0, 4.0]);
    assert_eq!(report.natural_domain.v, [0.0, 3.0]);
    assert_close(report.area_after, 12.0, 1e-12, "自然域面积");
}

#[test]
fn untrim_after_hole_removes_inner_loop() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    let holed = add_hole(
        &brep,
        0,
        &circle_on_plane([2.0, 1.5, 0.0], 0.5),
        &HoleOptions::default(),
    )
    .expect("加孔应成功");
    let report = untrim_face(&holed, 0, 1e-9).expect("带孔面应能 untrim");
    assert_eq!(report.brep.faces[0].loops.len(), 1, "untrim 应去掉内环");
    assert!(
        !report.restored_from_history,
        "带孔面没有 trim 历史，应走自然矩形域"
    );
    assert_close(report.area_before, 12.0 - PI * 0.25, 1e-12, "孔面积");
    assert_close(report.area_after, 12.0, 1e-12, "untrim 恢复面积");
}

#[test]
fn cylinder_natural_domain_is_full_u_period_and_face_v_range() {
    let brep = cylinder_rectangle_brep(2.0, FRAC_PI_2, 3.0);
    let domain = geom_ops::face_natural_domain(&brep, 0, 1e-9).unwrap();
    assert!((domain.u[0] - 0.0).abs() < 1e-15);
    assert!(
        (domain.u[1] - TAU).abs() < 1e-15,
        "圆柱 u 自然域应为一个整周期"
    );
    assert!((domain.v[0] - 0.0).abs() < 1e-15);
    assert!((domain.v[1] - 3.0).abs() < 1e-15);
}

/* ───────────────────────── split / join / explode ───────────────────────── */

#[test]
fn split_and_join_round_trip_preserves_area_and_topology() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    let split = split_face(
        &brep,
        0,
        &SplitSpec::Isoparametric {
            direction: SplitDirection::U,
            parameter: 1.5,
        },
        &SplitOptions::default(),
    )
    .expect("等参线 split 应成功");
    split.brep.validate().expect("split 结果拓扑应合法");
    assert_eq!(split.brep.faces.len(), 2);
    assert_eq!(split.face_a, 0);
    assert_eq!(split.face_b, 1);
    assert_close(
        face_area(&split.brep, 0, 1e-9).unwrap(),
        1.5 * 3.0,
        1e-12,
        "左半面积",
    );
    assert_close(
        face_area(&split.brep, 1, 1e-9).unwrap(),
        2.5 * 3.0,
        1e-12,
        "右半面积",
    );
    // 两张面共享同一条切割边（方向相反）。
    // 两张面共享同一条切割 edge，且两条 trim 方向相反（环遍历方向相反）。
    let shared: Vec<bool> = split
        .brep
        .trims
        .iter()
        .filter(|trim| trim.edge == Some(split.shared_edge))
        .map(|trim| trim.reversed)
        .collect();
    assert_eq!(shared.len(), 2, "共享切割边应被两张面各引用一次");
    assert!(shared[0] != shared[1], "共享边两条 trim 的使用方向必须相反");

    let joined = join_faces(&split.brep, 0, 1, 1e-9).expect("join 应成功");
    joined.brep.validate().expect("join 结果拓扑应合法");
    assert_eq!(joined.brep.faces.len(), 1);
    assert_close(joined.area_before, 12.0, 1e-12, "join 前面积和");
    assert_close(joined.area_after, 12.0, 1e-12, "join 后面积");
    assert_close(
        face_area(&joined.brep, joined.face, 1e-9).unwrap(),
        12.0,
        1e-12,
        "join 后重算面积",
    );
}

#[test]
fn split_by_projected_curve_works() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    let cut = polyline3(vec![[2.0, -1.0, 0.0], [2.0, 4.0, 0.0]]);
    let split = split_face(&brep, 0, &SplitSpec::Curve3d(cut), &SplitOptions::default())
        .expect("投影曲线 split 应成功");
    split.brep.validate().expect("split 拓扑应合法");
    assert_eq!(split.brep.faces.len(), 2);
    assert_close(
        face_area(&split.brep, split.face_a, 1e-9).unwrap()
            + face_area(&split.brep, split.face_b, 1e-9).unwrap(),
        12.0,
        1e-12,
        "两张面面积和",
    );
}

#[test]
fn split_and_join_round_trip_with_cornered_cut_shares_two_segments() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    let split = split_face(
        &brep,
        0,
        &SplitSpec::Uv(vec![[2.0, 3.0], [2.0, 1.5], [4.0, 1.5]]),
        &SplitOptions::default(),
    )
    .expect("带拐点的 UV 切割应成功");
    split.brep.validate().expect("split 拓扑应合法");
    assert_eq!(split.brep.faces.len(), 2);
    let shared_trims: Vec<&geom_core::Trim> = split
        .brep
        .trims
        .iter()
        .filter(|trim| trim.edge == Some(split.shared_edge))
        .collect();
    assert_eq!(shared_trims.len(), 2);
    assert!(shared_trims[0].reversed != shared_trims[1].reversed);

    let joined = join_faces(&split.brep, split.face_a, split.face_b, 1e-9)
        .expect("带 2 段共享边的 join 应成功");
    joined.brep.validate().expect("join 拓扑应合法");
    assert_eq!(joined.brep.faces.len(), 1);
    assert_close(joined.area_after, 12.0, 1e-12, "合并面积");
}

#[test]
fn split_rejects_parameter_outside_domain() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    let error = split_face(
        &brep,
        0,
        &SplitSpec::Isoparametric {
            direction: SplitDirection::U,
            parameter: 0.0,
        },
        &SplitOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "split.parameter-range");
}

#[test]
fn join_rejects_non_adjacent_faces() {
    let mut brep = plane_rectangle_brep(4.0, 3.0);
    // 追加第二张与第一张不相邻的平面面。
    brep.surfaces.push(xy_plane());
    let loop_index = push_uv_line_loop(
        &mut brep,
        LoopKind::Outer,
        &[[10.0, 0.0], [12.0, 0.0], [12.0, 2.0], [10.0, 2.0]],
    );
    brep.faces.push(Face {
        surface: 1,
        loops: vec![loop_index],
        reversed: false,
    });
    let error = join_faces(&brep, 0, 1, 1e-9).unwrap_err();
    assert!(
        matches!(error.code, "join.surface-mismatch" | "join.no-shared-edge"),
        "实际错误码 {}",
        error.code
    );
}

#[test]
fn explode_returns_one_self_contained_brep_per_face() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    let split = split_face(
        &brep,
        0,
        &SplitSpec::Isoparametric {
            direction: SplitDirection::V,
            parameter: 1.2,
        },
        &SplitOptions::default(),
    )
    .unwrap();
    let exploded = explode(&split.brep).expect("explode 应成功");
    assert_eq!(exploded.len(), 2);
    let mut total = 0.0;
    for face_brep in &exploded {
        face_brep.validate().expect("单面 Brep 应合法");
        assert_eq!(face_brep.faces.len(), 1);
        assert_eq!(face_brep.faces[0].loops.len(), 1);
        assert_eq!(face_brep.shells.len(), 1);
        assert_eq!(face_brep.shells[0].faces, vec![0]);
        total += face_area(face_brep, 0, 1e-9).unwrap();
    }
    assert_close(total, 12.0, 1e-12, "explode 面积和");
}

/* ───────────────────────── hole ───────────────────────── */

#[test]
fn circular_hole_area_is_analytic() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    let radius = 0.5;
    let holed = add_hole(
        &brep,
        0,
        &circle_on_plane([2.0, 1.5, 0.0], radius),
        &HoleOptions::default(),
    )
    .expect("圆孔应成功");
    holed.validate().expect("带孔 face 拓扑应合法");
    assert_eq!(holed.faces[0].loops.len(), 2);
    let loops = geom_ops::face_uv_loops(&holed, 0, 1e-9).unwrap();
    assert_eq!(loops.len(), 2);
    assert_eq!(
        loops
            .iter()
            .filter(|loop_| loop_.kind == LoopKind::Outer)
            .count(),
        1
    );
    assert_eq!(
        loops
            .iter()
            .filter(|loop_| loop_.kind == LoopKind::Inner)
            .count(),
        1
    );
    // 内环必须是顺时针（有符号面积为负）。
    let inner = loops
        .iter()
        .find(|loop_| loop_.kind == LoopKind::Inner)
        .unwrap();
    assert!(
        geom_ops::uv::signed_area(&inner.points) < 0.0,
        "内环 UV 走向应为顺时针"
    );
    assert_close(
        face_area(&holed, 0, 1e-9).unwrap(),
        12.0 - PI * radius * radius,
        1e-12,
        "带孔面积",
    );
}

#[test]
fn l_shape_with_circular_hole_area_is_analytic() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    let cut = polyline3(vec![[2.0, 3.0, 0.0], [2.0, 1.5, 0.0], [4.0, 1.5, 0.0]]);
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
    let radius = 0.4;
    let holed = add_circle_hole(
        &trimmed,
        0,
        Point3::new(1.0, 1.0, 0.0),
        Vec3::Z,
        radius,
        &HoleOptions::default(),
    )
    .expect("L 形面内圆孔应成功");
    holed.validate().expect("L 形带孔拓扑应合法");
    assert_eq!(holed.faces[0].loops.len(), 2);
    assert_close(
        face_area(&holed, 0, 1e-9).unwrap(),
        9.0 - PI * radius * radius,
        1e-12,
        "L 形带孔面积",
    );
    // untrim 恢复裁剪前的 4×3 矩形（并丢掉孔）。
    let report = untrim_face(&holed, 0, 1e-9).expect("带孔 L 形应能 untrim");
    assert_eq!(report.brep.faces[0].loops.len(), 1);
    assert_close(report.area_after, 12.0, 1e-12, "回到原始矩形");
}

#[test]
fn hole_rejects_outside_tangent_and_intersecting_curves() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    // 越界：圆心在面外。
    let error = add_hole(
        &brep,
        0,
        &circle_on_plane([-1.0, 1.5, 0.0], 0.5),
        &HoleOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "hole.outside-outer");

    // 相交：圆跨过左边。
    let error = add_hole(
        &brep,
        0,
        &circle_on_plane([0.0, 1.5, 0.0], 0.5),
        &HoleOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "hole.intersects-outer");

    // 相切：圆心距左边界 0.5、半径 0.5。
    let error = add_hole(
        &brep,
        0,
        &circle_on_plane([0.5, 1.5, 0.0], 0.5),
        &HoleOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "hole.tangent-outer");
}

#[test]
fn hole_rejects_open_curve() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    let error = add_hole(
        &brep,
        0,
        &Curve::Line(LineCurve {
            reversed: false,
            start: Point3::new(1.0, 1.0, 0.0),
            end: Point3::new(2.0, 1.0, 0.0),
        }),
        &HoleOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "hole.not-closed");
}

/* ───────────────────────── 性能 ───────────────────────── */

#[test]
fn single_trim_is_fast() {
    let brep = plane_rectangle_brep(4.0, 3.0);
    let cut = polyline3(vec![[2.0, 3.0, 0.0], [2.0, 1.5, 0.0], [4.0, 1.5, 0.0]]);
    // 预热一次（分配器/曲面求值缓存）。
    let warm = trim_face(
        &brep,
        0,
        &TrimCurve::Curve3d(cut.clone()),
        &TrimOptions {
            side: TrimSide::Right,
            ..TrimOptions::default()
        },
    )
    .unwrap();
    assert_eq!(warm.faces.len(), 1);
    let start = std::time::Instant::now();
    let iterations = 20;
    for _ in 0..iterations {
        let trimmed = trim_face(
            &brep,
            0,
            &TrimCurve::Curve3d(cut.clone()),
            &TrimOptions {
                side: TrimSide::Right,
                ..TrimOptions::default()
            },
        )
        .unwrap();
        assert_eq!(trimmed.faces.len(), 1);
        assert!(face_area(&trimmed, 0, 1e-9).unwrap() > 0.0);
    }
    let per_trim = start.elapsed().as_secs_f64() / iterations as f64;
    if !cfg!(debug_assertions) {
        assert!(
            per_trim < 10e-3,
            "单次 trim 平均 {:.3} ms，超过 10ms",
            per_trim * 1e3
        );
    }
}
