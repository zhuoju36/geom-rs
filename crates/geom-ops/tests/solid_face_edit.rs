//! K4 F2：**闭合实体**上的面编辑（trim/untrim/split/join/hole/explode）拓扑契约。
//!
//! 契约（与 `docs/k4-solid-face-edit.md` 一致）：
//! - 每个编辑结果都必须通过 `Brep::validate()`；
//! - `flags.closed` 必须等于「所有 shell 都 closed」（`shells` 为空时为 false）；
//! - `flags.solid` 必须与 `flags.closed` 一致；
//! - 面编辑不重铺相邻面，所以 trim/开孔/split 会在结果里留下裸边：结果显式
//!   开放（flags/shells 都是 false），绝不伪造闭合；
//! - 只有 untrim 精确恢复原环时，闭合壳才会重新闭合（flags/shells 都回到 true）。
//!
//! 测试数据用 `extrude_solid`/`revolve_solid` 构造的真实闭合实体（3 张面、
//! 1 个 closed shell），不是单面 Brep。

use std::f64::consts::{PI, TAU};

use geom_core::brep::{Brep, LoopKind};
use geom_core::curve::{Curve, PolylineCurve};
use geom_core::surface::Surface;
use geom_core::{Point3, Vec3};

use geom_ops::{
    add_circle_hole, add_hole, explode, extrude_solid, face_area, face_natural_domain, join_faces,
    naked_edges, revolve_solid, solid_area, split_face, trim_face, untrim_face, HoleOptions,
    SplitDirection, SplitOptions, SplitSpec, TrimCurve, TrimOptions, TrimSide,
};

/* ───────────────────────── 构造器 ───────────────────────── */

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn closed_polyline(points: Vec<Point3>) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points,
        closed: true,
    })
}

/// 2×3×4 长方体：`extrude_solid` 输出 3 张面（侧面 0、底盖 1、顶盖 2），
/// 一个 closed shell。
fn box_solid() -> Brep {
    let profile = closed_polyline(vec![
        point(0.0, 0.0, 0.0),
        point(2.0, 0.0, 0.0),
        point(2.0, 3.0, 0.0),
        point(0.0, 3.0, 0.0),
    ]);
    let brep = extrude_solid(&profile, Vec3::new(0.0, 0.0, 4.0)).expect("拉伸长方体");
    assert_closed_solid(&brep);
    brep
}

/// 半圆柱实体（r=1、高 2）：3 张面（侧面 0、端盖 1/2），一个 closed shell。
///
/// 整周旋转得到的是单张闭合面（没有平面端盖），不适合“实体面编辑”测试。
fn cylinder_solid() -> Brep {
    let profile = closed_polyline(vec![
        point(0.0, 0.0, 0.0),
        point(1.0, 0.0, 0.0),
        point(1.0, 0.0, 2.0),
        point(0.0, 0.0, 2.0),
    ]);
    let brep = revolve_solid(&profile, Point3::ORIGIN, Vec3::Z, PI).expect("旋转半圆柱实体");
    assert_closed_solid(&brep);
    assert_eq!(brep.faces.len(), 3, "半圆柱 = 侧面 + 2 个平面端盖");
    brep
}

/// 平面面外环的 UV 质心对应的 3D 点（用于在平面端盖上放孔；质心必在面内）。
fn face_center_point(brep: &Brep, face: usize) -> Point3 {
    let outer = geom_ops::face_outer_uv_loop(brep, face, 1e-9)
        .expect("外环")
        .points;
    let count = outer.len() as f64;
    let u: f64 = outer.iter().map(|point| point[0]).sum::<f64>() / count;
    let v: f64 = outer.iter().map(|point| point[1]).sum::<f64>() / count;
    match &brep.surfaces[brep.faces[face].surface] {
        Surface::Plane(plane) => plane.point_at(u, v),
        other => panic!("面 {face} 不是平面面：{other:?}"),
    }
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    let difference = (actual - expected).abs();
    assert!(
        difference <= tolerance,
        "{label}: 实际 {actual}，期望 {expected}，差 {difference} > {tolerance}"
    );
}

fn assert_closed_solid(brep: &Brep) {
    brep.validate().expect("Brep::validate 必须通过");
    assert!(!brep.shells.is_empty(), "实体必须有 shell");
    assert!(
        brep.shells.iter().all(|shell| shell.closed),
        "实体 shell 必须闭合"
    );
    assert!(brep.flags.closed && brep.flags.solid, "实体 flags 必须闭合");
    assert!(naked_edges(brep).is_empty(), "实体不应有裸边");
}

/// K4 拓扑契约：validate + flags/shells 一致 + 每个面恰好属于一个 shell。
fn assert_topology_contract(brep: &Brep, label: &str) {
    brep.validate()
        .unwrap_or_else(|errors| panic!("{label}: Brep::validate 失败：{errors}"));

    if brep.shells.is_empty() {
        assert!(
            !brep.flags.closed && !brep.flags.solid,
            "{label}: 没有 shell 时 flags.closed/solid 必须为 false"
        );
        return;
    }

    let all_closed = brep.shells.iter().all(|shell| shell.closed);
    assert_eq!(
        brep.flags.closed, all_closed,
        "{label}: flags.closed 与 shells[].closed 不一致"
    );
    assert_eq!(
        brep.flags.solid, brep.flags.closed,
        "{label}: flags.solid 必须与 flags.closed 一致"
    );

    let mut owner = vec![0usize; brep.faces.len()];
    for (shell_index, shell) in brep.shells.iter().enumerate() {
        assert!(
            !shell.faces.is_empty(),
            "{label}: shells[{shell_index}] 为空壳"
        );
        for face in &shell.faces {
            owner[*face] += 1;
        }
    }
    assert!(
        owner.iter().all(|count| *count == 1),
        "{label}: 每个面必须恰好属于一个 shell，实际归属 {owner:?}"
    );
}

fn plane_normal(brep: &Brep, face: usize) -> Vec3 {
    match &brep.surfaces[brep.faces[face].surface] {
        Surface::Plane(plane) => plane.normal,
        other => panic!("面 {face} 不是平面面：{other:?}"),
    }
}

/// 在面的第一个角做一次切角 trim（UV 折线端点取相邻两条外环边的中点）。
///
/// 平面端盖的平面基 `x_axis` 由拟合给出，外环在 UV 里通常是一个斜的矩形；
/// 因此切点必须从外环点算，不能拿自然域包围盒的角点。
fn corner_trim(brep: &Brep, face: usize, side: TrimSide) -> Brep {
    let outer = geom_ops::face_outer_uv_loop(brep, face, 1e-9)
        .expect("外环")
        .points;
    let n = outer.len();
    let midpoint = |a: [f64; 2], b: [f64; 2]| [(a[0] + b[0]) * 0.5, (a[1] + b[1]) * 0.5];
    let first = outer[0];
    let next = midpoint(first, outer[1]);
    let previous = midpoint(outer[n - 1], first);
    trim_face(
        brep,
        face,
        &TrimCurve::Uv(vec![next, previous]),
        &TrimOptions {
            side,
            ..TrimOptions::default()
        },
    )
    .expect("切角 trim 应成功")
}

/* ───────────────────────── 基线 ───────────────────────── */

#[test]
fn extruded_box_baseline_is_closed_and_watertight() {
    let brep = box_solid();
    assert_topology_contract(&brep, "box baseline");
    assert_eq!(brep.faces.len(), 3);
    assert_eq!(brep.shells.len(), 1);
    assert_eq!(brep.shells[0].faces.len(), 3);
    // 体积 2×3×4 = 24，面积 52。
    assert_close(
        geom_ops::solid_volume(&brep, 1e-9).expect("体积"),
        24.0,
        1e-9,
        "盒子体积",
    );
    assert_close(
        solid_area(&brep, 1e-9).expect("面积"),
        52.0,
        1e-9,
        "盒子面积",
    );
}

/* ───────────────────────── 闭合实体：trim ───────────────────────── */

#[test]
fn trim_cap_of_closed_box_returns_consistent_open_brep() {
    let brep = box_solid();
    let cap = 2; // 顶盖 z = 4，面积 6。
    let trimmed = corner_trim(&brep, cap, TrimSide::Left);
    assert_topology_contract(&trimmed, "trim cap");

    // 面编辑不重铺相邻面：新边界是裸边，结果是开放的，但 flags/shells 一致。
    assert!(!trimmed.flags.closed, "trim 后必然开放");
    assert!(!trimmed.flags.solid);
    assert!(trimmed.shells.iter().all(|shell| !shell.closed));
    assert!(!naked_edges(&trimmed).is_empty(), "开放结果应有裸边");
    assert_eq!(trimmed.faces.len(), 3, "trim 只替换目标面，不增加面");
    assert_eq!(trimmed.shells[0].faces, vec![0, 1, 2], "shell 面列表同步");
    assert_eq!(trimmed.faces[cap].loops.len(), 1);

    // 面积 = 原盖面积 − 切掉的角（矩形 2×3 的 1/8 = 0.75）。
    let cap_area = face_area(&trimmed, cap, 1e-9).expect("盖面积");
    assert_close(cap_area, 6.0 - 0.75, 1e-9, "切角后盖面积");
    let total = solid_area(&trimmed, 1e-9).expect("总面积");
    assert_close(total, 52.0 - 0.75, 1e-9, "切角后总面积");
    // 保留非小三角（0.75）那侧；两侧互补。
    let other = corner_trim(&brep, cap, TrimSide::Right);
    assert_close(
        face_area(&other, cap, 1e-9).expect("另一侧面积"),
        0.75,
        1e-9,
        "被切掉的角",
    );
}

#[test]
fn trim_side_face_of_closed_box_is_open_and_consistent() {
    let brep = box_solid();
    let side = 0; // 侧面 4×10 = 40。
    let domain = face_natural_domain(&brep, side, 1e-9).expect("侧面自然域");
    let u_mid = domain.u[0] + (domain.u[1] - domain.u[0]) * 0.5;
    let trimmed = trim_face(
        &brep,
        side,
        &TrimCurve::Uv(vec![[u_mid, domain.v[0]], [u_mid, domain.v[1]]]),
        &TrimOptions {
            side: TrimSide::Left,
            ..TrimOptions::default()
        },
    )
    .expect("侧面等参 trim 应成功");
    assert_topology_contract(&trimmed, "trim side");
    assert_eq!(trimmed.faces.len(), 3);
    assert!(trimmed.shells.iter().all(|shell| !shell.closed));
    // 保留下来的半张侧面，面积 20。
    assert_close(
        face_area(&trimmed, side, 1e-9).expect("侧面面积"),
        20.0,
        1e-9,
        "半张侧面",
    );
}

#[test]
fn trim_cap_by_closed_region_returns_disk_and_open_flags() {
    let brep = box_solid();
    let cap = 2;
    let normal = plane_normal(&brep, cap);
    let hole = Curve::Arc(geom_core::curve::ArcCurve {
        reversed: false,
        center: point(1.0, 1.5, 4.0),
        radius: 0.5,
        normal,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    });
    let trimmed = trim_face(
        &brep,
        cap,
        &TrimCurve::Curve3d(hole),
        &TrimOptions {
            side: TrimSide::Left,
            ..TrimOptions::default()
        },
    )
    .expect("闭合区域 trim 应成功");
    assert_topology_contract(&trimmed, "trim closed region");
    assert!(!trimmed.flags.closed);
    assert_eq!(
        trimmed.faces[cap].loops.len(),
        1,
        "保留圆内部：只留一个外环"
    );
    let area = face_area(&trimmed, cap, 1e-9).expect("圆盘面积");
    assert_close(area, PI * 0.25, 1e-4, "圆盘面积");
}

/* ───────────────────────── 闭合实体：untrim ───────────────────────── */

#[test]
fn trim_then_untrim_restores_closed_shell_and_flags() {
    let brep = box_solid();
    let cap = 2;
    let trimmed = corner_trim(&brep, cap, TrimSide::Left);
    let report = untrim_face(&trimmed, cap, 1e-9).expect("untrim 应成功");
    let restored = &report.brep;
    assert_topology_contract(restored, "untrim restore");

    assert!(report.restored_from_history, "应走历史环精确恢复");
    assert_close(report.area_after, 6.0, 1e-9, "恢复后盖面积");
    // 恢复闭合后体积也回到 2×3×4 = 24。
    assert_close(
        geom_ops::solid_volume(restored, 1e-9).expect("恢复后体积"),
        24.0,
        1e-9,
        "恢复后体积",
    );
    // 历史原环复用了与相邻面共享的边：壳重新闭合，flags 同步为 true。
    assert!(restored.flags.closed, "untrim 恢复原环后应闭合");
    assert!(restored.flags.solid);
    assert!(restored.shells.iter().all(|shell| shell.closed));
    assert!(
        naked_edges(restored).is_empty(),
        "恢复闭合后不应有裸边，实际 {:?}",
        naked_edges(restored)
    );
    assert_eq!(restored.shells[0].faces, vec![0, 1, 2]);
}

#[test]
fn untrim_after_trim_and_hole_restores_closed_shell() {
    let brep = box_solid();
    let cap = 1; // 底盖 z = 0；平面基方向与顶盖相反，Left/Right 语义互换。
    let trimmed = corner_trim(&brep, cap, TrimSide::Right);
    assert!(
        face_area(&trimmed, cap, 1e-9).expect("切角后面积") > 1.0,
        "底盖切角应保留大块"
    );
    let normal = plane_normal(&trimmed, cap);
    let center = face_center_point(&trimmed, cap);
    let holed = add_circle_hole(&trimmed, cap, center, normal, 0.3, &HoleOptions::default())
        .expect("trim 后加孔应成功");
    let report = untrim_face(&holed, cap, 1e-9).expect("带孔面应能 untrim");
    let restored = &report.brep;
    assert_topology_contract(restored, "untrim hole");
    // trim 历史记住了原外环；untrim 精确恢复它（同时丢掉孔）。
    assert!(report.restored_from_history);
    assert_close(report.area_after, 6.0, 1e-9, "untrim 后面积");
    assert!(restored.flags.closed, "恢复原环后壳应重新闭合");
    assert!(restored.flags.solid);
    assert!(restored.shells.iter().all(|shell| shell.closed));
    assert!(
        naked_edges(restored).is_empty(),
        "恢复闭合后不应有裸边，实际 {:?}",
        naked_edges(restored)
    );
    assert_eq!(restored.faces[cap].loops.len(), 1, "孔环被去掉");
}

/* ───────────────────────── 闭合实体：hole ───────────────────────── */

#[test]
fn add_circle_hole_on_closed_box_cap_keeps_flags_consistent() {
    let brep = box_solid();
    let cap = 2;
    let normal = plane_normal(&brep, cap);
    let radius = 0.5;
    let holed = add_circle_hole(
        &brep,
        cap,
        point(1.0, 1.5, 4.0),
        normal,
        radius,
        &HoleOptions::default(),
    )
    .expect("盒盖开圆孔应成功");
    assert_topology_contract(&holed, "hole cap");

    assert_eq!(holed.faces.len(), 3);
    assert_eq!(holed.faces[cap].loops.len(), 2, "外环 + 一个孔内环");
    assert_close(
        face_area(&holed, cap, 1e-9).expect("带孔盖面积"),
        6.0 - PI * radius * radius,
        1e-12,
        "带孔盖面积",
    );
    // 孔边界只被一张面使用：结果开放，壳/标志同步 false。
    assert!(!holed.flags.closed);
    assert!(!holed.flags.solid);
    assert!(holed.shells.iter().all(|shell| !shell.closed));
    assert!(!naked_edges(&holed).is_empty());
    let inner_loops = holed.faces[cap]
        .loops
        .iter()
        .filter(|loop_index| holed.loops[**loop_index].kind == LoopKind::Inner)
        .count();
    assert_eq!(inner_loops, 1);
}

#[test]
fn add_hole_on_closed_cylinder_cap_is_open_and_consistent() {
    let brep = cylinder_solid();
    let area_before = solid_area(&brep, 1e-9).expect("圆柱面积");
    let cap = 2; // 顶盖。
    let normal = plane_normal(&brep, cap);
    let radius = 0.25;
    let center = face_center_point(&brep, cap);
    let holed = add_circle_hole(&brep, cap, center, normal, radius, &HoleOptions::default())
        .expect("圆柱端盖开孔应成功");
    assert_topology_contract(&holed, "hole cylinder cap");
    assert!(!holed.flags.closed);
    assert!(holed.shells.iter().all(|shell| !shell.closed));
    let area_after = solid_area(&holed, 1e-9).expect("开孔后面积");
    assert_close(
        area_after,
        area_before - PI * radius * radius,
        1e-9,
        "开孔面积",
    );
}

/* ───────────────────────── 闭合实体：split / join ───────────────────────── */

#[test]
fn split_cap_of_closed_box_updates_shell_membership() {
    let brep = box_solid();
    let cap = 2;
    let domain = face_natural_domain(&brep, cap, 1e-9).expect("自然域");
    let parameter = domain.u[0] + (domain.u[1] - domain.u[0]) * 0.5;
    let split = split_face(
        &brep,
        cap,
        &SplitSpec::Isoparametric {
            direction: SplitDirection::U,
            parameter,
        },
        &SplitOptions::default(),
    )
    .expect("盒盖等参 split 应成功");
    let result = &split.brep;
    assert_topology_contract(result, "split cap");

    assert_eq!(result.faces.len(), 4, "原面被拆成两张");
    assert_eq!(result.shells.len(), 1);
    assert_eq!(
        result.shells[0].faces,
        vec![0, 1, 2, 3],
        "新面必须并入原 shell，不能有未归属面"
    );
    assert!(!result.flags.closed);
    assert!(result.shells.iter().all(|shell| !shell.closed));

    let area_a = face_area(result, split.face_a, 1e-9).expect("A 面积");
    let area_b = face_area(result, split.face_b, 1e-9).expect("B 面积");
    assert_close(area_a + area_b, 6.0, 1e-9, "两块面积和");
    // 切割边被两张面各用一次。
    let uses = result
        .trims
        .iter()
        .filter(|trim| trim.edge == Some(split.shared_edge))
        .count();
    assert_eq!(uses, 2);
}

#[test]
fn split_then_join_cap_round_trip_keeps_area_and_consistent_flags() {
    let brep = box_solid();
    let cap = 2;
    let domain = face_natural_domain(&brep, cap, 1e-9).expect("自然域");
    let parameter = domain.v[0] + (domain.v[1] - domain.v[0]) * 0.4;
    let split = split_face(
        &brep,
        cap,
        &SplitSpec::Isoparametric {
            direction: SplitDirection::V,
            parameter,
        },
        &SplitOptions::default(),
    )
    .expect("split 应成功");
    let joined = join_faces(&split.brep, split.face_a, split.face_b, 1e-9).expect("join 应成功");
    let result = &joined.brep;
    assert_topology_contract(result, "split join");

    assert_eq!(result.faces.len(), 3, "join 后回到 3 张面");
    assert_eq!(result.shells.len(), 1);
    assert_eq!(result.shells[0].faces, vec![0, 1, 2]);
    assert_close(joined.area_before, 6.0, 1e-9, "join 前面积和");
    assert_close(joined.area_after, 6.0, 1e-9, "join 后面积");
    // join 重建了边界边，未与相邻面重缝合：仍是开放结果，但标志一致。
    assert!(!result.flags.closed);
    assert!(result.shells.iter().all(|shell| !shell.closed));
}

/* ───────────────────────── 闭合实体：explode ───────────────────────── */

#[test]
fn explode_closed_box_yields_open_single_face_breps() {
    let brep = box_solid();
    let parts = explode(&brep).expect("explode 应成功");
    assert_eq!(parts.len(), 3);
    let mut total = 0.0;
    for (index, part) in parts.iter().enumerate() {
        assert_topology_contract(part, &format!("explode part {index}"));
        assert_eq!(part.faces.len(), 1);
        assert_eq!(part.shells.len(), 1);
        assert_eq!(part.shells[0].faces, vec![0]);
        // 单面 Brep 应显式开放，不能继承实体的 closed/solid。
        assert!(!part.shells[0].closed, "explode 单面壳必须 open");
        assert!(!part.flags.closed && !part.flags.solid);
        assert!(!naked_edges(part).is_empty());
        total += face_area(part, 0, 1e-9).expect("单面面积");
    }
    assert_close(total, 52.0, 1e-9, "explode 面积和");
}

/* ───────────────────────── 单面 Brep 不回归 ───────────────────────── */

#[test]
fn single_face_trim_still_has_no_shells_and_open_flags() {
    // 与 tests/face_edit.rs 同口径的最小单面 Brep（topology_complete=false）。
    let mut brep = Brep::new(1e-9);
    brep.flags.topology_complete = false;
    brep.surfaces
        .push(Surface::Plane(geom_core::surface::PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        }));
    let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let mut trims = Vec::new();
    for index in 0..corners.len() {
        let start = corners[index];
        let end = corners[(index + 1) % corners.len()];
        let curve = brep.curves.len();
        brep.curves.push(Curve::Line(geom_core::curve::LineCurve {
            reversed: false,
            start: Point3::new(start[0], start[1], 0.0),
            end: Point3::new(end[0], end[1], 0.0),
        }));
        let trim = brep.trims.len();
        brep.trims.push(geom_core::brep::Trim {
            curve_2d: Some(curve),
            curve_3d: None,
            edge: None,
            reversed: false,
            tolerance: 1e-9,
            start: None,
            end: None,
        });
        trims.push(trim);
    }
    let loop_index = brep.loops.len();
    brep.loops.push(geom_core::brep::Loop {
        kind: LoopKind::Outer,
        trims,
    });
    brep.faces.push(geom_core::brep::Face {
        surface: 0,
        loops: vec![loop_index],
        reversed: false,
    });

    let trimmed = trim_face(
        &brep,
        0,
        &TrimCurve::Uv(vec![[0.0, 0.5], [1.0, 0.5]]),
        &TrimOptions {
            side: TrimSide::Left,
            ..TrimOptions::default()
        },
    )
    .expect("单面 trim 应成功");
    assert_topology_contract(&trimmed, "single face trim");
    assert!(trimmed.shells.is_empty(), "单面 Brep 不凭空造壳");
    assert_eq!(trimmed.faces.len(), 1);
    assert_close(
        face_area(&trimmed, 0, 1e-9).expect("面积"),
        0.5,
        1e-12,
        "单面 trim 面积",
    );
}

#[test]
fn single_face_cylinder_trim_matches_analytic_area_and_stays_open() {
    // 圆柱单面 Brep 对照（与 tests/face_edit.rs 同口径）：没有 shell，
    // trim 后仍应显式开放，面积对解析值 R·Δu·Δv。
    let radius = 2.0;
    let u_max = std::f64::consts::FRAC_PI_2;
    let height = 3.0;
    let mut brep = Brep::new(1e-9);
    brep.flags.topology_complete = false;
    brep.surfaces
        .push(Surface::Cylinder(geom_core::surface::CylinderSurface {
            origin: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::X,
            radius,
        }));
    let corners = [[0.0, 0.0], [u_max, 0.0], [u_max, height], [0.0, height]];
    let mut trims = Vec::new();
    for index in 0..corners.len() {
        let start = corners[index];
        let end = corners[(index + 1) % corners.len()];
        let curve = brep.curves.len();
        brep.curves.push(Curve::Line(geom_core::curve::LineCurve {
            reversed: false,
            start: Point3::new(start[0], start[1], 0.0),
            end: Point3::new(end[0], end[1], 0.0),
        }));
        let trim = brep.trims.len();
        brep.trims.push(geom_core::brep::Trim {
            curve_2d: Some(curve),
            curve_3d: None,
            edge: None,
            reversed: false,
            tolerance: 1e-9,
            start: None,
            end: None,
        });
        trims.push(trim);
    }
    let loop_index = brep.loops.len();
    brep.loops.push(geom_core::brep::Loop {
        kind: LoopKind::Outer,
        trims,
    });
    brep.faces.push(geom_core::brep::Face {
        surface: 0,
        loops: vec![loop_index],
        reversed: false,
    });

    let trimmed = trim_face(
        &brep,
        0,
        &TrimCurve::Uv(vec![[0.0, height * 0.5], [u_max, height * 0.5]]),
        &TrimOptions {
            side: TrimSide::Left,
            ..TrimOptions::default()
        },
    )
    .expect("圆柱单面 trim 应成功");
    assert_topology_contract(&trimmed, "single face cylinder trim");
    assert!(trimmed.shells.is_empty(), "单面 Brep 不凭空造壳");
    assert_close(
        face_area(&trimmed, 0, 1e-9).expect("面积"),
        radius * u_max * height * 0.5,
        1e-10,
        "半个圆柱面面积",
    );
}

/* ───────────────────────── 错误输入与不变量 ───────────────────────── */

#[test]
fn face_edit_errors_on_closed_box_do_not_return_broken_topology() {
    let brep = box_solid();
    let cap = 2;
    let normal = plane_normal(&brep, cap);
    // 完全在面内的短线：无交点。
    let error = trim_face(
        &brep,
        cap,
        &TrimCurve::Uv(vec![[0.5, 0.5], [0.5, 0.6]]),
        &TrimOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "trim.no-intersection");

    // 孔在面外。
    let error = add_circle_hole(
        &brep,
        cap,
        point(100.0, 100.0, 4.0),
        normal,
        0.2,
        &HoleOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "hole.outside-outer");

    // split 参数越界。
    let domain = face_natural_domain(&brep, cap, 1e-9).expect("自然域");
    let error = split_face(
        &brep,
        cap,
        &SplitSpec::Isoparametric {
            direction: SplitDirection::U,
            parameter: domain.u[0],
        },
        &SplitOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "split.parameter-range");

    // 面索引越界。
    let error = trim_face(
        &brep,
        99,
        &TrimCurve::Uv(vec![[0.0, 0.5], [1.0, 0.5]]),
        &TrimOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "face.index");

    // 输入不可变：错误路径不能污染原 Brep。
    assert!(brep.flags.closed && brep.flags.solid);
    assert!(brep.shells.iter().all(|shell| shell.closed));
}

#[test]
fn all_edits_keep_flags_in_sync_with_shells() {
    let brep = box_solid();
    let cap = 2;

    // trim → 开放但一致。
    let trimmed = corner_trim(&brep, cap, TrimSide::Left);
    assert_topology_contract(&trimmed, "chain trim");

    // 在 trim 结果上开孔 → 依旧一致。
    let normal = plane_normal(&trimmed, cap);
    let center = face_center_point(&trimmed, cap);
    let holed = add_circle_hole(&trimmed, cap, center, normal, 0.2, &HoleOptions::default())
        .expect("trim 后开孔应成功");
    assert_topology_contract(&holed, "chain hole");

    // 用 open-add 的 hole API（非圆弧）再走一遍，避免只覆盖便捷函数。
    let second_center = face_center_point(&holed, cap);
    let hole_curve = Curve::Arc(geom_core::curve::ArcCurve {
        reversed: false,
        center: second_center,
        radius: 0.1,
        normal,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    });
    let holed_again =
        add_hole(&holed, cap, &hole_curve, &HoleOptions::default()).expect("第二个孔应成功");
    assert_topology_contract(&holed_again, "chain second hole");
    assert_eq!(holed_again.faces[cap].loops.len(), 3);

    // untrim 后回到自然域（丢掉两个孔）→ 一致。
    let report = untrim_face(&holed_again, cap, 1e-9).expect("untrim 应成功");
    assert_topology_contract(&report.brep, "chain untrim");
}
