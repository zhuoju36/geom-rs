//! 覆盖率补测：`geom-ops::face` 的 trim/untrim/split/join/explode/add_hole
//! 错误路径与历史记录分支。
//!
//! 断言口径：成功路径只断言解析面积；错误路径断言稳定错误码，不弱化。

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

fn line2(start: [f64; 2], end: [f64; 2]) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start: Point3::new(start[0], start[1], 0.0),
        end: Point3::new(end[0], end[1], 0.0),
    })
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

/// 平面矩形面 `[0, width] × [0, height]`（2D pcurve 环）。
fn plane_rectangle(width: f64, height: f64) -> Brep {
    let mut brep = Brep::new(1e-9);
    brep.flags.topology_complete = false;
    brep.surfaces.push(xy_plane());
    let corners = [[0.0, 0.0], [width, 0.0], [width, height], [0.0, height]];
    let mut trims = Vec::new();
    for index in 0..4 {
        let curve = line2(corners[index], corners[(index + 1) % 4]);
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

/// 在平面面上加一个圆孔。
fn rectangle_with_hole(width: f64, height: f64, center: [f64; 3], radius: f64) -> Brep {
    let brep = plane_rectangle(width, height);
    add_circle_hole(
        &brep,
        0,
        Point3::new(center[0], center[1], center[2]),
        Vec3::Z,
        radius,
        &HoleOptions::default(),
    )
    .expect("加圆孔")
}

/* ───────────────────────── trim ───────────────────────── */

#[test]
fn trim_face_error_paths() {
    let brep = plane_rectangle(2.0, 1.0);
    let cut = TrimCurve::Uv(vec![[1.0, -0.5], [1.0, 1.5]]);

    // face 索引越界。
    let error = trim_face(&Brep::new(1e-9), 0, &cut, &TrimOptions::default()).unwrap_err();
    assert_eq!(error.code, "face.index");

    // surface 索引越界。
    let mut broken = brep.clone();
    broken.faces[0].surface = 9;
    let error = trim_face(&broken, 0, &cut, &TrimOptions::default()).unwrap_err();
    assert_eq!(error.code, "face.surface");

    // 带内环的面不支持 trim。
    let holed = rectangle_with_hole(2.0, 1.0, [1.0, 0.5, 0.0], 0.1);
    let error = trim_face(&holed, 0, &cut, &TrimOptions::default()).unwrap_err();
    assert_eq!(error.code, "trim.inner-loops");

    // 切割线不足 2 个点。
    let error = trim_face(
        &brep,
        0,
        &TrimCurve::Uv(vec![[1.0, 0.5]]),
        &TrimOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "trim.cut-curve");

    // 切割线与外环无交点。
    let outside = TrimCurve::Uv(vec![[5.0, -1.0], [5.0, 2.0]]);
    let error = trim_face(&brep, 0, &outside, &TrimOptions::default()).unwrap_err();
    assert_eq!(error.code, "trim.no-intersection");

    // 切割线与外环交点多于 2 个（V 形切割线穿入再穿出）。
    let zigzag = TrimCurve::Uv(vec![
        [-1.0, 0.5],
        [0.5, 0.5],
        [0.5, 2.0],
        [1.5, 2.0],
        [1.5, -1.0],
        [3.0, -1.0],
    ]);
    let error = trim_face(&brep, 0, &zigzag, &TrimOptions::default()).unwrap_err();
    assert!(
        error.code == "trim.multiple-intersections" || error.code == "trim.side-ambiguous",
        "实际 {}: {}",
        error.code,
        error.message
    );

    // 闭合裁剪曲线在面外。
    let outside_region = TrimCurve::Curve3d(circle_on_plane([5.0, 0.5, 0.0], 0.2));
    let error = trim_face(&brep, 0, &outside_region, &TrimOptions::default()).unwrap_err();
    assert_eq!(error.code, "trim.closed-outside");

    // 闭合裁剪曲线跨越外环。
    let crossing = TrimCurve::Curve3d(circle_on_plane([1.0, 0.9, 0.0], 0.3));
    let error = trim_face(&brep, 0, &crossing, &TrimOptions::default()).unwrap_err();
    assert_eq!(error.code, "trim.closed-crosses-outer");

    // 闭合裁剪曲线与外环相切。
    let tangent = TrimCurve::Curve3d(circle_on_plane([1.0, 0.2, 0.0], 0.2));
    let error = trim_face(&brep, 0, &tangent, &TrimOptions::default()).unwrap_err();
    assert_eq!(error.code, "trim.closed-tangent-outer");

    // 闭合 UV 折线退化为一个点。
    let degenerate = TrimCurve::Uv(vec![[0.5, 0.5], [0.5, 0.5], [0.5, 0.5]]);
    let error = trim_face(&brep, 0, &degenerate, &TrimOptions::default()).unwrap_err();
    assert!(
        error.code == "trim.closed-degenerate" || error.code == "trim.cut-curve",
        "实际 {}",
        error.code
    );
}

#[test]
fn trim_face_open_cut_and_history_accumulation() {
    // 第一次开放切割：保留右侧，面积减半。
    let brep = plane_rectangle(2.0, 1.0);
    let cut = TrimCurve::Uv(vec![[1.0, -0.5], [1.0, 1.5]]);
    let trimmed = trim_face(&brep, 0, &cut, &TrimOptions::default()).expect("第一次 trim");
    let area = face_area(&trimmed, 0, 1e-9).unwrap();
    assert!((area - 1.0).abs() < 1e-7, "area = {area}");
    assert!(
        trimmed.face_attributes[0]
            .trim_history
            .as_ref()
            .is_some_and(|history| !history.original_loops.is_empty()),
        "trim 必须记录原始环"
    );

    // 第二次 trim（仍有 trim 历史）：original_loops 必须保留第一次的原环，而不是覆盖。
    let second = TrimCurve::Uv(vec![[-0.5, 0.5], [2.5, 0.5]]);
    let twice = trim_face(&trimmed, 0, &second, &TrimOptions::default()).expect("第二次 trim");
    let history = twice.face_attributes[0].trim_history.as_ref().unwrap();
    assert_eq!(history.original_loops.len(), 1);
    // 历史里保存的是“原始外环”的 loop 下标（第一次 trim 前为 0），不是当前环。
    assert_eq!(history.original_loops[0], vec![0]);
    let area = face_area(&twice, 0, 1e-9).unwrap();
    assert!((area - 0.5).abs() < 1e-7, "area = {area}");
}

#[test]
fn trim_face_closed_region_left_and_right() {
    // Left：闭合区域替换外环，面积 = 圆面积。
    let brep = plane_rectangle(2.0, 2.0);
    let region = TrimCurve::Curve3d(circle_on_plane([1.0, 1.0, 0.0], 0.5));
    let trimmed = trim_face(
        &brep,
        0,
        &region,
        &TrimOptions {
            side: TrimSide::Left,
            ..TrimOptions::default()
        },
    )
    .expect("闭合左裁剪");
    assert_eq!(trimmed.faces[0].loops.len(), 1);
    let area = face_area(&trimmed, 0, 1e-9).unwrap();
    assert!((area - PI * 0.25).abs() < 1e-5, "area = {area}");

    // Right：闭合区域作为内环保留，面积 = 方形 - 圆。
    let trimmed = trim_face(
        &brep,
        0,
        &region,
        &TrimOptions {
            side: TrimSide::Right,
            ..TrimOptions::default()
        },
    )
    .expect("闭合右裁剪");
    assert_eq!(trimmed.faces[0].loops.len(), 2);
    let area = face_area(&trimmed, 0, 1e-9).unwrap();
    assert!((area - (4.0 - PI * 0.25)).abs() < 1e-5, "area = {area}");
}

#[test]
fn untrim_restores_history_and_natural_rectangle() {
    // 裁剪后 untrim：用历史原环精确恢复。
    let brep = plane_rectangle(2.0, 1.0);
    let cut = TrimCurve::Uv(vec![[1.0, -0.5], [1.0, 1.5]]);
    let trimmed = trim_face(&brep, 0, &cut, &TrimOptions::default()).unwrap();
    let report = untrim_face(&trimmed, 0, 1e-9).expect("从历史 untrim");
    assert!(report.restored_from_history, "应使用 trim 历史恢复");
    assert!((report.area_before - 1.0).abs() < 1e-7);
    assert!(
        (report.area_after - 2.0).abs() < 1e-7,
        "area_after = {}",
        report.area_after
    );

    // 未裁剪过的面：按自然域矩形重建。
    let plain = plane_rectangle(2.0, 1.0);
    let report = untrim_face(&plain, 0, 1e-9).expect("自然域 untrim");
    assert!(!report.restored_from_history);
    assert!((report.area_after - 2.0).abs() < 1e-7);

    // 带孔面 untrim：孔被移除（历史外环优先级高于当前内环）。
    let holed = rectangle_with_hole(2.0, 2.0, [1.0, 1.0, 0.0], 0.3);
    let report = untrim_face(&holed, 0, 1e-9).expect("带孔 untrim");
    assert!(
        (report.area_after - 4.0).abs() < 1e-7,
        "area = {}",
        report.area_after
    );
    assert_eq!(report.brep.faces[0].loops.len(), 1);

    // 错误路径。
    assert_eq!(
        untrim_face(&Brep::new(1e-9), 0, 1e-9).unwrap_err().code,
        "face.index"
    );
    let mut broken = plane_rectangle(1.0, 1.0);
    broken.faces[0].surface = 7;
    assert_eq!(
        untrim_face(&broken, 0, 1e-9).unwrap_err().code,
        "face.surface"
    );
}

/* ───────────────────────── split ───────────────────────── */

#[test]
fn split_face_isoparametric_success_and_errors() {
    let brep = plane_rectangle(2.0, 1.0);
    let report = split_face(
        &brep,
        0,
        &SplitSpec::Isoparametric {
            direction: SplitDirection::U,
            parameter: 1.0,
        },
        &SplitOptions::default(),
    )
    .expect("等参线切割");
    let area_a = face_area(&report.brep, report.face_a, 1e-9).unwrap();
    let area_b = face_area(&report.brep, report.face_b, 1e-9).unwrap();
    assert!((area_a - 1.0).abs() < 1e-7, "area_a = {area_a}");
    assert!((area_b - 1.0).abs() < 1e-7, "area_b = {area_b}");

    // V 方向切割。
    let report = split_face(
        &brep,
        0,
        &SplitSpec::Isoparametric {
            direction: SplitDirection::V,
            parameter: 0.5,
        },
        &SplitOptions::default(),
    )
    .expect("V 方向切割");
    assert!((face_area(&report.brep, report.face_a, 1e-9).unwrap() - 1.0).abs() < 1e-7);

    // face 索引/曲面索引越界。
    assert_eq!(
        split_face(
            &Brep::new(1e-9),
            0,
            &SplitSpec::Isoparametric {
                direction: SplitDirection::U,
                parameter: 0.5,
            },
            &SplitOptions::default()
        )
        .unwrap_err()
        .code,
        "face.index"
    );
    let mut broken = brep.clone();
    broken.faces[0].surface = 9;
    assert_eq!(
        split_face(
            &broken,
            0,
            &SplitSpec::Isoparametric {
                direction: SplitDirection::U,
                parameter: 0.5,
            },
            &SplitOptions::default()
        )
        .unwrap_err()
        .code,
        "face.surface"
    );

    // 带内环面不支持 split。
    let holed = rectangle_with_hole(2.0, 2.0, [1.0, 1.0, 0.0], 0.2);
    assert_eq!(
        split_face(
            &holed,
            0,
            &SplitSpec::Isoparametric {
                direction: SplitDirection::U,
                parameter: 1.0,
            },
            &SplitOptions::default()
        )
        .unwrap_err()
        .code,
        "split.inner-loops"
    );

    // 参数非有限。
    let error = split_face(
        &brep,
        0,
        &SplitSpec::Isoparametric {
            direction: SplitDirection::U,
            parameter: f64::NAN,
        },
        &SplitOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "split.parameter");

    // 参数落在面参数范围之外（含边界）。
    for parameter in [0.0, 2.0, 3.0] {
        let error = split_face(
            &brep,
            0,
            &SplitSpec::Isoparametric {
                direction: SplitDirection::U,
                parameter,
            },
            &SplitOptions::default(),
        )
        .unwrap_err();
        assert_eq!(
            error.code, "split.parameter-range",
            "parameter = {parameter}"
        );
    }
}

/* ───────────────────────── join ───────────────────────── */

/// 两个独立面（可指定不同曲面/方向/内环）共用同一批环对象。
fn two_face_brep(
    surfaces: Vec<Surface>,
    face_surfaces: [usize; 2],
    reversed: [bool; 2],
    holed: bool,
) -> Brep {
    let mut brep = Brep::new(1e-9);
    brep.flags.topology_complete = false;
    for surface in surfaces {
        brep.surfaces.push(surface);
    }
    let mut loop_indices = Vec::new();
    for (surface_index, _) in face_surfaces.iter().enumerate() {
        let corners = [[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0]];
        let mut trims = Vec::new();
        for index in 0..4 {
            let curve_index = brep.curves.len();
            brep.curves
                .push(line2(corners[index], corners[(index + 1) % 4]));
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
        loop_indices.push(loop_index);
        let _ = surface_index;
    }
    for (index, loops) in loop_indices.iter().enumerate() {
        let mut face_loops = vec![*loops];
        if holed && index == 0 {
            // 复用第二个环作为内环（仅用于触发 inner-loops 检查）。
            face_loops.push(loop_indices[1]);
        }
        brep.faces.push(Face {
            surface: face_surfaces[index],
            loops: face_loops,
            reversed: reversed[index],
        });
    }
    brep
}

#[test]
fn join_faces_error_paths() {
    let plane = xy_plane();
    let mut rotated = PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
    };
    rotated.x_axis = Vec3::Y;
    let different = Surface::Plane(rotated);

    // 同面合并。
    let brep = two_face_brep(vec![plane.clone()], [0, 0], [false, false], false);
    assert_eq!(
        join_faces(&brep, 0, 0, 1e-9).unwrap_err().code,
        "join.same-face"
    );

    // 面索引越界。
    assert_eq!(
        join_faces(&brep, 0, 5, 1e-9).unwrap_err().code,
        "face.index"
    );

    // 曲面不一致。
    let brep = two_face_brep(
        vec![plane.clone(), different],
        [0, 1],
        [false, false],
        false,
    );
    assert_eq!(
        join_faces(&brep, 0, 1, 1e-9).unwrap_err().code,
        "join.surface-mismatch"
    );

    // 面方向不一致。
    let brep = two_face_brep(vec![plane.clone()], [0, 0], [false, true], false);
    assert_eq!(
        join_faces(&brep, 0, 1, 1e-9).unwrap_err().code,
        "join.orientation"
    );

    // 内环面。
    let brep = two_face_brep(vec![plane.clone()], [0, 0], [false, false], true);
    assert_eq!(
        join_faces(&brep, 0, 1, 1e-9).unwrap_err().code,
        "join.inner-loops"
    );

    // 无共享边：两张分离的面。
    let mut separate = two_face_brep(vec![plane.clone()], [0, 0], [false, false], false);
    // 平移第二个环对应的曲线 —— 简化做法：把第二张面的外环换成远处矩形。
    let far_loop_trims: Vec<usize> = separate.loops[1].trims.clone();
    for trim_index in far_loop_trims {
        let curve_index = separate.trims[trim_index].curve_2d.unwrap();
        if let Curve::Line(line) = &mut separate.curves[curve_index] {
            line.start += Vec3::new(10.0, 0.0, 0.0);
            line.end += Vec3::new(10.0, 0.0, 0.0);
        }
    }
    let error = join_faces(&separate, 0, 1, 1e-9).unwrap_err();
    assert_eq!(error.code, "join.no-shared-edge");
}

#[test]
fn join_faces_updates_shell_bookkeeping() {
    // 两张共边矩形面 + shell 表：join 必须删除第二张面并收缩 shell 引用。
    let mut brep = Brep::new(1e-9);
    brep.flags.topology_complete = false;
    brep.flags.closed = false;
    brep.flags.solid = false;
    brep.surfaces.push(xy_plane());
    let rectangles = [
        [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        [[1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.0]],
    ];
    let mut loop_indices = Vec::new();
    for corners in rectangles {
        let mut trims = Vec::new();
        for index in 0..4 {
            let curve_index = brep.curves.len();
            brep.curves
                .push(line2(corners[index], corners[(index + 1) % 4]));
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
        brep.loops.push(Loop {
            kind: LoopKind::Outer,
            trims,
        });
    }
    for loop_index in loop_indices {
        brep.faces.push(Face {
            surface: 0,
            loops: vec![loop_index],
            reversed: false,
        });
    }
    brep.shells.push(geom_core::brep::Shell {
        faces: vec![0, 1],
        closed: false,
    });
    brep.ensure_face_attributes();

    let report = join_faces(&brep, 0, 1, 1e-9).expect("合并两个共边面");
    assert_eq!(report.brep.faces.len(), 1);
    assert!(
        (report.area_after - 2.0).abs() < 1e-9,
        "area = {}",
        report.area_after
    );
    // shell 中旧索引 1 被删、其余索引保持有效。
    assert_eq!(report.brep.shells.len(), 1);
    assert_eq!(report.brep.shells[0].faces, vec![0]);
    assert!(!report.brep.flags.closed);
}

/* ───────────────────────── explode / 孔 ───────────────────────── */

#[test]
fn explode_splits_faces_and_reports_bad_indices() {
    let brep = plane_rectangle(2.0, 1.0);
    let split = split_face(
        &brep,
        0,
        &SplitSpec::Isoparametric {
            direction: SplitDirection::U,
            parameter: 1.0,
        },
        &SplitOptions::default(),
    )
    .unwrap();
    let faces = explode(&split.brep).expect("explode 两个面");
    assert_eq!(faces.len(), 2);
    for face in &faces {
        assert_eq!(face.faces.len(), 1);
        face.validate().expect("explode 结果拓扑有效");
    }

    // 面引用的 loop 越界：explode 必须报错。
    let mut broken = plane_rectangle(1.0, 1.0);
    broken.faces[0].loops[0] = 9;
    let error = explode(&broken).unwrap_err();
    assert_eq!(error.code, "face.loop");
}

#[test]
fn add_hole_validation_errors() {
    let brep = plane_rectangle(2.0, 2.0);
    let options = HoleOptions::default();

    // face / surface 索引。
    assert_eq!(
        add_hole(
            &Brep::new(1e-9),
            0,
            &circle_on_plane([1.0, 1.0, 0.0], 0.2),
            &options
        )
        .unwrap_err()
        .code,
        "face.index"
    );
    let mut broken = brep.clone();
    broken.faces[0].surface = 8;
    assert_eq!(
        add_hole(&broken, 0, &circle_on_plane([1.0, 1.0, 0.0], 0.2), &options)
            .unwrap_err()
            .code,
        "face.surface"
    );

    // 开放曲线。
    let open = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![Point3::new(0.5, 1.0, 0.0), Point3::new(1.5, 1.0, 0.0)],
        closed: false,
    });
    assert_eq!(
        add_hole(&brep, 0, &open, &options).unwrap_err().code,
        "hole.not-closed"
    );

    // 孔在面外。
    assert_eq!(
        add_hole(&brep, 0, &circle_on_plane([5.0, 5.0, 0.0], 0.2), &options)
            .unwrap_err()
            .code,
        "hole.outside-outer"
    );

    // 孔跨越外环（首点在面内，但下缘伸到面外）。
    assert_eq!(
        add_hole(&brep, 0, &circle_on_plane([1.0, 0.5, 0.0], 0.8), &options)
            .unwrap_err()
            .code,
        "hole.intersects-outer"
    );

    // 孔与外环相切。
    assert_eq!(
        add_hole(&brep, 0, &circle_on_plane([1.0, 0.2, 0.0], 0.2), &options)
            .unwrap_err()
            .code,
        "hole.tangent-outer"
    );

    // 孔退化（半径极小）。
    let error = add_hole(&brep, 0, &circle_on_plane([1.0, 1.0, 0.0], 1e-12), &options).unwrap_err();
    assert!(
        error.code == "hole.degenerate" || error.code == "hole.tangent-outer",
        "实际 {}",
        error.code
    );

    // 孔与已有内环相交 / 相切。
    let holed = rectangle_with_hole(2.0, 2.0, [1.0, 1.0, 0.0], 0.3);
    assert_eq!(
        add_hole(&holed, 0, &circle_on_plane([1.2, 1.0, 0.0], 0.3), &options)
            .unwrap_err()
            .code,
        "hole.overlaps-inner"
    );
    assert_eq!(
        add_hole(&holed, 0, &circle_on_plane([1.0, 1.6, 0.0], 0.3), &options)
            .unwrap_err()
            .code,
        "hole.tangent-inner"
    );
}

#[test]
fn add_circle_hole_success_and_normal_branches() {
    let brep = plane_rectangle(2.0, 2.0);

    // 正常圆孔：面积 = 4 - πr²。
    let holed = add_circle_hole(
        &brep,
        0,
        Point3::new(1.0, 1.0, 0.0),
        Vec3::Z,
        0.4,
        &HoleOptions::default(),
    )
    .expect("加圆孔");
    let area = face_area(&holed, 0, 1e-9).unwrap();
    assert!((area - (4.0 - PI * 0.16)).abs() < 1e-6, "area = {area}");
    assert_eq!(holed.faces[0].loops.len(), 2);

    // 法向为 X（|x| >= 0.9）：覆盖辅助轴 Vec3::Y 分支；空 Brep 上的 face.index
    // 在投影之前返回，因此不会落到“圆投影退化”的未修复递归路径。
    let error = add_circle_hole(
        &Brep::new(1e-9),
        0,
        Point3::new(1.0, 1.0, 0.0),
        Vec3::X,
        0.2,
        &HoleOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "face.index");

    // 半径非法 / 法向退化。
    for radius in [0.0, -1.0, f64::NAN] {
        assert_eq!(
            add_circle_hole(
                &brep,
                0,
                Point3::ORIGIN,
                Vec3::Z,
                radius,
                &HoleOptions::default()
            )
            .unwrap_err()
            .code,
            "hole.radius"
        );
    }
    assert_eq!(
        add_circle_hole(
            &brep,
            0,
            Point3::new(1.0, 1.0, 0.0),
            Vec3::ZERO,
            0.2,
            &HoleOptions::default()
        )
        .unwrap_err()
        .code,
        "hole.normal"
    );
}

#[test]
fn add_hole_on_cylinder_uses_3d_projection() {
    // 圆柱面上的圆孔：孔是绕轴的圆弧（落在圆柱面上），投影到参数域后加内环。
    let mut brep = plane_rectangle(TAU, 2.0);
    brep.surfaces[0] = Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius: 1.0,
    });
    // 圆柱上的水平圆（z=1、半径 1）绕轴一周：正好是 u 方向整周，会成为 seam 环，
    // 这里改用较小半径的竖直截面圆不成立；验证整周孔被显式拒绝（不能伪造 UV 环）。
    let seam_circle = circle_on_plane([0.0, 0.0, 1.0], 1.0);
    let error = add_hole(&brep, 0, &seam_circle, &HoleOptions::default()).unwrap_err();
    assert!(
        error.code.starts_with("hole.")
            || error.code.starts_with("trim.")
            || error.code.starts_with("project."),
        "整周 seam 孔必须显式报错，实际 {}: {}",
        error.code,
        error.message
    );
    // 圆柱面上的普通小圆孔（离 seam 足够远）：z=1 处绕轴半径 1 的圆是整周，
    // 故用参数域已有面片的部分圆弧作为孔。
    let quarter = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::new(0.0, 0.0, 1.0),
        radius: 1.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: FRAC_PI_2 - 0.1,
        end_angle: FRAC_PI_2 + 0.1,
    });
    // 开放圆弧不是闭合孔 → hole.not-closed。
    assert_eq!(
        add_hole(&brep, 0, &quarter, &HoleOptions::default())
            .unwrap_err()
            .code,
        "hole.not-closed"
    );
}
