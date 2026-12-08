//! M5.4 sew_faces / cap_boundaries 测试：缝合两半盒、6 面重建、方向/间隙/G0/
//! 非流形错误、开口盒/开口圆柱/挤出侧面封盖、非平面边界拒绝。

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use geom_core::brep::{Brep, Face, Loop, LoopKind, NaturalDomain, Trim};
use geom_core::curve::{ArcCurve, Curve, LineCurve, PolyCurve, PolylineCurve};
use geom_core::surface::{PlaneSurface, Surface};
use geom_core::{Edge, Point3, Vec3, Vertex};
use geom_ops::{
    cap_boundaries, edge_trim_counts, explode, extrude_solid, extrude_surface, naked_edges,
    pipe_curve, revolve_surface, sew_faces, solid_area, solid_volume, sweep1, CapOptions,
    ClosedMode, PipeOptions, ProjectionOptions, SweepOptions,
};

/* ───────────────────────── 辅助 ───────────────────────── */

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

fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{label}: 实际 {actual}，期望 {expected}，差 {} 超过容差 {tolerance}",
        (actual - expected).abs()
    );
}

fn assert_watertight(brep: &Brep) {
    brep.validate().expect("Brep::validate 必须通过");
    let naked = naked_edges(brep);
    assert!(naked.is_empty(), "存在裸边：{naked:?}");
    assert!(edge_trim_counts(brep).iter().all(|count| *count == 2));
    assert!(!brep.shells.is_empty(), "实体必须有 shell");
    assert!(brep.shells.iter().all(|shell| shell.closed));
    assert!(brep.flags.closed && brep.flags.solid);
}

fn error_code<T: std::fmt::Debug>(result: Result<T, geom_ops::OpsError>) -> &'static str {
    match result {
        Ok(value) => panic!("期望错误，实际成功：{value:?}"),
        Err(error) => error.code,
    }
}

/// 删除一个面**以及它独占的 loop/trim**（保留共享 edge/vertex），用于从闭合
/// 实体构造“去一面”的开口盒。删除后 shells 清空、flags 置开放。
fn remove_face_complete(brep: &mut Brep, face_index: usize) {
    let face = brep.faces[face_index].clone();
    let mut trim_remove = std::collections::BTreeSet::new();
    let mut loop_remove = std::collections::BTreeSet::new();
    for loop_index in &face.loops {
        loop_remove.insert(*loop_index);
        for trim in &brep.loops[*loop_index].trims {
            trim_remove.insert(*trim);
        }
    }
    let mut trim_map = vec![usize::MAX; brep.trims.len()];
    let mut trims = Vec::new();
    for (index, trim) in brep.trims.iter().enumerate() {
        if trim_remove.contains(&index) {
            continue;
        }
        trim_map[index] = trims.len();
        trims.push(trim.clone());
    }
    let mut loop_map = vec![usize::MAX; brep.loops.len()];
    let mut loops = Vec::new();
    for (index, loop_) in brep.loops.iter().enumerate() {
        if loop_remove.contains(&index) {
            continue;
        }
        loop_map[index] = loops.len();
        loops.push(Loop {
            kind: loop_.kind,
            trims: loop_.trims.iter().map(|trim| trim_map[*trim]).collect(),
        });
    }
    let mut faces = Vec::new();
    let mut attributes = Vec::new();
    for (index, other) in brep.faces.iter().enumerate() {
        if index == face_index {
            continue;
        }
        faces.push(Face {
            surface: other.surface,
            loops: other
                .loops
                .iter()
                .map(|loop_index| loop_map[*loop_index])
                .collect(),
            reversed: other.reversed,
        });
        let mut attribute = brep.face_attributes.get(index).cloned().unwrap_or_default();
        attribute.trim_history = None;
        attributes.push(attribute);
    }
    brep.trims = trims;
    brep.loops = loops;
    brep.faces = faces;
    brep.face_attributes = attributes;
    brep.shells.clear();
    brep.flags.closed = false;
    brep.flags.solid = false;
}

/// 构造一个单面（4 条边、闭合环）平面矩形 Brep，供 6 面盒子拼接测试用。
fn planar_quad_face(origin: Point3, normal: Vec3, x_axis: Vec3, mut corners: [Point3; 4]) -> Brep {
    let normal = normal.normalized().expect("face normal");
    let x_axis = x_axis.normalized().expect("face x axis");
    let y_axis = normal.cross(x_axis);
    let uv = |corner: Point3| {
        let relative = corner - origin;
        [relative.dot(x_axis), relative.dot(y_axis)]
    };
    let polygon: Vec<[f64; 2]> = corners.iter().map(|corner| uv(*corner)).collect();
    if geom_ops::uv::signed_area(&polygon) < 0.0 {
        corners.reverse();
    }
    let mut brep = Brep::new(1e-6);
    brep.flags.topology_complete = true;
    let plane = PlaneSurface {
        origin,
        normal,
        x_axis,
    };
    brep.surfaces.push(Surface::Plane(plane.clone()));
    let options = ProjectionOptions {
        tolerance: 1e-9,
        chord_tolerance: 1e-9,
        require_on_surface: true,
        intersection_seeds: false,
        ..ProjectionOptions::default()
    };
    for index in 0..4 {
        brep.vertices.push(Vertex {
            point: corners[index],
            tolerance: 1e-6,
        });
        brep.curves.push(Curve::Line(LineCurve {
            reversed: false,
            start: corners[index],
            end: corners[(index + 1) % 4],
        }));
    }
    for index in 0..4 {
        brep.edges.push(Edge {
            curve: index,
            vertex_start: Some(index),
            vertex_end: Some((index + 1) % 4),
            tolerance: 1e-6,
            domain: None,
        });
    }
    for index in 0..4 {
        let mapped = geom_ops::curve_to_uv_curve(
            &brep.curves[index].clone(),
            &Surface::Plane(plane.clone()),
            &options,
        )
        .expect("pcurve");
        let curve_2d = brep.curves.len();
        brep.curves.push(mapped);
        brep.trims.push(Trim {
            curve_2d: Some(curve_2d),
            curve_3d: Some(index),
            edge: Some(index),
            reversed: false,
            tolerance: 1e-6,
            start: None,
            end: None,
        });
    }
    brep.loops.push(Loop {
        kind: geom_core::LoopKind::Outer,
        trims: vec![0, 1, 2, 3],
    });
    brep.faces.push(Face {
        surface: 0,
        loops: vec![0],
        reversed: false,
    });
    let polygon: Vec<[f64; 2]> = corners.iter().map(|corner| uv(*corner)).collect();
    let domain = geom_ops::natural_domain_from_polygon(&polygon).expect("natural domain");
    brep.face_attributes.push(geom_core::FaceAttributes {
        natural_domain: Some(NaturalDomain::new(domain.u, domain.v)),
        trim_history: None,
    });
    brep
}

/// 在单面 Brep 的平面内追加一个 4 条直线构成的闭合环（用于构造“带孔面”）。
///
/// 每个顶点由相邻两条边共享，与 geom-ops 构造出来的边界环同口径；这样
/// `cap_boundaries` 的边界串接才能把它识别成一个独立环。
fn append_square_loop(brep: &mut Brep, corners: [Point3; 4], kind: LoopKind) {
    let first_vertex = brep.vertices.len();
    for corner in corners {
        brep.vertices.push(Vertex {
            point: corner,
            tolerance: 1e-6,
        });
    }
    let mut trims = Vec::with_capacity(4);
    for index in 0..4 {
        let curve = brep.curves.len();
        brep.curves
            .push(line(corners[index], corners[(index + 1) % 4]));
        let edge = brep.edges.len();
        brep.edges.push(Edge {
            curve,
            vertex_start: Some(first_vertex + index),
            vertex_end: Some(first_vertex + (index + 1) % 4),
            tolerance: 1e-6,
            domain: None,
        });
        let trim = brep.trims.len();
        brep.trims.push(Trim {
            curve_2d: None,
            curve_3d: Some(curve),
            edge: Some(edge),
            reversed: false,
            tolerance: 1e-6,
            start: None,
            end: None,
        });
        trims.push(trim);
    }
    let loop_index = brep.loops.len();
    brep.loops.push(Loop { kind, trims });
    brep.faces[0].loops.push(loop_index);
}

/// 6 个独立面拼成的 2×2×2 立方体（每面自带一份边界，交给 sew_faces 配对）。
fn box_faces(size: f64) -> Vec<Brep> {
    let s = size;
    let v = |x: f64, y: f64, z: f64| Point3::new(x * s, y * s, z * s);
    vec![
        // 0: bottom z=0 (normal -Z)
        planar_quad_face(
            v(0.0, 0.0, 0.0),
            -Vec3::Z,
            Vec3::X,
            [
                v(0.0, 0.0, 0.0),
                v(1.0, 0.0, 0.0),
                v(1.0, 1.0, 0.0),
                v(0.0, 1.0, 0.0),
            ],
        ),
        // 1: top z=1 (normal +Z)
        planar_quad_face(
            v(0.0, 0.0, 1.0),
            Vec3::Z,
            Vec3::X,
            [
                v(0.0, 0.0, 1.0),
                v(1.0, 0.0, 1.0),
                v(1.0, 1.0, 1.0),
                v(0.0, 1.0, 1.0),
            ],
        ),
        // 2: x=0 (normal -X)
        planar_quad_face(
            v(0.0, 0.0, 0.0),
            -Vec3::X,
            Vec3::Y,
            [
                v(0.0, 0.0, 0.0),
                v(0.0, 1.0, 0.0),
                v(0.0, 1.0, 1.0),
                v(0.0, 0.0, 1.0),
            ],
        ),
        // 3: x=1 (normal +X)
        planar_quad_face(
            v(1.0, 0.0, 0.0),
            Vec3::X,
            Vec3::Y,
            [
                v(1.0, 0.0, 0.0),
                v(1.0, 1.0, 0.0),
                v(1.0, 1.0, 1.0),
                v(1.0, 0.0, 1.0),
            ],
        ),
        // 4: y=0 (normal -Y)
        planar_quad_face(
            v(0.0, 0.0, 0.0),
            -Vec3::Y,
            Vec3::Z,
            [
                v(0.0, 0.0, 0.0),
                v(0.0, 0.0, 1.0),
                v(1.0, 0.0, 1.0),
                v(1.0, 0.0, 0.0),
            ],
        ),
        // 5: y=1 (normal +Y)
        planar_quad_face(
            v(0.0, 1.0, 0.0),
            Vec3::Y,
            Vec3::Z,
            [
                v(0.0, 1.0, 0.0),
                v(0.0, 1.0, 1.0),
                v(1.0, 1.0, 1.0),
                v(1.0, 1.0, 0.0),
            ],
        ),
    ]
}

/* ───────────────────────── sew_faces ───────────────────────── */

#[test]
fn sew_two_open_half_boxes_is_full_box() {
    // 左半：x∈[0,1] 的 1×2×2 盒子，去掉 x=1 的端盖。
    let left_profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(0.0, 2.0, 0.0),
            point(0.0, 2.0, 2.0),
            point(0.0, 0.0, 2.0),
        ],
        closed: true,
    });
    let mut left = extrude_solid(&left_profile, Vec3::X).expect("左半盒");
    assert_eq!(left.faces.len(), 3);
    remove_face_complete(&mut left, 2);
    // 右半：x∈[1,2]，去掉 x=1 的起始端盖。
    let right_profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(1.0, 0.0, 0.0),
            point(1.0, 2.0, 0.0),
            point(1.0, 2.0, 2.0),
            point(1.0, 0.0, 2.0),
        ],
        closed: true,
    });
    let mut right = extrude_solid(&right_profile, Vec3::X).expect("右半盒");
    remove_face_complete(&mut right, 1);
    assert_eq!(naked_edges(&left).len(), 1);
    assert_eq!(naked_edges(&right).len(), 1);

    let brep = sew_faces(&[left, right], 1e-6).expect("缝合两个半盒");
    assert_watertight(&brep);
    // 每个拉伸端只有一个顶点（闭合截面 seam 共用），共享的 x=1 顶点被合并：
    // 2 + 2 → 3（x=0 / x=1 / x=2 各 1 个）。
    assert_eq!(brep.vertices.len(), 3, "共享截面顶点应合并");
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 8.0, 1e-9, "完整盒体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, 24.0, 1e-9, "完整盒面积");
}

#[test]
fn sew_exploded_box_pieces_reassembles() {
    let box_profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
            point(0.0, 2.0, 0.0),
        ],
        closed: true,
    });
    let solid = extrude_solid(&box_profile, Vec3::new(0.0, 0.0, 2.0)).expect("盒子");
    let pieces = explode(&solid).expect("拆面");
    assert_eq!(pieces.len(), 3);
    let brep = sew_faces(&pieces, 1e-6).expect("重新缝合");
    assert_watertight(&brep);
    assert_close(solid_volume(&brep, 1e-9).unwrap(), 8.0, 1e-9, "体积");
    assert_close(solid_area(&brep, 1e-9).unwrap(), 24.0, 1e-9, "面积");
}

#[test]
fn sew_six_planar_faces_builds_box() {
    let faces = box_faces(2.0);
    let brep = sew_faces(&faces, 1e-6).expect("6 面缝合成盒");
    assert_watertight(&brep);
    assert_eq!(brep.faces.len(), 6);
    assert_close(solid_volume(&brep, 1e-9).unwrap(), 8.0, 1e-9, "6 面盒体积");
    assert_close(solid_area(&brep, 1e-9).unwrap(), 24.0, 1e-9, "6 面盒面积");
}

#[test]
fn sew_direction_conflict_is_explicit() {
    let profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(0.0, 2.0, 0.0),
            point(0.0, 2.0, 2.0),
            point(0.0, 0.0, 2.0),
        ],
        closed: true,
    });
    let mut half = extrude_solid(&profile, Vec3::X).expect("半盒");
    remove_face_complete(&mut half, 2);
    assert_eq!(
        error_code(sew_faces(&[half.clone(), half], 1e-6)),
        "sew.direction"
    );
}

#[test]
fn sew_gap_beyond_tolerance_is_explicit() {
    let profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(0.0, 2.0, 0.0),
            point(0.0, 2.0, 2.0),
            point(0.0, 0.0, 2.0),
        ],
        closed: true,
    });
    let mut left = extrude_solid(&profile, Vec3::X).expect("左半盒");
    remove_face_complete(&mut left, 2);
    let shifted_profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(1.001, 0.0, 0.0),
            point(1.001, 2.0, 0.0),
            point(1.001, 2.0, 2.0),
            point(1.001, 0.0, 2.0),
        ],
        closed: true,
    });
    let mut right = extrude_solid(&shifted_profile, Vec3::X).expect("错位右半盒");
    remove_face_complete(&mut right, 1);
    assert_eq!(error_code(sew_faces(&[left, right], 1e-6)), "sew.gap");
}

#[test]
fn sew_g0_shape_mismatch_is_explicit() {
    // 左半盒的开放边界是 x=1 的闭合矩形折线；把其中一段改成外凸的折线，
    // 端点不变、形状偏离 1e-3 → 端点贴合但 G0 超差。
    let profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(0.0, 2.0, 0.0),
            point(0.0, 2.0, 2.0),
            point(0.0, 0.0, 2.0),
        ],
        closed: true,
    });
    let mut left = extrude_solid(&profile, Vec3::X).expect("左半盒");
    remove_face_complete(&mut left, 2);
    let boundary_edge = naked_edges(&left)[0];
    let curve_index = left.edges[boundary_edge].curve;
    left.curves[curve_index] = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(1.0, 0.0, 0.0),
            point(1.0, 1.0, 1e-3),
            point(1.0, 2.0, 0.0),
            point(1.0, 2.0, 2.0),
            point(1.0, 0.0, 2.0),
        ],
        closed: true,
    });
    let right_profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(1.0, 0.0, 0.0),
            point(1.0, 2.0, 0.0),
            point(1.0, 2.0, 2.0),
            point(1.0, 0.0, 2.0),
        ],
        closed: true,
    });
    let mut right = extrude_solid(&right_profile, Vec3::X).expect("右半盒");
    remove_face_complete(&mut right, 1);
    assert_eq!(error_code(sew_faces(&[left, right], 1e-6)), "sew.g0");
}

#[test]
fn sew_non_manifold_is_explicit() {
    let faces = box_faces(2.0);
    let mut brep = sew_faces(&faces, 1e-6).expect("6 面盒");
    // 复制 face 0（新增 trim 引用同一批 edge）→ 这些 edge 使用次数变 3。
    let face = brep.faces[0].clone();
    let source_loop = brep.loops[face.loops[0]].clone();
    let mut trims = Vec::new();
    for trim in &source_loop.trims {
        let mut copy = brep.trims[*trim].clone();
        copy.start = None;
        copy.end = None;
        trims.push(brep.trims.len());
        brep.trims.push(copy);
    }
    let loop_index = brep.loops.len();
    brep.loops.push(Loop {
        kind: source_loop.kind,
        trims,
    });
    brep.faces.push(Face {
        surface: face.surface,
        loops: vec![loop_index],
        reversed: face.reversed,
    });
    brep.face_attributes.push(Default::default());
    assert_eq!(error_code(sew_faces(&[brep], 1e-6)), "sew.non-manifold");
}

#[test]
fn sew_argument_errors_are_explicit() {
    let faces = box_faces(2.0);
    assert_eq!(error_code(sew_faces(&[], 1e-6)), "sew.empty");
    assert_eq!(error_code(sew_faces(&faces, 0.0)), "sew.tolerance");
    assert_eq!(error_code(sew_faces(&faces, f64::NAN)), "sew.tolerance");
}

/* ───────────────────────── cap_boundaries ───────────────────────── */

#[test]
fn cap_box_missing_one_face_closes_it() {
    let profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
            point(0.0, 2.0, 0.0),
        ],
        closed: true,
    });
    let mut open = extrude_solid(&profile, Vec3::new(0.0, 0.0, 2.0)).expect("盒子");
    remove_face_complete(&mut open, 2);
    assert_eq!(
        naked_edges(&open).len(),
        1,
        "开口盒应有一条裸边（闭合截面边界）"
    );
    let capped = cap_boundaries(&open, CapOptions::default()).expect("加盖");
    assert_watertight(&capped);
    assert_close(solid_volume(&capped, 1e-9).unwrap(), 8.0, 1e-9, "加盖体积");
    assert_close(solid_area(&capped, 1e-9).unwrap(), 24.0, 1e-9, "加盖面积");
}

#[test]
fn cap_extruded_sheet_both_open_ends() {
    let profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 3.0, 0.0),
            point(0.0, 3.0, 0.0),
        ],
        closed: true,
    });
    let sheet = extrude_surface(&profile, Vec3::new(0.0, 0.0, 4.0)).expect("挤出侧面");
    assert_eq!(naked_edges(&sheet).len(), 2);
    let capped = cap_boundaries(&sheet, CapOptions::default()).expect("两端加盖");
    assert_watertight(&capped);
    assert_close(
        solid_volume(&capped, 1e-9).unwrap(),
        24.0,
        1e-9,
        "挤出盒体积",
    );
    assert_close(solid_area(&capped, 1e-9).unwrap(), 52.0, 1e-9, "挤出盒面积");
}

#[test]
fn cap_open_cylinder_gets_two_planar_caps() {
    // 开放母线（半径 r、沿轴 z∈[0,h]）整周旋转 = 圆柱侧面，边界是两个圆。
    let profile = line(point(2.0, 0.0, 0.0), point(2.0, 0.0, 5.0));
    let sheet = revolve_surface(&profile, Point3::ORIGIN, Vec3::Z, TAU).expect("开口圆柱");
    assert_eq!(naked_edges(&sheet).len(), 2);
    let capped = cap_boundaries(&sheet, CapOptions::default()).expect("圆柱加盖");
    assert_watertight(&capped);
    let volume = solid_volume(&capped, 1e-9).unwrap();
    assert_close(volume, PI * 4.0 * 5.0, 1e-9, "圆柱体积");
    let area = solid_area(&capped, 1e-9).unwrap();
    assert_close(area, TAU * 2.0 * 5.0 + TAU * 4.0, 1e-9, "圆柱面积");
}

#[test]
fn cap_cylinder_output_is_stable_across_tolerance_sweep() {
    // 与 corpus `sew_cap.cap_extruded_cylinder_01` 同口径：整圆拉伸出的开口圆柱面。
    let profile = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius: 2.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    });
    let sheet = extrude_surface(&profile, Vec3::new(0.0, 0.0, 5.0)).expect("开口圆柱");
    assert_eq!(naked_edges(&sheet).len(), 2);

    let mut reference: Option<(f64, f64, usize)> = None;
    for exponent in 3..=9 {
        let tolerance = 10f64.powi(-exponent);
        let capped = cap_boundaries(&sheet, CapOptions::new(tolerance)).expect("圆柱加盖");
        assert_watertight(&capped);
        // cap 几何必须仍由解析曲线表达（不因采样变粗退化成折线/NURBS）：
        // 只检查 cap 面（平面面）的 trim，原始侧面自带的辅助折线不算。
        let mut cap_trim_curves = Vec::new();
        for face in &capped.faces {
            if !matches!(capped.surfaces[face.surface], Surface::Plane(_)) {
                continue;
            }
            for loop_index in &face.loops {
                for trim_index in &capped.loops[*loop_index].trims {
                    let trim = &capped.trims[*trim_index];
                    cap_trim_curves.extend(trim.curve_2d);
                    cap_trim_curves.extend(trim.curve_3d);
                }
            }
        }
        assert!(
            !cap_trim_curves.is_empty(),
            "tolerance {tolerance}：没有找到 cap 面的 trim"
        );
        assert!(
            cap_trim_curves.iter().all(|index| matches!(
                capped.curves[*index],
                Curve::Line(_) | Curve::Arc(_) | Curve::Ellipse(_)
            )),
            "tolerance {tolerance}：cap 输出引入了非解析曲线"
        );
        let volume = solid_volume(&capped, 1e-9).unwrap();
        let area = solid_area(&capped, 1e-9).unwrap();
        // 解析目标：V = 20π = 62.831853071796，A = 28π = 87.964594300514。
        assert_close(volume, 62.831_853_071_796, 1e-12, "圆柱体积");
        assert_close(area, 87.964_594_300_514, 1e-12, "圆柱面积");
        match reference {
            None => reference = Some((volume, area, capped.faces.len())),
            Some((expected_volume, expected_area, faces)) => {
                assert_eq!(capped.faces.len(), faces, "面数必须一致");
                assert_close(volume, expected_volume, 1e-12, "容差扫描体积一致");
                assert_close(area, expected_area, 1e-12, "容差扫描面积一致");
            }
        }
    }
}

#[test]
fn cap_box_output_is_stable_across_tolerance_sweep() {
    let profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 3.0, 0.0),
            point(0.0, 3.0, 0.0),
        ],
        closed: true,
    });
    let sheet = extrude_surface(&profile, Vec3::new(0.0, 0.0, 4.0)).expect("挤出侧面");
    for exponent in 3..=9 {
        let tolerance = 10f64.powi(-exponent);
        let capped = cap_boundaries(&sheet, CapOptions::new(tolerance)).expect("两端加盖");
        assert_watertight(&capped);
        assert_close(solid_volume(&capped, 1e-9).unwrap(), 24.0, 1e-12, "盒体积");
        assert_close(solid_area(&capped, 1e-9).unwrap(), 52.0, 1e-12, "盒面积");
    }
}

#[test]
fn cap_partial_arc_profile_is_stable_across_tolerance() {
    // D 形截面（半圆 + 直径线）拉伸成柱体，去掉一个端盖后补回：边界环里是
    // 任意扫角的圆弧，验证解析特征采样与法向定向对部分圆弧同样成立。
    let profile = Curve::PolyCurve(
        PolyCurve::new(
            vec![
                line(point(-2.0, 0.0, 0.0), point(2.0, 0.0, 0.0)),
                Curve::Arc(ArcCurve {
                    reversed: false,
                    center: Point3::ORIGIN,
                    radius: 2.0,
                    normal: Vec3::Z,
                    x_axis: Vec3::X,
                    start_angle: 0.0,
                    end_angle: PI,
                }),
            ],
            Vec::new(),
        )
        .expect("D 形闭合截面"),
    );
    let solid = extrude_solid(&profile, Vec3::new(0.0, 0.0, 2.0)).expect("D 形柱体");
    let mut open = solid.clone();
    remove_face_complete(&mut open, 2);
    for exponent in [3, 6, 9] {
        let tolerance = 10f64.powi(-exponent);
        let capped = cap_boundaries(&open, CapOptions::new(tolerance)).expect("补回端盖");
        assert_watertight(&capped);
        // 半圆面积 2π × 高 2 = 4π；A = 2×2π + (2π+4)×2 = 8π+8。
        assert_close(
            solid_volume(&capped, 1e-9).unwrap(),
            4.0 * PI,
            1e-9,
            "D 形柱体积",
        );
        assert_close(
            solid_area(&capped, 1e-9).unwrap(),
            8.0 * PI + 8.0,
            1e-9,
            "D 形柱面积",
        );
    }
}

#[test]
fn cap_nested_coplanar_hole_is_unsupported() {
    // 带孔平面（外环矩形 + 内环方形）封盖 = 嵌套共面边界 → 必须显式 unsupported。
    let mut holed = planar_quad_face(
        point(0.0, 0.0, 0.0),
        Vec3::Z,
        Vec3::X,
        [
            point(0.0, 0.0, 0.0),
            point(4.0, 0.0, 0.0),
            point(4.0, 4.0, 0.0),
            point(0.0, 4.0, 0.0),
        ],
    );
    append_square_loop(
        &mut holed,
        [
            point(1.0, 1.0, 0.0),
            point(2.0, 1.0, 0.0),
            point(2.0, 2.0, 0.0),
            point(1.0, 2.0, 0.0),
        ],
        LoopKind::Inner,
    );
    assert_eq!(naked_edges(&holed).len(), 8, "外环 4 条边 + 孔环 4 条边");
    for exponent in [3, 6, 9] {
        assert_eq!(
            error_code(cap_boundaries(
                &holed,
                CapOptions::new(10f64.powi(-exponent))
            )),
            "cap.unsupported",
            "嵌套共面边界（孔盖）必须显式 unsupported"
        );
    }
}

#[test]
fn cap_box_missing_one_face_from_six_planar_faces() {
    let faces = box_faces(2.0);
    let mut box_brep = sew_faces(&faces, 1e-6).expect("6 面盒");
    // face 1 是 top（+Z）；去掉它 → 4 条边的矩形开口。
    remove_face_complete(&mut box_brep, 1);
    assert_eq!(naked_edges(&box_brep).len(), 4);
    let capped = cap_boundaries(&box_brep, CapOptions::default()).expect("4 边开口加盖");
    assert_watertight(&capped);
    assert_close(
        solid_volume(&capped, 1e-9).unwrap(),
        8.0,
        1e-9,
        "4 边开口体积",
    );
    assert_close(
        solid_area(&capped, 1e-9).unwrap(),
        24.0,
        1e-9,
        "4 边开口面积",
    );
}

#[test]
fn cap_non_planar_boundary_is_unsupported() {
    // 开口 profile 沿圆弧 sweep1 → 单张非平面条带，边界不共面。
    let rail = Curve::Arc(geom_core::ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius: 5.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: FRAC_PI_2,
    });
    let profile = Curve::Line(LineCurve {
        reversed: false,
        start: point(5.0, 0.0, 0.0),
        end: point(5.0, 0.0, 1.0),
    });
    let sheet = sweep1(&profile, &rail, &SweepOptions::default()).expect("圆弧条带");
    assert_eq!(
        error_code(cap_boundaries(&sheet, CapOptions::default())),
        "cap.unsupported"
    );
}

#[test]
fn cap_already_closed_is_identity() {
    let profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
            point(0.0, 2.0, 0.0),
        ],
        closed: true,
    });
    let solid = extrude_solid(&profile, Vec3::new(0.0, 0.0, 2.0)).expect("盒子");
    let capped = cap_boundaries(&solid, CapOptions::default()).expect("已闭合应恒等返回");
    assert_watertight(&capped);
    assert_close(solid_volume(&capped, 1e-9).unwrap(), 8.0, 1e-9, "体积不变");
    assert_close(solid_area(&capped, 1e-9).unwrap(), 24.0, 1e-9, "面积不变");
}

#[test]
fn cap_argument_errors_are_explicit() {
    let profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
            point(2.0, 2.0, 0.0),
            point(0.0, 2.0, 0.0),
        ],
        closed: true,
    });
    let solid = extrude_solid(&profile, Vec3::new(0.0, 0.0, 2.0)).expect("盒子");
    assert_eq!(
        error_code(cap_boundaries(&solid, CapOptions::new(0.0))),
        "cap.tolerance"
    );
    let empty = Brep::default();
    assert_eq!(
        error_code(cap_boundaries(&empty, CapOptions::default())),
        "cap.empty"
    );
}

/* ───────────────────────── pipe 与 cap 联动 ───────────────────────── */

#[test]
fn cap_pipe_missing_cap_reattaches() {
    // 采样路径的管道有 3 张面（侧面 + 两个端盖）；去掉终点端盖后用
    // cap_boundaries 补回，体积应与补盖前一致。
    let rail = Curve::Ellipse(geom_core::EllipseCurve {
        reversed: false,
        center: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: 3.0,
        minor_radius: 2.5,
        start_angle: 0.0,
        end_angle: FRAC_PI_2,
    });
    let options = PipeOptions {
        tolerance: 1e-4,
        ..PipeOptions::default()
    };
    let pipe = pipe_curve(&rail, 0.2, &options).expect("椭圆弧管道");
    assert_eq!(pipe.faces.len(), 3);
    let volume_before = solid_volume(&pipe, 1e-9).expect("补盖前体积");
    let mut open = pipe.clone();
    remove_face_complete(&mut open, 2);
    assert_eq!(naked_edges(&open).len(), 1);
    let capped = cap_boundaries(&open, CapOptions::default()).expect("补回端盖");
    assert_watertight(&capped);
    let volume_after = solid_volume(&capped, 1e-9).expect("补盖后体积");
    assert!(
        (volume_after - volume_before).abs() <= volume_before.abs() * 1e-9,
        "补盖体积应不变：{volume_before} vs {volume_after}"
    );
}

/* ───────────────────────── 编译期覆盖：ClosedMode 变体 ───────────────────────── */

#[test]
fn closed_mode_variants_produce_valid_watertight_breps() {
    let auto_opts = PipeOptions {
        caps: true,
        radius_end: None,
        up: None,
        tolerance: 1e-6,
        closed: ClosedMode::Auto,
    };
    let rail = line(Point3::ORIGIN, point(0.0, 0.0, 1.0));
    let auto_brep = pipe_curve(&rail, 0.5, &auto_opts).expect("Auto 直线管道");
    assert_watertight(&auto_brep);
    let expected_vol = std::f64::consts::PI * 0.25 * 1.0;
    let expected_area = std::f64::consts::TAU * 0.5 * 1.0 + 2.0 * std::f64::consts::PI * 0.25;
    assert!(
        (solid_volume(&auto_brep, 1e-9).unwrap() - expected_vol).abs() <= 1e-9,
        "Auto 管道体积"
    );
    assert!(
        (solid_area(&auto_brep, 1e-9).unwrap() - expected_area).abs() <= 1e-9,
        "Auto 管道面积"
    );

    let open_opts = PipeOptions {
        closed: ClosedMode::Open,
        ..auto_opts
    };
    let open_brep = pipe_curve(&rail, 0.5, &open_opts).expect("Open 直线管道");
    assert_watertight(&open_brep);

    let closed_rail = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius: 2.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: std::f64::consts::TAU,
    });
    let closed_opts = PipeOptions {
        closed: ClosedMode::Closed,
        ..auto_opts
    };
    let torus = pipe_curve(&closed_rail, 0.5, &closed_opts).expect("Closed 圆环管道");
    assert_watertight(&torus);
    let torus_vol = 2.0 * std::f64::consts::PI * std::f64::consts::PI * 2.0 * 0.25;
    assert!(
        (solid_volume(&torus, 1e-9).unwrap() - torus_vol).abs() <= 1e-6,
        "Closed 环面体积"
    );
}

#[test]
fn sew_and_cap_degenerate_and_topology_error_cases() {
    // sew_faces：传入含零面 Brep、越界顶点拓扑、未闭合半盒。
    assert_eq!(error_code(sew_faces(&[Brep::default()], 1e-6)), "sew.empty");

    let mut bad_sew = box_faces(1.0).remove(0);
    for trim in &mut bad_sew.trims {
        trim.edge = None;
    }
    bad_sew.edges.clear();
    assert_eq!(error_code(sew_faces(&[bad_sew], 1e-6)), "sew.topology");

    // 越界 trim.edge 必须返回 sew.topology 而不是在 compact_edges_and_vertices 越界 panic。
    let mut oob_sew = box_faces(1.0).remove(0);
    oob_sew.trims[0].edge = Some(999);
    assert_eq!(error_code(sew_faces(&[oob_sew], 1e-6)), "sew.topology");

    let half_box: Vec<Brep> = box_faces(1.0).into_iter().take(3).collect();
    assert_eq!(error_code(sew_faces(&half_box, 1e-6)), "sew.not-closed");

    // cap_boundaries：缺 edge 拓扑（trim.edge=None / 越界 Some(idx)）、非流形开放边界、开放链。
    let mut bad_cap = box_faces(1.0).remove(0);
    for trim in &mut bad_cap.trims {
        trim.edge = None;
    }
    bad_cap.edges.clear();
    assert_eq!(
        error_code(cap_boundaries(&bad_cap, CapOptions::default())),
        "cap.topology"
    );

    let mut oob_cap = box_faces(1.0).remove(0);
    oob_cap.trims[0].edge = Some(999);
    assert_eq!(
        error_code(cap_boundaries(&oob_cap, CapOptions::default())),
        "cap.topology"
    );

    // 三张面共享同一条开放边 -> cap.non-manifold。
    let mut nm_brep = Brep::new(1e-6);
    let s0 = nm_brep.surfaces.len();
    nm_brep
        .surfaces
        .push(Surface::Plane(geom_core::PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        }));
    let v0 = nm_brep.vertices.len();
    nm_brep.vertices.push(geom_core::Vertex {
        point: point(0.0, 0.0, 0.0),
        tolerance: 1e-6,
    });
    let v1 = nm_brep.vertices.len();
    nm_brep.vertices.push(geom_core::Vertex {
        point: point(1.0, 0.0, 0.0),
        tolerance: 1e-6,
    });
    let c0 = nm_brep.curves.len();
    nm_brep
        .curves
        .push(line(point(0.0, 0.0, 0.0), point(1.0, 0.0, 0.0)));
    let e0 = nm_brep.edges.len();
    nm_brep.edges.push(geom_core::Edge {
        curve: c0,
        vertex_start: Some(v0),
        vertex_end: Some(v1),
        tolerance: 1e-6,
        domain: None,
    });
    for _ in 0..3 {
        let trim_idx = nm_brep.trims.len();
        nm_brep.trims.push(geom_core::Trim {
            curve_2d: None,
            curve_3d: Some(c0),
            edge: Some(e0),
            reversed: false,
            tolerance: 1e-6,
            start: None,
            end: None,
        });
        let loop_idx = nm_brep.loops.len();
        nm_brep.loops.push(geom_core::Loop {
            kind: geom_core::LoopKind::Outer,
            trims: vec![trim_idx],
        });
        nm_brep.faces.push(geom_core::Face {
            surface: s0,
            loops: vec![loop_idx],
            reversed: false,
        });
    }
    assert_eq!(
        error_code(cap_boundaries(&nm_brep, CapOptions::default())),
        "cap.non-manifold"
    );

    // 开放边未形成闭合环（单条线段边）-> cap.boundary。
    let mut open_chain = Brep::new(1e-6);
    open_chain
        .surfaces
        .push(Surface::Plane(geom_core::PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        }));
    open_chain.vertices.push(geom_core::Vertex {
        point: point(0.0, 0.0, 0.0),
        tolerance: 1e-6,
    });
    open_chain.vertices.push(geom_core::Vertex {
        point: point(1.0, 0.0, 0.0),
        tolerance: 1e-6,
    });
    open_chain
        .curves
        .push(line(point(0.0, 0.0, 0.0), point(1.0, 0.0, 0.0)));
    open_chain.edges.push(geom_core::Edge {
        curve: 0,
        vertex_start: Some(0),
        vertex_end: Some(1),
        tolerance: 1e-6,
        domain: None,
    });
    open_chain.trims.push(geom_core::Trim {
        curve_2d: None,
        curve_3d: Some(0),
        edge: Some(0),
        reversed: false,
        tolerance: 1e-6,
        start: None,
        end: None,
    });
    open_chain.loops.push(geom_core::Loop {
        kind: geom_core::LoopKind::Outer,
        trims: vec![0],
    });
    open_chain.faces.push(geom_core::Face {
        surface: 0,
        loops: vec![0],
        reversed: false,
    });
    assert_eq!(
        error_code(cap_boundaries(&open_chain, CapOptions::default())),
        "cap.boundary"
    );
}
