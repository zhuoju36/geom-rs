//! M4.3 平面体布尔测试：解析体积/面积对拍、拓扑水密、共面/包含/相离/共边
//! 退化、Brep 往返、随机盒子 fuzz 与性能。
//!
//! 断言约定：
//! - 体积用解析包含-排斥：`V(A∪B)=VA+VB−V∩`，`V(A∩B)=V∩`，`V(A−B)=VA−V∩`；
//! - 面积对拍用解析盒子面积或 `geom-ops::solid_area` 交叉校验；
//! - 每个成功结果都跑 `Brep::validate()`、`naked_edges=0`（本 crate 与
//!   `geom-ops` 两条路径）与 `solid_area` 一致性。

use geom_adv::{
    boolean, count_face_pair_lines, difference, intersection, naked_edge_count, solid_reference,
    union, AdvError, BooleanOp, BooleanOptions, BooleanResult, PlanarFace, PlanarSolid,
};
use geom_core::brep::{Brep, LoopKind};
use geom_core::curve::{Curve, PolylineCurve};
use geom_core::math::{Point3, Vec3};
use geom_core::surface::PlaneSurface;
use geom_ops::{extrude_solid, naked_edges, solid_area};

/* ───────────────────────── 构造与断言工具 ───────────────────────── */

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn box_solid(min: [f64; 3], max: [f64; 3]) -> PlanarSolid {
    PlanarSolid::box_from_corners(point(min[0], min[1], min[2]), point(max[0], max[1], max[2]))
        .expect("盒子构造应成功")
}

fn options() -> BooleanOptions {
    BooleanOptions::default()
}

fn assert_volume(result: &BooleanResult, expected: f64) {
    let tolerance = 1e-6 * expected.abs().max(1.0);
    assert!(
        (result.report.volume - expected).abs() <= tolerance,
        "体积不符：期望 {expected}，实际 {}（report={:?}）",
        result.report.volume,
        result.report
    );
}

fn assert_valid_brep(result: &BooleanResult) {
    if result.report.empty {
        result
            .brep
            .validate()
            .unwrap_or_else(|errors| panic!("空 Brep 校验失败：{errors}"));
        assert!(result.brep.faces.is_empty());
        assert!(result.brep.edges.is_empty());
        assert!(result.brep.vertices.is_empty());
        assert!(result.brep.shells.is_empty());
        assert!(!result.brep.flags.solid);
        assert_eq!(result.report.face_count, 0);
        assert_eq!(result.report.edge_count, 0);
        assert_eq!(result.report.vertex_count, 0);
        assert_eq!(result.report.shell_count, 0);
        assert_eq!(result.report.naked_edges, 0);
        assert_eq!(naked_edge_count(&result.brep), 0);
        assert!(naked_edges(&result.brep).is_empty());
        assert_eq!(result.report.volume, 0.0);
        return;
    }
    result
        .brep
        .validate()
        .unwrap_or_else(|errors| panic!("Brep 校验失败：{errors}"));
    assert!(
        result.brep.flags.closed && result.brep.flags.solid,
        "非空平面体布尔结果必须 flags.closed && flags.solid（closed={}, solid={}）",
        result.brep.flags.closed,
        result.brep.flags.solid
    );
    assert!(!result.brep.shells.is_empty());
    assert!(result.brep.shells.iter().all(|shell| shell.closed));
    assert_eq!(result.report.shell_count, result.brep.shells.len());
    assert_eq!(naked_edge_count(&result.brep), 0, "本 crate 裸边统计不为 0");
    assert!(
        naked_edges(&result.brep).is_empty(),
        "geom-ops 裸边统计不为 0"
    );
    assert_eq!(result.report.naked_edges, 0);
    assert_eq!(result.report.face_count, result.brep.faces.len());
    assert_eq!(result.report.edge_count, result.brep.edges.len());
    assert_eq!(result.report.vertex_count, result.brep.vertices.len());
    assert!(result.report.volume > 0.0);
    assert!(result.report.area > 0.0);
    for face in &result.brep.faces {
        assert_eq!(face.loops.len(), 1, "M4.3 每个碎片只有 1 个 outer 环");
        let loop_ = &result.brep.loops[face.loops[0]];
        assert_eq!(loop_.kind, LoopKind::Outer);
    }
    // 面积交叉校验：geom-ops 走 pcurve Green 积分，与碎片面积和应一致。
    let ops_area = solid_area(&result.brep, 1e-7).expect("geom-ops 面积应成功");
    assert!(
        (ops_area - result.report.area).abs() <= 1e-6 * result.report.area.max(1.0),
        "面积不一致：report={} geom-ops={ops_area}",
        result.report.area
    );
}

fn assert_empty(result: &BooleanResult) {
    assert!(result.report.empty, "期望空结果，实际 {:?}", result.report);
    assert_eq!(result.report.volume, 0.0);
    assert_eq!(result.report.naked_edges, 0);
    assert_valid_brep(result);
}

fn run(first: &PlanarSolid, second: &PlanarSolid, op: BooleanOp) -> BooleanResult {
    let result = boolean(first, second, op, &options()).expect("布尔应成功");
    assert_valid_brep(&result);
    result
}

fn analytic_overlap(a: ([f64; 3], [f64; 3]), b: ([f64; 3], [f64; 3])) -> f64 {
    let mut volume = 1.0;
    for axis in 0..3 {
        let low = a.0[axis].max(b.0[axis]);
        let high = a.1[axis].min(b.1[axis]);
        volume *= (high - low).max(0.0);
    }
    volume
}

fn box_volume(spec: ([f64; 3], [f64; 3])) -> f64 {
    (spec.1[0] - spec.0[0]) * (spec.1[1] - spec.0[1]) * (spec.1[2] - spec.0[2])
}

/* ───────────────────── 旋转盒子 / 凹多面体构造 ───────────────────── */

fn tangent_for(normal: Vec3) -> Vec3 {
    if normal.x.abs() < 0.9 {
        Vec3::X
    } else {
        Vec3::Y
    }
}

/// 绕 Z 轴旋转的盒子（在给定中心/半尺寸上旋转 `angle`）。
fn rotated_box(center: [f64; 3], half: [f64; 3], angle: f64) -> PlanarSolid {
    let (sine, cosine) = angle.sin_cos();
    let rotate = |local: [f64; 3]| -> Point3 {
        let x = local[0] * cosine - local[1] * sine;
        let y = local[0] * sine + local[1] * cosine;
        Point3::new(center[0] + x, center[1] + y, center[2] + local[2])
    };
    let rotate_vector = |vector: Vec3| -> Vec3 {
        Vec3::new(
            vector.x * cosine - vector.y * sine,
            vector.x * sine + vector.y * cosine,
            vector.z,
        )
    };
    let (hx, hy, hz) = (half[0], half[1], half[2]);
    let corners = [
        rotate([-hx, -hy, -hz]),
        rotate([hx, -hy, -hz]),
        rotate([hx, hy, -hz]),
        rotate([-hx, hy, -hz]),
        rotate([-hx, -hy, hz]),
        rotate([hx, -hy, hz]),
        rotate([hx, hy, hz]),
        rotate([-hx, hy, hz]),
    ];
    let indexed = [
        (0usize, 3usize, 2usize, 1usize, Vec3::new(0.0, 0.0, -1.0)),
        (4usize, 5usize, 6usize, 7usize, Vec3::new(0.0, 0.0, 1.0)),
        (0usize, 1usize, 5usize, 4usize, Vec3::new(0.0, -1.0, 0.0)),
        (2usize, 3usize, 7usize, 6usize, Vec3::new(0.0, 1.0, 0.0)),
        (1usize, 2usize, 6usize, 5usize, Vec3::new(1.0, 0.0, 0.0)),
        (0usize, 4usize, 7usize, 3usize, Vec3::new(-1.0, 0.0, 0.0)),
    ];
    let mut faces = Vec::with_capacity(6);
    for (a, b, c, d, normal) in indexed {
        let normal = rotate_vector(normal);
        faces.push(
            PlanarFace::new(
                PlaneSurface {
                    origin: corners[a],
                    normal,
                    x_axis: tangent_for(normal),
                },
                vec![corners[a], corners[b], corners[c], corners[d]],
            )
            .expect("旋转盒子面构造应成功"),
        );
    }
    PlanarSolid::new(faces).expect("旋转盒子应闭合")
}

/// L 形棱柱（凹多面体）：底面 L 多边形 + 6 个侧面，高 1。
fn l_prism() -> PlanarSolid {
    let profile = [
        (0.0, 0.0),
        (2.0, 0.0),
        (2.0, 1.0),
        (1.0, 1.0),
        (1.0, 2.0),
        (0.0, 2.0),
    ];
    let (bottom, top) = (0.0, 1.0);
    let mut faces = Vec::new();
    for (height, normal) in [
        (bottom, Vec3::new(0.0, 0.0, -1.0)),
        (top, Vec3::new(0.0, 0.0, 1.0)),
    ] {
        let outer: Vec<Point3> = profile
            .iter()
            .map(|(x, y)| Point3::new(*x, *y, height))
            .collect();
        faces.push(
            PlanarFace::new(
                PlaneSurface {
                    origin: Point3::new(0.0, 0.0, height),
                    normal,
                    x_axis: Vec3::X,
                },
                outer,
            )
            .expect("L 形端面构造应成功"),
        );
    }
    for index in 0..profile.len() {
        let (x0, y0) = profile[index];
        let (x1, y1) = profile[(index + 1) % profile.len()];
        let normal = Vec3::new(y1 - y0, -(x1 - x0), 0.0).normalized().unwrap();
        let outer = vec![
            Point3::new(x0, y0, bottom),
            Point3::new(x1, y1, bottom),
            Point3::new(x1, y1, top),
            Point3::new(x0, y0, top),
        ];
        faces.push(
            PlanarFace::new(
                PlaneSurface {
                    origin: Point3::new(x0, y0, bottom),
                    normal,
                    x_axis: Vec3::Z,
                },
                outer,
            )
            .expect("L 形侧面构造应成功"),
        );
    }
    PlanarSolid::new(faces).expect("L 形棱柱应闭合")
}

/* ───────────────────────── 基本组合 ───────────────────────── */

#[test]
fn overlapping_boxes_volumes_match_inclusion_exclusion() {
    let a_spec = ([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
    let b_spec = ([1.0, 1.0, 1.0], [3.0, 3.0, 3.0]);
    let a = box_solid(a_spec.0, a_spec.1);
    let b = box_solid(b_spec.0, b_spec.1);
    let overlap = analytic_overlap(a_spec, b_spec);
    assert_eq!(overlap, 1.0);

    let joined = run(&a, &b, BooleanOp::Union);
    assert_volume(&joined, 8.0 + 8.0 - overlap);
    assert_eq!(joined.report.shell_count, 1);

    let common = run(&a, &b, BooleanOp::Intersection);
    assert_volume(&common, overlap);

    let cut = run(&a, &b, BooleanOp::Difference);
    assert_volume(&cut, 8.0 - overlap);

    // 差集必须与水密/闭合一致。
    assert!(cut.brep.flags.closed && cut.brep.flags.solid);
}

#[test]
fn disjoint_boxes_union_has_two_shells_and_empty_intersection() {
    let a = box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = box_solid([2.0, 0.0, 0.0], [3.0, 1.0, 1.0]);

    let joined = run(&a, &b, BooleanOp::Union);
    assert_volume(&joined, 2.0);
    assert_eq!(joined.report.shell_count, 2);
    assert!((joined.report.area - 12.0).abs() < 1e-9);

    let common = run(&a, &b, BooleanOp::Intersection);
    assert_empty(&common);

    let cut = run(&a, &b, BooleanOp::Difference);
    assert_volume(&cut, 1.0);
    assert_eq!(cut.report.shell_count, 1);
    assert!((cut.report.area - 6.0).abs() < 1e-9);
}

#[test]
fn containment_union_intersection_and_cavity_difference() {
    let outer = box_solid([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
    let inner = box_solid([0.5, 0.5, 0.5], [1.5, 1.5, 1.5]);

    let joined = run(&outer, &inner, BooleanOp::Union);
    assert_volume(&joined, 8.0);
    assert!((joined.report.area - 24.0).abs() < 1e-9);

    let common = run(&outer, &inner, BooleanOp::Intersection);
    assert_volume(&common, 1.0);
    assert!((common.report.area - 6.0).abs() < 1e-9);

    // A 挖空 B：外表面 24 + 空腔壁 6，两个壳（外/内）。
    let cut = run(&outer, &inner, BooleanOp::Difference);
    assert_volume(&cut, 7.0);
    assert!((cut.report.area - 30.0).abs() < 1e-9);
    assert_eq!(cut.report.shell_count, 2, "空腔应形成独立内壳");
}

#[test]
fn stacked_boxes_share_face_and_remove_internal_seam() {
    let lower = box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let upper = box_solid([0.0, 0.0, 1.0], [1.0, 1.0, 2.0]);

    let joined = run(&lower, &upper, BooleanOp::Union);
    assert_volume(&joined, 2.0);
    assert!((joined.report.area - 10.0).abs() < 1e-9, "内部贴合面应删除");
    assert_eq!(joined.report.shell_count, 1);

    let common = run(&lower, &upper, BooleanOp::Intersection);
    assert_empty(&common);

    let cut = run(&lower, &upper, BooleanOp::Difference);
    assert_volume(&cut, 1.0);
    assert!((cut.report.area - 6.0).abs() < 1e-9);
}

#[test]
fn coplanar_side_by_side_boxes_dedupe_overlapping_faces() {
    // 两个 2×1×1 盒子共面并排（重叠区 1×1×1，y/z 四个面共面同向）。
    let a = box_solid([0.0, 0.0, 0.0], [2.0, 1.0, 1.0]);
    let b = box_solid([1.0, 0.0, 0.0], [3.0, 1.0, 1.0]);

    let joined = run(&a, &b, BooleanOp::Union);
    assert_volume(&joined, 3.0);
    assert!(
        (joined.report.area - 14.0).abs() < 1e-9,
        "3×1×1 盒子面积应为 14，实际 {}",
        joined.report.area
    );

    let common = run(&a, &b, BooleanOp::Intersection);
    assert_volume(&common, 1.0);
    assert!((common.report.area - 6.0).abs() < 1e-9);

    let cut = run(&a, &b, BooleanOp::Difference);
    assert_volume(&cut, 1.0);
    assert!((cut.report.area - 6.0).abs() < 1e-9);
}

#[test]
fn difference_with_three_coplanar_shared_faces() {
    // B 贴在 A 的角上（三个面共面同向）：A−B 体积 7、面积 24。
    let a = box_solid([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
    let b = box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);

    let cut = run(&a, &b, BooleanOp::Difference);
    assert_volume(&cut, 7.0);
    assert!(
        (cut.report.area - 24.0).abs() < 1e-9,
        "实际 {}",
        cut.report.area
    );
    assert_eq!(cut.report.shell_count, 1);

    let joined = run(&a, &b, BooleanOp::Union);
    assert_volume(&joined, 8.0);
    assert!((joined.report.area - 24.0).abs() < 1e-9);
}

#[test]
fn face_touching_boxes_union_is_manifold() {
    let a = box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = box_solid([1.0, 0.0, 0.0], [2.0, 1.0, 1.0]);
    let joined = run(&a, &b, BooleanOp::Union);
    assert_volume(&joined, 2.0);
    assert_eq!(joined.report.shell_count, 1);
    assert!((joined.report.area - 10.0).abs() < 1e-9);
    // 交集是零厚度 → 空结果，而不是伪造一个面。
    let common = run(&a, &b, BooleanOp::Intersection);
    assert_empty(&common);
}

#[test]
fn edge_touching_union_is_readable_non_manifold_error() {
    let a = box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    // 只共一条边：x=1 ∧ z=1，y∈[0,1]。
    let b = box_solid([1.0, 0.0, 1.0], [2.0, 1.0, 2.0]);
    let error = union(&a, &b, &options()).expect_err("共边接触的并集应报非流形");
    assert_eq!(error.code, "boolean.non-manifold", "{error}");
    assert!(error.message.contains("裸边"), "{error}");

    // 差集仍是 A（B 与 A 无体积交集），不受影响。
    let cut = run(&a, &b, BooleanOp::Difference);
    assert_volume(&cut, 1.0);
}

#[test]
fn contained_box_flush_with_one_face() {
    // B 在 A 内，且一个面与 A 的 x=0 面共面（不是角部，差异形成盲腔）。
    let a = box_solid([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
    let b = box_solid([0.0, 0.5, 0.5], [1.0, 1.5, 1.5]);

    let joined = run(&a, &b, BooleanOp::Union);
    assert_volume(&joined, 8.0);
    assert!(
        (joined.report.area - 24.0).abs() < 1e-9,
        "实际 {}",
        joined.report.area
    );
    assert_eq!(joined.report.shell_count, 1);

    let common = run(&a, &b, BooleanOp::Intersection);
    assert_volume(&common, 1.0);
    assert!((common.report.area - 6.0).abs() < 1e-9);

    let cut = run(&a, &b, BooleanOp::Difference);
    assert_volume(&cut, 7.0);
    // 边界 = A 的 24 − B 的共面端面 1 + B 的 5 个内壁面 5。
    assert!(
        (cut.report.area - 28.0).abs() < 1e-9,
        "实际 {}",
        cut.report.area
    );
    assert_eq!(cut.report.shell_count, 1, "盲腔与外部连通，应为 1 个壳");
}

/* ───────────────────────── 退化与错误路径 ───────────────────────── */

#[test]
fn invalid_options_are_rejected() {
    let a = box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = box_solid([0.5, 0.5, 0.5], [1.5, 1.5, 1.5]);
    let error = boolean(
        &a,
        &b,
        BooleanOp::Union,
        &BooleanOptions {
            tolerance: 0.0,
            ..options()
        },
    )
    .unwrap_err();
    assert_eq!(error.code, "boolean.tolerance");

    let error = boolean(
        &a,
        &b,
        BooleanOp::Union,
        &BooleanOptions {
            classification_offset: f64::NAN,
            ..options()
        },
    )
    .unwrap_err();
    assert_eq!(error.code, "boolean.offset");
}

#[test]
fn open_solid_is_rejected_at_construction() {
    let faces = box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]).faces().to_vec();
    let error = PlanarSolid::new(faces[..5].to_vec()).unwrap_err();
    assert_eq!(error.code, "solid.not-closed", "{error}");
}

#[test]
fn degenerate_face_is_rejected() {
    // 共线点 → 面积退化。
    let plane = PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
    };
    let error = PlanarFace::new(
        plane,
        vec![
            point(0.0, 0.0, 0.0),
            point(1.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
        ],
    )
    .unwrap_err();
    assert_eq!(error.code, "planar.degenerate-face", "{error}");

    // 自交（蝴蝶结）→ 耳切面积和对不上。
    let plane = PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
    };
    let error = PlanarFace::new(
        plane,
        vec![
            point(0.0, 0.0, 0.0),
            point(1.0, 1.0, 0.0),
            point(1.0, 0.0, 0.0),
            point(0.0, 1.0, 0.0),
        ],
    )
    .unwrap_err();
    assert!(
        error.code == "planar.self-intersection"
            || error.code == "planar.triangulation"
            || error.code == "planar.degenerate-face",
        "{error}"
    );
}

#[test]
fn inward_oriented_box_is_auto_reoriented() {
    let outward = box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let inward_faces: Vec<PlanarFace> = outward
        .faces()
        .iter()
        .map(|face| PlanarFace {
            plane: PlaneSurface {
                origin: face.plane.origin,
                normal: -face.plane.normal,
                x_axis: face.plane.x_axis,
            },
            outer: face.outer.clone(),
        })
        .collect();
    let inward = PlanarSolid::new(inward_faces).expect("整体翻面应成功");
    assert!((inward.volume() - 1.0).abs() < 1e-12);
    assert!((inward.area() - 6.0).abs() < 1e-12);
}

/* ───────────────────────── Brep 往返与回退 ───────────────────────── */

#[test]
fn planar_solid_brep_round_trip() {
    let solid = box_solid([-1.0, 0.5, 2.0], [1.0, 2.5, 3.0]);
    let brep = solid.to_brep().expect("装配 Brep 应成功");
    brep.validate().expect("装配出的 Brep 应通过校验");
    assert_eq!(naked_edge_count(&brep), 0);
    let parsed = PlanarSolid::from_brep(&brep).expect("从 Brep 提取平面体应成功");
    assert!((parsed.volume() - solid.volume()).abs() < 1e-12);
    assert!((parsed.area() - solid.area()).abs() < 1e-12);
    assert_eq!(parsed.faces().len(), solid.faces().len());
    // 再装配一次，拓扑统计应稳定。
    let second = parsed.to_brep().expect("二次装配应成功");
    assert_eq!(second.faces.len(), brep.faces.len());
    assert_eq!(second.edges.len(), brep.edges.len());
}

#[test]
fn from_brep_rejects_curved_and_inner_loops() {
    let profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(1.0, 0.0, 0.0),
            point(1.0, 1.0, 0.0),
            point(0.0, 1.0, 0.0),
        ],
        closed: true,
    });
    let extruded = extrude_solid(&profile, Vec3::Z).expect("拉伸实体应成功");
    let error = PlanarSolid::from_brep(&extruded).unwrap_err();
    assert_eq!(error.code, "planar.unsupported", "{error}");
    assert!(error.message.contains("extrusion"), "{error}");
}

/* ───────────────────────── 旋转/凹多面体 ───────────────────────── */

#[test]
fn rotated_boxes_preserve_inclusion_exclusion_invariants() {
    let a = rotated_box([0.0, 0.0, 0.0], [1.0, 0.5, 0.7], 0.0);
    let b = rotated_box(
        [0.6, 0.3, 0.2],
        [0.8, 0.6, 0.5],
        std::f64::consts::FRAC_PI_6,
    );
    let (volume_a, volume_b) = (a.volume(), b.volume());
    let joined = run(&a, &b, BooleanOp::Union);
    let common = run(&a, &b, BooleanOp::Intersection);
    let cut = run(&a, &b, BooleanOp::Difference);

    let scale = (volume_a + volume_b).max(1.0);
    assert!(
        (joined.report.volume + common.report.volume - (volume_a + volume_b)).abs() <= 1e-6 * scale,
        "并+交 != A+B：{} + {} vs {volume_a}+{volume_b}",
        joined.report.volume,
        common.report.volume
    );
    assert!(
        (cut.report.volume - (volume_a - common.report.volume)).abs() <= 1e-6 * scale,
        "差 != A - 交"
    );
    // 无共面表面时：area(A)+area(B) = area(并)+area(交)。
    let area_scale = (a.area() + b.area()).max(1.0);
    assert!(
        (joined.report.area + common.report.area - (a.area() + b.area())).abs()
            <= 1e-6 * area_scale,
        "面积恒等式不成立：{} + {} vs {}",
        joined.report.area,
        common.report.area,
        a.area() + b.area()
    );
    assert!(common.report.volume > 0.0 && common.report.volume < volume_a.min(volume_b));
    // 交集是凸多面体：用 M4.2 的独立体积积分交叉校验。
    let ops_volume = geom_ops::solid_volume(&common.brep, 1e-7).expect("geom-ops 体积应成功");
    assert!(
        (ops_volume - common.report.volume).abs() <= 1e-6 * common.report.volume.max(1.0),
        "geom-ops 体积 {ops_volume} vs report {}",
        common.report.volume
    );
}

#[test]
fn concave_l_prism_boolean_matches_analytic_volumes() {
    let l_shape = l_prism();
    assert!((l_shape.volume() - 3.0).abs() < 1e-12);
    assert!((l_shape.area() - 14.0).abs() < 1e-12);
    // B 只与 L 的下臂相交：x 重叠 1、y/z 各 0.5 → 交 0.25。
    let b = box_solid([1.0, 0.25, 0.25], [2.5, 0.75, 0.75]);
    let (volume_a, volume_b) = (3.0, 0.375);

    let joined = run(&l_shape, &b, BooleanOp::Union);
    assert_volume(&joined, volume_a + volume_b - 0.25);
    let common = run(&l_shape, &b, BooleanOp::Intersection);
    assert_volume(&common, 0.25);
    let cut = run(&l_shape, &b, BooleanOp::Difference);
    assert_volume(&cut, volume_a - 0.25);
    // 交集是盒子，用 geom-ops 独立体积积分交叉校验。
    let ops_volume = geom_ops::solid_volume(&common.brep, 1e-7).expect("geom-ops 体积应成功");
    assert!((ops_volume - 0.25).abs() < 1e-9);
}

#[test]
fn boolean_output_can_round_trip_through_planar_solid() {
    let a = box_solid([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
    let b = box_solid([1.0, 1.0, 1.0], [3.0, 3.0, 3.0]);
    let joined = run(&a, &b, BooleanOp::Union);
    let reparsed = PlanarSolid::from_brep(&joined.brep).expect("布尔结果应能提取为平面体");
    assert!((reparsed.volume() - joined.report.volume).abs() < 1e-9);
    assert!((reparsed.area() - joined.report.area).abs() < 1e-9);
    // 再装配回 Brep，仍然水密。
    let rebuilt = reparsed.to_brep().expect("二次装配应成功");
    rebuilt.validate().expect("二次装配 Brep 应通过校验");
    assert_eq!(naked_edge_count(&rebuilt), 0);
}

/* ───────────────────────── 同体/非严格/辅助 API ───────────────────────── */

#[test]
fn boolean_with_identical_solids() {
    let a = box_solid([0.0, 0.0, 0.0], [2.0, 1.0, 1.5]);
    let same = box_solid([0.0, 0.0, 0.0], [2.0, 1.0, 1.5]);
    let joined = run(&a, &same, BooleanOp::Union);
    assert_volume(&joined, 3.0);
    assert!((joined.report.area - a.area()).abs() < 1e-9);
    assert_eq!(joined.report.shell_count, 1);

    let common = run(&a, &same, BooleanOp::Intersection);
    assert_volume(&common, 3.0);
    assert!((common.report.area - a.area()).abs() < 1e-9);

    let cut = run(&a, &same, BooleanOp::Difference);
    assert_empty(&cut);
}

#[test]
fn non_strict_mode_reports_naked_edges_instead_of_error() {
    let a = box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = box_solid([1.0, 0.0, 1.0], [2.0, 1.0, 2.0]);
    let result = boolean(
        &a,
        &b,
        BooleanOp::Union,
        &BooleanOptions {
            strict: false,
            ..options()
        },
    )
    .expect("非严格模式应返回结果而不是错误");
    assert!(result.report.naked_edges > 0, "{:?}", result.report);
    assert!(!result.brep.flags.closed);
    assert!(!result.brep.flags.solid);
    result
        .brep
        .validate()
        .expect("非严格结果的 flags/shells 仍应满足核心校验");
    assert!(!result.report.warnings.is_empty());
}

#[test]
fn helper_functions_match_report() {
    let a = box_solid([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
    let b = box_solid([1.0, 1.0, 1.0], [3.0, 3.0, 3.0]);
    let result = run(&a, &b, BooleanOp::Union);
    assert_eq!(
        count_face_pair_lines(&a, &b, 1e-7).unwrap(),
        result.report.face_pair_intersections
    );
    assert_eq!(solid_reference(&a), Some(point(1.0, 1.0, 1.0)));
    assert_eq!(naked_edge_count(&result.brep), 0);
    assert!(
        result.report.warnings.is_empty(),
        "非共面严格并集不应产生 warning：{:?}",
        result.report.warnings
    );

    // 共面贴合时报告必须带 coincident warning，且 face_pair_intersections 与诊断函数一致。
    let left = box_solid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let right = box_solid([1.0, 0.0, 0.0], [2.0, 1.0, 1.0]);
    let coplanar = run(&left, &right, BooleanOp::Union);
    assert_eq!(
        count_face_pair_lines(&left, &right, 1e-7).unwrap(),
        coplanar.report.face_pair_intersections
    );
    assert!(
        coplanar
            .report
            .warnings
            .iter()
            .any(|warning| warning.starts_with("coincident:")),
        "共面贴合并集应产生 coincident warning：{:?}",
        coplanar.report.warnings
    );
}

#[test]
fn swapping_boolean_operands_stays_watertight_and_non_commutative_for_difference() {
    let a = box_solid([0.0, 0.0, 0.0], [2.0, 1.0, 1.0]);
    let b = box_solid([0.5, 0.25, 0.25], [1.5, 0.75, 0.75]); // 完全在 A 内
    let ab = run(&a, &b, BooleanOp::Difference);
    assert_volume(&ab, 2.0 - 0.25);
    let ba = run(&b, &a, BooleanOp::Difference);
    assert_empty(&ba);
    let joined_ab = run(&a, &b, BooleanOp::Union);
    let joined_ba = run(&b, &a, BooleanOp::Union);
    assert!((joined_ab.report.volume - joined_ba.report.volume).abs() < 1e-12);
    let common_ab = run(&a, &b, BooleanOp::Intersection);
    let common_ba = run(&b, &a, BooleanOp::Intersection);
    assert_volume(&common_ab, 0.25);
    assert!((common_ab.report.volume - common_ba.report.volume).abs() < 1e-12);
}

/* ───────────────────────── 随机 fuzz ───────────────────────── */

struct Lcg {
    state: u64,
}

impl Lcg {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next(&mut self) -> f64 {
        self.state = self
            .state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.state >> 11) as f64) / ((1u64 << 53) as f64)
    }

    fn range(&mut self, low: f64, high: f64) -> f64 {
        low + (high - low) * self.next()
    }
}

fn random_box(rng: &mut Lcg) -> ([f64; 3], [f64; 3]) {
    let mut min = [0.0; 3];
    let mut max = [0.0; 3];
    for axis in 0..3 {
        min[axis] = rng.range(-2.0, 2.0);
        let size = rng.range(0.05, 1.5);
        max[axis] = min[axis] + size;
    }
    (min, max)
}

#[test]
fn random_box_fuzz_volumes_watertight_no_panic() {
    let mut rng = Lcg::new(0x5eed_1234_5678_9abc);
    let cases = 120;
    for case in 0..cases {
        let a_spec = random_box(&mut rng);
        let b_spec = random_box(&mut rng);
        let a = box_solid(a_spec.0, a_spec.1);
        let b = box_solid(b_spec.0, b_spec.1);
        let overlap = analytic_overlap(a_spec, b_spec);
        let expected = [
            (
                BooleanOp::Union,
                box_volume(a_spec) + box_volume(b_spec) - overlap,
            ),
            (BooleanOp::Intersection, overlap),
            (BooleanOp::Difference, box_volume(a_spec) - overlap),
        ];
        for (op, volume) in expected {
            let result = boolean(&a, &b, op, &options())
                .unwrap_or_else(|error| panic!("case {case} {op:?} 失败：{error}"));
            assert_valid_brep(&result);
            assert!(
                (result.report.volume - volume).abs() <= 1e-6 * volume.max(1.0),
                "case {case} {op:?}: 期望体积 {volume}，实际 {}（{:?}）",
                result.report.volume,
                result.report
            );
            if volume <= 0.0 {
                assert!(result.report.empty, "case {case} {op:?} 应空但非空");
            } else {
                assert!(!result.report.empty, "case {case} {op:?} 不应为空");
            }
        }
    }
}

#[test]
fn discrete_box_grid_covers_coplanar_contacts() {
    // A 固定为 [0,2]^3；B 为 1^3 盒子，偏移取 {-1,0,1,2}，覆盖共面/共边/共点。
    let a_spec = ([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
    let a = box_solid(a_spec.0, a_spec.1);
    let offsets = [-1.0, 0.0, 1.0, 2.0];
    let mut executed = 0usize;
    for &dx in &offsets {
        for &dy in &offsets {
            for &dz in &offsets {
                let b_spec = ([dx, dy, dz], [dx + 1.0, dy + 1.0, dz + 1.0]);
                let b = box_solid(b_spec.0, b_spec.1);
                let overlap = analytic_overlap(a_spec, b_spec);
                executed += 1;
                // 差集：体积 = VA − 重叠；B 在 A 外部时结果就是 A。
                let cut = run(&a, &b, BooleanOp::Difference);
                assert_volume(&cut, 8.0 - overlap);
                // 交集：无体积重叠 → 空。
                let common = run(&a, &b, BooleanOp::Intersection);
                if overlap > 0.0 {
                    assert_volume(&common, overlap);
                } else {
                    assert_empty(&common);
                }
                // 并集：有体积重叠/面接触/点接触 → 成功；共边接触 → 非流形错误。
                // （点接触输出两个共享顶点的壳，不共享边，naked_edges 仍为 0。）
                let touching_axes = (0..3)
                    .filter(|axis| {
                        let low = a_spec.0[*axis].max(b_spec.0[*axis]);
                        let high = a_spec.1[*axis].min(b_spec.1[*axis]);
                        (high - low).abs() <= 1e-12
                    })
                    .count();
                match union(&a, &b, &options()) {
                    Ok(joined) => {
                        assert_valid_brep(&joined);
                        assert_volume(&joined, 8.0 + 1.0 - overlap);
                        assert!(
                            overlap > 0.0 || touching_axes != 2,
                            "共边接触不应成功输出：dx={dx} dy={dy} dz={dz}"
                        );
                    }
                    Err(error) => {
                        assert_eq!(error.code, "boolean.non-manifold", "{error}");
                        assert!(
                            overlap == 0.0 && touching_axes == 2,
                            "只有共边接触才允许非流形错误：dx={dx} dy={dy} dz={dz}，{error}"
                        );
                    }
                }
            }
        }
    }
    assert_eq!(executed, 64);
}

/* ───────────────────────── 性能 ───────────────────────── */

#[test]
fn overlapping_box_boolean_is_fast() {
    let a = box_solid([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
    let b = box_solid([1.0, 1.0, 1.0], [3.0, 3.0, 3.0]);
    // 预热（避免首次分配/分支预测偏差）。
    let _ = union(&a, &b, &options()).unwrap();
    let iterations = 20;
    let start = std::time::Instant::now();
    for _ in 0..iterations {
        let _ = union(&a, &b, &options()).unwrap();
    }
    let per_call = start.elapsed().as_secs_f64() * 1000.0 / iterations as f64;
    // debug 构建放宽；release 目标 < 10 ms（报告里给出实测值）。
    let threshold = if cfg!(debug_assertions) { 100.0 } else { 10.0 };
    assert!(
        per_call < threshold,
        "box-box union 平均 {per_call:.3} ms，超过 {threshold} ms"
    );
    println!(
        "box-box union: {per_call:.3} ms/call（{} 次平均）",
        iterations
    );
}

#[test]
fn convenience_wrappers_match_boolean() {
    let a = box_solid([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
    let b = box_solid([1.0, 0.0, 0.0], [3.0, 1.0, 1.0]);
    let direct = boolean(&a, &b, BooleanOp::Union, &options()).unwrap();
    let wrapped = union(&a, &b, &options()).unwrap();
    assert_eq!(direct.report, wrapped.report);
    let direct = difference(&a, &b, &options()).unwrap();
    assert_eq!(direct.report.op, BooleanOp::Difference);
    let direct = intersection(&a, &b, &options()).unwrap();
    assert_eq!(direct.report.op, BooleanOp::Intersection);
}

#[test]
fn readable_error_from_adv_error_display() {
    let error = AdvError::new("boolean.test", "可读消息");
    assert!(error.to_string().contains("boolean.test"));
    assert!(error.to_string().contains("可读消息"));
    let _: Brep = Brep::default();
}
