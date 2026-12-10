//! M5.1 一般曲面布尔测试。
//!
//! 覆盖：plane/cylinder/sphere/NURBS 混合、体积/面积对拍、`naked_edges=0` +
//! `Brep::validate`、退化/失败路径的显式错误码、质量属性工具。

use std::f64::consts::{PI, TAU};

use geom_core::brep::Brep;
use geom_core::curve::{ArcCurve, Curve};
use geom_core::math::{Point3, Vec3};
use geom_core::surface::Surface;

use crate::boolean::BooleanOp;
use crate::boolean_curved::{
    boolean_curved, difference_curved, intersection_curved, trimmed_solid_area,
    trimmed_solid_volume, union_curved, CurvedBooleanOptions,
};
use crate::planar::PlanarSolid;
use crate::test_support::{
    analytic_cylinder_brep, analytic_cylinder_brep_along, analytic_sphere_brep, assert_euler_solid,
    assert_watertight_solid, nurbs_cylinder_brep, reverse_face_loop, sphere_slices_brep,
};

/* ───────────────────────── 辅助 ───────────────────────── */

fn box_brep(min: Point3, max: Point3) -> Brep {
    PlanarSolid::box_from_corners(min, max)
        .expect("盒子平面体")
        .to_brep()
        .expect("盒子 Brep")
}

/// 相对误差断言（`relative` 为相对容差，另加 1e-9 绝对下限）。
fn assert_relative(actual: f64, expected: f64, relative: f64, label: &str) {
    let scale = expected.abs().max(1e-9);
    let error = (actual - expected).abs();
    assert!(
        error <= relative * scale.max(1.0),
        "{label}: 实际 {actual}，期望 {expected}，绝对差 {error}，相对容差 {relative}（scale {scale}）"
    );
}

fn assert_watertight(result: &crate::boolean_curved::CurvedBooleanResult) {
    assert_eq!(result.report.naked_edges, 0, "结果必须 naked_edges=0");
    assert_watertight_solid(&result.brep);
    assert_eq!(result.report.shell_count, result.brep.shells.len());
    assert!(result.report.shell_count >= 1, "结果至少 1 个 shell");
}

fn assert_empty(result: &crate::boolean_curved::CurvedBooleanResult) {
    assert!(result.report.empty, "期望空结果，实际 {:?}", result.report);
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
    assert_eq!(crate::naked_edge_count(&result.brep), 0);
    assert!(geom_ops::naked_edges(&result.brep).is_empty());
    assert_eq!(result.report.volume, 0.0);
}

/* ───────────────────────── box / analytic cylinder ───────────────────────── */

/// 盒子 [-1,1]²×[-1,2] 与半径 1.2、高 1（z∈[0,1]）的圆柱。
///
/// 解析参考：
/// - 圆盘∩正方形面积 = πr² − 4·(r²·acos(1/r) − √(r²−1))；
/// - 交集 = 该面积 × 1；并 = 12 + πr² − 交集；差 = 12 − 交集。
fn box_cylinder_case() -> (Brep, Brep, f64, f64, f64) {
    let boxb = box_brep(Point3::new(-1.0, -1.0, -1.0), Point3::new(1.0, 1.0, 2.0));
    let cylinder = analytic_cylinder_brep(1.2, 1.0);
    let r = 1.2_f64;
    let segment = r * r * (1.0 / r).acos() - (r * r - 1.0).sqrt();
    let disk = PI * r * r - 4.0 * segment;
    let intersection = disk;
    let union = 12.0 + PI * r * r - intersection;
    let difference = 12.0 - intersection;
    (boxb, cylinder, intersection, union, difference)
}

#[test]
fn box_cylinder_intersection_matches_analytic() {
    let (boxb, cylinder, expected, _, _) = box_cylinder_case();
    let result = intersection_curved(&boxb, &cylinder, &CurvedBooleanOptions::default())
        .expect("盒-圆柱交集");
    assert_watertight(&result);
    assert_relative(result.report.volume, expected, 1e-4, "交集体积");
    // 面积：两个端盖圆盘 + 4 个盒面内侧矩形 + 圆柱侧面盒内部分。
    let r = 1.2_f64;
    let half_chord = (r * r - 1.0).sqrt();
    let arc = 4.0 * ((1.0 / r).asin() - (1.0 / r).acos());
    let expected_area = 2.0 * expected + 4.0 * (2.0 * half_chord) + r * arc;
    assert_relative(result.report.area, expected_area, 1e-4, "交集面积");
    assert!(result.report.face_count >= 8, "多区域切分应产生多个面片");
}

#[test]
fn box_cylinder_union_matches_analytic() {
    let (boxb, cylinder, intersection, expected, _) = box_cylinder_case();
    let result =
        union_curved(&boxb, &cylinder, &CurvedBooleanOptions::default()).expect("盒-圆柱并集");
    assert_watertight(&result);
    assert_relative(result.report.volume, expected, 1e-4, "并集体积");
    let r = 1.2_f64;
    let half_chord = (r * r - 1.0).sqrt();
    let arc = 4.0 * ((1.0 / r).asin() - (1.0 / r).acos());
    let cylinder_area = 2.0 * PI * r + 2.0 * PI * r * r;
    let box_area = 32.0;
    let box_inside = 4.0 * (2.0 * half_chord);
    let cylinder_inside = 2.0 * intersection + r * arc;
    let expected_area = box_area - box_inside + cylinder_area - cylinder_inside;
    assert_relative(result.report.area, expected_area, 1e-4, "并集面积");
}

#[test]
fn box_cylinder_difference_matches_analytic() {
    let (boxb, cylinder, _, _, expected) = box_cylinder_case();
    let result =
        difference_curved(&boxb, &cylinder, &CurvedBooleanOptions::default()).expect("盒-圆柱差集");
    assert_watertight(&result);
    assert_relative(result.report.volume, expected, 1e-4, "差集体积");
    assert!(result.report.face_count >= 10, "差集应切出隧道 + 盒面碎片");
}

#[test]
fn cylinder_minus_box_has_four_components() {
    let (boxb, cylinder, intersection, _, _) = box_cylinder_case();
    let result =
        difference_curved(&cylinder, &boxb, &CurvedBooleanOptions::default()).expect("圆柱-盒差集");
    assert_watertight(&result);
    let expected = PI * 1.44 - intersection;
    assert_relative(result.report.volume, expected, 1e-4, "圆柱差集体积");
    // 圆柱被盒子挖穿四个侧面，剩下四块（各自独立）。
    assert_eq!(result.report.shell_count, 4, "应剩四个独立壳");
}

/* ───────────────────────── cylinder-cylinder（垂直轴交） ───────────────────────── */

#[test]
fn perpendicular_cylinders_intersection_matches_steinmetz_volume() {
    // 两根半径 0.5 的圆柱，轴线沿 Z / X 且相交，长度 2（完全覆盖 Steinmetz 体）。
    let along_z =
        analytic_cylinder_brep_along(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X, 0.5, 2.0);
    let along_x =
        analytic_cylinder_brep_along(Point3::new(-1.0, 0.0, 0.0), Vec3::X, Vec3::Y, 0.5, 2.0);
    let options = CurvedBooleanOptions::default();
    // 交线绕两张圆柱面各一整圈（跨周期接缝），交集是经典 Steinmetz 体：
    // V = 16r³/3。
    let intersection = intersection_curved(&along_z, &along_x, &options).expect("垂直圆柱交集");
    assert_watertight(&intersection);
    assert_relative(
        intersection.report.volume,
        16.0 * 0.125 / 3.0,
        1e-4,
        "Steinmetz 体积",
    );

    // 并集/差集：交线绕两张圆柱面各一整圈，接缝两侧面域必须在接缝事件处
    // 正规化（同一顶点、同一环）。修复后三种 op 都必须成功且水密。
    let single = PI * 0.25 * 2.0;
    let union = union_curved(&along_z, &along_x, &options).expect("垂直圆柱并集");
    assert_watertight(&union);
    assert_relative(
        union.report.volume,
        2.0 * single - 16.0 * 0.125 / 3.0,
        1e-4,
        "并集体积",
    );
    let difference = difference_curved(&along_z, &along_x, &options).expect("垂直圆柱差集");
    assert_watertight(&difference);
    assert_relative(
        difference.report.volume,
        single - 16.0 * 0.125 / 3.0,
        1e-4,
        "差集体积",
    );
}

/// 垂直轴交圆柱：多种半径/高度组合的并/交/差都对拍 Steinmetz 解析体积。
///
/// 两轴在原点正交、长度 `h` 都完全覆盖 `|x|≤r`（`h ≥ 2r`），因此交集是完整
/// 的 Steinmetz 双圆柱：`V∩ = 16r³/3`；单根圆柱 `V = πr²h`。
#[test]
fn perpendicular_cylinders_union_intersection_difference_match_steinmetz() {
    for &(radius, height) in &[(0.5_f64, 2.0_f64), (0.4, 2.0), (0.3, 1.5), (0.6, 3.0)] {
        assert!(height >= 2.0 * radius, "用例必须覆盖完整 Steinmetz 体");
        let along_z = analytic_cylinder_brep_along(
            Point3::new(0.0, 0.0, -0.5 * height),
            Vec3::Z,
            Vec3::X,
            radius,
            height,
        );
        let along_x = analytic_cylinder_brep_along(
            Point3::new(-0.5 * height, 0.0, 0.0),
            Vec3::X,
            Vec3::Y,
            radius,
            height,
        );
        let options = CurvedBooleanOptions::default();
        let single = PI * radius * radius * height;
        let steinmetz = 16.0 * radius.powi(3) / 3.0;

        let intersection = intersection_curved(&along_z, &along_x, &options)
            .unwrap_or_else(|error| panic!("r={radius}: 交集失败 {error}"));
        assert_watertight(&intersection);
        assert_relative(
            intersection.report.volume,
            steinmetz,
            1e-4,
            &format!("r={radius} 交集体积"),
        );

        let union = union_curved(&along_z, &along_x, &options)
            .unwrap_or_else(|error| panic!("r={radius}: 并集失败 {error}"));
        assert_watertight(&union);
        assert_relative(
            union.report.volume,
            2.0 * single - steinmetz,
            1e-4,
            &format!("r={radius} 并集体积"),
        );

        let difference = difference_curved(&along_z, &along_x, &options)
            .unwrap_or_else(|error| panic!("r={radius}: 差集失败 {error}"));
        assert_watertight(&difference);
        assert_relative(
            difference.report.volume,
            single - steinmetz,
            1e-4,
            &format!("r={radius} 差集体积"),
        );
    }
}

/* ───────────────────────── sphere / 球切片 ───────────────────────── */

#[test]
fn sphere_cap_intersection_matches_analytic() {
    let sphere = sphere_slices_brep(Point3::ORIGIN, 0.75, 0.0);
    let boxb = box_brep(Point3::new(-2.0, -2.0, 0.5), Point3::new(2.0, 2.0, 1.5));
    let result =
        intersection_curved(&sphere, &boxb, &CurvedBooleanOptions::default()).expect("球-盒交集");
    assert_watertight(&result);
    let r = 0.75_f64;
    let h = 0.25_f64;
    let cap = PI * h * h * (3.0 * r - h) / 3.0;
    assert_relative(result.report.volume, cap, 1e-4, "球冠体积");
    let cap_area = 2.0 * PI * r * h;
    let disk = PI * (r * r - 0.25);
    assert_relative(result.report.area, cap_area + disk, 1e-4, "球冠 + 圆盘面积");
}

#[test]
fn sphere_union_and_difference_match_analytic() {
    let sphere = sphere_slices_brep(Point3::ORIGIN, 0.75, 0.0);
    let boxb = box_brep(Point3::new(-2.0, -2.0, 0.5), Point3::new(2.0, 2.0, 1.5));
    let options = CurvedBooleanOptions::default();
    let r = 0.75_f64;
    let h = 0.25_f64;
    let sphere_volume = 4.0 / 3.0 * PI * r * r * r;
    let cap = PI * h * h * (3.0 * r - h) / 3.0;

    let union = union_curved(&sphere, &boxb, &options).expect("球-盒并集");
    assert_watertight(&union);
    assert_relative(
        union.report.volume,
        16.0 + sphere_volume - cap,
        1e-4,
        "并集体积",
    );

    let sphere_minus_box = difference_curved(&sphere, &boxb, &options).expect("球-盒差集");
    assert_watertight(&sphere_minus_box);
    assert_relative(
        sphere_minus_box.report.volume,
        sphere_volume - cap,
        1e-3,
        "球-盒差集体积",
    );

    let box_minus_sphere = difference_curved(&boxb, &sphere, &options).expect("盒-球差集");
    assert_watertight(&box_minus_sphere);
    assert_relative(
        box_minus_sphere.report.volume,
        16.0 - cap,
        1e-4,
        "盒-球差集体积",
    );
}

/// 球切片 phase 无关性：同一球/盒几何，球面切片经线起点 phase 只改变表示，
/// 不改变实体。修复前 phase=0.0/0.27 三个 op 都显式 `boolean.curved-non-manifold`，
/// phase=0.4 还会出现「水密但体积少了一个球冠」的静默错误；现在必须与解析值对拍。
#[test]
fn sphere_slice_boolean_is_phase_independent() {
    let center = Point3::new(0.2, 0.0, 0.0);
    let radius = 1.0_f64;
    let boxb = box_brep(Point3::new(-1.5, -1.5, -0.75), Point3::new(1.5, 1.5, 0.5));
    let options = CurvedBooleanOptions::default();

    // 解析参考：盒把球切成 z ∈ [-0.75, 0.5]，球在盒内的部分 = 球 − 两个球冠；
    // 盒体积 3×3×1.25 = 11.25。
    let sphere_volume = 4.0 / 3.0 * PI * radius.powi(3);
    let upper_cap = PI * 0.25 * (3.0 * radius - 0.5) / 3.0;
    let lower_cap = PI * 0.0625 * (3.0 * radius - 0.25) / 3.0;
    let inside = sphere_volume - upper_cap - lower_cap;
    let expected = [
        (BooleanOp::Union, 11.25 + sphere_volume - inside),
        (BooleanOp::Intersection, inside),
        (BooleanOp::Difference, upper_cap + lower_cap),
    ];

    // 0.0 / 0.27 是修复前必然失败的两个相位；0.147… 原本可用；0.4 原本
    // 水密但体积错误；0.9 覆盖一般相位。
    for phase in [0.0, 0.14711199234250705, 0.27, 0.4, 0.9] {
        let sphere = sphere_slices_brep(center, radius, phase);
        for &(op, expected_volume) in &expected {
            let result = boolean_curved(&sphere, &boxb, op, &options)
                .unwrap_or_else(|error| panic!("phase={phase} {op:?}: {error}"));
            assert_watertight(&result);
            assert_relative(
                result.report.volume,
                expected_volume,
                1e-4,
                &format!("phase={phase} {op:?} 体积"),
            );
        }
    }
}

#[test]
fn sphere_inside_box_boolean_is_trivial_but_consistent() {
    let sphere = sphere_slices_brep(Point3::new(0.5, 0.5, 0.5), 0.3, 0.0);
    let boxb = box_brep(Point3::new(-1.0, -1.0, -1.0), Point3::new(2.0, 2.0, 2.0));
    let options = CurvedBooleanOptions::default();
    let union = union_curved(&boxb, &sphere, &options).expect("内含并集");
    assert_watertight(&union);
    assert_relative(union.report.volume, 27.0, 1e-6, "并集=盒子");
    let intersection = intersection_curved(&boxb, &sphere, &options).expect("内含交集");
    assert_watertight(&intersection);
    assert_relative(
        intersection.report.volume,
        4.0 / 3.0 * PI * 0.027,
        1e-4,
        "交集=球",
    );
    let difference = difference_curved(&boxb, &sphere, &options).expect("内含差集=空腔");
    assert_watertight(&difference);
    assert_relative(
        difference.report.volume,
        27.0 - 4.0 / 3.0 * PI * 0.027,
        1e-4,
        "空腔",
    );
}

/* ───────────────────────── NURBS ───────────────────────── */

#[test]
fn nurbs_cylinder_intersection_matches_analytic() {
    let nurbs = nurbs_cylinder_brep(1.2, 1.0);
    let boxb = box_brep(Point3::new(-1.0, -1.0, -1.0), Point3::new(1.0, 1.0, 2.0));
    let result = intersection_curved(&nurbs, &boxb, &CurvedBooleanOptions::default())
        .expect("NURBS 圆柱交集");
    assert_watertight(&result);
    assert!(result.report.numeric_curves > 0, "NURBS 面应走数值 S-S");
    let (_, _, expected, _, _) = box_cylinder_case();
    assert_relative(result.report.volume, expected, 1e-3, "NURBS 交集体积");
}

#[test]
fn nurbs_cylinder_union_and_difference_match_analytic() {
    let nurbs = nurbs_cylinder_brep(1.2, 1.0);
    let boxb = box_brep(Point3::new(-1.0, -1.0, -1.0), Point3::new(1.0, 1.0, 2.0));
    let options = CurvedBooleanOptions::default();
    let (_, _, _, expected_union, _) = box_cylinder_case();
    let union = union_curved(&nurbs, &boxb, &options).expect("NURBS 并集");
    assert_watertight(&union);
    assert_relative(union.report.volume, expected_union, 1e-3, "NURBS 并集体积");
    let difference = difference_curved(&nurbs, &boxb, &options).expect("NURBS 差集");
    assert_watertight(&difference);
    // NURBS 圆柱 - 盒子 = 圆柱在盒外的部分 = πr² − 交集。
    let (_, _, expected_intersection, _, _) = box_cylinder_case();
    assert_relative(
        difference.report.volume,
        PI * 1.44 - expected_intersection,
        1e-3,
        "NURBS 差集体积",
    );
}

#[test]
fn numeric_curves_can_be_rejected_explicitly() {
    let nurbs = nurbs_cylinder_brep(1.2, 1.0);
    let boxb = box_brep(Point3::new(-1.0, -1.0, -1.0), Point3::new(1.0, 1.0, 2.0));
    let options = CurvedBooleanOptions {
        allow_numeric: false,
        ..CurvedBooleanOptions::default()
    };
    let error = intersection_curved(&nurbs, &boxb, &options).expect_err("应拒绝数值交线");
    assert_eq!(error.code, "boolean.curved-numeric");
}

/* ───────────────────────── 退化 / 失败路径 ───────────────────────── */

#[test]
fn disjoint_solids_union_keeps_two_shells_and_intersection_is_empty() {
    let first = box_brep(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0));
    let second = box_brep(Point3::new(5.0, 5.0, 5.0), Point3::new(6.0, 6.0, 6.0));
    let options = CurvedBooleanOptions::default();
    let union = union_curved(&first, &second, &options).expect("相离并集");
    assert_euler_solid(&union.brep, 0);
    assert_eq!(union.report.shell_count, 2);
    assert_relative(union.report.volume, 2.0, 1e-9, "两个单位盒体积");
    assert_relative(union.report.area, 12.0, 1e-9, "两个单位盒面积");
    let intersection = intersection_curved(&first, &second, &options).expect("相离交集");
    assert_empty(&intersection);
}

#[test]
fn coincident_surfaces_are_rejected_explicitly() {
    let first = analytic_cylinder_brep(0.5, 2.0);
    let second = analytic_cylinder_brep(0.5, 2.0);
    let error = intersection_curved(&first, &second, &CurvedBooleanOptions::default())
        .expect_err("重合圆柱面应显式拒绝");
    assert_eq!(error.code, "boolean.curved-coincident");
}

#[test]
fn tangent_sphere_and_plane_are_rejected_explicitly() {
    // 球半径 1，平面 z=1 与之相切：解析球-平面 S-S 必定给出 tangent warning 并显式拒绝。
    let sphere = sphere_slices_brep(Point3::ORIGIN, 1.0, 0.0);
    let boxb = box_brep(Point3::new(-2.0, -2.0, 1.0), Point3::new(2.0, 2.0, 2.0));
    let error = intersection_curved(&sphere, &boxb, &CurvedBooleanOptions::default())
        .expect_err("相切球面与平面必须显式拒绝");
    assert_eq!(error.code, "boolean.curved-tangent");
}

/* ───────────────────────── M6.0：带孔面输入 ───────────────────────── */

/// 带穿透圆柱孔的盒子 `[0,1]³`：孔半径 0.25、轴过 (0.5, 0.5)。
///
/// 拓扑：上下平面各 1 个 outer 方环 + 1 个内圆环；4 个侧面；内圆柱壁
/// （法向朝孔内，UV 环负面积 ⇒ 分析阶段 orientation = -1）。
fn box_with_through_hole_brep() -> Brep {
    use crate::curved::{CurvedSolidBuilder, SegmentGeom};
    use geom_core::brep::LoopKind;
    use geom_core::surface::{CylinderSurface, PlaneSurface};

    let radius = 0.25_f64;
    let mut builder = CurvedSolidBuilder::new(1e-9);
    builder.allow_single_edge_loops();
    // 顶面 z=1，外法向 +Z；外环 CCW，内孔环 CW。
    let top_square = vec![
        SegmentGeom::line(Point3::new(0.0, 0.0, 1.0), Point3::new(1.0, 0.0, 1.0)),
        SegmentGeom::line(Point3::new(1.0, 0.0, 1.0), Point3::new(1.0, 1.0, 1.0)),
        SegmentGeom::line(Point3::new(1.0, 1.0, 1.0), Point3::new(0.0, 1.0, 1.0)),
        SegmentGeom::line(Point3::new(0.0, 1.0, 1.0), Point3::new(0.0, 0.0, 1.0)),
    ];
    let top_hole = SegmentGeom::arc(
        Point3::new(0.5, 0.5, 1.0),
        radius,
        Vec3::Z,
        Vec3::X,
        TAU,
        0.0,
    )
    .expect("顶面孔圆");
    builder
        .add_face_multi(
            geom_core::Surface::Plane(PlaneSurface {
                origin: Point3::new(0.0, 0.0, 1.0),
                normal: Vec3::Z,
                x_axis: Vec3::X,
            }),
            &[
                (LoopKind::Outer, top_square),
                (LoopKind::Inner, vec![top_hole]),
            ],
            false,
            None,
        )
        .expect("顶面（带孔）");
    // 底面 z=0，外法向 -Z；外环 CW（+Z 视角），内孔环 CCW。
    let bottom_square = vec![
        SegmentGeom::line(Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)),
        SegmentGeom::line(Point3::new(0.0, 1.0, 0.0), Point3::new(1.0, 1.0, 0.0)),
        SegmentGeom::line(Point3::new(1.0, 1.0, 0.0), Point3::new(1.0, 0.0, 0.0)),
        SegmentGeom::line(Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 0.0, 0.0)),
    ];
    let bottom_hole = SegmentGeom::arc(
        Point3::new(0.5, 0.5, 0.0),
        radius,
        Vec3::Z,
        Vec3::X,
        0.0,
        TAU,
    )
    .expect("底面孔圆");
    builder
        .add_face_multi(
            geom_core::Surface::Plane(PlaneSurface {
                origin: Point3::new(0.0, 0.0, 0.0),
                normal: Vec3::new(0.0, 0.0, -1.0),
                x_axis: Vec3::X,
            }),
            &[
                (LoopKind::Outer, bottom_square),
                (LoopKind::Inner, vec![bottom_hole]),
            ],
            false,
            None,
        )
        .expect("底面（带孔）");
    // 四个侧面。
    let sides: [([Point3; 4], Point3, Vec3, Vec3); 4] = [
        (
            [
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(1.0, 1.0, 1.0),
                Point3::new(1.0, 0.0, 1.0),
            ],
            Point3::new(1.0, 0.0, 0.0),
            Vec3::X,
            Vec3::Y,
        ),
        (
            [
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(0.0, 1.0, 1.0),
                Point3::new(1.0, 1.0, 1.0),
            ],
            Point3::new(0.0, 1.0, 0.0),
            Vec3::Y,
            Vec3::Z,
        ),
        (
            [
                Point3::new(0.0, 0.0, 1.0),
                Point3::new(0.0, 1.0, 1.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(0.0, 0.0, 0.0),
            ],
            Point3::new(0.0, 0.0, 1.0),
            Vec3::new(-1.0, 0.0, 0.0),
            Vec3::Y,
        ),
        (
            [
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 1.0),
                Point3::new(0.0, 0.0, 1.0),
            ],
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::X,
        ),
    ];
    for (corners, origin, normal, x_axis) in sides {
        let segments: Vec<SegmentGeom> = (0..4)
            .map(|index| SegmentGeom::line(corners[index], corners[(index + 1) % 4]))
            .collect();
        builder
            .add_face(
                geom_core::Surface::Plane(PlaneSurface {
                    origin,
                    normal,
                    x_axis,
                }),
                &segments,
            )
            .expect("侧面");
    }
    // 内圆柱壁：法向朝孔内 ⇒ 环反向（负 UV 面积），face.reversed=false，
    // 分析阶段 orientation = -1。
    let bottom = Point3::new(0.5, 0.5, 0.0);
    let top = Point3::new(0.5, 0.5, 1.0);
    let seam_up = SegmentGeom::line(bottom + Vec3::X * radius, top + Vec3::X * radius);
    let seam_down = seam_up.reversed();
    let top_ccw = SegmentGeom::arc(top, radius, Vec3::Z, Vec3::X, 0.0, TAU).expect("孔壁顶圆");
    let bottom_cw = SegmentGeom::arc(bottom, radius, Vec3::Z, Vec3::X, TAU, 0.0).expect("孔壁底圆");
    builder
        .add_face(
            geom_core::Surface::Cylinder(CylinderSurface {
                origin: bottom,
                axis: Vec3::Z,
                x_axis: Vec3::X,
                radius,
            }),
            &[seam_up, top_ccw, seam_down, bottom_cw],
        )
        .expect("孔壁");
    builder.finish(true).expect("带孔盒子应水密")
}

fn assert_brep_measure(brep: &Brep, expected_volume: f64, expected_area: f64, label: &str) {
    let volume = trimmed_solid_volume(brep, 1e-7).expect("体积");
    let area = trimmed_solid_area(brep, 1e-7).expect("面积");
    assert_relative(volume, expected_volume, 1e-6, &format!("{label} 体积"));
    assert_relative(area, expected_area, 1e-4, &format!("{label} 面积"));
}

#[test]
fn box_with_through_hole_input_measures_analytic() {
    let brep = box_with_through_hole_brep();
    brep.validate().expect("带孔盒子 validate");
    let hole = PI * 0.25 * 0.25;
    // 体积 = 立方体 − 圆柱孔；面积 = 立方体表面 − 上下两个孔盘 + 孔壁。
    assert_brep_measure(
        &brep,
        1.0 - hole,
        6.0 - 2.0 * hole + 2.0 * PI * 0.25,
        "带孔盒子",
    );
    assert_eq!(brep.faces.len(), 7, "4 侧面 + 上下带孔面 + 孔壁");
}

#[test]
fn boolean_with_hole_faces_respects_inner_loops() {
    let holed = box_with_through_hole_brep();
    let options = CurvedBooleanOptions::default();
    // 小盒子完全落在孔（空腔）内：交集必须为空。若内环被忽略，会得到 0.04。
    let inside_hole = box_brep(Point3::new(0.4, 0.4, 0.2), Point3::new(0.6, 0.6, 0.8));
    let intersection = intersection_curved(&holed, &inside_hole, &options).expect("孔内小盒交集");
    assert!(intersection.report.empty, "孔内小盒的交集应为空");
    // 偏置盒子切孔面（不与任何输入平面共面）：x ∈ [-0.1, 0.6]，其余方向
    // 完全包住带孔盒。体积 = 0.6 − (孔圆盘 x≤0.6 的弓形面积)。
    let half = box_brep(Point3::new(-0.1, -0.1, -0.1), Point3::new(0.6, 1.1, 1.1));
    let half_intersection = intersection_curved(&holed, &half, &options).expect("偏置盒交集");
    assert_watertight(&half_intersection);
    let r = 0.25_f64;
    let offset = 0.1_f64;
    // 弦 x=0.6 在圆心右侧 0.1：小弓形是 x≥0.6 一侧，孔在保留区 x≤0.6 内的
    // 面积 = 整圆 − 小弓形。
    let small_cap = r * r * (offset / r).acos() - offset * (r * r - offset * offset).sqrt();
    let hole_inside = PI * r * r - small_cap;
    let expected = 0.6 - hole_inside;
    assert_relative(
        half_intersection.report.volume,
        expected,
        1e-4,
        "偏置盒挖孔体积",
    );
    // 用更大的圆柱把孔扩到 r=0.3（圆柱上下超出盒子，避免共面）：
    // 体积 = 1 − π·0.3²。
    let plug =
        analytic_cylinder_brep_along(Point3::new(0.5, 0.5, -0.2), Vec3::Z, Vec3::X, 0.3, 1.4);
    let opened = difference_curved(&holed, &plug, &options).expect("扩孔差集");
    assert_watertight(&opened);
    assert_relative(opened.report.volume, 1.0 - PI * 0.09, 1e-4, "扩孔后体积");
    // 孔内放一根小圆柱（同样上下超出，避免与盒面共面）：union = 带孔盒 +
    // 小圆柱（两者不相交）。
    let small =
        analytic_cylinder_brep_along(Point3::new(0.5, 0.5, -0.2), Vec3::Z, Vec3::X, 0.1, 1.4);
    let union = union_curved(&holed, &small, &options).expect("孔内小圆柱并集");
    assert_watertight(&union);
    assert_relative(
        union.report.volume,
        (1.0 - PI * 0.0625) + PI * 0.01 * 1.4,
        1e-4,
        "孔内小圆柱并集体积",
    );
    // 带孔面 + 拟合：内环输出边也应能拟合为 NURBS。
    let fit_options = CurvedBooleanOptions {
        fit_nurbs: true,
        fit_tolerance: 2e-5,
        ..CurvedBooleanOptions::default()
    };
    let fitted = intersection_curved(&holed, &half, &fit_options).expect("带孔面 NURBS 拟合");
    assert_watertight(&fitted);
    assert!(fitted.report.nurbs_edges > 0);
    assert_eq!(fitted.report.fit_failures, 0, "拟合不应有回退失败");
    assert!(fitted.report.fit_max_error <= 2e-5);
    assert_relative(fitted.report.volume, expected, 1e-4, "带孔面拟合体积");
}

/// G-3b 验收 1/2：`extrude_solid(整圆 r=1 h=3)` 的侧面是
/// `Surface::Extrusion`（此前 `boolean.curved-unsupported-surface`）。
///
/// 盒选 `[0,2]×[0.5,2]×[-1,4]`（体积 15）：**不与圆柱上下端盖共面**
/// （`box(2×2×3, 原点起)` 与 z=0/z=3 端盖共面，命中既有的
/// `boolean.curved-coincident` 显式拒绝，不是回归）。解析参考：
/// - 圆柱体积 `3π`；盒与圆柱的交集 = 高度 3 的「四分之一圆盘减去 y<a 的条带」
///   `A(a) = π/4 − ½(a√(1−a²) + asin a)`，`a = 0.5` → `3A`；
/// - 并集 = 15 + 3π − 3A；差集 = 3π − 3A。
#[test]
fn extrusion_surface_boolean_matches_analytic() {
    let circle = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius: 1.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    });
    let extruded =
        geom_ops::construct::extrude_solid(&circle, Vec3::new(0.0, 0.0, 3.0)).expect("拉伸整圆");
    let a = 0.5_f64;
    let segment_area = PI / 4.0 - 0.5 * (a * (1.0 - a * a).sqrt() + a.asin());
    let intersection = 3.0 * segment_area;
    let box_volume = 2.0 * (2.0 - a) * 5.0;
    let union = box_volume + 3.0 * PI - intersection;
    let difference = 3.0 * PI - intersection;
    let boxb = box_brep(Point3::new(0.0, a, -1.0), Point3::new(2.0, 2.0, 4.0));

    let options = CurvedBooleanOptions::default();
    let result = union_curved(&extruded, &boxb, &options).expect("拉伸圆柱并集");
    assert_watertight(&result);
    assert_relative(result.report.volume, union, 1e-6, "拉伸圆柱并集体积");
    let result = intersection_curved(&extruded, &boxb, &options).expect("拉伸圆柱交集");
    assert_watertight(&result);
    assert_relative(result.report.volume, intersection, 1e-4, "拉伸圆柱交集体积");
    let result = difference_curved(&extruded, &boxb, &options).expect("拉伸圆柱差集");
    assert_watertight(&result);
    assert_relative(result.report.volume, difference, 1e-4, "拉伸圆柱差集体积");

    // 弦高收紧后输出折线更细，并集体积误差进一步变小（不是靠放宽容差）。
    let tight = CurvedBooleanOptions {
        chord_tolerance: 1e-7,
        ..CurvedBooleanOptions::default()
    };
    let result = union_curved(&extruded, &boxb, &tight).expect("拉伸圆柱并集（细弦高）");
    assert_watertight(&result);
    assert_relative(result.report.volume, union, 5e-8, "细弦高并集体积");
}

/// G-3b 验收 3：`pipe_curve`（直线轨道）的侧面是 `Surface::Revolution`，
/// 且实体由 `revolve_solid` 压成**一张闭合旋转曲面**。布尔入口把它按母线
/// 重建为「管壁 + 平面端盖」，再精确归一化成 NURBS 走数值路径。
///
/// 几何：管 `r=0.5`、`z∈[0,3]`（体积 3π/4），盒 `[0,2]×[-1,1]×[-1,4]`（20）
/// 取到 `x≥0` 半管：交集 = 差集 = 3π/8，并集 = 20 + 3π/8。
#[test]
fn pipe_curve_revolution_boolean_matches_analytic() {
    use geom_core::curve::LineCurve;
    let rail = Curve::Line(LineCurve {
        reversed: false,
        start: Point3::ORIGIN,
        end: Point3::new(0.0, 0.0, 3.0),
    });
    let pipe = geom_ops::pipe_curve(&rail, 0.5, &geom_ops::PipeOptions::default()).expect("直管");
    assert_relative(
        trimmed_solid_volume(&pipe, 1e-6).expect("管体积"),
        0.75 * PI,
        1e-9,
        "管体积（解析 3π/4）",
    );
    let boxb = box_brep(Point3::new(0.0, -1.0, -1.0), Point3::new(2.0, 1.0, 4.0));
    let half = 0.375 * PI;
    let box_volume = 20.0;
    let options = CurvedBooleanOptions::default();
    let result = union_curved(&pipe, &boxb, &options).expect("管并集");
    assert_watertight(&result);
    assert_relative(result.report.volume, box_volume + half, 1e-4, "管并集体积");
    let result = intersection_curved(&pipe, &boxb, &options).expect("管交集");
    assert_watertight(&result);
    assert_relative(result.report.volume, half, 1e-4, "管交集体积");
    let result = difference_curved(&pipe, &boxb, &options).expect("管差集");
    assert_watertight(&result);
    assert_relative(result.report.volume, half, 1e-4, "管差集体积");
}

/// G-3b 验收 4：精确有理二次 NURBS 圆柱（4 段 90° 弧、9 控制点、权重
/// 1/√2 交替）的**接缝点**反解与质量属性。
///
/// 修复前（基线 9bb144c）：接缝邻域点 (0.99992, −0.01227, 3) 的 NURBS 反解
/// 卡在 u 的夹取端点，残差 1.11e-2 → `trimmed_solid_volume` 报
/// `boolean.curved-project`。修复后：残差 < 1e-9，体积对 3π 相对误差 ~1e-7
/// （质量属性侧 1e-9 目标受边界折线弦高校验限制，见日志）。
#[test]
fn rational_nurbs_cylinder_measure_and_seam_residual() {
    use geom_ops::UvProjector;
    let nurbs = nurbs_cylinder_brep(1.0, 3.0);
    let volume = trimmed_solid_volume(&nurbs, 1e-7).expect("有理 NURBS 圆柱体积");
    let area = trimmed_solid_area(&nurbs, 1e-7).expect("有理 NURBS 圆柱面积");
    assert_relative(volume, 3.0 * PI, 1e-6, "有理 NURBS 圆柱体积");
    assert_relative(area, 8.0 * PI, 1e-6, "有理 NURBS 圆柱面积");

    // 接缝邻域（角度 −2π/512）的严格反解残差：从接缝一侧热启动必须跨分支收敛。
    let surface = nurbs.surfaces[0].clone();
    let u_true = 1.0 - 1.0 / 512.0;
    let target = geom_nurbs::evaluate_surface(&surface, u_true, 1.0).expect("接缝邻域点");
    let mut projector = UvProjector::new(surface.clone()).expect("projector");
    let uv = projector
        .project(target, Some([0.0, 1.0]))
        .expect("接缝邻域点应能反解（不再报 boolean.curved-project）");
    let residual = geom_nurbs::evaluate_surface(&surface, uv[0], uv[1])
        .expect("回代")
        .distance_to(target);
    assert!(
        residual < 1e-9,
        "接缝邻域反解残差 {residual} 应 < 1e-9（基线实测 1.11e-2）"
    );
}

/// G-3b：拉伸曲面从「显式拒绝」变成「走数值路径真正处理」——能力白名单必须
/// 覆盖 `Surface` 的每一个变体（将来新增变体若不接入 `surface_supported`，
/// 仍会落回 `boolean.curved-unsupported-surface`）。
#[test]
fn surface_capability_gate_covers_every_kind() {
    use crate::boolean_curved::{check_surface, surface_supported};
    use geom_core::curve::LineCurve;
    use geom_core::surface::{
        ConeSurface, CylinderSurface, ExtrusionSurface, PlaneSurface, RevolutionSurface,
        SphereSurface, TorusSurface,
    };
    use geom_core::Surface;

    let line = |start: Point3, end: Point3| {
        Curve::Line(LineCurve {
            reversed: false,
            start,
            end,
        })
    };
    let all = vec![
        Surface::Plane(PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        }),
        Surface::Cylinder(CylinderSurface {
            origin: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::X,
            radius: 1.0,
        }),
        Surface::Cone(ConeSurface {
            apex: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::X,
            half_angle: 0.3,
        }),
        Surface::Sphere(SphereSurface {
            center: Point3::ORIGIN,
            radius: 1.0,
        }),
        Surface::Torus(TorusSurface {
            center: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::X,
            major_radius: 2.0,
            minor_radius: 0.5,
        }),
        Surface::Revolution(RevolutionSurface {
            curve: line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 1.0)),
            axis_origin: Point3::ORIGIN,
            axis_direction: Vec3::Z,
            u_domain: None,
            v_domain: None,
        }),
        Surface::Extrusion(ExtrusionSurface {
            profile: line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)),
            vector: Vec3::Z,
            u_domain: None,
            v_domain: None,
        }),
        crate::test_support::nurbs_cylinder_brep(1.0, 1.0).surfaces[0].clone(),
    ];
    for surface in all {
        assert!(
            surface_supported(&surface),
            "{} 曲面必须在布尔能力白名单里",
            surface.kind()
        );
        check_surface(&surface, crate::boolean_curved::SolidId::First, 0)
            .unwrap_or_else(|error| panic!("{} 曲面被拒绝：{error}", surface.kind()));
    }
}

#[test]
fn open_shell_input_is_rejected_explicitly() {
    let mut open = analytic_cylinder_brep(0.5, 1.0);
    // 去掉一个端盖：边使用次数 != 2，开壳。
    open.faces.pop();
    let other = box_brep(Point3::new(-1.0, -1.0, -1.0), Point3::new(1.0, 1.0, 1.0));
    let error = intersection_curved(&open, &other, &CurvedBooleanOptions::default())
        .expect_err("开壳应显式拒绝");
    assert_eq!(error.code, "boolean.curved-open");
}

#[test]
fn options_are_validated() {
    let first = box_brep(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0));
    let second = analytic_cylinder_brep(0.3, 1.0);
    for tolerance in [0.0, -1e-7, f64::NAN, f64::INFINITY] {
        let options = CurvedBooleanOptions {
            tolerance,
            ..CurvedBooleanOptions::default()
        };
        assert_eq!(
            union_curved(&first, &second, &options).unwrap_err().code,
            "boolean.tolerance"
        );
    }
    for offset in [0.0, -1.0, f64::NAN] {
        let options = CurvedBooleanOptions {
            classification_offset: offset,
            ..CurvedBooleanOptions::default()
        };
        let error = union_curved(&first, &second, &options).unwrap_err();
        assert_eq!(error.code, "boolean.offset");
    }
    let options = CurvedBooleanOptions {
        chord_tolerance: 0.0,
        ..CurvedBooleanOptions::default()
    };
    assert_eq!(
        union_curved(&first, &second, &options).unwrap_err().code,
        "boolean.chord"
    );
    let options = CurvedBooleanOptions {
        uv_tolerance: f64::NAN,
        ..CurvedBooleanOptions::default()
    };
    assert_eq!(
        union_curved(&first, &second, &options).unwrap_err().code,
        "boolean.uv-tolerance"
    );
}

#[test]
fn boolean_is_deterministic() {
    let (boxb, cylinder, _, _, _) = box_cylinder_case();
    let options = CurvedBooleanOptions::default();
    let first = intersection_curved(&boxb, &cylinder, &options).expect("第一次");
    let second = intersection_curved(&boxb, &cylinder, &options).expect("第二次");
    assert_eq!(first.report.face_count, second.report.face_count);
    assert_eq!(first.report.edge_count, second.report.edge_count);
    assert_eq!(
        first.report.volume.to_bits(),
        second.report.volume.to_bits()
    );
}

/* ───────────────────────── 质量属性工具 ───────────────────────── */

#[test]
fn trimmed_measure_matches_box_and_analytic_cylinder() {
    let unit = box_brep(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0));
    assert_relative(
        trimmed_solid_volume(&unit, 1e-7).expect("盒体积"),
        1.0,
        1e-9,
        "盒体积",
    );
    assert_relative(
        trimmed_solid_area(&unit, 1e-7).expect("盒面积"),
        6.0,
        1e-9,
        "盒面积",
    );

    let cylinder = analytic_cylinder_brep(1.2, 1.0);
    assert_relative(
        trimmed_solid_volume(&cylinder, 1e-7).expect("圆柱体积"),
        PI * 1.44,
        1e-6,
        "解析圆柱体积",
    );
    assert_relative(
        trimmed_solid_area(&cylinder, 1e-7).expect("圆柱面积"),
        2.0 * PI * 1.2 + 2.0 * PI * 1.44,
        1e-6,
        "解析圆柱面积",
    );

    // 球切片：体积 4/3πr³，面积 4πr²。
    let sphere = sphere_slices_brep(Point3::ORIGIN, 0.75, 0.0);
    assert_relative(
        trimmed_solid_volume(&sphere, 1e-7).expect("球体积"),
        4.0 / 3.0 * PI * 0.75_f64.powi(3),
        1e-4,
        "球切片体积",
    );
    assert_relative(
        trimmed_solid_area(&sphere, 1e-7).expect("球面积"),
        4.0 * PI * 0.75_f64.powi(2),
        1e-4,
        "球切片面积",
    );
}

/// 环面 xbox（seam 方向）回归：`torus_solid × box[-3,-3,-1]..[-1.4,3,1]`（x ≤ −1.4，
/// 正好横切拆面后的 u = π 接缝）。
///
/// 历史故障：`surfaces_to_nurbs` 忽略了部分角旋转面的 `u_range = [0, π]`，把两张半环带
/// 面都归一化成了整周 2π 周期面，导致同一条交线被重复追踪并互相求交，产生 4.6 万+
/// 事件与 6152 个微区域。修复后两张半环带面各自保持 `periodic_u = false` 的 [0, π]
/// 有界 NURBS，交集/差集均水密通过且体积对拍精确积分与守恒律。
#[test]
fn torus_seam_direction_boolean_succeeds_watertight_and_matches_volume() {
    use geom_ops::torus_solid;

    let torus = torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.5, 0.5).expect("环面");
    let box_brep = box_brep(Point3::new(-3.0, -3.0, -1.0), Point3::new(-1.4, 3.0, 1.0));
    let opts = CurvedBooleanOptions::default();

    let inter = intersection_curved(&torus, &box_brep, &opts).expect("环面 seam 方向交集应成功");
    assert_watertight(&inter);
    assert!(
        inter.report.regions <= 16,
        "区域数不应爆炸，实际 {}",
        inter.report.regions
    );
    // 独立二维数值积分参考值：V(torus(R=1.5, r=0.5) ∩ {x <= -1.4}) ≈ 0.884385
    assert_relative(inter.report.volume, 0.884385, 1e-4, "环面 seam 交集体积");

    let diff = difference_curved(&torus, &box_brep, &opts).expect("环面 seam 方向差集应成功");
    assert_watertight(&diff);
    let torus_volume = 2.0 * std::f64::consts::PI * std::f64::consts::PI * 1.5 * 0.25;
    assert_relative(
        inter.report.volume + diff.report.volume,
        torus_volume,
        1e-4,
        "环面 seam 交+差体积守恒",
    );

    let union = union_curved(&torus, &box_brep, &opts).expect("环面 seam 方向并集应成功");
    assert_watertight(&union);
    let box_volume = 1.6 * 6.0 * 2.0;
    assert_relative(
        union.report.volume,
        box_volume + torus_volume - inter.report.volume,
        1e-4,
        "环面 seam 并集容斥体积",
    );
}

/// 环面同时跨越 `u = π`（轴向接缝）与 `v = 0/2π`（内赤道接缝）的布尔回归：
/// `x <= -0.8` 同时切穿外环与内孔，验证 `refine_cut_uv` 在 `period_v` 接缝下仍水密。
#[test]
fn torus_inner_equator_seam_cross_boolean_is_watertight() {
    use geom_ops::torus_solid;

    let torus = torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.5, 0.5).expect("环面");
    let box_brep = box_brep(Point3::new(-3.0, -3.0, -1.0), Point3::new(-0.8, 3.0, 1.0));
    let opts = CurvedBooleanOptions::default();

    let inter = intersection_curved(&torus, &box_brep, &opts).expect("跨双接缝交集应成功");
    assert_watertight(&inter);
    assert!(
        inter.report.regions <= 24,
        "区域数不应爆炸，实际 {}",
        inter.report.regions
    );
    let diff = difference_curved(&torus, &box_brep, &opts).expect("跨双接缝差集应成功");
    assert_watertight(&diff);
    let torus_volume = 2.0 * std::f64::consts::PI * std::f64::consts::PI * 1.5 * 0.25;
    assert_relative(
        inter.report.volume + diff.report.volume,
        torus_volume,
        1e-4,
        "跨双接缝交+差体积守恒",
    );
}

/// 缺陷 1 回归（ybox 方向）：交集必须与操作数顺序无关。
///
/// 历史故障：`torus_solid` 放第一位时数值 S-S 把同一条交线返回成两份采样
/// 相位不同的链（原始折线 78/77 点），两链在面域图里互相求交 → 单面 7690 个
/// 候选环 → `boolean.curved-region-count`。修复后两种顺序都成功、水密，
/// 体积逐位一致且对解析参考 0.884381451101 的相对误差 ≤1e-6。
#[test]
fn torus_ybox_intersection_is_order_independent_and_matches_analytic() {
    use geom_ops::torus_solid;

    const ANALYTIC: f64 = 0.884381451101;
    let torus = torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.5, 0.5).expect("环面");
    let ybox = box_brep(Point3::new(-3.0, -3.0, -1.0), Point3::new(3.0, -1.4, 1.0));
    let opts = CurvedBooleanOptions::default();

    let box_first = intersection_curved(&ybox, &torus, &opts).expect("ybox × torus 交集应成功");
    let torus_first = intersection_curved(&torus, &ybox, &opts).expect("torus × ybox 交集应成功");
    assert_watertight(&box_first);
    assert_watertight(&torus_first);
    let difference = (box_first.report.volume - torus_first.report.volume).abs();
    assert!(
        difference <= 1e-9 * ANALYTIC,
        "两顺序体积应一致：{:.15} vs {:.15}（差 {difference:.3e}，上限 {:.3e}）",
        box_first.report.volume,
        torus_first.report.volume,
        1e-9 * ANALYTIC,
    );
    for (label, result) in [("ybox × torus", &box_first), ("torus × ybox", &torus_first)] {
        let relative = (result.report.volume - ANALYTIC).abs() / ANALYTIC;
        assert!(
            relative <= 1e-6,
            "{label}: 体积 {:.12} 对解析 {ANALYTIC} 的相对误差 {relative:.3e} 超过 1e-6",
            result.report.volume,
        );
        assert!(
            result.report.regions <= 16,
            "{label}: 区域数不应爆炸，实际 {}",
            result.report.regions
        );
    }
}

/// 缺陷 1 回归（xbox 方向）：交线横切环面拆面接缝，换顺序同样不得改变结果。
///
/// 修复前两种顺序都能跑通但体积差 4.3e-8（相对 ~5e-8）——数值 S-S 与
/// `refine_cut_uv` 的角色顺序不同导致细分点列不同。修复后逐位一致。
#[test]
fn torus_xbox_intersection_is_order_independent_and_matches_analytic() {
    use geom_ops::torus_solid;

    const ANALYTIC: f64 = 0.884381451101;
    let torus = torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.5, 0.5).expect("环面");
    let xbox = box_brep(Point3::new(-3.0, -3.0, -1.0), Point3::new(-1.4, 3.0, 1.0));
    let opts = CurvedBooleanOptions::default();

    let box_first = intersection_curved(&xbox, &torus, &opts).expect("xbox × torus 交集应成功");
    let torus_first = intersection_curved(&torus, &xbox, &opts).expect("torus × xbox 交集应成功");
    assert_watertight(&box_first);
    assert_watertight(&torus_first);
    let difference = (box_first.report.volume - torus_first.report.volume).abs();
    assert!(
        difference <= 1e-9 * ANALYTIC,
        "两顺序体积应一致：{:.15} vs {:.15}（差 {difference:.3e}，上限 {:.3e}）",
        box_first.report.volume,
        torus_first.report.volume,
        1e-9 * ANALYTIC,
    );
    for (label, result) in [("xbox × torus", &box_first), ("torus × xbox", &torus_first)] {
        let relative = (result.report.volume - ANALYTIC).abs() / ANALYTIC;
        assert!(
            relative <= 1e-6,
            "{label}: 体积 {:.12} 对解析 {ANALYTIC} 的相对误差 {relative:.3e} 超过 1e-6",
            result.report.volume,
        );
    }
}

/// 缺陷 2 回归（空结果）：盒的所有顶点到环面轴的距离都小于 `R − r`（完全在
/// 环孔内），与环面不相交 → 交集必须是空结果、体积 0（与平面体同口径），
/// 两种操作数顺序一致，而不是 `boolean.curved-non-manifold`。
#[test]
fn box_inside_torus_hole_intersection_is_empty_result() {
    use geom_ops::torus_solid;

    let torus = torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.5, 0.5).expect("环面");
    let opts = CurvedBooleanOptions::default();
    // half·√2 = 0.7071 < R − r = 1.0：整个盒子都在半径 1 的穿孔圆柱内。
    let half = 0.5;
    let hole_box = box_brep(
        Point3::new(-half, -half, -half),
        Point3::new(half, half, half),
    );
    for (label, result) in [
        ("box × torus", intersection_curved(&hole_box, &torus, &opts)),
        ("torus × box", intersection_curved(&torus, &hole_box, &opts)),
    ] {
        let result = result.unwrap_or_else(|error| panic!("{label}: 误报 {error}"));
        assert_empty(&result);
        assert_eq!(result.report.volume, 0.0, "{label}: 空结果体积必须为 0");
        assert_eq!(result.report.naked_edges, 0, "{label}: 空结果不得有裸边");
        assert_eq!(result.report.shell_count, 0, "{label}: 空结果不得有壳");
    }
}

/// 缺陷 2 回归（穿过环孔且横切管体）：盒的 y=±1.8 面横切管壁（1 < 1.8 < 2，
/// 与管面法向横截，不是相切）→ 必须算出体积、水密、与操作数顺序无关。
///
/// 独立参考：按 z 逐层求「环面圆环 × 矩形」截面积再积分，V ≈ 1.4142337
/// （见修复日志）。两条壳 = 环孔两侧各一段管体。
#[test]
fn box_through_torus_hole_cutting_tube_intersection_is_order_independent() {
    use geom_ops::torus_solid;

    const REFERENCE: f64 = 1.414233700079;
    let torus = torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.5, 0.5).expect("环面");
    let through = box_brep(Point3::new(-0.5, -1.8, -1.0), Point3::new(0.5, 1.8, 1.0));
    let opts = CurvedBooleanOptions::default();

    let box_first =
        intersection_curved(&through, &torus, &opts).expect("through × torus 交集应成功");
    let torus_first =
        intersection_curved(&torus, &through, &opts).expect("torus × through 交集应成功");
    assert_watertight(&box_first);
    assert_watertight(&torus_first);
    assert_eq!(
        box_first.report.shell_count, 2,
        "孔两侧各一段管体，共 2 个壳"
    );
    assert!(box_first.report.volume > 0.0, "真相交必须有正体积");
    let difference = (box_first.report.volume - torus_first.report.volume).abs();
    assert!(
        difference <= 1e-9 * REFERENCE,
        "两顺序体积应一致：{:.15} vs {:.15}（差 {difference:.3e}）",
        box_first.report.volume,
        torus_first.report.volume,
    );
    let relative = (box_first.report.volume - REFERENCE).abs() / REFERENCE;
    assert!(
        relative <= 1e-3,
        "穿孔交集体积 {:.12} 对独立参考 {REFERENCE} 的相对误差 {relative:.3e} 超过 1e-3",
        box_first.report.volume,
    );
}

#[test]
fn refine_cut_uv_budget_exhaustion_returns_explicit_error() {
    use crate::boolean_curved::refine_cut_uv_with_budget_for_test;
    use geom_core::surface::{CylinderSurface, PlaneSurface, Surface};

    let cylinder = Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius: 1.0,
    });
    let plane = Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
    });
    let angles = [
        0.0,
        std::f64::consts::FRAC_PI_2,
        std::f64::consts::PI,
        3.0 * std::f64::consts::FRAC_PI_2,
        std::f64::consts::TAU,
    ];
    let make_samples = || {
        let points: Vec<Point3> = angles
            .iter()
            .map(|&a| Point3::new(a.cos(), a.sin(), 0.0))
            .collect();
        let uv_cyl: Vec<[f64; 2]> = angles.iter().map(|&a| [a, 0.0]).collect();
        let uv_plane: Vec<[f64; 2]> = angles.iter().map(|&a| [a.cos(), a.sin()]).collect();
        (points, uv_cyl, uv_plane)
    };

    // 预算不足（2 次细分，5 点 = 4 段）：必须提前中止并报 boolean.curved-refine-budget，且文案写明 4 段。
    let (mut pts, mut uv1, mut uv2) = make_samples();
    let err = refine_cut_uv_with_budget_for_test(
        &cylinder, &plane, &mut pts, &mut uv1, &mut uv2, 0.1, 1e-4, 0.5, 2,
    )
    .expect_err("超预算应显式返回 boolean.curved-refine-budget");
    assert_eq!(err.code, "boolean.curved-refine-budget");
    assert!(
        err.message.contains("交线 4 段"),
        "错误信息应报告段数(4)而非点数(5)，实际：{}",
        err.message
    );

    // 预算充足时应正常加密成功。
    let (mut pts, mut uv1, mut uv2) = make_samples();
    refine_cut_uv_with_budget_for_test(
        &cylinder, &plane, &mut pts, &mut uv1, &mut uv2, 0.1, 1e-4, 0.5, 2000,
    )
    .expect("充足预算下加密应成功");
    assert!(pts.len() > 5, "加密后点数应增加，实际 {}", pts.len());
}

/// G-2 在 adv 侧的对应项：公开质量属性入口对**拓扑非法但算得出数**的 Brep 必须拒绝。
///
/// 夹具取合法解析圆柱，只把某个端盖的曲面法向翻成朝内并标 `face.reversed`
/// （不动 trim/环）——物理外法向变了，R1 判 `shell.orientation`。
#[test]
fn trimmed_measure_rejects_inconsistent_shell_orientation() {
    let mut brep = analytic_cylinder_brep(1.0, 3.0);
    let face = brep
        .faces
        .iter()
        .position(|face| {
            matches!(
                &brep.surfaces[face.surface],
                Surface::Plane(plane) if plane.normal.cross(Vec3::Z).length() <= 1e-12
            )
        })
        .expect("圆柱必须有平面端盖");
    let surface_index = brep.faces[face].surface;
    let Surface::Plane(plane) = &mut brep.surfaces[surface_index] else {
        unreachable!("上面已匹配平面");
    };
    plane.normal = -plane.normal;
    brep.faces[face].reversed = true;

    let errors = brep.validate().expect_err("该夹具必须被判非法");
    assert_eq!(
        errors.as_slice()[0].code,
        "shell.orientation",
        "非法原因应是壳定向不一致"
    );

    let volume_error = trimmed_solid_volume(&brep, 1e-7).expect_err("体积必须拒绝非法拓扑");
    assert_eq!(volume_error.code, "measure.topology");
    assert!(
        volume_error.message.contains("shell.orientation"),
        "消息要带首条校验错误码，实际：{}",
        volume_error.message
    );
    let area_error = trimmed_solid_area(&brep, 1e-7).expect_err("面积必须拒绝非法拓扑");
    assert_eq!(area_error.code, "measure.topology");

    // 合法夹具的数值不受影响。
    let valid = analytic_cylinder_brep(1.0, 3.0);
    assert_relative(
        trimmed_solid_volume(&valid, 1e-7).expect("合法圆柱体积"),
        3.0 * PI,
        1e-6,
        "合法圆柱体积不受新校验影响",
    );
    assert_relative(
        trimmed_solid_area(&valid, 1e-7).expect("合法圆柱面积"),
        8.0 * PI,
        1e-6,
        "合法圆柱面积不受新校验影响",
    );
}

#[test]
fn trimmed_measure_rejects_open_breps() {
    let mut open = analytic_cylinder_brep(0.5, 1.0);
    open.faces.pop();
    let error = trimmed_solid_volume(&open, 1e-7).expect_err("开壳不能算体积");
    assert_eq!(error.code, "measure.naked-edge");
}

/// G-3a Commit 1：`extrude_solid` / `pipe_curve` 产出的数值曲面实体
/// （`Surface::Extrusion` / `Surface::Revolution`）此前在 `UvProjector`
/// 投影阶段就报 `boolean.curved-unsupported-surface`；加了「网格播种 + 最小
/// 距离 Newton」的通用数值反解兜底后，质量属性必须与 `geom_ops` 一致。
#[test]
fn numeric_surface_breps_measure_like_geom_ops() {
    use geom_ops::construct::extrude_solid;
    use geom_ops::{pipe_curve, solid_area, solid_volume, PipeOptions};

    // extrude_solid(整圆 r=1 h=3)：V = πr²h = 3π，A = 2πrh + 2πr² = 8π。
    let circle = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius: 1.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    });
    let extruded = extrude_solid(&circle, Vec3::new(0.0, 0.0, 3.0)).expect("拉伸整圆");
    let expected_volume = PI * 3.0;
    let expected_area = 8.0 * PI;
    let volume = trimmed_solid_volume(&extruded, 1e-6).expect("拉伸整圆体积");
    let area = trimmed_solid_area(&extruded, 1e-6).expect("拉伸整圆面积");
    assert_relative(volume, expected_volume, 1e-6, "拉伸整圆体积");
    assert_relative(area, expected_area, 1e-6, "拉伸整圆面积");
    assert_relative(
        volume,
        solid_volume(&extruded, 1e-6).expect("ops 拉伸整圆体积"),
        1e-6,
        "拉伸整圆体积 vs geom_ops",
    );
    assert_relative(
        area,
        solid_area(&extruded, 1e-6).expect("ops 拉伸整圆面积"),
        1e-6,
        "拉伸整圆面积 vs geom_ops",
    );

    // extrude_solid(矩形 2×1 h=2)：V = 4，A = 2·(2·1 + 2·2 + 1·2) = 16。
    let rectangle = Curve::Polyline(geom_core::curve::PolylineCurve {
        reversed: false,
        points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(2.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
        closed: true,
    });
    let prism = extrude_solid(&rectangle, Vec3::new(0.0, 0.0, 2.0)).expect("拉伸矩形");
    let volume = trimmed_solid_volume(&prism, 1e-6).expect("拉伸矩形体积");
    let area = trimmed_solid_area(&prism, 1e-6).expect("拉伸矩形面积");
    assert_relative(volume, 4.0, 1e-6, "拉伸矩形体积");
    assert_relative(area, 16.0, 1e-6, "拉伸矩形面积");
    assert_relative(
        volume,
        solid_volume(&prism, 1e-6).expect("ops 拉伸矩形体积"),
        1e-6,
        "拉伸矩形体积 vs geom_ops",
    );
    assert_relative(
        area,
        solid_area(&prism, 1e-6).expect("ops 拉伸矩形面积"),
        1e-6,
        "拉伸矩形面积 vs geom_ops",
    );

    // pipe_curve(直线 L=2, r=0.3)：V = πr²L，A = 2πrL + 2πr²。
    let rail = Curve::Line(geom_core::curve::LineCurve {
        reversed: false,
        start: Point3::ORIGIN,
        end: Point3::new(0.0, 0.0, 2.0),
    });
    let pipe = pipe_curve(&rail, 0.3, &PipeOptions::default()).expect("直管");
    let expected_volume = PI * 0.3_f64.powi(2) * 2.0;
    let expected_area = 2.0 * PI * 0.3 * 2.0 + 2.0 * PI * 0.3_f64.powi(2);
    let volume = trimmed_solid_volume(&pipe, 1e-6).expect("直管体积");
    let area = trimmed_solid_area(&pipe, 1e-6).expect("直管面积");
    assert_relative(volume, expected_volume, 1e-6, "直管体积");
    assert_relative(area, expected_area, 1e-6, "直管面积");
    assert_relative(
        volume,
        solid_volume(&pipe, 1e-6).expect("ops 直管体积"),
        1e-6,
        "直管体积 vs geom_ops",
    );
    assert_relative(
        area,
        solid_area(&pipe, 1e-6).expect("ops 直管面积"),
        1e-6,
        "直管面积 vs geom_ops",
    );
}

/// G-3a Commit 2：手建「接缝环圆柱」——侧面只有一条闭合 seam trim（`curve_2d`
/// 全为 `None`，UV 环退化为零面积），上下盖各一条整圆。
///
/// 修复前两侧贡献都被静默算成 0：`trimmed_solid_volume = 3.141572940367112`
/// （只有两个端盖 = π）、`trimmed_solid_area = 6.283145880734224`（= 2π）。
/// 兜底改走**记录的自然域矩形**后应为 3π 与 8π。
#[test]
fn seam_ring_cylinder_uses_recorded_natural_domain_fallback() {
    use geom_core::brep::{Face, FaceAttributes, Loop, LoopKind, NaturalDomain, Shell, Trim};
    use geom_core::curve::LineCurve;
    use geom_core::surface::{CylinderSurface, PlaneSurface, Surface};

    let radius = 1.0;
    let height = 3.0;
    let origin = Point3::ORIGIN;
    let axis = Vec3::Z;
    let x_axis = Vec3::X;
    let top = origin + axis * height;
    let p0 = origin + x_axis * radius;
    let p1 = top + x_axis * radius;

    let mut brep = Brep::new(1e-7);
    brep.surfaces.push(Surface::Cylinder(CylinderSurface {
        origin,
        axis,
        x_axis,
        radius,
    }));
    brep.surfaces.push(Surface::Plane(PlaneSurface {
        origin,
        normal: -axis,
        x_axis,
    }));
    brep.surfaces.push(Surface::Plane(PlaneSurface {
        origin: top,
        normal: axis,
        x_axis,
    }));
    let circle = |center: Point3| {
        Curve::Arc(ArcCurve {
            reversed: false,
            center,
            radius,
            normal: axis,
            x_axis,
            start_angle: 0.0,
            end_angle: TAU,
        })
    };
    // 侧面 seam 是 3D 直线 p0→p1；trim 显式 start=end=p0 表示闭合环。
    brep.curves.push(Curve::Line(LineCurve {
        reversed: false,
        start: p0,
        end: p1,
    }));
    brep.curves.push(circle(origin));
    brep.curves.push(circle(top));
    let trim = |curve: usize, reversed: bool, start: Option<Point3>, end: Option<Point3>| Trim {
        curve_2d: None,
        curve_3d: Some(curve),
        edge: None,
        reversed,
        tolerance: 1e-7,
        start,
        end,
    };
    brep.trims.push(trim(0, false, Some(p0), Some(p0)));
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims: vec![0],
    });
    brep.faces.push(Face {
        surface: 0,
        loops: vec![0],
        reversed: false,
    });
    // 底盘外法向 -Z：3D 圆在平面 (u,v) 里是顺时针，trim 反向才是环方向。
    brep.trims.push(trim(1, true, None, None));
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims: vec![1],
    });
    brep.faces.push(Face {
        surface: 1,
        loops: vec![1],
        reversed: false,
    });
    brep.trims.push(trim(2, false, None, None));
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims: vec![2],
    });
    brep.faces.push(Face {
        surface: 2,
        loops: vec![2],
        reversed: false,
    });
    brep.ensure_face_attributes();
    brep.face_attributes[0] = FaceAttributes {
        natural_domain: Some(NaturalDomain::new([0.0, TAU], [0.0, height])),
        trim_history: None,
    };
    brep.shells.push(Shell {
        faces: vec![0, 1, 2],
        closed: true,
    });
    brep.flags.closed = true;
    brep.flags.solid = true;
    brep.flags.topology_complete = true;
    brep.validate().expect("接缝环圆柱 fixture 应合法");

    let volume = trimmed_solid_volume(&brep, 1e-7).expect("接缝环圆柱体积");
    let area = trimmed_solid_area(&brep, 1e-7).expect("接缝环圆柱面积");
    assert_relative(volume, 3.0 * PI, 1e-4, "接缝环圆柱体积");
    assert_relative(area, 8.0 * PI, 1e-4, "接缝环圆柱面积");
    // 侧面贡献必须真的进来（旧实现只有端盖 π / 2π）。
    assert!(
        volume > PI + 1.0,
        "侧面体积贡献不能为 0（修复前 π = {PI}，实测 {volume}）"
    );
    assert!(
        area > 2.0 * PI + 1.0,
        "侧面面积贡献不能为 0（修复前 2π，实测 {area}）"
    );
}

/// G-3a Commit 2 的第二种退化形态：球接缝环（两个半球各一条赤道接缝环、
/// 3D 弧、无 edge、记录自然域）。修复前直接报 `measure.orientation`（UV 环面积
/// 退化无法定向）；兜底后应得到整球体积/面积。
#[test]
fn sphere_seam_ring_uses_recorded_natural_domain_fallback() {
    use geom_core::brep::{Face, FaceAttributes, Loop, LoopKind, NaturalDomain, Shell, Trim};
    use geom_core::surface::{SphereSurface, Surface};

    let radius = 0.75_f64;
    let mut brep = Brep::new(1e-9);
    brep.surfaces.push(Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius,
    }));
    // [v 区间, 环方向]
    for (v, reversed) in [([0.0, PI / 2.0], false), ([-PI / 2.0, 0.0], true)] {
        let curve = brep.curves.len();
        brep.curves.push(Curve::Arc(ArcCurve {
            reversed,
            center: Point3::ORIGIN,
            radius,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: TAU,
        }));
        brep.trims.push(Trim {
            curve_2d: None,
            curve_3d: Some(curve),
            edge: None,
            reversed,
            tolerance: 1e-9,
            start: None,
            end: None,
        });
        let trim = brep.trims.len() - 1;
        brep.loops.push(Loop {
            kind: LoopKind::Outer,
            trims: vec![trim],
        });
        let loop_index = brep.loops.len() - 1;
        brep.faces.push(Face {
            surface: 0,
            loops: vec![loop_index],
            reversed: false,
        });
        brep.ensure_face_attributes();
        let face = brep.faces.len() - 1;
        brep.face_attributes[face] = FaceAttributes {
            natural_domain: Some(NaturalDomain::new([0.0, TAU], v)),
            trim_history: None,
        };
    }
    brep.shells.push(Shell {
        faces: vec![0, 1],
        closed: true,
    });
    brep.flags.closed = true;
    brep.flags.solid = true;
    brep.flags.topology_complete = true;
    brep.validate().expect("球接缝环 fixture 应合法");

    let volume = trimmed_solid_volume(&brep, 1e-7).expect("球接缝环体积");
    let area = trimmed_solid_area(&brep, 1e-7).expect("球接缝环面积");
    assert_relative(
        volume,
        4.0 / 3.0 * PI * radius.powi(3),
        1e-6,
        "球接缝环体积",
    );
    assert_relative(area, 4.0 * PI * radius.powi(2), 1e-6, "球接缝环面积");
}

#[test]
fn report_carries_operation_and_degenerate_flags() {
    let (boxb, cylinder, _, expected_union, _) = box_cylinder_case();
    let result = boolean_curved(
        &boxb,
        &cylinder,
        BooleanOp::Union,
        &CurvedBooleanOptions::default(),
    )
    .expect("并集");
    assert_watertight(&result);
    assert_eq!(result.report.op, BooleanOp::Union);
    assert!(!result.report.empty);
    assert!(result.report.cut_curves > 0);
    assert!(result.report.face_pair_intersections > 0);
    assert!(result.report.regions >= 1);
    assert_relative(result.report.volume, expected_union, 1e-4, "报告并集体积");
    assert!(result.report.area > 0.0);
}

#[test]
fn identical_solids_are_rejected_as_coincident() {
    let (boxb, _, _, _, _) = box_cylinder_case();
    let error = union_curved(&boxb, &boxb, &CurvedBooleanOptions::default())
        .expect_err("完全相同实体应显式拒绝共面");
    assert_eq!(error.code, "boolean.curved-coincident");
}

/* ───────────────────────── M6.0：球极点表示 ───────────────────────── */

#[test]
fn pole_hemisphere_sphere_is_normalized_and_matches_slices() {
    // 两个半球面（每个只有一个赤道环、边界在极点退化为一点）的整球。
    let pole_sphere = analytic_sphere_brep(0.75);
    let slice_sphere = sphere_slices_brep(Point3::ORIGIN, 0.75, 0.0);
    let boxb = box_brep(Point3::new(-2.0, -2.0, 0.5), Point3::new(2.0, 2.0, 1.5));
    let options = CurvedBooleanOptions::default();
    let r = 0.75_f64;
    let h = 0.25_f64;
    let sphere_volume = 4.0 / 3.0 * PI * r * r * r;
    let cap = PI * h * h * (3.0 * r - h) / 3.0;
    let expected = [
        (BooleanOp::Union, 16.0 + sphere_volume - cap),
        (BooleanOp::Intersection, cap),
        (BooleanOp::Difference, sphere_volume - cap),
    ];
    for (op, expected_volume) in expected {
        let from_pole = boolean_curved(&pole_sphere, &boxb, op, &options)
            .unwrap_or_else(|error| panic!("极点球 {op:?} 失败：{error}"));
        let from_slices = boolean_curved(&slice_sphere, &boxb, op, &options)
            .unwrap_or_else(|error| panic!("切片球 {op:?} 失败：{error}"));
        assert_watertight(&from_pole);
        assert_watertight(&from_slices);
        assert_relative(
            from_pole.report.volume,
            expected_volume,
            1e-4,
            &format!("极点球 {op:?} 体积"),
        );
        // 两种表示（极点退化 vs 经线切片）必须是同一几何：体积/面积一致。
        let volume_difference = (from_pole.report.volume - from_slices.report.volume).abs()
            / from_slices.report.volume.abs().max(1e-12);
        let area_difference = (from_pole.report.area - from_slices.report.area).abs()
            / from_slices.report.area.abs().max(1e-12);
        assert!(
            volume_difference < 1e-4,
            "{op:?} 极点/切片体积差 {volume_difference}"
        );
        assert!(
            area_difference < 1e-4,
            "{op:?} 极点/切片面积差 {area_difference}"
        );
        assert!(
            from_pole
                .report
                .warnings
                .iter()
                .any(|warning| warning.starts_with("pole-normalized")),
            "极点正规化必须带显式 warning：{:?}",
            from_pole.report.warnings
        );
    }
    // 反向（盒子 − 极点球）也必须正确。
    let box_minus = difference_curved(&boxb, &pole_sphere, &options).expect("盒子-极点球");
    assert_watertight(&box_minus);
    assert_relative(box_minus.report.volume, 16.0 - cap, 1e-4, "盒子-极点球体积");
}

#[test]
fn pole_sphere_without_natural_domain_errors_explicitly() {
    // 去掉自然域后，半球面的极点侧无法从几何唯一判定：必须显式报错，
    // 不能依赖切片 phase 猜。
    let mut brep = analytic_sphere_brep(0.75);
    for attributes in brep.face_attributes.iter_mut() {
        attributes.natural_domain = None;
    }
    let boxb = box_brep(Point3::new(-1.0, -1.0, -1.0), Point3::new(1.0, 1.0, 1.0));
    let error = intersection_curved(&brep, &boxb, &CurvedBooleanOptions::default())
        .expect_err("缺自然域的极点面应显式报错");
    assert_eq!(error.code, "boolean.curved-pole-domain");
}

/// 性能冒烟（release 下 `cargo test -p geom-adv --release -- --ignored m51_performance`）。
#[test]
#[ignore]
fn m51_performance_smoke() {
    use std::time::Instant;
    let (boxb, cylinder, _, _, _) = box_cylinder_case();
    let nurbs = nurbs_cylinder_brep(1.2, 1.0);
    let options = CurvedBooleanOptions::default();
    // 预热，避免首次分配/缓存冷启动。
    let _ = intersection_curved(&boxb, &cylinder, &options).expect("预热 box-cylinder");
    let _ = intersection_curved(&nurbs, &boxb, &options).expect("预热 nurbs-box");

    let start = Instant::now();
    let _ = intersection_curved(&boxb, &cylinder, &options).expect("box-cylinder");
    let box_cylinder = start.elapsed().as_secs_f64();
    let start = Instant::now();
    let _ = intersection_curved(&nurbs, &boxb, &options).expect("nurbs-box");
    let nurbs_time = start.elapsed().as_secs_f64();
    println!("M5.1 perf: box-cylinder {box_cylinder:.3}s, nurbs-box {nurbs_time:.3}s");
    let box_limit = if cfg!(debug_assertions) { 2.0 } else { 0.2 };
    let nurbs_limit = if cfg!(debug_assertions) { 20.0 } else { 2.0 };
    assert!(
        box_cylinder < box_limit,
        "box-cylinder 应 < {box_limit}s，实际 {box_cylinder:.3}s"
    );
    assert!(
        nurbs_time < nurbs_limit,
        "NURBS 对应 < {nurbs_limit}s，实际 {nurbs_time:.3}s"
    );
}

/* ───────────────────────── M6.0：任意轴/相切圆柱 ───────────────────────── */

/// 两根半径 `r`、轴线交角 `theta`、交于原点的有限圆柱，长度 `height`。
/// 解析交集体积（无限圆柱、轴相交）：`V = 16 r³ / (3 sin θ)`。
fn skew_cylinders(r: f64, height: f64, theta: f64) -> (Brep, Brep) {
    let axis_b = Vec3::new(theta.sin(), 0.0, theta.cos());
    let a = analytic_cylinder_brep_along(
        Point3::new(0.0, 0.0, -0.5 * height),
        Vec3::Z,
        Vec3::X,
        r,
        height,
    );
    let b = analytic_cylinder_brep_along(
        Point3::ORIGIN - axis_b * (0.5 * height),
        axis_b,
        Vec3::Y,
        r,
        height,
    );
    (a, b)
}

#[test]
fn skew_cylinders_union_intersection_difference_match_analytic() {
    let options = CurvedBooleanOptions::default();
    for &(radius, height, theta) in &[
        (0.5_f64, 3.0_f64, std::f64::consts::FRAC_PI_3),
        (0.4, 3.0, std::f64::consts::FRAC_PI_4),
        (0.5, 4.5, std::f64::consts::FRAC_PI_6),
    ] {
        let (a, b) = skew_cylinders(radius, height, theta);
        let single = PI * radius * radius * height;
        let steinmetz = 16.0 * radius.powi(3) / (3.0 * theta.sin());

        let intersection = intersection_curved(&a, &b, &options)
            .unwrap_or_else(|error| panic!("θ={theta}: 交集失败 {error}"));
        assert_watertight(&intersection);
        assert_relative(
            intersection.report.volume,
            steinmetz,
            1e-4,
            &format!("θ={theta}: 斜交柱交集体积"),
        );

        let union = union_curved(&a, &b, &options)
            .unwrap_or_else(|error| panic!("θ={theta}: 并集失败 {error}"));
        assert_watertight(&union);
        assert_relative(
            union.report.volume,
            2.0 * single - steinmetz,
            1e-4,
            &format!("θ={theta}: 斜交柱并集体积"),
        );

        let difference = difference_curved(&a, &b, &options)
            .unwrap_or_else(|error| panic!("θ={theta}: 差集失败 {error}"));
        assert_watertight(&difference);
        assert_relative(
            difference.report.volume,
            single - steinmetz,
            1e-4,
            &format!("θ={theta}: 斜交柱差集体积"),
        );
    }
}

#[test]
fn skew_cylinders_must_not_be_parallel_or_pinned_to_axis() {
    // 两根轴既不平行也不相交（异面）：交集必须为空，不能按「轴交于一点」
    // 的解析公式伪造交线。
    let axis_b = Vec3::new(0.5_f64.sqrt(), 0.0, 0.5_f64.sqrt());
    let a = analytic_cylinder_brep_along(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X, 0.2, 2.0);
    let b = analytic_cylinder_brep_along(
        Point3::new(2.0, 0.0, -1.0) - axis_b * 1.0,
        axis_b,
        Vec3::Y,
        0.2,
        3.0,
    );
    let options = CurvedBooleanOptions::default();
    let intersection = intersection_curved(&a, &b, &options).expect("异面圆柱交集");
    assert_empty(&intersection);
    let union = union_curved(&a, &b, &options).expect("异面圆柱并集");
    assert_eq!(union.report.shell_count, 2, "不相交圆柱并集应有两个壳");
    assert_watertight(&union);
    assert_euler_solid(&union.brep, 0);
    let expected_volume = PI * 0.2 * 0.2 * (2.0 + 3.0);
    let expected_area = 2.0 * PI * 0.2 * (2.0 + 3.0) + 4.0 * PI * 0.2 * 0.2;
    assert_relative(
        union.report.volume,
        expected_volume,
        1e-4,
        "异面圆柱并集体积",
    );
    assert_relative(union.report.area, expected_area, 1e-4, "异面圆柱并集面积");
}

/// 圆柱参数化参考轴（x_axis）只改变 u 起点，不应误报相切/改变结果。
#[test]
fn cylinder_representation_rotation_is_not_tangent_false_positive() {
    let boxb = box_brep(Point3::new(-1.0, -1.0, -1.0), Point3::new(1.0, 1.0, 2.0));
    let base = analytic_cylinder_brep(1.2, 1.0);
    let options = CurvedBooleanOptions::default();
    let expected = intersection_curved(&base, &boxb, &options)
        .expect("基准圆柱交集")
        .report
        .volume;
    for rotation in [0.3_f64, 0.9, 1.7001] {
        let (sin, cos) = rotation.sin_cos();
        let x_axis = Vec3::new(cos, sin, 0.0);
        let cylinder = analytic_cylinder_brep_along(Point3::ORIGIN, Vec3::Z, x_axis, 1.2, 1.0);
        let result = intersection_curved(&cylinder, &boxb, &options)
            .unwrap_or_else(|error| panic!("x_axis 旋转 {rotation}: 误报 {error}"));
        assert_watertight(&result);
        assert_relative(
            result.report.volume,
            expected,
            1e-6,
            &format!("x_axis 旋转 {rotation} 体积"),
        );
        assert!(
            !result
                .report
                .warnings
                .iter()
                .any(|warning| warning.starts_with("tangent")),
            "表示旋转不应产生相切 warning：{:?}",
            result.report.warnings
        );
    }
}

#[test]
fn true_tangent_sphere_and_plane_stays_explicit_across_phases() {
    // 半径 1 的球与平面 z=1 相切（无交线）。真 tangent 必须显式报错，
    // 且不能因为球切片 phase 不同而变成 Ok/静默空集。
    let boxb = box_brep(Point3::new(-2.0, -2.0, 1.0), Point3::new(2.0, 2.0, 2.0));
    let options = CurvedBooleanOptions::default();
    for phase in [0.0, 0.14711199234250705, 0.27, 0.4, 0.9] {
        let sphere = sphere_slices_brep(Point3::ORIGIN, 1.0, phase);
        for op in [
            BooleanOp::Union,
            BooleanOp::Intersection,
            BooleanOp::Difference,
        ] {
            let error = boolean_curved(&sphere, &boxb, op, &options).expect_err(&format!(
                "phase={phase} {op:?}: 相切必须显式返回 boolean.curved-tangent"
            ));
            assert_eq!(
                error.code, "boolean.curved-tangent",
                "phase={phase} {op:?}: 相切应显式 curved-tangent，实际 {error}"
            );
        }
    }
}

#[test]
fn true_tangent_cylinders_are_explicit() {
    // 两根平行圆柱半径 0.5、轴距 1.0：沿一条母线相切，无体积交集。
    let a = analytic_cylinder_brep_along(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X, 0.5, 2.0);
    let b = analytic_cylinder_brep_along(Point3::new(1.0, 0.0, -1.0), Vec3::Z, Vec3::X, 0.5, 2.0);
    let error = intersection_curved(&a, &b, &CurvedBooleanOptions::default())
        .expect_err("相切圆柱必须显式拒绝");
    assert_eq!(error.code, "boolean.curved-tangent");
}

#[test]
fn skew_cylinder_fit_output_is_nurbs() {
    let (a, b) = skew_cylinders(0.5, 3.0, std::f64::consts::FRAC_PI_3);
    let options = CurvedBooleanOptions {
        fit_nurbs: true,
        fit_tolerance: 2e-5,
        ..CurvedBooleanOptions::default()
    };
    let result = intersection_curved(&a, &b, &options).expect("斜交柱拟合交集");
    assert_watertight(&result);
    assert!(result.report.nurbs_edges > 0, "斜交柱交线应能拟合为 NURBS");
    assert!(
        result.report.nurbs_trims > 0,
        "斜交柱 trim 应能拟合为 NURBS"
    );
    assert_eq!(
        result.report.fit_failures, 0,
        "拟合不应回退失败（nurbs_edges={}, nurbs_trims={}, warnings={:?}）",
        result.report.nurbs_edges, result.report.nurbs_trims, result.report.warnings
    );
    assert!(result.report.fit_max_error <= 2e-5);
    let steinmetz = 16.0 * 0.5_f64.powi(3) / (3.0 * std::f64::consts::FRAC_PI_3.sin());
    assert_relative(result.report.volume, steinmetz, 1e-4, "斜交柱拟合体积");
}

#[test]
fn box_cylinder_fit_output_is_nurbs_with_zero_fit_failures() {
    let (boxb, cylinder, expected_intersection, _, _) = box_cylinder_case();
    let options = CurvedBooleanOptions {
        fit_nurbs: true,
        fit_tolerance: 2e-5,
        ..CurvedBooleanOptions::default()
    };
    let result = intersection_curved(&boxb, &cylinder, &options).expect("盒-柱拟合交集");
    assert_watertight(&result);
    assert!(result.report.nurbs_edges > 0);
    assert!(result.report.nurbs_trims > 0);
    assert_eq!(
        result.report.fit_failures, 0,
        "盒-柱 NURBS 拟合不应有回退失败（warnings={:?}）",
        result.report.warnings
    );
    assert!(result.report.fit_max_error <= 2e-5);
    assert_relative(
        result.report.volume,
        expected_intersection,
        1e-4,
        "盒-柱拟合体积",
    );
}

#[test]
fn inverted_solid_orientation_is_rejected_explicitly() {
    // 整体内外翻转（所有面 reversed=true）且相离：带符号体积为负，必须显式报 boolean.curved-orientation。
    let mut inverted = analytic_cylinder_brep(1.5, 2.0);
    for face in &mut inverted.faces {
        face.reversed = !face.reversed;
    }
    let tiny = box_brep(Point3::new(10.0, 10.0, 10.0), Point3::new(11.0, 11.0, 11.0));
    let error = union_curved(&inverted, &tiny, &CurvedBooleanOptions::default())
        .expect_err("整体内外翻转的结果必须显式拒绝");
    assert_eq!(error.code, "boolean.curved-orientation", "{error}");
}

#[test]
fn curved_face_reversed_flag_is_respected() {
    // 把圆柱侧面设成 face.reversed = true 并同步反向其边界环（几何同一实体）。
    let (boxb, mut cylinder, expected_intersection, _, _) = box_cylinder_case();
    cylinder.faces[0].reversed = true;
    reverse_face_loop(&mut cylinder, 0);
    cylinder
        .validate()
        .expect("反向曲面环后仍通过 Brep::validate");
    let result = intersection_curved(&boxb, &cylinder, &CurvedBooleanOptions::default())
        .expect("含 face.reversed=true 曲面的布尔应成功");
    assert_watertight(&result);
    assert_relative(
        result.report.volume,
        expected_intersection,
        1e-4,
        "reversed 曲面布尔体积",
    );
}

#[test]
fn nurbs_surface_with_fit_nurbs_matches_analytic() {
    let (_, _, expected_intersection, _, _) = box_cylinder_case();
    let nurbs = nurbs_cylinder_brep(1.2, 1.0);
    let boxb = box_brep(Point3::new(-1.0, -1.0, -1.0), Point3::new(1.0, 1.0, 2.0));
    let options = CurvedBooleanOptions {
        fit_nurbs: true,
        fit_tolerance: 2e-5,
        ..CurvedBooleanOptions::default()
    };
    let result = intersection_curved(&nurbs, &boxb, &options).expect("NURBS 曲面 + 拟合交集");
    assert_watertight(&result);
    assert!(result.report.nurbs_edges > 0);
    assert!(result.report.nurbs_trims > 0);
    assert_eq!(result.report.fit_failures, 0);
    assert!(result.report.fit_max_error <= 2e-5);
    assert!(result
        .brep
        .surfaces
        .iter()
        .any(|surface| matches!(surface, geom_core::Surface::Nurbs(_))));
    assert_relative(
        result.report.volume,
        expected_intersection,
        1e-4,
        "NURBS 曲面 + fit_nurbs 体积",
    );
}

#[test]
fn strict_mode_rejects_naked_edges_from_inconsistent_classification() {
    // 故意把 classification_offset 设得大于重叠厚度（0.6 > 0.4），使局部区域分类
    // 不自洽从而产生裸边：strict=true 必须拒绝并报 boolean.curved-non-manifold。
    let a = box_brep(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0));
    let b = analytic_cylinder_brep_along(Point3::new(1.0, 0.5, -0.2), Vec3::Z, Vec3::X, 0.4, 1.4);

    let strict_err = intersection_curved(
        &a,
        &b,
        &CurvedBooleanOptions {
            classification_offset: 0.6,
            strict: true,
            ..CurvedBooleanOptions::default()
        },
    )
    .expect_err("strict=true 应拒绝裸边非流形结果");
    assert_eq!(
        strict_err.code, "boolean.curved-non-manifold",
        "{strict_err}"
    );
}

#[test]
fn non_strict_mode_allows_naked_edges_with_warning() {
    let a = box_brep(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0));
    let b = analytic_cylinder_brep_along(Point3::new(1.0, 0.5, -0.2), Vec3::Z, Vec3::X, 0.4, 1.4);

    let non_strict = intersection_curved(
        &a,
        &b,
        &CurvedBooleanOptions {
            classification_offset: 0.6,
            strict: false,
            ..CurvedBooleanOptions::default()
        },
    )
    .expect("strict=false 应返回带 warning 的非流形结果");
    assert!(non_strict.report.naked_edges > 0);
    assert_eq!(
        crate::naked_edge_count(&non_strict.brep),
        non_strict.report.naked_edges
    );
    assert!(!non_strict.brep.flags.closed);
    assert!(!non_strict.brep.flags.solid);
    non_strict
        .brep
        .validate()
        .expect("非严格结果仍应通过核心校验");
    assert!(non_strict
        .report
        .warnings
        .iter()
        .any(|warning| warning.contains("非严格模式")));
}

/* ───────── G-3e：解析 cylinder/cone/torus 构造器 × box 布尔 ───────── */

/// G-3e 构造器产物必须能直接进 `boolean_curved`，且质量属性与 `geom_ops`
/// 的 measure 一致（trimmed_solid_* vs solid_*，相对 1e-6）。
#[test]
fn analytic_constructor_measures_agree_with_geom_ops() {
    let cylinder =
        geom_ops::cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0, 3.0).expect("解析圆柱");
    let cone = geom_ops::cone_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0, 3.0).expect("解析圆锥");
    let torus =
        geom_ops::torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.5, 0.5).expect("解析圆环");
    for (label, brep, expected_volume, expected_area) in [
        ("cylinder", &cylinder, 3.0 * PI, 8.0 * PI),
        ("cone", &cone, PI, PI * (1.0 + 10.0_f64.sqrt())),
        (
            "torus",
            &torus,
            2.0 * PI * PI * 1.5 * 0.25,
            4.0 * PI * PI * 1.5 * 0.5,
        ),
    ] {
        assert_watertight_solid(brep);
        let adv_volume = trimmed_solid_volume(brep, 1e-9).expect("adv 体积");
        let ops_volume = geom_ops::solid_volume(brep, 1e-9).expect("ops 体积");
        assert_relative(
            adv_volume,
            expected_volume,
            1e-6,
            &format!("{label} adv 体积解析值"),
        );
        assert_relative(
            ops_volume,
            adv_volume,
            1e-6,
            &format!("{label} adv/ops 体积一致"),
        );
        let adv_area = trimmed_solid_area(brep, 1e-9).expect("adv 面积");
        let ops_area = geom_ops::solid_area(brep, 1e-9).expect("ops 面积");
        assert_relative(
            adv_area,
            expected_area,
            1e-6,
            &format!("{label} adv 面积解析值"),
        );
        assert_relative(
            ops_area,
            adv_area,
            1e-6,
            &format!("{label} adv/ops 面积一致"),
        );
    }
}

/// 验收 4a：cylinder(r=1,h=3) × box[-2,-2,-2]..[0,2,5]。
///
/// 交集体积 = 圆柱被 x≤0 切掉的一半 = 3π/2；并 = 56 + 3π/2。
#[test]
fn analytic_cylinder_constructor_union_with_box_matches_analytic() {
    let cylinder =
        geom_ops::cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0, 3.0).expect("解析圆柱");
    let boxb = box_brep(Point3::new(-2.0, -2.0, -2.0), Point3::new(0.0, 2.0, 5.0));
    let options = CurvedBooleanOptions::default();

    let intersection = intersection_curved(&boxb, &cylinder, &options).expect("盒-解析圆柱交集");
    assert_watertight(&intersection);
    // 非验收项：adv 对布尔输出的质量问题按 `options.tolerance` 采样，圆柱
    // 交集体积实测相对差 2.1e-6；验收 4a 只要求并集 ≤1e-6。
    assert_relative(
        intersection.report.volume,
        1.5 * PI,
        1e-5,
        "盒-解析圆柱交集体积 3π/2",
    );

    let union = union_curved(&boxb, &cylinder, &options).expect("盒-解析圆柱并集");
    assert_watertight(&union);
    assert_relative(
        union.report.volume,
        56.0 + 1.5 * PI,
        1e-6,
        "盒-解析圆柱并集体积 56+3π/2",
    );
}

/// 验收 4b：cone(r=1,h=3) × box[-2,-2,1.5]..[2,2,4]。
///
/// 盒子只罩住圆锥顶点一侧：交 = π/8，box 体积 = 40，并 = 40 + 7π/8。
#[test]
fn analytic_cone_constructor_boolean_with_box_matches_analytic() {
    let cone = geom_ops::cone_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0, 3.0).expect("解析圆锥");
    let boxb = box_brep(Point3::new(-2.0, -2.0, 1.5), Point3::new(2.0, 2.0, 4.0));
    let options = CurvedBooleanOptions::default();

    let intersection = intersection_curved(&boxb, &cone, &options).expect("盒-解析圆锥交集");
    assert_watertight(&intersection);
    assert_relative(
        intersection.report.volume,
        PI / 8.0,
        1e-5,
        "盒-解析圆锥交集体积 π/8",
    );

    let union = union_curved(&boxb, &cone, &options).expect("盒-解析圆锥并集");
    assert_watertight(&union);
    assert_relative(
        union.report.volume,
        40.0 + 7.0 * PI / 8.0,
        1e-5,
        "盒-解析圆锥并集体积 40+7π/8",
    );
}

/// 验收 4c：torus(R=1.5,r=0.5) × box[-3,-3,-1]..[3,-1.4,1]。
///
/// G-3f：入口归一化把单张 `Surface::Torus` 按 u 拆成 N 个「u 有界 + v 周期」
/// 的环带面（同 `audit-reports/g3f-fix-log.md`），交线不再沿 v 绕满整张双周期
/// 面，平面图可以正常追踪。
/// 交集体积由柱坐标积分给出（y ≤ −1.4 的圆管部分）：
/// `V = ∫_{1.4}^{2} ρ·(π − 2asin(1.4/ρ))·2√(r²−(ρ−R0)²) dρ = 0.884381451…`，
/// 并 = 19.2 + 2π²Rr² − 交。
#[test]
fn analytic_torus_constructor_boolean_with_box_matches_analytic() {
    let torus =
        geom_ops::torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.5, 0.5).expect("解析圆环");
    let boxb = box_brep(Point3::new(-3.0, -3.0, -1.0), Point3::new(3.0, -1.4, 1.0));
    let options = CurvedBooleanOptions::default();
    let expected_intersection = 0.884_381_451_f64;
    let torus_volume = 2.0 * PI * PI * 1.5 * 0.25;

    let intersection = intersection_curved(&boxb, &torus, &options).expect("盒-解析圆环交集");
    assert_watertight(&intersection);
    assert_relative(
        intersection.report.volume,
        expected_intersection,
        1e-4,
        "盒-解析圆环交集体积 0.884381451",
    );

    let union = union_curved(&boxb, &torus, &options).expect("盒-解析圆环并集");
    assert_watertight(&union);
    assert_relative(
        union.report.volume,
        19.2 + torus_volume - expected_intersection,
        1e-4,
        "盒-解析圆环并集体积 25.717821850",
    );
}
