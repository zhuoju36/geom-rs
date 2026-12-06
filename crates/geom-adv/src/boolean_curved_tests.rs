//! M5.1 一般曲面布尔测试。
//!
//! 覆盖：plane/cylinder/sphere/NURBS 混合、体积/面积对拍、`naked_edges=0` +
//! `Brep::validate`、退化/失败路径的显式错误码、质量属性工具。

use std::f64::consts::{PI, TAU};

use geom_core::brep::Brep;
use geom_core::curve::{ArcCurve, Curve};
use geom_core::math::{Point3, Vec3};

use crate::boolean::BooleanOp;
use crate::boolean_curved::{
    boolean_curved, difference_curved, intersection_curved, trimmed_solid_area,
    trimmed_solid_volume, union_curved, CurvedBooleanOptions,
};
use crate::planar::PlanarSolid;
use crate::test_support::{
    analytic_cylinder_brep, analytic_cylinder_brep_along, analytic_sphere_brep,
    nurbs_cylinder_brep, sphere_slices_brep,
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
    result.brep.validate().expect("结果必须通过 Brep::validate");
    assert!(result.report.shell_count >= 1, "结果至少 1 个 shell");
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
    assert_eq!(union.report.shell_count, 2);
    assert_relative(union.report.volume, 2.0, 1e-9, "两个单位盒体积");
    let intersection = intersection_curved(&first, &second, &options).expect("相离交集");
    assert!(intersection.report.empty);
    assert_eq!(intersection.report.face_count, 0);
    assert_eq!(intersection.report.volume, 0.0);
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
fn tangent_sphere_and_plane_are_rejected_or_empty() {
    // 球半径 1，平面 z=1 与之相切：S-S 会给 tangent warning。
    let sphere = sphere_slices_brep(Point3::ORIGIN, 1.0, 0.0);
    let boxb = box_brep(Point3::new(-2.0, -2.0, 1.0), Point3::new(2.0, 2.0, 2.0));
    let result = intersection_curved(&sphere, &boxb, &CurvedBooleanOptions::default());
    match result {
        Err(error) => assert_eq!(error.code, "boolean.curved-tangent"),
        Ok(value) => {
            // 若数值路径没识别相切，至少必须是空结果，不能伪造实体。
            assert!(value.report.empty || value.report.volume < 1e-6);
        }
    }
}

#[test]
fn hole_faces_are_rejected_explicitly() {
    // 构造一个「带内环」的输入（在 0 号面上挂一个 Inner 环）。
    let mut with_hole = box_brep(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0));
    let outer_loop = with_hole.faces[0].loops[0];
    let trims = with_hole.loops[outer_loop].trims.clone();
    let inner = with_hole.loops.len();
    with_hole.loops.push(geom_core::brep::Loop {
        kind: geom_core::brep::LoopKind::Inner,
        trims,
    });
    with_hole.faces[0].loops.push(inner);
    let other = analytic_cylinder_brep(0.3, 1.0);
    let error = intersection_curved(&with_hole, &other, &CurvedBooleanOptions::default())
        .expect_err("带孔面应显式拒绝");
    assert_eq!(error.code, "boolean.curved-holes");
}

#[test]
fn unsupported_surface_is_rejected_explicitly() {
    let circle = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius: 0.3,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    });
    // 拉伸实体的侧面是 Surface::Extrusion（M5.1 不支持）。
    let extruded =
        geom_ops::construct::extrude_solid(&circle, Vec3::new(0.0, 0.0, 1.0)).expect("拉伸圆柱");
    let boxb = box_brep(Point3::new(-1.0, -1.0, 0.0), Point3::new(1.0, 1.0, 1.0));
    let error = intersection_curved(&extruded, &boxb, &CurvedBooleanOptions::default())
        .expect_err("Extrusion 曲面应显式拒绝");
    assert_eq!(error.code, "boolean.curved-unsupported-surface");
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

#[test]
fn trimmed_measure_rejects_open_breps() {
    let mut open = analytic_cylinder_brep(0.5, 1.0);
    open.faces.pop();
    let error = trimmed_solid_volume(&open, 1e-7).expect_err("开壳不能算体积");
    assert_eq!(error.code, "measure.naked-edge");
}

#[test]
fn report_carries_operation_and_degenerate_flags() {
    let (boxb, cylinder, _, _, _) = box_cylinder_case();
    let result = boolean_curved(
        &boxb,
        &cylinder,
        BooleanOp::Union,
        &CurvedBooleanOptions::default(),
    )
    .expect("并集");
    assert_eq!(result.report.op, BooleanOp::Union);
    assert!(!result.report.empty);
    assert!(result.report.cut_curves > 0);
    assert!(result.report.face_pair_intersections > 0);
    assert!(result.report.regions >= 1);
}

#[test]
fn identical_solids_are_rejected_as_coincident() {
    let (boxb, _, _, _, _) = box_cylinder_case();
    let error = union_curved(&boxb, &boxb, &CurvedBooleanOptions::default())
        .expect_err("完全相同实体应显式拒绝共面");
    assert_eq!(error.code, "boolean.curved-coincident");
}

#[test]
fn pole_degenerate_sphere_is_rejected_explicitly() {
    // 两个半球面的球（边界退化为一点）不在 M5.1 支持范围内。
    let hemisphere_sphere = analytic_sphere_brep(0.75);
    let boxb = box_brep(Point3::new(0.0, -1.0, -1.0), Point3::new(1.0, 1.0, 1.0));
    let error = intersection_curved(&hemisphere_sphere, &boxb, &CurvedBooleanOptions::default())
        .expect_err("极点退化环应显式拒绝");
    assert_eq!(error.code, "boolean.curved-degenerate-loop");
}

/// 性能冒烟（release 下 `cargo test -p geom-adv --release -- --ignored m51_performance`）。
#[test]
#[ignore]
fn m51_performance_smoke() {
    use std::time::Instant;
    let (boxb, cylinder, _, _, _) = box_cylinder_case();
    let options = CurvedBooleanOptions::default();
    let start = Instant::now();
    let _ = intersection_curved(&boxb, &cylinder, &options).expect("box-cylinder");
    let box_cylinder = start.elapsed().as_secs_f64();
    let nurbs = nurbs_cylinder_brep(1.2, 1.0);
    let start = Instant::now();
    let _ = intersection_curved(&nurbs, &boxb, &options).expect("nurbs-box");
    let nurbs_time = start.elapsed().as_secs_f64();
    println!("M5.1 perf: box-cylinder {box_cylinder:.3}s, nurbs-box {nurbs_time:.3}s");
    assert!(
        box_cylinder < 0.2,
        "box-cylinder 应 < 200ms，实际 {box_cylinder:.3}s"
    );
    assert!(nurbs_time < 2.0, "NURBS 对应 < 2s，实际 {nurbs_time:.3}s");
}
