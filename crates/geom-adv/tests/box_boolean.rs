//! `geom_ops::box_solid` + 布尔验收：两个 1 m 立方体（第二个 +0.5 in x）。
//!
//! - 平面实体走 `geom_adv::boolean`（`PlanarSolid`，解析平面布尔）；
//! - 负缩放后的盒必须能通过 `trimmed_solid_volume` 的「整体外法向朝外」检查。
//!
//! 验收：union = 1.5、intersection = 0.5、difference = 0.5（相对容差 1e-9）。

use geom_core::brep::Brep;
use geom_core::math::{Point3, Transform, Vec3};
use geom_core::Surface;

use geom_adv::{
    boolean, trimmed_solid_area, trimmed_solid_volume, BooleanOp, BooleanOptions, PlanarSolid,
};
use geom_ops::{box_solid, solid_volume, transform_solid};

fn assert_relative(actual: f64, expected: f64, relative: f64, label: &str) {
    let error = (actual - expected).abs();
    assert!(
        error <= relative * expected.abs().max(1.0),
        "{label}: 实际 {actual}，期望 {expected}，绝对差 {error}，相对容差 {relative}"
    );
}

fn two_offset_boxes() -> (Brep, Brep) {
    let first = box_solid(Point3::ORIGIN, Vec3::new(1.0, 1.0, 1.0)).expect("盒 A");
    let second = box_solid(Point3::new(0.5, 0.0, 0.0), Vec3::new(1.0, 1.0, 1.0)).expect("盒 B");
    (first, second)
}

fn planar_boolean(first: &Brep, second: &Brep, op: BooleanOp) -> Brep {
    let first = PlanarSolid::from_brep(first).expect("平面体 A");
    let second = PlanarSolid::from_brep(second).expect("平面体 B");
    let options = BooleanOptions::default();
    boolean(&first, &second, op, &options)
        .expect("平面布尔")
        .brep
}

#[test]
fn offset_box_boolean_volumes_match_analytic_values() {
    let (first, second) = two_offset_boxes();
    for (op, expected, label) in [
        (BooleanOp::Union, 1.5, "union"),
        (BooleanOp::Intersection, 0.5, "intersection"),
        (BooleanOp::Difference, 0.5, "difference"),
    ] {
        let result = planar_boolean(&first, &second, op);
        result
            .validate()
            .unwrap_or_else(|errors| panic!("{label} 结果校验失败：{errors}"));
        let volume = trimmed_solid_volume(&result, 1e-9)
            .unwrap_or_else(|error| panic!("{label} trimmed_solid_volume 失败：{error}"));
        assert_relative(
            volume,
            expected,
            1e-9,
            &format!("{label} trimmed_solid_volume"),
        );
        let ops_volume = solid_volume(&result, 1e-9)
            .unwrap_or_else(|error| panic!("{label} ops 体积失败：{error}"));
        assert_relative(ops_volume, expected, 1e-9, &format!("{label} ops 体积"));
        assert!(trimmed_solid_area(&result, 1e-9).unwrap() > 0.0);
    }
}

#[test]
fn transformed_box_boolean_volumes_still_match() {
    // 把 B 绕 Z 转 90° 再平移，让交叠体积仍是 0.5（A: [−0.5,0.5]³；
    // B 旋转后 x ∈ [−0.5,1.5]（中心 0.5）→ 重叠 x ∈ [0, 0.5]）。
    let first = box_solid(Point3::ORIGIN, Vec3::new(1.0, 1.0, 1.0)).expect("盒 A");
    let rotation = Transform::from_matrix([
        [0.0, -1.0, 0.0, 0.0],
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    let second = box_solid(Point3::new(0.5, 0.0, 0.0), Vec3::new(1.0, 1.0, 1.0))
        .and_then(|brep| transform_solid(&brep, &rotation))
        .expect("旋转盒 B");
    for (op, expected) in [
        (BooleanOp::Union, 1.5),
        (BooleanOp::Intersection, 0.5),
        (BooleanOp::Difference, 0.5),
    ] {
        let result = planar_boolean(&first, &second, op);
        assert_relative(
            trimmed_solid_volume(&result, 1e-9).unwrap(),
            expected,
            1e-9,
            "旋转盒布尔体积",
        );
    }
}

#[test]
fn negative_scale_keeps_outward_orientation() {
    // `trimmed_solid_volume` 会拒绝「整体外法向朝内」的输入；这里负缩放后的
    // 盒必须能通过该检查并返回正体积，证明面朝向已正确翻转。
    let brep = box_solid(Point3::ORIGIN, Vec3::new(1.0, 1.0, 1.0)).expect("盒");
    let mirror = Transform::from_matrix([
        [-1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    let mirrored = transform_solid(&brep, &mirror).expect("镜像");
    let volume = trimmed_solid_volume(&mirrored, 1e-9)
        .unwrap_or_else(|error| panic!("镜像实体应整体朝外：{error}"));
    assert_relative(volume, 1.0, 1e-9, "镜像体积");
    // 每张平面面的有效外法向必须背离实体中心。
    for face in &mirrored.faces {
        let Surface::Plane(plane) = &mirrored.surfaces[face.surface] else {
            panic!("盒面应为平面");
        };
        let outward = if face.reversed {
            -plane.normal
        } else {
            plane.normal
        };
        assert!(outward.dot(plane.origin - Point3::ORIGIN) > 0.0);
    }
}
