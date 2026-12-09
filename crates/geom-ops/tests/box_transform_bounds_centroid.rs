//! `box_solid` / `transform_solid` / `brep_bounds` / `solid_centroid` 验收测试。
//!
//! 全部对解析值断言：单位盒体积 1、面积 6；旋转/缩放后的点、体积与包围盒；
//! 负缩放后的外法向；质心的精确值（平面面片）与解析值（圆柱/圆环）。

use std::f64::consts::{PI, TAU};

use geom_core::brep::Brep;
use geom_core::math::{Point3, Transform, Vec3};

use geom_ops::{
    box_solid, brep_bounds, cylinder_solid, naked_edges, solid_area, solid_centroid, solid_volume,
    torus_solid, transform_solid, Bounds,
};

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn assert_relative(actual: f64, expected: f64, relative: f64, label: &str) {
    let scale = expected.abs().max(1.0);
    let error = (actual - expected).abs();
    assert!(
        error <= relative * scale,
        "{label}: 实际 {actual}，期望 {expected}，绝对差 {error}，相对容差 {relative}"
    );
}

fn translation(offset: Vec3) -> Transform {
    Transform::from_translation(offset)
}

fn rotation_z_deg(degrees: f64) -> Transform {
    let radians = degrees.to_radians();
    let (sin, cos) = radians.sin_cos();
    Transform::from_matrix([
        [cos, -sin, 0.0, 0.0],
        [sin, cos, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

fn scale_xyz(scale: Vec3) -> Transform {
    Transform::from_matrix([
        [scale.x, 0.0, 0.0, 0.0],
        [0.0, scale.y, 0.0, 0.0],
        [0.0, 0.0, scale.z, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

/// 闭合盒的不变量：自洽拓扑 + 无裸边 + 一个闭合壳。
fn assert_closed_solid(brep: &Brep, label: &str) {
    brep.validate()
        .unwrap_or_else(|errors| panic!("{label}: validate 失败：{errors}"));
    assert!(naked_edges(brep).is_empty(), "{label}: 不应有裸边");
    assert_eq!(brep.shells.len(), 1, "{label}: 恰一个壳");
    assert!(brep.shells[0].closed && brep.flags.closed && brep.flags.solid);
}

/* ───────────────────────── box_solid ───────────────────────── */

#[test]
fn unit_box_has_analytic_volume_area_and_topology() {
    let brep = box_solid(Point3::ORIGIN, Vec3::new(1.0, 1.0, 1.0)).expect("单位盒");
    assert_closed_solid(&brep, "box(1,1,1)");
    assert_eq!(brep.faces.len(), 6);
    assert_eq!(brep.edges.len(), 12);
    assert_eq!(brep.vertices.len(), 8);
    assert_eq!(brep.trims.len(), 24);
    assert_relative(solid_volume(&brep, 1e-9).unwrap(), 1.0, 1e-12, "体积");
    assert_relative(solid_area(&brep, 1e-9).unwrap(), 6.0, 1e-12, "面积");
    assert_eq!(brep_bounds(&brep).min, point(-0.5, -0.5, -0.5));
    assert_eq!(brep_bounds(&brep).max, point(0.5, 0.5, 0.5));
}

#[test]
fn translated_box_has_expected_bounds_and_volume() {
    let center = point(2.0, -3.0, 4.0);
    let brep = box_solid(center, Vec3::new(2.0, 4.0, 6.0)).expect("偏心盒");
    assert_closed_solid(&brep, "box(2,4,6)");
    assert_relative(
        solid_volume(&brep, 1e-9).unwrap(),
        2.0 * 4.0 * 6.0,
        1e-12,
        "体积",
    );
    assert_relative(
        solid_area(&brep, 1e-9).unwrap(),
        2.0 * (2.0 * 4.0 + 4.0 * 6.0 + 2.0 * 6.0),
        1e-12,
        "面积",
    );
    let bounds = brep_bounds(&brep);
    assert_eq!(bounds.min, point(1.0, -5.0, 1.0));
    assert_eq!(bounds.max, point(3.0, -1.0, 7.0));
    assert_eq!(solid_centroid(&brep, 1e-9).unwrap(), center.to_vec3());
}

#[test]
fn box_rejects_degenerate_size_and_non_finite_inputs() {
    for size in [
        Vec3::new(0.0, 1.0, 1.0),
        Vec3::new(1.0, -1.0, 1.0),
        Vec3::new(1.0, 1.0, f64::NAN),
        Vec3::new(1.0, 1.0, f64::INFINITY),
    ] {
        let error = box_solid(Point3::ORIGIN, size).unwrap_err();
        assert_eq!(error.code, "box.size", "尺寸 {size:?}");
    }
    let error = box_solid(point(f64::NAN, 0.0, 0.0), Vec3::new(1.0, 1.0, 1.0)).unwrap_err();
    assert_eq!(error.code, "box.center");
}

/* ───────────────────────── brep_bounds ───────────────────────── */

#[test]
fn empty_brep_bounds_is_empty() {
    let bounds = brep_bounds(&Brep::default());
    assert!(bounds.is_empty());
    assert_eq!(bounds.size(), Vec3::ZERO);
    assert_eq!(Bounds::empty(), bounds);
}

#[test]
fn cylinder_and_torus_bounds_match_analytic_extents() {
    let cylinder = cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 0.5, 1.0).expect("圆柱");
    let bounds = brep_bounds(&cylinder);
    assert_relative(bounds.min.x, -0.5, 1e-12, "圆柱 min.x");
    assert_relative(bounds.max.x, 0.5, 1e-12, "圆柱 max.x");
    assert_relative(bounds.min.y, -0.5, 1e-12, "圆柱 min.y");
    assert_relative(bounds.max.y, 0.5, 1e-12, "圆柱 max.y");
    assert_relative(bounds.min.z, 0.0, 1e-12, "圆柱 min.z");
    assert_relative(bounds.max.z, 1.0, 1e-12, "圆柱 max.z");

    let torus = torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0, 0.25).expect("环面");
    let bounds = brep_bounds(&torus);
    assert_relative(bounds.min.x, -1.25, 1e-12, "环面 min.x");
    assert_relative(bounds.max.x, 1.25, 1e-12, "环面 max.x");
    assert_relative(bounds.min.z, -0.25, 1e-12, "环面 min.z");
    assert_relative(bounds.max.z, 0.25, 1e-12, "环面 max.z");
}

/* ───────────────────────── transform_solid ───────────────────────── */

#[test]
fn translate_moves_bounds_without_changing_volume() {
    let brep = box_solid(Point3::ORIGIN, Vec3::new(1.0, 1.0, 1.0)).expect("盒");
    let moved = transform_solid(&brep, &translation(Vec3::new(0.0, 0.0, 1.0))).expect("平移");
    assert_closed_solid(&moved, "平移盒");
    let before = brep_bounds(&brep);
    let after = brep_bounds(&moved);
    assert_relative(after.min.z - before.min.z, 1.0, 1e-12, "z 区间平移");
    assert_relative(after.max.z - before.max.z, 1.0, 1e-12, "z 区间平移");
    assert_relative(solid_volume(&moved, 1e-9).unwrap(), 1.0, 1e-12, "平移体积");
}

#[test]
fn rotate_90_about_z_maps_points_as_expected() {
    let brep = box_solid(Point3::ORIGIN, Vec3::new(2.0, 1.0, 1.0)).expect("盒");
    let rotated = transform_solid(&brep, &rotation_z_deg(90.0)).expect("旋转");
    assert_closed_solid(&rotated, "旋转盒");
    // (x, y) → (−y, x)：原 x ∈ [−1, 1]、y ∈ [−0.5, 0.5] → 新 x ∈ [−0.5, 0.5]、
    // 新 y ∈ [−1, 1]。
    let bounds = brep_bounds(&rotated);
    for (actual, expected, label) in [
        (bounds.min.x, -0.5, "min.x"),
        (bounds.max.x, 0.5, "max.x"),
        (bounds.min.y, -1.0, "min.y"),
        (bounds.max.y, 1.0, "max.y"),
        (bounds.min.z, -0.5, "min.z"),
        (bounds.max.z, 0.5, "max.z"),
    ] {
        assert_relative(actual, expected, 1e-12, label);
    }
    // 点对拍：原顶点 (1, 0.5, 0.5) 应映射到 (−0.5, 1, 0.5)。
    let expected = point(-0.5, 1.0, 0.5);
    assert!(
        rotated
            .vertices
            .iter()
            .any(|vertex| vertex.point.distance_to(expected) <= 1e-12),
        "旋转后的顶点里应包含 {expected}，实际 {:?}",
        rotated.vertices
    );
    assert_relative(
        solid_volume(&rotated, 1e-9).unwrap(),
        2.0,
        1e-12,
        "旋转体积",
    );
}

#[test]
fn scale_2_1_1_doubles_volume() {
    let brep = box_solid(Point3::ORIGIN, Vec3::new(1.0, 1.0, 1.0)).expect("盒");
    let scaled = transform_solid(&brep, &scale_xyz(Vec3::new(2.0, 1.0, 1.0))).expect("缩放");
    assert_closed_solid(&scaled, "缩放盒");
    assert_relative(
        solid_volume(&scaled, 1e-9).unwrap(),
        2.0,
        1e-12,
        "三轴缩放体积",
    );
    let bounds = brep_bounds(&scaled);
    for (actual, expected, label) in [
        (bounds.min.x, -1.0, "min.x"),
        (bounds.max.x, 1.0, "max.x"),
        (bounds.min.y, -0.5, "min.y"),
        (bounds.max.y, 0.5, "max.y"),
    ] {
        assert_relative(actual, expected, 1e-12, label);
    }
}

#[test]
fn negative_scale_flips_faces_and_keeps_volume_positive() {
    let brep = box_solid(Point3::ORIGIN, Vec3::new(1.0, 1.0, 1.0)).expect("盒");
    for scale in [Vec3::new(-1.0, 1.0, 1.0), Vec3::new(-2.0, 1.0, 1.0)] {
        let scaled = transform_solid(&brep, &scale_xyz(scale)).expect("负缩放");
        assert_closed_solid(&scaled, "负缩放盒");
        let volume = solid_volume(&scaled, 1e-9).unwrap();
        assert!(volume > 0.0, "负缩放后体积必须为正，实际 {volume}");
        assert_relative(volume, scale.x.abs(), 1e-12, "负缩放体积");
        // 外法向检查：每张面的有效法向（平面法向 XOR face.reversed）必须背离
        // 实体中心（盒的面都是平面，面向量 = 面平面 origin − 中心）。
        let center = brep_bounds(&scaled).center();
        for (face_index, face) in scaled.faces.iter().enumerate() {
            let geom_core::Surface::Plane(plane) = &scaled.surfaces[face.surface] else {
                panic!("盒面应为平面");
            };
            let outward = if face.reversed {
                -plane.normal
            } else {
                plane.normal
            };
            let outward_dot = outward.dot(plane.origin - center);
            assert!(
                outward_dot > 0.0,
                "负缩放后 face {face_index} 的平面法向没有朝外：dot = {outward_dot}"
            );
        }
    }
}

#[test]
fn cylinder_transforms_keep_analytic_volume_and_area() {
    let brep = cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 0.5, 1.0).expect("圆柱");
    let moved = transform_solid(&brep, &translation(Vec3::new(3.0, 0.0, 0.0))).expect("平移");
    assert_relative(
        solid_volume(&moved, 1e-9).unwrap(),
        PI * 0.25,
        1e-9,
        "圆柱平移体积",
    );
    assert_relative(
        solid_area(&moved, 1e-9).unwrap(),
        1.5 * PI,
        1e-9,
        "圆柱平移面积",
    );
    let rotated = transform_solid(&brep, &rotation_z_deg(90.0)).expect("旋转");
    assert_relative(
        solid_volume(&rotated, 1e-9).unwrap(),
        PI * 0.25,
        1e-9,
        "圆柱旋转体积",
    );
    let bounds = brep_bounds(&rotated);
    assert_relative(bounds.max.z, 1.0, 1e-12, "圆柱旋转后高度");
}

#[test]
fn transform_rejects_degenerate_and_unsupported_cases() {
    let brep = box_solid(Point3::ORIGIN, Vec3::new(1.0, 1.0, 1.0)).expect("盒");
    let error = transform_solid(&brep, &scale_xyz(Vec3::ZERO)).unwrap_err();
    assert_eq!(error.code, "transform.degenerate");
    let error = transform_solid(&brep, &scale_xyz(Vec3::new(0.0, 1.0, 1.0))).unwrap_err();
    assert_eq!(error.code, "transform.degenerate");

    let cylinder = cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 0.5, 1.0).expect("圆柱");
    let error = transform_solid(&cylinder, &scale_xyz(Vec3::new(2.0, 1.0, 1.0))).unwrap_err();
    assert_eq!(error.code, "transform.unsupported");
}

#[test]
fn non_uniform_scale_on_nurbs_free_brep_is_supported() {
    // 平面盒走非相似仿射路径（含剪切）：体积 = |det L| · V。
    let brep = box_solid(Point3::ORIGIN, Vec3::new(1.0, 1.0, 1.0)).expect("盒");
    let shear = Transform::from_matrix([
        [1.0, 0.5, 0.0, 0.0],
        [0.0, 2.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    let transformed = transform_solid(&brep, &shear).expect("剪切");
    assert_closed_solid(&transformed, "剪切盒");
    assert_relative(
        solid_volume(&transformed, 1e-9).unwrap(),
        2.0,
        1e-12,
        "剪切体积",
    );
}

/* ───────────────────────── solid_centroid ───────────────────────── */

#[test]
fn centroid_of_boxes_is_exact() {
    for center in [
        Point3::ORIGIN,
        point(2.0, -3.0, 4.0),
        point(-10.0, 0.5, 100.0),
    ] {
        let brep = box_solid(center, Vec3::new(1.0, 2.0, 3.0)).expect("盒");
        let centroid = solid_centroid(&brep, 1e-9).expect("质心");
        assert!(
            centroid.distance_to(center.to_vec3()) <= 1e-12,
            "盒质心应为 {center}，实际 {centroid}"
        );
    }
}

#[test]
fn centroid_of_cylinder_and_torus_match_analytic_values() {
    let cylinder = cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 0.5, 1.0).expect("圆柱");
    let centroid = solid_centroid(&cylinder, 1e-7).expect("圆柱质心");
    let expected = Vec3::new(0.0, 0.0, 0.5);
    assert!(
        centroid.distance_to(expected) <= 1e-9,
        "圆柱质心应为 {expected}，实际 {centroid}"
    );

    let torus = torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0, 0.25).expect("环面");
    let centroid = solid_centroid(&torus, 1e-6).expect("环面质心");
    assert!(
        centroid.length() <= 1e-9,
        "环面质心应在原点，实际 {centroid}"
    );
}

#[test]
fn centroid_tracks_transformed_body() {
    let brep = box_solid(point(1.0, 2.0, 3.0), Vec3::new(1.0, 1.0, 1.0)).expect("盒");
    let moved = transform_solid(&brep, &translation(Vec3::new(0.0, 0.0, 1.0))).expect("平移");
    let centroid = solid_centroid(&moved, 1e-9).expect("质心");
    assert!(
        centroid.distance_to(Vec3::new(1.0, 2.0, 4.0)) <= 1e-12,
        "平移后的质心错误：{centroid}"
    );
}

#[test]
fn centroid_rejects_invalid_inputs() {
    let brep = box_solid(Point3::ORIGIN, Vec3::new(1.0, 1.0, 1.0)).expect("盒");
    let error = solid_centroid(&brep, 0.0).unwrap_err();
    assert_eq!(error.code, "centroid.tolerance");
    let error = solid_centroid(&Brep::default(), 1e-9).unwrap_err();
    assert_eq!(error.code, "centroid.open");
}

#[test]
fn bounds_and_centroid_are_rotation_covariant() {
    let brep = box_solid(Point3::ORIGIN, Vec3::new(2.0, 4.0, 6.0)).expect("盒");
    let angle = TAU * 0.125;
    let (sin, cos) = angle.sin_cos();
    let transform = Transform::from_matrix([
        [cos, -sin, 0.0, 0.0],
        [sin, cos, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    let rotated = transform_solid(&brep, &transform).expect("旋转");
    let centroid = solid_centroid(&rotated, 1e-9).expect("质心");
    assert!(centroid.length() <= 1e-12, "绕原点旋转后质心仍为原点");
    let bounds = brep_bounds(&rotated);
    // 旋转 45° 后 AABB 的 x/y 半宽 = (2·cos45 + 4·sin45)/2 = 3·√2/2。
    let expected_half = 3.0 * std::f64::consts::FRAC_1_SQRT_2;
    assert_relative(bounds.max.x, expected_half, 1e-12, "45° AABB x");
    assert_relative(bounds.max.y, expected_half, 1e-12, "45° AABB y");
}
