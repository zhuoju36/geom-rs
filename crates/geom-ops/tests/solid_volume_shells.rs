//! M4.5 F1：`solid_volume` 的定向不变量回归。
//!
//! F1 的根因是「面法向 = 背离内部参考点」的定号规则：参考点落进空腔/凹口时，
//! 内壳会被翻成正贡献。修复后每张面的外法向由**环方向**决定（UV 环的有符号
//! 面积），不再依赖参考点。这里覆盖三类最容易踩坑的输入：
//! - 凹截面拉伸实体：包围盒中心落在材料外（L 形缺口里）；
//! - 凹截面 loft 实体：侧面是 NURBS 曲面；
//! - 远离原点的大坐标盒子：参考点只用于减小消减误差，不影响结果。

use std::f64::consts::{PI, TAU};

use geom_core::curve::{Curve, PolylineCurve};
use geom_core::{Point3, Vec3};
use geom_ops::{extrude_solid, loft_solid, naked_edges, revolve_solid, solid_area, solid_volume};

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

/// L 形闭合截面：`[0,3]×[0,1] ∪ [0,1]×[1,3]`，面积 5，周长 12。
fn l_profile(z: f64) -> Curve {
    closed_polyline(vec![
        point(0.0, 0.0, z),
        point(3.0, 0.0, z),
        point(3.0, 1.0, z),
        point(1.0, 1.0, z),
        point(1.0, 3.0, z),
        point(0.0, 3.0, z),
    ])
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{label}: 实际 {actual}，期望 {expected}，差 {} 超过容差 {tolerance}",
        (actual - expected).abs()
    );
}

#[test]
fn extrude_concave_l_volume_uses_loop_orientation() {
    // 包围盒中心 (1.5, 1.5) 落在 L 形缺口里，即“在实体外”——旧的参考点定号
    // 规则会把侧曲面（周期拉伸面）翻错。
    let profile = l_profile(0.0);
    let brep = extrude_solid(&profile, Vec3::new(0.0, 0.0, 2.0)).expect("L 形拉伸");
    brep.validate().expect("validate");
    assert!(naked_edges(&brep).is_empty());
    assert_eq!(brep.shells.len(), 1);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 10.0, 1e-9, "L 形拉伸体积");
    // 面积 = 2 × 截面积 + 周长 × 高 = 2×5 + 12×2 = 34。
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, 34.0, 1e-9, "L 形拉伸面积");
}

#[test]
fn loft_concave_l_volume_matches_extrude() {
    let bottom = l_profile(0.0);
    let top = l_profile(2.0);
    let brep = loft_solid(&[bottom, top]).expect("L 形 loft");
    brep.validate().expect("validate");
    assert!(naked_edges(&brep).is_empty());
    assert_eq!(brep.shells.len(), 1);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 10.0, 1e-9, "L 形 loft 体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, 34.0, 1e-9, "L 形 loft 面积");
}

#[test]
fn extrude_box_far_from_origin_keeps_volume() {
    // 参考点只用来减小大坐标下的消减误差；体积与参考点无关。
    let offset = 1.0e6;
    let profile = closed_polyline(vec![
        point(offset, offset, offset),
        point(offset + 2.0, offset, offset),
        point(offset + 2.0, offset + 3.0, offset),
        point(offset, offset + 3.0, offset),
    ]);
    let brep = extrude_solid(&profile, Vec3::new(0.0, 0.0, 4.0)).expect("大坐标盒子");
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 24.0, 1e-9, "大坐标盒子体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, 52.0, 1e-9, "大坐标盒子面积");
}

#[test]
fn revolve_hollow_annulus_volume_stays_concave_aware() {
    // 单壳、凹（中间是通孔）的回转体：环截面 r∈[1,2]、h=3 → 9π。
    let profile = closed_polyline(vec![
        point(1.0, 0.0, 0.0),
        point(2.0, 0.0, 0.0),
        point(2.0, 0.0, 3.0),
        point(1.0, 0.0, 3.0),
    ]);
    let brep = revolve_solid(&profile, Point3::ORIGIN, Vec3::Z, TAU).expect("空心圆柱");
    assert_eq!(brep.shells.len(), 1);
    let volume = solid_volume(&brep, 1e-9).expect("体积");
    assert_close(volume, 9.0 * PI, 1e-9, "空心圆柱体积");
    let area = solid_area(&brep, 1e-9).expect("面积");
    assert_close(area, 24.0 * PI, 1e-9, "空心圆柱面积");
}

#[test]
fn solid_volume_masks_all_faces_inverted_solid() {
    // 探针：将闭合实体的全部面 `face.reversed` 取反（整体由内向外翻转）。
    // `construct.rs::solid_volume` 对总和调用 `total.abs()`，因此会掩盖整体反相，
    // 返回正体积 +V 而不是错误或负值。
    let mut inverted = extrude_solid(&l_profile(0.0), Vec3::new(0.0, 0.0, 2.0)).expect("L 形拉伸");
    for face in &mut inverted.faces {
        face.reversed = !face.reversed;
    }
    let volume = solid_volume(&inverted, 1e-9).expect("整体反相实体体积");
    assert_close(volume, 10.0, 1e-9, "整体反相实体仍返回正体积");
}
