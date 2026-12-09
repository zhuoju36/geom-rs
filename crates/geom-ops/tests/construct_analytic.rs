//! 解析二次曲面实体构造器测试：`cylinder_solid` / `cone_solid` / `torus_solid`。
//!
//! 精度断言一律对解析值：
//! - 圆柱：`V = πr²h`，`A = 2πrh + 2πr²`；
//! - 圆锥：`V = πr²h/3`，`A = πr² + πr√(r²+h²)`；
//! - 圆环：`V = 2π²Rr²`，`A = 4π²Rr`。
//!
//! 同时验证拓扑（`Brep::validate`、`naked_edges` 为空、每条 edge 恰好两条
//! trim）、解析曲面类型（cylinder/cone/torus，而非 revolve 近似）与错误路径。

use std::f64::consts::{PI, TAU};

use geom_core::brep::Brep;
use geom_core::math::{Point3, Vec3};
use geom_core::surface::Surface;

use geom_ops::{
    cone_solid, cylinder_solid, edge_trim_counts, naked_edges, solid_area, solid_volume,
    torus_solid,
};

/* ───────────────────────── 辅助 ───────────────────────── */

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// 相对误差断言（`relative` 为相对容差，另加 1e-12 绝对下限）。
fn assert_relative(actual: f64, expected: f64, relative: f64, label: &str) {
    let scale = expected.abs().max(1.0);
    let error = (actual - expected).abs();
    assert!(
        error <= relative * scale,
        "{label}: 实际 {actual}，期望 {expected}，绝对差 {error}，相对容差 {relative}"
    );
}

/// 闭合实体不变量：`validate` 通过、无裸边、每条 edge 恰好两条 trim。
fn assert_closed_solid(brep: &Brep, label: &str) {
    brep.validate()
        .unwrap_or_else(|errors| panic!("{label}: Brep::validate 失败：{errors}"));
    assert!(
        naked_edges(brep).is_empty(),
        "{label}: 不应有裸边，实际 {:?}",
        naked_edges(brep)
    );
    for (edge, count) in edge_trim_counts(brep).iter().enumerate() {
        assert_eq!(*count, 2, "{label}: edge {edge} 被 {count} 条 trim 使用");
    }
    assert_eq!(brep.shells.len(), 1, "{label}: 恰一个闭合壳");
    assert!(brep.shells[0].closed, "{label}: 壳必须 closed");
    assert!(
        brep.flags.closed && brep.flags.solid,
        "{label}: solid/closed 标志"
    );
}

/// 某条解析曲面的数量。
fn surface_count(brep: &Brep, kind: &str) -> usize {
    brep.surfaces.iter().filter(|s| s.kind() == kind).count()
}

/* ───────────────────────── cylinder ───────────────────────── */

#[test]
fn cylinder_solid_shape_volume_area_and_topology() {
    let brep = cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0, 3.0).expect("圆柱构造");
    assert_closed_solid(&brep, "cylinder");
    // 侧面必须是一张 Cylinder 解析面 + 两张 Plane 端盖（不是 revolve/extrusion）。
    assert_eq!(brep.faces.len(), 3);
    assert_eq!(surface_count(&brep, "cylinder"), 1);
    assert_eq!(surface_count(&brep, "plane"), 2);
    assert_eq!(brep.loops.len(), 3);
    // 侧面 4 trim（底圆 + 2 seam + 顶圆），每个端盖 1 trim。
    assert_eq!(brep.trims.len(), 6);
    // seam 顶点在 (1,0,0)/(1,0,3) 上。
    assert!(brep
        .vertices
        .iter()
        .any(|v| v.point.distance_to(point(1.0, 0.0, 0.0)) <= 1e-12));
    assert!(brep
        .vertices
        .iter()
        .any(|v| v.point.distance_to(point(1.0, 0.0, 3.0)) <= 1e-12));

    let volume = solid_volume(&brep, 1e-9).expect("圆柱体积");
    assert_relative(volume, 3.0 * PI, 1e-9, "圆柱体积 3π");
    let area = solid_area(&brep, 1e-9).expect("圆柱面积");
    assert_relative(area, 8.0 * PI, 1e-9, "圆柱面积 8π");
}

#[test]
fn cylinder_solid_rotated_axis_has_same_volume() {
    // 轴沿 X、底面圆心平移到 (2,-1,0.5)：体积/面积与参数形状无关。
    let brep = cylinder_solid(point(2.0, -1.0, 0.5), Vec3::X, Vec3::Z, 1.0, 3.0).expect("斜置圆柱");
    assert_closed_solid(&brep, "cylinder-x");
    let volume = solid_volume(&brep, 1e-9).expect("斜置圆柱体积");
    assert_relative(volume, 3.0 * PI, 1e-9, "斜置圆柱体积 3π");
    let area = solid_area(&brep, 1e-9).expect("斜置圆柱面积");
    assert_relative(area, 8.0 * PI, 1e-9, "斜置圆柱面积 8π");
    // 侧面参数基已正交化：x_axis 对 axis 正交。
    let Surface::Cylinder(cylinder) = &brep.surfaces[0] else {
        panic!("侧面应是 Cylinder");
    };
    assert!((cylinder.axis.dot(cylinder.x_axis)).abs() <= 1e-12);
    assert!((cylinder.x_axis.length() - 1.0).abs() <= 1e-12);
}

/* ───────────────────────── cone ───────────────────────── */

#[test]
fn cone_solid_shape_volume_area_and_topology() {
    let brep = cone_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0, 3.0).expect("圆锥构造");
    assert_closed_solid(&brep, "cone");
    assert_eq!(brep.faces.len(), 2, "侧面 + 底盖");
    assert_eq!(surface_count(&brep, "cone"), 1, "侧面必须是 Cone 解析面");
    assert_eq!(surface_count(&brep, "plane"), 1, "只有底面一个平面端盖");
    // 侧面 3 trim（seam + 底圆 + seam，顶点是奇异点），底盖 1 trim。
    assert_eq!(brep.trims.len(), 4);
    // 顶点在 (0,0,3)。
    assert!(brep
        .vertices
        .iter()
        .any(|v| v.point.distance_to(point(0.0, 0.0, 3.0)) <= 1e-12));

    let volume = solid_volume(&brep, 1e-9).expect("圆锥体积");
    assert_relative(volume, PI, 1e-9, "圆锥体积 π");
    let area = solid_area(&brep, 1e-9).expect("圆锥面积");
    assert_relative(
        area,
        PI * (1.0 + 10.0_f64.sqrt()),
        1e-9,
        "圆锥面积 π(1+√10)",
    );
}

#[test]
fn cone_solid_half_angle_and_cap_plane_are_consistent() {
    // 半径 2、高 2 → half_angle = atan(1) = π/4。
    let brep = cone_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 2.0, 2.0).expect("圆锥构造");
    assert_closed_solid(&brep, "cone-2-2");
    let Surface::Cone(cone) = &brep.surfaces[0] else {
        panic!("侧面应是 Cone");
    };
    assert_relative(cone.half_angle, PI / 4.0, 1e-12, "half_angle");
    // 曲面 axis 从顶点指向底面（-Z），apex 在 +Z 顶部。
    assert!(cone.axis.dot(Vec3::Z) < 0.0);
    assert!(cone.apex.distance_to(point(0.0, 0.0, 2.0)) <= 1e-12);
    let volume = solid_volume(&brep, 1e-9).expect("圆锥体积");
    assert_relative(volume, PI * 4.0 * 2.0 / 3.0, 1e-9, "圆锥体积 πr²h/3");
}

/* ───────────────────────── torus ───────────────────────── */

#[test]
fn torus_solid_shape_volume_area_and_topology() {
    let brep = torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.5, 0.5).expect("圆环构造");
    assert_closed_solid(&brep, "torus");
    assert_eq!(brep.faces.len(), 1, "单张 Torus 面");
    assert_eq!(surface_count(&brep, "torus"), 1);
    assert_eq!(brep.loops.len(), 1);
    assert_eq!(brep.trims.len(), 4, "参数矩形 4 条 trim");
    assert_eq!(brep.edges.len(), 2, "u/v 两条 seam edge");

    let expected_volume = 2.0 * PI * PI * 1.5 * 0.5 * 0.5;
    let expected_area = 4.0 * PI * PI * 1.5 * 0.5;
    let volume = solid_volume(&brep, 1e-9).expect("圆环体积");
    assert_relative(volume, expected_volume, 1e-9, "圆环体积 2π²Rr²");
    let area = solid_area(&brep, 1e-9).expect("圆环面积");
    assert_relative(area, expected_area, 1e-9, "圆环面积 4π²Rr");
}

#[test]
fn torus_solid_is_periodic_in_both_parameters() {
    let brep = torus_solid(point(1.0, 2.0, 3.0), Vec3::Y, Vec3::X, 1.0, 0.25).expect("圆环构造");
    assert_closed_solid(&brep, "torus-offset");
    let Surface::Torus(torus) = &brep.surfaces[0] else {
        panic!("必须是 Torus");
    };
    assert_eq!(brep.surfaces[0].periodic(), (true, true));
    assert!((torus.major_radius - 1.0).abs() <= 1e-12);
    let expected_volume = 2.0 * PI * PI * 1.0 * 0.25 * 0.25;
    let expected_area = 4.0 * PI * PI * 1.0 * 0.25;
    assert_relative(
        solid_volume(&brep, 1e-9).expect("体积"),
        expected_volume,
        1e-9,
        "偏移圆环体积",
    );
    assert_relative(
        solid_area(&brep, 1e-9).expect("面积"),
        expected_area,
        1e-9,
        "偏移圆环面积",
    );
}

/* ───────────────────────── 错误路径 ───────────────────────── */

fn assert_error_code<T: std::fmt::Debug>(
    result: Result<T, geom_ops::OpsError>,
    code: &str,
    label: &str,
) {
    let error = match result {
        Ok(value) => panic!("{label}: 期望错误 {code}，实际 Ok({value:?})"),
        Err(error) => error,
    };
    assert_eq!(error.code, code, "{label}: 错误码；消息 {}", error.message);
    assert!(!error.message.is_empty(), "{label}: 错误消息不能为空");
}

#[test]
fn cylinder_solid_rejects_invalid_parameters() {
    let bad_origin = Point3::new(f64::NAN, 0.0, 0.0);
    assert_error_code(
        cylinder_solid(bad_origin, Vec3::Z, Vec3::X, 1.0, 1.0),
        "cylinder.origin",
        "NaN 起点",
    );
    let inf_axis = Vec3::new(f64::INFINITY, 0.0, 0.0);
    assert_error_code(
        cylinder_solid(Point3::ORIGIN, inf_axis, Vec3::X, 1.0, 1.0),
        "cylinder.axis",
        "非有限轴",
    );
    assert_error_code(
        cylinder_solid(Point3::ORIGIN, Vec3::ZERO, Vec3::X, 1.0, 1.0),
        "cylinder.axis",
        "零轴",
    );
    // 参考轴与轴平行 / 为零 → 无法构造正交基。
    assert_error_code(
        cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::Z, 1.0, 1.0),
        "cylinder.x-axis",
        "参考轴平行",
    );
    assert_error_code(
        cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::ZERO, 1.0, 1.0),
        "cylinder.x-axis",
        "参考轴为零",
    );
    assert_error_code(
        cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 0.0, 1.0),
        "cylinder.radius",
        "零半径",
    );
    assert_error_code(
        cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, -1.0, 1.0),
        "cylinder.radius",
        "负半径",
    );
    assert_error_code(
        cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, f64::NAN, 1.0),
        "cylinder.radius",
        "NaN 半径",
    );
    assert_error_code(
        cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0, 0.0),
        "cylinder.height",
        "零高",
    );
    assert_error_code(
        cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0, -3.0),
        "cylinder.height",
        "负高",
    );
}

#[test]
fn cone_solid_rejects_invalid_parameters() {
    assert_error_code(
        cone_solid(
            Point3::new(0.0, f64::INFINITY, 0.0),
            Vec3::Z,
            Vec3::X,
            1.0,
            1.0,
        ),
        "cone.origin",
        "非有限起点",
    );
    assert_error_code(
        cone_solid(Point3::ORIGIN, Vec3::ZERO, Vec3::X, 1.0, 1.0),
        "cone.axis",
        "零轴",
    );
    assert_error_code(
        cone_solid(Point3::ORIGIN, Vec3::Z, Vec3::ZERO, 1.0, 1.0),
        "cone.x-axis",
        "零参考轴",
    );
    assert_error_code(
        cone_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 0.0, 1.0),
        "cone.base-radius",
        "零底半径",
    );
    assert_error_code(
        cone_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0, 0.0),
        "cone.height",
        "零高",
    );
}

#[test]
fn torus_solid_rejects_invalid_parameters() {
    assert_error_code(
        torus_solid(Point3::ORIGIN, Vec3::ZERO, Vec3::X, 1.0, 0.5),
        "torus.axis",
        "零轴",
    );
    assert_error_code(
        torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 0.0, 0.5),
        "torus.major-radius",
        "零环半径",
    );
    assert_error_code(
        torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0, 0.0),
        "torus.minor-radius",
        "零管半径",
    );
    assert_error_code(
        torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0, 1.0),
        "torus.minor-radius",
        "管半径=环半径（horn torus 退化）",
    );
    assert_error_code(
        torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0, 1.5),
        "torus.minor-radius",
        "管半径>环半径（自交）",
    );
}

#[test]
fn analytic_constructors_agree_with_revolve_solid_reference() {
    // 与既有 revolve_solid（三角形母线整周旋转）的体积/面积对拍，确认解析
    // 构造器不是"另一套近似"。
    use geom_core::curve::{Curve, PolylineCurve};
    use geom_ops::revolve_solid;

    let triangle = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(1.0, 0.0, 0.0),
            point(0.0, 0.0, 3.0),
        ],
        closed: true,
    });
    let revolved = revolve_solid(&triangle, Point3::ORIGIN, Vec3::Z, TAU).expect("旋转三角");
    let cone = cone_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0, 3.0).expect("解析圆锥");
    assert_relative(
        solid_volume(&cone, 1e-9).expect("解析圆锥体积"),
        solid_volume(&revolved, 1e-9).expect("旋转圆锥体积"),
        1e-9,
        "圆锥体积对拍",
    );
    assert_relative(
        solid_area(&cone, 1e-9).expect("解析圆锥面积"),
        solid_area(&revolved, 1e-9).expect("旋转圆锥面积"),
        1e-9,
        "圆锥面积对拍",
    );
}
