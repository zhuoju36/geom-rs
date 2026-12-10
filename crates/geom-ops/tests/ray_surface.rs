//! P4 射线 × 曲面验收测试：解析闭式（plane/sphere/cylinder/cone/torus）与
//! NURBS/旋转/拉伸的 patch + Newton 数值路径。

use std::f64::consts::FRAC_PI_4;

use geom_core::curve::{Curve, LineCurve};
use geom_core::math::{Point3, Vec3};
use geom_core::surface::{
    ConeSurface, CylinderSurface, ExtrusionSurface, NurbsSurface, PlaneSurface, RevolutionSurface,
    SphereSurface, TorusSurface,
};
use geom_core::Surface;

use geom_ops::{ray_surface, ray_surface_all, RaySurfaceError, RaySurfaceOptions};

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{label}: 实际 {actual:.17}，期望 {expected:.17}，差 {:.3e} 超过容差 {tolerance:.3e}",
        (actual - expected).abs()
    );
}

fn assert_point_close(actual: Point3, expected: Point3, tolerance: f64, label: &str) {
    assert!(
        actual.distance_to(expected) <= tolerance,
        "{label}: 实际 {actual:?}，期望 {expected:?}，差 {:.3e} 超过容差 {tolerance:.3e}",
        actual.distance_to(expected)
    );
}

fn plane_z0() -> Surface {
    Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
    })
}

fn sphere(radius: f64) -> Surface {
    Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius,
    })
}

fn cylinder(radius: f64) -> Surface {
    Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius,
    })
}

fn cone(half_angle: f64) -> Surface {
    Surface::Cone(ConeSurface {
        apex: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        half_angle,
    })
}

fn torus(major: f64, minor: f64) -> Surface {
    Surface::Torus(TorusSurface {
        center: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: major,
        minor_radius: minor,
    })
}

fn nurbs_plane() -> Surface {
    Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![point(0.0, 0.0, 0.0), point(0.0, 1.0, 0.0)],
            vec![point(1.0, 0.0, 0.0), point(1.0, 1.0, 0.0)],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    })
}

fn options(deflection: f64, max_distance: Option<f64>) -> RaySurfaceOptions {
    RaySurfaceOptions {
        max_distance,
        deflection,
    }
}

/* ───────────────────────── 1. 平面精确 ───────────────────────── */

#[test]
fn plane_downward_hit_is_analytic_with_exact_distance() {
    let surface = plane_z0();
    let hit = ray_surface(
        &surface,
        point(0.0, 0.0, 1.0),
        Vec3::new(0.0, 0.0, -1.0),
        &RaySurfaceOptions::default(),
    )
    .expect("方向合法")
    .expect("应命中平面 z=0");

    assert_close(hit.distance, 1.0, 1e-12, "distance");
    assert_point_close(hit.point, point(0.0, 0.0, 0.0), 1e-12, "point");
    assert_close(hit.u, 0.0, 1e-12, "u");
    assert_close(hit.v, 0.0, 1e-12, "v");
    assert!(hit.analytic, "平面必须走解析闭式");
    assert!(
        (hit.normal.length() - 1.0).abs() <= 1e-12,
        "法线应为单位向量，实际 {}",
        hit.normal.length()
    );
    assert!(
        hit.normal.dot(Vec3::Z).abs() >= 1.0 - 1e-12,
        "平面法线应平行于 ±Z，实际 {:?}",
        hit.normal
    );
    assert!(
        hit.is_on_ray(point(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, -1.0), 1e-12),
        "命中点应满足 point = origin + unit * distance"
    );
}

#[test]
fn plane_oblique_hit_reports_parameters() {
    let surface = plane_z0();
    // 从 (0,0,2) 沿 (1,0,-1)/√2：t = 2√2，落点 (2,0,0) → u=2, v=0。
    let hit = ray_surface(
        &surface,
        point(0.0, 0.0, 2.0),
        Vec3::new(1.0, 0.0, -1.0),
        &RaySurfaceOptions::default(),
    )
    .expect("方向合法")
    .expect("斜射应命中");
    assert_close(hit.distance, 2.0 * 2.0f64.sqrt(), 1e-12, "distance");
    assert_point_close(hit.point, point(2.0, 0.0, 0.0), 1e-12, "point");
    assert_close(hit.u, 2.0, 1e-12, "u");
    assert_close(hit.v, 0.0, 1e-12, "v");
}

/* ───────────────────────── 2. 球：两个命中 ───────────────────────── */

#[test]
fn sphere_through_center_has_two_hits_at_zero_and_two() {
    let surface = sphere(1.0);
    // 起点在球面 (0,0,-1)，朝 +Z 穿过球心：t=0 与 t=2。
    let hits = ray_surface_all(
        &surface,
        point(0.0, 0.0, -1.0),
        Vec3::Z,
        &RaySurfaceOptions::default(),
    )
    .expect("方向合法");
    assert_eq!(hits.len(), 2, "过球心应有两个命中，实际 {hits:?}");
    assert_close(hits[0].distance, 0.0, 1e-12, "第 1 个 distance");
    assert_close(hits[1].distance, 2.0, 1e-12, "第 2 个 distance");
    assert_point_close(hits[0].point, point(0.0, 0.0, -1.0), 1e-12, "第 1 个 point");
    assert_point_close(hits[1].point, point(0.0, 0.0, 1.0), 1e-12, "第 2 个 point");
    assert!(hits[0].analytic && hits[1].analytic, "球面走解析闭式");
    // 起点在球面时最近命中 distance=0；ray_surface 取最近的那个。
    let nearest = ray_surface(
        &surface,
        point(0.0, 0.0, -1.0),
        Vec3::Z,
        &RaySurfaceOptions::default(),
    )
    .expect("方向合法")
    .expect("应命中");
    assert_close(nearest.distance, 0.0, 1e-12, "最近命中");
}

#[test]
fn sphere_parameters_and_normals_round_trip() {
    let surface = sphere(2.0);
    // 从外部 (5,0,0) 沿 -X 命中 (2,0,0)：u=0, v=0，法线 ±X。
    let hit = ray_surface(
        &surface,
        point(5.0, 0.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        &RaySurfaceOptions::default(),
    )
    .expect("方向合法")
    .expect("应命中");
    assert_close(hit.distance, 3.0, 1e-12, "distance");
    assert_close(hit.u, 0.0, 1e-12, "u");
    assert_close(hit.v, 0.0, 1e-12, "v");
    assert!(
        hit.normal.dot(Vec3::X).abs() >= 1.0 - 1e-12,
        "球面法线应沿径向，实际 {:?}",
        hit.normal
    );
}

/* ───────────────────────── 3. 圆柱：解析距离 1−x0 ───────────────────────── */

#[test]
fn cylinder_radial_hit_distance_is_one_minus_x0() {
    let surface = cylinder(1.0);
    let x0 = 0.25;
    let hit = ray_surface(
        &surface,
        point(x0, 0.0, 0.5),
        Vec3::X,
        &RaySurfaceOptions::default(),
    )
    .expect("方向合法")
    .expect("径向射线应命中圆柱");

    let expected = 1.0 - x0;
    assert_close(hit.distance, expected, 1e-12, "distance = 1 - x0");
    assert_point_close(hit.point, point(1.0, 0.0, 0.5), 1e-12, "point");
    assert_close(hit.u, 0.0, 1e-12, "u");
    assert_close(hit.v, 0.5, 1e-12, "v");
    assert!(hit.analytic, "圆柱必须走解析闭式");
    assert!(
        hit.normal.dot(Vec3::X).abs() >= 1.0 - 1e-12,
        "圆柱法线应沿径向，实际 {:?}",
        hit.normal
    );
}

#[test]
fn cylinder_all_hits_covers_near_and_far_walls() {
    let surface = cylinder(1.0);
    let hits = ray_surface_all(
        &surface,
        point(-2.0, 0.0, 0.0),
        Vec3::X,
        &RaySurfaceOptions::default(),
    )
    .expect("方向合法");
    assert_eq!(hits.len(), 2, "从外部穿过圆柱应有近/远两个壁面命中");
    assert_close(hits[0].distance, 1.0, 1e-12, "近壁");
    assert_close(hits[1].distance, 3.0, 1e-12, "远壁");
    assert_close(hits[0].u, std::f64::consts::PI, 1e-12, "近壁 u=π");
    assert_close(hits[1].u, 0.0, 1e-12, "远壁 u=0");
}

/* ───────────────────────── 4. NURBS 平面 = 解析平面 ───────────────────────── */

#[test]
fn nurbs_plane_matches_analytic_plane_within_1e_9() {
    let analytic = plane_z0();
    let nurbs = nurbs_plane();
    let origin = point(0.25, 0.25, 1.0);
    let direction = Vec3::new(0.0, 0.0, -1.0);
    let analytic_hit = ray_surface(&analytic, origin, direction, &RaySurfaceOptions::default())
        .expect("方向合法")
        .expect("解析平面应命中");
    let nurbs_hit = ray_surface(&nurbs, origin, direction, &RaySurfaceOptions::default())
        .expect("方向合法")
        .expect("NURBS 平面应命中");

    assert!(
        !nurbs_hit.analytic,
        "NURBS 平面不是解析曲面，analytic 必须为 false"
    );
    assert_close(
        nurbs_hit.distance,
        analytic_hit.distance,
        1e-9,
        "NURBS/解析距离差",
    );
    assert_close(nurbs_hit.distance, 1.0, 1e-9, "NURBS distance");
    assert_point_close(nurbs_hit.point, point(0.25, 0.25, 0.0), 1e-9, "NURBS point");
    assert_close(nurbs_hit.u, 0.25, 1e-9, "NURBS u");
    assert_close(nurbs_hit.v, 0.25, 1e-9, "NURBS v");
    assert!(
        nurbs_hit.normal.dot(Vec3::Z).abs() >= 1.0 - 1e-9,
        "NURBS 平面法线应沿 ±Z，实际 {:?}",
        nurbs_hit.normal
    );
}

#[test]
fn curved_nurbs_patch_hit_is_refined_to_the_exact_surface() {
    // 二次 NURBS/Bezier 曲面 S(u,v) = (u, v, v²)：射线从 (0.5,0.25,2) 沿 -Z
    // 命中 (0.5,0.25,0.0625)，距离 1.9375。用 Newton 精化应达到 1e-9 以内。
    let surface = Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 2,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        control_points: vec![
            vec![
                point(0.0, 0.0, 0.0),
                point(0.0, 0.5, 0.0),
                point(0.0, 1.0, 1.0),
            ],
            vec![
                point(1.0, 0.0, 0.0),
                point(1.0, 0.5, 0.0),
                point(1.0, 1.0, 1.0),
            ],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    });
    let hit = ray_surface(
        &surface,
        point(0.5, 0.25, 2.0),
        Vec3::new(0.0, 0.0, -1.0),
        &options(1e-4, None),
    )
    .expect("方向合法")
    .expect("应命中二次 NURBS 曲面");
    assert!(!hit.analytic, "NURBS 走数值路径");
    assert_close(hit.distance, 1.9375, 1e-9, "distance");
    assert_point_close(hit.point, point(0.5, 0.25, 0.0625), 1e-9, "point");
    assert_close(hit.u, 0.5, 1e-9, "u");
    assert_close(hit.v, 0.25, 1e-9, "v");
    // S_u=(1,0,0)，S_v=(0,1,2v)，叉积 → (0,-0.5,1)/√1.25。
    let expected = Vec3::new(0.0, -0.5, 1.0).normalized().expect("非零");
    assert!(
        hit.normal.dot(expected).abs() >= 1.0 - 1e-9,
        "曲面法线应为 ±(0,-0.5,1) 方向，实际 {:?}",
        hit.normal
    );
}

#[test]
fn nurbs_honors_max_distance() {
    let surface = nurbs_plane();
    let origin = point(0.5, 0.5, 1.0);
    let direction = Vec3::new(0.0, 0.0, -1.0);
    assert_eq!(
        ray_surface(&surface, origin, direction, &options(1e-3, Some(0.5))).expect("方向合法"),
        None,
        "NURBS 数值路径也必须应用 max_distance"
    );
    assert!(
        ray_surface(&surface, origin, direction, &options(1e-3, Some(1.0)))
            .expect("方向合法")
            .is_some(),
        "max_distance 恰好等于命中距离时应保留"
    );
}

#[test]
fn oblique_torus_hits_satisfy_the_implicit_quartic() {
    let (major, minor) = (2.0, 0.5);
    let surface = torus(major, minor);
    let origin = point(4.0, 0.0, 4.0);
    let direction = Vec3::new(-1.0, 0.2, -2.0);
    let hits = ray_surface_all(&surface, origin, direction, &RaySurfaceOptions::default())
        .expect("方向合法");
    assert!(!hits.is_empty(), "斜射线应命中圆环");
    let unit = direction.normalized().expect("方向非零");
    for hit in &hits {
        assert!(hit.analytic);
        let target = origin + unit * hit.distance;
        assert!(
            hit.point.distance_to(target) <= 1e-9 * (1.0 + hit.distance),
            "命中点必须落在射线上：point={:?}, target={target:?}",
            hit.point
        );
        let rho_squared = hit.point.x * hit.point.x + hit.point.y * hit.point.y;
        let sum = hit.point.x * hit.point.x
            + hit.point.y * hit.point.y
            + hit.point.z * hit.point.z
            + major * major
            - minor * minor;
        let residual = (sum * sum - 4.0 * major * major * rho_squared).abs();
        let scale = 1.0 + hit.point.to_vec3().length();
        assert!(
            residual <= 1e-9 * scale.powi(4),
            "圆环隐式方程残差 {residual:.3e} 超过 1e-9×尺度⁴"
        );
        assert!(
            (hit.normal.length() - 1.0).abs() <= 1e-12,
            "圆环法线应为单位向量"
        );
    }
}

/* ───────────────────────── 5. 打空 / 退化方向 / max_distance ───────────────────────── */

#[test]
fn miss_returns_none_and_empty_vec() {
    let surface = plane_z0();
    // 朝 +Z 远离平面。
    assert_eq!(
        ray_surface(
            &surface,
            point(0.0, 0.0, 1.0),
            Vec3::Z,
            &RaySurfaceOptions::default()
        )
        .expect("方向合法"),
        None,
        "远离平面应返回 None"
    );
    assert!(
        ray_surface_all(
            &surface,
            point(0.0, 0.0, 1.0),
            Vec3::Z,
            &RaySurfaceOptions::default()
        )
        .expect("方向合法")
        .is_empty(),
        "远离平面的全部命中应为空"
    );
    // 球外偏射：与球无交。
    assert_eq!(
        ray_surface(
            &sphere(1.0),
            point(3.0, 0.0, 0.0),
            Vec3::Y,
            &RaySurfaceOptions::default()
        )
        .expect("方向合法"),
        None,
        "偏球射线应返回 None"
    );
}

#[test]
fn zero_and_non_finite_directions_are_degenerate_errors() {
    let surface = plane_z0();
    for direction in [
        Vec3::new(0.0, 0.0, 0.0),
        Vec3::new(f64::NAN, 0.0, 1.0),
        Vec3::new(0.0, f64::INFINITY, 0.0),
    ] {
        assert_eq!(
            ray_surface(
                &surface,
                Point3::ORIGIN,
                direction,
                &RaySurfaceOptions::default()
            ),
            Err(RaySurfaceError::DegenerateRay),
            "方向 {direction:?} 应报 DegenerateRay"
        );
        assert_eq!(
            ray_surface_all(
                &surface,
                Point3::ORIGIN,
                direction,
                &RaySurfaceOptions::default()
            ),
            Err(RaySurfaceError::DegenerateRay),
            "方向 {direction:?} 应报 DegenerateRay"
        );
    }
}

#[test]
fn max_distance_truncates_hits() {
    let surface = plane_z0();
    let origin = point(0.0, 0.0, 1.0);
    let direction = Vec3::new(0.0, 0.0, -1.0);
    // 限制 0.5：平面在 1.0 处，截断生效。
    assert_eq!(
        ray_surface(&surface, origin, direction, &options(1e-3, Some(0.5))).expect("方向合法"),
        None,
        "max_distance=0.5 应截断 distance=1 的命中"
    );
    // 限制 1.5：命中保留。
    let hit = ray_surface(&surface, origin, direction, &options(1e-3, Some(1.5)))
        .expect("方向合法")
        .expect("max_distance=1.5 应保留命中");
    assert_close(hit.distance, 1.0, 1e-12, "被保留命中 distance");
    // 恰好等于命中距离也保留。
    assert!(
        ray_surface(&surface, origin, direction, &options(1e-3, Some(1.0)))
            .expect("方向合法")
            .is_some(),
        "max_distance 恰好等于命中距离时应保留"
    );
}

/* ───────────────────────── 附加：cone / torus / revolution / extrusion ───────────────────────── */

#[test]
fn cone_ray_hits_both_sides_of_the_circle() {
    // half_angle=45°，z=v、半径=|v|；z=1 处是半径 1 的圆。
    let surface = cone(FRAC_PI_4);
    let hits = ray_surface_all(
        &surface,
        point(2.0, 0.0, 1.0),
        Vec3::new(-1.0, 0.0, 0.0),
        &RaySurfaceOptions::default(),
    )
    .expect("方向合法");
    assert_eq!(hits.len(), 2, "应穿过 z=1 圆的左右两侧，实际 {hits:?}");
    assert_close(hits[0].distance, 1.0, 1e-9, "近侧");
    assert_close(hits[1].distance, 3.0, 1e-9, "远侧");
    assert_point_close(hits[0].point, point(1.0, 0.0, 1.0), 1e-9, "近侧 point");
    assert_point_close(hits[1].point, point(-1.0, 0.0, 1.0), 1e-9, "远侧 point");
    assert_close(hits[0].v, 1.0, 1e-9, "近侧 v");
    assert_close(hits[1].v, 1.0, 1e-9, "远侧 v");
    assert_close(hits[1].u, std::f64::consts::PI, 1e-9, "远侧 u");
    assert!(hits.iter().all(|hit| hit.analytic));
}

#[test]
fn torus_ray_through_tube_has_two_hits() {
    // R=2、r=0.5；从 (2,0,5) 沿 -Z 穿过管子顶部/底部。
    let surface = torus(2.0, 0.5);
    let hits = ray_surface_all(
        &surface,
        point(2.0, 0.0, 5.0),
        Vec3::new(0.0, 0.0, -1.0),
        &RaySurfaceOptions::default(),
    )
    .expect("方向合法");
    assert_eq!(hits.len(), 2, "应命中管子上/下壁，实际 {hits:?}");
    assert_close(hits[0].distance, 4.5, 1e-9, "上壁");
    assert_close(hits[1].distance, 5.5, 1e-9, "下壁");
    assert_point_close(hits[0].point, point(2.0, 0.0, 0.5), 1e-9, "上壁 point");
    assert_point_close(hits[1].point, point(2.0, 0.0, -0.5), 1e-9, "下壁 point");
    assert_close(hits[0].u, 0.0, 1e-9, "上壁 u");
    assert_close(hits[0].v, std::f64::consts::FRAC_PI_2, 1e-9, "上壁 v=π/2");
    assert!(
        hits[0].normal.dot(Vec3::Z).abs() >= 1.0 - 1e-9,
        "上壁法线应沿 ±Z，实际 {:?}",
        hits[0].normal
    );
    assert!(hits.iter().all(|hit| hit.analytic));
}

fn line_profile(start: Point3, end: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start,
        end,
    })
}

#[test]
fn revolution_surface_numeric_hit_is_not_analytic() {
    // 半径 1 的竖直线段绕 Z 轴整周旋转 → 半径 1 的圆柱面。
    let surface = Surface::Revolution(RevolutionSurface {
        curve: line_profile(point(1.0, 0.0, 0.0), point(1.0, 0.0, 2.0)),
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: None,
        v_domain: None,
    });
    let hit = ray_surface(
        &surface,
        point(2.0, 0.0, 1.0),
        Vec3::new(-1.0, 0.0, 0.0),
        &RaySurfaceOptions::default(),
    )
    .expect("方向合法")
    .expect("应命中旋转面");
    assert!(!hit.analytic, "旋转面走数值路径，analytic=false");
    assert_close(hit.distance, 1.0, 1e-6, "distance");
    assert_point_close(hit.point, point(1.0, 0.0, 1.0), 1e-6, "point");
    assert_close(hit.u, 0.0, 1e-6, "u");
    assert_close(hit.v, 0.5, 1e-6, "v");
}

#[test]
fn extrusion_surface_numeric_hit_is_not_analytic() {
    // 线段 x=1、z∈[0,2] 沿 +Y 拉伸 → 平面 x=1（z∈[0,2]）。
    let surface = Surface::Extrusion(ExtrusionSurface {
        profile: line_profile(point(1.0, 0.0, 0.0), point(1.0, 0.0, 2.0)),
        vector: Vec3::new(0.0, 2.0, 0.0),
        u_domain: None,
        v_domain: None,
    });
    let hit = ray_surface(
        &surface,
        point(2.0, 0.0, 1.0),
        Vec3::new(-1.0, 0.0, 0.0),
        &RaySurfaceOptions::default(),
    )
    .expect("方向合法")
    .expect("应命中拉伸面");
    assert!(!hit.analytic, "拉伸面走数值路径，analytic=false");
    assert_close(hit.distance, 1.0, 1e-6, "distance");
    assert_point_close(hit.point, point(1.0, 0.0, 1.0), 1e-6, "point");
}

#[test]
fn hits_are_sorted_ascending_for_all_surface_kinds() {
    let surfaces = [sphere(1.0), cylinder(1.0), cone(FRAC_PI_4), torus(2.0, 0.5)];
    for surface in surfaces {
        let hits = ray_surface_all(
            &surface,
            point(0.0, 0.0, -10.0),
            Vec3::Z,
            &RaySurfaceOptions::default(),
        )
        .expect("方向合法");
        for window in hits.windows(2) {
            assert!(
                window[0].distance <= window[1].distance,
                "{} 的命中未按 distance 升序",
                surface.kind()
            );
        }
        for hit in &hits {
            assert!(
                hit.is_on_ray(point(0.0, 0.0, -10.0), Vec3::Z, 1e-9) || !hit.analytic,
                "解析命中点必须落在射线上"
            );
        }
    }
}

#[test]
fn analytic_and_numeric_errors_have_stable_display() {
    assert_eq!(
        RaySurfaceError::DegenerateRay.to_string(),
        "ray-surface.degenerate-ray: 射线方向向量长度为零或非有限"
    );
}
