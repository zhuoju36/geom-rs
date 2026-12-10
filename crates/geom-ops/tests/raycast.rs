//! 射线求交验收测试：平面精确、曲面近似、面序号、最近命中、零方向错误与性能。

use std::time::Instant;

use geom_core::brep::Face;
use geom_core::math::{Point3, Vec3};
use geom_core::Brep;
use geom_ops::{
    box_solid, cylinder_solid, raycast_brep, raycast_brep_with_options, torus_solid, RaycastError,
    RaycastOptions, RaycastScene,
};

const BOX_TOLERANCE: f64 = 1e-12;

fn unit_box() -> Brep {
    box_solid(Point3::ORIGIN, Vec3::new(1.0, 1.0, 1.0)).expect("单位立方体")
}

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/* ───────────────────────── 平面精确路径 ───────────────────────── */

/// 单位立方体的 `face` 序号来自 [`Brep::faces`] 的构造顺序：
/// `box_solid` 依次追加 0 = z−、1 = z+、2 = y−、3 = x+、4 = y+、5 = x−。
#[test]
fn unit_box_face_enumeration_matches_brep_faces_order() {
    let brep = unit_box();
    let directions = [
        (point(0.0, 0.0, 5.0), Vec3::new(0.0, 0.0, -1.0), 1),
        (point(0.0, 0.0, -5.0), Vec3::new(0.0, 0.0, 1.0), 0),
        (point(5.0, 0.0, 0.0), Vec3::new(-1.0, 0.0, 0.0), 3),
        (point(-5.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 5),
        (point(0.0, 5.0, 0.0), Vec3::new(0.0, -1.0, 0.0), 4),
        (point(0.0, -5.0, 0.0), Vec3::new(0.0, 1.0, 0.0), 2),
    ];
    for (origin, direction, expected_face) in directions {
        let hit = raycast_brep(&brep, origin, direction)
            .expect("单位方向不退化")
            .expect("应命中立方体");
        assert_eq!(
            hit.face, expected_face,
            "从 {origin:?} 沿 {direction:?} 应命中 faces[{expected_face}]"
        );
        assert!(
            (hit.distance - 4.5).abs() <= BOX_TOLERANCE,
            "平面解析距离应为 4.5，实际 {}",
            hit.distance
        );
    }
}

#[test]
fn unit_box_downward_hit_is_analytic() {
    let brep = unit_box();
    let origin = point(0.0, 0.0, 5.0);
    let hit = raycast_brep(&brep, origin, Vec3::new(0.0, 0.0, -1.0))
        .expect("方向合法")
        .expect("应命中");
    assert_eq!(hit.face, 1, "沿 -Z 先命中 z+ 面（faces[1]）");
    assert!(
        (hit.distance - 4.5).abs() <= BOX_TOLERANCE,
        "distance 应为 4.5，实际 {:.17}",
        hit.distance
    );
    assert!(
        (hit.point - point(0.0, 0.0, 0.5)).length() <= BOX_TOLERANCE,
        "point 应为 (0,0,0.5)，实际 {:?}",
        hit.point
    );
    let normal = hit.normal.expect("平面应给出法线");
    assert!((normal.length() - 1.0).abs() <= 1e-12, "法线应为单位向量");
    assert!(
        (normal - Vec3::new(0.0, 0.0, 1.0)).length() <= 1e-12,
        "z+ 面法线为 +Z"
    );
}

#[test]
fn non_normalized_direction_uses_meter_distance() {
    let brep = unit_box();
    let hit = raycast_brep(&brep, point(0.0, 0.0, 5.0), Vec3::new(0.0, 0.0, -3.0))
        .expect("方向合法")
        .expect("应命中");
    // 内部归一化：direction 缩放不改变 distance 的米制口径。
    assert!((hit.distance - 4.5).abs() <= BOX_TOLERANCE);
    assert!((hit.point - point(0.0, 0.0, 0.5)).length() <= BOX_TOLERANCE);
}

#[test]
fn multi_hit_takes_nearest() {
    let brep = unit_box();
    // 同一射线会穿过 z+ 面（4.5）与 z− 面（5.5），必须取最近的 4.5。
    let hit = raycast_brep(&brep, point(0.0, 0.0, 5.0), Vec3::new(0.0, 0.0, -1.0))
        .expect("方向合法")
        .expect("应命中");
    assert_eq!(hit.face, 1);
    assert!((hit.distance - 4.5).abs() <= BOX_TOLERANCE);
}

/// 背面/反向语义：本实现不做背面剔除，也不按 `face.reversed` 翻转法线。
///
/// origin 在实体内部朝外打，命中的是那张面的几何背面；只要 `distance > 0`
/// 就是合法命中，法线仍返回曲面自身的法线（可能与射线同向）。
#[test]
fn inside_to_outside_hits_back_side_with_unoriented_normal() {
    let brep = unit_box();
    let hit = raycast_brep(&brep, Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0))
        .expect("方向合法")
        .expect("内部朝外打应命中 z+ 面的背面");
    assert_eq!(hit.face, 1);
    assert!((hit.distance - 0.5).abs() <= BOX_TOLERANCE);
    assert!((hit.point - point(0.0, 0.0, 0.5)).length() <= BOX_TOLERANCE);
    let normal = hit.normal.expect("平面应给出法线");
    // 未定向：命中背面时法线与射线同向（+Z），不翻成 -Z。
    assert!(
        (normal - Vec3::new(0.0, 0.0, 1.0)).length() <= 1e-12,
        "背面命中仍返回曲面法线 +Z，实际 {normal:?}"
    );
}

#[test]
fn miss_returns_none() {
    let brep = unit_box();
    // 从侧面外打空。
    assert!(
        raycast_brep(&brep, point(10.0, 0.0, 10.0), Vec3::new(0.0, 0.0, -1.0))
            .expect("方向合法")
            .is_none()
    );
    // 从面上方朝远离实体的方向打。
    assert!(
        raycast_brep(&brep, point(0.0, 0.0, 5.0), Vec3::new(0.0, 0.0, 1.0))
            .expect("方向合法")
            .is_none()
    );
}

#[test]
fn degenerate_direction_is_an_error_not_a_miss() {
    let brep = unit_box();
    assert_eq!(
        raycast_brep(&brep, Point3::ORIGIN, Vec3::ZERO),
        Err(RaycastError::DegenerateRay)
    );
    assert_eq!(
        raycast_brep(&brep, Point3::ORIGIN, Vec3::new(f64::NAN, 0.0, 0.0)),
        Err(RaycastError::DegenerateRay)
    );
    // 场景复用路径同样把零方向当参数错误。
    let scene = RaycastScene::new(&brep);
    assert_eq!(
        scene.raycast(Point3::ORIGIN, Vec3::new(0.0, 0.0, 0.0)),
        Err(RaycastError::DegenerateRay)
    );
    assert_eq!(
        RaycastError::DegenerateRay.to_string(),
        "raycast.degenerate-ray: 射线方向向量长度为零或非有限"
    );
}

/* ───────────────────────── 曲面（三角化近似）路径 ───────────────────────── */

/// 圆柱实体面序号：0 = 侧面（`Surface::Cylinder`）、1 = 底面、2 = 顶面。
#[test]
fn cylinder_axis_hit_on_cap_is_analytic() {
    let brep = cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 2.0, 4.0).expect("圆柱");
    let top = raycast_brep(&brep, point(0.0, 0.0, 10.0), Vec3::new(0.0, 0.0, -1.0))
        .expect("方向合法")
        .expect("应命中顶盖");
    assert_eq!(top.face, 2, "顶盖是 faces[2]");
    assert!(
        (top.distance - 6.0).abs() <= BOX_TOLERANCE,
        "顶盖是平面，distance 应精确为 6.0，实际 {:.17}",
        top.distance
    );

    let bottom = raycast_brep(&brep, point(0.0, 0.0, -10.0), Vec3::new(0.0, 0.0, 1.0))
        .expect("方向合法")
        .expect("应命中底盖");
    assert_eq!(bottom.face, 1, "底盖是 faces[1]");
    // 底盖在 z=0：从 z=-10 沿 +Z 打到它，distance = 10（平面解析精确）。
    assert!(
        (bottom.distance - 10.0).abs() <= BOX_TOLERANCE,
        "底盖解析距离应为 10.0，实际 {:.17}",
        bottom.distance
    );
}

/// 径向命中圆柱侧面：曲面路径按弦高容差三角化，距离只有三角化精度。
///
/// 刻意避开 y=0（u=0 seam，三角形顶点恰好落在 x=2 上会得到“巧合精确”），
/// 让射线打在两个三角形顶点之间的曲面片内：解析值
/// `distance = 10 - sqrt(2² - 0.37²) ≈ 8.034522958669`。
/// 这里显式把弦高容差设为 `1e-3`，实测误差打印在下；断言 `<= 1e-3`。
#[test]
fn cylinder_side_hit_is_within_chord_tolerance() {
    let brep = cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 2.0, 4.0).expect("圆柱");
    let options = RaycastOptions {
        deflection: Some(1e-3),
        ..RaycastOptions::default()
    };
    let scene = RaycastScene::with_options(&brep, options);
    let hit = scene
        .raycast(point(10.0, 0.37, 2.0), Vec3::new(-1.0, 0.0, 0.0))
        .expect("方向合法")
        .expect("应命中圆柱侧面");
    assert_eq!(hit.face, 0, "侧面是 faces[0]");
    let analytic = 10.0 - (4.0_f64 - 0.37_f64 * 0.37).sqrt();
    let error = (hit.distance - analytic).abs();
    println!(
        "cylinder side: triangles={}, distance={:.12}, analytic={analytic:.12}, |error|={:.3e}, deflection=1e-3",
        scene.triangle_count(),
        hit.distance,
        error
    );
    assert!(
        error <= 1e-3,
        "弦高容差 1e-3 下距离误差应 <= 1e-3，实际 {error:.3e}（distance {}）",
        hit.distance
    );
    assert!(
        (hit.point.x - (4.0_f64 - 0.37_f64 * 0.37).sqrt()).abs() <= 1e-3,
        "命中点应在 x≈√(4−0.37²) 的圆柱面上，实际 {:?}",
        hit.point
    );
    let normal = hit.normal.expect("三角化应给出三角形法线");
    assert!((normal.length() - 1.0).abs() <= 1e-9);
}

#[test]
fn torus_top_hit_reports_face_zero_and_single_face() {
    let brep = torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 2.0, 0.5).expect("圆环");
    let options = RaycastOptions {
        deflection: Some(3e-3),
        ..RaycastOptions::default()
    };
    let scene = RaycastScene::with_options(&brep, options);
    let hit = scene
        .raycast(point(2.0, 0.0, 5.0), Vec3::new(0.0, 0.0, -1.0))
        .expect("方向合法")
        .expect("应命中环面上侧");
    assert_eq!(hit.face, 0, "圆环只有一个面 faces[0]");
    // 解析值：管顶 z = minor_radius = 0.5，从 z=5 向下 distance = 4.5。
    let error = (hit.distance - 4.5).abs();
    println!(
        "torus top: triangles={}, distance={:.12}, analytic=4.5, |error|={:.3e}",
        scene.triangle_count(),
        hit.distance,
        error
    );
    assert!(
        error <= 2e-3,
        "圆环顶命中误差应在弦高容差 1e-3 量级，实际 {error:.3e}"
    );
}

#[test]
fn non_planar_miss_returns_none() {
    let brep = cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 2.0, 4.0).expect("圆柱");
    // 从侧面外沿 -Z 打：圆柱在 z∈[0,4]，射线在 x=10、y=10 处完全打空。
    assert!(
        raycast_brep(&brep, point(10.0, 10.0, 10.0), Vec3::new(0.0, 0.0, -1.0))
            .expect("方向合法")
            .is_none()
    );
    // (1.99, 1.99) 落在顶盖 AABB 内、但在半径 2 的圆形 trim 外：平面解析路径必须
    // 按 UV 多边形拒绝，不能把“命中平面但不在面内”误报为命中。
    assert!(
        raycast_brep(&brep, point(1.99, 1.99, 10.0), Vec3::new(0.0, 0.0, -1.0))
            .expect("方向合法")
            .is_none()
    );
}

#[test]
fn scene_skips_no_faces_for_analytic_primitives() {
    for brep in [
        unit_box(),
        cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 2.0, 4.0).expect("圆柱"),
        torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 2.0, 0.5).expect("圆环"),
    ] {
        let scene = RaycastScene::new(&brep);
        assert!(
            scene.skipped_faces().is_empty(),
            "解析基本体不应有被跳过的面：{:?}",
            scene.skipped_faces()
        );
    }
}

/// 场景可以跳过无法三角化的面；跳过后 `face` 仍必须是原始 `brep.faces` 下标，
/// 不能被场景内部 `Vec` 下标顺移。
#[test]
fn skipped_face_does_not_shift_face_ids() {
    let mut brep = unit_box();
    let broken = brep.faces.len();
    // surface 索引越界的面：两条路径都无法构建几何，必须被跳过。
    brep.faces.push(Face {
        surface: brep.surfaces.len(),
        loops: Vec::new(),
        reversed: false,
    });
    let scene = RaycastScene::new(&brep);
    assert_eq!(scene.skipped_faces(), &[broken]);
    let hit = scene
        .raycast(point(0.0, 0.0, 5.0), Vec3::new(0.0, 0.0, -1.0))
        .expect("方向合法")
        .expect("应命中立方体");
    assert_eq!(hit.face, 1, "跳过的面不能改变其它面的 faceId");
}

#[test]
fn options_return_errors_for_degenerate_direction_before_work() {
    let brep = unit_box();
    assert_eq!(
        raycast_brep_with_options(&brep, Point3::ORIGIN, Vec3::ZERO, RaycastOptions::default()),
        Err(RaycastError::DegenerateRay)
    );
}

/* ───────────────────────── 性能 ───────────────────────── */

#[test]
fn raycast_scene_is_fast() {
    // 圆环是双曲率面：1 万三角面量级，能真正走到逐三角形 AABB + ray-triangle。
    let brep = torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 2.0, 0.5).expect("圆环");
    let options = RaycastOptions {
        deflection: Some(3e-3),
        ..RaycastOptions::default()
    };
    let build_start = Instant::now();
    let scene = RaycastScene::with_options(&brep, options);
    let build = build_start.elapsed();
    let triangles = scene.triangle_count();
    assert!(
        (8_000..=30_000).contains(&triangles),
        "性能场景应达到 1 万三角面量级，实际 {triangles}"
    );

    let origin = point(2.0, 0.0, 5.0);
    let direction = Vec3::new(0.0, 0.0, -1.0);
    let warm = scene
        .raycast(origin, direction)
        .expect("方向合法")
        .expect("热身后应命中");
    assert_eq!(warm.face, 0);

    let iterations = 1_000;
    let query_start = Instant::now();
    for _ in 0..iterations {
        let hit = scene
            .raycast(origin, direction)
            .expect("方向合法")
            .expect("应命中");
        assert_eq!(hit.face, 0);
    }
    let per_query = query_start.elapsed().as_secs_f64() / iterations as f64;

    // 冷启动对照：`raycast_brep*` 每次重建场景（含三角化），不是查询本身的成本。
    let cold_start = Instant::now();
    let cold_hit = raycast_brep_with_options(&brep, origin, direction, options)
        .expect("方向合法")
        .expect("应命中");
    let cold = cold_start.elapsed();
    assert_eq!(cold_hit.face, 0);
    println!(
        "raycast perf: torus triangles={}, scene_build={:.3} ms, per_query={:.3} us, cold_raycast_brep={:.3} ms",
        triangles,
        build.as_secs_f64() * 1e3,
        per_query * 1e6,
        cold.as_secs_f64() * 1e3
    );
    if !cfg!(debug_assertions) {
        assert!(
            per_query < 10e-3,
            "单次射线平均 {:.3} ms，超过 10ms 目标",
            per_query * 1e3
        );
    }
}
