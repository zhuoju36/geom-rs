//! M4.4 圆角 / 倒角 / 抽壳测试。
//!
//! 解析对拍：单位盒子单边圆角 `V − (r² − πr²/4)·h`、面积 `6 − 2rh + (πr/2)h
//! − 2(r² − πr²/4)`；单边倒角 `V − d²h/2`、面积 `6 − 2d + √2d − d²`；封闭抽壳
//! `V − (V − 2t)³`、面积 `6 + 6(1−2t)²`；一面开口 `V − (1−t)²(1−t)·…`。

use std::f64::consts::PI;

use geom_adv::{chamfer_edges, fillet_edges, naked_edge_count, shell_solid, PlanarSolid};
use geom_core::{Brep, Point3};

/* ───────────────────────── 辅助 ───────────────────────── */

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn box_brep(min: Point3, max: Point3) -> Brep {
    PlanarSolid::box_from_corners(min, max)
        .expect("盒子平面体")
        .to_brep()
        .expect("盒子 Brep")
}

fn unit_box() -> Brep {
    box_brep(point(0.0, 0.0, 0.0), point(1.0, 1.0, 1.0))
}

fn find_edge(brep: &Brep, a: Point3, b: Point3) -> usize {
    for (index, edge) in brep.edges.iter().enumerate() {
        let start = brep.vertices[edge.vertex_start.expect("起点")].point;
        let end = brep.vertices[edge.vertex_end.expect("终点")].point;
        if (start.approx_eq(a, 1e-9) && end.approx_eq(b, 1e-9))
            || (start.approx_eq(b, 1e-9) && end.approx_eq(a, 1e-9))
        {
            return index;
        }
    }
    panic!("找不到边 {a} → {b}");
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
    assert_eq!(naked_edge_count(brep), 0, "实体必须水密（naked_edges = 0）");
    assert!(!brep.shells.is_empty());
    assert!(brep.flags.closed && brep.flags.solid);
}

fn error_code(result: geom_adv::AdvResult<Brep>) -> &'static str {
    match result {
        Ok(brep) => panic!("期望错误，实际成功：faces={}", brep.faces.len()),
        Err(error) => error.code,
    }
}

/// 圆角单边解析缺角体积（半径 `r`、边长 `length`）。
fn fillet_corner_volume(radius: f64, length: f64) -> f64 {
    (radius * radius - PI * radius * radius / 4.0) * length
}

/// 圆角单边解析缺角面积（两个端盖各一个角）。
fn fillet_corner_area(radius: f64) -> f64 {
    radius * radius - PI * radius * radius / 4.0
}

/* ───────────────────────── 圆角 ───────────────────────── */

#[test]
fn fillet_single_edge_matches_analytic() {
    let brep = unit_box();
    let edge = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
    let radius = 0.2;
    let result = fillet_edges(&brep, &[edge], radius).expect("单边圆角");
    assert_watertight(&result);
    assert_eq!(
        result
            .surfaces
            .iter()
            .filter(|s| s.kind() == "cylinder")
            .count(),
        1
    );
    let volume = geom_ops::solid_volume(&result, 1e-9).expect("体积");
    assert_close(
        volume,
        1.0 - fillet_corner_volume(radius, 1.0),
        1e-9,
        "圆角体积",
    );
    let area = geom_ops::solid_area(&result, 1e-9).expect("面积");
    let expected = 6.0 - 2.0 * radius + PI * radius / 2.0 - 2.0 * fillet_corner_area(radius);
    assert_close(area, expected, 1e-9, "圆角面积");
}

#[test]
fn fillet_two_opposite_edges_matches_analytic() {
    let brep = unit_box();
    let first = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
    let second = find_edge(&brep, point(0.0, 0.0, 0.0), point(0.0, 0.0, 1.0));
    let radius = 0.2;
    let result = fillet_edges(&brep, &[first, second], radius).expect("双非邻边圆角");
    assert_watertight(&result);
    assert_eq!(
        result
            .surfaces
            .iter()
            .filter(|s| s.kind() == "cylinder")
            .count(),
        2
    );
    let volume = geom_ops::solid_volume(&result, 1e-9).expect("体积");
    assert_close(
        volume,
        1.0 - 2.0 * fillet_corner_volume(radius, 1.0),
        1e-9,
        "双圆角体积",
    );
    let area = geom_ops::solid_area(&result, 1e-9).expect("面积");
    let expected = 6.0 - 4.0 * radius + 2.0 * PI * radius / 2.0 - 4.0 * fillet_corner_area(radius);
    assert_close(area, expected, 1e-9, "双圆角面积");
}

#[test]
fn fillet_rejects_shared_vertex_and_large_radius() {
    let brep = unit_box();
    // 两条共享顶点 (1,1,1) 的边：角部相交。
    let vertical = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
    let top = find_edge(&brep, point(1.0, 1.0, 1.0), point(1.0, 0.0, 1.0));
    assert_eq!(
        error_code(fillet_edges(&brep, &[vertical, top], 0.2)),
        "fillet.corner"
    );
    // 半径过大（2r ≥ 边长）。
    assert_eq!(
        error_code(fillet_edges(&brep, &[vertical], 0.6)),
        "fillet.radius"
    );
    // 零/负半径。
    assert_eq!(
        error_code(fillet_edges(&brep, &[vertical], 0.0)),
        "fillet.radius"
    );
}

#[test]
fn fillet_rejects_non_planar_input() {
    use geom_core::curve::{Curve, PolylineCurve};
    use geom_core::Vec3;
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
    let extruded = geom_ops::extrude_solid(&profile, Vec3::Z).expect("拉伸盒子（含拉伸曲面）");
    assert_eq!(
        error_code(fillet_edges(&extruded, &[0], 0.1)),
        "blend.unsupported"
    );
}

/* ───────────────────────── 倒角 ───────────────────────── */

#[test]
fn chamfer_single_edge_matches_analytic() {
    let brep = unit_box();
    let edge = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
    let distance = 0.2;
    let result = chamfer_edges(&brep, &[edge], distance).expect("单边倒角");
    assert_watertight(&result);
    assert_eq!(result.counts().faces, 7);
    let volume = geom_ops::solid_volume(&result, 1e-9).expect("体积");
    assert_close(volume, 1.0 - distance * distance / 2.0, 1e-12, "倒角体积");
    let area = geom_ops::solid_area(&result, 1e-9).expect("面积");
    let expected = 6.0 - 2.0 * distance + 2.0_f64.sqrt() * distance - distance * distance;
    assert_close(area, expected, 1e-12, "倒角面积");
}

#[test]
fn chamfer_two_opposite_edges_matches_analytic() {
    let brep = unit_box();
    let first = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
    let second = find_edge(&brep, point(0.0, 0.0, 0.0), point(0.0, 0.0, 1.0));
    let distance = 0.2;
    let result = chamfer_edges(&brep, &[first, second], distance).expect("双非邻边倒角");
    assert_watertight(&result);
    assert_eq!(result.counts().faces, 8);
    let volume = geom_ops::solid_volume(&result, 1e-9).expect("体积");
    assert_close(volume, 1.0 - distance * distance, 1e-12, "双倒角体积");
}

#[test]
fn chamfer_rejects_shared_vertex_and_large_distance() {
    let brep = unit_box();
    let vertical = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
    let top = find_edge(&brep, point(1.0, 1.0, 1.0), point(1.0, 0.0, 1.0));
    assert_eq!(
        error_code(chamfer_edges(&brep, &[vertical, top], 0.2)),
        "chamfer.corner"
    );
    // 退让点越过邻边端点。
    assert_eq!(
        error_code(chamfer_edges(&brep, &[vertical], 1.2)),
        "chamfer.distance"
    );
    assert_eq!(
        error_code(chamfer_edges(&brep, &[vertical], 0.0)),
        "chamfer.distance"
    );
}

/* ───────────────────────── 抽壳 ───────────────────────── */

#[test]
fn shell_closed_box_matches_analytic() {
    let brep = unit_box();
    let thickness = 0.1;
    let result = shell_solid(&brep, thickness, &[]).expect("封闭抽壳");
    assert_watertight(&result);
    // 封闭抽壳 = 外盒 − 内盒：12 张平面面、2 个闭合壳。
    assert_eq!(result.counts().faces, 12);
    let solid = PlanarSolid::from_brep(&result).expect("抽壳结果应为平面体");
    let volume = solid.volume();
    assert_close(volume, 1.0 - 0.8_f64.powi(3), 1e-12, "封闭抽壳体积");
    let area = solid.area();
    assert_close(area, 6.0 + 6.0 * 0.8 * 0.8, 1e-12, "封闭抽壳面积");
}

#[test]
fn shell_open_face_matches_analytic() {
    let brep = unit_box();
    let thickness = 0.1;
    // 面 1 是 z = 1（顶面，PlanarSolid::box_from_corners 的面序）。
    let result = shell_solid(&brep, thickness, &[1]).expect("一面开口抽壳");
    assert_watertight(&result);
    // 5 个保留面 × 2 + 4 条开口边 rim = 14 张面。
    assert_eq!(result.counts().faces, 14);
    let solid = PlanarSolid::from_brep(&result).expect("抽壳结果应为平面体");
    // 内腔：[0.1,0.9]² × [0.1,1]（顶部开口不收缩）。
    let cavity = 0.8 * 0.8 * 0.9;
    assert_close(solid.volume(), 1.0 - cavity, 1e-12, "开口抽壳体积");
    // 外表面 5 + 内表面 0.8² + 4×0.8×0.9 + 开口 rim 1 − 0.8²。
    let expected = 5.0 + 0.64 + 4.0 * 0.8 * 0.9 + (1.0 - 0.64);
    assert_close(solid.area(), expected, 1e-12, "开口抽壳面积");
}

#[test]
fn shell_negative_thickness_offsets_outward() {
    let brep = unit_box();
    let thickness = -0.1;
    let result = shell_solid(&brep, thickness, &[]).expect("向外抽壳");
    assert_watertight(&result);
    let solid = PlanarSolid::from_brep(&result).expect("抽壳结果应为平面体");
    // 外盒 [−0.1, 1.1]³ 减原盒子。
    assert_close(solid.volume(), 1.2_f64.powi(3) - 1.0, 1e-12, "向外抽壳体积");
    // 外表面 6×1.2² + 内表面（原盒子）6。
    assert_close(solid.area(), 6.0 * 1.2 * 1.2 + 6.0, 1e-12, "向外抽壳面积");
}

#[test]
fn shell_rejects_errors() {
    let brep = unit_box();
    // 厚度为 0。
    assert_eq!(error_code(shell_solid(&brep, 0.0, &[])), "shell.thickness");
    // 厚度过大（内腔反转）。
    assert_eq!(error_code(shell_solid(&brep, 0.6, &[])), "shell.thickness");
    // 所有面开口。
    let all: Vec<usize> = (0..6).collect();
    assert_eq!(error_code(shell_solid(&brep, 0.1, &all)), "shell.open-face");
    // 开口面索引越界。
    assert_eq!(
        error_code(shell_solid(&brep, 0.1, &[42])),
        "shell.open-face"
    );
    // 非平面面片输入。
    use geom_core::curve::{Curve, PolylineCurve};
    use geom_core::Vec3;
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
    let extruded = geom_ops::extrude_solid(&profile, Vec3::Z).expect("拉伸实体");
    assert_eq!(
        error_code(shell_solid(&extruded, 0.1, &[])),
        "blend.unsupported"
    );
}

/* ───────────────────────── 性能 ───────────────────────── */

#[test]
fn blend_operations_are_fast() {
    use std::time::Instant;

    let brep = unit_box();
    let edge = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
    // 预热。
    let _ = fillet_edges(&brep, &[edge], 0.2).unwrap();
    let _ = chamfer_edges(&brep, &[edge], 0.2).unwrap();
    let _ = shell_solid(&brep, 0.1, &[1]).unwrap();

    let iterations = 10;
    let start = Instant::now();
    for _ in 0..iterations {
        let _ = fillet_edges(&brep, &[edge], 0.2).unwrap();
    }
    let fillet = start.elapsed().as_secs_f64() * 1000.0 / iterations as f64;

    let start = Instant::now();
    for _ in 0..iterations {
        let _ = chamfer_edges(&brep, &[edge], 0.2).unwrap();
    }
    let chamfer = start.elapsed().as_secs_f64() * 1000.0 / iterations as f64;

    let start = Instant::now();
    for _ in 0..iterations {
        let _ = shell_solid(&brep, 0.1, &[1]).unwrap();
    }
    let shell = start.elapsed().as_secs_f64() * 1000.0 / iterations as f64;

    let fillet_threshold = if cfg!(debug_assertions) { 100.0 } else { 10.0 };
    let shell_threshold = if cfg!(debug_assertions) { 200.0 } else { 20.0 };
    assert!(
        fillet < fillet_threshold,
        "fillet 平均 {fillet:.3} ms，超过 {fillet_threshold} ms"
    );
    assert!(
        chamfer < fillet_threshold,
        "chamfer 平均 {chamfer:.3} ms，超过 {fillet_threshold} ms"
    );
    assert!(
        shell < shell_threshold,
        "shell 平均 {shell:.3} ms，超过 {shell_threshold} ms"
    );
    println!(
        "fillet {fillet:.3} ms, chamfer {chamfer:.3} ms, shell {shell:.3} ms（{iterations} 次平均）"
    );
}
