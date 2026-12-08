//! M4.5 F1/F2 回归：空腔体积与圆角死顶点。
//!
//! F1：`geom_ops::solid_volume` 过去按「法向背离内部参考点」定号，参考点落进
//! 空腔时把内壳加进体积（单位盒 0.1 抽壳 1.512、包含差集 9.0）。修复后面定向
//! 由环方向决定，与 `PlanarSolid::volume`/布尔报告逐项对齐。
//!
//! F2：`fillet_edges` 过去把圆弧中点也写进 `vertices` 表（25 条里 15 条无人
//! 引用）；修复后 `counts().vertices` 与被引用顶点数一致（单边圆角 10）。

use std::collections::BTreeSet;
use std::f64::consts::PI;

use geom_adv::{difference, fillet_edges, naked_edge_count, shell_solid, union, PlanarSolid};
use geom_core::{Brep, Point3};

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn box_solid(min: Point3, max: Point3) -> PlanarSolid {
    PlanarSolid::box_from_corners(min, max).expect("盒子平面体")
}

fn box_brep(min: Point3, max: Point3) -> Brep {
    box_solid(min, max).to_brep().expect("盒子 Brep")
}

fn unit_box() -> Brep {
    box_brep(point(0.0, 0.0, 0.0), point(1.0, 1.0, 1.0))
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
    assert_eq!(naked_edge_count(brep), 0, "实体必须水密");
    assert!(brep.flags.closed && brep.flags.solid);
}

fn referenced_vertices(brep: &Brep) -> BTreeSet<usize> {
    brep.edges
        .iter()
        .flat_map(|edge| [edge.vertex_start, edge.vertex_end])
        .map(|vertex| vertex.expect("本 crate 装配的边都有起止顶点"))
        .collect()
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

#[test]
fn shelled_unit_box_volume_subtracts_cavity() {
    let brep = unit_box();
    let shelled = shell_solid(&brep, 0.1, &[]).expect("封闭抽壳");
    assert_watertight(&shelled);
    assert_eq!(shelled.shells.len(), 2, "抽壳结果应有外/内两个壳");

    let volume = geom_ops::solid_volume(&shelled, 1e-9).expect("体积");
    let area = geom_ops::solid_area(&shelled, 1e-9).expect("面积");
    // 解析：1 − 0.8³ = 0.488；面积 6 + 6×0.8² = 9.84。
    assert_close(volume, 0.488, 1e-12, "抽壳体积");
    assert_close(area, 9.84, 1e-12, "抽壳面积");
    // F1 回归：修复前是 1.512（空腔被加进体积）。
    assert!(
        (volume - 1.512).abs() > 0.1,
        "抽壳体积不应再是 F1 的错误值 1.512（实际 {volume}）"
    );
    // 与 PlanarSolid::volume 口径一致。
    let planar = PlanarSolid::from_brep(&shelled).expect("抽壳结果是平面体");
    assert_close(
        volume,
        planar.volume(),
        1e-12,
        "geom-ops 与 PlanarSolid 体积",
    );
    assert_close(area, planar.area(), 1e-12, "geom-ops 与 PlanarSolid 面积");
}

#[test]
fn contained_difference_volume_is_box_minus_cavity() {
    let outer = box_solid(point(0.0, 0.0, 0.0), point(2.0, 2.0, 2.0));
    let inner = box_solid(point(0.5, 0.5, 0.5), point(1.5, 1.5, 1.5));
    let result = difference(&outer, &inner, &Default::default()).expect("包含差集");
    assert_watertight(&result.brep);
    assert_eq!(result.report.shell_count, 2);
    assert_eq!(result.brep.shells.len(), 2);

    // 布尔报告口径不变（7.0），geom-ops 现在与之一致（修复前 9.0）。
    assert_close(result.report.volume, 7.0, 1e-9, "布尔报告体积");
    let volume = geom_ops::solid_volume(&result.brep, 1e-9).expect("体积");
    assert_close(volume, 7.0, 1e-9, "包含差集体积");
    let area = geom_ops::solid_area(&result.brep, 1e-9).expect("面积");
    // 外盒 6×4 + 内腔壁 6×1 = 30。
    assert_close(area, 30.0, 1e-9, "包含差集面积");
    assert_close(
        volume,
        result.report.volume,
        1e-9,
        "geom-ops 与布尔报告体积",
    );
}

#[test]
fn through_hole_box_volume_matches_boolean_report() {
    // 2³ 盒子被 1×1×4 的方柱贯通：V = 8 − 1×1×2 = 6；A = 24 − 2 + 4×2 = 30。
    let outer = box_solid(point(0.0, 0.0, 0.0), point(2.0, 2.0, 2.0));
    let cutter = box_solid(point(0.5, 0.5, -1.0), point(1.5, 1.5, 3.0));
    let result = difference(&outer, &cutter, &Default::default()).expect("贯通孔差集");
    assert_watertight(&result.brep);
    assert_eq!(result.report.shell_count, 1, "贯通孔仍是单壳（非凹腔）");
    assert_close(result.report.volume, 6.0, 1e-9, "布尔报告体积");
    let volume = geom_ops::solid_volume(&result.brep, 1e-9).expect("体积");
    assert_close(volume, 6.0, 1e-9, "贯通孔盒体积");
    let area = geom_ops::solid_area(&result.brep, 1e-9).expect("面积");
    assert_close(area, 30.0, 1e-9, "贯通孔盒面积");
    assert_close(
        volume,
        result.report.volume,
        1e-9,
        "geom-ops 与布尔报告体积",
    );
}

#[test]
fn disjoint_union_volume_sums_both_shells() {
    let first = box_solid(point(0.0, 0.0, 0.0), point(1.0, 1.0, 1.0));
    let second = box_solid(point(3.0, 0.0, 0.0), point(4.0, 1.0, 1.0));
    let result = union(&first, &second, &Default::default()).expect("相离并集");
    assert_watertight(&result.brep);
    assert_eq!(result.brep.shells.len(), 2);
    assert_eq!(result.report.shell_count, 2);
    let volume = geom_ops::solid_volume(&result.brep, 1e-9).expect("体积");
    assert_close(volume, 2.0, 1e-9, "相离并集体积");
    assert_close(
        volume,
        result.report.volume,
        1e-9,
        "geom-ops 与布尔报告体积",
    );
    let area = geom_ops::solid_area(&result.brep, 1e-9).expect("面积");
    assert_close(area, 12.0, 1e-9, "相离并集面积");
    assert_close(area, result.report.area, 1e-9, "geom-ops 与布尔报告面积");
}

#[test]
fn fillet_result_has_no_dead_vertices() {
    let brep = unit_box();
    let edge = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
    let radius = 0.2;
    let result = fillet_edges(&brep, &[edge], radius).expect("单边圆角");
    assert_watertight(&result);

    // F2：vertices 表必须恰好等于被 edge 引用的顶点集合（修复前 25 条、只用 10 条）。
    let referenced = referenced_vertices(&result);
    assert_eq!(
        result.counts().vertices,
        referenced.len(),
        "vertices 表必须与被引用顶点一致（{referenced:?}）"
    );
    assert_eq!(result.vertices.len(), 10, "单边圆角有效顶点数应为 10");
    assert_eq!(referenced.len(), 10);
    for index in referenced {
        assert!(index < result.vertices.len(), "边的顶点索引必须有效");
    }

    // 几何量不变：V = 1 − (r² − πr²/4)h，A = 6 − 2r + πr/2 − 2(r² − πr²/4)。
    let volume = geom_ops::solid_volume(&result, 1e-9).expect("体积");
    let area = geom_ops::solid_area(&result, 1e-9).expect("面积");
    assert_close(
        volume,
        1.0 - (radius * radius - PI * radius * radius / 4.0),
        1e-12,
        "圆角体积",
    );
    assert_close(
        area,
        6.0 - 2.0 * radius + PI * radius / 2.0
            - 2.0 * (radius * radius - PI * radius * radius / 4.0),
        1e-12,
        "圆角面积",
    );
}
