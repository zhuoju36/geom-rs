//! P3：曲面布尔热点的**可复现探针 + 结构性性能回归**。
//!
//! 本模块只加测量/回归，不改几何算法语义：
//!
//! - `p3_boolean_snapshot`（`#[ignore]`，手动运行）：跑 M5 的 51 组曲面布尔
//!   压力用例，逐例打印体积/面积（17 位有效数字）与拓扑计数，外加分面类型
//!   的中位耗时；另测一组 NURBS 圆柱 × box（受益于 P2 的求值去重复校验）。
//!   优化前后各跑一次、只比较 `CASE` 行即可证明「体积/面积/拓扑逐项一致」。
//! - 其余 `#[test]` 是**结构性**回归（候选段对数、去重哈希桶、点在多边形内
//!   的查询次数），不写易碎墙钟断言。
//!
//! 运行：
//!
//! ```sh
//! cargo test -p geom-adv --release --lib p3_boolean_snapshot -- --ignored --nocapture
//! ```

use std::time::Instant;

use geom_core::math::Point3;

use crate::boolean::BooleanOp;
use crate::boolean_curved::{
    boolean_curved, trimmed_solid_area, trimmed_solid_volume, CurvedBooleanOptions,
};
use crate::m5_stress_tests::curved_boolean_cases;
use crate::planar::PlanarSolid;
use crate::test_support::assert_watertight_solid;

fn median(values: &[f64]) -> f64 {
    if values.is_empty() {
        return 0.0;
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    let len = sorted.len();
    if len % 2 == 1 {
        sorted[len / 2]
    } else {
        0.5 * (sorted[len / 2 - 1] + sorted[len / 2])
    }
}

/// 51 组压力用例的快照（体积/面积/拓扑）+ 分面类型中位耗时。
#[test]
#[ignore]
fn p3_boolean_snapshot() {
    let options = CurvedBooleanOptions::default();
    // 可选类别过滤（perf/单类调优用）：P3_FILTER=box-cylinder 只跑该类。
    let filter = std::env::var("P3_FILTER").ok();
    let cases: Vec<_> = curved_boolean_cases()
        .into_iter()
        .filter(|case| {
            filter
                .as_deref()
                .map_or(true, |wanted| case.category == wanted)
        })
        .collect();
    assert!(
        !cases.is_empty(),
        "P3_FILTER={filter:?} 未匹配到任何曲面布尔快照用例"
    );
    let mut box_cyl = Vec::new();
    let mut cyl_cyl = Vec::new();
    let mut sphere_box = Vec::new();
    let mut errors = 0usize;
    let mut successes = 0usize;
    for case in &cases {
        let mut times = Vec::new();
        let mut last = None;
        for _ in 0..3 {
            let start = Instant::now();
            let outcome = boolean_curved(&case.first, &case.second, case.op, &options);
            times.push(start.elapsed().as_secs_f64() * 1000.0);
            last = Some(outcome);
        }
        let ms = median(&times);
        let bucket = match case.category {
            "box-cylinder" => &mut box_cyl,
            "cylinder-cylinder" => &mut cyl_cyl,
            _ => &mut sphere_box,
        };
        match last.expect("至少运行一次") {
            Ok(result) => {
                successes += 1;
                bucket.push(ms);
                let brep = &result.brep;
                assert_eq!(
                    result.report.naked_edges, 0,
                    "{}: 成功快照必须 naked_edges=0",
                    case.label
                );
                assert_eq!(
                    result.report.face_count,
                    brep.faces.len(),
                    "{}: report.face_count 不一致",
                    case.label
                );
                if result.report.empty {
                    brep.validate().unwrap_or_else(|err| {
                        panic!("{}: 空结果 validate 失败：{err}", case.label)
                    });
                    assert!(brep.faces.is_empty());
                    assert_eq!(result.report.volume, 0.0);
                } else {
                    assert_watertight_solid(brep);
                    assert!(
                        result.report.volume.is_finite() && result.report.volume > 0.0,
                        "{}: 体积必须 > 0（实际 {}）",
                        case.label,
                        result.report.volume
                    );
                    assert!(
                        result.report.area.is_finite() && result.report.area > 0.0,
                        "{}: 面积必须 > 0（实际 {}）",
                        case.label,
                        result.report.area
                    );
                    let trimmed_vol = trimmed_solid_volume(brep, 1e-7).unwrap_or_else(|err| {
                        panic!("{}: trimmed_solid_volume 失败：{err}", case.label)
                    });
                    let trimmed_area = trimmed_solid_area(brep, 1e-7).unwrap_or_else(|err| {
                        panic!("{}: trimmed_solid_area 失败：{err}", case.label)
                    });
                    assert!(
                        (trimmed_vol - result.report.volume).abs()
                            <= 1e-6 * result.report.volume.max(1.0),
                        "{}: 体积不一致 report={} trimmed={trimmed_vol}",
                        case.label,
                        result.report.volume
                    );
                    assert!(
                        (trimmed_area - result.report.area).abs()
                            <= 1e-6 * result.report.area.max(1.0),
                        "{}: 面积不一致 report={} trimmed={trimmed_area}",
                        case.label,
                        result.report.area
                    );
                }
                println!(
                    "CASE {} op={:?} status=ok V={:.17e} A={:.17e} faces={} edges={} verts={} trims={} loops={} shells={} naked={}",
                    case.label,
                    case.op,
                    result.report.volume,
                    result.report.area,
                    brep.faces.len(),
                    brep.edges.len(),
                    brep.vertices.len(),
                    brep.trims.len(),
                    brep.loops.len(),
                    brep.shells.len(),
                    result.report.naked_edges,
                );
            }
            Err(error) => {
                assert!(
                    error.code.starts_with("boolean.") && !error.message.is_empty(),
                    "{}: 错误必须是可读 boolean.* 错误码，实际 {error}",
                    case.label
                );
                errors += 1;
                println!(
                    "CASE {} op={:?} status=err code={}",
                    case.label, case.op, error.code
                );
            }
        }
    }
    assert_eq!(successes + errors, cases.len());
    println!(
        "P3STRESS cases={} success={} errors={} box-cylinder-median-ms={:.4} cylinder-cylinder-median-ms={:.4} sphere-box-median-ms={:.4}",
        cases.len(),
        successes,
        errors,
        median(&box_cyl),
        median(&cyl_cyl),
        median(&sphere_box),
    );

    if let Some(wanted) = filter.as_deref() {
        assert!(
            successes >= 1,
            "P3_FILTER={wanted} 至少应有 1 个成功用例，实际 0（errors={errors}）"
        );
        println!("P3NURBS skipped: P3_FILTER={wanted} 只测指定类别");
        return;
    }
    assert!(
        successes >= 48 && errors <= 3,
        "全量快照健康度退化：success={successes}/{} errors={errors}（基线 >= 48 成功 / <= 3 错误）",
        cases.len()
    );
    // NURBS 圆柱 × box（与 P0 / `m51_performance_smoke` 同口径：r=1.2、h=1.0、
    // 轴穿盒 [-1,1]×[-1,1]×[-1,2] 的交集）。P2 已去掉逐次求值结构校验，
    // 这里记录 P3 之后的数字，供与 P0 的 0.83–0.92 s 对比。
    let nurbs = crate::test_support::nurbs_cylinder_brep(1.2, 1.0);
    let boxb =
        PlanarSolid::box_from_corners(Point3::new(-1.0, -1.0, -1.0), Point3::new(1.0, 1.0, 2.0))
            .expect("盒子平面体")
            .to_brep()
            .expect("盒子 Brep");
    let _ = boolean_curved(&nurbs, &boxb, BooleanOp::Intersection, &options);
    let mut times = Vec::new();
    let mut last = None;
    for _ in 0..3 {
        let start = Instant::now();
        let outcome = boolean_curved(&nurbs, &boxb, BooleanOp::Intersection, &options);
        times.push(start.elapsed().as_secs_f64() * 1000.0);
        last = Some(outcome);
    }
    let result = last.expect("至少运行一次").expect("P3NURBS 交集必须成功");
    assert_watertight_solid(&result.brep);
    assert_eq!(result.report.naked_edges, 0);
    assert!(result.report.face_count > 0);
    let r = 1.2_f64;
    let segment = r * r * (1.0 / r).acos() - (r * r - 1.0).sqrt();
    let expected_volume = std::f64::consts::PI * r * r - 4.0 * segment;
    assert!(
        (result.report.volume - expected_volume).abs() <= 1e-4 * expected_volume,
        "P3NURBS 体积不符：实际 {}，期望 {expected_volume}",
        result.report.volume
    );
    println!(
        "P3NURBS status=ok median-ms={:.4} V={:.17e} A={:.17e} faces={}",
        median(&times),
        result.report.volume,
        result.report.area,
        result.report.face_count
    );
}

/* ───────────────────── 结构性性能回归（不写墙钟） ───────────────────── */

use std::f64::consts::TAU;

use geom_ops::uv::{distance_point_segment, point_in_polygon};

use crate::boolean_curved::{
    polygon_index_contains_for_test, polygon_index_inside_for_test,
    polyline_intersections_with_stats, PolylineIntersectionStats,
};

/// 旧实现的逐字复刻（O(n_a·n_b) + O(k²) 线性去重），用作正确性对拍。
fn brute_force_polyline_intersections(
    points_a: &[Point3],
    params_a: &[f64],
    points_b: &[Point3],
    params_b: &[f64],
    tolerance: f64,
) -> Vec<(f64, f64, Point3)> {
    let mut output: Vec<(f64, f64, Point3)> = Vec::new();
    if points_a.len() < 2 || points_b.len() < 2 {
        return output;
    }
    for i in 0..points_a.len() - 1 {
        let a0 = points_a[i];
        let a1 = points_a[i + 1];
        let a_min = Point3::new(a0.x.min(a1.x), a0.y.min(a1.y), a0.z.min(a1.z));
        let a_max = Point3::new(a0.x.max(a1.x), a0.y.max(a1.y), a0.z.max(a1.z));
        for j in 0..points_b.len() - 1 {
            let b0 = points_b[j];
            let b1 = points_b[j + 1];
            let b_min = Point3::new(b0.x.min(b1.x), b0.y.min(b1.y), b0.z.min(b1.z));
            let b_max = Point3::new(b0.x.max(b1.x), b0.y.max(b1.y), b0.z.max(b1.z));
            if a_max.x + tolerance < b_min.x
                || a_min.x - tolerance > b_max.x
                || a_max.y + tolerance < b_min.y
                || a_min.y - tolerance > b_max.y
                || a_max.z + tolerance < b_min.z
                || a_min.z - tolerance > b_max.z
            {
                continue;
            }
            let (s, t, point, distance) =
                crate::boolean_curved::segment_closest_for_test(a0, a1, b0, b1);
            if distance > tolerance {
                continue;
            }
            let ta = params_a[i] + (params_a[i + 1] - params_a[i]) * s;
            let tb = params_b[j] + (params_b[j + 1] - params_b[j]) * t;
            if output
                .iter()
                .any(|(existing_a, _, _)| (existing_a - ta).abs() <= 1e-9)
            {
                continue;
            }
            output.push((ta, tb, point));
        }
    }
    output
}

fn indexed_polyline_intersections(
    points_a: &[Point3],
    params_a: &[f64],
    points_b: &[Point3],
    params_b: &[f64],
    tolerance: f64,
) -> (Vec<(f64, f64, Point3)>, PolylineIntersectionStats) {
    let mut stats = PolylineIntersectionStats::default();
    let output = polyline_intersections_with_stats(
        points_a, params_a, points_b, params_b, tolerance, &mut stats,
    );
    (output, stats)
}

/// 两条空间圆（一条在 xy 平面、一条在 yz 平面），各 512 点。
fn circle_polylines() -> (Vec<Point3>, Vec<f64>, Vec<Point3>, Vec<f64>) {
    let count = 512usize;
    let mut a = Vec::with_capacity(count);
    let mut b = Vec::with_capacity(count);
    let mut params = Vec::with_capacity(count);
    for index in 0..count {
        let angle = TAU * index as f64 / (count - 1) as f64;
        a.push(Point3::new(angle.cos(), angle.sin(), 0.0));
        b.push(Point3::new(0.0, angle.cos(), angle.sin()));
        params.push(index as f64 / (count - 1) as f64);
    }
    (a, params.clone(), b, params)
}

#[test]
fn p3_polyline_intersections_index_matches_brute_force_and_bounds_candidates() {
    let (points_a, params_a, points_b, params_b) = circle_polylines();
    let tolerance = 1e-4;
    let (indexed, stats) =
        indexed_polyline_intersections(&points_a, &params_a, &points_b, &params_b, tolerance);
    let brute =
        brute_force_polyline_intersections(&points_a, &params_a, &points_b, &params_b, tolerance);
    // 交点、参数、顺序逐位一致。
    assert_eq!(indexed, brute, "分箱索引必须与旧双层循环逐位一致");
    assert!(!indexed.is_empty(), "两条垂直单位圆应有两个交点");
    let total = stats.segments_a * stats.segments_b;
    assert!(!stats.brute_force, "512×512 段应走分箱索引");
    assert!(
        stats.candidate_pairs < total / 8,
        "候选段对必须远少于全量 {total}（实际 {}）",
        stats.candidate_pairs
    );
    assert!(stats.aabb_passed <= stats.candidate_pairs);
    assert_eq!(stats.hits, indexed.len());
    assert!(
        stats.dedup_buckets <= stats.hits,
        "去重哈希桶数不能超过接受的交点数"
    );
}

#[test]
fn p3_polyline_intersections_small_stays_brute_force() {
    let points_a: Vec<Point3> = (0..=8)
        .map(|index| Point3::new(index as f64, 0.0, 0.0))
        .collect();
    let points_b = vec![
        Point3::new(3.5, 1.0, 0.0),
        Point3::new(3.5, 0.0, 0.0),
        Point3::new(3.5, -1.0, 0.0),
    ];
    let params_a: Vec<f64> = (0..=8).map(|index| index as f64 / 8.0).collect();
    let params_b = vec![0.0, 0.5, 1.0];
    let (indexed, stats) =
        indexed_polyline_intersections(&points_a, &params_a, &points_b, &params_b, 1e-6);
    let brute =
        brute_force_polyline_intersections(&points_a, &params_a, &points_b, &params_b, 1e-6);
    assert_eq!(indexed, brute);
    assert!(stats.brute_force, "小输入应保留直接双层循环");
    assert_eq!(indexed.len(), 1, "同一交点的重复命中应被去重");
    assert_eq!(stats.dedup_buckets, 1, "去重哈希应只占 1 个桶");
}

#[test]
fn p3_point_in_polygon_index_matches_reference() {
    // 64 边星形（交替半径），大于建桶阈值。
    let count = 64usize;
    let polygon: Vec<[f64; 2]> = (0..count)
        .map(|index| {
            let angle = TAU * index as f64 / count as f64;
            let radius = if index % 2 == 0 { 1.0 } else { 0.55 };
            [radius * angle.cos(), radius * angle.sin()]
        })
        .collect();
    let reference_contains = |point: [f64; 2], tolerance: f64| -> Option<bool> {
        if polygon.len() < 3 {
            return Some(false);
        }
        for index in 0..polygon.len() {
            let next = (index + 1) % polygon.len();
            if distance_point_segment(point, polygon[index], polygon[next]) <= tolerance {
                return None;
            }
        }
        Some(point_in_polygon(point, &polygon))
    };
    let mut points: Vec<[f64; 2]> = Vec::new();
    for i in 0..25 {
        for j in 0..25 {
            points.push([-1.3 + 2.6 * i as f64 / 24.0, -1.3 + 2.6 * j as f64 / 24.0]);
        }
    }
    // 边界附近（顶点 / 边中点 / 内外偏移），覆盖 `None` 分支。
    for index in 0..polygon.len() {
        let start = polygon[index];
        let end = polygon[(index + 1) % polygon.len()];
        let middle = [0.5 * (start[0] + end[0]), 0.5 * (start[1] + end[1])];
        for point in [start, middle] {
            points.push(point);
            points.push([point[0] + 1e-7, point[1]]);
            points.push([point[0] - 1e-7, point[1]]);
            points.push([point[0], point[1] + 1e-7]);
            points.push([point[0], point[1] - 1e-7]);
        }
    }
    for point in &points {
        for tolerance in [1e-12, 1e-9, 1e-6] {
            assert_eq!(
                polygon_index_contains_for_test(&polygon, *point, tolerance),
                reference_contains(*point, tolerance),
                "PolygonIndex::contains 与旧实现不一致：point={point:?} tol={tolerance}"
            );
        }
        assert_eq!(
            polygon_index_inside_for_test(&polygon, *point),
            point_in_polygon(*point, &polygon),
            "PolygonIndex::inside_or_boundary 与 point_in_polygon 不一致：point={point:?}"
        );
    }

    // 小多边形（4 边、不建桶）同样逐点一致。
    let square = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    for point in [
        [0.5, 0.5],
        [0.0, 0.5],
        [1.5, 0.5],
        [1.0, 1.0],
        [-1e-13, 0.5],
    ] {
        for tolerance in [1e-12, 1e-6] {
            assert_eq!(
                polygon_index_contains_for_test(&square, point, tolerance),
                {
                    let mut result = Some(point_in_polygon(point, &square));
                    for index in 0..square.len() {
                        let next = (index + 1) % square.len();
                        if distance_point_segment(point, square[index], square[next]) <= tolerance {
                            result = None;
                        }
                    }
                    result
                }
            );
        }
        assert_eq!(
            polygon_index_inside_for_test(&square, point),
            point_in_polygon(point, &square)
        );
    }
}
