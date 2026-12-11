//! P4 面级并行的结构性与逐位一致性测试。
//!
//! 判据不是“变快”，而是**并行路径与串行参考路径逐位相同**：
//! - 顶点位置（f64 逐位）、索引、三角形数、顶点数、网格面积；
//! - 逐面统计（`FaceStats`）与细分级别；
//! - 预算受限时自动回退到全局串行队列的结果也必须一致；
//! - 单面大模型（面内 3D 映射并行）与多面模型（面级并行）都要覆盖；
//! - 小模型必须走串行路径且结果不变（阈值行为见 `parallel` 模块单测）。
//!
//! 真实语料来自 `tests/corpus/corpus20.ndjson`（20 例真实 3dm Brep）。

use geom_core::io::three_dm::import_line;
use geom_core::Brep;

use super::tessellate_with_threads;
use crate::mesh::{TessellationOptions, TessellationResult};
use crate::parallel;

const DEFLECTION: f64 = 0.01;
const ANGLE: f64 = 0.35;
const BUDGET: usize = 1_000_000;
/// 与串行路径对比时使用的线程数（小到能跑出动态/静态两种分配方式）。
const THREADS: usize = 8;

fn options(max_triangles: usize) -> TessellationOptions {
    TessellationOptions {
        deflection: DEFLECTION,
        angle: ANGLE,
        max_triangles,
        weld_tolerance: None,
    }
}

fn corpus_path() -> std::path::PathBuf {
    std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/corpus/corpus20.ndjson")
}

/// 读 `corpus20.ndjson` 的第 `index` 行（0-based）。
fn corpus_brep(index: usize) -> Brep {
    let text = std::fs::read_to_string(corpus_path()).expect("读不到 corpus20.ndjson");
    let line = text
        .lines()
        .nth(index)
        .unwrap_or_else(|| panic!("corpus20.ndjson 没有第 {index} 行"));
    import_line(line)
        .unwrap_or_else(|error| panic!("#{index} 导入失败：{error}"))
        .brep
}

fn fixture_brep(name: &str) -> Brep {
    let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures")
        .join(name);
    let text = std::fs::read_to_string(&path).expect("读不到 fixture");
    import_line(text.trim())
        .unwrap_or_else(|error| panic!("{name} 导入失败：{error}"))
        .brep
}

/// 断言两份结果在网格与统计层面逐位相同。
fn assert_same_geometry(label: &str, serial: &TessellationResult, parallel: &TessellationResult) {
    assert_eq!(
        serial.mesh, parallel.mesh,
        "{label}：网格（顶点/索引）与串行不一致"
    );
    // 网格面积按与 triangle_area 相同的顺序累加，必须逐位相等。
    assert_eq!(
        serial.mesh.area().to_bits(),
        parallel.mesh.area().to_bits(),
        "{label}：网格面积与串行不一致"
    );
    assert_eq!(
        serial.mesh.triangle_count(),
        parallel.mesh.triangle_count(),
        "{label}：三角形数不一致"
    );
    assert_eq!(
        serial.mesh.vertex_count(),
        parallel.mesh.vertex_count(),
        "{label}：顶点数不一致"
    );
    assert_eq!(
        serial.stats.base_triangles, parallel.stats.base_triangles,
        "{label}：基础三角形数不一致"
    );
    assert_eq!(
        serial.stats.triangles, parallel.stats.triangles,
        "{label}：最终三角形数不一致"
    );
    assert_eq!(
        serial.stats.vertices, parallel.stats.vertices,
        "{label}：最终顶点数不一致"
    );
    assert_eq!(
        serial.stats.tessellated_faces, parallel.stats.tessellated_faces,
        "{label}：成功面数不一致"
    );
    assert_eq!(
        serial.stats.skipped_faces, parallel.stats.skipped_faces,
        "{label}：跳过面数不一致"
    );
    assert_eq!(
        serial.stats.refinement_level, parallel.stats.refinement_level,
        "{label}：细分级别不一致"
    );
    assert_eq!(
        serial.stats.welded_vertices, parallel.stats.welded_vertices,
        "{label}：焊接顶点数不一致"
    );
    assert_eq!(
        serial.stats.stitched_vertices, parallel.stats.stitched_vertices,
        "{label}：缝合顶点数不一致"
    );
    // 逐面统计按 face 排序；两边排序规则相同，应完全一致。
    assert_eq!(
        serial.face_stats, parallel.face_stats,
        "{label}：逐面统计不一致"
    );
    assert_eq!(
        serial.face_of_triangle, parallel.face_of_triangle,
        "{label}：三角形面归属与串行不一致"
    );
    // 警告内容应是同一组（面级并行后逐面警告的拼接顺序可能不同：串行全局
    // 队列跨面交错，并行按 face 顺序收集；这里只要求集合一致，不改语义）。
    let mut serial_warnings = serial.warnings.clone();
    let mut parallel_warnings = parallel.warnings.clone();
    serial_warnings.sort();
    parallel_warnings.sort();
    assert_eq!(
        serial_warnings, parallel_warnings,
        "{label}：警告集合不一致"
    );
}

fn serial(index: usize, budget: usize) -> TessellationResult {
    tessellate_with_threads(&corpus_brep(index), options(budget), 1)
}

fn parallel_run(index: usize, budget: usize, threads: usize) -> TessellationResult {
    tessellate_with_threads(&corpus_brep(index), options(budget), threads)
}

#[test]
fn multi_face_corpus_matches_serial_bitwise() {
    // #8（3 面 / 14852 基础三角形）、#13（4 面 / 27136）、#14（5 面 / 2038）：
    // 覆盖“基础网格已足够（无需细分）”和“需要自适应细分”两类多面模型。
    for index in [8usize, 13, 14] {
        let serial_result = serial(index, BUDGET);
        let parallel_result = parallel_run(index, BUDGET, THREADS);
        assert!(parallel_result.stats.faces > 1, "#{index} 应有多于 1 个面");
        assert_same_geometry(&format!("#{index}"), &serial_result, &parallel_result);
    }
}

#[test]
fn single_large_face_matches_serial_bitwise() {
    // #3：单张 378 m NURBS 面，细分到 5 万+ 三角形。面级并行用不上，但 3D
    // 映射会跨面展平后按三角形并行，必须仍然逐位一致。
    let serial_result = serial(3, BUDGET);
    let parallel_result = parallel_run(3, BUDGET, THREADS);
    assert_eq!(
        parallel_result.stats.faces, 1,
        "#3 应是单面模型，实际 {}",
        parallel_result.stats.faces
    );
    assert!(
        parallel_result.stats.triangles > 50_000,
        "#3 细分后应有 5 万+ 三角形，实际 {}",
        parallel_result.stats.triangles
    );
    assert_same_geometry("#3", &serial_result, &parallel_result);
}

#[test]
fn small_models_stay_serial_and_unchanged() {
    // #0/#1/#6/#11 的基础三角形数都低于并行阈值（512）：必须走串行路径，
    // 结果与串行参考逐位相同（也就是不付线程开销、不退化）。
    for index in [0usize, 1, 6, 11] {
        let brep = corpus_brep(index);
        let serial_result = tessellate_with_threads(&brep, options(BUDGET), 1);
        let base = serial_result.stats.base_triangles;
        assert_eq!(
            parallel::face_stage_threads(THREADS, brep.faces.len(), base),
            1,
            "#{index} 基础三角形 {base} 应低于并行阈值"
        );
        let parallel_result = tessellate_with_threads(&brep, options(BUDGET), THREADS);
        assert_same_geometry(&format!("#{index}"), &serial_result, &parallel_result);
    }
}

#[test]
fn budget_limited_refinement_falls_back_to_serial_path() {
    // #14 不设限时细分到 65918 个三角形；预算 20000 会截断全局队列。
    // 面级并行预演会超过预算，必须丢弃并回退到全局串行队列（精确路径）。
    let budget = 20_000usize;
    let unlimited = serial(14, BUDGET);
    let serial_result = serial(14, budget);
    let parallel_result = parallel_run(14, budget, THREADS);
    // 预算确实收紧了网格（不设限时 #14 细分到 6 万+ 三角形）。
    assert!(
        serial_result.stats.triangles < unlimited.stats.triangles,
        "预算应截断细分：预算内 {} / 不设限 {}",
        serial_result.stats.triangles,
        unlimited.stats.triangles
    );
    assert_same_geometry("#14(预算 20000)", &serial_result, &parallel_result);
}

#[test]
fn budget_skipped_refinement_matches_serial() {
    // 基础三角形数本身就超过预算：串行队列完全不细分；并行也不能擅自细分。
    let serial_result = serial(8, 1024);
    let parallel_result = parallel_run(8, 1024, THREADS);
    assert_same_geometry("#8(预算 1024)", &serial_result, &parallel_result);
    assert_eq!(
        serial_result.stats.triangles, serial_result.stats.base_triangles,
        "预算小于基础三角形数时不应再细分"
    );
    assert!(
        serial_result.stats.over_budget,
        "#8 基础三角形 {} 超过预算 1024，必须置 over_budget",
        serial_result.stats.base_triangles
    );
    assert!(parallel_result.stats.over_budget);
    assert!(
        serial_result
            .warnings
            .iter()
            .any(|warning| warning.contains("maxTriangles")),
        "超预算必须记录警告：{:?}",
        serial_result.warnings
    );
    assert!(
        parallel_result
            .warnings
            .iter()
            .any(|warning| warning.contains("maxTriangles")),
        "并行超预算必须记录警告：{:?}",
        parallel_result.warnings
    );
}

#[test]
fn legacy_faces_only_path_matches_serial() {
    // 旧 faces-only 行没有拓扑：走全局 K 轮 1→4 的 legacy 路径，细分本身串行；
    // 面级状态建立/3D 映射仍并行，结果必须一致。
    let brep = fixture_brep("brep-230927-951-AJN-SD-3D-ENV-faces-only.json");
    let serial_result = tessellate_with_threads(&brep, options(BUDGET), 1);
    let parallel_result = tessellate_with_threads(&brep, options(BUDGET), THREADS);
    assert!(
        !brep.flags.topology_complete,
        "fixture 应是 topology 不完整的旧行"
    );
    assert_same_geometry("legacy faces-only", &serial_result, &parallel_result);
}

#[test]
fn repeated_parallel_runs_are_bitwise_identical() {
    // 同一输入重复跑（每次调度不同），输出必须逐位相同。
    let first = parallel_run(14, BUDGET, THREADS);
    for round in 1..3 {
        let again = parallel_run(14, BUDGET, THREADS);
        assert_eq!(
            first.mesh.positions, again.mesh.positions,
            "第 {round} 次重复运行的顶点不一致"
        );
        assert_eq!(
            first.mesh.indices, again.mesh.indices,
            "第 {round} 次重复运行的索引不一致"
        );
        assert_eq!(
            first.mesh.area().to_bits(),
            again.mesh.area().to_bits(),
            "第 {round} 次重复运行的面积不一致"
        );
    }
}

#[test]
fn weld_and_stitch_are_thread_count_invariant() {
    // M6.2：焊接改为“并行收集候选 + 顺序贪心决策”，T 接缝改为内联边表并
    // 对单面网格走空操作快路径。这里显式核对 1 线程与 8 线程的焊接/缝合
    // 统计与网格逐位相同（单面 #3 与多面 #8/#13/#14 都覆盖）。
    for index in [3usize, 8, 13, 14] {
        let brep = corpus_brep(index);
        let serial_result = tessellate_with_threads(&brep, options(BUDGET), 1);
        let parallel_result = tessellate_with_threads(&brep, options(BUDGET), THREADS);
        assert_same_geometry(&format!("#{index}"), &serial_result, &parallel_result);
        assert_eq!(
            serial_result.stats.welded_vertices, parallel_result.stats.welded_vertices,
            "#{index}：焊接顶点数随线程数变化"
        );
        assert_eq!(
            serial_result.stats.stitched_vertices, parallel_result.stats.stitched_vertices,
            "#{index}：T 接缝顶点数随线程数变化"
        );
    }
}

#[test]
fn single_face_tessellation_skips_stitch_without_changing_output() {
    // 单面网格面内二分是共形的、且没有跨面接缝：缝合为空操作（`stitched == 0`）。
    // 该快路径不允许改变网格/统计（与串行参考逐位对比）。
    let brep = corpus_brep(3);
    let result = tessellate_with_threads(&brep, options(BUDGET), THREADS);
    assert_eq!(result.stats.tessellated_faces, 1, "#3 应是单面模型");
    assert_eq!(result.stats.stitched_vertices, 0, "单面网格不应插入 T 顶点");
    let serial_result = tessellate_with_threads(&brep, options(BUDGET), 1);
    assert_same_geometry("#3 single-face", &serial_result, &result);
}
