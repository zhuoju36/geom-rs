//! 5-Brep 真实算例回归：geom-rs 三角化 vs OCCT 对拍。
//!
//! 数据：`tests/fixtures/cmp-topo5.ndjson`（206 MiB 3dm 中抽样、带完整 topology）。
//! OCCT 期望值来自 OCCT sidecar（同一 deflection=0.01 / angle=0.35）：
//! - `area` 为 OCCT 的精确 B-rep 面积（GProp）；
//! - `volume` 为 OCCT 网格 signed volume（OCCT 对 Brep 2 自身三角化失败）。
//!
//! 这里只比较能真实反映几何的指标，不伪造水密。

use geom_core::io::three_dm::import_line;
use geom_core::{Brep, Point3};
use geom_mesh::{check_mesh, tessellate, MeshCheck, TessellationOptions};

const DEFLECTION: f64 = 0.01;
const ANGLE: f64 = 0.35;
const MAX_TRIANGLES: usize = 50_000;

fn options() -> TessellationOptions {
    TessellationOptions {
        deflection: DEFLECTION,
        angle: ANGLE,
        max_triangles: MAX_TRIANGLES,
        weld_tolerance: None,
    }
}

fn fixture_breps() -> Vec<Brep> {
    let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/cmp-topo5.ndjson");
    let text = std::fs::read_to_string(&path).expect("读不到 5-Brep fixture");
    let mut breps = Vec::new();
    for (index, line) in text.lines().enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let imported = import_line(line)
            .unwrap_or_else(|error| panic!("fixture 第 {index} 行导入失败：{error}"));
        imported.brep.validate().expect("fixture Brep 应通过校验");
        breps.push(imported.brep);
    }
    assert_eq!(breps.len(), 5, "fixture 应包含 5 个 Brep");
    breps
}

/// OCCT 参考值：`(精确面积, OCCT 网格体积, bbox min, bbox max)`。
/// Brep 2 的 OCCT 三角化失败，没有参考值。
fn occt_reference(index: usize) -> Option<(f64, f64, Point3, Point3)> {
    let values = match index {
        0 => (
            588.9599999999994,
            204.48097866631986,
            [180.49185193098677, 184.92256281133538, 3.1996357372589506],
            [185.5352559655169, 189.4742936733083, 45.79963593725912],
        ),
        1 => (
            389.31998397122067,
            126.09464615205485,
            [162.52663686021475, 168.6039964633676, 3.199637518127693],
            [165.83859891255813, 171.64175616893175, 45.79963593725916],
        ),
        3 => (
            560.0002816271626,
            287.83365026593947,
            [43.357072391233096, 198.1904290058007, 3.199731920825428],
            [53.27164198623983, 208.56553730443167, 29.89077529815764],
        ),
        4 => (
            560.0002816271605,
            287.83382120628835,
            [76.09088331201332, 229.09797489157816, 3.199731920825428],
            [86.00545290702001, 239.47308319020914, 29.89077529815764],
        ),
        _ => return None,
    };
    Some((
        values.0,
        values.1,
        Point3::new(values.2[0], values.2[1], values.2[2]),
        Point3::new(values.3[0], values.3[1], values.3[2]),
    ))
}

fn relative(actual: f64, expected: f64) -> f64 {
    (actual - expected).abs() / expected.abs().max(1e-12)
}

fn assert_watertight(check: &MeshCheck, label: &str) {
    assert_eq!(
        check.boundary_edges, 0,
        "{label}: 仍有 {} 条边界边",
        check.boundary_edges
    );
    assert_eq!(check.non_manifold_edges, 0, "{label}: 有非流形边");
    assert_eq!(check.degenerate_triangles, 0, "{label}: 有退化三角形");
    assert_eq!(check.flipped_triangles, 0, "{label}: 有朝向不一致的三角形");
}

#[test]
fn five_real_breps_are_watertight_and_match_occt() {
    let breps = fixture_breps();
    let mut results = Vec::new();
    for (index, brep) in breps.iter().enumerate() {
        let result = tessellate(brep, options());
        println!(
            "brep {index}: {} tris, K={}, verts={}, welded={}, warnings={:?}",
            result.mesh.triangle_count(),
            result.stats.refinement_level,
            result.mesh.vertex_count(),
            result.stats.welded_vertices,
            result.warnings,
        );
        let check = check_mesh(&result.mesh);
        assert!(result.is_complete(), "brep {index}: 有面被跳过");
        assert_watertight(&check, &format!("brep {index}"));
        results.push(result);
    }

    // Brep 0/1/3/4：闭合实体，与 OCCT 对拍面积/体积/包围盒。
    for index in [0usize, 1, 3, 4] {
        let (occt_area, occt_volume, occt_min, occt_max) =
            occt_reference(index).expect("有 OCCT 参考值");
        let result = &results[index];
        let area = result.mesh.area();
        let volume = signed_volume(&result.mesh);
        let bounds = result.mesh.bounds().expect("网格包围盒");
        let scale = bounds.size().length().max(1e-12);
        let bbox_error = [bounds.min, bounds.max]
            .iter()
            .zip([occt_min, occt_max].iter())
            .map(|(actual, expected)| actual.distance_to(*expected) / scale)
            .fold(0.0_f64, f64::max);
        println!(
            "brep {index}: area={area:.9} (rel {:.3e}), volume={volume:.9} (rel {:.3e}), bbox_rel={bbox_error:.3e}",
            relative(area, occt_area),
            relative(volume, occt_volume),
        );
        assert!(
            relative(area, occt_area) < 1e-4,
            "brep {index}: 面积相对差 {} 超过 1e-4",
            relative(area, occt_area)
        );
        assert!(
            relative(volume, occt_volume) < 1e-4,
            "brep {index}: 体积相对差 {} 超过 1e-4",
            relative(volume, occt_volume)
        );
        assert!(
            bbox_error < 1e-6,
            "brep {index}: 包围盒相对差 {bbox_error} 超过 1e-6"
        );
    }

    // Brep 2：输入 Brep 的 face[1] pcurve 与平面差一个单位换算（3.28084×），
    // OCCT 自身三角化失败；geom 用 3D 边反投影修复参数环并显式告警。
    let repaired = &results[2];
    assert!(
        repaired
            .warnings
            .iter()
            .any(|warning| warning.contains("face[1]") && warning.contains("反投影")),
        "brep 2: 应显式报告 face[1] 的 pcurve 修复，而不是静默继续；warnings={:?}",
        repaired.warnings
    );
    // 修复后的网格必须仍是“真”水密：边界 0 且非流形 0；面积/体积与几何尺度
    // 自洽（没有 OCCT 参考，锁定本次修复结果，防止回归）。
    let area = repaired.mesh.area();
    let volume = signed_volume(&repaired.mesh);
    println!("brep 2 (repaired): area={area:.9}, volume={volume:.9}");
    // 以下常数是“本次修复后”的自洽基线（没有 OCCT 参考）。M3.5 第二轮改用
    // 恒定弦高容差采样 + 自适应细分，三角数从 33,792 降到 130（第一轮的
    // “每个深度容差减半”把边界过采样了），面积/体积变化 1e-5 量级。
    // M3.5c 的共线链展开（多链不再丢点）不改变 Brep 2 的三角数（130），面积/
    // 体积仍锁定在 1e-5/1e-4 内。
    assert!(
        relative(area, 919.791889986) < 1e-5,
        "brep 2 面积回归：{area}"
    );
    assert!(
        relative(volume, 330.351853368) < 1e-4,
        "brep 2 体积回归：{volume}"
    );
    let triangles = repaired.mesh.triangle_count();
    // K5：face[1] 修复后的参数环是矩形四边面，走规则网格（52 三角）而不是
    // 耳切 + 自适应细分（130 三角）；面积/体积仍在上面 1e-5/1e-4 的锁定内。
    // 区间只用于防止 10^5 量级的细分失控，不锁定具体三角化方式。
    assert!(
        (40..=140).contains(&triangles),
        "brep 2 三角形数回归：{triangles}"
    );
}

/// 三角形散度定理体积（逆时针朝外时为正）。
fn signed_volume(mesh: &geom_mesh::Mesh) -> f64 {
    let mut volume: f64 = 0.0;
    for triangle in &mesh.indices {
        let a = mesh.positions[triangle[0] as usize].to_vec3();
        let b = mesh.positions[triangle[1] as usize].to_vec3();
        let c = mesh.positions[triangle[2] as usize].to_vec3();
        volume += a.dot(b.cross(c)) / 6.0;
    }
    volume.abs()
}
