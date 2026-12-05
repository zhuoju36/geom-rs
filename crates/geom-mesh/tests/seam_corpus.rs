//! M3.5c 闭合圆边（circle seam）回归：真实 3dm 算例 #8 / #13。
//!
//! 数据：`tests/corpus/corpus20.ndjson` 的第 9、14 行（manifest index 8/13）。
//! 两例的管面 outer 环都包含闭合圆边（接缝：同一条开放边正反两遍 + 两条端部
//! 圆边）；M3.5b 之前接缝处会自接触，焊接后残留边界边/非流形（#13 272/1，
//! #8 260/1476）。这里断言修复后严格水密，并锁定 #13 的面积（OCCT 参考自身
//! 失效，用输入曲面数值积分真值 22.276 m² 兜底，要求相对差 < 1e-3）。

use geom_core::io::three_dm::import_line;
use geom_core::Brep;
use geom_mesh::{check_mesh, tessellate, TessellationOptions};

const DEFLECTION: f64 = 0.01;
const ANGLE: f64 = 0.35;
const MAX_TRIANGLES: usize = 1_000_000;

fn options() -> TessellationOptions {
    TessellationOptions {
        deflection: DEFLECTION,
        angle: ANGLE,
        max_triangles: MAX_TRIANGLES,
        weld_tolerance: None,
    }
}

/// 读 `tests/corpus/corpus20.ndjson` 的第 `index` 行（0-based）。
fn corpus_brep(index: usize) -> Brep {
    let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/corpus/corpus20.ndjson");
    let text = std::fs::read_to_string(&path).expect("读不到 corpus20.ndjson");
    let line = text
        .lines()
        .nth(index)
        .unwrap_or_else(|| panic!("corpus20.ndjson 没有第 {index} 行"));
    let imported = import_line(line).unwrap_or_else(|error| panic!("#{index} 导入失败：{error}"));
    imported.brep
}

#[test]
fn circle_seam_breps_are_watertight() {
    // #8：OCCT 三角化失败，没有外部真值；#13：OCCT 重建失效，用输入曲面
    // 数值积分（13.687 + 8.196 + 2×0.19635）作为面积真值。
    for (index, expected_area) in [(8usize, None), (13usize, Some(22.276))] {
        let brep = corpus_brep(index);
        let result = tessellate(&brep, options());
        assert!(
            result.is_complete(),
            "#{index} 不应跳过面：{:?}",
            result.warnings
        );
        let check = check_mesh(&result.mesh);
        assert_eq!(
            check.boundary_edges, 0,
            "#{index} 接缝圆边残留 {} 条边界边",
            check.boundary_edges
        );
        assert_eq!(
            check.non_manifold_edges, 0,
            "#{index} 接缝圆边残留 {} 条非流形边",
            check.non_manifold_edges
        );
        assert_eq!(check.degenerate_triangles, 0, "#{index} 出现退化三角形");
        let area = result.mesh.area();
        match expected_area {
            Some(expected) => {
                let relative = (area - expected).abs() / expected;
                assert!(
                    relative < 1e-3,
                    "#{index} 面积相对差 {relative:e} 超过 1e-3（area={area}，真值={expected}）"
                );
            }
            None => {
                // 没有外部真值：锁定量级（细档基线 0.325884，曲面数值积分约
                // 0.3260），防止接缝修复回退成过覆盖/漏覆盖。
                let relative = (area - 0.325_884).abs() / 0.325_884;
                assert!(relative < 5e-3, "#{index} 面积回归：{area}");
            }
        }
        // 闭合边建环用规则网格：三角形数应远低于“耳切+逐面细分”的失控量级。
        assert!(
            result.mesh.triangle_count() < 60_000,
            "#{index} 三角形数异常膨胀：{}",
            result.mesh.triangle_count()
        );
        println!(
            "#{index}: {} 三角，面积 {:.6}，边界边 {}，非流形 {}",
            result.mesh.triangle_count(),
            area,
            check.boundary_edges,
            check.non_manifold_edges
        );
    }
}
