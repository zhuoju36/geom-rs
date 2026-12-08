//! M5 OCCT 对拍（geom-rs 侧数据采集，`#[ignore]` 手动运行）。
//!
//! 与 `tests/bench/m5-occt-cases.json` 共用同一组尺寸：本测试只算 geom-rs 的
//! 体积/面积/耗时并写 `tests/bench/m5-occt-geom.json`；OCCT 侧由
//! `tests/bench/m5-occt-compare.mjs` 调 bio 的 `NativeOcctSidecar` 采集，再合并。
//!
//! 不修改公共 API / 几何算法；构造辅助复用 crate 内 `test_support`（同口径的
//! 解析圆柱、球切片；盒子用 `PlanarSolid` 公开 API）。
//!
//! 运行：
//!
//! ```sh
//! cargo test -p geom-adv --release -- --ignored --nocapture m5_occt_compare
//! ```

use std::path::PathBuf;
use std::time::Instant;

use geom_core::brep::Brep;
use geom_core::math::{Point3, Vec3};
use serde_json::Value;

use crate::boolean::BooleanOp;
use crate::boolean_curved::{
    boolean_curved, trimmed_solid_area, trimmed_solid_volume, CurvedBooleanOptions,
};
use crate::planar::PlanarSolid;
use crate::test_support::{
    analytic_cylinder_brep_along, analytic_sphere_brep, assert_watertight_solid, sphere_slices_brep,
};

fn bench_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/bench")
}

fn point3(value: &Value, label: &str) -> Point3 {
    let array = value
        .as_array()
        .unwrap_or_else(|| panic!("{label} 必须是 [x,y,z] 数组"));
    assert_eq!(array.len(), 3, "{label} 必须有 3 个分量");
    Point3::new(
        array[0].as_f64().expect("x 是数字"),
        array[1].as_f64().expect("y 是数字"),
        array[2].as_f64().expect("z 是数字"),
    )
}

fn build_solid(spec: &Value) -> Brep {
    match spec["kind"].as_str().expect("solid.kind") {
        "box" => PlanarSolid::box_from_corners(
            point3(&spec["min"], "box.min"),
            point3(&spec["max"], "box.max"),
        )
        .expect("盒子平面体")
        .to_brep()
        .expect("盒子 Brep"),
        "cylinder" => {
            let origin = point3(&spec["origin"], "cylinder.origin");
            // `axisVector` 优先（任意轴）；否则兼容旧的 axis: z/x。
            let (axis, x_axis) = if let Some(vector) = spec.get("axisVector") {
                let axis = point3(vector, "cylinder.axisVector")
                    .to_vec3()
                    .normalized()
                    .expect("cylinder.axisVector 非零");
                let helper = if axis.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
                (axis, helper.cross(axis).normalized().expect("正交基"))
            } else {
                match spec["axis"].as_str().expect("cylinder.axis") {
                    "z" => (Vec3::Z, Vec3::X),
                    "x" => (Vec3::X, Vec3::Y),
                    other => panic!("不支持的圆柱轴 {other}（只做 z/x 或 axisVector）"),
                }
            };
            analytic_cylinder_brep_along(
                origin,
                axis,
                x_axis,
                spec["radius"].as_f64().expect("cylinder.radius"),
                spec["height"].as_f64().expect("cylinder.height"),
            )
        }
        "sphere" => sphere_slices_brep(
            point3(&spec["center"], "sphere.center"),
            spec["radius"].as_f64().expect("sphere.radius"),
            // 球切片经线起点；缺省 0（OCCT 球是旋转对称实体，phase 只是
            // geom-rs 的表示自由度，不改变几何）。
            spec["phase"].as_f64().unwrap_or(0.0),
        ),
        // 极点退化表示（两个半球，各一个赤道环）：OCCT 球同一几何，geom-rs
        // 侧走 M6.0 极点正规化。
        "sphere-pole" => analytic_sphere_brep(spec["radius"].as_f64().expect("sphere.radius")),
        other => panic!("不支持的实体类型 {other}"),
    }
}

fn parse_op(text: &str) -> BooleanOp {
    match text {
        "union" => BooleanOp::Union,
        "intersection" => BooleanOp::Intersection,
        "difference" => BooleanOp::Difference,
        other => panic!("不支持的布尔运算 {other}"),
    }
}

fn median(values: &[f64]) -> f64 {
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    let len = sorted.len();
    if len == 0 {
        0.0
    } else if len % 2 == 1 {
        sorted[len / 2]
    } else {
        0.5 * (sorted[len / 2 - 1] + sorted[len / 2])
    }
}

#[test]
#[ignore]
fn m5_occt_compare_geom_side() {
    let text = std::fs::read_to_string(bench_dir().join("m5-occt-cases.json"))
        .expect("读取 tests/bench/m5-occt-cases.json");
    let parsed: Value = serde_json::from_str(&text).expect("对拍用例 JSON");
    let cases = parsed["cases"].as_array().expect("cases 数组");
    assert!(!cases.is_empty(), "对拍用例不能为空");
    let mut records = Vec::new();
    let mut errors = Vec::new();

    for case in cases {
        let id = case["id"].as_str().expect("case.id");
        let op = parse_op(case["op"].as_str().expect("case.op"));
        let options = CurvedBooleanOptions {
            fit_nurbs: case["fitNurbs"].as_bool().unwrap_or(false),
            fit_tolerance: case["fitTolerance"].as_f64().unwrap_or(2e-5),
            ..CurvedBooleanOptions::default()
        };
        let first = build_solid(&case["a"]);
        let second = build_solid(&case["b"]);

        // 预热一次（drop 结果），再 5 次计时取中位。
        let _ = boolean_curved(&first, &second, op, &options);
        let mut times = Vec::new();
        let mut last = None;
        for _ in 0..5 {
            let start = Instant::now();
            let result = boolean_curved(&first, &second, op, &options);
            times.push(start.elapsed().as_secs_f64() * 1000.0);
            last = Some(result);
        }
        let result = last.expect("至少一次");
        let ms = median(&times);
        match result {
            Ok(result) => {
                assert_eq!(
                    result.report.naked_edges, 0,
                    "{id}: geom-rs 成功结果必须 naked_edges=0"
                );
                assert_watertight_solid(&result.brep);
                if options.fit_nurbs {
                    assert_eq!(
                        result.report.fit_failures, 0,
                        "{id}: NURBS 拟合不应回退失败"
                    );
                }
                let volume = trimmed_solid_volume(&result.brep, 1e-7)
                    .unwrap_or_else(|error| panic!("{id}: 体积：{error}"));
                let area = trimmed_solid_area(&result.brep, 1e-7)
                    .unwrap_or_else(|error| panic!("{id}: 面积：{error}"));
                assert!(volume > 0.0 && area > 0.0, "{id}: 体积/面积必须 > 0");
                records.push(serde_json::json!({
                    "id": id,
                    "status": "ok",
                    "volume": volume,
                    "area": area,
                    "ms": ms,
                    "naked_edges": result.report.naked_edges,
                    "faces": result.report.face_count,
                    "nurbs_edges": result.report.nurbs_edges,
                    "fit_failures": result.report.fit_failures,
                }));
                println!("{id:<45} V={volume:.12} A={area:.12} {ms:>8.2} ms");
            }
            Err(error) => {
                errors.push(format!("{id}: {} ({})", error.code, error.message));
                records.push(serde_json::json!({
                    "id": id,
                    "status": "error",
                    "error": error.code,
                    "message": error.message,
                    "ms": ms,
                }));
                println!("{id:<45} 显式错误 {}", error.code);
            }
        }
    }

    let payload = serde_json::json!({
        "suite": "m5-occt-geom",
        "release": !cfg!(debug_assertions),
        "cases": records,
    });
    let path = bench_dir().join("m5-occt-geom.json");
    std::fs::write(
        &path,
        serde_json::to_string_pretty(&payload).expect("序列化"),
    )
    .expect("写 m5-occt-geom.json");
    println!("[m5-occt] geom 侧结果写入 {}", path.display());
    assert!(
        errors.is_empty(),
        "m5_occt_compare_geom_side 出现未预期错误（{} 个）：{errors:?}",
        errors.len()
    );
}
