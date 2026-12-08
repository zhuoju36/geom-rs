//! M5 正确性压力测试（手动运行，默认 `#[ignore]`）。
//!
//! 只加测试，不改任何几何算法；数据由固定种子的确定性伪随机生成，便于复现。
//!
//! 运行方式（release，warm-up 后记录）：
//!
//! ```sh
//! cargo test -p geom-adv --release -- --ignored --nocapture m5_stress
//! ```
//!
//! 覆盖：
//! - `m5_stress_curved_boolean`：51 组 box-cylinder / sphere-box /
//!   cylinder-cylinder 的 union/intersection/difference；成功用例断言
//!   `naked_edges=0` + `Brep::validate` + 体积/面积 > 0；失败用例只接受
//!   `boolean.*` 显式错误码（不 panic、不伪造实体）。
//! - `m5_stress_surface_surface`：32 组解析/NURBS/旋转/拉伸曲面配对；无 panic、
//!   单对 < 30 s（死循环看门狗），返回的每个采样点在两张曲面上重新求值后
//!   残差 `< 1e-8`。
//! - `m5_stress_pipe_sew_cap`：34 组随机半径/长度/曲线 pipe、两半盒缝合、
//!   开口盒/圆柱封盖；成功用例水密且体积/面积对解析值。
//!
//! 结果同时打印并写入 `tests/bench/m5-stress-*.json`（只含数字与错误码，
//! 不提交大文件）。

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::time::Instant;

use geom_core::brep::{Brep, Face, Loop};
use geom_core::curve::{ArcCurve, Curve, LineCurve, PolylineCurve};
use geom_core::math::{Point3, Vec3};
use geom_core::surface::{
    CylinderSurface, ExtrusionSurface, NurbsSurface, PlaneSurface, RevolutionSurface,
    SphereSurface, Surface,
};
use geom_nurbs::{evaluate_surface, intersect_surface_surface, SsOptions};

use crate::boolean::BooleanOp;
use crate::boolean_curved::{
    boolean_curved, trimmed_solid_area, trimmed_solid_volume, CurvedBooleanOptions,
};
use crate::planar::PlanarSolid;
use crate::test_support::{analytic_cylinder_brep_along, sphere_slices_brep};

/* ───────────────────────── 通用工具 ───────────────────────── */

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn box_brep(min: Point3, max: Point3) -> Brep {
    PlanarSolid::box_from_corners(min, max)
        .expect("盒子平面体")
        .to_brep()
        .expect("盒子 Brep")
}

/// 固定种子线性同余伪随机（不依赖 rand，跨平台确定）。
struct Lcg(u64);

impl Lcg {
    fn new(seed: u64) -> Self {
        Self(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15).wrapping_add(1))
    }

    fn next_f64(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
    }

    fn range(&mut self, low: f64, high: f64) -> f64 {
        low + (high - low) * self.next_f64()
    }
}

#[derive(Default)]
struct Bucket {
    success: usize,
    errors: std::collections::BTreeMap<&'static str, usize>,
    times_ms: Vec<f64>,
}

impl Bucket {
    fn record_ok(&mut self, ms: f64) {
        self.success += 1;
        self.times_ms.push(ms);
    }

    fn record_err(&mut self, code: &'static str) {
        *self.errors.entry(code).or_insert(0) += 1;
    }

    fn median_ms(&self) -> f64 {
        median(&self.times_ms)
    }

    fn error_total(&self) -> usize {
        self.errors.values().sum()
    }
}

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

fn write_json(name: &str, text: &str) {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/bench")
        .join(name);
    std::fs::create_dir_all(path.parent().expect("报告目录")).expect("创建 tests/bench");
    std::fs::write(&path, text).expect("写压力测试 JSON");
    println!("[m5-stress] 结果写入 {}", path.display());
}

fn escape(text: &str) -> String {
    text.replace('\\', "\\\\").replace('"', "\\\"")
}

fn buckets_json(buckets: &[(&str, Bucket)]) -> String {
    let mut items = Vec::new();
    for (name, bucket) in buckets {
        let errors: Vec<String> = bucket
            .errors
            .iter()
            .map(|(code, count)| format!("\"{}\":{}", escape(code), count))
            .collect();
        let errors_json = format!("{{{}}}", errors.join(","));
        items.push(format!(
            "{{\"category\":\"{}\",\"success\":{},\"errors\":{},\"median_ms\":{:.4}}}",
            escape(name),
            bucket.success,
            errors_json,
            bucket.median_ms()
        ));
    }
    format!("[{}]", items.join(","))
}

/* ───────────────────────── 1. 曲面布尔压力 ───────────────────────── */

pub(crate) struct BoolCase {
    pub(crate) category: &'static str,
    pub(crate) label: String,
    pub(crate) first: Brep,
    pub(crate) second: Brep,
    pub(crate) op: BooleanOp,
}

pub(crate) fn curved_boolean_cases() -> Vec<BoolCase> {
    let mut cases = Vec::new();
    let box_a = box_brep(p(-1.0, -1.0, -1.0), p(1.0, 1.0, 2.0));

    // box-cylinder（轴穿盒）：随机半径/高度/轴向位置；含圆柱完全包住盒截面、
    // 圆柱只在盒内、圆柱穿出盒顶等配置。
    let mut lcg = Lcg::new(2026_1206);
    let cylinder_specs: Vec<(f64, f64, f64)> = vec![
        (1.2, 1.0, 0.0),
        (0.9, 1.0, 0.0),
        // 底面刻意低于盒底 0.2，避免圆柱端盖与盒底共面（共面会被显式拒绝，
        // 那是正确的退化处理，但不应占据大量「正常相交」压力用例）。
        (0.6, 2.0, -1.2),
        (0.3, 1.0, -1.2),
        (1.0, 2.5, 0.0),
        (1.5, 1.0, 0.0),
        (0.9, 2.0, -1.2),
        (1.2, 0.5, 0.5),
    ];
    for (index, (radius, height, z0)) in cylinder_specs.iter().enumerate() {
        let cylinder =
            analytic_cylinder_brep_along(p(0.0, 0.0, *z0), Vec3::Z, Vec3::X, *radius, *height);
        for (op, op_name) in [
            (BooleanOp::Union, "union"),
            (BooleanOp::Intersection, "intersection"),
            (BooleanOp::Difference, "difference"),
        ] {
            cases.push(BoolCase {
                category: "box-cylinder",
                label: format!("box-cylinder[{index}]-r{radius}-h{height}-z{z0}-{op_name}"),
                first: box_a.clone(),
                second: cylinder.clone(),
                op,
            });
        }
    }

    // sphere-box：球冠、赤道带、角落、完全内含。
    let sphere_specs: Vec<(f64, Point3, Point3, Point3)> = vec![
        (0.75, p(0.0, 0.0, 0.0), p(-2.0, -2.0, 0.5), p(2.0, 2.0, 1.5)),
        (
            0.75,
            p(0.0, 0.0, 0.0),
            p(-2.0, -2.0, -0.5),
            p(2.0, 2.0, 0.5),
        ),
        (
            1.0,
            p(0.2, 0.0, 0.0),
            p(-1.5, -1.5, -0.75),
            p(1.5, 1.5, 0.5),
        ),
        (0.3, p(0.5, 0.5, 0.5), p(-1.0, -1.0, -1.0), p(2.0, 2.0, 2.0)),
        (0.5, p(0.3, 0.0, 0.3), p(-1.5, -1.0, 0.0), p(1.0, 1.0, 1.0)),
        (
            0.9,
            p(-0.4, 0.2, 0.1),
            p(-1.0, -1.0, -1.0),
            p(0.5, 0.8, 0.9),
        ),
    ];
    for (index, (radius, center, min, max)) in sphere_specs.iter().enumerate() {
        let sphere = sphere_slices_brep(*center, *radius, lcg.range(0.0, 0.5));
        let boxb = box_brep(*min, *max);
        for (op, op_name) in [
            (BooleanOp::Union, "union"),
            (BooleanOp::Intersection, "intersection"),
            (BooleanOp::Difference, "difference"),
        ] {
            cases.push(BoolCase {
                category: "sphere-box",
                label: format!("sphere-box[{index}]-r{radius}-{op_name}"),
                first: sphere.clone(),
                second: boxb.clone(),
                op,
            });
        }
    }

    // cylinder-cylinder：垂直轴（Steinmetz）与平行轴（轴向错开）。
    // (第一半径, 第二半径, 是否垂直轴)。平行轴用不同半径，避免同半径平行
    // 圆柱被「共面/重合」判定整体拒绝（那是正确的退化处理，不是本组要压的路径）。
    let cylinder_pairs: Vec<(f64, f64, bool)> =
        vec![(0.5, 0.5, true), (0.4, 0.4, true), (0.5, 0.35, false)];
    for (index, (radius, second_radius, perpendicular)) in cylinder_pairs.iter().enumerate() {
        let along_z =
            analytic_cylinder_brep_along(p(0.0, 0.0, -1.0), Vec3::Z, Vec3::X, *radius, 2.0);
        let second = if *perpendicular {
            analytic_cylinder_brep_along(p(-1.0, 0.0, 0.0), Vec3::X, Vec3::Y, *second_radius, 2.0)
        } else {
            // 轴向错开 0.3：避免两个端盖共面（共面会被显式拒绝）。
            analytic_cylinder_brep_along(p(0.6, 0.0, -1.3), Vec3::Z, Vec3::X, *second_radius, 2.0)
        };
        for (op, op_name) in [
            (BooleanOp::Union, "union"),
            (BooleanOp::Intersection, "intersection"),
            (BooleanOp::Difference, "difference"),
        ] {
            cases.push(BoolCase {
                category: "cylinder-cylinder",
                label: format!("cylinder-cylinder[{index}]-r{radius}-{op_name}"),
                first: along_z.clone(),
                second: second.clone(),
                op,
            });
        }
    }

    assert!(
        cases.len() >= 50,
        "曲面布尔压力用例必须 >= 50 组，实际 {}",
        cases.len()
    );
    cases
}

#[test]
#[ignore]
fn m5_stress_curved_boolean() {
    let options = CurvedBooleanOptions::default();
    let cases = curved_boolean_cases();
    let mut buckets: std::collections::BTreeMap<&'static str, Bucket> =
        std::collections::BTreeMap::new();
    let mut failures = Vec::new();
    let mut empty_results = 0usize;
    let total_start = Instant::now();

    for case in &cases {
        let mut times = Vec::new();
        // 3 次计时取中位（首次即 warm-up；结果确定性，重复运行不改变断言语义）。
        let mut last: Option<crate::error::AdvResult<_>> = None;
        for _ in 0..3 {
            let start = Instant::now();
            let outcome = boolean_curved(&case.first, &case.second, case.op, &options);
            times.push(start.elapsed().as_secs_f64() * 1000.0);
            last = Some(outcome);
        }
        let outcome = last.expect("至少运行一次");
        let bucket = buckets.entry(case.category).or_default();
        match outcome {
            Ok(result) if result.report.empty => {
                // 完全内含的差集 / 相离的交集：显式空结果（不是失败，也不伪造实体）。
                assert_eq!(
                    result.report.volume, 0.0,
                    "{}: 空结果体积必须为 0",
                    case.label
                );
                assert_eq!(
                    result.report.face_count, 0,
                    "{}: 空结果不应有面",
                    case.label
                );
                empty_results += 1;
                bucket.record_ok(median(&times));
            }
            Ok(result) => {
                assert_eq!(
                    result.report.naked_edges, 0,
                    "{}: 成功结果必须 naked_edges=0（实际 {}）",
                    case.label, result.report.naked_edges
                );
                result.brep.validate().unwrap_or_else(|error| {
                    panic!("{}: Brep::validate 失败：{error:?}", case.label)
                });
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
                // 报告体积与独立质量属性工具互相校验（不用报告值自证）。
                let trimmed_volume =
                    trimmed_solid_volume(&result.brep, 1e-7).unwrap_or_else(|error| {
                        panic!("{}: trimmed_solid_volume 失败：{error}", case.label)
                    });
                let trimmed_area = trimmed_solid_area(&result.brep, 1e-7).unwrap_or_else(|error| {
                    panic!("{}: trimmed_solid_area 失败：{error}", case.label)
                });
                assert!(
                    (trimmed_volume - result.report.volume).abs()
                        <= 1e-6 * result.report.volume.max(1.0),
                    "{}: 报告体积 {} 与 trimmed {} 不一致",
                    case.label,
                    result.report.volume,
                    trimmed_volume
                );
                assert!(
                    (trimmed_area - result.report.area).abs() <= 1e-6 * result.report.area.max(1.0),
                    "{}: 报告面积 {} 与 trimmed {} 不一致",
                    case.label,
                    result.report.area,
                    trimmed_area
                );
                bucket.record_ok(median(&times));
            }
            Err(error) => {
                assert!(
                    error.code.starts_with("boolean."),
                    "{}: 失败必须是显式 boolean.* 错误码，实际 {}（{}）",
                    case.label,
                    error.code,
                    error.message
                );
                assert!(
                    !error.message.is_empty(),
                    "{}: 显式错误必须带可读说明",
                    case.label
                );
                bucket.record_err(error.code);
                failures.push(format!("{}: {}", case.label, error.code));
            }
        }
    }

    let elapsed = total_start.elapsed().as_secs_f64();
    let success: usize = buckets.values().map(|bucket| bucket.success).sum();
    let explicit_errors: usize = buckets.values().map(Bucket::error_total).sum();
    assert_eq!(success + explicit_errors, cases.len());

    println!("\n── M5 曲面布尔压力（{} 组）──", cases.len());
    for (name, bucket) in &buckets {
        println!(
            "{name:<20} 成功 {:>2} / 显式错误 {:>2}，中位 {:.2} ms",
            bucket.success,
            bucket.error_total(),
            bucket.median_ms()
        );
    }
    println!(
        "总耗时 {elapsed:.2} s；成功 {success}（其中空结果 {empty_results}） / 显式错误 {explicit_errors}"
    );
    if !failures.is_empty() {
        println!("显式错误列表：");
        for failure in &failures {
            println!("  {failure}");
        }
    }

    let bucket_list: Vec<(&str, Bucket)> = buckets.into_iter().collect();
    let json = format!(
        "{{\"suite\":\"curved-boolean\",\"cases\":{},\"success\":{},\"empty_results\":{},         \"explicit_errors\":{},\"elapsed_s\":{:.3},\"buckets\":{}}}",
        cases.len(),
        success,
        empty_results,
        explicit_errors,
        elapsed,
        buckets_json(&bucket_list)
    );
    write_json("m5-stress-curved-boolean.json", &json);

    assert!(
        success >= 48,
        "M5 曲面布尔成功数不应退化（当前健康基线 48/{}，实际 {success}/{}）；failures={failures:?}",
        cases.len(),
        cases.len()
    );
    assert!(
        explicit_errors <= 3,
        "M5 曲面布尔显式错误数不应超过基线 3，实际 {explicit_errors}：{failures:?}"
    );
    for (name, bucket) in &bucket_list {
        assert!(
            bucket.success > 0,
            "类别 {name} 成功数不能为 0（errors={:?}）",
            bucket.errors
        );
    }
}

/* ───────────────────────── 2. 曲面-曲面 S-S 压力 ───────────────────────── */

fn nurbs_sheet(seed: u64, amplitude: f64, z0: f64) -> Surface {
    let mut lcg = Lcg::new(seed);
    let count = 6usize;
    let degree = 3usize;
    let mut control_points: Vec<Vec<Point3>> = Vec::new();
    let phase = lcg.range(0.0, TAU);
    for i in 0..count {
        let mut row = Vec::with_capacity(count);
        for j in 0..count {
            let x = -1.5 + 3.0 * i as f64 / (count - 1) as f64;
            let y = -1.5 + 3.0 * j as f64 / (count - 1) as f64;
            let z = z0
                + amplitude
                    * ((i as f64 * 0.9 + phase).sin() * (j as f64 * 1.3 + phase * 0.5).cos()
                        + 0.35 * (i as f64 * 1.7 - j as f64 * 0.6 + phase).sin());
            row.push(p(x, y, z));
        }
        control_points.push(row);
    }
    // 6 个极点、3 次：10 个结点（4 + 2 内部 + 4）。
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0, 1.0, 1.0, 1.0];
    Surface::Nurbs(NurbsSurface {
        degree_u: degree,
        degree_v: degree,
        knots_u: knots.clone(),
        knots_v: knots,
        control_points,
        // 非有理曲面的 weights 必须为空（`surface.weights` 校验）。
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    })
}

fn plane_surface(z: f64) -> Surface {
    Surface::Plane(PlaneSurface {
        origin: p(0.0, 0.0, z),
        normal: Vec3::Z,
        x_axis: Vec3::X,
    })
}

fn sphere_surface(radius: f64) -> Surface {
    Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius,
    })
}

fn cylinder_surface(radius: f64) -> Surface {
    Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius,
    })
}

fn revolution_cylinder_surface(radius: f64) -> Surface {
    let profile = Curve::Line(LineCurve {
        reversed: false,
        start: p(radius, 0.0, -1.5),
        end: p(radius, 0.0, 1.5),
    });
    Surface::Revolution(RevolutionSurface {
        curve: profile,
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: None,
        v_domain: None,
    })
}

fn extrusion_plane_surface() -> Surface {
    let profile = Curve::Line(LineCurve {
        reversed: false,
        start: p(0.0, 0.0, -1.0),
        end: p(0.0, 2.0, 1.0),
    });
    Surface::Extrusion(ExtrusionSurface {
        profile,
        vector: Vec3::new(2.0, 0.0, 0.0),
        u_domain: Some([0.0, 1.0]),
        v_domain: None,
    })
}

struct SsCase {
    category: &'static str,
    label: String,
    first: Surface,
    second: Surface,
}

fn surface_surface_cases() -> Vec<SsCase> {
    let mut cases = Vec::new();
    let mut lcg = Lcg::new(2026_1206);

    // NURBS × NURBS：两张起伏片在同一 x/y 窗口内叠交。
    for index in 0..12 {
        let first = nurbs_sheet(
            lcg.range(1.0, 1e6) as u64,
            lcg.range(0.2, 0.6),
            lcg.range(-0.2, 0.2),
        );
        let second = nurbs_sheet(
            lcg.range(1.0, 1e6) as u64,
            lcg.range(0.2, 0.6),
            lcg.range(-0.2, 0.2),
        );
        cases.push(SsCase {
            category: "nurbs-nurbs",
            label: format!("nurbs-nurbs[{index}]"),
            first,
            second,
        });
    }

    // NURBS × 平面。
    for index in 0..8 {
        let sheet = nurbs_sheet(
            lcg.range(1.0, 1e6) as u64,
            lcg.range(0.2, 0.7),
            lcg.range(-0.2, 0.2),
        );
        cases.push(SsCase {
            category: "nurbs-plane",
            label: format!("nurbs-plane[{index}]"),
            first: sheet,
            second: plane_surface(lcg.range(-0.2, 0.2)),
        });
    }

    // NURBS × 解析球/圆柱。
    for index in 0..6 {
        let sheet = nurbs_sheet(
            lcg.range(1.0, 1e6) as u64,
            lcg.range(0.2, 0.6),
            lcg.range(-0.2, 0.2),
        );
        let (category, second) = if index < 3 {
            ("nurbs-sphere", sphere_surface(lcg.range(1.0, 1.8)))
        } else {
            ("nurbs-cylinder", cylinder_surface(lcg.range(0.8, 1.4)))
        };
        cases.push(SsCase {
            category,
            label: format!("{category}[{index}]"),
            first: sheet,
            second,
        });
    }

    // 旋转/拉伸曲面配对（M5.0 数值内核）。
    cases.push(SsCase {
        category: "revolution-extrusion",
        label: "revolution-cylinder×plane".to_string(),
        first: revolution_cylinder_surface(1.0),
        second: plane_surface(0.3),
    });
    cases.push(SsCase {
        category: "revolution-extrusion",
        label: "revolution-cylinder×extrusion".to_string(),
        first: revolution_cylinder_surface(1.0),
        second: extrusion_plane_surface(),
    });
    cases.push(SsCase {
        category: "revolution-extrusion",
        label: "revolution-cylinder×nurbs".to_string(),
        first: revolution_cylinder_surface(1.0),
        second: nurbs_sheet(424242, 0.3, 0.0),
    });
    cases.push(SsCase {
        category: "revolution-extrusion",
        label: "extrusion×nurbs".to_string(),
        first: extrusion_plane_surface(),
        second: nurbs_sheet(7777, 0.3, 0.0),
    });

    assert!(
        cases.len() >= 30,
        "S-S 压力用例必须 >= 30 组，实际 {}",
        cases.len()
    );
    cases
}

#[test]
#[ignore]
fn m5_stress_surface_surface() {
    let options = SsOptions::default();
    let cases = surface_surface_cases();
    let mut buckets: std::collections::BTreeMap<&'static str, Bucket> =
        std::collections::BTreeMap::new();
    let mut total_curves = 0usize;
    let mut max_residual: f64 = 0.0;
    let mut max_ms: f64 = 0.0;
    let total_start = Instant::now();

    for case in &cases {
        let start = Instant::now();
        let result = intersect_surface_surface(&case.first, &case.second, &options);
        let ms = start.elapsed().as_secs_f64() * 1000.0;
        max_ms = max_ms.max(ms);
        assert!(
            ms < 30_000.0,
            "{}: 单对耗时 {ms:.1} ms 超过 30 s 看门狗（疑似死循环）",
            case.label
        );
        assert!(
            result.supported,
            "{}: 组合应被支持，warnings={:?}",
            case.label, result.warnings
        );
        for curve in &result.curves {
            for sample in &curve.points {
                let first_point = evaluate_surface(&case.first, sample.u1, sample.v1)
                    .unwrap_or_else(|error| panic!("{}: 第一曲面求值：{error}", case.label));
                let second_point = evaluate_surface(&case.second, sample.u2, sample.v2)
                    .unwrap_or_else(|error| panic!("{}: 第二曲面求值：{error}", case.label));
                let residual = first_point.distance_to(second_point);
                max_residual = max_residual.max(residual);
                assert!(
                    residual < 1e-8,
                    "{}: 采样点残差 {residual:e} 必须 < 1e-8（u1={} v1={}）",
                    case.label,
                    sample.u1,
                    sample.v1
                );
                assert!(
                    sample.distance.is_finite() && sample.distance < 1e-8,
                    "{}: 记录残差 {} 必须 < 1e-8",
                    case.label,
                    sample.distance
                );
            }
            assert!(
                curve.max_distance.is_finite() && curve.max_distance < 1e-8,
                "{}: 交线 max_distance {} 必须 < 1e-8",
                case.label,
                curve.max_distance
            );
        }
        total_curves += result.curves.len();
        buckets.entry(case.category).or_default().record_ok(ms);
        println!(
            "{:<45} {:>3} 条交线 {:>8.2} ms  warnings={:?}",
            case.label,
            result.curves.len(),
            ms,
            result.warnings
        );
    }

    let elapsed = total_start.elapsed().as_secs_f64();
    println!("\n── M5 S-S 压力（{} 组）──", cases.len());
    for (name, bucket) in &buckets {
        println!(
            "{name:<22} 组 {:>2}，中位 {:.2} ms",
            bucket.success,
            bucket.median_ms()
        );
    }
    println!(
        "总耗时 {elapsed:.2} s；总交线 {total_curves} 条；最大残差 {max_residual:e}；单对最大 {max_ms:.1} ms"
    );

    let bucket_list: Vec<(&str, Bucket)> = buckets.into_iter().collect();
    let json = format!(
        "{{\"suite\":\"surface-surface\",\"cases\":{},\"curves\":{},\"max_residual\":{max_residual:e},\
         \"max_case_ms\":{max_ms:.3},\"elapsed_s\":{elapsed:.3},\"buckets\":{}}}",
        cases.len(),
        total_curves,
        buckets_json(&bucket_list)
    );
    write_json("m5-stress-surface-surface.json", &json);
}

/* ───────────────────────── 3. pipe / sew / cap 压力 ───────────────────────── */

fn line_curve(start: Point3, end: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start,
        end,
    })
}

fn arc_curve(
    center: Point3,
    radius: f64,
    normal: Vec3,
    x_axis: Vec3,
    start: f64,
    end: f64,
) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center,
        radius,
        normal,
        x_axis,
        start_angle: start,
        end_angle: end,
    })
}

fn closed_polyline(points: Vec<Point3>) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points,
        closed: true,
    })
}

fn is_watertight(brep: &Brep) -> bool {
    brep.validate().is_ok()
        && geom_ops::naked_edges(brep).is_empty()
        && geom_ops::edge_trim_counts(brep)
            .iter()
            .all(|count| *count == 2)
        && brep.flags.closed
        && brep.flags.solid
}

fn assert_watertight(brep: &Brep, label: &str) {
    assert!(
        is_watertight(brep),
        "{label}: 必须水密（validate/naked/closed/solid）"
    );
}

fn assert_open_sheet(brep: &Brep, label: &str) {
    brep.validate()
        .unwrap_or_else(|error| panic!("{label}: 开放曲面 validate 失败：{error:?}"));
    assert!(
        !brep.flags.closed && !brep.flags.solid,
        "{label}: 应标记为开放曲面"
    );
    assert!(
        !geom_ops::naked_edges(brep).is_empty(),
        "{label}: 开放曲面应有裸边"
    );
}

fn close_relative(actual: f64, expected: f64, relative: f64, label: &str) {
    let tolerance = expected.abs().max(1e-12) * relative;
    assert!(
        (actual - expected).abs() <= tolerance,
        "{label}: 实际 {actual}，期望 {expected}，差 {} 超过容差 {tolerance}",
        (actual - expected).abs()
    );
}

/// 删掉一个完整面及其 trim/loop（与 geom-ops 的测试 helper 同口径）。
fn remove_face_complete(brep: &mut Brep, face_index: usize) {
    let face = brep.faces[face_index].clone();
    let mut trim_remove = std::collections::BTreeSet::new();
    let mut loop_remove = std::collections::BTreeSet::new();
    for loop_index in &face.loops {
        loop_remove.insert(*loop_index);
        for trim in &brep.loops[*loop_index].trims {
            trim_remove.insert(*trim);
        }
    }
    let mut trim_map = vec![usize::MAX; brep.trims.len()];
    let mut trims = Vec::new();
    for (index, trim) in brep.trims.iter().enumerate() {
        if trim_remove.contains(&index) {
            continue;
        }
        trim_map[index] = trims.len();
        trims.push(trim.clone());
    }
    let mut loop_map = vec![usize::MAX; brep.loops.len()];
    let mut loops = Vec::new();
    for (index, loop_) in brep.loops.iter().enumerate() {
        if loop_remove.contains(&index) {
            continue;
        }
        loop_map[index] = loops.len();
        loops.push(Loop {
            kind: loop_.kind,
            trims: loop_.trims.iter().map(|trim| trim_map[*trim]).collect(),
        });
    }
    let mut faces = Vec::new();
    let mut attributes = Vec::new();
    for (index, other) in brep.faces.iter().enumerate() {
        if index == face_index {
            continue;
        }
        faces.push(Face {
            surface: other.surface,
            loops: other
                .loops
                .iter()
                .map(|loop_index| loop_map[*loop_index])
                .collect(),
            reversed: other.reversed,
        });
        let mut attribute = brep.face_attributes.get(index).cloned().unwrap_or_default();
        attribute.trim_history = None;
        attributes.push(attribute);
    }
    brep.trims = trims;
    brep.loops = loops;
    brep.faces = faces;
    brep.face_attributes = attributes;
    brep.shells.clear();
    brep.flags.closed = false;
    brep.flags.solid = false;
}

struct PipeStat {
    cases: usize,
    times_ms: Vec<f64>,
}

#[test]
#[ignore]
fn m5_stress_pipe_sew_cap() {
    use geom_ops::{
        cap_boundaries, extrude_solid, pipe_curve, revolve_surface, sew_faces, solid_area,
        solid_volume, CapOptions, ClosedMode, PipeOptions,
    };

    let mut lcg = Lcg::new(31_415_926);
    let mut pipe_stats: std::collections::BTreeMap<&'static str, PipeStat> =
        std::collections::BTreeMap::new();
    let mut pipe_cases = 0usize;
    let mut sew_cap_cases = 0usize;
    let total_start = Instant::now();

    // 直线管道：随机半径 × 随机长度（16 组）。
    for index in 0..16 {
        let radius = lcg.range(0.1, 1.0);
        let length = lcg.range(0.5, 5.0);
        let start = Instant::now();
        let rail = line_curve(Point3::ORIGIN, p(0.0, 0.0, length));
        let brep = pipe_curve(&rail, radius, &PipeOptions::default())
            .unwrap_or_else(|error| panic!("直线管道[{index}]: {error}"));
        let ms = start.elapsed().as_secs_f64() * 1000.0;
        assert_watertight(&brep, &format!("直线管道[{index}]"));
        let volume = solid_volume(&brep, 1e-9).expect("管道体积");
        close_relative(volume, PI * radius * radius * length, 1e-9, "直线管道体积");
        let area = solid_area(&brep, 1e-9).expect("管道面积");
        close_relative(
            area,
            TAU * radius * length + TAU * radius * radius,
            1e-9,
            "直线管道面积",
        );
        pipe_stats
            .entry("line")
            .or_insert_with(|| PipeStat {
                cases: 0,
                times_ms: Vec::new(),
            })
            .times_ms
            .push(ms);
        pipe_stats.get_mut("line").unwrap().cases += 1;
        pipe_cases += 1;
    }

    // 开放圆弧管道：随机半径/长度/张角（10 组）。
    for index in 0..10 {
        let major = lcg.range(1.5, 4.0);
        let radius = lcg.range(0.05, 0.4).min(major * 0.5);
        let angle = lcg.range(FRAC_PI_2, PI);
        let start = Instant::now();
        let rail = arc_curve(Point3::ORIGIN, major, Vec3::Z, Vec3::X, 0.0, angle);
        let brep = pipe_curve(&rail, radius, &PipeOptions::default())
            .unwrap_or_else(|error| panic!("圆弧管道[{index}]: {error}"));
        let ms = start.elapsed().as_secs_f64() * 1000.0;
        assert_watertight(&brep, &format!("圆弧管道[{index}]"));
        let length = major * angle;
        let volume = solid_volume(&brep, 1e-9).expect("圆弧管道体积");
        close_relative(volume, PI * radius * radius * length, 1e-9, "圆弧管道体积");
        let area = solid_area(&brep, 1e-9).expect("圆弧管道面积");
        close_relative(
            area,
            TAU * radius * length + TAU * radius * radius,
            1e-9,
            "圆弧管道面积",
        );
        pipe_stats
            .entry("arc")
            .or_insert_with(|| PipeStat {
                cases: 0,
                times_ms: Vec::new(),
            })
            .times_ms
            .push(ms);
        pipe_stats.get_mut("arc").unwrap().cases += 1;
        pipe_cases += 1;
    }

    // 闭合圆轨道环面（4 组）。
    for index in 0..4 {
        let major = lcg.range(1.5, 4.0);
        let radius = lcg.range(0.15, 0.5);
        let start = Instant::now();
        let rail = arc_curve(Point3::ORIGIN, major, Vec3::Z, Vec3::X, 0.0, TAU);
        let options = PipeOptions {
            closed: ClosedMode::Closed,
            ..PipeOptions::default()
        };
        let brep = pipe_curve(&rail, radius, &options)
            .unwrap_or_else(|error| panic!("闭合环面[{index}]: {error}"));
        let ms = start.elapsed().as_secs_f64() * 1000.0;
        assert_watertight(&brep, &format!("闭合环面[{index}]"));
        let volume = solid_volume(&brep, 1e-9).expect("环面体积");
        close_relative(
            volume,
            2.0 * PI * PI * major * radius * radius,
            1e-9,
            "环面体积",
        );
        let area = solid_area(&brep, 1e-9).expect("环面面积");
        close_relative(area, 4.0 * PI * PI * major * radius, 1e-9, "环面面积");
        pipe_stats
            .entry("torus")
            .or_insert_with(|| PipeStat {
                cases: 0,
                times_ms: Vec::new(),
            })
            .times_ms
            .push(ms);
        pipe_stats.get_mut("torus").unwrap().cases += 1;
        pipe_cases += 1;
    }

    // 无端盖开放圆管（2 组）：显式开放 + 侧面积。
    for index in 0..2 {
        let radius = lcg.range(0.2, 0.8);
        let length = lcg.range(1.0, 4.0);
        let start = Instant::now();
        let rail = line_curve(Point3::ORIGIN, p(0.0, 0.0, length));
        let options = PipeOptions {
            caps: false,
            ..PipeOptions::default()
        };
        let brep = pipe_curve(&rail, radius, &options)
            .unwrap_or_else(|error| panic!("开放圆管[{index}]: {error}"));
        let ms = start.elapsed().as_secs_f64() * 1000.0;
        assert_open_sheet(&brep, &format!("开放圆管[{index}]"));
        let area = solid_area(&brep, 1e-9).expect("侧面积");
        close_relative(area, TAU * radius * length, 1e-9, "开放圆管侧面积");
        pipe_stats
            .entry("open")
            .or_insert_with(|| PipeStat {
                cases: 0,
                times_ms: Vec::new(),
            })
            .times_ms
            .push(ms);
        pipe_stats.get_mut("open").unwrap().cases += 1;
        pipe_cases += 1;
    }

    // 线性渐变圆台（2 组）。
    for index in 0..2 {
        let length = lcg.range(1.0, 4.0);
        let radius_start = lcg.range(0.2, 0.6);
        let radius_end = lcg.range(0.7, 1.2);
        let start = Instant::now();
        let rail = line_curve(Point3::ORIGIN, p(0.0, 0.0, length));
        let options = PipeOptions {
            radius_end: Some(radius_end),
            ..PipeOptions::default()
        };
        let brep = pipe_curve(&rail, radius_start, &options)
            .unwrap_or_else(|error| panic!("圆台管[{index}]: {error}"));
        let ms = start.elapsed().as_secs_f64() * 1000.0;
        assert_watertight(&brep, &format!("圆台管[{index}]"));
        let volume = solid_volume(&brep, 1e-9).expect("圆台体积");
        let expected = PI * length / 3.0
            * (radius_start * radius_start + radius_start * radius_end + radius_end * radius_end);
        close_relative(volume, expected, 1e-9, "圆台体积");
        pipe_stats
            .entry("frustum")
            .or_insert_with(|| PipeStat {
                cases: 0,
                times_ms: Vec::new(),
            })
            .times_ms
            .push(ms);
        pipe_stats.get_mut("frustum").unwrap().cases += 1;
        pipe_cases += 1;
    }

    // 两半盒缝合（尺寸 1/2/3）。
    for size in [1.0_f64, 2.0, 3.0] {
        let mut left = extrude_solid(
            &closed_polyline(vec![
                p(0.0, 0.0, 0.0),
                p(0.0, size, 0.0),
                p(0.0, size, size),
                p(0.0, 0.0, size),
            ]),
            Vec3::X,
        )
        .expect("左半盒");
        remove_face_complete(&mut left, 2);
        let mut right = extrude_solid(
            &closed_polyline(vec![
                p(1.0, 0.0, 0.0),
                p(1.0, size, 0.0),
                p(1.0, size, size),
                p(1.0, 0.0, size),
            ]),
            Vec3::X,
        )
        .expect("右半盒");
        remove_face_complete(&mut right, 1);
        let start = Instant::now();
        let brep = sew_faces(&[left, right], 1e-6).expect("缝合两半盒");
        let _ms = start.elapsed().as_secs_f64() * 1000.0;
        assert_watertight(&brep, "缝合两半盒");
        let volume = solid_volume(&brep, 1e-9).expect("缝合体积");
        // 左右半盒各沿 +X 拉伸 1（y/z 截面 size×size），总体积 = 2·size²。
        close_relative(volume, 2.0 * size * size, 1e-9, "缝合体积");
        sew_cap_cases += 1;
    }

    // 开口盒封盖（尺寸 1/2/3）。
    for size in [1.0_f64, 2.0, 3.0] {
        let mut open = extrude_solid(
            &closed_polyline(vec![
                p(0.0, 0.0, 0.0),
                p(size, 0.0, 0.0),
                p(size, size, 0.0),
                p(0.0, size, 0.0),
            ]),
            Vec3::new(0.0, 0.0, size),
        )
        .expect("开口盒");
        remove_face_complete(&mut open, 2);
        assert!(!geom_ops::naked_edges(&open).is_empty(), "开口盒应有裸边");
        let start = Instant::now();
        let capped = cap_boundaries(&open, CapOptions::default()).expect("盒封盖");
        let _ms = start.elapsed().as_secs_f64() * 1000.0;
        assert_watertight(&capped, "盒封盖");
        let volume = solid_volume(&capped, 1e-9).expect("封盖体积");
        close_relative(volume, size * size * size, 1e-9, "封盖体积");
        sew_cap_cases += 1;
    }

    // 开口圆柱封盖（2 组）。
    for (radius, height) in [(1.5_f64, 2.0_f64), (2.5, 3.0)] {
        let profile = line_curve(p(radius, 0.0, 0.0), p(radius, 0.0, height));
        let sheet = revolve_surface(&profile, Point3::ORIGIN, Vec3::Z, TAU).expect("开口圆柱");
        assert_eq!(geom_ops::naked_edges(&sheet).len(), 2, "开口圆柱两端裸边");
        let capped = cap_boundaries(&sheet, CapOptions::default()).expect("圆柱封盖");
        assert_watertight(&capped, "圆柱封盖");
        let volume = solid_volume(&capped, 1e-9).expect("圆柱体积");
        close_relative(volume, PI * radius * radius * height, 1e-9, "圆柱体积");
        sew_cap_cases += 1;
    }

    let elapsed = total_start.elapsed().as_secs_f64();
    assert!(
        pipe_cases >= 20,
        "pipe 用例必须 >= 20 组，实际 {pipe_cases}"
    );
    assert!(
        sew_cap_cases >= 6,
        "sew/cap 用例必须 >= 6 组，实际 {sew_cap_cases}"
    );

    println!("\n── M5 pipe/sew/cap 压力（pipe {pipe_cases} 组，sew/cap {sew_cap_cases} 组）──");
    let mut bucket_items = Vec::new();
    for (name, stat) in &pipe_stats {
        println!(
            "{name:<10} {:>2} 组，中位 {:.2} ms",
            stat.cases,
            median(&stat.times_ms)
        );
        let errors: Vec<String> = Vec::new();
        let _ = errors;
        bucket_items.push(format!(
            "{{\"category\":\"{name}\",\"cases\":{},\"median_ms\":{:.4}}}",
            stat.cases,
            median(&stat.times_ms)
        ));
    }
    println!("总耗时 {elapsed:.2} s");

    let json = format!(
        "{{\"suite\":\"pipe-sew-cap\",\"pipe_cases\":{pipe_cases},\"sew_cap_cases\":{sew_cap_cases},\
         \"elapsed_s\":{elapsed:.3},\"buckets\":[{}]}}",
        bucket_items.join(",")
    );
    write_json("m5-stress-pipe-sew-cap.json", &json);
}
