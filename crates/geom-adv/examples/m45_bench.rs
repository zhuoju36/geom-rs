//! M4.5：geom-rs 侧差分基准数据导出（**只读基准，不改几何算法**）。
//!
//! 输出一段 JSON 到 stdout，由 `tests/bench/compare-m45.mjs` 与 OCCT sidecar
//! 的结果合并成 `tests/bench/results-*.json` 与 `docs/m4.5-benchmark.md` 的表格。
//!
//! 口径：
//! - 计时 10 次取中位，前面先跑 3 次 warm-up（同机、release）；
//! - 布尔：输入平面体只构造一次，计时只含 `geom_adv::boolean`（含报告里的
//!   体积/面积散度积分，对齐 OCCT `booleanBody` 一并返回 GProp 质量属性）；
//! - 构造：计时只含构造器本身；另给 `msWithMass`（构造 + 体积 + 面积），
//!   因为 OCCT `createBody` 的响应**总是**带 GProp 质量属性；
//! - 圆角/倒角/抽壳：计时只含算子本身；另给 `msWithMass`。OCCT 侧
//!   `filletBrepEdges` 的响应还包含结果三角化，口径差异在报告里写明；
//! - 失败一律如实输出 `ok:false` + 稳定错误码 + 原文，不用 0 或估算值填充。
//!
//! 用法（在 geom-rs 根目录）：
//! ```sh
//! cargo run --release -p geom-adv --example m45_bench > /tmp/geom-m45.json
//! ```

use std::f64::consts::{PI, TAU};
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use geom_adv::{
    boolean, chamfer_edges, fillet_edges, naked_edge_count, shell_solid, BooleanOp, BooleanOptions,
    PlanarFace, PlanarSolid,
};
use geom_core::brep::Brep;
use geom_core::curve::{ArcCurve, Curve, PolylineCurve};
use geom_core::surface::PlaneSurface;
use geom_core::{Point3, Vec3};
use geom_ops::{
    extrude_solid, face_area, revolve_solid, revolve_surface, solid_area, solid_volume, OpsResult,
};

const REPS: usize = 10;
const WARMUP: usize = 3;
const MASS_TOLERANCE: f64 = 1e-9;

/* ───────────────────────── JSON 小工具 ───────────────────────── */

/// 有限数按 15 位有效数字输出；非有限数写 `null`（协议里 NaN/Inf 非法）。
fn num(value: f64) -> String {
    if value.is_finite() {
        format!("{value:.15e}")
    } else {
        "null".to_string()
    }
}

fn opt_num(value: Option<f64>) -> String {
    match value {
        Some(value) => num(value),
        None => "null".to_string(),
    }
}

fn boolean_lit(value: bool) -> &'static str {
    if value {
        "true"
    } else {
        "false"
    }
}

fn string(value: &str) -> String {
    let mut out = String::with_capacity(value.len() + 2);
    out.push('"');
    for ch in value.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            ch if (ch as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", ch as u32)),
            ch => out.push(ch),
        }
    }
    out.push('"');
    out
}

fn numbers(values: &[f64]) -> String {
    let items: Vec<String> = values.iter().map(|value| num(*value)).collect();
    format!("[{}]", items.join(","))
}

fn string_list(values: &[String]) -> String {
    let items: Vec<String> = values.iter().map(|value| string(value)).collect();
    format!("[{}]", items.join(","))
}

/* ───────────────────────── 计时 ───────────────────────── */

fn median(samples: &[f64]) -> f64 {
    let mut sorted = samples.to_vec();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let count = sorted.len();
    if count == 0 {
        return f64::NAN;
    }
    if count % 2 == 1 {
        sorted[count / 2]
    } else {
        (sorted[count / 2 - 1] + sorted[count / 2]) / 2.0
    }
}

fn time_median(mut op: impl FnMut()) -> (f64, Vec<f64>) {
    for _ in 0..WARMUP {
        op();
    }
    let mut samples = Vec::with_capacity(REPS);
    for _ in 0..REPS {
        let start = Instant::now();
        op();
        samples.push(start.elapsed().as_secs_f64() * 1000.0);
    }
    let median = median(&samples);
    (median, samples)
}

/* ───────────────────────── 形状描述 ───────────────────────── */

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// 基准输入形状（同时给出 OCCT 侧的构造描述）。
#[derive(Clone)]
enum Shape {
    Box { min: [f64; 3], max: [f64; 3] },
    LPrism,
}

/// L 形棱柱（凹多面体）：底面 L 多边形 + 6 个侧面，高 1（与 M4.3 测试同一构造）。
fn l_prism() -> PlanarSolid {
    let profile = [
        (0.0, 0.0),
        (2.0, 0.0),
        (2.0, 1.0),
        (1.0, 1.0),
        (1.0, 2.0),
        (0.0, 2.0),
    ];
    let (bottom, top) = (0.0, 1.0);
    let mut faces = Vec::new();
    for (height, normal) in [
        (bottom, Vec3::new(0.0, 0.0, -1.0)),
        (top, Vec3::new(0.0, 0.0, 1.0)),
    ] {
        let outer: Vec<Point3> = profile
            .iter()
            .map(|(x, y)| Point3::new(*x, *y, height))
            .collect();
        faces.push(
            PlanarFace::new(
                PlaneSurface {
                    origin: Point3::new(0.0, 0.0, height),
                    normal,
                    x_axis: Vec3::X,
                },
                outer,
            )
            .expect("L 形端面"),
        );
    }
    for index in 0..profile.len() {
        let (x0, y0) = profile[index];
        let (x1, y1) = profile[(index + 1) % profile.len()];
        let normal = Vec3::new(y1 - y0, -(x1 - x0), 0.0).normalized().unwrap();
        let outer = vec![
            Point3::new(x0, y0, bottom),
            Point3::new(x1, y1, bottom),
            Point3::new(x1, y1, top),
            Point3::new(x0, y0, top),
        ];
        faces.push(
            PlanarFace::new(
                PlaneSurface {
                    origin: Point3::new(x0, y0, bottom),
                    normal,
                    x_axis: Vec3::Z,
                },
                outer,
            )
            .expect("L 形侧面"),
        );
    }
    PlanarSolid::new(faces).expect("L 形棱柱")
}

fn solid_of(shape: &Shape) -> PlanarSolid {
    match shape {
        Shape::Box { min, max } => PlanarSolid::box_from_corners(
            point(min[0], min[1], min[2]),
            point(max[0], max[1], max[2]),
        )
        .expect("盒子平面体"),
        Shape::LPrism => l_prism(),
    }
}

/// OCCT 侧构造描述（`tests/bench/compare-m45.mjs` 按 type 分派）。
fn occt_desc(shape: &Shape) -> String {
    match shape {
        Shape::Box { min, max } => format!(
            "{{\"type\":\"box\",\"size\":[{},{},{}],\"position\":[{},{},{}]}}",
            num(max[0] - min[0]),
            num(max[1] - min[1]),
            num(max[2] - min[2]),
            num(min[0]),
            num(min[1]),
            num(min[2])
        ),
        Shape::LPrism => concat!(
            "{\"type\":\"l_prism\",\"height\":1,",
            "\"boxes\":[[[0,0,0],[2,1,1]],[[0,1,0],[1,1,1]]]}"
        )
        .to_string(),
    }
}

/* ───────────────────────── 布尔基准 ───────────────────────── */

struct BoolCase {
    id: &'static str,
    label: &'static str,
    note: &'static str,
    a: Shape,
    b: Shape,
    /// A、B、A∩B 的解析体积。
    va: f64,
    vb: f64,
    v_inter: f64,
    /// 解析面积（None = 手算不划算，只用两侧交叉校验）。
    aa: Option<f64>,
    ab: Option<f64>,
    a_union: Option<f64>,
    a_inter: Option<f64>,
    a_diff: Option<f64>,
}

fn bool_cases() -> Vec<BoolCase> {
    vec![
        BoolCase {
            id: "overlap",
            label: "重叠（角部交叠 1×1×1）",
            note: "两个 2³ 盒子沿对角线错位 1；并集/交集/差集都非退化",
            a: Shape::Box {
                min: [0.0; 3],
                max: [2.0; 3],
            },
            b: Shape::Box {
                min: [1.0; 3],
                max: [3.0; 3],
            },
            va: 8.0,
            vb: 8.0,
            v_inter: 1.0,
            aa: Some(24.0),
            ab: Some(24.0),
            a_union: Some(42.0),
            a_inter: Some(6.0),
            a_diff: Some(24.0),
        },
        BoolCase {
            id: "contain",
            label: "包含（B 完全在 A 内）",
            note: "差集形成内腔：外表面 + 空腔壁，2 个壳",
            a: Shape::Box {
                min: [0.0; 3],
                max: [2.0; 3],
            },
            b: Shape::Box {
                min: [0.5; 3],
                max: [1.5; 3],
            },
            va: 8.0,
            vb: 1.0,
            v_inter: 1.0,
            aa: Some(24.0),
            ab: Some(6.0),
            a_union: Some(24.0),
            a_inter: Some(6.0),
            a_diff: Some(30.0),
        },
        BoolCase {
            id: "disjoint",
            label: "相离（无接触）",
            note: "并集 2 个壳；交集为空（geom 空结果 / OCCT 报空结果错误）",
            a: Shape::Box {
                min: [0.0; 3],
                max: [1.0; 3],
            },
            b: Shape::Box {
                min: [3.0; 3],
                max: [4.0; 3],
            },
            va: 1.0,
            vb: 1.0,
            v_inter: 0.0,
            aa: Some(6.0),
            ab: Some(6.0),
            a_union: Some(12.0),
            a_inter: Some(0.0),
            a_diff: Some(6.0),
        },
        BoolCase {
            id: "coplanar",
            label: "共面（4 个侧面同向共面）",
            note: "两个 2×1×1 并排，y/z 四面共面；考共面去重",
            a: Shape::Box {
                min: [0.0, 0.0, 0.0],
                max: [2.0, 1.0, 1.0],
            },
            b: Shape::Box {
                min: [1.0, 0.0, 0.0],
                max: [3.0, 1.0, 1.0],
            },
            va: 2.0,
            vb: 2.0,
            v_inter: 1.0,
            aa: Some(10.0),
            ab: Some(10.0),
            a_union: Some(14.0),
            a_inter: Some(6.0),
            a_diff: Some(6.0),
        },
        BoolCase {
            id: "edge_touch",
            label: "共边（只共一条棱）",
            note: "交集零体积为空；并集在 geom 侧是非流形（如实记录错误）",
            a: Shape::Box {
                min: [0.0; 3],
                max: [1.0; 3],
            },
            b: Shape::Box {
                min: [1.0, 0.0, 1.0],
                max: [2.0, 1.0, 2.0],
            },
            va: 1.0,
            vb: 1.0,
            v_inter: 0.0,
            aa: Some(6.0),
            ab: Some(6.0),
            a_union: None,
            a_inter: Some(0.0),
            a_diff: Some(6.0),
        },
        BoolCase {
            id: "concave_l",
            label: "凹 L 体（L 棱柱 ∩ 盒）",
            note: "A 为 2×2 底去 1×1 角的 L 棱柱（V=3、A=14），B 只穿过下臂",
            a: Shape::LPrism,
            b: Shape::Box {
                min: [1.0, 0.25, 0.25],
                max: [2.5, 0.75, 0.75],
            },
            va: 3.0,
            vb: 0.375,
            v_inter: 0.25,
            aa: Some(14.0),
            ab: Some(3.5),
            a_union: None,
            a_inter: Some(2.5),
            a_diff: None,
        },
    ]
}

fn op_volume(op: BooleanOp, va: f64, vb: f64, v_inter: f64) -> f64 {
    match op {
        BooleanOp::Union => va + vb - v_inter,
        BooleanOp::Intersection => v_inter,
        BooleanOp::Difference => va - v_inter,
    }
}

fn op_area(case: &BoolCase, op: BooleanOp) -> Option<f64> {
    match op {
        BooleanOp::Union => case.a_union,
        BooleanOp::Intersection => case.a_inter,
        BooleanOp::Difference => case.a_diff,
    }
}

fn relative_error(actual: f64, expected: f64) -> Option<f64> {
    if expected > 0.0 {
        Some((actual - expected).abs() / expected)
    } else {
        None
    }
}

fn boolean_section() -> String {
    let options = BooleanOptions::default();
    let mut cases = Vec::new();
    for case in bool_cases() {
        let first = solid_of(&case.a);
        let second = solid_of(&case.b);
        let mut ops = Vec::new();
        for op in [
            BooleanOp::Union,
            BooleanOp::Intersection,
            BooleanOp::Difference,
        ] {
            // 一次非计时调用拿指标与错误，再计时 10 次取中位。
            let result = boolean(&first, &second, op, &options);
            let (median_ms, samples) = time_median(|| {
                let _ = boolean(&first, &second, op, &options);
            });
            let analytic_volume = op_volume(op, case.va, case.vb, case.v_inter);
            let analytic_area = op_area(&case, op);
            let body = match result {
                Ok(result) => {
                    let report = &result.report;
                    let valid = result.brep.validate().is_ok() && report.naked_edges == 0;
                    let volume_err = relative_error(report.volume, analytic_volume);
                    let area_err = analytic_area.and_then(|area| relative_error(report.area, area));
                    format!(
                        concat!(
                            "\"ok\":true,\"empty\":{empty},",
                            "\"volume\":{volume},\"area\":{area},",
                            "\"faceCount\":{faces},\"edgeCount\":{edges},\"vertexCount\":{vertices},",
                            "\"shellCount\":{shells},\"nakedEdges\":{naked},\"valid\":{valid},",
                            "\"facePairIntersections\":{pairs},\"cutLines\":{cuts},",
                            "\"warnings\":{warnings},",
                            "\"analyticVolume\":{av},\"analyticArea\":{aa},",
                            "\"volumeRelErrVsAnalytic\":{verr},\"areaRelErrVsAnalytic\":{aerr},",
                            "\"ms\":{ms},\"msSamples\":{samples}"
                        ),
                        empty = boolean_lit(report.empty),
                        volume = num(report.volume),
                        area = num(report.area),
                        faces = report.face_count,
                        edges = report.edge_count,
                        vertices = report.vertex_count,
                        shells = report.shell_count,
                        naked = report.naked_edges,
                        valid = boolean_lit(valid),
                        pairs = report.face_pair_intersections,
                        cuts = report.cut_lines,
                        warnings = string_list(&report.warnings),
                        av = num(analytic_volume),
                        aa = opt_num(analytic_area),
                        verr = opt_num(volume_err),
                        aerr = opt_num(area_err),
                        ms = num(median_ms),
                        samples = numbers(&samples),
                    )
                }
                Err(error) => format!(
                    concat!(
                        "\"ok\":false,\"error\":{{\"code\":{},\"message\":{}}},",
                        "\"analyticVolume\":{},\"analyticArea\":{},",
                        "\"ms\":{},\"msSamples\":{}"
                    ),
                    string(error.code),
                    string(&error.message),
                    num(analytic_volume),
                    opt_num(analytic_area),
                    num(median_ms),
                    numbers(&samples)
                ),
            };
            ops.push(format!("{{\"op\":{},{}}}", string(op.as_str()), body));
        }
        cases.push(format!(
            concat!(
                "{{\"id\":{},\"label\":{},\"note\":{},",
                "\"inputs\":{{\"a\":{},\"b\":{},\"aVolume\":{},\"bVolume\":{},\"aArea\":{},\"bArea\":{}}},",
                "\"ops\":[{}]}}"
            ),
            string(case.id),
            string(case.label),
            string(case.note),
            occt_desc(&case.a),
            occt_desc(&case.b),
            num(case.va),
            num(case.vb),
            opt_num(case.aa),
            opt_num(case.ab),
            ops.join(",")
        ));
    }
    format!("[{}]", cases.join(","))
}

/* ───────────────────────── 体积/面积口径 ───────────────────────── */

/// 体积/面积测量口径：**优先 `PlanarSolid`**（对带空腔的多壳实体才是对的），
/// 含曲面时退回 `geom_ops::solid_volume` / `solid_area`。
///
/// 为什么分开：`geom_ops::solid_volume` 的平面面片贡献按「法向背离内部参考点」
/// 定号（`planar_volume_contribution`），遇到内壳（空腔壁）会把空腔**加**进
/// 体积。M4.5 实测：单位盒 0.1 抽壳 `solid_volume=1.512`，
/// `PlanarSolid::volume()=0.488`（解析值 0.488）；包含差集 `9.0` vs `7.0`。
/// 本基准不修改该算法，只选正确口径记录，并把差异写进报告。
fn mass_of(brep: &Brep) -> (Option<f64>, Option<f64>, &'static str) {
    // 先看曲面表决定走哪条路：对含圆柱面的结果（圆角）`PlanarSolid::from_brep`
    // 会走完整的失败路径，实测 11.6 ms/次（平面结果只要 0.06 ms），
    // 把它当"试探"会污染 msWithMass。
    let all_planar = brep
        .surfaces
        .iter()
        .all(|surface| matches!(surface, geom_core::surface::Surface::Plane(_)));
    if all_planar {
        if let Ok(solid) = PlanarSolid::from_brep(brep) {
            return (Some(solid.volume()), Some(solid.area()), "planar-solid");
        }
    }
    (
        solid_volume(brep, MASS_TOLERANCE).ok(),
        solid_area(brep, MASS_TOLERANCE).ok(),
        "geom-ops",
    )
}

/* ───────────────────────── 构造基准 ───────────────────────── */

fn rect_xy(width: f64, height: f64) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(width, 0.0, 0.0),
            point(width, height, 0.0),
            point(0.0, height, 0.0),
        ],
        closed: true,
    })
}

/// xz 平面里的闭合矩形（`x` 为半径方向、`z` 为轴向），绕 z 轴旋转用。
fn rect_xz(radius: f64, height: f64) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(radius, 0.0, 0.0),
            point(radius, 0.0, height),
            point(0.0, 0.0, height),
        ],
        closed: true,
    })
}

/// xz 平面里的直角三角形（直角边在轴上）：底边半径 R、高 H。
fn triangle_xz(radius: f64, height: f64) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(radius, 0.0, 0.0),
            point(0.0, 0.0, height),
        ],
        closed: true,
    })
}

/// 一条构造记录：计时 + 质量属性 + 与解析值的相对误差。
fn construct_row(
    id: &str,
    label: &str,
    note: &str,
    occt: &str,
    analytic_volume: Option<f64>,
    analytic_area: Option<f64>,
    build: &dyn Fn() -> OpsResult<Brep>,
) -> String {
    let (construct_ms, construct_samples) = time_median(|| {
        let _ = build();
    });
    // OCCT 的 createBody 响应总带 GProp 质量属性：另记「构造 + 测体积/面积」。
    let (with_mass_ms, with_mass_samples) = time_median(|| {
        if let Ok(brep) = build() {
            let _ = mass_of(&brep);
        }
    });
    match build() {
        Ok(brep) => {
            let (volume, area, mass_api) = mass_of(&brep);
            let naked = naked_edge_count(&brep);
            let valid = brep.validate().is_ok() && naked == 0;
            let volume_err = match (volume, analytic_volume) {
                (Some(volume), Some(expected)) => relative_error(volume, expected),
                _ => None,
            };
            let area_err = match (area, analytic_area) {
                (Some(area), Some(expected)) => relative_error(area, expected),
                _ => None,
            };
            format!(
                concat!(
                    "{{\"id\":{},\"label\":{},\"note\":{},\"occt\":{},",
                    "\"ok\":true,\"volume\":{},\"area\":{},",
                    "\"faceCount\":{},\"edgeCount\":{},\"vertexCount\":{},\"surfaceCount\":{},",
                    "\"shellCount\":{},\"nakedEdges\":{},\"valid\":{},\"empty\":false,",
                    "\"massApi\":{},",
                    "\"analyticVolume\":{},\"analyticArea\":{},",
                    "\"volumeRelErrVsAnalytic\":{},\"areaRelErrVsAnalytic\":{},",
                    "\"ms\":{},\"msSamples\":{},\"msWithMass\":{},\"msWithMassSamples\":{}}}"
                ),
                string(id),
                string(label),
                string(note),
                occt,
                opt_num(volume),
                opt_num(area),
                brep.faces.len(),
                brep.edges.len(),
                brep.vertices.len(),
                brep.surfaces.len(),
                brep.shells.len(),
                naked,
                boolean_lit(valid),
                string(mass_api),
                opt_num(analytic_volume),
                opt_num(analytic_area),
                opt_num(volume_err),
                opt_num(area_err),
                num(construct_ms),
                numbers(&construct_samples),
                num(with_mass_ms),
                numbers(&with_mass_samples)
            )
        }
        Err(error) => format!(
            concat!(
                "{{\"id\":{},\"label\":{},\"note\":{},\"occt\":{},",
                "\"ok\":false,\"error\":{{\"code\":{},\"message\":{}}},",
                "\"analyticVolume\":{},\"analyticArea\":{},",
                "\"ms\":{},\"msSamples\":{},\"msWithMass\":{},\"msWithMassSamples\":{}}}"
            ),
            string(id),
            string(label),
            string(note),
            occt,
            string(error.code),
            string(&error.message),
            opt_num(analytic_volume),
            opt_num(analytic_area),
            num(construct_ms),
            numbers(&construct_samples),
            num(with_mass_ms),
            numbers(&with_mass_samples)
        ),
    }
}

fn construct_section() -> String {
    let mut rows = Vec::new();

    // 长方体 2×3×4：V=24、A=52。
    let box_profile = rect_xy(2.0, 3.0);
    rows.push(construct_row(
        "box",
        "长方体 2×3×4（extrude 矩形）",
        "geom 侧 extrude_solid：闭合矩形轮廓拉伸；OCCT 侧 BRepPrimAPI_MakeBox",
        "{\"type\":\"box\",\"size\":[2,3,4],\"position\":[0,0,0]}",
        Some(24.0),
        Some(52.0),
        &|| extrude_solid(&box_profile, Vec3::new(0.0, 0.0, 4.0)),
    ));

    // 圆柱 r=2、h=5：V=20π、A=28π。
    let cylinder_profile = rect_xz(2.0, 5.0);
    rows.push(construct_row(
        "cylinder",
        "圆柱 r=2 h=5（revolve 矩形）",
        "geom 侧 revolve_solid：xz 矩形绕 z 轴整周；OCCT 侧 BRepPrimAPI_MakeCylinder",
        "{\"type\":\"cylinder\",\"size\":[2,5],\"position\":[0,0,0]}",
        Some(PI * 4.0 * 5.0),
        Some(2.0 * PI * 2.0 * 5.0 + 2.0 * PI * 4.0),
        &|| revolve_solid(&cylinder_profile, Point3::ORIGIN, Vec3::Z, TAU),
    ));

    // 圆锥 r=2、h=3：V=4π、A=πrL+πr²。
    let cone_profile = triangle_xz(2.0, 3.0);
    let slant = (4.0_f64 + 9.0).sqrt();
    rows.push(construct_row(
        "cone",
        "圆锥 r=2 h=3（revolve 三角形）",
        "geom 侧 revolve_solid：xz 直角三角形绕 z 轴整周；OCCT 侧 BRepPrimAPI_MakeCone",
        "{\"type\":\"cone\",\"size\":[2,0,3],\"position\":[0,0,0]}",
        Some(PI * 4.0 * 3.0 / 3.0),
        Some(PI * 2.0 * slant + PI * 4.0),
        &|| revolve_solid(&cone_profile, Point3::ORIGIN, Vec3::Z, TAU),
    ));

    // 球 r=2：geom 侧没有解析球实体构造（见 surfaceOnly 与 error）。
    let sphere_radius = 2.0;
    let sphere_analytic_volume = 4.0 / 3.0 * PI * sphere_radius * sphere_radius * sphere_radius;
    let sphere_analytic_area = 4.0 * PI * sphere_radius * sphere_radius;
    let sphere_arc = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius: sphere_radius,
        normal: Vec3::Y,
        x_axis: Vec3::X,
        start_angle: -PI / 2.0,
        end_angle: PI / 2.0,
    });
    let (sphere_ms, sphere_samples) = time_median(|| {
        let _ = revolve_solid(&sphere_arc, Point3::ORIGIN, Vec3::Z, TAU);
    });
    let sphere_error = revolve_solid(&sphere_arc, Point3::ORIGIN, Vec3::Z, TAU).err();
    let (surface_ms, surface_samples) = time_median(|| {
        let _ = revolve_surface(&sphere_arc, Point3::ORIGIN, Vec3::Z, TAU);
    });
    let surface_only = match revolve_surface(&sphere_arc, Point3::ORIGIN, Vec3::Z, TAU) {
        Ok(brep) => {
            let area = face_area(&brep, 0, MASS_TOLERANCE).ok();
            format!(
                concat!(
                    "\"surfaceOnly\":{{\"ok\":true,\"area\":{},\"analyticArea\":{},",
                    "\"areaRelErrVsAnalytic\":{},\"faceCount\":{},\"nakedEdges\":{},\"valid\":{},",
                    "\"ms\":{},\"msSamples\":{}}}"
                ),
                opt_num(area),
                num(sphere_analytic_area),
                opt_num(area.and_then(|area| relative_error(area, sphere_analytic_area))),
                brep.faces.len(),
                naked_edge_count(&brep),
                boolean_lit(brep.validate().is_ok()),
                num(surface_ms),
                numbers(&surface_samples)
            )
        }
        Err(error) => format!(
            concat!(
                "\"surfaceOnly\":{{\"ok\":false,\"error\":{{\"code\":{},\"message\":{}}},",
                "\"ms\":{},\"msSamples\":{}}}"
            ),
            string(error.code),
            string(&error.message),
            num(surface_ms),
            numbers(&surface_samples)
        ),
    };
    let (sphere_error_code, sphere_error_message) = match sphere_error {
        Some(ref error) => (string(error.code), string(&error.message)),
        None => (
            "\"construct.unsupported\"".to_string(),
            string("revolve_solid 意外成功"),
        ),
    };
    rows.push(format!(
        concat!(
            "{{\"id\":\"sphere\",\"label\":\"球 r=2\",",
            "\"note\":\"geom 侧无解析球实体构造；另用 revolve_surface 半圆弧给出球面面积\",",
            "\"occt\":{{\"type\":\"sphere\",\"size\":[2],\"position\":[0,0,0]}},",
            "\"ok\":false,\"error\":{{\"code\":{},\"message\":{}}},",
            "\"analyticVolume\":{},\"analyticArea\":{},",
            "\"ms\":{},\"msSamples\":{},{}}}"
        ),
        sphere_error_code,
        sphere_error_message,
        num(sphere_analytic_volume),
        num(sphere_analytic_area),
        num(sphere_ms),
        numbers(&sphere_samples),
        surface_only
    ));

    format!("[{}]", rows.join(","))
}

/* ───────────────────────── 圆角 / 倒角 / 抽壳 ───────────────────────── */

fn find_edge(brep: &Brep, a: Point3, b: Point3) -> Option<usize> {
    for (index, edge) in brep.edges.iter().enumerate() {
        let (Some(start), Some(end)) = (edge.vertex_start, edge.vertex_end) else {
            continue;
        };
        let Some(start) = brep.vertices.get(start) else {
            continue;
        };
        let Some(end) = brep.vertices.get(end) else {
            continue;
        };
        if (start.point.approx_eq(a, 1e-9) && end.point.approx_eq(b, 1e-9))
            || (start.point.approx_eq(b, 1e-9) && end.point.approx_eq(a, 1e-9))
        {
            return Some(index);
        }
    }
    None
}

/// 单个 Brep 结果的质量属性 + 计时（算子本身 / 算子 + 测质量）。
fn brep_row(
    parameter: f64,
    analytic_volume: f64,
    analytic_area: f64,
    run: &dyn Fn() -> geom_adv::AdvResult<Brep>,
    extra: &str,
) -> String {
    let (op_ms, op_samples) = time_median(|| {
        let _ = run();
    });
    let (with_mass_ms, with_mass_samples) = time_median(|| {
        if let Ok(brep) = run() {
            let _ = mass_of(&brep);
        }
    });
    match run() {
        Ok(brep) => {
            let (volume, area, mass_api) = mass_of(&brep);
            let naked = naked_edge_count(&brep);
            let valid = brep.validate().is_ok() && naked == 0;
            format!(
                concat!(
                    "{{\"ok\":true,\"parameter\":{},\"volume\":{},\"area\":{},",
                    "\"faceCount\":{},\"edgeCount\":{},\"vertexCount\":{},\"surfaceCount\":{},",
                    "\"shellCount\":{},\"nakedEdges\":{},\"valid\":{},\"empty\":false,",
                    "\"massApi\":{},",
                    "\"analyticVolume\":{},\"analyticArea\":{},",
                    "\"volumeRelErrVsAnalytic\":{},\"areaRelErrVsAnalytic\":{},",
                    "\"ms\":{},\"msSamples\":{},\"msWithMass\":{},\"msWithMassSamples\":{}{}}}"
                ),
                num(parameter),
                opt_num(volume),
                opt_num(area),
                brep.faces.len(),
                brep.edges.len(),
                brep.vertices.len(),
                brep.surfaces.len(),
                brep.shells.len(),
                naked,
                boolean_lit(valid),
                string(mass_api),
                num(analytic_volume),
                num(analytic_area),
                opt_num(volume.and_then(|v| relative_error(v, analytic_volume))),
                opt_num(area.and_then(|a| relative_error(a, analytic_area))),
                num(op_ms),
                numbers(&op_samples),
                num(with_mass_ms),
                numbers(&with_mass_samples),
                extra
            )
        }
        Err(error) => format!(
            concat!(
                "{{\"ok\":false,\"parameter\":{},\"error\":{{\"code\":{},\"message\":{}}},",
                "\"analyticVolume\":{},\"analyticArea\":{},",
                "\"ms\":{},\"msSamples\":{},\"msWithMass\":{},\"msWithMassSamples\":{}{}}}"
            ),
            num(parameter),
            string(error.code),
            string(&error.message),
            num(analytic_volume),
            num(analytic_area),
            num(op_ms),
            numbers(&op_samples),
            num(with_mass_ms),
            numbers(&with_mass_samples),
            extra
        ),
    }
}

fn blend_section() -> String {
    let brep = PlanarSolid::box_from_corners(point(0.0, 0.0, 0.0), point(1.0, 1.0, 1.0))
        .expect("单位盒")
        .to_brep()
        .expect("单位盒 Brep");
    let edge_index = find_edge(&brep, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0)).unwrap_or(0);
    let radius = 0.2_f64;

    // 单边圆角解析：缺角体积 (r² − πr²/4)·h；面积 6 − 2rh + (πr/2)h − 2(r² − πr²/4)。
    let corner_volume = (radius * radius - PI * radius * radius / 4.0) * 1.0;
    let corner_area = radius * radius - PI * radius * radius / 4.0;
    let fillet_volume = 1.0 - corner_volume;
    let fillet_area = 6.0 - 2.0 * radius + PI * radius / 2.0 - 2.0 * corner_area;
    let cylinder_faces = fillet_edges(&brep, &[edge_index], radius)
        .map(|result| {
            result
                .surfaces
                .iter()
                .filter(|surface| surface.kind() == "cylinder")
                .count()
        })
        .unwrap_or(0);
    let fillet = brep_row(
        radius,
        fillet_volume,
        fillet_area,
        &|| fillet_edges(&brep, &[edge_index], radius),
        &format!(",\"cylinderFaceCount\":{cylinder_faces}"),
    );

    // 单边倒角解析：V − d²h/2、A = 6 − 2d + √2d − d²。
    let distance = 0.2_f64;
    let chamfer_volume = 1.0 - distance * distance / 2.0;
    let chamfer_area = 6.0 - 2.0 * distance + (2.0_f64).sqrt() * distance - distance * distance;
    let chamfer = brep_row(
        distance,
        chamfer_volume,
        chamfer_area,
        &|| chamfer_edges(&brep, &[edge_index], distance),
        "",
    );

    // 封闭抽壳解析：V − (1−2t)³、A = 6 + 6(1−2t)²。
    let thickness = 0.1_f64;
    let inner = 1.0 - 2.0 * thickness;
    let shell_volume = 1.0 - inner * inner * inner;
    let shell_area = 6.0 + 6.0 * inner * inner;
    let shell = brep_row(
        thickness,
        shell_volume,
        shell_area,
        &|| shell_solid(&brep, thickness, &[]),
        "",
    );

    format!(
        concat!(
            "{{\"input\":\"单位盒 [0,1]³（PlanarSolid::box_from_corners → to_brep）\",",
            "\"edgeIndex\":{},\"edgeEndpoints\":[[1,1,0],[1,1,1]],",
            "\"fillet\":{},\"chamfer\":{},\"shell\":{}}}"
        ),
        edge_index, fillet, chamfer, shell
    )
}

/* ───────────────────────── main ───────────────────────── */

fn main() {
    let generated_at = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|duration| duration.as_millis())
        .unwrap_or(0);
    let meta = format!(
        concat!(
            "{{\"tool\":\"geom-rs m4.5 bench\",\"crate\":\"geom-adv\",",
            "\"version\":{},\"reps\":{},\"warmup\":{},\"massTolerance\":{},",
            "\"generatedAtEpochMs\":{},\"timer\":\"std::time::Instant\",",
            "\"profile\":\"release\"}}"
        ),
        string(env!("CARGO_PKG_VERSION")),
        REPS,
        WARMUP,
        num(MASS_TOLERANCE),
        generated_at
    );

    println!(
        "{{\"meta\":{},\"boolean\":{},\"construct\":{},\"blend\":{}}}",
        meta,
        boolean_section(),
        construct_section(),
        blend_section()
    );
}
