//! P1 两实体交线（bio 契约 `section`）集成测试。
//!
//! 覆盖：两个偏心单位盒、球 × 平面、平行轴圆柱 × 圆柱、不相交、相切，
//! 以及数值对（环面 × 平面）的 `allow_numeric` 口径。
//!
//! 断言口径：交线点列是**采样**表示，解析对的点落在两张实体表面上；数值对
//! 的误差随 `tolerance` 变化，单独放宽并在消息里打印实测值。

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use geom_adv::{
    intersection_curved, section_curves, CurvedBooleanOptions, PlanarSolid, SectionCurvesOptions,
};
use geom_core::brep::{
    Brep, BrepFlags, Edge, Face, FaceAttributes, Loop, LoopKind, NaturalDomain, Shell, Trim, Vertex,
};
use geom_core::curve::{ArcCurve, Curve};
use geom_core::math::{Point3, Vec3};
use geom_core::surface::{SphereSurface, Surface};

/* ───────────────────────── 辅助 ───────────────────────── */

fn box_brep(min: Point3, max: Point3) -> Brep {
    PlanarSolid::box_from_corners(min, max)
        .expect("盒子平面体")
        .to_brep()
        .expect("盒子 Brep")
}

/// 4 片「橙瓣」球（每片 `u` 跨 π/2、`v` 跨 [-π/2, π/2]）：与
/// `geom_adv` 单元测试的 `sphere_slices_brep(ORIGIN, r, 0.0)` 同构。
///
/// 这里在集成测试里手工装配（`test_support` 是 `pub(crate)`，集成测试不可见），
/// 每条经线是一条 `u` 有界的边、被相邻两片各用一次，正好水密。
fn sphere_slices_brep(center: Point3, radius: f64) -> Brep {
    let tolerance = 1e-9;
    let surface = Surface::Sphere(SphereSurface { center, radius });
    let meridian_angle = |slice: usize| slice as f64 * FRAC_PI_2;
    let curve = |angle: f64| {
        Curve::Arc(ArcCurve {
            reversed: false,
            center,
            radius,
            // y_axis = normal × x_axis = +Z ⇒ 参数角 -π/2 在南极、+π/2 在北极。
            normal: Vec3::new(angle.sin(), -angle.cos(), 0.0),
            x_axis: Vec3::new(angle.cos(), angle.sin(), 0.0),
            start_angle: -FRAC_PI_2,
            end_angle: FRAC_PI_2,
        })
    };
    let curves: Vec<Curve> = (0..4).map(|slice| curve(meridian_angle(slice))).collect();
    // 经线 k 的曲线方向：南极 → 北极。
    let edges: Vec<Edge> = (0..4)
        .map(|slice| Edge {
            curve: slice,
            vertex_start: Some(1),
            vertex_end: Some(0),
            tolerance,
            domain: None,
        })
        .collect();
    let mut trims: Vec<Trim> = Vec::new();
    let mut loops: Vec<Loop> = Vec::new();
    let mut faces: Vec<Face> = Vec::new();
    let mut attributes: Vec<FaceAttributes> = Vec::new();
    for slice in 0..4 {
        // 右边界：经线 slice+1，南极 → 北极（正向用）。
        let right = trims.len();
        trims.push(Trim {
            curve_2d: None,
            curve_3d: Some((slice + 1) % 4),
            edge: Some((slice + 1) % 4),
            reversed: false,
            tolerance,
            start: None,
            end: None,
        });
        // 左边界：经线 slice，北极 → 南极（反向用）。
        let left = trims.len();
        trims.push(Trim {
            curve_2d: None,
            curve_3d: Some(slice),
            edge: Some(slice),
            reversed: true,
            tolerance,
            start: None,
            end: None,
        });
        loops.push(Loop {
            kind: LoopKind::Outer,
            trims: vec![right, left],
        });
        faces.push(Face {
            surface: 0,
            loops: vec![loops.len() - 1],
            reversed: false,
        });
        let u_left = meridian_angle(slice);
        attributes.push(FaceAttributes {
            natural_domain: Some(NaturalDomain::new(
                [u_left, u_left + FRAC_PI_2],
                [-FRAC_PI_2, FRAC_PI_2],
            )),
            trim_history: None,
        });
    }
    Brep {
        surfaces: vec![surface],
        curves,
        trims,
        loops,
        faces,
        edges,
        vertices: vec![
            Vertex {
                point: center + Vec3::new(0.0, 0.0, radius),
                tolerance,
            },
            Vertex {
                point: center + Vec3::new(0.0, 0.0, -radius),
                tolerance,
            },
        ],
        shells: vec![Shell {
            faces: (0..4).collect(),
            closed: true,
        }],
        face_attributes: attributes,
        curve_attributes: Vec::new(),
        tolerance,
        flags: BrepFlags {
            solid: true,
            closed: true,
            topology_complete: true,
            periodic_u: Some(true),
            periodic_v: None,
        },
    }
}

fn cylinder_brep(origin: Point3, radius: f64, height: f64) -> Brep {
    geom_ops::cylinder_solid(origin, Vec3::Z, Vec3::X, radius, height).expect("圆柱实体")
}

/// 折线长度；`closed` 时计入末点 → 首点的闭合弦。
fn polyline_length(points: &[Point3], closed: bool) -> f64 {
    let mut length = 0.0;
    for pair in points.windows(2) {
        length += pair[0].distance_to(pair[1]);
    }
    if closed && points.len() >= 2 {
        length += points[points.len() - 1].distance_to(points[0]);
    }
    length
}

/// 点到**盒表面**（6 张面片，不是实心体）的最小距离。
fn distance_to_box_surface(point: Point3, min: Point3, max: Point3) -> f64 {
    let coordinates = point.to_array();
    let lows = min.to_array();
    let highs = max.to_array();
    let mut best = f64::INFINITY;
    for axis in 0..3 {
        for value in [lows[axis], highs[axis]] {
            let mut distance_squared = (coordinates[axis] - value).powi(2);
            for other in 0..3 {
                if other == axis {
                    continue;
                }
                let clamped = coordinates[other].clamp(lows[other], highs[other]);
                distance_squared += (coordinates[other] - clamped).powi(2);
            }
            best = best.min(distance_squared.sqrt());
        }
    }
    best
}

/// 一条 Brep 边的采样长度 + 采样点是否全部落在平面 `axis = value` 上。
fn edge_length_and_on_plane(
    brep: &Brep,
    edge_index: usize,
    axis: usize,
    value: f64,
) -> (f64, bool) {
    let edge = &brep.edges[edge_index];
    let curve = &brep.curves[edge.curve];
    let domain = geom_ops::curve_domain(curve).expect("边曲线参数域");
    let samples = 64usize;
    let mut points = Vec::with_capacity(samples + 1);
    let mut on_plane = true;
    for index in 0..=samples {
        let parameter = domain[0] + (domain[1] - domain[0]) * index as f64 / samples as f64;
        let point = geom_ops::curve_evaluate(curve, parameter).expect("边曲线求值");
        if (point.to_array()[axis] - value).abs() > 1e-6 {
            on_plane = false;
        }
        points.push(point);
    }
    (polyline_length(&points, false), on_plane)
}

/* ───────────────────────── 1. 两个偏心单位盒 ───────────────────────── */

#[test]
fn offset_unit_boxes_section_is_one_closed_hexagon() {
    let first_min = Point3::new(-0.5, -0.5, -0.5);
    let first_max = Point3::new(0.5, 0.5, 0.5);
    let second_min = Point3::new(0.0, 0.0, 0.0);
    let second_max = Point3::new(1.0, 1.0, 1.0);
    let first = box_brep(first_min, first_max);
    let second = box_brep(second_min, second_max);

    let report =
        section_curves(&first, &second, &SectionCurvesOptions::default()).expect("偏心盒交线");
    assert_eq!(report.curves.len(), 1, "交线应是一整条闭环：{report:?}");
    let curve = &report.curves[0];
    assert!(curve.closed, "盒-盒交线是闭合六边形：{curve:?}");
    assert!(
        (4..=8).contains(&curve.points.len()),
        "闭环应有 4~8 个顶点（实测 {}）：{:?}",
        curve.points.len(),
        curve.points
    );
    let mut max_first_distance: f64 = 0.0;
    let mut max_second_distance: f64 = 0.0;
    for point in &curve.points {
        let first_distance = distance_to_box_surface(*point, first_min, first_max);
        let second_distance = distance_to_box_surface(*point, second_min, second_max);
        max_first_distance = max_first_distance.max(first_distance);
        max_second_distance = max_second_distance.max(second_distance);
        assert!(
            first_distance <= 1e-9 && second_distance <= 1e-9,
            "点 {point:?} 到两盒表面的距离 {first_distance:.3e}/{second_distance:.3e} 超过 1e-9"
        );
    }
    let provenance = curve.provenance.expect("交线应带 provenance");
    assert!(provenance.0 < first.faces.len() && provenance.1 < second.faces.len());
    // 六边形 6 条边 × 0.5 = 3.0。
    let length = polyline_length(&curve.points, curve.closed);
    assert!(
        (length - 3.0).abs() <= 1e-9,
        "闭环长度应为 3.0，实测 {length}"
    );

    // 对拍：两盒交集是小立方体 [0, 0.5]^3。
    let boolean = intersection_curved(&first, &second, &CurvedBooleanOptions::default())
        .expect("盒-盒布尔交集");
    assert!(
        (boolean.report.volume - 0.125).abs() <= 1e-9,
        "布尔交集体积应为 0.125，实测 {}",
        boolean.report.volume
    );
    eprintln!(
        "盒×盒：section 曲线 {} 条、{} 点、closed={}、长度 {:.6}、到两盒表面最大距离 {:.3e}/{:.3e}；布尔交集 volume={:.9} faces={} edges={}",
        report.curves.len(),
        curve.points.len(),
        curve.closed,
        length,
        max_first_distance,
        max_second_distance,
        boolean.report.volume,
        boolean.report.face_count,
        boolean.report.edge_count
    );
}

/* ───────────────────────── 2. 球 × 平面 ───────────────────────── */

#[test]
fn sphere_plane_section_is_unit_circle() {
    let sphere = sphere_slices_brep(Point3::ORIGIN, 1.0);
    // 平面 z=0 是顶面的实心平板：z ∈ [-2, 0]，其余方向远大于球。
    let plane = box_brep(Point3::new(-2.0, -2.0, -2.0), Point3::new(2.0, 2.0, 0.0));

    let report =
        section_curves(&sphere, &plane, &SectionCurvesOptions::default()).expect("球 × 平面交线");
    assert_eq!(report.curves.len(), 1, "球 × 平面应得 1 条闭环：{report:?}");
    let curve = &report.curves[0];
    assert!(curve.closed, "赤道交线必须是闭环：{curve:?}");
    let mut max_radius_error: f64 = 0.0;
    let mut max_plane_deviation: f64 = 0.0;
    for point in &curve.points {
        let radius_error = ((point.x * point.x + point.y * point.y).sqrt() - 1.0).abs();
        max_radius_error = max_radius_error.max(radius_error);
        max_plane_deviation = max_plane_deviation.max(point.z.abs());
    }
    assert!(
        max_radius_error <= 1e-6,
        "闭环半径误差 {max_radius_error:.3e} 超过 1e-6"
    );
    assert!(
        max_plane_deviation <= 1e-6,
        "点偏离 z=0 平面 {max_plane_deviation:.3e} 超过 1e-6"
    );
    let length = polyline_length(&curve.points, curve.closed);
    assert!(
        (length - TAU).abs() <= 1e-5,
        "整圆折线长度应接近 2π，实测 {length:.9}"
    );

    // 对拍：布尔交集是下半球（体积 2π/3、面积 3π）；结果里落在 z=0 的边
    // 总长应等于整圆周长 2π。
    let boolean = intersection_curved(&sphere, &plane, &CurvedBooleanOptions::default())
        .expect("球 × 平面布尔交集");
    let expected_volume = 2.0 * PI / 3.0;
    let expected_area = 3.0 * PI;
    assert!(
        (boolean.report.volume - expected_volume).abs() / expected_volume <= 1e-3,
        "布尔交集体积 {} 应约等于 2π/3 = {expected_volume}",
        boolean.report.volume
    );
    assert!(
        (boolean.report.area - expected_area).abs() / expected_area <= 1e-3,
        "布尔交集面积 {} 应约等于 3π = {expected_area}",
        boolean.report.area
    );
    let mut equator_edges = 0usize;
    let mut equator_length = 0.0;
    for edge in 0..boolean.brep.edges.len() {
        let (edge_length, on_equator) = edge_length_and_on_plane(&boolean.brep, edge, 2, 0.0);
        if on_equator {
            equator_edges += 1;
            equator_length += edge_length;
        }
    }
    assert!(equator_edges >= 1, "布尔结果应有落在 z=0 的赤道边");
    assert!(
        (equator_length - TAU).abs() <= 1e-3,
        "布尔赤道边总长 {equator_length:.9} 应约等于 2π"
    );
    eprintln!(
        "球×平面：section 1 条、{} 点、closed={}、长度 {:.9}、最大半径误差 {:.3e}、最大 |z| {:.3e}；布尔 volume={:.9} area={:.9} 赤道边 {} 条、总长 {:.9}",
        curve.points.len(),
        curve.closed,
        length,
        max_radius_error,
        max_plane_deviation,
        boolean.report.volume,
        boolean.report.area,
        equator_edges,
        equator_length
    );
}

/* ───────────────────────── 3. 平行轴圆柱 × 圆柱 ───────────────────────── */

#[test]
fn parallel_cylinders_section_has_two_open_lines() {
    let first = cylinder_brep(Point3::ORIGIN, 1.0, 1.0);
    let second = cylinder_brep(Point3::new(1.5, 0.0, 0.0), 1.0, 1.0);

    let report =
        section_curves(&first, &second, &SectionCurvesOptions::default()).expect("圆柱 × 圆柱交线");
    assert_eq!(
        report.curves.len(),
        2,
        "平行轴圆柱应得 2 条开曲线（端盖上的圆弧贴面边界，按语义不报）：{report:?}"
    );
    // 解析交线：两圆 x²+y²=1 与 (x-1.5)²+y²=1 的交点 x=0.75，
    // y = ±√(1-0.75²) = ±0.661438；交线沿 z 从 0 到 1。
    let expected_y = (1.0_f64 - 0.75_f64.powi(2)).sqrt();
    let mut ys: Vec<f64> = Vec::new();
    let mut max_lateral_deviation: f64 = 0.0;
    for curve in &report.curves {
        assert!(!curve.closed, "平行轴圆柱交线是两条母线（开曲线）");
        let length = polyline_length(&curve.points, false);
        assert!(
            (length - 1.0).abs() <= 1e-6,
            "母线长度应为圆柱高 1，实测 {length}"
        );
        let x = curve.points[0].x;
        let y = curve.points[0].y;
        assert!((x - 0.75).abs() <= 1e-6, "交线 x 应为 0.75，实测 {x}");
        assert!(
            (y.abs() - expected_y).abs() <= 1e-6,
            "交线 |y| 应为 {expected_y}，实测 {y}"
        );
        for point in &curve.points {
            assert!((point.x - x).abs() <= 1e-6 && (point.y - y).abs() <= 1e-6);
            assert!((-1e-6..=1.0 + 1e-6).contains(&point.z));
            // 到两张圆柱侧面的距离（母线上的点到两张圆柱面都应≈0）。
            let first_lateral = ((point.x * point.x + point.y * point.y).sqrt() - 1.0).abs();
            let second_lateral = (((point.x - 1.5).powi(2) + point.y * point.y).sqrt() - 1.0).abs();
            max_lateral_deviation = max_lateral_deviation.max(first_lateral.max(second_lateral));
        }
        ys.push(y);
    }
    ys.sort_by(|left, right| left.total_cmp(right));
    assert!((ys[0] + expected_y).abs() <= 1e-6 && (ys[1] - expected_y).abs() <= 1e-6);

    // 该几何下两端盖分别共面：布尔（需要唯一分类）显式拒绝 `coincident`，
    // 所以对拍用上面的解析交点位置代替布尔边数/长度（报告里注明）。
    let boolean = intersection_curved(&first, &second, &CurvedBooleanOptions::default());
    assert_eq!(
        boolean.expect_err("共面端盖应被布尔拒绝").code,
        "boolean.curved-coincident"
    );
    eprintln!(
        "圆柱×圆柱：section {} 条开曲线、长度各 {:.9}、x=0.750000、y=±{:.6}、到两圆柱面最大偏差 {:.3e}；布尔因共面端盖返回 boolean.curved-coincident",
        report.curves.len(),
        polyline_length(&report.curves[0].points, false),
        expected_y,
        max_lateral_deviation
    );
}

/* ───────────────────────── 4. 不相交 ───────────────────────── */

#[test]
fn disjoint_solids_section_is_empty() {
    let first = box_brep(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0));
    let second = sphere_slices_brep(Point3::new(5.0, 0.0, 0.0), 1.0);
    let report = section_curves(&first, &second, &SectionCurvesOptions::default())
        .expect("不相交实体应返回空报告");
    assert!(report.curves.is_empty(), "不相交实体没有交线：{report:?}");
    assert!(
        report.warnings.is_empty(),
        "不相交不应产生 warning：{report:?}"
    );
    eprintln!("不相交：curves=0 warnings=0");
}

/* ───────────────────────── 5. 相切 ───────────────────────── */

#[test]
fn tangent_sphere_plane_reports_warning() {
    let sphere = sphere_slices_brep(Point3::ORIGIN, 1.0);
    // 平面 z=1 恰好切在球北极。
    let plane = box_brep(Point3::new(-2.0, -2.0, 1.0), Point3::new(2.0, 2.0, 3.0));
    let report = section_curves(&sphere, &plane, &SectionCurvesOptions::default())
        .expect("相切不应报错，只给 warning");
    assert!(
        report.curves.is_empty(),
        "相切退化为一点，无可报交线：{report:?}"
    );
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.starts_with("tangent")),
        "相切必须给出 tangent warning：{report:?}"
    );
    eprintln!("球×平面相切：curves=0 warnings={:?}", report.warnings);
}

/* ───────────────────────── 6. 数值对与 allow_numeric ───────────────────────── */

#[test]
fn torus_plane_numeric_section_respects_allow_numeric() {
    // 环面 R=2、r=0.5；平面 z=0（环的对称面）交线是半径 R±r 的两条圆。
    let torus =
        geom_ops::torus_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 2.0, 0.5).expect("圆环实体");
    let plane = box_brep(Point3::new(-4.0, -4.0, -1.0), Point3::new(4.0, 4.0, 0.0));

    let strict = SectionCurvesOptions {
        allow_numeric: false,
        ..SectionCurvesOptions::default()
    };
    let error =
        section_curves(&torus, &plane, &strict).expect_err("数值对在 allow_numeric=false 应报错");
    assert_eq!(error.code, "section.curves-numeric", "错误：{error}");

    let report = section_curves(&torus, &plane, &SectionCurvesOptions::default())
        .expect("环面 × 平面数值交线");
    assert!(!report.curves.is_empty(), "数值路径应给出交线：{report:?}");
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.starts_with("approximate")),
        "数值路径必须给 approximate warning：{report:?}"
    );
    // 平面 z=0 与环面交于两条圆：R+r=2.5（外赤道）与 R-r=1.5（内赤道）。
    // 单张环面按 u 拆成 2 条环带后，v=0 接缝恰好是**内赤道**圆（见
    // `normalize_single_torus_solid` 的母线取轴），所以内圆整条贴在环带边界上，
    // 按「只报面域内部曲线」的语义被排除；外圆在环带参数域内部，正常输出。
    assert_eq!(
        report.curves.len(),
        1,
        "应只报外赤道整圆（内赤道贴在归一化接缝上）：{report:?}"
    );
    assert_eq!(
        report.curves[0]
            .provenance
            .expect("数值交线应带 provenance")
            .0,
        0,
        "环面被拆成多条环带后 provenance 应映射回输入面 0"
    );
    for curve in &report.curves {
        assert!(curve.approximate, "数值交线必须标 approximate");
        for point in &curve.points {
            assert!(point.z.abs() <= 1e-5, "点偏离 z=0：{point:?}");
            let radius = (point.x * point.x + point.y * point.y).sqrt();
            assert!(
                (radius - 2.5).abs() <= 1e-4,
                "数值交线半径应约 2.5（R+r），实测 {radius}"
            );
        }
    }
    eprintln!(
        "环面×平面（数值）：curves={} warnings={:?} 半径≈2.5（内赤道贴接缝被排除）",
        report.curves.len(),
        report.warnings
    );
}

/* ───────────────────────── 7. 极点退化球面（归一化路径） ───────────────────────── */

/// 两个半球面（`analytic_sphere_brep` 同构）：面环是赤道整圆，边界在极点处
/// 退化为一点——布尔/截面都要先经 `normalize_pole_solid` 切成经线切片。
fn sphere_hemispheres_brep(center: Point3, radius: f64) -> Brep {
    let tolerance = 1e-9;
    let surface = Surface::Sphere(SphereSurface { center, radius });
    let equator = Curve::Arc(ArcCurve {
        reversed: false,
        center,
        radius,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    });
    let trims = vec![
        Trim {
            curve_2d: None,
            curve_3d: Some(0),
            edge: Some(0),
            reversed: false,
            tolerance,
            start: None,
            end: None,
        },
        Trim {
            curve_2d: None,
            curve_3d: Some(0),
            edge: Some(0),
            reversed: true,
            tolerance,
            start: None,
            end: None,
        },
    ];
    Brep {
        surfaces: vec![surface],
        curves: vec![equator],
        trims,
        loops: vec![
            Loop {
                kind: LoopKind::Outer,
                trims: vec![0],
            },
            Loop {
                kind: LoopKind::Outer,
                trims: vec![1],
            },
        ],
        faces: vec![
            Face {
                surface: 0,
                loops: vec![0],
                reversed: false,
            },
            Face {
                surface: 0,
                loops: vec![1],
                reversed: false,
            },
        ],
        edges: vec![Edge {
            curve: 0,
            vertex_start: Some(0),
            vertex_end: Some(0),
            tolerance,
            domain: None,
        }],
        vertices: vec![Vertex {
            point: center + Vec3::new(radius, 0.0, 0.0),
            tolerance,
        }],
        shells: vec![Shell {
            faces: vec![0, 1],
            closed: true,
        }],
        face_attributes: vec![
            FaceAttributes {
                natural_domain: Some(NaturalDomain::new([0.0, TAU], [0.0, FRAC_PI_2])),
                trim_history: None,
            },
            FaceAttributes {
                natural_domain: Some(NaturalDomain::new([0.0, TAU], [-FRAC_PI_2, 0.0])),
                trim_history: None,
            },
        ],
        curve_attributes: Vec::new(),
        tolerance,
        flags: BrepFlags {
            solid: true,
            closed: true,
            topology_complete: true,
            periodic_u: Some(true),
            periodic_v: None,
        },
    }
}

#[test]
fn pole_degenerate_sphere_is_normalized_and_maps_provenance() {
    let sphere = sphere_hemispheres_brep(Point3::ORIGIN, 1.0);
    // 平面 z=0.5：交线是半径 √(1−0.25)=√0.75 的圆，落在北半球切片内部
    // （v=π/6），不贴极点归一化接缝。
    let plane = box_brep(Point3::new(-2.0, -2.0, 0.5), Point3::new(2.0, 2.0, 2.0));
    let report = section_curves(&sphere, &plane, &SectionCurvesOptions::default())
        .expect("极点退化球面应被自动正规化后求交");
    assert_eq!(report.curves.len(), 1, "应得 1 条闭环：{report:?}");
    let curve = &report.curves[0];
    assert!(curve.closed);
    let expected_radius = (1.0_f64 - 0.25).sqrt();
    for point in &curve.points {
        assert!(
            (point.z - 0.5).abs() <= 1e-6,
            "点应在 z=0.5 平面：{point:?}"
        );
        let radius = (point.x * point.x + point.y * point.y).sqrt();
        assert!(
            (radius - expected_radius).abs() <= 1e-6,
            "半径应为 {expected_radius}，实测 {radius}"
        );
    }
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.starts_with("pole-normalized")),
        "极点正规化应留 warning：{report:?}"
    );
    let provenance = curve.provenance.expect("应带 provenance");
    assert_eq!(provenance.0, 0, "北半球切片应映射回输入面 0（北半球面）");
    // 第二个下标应是平面盒里 z=0.5 的那张面（面序由构造器决定，不硬编码）。
    let plane_face = plane
        .faces
        .iter()
        .position(|face| match plane.surfaces.get(face.surface) {
            Some(Surface::Plane(plane_surface)) => (plane_surface.origin.z - 0.5).abs() <= 1e-12,
            _ => false,
        })
        .expect("平面盒应有 z=0.5 的面");
    assert_eq!(provenance.1, plane_face, "第二个下标应指向 z=0.5 的平面面");
    eprintln!(
        "极点球×平面：curves={} warnings={:?} provenance={:?}",
        report.curves.len(),
        report.warnings,
        curve.provenance
    );
}
