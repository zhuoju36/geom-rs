//! 覆盖率补测 D：曲线-曲面求交剩余分支。
//!
//! 与 `curve_surface.rs` / `curve_surface_branches.rs` 不重复，重点补：
//! - 候选上限在平面路径四种分支（双端贴面 / 横穿 / 单端贴面×2）上的截断；
//! - 相切补偿的距离极小化（含黄金分割）与“距离仍超容差”的显式拒绝；
//! - 曲面退化（塌缩边 → 法向 ZERO）、曲线退化（尖点 → 切向 ZERO）、两者同时退化
//!   导致 Newton / LM 矩阵全零；
//! - 周期 seam 跨接去重、圆柱轴上的点投影（u=0 分支）；
//! - 参数域无界 / 非有限候选范围的显式错误；
//! - NURBS 网格的窄域加倍与多 span 减半循环；
//! - 折线零长段（`project_on_segment` 零长度分支）；
//! - `IntersectError` 的 Display。

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use geom_core::curve::{ArcCurve, LineCurve, NurbsCurve, PolylineCurve};
use geom_core::surface::{
    ExtrusionSurface, NurbsSurface, PlaneSurface, RevolutionSurface, SphereSurface, Surface,
};
use geom_core::{Curve, Point3, Vec3};

use geom_nurbs::{
    intersect_curve_surface, intersect_curve_surface_report, IntersectError, IntersectOptions,
};

/* ───────────────────────── 构造器 ───────────────────────── */

fn line(start: Point3, end: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start,
        end,
    })
}

fn polyline(points: Vec<Point3>) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points,
        closed: false,
    })
}

fn arc(center: Point3, radius: f64, a: f64, b: f64) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center,
        radius,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: a,
        end_angle: b,
    })
}

fn plane_z(height: f64) -> Surface {
    Surface::Plane(PlaneSurface {
        origin: Point3::new(0.0, 0.0, height),
        normal: Vec3::Z,
        x_axis: Vec3::X,
    })
}

fn cylinder_z(radius: f64) -> Surface {
    Surface::Cylinder(geom_core::surface::CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius,
    })
}

fn sphere(radius: f64) -> Surface {
    Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius,
    })
}

fn options() -> IntersectOptions {
    IntersectOptions {
        tolerance: 1e-9,
        ..IntersectOptions::default()
    }
}

/// 有理整圆（周期 NURBS，参数域 `[0, 4]`）。
fn periodic_circle(radius: f64) -> NurbsCurve {
    let w = FRAC_PI_4.cos();
    let points = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
        control_points: points
            .iter()
            .map(|(x, y)| Point3::new(x * radius, y * radius, 0.0))
            .collect(),
        weights: vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
        rational: true,
        closed: true,
        periodic: true,
    }
}

/// 塌缩边面片 `S(u, v) = (u·v, v, 0)`：v=0 整条边退化为原点（法向 ZERO）。
fn collapsed_edge_patch() -> Surface {
    Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    })
}

/// 二次 Bézier 尖点 `C(t) = (0, 0, t²)`：t=0 处切向 ZERO。
fn cusp_curve() -> Curve {
    Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        control_points: vec![Point3::ORIGIN, Point3::ORIGIN, Point3::new(0.0, 0.0, 1.0)],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    })
}

/* ───────────────────────── 错误 Display ───────────────────────── */

#[test]
fn intersect_error_display_names_the_origin() {
    let curve_error =
        IntersectError::Curve(geom_nurbs::NurbsError::new("curve.degree", "次数非法"));
    let surface_error =
        IntersectError::Surface(geom_nurbs::NurbsError::new("surface.axis", "轴非法"));
    let options_error = IntersectError::InvalidOptions("tolerance 非法".to_string());

    assert_eq!(curve_error.to_string(), "curve: curve.degree: 次数非法");
    assert_eq!(surface_error.to_string(), "surface: surface.axis: 轴非法");
    assert_eq!(options_error.to_string(), "options: tolerance 非法");

    let dynamic: &dyn std::error::Error = &curve_error;
    assert!(dynamic.source().is_none());
    assert!(format!("{surface_error:?}").contains("surface.axis"));
}

/* ───────────────────────── 平面候选上限 ───────────────────────── */

#[test]
fn plane_candidate_cap_breaks_all_four_branches() {
    // max_candidates=1：每个分支在压入第一个候选后就必须截断并给出 warning。
    let cases: Vec<(&str, Curve)> = vec![
        // 两端都贴平面（第一段完全落在 z=0 上）。
        (
            "both-ends-near",
            polyline(vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 1.0),
            ]),
        ),
        // 第一段横穿平面。
        (
            "crossing",
            line(Point3::new(0.0, 0.0, -1.0), Point3::new(0.0, 0.0, 1.0)),
        ),
        // 起点贴面、终点远离。
        (
            "start-near",
            polyline(vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, 0.0, -1.0),
            ]),
        ),
        // 终点贴面、起点远离。
        (
            "end-near",
            polyline(vec![
                Point3::new(0.0, 0.0, -1.0),
                Point3::new(0.0, 0.0, 0.0),
            ]),
        ),
    ];
    let capped_options = IntersectOptions {
        max_candidates: 1,
        ..options()
    };
    for (name, curve) in cases {
        let report =
            intersect_curve_surface_report(&curve, &plane_z(0.0), &capped_options).unwrap();
        assert_eq!(report.candidates, 1, "{name} 候选数应被截断");
        assert!(
            report
                .warnings
                .iter()
                .any(|warning| warning.contains("候选数超过上限")),
            "{name} warnings = {:?}",
            report.warnings
        );
        assert!(
            report.hits.len() <= 1,
            "{name} 截断后不应伪造交点：{:?}",
            report.hits
        );
    }
}

/* ───────────────────────── 相切补偿 ───────────────────────── */

#[test]
fn near_miss_line_runs_distance_minimization_but_rejects() {
    // 平行且相距 1e-6 的直线：Newton 残差超容差（Rejected），但残差 ≤ contact gate
    // → 必须走“点到曲面距离”的粗采样 + 黄金分割；最小距离仍 > tolerance → 拒绝。
    let curve = line(Point3::new(-1.0, 0.0, 1e-6), Point3::new(1.0, 0.0, 1e-6));
    let report = intersect_curve_surface_report(&curve, &plane_z(0.0), &options()).unwrap();
    assert!(report.hits.is_empty(), "hits = {:?}", report.hits);
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.contains("未收敛") && warning.contains("不伪造")),
        "warnings = {:?}",
        report.warnings
    );
    // 每个候选都尝试了相切补偿，但没有合格接触 → 不产生“已补偿”warning。
    assert!(
        !report
            .warnings
            .iter()
            .any(|warning| warning.contains("补偿")),
        "warnings = {:?}",
        report.warnings
    );
}

#[test]
fn parallel_far_line_has_no_candidates() {
    // 平行且远离平面（0.2 远超近零阈值）：平面粗筛不应产生候选，也不应给 warning。
    let curve = line(Point3::new(-1.0, 0.0, 0.2), Point3::new(1.0, 0.0, 0.2));
    let report = intersect_curve_surface_report(&curve, &plane_z(0.0), &options()).unwrap();
    assert!(report.hits.is_empty());
    assert_eq!(report.candidates, 0);
    assert!(
        report.warnings.is_empty(),
        "warnings = {:?}",
        report.warnings
    );
}

#[test]
fn coarse_grid_tangent_sphere_hit_uses_tangency_compensation() {
    // 粗网格（2×4）让初始候选远离 (0,1,0) 的切点：3D Newton 残差超容差，
    // 相切补偿用距离极小化把接触点找回来，并标记 transverse=false。
    let curve = line(Point3::new(-2.0, 1.0, 0.0), Point3::new(2.0, 1.0, 0.0));
    let coarse = IntersectOptions {
        surface_samples: 2,
        max_surface_cells: 4,
        ..options()
    };
    let report = intersect_curve_surface_report(&curve, &sphere(1.0), &coarse).unwrap();
    assert!(!report.hits.is_empty(), "hits = {:?}", report.hits);
    for hit in &report.hits {
        assert!(
            hit.point.approx_eq(Point3::new(0.0, 1.0, 0.0), 1e-6),
            "point = {:?}",
            hit.point
        );
        assert!(!hit.transverse, "切点必须 transverse=false：{hit:?}");
        assert!(hit.residual < 1e-7, "residual = {}", hit.residual);
    }
}

/* ───────────────────────── 退化几何 ───────────────────────── */

#[test]
fn collapsed_edge_patch_reports_zero_surface_normal() {
    // 面片 v=0 整边塌缩到原点：命中点法向为 ZERO，必须判非横截。
    let curve = line(Point3::new(0.0, 0.0, -1.0), Point3::new(0.0, 0.0, 1.0));
    let report =
        intersect_curve_surface_report(&curve, &collapsed_edge_patch(), &options()).unwrap();
    assert!(!report.hits.is_empty(), "hits = {:?}", report.hits);
    let hit = report
        .hits
        .iter()
        .find(|hit| hit.point.approx_eq(Point3::ORIGIN, 1e-7))
        .unwrap_or_else(|| panic!("应在原点命中：{:?}", report.hits));
    assert!(
        hit.surface_normal.length() < 1e-12,
        "塌缩边法向应为 ZERO：{:?}",
        hit.surface_normal
    );
    assert!(!hit.transverse);
    assert!(hit.residual < 1e-9, "residual = {}", hit.residual);
}

#[test]
fn cusp_curve_reports_zero_curve_tangent() {
    // 尖点曲线在 t=0 处切向 ZERO：命中仍是真实接触，但 transverse=false。
    // 迭代上限压到 10：邻近候选的 Newton 只能线性收敛（残差 t² 仍 > 容差），
    // 必须由相切补偿把 t=0 的接触点找回来；此时切向恰好为 ZERO。
    let limited = IntersectOptions {
        max_iterations: 10,
        ..options()
    };
    let report = intersect_curve_surface_report(&cusp_curve(), &plane_z(0.0), &limited).unwrap();
    assert_eq!(report.hits.len(), 1, "hits = {:?}", report.hits);
    let hit = report.hits[0];
    assert!(
        hit.point.approx_eq(Point3::ORIGIN, 1e-9),
        "point = {:?}",
        hit.point
    );
    assert!(
        hit.curve_tangent.length() < 1e-12,
        "尖点切向应为 ZERO：{hit:?}"
    );
    assert!(!hit.transverse);
    assert!(hit.residual < 1e-12);
}

#[test]
fn cusp_on_zero_radius_sphere_exercises_zero_jacobian() {
    // 曲线切向与曲面偏导同时为零：Newton（solve_linear3 scale=0）和 LM（trace=0）
    // 都退化返回 None；只接受残差达标的接触，法向/切向均为 ZERO。
    let report = intersect_curve_surface_report(&cusp_curve(), &sphere(0.0), &options()).unwrap();
    assert_eq!(report.hits.len(), 1, "hits = {:?}", report.hits);
    let hit = report.hits[0];
    assert!(hit.point.approx_eq(Point3::ORIGIN, 1e-9));
    assert!(hit.curve_tangent.length() < 1e-12);
    assert!(hit.surface_normal.length() < 1e-12);
    assert!(!hit.transverse);
}

/* ───────────────────────── 周期 seam / 轴投影 ───────────────────────── */

#[test]
fn periodic_circle_seam_hit_is_deduped() {
    // 平面 y=0 与周期圆交于 (1,0,0)（t=0/4 seam）和 (-1,0,0)（t=2）：
    // 同一 seam 的不同参数必须去重成一个交点。
    let surface = Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Y,
        x_axis: Vec3::X,
    });
    let curve = Curve::Nurbs(periodic_circle(1.0));
    let hits = intersect_curve_surface(&curve, &surface, &options()).unwrap();
    assert_eq!(hits.len(), 2, "hits = {hits:?}");
    let (mut seen_pos, mut seen_neg) = (false, false);
    for hit in &hits {
        assert!(hit.point.y.abs() < 1e-8, "point = {:?}", hit.point);
        assert!(
            (hit.point.x.abs() - 1.0).abs() < 1e-8,
            "point = {:?}",
            hit.point
        );
        if (hit.point.x - 1.0).abs() < 1e-8 {
            seen_pos = true;
        } else if (hit.point.x + 1.0).abs() < 1e-8 {
            seen_neg = true;
        }
        assert!(hit.t >= 0.0 && hit.t <= 4.0, "t = {}", hit.t);
        assert!(hit.transverse);
    }
    assert!(seen_pos && seen_neg, "应同时命中 x=±1：{hits:?}");
    assert!(
        hits.iter()
            .any(|hit| hit.t < 1e-9 || (hit.t - 4.0).abs() < 1e-9),
        "应有一个命中落在 seam t=0/4：{hits:?}"
    );
}

#[test]
fn line_along_cylinder_axis_projects_to_u_zero() {
    // 直线沿圆柱轴：点到曲面的径向长度为 0，投影必须走 u=0 分支且无交点。
    let curve = line(Point3::new(0.0, 0.0, -2.0), Point3::new(0.0, 0.0, 2.0));
    let report = intersect_curve_surface_report(&curve, &cylinder_z(1.0), &options()).unwrap();
    assert!(report.hits.is_empty(), "hits = {:?}", report.hits);
    assert!(
        report.warnings.is_empty(),
        "warnings = {:?}",
        report.warnings
    );
}

#[test]
fn zero_radius_sphere_hit_has_zero_normal() {
    let curve = line(Point3::new(-2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
    let report = intersect_curve_surface_report(&curve, &sphere(0.0), &options()).unwrap();
    assert_eq!(report.hits.len(), 1, "hits = {:?}", report.hits);
    let hit = report.hits[0];
    assert!(hit.point.approx_eq(Point3::ORIGIN, 1e-9));
    assert!(hit.surface_normal.length() < 1e-12);
    assert!(!hit.transverse);
}

/* ───────────────────────── 参数域错误 ───────────────────────── */

#[test]
fn unbounded_revolution_domain_is_rejected() {
    // 显式 u 域为 ±∞：无法建立有限候选网格，必须报 surface.domain。
    let surface = Surface::Revolution(RevolutionSurface {
        curve: line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 2.0)),
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: Some([f64::NEG_INFINITY, f64::INFINITY]),
        v_domain: Some([0.0, 1.0]),
    });
    let curve = line(Point3::new(-2.0, 0.0, 1.0), Point3::new(2.0, 0.0, 1.0));
    match intersect_curve_surface(&curve, &surface, &options()) {
        Err(IntersectError::Surface(error)) => assert_eq!(error.code, "surface.domain"),
        other => panic!("期望 Surface(surface.domain)，实际 {other:?}"),
    }
}

#[test]
fn non_finite_extrusion_profile_is_rejected() {
    // 轮廓含非有限点：投影范围溢出为 ±∞，候选参数范围检查必须报 surface.domain。
    let surface = Surface::Extrusion(ExtrusionSurface {
        profile: line(
            Point3::new(f64::INFINITY, 0.0, 0.0),
            Point3::new(f64::INFINITY, 1.0, 0.0),
        ),
        vector: Vec3::X,
        u_domain: None,
        v_domain: None,
    });
    let curve = line(Point3::new(0.0, 0.5, -1.0), Point3::new(0.0, 0.5, 1.0));
    match intersect_curve_surface(&curve, &surface, &options()) {
        Err(IntersectError::Surface(error)) => assert_eq!(error.code, "surface.domain"),
        other => panic!("期望 Surface(surface.domain)，实际 {other:?}"),
    }
}

/* ───────────────────────── NURBS 网格计数 ───────────────────────── */

fn bilinear_patch(
    knots_u: Vec<f64>,
    knots_v: Vec<f64>,
    u_points: [f64; 2],
    v_points: [f64; 2],
) -> Surface {
    let mut control_points = Vec::new();
    for u in u_points {
        let mut row = Vec::new();
        for v in v_points {
            row.push(Point3::new(u, v, 0.0));
        }
        control_points.push(row);
    }
    Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u,
        knots_v,
        control_points,
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    })
}

#[test]
fn narrow_v_nurbs_patch_doubles_u_grid() {
    // v 域跨度只有 u 的 1/100：grid_counts 必须加倍 u 方向网格，仍能精确命中。
    let surface = bilinear_patch(
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.01, 0.01],
        [0.0, 1.0],
        [0.0, 0.01],
    );
    let curve = line(Point3::new(0.5, 0.005, -1.0), Point3::new(0.5, 0.005, 1.0));
    let hits = intersect_curve_surface(&curve, &surface, &options()).unwrap();
    assert_eq!(hits.len(), 1, "hits = {hits:?}");
    assert!((hits[0].u - 0.5).abs() < 1e-7, "u = {}", hits[0].u);
    assert!((hits[0].v - 0.005).abs() < 1e-9, "v = {}", hits[0].v);
}

#[test]
fn narrow_u_nurbs_patch_doubles_v_grid() {
    let surface = bilinear_patch(
        vec![0.0, 0.0, 0.01, 0.01],
        vec![0.0, 0.0, 1.0, 1.0],
        [0.0, 0.01],
        [0.0, 1.0],
    );
    let curve = line(Point3::new(0.005, 0.5, -1.0), Point3::new(0.005, 0.5, 1.0));
    let hits = intersect_curve_surface(&curve, &surface, &options()).unwrap();
    assert_eq!(hits.len(), 1, "hits = {hits:?}");
    assert!((hits[0].u - 0.005).abs() < 1e-9, "u = {}", hits[0].u);
    assert!((hits[0].v - 0.5).abs() < 1e-7, "v = {}", hits[0].v);
}

#[test]
fn multi_span_nurbs_patch_halves_both_grid_directions() {
    // u 向 1 个 span、v 向 13 个 span + max_surface_cells=8：
    // 收窄循环必须先减 v 再减 u，两侧减半分支都被执行。
    let v_points: Vec<f64> = (0..=13).map(|index| index as f64).collect();
    let mut control_points = Vec::new();
    for u in [0.0, 1.0] {
        let mut row = Vec::new();
        for v in &v_points {
            row.push(Point3::new(u, *v, 0.0));
        }
        control_points.push(row);
    }
    let surface = Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: {
            let mut knots = vec![0.0, 0.0];
            knots.extend((1..13).map(|value| value as f64));
            knots.extend_from_slice(&[13.0, 13.0]);
            knots
        },
        control_points,
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    });
    let curve = line(Point3::new(0.5, 6.5, -1.0), Point3::new(0.5, 6.5, 1.0));
    let coarse = IntersectOptions {
        max_surface_cells: 8,
        ..options()
    };
    let hits = intersect_curve_surface(&curve, &surface, &coarse).unwrap();
    assert_eq!(hits.len(), 1, "hits = {hits:?}");
    assert!((hits[0].u - 0.5).abs() < 1e-7, "u = {}", hits[0].u);
    assert!((hits[0].v - 6.5).abs() < 1e-7, "v = {}", hits[0].v);
}

/* ───────────────────────── 零长折线段 ───────────────────────── */

#[test]
fn polyline_zero_length_span_still_finds_cylinder_hit() {
    // 首段零长（重复点）落在圆柱面上：project_on_segment 的零长度分支必须返回
    // 段起点参数，随后第二段离开曲面；命中点仍在 (1,0,0)。
    let curve = polyline(vec![
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
    ]);
    let report = intersect_curve_surface_report(&curve, &cylinder_z(1.0), &options()).unwrap();
    assert!(!report.hits.is_empty(), "hits = {:?}", report.hits);
    let hit = report
        .hits
        .iter()
        .find(|hit| hit.point.approx_eq(Point3::new(1.0, 0.0, 0.0), 1e-7))
        .unwrap_or_else(|| panic!("应在 (1,0,0) 命中：{:?}", report.hits));
    assert!(hit.residual < 1e-7, "residual = {}", hit.residual);
}

/* ───────────────────────── 解析曲面其它路径 ───────────────────────── */

#[test]
fn line_tangent_to_sphere_is_non_transverse() {
    // y=1 的水平直线切于单位球 (0,1,0)；Newton 矩阵近奇异时由 LM 收敛。
    let curve = line(Point3::new(-2.0, 1.0, 0.0), Point3::new(2.0, 1.0, 0.0));
    let report = intersect_curve_surface_report(&curve, &sphere(1.0), &options()).unwrap();
    assert_eq!(report.hits.len(), 1, "hits = {:?}", report.hits);
    let hit = report.hits[0];
    assert!(
        hit.point.approx_eq(Point3::new(0.0, 1.0, 0.0), 1e-6),
        "point = {:?}",
        hit.point
    );
    assert!(!hit.transverse);
    assert!(hit.residual < 1e-7);
}

#[test]
fn arc_on_sphere_warns_as_coincident() {
    // 半径 1 的圆弧正好落在半径 1 的球面上：重合 warning，不返回离散点。
    let curve = arc(Point3::ORIGIN, 1.0, 0.0, FRAC_PI_2);
    let report = intersect_curve_surface_report(&curve, &sphere(1.0), &options()).unwrap();
    assert!(report.hits.is_empty(), "hits = {:?}", report.hits);
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.contains("重合")),
        "warnings = {:?}",
        report.warnings
    );
}

#[test]
fn arc_and_pi_paths_keep_known_circle_hits() {
    // 顺带覆盖 TAU/PI 常量相关的整段圆弧转换：半圆与平面 x=0 交于 (0,±1,0)。
    let curve = arc(Point3::ORIGIN, 1.0, 0.0, PI);
    let surface = Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::X,
        x_axis: Vec3::Y,
    });
    let hits = intersect_curve_surface(&curve, &surface, &options()).unwrap();
    assert_eq!(hits.len(), 1, "hits = {hits:?}");
    assert!(hits[0].point.approx_eq(Point3::new(0.0, 1.0, 0.0), 1e-7));
}

#[test]
fn near_tangent_cylinder_runs_interior_distance_minimum() {
    // 距圆柱面 5e-4 的平行线：候选残差超容差但 ≤ contact gate，必须做距离极小化；
    // 线段内部（x=0）取得最小距离，覆盖黄金分割 bracket 的内部索引分支；
    // 最小距离仍 > tolerance → 拒绝，不伪造相切接触。
    let curve = line(
        Point3::new(-2.0, 1.0005, 0.0),
        Point3::new(2.0, 1.0005, 0.0),
    );
    let report = intersect_curve_surface_report(&curve, &cylinder_z(1.0), &options()).unwrap();
    assert!(report.hits.is_empty(), "hits = {:?}", report.hits);
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.contains("未收敛")),
        "warnings = {:?}",
        report.warnings
    );
}
