//! M6.1 曲面盖测试：球缺（球面补片 + 平面盖）、球面非平面开口（周期解析曲面
//! 补片盖）、圆柱开口平面盖，以及不可拟合非平面开口的显式错误。

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use geom_core::brep::{Brep, FaceAttributes, Loop, LoopKind, NaturalDomain, Trim};
use geom_core::curve::{ArcCurve, Curve, LineCurve, PolylineCurve};
use geom_core::surface::{RevolutionSurface, SphereSurface};
use geom_core::{Edge, Face, Point3, Surface, Vec3, Vertex};
use geom_ops::{
    cap_boundaries, edge_trim_counts, naked_edges, revolve_surface, solid_area, solid_volume,
    CapOptions, OpsError,
};

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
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
    let naked = naked_edges(brep);
    assert!(naked.is_empty(), "存在裸边：{naked:?}");
    assert!(edge_trim_counts(brep).iter().all(|count| *count == 2));
    assert!(!brep.shells.is_empty(), "实体必须有 shell");
    assert!(brep.shells.iter().all(|shell| shell.closed));
    assert!(brep.flags.closed && brep.flags.solid);
}

fn error_code(result: Result<Brep, OpsError>) -> &'static str {
    match result {
        Ok(brep) => panic!("期望错误，实际成功：面数 {}", brep.faces.len()),
        Err(error) => error.code,
    }
}

/// 构造单面球面补片（球缺底圆到球极）：UV 域 `[0,2π] × [v0, v1]`。
///
/// 极点（v=v0）退化为一个点，环里不建独立边：seam 在 u=0/2π 走两次，
/// v=v1 的圆是唯一真正开口。与 ON_Brep 的周期球面片拓扑一致。
fn sphere_cap_patch(radius: f64, v1: f64) -> Brep {
    let v0 = -FRAC_PI_2;
    let surface = Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius,
    });
    let point_at = |u: f64, v: f64| {
        Point3::ORIGIN
            + Vec3::new(
                radius * v.cos() * u.cos(),
                radius * v.cos() * u.sin(),
                radius * v.sin(),
            )
    };

    let mut brep = Brep::new(1e-6);
    brep.flags.topology_complete = true;

    // seam（u=0 子午线，南极点 → v1 纬度圆）
    let seam_points: Vec<Point3> = (0..=64)
        .map(|index| point_at(0.0, v0 + (v1 - v0) * index as f64 / 64.0))
        .collect();
    let seam_start = seam_points[0];
    let seam_end = *seam_points.last().unwrap();
    let seam_curve = brep.curves.len();
    brep.curves.push(Curve::Polyline(PolylineCurve {
        reversed: false,
        points: seam_points,
        closed: false,
    }));

    let z1 = radius * v1.sin();
    let r1 = radius * v1.cos();
    let top_curve = brep.curves.len();
    brep.curves.push(Curve::Arc(ArcCurve {
        reversed: false,
        center: point(0.0, 0.0, z1),
        radius: r1,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    }));

    let vertex_seam_start = brep.vertices.len();
    brep.vertices.push(Vertex {
        point: seam_start,
        tolerance: 1e-6,
    });
    let vertex_seam_end = brep.vertices.len();
    brep.vertices.push(Vertex {
        point: seam_end,
        tolerance: 1e-6,
    });
    let vertex_top = brep.vertices.len();
    brep.vertices.push(Vertex {
        point: point_at(0.0, v1),
        tolerance: 1e-6,
    });

    let seam_edge = brep.edges.len();
    brep.edges.push(Edge {
        curve: seam_curve,
        vertex_start: Some(vertex_seam_start),
        vertex_end: Some(vertex_seam_end),
        tolerance: 1e-6,
        domain: None,
    });
    let top_edge = brep.edges.len();
    brep.edges.push(Edge {
        curve: top_curve,
        vertex_start: Some(vertex_top),
        vertex_end: Some(vertex_top),
        tolerance: 1e-6,
        domain: None,
    });

    let uv_line = |from: [f64; 2], to: [f64; 2]| {
        Curve::Line(LineCurve {
            reversed: false,
            start: point(from[0], from[1], 0.0),
            end: point(to[0], to[1], 0.0),
        })
    };
    let mut trims = Vec::new();
    for (curve, edge, reversed) in [
        (uv_line([0.0, v0], [0.0, v1]), seam_edge, false),
        (uv_line([0.0, v1], [TAU, v1]), top_edge, false),
        (uv_line([TAU, v1], [TAU, v0]), seam_edge, true),
    ] {
        let curve2d = brep.curves.len();
        brep.curves.push(curve);
        let curve3d = brep.edges[edge].curve;
        let trim_index = brep.trims.len();
        brep.trims.push(Trim {
            curve_2d: Some(curve2d),
            curve_3d: Some(curve3d),
            edge: Some(edge),
            reversed,
            tolerance: 1e-6,
            start: None,
            end: None,
        });
        trims.push(trim_index);
    }
    let loop_index = brep.loops.len();
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims,
    });
    let face_index = brep.faces.len();
    brep.faces.push(Face {
        surface: 0,
        loops: vec![loop_index],
        reversed: false,
    });
    brep.surfaces.push(surface);
    brep.ensure_face_attributes();
    brep.face_attributes[face_index] = FaceAttributes {
        natural_domain: Some(NaturalDomain::new([0.0, TAU], [v0, v1])),
        trim_history: None,
    };
    brep.validate().expect("球缺补片输入必须合法");
    brep
}

/// 构造球面月牙（两条子午线，v 覆盖整个球）：UV 域 `[0, angle] × [-π/2, π/2]`。
///
/// v 两端都是球极，环里只有两条经线；这是“非平面开口”的最小严格算例。
fn spherical_lune_patch(radius: f64, angle: f64) -> Brep {
    let v0 = -FRAC_PI_2;
    let v1 = FRAC_PI_2;
    let profile = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius,
        normal: Vec3::new(0.0, -1.0, 0.0),
        x_axis: Vec3::X,
        start_angle: v0,
        end_angle: v1,
    });
    let surface = Surface::Revolution(RevolutionSurface {
        curve: profile,
        axis_origin: Point3::ORIGIN,
        axis_direction: Vec3::Z,
        u_domain: None,
        v_domain: None,
    });
    let point_at =
        |u: f64, v: f64| geom_nurbs::evaluate_surface(&surface, u, v).expect("旋转面求值");
    let mut brep = Brep::new(1e-6);
    brep.flags.topology_complete = true;

    let sample = |u: f64| -> Vec<Point3> {
        (0..=64)
            .map(|index| point_at(u, v0 + (v1 - v0) * index as f64 / 64.0))
            .collect()
    };
    let meridian0 = sample(0.0);
    let meridian1 = sample(angle);
    let south = meridian0[0];
    let north = *meridian0.last().unwrap();
    let curve0 = brep.curves.len();
    brep.curves.push(Curve::Polyline(PolylineCurve {
        reversed: false,
        points: meridian0,
        closed: false,
    }));
    let curve1 = brep.curves.len();
    brep.curves.push(Curve::Polyline(PolylineCurve {
        reversed: false,
        points: meridian1,
        closed: false,
    }));
    let vertex_south = brep.vertices.len();
    brep.vertices.push(Vertex {
        point: south,
        tolerance: 1e-6,
    });
    let vertex_north = brep.vertices.len();
    brep.vertices.push(Vertex {
        point: north,
        tolerance: 1e-6,
    });
    let edge0 = brep.edges.len();
    brep.edges.push(Edge {
        curve: curve0,
        vertex_start: Some(vertex_south),
        vertex_end: Some(vertex_north),
        tolerance: 1e-6,
        domain: None,
    });
    let edge1 = brep.edges.len();
    brep.edges.push(Edge {
        curve: curve1,
        vertex_start: Some(vertex_south),
        vertex_end: Some(vertex_north),
        tolerance: 1e-6,
        domain: None,
    });

    let uv_line = |from: [f64; 2], to: [f64; 2]| {
        Curve::Line(LineCurve {
            reversed: false,
            start: point(from[0], from[1], 0.0),
            end: point(to[0], to[1], 0.0),
        })
    };
    let mut trims = Vec::new();
    for (curve, edge, reversed) in [
        (uv_line([0.0, v0], [0.0, v1]), edge0, false),
        (uv_line([angle, v1], [angle, v0]), edge1, true),
    ] {
        let curve2d = brep.curves.len();
        brep.curves.push(curve);
        let curve3d = brep.edges[edge].curve;
        let trim_index = brep.trims.len();
        brep.trims.push(Trim {
            curve_2d: Some(curve2d),
            curve_3d: Some(curve3d),
            edge: Some(edge),
            reversed,
            tolerance: 1e-6,
            start: None,
            end: None,
        });
        trims.push(trim_index);
    }
    let loop_index = brep.loops.len();
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims,
    });
    let face_index = brep.faces.len();
    brep.faces.push(Face {
        surface: 0,
        loops: vec![loop_index],
        reversed: false,
    });
    brep.surfaces.push(surface);
    brep.ensure_face_attributes();
    brep.face_attributes[face_index] = FaceAttributes {
        natural_domain: Some(NaturalDomain::new([0.0, angle], [v0, v1])),
        trim_history: None,
    };
    brep.validate().expect("球面月牙输入必须合法");
    brep
}

#[test]
fn cap_spherical_segment_matches_analytic_volume_and_area() {
    let radius = 2.0;
    let v1 = FRAC_PI_2 / 3.0; // z = R·sin(v1) = 1
    let sheet = sphere_cap_patch(radius, v1);
    // 真正开口只有 v=v1 处的圆（极点退化边已在面内用两次）。
    assert_eq!(naked_edges(&sheet).len(), 1, "球缺补片应只有 1 条裸边");

    let capped = cap_boundaries(&sheet, CapOptions::default()).expect("球缺平面加盖");
    assert_watertight(&capped);
    // 球缺：高 h = R + z1 = 3，V = π h²(3R - h)/3 = 9π。
    let height = radius + radius * v1.sin();
    let expected_volume = PI * height * height * (3.0 * radius - height) / 3.0;
    assert_close(
        solid_volume(&capped, 1e-9).unwrap(),
        expected_volume,
        1e-6,
        "球缺体积",
    );
    // 面积 = 球冠面积 2πRh + 平面圆面积 π(R² - z1²) = 12π + 3π。
    let disk_radius = radius * v1.cos();
    let expected_area = TAU * radius * height + PI * disk_radius * disk_radius;
    assert_close(
        solid_area(&capped, 1e-9).unwrap(),
        expected_area,
        1e-6,
        "球缺面积",
    );
    // 只多一张平面盖。
    assert_eq!(capped.faces.len(), 2);
    assert!(capped
        .surfaces
        .iter()
        .any(|surface| matches!(surface, Surface::Plane(_))));
}

#[test]
fn cap_spherical_lune_uses_surface_cap_to_close_full_sphere() {
    // 1/4 球面月牙（两条经线，开口非平面）；球面补片补成完整球。
    let radius = 2.0;
    let sheet = spherical_lune_patch(radius, FRAC_PI_2);
    assert_eq!(naked_edges(&sheet).len(), 2);
    let capped = cap_boundaries(&sheet, CapOptions::default()).expect("球面补片加盖");
    assert_watertight(&capped);
    assert_eq!(capped.faces.len(), 2, "原月牙 + 球面补片");
    let expected_volume = 4.0 / 3.0 * PI * radius * radius * radius;
    assert_close(
        solid_volume(&capped, 1e-9).unwrap(),
        expected_volume,
        1e-5,
        "完整球体积",
    );
    assert_close(
        solid_area(&capped, 1e-9).unwrap(),
        4.0 * PI * radius * radius,
        1e-5,
        "完整球面积",
    );
    // 补片仍是解析曲面（不是折线拟合）。
    assert!(capped
        .surfaces
        .iter()
        .all(|surface| matches!(surface, Surface::Sphere(_) | Surface::Revolution(_))));
}

#[test]
fn cap_partial_revolve_lune_uses_surface_cap() {
    // 真实构造器输出：半圆母线绕 z 轴旋转 90° 的 1/4 球面。
    // 两极在 revolve_surface 里是退化边；cap_boundaries 先删退化极点 trim，
    // 再用球面补片补成完整球。
    let radius = 2.0;
    let profile = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius,
        normal: Vec3::new(0.0, -1.0, 0.0),
        x_axis: Vec3::X,
        start_angle: -FRAC_PI_2,
        end_angle: FRAC_PI_2,
    });
    let sheet = revolve_surface(&profile, Point3::ORIGIN, Vec3::Z, FRAC_PI_2)
        .expect("1/4 球面（revolve_surface）");
    let capped = cap_boundaries(&sheet, CapOptions::default()).expect("球面补片加盖");
    assert_watertight(&capped);
    assert_close(
        solid_volume(&capped, 1e-9).unwrap(),
        4.0 / 3.0 * PI * radius * radius * radius,
        1e-5,
        "完整球体积",
    );
    assert_close(
        solid_area(&capped, 1e-9).unwrap(),
        4.0 * PI * radius * radius,
        1e-5,
        "完整球面积",
    );
    assert!(capped
        .surfaces
        .iter()
        .all(|surface| matches!(surface, Surface::Sphere(_) | Surface::Revolution(_))));
}

#[test]
fn cap_revolved_spherical_segment_matches_analytic() {
    // 真实构造器输出：南极点 → 纬度 v1 的球面片；开口是 v=v1 的圆（平面盖）。
    let radius = 2.0;
    let v1 = (1.0f64 / radius).asin(); // z1 = 1
    let profile = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius,
        normal: Vec3::new(0.0, -1.0, 0.0),
        x_axis: Vec3::X,
        start_angle: -FRAC_PI_2,
        end_angle: v1,
    });
    let sheet =
        revolve_surface(&profile, Point3::ORIGIN, Vec3::Z, TAU).expect("球面片（revolve_surface）");
    let capped = cap_boundaries(&sheet, CapOptions::default()).expect("球缺加盖");
    assert_watertight(&capped);
    let height = radius + radius * v1.sin(); // = 3
    let expected_volume = PI * height * height * (3.0 * radius - height) / 3.0;
    assert_close(
        solid_volume(&capped, 1e-9).unwrap(),
        expected_volume,
        1e-5,
        "球缺体积",
    );
    let disk_radius = radius * v1.cos();
    let expected_area = TAU * radius * height + PI * disk_radius * disk_radius;
    assert_close(
        solid_area(&capped, 1e-9).unwrap(),
        expected_area,
        1e-5,
        "球缺面积",
    );
}

#[test]
fn cap_open_cylinder_still_gets_planar_caps() {
    let profile = Curve::Line(LineCurve {
        reversed: false,
        start: point(1.0, 0.0, 0.0),
        end: point(1.0, 0.0, 2.0),
    });
    let sheet = revolve_surface(&profile, Point3::ORIGIN, Vec3::Z, TAU).expect("开口圆柱");
    let capped = cap_boundaries(&sheet, CapOptions::default()).expect("圆柱端盖");
    assert_watertight(&capped);
    assert_close(
        solid_volume(&capped, 1e-9).unwrap(),
        PI * 2.0,
        1e-6,
        "圆柱体积",
    );
    assert_close(
        solid_area(&capped, 1e-9).unwrap(),
        TAU * 2.0 + TAU,
        1e-6,
        "圆柱面积",
    );
}

#[test]
fn cap_non_fittable_non_planar_boundary_is_explicit() {
    // 弧线 sweep 出的非平面条带：边界不共面，也不属于球面/柱面/圆锥面补片。
    let rail = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius: 5.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: FRAC_PI_2,
    });
    let profile = Curve::Line(LineCurve {
        reversed: false,
        start: point(5.0, 0.0, 0.0),
        end: point(5.0, 0.0, 1.0),
    });
    let sheet =
        geom_ops::sweep1(&profile, &rail, &geom_ops::SweepOptions::default()).expect("圆弧条带");
    assert_eq!(
        error_code(cap_boundaries(&sheet, CapOptions::default())),
        "cap.unsupported"
    );
}

#[test]
fn cap_surface_plan_keeps_plane_cap_origin_and_natural_domain() {
    // 球缺输入的自然域被记录，平面盖的 plane origin/normal 应与开口圆一致。
    let radius = 1.0;
    let v1 = FRAC_PI_2 / 2.0; // z = √2/2
    let sheet = sphere_cap_patch(radius, v1);
    let capped = cap_boundaries(&sheet, CapOptions::new(1e-6)).expect("球缺加盖");
    let plane = capped
        .surfaces
        .iter()
        .find_map(|surface| match surface {
            Surface::Plane(plane) => Some(plane.clone()),
            _ => None,
        })
        .expect("应有平面盖");
    assert_close(plane.origin.z, radius * v1.sin(), 1e-9, "平面盖 z");
    assert_close(plane.normal.dot(Vec3::Z).abs(), 1.0, 1e-9, "平面盖法向沿 z");
}
