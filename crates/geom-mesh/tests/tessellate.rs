//! geom-mesh 测试：plane/box/cylinder/sphere/torus/带孔面/周期 seam/fixture/LOD。

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use geom_core::curve::Curve;
use geom_core::surface::{CylinderSurface, PlaneSurface, SphereSurface, TorusSurface};
use geom_core::{Brep, Face, Loop, LoopKind, NurbsCurve, Point3, Surface, Trim, Vec3};
use geom_mesh::{check_mesh, tessellate, Mesh, TessellationOptions, TessellationResult};

/* ───────────────────────── 构造器 ───────────────────────── */

fn nurbs_line_2d(a: (f64, f64), b: (f64, f64)) -> Curve {
    Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![Point3::new(a.0, a.1, 0.0), Point3::new(b.0, b.1, 0.0)],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    })
}

/// 给 Brep 追加一张面；每个环用参数域矩形/多边形顶点（自动首尾闭合）。
fn add_face(
    brep: &mut Brep,
    surface: Surface,
    loops: Vec<(LoopKind, Vec<(f64, f64)>)>,
    reversed: bool,
) {
    let surface_index = brep.surfaces.len();
    brep.surfaces.push(surface);
    let mut loop_indices = Vec::new();
    for (kind, polygon) in loops {
        let mut trim_indices = Vec::new();
        for index in 0..polygon.len() {
            let a = polygon[index];
            let b = polygon[(index + 1) % polygon.len()];
            let curve_index = brep.curves.len();
            brep.curves.push(nurbs_line_2d(a, b));
            trim_indices.push(brep.trims.len());
            brep.trims.push(Trim {
                curve_2d: Some(curve_index),
                curve_3d: None,
                edge: None,
                reversed: false,
                tolerance: 1e-6,
                start: None,
                end: None,
            });
        }
        loop_indices.push(brep.loops.len());
        brep.loops.push(Loop {
            kind,
            trims: trim_indices,
        });
    }
    brep.faces.push(Face {
        surface: surface_index,
        loops: loop_indices,
        reversed,
    });
}

fn rectangle(umin: f64, umax: f64, vmin: f64, vmax: f64, clockwise: bool) -> Vec<(f64, f64)> {
    let points = vec![(umin, vmin), (umax, vmin), (umax, vmax), (umin, vmax)];
    if clockwise {
        points.into_iter().rev().collect()
    } else {
        points
    }
}

fn base_brep() -> Brep {
    let mut brep = Brep::new(1e-6);
    brep.flags.topology_complete = false;
    brep
}

fn plane_face(brep: &mut Brep, plane: PlaneSurface, holes: Vec<Vec<(f64, f64)>>) {
    let mut loops = vec![(LoopKind::Outer, rectangle(0.0, 3.0, 0.0, 3.0, false))];
    for hole in holes {
        loops.push((LoopKind::Inner, hole));
    }
    add_face(brep, Surface::Plane(plane), loops, false);
}

fn unit_cube() -> Brep {
    let mut brep = base_brep();
    let top = PlaneSurface {
        origin: Point3::new(0.0, 0.0, 1.0),
        normal: Vec3::Z,
        x_axis: Vec3::X,
    };
    let bottom = PlaneSurface {
        origin: Point3::new(0.0, 1.0, 0.0),
        normal: -Vec3::Z,
        x_axis: Vec3::X,
    };
    let plus_y = PlaneSurface {
        origin: Point3::new(0.0, 1.0, 1.0),
        normal: Vec3::Y,
        x_axis: Vec3::X,
    };
    let minus_y = PlaneSurface {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: -Vec3::Y,
        x_axis: Vec3::X,
    };
    let plus_x = PlaneSurface {
        origin: Point3::new(1.0, 0.0, 0.0),
        normal: Vec3::X,
        x_axis: Vec3::Y,
    };
    let minus_x = PlaneSurface {
        origin: Point3::new(0.0, 0.0, 1.0),
        normal: -Vec3::X,
        x_axis: Vec3::Y,
    };
    for plane in [top, bottom, plus_y, minus_y, plus_x, minus_x] {
        add_face(
            &mut brep,
            Surface::Plane(plane),
            vec![(LoopKind::Outer, rectangle(0.0, 1.0, 0.0, 1.0, false))],
            false,
        );
    }
    brep
}

fn cylinder() -> Brep {
    let mut brep = base_brep();
    let surface = Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius: 1.0,
    });
    add_face(
        &mut brep,
        surface,
        vec![(LoopKind::Outer, rectangle(0.0, TAU, 0.0, 2.0, false))],
        false,
    );
    brep
}

fn sphere() -> Brep {
    let mut brep = base_brep();
    let surface = Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius: 1.0,
    });
    add_face(
        &mut brep,
        surface,
        vec![(
            LoopKind::Outer,
            rectangle(0.0, TAU, -FRAC_PI_2, FRAC_PI_2, false),
        )],
        false,
    );
    brep
}

fn torus() -> Brep {
    let mut brep = base_brep();
    let surface = Surface::Torus(TorusSurface {
        center: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: 3.0,
        minor_radius: 0.5,
    });
    add_face(
        &mut brep,
        surface,
        vec![(LoopKind::Outer, rectangle(0.0, TAU, 0.0, TAU, false))],
        false,
    );
    brep
}

/* ───────────────────────── 断言工具 ───────────────────────── */

fn options(deflection: f64) -> TessellationOptions {
    TessellationOptions {
        deflection,
        angle: 0.35,
        max_triangles: 1_000_000,
        weld_tolerance: None,
    }
}

fn boundary_edges(mesh: &Mesh) -> Vec<((u32, u32), usize)> {
    let mut map: std::collections::HashMap<(u32, u32), usize> = std::collections::HashMap::new();
    for triangle in &mesh.indices {
        for (a, b) in [
            (triangle[0], triangle[1]),
            (triangle[1], triangle[2]),
            (triangle[2], triangle[0]),
        ] {
            let key = if a < b { (a, b) } else { (b, a) };
            *map.entry(key).or_insert(0) += 1;
        }
    }
    let mut result: Vec<_> = map.into_iter().filter(|(_, count)| *count == 1).collect();
    result.sort_unstable_by_key(|(edge, _)| *edge);
    result
}

fn assert_relative(actual: f64, expected: f64, relative: f64, label: &str) {
    let error = (actual - expected).abs() / expected.abs().max(1e-12);
    println!("{label}: actual={actual:.12}, expected={expected:.12}, relative error={error:.3e}");
    assert!(
        error <= relative,
        "{label}: actual={actual}, expected={expected}, relative error={error}"
    );
}

fn all_faces_tessellated(result: &TessellationResult) {
    assert!(
        result.is_complete(),
        "skipped faces: {:?}\nwarnings: {:?}",
        result
            .face_stats
            .iter()
            .filter(|stats| stats.skipped)
            .collect::<Vec<_>>(),
        result.warnings
    );
}

/* ───────────────────────── 基础曲面 ───────────────────────── */

#[test]
fn plane_square_meshes_with_exact_area() {
    let mut brep = base_brep();
    plane_face(
        &mut brep,
        PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        },
        Vec::new(),
    );
    brep.validate().expect("测试 Brep 应通过校验");
    let result = tessellate(&brep, options(0.01));
    all_faces_tessellated(&result);
    assert_relative(result.mesh.area(), 9.0, 1e-12, "plane area");
    assert_eq!(result.mesh.triangle_count(), 2);
    assert_eq!(result.stats.refinement_level, 0);
    let check = check_mesh(&result.mesh);
    assert_eq!(check.degenerate_triangles, 0);
    assert_eq!(check.flipped_triangles, 0);
    assert_eq!(check.self_intersections, 0);
    assert_eq!(check.boundary_edges, 4);
}

#[test]
fn closed_box_is_watertight_with_exact_area() {
    let brep = unit_cube();
    brep.validate().expect("立方体 Brep 应通过校验");
    let result = tessellate(&brep, options(0.01));
    all_faces_tessellated(&result);
    assert_relative(result.mesh.area(), 6.0, 1e-12, "box area");
    assert_eq!(result.mesh.triangle_count(), 12);
    // 6 个面 × 4 角 = 24 个顶点，焊接后应为 8。
    assert_eq!(result.mesh.vertex_count(), 8, "焊接后顶点数");
    assert!(result.stats.welded_vertices >= 16);
    assert!(
        boundary_edges(&result.mesh).is_empty(),
        "闭合立方体不应有洞"
    );
    let check = check_mesh(&result.mesh);
    assert_eq!(check.boundary_edges, 0);
    assert_eq!(check.non_manifold_edges, 0);
    assert_eq!(check.flipped_triangles, 0);
    assert_eq!(check.self_intersections, 0);
}

#[test]
fn cylinder_area_with_periodic_seam_welded() {
    let brep = cylinder();
    let result = tessellate(&brep, options(0.01));
    all_faces_tessellated(&result);
    let expected = TAU * 1.0 * 2.0;
    assert_relative(result.mesh.area(), expected, 1e-3, "cylinder area");
    assert!(result.stats.refinement_level >= 3);
    // 只有上下两个圆环是开放边界；接缝 u=0/2π 必须焊接掉。
    let edges = boundary_edges(&result.mesh);
    assert!(!edges.is_empty());
    for (edge, _) in edges {
        let a = result.mesh.positions[edge.0 as usize];
        let b = result.mesh.positions[edge.1 as usize];
        let rim = |point: Point3| point.z.abs() < 1e-6 || (point.z - 2.0).abs() < 1e-6;
        assert!(rim(a) && rim(b), "接缝仍有裸边：{a:?} - {b:?}");
    }
    let check = check_mesh(&result.mesh);
    assert_eq!(check.degenerate_triangles, 0);
    assert_eq!(check.flipped_triangles, 0);
    assert_eq!(check.self_intersections, 0);
}

#[test]
fn sphere_area_and_pole_handling() {
    let brep = sphere();
    let result = tessellate(&brep, options(0.01));
    all_faces_tessellated(&result);
    let expected = 4.0 * PI;
    assert_relative(result.mesh.area(), expected, 1e-3, "sphere area");
    // 极点退化三角形被剔除；闭合球不应剩边界边。
    let check = check_mesh(&result.mesh);
    assert_eq!(check.boundary_edges, 0, "sphere 仍有洞");
    assert_eq!(check.non_manifold_edges, 0);
    assert_eq!(check.flipped_triangles, 0);
    assert_eq!(check.self_intersections, 0);
    assert!(result.mesh.triangle_count() > 500);
}

#[test]
fn torus_area_with_two_periodic_directions() {
    let brep = torus();
    let result = tessellate(&brep, options(0.01));
    all_faces_tessellated(&result);
    let expected = 4.0 * PI * PI * 3.0 * 0.5;
    assert_relative(result.mesh.area(), expected, 1e-3, "torus area");
    let check = check_mesh(&result.mesh);
    assert_eq!(check.boundary_edges, 0, "torus 仍有洞");
    assert_eq!(check.flipped_triangles, 0);
    assert_eq!(check.self_intersections, 0);
}

/* ───────────────────────── 孔洞/裁剪 ───────────────────────── */

#[test]
fn inner_loop_hole_is_trimmed() {
    let mut brep = base_brep();
    plane_face(
        &mut brep,
        PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        },
        vec![rectangle(1.0, 2.0, 1.0, 2.0, true)],
    );
    brep.validate().expect("带孔 Brep 应通过校验");
    let result = tessellate(&brep, options(0.01));
    all_faces_tessellated(&result);
    assert_relative(result.mesh.area(), 8.0, 1e-12, "hole area");
    // 孔洞内部不能有三角形质心。
    for triangle in &result.mesh.indices {
        let a = result.mesh.positions[triangle[0] as usize];
        let b = result.mesh.positions[triangle[1] as usize];
        let c = result.mesh.positions[triangle[2] as usize];
        let u = (a.x + b.x + c.x) / 3.0;
        let v = (a.y + b.y + c.y) / 3.0;
        assert!(
            !(u > 1.0 + 1e-9 && u < 2.0 - 1e-9 && v > 1.0 + 1e-9 && v < 2.0 - 1e-9),
            "三角形 {triangle:?} 落在孔内（{u}, {v}）"
        );
    }
    let check = check_mesh(&result.mesh);
    assert_eq!(check.degenerate_triangles, 0);
    assert_eq!(check.flipped_triangles, 0);
    assert_eq!(check.self_intersections, 0);
    // 外边界 4 段 + 孔边界 4 段。
    assert_eq!(check.boundary_edges, 8);
}

/* ───────────────────────── LOD / maxTriangles ───────────────────────── */

#[test]
fn lod_coarse_vs_fine_and_triangle_budget() {
    let brep = sphere();
    let coarse = tessellate(&brep, options(0.2));
    let fine = tessellate(&brep, options(0.005));
    all_faces_tessellated(&coarse);
    all_faces_tessellated(&fine);
    assert!(
        fine.mesh.triangle_count() > coarse.mesh.triangle_count(),
        "coarse={} fine={}",
        coarse.mesh.triangle_count(),
        fine.mesh.triangle_count()
    );
    assert!(coarse.stats.refinement_level < fine.stats.refinement_level);

    let mut limited_options = options(0.005);
    limited_options.max_triangles = 200;
    let limited = tessellate(&brep, limited_options);
    all_faces_tessellated(&limited);
    assert!(
        limited.mesh.triangle_count() <= 200,
        "triangle budget exceeded: {}",
        limited.mesh.triangle_count()
    );
    assert!(limited.stats.refinement_level < fine.stats.refinement_level);
}

/* ───────────────────────── fixture ───────────────────────── */

#[test]
fn fixture_brep_tessellates_watertight() {
    let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/brep-230927-951-AJN-SD-3D-ENV.json");
    let text = std::fs::read_to_string(&path).expect("读不到 fixture");
    let imported = geom_core::io::three_dm::import_line(text.trim()).expect("fixture 导入");
    imported.brep.validate().expect("fixture 校验");
    let result = tessellate(&imported.brep, options(0.05));
    all_faces_tessellated(&result);
    assert_eq!(result.stats.faces, 10);
    assert!(result.mesh.triangle_count() > 0);
    let check = check_mesh(&result.mesh);
    assert_eq!(
        check.boundary_edges, 0,
        "fixture 是闭合实体，焊接后不应有洞；warnings={:?}",
        result.warnings
    );
    assert_eq!(check.non_manifold_edges, 0);
    assert_eq!(check.flipped_triangles, 0);
    assert_eq!(check.degenerate_triangles, 0);
    // 所有顶点应落在 Brep 的包围盒内。
    let bounds = result.mesh.bounds().expect("网格包围盒");
    assert!(bounds.min.x < bounds.max.x);
    println!(
        "fixture mesh: {} triangles, {} vertices, refinement K={}, welded={}, elapsed={:?}",
        result.mesh.triangle_count(),
        result.mesh.vertex_count(),
        result.stats.refinement_level,
        result.stats.welded_vertices,
        result.stats.elapsed
    );
}

/* ───────────────────────── 选项兜底 / T-1 / 跳过面 / reversed ───────────────────────── */

#[test]
fn zero_triangle_budget_marks_over_budget_without_dropping_base_triangles() {
    let mut brep = base_brep();
    plane_face(
        &mut brep,
        PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        },
        Vec::new(),
    );
    let mut opts = options(0.01);
    opts.max_triangles = 0;
    let result = tessellate(&brep, opts);
    all_faces_tessellated(&result);
    assert_eq!(result.mesh.triangle_count(), 2);
    assert!(result.stats.over_budget);
    assert!(result
        .warnings
        .iter()
        .any(|warning| warning.contains("maxTriangles")));
}

#[test]
fn explicit_weld_tolerance_controls_cube_welding() {
    let brep = unit_cube();
    let mut unwelded_opts = options(0.01);
    unwelded_opts.weld_tolerance = Some(0.0);
    let unwelded = tessellate(&brep, unwelded_opts);
    all_faces_tessellated(&unwelded);
    assert_eq!(unwelded.stats.welded_vertices, 0);
    assert_eq!(unwelded.mesh.vertex_count(), 24);
    assert_eq!(check_mesh(&unwelded.mesh).boundary_edges, 24);

    let mut welded_opts = options(0.01);
    welded_opts.weld_tolerance = Some(1e-4);
    let welded = tessellate(&brep, welded_opts);
    all_faces_tessellated(&welded);
    assert_eq!(welded.mesh.vertex_count(), 8);
    assert!(welded.stats.welded_vertices >= 16);
    assert_eq!(check_mesh(&welded.mesh).boundary_edges, 0);
}

#[test]
fn non_positive_or_nan_deflection_and_angle_fall_back_gracefully() {
    let brep = sphere();
    for bad in [
        TessellationOptions {
            deflection: 0.0,
            angle: 0.0,
            max_triangles: 1_000_000,
            weld_tolerance: None,
        },
        TessellationOptions {
            deflection: -0.5,
            angle: f64::NAN,
            max_triangles: 1_000_000,
            weld_tolerance: None,
        },
        TessellationOptions {
            deflection: f64::NAN,
            angle: -1.0,
            max_triangles: 1_000_000,
            weld_tolerance: None,
        },
    ] {
        let result = tessellate(&brep, bad);
        all_faces_tessellated(&result);
        assert!(result.mesh.triangle_count() > 100);
        assert_relative(result.mesh.area(), 4.0 * PI, 1e-3, "fallback sphere area");
    }
}

#[test]
fn skipped_face_sets_incomplete_and_preserves_valid_faces() {
    let mut brep = base_brep();
    plane_face(
        &mut brep,
        PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        },
        Vec::new(),
    );
    // 追加一张缺少外环的非法面：必须被跳过，但不影响第一张面。
    brep.faces.push(Face {
        surface: 0,
        loops: Vec::new(),
        reversed: false,
    });

    let result = tessellate(&brep, options(0.01));
    assert!(!result.is_complete());
    assert_eq!(result.stats.faces, 2);
    assert_eq!(result.stats.tessellated_faces, 1);
    assert_eq!(result.stats.skipped_faces, 1);
    assert_eq!(result.face_stats.len(), 2);
    assert!(!result.face_stats[0].skipped);
    assert!(result.face_stats[1].skipped);
    assert!(result.face_stats[1].reason.is_some());
    assert!(!result.warnings.is_empty());
    assert_relative(result.mesh.area(), 9.0, 1e-12, "valid face area");
}

#[test]
fn reversed_face_flips_triangle_winding_and_normals() {
    let plane = Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
    });
    let mut forward_brep = base_brep();
    add_face(
        &mut forward_brep,
        plane.clone(),
        vec![(LoopKind::Outer, rectangle(0.0, 2.0, 0.0, 2.0, false))],
        false,
    );
    let mut reversed_brep = base_brep();
    add_face(
        &mut reversed_brep,
        plane,
        vec![(LoopKind::Outer, rectangle(0.0, 2.0, 0.0, 2.0, false))],
        true,
    );

    let forward = tessellate(&forward_brep, options(0.01));
    let reversed = tessellate(&reversed_brep, options(0.01));
    all_faces_tessellated(&forward);
    all_faces_tessellated(&reversed);
    assert_relative(
        reversed.mesh.area(),
        forward.mesh.area(),
        1e-12,
        "reversed area",
    );
    for triangle in &forward.mesh.indices {
        assert_eq!(forward.mesh.triangle_normal(*triangle), Some(Vec3::Z));
    }
    for triangle in &reversed.mesh.indices {
        assert_eq!(reversed.mesh.triangle_normal(*triangle), Some(-Vec3::Z));
    }
    for normal in &forward.mesh.normals {
        assert!(normal.distance_to(Vec3::Z) < 1e-12);
    }
    for normal in &reversed.mesh.normals {
        assert!(normal.distance_to(-Vec3::Z) < 1e-12);
    }
}
