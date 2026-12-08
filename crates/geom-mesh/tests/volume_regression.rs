//! 已知解析体积的闭合实体回归（box + 正多边形棱柱）。
//!
//! 这批 fixture 由平面 + 直线构造，**网格体积/面积应与解析值逐位相符**
//! （平面面片 → 三角化不引入弦高误差），因此可以把阈值压到 1e-12：
//! 它验证的是“闭合实体体积计算/定向/焊接”本身，而不是离散精度。
//!
//! 构造方式与 3dm 导入的拓扑行一致：surfaces/curves/trims/loops/faces/
//! edges/vertices 全局索引表 + 每条 trim 自己的 2D pcurve。

use geom_core::curve::{Curve, LineCurve};
use geom_core::surface::{PlaneSurface, Surface};
use geom_core::{Brep, Edge, Face, Loop, LoopKind, Point3, Trim, Vec3, Vertex};
use geom_mesh::{check_mesh, tessellate, TessellationOptions};

/// 一条 2D 直线 pcurve（`z = 0`）。
fn line2(a: (f64, f64), b: (f64, f64)) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start: Point3::new(a.0, a.1, 0.0),
        end: Point3::new(b.0, b.1, 0.0),
    })
}

/// 一条 3D 直线边曲线。
fn line3(a: Point3, b: Point3) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start: a,
        end: b,
    })
}

/// 平面。
fn plane(origin: Point3, normal: Vec3, x_axis: Vec3) -> Surface {
    Surface::Plane(PlaneSurface {
        origin,
        normal,
        x_axis,
    })
}

/// 构造“正多边形沿 z 拉伸”的闭合棱柱 Brep。
///
/// `polygon` 是 xy 平面上逆时针的顶点（不重复首点），`z0 < z1`。
fn prism_brep(polygon: &[(f64, f64)], z0: f64, z1: f64) -> Brep {
    let count = polygon.len();
    let height = z1 - z0;
    let mut brep = Brep::new(1e-9);
    // 顶点：先底圈，再顶圈。
    for (x, y) in polygon {
        brep.vertices.push(Vertex {
            point: Point3::new(*x, *y, z0),
            tolerance: 1e-9,
        });
    }
    for (x, y) in polygon {
        brep.vertices.push(Vertex {
            point: Point3::new(*x, *y, z1),
            tolerance: 1e-9,
        });
    }
    // 曲面：n 个侧面 + 顶/底盖。
    let mut side: Vec<usize> = Vec::new();
    for index in 0..count {
        let (x0, y0) = polygon[index];
        let (x1, y1) = polygon[(index + 1) % count];
        let dx = x1 - x0;
        let dy = y1 - y0;
        let length = (dx * dx + dy * dy).sqrt();
        let x_axis = Vec3::new(dx / length, dy / length, 0.0);
        // 逆时针多边形的外法向 = (dy, -dx)。
        let normal = Vec3::new(dy / length, -dx / length, 0.0);
        side.push(brep.surfaces.len());
        brep.surfaces
            .push(plane(Point3::new(x0, y0, z0), normal, x_axis));
    }
    let bottom_surface = brep.surfaces.len();
    brep.surfaces.push(plane(
        Point3::new(0.0, 0.0, z0),
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::X,
    ));
    let top_surface = brep.surfaces.len();
    brep.surfaces
        .push(plane(Point3::new(0.0, 0.0, z1), Vec3::Z, Vec3::X));

    // 边：底边 i、顶边 i、竖边 i。
    let mut bottom_edge: Vec<usize> = Vec::new();
    let mut top_edge: Vec<usize> = Vec::new();
    let mut vertical_edge: Vec<usize> = Vec::new();
    for index in 0..count {
        let next = (index + 1) % count;
        let p = Point3::new(polygon[index].0, polygon[index].1, z0);
        let q = Point3::new(polygon[next].0, polygon[next].1, z0);
        let p_top = Point3::new(polygon[index].0, polygon[index].1, z1);
        let q_top = Point3::new(polygon[next].0, polygon[next].1, z1);
        let curve = brep.curves.len();
        brep.curves.push(line3(p, q));
        bottom_edge.push(brep.edges.len());
        brep.edges.push(Edge {
            curve,
            vertex_start: Some(index),
            vertex_end: Some(next),
            tolerance: 1e-9,
            domain: Some([0.0, 1.0]),
        });
        let curve = brep.curves.len();
        brep.curves.push(line3(p_top, q_top));
        top_edge.push(brep.edges.len());
        brep.edges.push(Edge {
            curve,
            vertex_start: Some(count + index),
            vertex_end: Some(count + next),
            tolerance: 1e-9,
            domain: Some([0.0, 1.0]),
        });
        let curve = brep.curves.len();
        brep.curves.push(line3(p, p_top));
        vertical_edge.push(brep.edges.len());
        brep.edges.push(Edge {
            curve,
            vertex_start: Some(index),
            vertex_end: Some(count + index),
            tolerance: 1e-9,
            domain: Some([0.0, 1.0]),
        });
    }

    // 追加一条 trim（含自己的 2D pcurve）；返回 trim 下标。
    let push_trim = |brep: &mut Brep, edge: usize, pcurve: Curve, reversed: bool| -> usize {
        let curve_2d = brep.curves.len();
        brep.curves.push(pcurve);
        let index = brep.trims.len();
        brep.trims.push(Trim {
            curve_2d: Some(curve_2d),
            curve_3d: Some(brep.edges[edge].curve),
            edge: Some(edge),
            reversed,
            tolerance: 1e-9,
            start: None,
            end: None,
        });
        index
    };

    // 侧面：uv = (沿边距离, z - z0)，逆时针四边形。
    for index in 0..count {
        let (x0, y0) = polygon[index];
        let (x1, y1) = polygon[(index + 1) % count];
        let length = ((x1 - x0).powi(2) + (y1 - y0).powi(2)).sqrt();
        let next = (index + 1) % count;
        let trims = vec![
            push_trim(
                &mut brep,
                bottom_edge[index],
                line2((0.0, 0.0), (length, 0.0)),
                false,
            ),
            push_trim(
                &mut brep,
                vertical_edge[next],
                line2((length, 0.0), (length, height)),
                false,
            ),
            push_trim(
                &mut brep,
                top_edge[index],
                line2((length, height), (0.0, height)),
                true,
            ),
            push_trim(
                &mut brep,
                vertical_edge[index],
                line2((0.0, height), (0.0, 0.0)),
                true,
            ),
        ];
        let loop_index = brep.loops.len();
        brep.loops.push(Loop {
            kind: LoopKind::Outer,
            trims,
        });
        brep.faces.push(Face {
            surface: side[index],
            loops: vec![loop_index],
            reversed: false,
        });
    }

    // 顶盖：uv = (x, y)，与多边形同向（逆时针）。
    let mut top_trims = Vec::new();
    for index in 0..count {
        let next = (index + 1) % count;
        top_trims.push(push_trim(
            &mut brep,
            top_edge[index],
            line2(polygon[index], polygon[next]),
            false,
        ));
    }
    let top_loop = brep.loops.len();
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims: top_trims,
    });
    brep.faces.push(Face {
        surface: top_surface,
        loops: vec![top_loop],
        reversed: false,
    });

    // 底盖：平面法向 -z，uv = (x, -y)，因此沿多边形反向遍历才是逆时针。
    let mut bottom_trims = Vec::new();
    for index in (0..count).rev() {
        let next = (index + 1) % count;
        let (x1, y1) = polygon[next];
        let (x0, y0) = polygon[index];
        bottom_trims.push(push_trim(
            &mut brep,
            bottom_edge[index],
            line2((x1, -y1), (x0, -y0)),
            true,
        ));
    }
    let bottom_loop = brep.loops.len();
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims: bottom_trims,
    });
    brep.faces.push(Face {
        surface: bottom_surface,
        loops: vec![bottom_loop],
        reversed: false,
    });

    brep.flags.solid = true;
    brep.flags.closed = true;
    brep.flags.topology_complete = true;
    brep.shells.push(geom_core::Shell {
        faces: (0..brep.faces.len()).collect(),
        closed: true,
    });
    brep
}

fn polygon_area(polygon: &[(f64, f64)]) -> f64 {
    let mut area = 0.0;
    for index in 0..polygon.len() {
        let (x0, y0) = polygon[index];
        let (x1, y1) = polygon[(index + 1) % polygon.len()];
        area += x0 * y1 - x1 * y0;
    }
    0.5 * area
}

fn polygon_perimeter(polygon: &[(f64, f64)]) -> f64 {
    let mut perimeter = 0.0;
    for index in 0..polygon.len() {
        let (x0, y0) = polygon[index];
        let (x1, y1) = polygon[(index + 1) % polygon.len()];
        perimeter += ((x1 - x0).powi(2) + (y1 - y0).powi(2)).sqrt();
    }
    perimeter
}

fn signed_volume(mesh: &geom_mesh::Mesh) -> f64 {
    let mut volume = 0.0;
    for triangle in &mesh.indices {
        let a = mesh.positions[triangle[0] as usize].to_vec3();
        let b = mesh.positions[triangle[1] as usize].to_vec3();
        let c = mesh.positions[triangle[2] as usize].to_vec3();
        volume += a.dot(b.cross(c)) / 6.0;
    }
    volume
}

fn relative(actual: f64, expected: f64) -> f64 {
    (actual - expected).abs() / expected.abs().max(1e-30)
}

fn check_prism(label: &str, polygon: &[(f64, f64)], z0: f64, z1: f64) {
    let brep = prism_brep(polygon, z0, z1);
    brep.validate()
        .unwrap_or_else(|errors| panic!("{label}: fixture 未通过 Brep 校验：{errors:?}"));
    let expected_volume = polygon_area(polygon).abs() * (z1 - z0);
    let expected_area = 2.0 * polygon_area(polygon).abs() + polygon_perimeter(polygon) * (z1 - z0);
    for deflection in [0.01, 0.001] {
        let result = tessellate(
            &brep,
            TessellationOptions {
                deflection,
                angle: 0.35,
                max_triangles: 1_000_000,
                weld_tolerance: None,
            },
        );
        assert!(
            result.is_complete(),
            "{label}: 有面被跳过：{:?}",
            result.warnings
        );
        let check = check_mesh(&result.mesh);
        assert_eq!(check.boundary_edges, 0, "{label} d={deflection}: 有边界边");
        assert_eq!(
            check.non_manifold_edges, 0,
            "{label} d={deflection}: 有非流形边"
        );
        assert_eq!(
            check.flipped_triangles, 0,
            "{label} d={deflection}: 有朝向翻转三角形"
        );
        assert_eq!(
            check.degenerate_triangles, 0,
            "{label} d={deflection}: 有退化三角形"
        );
        assert_eq!(
            check.self_intersections, 0,
            "{label} d={deflection}: 有自交三角形"
        );
        let volume = signed_volume(&result.mesh);
        let area = result.mesh.area();
        assert!(
            relative(volume, expected_volume) < 1e-12,
            "{label} d={deflection}: 体积 {volume} vs 解析 {expected_volume}（相对差 {:.3e}）",
            relative(volume, expected_volume)
        );
        assert!(
            relative(area, expected_area) < 1e-12,
            "{label} d={deflection}: 面积 {area} vs 解析 {expected_area}（相对差 {:.3e}）",
            relative(area, expected_area)
        );
        println!(
            "{label} d={deflection}: tris={} volume={volume:.9} area={area:.9}",
            result.mesh.triangle_count()
        );
    }
}

#[test]
fn box_has_exact_analytic_volume() {
    // 2 × 3 × 4 的轴对齐长方体。
    let polygon = [(0.0, 0.0), (2.0, 0.0), (2.0, 3.0), (0.0, 3.0)];
    check_prism("box", &polygon, 0.0, 4.0);
}

#[test]
fn hexagon_prism_has_exact_analytic_volume() {
    // 半径 1 的正六边形棱柱，高 2。
    let polygon: Vec<(f64, f64)> = (0..6)
        .map(|index| {
            let angle = std::f64::consts::TAU * index as f64 / 6.0;
            (angle.cos(), angle.sin())
        })
        .collect();
    check_prism("hexagon-prism", &polygon, -0.5, 1.5);
}

#[test]
fn irregular_prism_has_exact_analytic_volume() {
    // 不规则凸五边形，检验非轴对齐平面与 pcurve 方向。
    let polygon = [(0.0, 0.0), (3.0, 0.3), (3.4, 2.2), (1.2, 3.1), (-0.4, 1.4)];
    check_prism("pentagon-prism", &polygon, 1.0, 2.75);
}
