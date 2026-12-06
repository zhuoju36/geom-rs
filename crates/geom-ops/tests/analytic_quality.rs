//! K2：`solid_volume` / `solid_area` 对解析曲面（cylinder/cone/sphere/torus）
//! 与多壳/带孔实体的质量属性回归。
//!
//! 每个 fixture 都是手工构造的闭合 Brep：解析参数曲面 + 平面端盖，参数矩形
//! 外环用 UV 直线/圆弧 pcurve 记录，自然域显式写入 `faceAttributes`。体积/面积
//! 断言一律对**解析值**，并用一个复刻 M5.2 `solid_volume_analytic` 口径的
//! 8×8 固定 Gauss 参考积分做交叉对拍（`geom-adv` 依赖 `geom-ops`，不能反向
//! 作为 dev-dependency；这里保持同一算法口径，真正的跨 crate 对拍由
//! `geom-adv` 自身测试完成）。

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use geom_core::brep::{Brep, Face, FaceAttributes, Loop, LoopKind, NaturalDomain, Shell, Trim};
use geom_core::curve::{ArcCurve, Curve, LineCurve, PolylineCurve};
use geom_core::surface::{ConeSurface, CylinderSurface, PlaneSurface, SphereSurface, TorusSurface};
use geom_core::{Point3, Surface, Vec3};

use geom_ops::{extrude_solid, naked_edges, solid_area, solid_volume};

/* ───────────────────────── 断言/构造工具 ───────────────────────── */

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn uv_point(u: f64, v: f64) -> Point3 {
    Point3::new(u, v, 0.0)
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{label}: 实际 {actual:.15}，期望 {expected:.15}，差 {:.3e} 超过容差 {tolerance:.3e}",
        (actual - expected).abs()
    );
}

fn assert_close_relative(actual: f64, expected: f64, tolerance: f64, label: &str) {
    let scale = expected.abs().max(1.0);
    let relative = (actual - expected).abs() / scale;
    assert!(
        relative <= tolerance,
        "{label}: 实际 {actual:.15}，期望 {expected:.15}，相对误差 {relative:.3e} 超过 {tolerance:.3e}"
    );
}

fn assert_structured(brep: &Brep) {
    brep.validate().expect("解析 fixture 应通过 Brep::validate");
    assert!(naked_edges(brep).is_empty(), "fixture 不应有裸边");
    assert!(brep.flags.closed && brep.flags.solid);
}

fn uv_line_trim(brep: &mut Brep, start: [f64; 2], end: [f64; 2]) -> usize {
    let curve_index = brep.curves.len();
    brep.curves.push(Curve::Line(LineCurve {
        reversed: false,
        start: uv_point(start[0], start[1]),
        end: uv_point(end[0], end[1]),
    }));
    let trim_index = brep.trims.len();
    brep.trims.push(Trim {
        curve_2d: Some(curve_index),
        curve_3d: None,
        edge: None,
        reversed: false,
        tolerance: 1e-9,
        start: None,
        end: None,
    });
    trim_index
}

fn uv_circle_trim(brep: &mut Brep, center: [f64; 2], radius: f64) -> usize {
    let curve_index = brep.curves.len();
    brep.curves.push(Curve::Arc(ArcCurve {
        reversed: false,
        center: uv_point(center[0], center[1]),
        radius,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    }));
    let trim_index = brep.trims.len();
    brep.trims.push(Trim {
        curve_2d: Some(curve_index),
        curve_3d: None,
        edge: None,
        reversed: false,
        tolerance: 1e-9,
        start: None,
        end: None,
    });
    trim_index
}

fn add_loop(brep: &mut Brep, kind: LoopKind, trims: Vec<usize>) -> usize {
    let loop_index = brep.loops.len();
    brep.loops.push(Loop { kind, trims });
    loop_index
}

/// 参数矩形 `[u0,u1]×[v0,v1]` 的逆时针外环。
fn uv_rectangle_loop(brep: &mut Brep, u: [f64; 2], v: [f64; 2]) -> usize {
    let corners = [[u[0], v[0]], [u[1], v[0]], [u[1], v[1]], [u[0], v[1]]];
    let trims = (0..4)
        .map(|index| uv_line_trim(brep, corners[index], corners[(index + 1) % 4]))
        .collect();
    add_loop(brep, LoopKind::Outer, trims)
}

fn add_face_with_domain(
    brep: &mut Brep,
    surface_index: usize,
    loops: Vec<usize>,
    domain: NaturalDomain,
    reversed: bool,
) -> usize {
    let face_index = brep.faces.len();
    brep.faces.push(Face {
        surface: surface_index,
        loops,
        reversed,
    });
    brep.ensure_face_attributes();
    brep.face_attributes[face_index] = FaceAttributes {
        natural_domain: Some(domain),
        trim_history: None,
    };
    face_index
}

fn finish_solid(brep: &mut Brep, shells: Vec<Vec<usize>>) {
    brep.flags.closed = true;
    brep.flags.solid = true;
    for faces in shells {
        brep.shells.push(Shell {
            faces,
            closed: true,
        });
    }
}

/// 平面面：给定平面基与 3D 外环，换算成 UV 直线环（自动保证 CCW）。
fn plane_polygon_loop(
    brep: &mut Brep,
    origin: Point3,
    normal: Vec3,
    x_axis: Vec3,
    points: &[Point3],
    kind: LoopKind,
) -> usize {
    let normal = normal.normalized().expect("平面法向非零");
    let x_axis = (x_axis - normal * x_axis.dot(normal))
        .normalized()
        .expect("平面 x 轴非零");
    let y_axis = normal.cross(x_axis);
    let mut uv: Vec<[f64; 2]> = points
        .iter()
        .map(|point| {
            let relative = *point - origin;
            [relative.dot(x_axis), relative.dot(y_axis)]
        })
        .collect();
    let signed: f64 = (0..uv.len())
        .map(|index| {
            let next = (index + 1) % uv.len();
            uv[index][0] * uv[next][1] - uv[next][0] * uv[index][1]
        })
        .sum::<f64>()
        * 0.5;
    if signed < 0.0 {
        uv.reverse();
    }
    let trims = (0..uv.len())
        .map(|index| uv_line_trim(brep, uv[index], uv[(index + 1) % uv.len()]))
        .collect();
    add_loop(brep, kind, trims)
}

fn add_plane_surface(brep: &mut Brep, origin: Point3, normal: Vec3, x_axis: Vec3) -> usize {
    let index = brep.surfaces.len();
    brep.surfaces.push(Surface::Plane(PlaneSurface {
        origin,
        normal,
        x_axis,
    }));
    index
}

/// 平面圆环：`center_uv` 为圆心的 UV 坐标。
fn plane_circle_loop(brep: &mut Brep, center_uv: [f64; 2], radius: f64, kind: LoopKind) -> usize {
    let trim = uv_circle_trim(brep, center_uv, radius);
    add_loop(brep, kind, vec![trim])
}

/* ───────────────────────── 解析 fixture ───────────────────────── */

/// 球：南北两个半球面，参数矩形分别 `[0,2π]×[0,π/2]`、`[0,2π]×[-π/2,0]`。
fn sphere_brep(radius: f64) -> Brep {
    let mut brep = Brep::new(1e-9);
    let surface_index = brep.surfaces.len();
    brep.surfaces.push(Surface::Sphere(SphereSurface {
        center: point(0.0, 0.0, 0.0),
        radius,
    }));
    let north = uv_rectangle_loop(&mut brep, [0.0, TAU], [0.0, FRAC_PI_2]);
    add_face_with_domain(
        &mut brep,
        surface_index,
        vec![north],
        NaturalDomain::new([0.0, TAU], [0.0, FRAC_PI_2]),
        false,
    );
    let south = uv_rectangle_loop(&mut brep, [0.0, TAU], [-FRAC_PI_2, 0.0]);
    add_face_with_domain(
        &mut brep,
        surface_index,
        vec![south],
        NaturalDomain::new([0.0, TAU], [-FRAC_PI_2, 0.0]),
        false,
    );
    finish_solid(&mut brep, vec![vec![0, 1]]);
    brep
}

/// 球（接缝环表示）：每个半球只有一条赤道接缝线，UV 环退化；靠自然域矩形
/// 积分 + `Face.reversed` 兜底。这正是 `geom-adv` 解析球输出的常见形态。
fn sphere_seam_brep(radius: f64) -> Brep {
    let mut brep = Brep::new(1e-9);
    let surface_index = brep.surfaces.len();
    brep.surfaces.push(Surface::Sphere(SphereSurface {
        center: point(0.0, 0.0, 0.0),
        radius,
    }));
    // 两个半球各只有一条赤道接缝线（v=0），UV 环面积必为 0。
    for v in [[0.0, FRAC_PI_2], [-FRAC_PI_2, 0.0]] {
        let seam = uv_line_trim(&mut brep, [0.0, 0.0], [TAU, 0.0]);
        let loop_index = add_loop(&mut brep, LoopKind::Outer, vec![seam]);
        add_face_with_domain(
            &mut brep,
            surface_index,
            vec![loop_index],
            NaturalDomain::new([0.0, TAU], v),
            false,
        );
    }
    finish_solid(&mut brep, vec![vec![0, 1]]);
    brep
}

/// 球（3D 接缝边表示）：与 `geom-adv` 真实输出一致，接缝环是 3D 圆弧
/// （`curve3d`，没有 `curve2d`），由曲面投影得到 UV。
fn sphere_seam_3d_brep(radius: f64) -> Brep {
    let mut brep = Brep::new(1e-9);
    let surface_index = brep.surfaces.len();
    brep.surfaces.push(Surface::Sphere(SphereSurface {
        center: point(0.0, 0.0, 0.0),
        radius,
    }));
    for (v, reversed) in [([0.0, FRAC_PI_2], false), ([-FRAC_PI_2, 0.0], true)] {
        let curve_index = brep.curves.len();
        brep.curves.push(Curve::Arc(ArcCurve {
            reversed,
            center: point(0.0, 0.0, 0.0),
            radius,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: TAU,
        }));
        let trim_index = brep.trims.len();
        brep.trims.push(Trim {
            curve_2d: None,
            curve_3d: Some(curve_index),
            edge: None,
            reversed,
            tolerance: 1e-9,
            start: None,
            end: None,
        });
        let loop_index = add_loop(&mut brep, LoopKind::Outer, vec![trim_index]);
        add_face_with_domain(
            &mut brep,
            surface_index,
            vec![loop_index],
            NaturalDomain::new([0.0, TAU], v),
            false,
        );
    }
    finish_solid(&mut brep, vec![vec![0, 1]]);
    brep
}

/// 圆锥：顶点在原点、轴 +Z，底半径 `radius`、高 `height`。
fn cone_brep(radius: f64, height: f64) -> Brep {
    let half_angle = (radius / height).atan();
    let mut brep = Brep::new(1e-9);
    let cone_index = brep.surfaces.len();
    brep.surfaces.push(Surface::Cone(ConeSurface {
        apex: point(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        x_axis: Vec3::X,
        half_angle,
    }));
    let lateral = uv_rectangle_loop(&mut brep, [0.0, TAU], [0.0, height]);
    add_face_with_domain(
        &mut brep,
        cone_index,
        vec![lateral],
        NaturalDomain::new([0.0, TAU], [0.0, height]),
        false,
    );
    // 底面：z = height，外法向 +Z，圆心在原点、半径 radius。
    let base_origin = point(0.0, 0.0, height);
    let base_plane = add_plane_surface(&mut brep, base_origin, Vec3::Z, Vec3::X);
    let base_loop = plane_circle_loop(&mut brep, [0.0, 0.0], radius, LoopKind::Outer);
    add_face_with_domain(
        &mut brep,
        base_plane,
        vec![base_loop],
        NaturalDomain::new([-radius, radius], [-radius, radius]),
        false,
    );
    finish_solid(&mut brep, vec![vec![0, 1]]);
    brep
}

/// 圆环：环心原点、轴 +Z、主半径 `major`、管半径 `minor`。
fn torus_brep(major: f64, minor: f64) -> Brep {
    let mut brep = Brep::new(1e-9);
    let surface_index = brep.surfaces.len();
    brep.surfaces.push(Surface::Torus(TorusSurface {
        center: point(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        x_axis: Vec3::X,
        major_radius: major,
        minor_radius: minor,
    }));
    let loop_index = uv_rectangle_loop(&mut brep, [0.0, TAU], [0.0, TAU]);
    add_face_with_domain(
        &mut brep,
        surface_index,
        vec![loop_index],
        NaturalDomain::new([0.0, TAU], [0.0, TAU]),
        false,
    );
    finish_solid(&mut brep, vec![vec![0]]);
    brep
}

/// 解析圆柱：侧面 `Surface::Cylinder` + 上下平面盘。
fn cylinder_brep(radius: f64, height: f64) -> Brep {
    let mut brep = Brep::new(1e-9);
    let cylinder_index = brep.surfaces.len();
    brep.surfaces.push(Surface::Cylinder(CylinderSurface {
        origin: point(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius,
    }));
    let lateral = uv_rectangle_loop(&mut brep, [0.0, TAU], [0.0, height]);
    add_face_with_domain(
        &mut brep,
        cylinder_index,
        vec![lateral],
        NaturalDomain::new([0.0, TAU], [0.0, height]),
        false,
    );
    for (z, normal) in [(0.0, -Vec3::Z), (height, Vec3::Z)] {
        let plane = add_plane_surface(&mut brep, point(0.0, 0.0, z), normal, Vec3::X);
        let disk = plane_circle_loop(&mut brep, [0.0, 0.0], radius, LoopKind::Outer);
        add_face_with_domain(
            &mut brep,
            plane,
            vec![disk],
            NaturalDomain::new([-radius, radius], [-radius, radius]),
            false,
        );
    }
    finish_solid(&mut brep, vec![vec![0, 1, 2]]);
    brep
}

/// 空心圆柱（管）：外/内两张圆柱面 + 两个平面圆环端盖。
fn hollow_cylinder_brep(outer: f64, inner: f64, height: f64) -> Brep {
    let mut brep = Brep::new(1e-9);
    let outer_index = brep.surfaces.len();
    brep.surfaces.push(Surface::Cylinder(CylinderSurface {
        origin: point(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius: outer,
    }));
    let outer_loop = uv_rectangle_loop(&mut brep, [0.0, TAU], [0.0, height]);
    add_face_with_domain(
        &mut brep,
        outer_index,
        vec![outer_loop],
        NaturalDomain::new([0.0, TAU], [0.0, height]),
        false,
    );
    let inner_index = brep.surfaces.len();
    brep.surfaces.push(Surface::Cylinder(CylinderSurface {
        origin: point(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius: inner,
    }));
    let inner_loop = uv_rectangle_loop(&mut brep, [0.0, TAU], [0.0, height]);
    // 内壁的外法向指向轴线：参数法向朝外，面必须 reversed。
    add_face_with_domain(
        &mut brep,
        inner_index,
        vec![inner_loop],
        NaturalDomain::new([0.0, TAU], [0.0, height]),
        true,
    );
    for (z, normal) in [(0.0, -Vec3::Z), (height, Vec3::Z)] {
        let plane = add_plane_surface(&mut brep, point(0.0, 0.0, z), normal, Vec3::X);
        let outer_loop = plane_circle_loop(&mut brep, [0.0, 0.0], outer, LoopKind::Outer);
        let inner_loop = plane_circle_loop(&mut brep, [0.0, 0.0], inner, LoopKind::Inner);
        add_face_with_domain(
            &mut brep,
            plane,
            vec![outer_loop, inner_loop],
            NaturalDomain::new([-outer, outer], [-outer, outer]),
            false,
        );
    }
    finish_solid(&mut brep, vec![vec![0, 1, 2, 3]]);
    brep
}

/// 长方体（6 个平面面）。`inward=true` 时法向指向盒心，用于空腔壳。
fn add_box_faces(brep: &mut Brep, minimum: Point3, maximum: Point3, inward: bool) -> Vec<usize> {
    let (x0, y0, z0) = (minimum.x, minimum.y, minimum.z);
    let (x1, y1, z1) = (maximum.x, maximum.y, maximum.z);
    // (外法向, 平面 x 轴, 外环 4 点)，逆时针从外侧看。
    let definitions = [
        (
            -Vec3::X,
            Vec3::Y,
            [
                point(x0, y0, z0),
                point(x0, y1, z0),
                point(x0, y1, z1),
                point(x0, y0, z1),
            ],
        ),
        (
            Vec3::X,
            Vec3::Y,
            [
                point(x1, y0, z0),
                point(x1, y1, z0),
                point(x1, y1, z1),
                point(x1, y0, z1),
            ],
        ),
        (
            -Vec3::Y,
            Vec3::Z,
            [
                point(x0, y0, z0),
                point(x1, y0, z0),
                point(x1, y0, z1),
                point(x0, y0, z1),
            ],
        ),
        (
            Vec3::Y,
            Vec3::Z,
            [
                point(x0, y1, z0),
                point(x1, y1, z0),
                point(x1, y1, z1),
                point(x0, y1, z1),
            ],
        ),
        (
            -Vec3::Z,
            Vec3::X,
            [
                point(x0, y0, z0),
                point(x1, y0, z0),
                point(x1, y1, z0),
                point(x0, y1, z0),
            ],
        ),
        (
            Vec3::Z,
            Vec3::X,
            [
                point(x0, y0, z1),
                point(x1, y0, z1),
                point(x1, y1, z1),
                point(x0, y1, z1),
            ],
        ),
    ];
    let mut faces = Vec::with_capacity(6);
    for (normal, x_axis, points) in definitions {
        let normal = if inward { -normal } else { normal };
        let origin = points[0];
        let plane = add_plane_surface(brep, origin, normal, x_axis);
        let loop_index = plane_polygon_loop(brep, origin, normal, x_axis, &points, LoopKind::Outer);
        let domain = NaturalDomain::new([-1.0, 1.0], [-1.0, 1.0]);
        faces.push(add_face_with_domain(
            brep,
            plane,
            vec![loop_index],
            domain,
            false,
        ));
    }
    faces
}

/// 带竖直圆柱通孔的长方体：6 个平面面 + 1 张反向圆柱孔壁。
fn box_with_hole_brep(width: f64, depth: f64, height: f64, radius: f64) -> Brep {
    let mut brep = Brep::new(1e-9);
    let (cx, cy) = (width / 2.0, depth / 2.0);
    // 顶/底：外环方形 + 内环圆孔。
    for (z, normal) in [(height, Vec3::Z), (0.0, -Vec3::Z)] {
        let origin = point(0.0, 0.0, z);
        let plane = add_plane_surface(&mut brep, origin, normal, Vec3::X);
        let square = [
            point(0.0, 0.0, z),
            point(width, 0.0, z),
            point(width, depth, z),
            point(0.0, depth, z),
        ];
        let outer =
            plane_polygon_loop(&mut brep, origin, normal, Vec3::X, &square, LoopKind::Outer);
        // 平面 UV 的 y 轴 = normal × xAxis；孔心在 UV 里的坐标要按同一基换算。
        let y_axis = normal.normalized().expect("法向").cross(Vec3::X);
        let center_uv = [
            (point(cx, cy, z) - origin).dot(Vec3::X),
            (point(cx, cy, z) - origin).dot(y_axis),
        ];
        let hole = plane_circle_loop(&mut brep, center_uv, radius, LoopKind::Inner);
        add_face_with_domain(
            &mut brep,
            plane,
            vec![outer, hole],
            NaturalDomain::new([0.0, width], [0.0, depth]),
            false,
        );
    }
    // 4 个侧面。
    let sides = [
        (
            point(0.0, 0.0, 0.0),
            -Vec3::X,
            Vec3::Y,
            [
                point(0.0, 0.0, 0.0),
                point(0.0, depth, 0.0),
                point(0.0, depth, height),
                point(0.0, 0.0, height),
            ],
        ),
        (
            point(width, 0.0, 0.0),
            Vec3::X,
            Vec3::Y,
            [
                point(width, 0.0, 0.0),
                point(width, depth, 0.0),
                point(width, depth, height),
                point(width, 0.0, height),
            ],
        ),
        (
            point(0.0, 0.0, 0.0),
            -Vec3::Y,
            Vec3::Z,
            [
                point(0.0, 0.0, 0.0),
                point(width, 0.0, 0.0),
                point(width, 0.0, height),
                point(0.0, 0.0, height),
            ],
        ),
        (
            point(0.0, depth, 0.0),
            Vec3::Y,
            Vec3::Z,
            [
                point(0.0, depth, 0.0),
                point(width, depth, 0.0),
                point(width, depth, height),
                point(0.0, depth, height),
            ],
        ),
    ];
    for (origin, normal, x_axis, points) in sides {
        let plane = add_plane_surface(&mut brep, origin, normal, x_axis);
        let loop_index =
            plane_polygon_loop(&mut brep, origin, normal, x_axis, &points, LoopKind::Outer);
        add_face_with_domain(
            &mut brep,
            plane,
            vec![loop_index],
            NaturalDomain::new([0.0, 1.0], [0.0, 1.0]),
            false,
        );
    }
    // 孔壁：圆柱参数法向朝外，孔壁外法向朝轴线 → reversed。
    let wall_index = brep.surfaces.len();
    brep.surfaces.push(Surface::Cylinder(CylinderSurface {
        origin: point(cx, cy, 0.0),
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius,
    }));
    let wall_loop = uv_rectangle_loop(&mut brep, [0.0, TAU], [0.0, height]);
    add_face_with_domain(
        &mut brep,
        wall_index,
        vec![wall_loop],
        NaturalDomain::new([0.0, TAU], [0.0, height]),
        true,
    );
    finish_solid(&mut brep, vec![vec![0, 1, 2, 3, 4, 5, 6]]);
    brep
}

/* ───────────────────────── 复刻 M5.2 参考积分 ───────────────────────── */

#[allow(clippy::excessive_precision)]
const GAUSS8: [(f64, f64); 8] = [
    (-0.960_289_856_497_536_3, 0.101_228_536_290_376_3),
    (-0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
    (-0.525_532_409_916_329_0, 0.313_706_645_877_887_3),
    (-0.183_434_642_495_649_8, 0.362_683_783_378_362_0),
    (0.183_434_642_495_649_8, 0.362_683_783_378_362_0),
    (0.525_532_409_916_329_0, 0.313_706_645_877_887_3),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
    (0.960_289_856_497_536_3, 0.101_228_536_290_376_3),
];

fn signed_uv_area(points: &[[f64; 2]]) -> f64 {
    let mut area = 0.0;
    for index in 0..points.len() {
        let next = (index + 1) % points.len();
        area += points[index][0] * points[next][1] - points[next][0] * points[index][1];
    }
    0.5 * area
}

/// 复刻 `geom_adv::solid_volume_analytic`（M5.2）的口径：
/// - 非平面面片：8×8 固定 Gauss 在**记录自然域矩形**上积分；
/// - 朝向：`Face.reversed` × 外环 UV 有符号面积（取不到环时只用 reversed）；
/// - 平面面片：`face_area` × 环符号 × 高度 / 3；
/// - 参考点：M5.2 用已用顶点平均，fixture 无顶点时取原点。
fn m52_reference_volume(brep: &Brep, tolerance: f64) -> f64 {
    let reference = Point3::ORIGIN;
    let chord_tolerance = (tolerance * 1e-3).max(1e-6);
    let mut total = 0.0;
    for face_index in 0..brep.faces.len() {
        let face = &brep.faces[face_index];
        let surface = &brep.surfaces[face.surface];
        let orientation = if face.reversed { -1.0 } else { 1.0 };
        if let Surface::Plane(plane) = surface {
            let loops = geom_ops::face_uv_loops(brep, face_index, chord_tolerance)
                .expect("参考积分需要平的 UV 环");
            let outer = loops
                .iter()
                .find(|loop_| loop_.kind == LoopKind::Outer)
                .expect("参考积分需要 outer 环");
            let sign = orientation * signed_uv_area(&outer.points).signum();
            let area = geom_ops::face_area(brep, face_index, tolerance).expect("平面面积");
            let height = (plane.origin - reference).dot(plane.normal);
            total += sign * area * height / 3.0;
            continue;
        }
        let domain = brep
            .face_natural_domain(face_index)
            .expect("参考积分需要记录自然域");
        let mut sign = orientation;
        if let Ok(loops) = geom_ops::face_uv_loops(brep, face_index, chord_tolerance) {
            if let Some(outer) = loops.iter().find(|loop_| loop_.kind == LoopKind::Outer) {
                let signed = signed_uv_area(&outer.points);
                if signed.abs() > tolerance * tolerance {
                    sign = orientation * signed.signum();
                }
            }
        }
        let u_mid = 0.5 * (domain.u[0] + domain.u[1]);
        let u_half = 0.5 * (domain.u[1] - domain.u[0]);
        let v_mid = 0.5 * (domain.v[0] + domain.v[1]);
        let v_half = 0.5 * (domain.v[1] - domain.v[0]);
        let mut integral = 0.0;
        for (u_node, u_weight) in GAUSS8 {
            let u = u_mid + u_half * u_node;
            for (v_node, v_weight) in GAUSS8 {
                let v = v_mid + v_half * v_node;
                let partials = geom_nurbs::surface_derivatives(surface, u, v).expect("曲面偏导");
                let normal = partials.du.cross(partials.dv);
                integral += (partials.point - reference).dot(normal)
                    * u_weight
                    * v_weight
                    * u_half
                    * v_half;
            }
        }
        total += sign * integral / 3.0;
    }
    total.abs()
}

/* ───────────────────────── 测试 ───────────────────────── */

#[test]
fn sphere_volume_and_area_match_analytic_values() {
    let radius = 1.5;
    let brep = sphere_brep(radius);
    assert_structured(&brep);
    assert_close(
        solid_volume(&brep, 1e-10).expect("球体积"),
        4.0 / 3.0 * PI * radius.powi(3),
        1e-9,
        "球体积",
    );
    assert_close(
        solid_area(&brep, 1e-10).expect("球面积"),
        4.0 * PI * radius * radius,
        1e-9,
        "球面积",
    );
}

#[test]
fn sphere_seam_edge_representation_uses_recorded_natural_domain() {
    let radius = 0.75;
    let brep = sphere_seam_brep(radius);
    // 接缝环 fixture 的 loop 不是几何边界，validate 仍只看拓扑引用。
    assert_close(
        solid_volume(&brep, 1e-10).expect("接缝球体积"),
        4.0 / 3.0 * PI * radius.powi(3),
        1e-9,
        "接缝球体积",
    );
    assert_close(
        solid_area(&brep, 1e-10).expect("接缝球面积"),
        4.0 * PI * radius * radius,
        1e-9,
        "接缝球面积",
    );
}

#[test]
fn sphere_3d_seam_edge_representation_matches_analytic_values() {
    // 真实 adv 形态：接缝环来自 3D 圆弧，UV 由曲面向曲面投影得到。
    let radius = 0.9;
    let brep = sphere_seam_3d_brep(radius);
    assert_close(
        solid_volume(&brep, 1e-10).expect("3D 接缝球体积"),
        4.0 / 3.0 * PI * radius.powi(3),
        1e-9,
        "3D 接缝球体积",
    );
    assert_close(
        solid_area(&brep, 1e-10).expect("3D 接缝球面积"),
        4.0 * PI * radius * radius,
        1e-9,
        "3D 接缝球面积",
    );
}

#[test]
fn cone_volume_and_area_match_analytic_values() {
    let (radius, height): (f64, f64) = (1.25, 3.0);
    let slant = (radius * radius + height * height).sqrt();
    let brep = cone_brep(radius, height);
    assert_structured(&brep);
    assert_close(
        solid_volume(&brep, 1e-10).expect("圆锥体积"),
        PI * radius * radius * height / 3.0,
        1e-9,
        "圆锥体积",
    );
    assert_close(
        solid_area(&brep, 1e-10).expect("圆锥面积"),
        PI * radius * slant + PI * radius * radius,
        1e-9,
        "圆锥面积",
    );
}

#[test]
fn torus_volume_and_area_match_analytic_values() {
    let (major, minor) = (2.5, 0.6);
    let brep = torus_brep(major, minor);
    assert_structured(&brep);
    assert_close(
        solid_volume(&brep, 1e-10).expect("圆环体积"),
        2.0 * PI * PI * major * minor * minor,
        1e-9,
        "圆环体积",
    );
    assert_close(
        solid_area(&brep, 1e-10).expect("圆环面积"),
        4.0 * PI * PI * major * minor,
        1e-9,
        "圆环面积",
    );
}

#[test]
fn analytic_cylinder_volume_and_area_match_analytic_values() {
    let (radius, height) = (1.1, 2.2);
    let brep = cylinder_brep(radius, height);
    assert_structured(&brep);
    assert_close(
        solid_volume(&brep, 1e-10).expect("圆柱体积"),
        PI * radius * radius * height,
        1e-9,
        "圆柱体积",
    );
    assert_close(
        solid_area(&brep, 1e-10).expect("圆柱面积"),
        2.0 * PI * radius * height + 2.0 * PI * radius * radius,
        1e-9,
        "圆柱面积",
    );
}

#[test]
fn hollow_cylinder_volume_and_area() {
    let (outer, inner, height) = (1.4, 0.7, 2.0);
    let brep = hollow_cylinder_brep(outer, inner, height);
    assert_structured(&brep);
    assert_close(
        solid_volume(&brep, 1e-10).expect("空心圆柱体积"),
        PI * (outer * outer - inner * inner) * height,
        1e-9,
        "空心圆柱体积",
    );
    let expected_area = 2.0 * PI * outer * height
        + 2.0 * PI * inner * height
        + 2.0 * PI * (outer * outer - inner * inner);
    assert_close(
        solid_area(&brep, 1e-10).expect("空心圆柱面积"),
        expected_area,
        1e-9,
        "空心圆柱面积",
    );
}

#[test]
fn box_with_cylindrical_hole_volume_and_area() {
    let (width, depth, height, radius) = (4.0, 3.0, 2.0, 0.5);
    let brep = box_with_hole_brep(width, depth, height, radius);
    assert_structured(&brep);
    assert_close(
        solid_volume(&brep, 1e-10).expect("带孔盒体积"),
        width * depth * height - PI * radius * radius * height,
        1e-9,
        "带孔盒体积",
    );
    let expected_area = 2.0 * width * depth + 2.0 * (width + depth) * height
        - 2.0 * PI * radius * radius
        + 2.0 * PI * radius * height;
    assert_close(
        solid_area(&brep, 1e-10).expect("带孔盒面积"),
        expected_area,
        1e-9,
        "带孔盒面积",
    );
}

#[test]
fn multi_shell_box_with_cavity_volume_and_area() {
    let mut brep = Brep::new(1e-9);
    let outer_faces = add_box_faces(
        &mut brep,
        point(0.0, 0.0, 0.0),
        point(10.0, 10.0, 10.0),
        false,
    );
    let inner_faces = add_box_faces(&mut brep, point(4.0, 4.0, 4.0), point(6.0, 6.0, 6.0), true);
    finish_solid(&mut brep, vec![outer_faces, inner_faces]);
    assert_structured(&brep);
    assert_close(
        solid_volume(&brep, 1e-10).expect("多壳体积"),
        1000.0 - 8.0,
        1e-9,
        "多壳体积",
    );
    assert_close(
        solid_area(&brep, 1e-10).expect("多壳面积"),
        600.0 + 24.0,
        1e-9,
        "多壳面积",
    );
}

#[test]
fn concave_l_extrude_volume_and_area() {
    // L 形截面 [0,3]×[0,1] ∪ [0,1]×[1,3]，面积 5、周长 12，拉伸高 2。
    let profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(3.0, 0.0, 0.0),
            point(3.0, 1.0, 0.0),
            point(1.0, 1.0, 0.0),
            point(1.0, 3.0, 0.0),
            point(0.0, 3.0, 0.0),
        ],
        closed: true,
    });
    let brep = extrude_solid(&profile, Vec3::new(0.0, 0.0, 2.0)).expect("L 形拉伸");
    assert_close(
        solid_volume(&brep, 1e-9).expect("L 形体积"),
        10.0,
        1e-9,
        "L 形体积",
    );
    assert_close(
        solid_area(&brep, 1e-9).expect("L 形面积"),
        34.0,
        1e-9,
        "L 形面积",
    );
}

#[test]
fn reversed_analytic_face_orientation_cancels_with_loop_direction() {
    // 把南半球的环方向与 reversed 同时取反：物理外法向不变，体积必须不变。
    let mut brep = sphere_brep(1.2);
    let before = solid_volume(&brep, 1e-10).expect("初始球体积");
    // sphere_brep 先加北半球（face 0），再加南半球（face 1）。
    let south = 1usize;
    for loop_index in brep.faces[south].loops.clone() {
        for trim_index in brep.loops[loop_index].trims.clone() {
            if let Some(curve_index) = brep.trims[trim_index].curve_2d {
                if let Curve::Line(line) = &mut brep.curves[curve_index] {
                    line.reversed = !line.reversed;
                }
            }
        }
    }
    brep.faces[south].reversed = true;
    let after = solid_volume(&brep, 1e-10).expect("环反向后的球体积");
    assert_close(after, before, 1e-9, "reversed + 环反向体积不变");
}

#[test]
fn m52_reference_integrator_cross_checks_all_analytic_fixtures() {
    // 参考口径 = M5.2 的**固定 8×8** Gauss：对球/锥/圆柱这类被积函数在参数
    // 方向低阶的曲面足够精确；整圈圆环的被积函数含 `cos²v`（完整 2π 周期），
    // 固定 8 点 Gauss 只到 1.2e-6，这本身就是 M5.2 helper 在高频周期方向上的
    // 已知局限。因此圆环用它的自身误差量级对拍，其余面片用 1e-10。
    let fixtures: Vec<(&str, Brep, f64)> = vec![
        ("sphere", sphere_brep(1.5), 1e-10),
        ("sphere-seam", sphere_seam_brep(0.75), 1e-10),
        ("sphere-seam-3d", sphere_seam_3d_brep(0.9), 1e-10),
        ("cone", cone_brep(1.25, 3.0), 1e-10),
        ("torus", torus_brep(2.5, 0.6), 2e-6),
        ("cylinder", cylinder_brep(1.1, 2.2), 1e-10),
        (
            "hollow-cylinder",
            hollow_cylinder_brep(1.4, 0.7, 2.0),
            1e-10,
        ),
        (
            "box-with-hole",
            box_with_hole_brep(4.0, 3.0, 2.0, 0.5),
            1e-10,
        ),
    ];
    for (label, brep, tolerance) in fixtures {
        let got = solid_volume(&brep, 1e-10).expect("统一 API 体积");
        let reference = m52_reference_volume(&brep, 1e-10);
        assert_close_relative(got, reference, tolerance, label);
    }
}

#[test]
fn torus_analytic_value_beats_fixed_gauss_reference() {
    // 交叉对拍的补充：几何值本身必须到 1e-9；M5.2 固定 8×8 在整圈圆环上
    // 仍有 ~1e-6 偏差——统一 API 的 8×8→16×16 自适应必须比它更准。
    let (major, minor) = (2.5, 0.6);
    let brep = torus_brep(major, minor);
    let analytic = 2.0 * PI * PI * major * minor * minor;
    let got = solid_volume(&brep, 1e-10).expect("圆环体积");
    assert_close(got, analytic, 1e-9, "圆环解析体积");
    let reference = m52_reference_volume(&brep, 1e-10);
    assert!(
        (reference - analytic).abs() > 1e-7,
        "M5.2 固定 8×8 参考值应体现高频方向误差（实际 {reference} vs 解析 {analytic}）"
    );
}
