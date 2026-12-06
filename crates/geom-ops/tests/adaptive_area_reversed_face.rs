//! F1/F2 回归：`Face.reversed` 参与体积定号 + 非平面曲面面积自适应求积。
//!
//! F1：`solid_volume` 的 `face_orientation_sign` 过去只按 UV 环方向定号，没有
//! 合并 ON_Brep 的 `m_bRev`（中性层 `Face.reversed`）。真实 3DM 数据里
//! prism/nurbs-prism 的端盖就是 `m_bRev=true`，导致端盖符号取反、体积恒为
//! 参考值的 2/3（见 `docs/openurbs-validation.md`）。
//!
//! F2：`face_area` 对非平面曲面过去是固定 7 点 Dunavant，对四边形球这类高曲率
//! 有理二次面留下 1.2e-3 的系统误差；现在矩形 UV 单元走 8×8 张量 Gauss 的 h
//! 自适应细分，非矩形单元走 7 点 vs 4×7 点的三角形自适应。

use std::f64::consts::TAU;

use geom_core::brep::{Brep, Face, FaceAttributes, Loop, LoopKind, NaturalDomain, Trim};
use geom_core::curve::{Curve, LineCurve, PolylineCurve};
use geom_core::{NurbsSurface, Point3, Surface, Vec3};
use geom_ops::{extrude_solid, face_area, solid_volume};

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

/* ───────────────────────── F1：反向面定号 ───────────────────────── */

/// 4×3×2 长方体（拉伸实体：两块平面端盖 + 一张拉伸侧曲面）。
fn box_brep() -> Brep {
    let profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(4.0, 0.0, 0.0),
            point(4.0, 3.0, 0.0),
            point(0.0, 3.0, 0.0),
        ],
        closed: true,
    });
    extrude_solid(&profile, Vec3::new(0.0, 0.0, 2.0)).expect("拉伸长方体")
}

#[test]
fn reversed_planar_cap_orientation_is_merged_into_volume() {
    let mut brep = box_brep();
    let before = solid_volume(&brep, 1e-9).expect("初始体积");
    assert_close(before, 24.0, 1e-12, "初始长方体体积");

    // 模拟 ON_Brep：把底面曲面法向翻成“朝实体内部”，同时把面标记为 reversed
    // （m_bRev=true）。物理外法向不变，体积必须不变；只按 UV 环定号的旧实现会
    // 把该端盖的贡献取反，体积从 24 变成 16。
    let cap = brep
        .faces
        .iter()
        .position(|face| {
            matches!(
                &brep.surfaces[face.surface],
                Surface::Plane(plane) if plane.normal.cross(Vec3::Z).length() <= 1e-12
            )
        })
        .expect("长方体必须有平面端盖");
    let surface_index = brep.faces[cap].surface;
    let Surface::Plane(plane) = &mut brep.surfaces[surface_index] else {
        unreachable!("上面已经匹配平面");
    };
    plane.normal = -plane.normal;
    brep.faces[cap].reversed = true;

    let after = solid_volume(&brep, 1e-9).expect("反转面之后体积");
    assert_close(after, before, 1e-12, "reversed 端盖体积");
}

#[test]
fn reversed_curved_face_orientation_is_merged_into_volume() {
    let mut brep = box_brep();
    let before = solid_volume(&brep, 1e-9).expect("初始体积");

    // 找拉伸侧曲面（Extrusion），把它的 UV 环方向取反并置 reversed=true：
    // 环符号与 reversed 相互抵消，外法向不变 → 体积不变。
    let curved = brep
        .faces
        .iter()
        .position(|face| matches!(&brep.surfaces[face.surface], Surface::Extrusion(_)))
        .expect("拉伸实体必须有侧曲面");
    for loop_index in brep.faces[curved].loops.clone() {
        for trim_index in brep.loops[loop_index].trims.clone() {
            if let Some(curve_index) = brep.trims[trim_index].curve_2d {
                if let Curve::Line(line) = &mut brep.curves[curve_index] {
                    line.reversed = !line.reversed;
                } else if let Curve::Polyline(polyline) = &mut brep.curves[curve_index] {
                    polyline.reversed = !polyline.reversed;
                } else {
                    panic!("拉伸侧面的 pcurve 应为 Line/Polyline");
                }
            }
        }
    }
    brep.faces[curved].reversed = true;

    let after = solid_volume(&brep, 1e-9).expect("反转曲面之后体积");
    assert_close(after, before, 1e-12, "reversed 侧曲面体积");
}

/* ───────────────────────── F2：自适应面积 ───────────────────────── */

/// 单面 Brep：一个曲面 + 参数矩形外环（4 条 UV 直线 pcurve）。
fn single_face_rectangle(surface: Surface, u: [f64; 2], v: [f64; 2]) -> Brep {
    let mut brep = Brep::new(1e-9);
    brep.surfaces.push(surface);
    let corners = [[u[0], v[0]], [u[1], v[0]], [u[1], v[1]], [u[0], v[1]]];
    let mut trims = Vec::new();
    for index in 0..4 {
        let start = corners[index];
        let end = corners[(index + 1) % 4];
        let curve_index = brep.curves.len();
        brep.curves.push(Curve::Line(LineCurve {
            reversed: false,
            start: point(start[0], start[1], 0.0),
            end: point(end[0], end[1], 0.0),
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
        trims.push(trim_index);
    }
    let loop_index = 0;
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims,
    });
    brep.faces.push(Face {
        surface: 0,
        loops: vec![loop_index],
        reversed: false,
    });
    brep.face_attributes.push(FaceAttributes {
        natural_domain: Some(NaturalDomain::new(u, v)),
        trim_history: None,
    });
    brep
}

/// geom-fuzz `quad-sphere` 的第一张有理二次 NURBS 面片（3×3 控制点）。
///
/// 高曲率、非多项式被积函数，固定 7 点 Dunavant 在这类面上有 1e-3 量级误差。
fn quad_sphere_patch() -> (Surface, [f64; 2]) {
    let domain = [0.0, 5.986_365_360_517_593];
    let surface = NurbsSurface {
        degree_u: 2,
        degree_v: 2,
        knots_u: vec![
            domain[0], domain[0], domain[0], domain[1], domain[1], domain[1],
        ],
        knots_v: vec![
            domain[0], domain[0], domain[0], domain[1], domain[1], domain[1],
        ],
        control_points: vec![
            vec![
                point(
                    1.316_205_668_695_46,
                    -8.067_828_932_243_415,
                    5.636_272_818_151_413,
                ),
                point(
                    -0.336_322_418_739_878_3,
                    -3.765_355_044_631_708,
                    6.012_997_332_223_921,
                ),
                point(
                    1.316_205_668_695_46,
                    -1.155_369_627_518_848_8,
                    5.636_272_818_151_413,
                ),
            ],
            vec![
                point(
                    3.896_677_122_342_362_4,
                    -7.998_354_585_713_949,
                    6.012_997_332_223_921,
                ),
                point(
                    2.233_311_073_254_533_6,
                    -2.158_046_163_921_296_7,
                    7.661_386_691_762_702_5,
                ),
                point(
                    3.896_677_122_342_362_4,
                    0.467_644_496_450_532_63,
                    6.012_997_332_223_921,
                ),
            ],
            vec![
                point(
                    8.228_664_973_420_027,
                    -8.067_828_932_243_415,
                    5.636_272_818_151_413,
                ),
                point(
                    8.129_676_663_424_604,
                    -3.765_355_044_631_708,
                    6.012_997_332_223_921,
                ),
                point(
                    8.228_664_973_420_027,
                    -1.155_369_627_518_848_8,
                    5.636_272_818_151_413,
                ),
            ],
        ],
        weights: vec![
            vec![1.0, 0.816_496_580_927_726, 1.0],
            vec![
                0.816_496_580_927_726,
                0.467_960_469_448_447_4,
                0.816_496_580_927_726,
            ],
            vec![1.0, 0.816_496_580_927_726, 1.0],
        ],
        rational: true,
        periodic_u: false,
        periodic_v: false,
    };
    (Surface::Nurbs(surface), domain)
}

#[test]
fn adaptive_area_matches_independent_integrator_on_curved_nurbs_patch() {
    let (surface, domain) = quad_sphere_patch();
    let brep = single_face_rectangle(surface.clone(), domain, domain);
    // 独立口径：geom_nurbs::area 用 4×4 vs 8×8 的两个张量 Gauss 自适应积分。
    let expected =
        geom_nurbs::area(&surface, Some(domain), Some(domain), 1e-13).expect("独立面积积分");
    let got = face_area(&brep, 0, 1e-9).expect("face_area");
    let relative = (got - expected).abs() / expected.abs();
    assert!(
        relative <= 1e-8,
        "face_area 相对误差 {relative:.3e} 超过 1e-8（实测 {got}，参考 {expected}）"
    );
}

#[test]
fn adaptive_area_tightens_with_tolerance() {
    let (surface, domain) = quad_sphere_patch();
    let brep = single_face_rectangle(surface.clone(), domain, domain);
    let reference =
        geom_nurbs::area(&surface, Some(domain), Some(domain), 1e-10).expect("独立面积积分");
    let loose = face_area(&brep, 0, 1e-6).expect("粗容差 face_area");
    let tight = face_area(&brep, 0, 1e-9).expect("紧容差 face_area");
    assert!(
        (loose - reference).abs() / reference.abs() <= 1e-5,
        "粗容差面积误差过大：{} vs {}",
        loose,
        reference
    );
    let tight_relative = (tight - reference).abs() / reference.abs();
    assert!(
        tight_relative <= 1e-8,
        "紧容差面积相对误差 {tight_relative:.3e} 超过 1e-8（{tight} vs {reference}）"
    );
}

#[test]
fn triangular_uv_loop_uses_triangle_adaptive_path() {
    // 双线性 NURBS（平面）上的三角形 UV 环：非矩形单元必须走三角形自适应路径。
    let surface = Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![point(0.0, 0.0, 0.0), point(0.0, 1.0, 0.0)],
            vec![point(1.0, 0.0, 0.0), point(1.0, 1.0, 0.0)],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    });
    let mut brep = Brep::new(1e-9);
    brep.surfaces.push(surface);
    let corners = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]];
    let mut trims = Vec::new();
    for index in 0..3 {
        let start = corners[index];
        let end = corners[(index + 1) % 3];
        let curve_index = brep.curves.len();
        brep.curves.push(Curve::Line(LineCurve {
            reversed: false,
            start: point(start[0], start[1], 0.0),
            end: point(end[0], end[1], 0.0),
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
        trims.push(trim_index);
    }
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims,
    });
    brep.faces.push(Face {
        surface: 0,
        loops: vec![0],
        reversed: false,
    });
    let area = face_area(&brep, 0, 1e-9).expect("三角形面面积");
    assert_close(area, 0.5, 1e-12, "三角形 UV 环面积");
}

#[test]
fn full_revolution_surface_area_uses_adaptive_rectangle_path() {
    // 半径 1 的四分之一圆弧绕 z 轴整周 → 半球面，解析面积 2π。
    let profile = Curve::Arc(geom_core::ArcCurve {
        reversed: false,
        center: point(0.0, 0.0, 0.0),
        radius: 1.0,
        normal: Vec3::Y,
        x_axis: Vec3::Z,
        start_angle: 0.0,
        end_angle: std::f64::consts::FRAC_PI_2,
    });
    let brep =
        geom_ops::revolve_surface(&profile, point(0.0, 0.0, 0.0), Vec3::Z, TAU).expect("半球面");
    let area = face_area(&brep, 0, 1e-9).expect("半球面积");
    assert_close(area, 2.0 * std::f64::consts::PI, 1e-9, "半球面积 2π");
}
