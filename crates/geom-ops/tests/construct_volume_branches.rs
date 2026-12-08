//! 覆盖率补测：`geom-ops::construct` 的曲线类型覆盖、错误分支、loft 重采样
//! 与体积/面积质量属性错误路径。
//!
//! 精度断言一律对解析值；拓扑结果跑 `Brep::validate` + 裸边检查。

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use geom_core::brep::{Brep, Face, Loop, LoopKind, Shell, Trim};
use geom_core::curve::{
    ArcCurve, Curve, EllipseCurve, LineCurve, NurbsCurve, PolyCurve, PolylineCurve,
};
use geom_core::surface::{ExtrusionSurface, PlaneSurface};
use geom_core::{Point3, Surface, Vec3};

use geom_ops::{
    edge_trim_counts, extrude_solid, extrude_surface, loft_solid, loft_solid_with_options,
    loft_surface, loft_surface_with_options, naked_edges, revolve_solid, revolve_surface,
    solid_area, solid_volume, LoftOptions,
};

/* ───────────────────────── 构造器 ───────────────────────── */

fn polyline3(points: Vec<[f64; 3]>, closed: bool) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points: points
            .into_iter()
            .map(|point| Point3::new(point[0], point[1], point[2]))
            .collect(),
        closed,
    })
}

fn rect_xy(width: f64, height: f64, z: f64) -> Curve {
    polyline3(
        vec![
            [0.0, 0.0, z],
            [width, 0.0, z],
            [width, height, z],
            [0.0, height, z],
        ],
        true,
    )
}

fn rect_xz(radius: f64, height: f64) -> Curve {
    polyline3(
        vec![
            [0.0, 0.0, 0.0],
            [radius, 0.0, 0.0],
            [radius, 0.0, height],
            [0.0, 0.0, height],
        ],
        true,
    )
}

fn arc_xz(center: [f64; 3], radius: f64, start: f64, end: f64) -> Curve {
    // normal = Y，x_axis = X：弧度角在 xz 平面内（y_axis = Y×X = -Z）。
    Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::new(center[0], center[1], center[2]),
        radius,
        normal: Vec3::Y,
        x_axis: Vec3::X,
        start_angle: start,
        end_angle: end,
    })
}

fn ellipse_xz(center: [f64; 3], major: f64, minor: f64) -> Curve {
    Curve::Ellipse(EllipseCurve {
        reversed: false,
        center: Point3::new(center[0], center[1], center[2]),
        normal: Vec3::Y,
        x_axis: Vec3::X,
        major_radius: major,
        minor_radius: minor,
        start_angle: 0.0,
        end_angle: TAU,
    })
}

fn circle_xy(center: [f64; 3], radius: f64) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::new(center[0], center[1], center[2]),
        radius,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    })
}

fn bezier_xz() -> Curve {
    Curve::Nurbs(NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.5, 0.0, 1.0),
            Point3::new(1.0, 0.0, 2.0),
        ],
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    })
}

fn assert_watertight(brep: &Brep) {
    brep.validate().expect("Brep::validate 必须通过");
    assert!(
        naked_edges(brep).is_empty(),
        "裸边 = {:?}",
        naked_edges(brep)
    );
    assert!(edge_trim_counts(brep).iter().all(|count| *count == 2));
    assert!(brep.flags.closed && brep.flags.solid);
    assert!(brep.shells.iter().all(|shell| shell.closed));
}

/* ───────────────────────── extrude：曲线类型 ───────────────────────── */

#[test]
fn extrude_translates_arc_ellipse_and_nurbs_profiles() {
    // Arc 轮廓（半圆）：只构造开放曲面，覆盖 translate_curve 的 Arc 分支。
    let arc = arc_xz([0.0, 0.0, 0.0], 1.0, 0.0, FRAC_PI_2);
    let brep = extrude_surface(&arc, Vec3::new(0.0, 0.0, 1.0)).expect("弧拉伸曲面");
    brep.validate().expect("弧拉伸曲面拓扑有效");
    assert!(!brep.flags.solid);

    // Ellipse 轮廓：覆盖 translate_curve 的 Ellipse 分支。
    let ellipse = ellipse_xz([1.0, 0.0, 0.0], 1.0, 0.5);
    let brep = extrude_surface(&ellipse, Vec3::new(0.0, 0.0, 1.0)).expect("椭圆拉伸曲面");
    brep.validate().expect("椭圆拉伸曲面拓扑有效");

    // NURBS 轮廓：覆盖 translate_curve 的 Nurbs 分支。
    let brep = extrude_surface(&bezier_xz(), Vec3::new(0.0, 0.0, 1.0)).expect("NURBS 拉伸曲面");
    brep.validate().expect("NURBS 拉伸曲面拓扑有效");
}

#[test]
fn extrude_solid_with_polycurve_profile_covers_translate_polycurve() {
    // 用 PolyCurve（4 条直线）作闭合轮廓：封盖需要平移 PolyCurve。
    let profile = Curve::PolyCurve(
        PolyCurve::new(
            vec![
                Curve::Line(LineCurve {
                    reversed: false,
                    start: Point3::new(0.0, 0.0, 0.0),
                    end: Point3::new(2.0, 0.0, 0.0),
                }),
                Curve::Line(LineCurve {
                    reversed: false,
                    start: Point3::new(2.0, 0.0, 0.0),
                    end: Point3::new(2.0, 3.0, 0.0),
                }),
                Curve::Line(LineCurve {
                    reversed: false,
                    start: Point3::new(2.0, 3.0, 0.0),
                    end: Point3::new(0.0, 3.0, 0.0),
                }),
                Curve::Line(LineCurve {
                    reversed: false,
                    start: Point3::new(0.0, 3.0, 0.0),
                    end: Point3::new(0.0, 0.0, 0.0),
                }),
            ],
            Vec::new(),
        )
        .expect("PolyCurve 构造"),
    );
    let brep = extrude_solid(&profile, Vec3::new(0.0, 0.0, 2.0)).expect("PolyCurve 拉伸实体");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-9).unwrap();
    assert!((volume - 12.0).abs() < 1e-7, "volume = {volume}");
}

#[test]
fn extrude_error_paths() {
    // 非有限拉伸向量。
    for vector in [
        Vec3::new(f64::NAN, 0.0, 0.0),
        Vec3::new(0.0, f64::INFINITY, 0.0),
    ] {
        let error = extrude_solid(&rect_xy(1.0, 1.0, 0.0), vector).unwrap_err();
        assert_eq!(error.code, "extrude.vector", "vector = {vector:?}");
    }

    // 非平面闭合轮廓。
    let non_planar = polyline3(
        vec![
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 1.0, 0.5],
            [0.0, 1.0, 0.0],
        ],
        true,
    );
    let error = extrude_solid(&non_planar, Vec3::new(0.0, 0.0, 1.0)).unwrap_err();
    assert!(
        error.code == "profile.non-planar" || error.code == "profile.self-intersection",
        "实际 {}: {}",
        error.code,
        error.message
    );

    // 共线轮廓：拟合平面失败。
    let collinear = polyline3(
        vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]],
        true,
    );
    let error = extrude_solid(&collinear, Vec3::new(0.0, 0.0, 1.0)).unwrap_err();
    assert_eq!(error.code, "profile.degenerate");

    // 开放轮廓：实体要求闭合。
    let open = polyline3(vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], false);
    let error = extrude_solid(&open, Vec3::new(0.0, 0.0, 1.0)).unwrap_err();
    assert_eq!(error.code, "extrude.open-profile");
}

/* ───────────────────────── revolve：曲线类型 / 错误 ───────────────────────── */

#[test]
fn revolve_rotates_arc_ellipse_nurbs_and_polycurve_profiles() {
    // Arc 轮廓（xz 平面）：覆盖 rotate_curve 的 Arc 分支。
    let arc = arc_xz([2.0, 0.0, 0.0], 0.5, 0.0, FRAC_PI_2);
    let brep = revolve_surface(&arc, Point3::ORIGIN, Vec3::Z, PI).expect("弧旋转曲面");
    brep.validate().expect("弧旋转曲面拓扑有效");

    // Ellipse 轮廓：覆盖 Ellipse 分支。
    let ellipse = ellipse_xz([2.0, 0.0, 0.0], 0.5, 0.2);
    let brep = revolve_surface(&ellipse, Point3::ORIGIN, Vec3::Z, PI).expect("椭圆旋转曲面");
    brep.validate().expect("椭圆旋转曲面拓扑有效");

    // NURBS 轮廓：覆盖 Nurbs 分支。
    let brep = revolve_surface(&bezier_xz(), Point3::ORIGIN, Vec3::Z, PI).expect("NURBS 旋转曲面");
    brep.validate().expect("NURBS 旋转曲面拓扑有效");

    // PolyCurve 轮廓（开放 L 形）：覆盖 PolyCurve 分支。
    let polycurve = Curve::PolyCurve(
        PolyCurve::new(
            vec![
                Curve::Line(LineCurve {
                    reversed: false,
                    start: Point3::new(1.0, 0.0, 0.0),
                    end: Point3::new(1.0, 0.0, 1.0),
                }),
                Curve::Line(LineCurve {
                    reversed: false,
                    start: Point3::new(1.0, 0.0, 1.0),
                    end: Point3::new(2.0, 0.0, 1.0),
                }),
            ],
            Vec::new(),
        )
        .expect("PolyCurve 构造"),
    );
    let brep =
        revolve_surface(&polycurve, Point3::ORIGIN, Vec3::Z, PI).expect("PolyCurve 旋转曲面");
    brep.validate().expect("PolyCurve 旋转曲面拓扑有效");
}

#[test]
fn revolve_axis_and_angle_validation() {
    let profile = rect_xz(1.0, 1.0);
    // 轴起点非有限。
    let error =
        revolve_surface(&profile, Point3::new(f64::NAN, 0.0, 0.0), Vec3::Z, PI).unwrap_err();
    assert_eq!(error.code, "revolve.axis");
    // 轴方向非有限 / 零向量。
    for axis in [Vec3::new(0.0, f64::INFINITY, 0.0), Vec3::ZERO] {
        let error = revolve_surface(&profile, Point3::ORIGIN, axis, PI).unwrap_err();
        assert_eq!(error.code, "revolve.axis", "axis = {axis:?}");
    }
    // 角度非有限 / 0 / 超过 2π。
    for angle in [f64::NAN, 0.0, -1.0, TAU + 1.0] {
        let error = revolve_surface(&profile, Point3::ORIGIN, Vec3::Z, angle).unwrap_err();
        assert_eq!(error.code, "revolve.angle", "angle = {angle}");
    }
}

#[test]
fn revolve_profile_error_paths() {
    // profile 整体落在旋转轴上。
    let on_axis = polyline3(vec![[0.0, 0.0, 0.0], [0.0, 0.0, 2.0]], false);
    let error = revolve_surface(&on_axis, Point3::ORIGIN, Vec3::Z, PI).unwrap_err();
    assert_eq!(error.code, "revolve.profile-degenerate");

    // 闭合 profile 穿过旋转轴（x 从 -1 到 1）。
    let cross_axis = polyline3(
        vec![
            [-1.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 0.0, 1.0],
            [-1.0, 0.0, 1.0],
        ],
        true,
    );
    let error = revolve_solid(&cross_axis, Point3::ORIGIN, Vec3::Z, PI).unwrap_err();
    assert_eq!(error.code, "revolve.cross-axis");

    // 共线闭合 profile：面积为零。
    let zero_area = polyline3(
        vec![[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [1.5, 0.0, 0.0]],
        true,
    );
    let error = revolve_solid(&zero_area, Point3::ORIGIN, Vec3::Z, PI).unwrap_err();
    assert_eq!(error.code, "profile.degenerate");

    // 自交（蝶形）profile。
    let bowtie = polyline3(
        vec![
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            [2.0, 0.0, 1.0],
        ],
        true,
    );
    let error = revolve_solid(&bowtie, Point3::ORIGIN, Vec3::Z, PI).unwrap_err();
    assert_eq!(error.code, "profile.self-intersection");

    // 不共面 profile（带 y 偏移）。
    let non_coplanar = polyline3(
        vec![[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 0.5, 1.0]],
        true,
    );
    let error = revolve_solid(&non_coplanar, Point3::ORIGIN, Vec3::Z, PI).unwrap_err();
    assert_eq!(error.code, "revolve.coplanar");
}

/* ───────────────────────── loft：重采样 / 实体 / 错误 ───────────────────────── */

#[test]
fn loft_solid_with_resample_and_arc_sections() {
    // 直线截面 + 显式 resample：覆盖 loft_solid_with_options 与 Line 站。
    let options = LoftOptions {
        resample: Some(8),
        ..LoftOptions::default()
    };
    let brep = loft_solid_with_options(&[rect_xy(1.0, 1.0, 0.0), rect_xy(1.0, 1.0, 2.0)], &options)
        .expect("重采样方形 loft 实体");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-8).unwrap();
    assert!((volume - 2.0).abs() < 1e-6, "volume = {volume}");

    // 圆弧截面（闭合圆）：覆盖 resample_stations 的非 Line 分支。
    let circle_bottom = circle_xy([0.0, 0.0, 0.0], 1.0);
    let circle_top = circle_xy([0.0, 0.0, 2.0], 1.0);
    let brep = loft_solid_with_options(
        &[circle_bottom.clone(), circle_top.clone()],
        &LoftOptions {
            resample: Some(16),
            ..LoftOptions::default()
        },
    )
    .expect("重采样圆 loft 实体");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-6).unwrap();
    // 16 边形棱柱体积约 0.5·16·sin(2π/16)·2 ≈ 6.12；圆柱 π·2 ≈ 6.28。
    assert!(volume > 6.0 && volume < 2.0 * PI, "volume = {volume}");

    // 默认 section_samples 的圆弧 loft 曲面。
    let surface = loft_surface(&[circle_bottom, circle_top]).expect("圆弧 loft 曲面");
    surface.validate().expect("loft 曲面拓扑有效");
}

#[test]
fn loft_closed_direction_alignment() {
    // 第二个截面绕向相反：align_closed_stations 必须自动对齐，体积仍正确。
    let reversed_square = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            Point3::new(0.0, 0.0, 2.0),
            Point3::new(0.0, 1.0, 2.0),
            Point3::new(1.0, 1.0, 2.0),
            Point3::new(1.0, 0.0, 2.0),
        ],
        closed: true,
    });
    let brep = loft_solid(&[rect_xy(1.0, 1.0, 0.0), reversed_square]).expect("反向截面 loft");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-8).unwrap();
    assert!((volume - 2.0).abs() < 1e-6, "volume = {volume}");
}

#[test]
fn loft_option_and_section_errors() {
    let bottom = rect_xy(1.0, 1.0, 0.0);
    let top = rect_xy(1.0, 1.0, 1.0);

    // 非法容差。
    let error = loft_surface_with_options(
        &[bottom.clone(), top.clone()],
        &LoftOptions {
            tolerance: f64::NAN,
            ..LoftOptions::default()
        },
    )
    .unwrap_err();
    assert_eq!(error.code, "loft.tolerance");

    // 少于 2 个截面。
    let error = loft_surface(std::slice::from_ref(&bottom)).unwrap_err();
    assert_eq!(error.code, "loft.section-count");

    // 闭合状态不一致：闭合方形 vs 开放直线。
    let open_line = polyline3(vec![[0.0, 0.0, 1.0], [1.0, 0.0, 1.0]], false);
    let error = loft_surface(&[bottom.clone(), open_line]).unwrap_err();
    assert_eq!(error.code, "loft.closed-mismatch");

    // 开放截面不能做实体。
    let open_bottom = polyline3(vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], false);
    let open_top = polyline3(vec![[0.0, 1.0, 0.0], [1.0, 1.0, 0.0]], false);
    let error = loft_solid(&[open_bottom, open_top]).unwrap_err();
    assert_eq!(error.code, "loft.closed-mismatch");

    // 方向无法判定：截面关于首截面中点对称（正/反总距相等）。
    let first = polyline3(vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], false);
    let symmetric = polyline3(vec![[0.5, 1.0, 0.0], [0.5, -1.0, 0.0]], false);
    let error = loft_surface(&[first, symmetric]).unwrap_err();
    assert_eq!(error.code, "loft.direction");

    // 站点数不一致（未重采样）：两个开放截面 2 站 vs 3 站。
    let two_stations = polyline3(vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], false);
    let three_stations = polyline3(
        vec![[0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0]],
        false,
    );
    let error = loft_surface(&[two_stations, three_stations]).unwrap_err();
    assert_eq!(error.code, "loft.point-count");

    // 单点截面：站点不足。
    let single = polyline3(vec![[0.0, 0.0, 0.0]], false);
    let error = loft_surface(&[single, top.clone()]).unwrap_err();
    assert_eq!(error.code, "loft.section-degenerate");

    // 两个完全相同的闭合两点截面：方向对齐本身有歧义（无法在多个循环位移中
    // 判定唯一方向），必须显式报 loft.direction 而不是猜一个。
    let two_point_closed = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
        closed: true,
    });
    let error = loft_surface(&[two_point_closed.clone(), two_point_closed]).unwrap_err();
    assert_eq!(error.code, "loft.direction");

    // 首截面自交：实体封盖检查。
    let bowtie = polyline3(
        vec![
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [2.0, 1.0, 0.0],
        ],
        true,
    );
    let top_square = rect_xy(2.0, 2.0, 2.0);
    let error = loft_solid(&[bowtie, top_square]).unwrap_err();
    assert_eq!(error.code, "profile.self-intersection");
}

/* ───────────────────────── 体积 / 面积错误路径 ───────────────────────── */

fn xy_plane() -> Surface {
    Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
    })
}

#[test]
fn solid_volume_without_shell_table_falls_back_to_shared_edges() {
    let box_ = extrude_solid(&rect_xy(2.0, 3.0, 0.0), Vec3::new(0.0, 0.0, 4.0)).unwrap();
    let expected = solid_volume(&box_, 1e-9).unwrap();
    assert!((expected - 24.0).abs() < 1e-7);

    // 清空 shell 表：按共享 edge 求连通分量，体积必须一致。
    let mut no_shells = box_.clone();
    no_shells.shells.clear();
    let volume = solid_volume(&no_shells, 1e-9).unwrap();
    assert!((volume - expected).abs() < 1e-7, "volume = {volume}");

    // 追加一个**空壳**：仍回退到 edge 连通分量，体积不变。
    let mut empty_shell = box_.clone();
    empty_shell.shells.push(Shell {
        faces: Vec::new(),
        closed: true,
    });
    assert!((solid_volume(&empty_shell, 1e-9).unwrap() - expected).abs() < 1e-7);

    // 追加一个**自相矛盾**的壳（同一个面又被声明成独立 closed 壳）：现在拒绝。
    // 这是 G-2 的另一半：`solid_area` 早就拒绝同一夹具（`area.topology`），
    // 体积入口不能再给出一个和前面对不上的数值。清空壳表与追加空壳仍按回退处理。
    let mut duplicated = box_.clone();
    duplicated.shells.push(Shell {
        faces: vec![0],
        closed: true,
    });
    let error = solid_volume(&duplicated, 1e-9).expect_err("自相矛盾的壳表必须拒绝");
    assert_eq!(error.code, "volume.topology");
}

#[test]
fn solid_volume_validation_errors() {
    let box_ = extrude_solid(&rect_xy(1.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();

    // 容差非法。
    for tolerance in [0.0, f64::NAN, f64::INFINITY] {
        let error = solid_volume(&box_, tolerance).unwrap_err();
        assert_eq!(error.code, "volume.tolerance");
    }

    // 非闭合。
    let mut open = box_.clone();
    open.flags.closed = false;
    assert_eq!(solid_volume(&open, 1e-9).unwrap_err().code, "volume.open");

    // 空实体。
    let mut empty = Brep::new(1e-9);
    empty.flags.closed = true;
    assert_eq!(solid_volume(&empty, 1e-9).unwrap_err().code, "volume.empty");

    // 裸边：把一条 trim 的 edge 引用清掉，使该 edge 只被使用一次。
    let mut naked = box_.clone();
    naked.trims[0].edge = None;
    assert_eq!(
        solid_volume(&naked, 1e-9).unwrap_err().code,
        "volume.naked-edge"
    );
}

#[test]
fn solid_volume_surface_specific_errors() {
    // 参考点无法采样（平面面没有记录自然域、外环又退化，无法确定积分域）。
    let mut reference_failure = Brep::new(1e-9);
    reference_failure.flags.closed = true;
    reference_failure.surfaces.push(xy_plane());
    reference_failure.curves.push(Curve::Line(LineCurve {
        reversed: false,
        start: Point3::ORIGIN,
        end: Point3::ORIGIN,
    }));
    reference_failure.trims.push(Trim {
        curve_2d: Some(0),
        curve_3d: None,
        edge: None,
        reversed: false,
        tolerance: 1e-9,
        start: None,
        end: None,
    });
    reference_failure.loops.push(Loop {
        kind: LoopKind::Outer,
        trims: vec![0],
    });
    reference_failure.faces.push(Face {
        surface: 0,
        loops: vec![0],
        reversed: false,
    });
    assert_eq!(
        solid_volume(&reference_failure, 1e-9).unwrap_err().code,
        "volume.reference"
    );
}

#[test]
fn solid_volume_without_domain_or_trim_bbox_is_explicit() {
    // 参考点必须仍能采样：face 0 是带记录自然域的平面。
    // face 1 是无界拉伸曲面，且外环退化成零长度 pcurve——既没有记录域，
    // 也无法由外环包围盒推出有限域，必须显式报 `volume.domain`，不能猜。
    let extrusion = Surface::Extrusion(ExtrusionSurface {
        profile: Curve::Line(LineCurve {
            reversed: false,
            start: Point3::ORIGIN,
            end: Point3::new(0.0, 1.0, 0.0),
        }),
        vector: Vec3::X,
        u_domain: None,
        v_domain: None,
    });
    let mut brep = Brep::new(1e-9);
    brep.flags.closed = true;
    brep.flags.solid = true;
    brep.surfaces.push(xy_plane());
    brep.surfaces.push(extrusion);
    // face 0：合法单位方形环。
    let mut square_trims = Vec::new();
    for (start, end) in [
        ([0.0, 0.0], [1.0, 0.0]),
        ([1.0, 0.0], [1.0, 1.0]),
        ([1.0, 1.0], [0.0, 1.0]),
        ([0.0, 1.0], [0.0, 0.0]),
    ] {
        let curve_index = brep.curves.len();
        brep.curves.push(Curve::Line(LineCurve {
            reversed: false,
            start: Point3::new(start[0], start[1], 0.0),
            end: Point3::new(end[0], end[1], 0.0),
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
        square_trims.push(trim_index);
    }
    let square_loop = brep.loops.len();
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims: square_trims,
    });
    brep.faces.push(Face {
        surface: 0,
        loops: vec![square_loop],
        reversed: false,
    });
    // face 1：零长度 pcurve 环。
    let degenerate_curve = brep.curves.len();
    brep.curves.push(Curve::Line(LineCurve {
        reversed: false,
        start: Point3::ORIGIN,
        end: Point3::ORIGIN,
    }));
    let degenerate_trim = brep.trims.len();
    brep.trims.push(Trim {
        curve_2d: Some(degenerate_curve),
        curve_3d: None,
        edge: None,
        reversed: false,
        tolerance: 1e-9,
        start: None,
        end: None,
    });
    let degenerate_loop = brep.loops.len();
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims: vec![degenerate_trim],
    });
    brep.faces.push(Face {
        surface: 1,
        loops: vec![degenerate_loop],
        reversed: false,
    });
    brep.ensure_face_attributes();
    brep.face_attributes[0] = geom_core::brep::FaceAttributes {
        natural_domain: Some(geom_core::brep::NaturalDomain::new([0.0, 1.0], [0.0, 1.0])),
        trim_history: None,
    };
    brep.shells.push(Shell {
        faces: vec![0, 1],
        closed: true,
    });
    let error = solid_volume(&brep, 1e-9).unwrap_err();
    assert_eq!(error.code, "volume.domain", "{error}");
}

#[test]
fn solid_volume_orientation_errors() {
    // 单条零长度 pcurve：UV 环面积退化。
    let mut degenerate = Brep::new(1e-9);
    degenerate.flags.closed = true;
    degenerate.surfaces.push(xy_plane());
    degenerate.curves.push(Curve::Line(LineCurve {
        reversed: false,
        start: Point3::ORIGIN,
        end: Point3::ORIGIN,
    }));
    degenerate.trims.push(Trim {
        curve_2d: Some(0),
        curve_3d: None,
        edge: None,
        reversed: false,
        tolerance: 1e-9,
        start: None,
        end: None,
    });
    degenerate.loops.push(Loop {
        kind: LoopKind::Outer,
        trims: vec![0],
    });
    degenerate.faces.push(Face {
        surface: 0,
        loops: vec![0],
        reversed: false,
    });
    degenerate.ensure_face_attributes();
    degenerate.face_attributes[0] = geom_core::brep::FaceAttributes {
        natural_domain: Some(geom_core::brep::NaturalDomain::new([0.0, 1.0], [0.0, 1.0])),
        trim_history: None,
    };
    let error = solid_volume(&degenerate, 1e-9).unwrap_err();
    assert_eq!(error.code, "volume.orientation");

    // 外环 + 同面积内环：有符号面积抵消。
    let mut cancel = Brep::new(1e-9);
    cancel.flags.closed = true;
    cancel.surfaces.push(xy_plane());
    let mut loop_indices = Vec::new();
    for (kind, clockwise) in [(LoopKind::Outer, false), (LoopKind::Inner, true)] {
        let corners = [
            ([0.0, 0.0], [1.0, 0.0]),
            ([1.0, 0.0], [1.0, 1.0]),
            ([1.0, 1.0], [0.0, 1.0]),
            ([0.0, 1.0], [0.0, 0.0]),
        ];
        let mut trims = Vec::new();
        for (start, end) in corners {
            let curve_index = cancel.curves.len();
            cancel.curves.push(Curve::Line(LineCurve {
                // 内环按反向使用：Green 积分取负，与外环抵消。
                reversed: clockwise,
                start: Point3::new(start[0], start[1], 0.0),
                end: Point3::new(end[0], end[1], 0.0),
            }));
            let trim_index = cancel.trims.len();
            cancel.trims.push(Trim {
                curve_2d: Some(curve_index),
                curve_3d: None,
                edge: None,
                // 内环按顺时针使用：与曲面参数法向相反。
                reversed: clockwise,
                tolerance: 1e-9,
                start: None,
                end: None,
            });
            trims.push(trim_index);
        }
        loop_indices.push(cancel.loops.len());
        cancel.loops.push(Loop { kind, trims });
    }
    cancel.faces.push(Face {
        surface: 0,
        loops: loop_indices,
        reversed: false,
    });
    cancel.ensure_face_attributes();
    cancel.face_attributes[0] = geom_core::brep::FaceAttributes {
        natural_domain: Some(geom_core::brep::NaturalDomain::new([0.0, 1.0], [0.0, 1.0])),
        trim_history: None,
    };
    let error = solid_volume(&cancel, 1e-9).unwrap_err();
    assert_eq!(error.code, "volume.orientation");
}

#[test]
fn solid_area_sums_faces_and_reports_index_errors() {
    let box_ = extrude_solid(&rect_xy(2.0, 3.0, 0.0), Vec3::new(0.0, 0.0, 4.0)).unwrap();
    let area = solid_area(&box_, 1e-9).unwrap();
    let expected = 2.0 * (2.0 * 3.0 + 2.0 * 4.0 + 3.0 * 4.0);
    assert!((area - expected).abs() < 1e-7, "area = {area}");

    let mut broken = box_.clone();
    broken.faces[0].surface = 9;
    assert_eq!(solid_area(&broken, 1e-9).unwrap_err().code, "face.surface");
}

#[test]
fn revolve_solid_partial_angle_and_full_turn_are_watertight() {
    // 部分角度（π/2）：两个端盖 + 侧面，体积为 1/4 圆柱。
    let profile = rect_xz(2.0, 3.0);
    let brep = revolve_solid(&profile, Point3::ORIGIN, Vec3::Z, FRAC_PI_2).expect("四分之一圆柱");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-8).unwrap();
    let expected = FRAC_PI_2 * 4.0 * 3.0 / 2.0; // 1/4·πr²h，r=2,h=3
    assert!((volume - expected).abs() < 1e-6, "volume = {volume}");

    // 整周：无端盖，闭合实体。
    let brep = revolve_solid(&profile, Point3::ORIGIN, Vec3::Z, TAU).expect("整周圆柱");
    assert_watertight(&brep);
    let volume = solid_volume(&brep, 1e-8).unwrap();
    assert!((volume - PI * 4.0 * 3.0).abs() < 1e-6, "volume = {volume}");
}
