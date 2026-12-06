//! construct 生成实体/曲面的三角化回归（CORPUS F1）。
//!
//! 根因是两类：
//! 1. construct 的 extrude/revolve/loft 侧面是**单张周期面**：UV 环的一对对边
//!    是同一条 3D 接缝边。走耳切会生成横跨整周的长对角线，面积/细分失控。
//! 2. geom-mesh 局部折线求值漏掉 `closed`（少一个闭合段），闭合轮廓的
//!    pcurve/边采样与曲面参数化错位，revolve 面被显式跳过（空网格）。
//!
//! 这里锁死“三角化面积 vs 解析面积”“水密/非空/三角形量级”，防止回归。

use std::f64::consts::{PI, TAU};

use geom_core::curve::{ArcCurve, Curve, PolylineCurve};
use geom_core::{Brep, Point3, Vec3};
use geom_mesh::{check_mesh, tessellate, TessellationOptions};
use geom_ops::{
    extrude_solid, extrude_surface, loft_solid, pipe_curve, revolve_solid, solid_area, PipeOptions,
};

fn options() -> TessellationOptions {
    TessellationOptions {
        deflection: 0.01,
        angle: 0.35,
        max_triangles: 1_000_000,
        weld_tolerance: None,
    }
}

fn circle(radius: f64) -> Curve {
    Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    })
}

/// xy 平面闭合矩形。
fn rect_xy(width: f64, height: f64) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        closed: true,
        points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(width, 0.0, 0.0),
            Point3::new(width, height, 0.0),
            Point3::new(0.0, height, 0.0),
        ],
    })
}

/// xz 平面闭合矩形（x 为半径方向、z 为轴向）。
fn rect_xz(inner: f64, outer: f64, height: f64) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        closed: true,
        points: vec![
            Point3::new(inner, 0.0, 0.0),
            Point3::new(outer, 0.0, 0.0),
            Point3::new(outer, 0.0, height),
            Point3::new(inner, 0.0, height),
        ],
    })
}

/// xz 平面闭合直角三角形（直角边贴着轴）。
fn triangle_xz(radius: f64, height: f64) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        closed: true,
        points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(radius, 0.0, 0.0),
            Point3::new(0.0, 0.0, height),
        ],
    })
}

fn relative(actual: f64, expected: f64) -> f64 {
    (actual - expected).abs() / expected.abs().max(1e-12)
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    let error = relative(actual, expected);
    assert!(
        error <= tolerance,
        "{label}: mesh area {actual}，解析/曲面参考 {expected}，相对误差 {error:e} > {tolerance:e}"
    );
}

/// 闭合实体：非空、水密、无翻面、三角形数不失控。
fn assert_solid_mesh(brep: &Brep, label: &str) -> (f64, usize) {
    let result = tessellate(brep, options());
    assert!(
        result.is_complete(),
        "{label}: 不应跳过面：{:?}",
        result.warnings
    );
    assert!(
        result.mesh.triangle_count() > 0,
        "{label}: 网格为空（triangle_count=0）"
    );
    assert!(
        result.mesh.triangle_count() < 50_000,
        "{label}: 三角形数异常膨胀：{}",
        result.mesh.triangle_count()
    );
    let check = check_mesh(&result.mesh);
    assert_eq!(check.boundary_edges, 0, "{label}: 残留边界边（不水密）");
    assert_eq!(check.non_manifold_edges, 0, "{label}: 非流形边");
    assert_eq!(check.degenerate_triangles, 0, "{label}: 退化三角形");
    assert_eq!(check.flipped_triangles, 0, "{label}: 绕向不一致");
    (result.mesh.area(), result.mesh.triangle_count())
}

#[test]
fn extrude_solid_cylinder_area_and_watertight() {
    let brep = extrude_solid(&circle(1.0), Vec3::new(0.0, 0.0, 2.0)).expect("拉伸圆柱");
    let (area, triangles) = assert_solid_mesh(&brep, "extrude 圆柱");
    assert_close(area, 6.0 * PI, 1e-3, "extrude 圆柱面积");
    assert!(triangles < 10_000, "extrude 圆柱三角形数 {triangles}");
}

#[test]
fn extrude_surface_cylinder_area() {
    let brep = extrude_surface(&circle(1.0), Vec3::new(0.0, 0.0, 2.0)).expect("拉伸圆柱面");
    let result = tessellate(&brep, options());
    assert!(result.is_complete(), "{:?}", result.warnings);
    let area = result.mesh.area();
    assert_close(area, 4.0 * PI, 1e-3, "extrude 圆柱侧面积");
}

/// 开放半圆弧轮廓（无共享接缝，非周期面）：K5 修复前走通用耳切，
/// 三角化面积 +5.2%（6.610 vs 2π）、17,294 个三角形；现在按四条边界轨迹
/// 建规则网格，面积误差 1.6e-6、1,024 个三角形。
#[test]
fn extrude_surface_open_arc_area_and_boundary() {
    let profile = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius: 1.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: PI,
    });
    let brep = extrude_surface(&profile, Vec3::new(0.0, 0.0, 2.0)).expect("半圆弧拉伸曲面");
    let result = tessellate(&brep, options());
    assert!(result.is_complete(), "{:?}", result.warnings);
    let area = result.mesh.area();
    // 半圆柱侧面：弧长 π × 高 2 = 2π。
    assert_close(area, 2.0 * PI, 1e-3, "半圆弧拉伸面积");
    let triangles = result.mesh.triangle_count();
    assert!(triangles > 0, "半圆弧拉伸网格为空");
    assert!(triangles < 10_000, "半圆弧拉伸三角形数异常：{triangles}");
    let check = check_mesh(&result.mesh);
    assert_eq!(check.degenerate_triangles, 0, "退化三角形");
    assert_eq!(check.flipped_triangles, 0, "绕向不一致");
    assert_eq!(check.non_manifold_edges, 0, "非流形边");
    // 开放曲面（单面、无壳）：必须有边界，且边界不是空的。
    assert!(check.boundary_edges > 0, "开放曲面应有边界边");
}

#[test]
fn extrude_solid_prism_area_is_exact() {
    let brep = extrude_solid(&rect_xy(2.0, 3.0), Vec3::new(0.0, 0.0, 4.0)).expect("拉伸长方体");
    let (area, triangles) = assert_solid_mesh(&brep, "extrude 长方体");
    // 全平面实体：三角化面积应精确等于解析值，且不应被自适应细分放大。
    assert_close(area, 52.0, 1e-12, "extrude 长方体面积");
    assert_eq!(triangles, 12, "长方体每面 2 个三角形");
}

#[test]
fn revolve_solid_cylinder_area_and_watertight() {
    let brep =
        revolve_solid(&rect_xz(0.0, 2.0, 5.0), Point3::ORIGIN, Vec3::Z, TAU).expect("整周旋转圆柱");
    let (area, _) = assert_solid_mesh(&brep, "revolve 圆柱");
    assert_close(area, 28.0 * PI, 1e-3, "revolve 圆柱面积");
}

#[test]
fn revolve_solid_half_cylinder_area_and_watertight() {
    let brep =
        revolve_solid(&rect_xz(0.0, 2.0, 5.0), Point3::ORIGIN, Vec3::Z, PI).expect("半周旋转圆柱");
    let (area, _) = assert_solid_mesh(&brep, "revolve 半圆柱");
    let expected = 14.0 * PI + 20.0;
    assert_close(area, expected, 1e-3, "revolve 半圆柱面积");
}

#[test]
fn revolve_solid_cone_area_and_watertight() {
    let brep =
        revolve_solid(&triangle_xz(2.0, 3.0), Point3::ORIGIN, Vec3::Z, TAU).expect("整周旋转圆锥");
    let (area, _) = assert_solid_mesh(&brep, "revolve 圆锥");
    let expected = PI * 2.0 * 13.0_f64.sqrt() + 4.0 * PI;
    assert_close(area, expected, 1e-3, "revolve 圆锥面积");
}

#[test]
fn revolve_solid_annulus_area_and_watertight() {
    let brep = revolve_solid(&rect_xz(1.0, 2.0, 5.0), Point3::ORIGIN, Vec3::Z, TAU)
        .expect("整周旋转空心圆柱");
    let (area, _) = assert_solid_mesh(&brep, "revolve 空心圆柱");
    assert_close(area, 36.0 * PI, 1e-3, "revolve 空心圆柱面积");
}

#[test]
fn loft_and_pipe_construct_meshes_are_non_empty_and_finite() {
    // loft：闭合圆截面放样（33 边形直纹面），网格面积应接近曲面数值积分面积。
    let sections = [circle(1.0), {
        let mut top = circle(1.5);
        if let Curve::Arc(arc) = &mut top {
            arc.center = Point3::new(0.0, 0.0, 2.0);
        }
        top
    }];
    let brep = loft_solid(&sections).expect("圆-圆放样");
    let result = tessellate(&brep, options());
    assert!(result.is_complete(), "{:?}", result.warnings);
    assert!(result.mesh.triangle_count() > 0, "loft 网格为空");
    assert!(
        result.mesh.triangle_count() < 20_000,
        "loft 三角形数异常：{}",
        result.mesh.triangle_count()
    );
    let check = check_mesh(&result.mesh);
    assert_eq!(check.boundary_edges, 0, "loft 不水密");
    assert_eq!(check.non_manifold_edges, 0, "loft 非流形");
    assert_eq!(check.flipped_triangles, 0, "loft 绕向不一致");
    let reference = solid_area(&brep, 1e-9).expect("loft 曲面面积");
    assert_close(result.mesh.area(), reference, 2e-2, "loft 网格/曲面面积");

    // pipe：直线轨道 + 端盖 = 圆柱边界，解析面积 2πrh + 2πr²。
    let rail = Curve::Polyline(PolylineCurve {
        reversed: false,
        closed: false,
        points: vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 5.0)],
    });
    let brep = pipe_curve(&rail, 0.5, &PipeOptions::default()).expect("直线管道");
    let (area, _) = assert_solid_mesh(&brep, "pipe 直管");
    assert_close(area, 5.5 * PI, 1e-3, "pipe 直管面积");
}
