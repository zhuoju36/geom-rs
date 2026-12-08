//! 测试专用几何构造辅助（`#[cfg(test)]`，不进入公共 API）。
//!
//! 只提供「构造合法/退化输入」的小工具，让各模块的单元测试复用同一套
//! 盒子、L 形棱柱、剪切盒与四棱锥；这里不包含任何算法逻辑，也不会被
//! 非测试构建编译。

use geom_core::brep::Brep;
use geom_core::math::{Point3, Vec3};
use geom_core::surface::PlaneSurface;

use crate::error::AdvResult;
use crate::planar::{PlanarFace, PlanarSolid};

pub(crate) fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// 单位盒子平面体。
pub(crate) fn unit_box_solid() -> PlanarSolid {
    PlanarSolid::box_from_corners(Point3::ORIGIN, point(1.0, 1.0, 1.0)).expect("单位盒子应可构造")
}

/// 单位盒子 Brep。
pub(crate) fn unit_box_brep() -> Brep {
    unit_box_solid().to_brep().expect("单位盒子 Brep 应可装配")
}

/// 解析错误码；成功时 panic（测试里用来断言错误路径）。
pub(crate) fn error_code<T>(result: AdvResult<T>) -> &'static str {
    match result {
        Ok(_) => panic!("期望错误，实际成功"),
        Err(error) => error.code,
    }
}

/// 断言两个浮点数在容差内。
pub(crate) fn assert_close(actual: f64, expected: f64, tolerance: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{label}: 实际 {actual}，期望 {expected}，差 {} 超过容差 {tolerance}",
        (actual - expected).abs()
    );
}

/// 断言闭合水密实体：
/// - `Brep::validate()` 通过
/// - `flags.closed && flags.solid`
/// - 非空 `shells` 且每个 shell 均为 `closed`
/// - `geom-adv::naked_edge_count == 0` 且 `geom-ops::naked_edges` 为空
/// - `vertices` 表无未被引用的死顶点（若已填充）
/// - 体积为有限正数
pub(crate) fn assert_watertight_solid(brep: &Brep) {
    brep.validate()
        .unwrap_or_else(|errors| panic!("Brep::validate 失败：{errors}"));
    assert!(
        brep.flags.closed && brep.flags.solid,
        "flags.closed={} flags.solid={} 必须均为 true",
        brep.flags.closed,
        brep.flags.solid
    );
    assert!(!brep.shells.is_empty(), "闭合实体至少需要 1 个 shell");
    assert!(
        brep.shells.iter().all(|shell| shell.closed),
        "闭合实体的所有 shell 必须 closed=true"
    );
    assert_eq!(
        crate::naked_edge_count(brep),
        0,
        "naked_edge_count 必须为 0"
    );
    assert!(
        geom_ops::naked_edges(brep).is_empty(),
        "geom_ops::naked_edges 必须为空"
    );
    if !brep.vertices.is_empty() {
        let mut referenced = vec![false; brep.vertices.len()];
        for edge in &brep.edges {
            if let Some(start) = edge.vertex_start {
                referenced[start] = true;
            }
            if let Some(end) = edge.vertex_end {
                referenced[end] = true;
            }
        }
        assert!(
            referenced.iter().all(|used| *used),
            "vertices 表不应包含未被引用的死顶点"
        );
    }
    let all_planes = brep.faces.iter().all(|face| {
        matches!(
            brep.surfaces.get(face.surface),
            Some(geom_core::Surface::Plane(_))
        )
    });
    let all_have_domains = (0..brep.faces.len()).all(|index| {
        matches!(
            brep.surfaces.get(brep.faces[index].surface),
            Some(geom_core::Surface::Plane(_))
        ) || brep.face_natural_domain(index).is_some()
    });
    let volume = if all_planes {
        geom_ops::solid_volume(brep, 1e-7).map_err(|error| error.to_string())
    } else if all_have_domains {
        crate::solid_volume_analytic(brep, 1e-7).map_err(|error| error.to_string())
    } else {
        crate::boolean_curved::trimmed_solid_volume(brep, 1e-7)
            .map_err(|error| error.to_string())
            .or_else(|_| geom_ops::solid_volume(brep, 1e-6).map_err(|error| error.to_string()))
    }
    .unwrap_or_else(|error| panic!("实体体积求值失败：{error}"));
    assert!(
        volume.is_finite() && volume > 0.0,
        "实体体积必须为有限正数，实际 {volume}"
    );
}

/// 断言流形闭合实体的水密性与 Euler-Poincaré 特征：
/// `V - E + F - H == 2 * (S - G)`（其中 `H = loops.len() - faces.len()` 为内环数；
/// 无内环时退化为 `V - E + F == 2 * (S - G)`）。
///
/// 仅当 `vertices`/`edges` 完整填充时检查（本 crate 装配器都会填充；若未来某路径
/// 省略顶点表则显式报错避免静默跳过）。
pub(crate) fn assert_euler_solid(brep: &Brep, genus: isize) {
    assert_watertight_solid(brep);
    assert!(
        !brep.vertices.is_empty() && !brep.edges.is_empty(),
        "Euler 检查要求 vertices/edges 已填充（V={}, E={}）",
        brep.vertices.len(),
        brep.edges.len()
    );
    assert!(
        brep.edges
            .iter()
            .all(|edge| edge.vertex_start.is_some() && edge.vertex_end.is_some()),
        "Euler 检查要求每条边都绑定起止顶点"
    );
    let v = brep.vertices.len() as isize;
    let e = brep.edges.len() as isize;
    let f = brep.faces.len() as isize;
    let holes = (brep.loops.len() as isize) - f;
    let s = brep.shells.len() as isize;
    let lhs = v - e + f - holes;
    let rhs = 2 * (s - genus);
    assert_eq!(
        lhs, rhs,
        "Euler-Poincaré 不满足：V({v}) - E({e}) + F({f}) - H({holes}) = {lhs} != 2*(S({s}) - G({genus})) = {rhs}"
    );
}

/// 在 Brep 中按端点（无序）查找边索引。
pub(crate) fn find_edge(brep: &Brep, first: Point3, second: Point3) -> usize {
    for (index, edge) in brep.edges.iter().enumerate() {
        let start = brep.vertices[edge.vertex_start.expect("边有起点")].point;
        let end = brep.vertices[edge.vertex_end.expect("边有终点")].point;
        if (start.approx_eq(first, 1e-9) && end.approx_eq(second, 1e-9))
            || (start.approx_eq(second, 1e-9) && end.approx_eq(first, 1e-9))
        {
            return index;
        }
    }
    panic!("找不到边 {first} → {second}");
}

/// 把某个面的环整体反向（用于构造「同向使用」的定向冲突输入）。
pub(crate) fn reverse_face_loop(brep: &mut Brep, face_index: usize) {
    let loop_index = brep.faces[face_index].loops[0];
    brep.loops[loop_index].trims.reverse();
    for trim_index in &brep.loops[loop_index].trims {
        let trim = &mut brep.trims[*trim_index];
        trim.reversed = !trim.reversed;
    }
}

fn l_profile() -> [(f64, f64); 6] {
    [
        (0.0, 0.0),
        (2.0, 0.0),
        (2.0, 1.0),
        (1.0, 1.0),
        (1.0, 2.0),
        (0.0, 2.0),
    ]
}

/// L 形棱柱（凹多面体）Brep：底/顶为 L 多边形，侧面 6 个矩形。
pub(crate) fn l_prism_brep() -> Brep {
    let profile = l_profile();
    let mut faces = Vec::new();
    for (height, normal) in [
        (0.0, Vec3::new(0.0, 0.0, -1.0)),
        (1.0, Vec3::new(0.0, 0.0, 1.0)),
    ] {
        let outer: Vec<Point3> = profile.iter().map(|(x, y)| point(*x, *y, height)).collect();
        faces.push(
            PlanarFace::new(
                PlaneSurface {
                    origin: point(0.0, 0.0, height),
                    normal,
                    x_axis: Vec3::X,
                },
                outer,
            )
            .expect("L 形端面应可构造"),
        );
    }
    for index in 0..profile.len() {
        let (x0, y0) = profile[index];
        let (x1, y1) = profile[(index + 1) % profile.len()];
        let normal = Vec3::new(y1 - y0, -(x1 - x0), 0.0)
            .normalized()
            .expect("侧面法向非零");
        let outer = vec![
            point(x0, y0, 0.0),
            point(x1, y1, 0.0),
            point(x1, y1, 1.0),
            point(x0, y0, 1.0),
        ];
        faces.push(
            PlanarFace::new(
                PlaneSurface {
                    origin: point(x0, y0, 0.0),
                    normal,
                    x_axis: Vec3::Z,
                },
                outer,
            )
            .expect("L 形侧面应可构造"),
        );
    }
    PlanarSolid::new(faces)
        .expect("L 形棱柱应闭合")
        .to_brep()
        .expect("L 形棱柱 Brep 应可装配")
}

/// 剪切盒子：底面 [0,1]²，顶面平移 (0.3, 0.2)，侧棱与端面不垂直。
///
/// 用于圆角的 `fillet.end-face`（斜端面）分支。
pub(crate) fn sheared_box_brep() -> Brep {
    let bottom = [
        point(0.0, 0.0, 0.0),
        point(1.0, 0.0, 0.0),
        point(1.0, 1.0, 0.0),
        point(0.0, 1.0, 0.0),
    ];
    let top = [
        point(0.3, 0.2, 1.0),
        point(1.3, 0.2, 1.0),
        point(1.3, 1.2, 1.0),
        point(0.3, 1.2, 1.0),
    ];
    let mut faces = Vec::new();
    let bottom_loop = vec![bottom[0], bottom[3], bottom[2], bottom[1]];
    faces.push(
        PlanarFace::new(
            PlaneSurface {
                origin: bottom[0],
                normal: Vec3::new(0.0, 0.0, -1.0),
                x_axis: Vec3::X,
            },
            bottom_loop,
        )
        .expect("剪切盒底面"),
    );
    faces.push(
        PlanarFace::new(
            PlaneSurface {
                origin: top[0],
                normal: Vec3::Z,
                x_axis: Vec3::X,
            },
            top.to_vec(),
        )
        .expect("剪切盒顶面"),
    );
    for index in 0..4 {
        let next = (index + 1) % 4;
        let polygon = vec![bottom[index], bottom[next], top[next], top[index]];
        let normal = (bottom[next] - bottom[index])
            .cross(top[next] - bottom[next])
            .normalized()
            .expect("剪切盒侧面法向非零");
        faces.push(
            PlanarFace::new(
                PlaneSurface {
                    origin: bottom[index],
                    normal,
                    x_axis: Vec3::Z,
                },
                polygon,
            )
            .expect("剪切盒侧面"),
        );
    }
    PlanarSolid::new(faces)
        .expect("剪切盒应闭合")
        .to_brep()
        .expect("剪切盒 Brep 应可装配")
}

/// 四棱锥（顶点处 4 个面相交）：用于抽壳的「偏移平面不共点」分支。
pub(crate) fn pyramid_brep() -> Brep {
    let base = [
        point(0.0, 0.0, 0.0),
        point(1.0, 0.0, 0.0),
        point(1.0, 1.0, 0.0),
        point(0.0, 1.0, 0.0),
    ];
    // 顶点投影不落在底面中心：4 个侧面的偏移平面一般不共点。
    let apex = point(0.3, 0.4, 1.0);
    let mut faces = Vec::new();
    faces.push(
        PlanarFace::new(
            PlaneSurface {
                origin: base[0],
                normal: Vec3::new(0.0, 0.0, -1.0),
                x_axis: Vec3::X,
            },
            vec![base[0], base[3], base[2], base[1]],
        )
        .expect("四棱锥底面"),
    );
    for index in 0..4 {
        let next = (index + 1) % 4;
        let normal = (base[next] - base[index])
            .cross(apex - base[next])
            .normalized()
            .expect("四棱锥侧面法向非零");
        faces.push(
            PlanarFace::new(
                PlaneSurface {
                    origin: base[index],
                    normal,
                    x_axis: Vec3::Z,
                },
                vec![base[index], base[next], apex],
            )
            .expect("四棱锥侧面"),
        );
    }
    PlanarSolid::new(faces)
        .expect("四棱锥应闭合")
        .to_brep()
        .expect("四棱锥 Brep 应可装配")
}

/* ───────── M5.2 解析曲面测试实体（圆柱 / 半球 / D 形柱） ───────── */

use geom_core::surface::{CylinderSurface, SphereSurface};

use crate::curved::{CurvedSolidBuilder, SegmentGeom};

/// 解析圆柱实体：侧面 `Surface::Cylinder` + 上下平面盘（轴沿 +Z）。
pub(crate) fn analytic_cylinder_brep(radius: f64, height: f64) -> Brep {
    analytic_cylinder_brep_along(Point3::ORIGIN, Vec3::Z, Vec3::X, radius, height)
}

/// 任意轴/参考轴的解析圆柱实体（`origin` 为底面圆心，轴方向 `axis`）。
pub(crate) fn analytic_cylinder_brep_along(
    origin: Point3,
    axis: Vec3,
    x_axis: Vec3,
    radius: f64,
    height: f64,
) -> Brep {
    use std::f64::consts::TAU;
    let axis = axis.normalized().expect("圆柱轴非零");
    let y_axis = axis.cross(x_axis).normalized().expect("圆柱参考轴非零");
    let x_axis = y_axis.cross(axis).normalized().expect("圆柱参考轴正交化");
    let top = origin + axis * height;
    let mut builder = CurvedSolidBuilder::new(1e-9);
    builder.allow_single_edge_loops();
    let bottom = SegmentGeom::arc(origin, radius, axis, x_axis, 0.0, TAU).expect("底圆");
    let top_arc = SegmentGeom::arc(top, radius, axis, x_axis, TAU, 0.0).expect("顶圆");
    let seam_up = SegmentGeom::line(origin + x_axis * radius, top + x_axis * radius);
    let seam_down = seam_up.reversed();
    builder
        .add_face(
            geom_core::Surface::Cylinder(CylinderSurface {
                origin,
                axis,
                x_axis,
                radius,
            }),
            &[bottom, seam_up, top_arc, seam_down],
        )
        .expect("圆柱侧面");
    let bottom_loop = SegmentGeom::arc(origin, radius, axis, x_axis, TAU, 0.0).expect("底盘边界");
    builder
        .add_face(
            geom_core::Surface::Plane(PlaneSurface {
                origin,
                normal: -axis,
                x_axis,
            }),
            &[bottom_loop],
        )
        .expect("底盘");
    let top_loop = SegmentGeom::arc(top, radius, axis, x_axis, 0.0, TAU).expect("顶盘边界");
    builder
        .add_face(
            geom_core::Surface::Plane(PlaneSurface {
                origin: top,
                normal: axis,
                x_axis,
            }),
            &[top_loop],
        )
        .expect("顶盘");
    builder.finish(true).expect("圆柱实体应水密")
}

/// 解析球体：两个半球面（同一 `Surface::Sphere` 几何、各自一个赤道环）。
pub(crate) fn analytic_sphere_brep(radius: f64) -> Brep {
    use std::f64::consts::{FRAC_PI_2, TAU};
    let mut builder = CurvedSolidBuilder::new(1e-9);
    builder.allow_single_edge_loops();
    let surface = geom_core::Surface::Sphere(SphereSurface {
        center: Point3::ORIGIN,
        radius,
    });
    let equator_ccw = SegmentGeom::arc(Point3::ORIGIN, radius, Vec3::Z, Vec3::X, 0.0, TAU)
        .expect("赤道（北半球环）");
    let equator_cw = SegmentGeom::arc(Point3::ORIGIN, radius, Vec3::Z, Vec3::X, TAU, 0.0)
        .expect("赤道（南半球环）");
    builder
        .add_face_with(
            surface.clone(),
            &[equator_ccw],
            None,
            false,
            Some(geom_core::brep::NaturalDomain::new(
                [0.0, TAU],
                [0.0, FRAC_PI_2],
            )),
        )
        .expect("北半球");
    builder
        .add_face_with(
            surface,
            &[equator_cw],
            None,
            false,
            Some(geom_core::brep::NaturalDomain::new(
                [0.0, TAU],
                [-FRAC_PI_2, 0.0],
            )),
        )
        .expect("南半球");
    builder.finish(true).expect("球体应水密")
}

/// D 形柱（平面 + 圆柱混合）：半圆 x≤0 沿 z 拉伸高度 `height`。
pub(crate) fn d_shape_brep(radius: f64, height: f64) -> Brep {
    use std::f64::consts::FRAC_PI_2;
    let mut builder = CurvedSolidBuilder::new(1e-9);
    builder.allow_single_edge_loops();
    let cylinder_surface = geom_core::Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius,
    });
    let bottom_arc = SegmentGeom::arc(
        Point3::ORIGIN,
        radius,
        Vec3::Z,
        Vec3::X,
        FRAC_PI_2,
        3.0 * FRAC_PI_2,
    )
    .expect("半圆柱底弧");
    let top_arc = SegmentGeom::arc(
        point(0.0, 0.0, height),
        radius,
        Vec3::Z,
        Vec3::X,
        3.0 * FRAC_PI_2,
        FRAC_PI_2,
    )
    .expect("半圆柱顶弧");
    let line_minus = SegmentGeom::line(point(0.0, -radius, 0.0), point(0.0, -radius, height));
    let line_plus = SegmentGeom::line(point(0.0, radius, height), point(0.0, radius, 0.0));
    builder
        .add_face(
            cylinder_surface,
            &[bottom_arc, line_minus, top_arc, line_plus],
        )
        .expect("半圆柱面");
    // 平面 x=0（外法向 +X；material x<0）。
    let flat_loop = vec![
        SegmentGeom::line(point(0.0, radius, 0.0), point(0.0, radius, height)),
        SegmentGeom::line(point(0.0, radius, height), point(0.0, -radius, height)),
        SegmentGeom::line(point(0.0, -radius, height), point(0.0, -radius, 0.0)),
        SegmentGeom::line(point(0.0, -radius, 0.0), point(0.0, radius, 0.0)),
    ];
    builder
        .add_face(
            geom_core::Surface::Plane(PlaneSurface {
                origin: Point3::ORIGIN,
                normal: Vec3::X,
                x_axis: Vec3::Z,
            }),
            &flat_loop,
        )
        .expect("平面 x=0");
    // 底盖 z=0（外法向 -Z）。
    let bottom_cap = vec![
        SegmentGeom::arc(
            Point3::ORIGIN,
            radius,
            Vec3::Z,
            Vec3::X,
            3.0 * FRAC_PI_2,
            FRAC_PI_2,
        )
        .expect("底盖弧"),
        SegmentGeom::line(point(0.0, radius, 0.0), point(0.0, -radius, 0.0)),
    ];
    builder
        .add_face(
            geom_core::Surface::Plane(PlaneSurface {
                origin: Point3::ORIGIN,
                normal: Vec3::new(0.0, 0.0, -1.0),
                x_axis: Vec3::X,
            }),
            &bottom_cap,
        )
        .expect("底盖");
    // 顶盖 z=H（外法向 +Z）。
    let top_cap = vec![
        SegmentGeom::arc(
            point(0.0, 0.0, height),
            radius,
            Vec3::Z,
            Vec3::X,
            FRAC_PI_2,
            3.0 * FRAC_PI_2,
        )
        .expect("顶盖弧"),
        SegmentGeom::line(point(0.0, -radius, height), point(0.0, radius, height)),
    ];
    builder
        .add_face(
            geom_core::Surface::Plane(PlaneSurface {
                origin: point(0.0, 0.0, height),
                normal: Vec3::Z,
                x_axis: Vec3::X,
            }),
            &top_cap,
        )
        .expect("顶盖");
    builder.finish(true).expect("D 形柱应水密")
}

/* ───────── M5.1 一般曲面布尔测试实体（球切片 / NURBS 圆柱） ───────── */

use geom_core::brep::NaturalDomain;
use geom_core::curve::{Curve, LineCurve};

/// 4 片「橙瓣」球：每片是 `u ∈ [kπ/2, (k+1)π/2]`、`v ∈ [-π/2, π/2]` 的球面
/// 面片，边界是两条经线（子午线），**没有极点退化环**。
///
/// 这样既保留 `Surface::Sphere`（解析球面），又避免「半球只有一个赤道环」
/// 那种边界退化为一点的表示——M5.1 的布尔要求面域 UV 环非退化。
pub(crate) fn sphere_slices_brep(center: Point3, radius: f64, phase: f64) -> Brep {
    use std::f64::consts::FRAC_PI_2;
    let mut builder = CurvedSolidBuilder::new(1e-9);
    builder.allow_single_edge_loops();
    let surface = geom_core::Surface::Sphere(SphereSurface { center, radius });
    for slice in 0..4 {
        let u_left = phase + slice as f64 * FRAC_PI_2;
        let u_right = u_left + FRAC_PI_2;
        let meridian = |angle: f64, start: f64, end: f64| {
            SegmentGeom::arc(
                center,
                radius,
                Vec3::new(-angle.sin(), angle.cos(), 0.0),
                Vec3::new(angle.cos(), angle.sin(), 0.0),
                start,
                end,
            )
            .expect("球面子午线")
        };
        // 正面积环：右侧（u_right）由南向北，左侧（u_left）由北向南。
        let right = meridian(u_right, FRAC_PI_2, -FRAC_PI_2);
        let left = meridian(u_left, -FRAC_PI_2, FRAC_PI_2);
        builder
            .add_face_with(
                surface.clone(),
                &[right, left],
                None,
                false,
                Some(NaturalDomain::new(
                    [u_left, u_right],
                    [-FRAC_PI_2, FRAC_PI_2],
                )),
            )
            .expect("球切片");
    }
    builder.finish(true).expect("球切片实体应水密")
}

/// 解析圆柱实体，但侧面换成**几何等价的有理二次 NURBS 圆柱面**
/// （u 绕圆周、v 沿轴，和解析圆柱同一套接缝/端盖拓扑）。
///
/// 用途：让 M5.1 走数值 S-S（NURBS × plane / NURBS × 解析）与 UV 分裂，
/// 体积/面积仍可用解析圆柱对拍（NURBS 是精确圆，不是近似）。
pub(crate) fn nurbs_cylinder_brep(radius: f64, height: f64) -> Brep {
    let mut brep = analytic_cylinder_brep(radius, height);
    // 有理二次整圆：4 个 90° 圆弧段，9 个控制点（象限点 + 切线交点，
    // 权重 1 / cos45°），结点在象限边界处二重。
    let half_sqrt = 0.5_f64.sqrt();
    let mut control_points: Vec<Vec<Point3>> = Vec::new();
    let mut weights: Vec<Vec<f64>> = Vec::new();
    for quadrant in 0..4 {
        let start_angle = quadrant as f64 * std::f64::consts::FRAC_PI_2;
        let end_angle = start_angle + std::f64::consts::FRAC_PI_2;
        let middle_angle = 0.5 * (start_angle + end_angle);
        let corner_radius = radius / half_sqrt;
        let stations = [
            (start_angle, radius),
            (middle_angle, corner_radius),
            (end_angle, radius),
        ];
        for (index, (angle, station_radius)) in stations.iter().enumerate() {
            if quadrant > 0 && index == 0 {
                continue;
            }
            let point = Point3::new(
                station_radius * angle.cos(),
                station_radius * angle.sin(),
                0.0,
            );
            control_points.push(vec![point, Point3::new(point.x, point.y, height)]);
            weights.push(vec![1.0, 1.0]);
        }
    }
    // 9 个控制点，degree 2 → 12 个结点；象限边界二重。
    let mut knots_u: Vec<f64> = vec![0.0, 0.0, 0.0];
    for quadrant in 1..4 {
        knots_u.push(quadrant as f64 / 4.0);
        knots_u.push(quadrant as f64 / 4.0);
    }
    knots_u.extend([1.0, 1.0, 1.0]);
    // 权重：端点 1，切点 1/√2。
    for (index, weight) in weights.iter_mut().enumerate() {
        let value = if index % 2 == 0 { 1.0 } else { half_sqrt };
        weight[0] = value;
        weight[1] = value;
    }
    let surface = geom_core::Surface::Nurbs(geom_core::surface::NurbsSurface {
        degree_u: 2,
        degree_v: 1,
        knots_u,
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points,
        weights,
        rational: true,
        periodic_u: false,
        periodic_v: false,
    });
    // 侧面 = faces[0]（侧面先建）。
    let lateral = 0usize;
    brep.surfaces[brep.faces[lateral].surface] = surface;
    // 自然域改成 NURBS 参数域（u ∈ [0,1] 绕圆周，v ∈ [0,1] 沿轴）。
    brep.ensure_face_attributes();
    brep.face_attributes[lateral].natural_domain = Some(NaturalDomain::new([0.0, 1.0], [0.0, 1.0]));
    // 侧面 4 条 pcurve 改成 NURBS UV 下的直线（底圆 v=0、顶圆 v=1、接缝 u=0/1）。
    let loop_index = brep.faces[lateral].loops[0];
    let trim_indices = brep.loops[loop_index].trims.clone();
    let uv_lines: [[[f64; 2]; 2]; 4] = [
        [[0.0, 0.0], [1.0, 0.0]],
        [[1.0, 0.0], [1.0, 1.0]],
        [[1.0, 1.0], [0.0, 1.0]],
        [[0.0, 1.0], [0.0, 0.0]],
    ];
    for (trim_index, line) in trim_indices.iter().zip(uv_lines.iter()) {
        let curve_index = brep.curves.len();
        brep.curves.push(Curve::Line(LineCurve {
            reversed: false,
            start: Point3::new(line[0][0], line[0][1], 0.0),
            end: Point3::new(line[1][0], line[1][1], 0.0),
        }));
        brep.trims[*trim_index].curve_2d = Some(curve_index);
    }
    brep
}
