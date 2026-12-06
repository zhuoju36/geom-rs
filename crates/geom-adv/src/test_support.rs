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

/// 解析圆柱实体：侧面 `Surface::Cylinder` + 上下平面盘。
pub(crate) fn analytic_cylinder_brep(radius: f64, height: f64) -> Brep {
    use std::f64::consts::TAU;
    let mut builder = CurvedSolidBuilder::new(1e-9);
    builder.allow_single_edge_loops();
    let bottom =
        SegmentGeom::arc(Point3::ORIGIN, radius, Vec3::Z, Vec3::X, 0.0, TAU).expect("底圆");
    let top = SegmentGeom::arc(point(0.0, 0.0, height), radius, Vec3::Z, Vec3::X, TAU, 0.0)
        .expect("顶圆");
    let seam_up = SegmentGeom::line(point(radius, 0.0, 0.0), point(radius, 0.0, height));
    let seam_down = seam_up.reversed();
    builder
        .add_face(
            geom_core::Surface::Cylinder(CylinderSurface {
                origin: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::X,
                radius,
            }),
            &[bottom, seam_up, top, seam_down],
        )
        .expect("圆柱侧面");
    let bottom_loop =
        SegmentGeom::arc(Point3::ORIGIN, radius, Vec3::Z, Vec3::X, TAU, 0.0).expect("底盘边界");
    builder
        .add_face(
            geom_core::Surface::Plane(PlaneSurface {
                origin: Point3::ORIGIN,
                normal: Vec3::new(0.0, 0.0, -1.0),
                x_axis: Vec3::X,
            }),
            &[bottom_loop],
        )
        .expect("底盘");
    let top_loop = SegmentGeom::arc(point(0.0, 0.0, height), radius, Vec3::Z, Vec3::X, 0.0, TAU)
        .expect("顶盘边界");
    builder
        .add_face(
            geom_core::Surface::Plane(PlaneSurface {
                origin: point(0.0, 0.0, height),
                normal: Vec3::Z,
                x_axis: Vec3::X,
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
