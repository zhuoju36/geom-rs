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
