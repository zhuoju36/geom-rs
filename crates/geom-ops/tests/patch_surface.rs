//! `patch_surface` 契约测试（3–4 边 Coons 填充面）。
//!
//! 覆盖：
//! - 平面正方形：面积、平面性、边界贴合、三角化；
//! - 双曲抛物面：面积与解析积分逐位吻合；
//! - 弯曲边界：边界贴合 ≤ 1e-6，面积与解析值（圆柱）对比给误差；
//! - 3 边三角形域：面积、边界贴合、三角化；
//! - 4 条边界点数不同、同一条边带中间顶点；
//! - 边界条数/点数/闭合/退化等错误。

use geom_core::brep::Brep;
use geom_core::math::Point3;
use geom_core::surface::Surface;
use geom_mesh::{tessellate, TessellationOptions};
use geom_nurbs::evaluate_surface;
use geom_ops::{face_area, patch_surface, PatchError};

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn surface(brep: &Brep) -> &Surface {
    &brep.surfaces[brep.faces[0].surface]
}

fn sample(brep: &Brep, u: f64, v: f64) -> Point3 {
    evaluate_surface(surface(brep), u, v).expect("曲面求值应成功")
}

/// 边界折线上每个输入点到曲面的距离上界。
///
/// 通过边界自身的累积弦长参数（含 3 边情形第 3 条边在 0.5 处被劈开）反算
/// 对应的 `(u, v)`，直接求值——这是“边界贴合”的严格测量，不是就近采样。
fn boundary_deviation(brep: &Brep, boundaries: &[Vec<Point3>]) -> f64 {
    let count = boundaries.len();
    let mut maximum: f64 = 0.0;
    for (index, boundary) in boundaries.iter().enumerate() {
        let mut total = 0.0_f64;
        let mut parameters = vec![0.0_f64];
        for window in boundary.windows(2) {
            total += window[0].distance_to(window[1]);
            parameters.push(total);
        }
        for parameter in parameters.iter_mut() {
            *parameter /= total;
        }
        for (position, expected) in boundary.iter().enumerate() {
            let t = parameters[position];
            let uv = match (count, index) {
                (4, 0) | (3, 0) => [t, 0.0],
                (4, 1) | (3, 1) => [1.0, t],
                (4, 2) => [1.0 - t, 1.0],
                (4, 3) => [0.0, 1.0 - t],
                // 3 边：第 3 条边在参数 0.5 处劈成两段，前段是“顶边”
                // （u = 1 - 2t），后段是“左边”（v = 2 - 2t）。
                (3, 2) => {
                    if t <= 0.5 {
                        [1.0 - 2.0 * t, 1.0]
                    } else {
                        [0.0, 2.0 - 2.0 * t]
                    }
                }
                _ => unreachable!("边界数只允许 3 或 4"),
            };
            let actual = sample(brep, uv[0], uv[1]);
            maximum = maximum.max(actual.distance_to(*expected));
        }
    }
    maximum
}

fn square(size: f64) -> Vec<Vec<Point3>> {
    vec![
        vec![point(0.0, 0.0, 0.0), point(size, 0.0, 0.0)],
        vec![point(size, 0.0, 0.0), point(size, size, 0.0)],
        vec![point(size, size, 0.0), point(0.0, size, 0.0)],
        vec![point(0.0, size, 0.0), point(0.0, 0.0, 0.0)],
    ]
}

#[test]
fn planar_square_area_planarity_and_boundary() {
    let boundaries = square(2.0);
    let brep = patch_surface(&boundaries).expect("平面正方形填充应成功");
    assert_eq!(brep.faces.len(), 1);
    assert_eq!(brep.surfaces.len(), 1);
    match surface(&brep) {
        Surface::Nurbs(nurbs) => {
            assert_eq!(nurbs.degree_u, 1);
            assert_eq!(nurbs.degree_v, 1);
            assert!(!nurbs.rational);
        }
        other => panic!("期望 NURBS 曲面，实际 {other:?}"),
    }

    let area = face_area(&brep, 0, 1e-9).expect("面积应可计算");
    assert!((area - 4.0).abs() <= 1e-9, "面积 {area} 应为 4");

    // 平面性：21×21 网格上的 |z| 上界。
    let mut planarity = 0.0_f64;
    for i in 0..=20 {
        for j in 0..=20 {
            planarity = planarity.max(sample(&brep, i as f64 / 20.0, j as f64 / 20.0).z.abs());
        }
    }
    assert!(planarity <= 1e-12, "平面性 {planarity:e} 应 ≤ 1e-12");

    let deviation = boundary_deviation(&brep, &boundaries);
    assert!(deviation <= 1e-6, "边界贴合 {deviation:e} 应 ≤ 1e-6");

    // 三角化链路：网格完整、面积与解析值一致。
    let tessellated = tessellate(&brep, TessellationOptions::default());
    assert!(tessellated.is_complete(), "三角化不应跳过面");
    assert!(!tessellated.mesh.is_empty());
    assert!(
        (tessellated.mesh.area() - 4.0).abs() <= 1e-9,
        "三角化面积 {} 应为 4",
        tessellated.mesh.area()
    );
}

#[test]
fn hyperbolic_paraboloid_matches_analytic_area() {
    // 双曲抛物面 z = u·v：4 条直边 + 非共面角点 (1,1,1)。
    let boundaries = vec![
        vec![point(0.0, 0.0, 0.0), point(1.0, 0.0, 0.0)],
        vec![point(1.0, 0.0, 0.0), point(1.0, 1.0, 1.0)],
        vec![point(1.0, 1.0, 1.0), point(0.0, 1.0, 0.0)],
        vec![point(0.0, 1.0, 0.0), point(0.0, 0.0, 0.0)],
    ];
    let brep = patch_surface(&boundaries).expect("双曲抛物面填充应成功");
    let area = face_area(&brep, 0, 1e-9).expect("面积应可计算");
    // ∫∫ sqrt(1 + u² + v²) du dv（scipy dblquad 参考值）。
    let reference = 1.280_789_275_273_404_f64;
    assert!(
        (area - reference).abs() <= 1e-12,
        "面积 {area:.15} 与解析参考 {reference:.15} 差 {:e}",
        (area - reference).abs()
    );
    assert!(boundary_deviation(&brep, &boundaries) <= 1e-6);
    let tessellated = tessellate(&brep, TessellationOptions::default());
    assert!(tessellated.is_complete());
    assert!(tessellated.mesh.area() > 0.0);
}

#[test]
fn curved_cylinder_boundaries_and_area() {
    // 1/4 圆柱：R=1、高 2；上下圆弧用 32 段折线逼近（曲边）。
    let segments = 32;
    let bottom: Vec<Point3> = (0..=segments)
        .map(|step| {
            let theta = std::f64::consts::FRAC_PI_2 * step as f64 / segments as f64;
            point(theta.cos(), 0.0, theta.sin())
        })
        .collect();
    let top: Vec<Point3> = bottom
        .iter()
        .map(|sample| point(sample.x, 2.0, sample.z))
        .collect();
    let mut top_reversed = top.clone();
    top_reversed.reverse();
    let boundaries = vec![
        bottom.clone(),
        vec![*bottom.last().unwrap(), *top.last().unwrap()],
        top_reversed,
        vec![top[0], bottom[0]],
    ];
    let brep = patch_surface(&boundaries).expect("圆柱面填充应成功");
    let deviation = boundary_deviation(&brep, &boundaries);
    assert!(deviation <= 1e-6, "边界贴合 {deviation:e} 应 ≤ 1e-6");

    // 解析面积 = 弧长 × 高 = (π/2)·1·2 = π；折线化边界的面积误差 O(1/N²)。
    let area = face_area(&brep, 0, 1e-9).expect("面积应可计算");
    let exact = std::f64::consts::PI;
    assert!(
        (area - exact).abs() <= 5e-4,
        "面积 {area:.9} 与解析值 {exact:.9} 差 {:e}",
        (area - exact).abs()
    );
    let tessellated = tessellate(
        &brep,
        TessellationOptions {
            deflection: 1e-4,
            ..TessellationOptions::default()
        },
    );
    assert!(tessellated.is_complete());
    assert!(
        (tessellated.mesh.area() - area).abs() <= 1e-6,
        "三角化面积 {} 与曲面积分 {area} 不一致",
        tessellated.mesh.area()
    );
}

#[test]
fn triangular_domain_patch_area_and_boundaries() {
    let boundaries = vec![
        vec![point(0.0, 0.0, 0.0), point(1.0, 0.0, 0.0)],
        vec![point(1.0, 0.0, 0.0), point(0.0, 1.0, 0.0)],
        vec![point(0.0, 1.0, 0.0), point(0.0, 0.0, 0.0)],
    ];
    let brep = patch_surface(&boundaries).expect("三角形域填充应成功");
    let area = face_area(&brep, 0, 1e-9).expect("面积应可计算");
    assert!((area - 0.5).abs() <= 1e-9, "三角形面积 {area} 应为 0.5");
    let deviation = boundary_deviation(&brep, &boundaries);
    assert!(deviation <= 1e-6, "边界贴合 {deviation:e} 应 ≤ 1e-6");

    let tessellated = tessellate(
        &brep,
        TessellationOptions {
            deflection: 1e-4,
            ..TessellationOptions::default()
        },
    );
    assert!(tessellated.is_complete());
    // 3 边实现把第 3 条边劈成两段，退化角让规则网格在角点附近有 ~1e-5 的
    // 面积过冲（曲面积分仍是精确的 0.5）。
    assert!(
        (tessellated.mesh.area() - 0.5).abs() <= 1e-4,
        "三角化面积 {} 应接近 0.5",
        tessellated.mesh.area()
    );
}

#[test]
fn accepts_different_vertex_counts_and_extra_vertices() {
    // 同一条正方形边界的加密版本：每条边点数不同，但几何仍是 2×2 正方形。
    let boundaries = vec![
        vec![
            point(0.0, 0.0, 0.0),
            point(1.0, 0.0, 0.0),
            point(2.0, 0.0, 0.0),
        ],
        vec![point(2.0, 0.0, 0.0), point(2.0, 2.0, 0.0)],
        vec![
            point(2.0, 2.0, 0.0),
            point(1.0, 2.0, 0.0),
            point(0.0, 2.0, 0.0),
        ],
        vec![point(0.0, 2.0, 0.0), point(0.0, 0.0, 0.0)],
    ];
    let brep = patch_surface(&boundaries).expect("点数不同的边界填充应成功");
    let area = face_area(&brep, 0, 1e-9).expect("面积应可计算");
    assert!((area - 4.0).abs() <= 1e-9, "面积 {area} 应为 4");
    assert!(boundary_deviation(&brep, &boundaries) <= 1e-6);
}

#[test]
fn rejects_invalid_boundary_sets() {
    let empty: Vec<Vec<Point3>> = Vec::new();
    assert_eq!(patch_surface(&empty).unwrap_err().code, "patch.boundaries");
    let two = vec![
        vec![point(0.0, 0.0, 0.0), point(1.0, 0.0, 0.0)],
        vec![point(1.0, 0.0, 0.0), point(0.0, 1.0, 0.0)],
    ];
    assert_eq!(patch_surface(&two).unwrap_err().code, "patch.boundaries");
    let five = vec![
        vec![point(0.0, 0.0, 0.0), point(1.0, 0.0, 0.0)],
        vec![point(1.0, 0.0, 0.0), point(1.0, 1.0, 0.0)],
        vec![point(1.0, 1.0, 0.0), point(0.0, 1.0, 0.0)],
        vec![point(0.0, 1.0, 0.0), point(0.0, 0.0, 0.0)],
        vec![point(0.0, 0.0, 0.0), point(0.0, 0.0, 1.0)],
    ];
    assert_eq!(patch_surface(&five).unwrap_err().code, "patch.boundaries");

    let single_point = vec![
        vec![point(0.0, 0.0, 0.0)],
        vec![point(0.0, 0.0, 0.0), point(1.0, 0.0, 0.0)],
        vec![point(1.0, 0.0, 0.0), point(0.0, 0.0, 0.0)],
    ];
    assert_eq!(
        patch_surface(&single_point).unwrap_err().code,
        "patch.points"
    );

    let non_finite = vec![
        vec![point(f64::NAN, 0.0, 0.0), point(1.0, 0.0, 0.0)],
        vec![point(1.0, 0.0, 0.0), point(1.0, 1.0, 0.0)],
        vec![point(1.0, 1.0, 0.0), point(0.0, 0.0, 0.0)],
    ];
    assert_eq!(patch_surface(&non_finite).unwrap_err().code, "patch.points");
}

#[test]
fn rejects_unclosed_or_degenerate_boundaries() {
    // 正方形最后一条边终点偏移 0.1 ⇒ 不闭合。
    let mut unclosed = square(2.0);
    unclosed[3][1] = point(0.0, 0.1, 0.0);
    assert_eq!(patch_surface(&unclosed).unwrap_err().code, "patch.closed");

    // 一条边界退化成点（去重后 < 2 点）。
    let degenerate = vec![
        vec![point(0.0, 0.0, 0.0), point(1.0, 0.0, 0.0)],
        vec![point(1.0, 0.0, 0.0), point(0.0, 1.0, 0.0)],
        vec![point(0.0, 1.0, 0.0), point(0.0, 1.0, 0.0)],
    ];
    assert_eq!(
        patch_surface(&degenerate).unwrap_err().code,
        "patch.degenerate"
    );
}

#[test]
fn error_display_and_ops_conversion_are_stable() {
    let error = PatchError::new("patch.boundaries", "条数非法");
    assert_eq!(error.code, "patch.boundaries");
    assert_eq!(error.to_string(), "patch.boundaries: 条数非法");
    let ops: geom_ops::OpsError = error.clone().into();
    assert_eq!(ops.code, "patch.boundaries");
    assert_eq!(ops.message, "条数非法");
}
