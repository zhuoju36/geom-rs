//! P2：NURBS 曲面求值的校验边界与规模无关性。
//!
//! 背景：旧实现每次 `evaluate_surface` / `surface_derivatives` 都先跑
//! `validate_nurbs_surface`（整张控制网 + 全部权重），pipe 的 131,712 次采样
//! 因此放大成亿级检查。修复后：
//! - 单点求值只检查本次 de Boor 实际索引的 `(p+1)` 行（局部检查）；
//! - 批量入口 `validate_surface` 完整扫描一次，非法输入仍在 API 边界报错。
//!
//! 这里用**结构性断言**覆盖两点，不依赖墙钟：
//! 1. 各种非法曲面在单点求值/完整校验入口都返回错误；
//! 2. 远离当前 span 的坏控制点不会被单点求值扫描到（证明没有整网格扫描），
//!    但 `validate_surface` 能报出来（证明边界校验没有丢失）。

use geom_core::math::Point3;
use geom_core::surface::{NurbsSurface, Surface};
use geom_nurbs::surface::validate_surface;
use geom_nurbs::{evaluate_surface, surface_derivatives};

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// 基准：2×1 次、3×2 控制点的双线性抛物面片，自然域 `[0,1]²`。
fn base_surface() -> NurbsSurface {
    NurbsSurface {
        degree_u: 2,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![point(0.0, 0.0, 0.0), point(0.0, 1.0, 0.0)],
            vec![point(1.0, 0.0, 1.0), point(1.0, 1.0, 1.0)],
            vec![point(2.0, 0.0, 0.0), point(2.0, 1.0, 0.0)],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    }
}

fn rational_base() -> NurbsSurface {
    let mut surface = base_surface();
    surface.rational = true;
    surface.weights = vec![vec![1.0, 1.0], vec![1.0, 1.0], vec![1.0, 1.0]];
    surface
}

/// 断言曲面在单点求值、偏导、完整校验三处都报同一个错误码。
fn assert_invalid(surface: &NurbsSurface, code: &str) {
    let surface = Surface::Nurbs(surface.clone());
    let evaluate = evaluate_surface(&surface, 0.5, 0.5).unwrap_err();
    assert_eq!(evaluate.code, code, "evaluate_surface 错误码不符");
    let derivatives = surface_derivatives(&surface, 0.5, 0.5).unwrap_err();
    assert_eq!(derivatives.code, code, "surface_derivatives 错误码不符");
    let validated = validate_surface(&surface).unwrap_err();
    assert_eq!(validated.code, code, "validate_surface 错误码不符");
}

#[test]
fn valid_surface_evaluates_and_validates() {
    let surface = Surface::Nurbs(base_surface());
    validate_surface(&surface).expect("合法曲面应通过完整校验");
    let value = evaluate_surface(&surface, 0.5, 0.5).expect("合法曲面应可求值");
    assert!(value.is_finite());
    let partials = surface_derivatives(&surface, 0.5, 0.5).expect("合法曲面应可求偏导");
    assert!(partials.point.is_finite() && partials.du.is_finite() && partials.dv.is_finite());

    let rational = Surface::Nurbs(rational_base());
    validate_surface(&rational).expect("合法有理曲面应通过完整校验");
    let rational_point = evaluate_surface(&rational, 0.25, 0.75).expect("合法有理曲面应可求值");
    assert!(
        rational_point.approx_eq(Point3::new(0.5, 0.75, 0.375), 1e-12),
        "point = {rational_point:?}"
    );
}

#[test]
fn empty_control_grid_is_rejected() {
    let mut surface = base_surface();
    surface.control_points.clear();
    assert_invalid(&surface, "surface.control-points");
}

#[test]
fn non_rectangular_control_grid_is_rejected() {
    let mut surface = base_surface();
    surface.control_points[1].pop();
    // 3 行 2 列，u=0.5 的 span 覆盖全部 3 行 → 局部检查也能发现。
    assert_invalid(&surface, "surface.control-points");
}

#[test]
fn zero_degree_is_rejected() {
    let mut surface = base_surface();
    surface.degree_u = 0;
    assert_invalid(&surface, "surface.degree");
}

#[test]
fn too_few_control_points_is_rejected() {
    let mut surface = base_surface();
    surface.degree_u = 3; // 3 行 < degree + 1 = 4
    assert_invalid(&surface, "surface.degree");
}

#[test]
fn knot_count_mismatch_is_rejected() {
    let mut surface = base_surface();
    surface.knots_u.pop();
    assert_invalid(&surface, "surface.knot-count");
}

#[test]
fn weight_grid_shape_mismatch_is_rejected() {
    let mut surface = rational_base();
    surface.weights[1].pop();
    assert_invalid(&surface, "surface.weights");

    let mut missing_rows = rational_base();
    missing_rows.weights.truncate(2);
    assert_invalid(&missing_rows, "surface.weights");
}

#[test]
fn non_rational_surface_with_weights_is_rejected() {
    let mut surface = base_surface();
    surface.weights = vec![vec![1.0, 1.0], vec![1.0, 1.0], vec![1.0, 1.0]];
    assert_invalid(&surface, "surface.weights");
}

#[test]
fn non_positive_or_non_finite_weight_is_rejected() {
    for weight in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let mut surface = rational_base();
        surface.weights[1][0] = weight;
        // 权重所在行在 u=0.5 的 span 内。
        assert_invalid(&surface, "surface.weights");
    }
}

#[test]
fn non_finite_control_point_in_span_is_rejected() {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut surface = base_surface();
        surface.control_points[1][0] = point(1.0, 0.0, bad);
        assert_invalid(&surface, "surface.control-points");
    }
}

/// 8×2 控制点（2 次），第 0 行放一个 NaN 点；u=1.0 的 span 只覆盖 5..7 行。
///
/// - 单点求值**不应**扫描第 0 行（否则等于每次求值都做整网格校验）；
/// - `validate_surface` 必须报错（批量入口的边界校验不能丢）。
#[test]
fn evaluation_stays_local_but_full_validation_catches_off_span_data() {
    let rows = 8usize;
    let degree_u = 2usize;
    let mut knots_u = vec![0.0; degree_u + 1];
    for index in 1..rows - degree_u {
        knots_u.push(index as f64 / (rows - degree_u) as f64);
    }
    knots_u.extend(std::iter::repeat(1.0).take(degree_u + 1));
    let mut control_points: Vec<Vec<Point3>> = (0..rows)
        .map(|index| vec![point(index as f64, 0.0, 0.0), point(index as f64, 1.0, 0.0)])
        .collect();
    control_points[0][0] = point(f64::NAN, 0.0, 0.0);
    let surface = Surface::Nurbs(NurbsSurface {
        degree_u,
        degree_v: 1,
        knots_u,
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points,
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    });

    // u=1.0 → find_span 返回最后一个 span（行 5..=7），第 0 行不参与求值。
    evaluate_surface(&surface, 1.0, 0.5).expect("span 外的坏点不应影响本次求值");
    surface_derivatives(&surface, 1.0, 0.5).expect("span 外的坏点不应影响本次偏导");
    // 求值到坏点所在 span 时必须报错。
    assert_eq!(
        evaluate_surface(&surface, 0.0, 0.5).unwrap_err().code,
        "surface.control-points"
    );
    // 批量入口仍然完整校验。
    assert_eq!(
        validate_surface(&surface).unwrap_err().code,
        "surface.control-points"
    );
}
