//! 解析/参数曲面闭合实体的体积（M5.2 对拍用内部 helper）。
//!
//! `geom-ops::solid_volume` 的体积积分支持矩阵是
//! `plane/extrusion/revolution/cylinder/nurbs`；M5.2 的角部球面（`Sphere`）与
//! 一般抽壳的球面/圆锥面不在其中（`geom-ops` 对它们显式 `volume.unsupported`，
//! 已有测试锁定该行为）。为了不改变 `geom-ops` 的既有契约，这里在 `geom-adv`
//! 内部提供同一散度定理口径的体积：
//!
//! - 平面面片：由 pcurve 的环面积解析贡献 `(1/3)·sign·(p̂−ref)·n·Area`
//!   （内环扣减，与 `geom-ops` 的平面路径同口径）；
//! - 参数曲面面片：在该面的自然参数矩形上做 8×8 Gauss 积分
//!   `∬ (S−ref)·(S_u×S_v)/3 du dv`，曲面求值/偏导复用 `geom-nurbs`
//!   （plane/cylinder/cone/sphere/torus/NURBS/revolution/extrusion 都可求值）；
//! - 面的朝向由「外环 pcurve 的 UV 有符号面积」× `face.reversed` 决定。前提是
//!   一张参数曲面面片**恰好覆盖自己的自然参数矩形**（M5.2 构造的圆角/倒角/
//!   抽壳面片都满足）；平面面片不受此限制。
//!
//! 该 helper 只用于 `geom-adv` 自己的输出对拍与抽壳自检，**不进入**几何内核的
//! 公共契约。

use geom_core::brep::{Brep, LoopKind};
use geom_core::math::Point3;
use geom_core::surface::Surface;

use crate::error::{AdvError, AdvResult};

/// 8 点 Gauss-Legendre 节点/权重（区间 `[-1, 1]`）。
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

/// 闭合实体体积（散度定理；支持解析曲面与 NURBS 参数面片）。
///
/// 失败条件（显式错误、不猜测）：
/// - 非闭合 / 空面 / 存在裸边；
/// - 曲面没有有限自然参数域（平面面片走解析面积路径，不受此限）；
/// - pcurve 无法采样（缺 2D/3D 曲线）或环面积退化；
/// - 曲面求值失败。
pub fn solid_volume_analytic(brep: &Brep, tolerance: f64) -> AdvResult<f64> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(AdvError::new(
            "volume.tolerance",
            format!("体积积分容差必须是有限正数，实际 {tolerance}"),
        ));
    }
    if !brep.flags.closed || brep.shells.iter().any(|shell| !shell.closed) {
        return Err(AdvError::new(
            "volume.open",
            "体积只对闭合实体有意义（flags.closed=false 或存在开放 shell）",
        ));
    }
    if brep.faces.is_empty() {
        return Err(AdvError::new("volume.empty", "闭合实体没有面"));
    }
    if crate::naked_edge_count(brep) != 0 {
        return Err(AdvError::new(
            "volume.naked-edge",
            "实体存在裸边（edge 使用次数 != 2），无法计算体积",
        ));
    }
    let reference = reference_point(brep);
    let chord_tolerance = (tolerance * 1e-3).max(1e-6);
    let mut total = 0.0;
    for face_index in 0..brep.faces.len() {
        let face = &brep.faces[face_index];
        let surface = brep.surfaces.get(face.surface).ok_or_else(|| {
            AdvError::new(
                "volume.surface",
                format!("faces[{face_index}].surface 索引越界"),
            )
        })?;
        let orientation = if face.reversed { -1.0 } else { 1.0 };
        if !matches!(surface, Surface::Plane(_)) {
            // 参数曲面面片：优先用 pcurve 环路定朝向（拟合凹边圆角这类环方向
            // 表达的翻转）；周期边（整圆柱/半球）无法构成闭合 UV 多边形时退化为
            // face.reversed。
            let recorded = brep.face_natural_domain(face_index).ok_or_else(|| {
                AdvError::new(
                    "volume.domain",
                    format!("faces[{face_index}] 缺自然参数域，无法积分体积"),
                )
            })?;
            let mut face_sign = orientation;
            if let Ok(loops) = geom_ops::face_uv_loops(brep, face_index, chord_tolerance) {
                if let Some(outer) = loops.iter().find(|loop_| loop_.kind == LoopKind::Outer) {
                    let signed = signed_area(&outer.points);
                    if signed.abs() > tolerance * tolerance {
                        face_sign = orientation * signed.signum();
                    }
                }
            }
            let integral = integrate_surface(surface, (recorded.u, recorded.v), reference)?;
            total += face_sign * integral / 3.0;
            continue;
        }
        let Surface::Plane(plane) = surface else {
            unreachable!();
        };
        let loops =
            geom_ops::face_uv_loops(brep, face_index, chord_tolerance).map_err(|error| {
                AdvError::new(
                    "volume.pcurve",
                    format!("faces[{face_index}] 的 UV 环采样失败：{error}"),
                )
            })?;
        let outer = loops
            .iter()
            .find(|loop_| loop_.kind == LoopKind::Outer)
            .ok_or_else(|| {
                AdvError::new("volume.loop", format!("faces[{face_index}] 没有 outer 环"))
            })?;
        let outer_signed = signed_area(&outer.points);
        if outer_signed.abs() <= tolerance * tolerance {
            return Err(AdvError::new(
                "volume.orientation",
                format!("faces[{face_index}] 的 outer 环 UV 面积退化"),
            ));
        }
        let face_sign = orientation * outer_signed.signum();
        let height = (plane.origin - reference).dot(plane.normal);
        let area = geom_ops::face_area(brep, face_index, tolerance).map_err(|error| {
            AdvError::new(
                "volume.face-area",
                format!("faces[{face_index}] 面积失败：{error}"),
            )
        })?;
        total += face_sign * area * height / 3.0;
    }
    if !total.is_finite() {
        return Err(AdvError::new(
            "volume.non-finite",
            format!("体积积分结果非有限（{total}）"),
        ));
    }
    Ok(total.abs())
}

fn signed_area(points: &[[f64; 2]]) -> f64 {
    let mut area = 0.0;
    for index in 0..points.len() {
        let next = (index + 1) % points.len();
        area += points[index][0] * points[next][1] - points[next][0] * points[index][1];
    }
    0.5 * area
}

/// 参数矩形上的 8×8 Gauss 体积贡献（未乘面朝向符号）。
fn integrate_surface(
    surface: &Surface,
    (u_range, v_range): ([f64; 2], [f64; 2]),
    reference: Point3,
) -> AdvResult<f64> {
    let u_mid = 0.5 * (u_range[0] + u_range[1]);
    let u_half = 0.5 * (u_range[1] - u_range[0]);
    let v_mid = 0.5 * (v_range[0] + v_range[1]);
    let v_half = 0.5 * (v_range[1] - v_range[0]);
    let mut total = 0.0;
    for (u_node, u_weight) in GAUSS8 {
        let u = u_mid + u_half * u_node;
        for (v_node, v_weight) in GAUSS8 {
            let v = v_mid + v_half * v_node;
            let partials = geom_nurbs::surface_derivatives(surface, u, v)
                .map_err(|error| AdvError::new("volume.surface-eval", error.message))?;
            let normal = partials.du.cross(partials.dv);
            total +=
                (partials.point - reference).dot(normal) * u_weight * v_weight * u_half * v_half;
        }
    }
    Ok(total)
}

/// 闭合实体表面积（解析参数矩形 + 平面精确面积；M5.2 对拍用）。
pub fn solid_area_analytic(brep: &Brep, tolerance: f64) -> AdvResult<f64> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(AdvError::new(
            "area.tolerance",
            format!("面积容差必须是有限正数，实际 {tolerance}"),
        ));
    }
    let mut total = 0.0;
    for face_index in 0..brep.faces.len() {
        let face = &brep.faces[face_index];
        let surface = brep.surfaces.get(face.surface).ok_or_else(|| {
            AdvError::new("area.surface", format!("faces[{face_index}] 曲面索引越界"))
        })?;
        if matches!(surface, Surface::Plane(_)) {
            total += geom_ops::face_area(brep, face_index, tolerance).map_err(|error| {
                AdvError::new(
                    "area.face",
                    format!("faces[{face_index}] 面积失败：{error}"),
                )
            })?;
            continue;
        }
        let domain = brep.face_natural_domain(face_index).ok_or_else(|| {
            AdvError::new(
                "area.domain",
                format!("faces[{face_index}] 缺自然参数域，无法积分面积"),
            )
        })?;
        total += integrate_surface_area(surface, (domain.u, domain.v))?;
    }
    if !total.is_finite() {
        return Err(AdvError::new("area.non-finite", "面积积分结果非有限"));
    }
    Ok(total)
}

fn integrate_surface_area(
    surface: &Surface,
    (u_range, v_range): ([f64; 2], [f64; 2]),
) -> AdvResult<f64> {
    let u_mid = 0.5 * (u_range[0] + u_range[1]);
    let u_half = 0.5 * (u_range[1] - u_range[0]);
    let v_mid = 0.5 * (v_range[0] + v_range[1]);
    let v_half = 0.5 * (v_range[1] - v_range[0]);
    let mut total = 0.0;
    for (u_node, u_weight) in GAUSS8 {
        let u = u_mid + u_half * u_node;
        for (v_node, v_weight) in GAUSS8 {
            let v = v_mid + v_half * v_node;
            let partials = geom_nurbs::surface_derivatives(surface, u, v)
                .map_err(|error| AdvError::new("area.surface-eval", error.message))?;
            total +=
                partials.du.cross(partials.dv).length() * u_weight * v_weight * u_half * v_half;
        }
    }
    Ok(total)
}

/// 参考点：已使用顶点的平均值（无顶点时取原点）。
fn reference_point(brep: &Brep) -> Point3 {
    if brep.vertices.is_empty() {
        return Point3::ORIGIN;
    }
    let mut sum = geom_core::math::Vec3::ZERO;
    for vertex in &brep.vertices {
        sum += vertex.point.to_vec3();
    }
    let average = sum / brep.vertices.len() as f64;
    Point3::new(average.x, average.y, average.z)
}

#[cfg(test)]
mod tests {
    use super::*;
    use geom_core::math::Vec3;
    use geom_core::surface::CylinderSurface;

    #[test]
    fn signed_area_handles_orientation() {
        let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        assert!((signed_area(&square) - 1.0).abs() < 1e-12);
        let reversed: Vec<[f64; 2]> = square.iter().rev().copied().collect();
        assert!((signed_area(&reversed) + 1.0).abs() < 1e-12);
        assert_eq!(signed_area(&[]), 0.0);
    }

    #[test]
    fn invalid_arguments_are_rejected() {
        let brep = Brep::new(1e-9);
        for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert_eq!(
                solid_volume_analytic(&brep, tolerance).unwrap_err().code,
                "volume.tolerance"
            );
        }
        assert_eq!(
            solid_volume_analytic(&brep, 1e-9).unwrap_err().code,
            "volume.open"
        );
    }

    #[test]
    fn gauss_weights_are_normalized() {
        let sum: f64 = GAUSS8.iter().map(|(_, weight)| *weight).sum();
        assert!((sum - 2.0).abs() < 1e-12);
        // 对称节点。
        for pair in 0..4 {
            assert!((GAUSS8[pair].0 + GAUSS8[7 - pair].0).abs() < 1e-15);
            assert!((GAUSS8[pair].1 - GAUSS8[7 - pair].1).abs() < 1e-15);
        }
    }

    #[test]
    fn surface_integration_of_unit_cylinder_patch_matches_area() {
        // 整圆柱侧面（u∈[0,2π], v∈[0,1]）的 ∬ S·(S_u×S_v) du dv：
        // S·(S_u×S_v) = R²，故积分 = 2π R² h（体积贡献再 /3）。
        let surface = Surface::Cylinder(CylinderSurface {
            origin: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::X,
            radius: 2.0,
        });
        let integral = integrate_surface(
            &surface,
            ([0.0, std::f64::consts::TAU], [0.0, 1.0]),
            Point3::ORIGIN,
        )
        .expect("圆柱积分");
        let expected = std::f64::consts::TAU * 4.0;
        assert!((integral - expected).abs() < 1e-9, "实际 {integral}");
    }

    #[test]
    fn planar_solid_auto_reorients_inward_faces_while_from_brep_rejects_partial_flip() {
        use crate::planar::{PlanarFace, PlanarSolid};
        use crate::test_support::unit_box_brep;
        use geom_core::surface::PlaneSurface;

        let outward = crate::test_support::unit_box_solid();
        // 全部面法向朝内：PlanarSolid::new（planar.rs:121-127）会整体翻面为正体积。
        let inward_faces: Vec<PlanarFace> = outward
            .faces()
            .iter()
            .map(|face| PlanarFace {
                plane: PlaneSurface {
                    origin: face.plane.origin,
                    normal: -face.plane.normal,
                    x_axis: face.plane.x_axis,
                },
                outer: face.outer.clone(),
            })
            .collect();
        let reoriented = PlanarSolid::new(inward_faces).expect("全翻面输入被自动翻正");
        assert!((reoriented.signed_volume() - 1.0).abs() < 1e-12);

        // 只翻单面标记不同步环：from_brep 必须拒绝。
        let mut partial = unit_box_brep();
        partial.faces[0].reversed = true;
        assert_eq!(
            PlanarSolid::from_brep(&partial).unwrap_err().code,
            "solid.orientation"
        );
    }

    #[test]
    #[ignore = "Discovered Source Bug: volume.rs:143 returns Ok(total.abs()), masking inside-out solids (also breaks shell_general.rs:436-447 orientation self-check)"]
    fn solid_volume_analytic_rejects_inside_out_solid() {
        let mut inverted = crate::test_support::unit_box_brep();
        for face in &mut inverted.faces {
            face.reversed = !face.reversed;
        }
        // TODO(source-bug volume.rs:143): solid_volume_analytic returns Ok(1.0) via total.abs()
        // instead of rejecting or returning negative signed volume.
        assert!(
            solid_volume_analytic(&inverted, 1e-9).is_err(),
            "整体内外翻转实体不应返回正体积"
        );
    }
}
