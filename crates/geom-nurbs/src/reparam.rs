//! R7：曲线/曲面的**重参数化**与规范域。
//!
//! 目标：在不改变几何的前提下，把参数域换成调用方要求的 `new_domain`；能精确
//! 表达的重建必须**逐点保持**几何，不能表达的显式报 unsupported——绝不返回一条
//! “参数域看起来对了、几何已经变了”的曲线。
//!
//! 策略（[`ReparameterizePlan`]）：
//!
//! | 类型 | 策略 | 精确性 |
//! |---|---|---|
//! | NURBS 曲线 | 结点向量仿射变换 `k' = a + (k - k0)·scale` | 精确（B-spline 基函数性质） |
//! | NURBS 曲面 | u/v 结点向量分别仿射 | 精确 |
//! | PolyCurve | 仿射映射所有 `segmentDomains`（段类型/连续性保留） | 精确 |
//! | Line/Polyline | 目标域 == 类型自然域 → 原样；否则**精确转 NURBS** 后仿射（结果类型变为 `Nurbs`，仍是线性参数） | 精确 |
//! | Arc/Ellipse | 角度就是类型自然参数；换域会破坏“角度线性”语义 → 目标域不同即显式 unsupported | 显式拒绝 |
//! | Revolution/Extrusion | 改显式 `uDomain`/`vDomain`，求值时映射回内在参数 | 精确 |
//! | plane/cylinder/cone/sphere/torus | 内在参数化不可存储 → 目标域等于自然域时原样，否则 unsupported | 显式拒绝 |
//!
//! 规范域（[`domain_is_natural`]）：Line/Polyline 为 `[0,1]`；Arc/Ellipse 为角度
//! 区间（生来如此）；PolyCurve 为各段自然域长度累加；NURBS 为 `[0,1]`。
//! [`normalize_domain`] 把能归一的曲线归一到规范域。

use geom_core::surface::{RevolutionSurface, Surface};
use geom_core::{Curve, NurbsCurve, NurbsSurface, PolyCurve};

use crate::curve::{any_domain, curve_domain, to_nurbs};
use crate::error::{NurbsError, NurbsResult};

/// 重参数化采用的策略（用于报告/测试，不改变结果几何）。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReparameterizePlan {
    /// 目标域就是当前域，没有改动。
    Identity,
    /// NURBS 结点向量仿射变换。
    KnotAffine,
    /// 复合曲线 `segmentDomains` 仿射映射。
    SegmentDomains,
    /// 类型化曲线精确转 NURBS 后做结点仿射（结果类型变为 `Nurbs`）。
    RebuildNurbs,
    /// 旋转/拉伸曲面写显式 `uDomain`/`vDomain`。
    SurfaceDomain,
}

impl ReparameterizePlan {
    /// 策略名（报告/日志用）。
    pub fn name(self) -> &'static str {
        match self {
            Self::Identity => "identity",
            Self::KnotAffine => "knot-affine",
            Self::SegmentDomains => "segment-domains",
            Self::RebuildNurbs => "rebuild-nurbs",
            Self::SurfaceDomain => "surface-domain",
        }
    }
}

fn validate_domain(domain: [f64; 2], what: &'static str) -> NurbsResult<()> {
    if !domain[0].is_finite() || !domain[1].is_finite() || domain[1] <= domain[0] {
        return Err(NurbsError::new(
            what,
            format!(
                "目标参数域必须是有限且递增的区间，实际为 [{}, {}]",
                domain[0], domain[1]
            ),
        ));
    }
    Ok(())
}

fn domains_equal(first: [f64; 2], second: [f64; 2]) -> bool {
    // 无界域（解析曲面的 ±∞）先按位相等判断：∞ - ∞ 是 NaN，不能走容差比较。
    if first[0] == second[0] && first[1] == second[1] {
        return true;
    }
    if !first[0].is_finite()
        || !first[1].is_finite()
        || !second[0].is_finite()
        || !second[1].is_finite()
    {
        return false;
    }
    let scale = first[0]
        .abs()
        .max(first[1].abs())
        .max(second[0].abs())
        .max(second[1].abs())
        .max(1.0);
    let tolerance = 1e-12 * scale;
    (first[0] - second[0]).abs() <= tolerance && (first[1] - second[1]).abs() <= tolerance
}

/// 把 NURBS 曲线的结点向量从当前域仿射到 `new_domain`（几何逐点不变）。
fn affine_nurbs_curve(curve: &NurbsCurve, new_domain: [f64; 2]) -> NurbsResult<NurbsCurve> {
    let domain = curve_domain(curve)?;
    if domains_equal(domain, new_domain) {
        return Ok(curve.clone());
    }
    let scale = (new_domain[1] - new_domain[0]) / (domain[1] - domain[0]);
    let knots = curve
        .knots
        .iter()
        .map(|knot| new_domain[0] + (knot - domain[0]) * scale)
        .collect();
    Ok(NurbsCurve {
        knots,
        ..curve.clone()
    })
}

/// 把 NURBS 曲面某个方向的结点向量仿射到新域。
fn affine_knots(knots: &[f64], old: [f64; 2], new: [f64; 2]) -> Vec<f64> {
    if domains_equal(old, new) {
        return knots.to_vec();
    }
    let scale = (new[1] - new[0]) / (old[1] - old[0]);
    knots
        .iter()
        .map(|knot| new[0] + (knot - old[0]) * scale)
        .collect()
}

/// 曲线重参数化（返回曲线；策略见 [`reparameterize_curve_with_plan`]）。
pub fn reparameterize_curve(curve: &Curve, new_domain: [f64; 2]) -> NurbsResult<Curve> {
    Ok(reparameterize_curve_with_plan(curve, new_domain)?.0)
}

/// 曲线重参数化 + 策略报告。
///
/// 几何保证：`evaluate_any(结果, t')` == `evaluate_any(原曲线, 逆映射(t'))`；
/// 类型化曲线在需要换域时会变成 `Nurbs`（这是类型契约的一部分，文档明示）。
pub fn reparameterize_curve_with_plan(
    curve: &Curve,
    new_domain: [f64; 2],
) -> NurbsResult<(Curve, ReparameterizePlan)> {
    validate_domain(new_domain, "reparameterize.domain")?;
    let natural = any_domain(curve)
        .ok_or_else(|| NurbsError::new("reparameterize.domain", "曲线自身参数域非法"))?;
    if domains_equal(natural, new_domain) {
        return Ok((curve.clone(), ReparameterizePlan::Identity));
    }
    match curve {
        Curve::Nurbs(nurbs) => Ok((
            Curve::Nurbs(affine_nurbs_curve(nurbs, new_domain)?),
            ReparameterizePlan::KnotAffine,
        )),
        Curve::PolyCurve(polycurve) => {
            polycurve
                .domain()
                .ok_or_else(|| NurbsError::new("reparameterize.domain", "复合曲线参数域非法"))?;
            let old = natural;
            let scale = (new_domain[1] - new_domain[0]) / (old[1] - old[0]);
            let domains: Vec<[f64; 2]> = polycurve
                .segment_domains
                .iter()
                .map(|domain| {
                    [
                        new_domain[0] + (domain[0] - old[0]) * scale,
                        new_domain[0] + (domain[1] - old[0]) * scale,
                    ]
                })
                .collect();
            let rebuilt = PolyCurve::from_segments_with_domains(
                polycurve.segments.clone(),
                domains,
                polycurve.continuity.clone(),
                polycurve.closed,
            )
            .ok_or_else(|| {
                NurbsError::new(
                    "reparameterize.polycurve",
                    "复合曲线段参数域仿射后不再合法（段域必须首尾相接且递增）",
                )
            })?;
            let rebuilt = PolyCurve {
                reversed: polycurve.reversed,
                ..rebuilt
            };
            Ok((Curve::PolyCurve(rebuilt), ReparameterizePlan::SegmentDomains))
        }
        // Line/Polyline：类型域是线性 `[0,1]`，精确转 NURBS 后仍是同一线性参数，
        // 可以安全换域（结果类型变为 Nurbs）。
        Curve::Line(_) | Curve::Polyline(_) => {
            let nurbs = to_nurbs(curve)?;
            Ok((
                Curve::Nurbs(affine_nurbs_curve(&nurbs, new_domain)?),
                ReparameterizePlan::RebuildNurbs,
            ))
        }
        // Arc/Ellipse 的参数就是角度。角度 → 任意新域的仿射映射无法用同一
        // 有理二次表示精确表达（正弦/正切映射不是仿射），所以显式拒绝，而不是
        // 偷偷换成 NURBS 的另一种（非角度线性）参数化。
        Curve::Arc(_) | Curve::Ellipse(_) => Err(NurbsError::new(
            "reparameterize.unsupported",
            "圆弧/椭圆的参数是角度，无法在不改变“角度线性”语义的前提下仿射换域；             需要自由参数化时请先转成 NURBS 再 reparameterize",
        )),
    }
}

/// 曲线是否已在其**规范参数域**上。
///
/// - Line/Polyline：恒 `true`（类型定义就是 `[0,1]`）；
/// - Arc/Ellipse：恒 `true`（角度区间就是类型自然域）；
/// - PolyCurve：`segmentDomains` 恰为各段自然域长度累加、首段从 0 开始；
/// - NURBS：结点域为 `[0,1]`（规范域；其它结点域仍合法，只是未归一）。
pub fn domain_is_natural(curve: &Curve) -> bool {
    match curve {
        Curve::Nurbs(nurbs) => nurbs
            .knot_domain()
            .is_some_and(|domain| domains_equal(domain, [0.0, 1.0])),
        Curve::PolyCurve(polycurve) => {
            if polycurve.segments.len() != polycurve.segment_domains.len() {
                return false;
            }
            let mut cursor = 0.0;
            for (segment, domain) in polycurve
                .segments
                .iter()
                .zip(polycurve.segment_domains.iter())
            {
                let Some(natural) = any_domain(segment) else {
                    return false;
                };
                let span = natural[1] - natural[0];
                if !span.is_finite() || span <= 0.0 {
                    return false;
                }
                let expected = [cursor, cursor + span];
                if !domains_equal(*domain, expected) {
                    return false;
                }
                cursor += span;
            }
            true
        }
        Curve::Line(_) | Curve::Polyline(_) | Curve::Arc(_) | Curve::Ellipse(_) => true,
    }
}

/// 把曲线归一到规范参数域（见 [`domain_is_natural`]）。
///
/// - NURBS：重参数化到 `[0,1]`；
/// - PolyCurve：按各段自然域长度重建 `segmentDomains`（段类型/连续性保留）；
/// - 类型化曲线：已是规范域，原样返回。
pub fn normalize_domain(curve: &Curve) -> NurbsResult<Curve> {
    if domain_is_natural(curve) {
        return Ok(curve.clone());
    }
    match curve {
        Curve::Nurbs(_) => reparameterize_curve(curve, [0.0, 1.0]),
        Curve::PolyCurve(polycurve) => {
            let rebuilt = PolyCurve::new(polycurve.segments.clone(), polycurve.continuity.clone())
                .ok_or_else(|| {
                    NurbsError::new("normalize.polycurve", "复合曲线归一失败（段域非法）")
                })?;
            Ok(Curve::PolyCurve(PolyCurve {
                reversed: polycurve.reversed,
                ..rebuilt
            }))
        }
        _ => Ok(curve.clone()),
    }
}

/// 曲面重参数化：u/v 两个方向都必须给有限递增域。
///
/// 支持的变体：NURBS（结点仿射，精确）、Revolution/Extrusion（写显式域，
/// 求值映射保几何）。解析曲面（plane/cylinder/cone/sphere/torus）没有可存储的
/// 参数域 → 显式 unsupported（目标域等于自然域时返回原样）。
pub fn reparameterize_surface(
    surface: &Surface,
    u_domain: [f64; 2],
    v_domain: [f64; 2],
) -> NurbsResult<Surface> {
    Ok(reparameterize_surface_with_plan(surface, u_domain, v_domain)?.0)
}

/// 曲面重参数化 + 策略报告。
pub fn reparameterize_surface_with_plan(
    surface: &Surface,
    u_domain: [f64; 2],
    v_domain: [f64; 2],
) -> NurbsResult<(Surface, ReparameterizePlan)> {
    match surface {
        Surface::Nurbs(nurbs) => {
            let (old_u, old_v) = nurbs
                .knot_domain()
                .ok_or_else(|| NurbsError::new("reparameterize.surface", "NURBS 曲面结点域非法"))?;
            if domains_equal(old_u, u_domain) && domains_equal(old_v, v_domain) {
                return Ok((surface.clone(), ReparameterizePlan::Identity));
            }
            validate_domain(u_domain, "reparameterize.u-domain")?;
            validate_domain(v_domain, "reparameterize.v-domain")?;
            let rebuilt = NurbsSurface {
                knots_u: affine_knots(&nurbs.knots_u, old_u, u_domain),
                knots_v: affine_knots(&nurbs.knots_v, old_v, v_domain),
                ..nurbs.clone()
            };
            Ok((Surface::Nurbs(rebuilt), ReparameterizePlan::KnotAffine))
        }
        Surface::Revolution(revolution) => {
            let natural_u = revolution.u_domain.unwrap_or([0.0, std::f64::consts::TAU]);
            let natural = crate::curve::any_domain(&revolution.curve).unwrap_or([0.0, 1.0]);
            let natural_v = revolution.v_domain.unwrap_or(natural);
            if domains_equal(natural_u, u_domain) && domains_equal(natural_v, v_domain) {
                return Ok((surface.clone(), ReparameterizePlan::Identity));
            }
            validate_domain(u_domain, "reparameterize.u-domain")?;
            validate_domain(v_domain, "reparameterize.v-domain")?;
            let rebuilt = RevolutionSurface {
                u_domain: Some(u_domain),
                v_domain: Some(v_domain),
                ..revolution.clone()
            };
            Ok((
                Surface::Revolution(rebuilt),
                ReparameterizePlan::SurfaceDomain,
            ))
        }
        Surface::Extrusion(extrusion) => {
            let natural = crate::curve::any_domain(&extrusion.profile).unwrap_or([0.0, 1.0]);
            let natural_u = extrusion
                .u_domain
                .unwrap_or([f64::NEG_INFINITY, f64::INFINITY]);
            let natural_v = extrusion.v_domain.unwrap_or(natural);
            if domains_equal(natural_u, u_domain) && domains_equal(natural_v, v_domain) {
                return Ok((surface.clone(), ReparameterizePlan::Identity));
            }
            validate_domain(u_domain, "reparameterize.u-domain")?;
            validate_domain(v_domain, "reparameterize.v-domain")?;
            let rebuilt = geom_core::surface::ExtrusionSurface {
                u_domain: Some(u_domain),
                v_domain: Some(v_domain),
                ..extrusion.clone()
            };
            Ok((
                Surface::Extrusion(rebuilt),
                ReparameterizePlan::SurfaceDomain,
            ))
        }
        other => {
            // 解析曲面：自然域可能无界（plane/cylinder v），无法用有限域精确
            // 表达“重参数化”。目标域恰好等于自然域时仍是恒等。
            let natural = other.natural_domain();
            if let Some((u, v)) = natural {
                if domains_equal(u, u_domain) && domains_equal(v, v_domain) {
                    return Ok((surface.clone(), ReparameterizePlan::Identity));
                }
            }
            Err(NurbsError::new(
                "reparameterize.unsupported",
                format!(
                    "曲面 kind={} 的解析参数化不可存储，无法重参数化；\
                     需要自由参数化时请先转成 NURBS",
                    other.kind()
                ),
            ))
        }
    }
}

/// 曲面是否已在规范参数域：NURBS 双 `[0,1]`；旋转/拉伸没有显式非规范域；
/// 解析曲面恒 `true`（域由类型定义）。
pub fn surface_domain_is_natural(surface: &Surface) -> bool {
    match surface {
        Surface::Nurbs(nurbs) => nurbs
            .knot_domain()
            .is_some_and(|(u, v)| domains_equal(u, [0.0, 1.0]) && domains_equal(v, [0.0, 1.0])),
        Surface::Revolution(revolution) => {
            let u = revolution.u_domain.unwrap_or([0.0, std::f64::consts::TAU]);
            let natural = crate::curve::any_domain(&revolution.curve).unwrap_or([0.0, 1.0]);
            let v = revolution.v_domain.unwrap_or(natural);
            domains_equal(u, [0.0, std::f64::consts::TAU]) && domains_equal(v, natural)
        }
        Surface::Extrusion(extrusion) => {
            let natural = crate::curve::any_domain(&extrusion.profile).unwrap_or([0.0, 1.0]);
            extrusion.u_domain.is_none()
                && extrusion
                    .v_domain
                    .map_or(true, |domain| domains_equal(domain, natural))
        }
        _ => true,
    }
}

/// 把曲面归一到规范域：NURBS → 双 `[0,1]`；旋转/拉伸清空显式域（回到默认
/// 推导）；解析曲面原样。
pub fn normalize_surface_domain(surface: &Surface) -> NurbsResult<Surface> {
    if surface_domain_is_natural(surface) {
        return Ok(surface.clone());
    }
    match surface {
        Surface::Nurbs(_) => reparameterize_surface(surface, [0.0, 1.0], [0.0, 1.0]),
        Surface::Revolution(revolution) => Ok(Surface::Revolution(RevolutionSurface {
            u_domain: None,
            v_domain: None,
            ..revolution.clone()
        })),
        Surface::Extrusion(extrusion) => {
            Ok(Surface::Extrusion(geom_core::surface::ExtrusionSurface {
                u_domain: None,
                v_domain: None,
                ..extrusion.clone()
            }))
        }
        _ => Ok(surface.clone()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::evaluate_any;
    use crate::surface::evaluate_surface;
    use geom_core::surface::{RevolutionSurface, Surface};
    use geom_core::{ArcCurve, LineCurve, Point3, Vec3};

    fn line() -> Curve {
        Curve::Line(LineCurve {
            reversed: false,
            start: Point3::new(0.0, 0.0, 0.0),
            end: Point3::new(2.0, 0.0, 0.0),
        })
    }

    fn fixed_nurbs() -> NurbsCurve {
        NurbsCurve {
            reversed: false,
            degree: 2,
            knots: vec![2.0, 2.0, 2.0, 5.0, 5.0, 5.0],
            control_points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
            ],
            weights: Vec::new(),
            rational: false,
            closed: false,
            periodic: false,
        }
    }

    #[test]
    fn nurbs_reparameterize_preserves_points() {
        let curve = Curve::Nurbs(fixed_nurbs());
        let (mapped, plan) = reparameterize_curve_with_plan(&curve, [-1.0, 4.0]).unwrap();
        assert_eq!(plan, ReparameterizePlan::KnotAffine);
        assert_eq!(any_domain(&mapped), Some([-1.0, 4.0]));
        // 参数仿射映射后求值点逐点一致。
        for step in 0..=10 {
            let t = step as f64 / 10.0;
            let source = 2.0 + t * 3.0;
            let target = -1.0 + t * 5.0;
            let expected = evaluate_any(&curve, source).unwrap();
            let actual = evaluate_any(&mapped, target).unwrap();
            assert!(actual.distance_to(expected) <= 1e-12, "step {step}");
        }
    }

    #[test]
    fn typed_line_reparameterize_rebuilds_nurbs() {
        let curve = line();
        let (mapped, plan) = reparameterize_curve_with_plan(&curve, [10.0, 20.0]).unwrap();
        assert_eq!(plan, ReparameterizePlan::RebuildNurbs);
        assert!(matches!(mapped, Curve::Nurbs(_)));
        for step in 0..=10 {
            let t = step as f64 / 10.0;
            let expected = evaluate_any(&curve, t).unwrap();
            let actual = evaluate_any(&mapped, 10.0 + t * 10.0).unwrap();
            assert!(actual.distance_to(expected) <= 1e-12, "step {step}");
        }
    }

    #[test]
    fn arc_reparameterize_is_explicitly_unsupported() {
        let arc = Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius: 1.0,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::FRAC_PI_2,
        });
        // 目标域 == 自然角度区间 → 恒等。
        let (mapped, plan) =
            reparameterize_curve_with_plan(&arc, [0.0, std::f64::consts::FRAC_PI_2]).unwrap();
        assert_eq!(plan, ReparameterizePlan::Identity);
        assert_eq!(mapped, arc);
        assert_eq!(
            reparameterize_curve(&arc, [0.0, std::f64::consts::FRAC_PI_2]).unwrap(),
            arc
        );
        // 换成其它域会破坏角度参数语义 → 显式 unsupported，不偷偷改变参数化。
        let error = reparameterize_curve(&arc, [0.0, 1.0]).unwrap_err();
        assert_eq!(error.code, "reparameterize.unsupported");
    }

    #[test]
    fn identity_when_domain_unchanged() {
        let curve = line();
        let (mapped, plan) = reparameterize_curve_with_plan(&curve, [0.0, 1.0]).unwrap();
        assert_eq!(plan, ReparameterizePlan::Identity);
        assert_eq!(mapped, curve);
    }

    #[test]
    fn normalize_domain_nurbs_and_polycurve() {
        let nurbs = Curve::Nurbs(fixed_nurbs());
        assert!(!domain_is_natural(&nurbs));
        let normalized = normalize_domain(&nurbs).unwrap();
        assert!(domain_is_natural(&normalized));
        assert_eq!(any_domain(&normalized), Some([0.0, 1.0]));

        let polycurve = Curve::PolyCurve(
            PolyCurve::from_segments_with_domains(
                vec![line()],
                vec![[3.0, 4.0]],
                Vec::new(),
                false,
            )
            .unwrap(),
        );
        assert!(!domain_is_natural(&polycurve));
        let normalized = normalize_domain(&polycurve).unwrap();
        assert!(domain_is_natural(&normalized));
        assert_eq!(any_domain(&normalized), Some([0.0, 1.0]));
    }

    #[test]
    fn polycurve_reparameterize_maps_segment_domains() {
        let second = Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::new(1.0, 0.0, 0.0),
            radius: 1.0,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::FRAC_PI_2,
        });
        let polycurve = Curve::PolyCurve(PolyCurve::new(vec![line(), second], Vec::new()).unwrap());
        let before = any_domain(&polycurve).unwrap();
        let (mapped, plan) = reparameterize_curve_with_plan(&polycurve, [0.0, 10.0]).unwrap();
        assert_eq!(plan, ReparameterizePlan::SegmentDomains);
        let Curve::PolyCurve(mapped_polycurve) = &mapped else {
            panic!("期望 PolyCurve");
        };
        assert!(domains_equal(
            mapped_polycurve.domain().unwrap(),
            [0.0, 10.0]
        ));
        // 段域按比例压缩，几何求值点不变。
        for step in 0..=10 {
            let t = step as f64 / 10.0;
            let expected =
                evaluate_any(&polycurve, before[0] + t * (before[1] - before[0])).unwrap();
            let actual = evaluate_any(&mapped, t * 10.0).unwrap();
            assert!(actual.distance_to(expected) <= 1e-12, "step {step}");
        }
    }

    #[test]
    fn nurbs_surface_reparameterize_preserves_points() {
        let surface = Surface::Nurbs(NurbsSurface {
            degree_u: 1,
            degree_v: 1,
            knots_u: vec![2.0, 2.0, 3.0, 3.0],
            knots_v: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
                vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
            ],
            weights: Vec::new(),
            rational: false,
            periodic_u: false,
            periodic_v: false,
        });
        let mapped = reparameterize_surface(&surface, [0.0, 1.0], [-2.0, 2.0]).unwrap();
        assert_eq!(mapped.natural_domain(), Some(([0.0, 1.0], [-2.0, 2.0])));
        for i in 0..=4 {
            for j in 0..=4 {
                let u = 2.0 + 1.0 * i as f64 / 4.0;
                let v = j as f64 / 4.0;
                let expected = evaluate_surface(&surface, u, v).unwrap();
                let actual = evaluate_surface(&mapped, u - 2.0, -2.0 + v * 4.0).unwrap();
                assert!(actual.distance_to(expected) <= 1e-12, "{i},{j}");
            }
        }
    }

    #[test]
    fn analytic_surface_reparameterize_is_explicitly_unsupported() {
        let surface = Surface::Cylinder(geom_core::surface::CylinderSurface {
            origin: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::X,
            radius: 1.0,
        });
        // 自然域恒等 → 原样。
        let natural = surface.natural_domain().unwrap();
        assert_eq!(
            reparameterize_surface(&surface, natural.0, natural.1).unwrap(),
            surface
        );
        // 换域 → 显式 unsupported。
        let error = reparameterize_surface(&surface, [0.0, 1.0], [-1.0, 1.0]).unwrap_err();
        assert_eq!(error.code, "reparameterize.unsupported");
    }

    #[test]
    fn revolution_and_extrusion_reparameterize_domains() {
        let revolution = Surface::Revolution(RevolutionSurface {
            curve: line(),
            axis_origin: Point3::ORIGIN,
            axis_direction: Vec3::Z,
            u_domain: None,
            v_domain: None,
        });
        let mapped = reparameterize_surface(&revolution, [0.0, 1.0], [0.0, 2.0]).unwrap();
        assert_eq!(mapped.natural_domain(), Some(([0.0, 1.0], [0.0, 2.0])));
        assert!(mapped.periodic().0);
        let expected = evaluate_surface(&revolution, std::f64::consts::FRAC_PI_2, 0.25).unwrap();
        let actual = evaluate_surface(&mapped, 0.25, 0.5).unwrap();
        assert!(actual.distance_to(expected) <= 1e-12);
    }
}
