//! M4.2 构造曲面与封盖实体：extrude / revolve / loft，以及基础体积/面积统计。
//!
//! 设计约定：
//! - 所有算子**不可变**：输入曲线/向量不被修改，返回新 `Brep`；失败返回
//!   [`OpsError`](crate::error::OpsError)（稳定错误码 + 中文说明），绝不返回伪造拓扑；
//! - **构造曲面**（`*_surface`）是单面、无封盖的开放 Brep：一张曲面 + 一个外环
//!   （4 条 trim），`flags.solid = flags.closed = false`；
//! - **封盖实体**（`*_solid`）在构造曲面的基础上加平面端盖、共享边界 edge，闭合
//!   shell + `flags.solid/closed = true`；结束前调用 [`Brep::validate`]；
//! - 参数约定：
//!   - extrude：`u = 0..1` 对应整条 `vector`，`v` 为 profile 自然参数；
//!   - revolve：`u = 0..angle`（角度制），`v` 为 profile 自然参数；
//!   - loft：`u = 0..(截面数 - 1)`，`v = 0..1`（截面参数均匀重采样）；
//! - **周期/闭合**：截面闭合时 v 方向的两条边界在几何上重合，复用同一条 edge
//!   （两条 trim 方向相反）；这正是水密实体「每条 edge 恰好两条 trim」的来源；
//! - **成本**：一次构造包含邻域采样（自交/共面检查）与一次 `validate`，典型
//!   尺寸下 < 5 ms（见 README M4.2 实测）。
//!
//! 限制：
//! - 端盖必须是**平面**（闭合截面必须共面），否则显式报错；
//! - revolve 轴必须与 profile 共面，profile 不能穿越轴（可触碰）；
//! - loft 目前是 ruled（u/v 均一次曲线）；非 `Polyline` 截面按参数均匀重采样，
//!   点数不一致默认报错，可用 [`LoftOptions::resample`] 显式重采样；
//!   smooth loft 未实现（M4.4）；
//! - [`solid_volume`] 用散度定理 + 平面/解析曲面分片 Gauss 积分。每张面的外法向
//!   由**环方向**（UV 环的有符号面积）确定，不依赖内部参考点/星形假设：凹体、
//!   多壳、空腔（抽壳/包含差集）、带孔实体都成立（M4.5 修复 F1；见
//!   `docs/m4.5-benchmark.md` §8）；
//! - K2 起体积/面积支持全部 `Surface` 变体（plane/cylinder/cone/sphere/torus/
//!   nurbs/revolution/extrusion）：非平面面片按参数域分片做 8×8→16×16 自适应
//!   Gauss，解析闭合面片的接缝环面积由自然域矩形公式兜底；算法、精度与错误码
//!   见 `docs/k2-volume-correctness.md`。

use std::f64::consts::{FRAC_PI_2, TAU};

use geom_core::brep::{
    Brep, Edge, Face, FaceAttributes, Loop, LoopKind, NaturalDomain, Shell, Trim, Vertex,
};
use geom_core::curve::{
    ArcCurve, Curve, EllipseCurve, LineCurve, NurbsCurve, PolyCurve, PolylineCurve,
};
use geom_core::math::{Point3, Transform, Vec3};
use geom_core::surface::{
    ConeSurface, CylinderSurface, ExtrusionSurface, NurbsSurface, PlaneSurface, RevolutionSurface,
    SphereSurface, TorusSurface,
};
use geom_core::Surface;
use geom_nurbs::{
    adaptive_polyline, any_domain, evaluate_any, evaluate_surface, surface_derivatives, to_nurbs,
    PolylineOptions,
};

use crate::error::{OpsError, OpsResult};
use crate::surface_edit::{
    curve_to_uv_curve, natural_domain_from_polygon, sample_pcurve, surface_breaks_u,
    surface_breaks_v, ProjectionOptions,
};
use crate::uv::{distance, segment_cross, signed_area, Uv};

/// 构造算子使用的全局建模容差（与 `Brep::default()` 一致）。
pub const CONSTRUCT_TOLERANCE: f64 = 1e-6;

/// 解析二次曲面实体（cylinder/cone/torus）的 Brep 容差。
///
/// 比 [`CONSTRUCT_TOLERANCE`] 更紧：`geom_adv` 的质量属性按
/// `tolerance × 10` 采样 3D 弦高，1e-6 容差会让端盖圆盘面积/体积相对差达到
/// 1.5e-6~2.1e-6（超过「adv 与 ops 一致 ≤1e-6」的验收线）；1e-8 时实测
/// 3.3e-8。几何本身是解析精确的，收紧容差不会引入矛盾。
pub const ANALYTIC_SOLID_TOLERANCE: f64 = 1e-8;

/* ───────────────────────── 公共选项/报告 ───────────────────────── */

/// loft 选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LoftOptions {
    /// 非 `Polyline` 截面（Arc/NURBS）的默认采样站数（含闭合重复点前的唯一站数）。
    pub section_samples: usize,
    /// `Some(n)`：把所有截面按参数均匀重采样成 `n` 个唯一站（闭合截面再补闭合点）。
    /// 默认 `None`，要求各截面站点数一致，否则报 `loft.point-count`。
    pub resample: Option<usize>,
    /// 构造/检查容差（模型单位）。
    pub tolerance: f64,
}

impl Default for LoftOptions {
    fn default() -> Self {
        Self {
            section_samples: 33,
            resample: None,
            tolerance: CONSTRUCT_TOLERANCE,
        }
    }
}

/* ───────────────────────── 内部构造器 ───────────────────────── */

/// 内部拓扑构造器：只做「追加对象 + 返回索引」，保证生成的 Brep 自洽。
pub(crate) struct Builder {
    brep: Brep,
}

impl Builder {
    pub(crate) fn new() -> Self {
        Self::with_tolerance(CONSTRUCT_TOLERANCE)
    }

    /// 指定 Brep/顶点/边/trim 容差的构造器。解析实体用更紧的容差，使
    /// `geom_adv::trimmed_solid_*` 的 3D 弦高采样（`tolerance × 10`）足够密，
    /// 与 `geom_ops::solid_*` 的相对差达到 1e-6 以内。
    pub(crate) fn with_tolerance(tolerance: f64) -> Self {
        let mut brep = Brep::new(tolerance);
        brep.flags.topology_complete = true;
        Self { brep }
    }

    pub(crate) fn add_surface(&mut self, surface: Surface) -> usize {
        let index = self.brep.surfaces.len();
        self.brep.surfaces.push(surface);
        index
    }

    pub(crate) fn add_curve(&mut self, curve: Curve) -> usize {
        let index = self.brep.curves.len();
        self.brep.curves.push(curve);
        index
    }

    pub(crate) fn add_vertex(&mut self, point: Point3) -> usize {
        let index = self.brep.vertices.len();
        self.brep.vertices.push(Vertex {
            point,
            tolerance: self.brep.tolerance,
        });
        index
    }

    pub(crate) fn add_edge(&mut self, curve: usize, start: usize, end: usize) -> usize {
        let index = self.brep.edges.len();
        self.brep.edges.push(Edge {
            curve,
            vertex_start: Some(start),
            vertex_end: Some(end),
            tolerance: self.brep.tolerance,
            domain: None,
        });
        index
    }

    pub(crate) fn add_trim(&mut self, curve_2d: usize, edge: usize, reversed: bool) -> usize {
        let index = self.brep.trims.len();
        self.brep.trims.push(Trim {
            curve_2d: Some(curve_2d),
            curve_3d: self.brep.edges[edge].curve.into(),
            edge: Some(edge),
            reversed,
            tolerance: self.brep.tolerance,
            start: None,
            end: None,
        });
        index
    }

    pub(crate) fn add_uv_trim(&mut self, from: Uv, to: Uv, edge: usize, reversed: bool) -> usize {
        let curve = self.add_curve(uv_line(from, to));
        self.add_trim(curve, edge, reversed)
    }

    pub(crate) fn add_loop(&mut self, kind: LoopKind, trims: Vec<usize>) -> usize {
        let index = self.brep.loops.len();
        self.brep.loops.push(Loop { kind, trims });
        index
    }

    pub(crate) fn add_face(&mut self, surface: usize, loops: Vec<usize>) -> usize {
        let index = self.brep.faces.len();
        self.brep.faces.push(Face {
            surface,
            loops,
            reversed: false,
        });
        index
    }

    pub(crate) fn set_natural_domain(&mut self, face: usize, domain: NaturalDomain) {
        self.brep.ensure_face_attributes();
        self.brep.face_attributes[face] = FaceAttributes {
            natural_domain: Some(domain),
            trim_history: None,
        };
    }

    pub(crate) fn finish(self) -> Brep {
        self.brep
    }
}

/// 封盖实体收尾：拓扑校验 + 水密检查（每 edge 恰好两条 trim）。
pub(crate) fn validate_solid(brep: &Brep, operation: &'static str) -> OpsResult<()> {
    validate_constructed(brep, operation)?;
    let naked = naked_edges(brep);
    if !naked.is_empty() {
        return Err(OpsError::new(
            "construct.not-watertight",
            format!(
                "{operation} 生成的实体存在裸边（edge 使用次数 != 2）：{naked:?}；拒绝伪造闭合"
            ),
        ));
    }
    Ok(())
}

pub(crate) fn validate_constructed(brep: &Brep, operation: &'static str) -> OpsResult<()> {
    brep.validate().map_err(|errors| {
        OpsError::new(
            operation,
            format!("{operation} 生成的 Brep 未通过拓扑校验，已放弃结果：\n{errors}"),
        )
    })
}

/* ───────────────────────── 曲线/几何小工具 ───────────────────────── */

pub(crate) fn uv_line(from: Uv, to: Uv) -> Curve {
    Curve::Line(LineCurve {
        reversed: false,
        start: Point3::new(from[0], from[1], 0.0),
        end: Point3::new(to[0], to[1], 0.0),
    })
}

pub(crate) fn polyline_curve(points: Vec<Point3>, closed: bool) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points,
        closed,
    })
}

/// 折线实际参与几何的点列（闭合时补闭合点）。
pub(crate) fn polyline_points(polyline: &PolylineCurve) -> Vec<Point3> {
    let mut points = polyline.points.clone();
    if polyline.closed {
        if let (Some(first), Some(last)) = (points.first().copied(), points.last().copied()) {
            if first.distance_to(last) > 0.0 {
                points.push(first);
            }
        }
    }
    points
}

fn translate_curve(curve: &Curve, offset: Vec3) -> Curve {
    match curve {
        Curve::Line(line) => Curve::Line(LineCurve {
            reversed: line.reversed,
            start: line.start + offset,
            end: line.end + offset,
        }),
        Curve::Arc(arc) => Curve::Arc(ArcCurve {
            center: arc.center + offset,
            ..arc.clone()
        }),
        Curve::Ellipse(ellipse) => Curve::Ellipse(EllipseCurve {
            center: ellipse.center + offset,
            ..ellipse.clone()
        }),
        Curve::Polyline(polyline) => Curve::Polyline(PolylineCurve {
            reversed: polyline.reversed,
            points: polyline
                .points
                .iter()
                .map(|point| *point + offset)
                .collect(),
            closed: polyline.closed,
        }),
        Curve::PolyCurve(polycurve) => Curve::PolyCurve(PolyCurve {
            segments: polycurve
                .segments
                .iter()
                .map(|segment| translate_curve(segment, offset))
                .collect(),
            ..polycurve.clone()
        }),
        Curve::Nurbs(nurbs) => Curve::Nurbs(NurbsCurve {
            control_points: nurbs
                .control_points
                .iter()
                .map(|point| *point + offset)
                .collect(),
            ..nurbs.clone()
        }),
    }
}

fn rotate_vector(vector: Vec3, axis: Vec3, angle: f64) -> Vec3 {
    let (sine, cosine) = angle.sin_cos();
    vector * cosine + axis.cross(vector) * sine + axis * (axis.dot(vector) * (1.0 - cosine))
}

fn rotate_point(point: Point3, origin: Point3, axis: Vec3, angle: f64) -> Point3 {
    origin + rotate_vector(point - origin, axis, angle)
}

fn rotate_curve(curve: &Curve, origin: Point3, axis: Vec3, angle: f64) -> Curve {
    let point = |value: Point3| rotate_point(value, origin, axis, angle);
    let vector = |value: Vec3| rotate_vector(value, axis, angle);
    match curve {
        Curve::Line(line) => Curve::Line(LineCurve {
            reversed: line.reversed,
            start: point(line.start),
            end: point(line.end),
        }),
        Curve::Arc(arc) => Curve::Arc(ArcCurve {
            reversed: arc.reversed,
            center: point(arc.center),
            radius: arc.radius,
            normal: vector(arc.normal),
            x_axis: vector(arc.x_axis),
            start_angle: arc.start_angle,
            end_angle: arc.end_angle,
        }),
        Curve::Ellipse(ellipse) => Curve::Ellipse(EllipseCurve {
            reversed: ellipse.reversed,
            center: point(ellipse.center),
            normal: vector(ellipse.normal),
            x_axis: vector(ellipse.x_axis),
            major_radius: ellipse.major_radius,
            minor_radius: ellipse.minor_radius,
            start_angle: ellipse.start_angle,
            end_angle: ellipse.end_angle,
        }),
        Curve::Polyline(polyline) => Curve::Polyline(PolylineCurve {
            reversed: polyline.reversed,
            points: polyline.points.iter().map(|value| point(*value)).collect(),
            closed: polyline.closed,
        }),
        Curve::PolyCurve(polycurve) => Curve::PolyCurve(PolyCurve {
            segments: polycurve
                .segments
                .iter()
                .map(|segment| rotate_curve(segment, origin, axis, angle))
                .collect(),
            ..polycurve.clone()
        }),
        Curve::Nurbs(nurbs) => Curve::Nurbs(NurbsCurve {
            control_points: nurbs
                .control_points
                .iter()
                .map(|value| point(*value))
                .collect(),
            ..nurbs.clone()
        }),
    }
}

/// 曲线的大致尺寸（包围盒对角线，至少 1），用于相对容差。
pub(crate) fn curve_scale(curve: &Curve) -> OpsResult<f64> {
    let domain = any_domain(curve).ok_or_else(|| {
        OpsError::new(
            "construct.curve-domain",
            "曲线参数域非法（NURBS 结点/控制点数量不足）",
        )
    })?;
    let mut minimum = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut maximum = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for index in 0..=32 {
        let parameter = domain[0] + (domain[1] - domain[0]) * index as f64 / 32.0;
        let point = evaluate_any(curve, parameter)?;
        minimum = Point3::new(
            minimum.x.min(point.x),
            minimum.y.min(point.y),
            minimum.z.min(point.z),
        );
        maximum = Point3::new(
            maximum.x.max(point.x),
            maximum.y.max(point.y),
            maximum.z.max(point.z),
        );
    }
    Ok((maximum - minimum).length().max(1.0))
}

/// 采样一条曲线（自适应弦高）。
pub(crate) fn sample_curve_points(curve: &Curve, chord_tolerance: f64) -> OpsResult<Vec<Point3>> {
    match curve {
        Curve::Line(line) => Ok(vec![line.start, line.end]),
        Curve::Polyline(polyline) => Ok(polyline_points(polyline)),
        _ => {
            let nurbs = to_nurbs(curve)?;
            let polyline = adaptive_polyline(
                &nurbs,
                PolylineOptions {
                    chord_tolerance: chord_tolerance.max(1e-12),
                    angle_tolerance: 0.2,
                    max_depth: 16,
                    min_segments: 1,
                },
            )?;
            Ok(polyline.points)
        }
    }
}

/* ───────────────────────── 平面轮廓分析 ───────────────────────── */

/// 平面轮廓分析结果（用于封盖/共面/自交检查）。
pub(crate) struct PlanarProfile {
    /// 投影到平面基 `(u, v)` 的坐标（闭合时去掉了重复首点）。
    pub(crate) uv: Vec<Uv>,
    pub(crate) origin: Point3,
    pub(crate) normal: Vec3,
    pub(crate) x_axis: Vec3,
    pub(crate) closed: bool,
    pub(crate) self_intersects: bool,
    pub(crate) signed_area: f64,
}

/// 由一组三维点求最佳近似平面：`(origin, unit normal, scale)`。
pub(crate) fn fit_plane(points: &[Point3]) -> OpsResult<(Point3, Vec3, f64)> {
    let Some(&origin) = points.first() else {
        return Err(OpsError::new("profile.empty", "轮廓没有采样点"));
    };
    let mut far_index = 0;
    let mut far_distance = 0.0_f64;
    for (index, point) in points.iter().enumerate() {
        let value = point.distance_to(origin);
        if value > far_distance {
            far_distance = value;
            far_index = index;
        }
    }
    let far = points[far_index];
    let direction = far - origin;
    if direction.length() <= 0.0 {
        return Err(OpsError::new("profile.degenerate", "轮廓退化成一个点"));
    }
    let axis = direction
        .normalized()
        .ok_or_else(|| OpsError::new("profile.degenerate", "轮廓首尾点重合，无法确定平面方向"))?;
    let mut best_width = 0.0_f64;
    let mut best = Vec3::ZERO;
    for point in points {
        let relative = *point - origin;
        let perpendicular = relative - axis * relative.dot(axis);
        if perpendicular.length() > best_width {
            best_width = perpendicular.length();
            best = perpendicular;
        }
    }
    if best_width <= 1e-12 * far_distance.max(1.0) {
        return Err(OpsError::new(
            "profile.degenerate",
            "轮廓共线（所有采样点落在同一直线上），无法确定平面",
        ));
    }
    let normal = axis
        .cross(best)
        .normalized()
        .ok_or_else(|| OpsError::new("profile.degenerate", "轮廓平面法向退化"))?;
    let mut minimum = origin;
    let mut maximum = origin;
    for point in points {
        minimum = Point3::new(
            minimum.x.min(point.x),
            minimum.y.min(point.y),
            minimum.z.min(point.z),
        );
        maximum = Point3::new(
            maximum.x.max(point.x),
            maximum.y.max(point.y),
            maximum.z.max(point.z),
        );
    }
    Ok((
        (minimum + (maximum - minimum) * 0.5),
        normal,
        (maximum - minimum).length().max(1.0),
    ))
}

/// 点到平面基的二维坐标。
fn project_to_basis(point: Point3, origin: Point3, x_axis: Vec3, y_axis: Vec3) -> Uv {
    let relative = point - origin;
    [relative.dot(x_axis), relative.dot(y_axis)]
}

/// 折线自交检查（相邻段跳过；闭合时首末段也视为相邻）。
pub(crate) fn polyline_self_intersects(points: &[Uv], closed: bool, tolerance: f64) -> bool {
    let count = points.len();
    if count < 3 {
        return false;
    }
    let segments = if closed { count } else { count - 1 };
    for first in 0..segments {
        let a0 = points[first];
        let a1 = points[(first + 1) % count];
        let a_min = [a0[0].min(a1[0]), a0[1].min(a1[1])];
        let a_max = [a0[0].max(a1[0]), a0[1].max(a1[1])];
        for second in (first + 1)..segments {
            if second == first + 1 || (closed && first == 0 && second == segments - 1) {
                continue;
            }
            let b0 = points[second];
            let b1 = points[(second + 1) % count];
            // 包围盒预筛：短线段之间绝大多数配对不相交，先排除可把 O(n²) 降低一个量级。
            let b_min = [b0[0].min(b1[0]), b0[1].min(b1[1])];
            let b_max = [b0[0].max(b1[0]), b0[1].max(b1[1])];
            if a_max[0] + tolerance < b_min[0]
                || b_max[0] + tolerance < a_min[0]
                || a_max[1] + tolerance < b_min[1]
                || b_max[1] + tolerance < a_min[1]
            {
                continue;
            }
            if let Some(hit) = segment_cross(a0, a1, b0, b1, tolerance) {
                // 只把“内部相交”算自交；共享端点的接触交给容差处理。
                let interior =
                    hit.t > 1e-9 && hit.t < 1.0 - 1e-9 && hit.s > 1e-9 && hit.s < 1.0 - 1e-9;
                if interior {
                    return true;
                }
            }
        }
    }
    false
}

/// 分析一个平面轮廓（可给定平面基，否则自动拟合）。
///
/// `tolerance` 同时用于共面容差与自交判定容差（绝对量，模型单位）。
pub(crate) fn analyze_planar_profile(
    curve: &Curve,
    plane: Option<(Point3, Vec3, Vec3)>,
    tolerance: f64,
) -> OpsResult<PlanarProfile> {
    let scale = curve_scale(curve)?;
    let chord = (scale * 1e-4).max(1e-9);
    let points = sample_curve_points(curve, chord)?;
    analyze_polygon(points, plane, tolerance.max(scale * 1e-9), scale)
}

/// 分析一组已采样的轮廓点。
fn analyze_polygon(
    points: Vec<Point3>,
    plane: Option<(Point3, Vec3, Vec3)>,
    tolerance: f64,
    scale: f64,
) -> OpsResult<PlanarProfile> {
    if points.len() < 2 {
        return Err(OpsError::new(
            "profile.degenerate",
            "轮廓采样点少于 2 个，无法构造",
        ));
    }
    let first = points[0];
    let last = *points.last().unwrap();
    let closed = first.distance_to(last) <= scale * 1e-9;
    let (origin, normal, x_hint) = match plane {
        Some((origin, normal, hint)) => {
            let normal = normal
                .normalized()
                .ok_or_else(|| OpsError::new("profile.plane", "轮廓平面法向退化（零向量）"))?;
            let hint = hint
                .normalized()
                .ok_or_else(|| OpsError::new("profile.plane", "轮廓平面参考轴退化（零向量）"))?;
            (origin, normal, Some(hint))
        }
        None => {
            let (origin, normal, fitted_scale) = fit_plane(&points)?;
            let fitted_scale = fitted_scale.max(scale);
            let mut far = 0usize;
            let mut far_distance = 0.0_f64;
            for (index, point) in points.iter().enumerate() {
                let value = point.distance_to(origin);
                if value > far_distance {
                    far_distance = value;
                    far = index;
                }
            }
            let hint = (points[far] - origin)
                .normalized()
                .ok_or_else(|| OpsError::new("profile.degenerate", "轮廓参考轴退化"))?;
            let _ = fitted_scale;
            (origin, normal, Some(hint))
        }
    };
    let x_axis = match x_hint {
        Some(hint) => {
            let perpendicular = hint - normal * hint.dot(normal);
            perpendicular.normalized().ok_or_else(|| {
                OpsError::new("profile.plane", "轮廓平面参考轴与法向平行，无法构造基")
            })?
        }
        None => Vec3::X,
    };
    let y_axis = normal.cross(x_axis);
    let mut max_deviation = 0.0_f64;
    for point in &points {
        max_deviation = max_deviation.max((*point - origin).dot(normal).abs());
    }
    if max_deviation > tolerance {
        return Err(OpsError::new(
            "profile.non-planar",
            format!("轮廓不在同一平面内：最大离面距离 {max_deviation} 超过容差 {tolerance}"),
        ));
    }
    let mut uv: Vec<Uv> = points
        .iter()
        .map(|point| project_to_basis(*point, origin, x_axis, y_axis))
        .collect();
    if closed {
        // 去掉用于表达闭合的重复点，同时避免退化。
        while uv.len() > 1 && distance(uv[0], *uv.last().unwrap()) <= scale * 1e-9 {
            uv.pop();
        }
    }
    if uv.len() < 2 {
        return Err(OpsError::new(
            "profile.degenerate",
            "轮廓投影到平面后少于 2 个点",
        ));
    }
    let self_intersects = polyline_self_intersects(&uv, closed, scale * 1e-9);
    let signed_area = if closed { signed_area(&uv) } else { 0.0 };
    Ok(PlanarProfile {
        uv,
        origin,
        normal,
        x_axis,
        closed,
        self_intersects,
        signed_area,
    })
}

/* ───────────────────────── 平面端盖 ───────────────────────── */

/// 构造一个平面端盖：`cap_curve` 必须落在 `plane` 上，边界 edge 由调用方提供。
///
/// `reversed` 表示端盖沿 edge 的使用方向是否与 edge 曲线自然方向相反；同一
/// 条共享 edge 的两张面必须一正一反（实体可定向的必要条件）。
pub(crate) fn add_planar_cap(
    builder: &mut Builder,
    plane: PlaneSurface,
    cap_curve: &Curve,
    edge: usize,
    edge_curve: usize,
    reversed: bool,
    tolerance: f64,
) -> OpsResult<usize> {
    let surface = Surface::Plane(plane);
    let surface_index = builder.add_surface(surface.clone());
    let options = ProjectionOptions {
        tolerance: tolerance.max(1e-9),
        chord_tolerance: tolerance.max(1e-9),
        require_on_surface: true,
        intersection_seeds: false,
        ..ProjectionOptions::default()
    };
    let mapped = curve_to_uv_curve(cap_curve, &surface, &options)?;
    let mapped = if reversed {
        crate::curve::reverse_curve(&mapped)?
    } else {
        mapped
    };
    // 自然域只需要外环包围盒：用相对弦高采样（1e-4 倍曲线尺度），避免为一条
    // 有理圆 pcurve 生成上千个点（面积/体积不依赖该自然域精度）。
    let domain_scale = curve_scale(cap_curve)?;
    let domain_chord = (domain_scale * 1e-4).max(tolerance.max(1e-9));
    let domain = natural_domain_from_polygon(&sample_pcurve(&mapped, domain_chord)?)
        .ok_or_else(|| OpsError::new("cap.degenerate", "端盖投影到参数域后面积退化"))?;
    let curve_2d = builder.add_curve(mapped);
    let trim = builder.add_trim(curve_2d, edge, reversed);
    let loop_index = builder.add_loop(LoopKind::Outer, vec![trim]);
    let face = builder.add_face(surface_index, vec![loop_index]);
    // trim 的 curve3d 必须就是 edge 的曲线（topology 一致性校验要求）。
    builder.brep.trims[trim].curve_3d = Some(edge_curve);
    builder.set_natural_domain(face, domain);
    Ok(face)
}

fn cap_plane(basis: &PlanarProfile, origin: Point3) -> PlaneSurface {
    PlaneSurface {
        origin,
        normal: basis.normal,
        x_axis: basis.x_axis,
    }
}

/* ───────────────────────── extrude ───────────────────────── */

/// 拉伸**曲面**（单面、不封盖）：`S(u, v) = profile(v) + u * vector`。
///
/// profile 闭合/开放都支持；闭合时 v 方向两条边界几何重合（共享 seam edge）。
/// 返回的 Brep 只有一张面、4 条 trim，并且已通过 `validate`。
pub fn extrude_surface(profile: &Curve, vector: Vec3) -> OpsResult<Brep> {
    build_extrude(profile, vector, false)
}

/// 拉伸**实体**：侧面 + 2 个平面端盖，闭合 shell。
///
/// 要求 profile 是闭合、共面、无自交的平面轮廓；否则返回
/// `extrude.open-profile` / `profile.non-planar` / `profile.self-intersection`。
pub fn extrude_solid(profile: &Curve, vector: Vec3) -> OpsResult<Brep> {
    build_extrude(profile, vector, true)
}

fn build_extrude(profile: &Curve, vector: Vec3, solid: bool) -> OpsResult<Brep> {
    if !vector.is_finite() {
        return Err(OpsError::new("extrude.vector", "拉伸向量分量必须是有限数"));
    }
    if vector.length() <= 0.0 {
        return Err(OpsError::new("extrude.vector", "拉伸向量不能是零向量"));
    }
    let scale = curve_scale(profile)?;
    let (profile_start, profile_end) = curve_endpoints(profile)?;
    let closed = profile_start.distance_to(profile_end) <= scale * 1e-9;
    if solid && !closed {
        return Err(OpsError::new(
            "extrude.open-profile",
            "拉伸实体要求 profile 闭合（首末点距离超过容差）",
        ));
    }
    let analysis = if solid {
        let analysis =
            analyze_planar_profile(profile, None, CONSTRUCT_TOLERANCE.max(scale * 1e-7))?;
        if analysis.self_intersects {
            return Err(OpsError::new(
                "profile.self-intersection",
                "profile 在平面内自交，无法生成合法实体",
            ));
        }
        if analysis.signed_area.abs() <= scale * scale * 1e-12 {
            return Err(OpsError::new(
                "profile.degenerate",
                "profile 围成的面积为零（退化轮廓），无法生成实体",
            ));
        }
        Some(analysis)
    } else {
        None
    };
    let mut builder = Builder::new();
    let surface = builder.add_surface(Surface::Extrusion(ExtrusionSurface {
        profile: profile.clone(),
        vector,
        u_domain: None,
        v_domain: None,
    }));

    // 四条 3D 边界：profile、平移 profile、两条纵向直边（闭合时共用一条）。
    let (start, end) = curve_endpoints(profile)?;
    let v_start_vertex = builder.add_vertex(start);
    let v_end_vertex = if closed {
        v_start_vertex
    } else {
        builder.add_vertex(end)
    };
    let translated_start = start + vector;
    let translated_end = end + vector;
    let v_start_top = builder.add_vertex(translated_start);
    let v_end_top = if closed {
        v_start_top
    } else {
        builder.add_vertex(translated_end)
    };
    let profile_curve = builder.add_curve(profile.clone());
    let translated_curve = builder.add_curve(translate_curve(profile, vector));
    let profile_edge = builder.add_edge(profile_curve, v_start_vertex, v_end_vertex);
    let translated_edge = builder.add_edge(translated_curve, v_start_top, v_end_top);
    let seam_at_start = builder.add_curve(polyline_curve(vec![start, translated_start], false));
    let seam_start_edge = builder.add_edge(seam_at_start, v_start_vertex, v_start_top);
    let seam_at_end = if closed {
        None
    } else {
        let curve = builder.add_curve(polyline_curve(vec![end, translated_end], false));
        Some(builder.add_edge(curve, v_end_vertex, v_end_top))
    };

    let domain = any_domain(profile)
        .ok_or_else(|| OpsError::new("extrude.profile", "profile 参数域非法（NURBS 结构错误）"))?;
    let [v0, v1] = domain;
    // 环：u=0 的 profile（正）→ v=v1 纵向边（u 0→1）→ u=1 的平移 profile（反）
    // → v=v0 纵向边（u 1→0）。
    let trim_a = builder.add_uv_trim([0.0, v0], [0.0, v1], profile_edge, false);
    let trim_b = {
        let edge = seam_at_end.unwrap_or(seam_start_edge);
        builder.add_uv_trim([0.0, v1], [1.0, v1], edge, false)
    };
    let trim_c = builder.add_uv_trim([1.0, v1], [1.0, v0], translated_edge, true);
    let trim_d = builder.add_uv_trim([1.0, v0], [0.0, v0], seam_start_edge, true);
    let loop_index = builder.add_loop(LoopKind::Outer, vec![trim_a, trim_b, trim_c, trim_d]);
    let side = builder.add_face(surface, vec![loop_index]);
    builder.set_natural_domain(side, NaturalDomain::new([0.0, 1.0], [v0, v1]));

    if solid {
        let analysis = analysis.expect("solid 分支已分析平面轮廓");
        let plane_start = cap_plane(&analysis, analysis.origin);
        let cap_start = add_planar_cap(
            &mut builder,
            plane_start,
            profile,
            profile_edge,
            profile_curve,
            true,
            CONSTRUCT_TOLERANCE,
        )?;
        let translated = translate_curve(profile, vector);
        let plane_end = cap_plane(&analysis, analysis.origin + vector);
        let cap_end = add_planar_cap(
            &mut builder,
            plane_end,
            &translated,
            translated_edge,
            translated_curve,
            false,
            CONSTRUCT_TOLERANCE,
        )?;
        let mut brep = builder.finish();
        brep.shells.push(Shell {
            faces: vec![side, cap_start, cap_end],
            closed: true,
        });
        brep.flags.closed = true;
        brep.flags.solid = true;
        validate_solid(&brep, "extrude")?;
        Ok(brep)
    } else {
        let brep = builder.finish();
        validate_constructed(&brep, "extrude")?;
        Ok(brep)
    }
}

pub(crate) fn curve_endpoints(curve: &Curve) -> OpsResult<(Point3, Point3)> {
    let domain = any_domain(curve)
        .ok_or_else(|| OpsError::new("construct.curve-domain", "曲线参数域非法"))?;
    Ok((
        evaluate_any(curve, domain[0])?,
        evaluate_any(curve, domain[1])?,
    ))
}

/* ───────────────────────── revolve ───────────────────────── */

/// 旋转**曲面**（单面、不封盖）：profile 绕 `axis_origin + t * axis_direction` 旋转。
///
/// `angle` 单位为弧度，必须位于 `(0, 2π]`；整周时把 profile 的 u=0/u=2π 两条
/// 边界合并成同一条 seam edge。轴必须与 profile 共面（`revolve.coplanar`）。
#[allow(clippy::too_many_arguments)]
pub fn revolve_surface(
    profile: &Curve,
    axis_origin: Point3,
    axis_direction: Vec3,
    angle: f64,
) -> OpsResult<Brep> {
    build_revolve(profile, axis_origin, axis_direction, angle, false)
}

/// 旋转**实体**：整周时无端盖（闭合实体）；部分角度时 2 个平面端盖。
///
/// 要求 profile 闭合、与轴共面、不穿越轴且无自交；否则返回
/// `revolve.open-profile` / `revolve.coplanar` / `revolve.cross-axis` /
/// `profile.self-intersection` 等可读错误。
#[allow(clippy::too_many_arguments)]
pub fn revolve_solid(
    profile: &Curve,
    axis_origin: Point3,
    axis_direction: Vec3,
    angle: f64,
) -> OpsResult<Brep> {
    build_revolve(profile, axis_origin, axis_direction, angle, true)
}

/// 轴附近的标量坐标：返回 `(径向距离, 轴向坐标)`。
fn axis_coordinates(point: Point3, origin: Point3, axis: Vec3) -> (f64, f64) {
    let relative = point - origin;
    let axial = relative.dot(axis);
    let radial = (relative - axis * axial).length();
    (radial, axial)
}

#[allow(clippy::too_many_arguments)]
fn build_revolve(
    profile: &Curve,
    axis_origin: Point3,
    axis_direction: Vec3,
    angle: f64,
    solid: bool,
) -> OpsResult<Brep> {
    if !axis_origin.is_finite() {
        return Err(OpsError::new("revolve.axis", "旋转轴起点必须是有限数"));
    }
    if !axis_direction.is_finite() {
        return Err(OpsError::new("revolve.axis", "旋转轴方向分量必须是有限数"));
    }
    let axis = axis_direction
        .normalized()
        .ok_or_else(|| OpsError::new("revolve.axis", "旋转轴方向不能是零向量"))?;
    if !angle.is_finite() {
        return Err(OpsError::new("revolve.angle", "旋转角度必须是有限数"));
    }
    if angle <= 0.0 {
        return Err(OpsError::new(
            "revolve.angle",
            format!("旋转角度必须大于 0，实际为 {angle}（0 角退化）"),
        ));
    }
    if angle > TAU + 1e-12 {
        return Err(OpsError::new(
            "revolve.angle",
            format!("旋转角度不能超过 2π（实际 {angle} 弧度）"),
        ));
    }
    let angle = if (TAU - angle).abs() <= 1e-12 {
        TAU
    } else {
        angle
    };
    let full = (TAU - angle).abs() <= 1e-12;
    let scale = curve_scale(profile)?;
    let tolerance = CONSTRUCT_TOLERANCE.max(scale * 1e-7);
    let points = sample_curve_points(profile, (scale * 1e-4).max(1e-9))?;
    if points.len() < 2 {
        return Err(OpsError::new(
            "revolve.profile-degenerate",
            "profile 采样点少于 2 个",
        ));
    }

    // 共面性：找一个离轴最远的点确定包含轴的平面。
    let mut reference_index = 0;
    let mut reference_radius = 0.0_f64;
    for (index, point) in points.iter().enumerate() {
        let (radius, _) = axis_coordinates(*point, axis_origin, axis);
        if radius > reference_radius {
            reference_radius = radius;
            reference_index = index;
        }
    }
    if reference_radius <= scale * 1e-9 {
        return Err(OpsError::new(
            "revolve.profile-degenerate",
            "profile 整体落在旋转轴上（径向尺寸为 0），无法生成旋转曲面",
        ));
    }
    let reference = points[reference_index];
    let relative = reference - axis_origin;
    let radial_direction = (relative - axis * relative.dot(axis))
        .normalized()
        .ok_or_else(|| OpsError::new("revolve.axis", "profile 参考点径向方向退化"))?;
    let plane_normal = axis.cross(radial_direction).normalized().ok_or_else(|| {
        OpsError::new(
            "revolve.axis",
            "旋转轴与 profile 参考方向平行，无法确定端盖平面",
        )
    })?;
    let mut max_deviation = 0.0_f64;
    for point in &points {
        max_deviation = max_deviation.max((*point - axis_origin).dot(plane_normal).abs());
    }
    if max_deviation > tolerance {
        return Err(OpsError::new(
            "revolve.coplanar",
            format!("profile 与旋转轴不共面：最大离面距离 {max_deviation} 超过容差 {tolerance}"),
        ));
    }

    let domain = any_domain(profile)
        .ok_or_else(|| OpsError::new("revolve.profile", "profile 参数域非法（NURBS 结构错误）"))?;
    let [v0, v1] = domain;
    let (start, end) = curve_endpoints(profile)?;
    let closed = start.distance_to(end) <= scale * 1e-9;

    let analysis = if solid {
        if !closed {
            return Err(OpsError::new(
                "revolve.open-profile",
                "旋转实体要求 profile 闭合（首末点距离超过容差）",
            ));
        }
        let analysis = analyze_polygon(
            points.clone(),
            Some((axis_origin, plane_normal, radial_direction)),
            tolerance,
            scale,
        )?;
        if analysis.self_intersects {
            return Err(OpsError::new(
                "profile.self-intersection",
                "profile 在包含轴的平面内自交，无法生成合法实体",
            ));
        }
        // 在 (径向, 轴向) 基下，u 坐标即径向坐标；穿过轴 (u < 0) 会让旋转面自交。
        let minimum_u = analysis
            .uv
            .iter()
            .map(|point| point[0])
            .fold(f64::INFINITY, f64::min);
        if minimum_u < -tolerance {
            return Err(OpsError::new(
                "revolve.cross-axis",
                format!("profile 穿过旋转轴（最小径向坐标 {minimum_u}），无法生成合法实体"),
            ));
        }
        if analysis.signed_area.abs() <= scale * scale * 1e-12 {
            return Err(OpsError::new(
                "profile.degenerate",
                "profile 围成的面积为零（退化轮廓），无法生成实体",
            ));
        }
        Some(analysis)
    } else {
        None
    };

    let mut builder = Builder::new();
    let surface = builder.add_surface(Surface::Revolution(RevolutionSurface {
        curve: profile.clone(),
        axis_origin,
        axis_direction: axis,
        u_domain: None,
        v_domain: None,
    }));

    // 顶点：profile 两端（闭合时共用一个）+ 旋转后的对应端点。
    let v_start = builder.add_vertex(start);
    let v_end = if closed {
        v_start
    } else {
        builder.add_vertex(end)
    };
    let profile_curve = builder.add_curve(profile.clone());
    let profile_edge = builder.add_edge(profile_curve, v_start, v_end);

    let (seam_curve, seam_edge) = if full {
        // 整周：u=0 与 u=2π 是同一条 seam edge。
        (profile_curve, profile_edge)
    } else {
        let rotated = rotate_curve(profile, axis_origin, axis, angle);
        let rotated_curve = builder.add_curve(rotated);
        let rotated_start = builder.add_vertex(rotate_point(start, axis_origin, axis, angle));
        let rotated_end = if closed {
            rotated_start
        } else {
            builder.add_vertex(rotate_point(end, axis_origin, axis, angle))
        };
        let rotated_edge = builder.add_edge(rotated_curve, rotated_start, rotated_end);
        (rotated_curve, rotated_edge)
    };

    // v = v0 / v = v1 的圆弧边界（闭合 profile 时两者几何重合，共用一条 edge）。
    let circle_at_start =
        build_axis_arc_edge(&mut builder, start, axis_origin, axis, angle, v_start, full)?;
    let circle_at_end = if closed {
        circle_at_start
    } else {
        build_axis_arc_edge(&mut builder, end, axis_origin, axis, angle, v_end, full)?
    };

    let trim_a = builder.add_uv_trim([0.0, v0], [0.0, v1], profile_edge, false);
    let trim_b = builder.add_uv_trim([0.0, v1], [angle, v1], circle_at_end, false);
    let trim_c = builder.add_uv_trim([angle, v1], [angle, v0], seam_edge, true);
    let trim_d = builder.add_uv_trim([angle, v0], [0.0, v0], circle_at_start, true);
    let loop_index = builder.add_loop(LoopKind::Outer, vec![trim_a, trim_b, trim_c, trim_d]);
    let side = builder.add_face(surface, vec![loop_index]);
    builder.set_natural_domain(side, NaturalDomain::new([0.0, angle], [v0, v1]));

    if solid {
        let analysis = analysis.expect("solid 分支已分析平面轮廓");
        let mut faces = vec![side];
        if !full {
            let plane_start = PlaneSurface {
                origin: analysis.origin,
                normal: analysis.normal,
                x_axis: analysis.x_axis,
            };
            faces.push(add_planar_cap(
                &mut builder,
                plane_start,
                profile,
                profile_edge,
                profile_curve,
                true,
                CONSTRUCT_TOLERANCE,
            )?);
            // 旋转后的 profile 曲线就是 seam edge 的曲线；端盖复用它，保证
            // trim.curve3d 与 edge.curve 完全一致。
            let rotated = builder.brep.curves[seam_curve].clone();
            let plane_end = PlaneSurface {
                origin: analysis.origin,
                normal: rotate_vector(analysis.normal, axis, angle),
                x_axis: rotate_vector(analysis.x_axis, axis, angle),
            };
            faces.push(add_planar_cap(
                &mut builder,
                plane_end,
                &rotated,
                seam_edge,
                seam_curve,
                false,
                CONSTRUCT_TOLERANCE,
            )?);
        }
        let mut brep = builder.finish();
        brep.shells.push(Shell {
            faces,
            closed: true,
        });
        brep.flags.closed = true;
        brep.flags.solid = true;
        validate_solid(&brep, "revolve")?;
        Ok(brep)
    } else {
        let brep = builder.finish();
        validate_constructed(&brep, "revolve")?;
        Ok(brep)
    }
}

/// 构造 profile 端点绕轴旋转形成的圆弧 edge；半径退化为 0 时用退化折线。
fn build_axis_arc_edge(
    builder: &mut Builder,
    point: Point3,
    axis_origin: Point3,
    axis: Vec3,
    angle: f64,
    start_vertex: usize,
    full: bool,
) -> OpsResult<usize> {
    let relative = point - axis_origin;
    let axial = relative.dot(axis);
    let center = axis_origin + axis * axial;
    let radial = relative - axis * axial;
    let radius = radial.length();
    let end_vertex = if full {
        start_vertex
    } else {
        builder.add_vertex(rotate_point(point, axis_origin, axis, angle))
    };
    if radius <= CONSTRUCT_TOLERANCE * 1e-3 {
        // 轮廓端点落在轴上：旋转轨迹退化成一个点。
        let curve = builder.add_curve(polyline_curve(vec![point, point], false));
        return Ok(builder.add_edge(curve, start_vertex, end_vertex));
    }
    let x_axis = radial
        .normalized()
        .ok_or_else(|| OpsError::new("revolve.axis", "圆弧边界径向方向退化"))?;
    let curve = builder.add_curve(Curve::Arc(ArcCurve {
        reversed: false,
        center,
        radius,
        normal: axis,
        x_axis,
        start_angle: 0.0,
        end_angle: angle,
    }));
    Ok(builder.add_edge(curve, start_vertex, end_vertex))
}

/* ───────────────────────── loft ───────────────────────── */

/// loft **曲面**（单面、不封盖）：≥2 个截面之间做 ruled（直纹）张量积曲面。
///
/// 各截面站点数必须一致（`Polyline` 用自身顶点，`Arc`/NURBS 默认按参数采样
/// 33 站），否则报 `loft.point-count`；方向不一致会尝试对齐，无法判定时
/// 报 `loft.direction`。闭合截面复用 v 方向 seam edge。
pub fn loft_surface(sections: &[Curve]) -> OpsResult<Brep> {
    build_loft(sections, &LoftOptions::default(), false)
}

/// 带选项的 loft 曲面（可显式重采样站点数）。
pub fn loft_surface_with_options(sections: &[Curve], options: &LoftOptions) -> OpsResult<Brep> {
    build_loft(sections, options, false)
}

/// loft **实体**：侧面 + 首尾两个平面端盖，闭合 shell。
///
/// 要求每个截面闭合；首尾截面必须共面（否则平面端盖不成立），
/// 失败返回 `loft.closed-mismatch` / `loft.cap-not-planar` / `profile.self-intersection`。
pub fn loft_solid(sections: &[Curve]) -> OpsResult<Brep> {
    build_loft(sections, &LoftOptions::default(), true)
}

/// 带选项的 loft 实体。
pub fn loft_solid_with_options(sections: &[Curve], options: &LoftOptions) -> OpsResult<Brep> {
    build_loft(sections, options, true)
}

struct Stations {
    points: Vec<Point3>,
    closed: bool,
}

/// 生成截面站点：`Polyline` 用顶点，其它曲线按参数均匀采样。
fn section_stations(curve: &Curve, samples: usize) -> OpsResult<Stations> {
    let domain = any_domain(curve)
        .ok_or_else(|| OpsError::new("loft.section-domain", "loft 截面参数域非法"))?;
    match curve {
        Curve::Line(line) => Ok(Stations {
            points: vec![line.start, line.end],
            closed: false,
        }),
        Curve::Polyline(polyline) => Ok(Stations {
            points: polyline_points(polyline),
            closed: polyline.closed,
        }),
        _ => {
            let start = evaluate_any(curve, domain[0])?;
            let end = evaluate_any(curve, domain[1])?;
            let scale = curve_scale(curve)?;
            let closed = start.distance_to(end) <= scale * 1e-9;
            let unique = samples.max(2);
            let count = if closed { unique + 1 } else { unique };
            let mut points = Vec::with_capacity(count);
            for index in 0..count {
                let denominator = if closed { unique } else { unique - 1 };
                let parameter =
                    domain[0] + (domain[1] - domain[0]) * index as f64 / denominator as f64;
                points.push(evaluate_any(curve, parameter)?);
            }
            Ok(Stations { points, closed })
        }
    }
}

/// 按参数均匀重采样截面站点。
fn resample_stations(curve: &Curve, count: usize) -> OpsResult<Stations> {
    let domain = any_domain(curve)
        .ok_or_else(|| OpsError::new("loft.section-domain", "loft 截面参数域非法"))?;
    let start = evaluate_any(curve, domain[0])?;
    let end = evaluate_any(curve, domain[1])?;
    let scale = curve_scale(curve)?;
    let closed = start.distance_to(end) <= scale * 1e-9;
    let unique = count.max(2);
    let total = if closed { unique + 1 } else { unique };
    let mut points = Vec::with_capacity(total);
    for index in 0..total {
        let denominator = if closed { unique } else { unique - 1 };
        let parameter = domain[0] + (domain[1] - domain[0]) * index as f64 / denominator as f64;
        points.push(evaluate_any(curve, parameter)?);
    }
    Ok(Stations { points, closed })
}

/// 闭合站点反转（保留起始站，方向相反）。
fn reverse_stations(stations: &mut Stations) {
    if stations.closed {
        if stations.points.len() < 3 {
            return;
        }
        let first = stations.points[0];
        stations.points.pop();
        let mut middle: Vec<Point3> = stations.points[1..].to_vec();
        middle.reverse();
        let mut result = vec![first];
        result.extend(middle);
        result.push(first);
        stations.points = result;
    } else {
        stations.points.reverse();
    }
}

/// 闭合截面方向对齐：在「起点循环位移 × 正/反方向」里找与前一截面
/// 总对应距离最小的组合，并把候选站点重排成对齐形式。
fn align_closed_stations(
    reference: &Stations,
    candidate: &mut Stations,
    scale: f64,
) -> OpsResult<()> {
    let unique = candidate.points.len().saturating_sub(1);
    if unique < 3 || reference.points.len() != candidate.points.len() {
        return Err(OpsError::new(
            "loft.direction",
            "闭合截面站点数不足以做方向对齐",
        ));
    }
    let mut best_score = f64::INFINITY;
    let mut best_start = 0usize;
    let mut best_direction = 1i64;
    let mut best_forward = f64::INFINITY;
    let mut best_reverse = f64::INFINITY;
    for start in 0..unique {
        for direction in [1i64, -1i64] {
            let mut score = 0.0;
            for (index, reference_point) in reference.points.iter().enumerate() {
                let position =
                    (start as i64 + direction * index as i64).rem_euclid(unique as i64) as usize;
                score += reference_point.distance_to(candidate.points[position]);
            }
            if direction > 0 {
                best_forward = best_forward.min(score);
            } else {
                best_reverse = best_reverse.min(score);
            }
            if score < best_score {
                best_score = score;
                best_start = start;
                best_direction = direction;
            }
        }
    }
    if (best_forward - best_reverse).abs() <= scale * 1e-9 {
        return Err(OpsError::new(
            "loft.direction",
            format!(
                "loft 闭合截面方向无法判定（正/反最小对应距离差 {} 在容差内）",
                (best_forward - best_reverse).abs()
            ),
        ));
    }
    let mut points = Vec::with_capacity(unique + 1);
    for index in 0..unique {
        let position =
            (best_start as i64 + best_direction * index as i64).rem_euclid(unique as i64) as usize;
        points.push(candidate.points[position]);
    }
    points.push(points[0]);
    candidate.points = points;
    Ok(())
}

/// 两套站点在「正/反」方向下的总对应距离。
fn station_direction_distance(first: &Stations, second: &Stations, reversed: bool) -> f64 {
    let count = second.points.len();
    let mut total = 0.0;
    for index in 0..count {
        let other = if reversed {
            if second.closed {
                let unique = count - 1;
                second.points[(unique - index % unique) % unique]
            } else {
                second.points[count - 1 - index]
            }
        } else {
            second.points[index]
        };
        total += first.points[index].distance_to(other);
    }
    total
}

fn build_loft(sections: &[Curve], options: &LoftOptions, solid: bool) -> OpsResult<Brep> {
    if sections.len() < 2 {
        return Err(OpsError::new(
            "loft.section-count",
            format!("loft 至少需要 2 个截面，实际 {}", sections.len()),
        ));
    }
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(OpsError::new(
            "loft.tolerance",
            format!("loft 容差必须是有限正数，实际 {}", options.tolerance),
        ));
    }
    // 站点：默认各截面按自身结构采样；显式 resample 时统一按参数重采样。
    let mut station_sets: Vec<Stations> = Vec::with_capacity(sections.len());
    let mut scales = Vec::with_capacity(sections.len());
    for section in sections {
        scales.push(curve_scale(section)?);
        let stations = match options.resample {
            Some(count) => resample_stations(section, count)?,
            None => section_stations(section, options.section_samples.max(2))?,
        };
        if stations.points.len() < 2 {
            return Err(OpsError::new(
                "loft.section-degenerate",
                "loft 截面退化（站点少于 2 个）",
            ));
        }
        station_sets.push(stations);
    }
    let closed = station_sets[0].closed;
    for (index, stations) in station_sets.iter().enumerate() {
        if stations.closed != closed {
            return Err(OpsError::new(
                "loft.closed-mismatch",
                format!(
                    "loft 截面 {} 的闭合状态与第一个截面不一致（闭合 = {closed}）",
                    index + 1
                ),
            ));
        }
    }
    let station_count = station_sets[0].points.len();
    for (index, stations) in station_sets.iter().enumerate() {
        if stations.points.len() != station_count {
            return Err(OpsError::new(
                "loft.point-count",
                format!(
                    "loft 截面站点数不一致：第 {} 个有 {} 站，第一个有 {station_count} 站；\
                     可把 `LoftOptions::resample` 设为统一点数后重采样",
                    index + 1,
                    stations.points.len()
                ),
            ));
        }
    }
    // 方向对齐：以第一个截面为基准，逐个选择正/反（闭合截面还允许起点循环
    // 位移）中总对应距离最小的组合。
    let alignment_scale = scales
        .iter()
        .fold(1.0_f64, |accumulator, value| accumulator.max(*value));
    for index in 1..station_sets.len() {
        if closed {
            let (reference, candidate) = station_sets.split_at_mut(index);
            align_closed_stations(&reference[index - 1], &mut candidate[0], alignment_scale)?;
        } else {
            let forward = {
                let reference = &station_sets[index - 1];
                station_direction_distance(reference, &station_sets[index], false)
            };
            let reversed = {
                let reference = &station_sets[index - 1];
                station_direction_distance(reference, &station_sets[index], true)
            };
            if (forward - reversed).abs() <= alignment_scale * 1e-9 {
                return Err(OpsError::new(
                    "loft.direction",
                    format!(
                        "loft 截面 {} 与前一截面方向无法判定（正/反距离差 {} 在容差内），\
                         请显式调整截面方向",
                        index + 1,
                        (forward - reversed).abs()
                    ),
                ));
            }
            if reversed < forward {
                reverse_stations(&mut station_sets[index]);
            }
        }
    }

    let scale = scales
        .iter()
        .fold(1.0_f64, |accumulator, value| accumulator.max(*value));
    let unique_count = if closed {
        station_count.saturating_sub(1)
    } else {
        station_count
    };
    if unique_count < if closed { 3 } else { 2 } {
        return Err(OpsError::new(
            "loft.section-degenerate",
            "loft 截面的唯一站点数不足以构造曲面",
        ));
    }

    let mut builder = Builder::new();
    let section_count = sections.len();
    let degree_u = 1usize;
    let degree_v = 1usize;
    let mut knots_u: Vec<f64> = Vec::with_capacity(section_count + 2);
    knots_u.extend(std::iter::repeat(0.0).take(degree_u + 1));
    for index in 1..=section_count.saturating_sub(2) {
        knots_u.push(index as f64);
    }
    knots_u.extend(std::iter::repeat((section_count - 1) as f64).take(degree_u + 1));
    let mut knots_v: Vec<f64> = Vec::with_capacity(station_count + 2);
    knots_v.extend(std::iter::repeat(0.0).take(degree_v + 1));
    for index in 1..station_count.saturating_sub(1) {
        knots_v.push(index as f64 / (station_count - 1) as f64);
    }
    knots_v.extend(std::iter::repeat(1.0).take(degree_v + 1));
    let control_points: Vec<Vec<Point3>> = station_sets
        .iter()
        .map(|stations| stations.points.clone())
        .collect();
    let nurbs = NurbsSurface {
        degree_u,
        degree_v,
        knots_u,
        knots_v,
        control_points,
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    };
    let surface_index = builder.add_surface(Surface::Nurbs(nurbs));
    let u_max = (section_count - 1) as f64;

    // 四条边界：首截面、v=1 连接线、末截面、v=0 连接线。
    let first_section = polyline_curve(station_sets[0].points.clone(), closed);
    let last_section = polyline_curve(station_sets[section_count - 1].points.clone(), closed);
    let connector_start: Vec<Point3> = station_sets
        .iter()
        .map(|stations| stations.points[0])
        .collect();
    let connector_end: Vec<Point3> = station_sets
        .iter()
        .map(|stations| *stations.points.last().unwrap())
        .collect();

    let first_vertex = builder.add_vertex(station_sets[0].points[0]);
    let first_end_vertex = if closed {
        first_vertex
    } else {
        builder.add_vertex(*station_sets[0].points.last().unwrap())
    };
    let last_vertex = builder.add_vertex(station_sets[section_count - 1].points[0]);
    let last_end_vertex = if closed {
        last_vertex
    } else {
        builder.add_vertex(*station_sets[section_count - 1].points.last().unwrap())
    };
    let first_curve = builder.add_curve(first_section);
    let last_curve = builder.add_curve(last_section);
    let first_edge = builder.add_edge(first_curve, first_vertex, first_end_vertex);
    let last_edge = builder.add_edge(last_curve, last_vertex, last_end_vertex);
    let connector_v0_curve = builder.add_curve(polyline_curve(connector_start.clone(), false));
    let connector_v0_edge = builder.add_edge(connector_v0_curve, first_vertex, last_vertex);
    let connector_v1_edge = if closed {
        connector_v0_edge
    } else {
        let curve = builder.add_curve(polyline_curve(connector_end, false));
        builder.add_edge(curve, first_end_vertex, last_end_vertex)
    };

    let trim_a = builder.add_uv_trim([0.0, 0.0], [0.0, 1.0], first_edge, false);
    let trim_b = builder.add_uv_trim([0.0, 1.0], [u_max, 1.0], connector_v1_edge, false);
    let trim_c = builder.add_uv_trim([u_max, 1.0], [u_max, 0.0], last_edge, true);
    let trim_d = builder.add_uv_trim([u_max, 0.0], [0.0, 0.0], connector_v0_edge, true);
    let loop_index = builder.add_loop(LoopKind::Outer, vec![trim_a, trim_b, trim_c, trim_d]);
    let side = builder.add_face(surface_index, vec![loop_index]);
    builder.set_natural_domain(side, NaturalDomain::new([0.0, u_max], [0.0, 1.0]));

    if solid {
        if !closed {
            return Err(OpsError::new(
                "loft.closed-mismatch",
                "loft 实体的截面必须闭合",
            ));
        }
        // 首尾截面必须共面（平面端盖），并做自交检查。
        let first_analysis = analyze_polygon(
            station_sets[0].points.clone(),
            None,
            options.tolerance,
            scale,
        )?;
        let last_analysis = analyze_polygon(
            station_sets[section_count - 1].points.clone(),
            None,
            options.tolerance,
            scale,
        )?;
        for (label, analysis) in [("首", &first_analysis), ("尾", &last_analysis)] {
            if !analysis.closed {
                return Err(OpsError::new(
                    "loft.closed-mismatch",
                    format!("loft {label}截面不闭合，无法封盖"),
                ));
            }
            if analysis.self_intersects {
                return Err(OpsError::new(
                    "profile.self-intersection",
                    format!("loft {label}截面自交，无法生成合法实体"),
                ));
            }
        }
        let first_plane = PlaneSurface {
            origin: first_analysis.origin,
            normal: first_analysis.normal,
            x_axis: first_analysis.x_axis,
        };
        let last_plane = PlaneSurface {
            origin: last_analysis.origin,
            normal: last_analysis.normal,
            x_axis: last_analysis.x_axis,
        };
        let first_curve_copy = builder.brep.curves[first_curve].clone();
        let last_curve_copy = builder.brep.curves[last_curve].clone();
        let first_cap = add_planar_cap(
            &mut builder,
            first_plane,
            &first_curve_copy,
            first_edge,
            first_curve,
            true,
            options.tolerance,
        )?;
        let last_cap = add_planar_cap(
            &mut builder,
            last_plane,
            &last_curve_copy,
            last_edge,
            last_curve,
            false,
            options.tolerance,
        )?;
        let mut brep = builder.finish();
        brep.shells.push(Shell {
            faces: vec![side, first_cap, last_cap],
            closed: true,
        });
        brep.flags.closed = true;
        brep.flags.solid = true;
        validate_solid(&brep, "loft")?;
        Ok(brep)
    } else {
        let brep = builder.finish();
        validate_constructed(&brep, "loft")?;
        Ok(brep)
    }
}

/* ───────────────────────── 解析二次曲面实体 ───────────────────────── */

/// 解析构造器的公共轴基：单位化 `axis`，并把 `x_axis` 对 `axis` 正交化。
///
/// 返回 `(axis, x_axis)`，两者单位正交；`y_axis = axis × x_axis` 由曲面参数化
/// 内部推导，不需要显式保存。三个错误码分别用于起点、轴、参考轴，保持与
/// extrude/revolve 一致的可读错误风格。
fn analytic_axes(
    origin: Point3,
    axis: Vec3,
    x_axis: Vec3,
    origin_code: &'static str,
    axis_code: &'static str,
    x_axis_code: &'static str,
) -> OpsResult<(Vec3, Vec3)> {
    if !origin.is_finite() {
        return Err(OpsError::new(origin_code, "起点/中心坐标必须是有限数"));
    }
    if !axis.is_finite() {
        return Err(OpsError::new(axis_code, "轴方向分量必须是有限数"));
    }
    let axis = axis
        .normalized()
        .ok_or_else(|| OpsError::new(axis_code, "轴方向不能是零向量"))?;
    if !x_axis.is_finite() {
        return Err(OpsError::new(x_axis_code, "参考轴分量必须是有限数"));
    }
    let hint = x_axis
        .normalized()
        .ok_or_else(|| OpsError::new(x_axis_code, "参考轴不能是零向量"))?;
    let y_axis = axis.cross(hint).normalized().ok_or_else(|| {
        OpsError::new(
            x_axis_code,
            "参考轴与轴方向平行（叉积退化），无法构造正交参数基",
        )
    })?;
    let x_axis = y_axis
        .cross(axis)
        .normalized()
        .ok_or_else(|| OpsError::new(x_axis_code, "参考轴正交化后退化"))?;
    Ok((axis, x_axis))
}

/// 正参数校验（半径/高度/环半径等必须有限且大于 0）。
fn positive_parameter(value: f64, code: &'static str) -> OpsResult<()> {
    if !value.is_finite() {
        return Err(OpsError::new(
            code,
            format!("参数必须是有限数，实际为 {value}"),
        ));
    }
    if value <= 0.0 {
        return Err(OpsError::new(
            code,
            format!("参数必须大于 0，实际为 {value}"),
        ));
    }
    Ok(())
}

/// 解析圆柱实体：`Surface::Cylinder` 侧面 + 上/下两个平面端盖。
///
/// - `origin` 为**底面圆心**，`axis` 为底面指向顶面的轴（内部单位化），
///   `x_axis` 为 u=0 的参考径向（对 `axis` 正交化）；
/// - `radius` 为圆柱半径，`height` 为轴向高度，均必须 > 0；
/// - 拓扑与 `geom-adv` 的 `analytic_cylinder_brep` 完全同构：侧面 4 条 trim
///   （底圆正、seam 正、顶圆反、seam 反）+ 两张单环平面端盖，闭合壳
///   `shells=[side, bottom_cap, top_cap]`，每条 edge 恰好两条 trim 且一正一反。
pub fn cylinder_solid(
    origin: Point3,
    axis: Vec3,
    x_axis: Vec3,
    radius: f64,
    height: f64,
) -> OpsResult<Brep> {
    let (axis, x_axis) = analytic_axes(
        origin,
        axis,
        x_axis,
        "cylinder.origin",
        "cylinder.axis",
        "cylinder.x-axis",
    )?;
    positive_parameter(radius, "cylinder.radius")?;
    positive_parameter(height, "cylinder.height")?;

    let top = origin + axis * height;
    let base_point = origin + x_axis * radius;
    let top_point = top + x_axis * radius;
    let tolerance = ANALYTIC_SOLID_TOLERANCE;
    let mut builder = Builder::with_tolerance(ANALYTIC_SOLID_TOLERANCE);

    let surface = builder.add_surface(Surface::Cylinder(CylinderSurface {
        origin,
        axis,
        x_axis,
        radius,
    }));
    // 底圆（u: 0→2π）与顶圆（u: 2π→0，与侧面环方向一致），两者都是闭合边：
    // 起止顶点为同一个 seam 顶点。
    let bottom_circle_curve = builder.add_curve(Curve::Arc(ArcCurve {
        reversed: false,
        center: origin,
        radius,
        normal: axis,
        x_axis,
        start_angle: 0.0,
        end_angle: TAU,
    }));
    let top_circle_curve = builder.add_curve(Curve::Arc(ArcCurve {
        reversed: false,
        center: top,
        radius,
        normal: axis,
        x_axis,
        start_angle: 0.0,
        end_angle: TAU,
    }));
    let seam_curve = builder.add_curve(Curve::Line(LineCurve {
        reversed: false,
        start: base_point,
        end: top_point,
    }));
    let v_base = builder.add_vertex(base_point);
    let v_top = builder.add_vertex(top_point);
    let bottom_edge = builder.add_edge(bottom_circle_curve, v_base, v_base);
    let top_edge = builder.add_edge(top_circle_curve, v_top, v_top);
    let seam_edge = builder.add_edge(seam_curve, v_base, v_top);

    // 环：底圆（u 0→2π）→ seam（v 0→h）→ 顶圆（u 2π→0）→ seam（v h→0）。
    // 参数平面里是规范矩形（逆时针），`S_u × S_v` 即外法向。
    let trim_bottom = builder.add_uv_trim([0.0, 0.0], [TAU, 0.0], bottom_edge, false);
    let trim_seam_up = builder.add_uv_trim([TAU, 0.0], [TAU, height], seam_edge, false);
    let trim_top = builder.add_uv_trim([TAU, height], [0.0, height], top_edge, true);
    let trim_seam_down = builder.add_uv_trim([0.0, height], [0.0, 0.0], seam_edge, true);
    let loop_index = builder.add_loop(
        LoopKind::Outer,
        vec![trim_bottom, trim_seam_up, trim_top, trim_seam_down],
    );
    let side = builder.add_face(surface, vec![loop_index]);
    builder.set_natural_domain(side, NaturalDomain::new([0.0, TAU], [0.0, height]));

    // 端盖：底面法向 -axis（`reversed=true`，与侧面的 trim_bottom 反向），
    // 顶面法向 +axis（`reversed=false`，与侧面的 trim_top 反向）。
    let bottom_plane = PlaneSurface {
        origin,
        normal: -axis,
        x_axis,
    };
    let bottom_curve = builder.brep.curves[bottom_circle_curve].clone();
    let bottom_cap = add_planar_cap(
        &mut builder,
        bottom_plane,
        &bottom_curve,
        bottom_edge,
        bottom_circle_curve,
        true,
        tolerance,
    )?;
    let top_plane = PlaneSurface {
        origin: top,
        normal: axis,
        x_axis,
    };
    let top_curve = builder.brep.curves[top_circle_curve].clone();
    let top_cap = add_planar_cap(
        &mut builder,
        top_plane,
        &top_curve,
        top_edge,
        top_circle_curve,
        false,
        tolerance,
    )?;

    let mut brep = builder.finish();
    brep.shells.push(Shell {
        faces: vec![side, bottom_cap, top_cap],
        closed: true,
    });
    brep.flags.closed = true;
    brep.flags.solid = true;
    validate_solid(&brep, "cylinder")?;
    Ok(brep)
}

/// 解析圆锥实体：`Surface::Cone` 侧面 + **底面**一个平面端盖（顶点不设面）。
///
/// - `origin` 为**底面圆心**，顶点在 `origin + axis * height`；`axis` 单位化，
///   `x_axis` 对 `axis` 正交化；
/// - `ConeSurface.axis` 按曲面定义取**顶点指向底面**（`-axis`），
///   `half_angle = atan(base_radius / height)`，底圆处 `v = height`；
/// - 顶点是参数化奇异点（`v = 0` 处底半径为 0），因此侧面环只有 3 条 trim：
///   `u=2π` seam（顶点→底）、底圆（u 2π→0）、`u=0` seam（底→顶点）。
///   两条 seam trim 复用同一条 edge 且方向相反；顶点处的环闭合由两条 seam
///   的 3D 端点重合（都是顶点）满足，UV 上等价于漏掉 v=0 的退化底边（其
///   Green 贡献恒为 0），面积/体积积分仍覆盖整个参数矩形。
pub fn cone_solid(
    origin: Point3,
    axis: Vec3,
    x_axis: Vec3,
    base_radius: f64,
    height: f64,
) -> OpsResult<Brep> {
    let (axis, x_axis) = analytic_axes(
        origin,
        axis,
        x_axis,
        "cone.origin",
        "cone.axis",
        "cone.x-axis",
    )?;
    positive_parameter(base_radius, "cone.base-radius")?;
    positive_parameter(height, "cone.height")?;

    let apex = origin + axis * height;
    let base_point = origin + x_axis * base_radius;
    // 圆锥面参数化：顶点 + axis*v + radial*(v*tanα)，v 从顶点向底面增大。
    let half_angle = (base_radius / height).atan();
    let cone_axis = -axis;
    let tolerance = ANALYTIC_SOLID_TOLERANCE;
    let mut builder = Builder::with_tolerance(ANALYTIC_SOLID_TOLERANCE);

    let surface = builder.add_surface(Surface::Cone(ConeSurface {
        apex,
        axis: cone_axis,
        x_axis,
        half_angle,
    }));
    let base_circle_curve = builder.add_curve(Curve::Arc(ArcCurve {
        reversed: false,
        center: origin,
        radius: base_radius,
        normal: axis,
        x_axis,
        start_angle: 0.0,
        end_angle: TAU,
    }));
    // seam 的自然方向取顶点→底面（v 增大方向）。
    let seam_curve = builder.add_curve(Curve::Line(LineCurve {
        reversed: false,
        start: apex,
        end: base_point,
    }));
    let v_apex = builder.add_vertex(apex);
    let v_base = builder.add_vertex(base_point);
    let base_edge = builder.add_edge(base_circle_curve, v_base, v_base);
    let seam_edge = builder.add_edge(seam_curve, v_apex, v_base);

    // 环（参数平面里逆时针）：u=0 seam 底→顶点（反向）→ u=2π seam 顶点→底
    // （正向）→ 底圆 u 2π→0（正向），环闭合回到 u=0 的底点。
    //
    // 顺序与 `revolve_surface + cap_boundaries` 装出的锥面侧壁完全一致（布尔
    // 对「同一 seam edge 在环里出现两次」的处理见其 `build_face_loop`）：
    // - 环从**可辨识的底点**出发沿 u=0 上行，顶点奇异（u 无定义）只能沿用
    //   上一采样的 u=0；
    // - 第二次用到 seam 时显式挪到 u=2π（回程），底圆从 2π 收回 0；
    // 这样投影出的 UV 多边形是正面积矩形。若反过来从顶点起手，顶点 u 会被
    // 锚到 0、底圆朝 -u 展开，回程 seam 被挪到 +2π，面域 UV 面积反号，
    // 布尔会把整张锥面判成内翻（实测交集体积 ~1e-5）。
    let trim_seam_zero = builder.add_uv_trim([0.0, height], [0.0, 0.0], seam_edge, true);
    let trim_seam_tau = builder.add_uv_trim([TAU, 0.0], [TAU, height], seam_edge, false);
    let trim_base = builder.add_uv_trim([TAU, height], [0.0, height], base_edge, false);
    let loop_index = builder.add_loop(
        LoopKind::Outer,
        vec![trim_seam_zero, trim_seam_tau, trim_base],
    );
    let side = builder.add_face(surface, vec![loop_index]);
    builder.set_natural_domain(side, NaturalDomain::new([0.0, TAU], [0.0, height]));

    // 底盖：法向 -axis（`reversed=true`，与侧面的 trim_base 反向）。
    let bottom_plane = PlaneSurface {
        origin,
        normal: -axis,
        x_axis,
    };
    let base_curve = builder.brep.curves[base_circle_curve].clone();
    let bottom_cap = add_planar_cap(
        &mut builder,
        bottom_plane,
        &base_curve,
        base_edge,
        base_circle_curve,
        true,
        tolerance,
    )?;

    let mut brep = builder.finish();
    brep.shells.push(Shell {
        faces: vec![side, bottom_cap],
        closed: true,
    });
    brep.flags.closed = true;
    brep.flags.solid = true;
    validate_solid(&brep, "cone")?;
    Ok(brep)
}

/// 解析圆环实体：**单张** `Surface::Torus`，u 绕轴、v 绕管，闭合、无端盖。
///
/// - `origin` 为环心，`axis` 为环轴（单位化），`x_axis` 为 u=0 参考径向；
/// - `major_radius` 为环半径、`minor_radius` 为管半径；两者 > 0，且要求
///   `minor_radius < major_radius`（否则环面自交或与轴相切，不能作为简单实体；
///   返回可读错误 `torus.minor-radius`）；
/// - 拓扑：4 条 trim 覆盖参数矩形 [0,2π]×[0,2π]——v=0 圆（u 0→2π）、
///   u=2π 管圆（v 0→2π）、v=2π 圆（u 2π→0）、u=0 管圆（v 2π→0）。
///   两条环向 seam 各自只存一条 edge，各被两条 trim 一正一反使用，无端盖。
pub fn torus_solid(
    origin: Point3,
    axis: Vec3,
    x_axis: Vec3,
    major_radius: f64,
    minor_radius: f64,
) -> OpsResult<Brep> {
    let (axis, x_axis) = analytic_axes(
        origin,
        axis,
        x_axis,
        "torus.origin",
        "torus.axis",
        "torus.x-axis",
    )?;
    positive_parameter(major_radius, "torus.major-radius")?;
    positive_parameter(minor_radius, "torus.minor-radius")?;
    if minor_radius >= major_radius {
        return Err(OpsError::new(
            "torus.minor-radius",
            format!(
                "管半径必须小于环半径（实际管半径 {minor_radius}，环半径 {major_radius}）；\
                 否则环面自交/与轴相切，不是简单实体"
            ),
        ));
    }

    let mut builder = Builder::with_tolerance(ANALYTIC_SOLID_TOLERANCE);
    let surface = builder.add_surface(Surface::Torus(TorusSurface {
        center: origin,
        axis,
        x_axis,
        major_radius,
        minor_radius,
    }));
    // v=0 的外赤道圆：半径 R+r，法向 +axis。
    let outer_circle_curve = builder.add_curve(Curve::Arc(ArcCurve {
        reversed: false,
        center: origin,
        radius: major_radius + minor_radius,
        normal: axis,
        x_axis,
        start_angle: 0.0,
        end_angle: TAU,
    }));
    // u=0 的管截面圆：圆心 origin + R*x_axis，半径 r，法向 x_axis×axis
    // （使 normal×x_axis = +axis，即 v 增大方向的切向）。
    let tube_circle_curve = builder.add_curve(Curve::Arc(ArcCurve {
        reversed: false,
        center: origin + x_axis * major_radius,
        radius: minor_radius,
        normal: x_axis.cross(axis),
        x_axis,
        start_angle: 0.0,
        end_angle: TAU,
    }));
    let seam_point = origin + x_axis * (major_radius + minor_radius);
    let v_seam = builder.add_vertex(seam_point);
    let outer_edge = builder.add_edge(outer_circle_curve, v_seam, v_seam);
    let tube_edge = builder.add_edge(tube_circle_curve, v_seam, v_seam);

    // 环（参数矩形逆时针）：v=0 圆（u 0→2π）→ u=2π 管圆（v 0→2π）→
    // v=2π 圆（u 2π→0）→ u=0 管圆（v 2π→0）。
    let trim_v0 = builder.add_uv_trim([0.0, 0.0], [TAU, 0.0], outer_edge, false);
    let trim_u2 = builder.add_uv_trim([TAU, 0.0], [TAU, TAU], tube_edge, false);
    let trim_v2 = builder.add_uv_trim([TAU, TAU], [0.0, TAU], outer_edge, true);
    let trim_u0 = builder.add_uv_trim([0.0, TAU], [0.0, 0.0], tube_edge, true);
    let loop_index = builder.add_loop(LoopKind::Outer, vec![trim_v0, trim_u2, trim_v2, trim_u0]);
    let side = builder.add_face(surface, vec![loop_index]);
    builder.set_natural_domain(side, NaturalDomain::new([0.0, TAU], [0.0, TAU]));

    let mut brep = builder.finish();
    brep.shells.push(Shell {
        faces: vec![side],
        closed: true,
    });
    brep.flags.closed = true;
    brep.flags.solid = true;
    validate_solid(&brep, "torus")?;
    Ok(brep)
}

/* ───────────────────────── 轴对齐长方体 ───────────────────────── */

/// 轴对齐长方体实体。
///
/// - `center` 为几何中心（三轴半长的中点），`size` 为 `(长, 宽, 高)`：每个分量
///   必须有限且 **严格大于 0**，否则返回 `box.size` / `box.center`；
/// - 拓扑与 `geom-core::validate` 的 `closed_box_brep` 基准同构：6 张平面面、
///   12 条**共享**直线边、8 个顶点、1 个闭合壳；每张面的平面法向都是**外法向**，
///   环在 UV 参数平面里逆时针（`S_u × S_v` 即外法向，定向符号 +1）；
/// - 每张面写入轴对齐的 `naturalDomain`（该面 UV 包围盒），供面积/体积与
///   `surfaces_to_nurbs` 使用；
/// - 结束前调用 [`Brep::validate`] 与 [`validate_solid`]（裸边 / 边定向检查），
///   构造失败不会返回伪拓扑。
///
/// 质量属性：体积 = `size.x * size.y * size.z`，表面积 =
/// `2 * (xy + yz + zx)`（解析值，`solid_volume`/`solid_area` 实测在 1 ulp 内）。
pub fn box_solid(center: Point3, size: Vec3) -> OpsResult<Brep> {
    if !center.is_finite() {
        return Err(OpsError::new("box.center", "长方体中心坐标必须是有限数"));
    }
    if !size.is_finite() {
        return Err(OpsError::new("box.size", "长方体三轴尺寸必须是有限数"));
    }
    if size.x <= 0.0 || size.y <= 0.0 || size.z <= 0.0 {
        return Err(OpsError::new(
            "box.size",
            format!(
                "长方体三轴尺寸必须都大于 0，实际为 ({}, {}, {})",
                size.x, size.y, size.z
            ),
        ));
    }
    let half = Vec3::new(size.x * 0.5, size.y * 0.5, size.z * 0.5);
    // 顶点编号与 `geom-core` 闭合盒基准（`closed_box_brep`）一致：
    // 0..3 为 z = -half 的下环（逆时针看 +Z），4..7 为上环。
    let corners = [
        Point3::new(center.x - half.x, center.y - half.y, center.z - half.z),
        Point3::new(center.x + half.x, center.y - half.y, center.z - half.z),
        Point3::new(center.x + half.x, center.y + half.y, center.z - half.z),
        Point3::new(center.x - half.x, center.y + half.y, center.z - half.z),
        Point3::new(center.x - half.x, center.y - half.y, center.z + half.z),
        Point3::new(center.x + half.x, center.y - half.y, center.z + half.z),
        Point3::new(center.x + half.x, center.y + half.y, center.z + half.z),
        Point3::new(center.x - half.x, center.y + half.y, center.z + half.z),
    ];
    // 12 条边（起点顶点, 终点顶点）：下环、上环、4 条竖向棱。
    const EDGE_VERTICES: [(usize, usize); 12] = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ];
    let mut builder = Builder::new();
    for point in corners {
        builder.add_vertex(point);
    }
    let mut edges = [0usize; 12];
    for (slot, (start, end)) in EDGE_VERTICES.iter().enumerate() {
        let curve = builder.add_curve(Curve::Line(LineCurve {
            reversed: false,
            start: corners[*start],
            end: corners[*end],
        }));
        edges[slot] = builder.add_edge(curve, *start, *end);
    }
    // 6 张面：外法向 + 面内 x 轴 + 4 个顶点。平面 `y_axis = normal × x_axis`。
    let faces: [([usize; 4], Vec3, Vec3); 6] = [
        ([0, 1, 2, 3], -Vec3::Z, Vec3::X),
        ([4, 5, 6, 7], Vec3::Z, Vec3::X),
        ([0, 1, 5, 4], -Vec3::Y, Vec3::X),
        ([1, 2, 6, 5], Vec3::X, Vec3::Y),
        ([2, 3, 7, 6], Vec3::Y, Vec3::X),
        ([3, 0, 4, 7], -Vec3::X, Vec3::Y),
    ];
    for (corner_ids, normal, x_axis) in faces {
        let mut center_sum = Vec3::ZERO;
        for corner in corner_ids {
            center_sum += corners[corner].to_vec3();
        }
        let origin = Point3::new(
            center_sum.x * 0.25,
            center_sum.y * 0.25,
            center_sum.z * 0.25,
        );
        let y_axis = normal.cross(x_axis);
        // 4 个角点的 UV 与绕面心的极角；按极角升序排成参数平面里的逆时针环。
        let mut ring: Vec<([f64; 2], usize, f64)> = corner_ids
            .iter()
            .map(|corner| {
                let delta = corners[*corner] - origin;
                let uv = [delta.dot(x_axis), delta.dot(y_axis)];
                (uv, *corner, uv[1].atan2(uv[0]))
            })
            .collect();
        ring.sort_by(|left, right| left.2.total_cmp(&right.2));
        let mut u_min = f64::INFINITY;
        let mut u_max = f64::NEG_INFINITY;
        let mut v_min = f64::INFINITY;
        let mut v_max = f64::NEG_INFINITY;
        for (uv, _, _) in &ring {
            u_min = u_min.min(uv[0]);
            u_max = u_max.max(uv[0]);
            v_min = v_min.min(uv[1]);
            v_max = v_max.max(uv[1]);
        }
        let surface = builder.add_surface(Surface::Plane(PlaneSurface {
            origin,
            normal,
            x_axis,
        }));
        let mut trims = Vec::with_capacity(4);
        for position in 0..4 {
            let (from_uv, from_vertex, _) = ring[position];
            let (to_uv, to_vertex, _) = ring[(position + 1) % 4];
            let (slot, edge_start) = EDGE_VERTICES
                .iter()
                .enumerate()
                .find_map(|(slot, (start, end))| {
                    let connects = (*start == from_vertex && *end == to_vertex)
                        || (*end == from_vertex && *start == to_vertex);
                    connects.then_some((slot, *start))
                })
                .ok_or_else(|| {
                    OpsError::new("box.edge", "长方体面的环上找不到对应棱边（内部错误）")
                })?;
            // 环的前进方向与 edge 自然方向相反时 `reversed = true`。
            let reversed = edge_start == to_vertex;
            trims.push(builder.add_uv_trim(from_uv, to_uv, edges[slot], reversed));
        }
        let loop_index = builder.add_loop(LoopKind::Outer, trims);
        let face = builder.add_face(surface, vec![loop_index]);
        builder.set_natural_domain(face, NaturalDomain::new([u_min, u_max], [v_min, v_max]));
    }
    let mut brep = builder.finish();
    brep.shells.push(Shell {
        faces: (0..6).collect(),
        closed: true,
    });
    brep.flags.closed = true;
    brep.flags.solid = true;
    validate_solid(&brep, "box")?;
    Ok(brep)
}

/* ───────────────────────── 仿射变换 ───────────────────────── */

/// 3×3 线性部分（按行存放）+ 平移，从 [`Transform`] 拆出后反复使用。
#[derive(Clone, Copy, Debug)]
struct Affine3 {
    linear: [[f64; 3]; 3],
    translation: Vec3,
}

impl Affine3 {
    fn from_transform(transform: &Transform) -> Self {
        let matrix = transform.matrix;
        Self {
            linear: [
                [matrix[0][0], matrix[0][1], matrix[0][2]],
                [matrix[1][0], matrix[1][1], matrix[1][2]],
                [matrix[2][0], matrix[2][1], matrix[2][2]],
            ],
            translation: Vec3::new(matrix[0][3], matrix[1][3], matrix[2][3]),
        }
    }

    fn apply_point(&self, point: Point3) -> Point3 {
        let row = |index: usize| {
            self.linear[index][0] * point.x
                + self.linear[index][1] * point.y
                + self.linear[index][2] * point.z
                + self.translation.to_array()[index]
        };
        Point3::new(row(0), row(1), row(2))
    }

    fn apply_vector(&self, vector: Vec3) -> Vec3 {
        let row = |index: usize| {
            self.linear[index][0] * vector.x
                + self.linear[index][1] * vector.y
                + self.linear[index][2] * vector.z
        };
        Vec3::new(row(0), row(1), row(2))
    }

    fn determinant(&self) -> f64 {
        let linear = self.linear;
        linear[0][0] * (linear[1][1] * linear[2][2] - linear[1][2] * linear[2][1])
            - linear[0][1] * (linear[1][0] * linear[2][2] - linear[1][2] * linear[2][0])
            + linear[0][2] * (linear[1][0] * linear[2][1] - linear[1][1] * linear[2][0])
    }

    fn max_abs_entry(&self) -> f64 {
        self.linear
            .iter()
            .flatten()
            .chain(self.translation.to_array().iter())
            .fold(0.0_f64, |scale, value| scale.max(value.abs()))
    }
}

/// 线性部分若是 `s · O`（`O` 正交、`s > 0`，允许 `det(O) = ±1`）返回 `s`。
///
/// 这是「平移 + 旋转 + 等比缩放（可带镜像）」的判别；解析曲面（cylinder/
/// cone/sphere/torus）只有在这种相似变换下才能保持曲面类型与参数语义。
fn similarity_scale(linear: &[[f64; 3]; 3]) -> Option<f64> {
    let rows = [
        Vec3::new(linear[0][0], linear[0][1], linear[0][2]),
        Vec3::new(linear[1][0], linear[1][1], linear[1][2]),
        Vec3::new(linear[2][0], linear[2][1], linear[2][2]),
    ];
    let squared =
        (rows[0].length_squared() + rows[1].length_squared() + rows[2].length_squared()) / 3.0;
    if !squared.is_finite() || squared <= 0.0 {
        return None;
    }
    let tolerance = squared * 1e-10;
    for (row_index, row) in rows.iter().enumerate() {
        for (column_index, other) in rows.iter().enumerate() {
            let expected = if row_index == column_index {
                squared
            } else {
                0.0
            };
            if (row.dot(*other) - expected).abs() > tolerance {
                return None;
            }
        }
    }
    Some(squared.sqrt())
}

/// 2D 参数平面上的仿射映射 `(u, v) → (uu·u + uv·v + u0, vu·u + vv·v + v0)`。
#[derive(Clone, Copy, Debug, PartialEq)]
struct UvAffine {
    uu: f64,
    uv: f64,
    u0: f64,
    vu: f64,
    vv: f64,
    v0: f64,
}

impl UvAffine {
    fn apply(self, point: Uv) -> Uv {
        [
            self.uu * point[0] + self.uv * point[1] + self.u0,
            self.vu * point[0] + self.vv * point[1] + self.v0,
        ]
    }

    /// 是否与恒等映射在 1e-12 相对误差内一致（平移/旋转时跳过 UV 重写，
    /// 避免把浮点舍入噪声写进 2D 曲线）。
    fn is_identity(self) -> bool {
        const TOLERANCE: f64 = 1e-12;
        (self.uu - 1.0).abs() <= TOLERANCE
            && self.uv.abs() <= TOLERANCE
            && self.u0.abs() <= TOLERANCE
            && self.vu.abs() <= TOLERANCE
            && (self.vv - 1.0).abs() <= TOLERANCE
            && self.v0.abs() <= TOLERANCE
    }
}

/// 一张曲面在变换后的表示 + 该面 2D 参数曲线的重映射（`None` = 恒等）。
#[derive(Clone, Debug)]
struct SurfacePlan {
    surface: Surface,
    uv: Option<UvAffine>,
}

/// 仿射变换实体：平移 / 旋转 / 等比或三轴缩放（含负缩放/镜像）。
///
/// 行为约定：
/// - **只改坐标，不改拓扑**：faces/edges/vertices/trims/loops/shells 的数量与
///   连接关系保持不变（`transform.invalid` 只会出现在输入本身不自洽时）；
/// - `transform` 的线性部分必须可逆（行列式非零且不退化），否则
///   `transform.degenerate`——零缩放会把实体压成面/线，不返回伪几何；
/// - **相似变换**（平移 + 旋转 + 等比缩放，`LᵀL = s²I`）逐类解析保型：
///   plane/cylinder/cone/sphere/torus/revolution 保持原曲面类型，NURBS 控制点
///   线性映射；UV 参数按曲面族重映射（plane：`u,v × s`；cylinder/cone：`v × s`；
///   torus/sphere：不变；镜像时 `u → 周期上界 − u`）；
/// - **非相似仿射**（三轴不等比缩放/剪切）对平面、NURBS、拉伸曲面精确
///   （平面用 2D 仿射重写 UV；cone/torus/revolution 先经
///   [`crate::surface_normalize::surface_to_nurbs`] 精确归一化为 NURBS 再变换）；
///   cylinder/sphere 的三轴不等比缩放不是同类曲面，显式
///   `transform.unsupported`（不伪造近似曲面）；
/// - **负缩放（det < 0）**：几何镜像后曲面参数法向随 `det` 翻转，因此把每张
///   面的 `reversed` 取反。这样 `validate` 的边使用/定向自洽性仍然成立，
///   有效外法向仍然朝外，`solid_volume` 返回正体积（见模块测试
///   `negative_scale_flips_faces_and_keeps_volume_positive`）；
/// - 带 `edge.domain` 的弧形/椭圆边在镜像或非相似变换下参数化会改变，显式
///   `transform.unsupported`（本仓库构造器生成的实体 `edge.domain` 均为空）。
pub fn transform_solid(brep: &Brep, transform: &Transform) -> OpsResult<Brep> {
    if !transform.is_finite() {
        return Err(OpsError::new(
            "transform.non-finite",
            "变换矩阵包含非有限分量",
        ));
    }
    let affine = Affine3::from_transform(transform);
    let determinant = affine.determinant();
    let entry_scale = affine.max_abs_entry();
    if !determinant.is_finite()
        || entry_scale <= 0.0
        || determinant.abs() <= 1e-12 * entry_scale.powi(3)
    {
        return Err(OpsError::new(
            "transform.degenerate",
            format!(
                "变换线性部分退化（行列式 {determinant}，最大元素 {entry_scale}）：零缩放/降维无法表示合法实体"
            ),
        ));
    }
    let flipped = determinant < 0.0;
    let similarity = similarity_scale(&affine.linear);
    // 参数化守卫：弧/椭圆边在镜像或非相似变换下不再是「同参数」的弧/椭圆。
    if similarity.is_none() || flipped {
        for edge in &brep.edges {
            if edge.domain.is_none() {
                continue;
            }
            let Some(curve) = brep.curves.get(edge.curve) else {
                continue;
            };
            if !matches!(curve, Curve::Line(_) | Curve::Polyline(_) | Curve::Nurbs(_)) {
                return Err(OpsError::new(
                    "transform.unsupported",
                    "带 edge 参数域的弧形/椭圆/复合边在该变换下参数化会改变；\
                     请先重建边或改用不带镜像的相似变换",
                ));
            }
        }
    }
    let surface_bounds = surface_parameter_bounds(brep);
    let mut plans = Vec::with_capacity(brep.surfaces.len());
    for (surface_index, surface) in brep.surfaces.iter().enumerate() {
        let bounds = surface_bounds.get(surface_index).copied().flatten();
        plans.push(transform_surface_plan(
            surface, &affine, flipped, similarity, bounds,
        )?);
    }
    let mut output = brep.clone();
    for (surface_index, plan) in plans.iter().enumerate() {
        output.surfaces[surface_index] = plan.surface.clone();
    }
    for vertex in &mut output.vertices {
        vertex.point = affine.apply_point(vertex.point);
    }
    // 3D 边曲线：把边引用的曲线以及 trim.curve3d 引用的曲线各变换一次。
    let mut done_3d: std::collections::HashSet<usize> = std::collections::HashSet::new();
    let mut curve_indices: Vec<usize> = output.edges.iter().map(|edge| edge.curve).collect();
    curve_indices.extend(output.trims.iter().filter_map(|trim| trim.curve_3d));
    for curve_index in curve_indices {
        if !done_3d.insert(curve_index) {
            continue;
        }
        let curve = output.curves.get(curve_index).cloned().ok_or_else(|| {
            OpsError::new(
                "transform.curve",
                format!("曲线索引 {curve_index} 越界（内部错误）"),
            )
        })?;
        let transformed = transform_curve_3d(&curve, &affine, flipped, similarity)?;
        let converted_to_nurbs =
            matches!(&transformed, Curve::Nurbs(_)) && !matches!(&curve, Curve::Nurbs(_));
        if converted_to_nurbs {
            if let Some(attributes) = output.curve_attributes.get_mut(curve_index) {
                attributes.source_domain = None;
            }
        }
        output.curves[curve_index] = transformed;
    }
    // 2D trim 曲线：按所属面的 UV 映射原地重写；同一条曲线被不同映射引用时
    // 复制一份（正常构造器不会出现，防御性处理）。
    let mut done_2d: std::collections::HashMap<usize, (UvAffine, Curve)> =
        std::collections::HashMap::new();
    for face_index in 0..output.faces.len() {
        let surface_index = output.faces[face_index].surface;
        let Some(map) = plans.get(surface_index).and_then(|plan| plan.uv) else {
            continue;
        };
        if map.is_identity() {
            continue;
        }
        let loop_indices = output.faces[face_index].loops.clone();
        for loop_index in loop_indices {
            let trims = output.loops[loop_index].trims.clone();
            for trim_index in trims {
                let Some(curve_index) = output.trims[trim_index].curve_2d else {
                    continue;
                };
                let original = output.curves.get(curve_index).cloned().ok_or_else(|| {
                    OpsError::new(
                        "transform.curve",
                        format!("2D trim 曲线索引 {curve_index} 越界（内部错误）"),
                    )
                })?;
                match done_2d.get(&curve_index) {
                    Some((existing_map, _)) if *existing_map == map => {}
                    Some((_, original_curve)) => {
                        let transformed = transform_uv_curve(original_curve, &map)?;
                        let new_index = output.curves.len();
                        output.curves.push(transformed);
                        if !output.curve_attributes.is_empty() {
                            output.curve_attributes.push(Default::default());
                        }
                        output.trims[trim_index].curve_2d = Some(new_index);
                    }
                    None => {
                        output.curves[curve_index] = transform_uv_curve(&original, &map)?;
                        done_2d.insert(curve_index, (map, original));
                    }
                }
            }
        }
    }
    // 面自然域：套用同一 UV 映射（四角取包围盒；退化则丢弃，不写非法域）。
    for face_index in 0..output.faces.len() {
        let surface_index = output.faces[face_index].surface;
        let Some(map) = plans.get(surface_index).and_then(|plan| plan.uv) else {
            continue;
        };
        if map.is_identity() {
            continue;
        }
        let Some(attributes) = output.face_attributes.get_mut(face_index) else {
            continue;
        };
        let Some(domain) = attributes.natural_domain else {
            continue;
        };
        attributes.natural_domain = transform_uv_domain(domain, &map);
    }
    if flipped {
        for face in &mut output.faces {
            face.reversed = !face.reversed;
        }
    }
    output.validate().map_err(|errors| {
        OpsError::new(
            "transform.invalid",
            format!("变换结果未通过拓扑校验，已放弃结果：\n{errors}"),
        )
    })?;
    Ok(output)
}

/// 每张曲面的有限参数范围（所有引用它的面的自然域并集）。
fn surface_parameter_bounds(brep: &Brep) -> Vec<Option<([f64; 2], [f64; 2])>> {
    let mut ranges: Vec<Option<([f64; 2], [f64; 2])>> = vec![None; brep.surfaces.len()];
    for (face_index, face) in brep.faces.iter().enumerate() {
        let Some(domain) = brep.face_natural_domain(face_index) else {
            continue;
        };
        if !domain.is_valid() {
            continue;
        }
        let Some(slot) = ranges.get_mut(face.surface) else {
            continue;
        };
        *slot = Some(match *slot {
            None => (domain.u, domain.v),
            Some((u, v)) => (
                [u[0].min(domain.u[0]), u[1].max(domain.u[1])],
                [v[0].min(domain.v[0]), v[1].max(domain.v[1])],
            ),
        });
    }
    ranges
}

fn transform_surface_plan(
    surface: &Surface,
    affine: &Affine3,
    flipped: bool,
    similarity: Option<f64>,
    bounds: Option<([f64; 2], [f64; 2])>,
) -> OpsResult<SurfacePlan> {
    let scale = similarity;
    let sign = if flipped { -1.0 } else { 1.0 };
    match surface {
        Surface::Plane(plane) => transform_plane_plan(plane, affine),
        Surface::Nurbs(nurbs) => Ok(SurfacePlan {
            surface: Surface::Nurbs(transform_nurbs_control_points(nurbs, affine)),
            uv: None,
        }),
        Surface::Extrusion(extrusion) => Ok(SurfacePlan {
            surface: Surface::Extrusion(ExtrusionSurface {
                profile: transform_curve_3d(&extrusion.profile, affine, flipped, similarity)?,
                vector: affine.apply_vector(extrusion.vector),
                u_domain: extrusion.u_domain,
                v_domain: extrusion.v_domain,
            }),
            uv: None,
        }),
        Surface::Cylinder(cylinder) => {
            let Some(scale) = scale else {
                return Err(unsupported_surface_transform(
                    "cylinder",
                    "圆柱面的三轴不等比缩放不是同类曲面",
                ));
            };
            let axis = affine
                .apply_vector(cylinder.axis)
                .normalized()
                .ok_or_else(|| OpsError::new("transform.degenerate", "圆柱轴在变换后退化"))?;
            let x_axis = affine
                .apply_vector(cylinder.x_axis)
                .normalized()
                .ok_or_else(|| OpsError::new("transform.degenerate", "圆柱参考轴在变换后退化"))?;
            Ok(SurfacePlan {
                surface: Surface::Cylinder(CylinderSurface {
                    origin: affine.apply_point(cylinder.origin),
                    axis,
                    x_axis,
                    radius: cylinder.radius * scale,
                }),
                uv: Some(u_period_uv(sign, scale)),
            })
        }
        Surface::Cone(cone) => {
            if let Some(scale) = scale {
                let axis = affine
                    .apply_vector(cone.axis)
                    .normalized()
                    .ok_or_else(|| OpsError::new("transform.degenerate", "圆锥轴在变换后退化"))?;
                let x_axis = affine
                    .apply_vector(cone.x_axis)
                    .normalized()
                    .ok_or_else(|| {
                        OpsError::new("transform.degenerate", "圆锥参考轴在变换后退化")
                    })?;
                Ok(SurfacePlan {
                    surface: Surface::Cone(ConeSurface {
                        apex: affine.apply_point(cone.apex),
                        axis,
                        x_axis,
                        half_angle: cone.half_angle,
                    }),
                    uv: Some(u_period_uv(sign, scale)),
                })
            } else {
                normalize_then_transform(surface, affine, bounds)
            }
        }
        Surface::Torus(torus) => {
            if let Some(scale) = scale {
                let axis = affine
                    .apply_vector(torus.axis)
                    .normalized()
                    .ok_or_else(|| OpsError::new("transform.degenerate", "圆环轴在变换后退化"))?;
                let x_axis = affine
                    .apply_vector(torus.x_axis)
                    .normalized()
                    .ok_or_else(|| {
                        OpsError::new("transform.degenerate", "圆环参考轴在变换后退化")
                    })?;
                Ok(SurfacePlan {
                    surface: Surface::Torus(TorusSurface {
                        center: affine.apply_point(torus.center),
                        axis,
                        x_axis,
                        major_radius: torus.major_radius * scale,
                        minor_radius: torus.minor_radius * scale,
                    }),
                    uv: Some(UvAffine {
                        uu: sign,
                        uv: 0.0,
                        u0: if flipped { TAU } else { 0.0 },
                        vu: 0.0,
                        vv: 1.0,
                        v0: 0.0,
                    }),
                })
            } else {
                normalize_then_transform(surface, affine, bounds)
            }
        }
        Surface::Sphere(sphere) => {
            // 球面参数化固定在世界 Z 轴（见 `geom_nurbs::evaluate_surface`），
            // 只有「平移 + 各向同性正缩放」保持同一 UV 参数语义。
            let Some(scale) = scale else {
                return Err(unsupported_surface_transform(
                    "sphere",
                    "球面的三轴不等比缩放不是同类曲面",
                ));
            };
            let diagonal = affine.linear[0][0];
            let scalar = (0..3).all(|row| {
                (0..3).all(|column| {
                    let expected = if row == column { diagonal } else { 0.0 };
                    (affine.linear[row][column] - expected).abs() <= 1e-12 * scale
                })
            });
            if !scalar || diagonal <= 0.0 {
                return Err(unsupported_surface_transform(
                    "sphere",
                    "球面参数化固定在世界 Z 轴，只支持平移 + 各向同性正缩放",
                ));
            }
            Ok(SurfacePlan {
                surface: Surface::Sphere(SphereSurface {
                    center: affine.apply_point(sphere.center),
                    radius: sphere.radius * scale,
                }),
                uv: None,
            })
        }
        Surface::Revolution(revolution) => {
            if scale.is_some() {
                let axis_direction = affine
                    .apply_vector(revolution.axis_direction)
                    .normalized()
                    .ok_or_else(|| {
                        OpsError::new("transform.degenerate", "旋转曲面轴在变换后退化")
                    })?;
                let [low, high] = revolution.u_domain.unwrap_or([0.0, TAU]);
                Ok(SurfacePlan {
                    surface: Surface::Revolution(RevolutionSurface {
                        curve: transform_curve_3d(&revolution.curve, affine, flipped, similarity)?,
                        axis_origin: affine.apply_point(revolution.axis_origin),
                        axis_direction,
                        u_domain: revolution.u_domain,
                        v_domain: revolution.v_domain,
                    }),
                    uv: if flipped {
                        Some(UvAffine {
                            uu: -1.0,
                            uv: 0.0,
                            u0: low + high,
                            vu: 0.0,
                            vv: 1.0,
                            v0: 0.0,
                        })
                    } else {
                        None
                    },
                })
            } else {
                normalize_then_transform(surface, affine, bounds)
            }
        }
    }
}

/// 周期方向 `u`（`[0, 2π]`）的相似变换重映射；`vv` 是 `v` 的缩放（cylinder/
/// cone 的 v 是轴向量纲，随等比缩放 s 缩放）。
fn u_period_uv(sign: f64, scale: f64) -> UvAffine {
    UvAffine {
        uu: sign,
        uv: 0.0,
        u0: if sign < 0.0 { TAU } else { 0.0 },
        vu: 0.0,
        vv: scale,
        v0: 0.0,
    }
}

fn transform_plane_plan(plane: &PlaneSurface, affine: &Affine3) -> OpsResult<SurfacePlan> {
    let origin = affine.apply_point(plane.origin);
    let x_vector = affine.apply_vector(plane.x_axis);
    let y_vector = affine.apply_vector(plane.y_axis());
    let x_length = x_vector.length();
    if !x_length.is_finite() || x_length <= 0.0 {
        return Err(OpsError::new(
            "transform.degenerate",
            "平面参考轴在变换后退化",
        ));
    }
    let x_axis = x_vector / x_length;
    let normal = x_axis.cross(y_vector).normalized().ok_or_else(|| {
        OpsError::new("transform.degenerate", "平面法向在变换后退化（平面被压扁）")
    })?;
    let y_axis = normal.cross(x_axis);
    let vv = y_vector.dot(y_axis);
    if !vv.is_finite() || vv.abs() <= 1e-300 {
        return Err(OpsError::new(
            "transform.degenerate",
            "平面在变换后退化为一条线（UV 面积为零）",
        ));
    }
    let uv = UvAffine {
        uu: x_length,
        uv: y_vector.dot(x_axis),
        u0: 0.0,
        vu: 0.0,
        vv,
        v0: 0.0,
    };
    Ok(SurfacePlan {
        surface: Surface::Plane(PlaneSurface {
            origin,
            normal,
            x_axis,
        }),
        uv: if uv.is_identity() { None } else { Some(uv) },
    })
}

/// 非相似仿射下把 cone/torus/revolution 精确归一化为 NURBS 再变换控制点。
fn normalize_then_transform(
    surface: &Surface,
    affine: &Affine3,
    bounds: Option<([f64; 2], [f64; 2])>,
) -> OpsResult<SurfacePlan> {
    let (u_range, v_range) = match bounds {
        Some((u, v)) => (Some(u), Some(v)),
        None => (None, None),
    };
    let converted =
        crate::surface_normalize::surface_to_nurbs(surface, u_range, v_range).map_err(|error| {
            OpsError::new(
                "transform.unsupported",
                format!(
                    "{} 面片在非相似变换下需要先精确归一化为 NURBS，但缺少有限参数域：{}",
                    surface.kind(),
                    error.message
                ),
            )
        })?;
    let Surface::Nurbs(nurbs) = converted else {
        return Err(unsupported_surface_transform(
            surface.kind(),
            "该曲面无法精确归一化为 NURBS",
        ));
    };
    Ok(SurfacePlan {
        surface: Surface::Nurbs(transform_nurbs_control_points(&nurbs, affine)),
        uv: None,
    })
}

fn unsupported_surface_transform(kind: &str, reason: &str) -> OpsError {
    OpsError::new(
        "transform.unsupported",
        format!("{kind}：{reason}；显式报错而不是伪造近似曲面"),
    )
}

fn transform_nurbs_control_points(nurbs: &NurbsSurface, affine: &Affine3) -> NurbsSurface {
    NurbsSurface {
        degree_u: nurbs.degree_u,
        degree_v: nurbs.degree_v,
        knots_u: nurbs.knots_u.clone(),
        knots_v: nurbs.knots_v.clone(),
        control_points: nurbs
            .control_points
            .iter()
            .map(|row| row.iter().map(|point| affine.apply_point(*point)).collect())
            .collect(),
        weights: nurbs.weights.clone(),
        rational: nurbs.rational,
        periodic_u: nurbs.periodic_u,
        periodic_v: nurbs.periodic_v,
    }
}

fn transform_nurbs_curve(nurbs: &NurbsCurve, affine: &Affine3) -> NurbsCurve {
    NurbsCurve {
        reversed: nurbs.reversed,
        degree: nurbs.degree,
        knots: nurbs.knots.clone(),
        control_points: nurbs
            .control_points
            .iter()
            .map(|point| affine.apply_point(*point))
            .collect(),
        weights: nurbs.weights.clone(),
        rational: nurbs.rational,
        closed: nurbs.closed,
        periodic: nurbs.periodic,
    }
}

/// 3D 曲线变换：相似变换下保持 line/polyline/arc/ellipse 类型，其余（以及
/// 非相似仿射）走精确 NURBS 控制点映射（弧→有理二次 NURBS，几何精确）。
fn transform_curve_3d(
    curve: &Curve,
    affine: &Affine3,
    flipped: bool,
    similarity: Option<f64>,
) -> OpsResult<Curve> {
    match curve {
        Curve::Line(line) => Ok(Curve::Line(LineCurve {
            reversed: line.reversed,
            start: affine.apply_point(line.start),
            end: affine.apply_point(line.end),
        })),
        Curve::Polyline(polyline) => Ok(Curve::Polyline(PolylineCurve {
            reversed: polyline.reversed,
            closed: polyline.closed,
            points: polyline
                .points
                .iter()
                .map(|point| affine.apply_point(*point))
                .collect(),
        })),
        Curve::Arc(arc) => {
            let Some(scale) = similarity else {
                return curve_to_transformed_nurbs(curve, affine);
            };
            let sign = if flipped { -1.0 } else { 1.0 };
            let normal = affine
                .apply_vector(arc.normal)
                .normalized()
                .ok_or_else(|| OpsError::new("transform.degenerate", "圆弧法向在变换后退化"))?;
            let x_axis = affine
                .apply_vector(arc.x_axis)
                .normalized()
                .ok_or_else(|| OpsError::new("transform.degenerate", "圆弧参考轴在变换后退化"))?;
            Ok(Curve::Arc(ArcCurve {
                reversed: arc.reversed,
                center: affine.apply_point(arc.center),
                radius: arc.radius * scale,
                normal: normal * sign,
                x_axis,
                start_angle: arc.start_angle * sign,
                end_angle: arc.end_angle * sign,
            }))
        }
        Curve::Ellipse(ellipse) => {
            let Some(scale) = similarity else {
                return curve_to_transformed_nurbs(curve, affine);
            };
            let sign = if flipped { -1.0 } else { 1.0 };
            let normal = affine
                .apply_vector(ellipse.normal)
                .normalized()
                .ok_or_else(|| OpsError::new("transform.degenerate", "椭圆法向在变换后退化"))?;
            let x_axis = affine
                .apply_vector(ellipse.x_axis)
                .normalized()
                .ok_or_else(|| OpsError::new("transform.degenerate", "椭圆长轴在变换后退化"))?;
            Ok(Curve::Ellipse(EllipseCurve {
                reversed: ellipse.reversed,
                center: affine.apply_point(ellipse.center),
                normal: normal * sign,
                x_axis,
                major_radius: ellipse.major_radius * scale,
                minor_radius: ellipse.minor_radius * scale,
                start_angle: ellipse.start_angle * sign,
                end_angle: ellipse.end_angle * sign,
            }))
        }
        Curve::Nurbs(nurbs) => Ok(Curve::Nurbs(transform_nurbs_curve(nurbs, affine))),
        Curve::PolyCurve(_) => curve_to_transformed_nurbs(curve, affine),
    }
}

fn curve_to_transformed_nurbs(curve: &Curve, affine: &Affine3) -> OpsResult<Curve> {
    let nurbs = to_nurbs(curve).map_err(|error| {
        OpsError::new(
            "transform.curve",
            format!("曲线无法精确转换为 NURBS 再变换：{error}"),
        )
    })?;
    Ok(Curve::Nurbs(transform_nurbs_curve(&nurbs, affine)))
}

/// 2D trim 曲线的参数平面仿射重写；line/polyline 直接映射点，其余精确转 NURBS。
fn transform_uv_curve(curve: &Curve, map: &UvAffine) -> OpsResult<Curve> {
    let map_point = |point: Point3| {
        Point3::new(
            map.uu * point.x + map.uv * point.y + map.u0,
            map.vu * point.x + map.vv * point.y + map.v0,
            point.z,
        )
    };
    match curve {
        Curve::Line(line) => Ok(Curve::Line(LineCurve {
            reversed: line.reversed,
            start: map_point(line.start),
            end: map_point(line.end),
        })),
        Curve::Polyline(polyline) => Ok(Curve::Polyline(PolylineCurve {
            reversed: polyline.reversed,
            closed: polyline.closed,
            points: polyline
                .points
                .iter()
                .map(|point| map_point(*point))
                .collect(),
        })),
        _ => {
            let nurbs = to_nurbs(curve).map_err(|error| {
                OpsError::new(
                    "transform.uv-curve",
                    format!("2D trim 曲线无法转换为 NURBS 再重映射：{error}"),
                )
            })?;
            let mut mapped = NurbsCurve {
                reversed: nurbs.reversed,
                degree: nurbs.degree,
                knots: nurbs.knots.clone(),
                control_points: nurbs
                    .control_points
                    .iter()
                    .map(|point| map_point(*point))
                    .collect(),
                weights: nurbs.weights.clone(),
                rational: nurbs.rational,
                closed: nurbs.closed,
                periodic: nurbs.periodic,
            };
            for point in &mut mapped.control_points {
                point.z = 0.0;
            }
            Ok(Curve::Nurbs(mapped))
        }
    }
}

fn transform_uv_domain(domain: NaturalDomain, map: &UvAffine) -> Option<NaturalDomain> {
    let corners = [
        [domain.u[0], domain.v[0]],
        [domain.u[0], domain.v[1]],
        [domain.u[1], domain.v[0]],
        [domain.u[1], domain.v[1]],
    ];
    let mut u_min = f64::INFINITY;
    let mut u_max = f64::NEG_INFINITY;
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;
    for corner in corners {
        let mapped = map.apply(corner);
        u_min = u_min.min(mapped[0]);
        u_max = u_max.max(mapped[0]);
        v_min = v_min.min(mapped[1]);
        v_max = v_max.max(mapped[1]);
    }
    let mapped = NaturalDomain::new([u_min, u_max], [v_min, v_max]);
    mapped.is_valid().then_some(mapped)
}

/* ───────────────────────── 拓扑/质量属性 ───────────────────────── */

/// 每条 edge 被多少条**活跃** trim 使用（下标与 `edges` 平行）。
///
/// 只统计 `faces → loops → trims` 可达的 trim；面编辑（trim/untrim）为支持
/// 历史恢复会把旧 loop/trim 留在表里，它们不再属于当前拓扑，不能计入使用次数。
pub fn edge_trim_counts(brep: &Brep) -> Vec<usize> {
    let mut counts = vec![0usize; brep.edges.len()];
    for face in &brep.faces {
        for loop_index in &face.loops {
            let Some(loop_) = brep.loops.get(*loop_index) else {
                continue;
            };
            for trim_index in &loop_.trims {
                let Some(trim) = brep.trims.get(*trim_index) else {
                    continue;
                };
                if let Some(edge) = trim.edge {
                    if let Some(slot) = counts.get_mut(edge) {
                        *slot += 1;
                    }
                }
            }
        }
    }
    counts
}

/// 裸边：活跃使用次数不等于 2 的 edge（水密实体应为空）。
///
/// 孤立的旧 loop/trim/edge（面编辑为 untrim 保留的历史）不算裸边：活跃使用
/// 次数为 0 的 edge 已不属于当前拓扑；被使用的 edge 只有恰好 2 条 trim 才是
/// 流形内部边。
pub fn naked_edges(brep: &Brep) -> Vec<usize> {
    edge_trim_counts(brep)
        .into_iter()
        .enumerate()
        .filter(|(_, count)| *count != 0 && *count != 2)
        .map(|(index, _)| index)
        .collect()
}

/// 质量属性入口的曲面前置校验。
///
/// NURBS 控制网/权重在这里**完整扫描一次**（O(rows×cols)）；之后自适应 Gauss
/// 循环里的逐点求值只做 O(degree²) 的局部检查。这是 P2 的性能修复入口：
/// 旧实现把整网格校验复制进了每次求值（pipe 的 131,712 次采样 × 99×9）。
///
/// 只校验面实际引用的曲面：Brep 为支持面编辑会保留历史表面，未被引用的
/// 表面不应影响质量属性。
fn validate_quality_surfaces(brep: &Brep) -> OpsResult<()> {
    for face in &brep.faces {
        if let Some(surface) = brep.surfaces.get(face.surface) {
            geom_nurbs::surface::validate_surface(surface)?;
        }
    }
    Ok(())
}

/// 实体表面积：所有面 `face_area` 之和。
///
/// 对解析闭合面片补一层兜底：ON_Brep/构造器里的整圆柱、半球、圆环有时只在
/// 面上记录**接缝环**（UV 环面积退化为 0），此时 `face_area` 只能给出 0；
/// 这类面片有显式自然域矩形，直接用解析公式在矩形上积分（见
/// [`analytic_rectangle_area`]）。**平面与自由曲面不兜底**，避免把裁剪区域
/// 误当成整块曲面而虚增面积。
///
/// G-2：逐面走不做拓扑校验的内部版本（避免 O(面数²)），全部面算完后对整份
/// Brep 校验一次拓扑；环不闭合、`curve_3d` 越界等非法输入返回 `area.topology`，
/// 不再静默出数。逐面计算保留原有面级稳定错误码的优先级。
pub fn solid_area(brep: &Brep, tolerance: f64) -> OpsResult<f64> {
    validate_quality_surfaces(brep)?;
    let mut total = 0.0;
    for face in 0..brep.faces.len() {
        let direct = crate::surface_edit::face_area_unchecked(brep, face, tolerance);
        let area = match direct {
            Ok(area) if area.is_finite() && area > 0.0 => area,
            Ok(area) => analytic_seam_area(brep, face).unwrap_or(area),
            Err(error) => match analytic_seam_area(brep, face) {
                Some(fallback) => fallback,
                None => return Err(error),
            },
        };
        total += area;
    }
    crate::surface_edit::validate_area_topology(brep)?;
    Ok(total)
}

/// 解析曲面「接缝环」面片的自然域面积兜底。
///
/// 只接受**有显式自然域**的解析面（cylinder/cone/sphere/torus）：这类面在
/// `geom-adv` 的抽壳/圆角/布尔输出中经常用一条闭合接缝边表示整块参数矩形，
/// UV 环退化但自然域矩形就是面片本身。自由曲面/平面不在此列。
pub(crate) fn analytic_seam_area(brep: &Brep, face: usize) -> Option<f64> {
    let face_object = brep.faces.get(face)?;
    let surface = brep.surfaces.get(face_object.surface)?;
    if matches!(
        surface,
        Surface::Plane(_) | Surface::Nurbs(_) | Surface::Revolution(_) | Surface::Extrusion(_)
    ) {
        return None;
    }
    let domain = brep.face_natural_domain(face)?;
    if !domain.is_valid() {
        return None;
    }
    analytic_rectangle_area(surface, domain.u, domain.v)
}

/// 解析参数矩形上的精确面积。
///
/// 公式与 `geom-nurbs` 的解析参数化同口径：
/// - 圆柱：`|S_u × S_v| = R`；
/// - 球：`|S_u × S_v| = r² cos v`；
/// - 圆锥：`|S_u × S_v| = |v| tanα / cosα`；
/// - 圆环：`|S_u × S_v| = r (R + r cos v)`。
///
/// 返回 `None` 表示参数区间不在该参数化的有效范围（球超出 ±π/2、圆锥半顶角
/// 非法、圆环环线穿轴等），调用方必须退回 UV 环数值积分，不能猜。
fn analytic_rectangle_area(surface: &Surface, u: [f64; 2], v: [f64; 2]) -> Option<f64> {
    if !u[0].is_finite()
        || !u[1].is_finite()
        || !v[0].is_finite()
        || !v[1].is_finite()
        || u[1] <= u[0]
        || v[1] <= v[0]
    {
        return None;
    }
    let du = u[1] - u[0];
    let dv = v[1] - v[0];
    let area = match surface {
        Surface::Cylinder(cylinder) => cylinder.radius * du * dv,
        Surface::Sphere(sphere) => {
            if v[0] < -FRAC_PI_2 - 1e-12 || v[1] > FRAC_PI_2 + 1e-12 {
                return None;
            }
            sphere.radius * sphere.radius * du * (v[1].sin() - v[0].sin())
        }
        Surface::Cone(cone) => {
            let half_angle = cone.half_angle;
            if !(half_angle > 0.0 && half_angle < FRAC_PI_2) {
                return None;
            }
            // ∫|v| dv：圆锥参数 v 可以取负（顶点另一侧），必须取绝对值。
            let integral_v = if v[0] >= 0.0 {
                0.5 * (v[1] * v[1] - v[0] * v[0])
            } else if v[1] <= 0.0 {
                0.5 * (v[0] * v[0] - v[1] * v[1])
            } else {
                0.5 * (v[1] * v[1] + v[0] * v[0])
            };
            du * half_angle.tan() / half_angle.cos() * integral_v
        }
        Surface::Torus(torus) => {
            // 环线半径 R + r·cos v 必须非负（标准圆环）；自交环退数值。
            if torus.minor_radius <= 0.0 || torus.major_radius - torus.minor_radius < -1e-12 {
                return None;
            }
            du * torus.minor_radius
                * (torus.major_radius * dv + torus.minor_radius * (v[1].sin() - v[0].sin()))
        }
        _ => return None,
    };
    (area.is_finite() && area > 0.0).then_some(area)
}

/* ───────────────────────── 体积 ───────────────────────── */

#[derive(Clone, Copy)]
pub(crate) struct GaussNode {
    pub(crate) x: f64,
    pub(crate) weight: f64,
}

/// 4 点 Gauss-Legendre（公开标准节点/权重），面积自适应求积的粗档。
pub(crate) fn gauss4() -> [GaussNode; 4] {
    const NODES: [f64; 2] = [0.339_981_043_584_856_3, 0.861_136_311_594_052_6];
    const WEIGHTS: [f64; 2] = [0.652_145_154_862_546_1, 0.347_854_845_137_453_8];
    let mut nodes = [GaussNode {
        x: 0.0,
        weight: 0.0,
    }; 4];
    for index in 0..2 {
        nodes[index * 2] = GaussNode {
            x: -NODES[index],
            weight: WEIGHTS[index],
        };
        nodes[index * 2 + 1] = GaussNode {
            x: NODES[index],
            weight: WEIGHTS[index],
        };
    }
    nodes
}

/// 8 点 Gauss-Legendre（公开标准节点/权重），面积自适应求积的细档。
pub(crate) fn gauss8() -> [GaussNode; 8] {
    const NODES: [f64; 4] = [
        0.183_434_642_495_649_8,
        0.525_532_409_916_329,
        0.796_666_477_413_626_7,
        0.960_289_856_497_536_3,
    ];
    const WEIGHTS: [f64; 4] = [
        0.362_683_783_378_362,
        0.313_706_645_877_887_3,
        0.222_381_034_453_374_5,
        0.101_228_536_290_376_3,
    ];
    let mut nodes = [GaussNode {
        x: 0.0,
        weight: 0.0,
    }; 8];
    for index in 0..4 {
        nodes[index * 2] = GaussNode {
            x: -NODES[index],
            weight: WEIGHTS[index],
        };
        nodes[index * 2 + 1] = GaussNode {
            x: NODES[index],
            weight: WEIGHTS[index],
        };
    }
    nodes
}

/// 16 点 Gauss-Legendre（公开标准节点/权重），体积自适应求积的细档。
pub(crate) fn gauss16() -> [GaussNode; 16] {
    const NODES: [f64; 8] = [
        0.095_012_509_837_637_44,
        0.281_603_550_779_258_9,
        0.458_016_777_657_227_4,
        0.617_876_244_402_643_8,
        0.755_404_408_355_003,
        0.865_631_202_387_831_8,
        0.944_575_023_073_232_6,
        0.989_400_934_991_649_9,
    ];
    const WEIGHTS: [f64; 8] = [
        0.189_450_610_455_068_5,
        0.182_603_415_044_923_6,
        0.169_156_519_395_002_5,
        0.149_595_988_816_576_7,
        0.124_628_971_255_533_9,
        0.095_158_511_682_492_8,
        0.062_253_523_938_647_9,
        0.027_152_459_411_754_1,
    ];
    let mut nodes = [GaussNode {
        x: 0.0,
        weight: 0.0,
    }; 16];
    for index in 0..8 {
        nodes[index * 2] = GaussNode {
            x: -NODES[index],
            weight: WEIGHTS[index],
        };
        nodes[index * 2 + 1] = GaussNode {
            x: NODES[index],
            weight: WEIGHTS[index],
        };
    }
    nodes
}

/// 面的参数积分域：优先 `faceAttributes.naturalDomain`；缺失时交给
/// [`crate::surface_edit::face_natural_domain`]——有限方向取曲面自然域，无界
/// 方向取外环 UV 包围盒（圆柱 v、拉伸 u 等）。
///
/// 只有两条路都推不出有限域时才报 `volume.domain`（不猜域、不伪造体积）。
fn face_parameter_domain(
    brep: &Brep,
    face: usize,
    tolerance: f64,
) -> OpsResult<([f64; 2], [f64; 2])> {
    if let Some(domain) = brep.face_natural_domain(face) {
        if domain.is_valid() {
            return Ok((domain.u, domain.v));
        }
        return Err(OpsError::new(
            "volume.domain",
            format!(
                "面 {face} 记录的自然域非法：u={:?}, v={:?}",
                domain.u, domain.v
            ),
        ));
    }
    let chord_tolerance = (tolerance * 1e-3).max(1e-6);
    crate::surface_edit::face_natural_domain(brep, face, chord_tolerance)
        .map(|domain| (domain.u, domain.v))
        .map_err(|error| {
            OpsError::new(
                "volume.domain",
                format!(
                    "面 {face} 的参数域无法确定（曲面域无界且外环包围盒不可用）：{}",
                    error.message
                ),
            )
        })
}

fn knot_edges(breaks: Vec<f64>, domain: [f64; 2]) -> Vec<f64> {
    let mut edges = Vec::with_capacity(breaks.len() + 2);
    edges.push(domain[0]);
    edges.extend(breaks);
    edges.push(domain[1]);
    edges
}

/// 体积积分的参考点：对所有面按自然域粗采样后取平均。
///
/// 参考点只用于减小大坐标下的消减误差——散度定理给出的体积与参考点无关。
/// **不再**用「法向背离参考点」定号（M4.5 之前的做法：参考点落进空腔时会把
/// 内壳翻成正贡献，单位盒 0.1 抽壳得到 1.512 而不是 0.488）。
fn volume_reference_point(brep: &Brep, tolerance: f64) -> OpsResult<Point3> {
    let mut sum = Vec3::ZERO;
    let mut count = 0usize;
    for face in 0..brep.faces.len() {
        let surface = brep
            .surfaces
            .get(brep.faces[face].surface)
            .ok_or_else(|| OpsError::new("volume.surface", "面曲面索引越界"))?;
        let Ok((u, v)) = face_parameter_domain(brep, face, tolerance) else {
            continue;
        };
        let samples = 5;
        for i in 0..samples {
            for j in 0..samples {
                let u_value = u[0] + (u[1] - u[0]) * (i as f64 + 0.5) / samples as f64;
                let v_value = v[0] + (v[1] - v[0]) * (j as f64 + 0.5) / samples as f64;
                if let Ok(point) = evaluate_surface(surface, u_value, v_value) {
                    if point.is_finite() {
                        sum += point.to_vec3();
                        count += 1;
                    }
                }
            }
        }
    }
    if count == 0 {
        return Err(OpsError::new(
            "volume.reference",
            "无法从曲面采样得到体积积分的参考点",
        ));
    }
    Ok(Point3::new(
        sum.x / count as f64,
        sum.y / count as f64,
        sum.z / count as f64,
    ))
}

/// 面的定向符号：`+1` 表示环方向与曲面参数法向（`S_u × S_v`）一致，`-1` 相反。
///
/// 符号由两步合并而成：
/// 1. **UV 环方向**：trim 的使用方向在参数平面上给出有符号面积，它相对的是
///    **曲面参数法向**（`S_u × S_v`），与 `geom_adv` 的 pcurve 采样口径一致；
/// 2. **`Face.reversed`**（ON_Brep 的 `m_bRev`）：面自身相对曲面反向时，真实
///    外法向是 `-S_u × S_v`，必须在第 1 步之后再取反。
///
/// 只做第 1 步会把 ON_Brep 中 `m_bRev=true` 的端盖（sidecar
/// `"orientation":"reversed"`）算成反号，两块端盖相互抵消（`prism` /
/// `nurbs-prism` 体积恒为参考值的 2/3，见 `docs/openurbs-validation.md`）。
/// 合并后仍**不依赖**“内部参考点”或星形假设；凹体、多壳（空腔）、带孔实体都
/// 成立——空腔壁的外法向指向空腔内部，符号自动为负，体积相减而不是相加。
fn face_orientation_sign(brep: &Brep, face: usize, tolerance: f64) -> OpsResult<f64> {
    let face_object = brep
        .faces
        .get(face)
        .ok_or_else(|| OpsError::new("volume.face", format!("面索引 {face} 越界")))?;
    let surface = brep
        .surfaces
        .get(face_object.surface)
        .ok_or_else(|| OpsError::new("volume.surface", format!("面 {face} 的曲面索引越界")))?;
    let chord_tolerance = (tolerance * 1e-3).max(1e-6);
    let mut signed = 0.0_f64;
    let mut magnitude = 0.0_f64;
    for loop_index in &face_object.loops {
        let loop_ = brep.loops.get(*loop_index).ok_or_else(|| {
            OpsError::new(
                "volume.loop",
                format!("面 {face} 引用的环 {loop_index} 越界"),
            )
        })?;
        let signed_area =
            crate::surface_edit::loop_signed_uv_area(brep, &loop_.trims, surface, chord_tolerance)?;
        signed += signed_area;
        magnitude += signed_area.abs();
    }
    if !signed.is_finite() || !magnitude.is_finite() {
        return Err(OpsError::new(
            "volume.orientation",
            format!("面 {face} 的 UV 环面积非有限（signed={signed}, magnitude={magnitude}）"),
        ));
    }
    if magnitude <= 0.0 {
        // 闭合周期面片（整圆柱/半球/圆环）在 Brep 里可能只用一条接缝边表示，
        // 它的 UV 环面积必然退化为 0。此时环方向没有信息，退回到面参数法向
        // `S_u × S_v` + `Face.reversed`（与 M5.2 的 `solid_volume_analytic`
        // 同一兜底口径）。平面面片不接受兜底：平面必须由环方向定号，否则是
        // 输入拓扑错误（既有回归依赖这个显式失败）。
        if matches!(surface, Surface::Plane(_)) {
            return Err(OpsError::new(
                "volume.orientation",
                format!("面 {face} 的 UV 环面积退化，无法由环方向确定外法向"),
            ));
        }
        return Ok(if face_object.reversed { -1.0 } else { 1.0 });
    }
    if signed.abs() <= magnitude * 1e-12 {
        return Err(OpsError::new(
            "volume.orientation",
            format!("面 {face} 的 UV 环有符号面积相互抵消（{signed}），无法确定外法向"),
        ));
    }
    // 第 2 步：合并面的反转标志（ON_Brep 的 m_bRev / sidecar 的 orientation）。
    // UV 环只给出“相对曲面参数法向”的方向，面自身反向时真实外法向再翻一次。
    Ok(if face_object.reversed {
        -signed.signum()
    } else {
        signed.signum()
    })
}

/// 平面面片对体积的精确贡献 `(1/3) · orientation · (S − ref)·n · Area`。
///
/// `orientation` 是 [`face_orientation_sign`] 给出的面定向符号；`Area` 是面域
/// 面积（内环已扣减）。
fn planar_volume_contribution(
    brep: &Brep,
    face: usize,
    plane: &PlaneSurface,
    orientation: f64,
    reference: Point3,
    tolerance: f64,
) -> OpsResult<f64> {
    let area = crate::surface_edit::face_area(brep, face, tolerance)?;
    let height = (plane.origin - reference).dot(plane.normal);
    Ok(orientation * area * height / 3.0)
}

/// 自适应体积求积的最大递归深度（4 等分，5 层已远超双精度）。
const VOLUME_MAX_DEPTH: usize = 5;

/// 一个参数矩形上的张量 Gauss 体积积分：
/// `∫∫ (S − ref)·(S_u × S_v) du dv`（未乘面定向符号与 1/3）。
fn rectangle_volume_integral(
    surface: &Surface,
    reference: Point3,
    u_range: [f64; 2],
    v_range: [f64; 2],
    nodes: &[GaussNode],
) -> OpsResult<f64> {
    if u_range[1] <= u_range[0] || v_range[1] <= v_range[0] {
        return Ok(0.0);
    }
    let u_middle = 0.5 * (u_range[0] + u_range[1]);
    let u_half = 0.5 * (u_range[1] - u_range[0]);
    let v_middle = 0.5 * (v_range[0] + v_range[1]);
    let v_half = 0.5 * (v_range[1] - v_range[0]);
    let mut total = 0.0;
    for node_u in nodes {
        let u = u_middle + u_half * node_u.x;
        for node_v in nodes {
            let v = v_middle + v_half * node_v.x;
            let partials = surface_derivatives(surface, u, v)?;
            let normal = partials.du.cross(partials.dv);
            // 极点/退化参数处 `S_u × S_v = 0`，贡献本来就是 0（球极点、圆锥顶点）。
            if normal.length() <= 1e-300 {
                continue;
            }
            total += (partials.point - reference).dot(normal) * node_u.weight * node_v.weight;
        }
    }
    Ok(0.25 * (u_range[1] - u_range[0]) * (v_range[1] - v_range[0]) * total)
}

/// 单个参数矩形的自适应体积积分：8×8 粗档、16×16 细档，差超限则 4 等分递归。
///
/// 低阶解析被积函数（球/锥/环/圆柱）在 4×4 与 8×8 上已一致到机器精度，
/// 直接返回 8×8；只有 NURBS/高曲率面片才会走到 16×16 与更深细分。
fn adaptive_rectangle_volume(
    surface: &Surface,
    reference: Point3,
    u_range: [f64; 2],
    v_range: [f64; 2],
    tolerance: f64,
    depth: usize,
) -> OpsResult<f64> {
    let coarse = rectangle_volume_integral(surface, reference, u_range, v_range, &gauss8())?;
    if !coarse.is_finite() {
        return Err(OpsError::new(
            "volume.non-finite",
            format!("非平面面片的 8×8 体积积分非有限（{coarse}）"),
        ));
    }
    let cheap4 = rectangle_volume_integral(surface, reference, u_range, v_range, &gauss4())?;
    if cheap4.is_finite() && (coarse - cheap4).abs() <= 1e-13 * (1.0 + coarse.abs()) {
        return Ok(coarse);
    }
    let fine = rectangle_volume_integral(surface, reference, u_range, v_range, &gauss16())?;
    if !fine.is_finite() {
        return Err(OpsError::new(
            "volume.non-finite",
            format!("非平面面片的 16×16 体积积分非有限（{fine}）"),
        ));
    }
    let error_tolerance = (tolerance * (1.0 + fine.abs())).max(1e-14 * (1.0 + fine.abs()));
    if (fine - coarse).abs() <= error_tolerance || depth >= VOLUME_MAX_DEPTH {
        return Ok(fine);
    }
    let u_middle = 0.5 * (u_range[0] + u_range[1]);
    let v_middle = 0.5 * (v_range[0] + v_range[1]);
    let children = [
        ([u_range[0], u_middle], [v_range[0], v_middle]),
        ([u_middle, u_range[1]], [v_range[0], v_middle]),
        ([u_range[0], u_middle], [v_middle, v_range[1]]),
        ([u_middle, u_range[1]], [v_middle, v_range[1]]),
    ];
    let mut total = 0.0;
    for (child_u, child_v) in children {
        total += adaptive_rectangle_volume(
            surface,
            reference,
            child_u,
            child_v,
            tolerance * 0.25,
            depth + 1,
        )?;
    }
    Ok(total)
}

/// 单个参数三角形的 7 点 Dunavant 有符号体积估计：
/// `Area · Σ wᵢ (S − ref)·(S_u × S_v)`（**未除 3**）。
///
/// 结构与 [`crate::surface_edit`] 的 `triangle_area_estimate` 完全一致，只把
/// 被积函数从 `|S_u × S_v|` 换成有符号的 `(S − ref)·(S_u × S_v)`；三角形面积
/// 由参数坐标的行列式给出，7 点规则（权重和为 1）负责被积函数平均值。
fn triangle_volume_estimate(
    surface: &Surface,
    reference: Point3,
    triangle: &[Uv; 3],
    nodes: &[(f64, f64, f64)],
) -> OpsResult<f64> {
    let area = signed_area(triangle).abs();
    if area <= 0.0 {
        return Ok(0.0);
    }
    let mut average = 0.0;
    for (weight, r, s) in nodes {
        let u = triangle[0][0]
            + (triangle[1][0] - triangle[0][0]) * r
            + (triangle[2][0] - triangle[0][0]) * s;
        let v = triangle[0][1]
            + (triangle[1][1] - triangle[0][1]) * r
            + (triangle[2][1] - triangle[0][1]) * s;
        let partials = surface_derivatives(surface, u, v)?;
        let normal = partials.du.cross(partials.dv);
        average += weight * (partials.point - reference).dot(normal);
    }
    Ok(area * average)
}

/// 递归自适应三角形体积（7 点 vs 4×7 点比较），照
/// `adaptive_triangle_area` 的结构。
fn adaptive_triangle_volume(
    surface: &Surface,
    reference: Point3,
    triangle: &[Uv; 3],
    tolerance: f64,
    nodes: &[(f64, f64, f64)],
    depth: usize,
    coarse: Option<f64>,
) -> OpsResult<f64> {
    let coarse = match coarse {
        Some(value) => value,
        None => triangle_volume_estimate(surface, reference, triangle, nodes)?,
    };
    if depth >= crate::surface_edit::UV_AREA_MAX_DEPTH {
        return Ok(coarse);
    }
    let [p0, p1, p2] = *triangle;
    let middle = |a: Uv, b: Uv| -> Uv { [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])] };
    let m01 = middle(p0, p1);
    let m12 = middle(p1, p2);
    let m20 = middle(p2, p0);
    let children = [
        [p0, m01, m20],
        [m01, p1, m12],
        [m20, m12, p2],
        [m01, m12, m20],
    ];
    let mut estimates = [0.0_f64; 4];
    let mut fine = 0.0;
    for (index, child) in children.iter().enumerate() {
        estimates[index] = triangle_volume_estimate(surface, reference, child, nodes)?;
        fine += estimates[index];
    }
    if !fine.is_finite() || (fine - coarse).abs() <= tolerance * (1.0 + fine.abs()) {
        return Ok(fine);
    }
    let child_tolerance = tolerance * 0.25;
    let mut total = 0.0;
    for (index, child) in children.iter().enumerate() {
        total += adaptive_triangle_volume(
            surface,
            reference,
            child,
            child_tolerance,
            nodes,
            depth + 1,
            Some(estimates[index]),
        )?;
    }
    Ok(total)
}

/// 多边形面积质心（Shoelace 加权）。
fn polygon_area_centroid(polygon: &[Uv]) -> Option<Uv> {
    if polygon.len() < 3 {
        return None;
    }
    let mut area = 0.0;
    let mut cx = 0.0;
    let mut cy = 0.0;
    for index in 0..polygon.len() {
        let current = polygon[index];
        let next = polygon[(index + 1) % polygon.len()];
        let cross = current[0] * next[1] - next[0] * current[1];
        area += cross;
        cx += (current[0] + next[0]) * cross;
        cy += (current[1] + next[1]) * cross;
    }
    if area.abs() <= 1e-30 {
        return None;
    }
    Some([cx / (3.0 * area), cy / (3.0 * area)])
}

/// 面积质心扇形三角化（比耳切对“长条/近共线环”稳健）。
///
/// 这批 3dm 的大面（u 跨度 ~59）环上有几十个近共线采样点，
/// [`crate::surface_edit::triangulate_uv`] 的耳切在含点判定上会提前放弃
/// （`clipped = false` 直接 break），三角化面积只剩环面积的 3e-4，体积积分
/// 严重偏小。这里先做 O(n) 质心扇形并校验覆盖（质心在环内、三角形与环同向、
/// 面积和 == 环面积），不满足再退回耳切。
fn triangulate_uv_region(polygon: &[Uv]) -> Vec<[Uv; 3]> {
    let signed = signed_area(polygon);
    if signed.abs() > 1e-16 {
        if let Some(center) = polygon_area_centroid(polygon) {
            if crate::uv::point_in_polygon(center, polygon) {
                let mut triangles: Vec<[Uv; 3]> = Vec::with_capacity(polygon.len());
                let mut sum = 0.0;
                let mut valid = true;
                for index in 0..polygon.len() {
                    let next = (index + 1) % polygon.len();
                    let triangle = [center, polygon[index], polygon[next]];
                    let area = signed_area(&triangle);
                    if area.abs() <= 1e-18 {
                        continue;
                    }
                    if area * signed <= 0.0 {
                        valid = false;
                        break;
                    }
                    sum += area;
                    triangles.push(triangle);
                }
                if valid && (sum - signed).abs() <= signed.abs() * 1e-9 + 1e-18 {
                    return triangles;
                }
            }
        }
    }
    crate::surface_edit::triangulate_uv(polygon)
}

/// UV 环区域上的有符号体积积分 `∬ (S − ref)·(S_u × S_v) du dv`（未除 3）。
///
/// 与面积积分同一套分区策略：先在曲面 C0 断点（NURBS 结点 / 拉伸-旋转轮廓
/// 折角）把环拆片；轴对齐矩形单元走已有的 [`adaptive_rectangle_volume`]，
/// 其余单元耳切成参数三角形后走 [`adaptive_triangle_volume`]。
fn integrate_volume_uv_polygon(
    surface: &Surface,
    polygon: &[Uv],
    reference: Point3,
    tolerance: f64,
    nodes: &[(f64, f64, f64)],
) -> OpsResult<f64> {
    let Some((minimum, maximum)) = crate::uv::bounding_box(polygon) else {
        return Ok(0.0);
    };
    let tolerance = tolerance.max(1e-15);
    let u_breaks = surface_breaks_u(surface, [minimum[0], maximum[0]]);
    let v_breaks = surface_breaks_v(surface, [minimum[1], maximum[1]]);
    let cells =
        crate::surface_edit::split_uv_polygon(polygon, &u_breaks, &v_breaks, tolerance.max(1e-12));
    let mut total = 0.0;
    for cell in cells {
        if let Some((u_range, v_range)) = crate::surface_edit::axis_aligned_rectangle_cell(&cell) {
            total += adaptive_rectangle_volume(surface, reference, u_range, v_range, tolerance, 0)?;
            continue;
        }
        for triangle in triangulate_uv_region(&cell) {
            total +=
                adaptive_triangle_volume(surface, reference, &triangle, tolerance, nodes, 0, None)?;
        }
    }
    Ok(total)
}

/// 非平面面片的体积贡献：**按 trim UV 环多边形积分**（散度定理）。
///
/// `∫∫_face (S − ref)·(S_u × S_v) / 3 du dv`，积分区域是 trim 定义的 UV 多边形，
/// 不再对自然域矩形求积——自然域矩形会把 trim 外的部分也算进来（G-0：corpus20
/// idx10/11/12/17 的 ops 体积因此偏大 10%–112%）。
///
/// 符号：环的相对符号按 `LoopKind` 取（外环 +、内环 −，孔自然相减），整面再乘
/// [`face_orientation_sign`] 给出的定向符号（环方向 + `Face.reversed`）。
///
/// **为什么不用 UV 卷绕方向定号**（任务书原方案）：面环的 UV 卷绕并非总是
/// “外环逆时针”。凹圆角（`fillet::concave_fillet_on_l_prism`）的圆柱面外环在
/// UV 里是顺时针，卷绕符号与 `face_orientation_sign` 里的环方向符号会重复相乘
/// （净效果只剩 `Face.reversed`），圆柱面贡献整体反号，L 形棱柱体积 3.00858 →
/// 3.00224。环方向已经由 `face_orientation_sign` 使用，这里只能取**相对**符号。
///
/// **退化接缝环兜底**：解析球/圆柱的接缝环表示（一个面只用一条赤道接缝线，
/// 见 `analytic_quality::sphere_seam_brep` / `sphere_seam_3d_brep`）在 UV 里是
/// 一条线，面积为 0，没有区域可积。这类面退回旧的自然域矩形积分——接缝环
/// 表示的自然域**就是**整个面域，那里的矩形积分是精确的。
fn curved_volume_contribution(
    brep: &Brep,
    face: usize,
    surface: &Surface,
    orientation: f64,
    reference: Point3,
    tolerance: f64,
) -> OpsResult<f64> {
    let chord_tolerance = (tolerance * 1e-3).max(1e-6);
    let loops = match crate::surface_edit::face_uv_loops(brep, face, chord_tolerance) {
        Ok(loops) => loops,
        // 退化/不可采样环（接缝环表示）没有多边形区域：退回自然域矩形积分。
        Err(_) => {
            return legacy_curved_volume_integral(
                brep,
                face,
                surface,
                orientation,
                reference,
                tolerance,
            )
        }
    };
    let mut loop_areas = Vec::with_capacity(loops.len());
    let mut total_abs_area = 0.0_f64;
    for loop_ in &loops {
        let signed = signed_area(&loop_.points);
        if !signed.is_finite() {
            return Err(OpsError::new(
                "volume.orientation",
                format!("面 {face} 的 UV 环面积非有限（{signed}）"),
            ));
        }
        total_abs_area += signed.abs();
        loop_areas.push(signed);
    }
    if let Ok((u_domain, v_domain)) = face_parameter_domain(brep, face, tolerance) {
        let span = (u_domain[1] - u_domain[0]).abs() * (v_domain[1] - v_domain[0]).abs();
        if total_abs_area <= span * 1e-12 + 1e-30 {
            return legacy_curved_volume_integral(
                brep,
                face,
                surface,
                orientation,
                reference,
                tolerance,
            );
        }
    }
    let nodes = crate::surface_edit::triangle_gauss_nodes();
    let mut total = 0.0;
    for (loop_, signed) in loops.iter().zip(&loop_areas) {
        if *signed == 0.0 {
            continue;
        }
        let sign = match loop_.kind {
            LoopKind::Outer => 1.0,
            LoopKind::Inner => -1.0,
        };
        let integral =
            integrate_volume_uv_polygon(surface, &loop_.points, reference, tolerance, &nodes)?;
        total += sign * integral;
    }
    Ok(orientation * total / 3.0)
}

/// 旧的自然域矩形张量 Gauss 积分（接缝环表示 / 无法得到 UV 多边形时的兜底）。
///
/// 区域取 [`face_parameter_domain`]（优先记录的自然域），按曲面结点拆片，每片
/// 8×8→16×16 自适应 Gauss。对“自然域 == 面域”的解析闭合面片（整球/半球/整圆柱
/// 侧面）是精确的；对真正被 trim 裁剪的面会算多，因此只在拿不到 UV 多边形时用。
fn legacy_curved_volume_integral(
    brep: &Brep,
    face: usize,
    surface: &Surface,
    orientation: f64,
    reference: Point3,
    tolerance: f64,
) -> OpsResult<f64> {
    let (u_domain, v_domain) = face_parameter_domain(brep, face, tolerance)?;
    let u_edges = knot_edges(surface_breaks_u(surface, u_domain), u_domain);
    let v_edges = knot_edges(surface_breaks_v(surface, v_domain), v_domain);
    let mut total = 0.0;
    for u_pair in u_edges.windows(2) {
        let (u0, u1) = (u_pair[0], u_pair[1]);
        if u1 <= u0 {
            continue;
        }
        for v_pair in v_edges.windows(2) {
            let (v0, v1) = (v_pair[0], v_pair[1]);
            if v1 <= v0 {
                continue;
            }
            total +=
                adaptive_rectangle_volume(surface, reference, [u0, u1], [v0, v1], tolerance, 0)?;
        }
    }
    Ok(orientation * total / 3.0)
}

/// 面按 shell 分组。
///
/// 优先使用 `brep.shells`（构造/布尔/抽壳都会填，且每个面恰好属于一个 shell）；
/// 壳表缺失或不完整时按共享 edge 做面连通分量。体积对每张面独立积分、按壳
/// 累加：外层壳贡献为正、空腔壳（外法向指向空腔）贡献为负，最后 `abs` 只兜底
/// “整体法向朝内”的输入。
fn shell_face_groups(brep: &Brep) -> Vec<Vec<usize>> {
    if !brep.shells.is_empty() {
        let mut owner = vec![usize::MAX; brep.faces.len()];
        let mut groups: Vec<Vec<usize>> = Vec::with_capacity(brep.shells.len());
        let mut valid = true;
        'shells: for (shell_index, shell) in brep.shells.iter().enumerate() {
            let mut group = Vec::with_capacity(shell.faces.len());
            for &face in &shell.faces {
                if face >= brep.faces.len() || owner[face] != usize::MAX {
                    valid = false;
                    break 'shells;
                }
                owner[face] = shell_index;
                group.push(face);
            }
            if group.is_empty() {
                valid = false;
                break;
            }
            groups.push(group);
        }
        if valid && owner.iter().all(|value| *value != usize::MAX) {
            return groups;
        }
    }

    // 回退：按共享 edge 求面连通分量。
    let mut parent: Vec<usize> = (0..brep.faces.len()).collect();
    let mut edge_first_face: std::collections::HashMap<usize, usize> =
        std::collections::HashMap::new();
    for (face_index, face) in brep.faces.iter().enumerate() {
        for loop_index in &face.loops {
            let Some(loop_) = brep.loops.get(*loop_index) else {
                continue;
            };
            for trim_index in &loop_.trims {
                let Some(trim) = brep.trims.get(*trim_index) else {
                    continue;
                };
                let Some(edge) = trim.edge else {
                    continue;
                };
                match edge_first_face.get(&edge) {
                    Some(other) => union_faces(&mut parent, *other, face_index),
                    None => {
                        edge_first_face.insert(edge, face_index);
                    }
                }
            }
        }
    }
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut group_of_root: std::collections::HashMap<usize, usize> =
        std::collections::HashMap::new();
    for face in 0..brep.faces.len() {
        let root = find_face(&mut parent, face);
        let group_index = *group_of_root.entry(root).or_insert_with(|| {
            groups.push(Vec::new());
            groups.len() - 1
        });
        groups[group_index].push(face);
    }
    groups
}

fn find_face(parent: &mut [usize], mut index: usize) -> usize {
    while parent[index] != index {
        parent[index] = parent[parent[index]];
        index = parent[index];
    }
    index
}

fn union_faces(parent: &mut [usize], first: usize, second: usize) {
    let root_first = find_face(parent, first);
    let root_second = find_face(parent, second);
    if root_first != root_second {
        parent[root_second] = root_first;
    }
}

/// 闭合实体体积（散度定理）。
///
/// 说明：
/// - 平面面片用 `face_area` 的精确 Green 积分；所有非平面面片
///   （cylinder/cone/sphere/torus/nurbs/revolution/extrusion）在参数域的分片
///   矩形上做 8×8→16×16 自适应 Gauss 积分
///   `(S − ref)·(S_u × S_v) / 3`，断点取曲面结点/曲线结点/折线分段；
/// - 每张面先由**环方向**确定外法向（[`face_orientation_sign`]），再统一积分。
///   这是“每张面的外法向指向实体外部”的定向规则：不依赖内部参考点，空腔壁的
///   贡献为负，因此多壳/空腔/抽壳/带孔实体都正确；
/// - 最终取绝对值只是为了兼容“整体法向朝内”的输入；外层壳与空腔壳的相对符号
///   由各自的环方向决定，不会被整体取绝对值破坏。
///
/// 精度/错误码细节见 `docs/k2-volume-correctness.md`。
pub fn solid_volume(brep: &Brep, tolerance: f64) -> OpsResult<f64> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(OpsError::new(
            "volume.tolerance",
            format!("体积积分容差必须是有限正数，实际 {tolerance}"),
        ));
    }
    if !brep.flags.closed || brep.shells.iter().any(|shell| !shell.closed) {
        return Err(OpsError::new(
            "volume.open",
            "体积只对闭合实体有意义（flags.closed=false 或存在开放 shell）",
        ));
    }
    if brep.faces.is_empty() {
        return Err(OpsError::new(
            "volume.empty",
            "闭合实体没有面，无法计算体积",
        ));
    }
    let naked = naked_edges(brep);
    if !naked.is_empty() {
        return Err(OpsError::new(
            "volume.naked-edge",
            "实体存在裸边（edge 使用次数 != 2），无法计算体积",
        ));
    }
    // G-2 的另一半：体积入口同样不许对拓扑非法的 Brep 给出数值。
    // 与 `solid_area` 用同一组判据（错误码换成 `volume.topology`）。
    crate::surface_edit::validate_volume_topology(brep)?;
    // 批量入口：NURBS 控制网/权重完整校验一次；循环内逐点求值只做局部检查。
    validate_quality_surfaces(brep)?;
    let reference = volume_reference_point(brep, tolerance)?;
    let groups = shell_face_groups(brep);
    let mut total = 0.0;
    for faces in &groups {
        let mut shell_total = 0.0;
        for face in faces {
            let surface = brep
                .surfaces
                .get(brep.faces[*face].surface)
                .ok_or_else(|| OpsError::new("volume.surface", "面曲面索引越界"))?
                .clone();
            let orientation = face_orientation_sign(brep, *face, tolerance)?;
            match &surface {
                Surface::Plane(plane) => {
                    shell_total += planar_volume_contribution(
                        brep,
                        *face,
                        plane,
                        orientation,
                        reference,
                        tolerance,
                    )?;
                }
                // 所有参数曲面统一走分片自适应 Gauss：plane 走上面的精确
                // Green 面积路径，其余解析曲面/NURBS/旋转/拉伸都用
                // `S_u × S_v` 的散度定理积分。当前 `Surface` 的所有变体都已
                // 支持，不再对 sphere/cone/torus 报 `volume.unsupported`。
                Surface::Cylinder(_)
                | Surface::Cone(_)
                | Surface::Sphere(_)
                | Surface::Torus(_)
                | Surface::Nurbs(_)
                | Surface::Revolution(_)
                | Surface::Extrusion(_) => {
                    shell_total += curved_volume_contribution(
                        brep,
                        *face,
                        &surface,
                        orientation,
                        reference,
                        tolerance,
                    )?;
                }
            }
        }
        if !shell_total.is_finite() {
            return Err(OpsError::new(
                "volume.non-finite",
                format!("某个 shell 的体积贡献非有限（{shell_total}）"),
            ));
        }
        total += shell_total;
    }
    if !total.is_finite() {
        return Err(OpsError::new(
            "volume.non-finite",
            format!("体积积分结果非有限（{total}）"),
        ));
    }
    Ok(total.abs())
}

/* ───────────────────────── 包围盒与质心 ───────────────────────── */

/// 轴对齐包围盒（`min` / `max` 均含端点）。
///
/// 空几何（无顶点/曲线特征点/可求值的面）用「`min` 全 +∞、`max` 全 −∞」表示，
/// 由 [`Bounds::is_empty`] 判定；`brep_bounds` 绝不 panic。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bounds {
    pub min: Point3,
    pub max: Point3,
}

impl Bounds {
    /// 空包围盒：`min = +∞`、`max = −∞`。
    pub const fn empty() -> Self {
        Self {
            min: Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
            max: Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
        }
    }

    /// 是否为空（没有任何有限采样点）。
    pub fn is_empty(&self) -> bool {
        self.min.x > self.max.x || self.min.y > self.max.y || self.min.z > self.max.z
    }

    /// 尺寸（空包围盒返回全 0）。
    pub fn size(&self) -> Vec3 {
        if self.is_empty() {
            Vec3::ZERO
        } else {
            self.max - self.min
        }
    }

    /// 中心（空包围盒返回原点）。
    pub fn center(&self) -> Point3 {
        if self.is_empty() {
            Point3::ORIGIN
        } else {
            Point3::new(
                (self.min.x + self.max.x) * 0.5,
                (self.min.y + self.max.y) * 0.5,
                (self.min.z + self.max.z) * 0.5,
            )
        }
    }

    fn include(&mut self, point: Point3) {
        if !point.is_finite() {
            return;
        }
        self.min = Point3::new(
            self.min.x.min(point.x),
            self.min.y.min(point.y),
            self.min.z.min(point.z),
        );
        self.max = Point3::new(
            self.max.x.max(point.x),
            self.max.y.max(point.y),
            self.max.z.max(point.z),
        );
    }
}

/// 每个面在每个参数方向上的采样段数：`(N + 1) × (N + 1)` 网格（含域端点）。
const BOUNDS_SURFACE_SEGMENTS: usize = 16;

/// 实体包围盒。
///
/// 采样来源（从精确到近似排序）：
/// 1. **顶点**（`vertices[].point`）——3dm/构造器的拓扑顶点，包含盒角点；
/// 2. **曲线特征点**：
///    - line/polyline：端点/折线点，精确；
///    - arc/ellipse：端点 + 三个世界轴方向的**解析极值角**
///      `θ = atan2(y_i, x_i)`（arc）/ `θ = atan2(b·y_i, a·x_i)`（ellipse），
///      只取落在参数区间内的候选——圆弧/椭圆弧的 AABB 因而精确；
///    - NURBS 曲线：全部控制点（有理 NURBS 的凸包性质给出**保守上界**）；
///    - polycurve：逐段递归；
/// 3. **面参数网格**：对每张面取其有限参数域（记录自然域）或由外环包围盒推导的
///    参数域，按 `(16 + 1) × (16 + 1)`（含端点）求值。对 cylinder/cone/torus/
///    sphere 这类整周解析面，网格的 u 方向步长恰为 `π/8`，包含 `π/2` 的极值点，
///    因此整周方向的极值精确；对一般裁剪面（布尔输出）网格是**采样式近似**
///    （保守上界取决于自然域是否覆盖面域，通常为面域的超集）。
///
/// 容差说明：结果不额外加 `brep.tolerance`；NURBS 控制点凸包是严格上界，
/// 圆弧/椭圆极值是解析精确值，真正近似的只有「一般裁剪面 + 一般解析曲面在
/// 非整周参数域内部」的网格采样（误差随网格步长平方收敛，量级
/// `O((span/N)² · max|S_uu|)`）。需要严格外包围盒时请对结果按
/// `brep.tolerance` 或建模容差外扩。
pub fn brep_bounds(brep: &Brep) -> Bounds {
    let mut bounds = Bounds::empty();
    for vertex in &brep.vertices {
        bounds.include(vertex.point);
    }
    // 只统计**3D 边曲线**：curves 表里同时存着 trim 的 2D pcurve（坐标是
    // (u, v, 0)），把它们当 3D 点会把包围盒撑到参数域大小。
    let curve_count = brep.curves.len();
    let mut is_3d_curve = vec![false; curve_count];
    for edge in &brep.edges {
        if edge.curve < curve_count {
            is_3d_curve[edge.curve] = true;
        }
    }
    for trim in &brep.trims {
        if let Some(index) = trim.curve_3d {
            if index < is_3d_curve.len() {
                is_3d_curve[index] = true;
            }
        }
    }
    for (index, curve) in brep.curves.iter().enumerate() {
        if is_3d_curve.get(index).copied().unwrap_or(false) {
            include_curve_bounds(curve, &mut bounds);
        }
    }
    let tolerance = brep.tolerance.max(1e-9);
    for (face_index, face) in brep.faces.iter().enumerate() {
        let Some(surface) = brep.surfaces.get(face.surface) else {
            continue;
        };
        if let Surface::Nurbs(nurbs) = surface {
            for row in &nurbs.control_points {
                for point in row {
                    bounds.include(*point);
                }
            }
        }
        let Ok((u_domain, v_domain)) = face_parameter_domain(brep, face_index, tolerance) else {
            continue;
        };
        if !u_domain[0].is_finite()
            || !u_domain[1].is_finite()
            || !v_domain[0].is_finite()
            || !v_domain[1].is_finite()
        {
            continue;
        }
        for u_index in 0..=BOUNDS_SURFACE_SEGMENTS {
            let u = u_domain[0]
                + (u_domain[1] - u_domain[0]) * u_index as f64 / BOUNDS_SURFACE_SEGMENTS as f64;
            for v_index in 0..=BOUNDS_SURFACE_SEGMENTS {
                let v = v_domain[0]
                    + (v_domain[1] - v_domain[0]) * v_index as f64 / BOUNDS_SURFACE_SEGMENTS as f64;
                if let Ok(point) = evaluate_surface(surface, u, v) {
                    bounds.include(point);
                }
            }
        }
    }
    bounds
}

fn include_curve_bounds(curve: &Curve, bounds: &mut Bounds) {
    match curve {
        Curve::Line(line) => {
            bounds.include(line.start);
            bounds.include(line.end);
        }
        Curve::Polyline(polyline) => {
            for point in &polyline.points {
                bounds.include(*point);
            }
        }
        Curve::Arc(arc) => {
            bounds.include(arc.point_at(arc.start_angle));
            bounds.include(arc.point_at(arc.end_angle));
            let y_axis = arc.normal.cross(arc.x_axis);
            include_angular_extrema(
                (arc.start_angle, arc.end_angle),
                [arc.x_axis, y_axis],
                bounds,
                |angle| arc.point_at(angle),
                false,
            );
            let _ = arc.point_at(arc.start_angle);
        }
        Curve::Ellipse(ellipse) => {
            bounds.include(ellipse.point_at(ellipse.start_angle));
            bounds.include(ellipse.point_at(ellipse.end_angle));
            let y_axis = ellipse.normal.cross(ellipse.x_axis);
            include_angular_extrema(
                (ellipse.start_angle, ellipse.end_angle),
                [
                    ellipse.x_axis * ellipse.major_radius,
                    y_axis * ellipse.minor_radius,
                ],
                bounds,
                |angle| ellipse.point_at(angle),
                true,
            );
        }
        Curve::PolyCurve(polycurve) => {
            for segment in &polycurve.segments {
                include_curve_bounds(segment, bounds);
            }
        }
        Curve::Nurbs(nurbs) => {
            for point in &nurbs.control_points {
                bounds.include(*point);
            }
        }
    }
}

/// 把圆/椭圆弧在三个世界轴方向上的解析极值角加入包围盒。
///
/// `axes` 是 `[a·x_axis, b·y_axis]`（弧 a=b=r；椭圆 a、b 为长/短半轴），
/// 参数点 `P(θ) = center + cosθ·axes[0] + sinθ·axes[1]`。第 i 个分量的驻点满足
/// `tanθ = (axes[1]_i) / (axes[0]_i)`，因此 `θ = atan2(axes[1]_i, axes[0]_i)`
/// 与 `θ + π` 是精确极值候选；只保留落在 `[start, end]` 区间内的。
fn include_angular_extrema(
    (start, end): (f64, f64),
    axes: [Vec3; 2],
    bounds: &mut Bounds,
    evaluate: impl Fn(f64) -> Point3,
    _is_ellipse: bool,
) {
    let (low, high) = if start <= end {
        (start, end)
    } else {
        (end, start)
    };
    for component in 0..3 {
        let cosine = component_of(axes[0], component);
        let sine = component_of(axes[1], component);
        if cosine == 0.0 && sine == 0.0 {
            continue;
        }
        let theta = sine.atan2(cosine);
        for candidate in [theta, theta + std::f64::consts::PI] {
            if candidate >= low - 1e-12 && candidate <= high + 1e-12 {
                bounds.include(evaluate(candidate));
            }
        }
    }
}

fn component_of(vector: Vec3, component: usize) -> f64 {
    match component {
        0 => vector.x,
        1 => vector.y,
        _ => vector.z,
    }
}

/// 散度定理质心积分的累加量。
///
/// - `volume` = `∬ q·(S_u × S_v) du dv`（未除 3，`q = S − reference`）；
/// - `moments[i]` = `∬ q_i² · (S_u × S_v)_i du dv`（未除 2）。
///
/// 最终 `V = Σ volume / 3`，`centroid_i = reference_i + 1.5 · Σ moments_i / Σ volume`
/// （见 [`solid_centroid`] 的推导）。
#[derive(Clone, Copy, Debug, Default)]
struct CentroidIntegral {
    volume: f64,
    moments: [f64; 3],
}

impl CentroidIntegral {
    fn add(&mut self, other: Self) {
        self.volume += other.volume;
        for (slot, value) in self.moments.iter_mut().zip(other.moments) {
            *slot += value;
        }
    }

    fn scaled(self, factor: f64) -> Self {
        Self {
            volume: self.volume * factor,
            moments: [
                self.moments[0] * factor,
                self.moments[1] * factor,
                self.moments[2] * factor,
            ],
        }
    }
}

/// 闭合实体质心。
///
/// 方法：散度定理 + **参数三角形分解**（任务书允许并要求的文档化近似）：
///
/// ```text
/// V          = (1/3) ∮ x·n dA
/// centroid_i = (1/(2V)) ∮ x_i² n_i dA
/// ```
///
/// 每张面先把 trim UV 环采样成多边形（`face_uv_loops`，弦高容差 = `tolerance`），
/// 外环按 `+`、内环按 `−`，再用耳切/扇形分解成参数三角形；每个参数三角形上
/// 用 7 点 Dunavant 规则求 `q·(S_u × S_v)` 与 `q_i²(S_u × S_v)_i`
/// （`q = S − reference`，`reference` 取面的自然域粗采样点以减少大坐标消减），
/// 与 4 等分结果比较自适应细分，直到相对差 ≤ `tolerance` 或到最大深度。
///
/// 精度/误差界：
/// - **平面面片精确**：平面参数三角形上的被积函数是 `(u, v)` 的二次多项式，
///   7 点规则对次数 ≤ 5 精确，因此 box 等平面实体的质心是机器精度
///   （实测 `[0, 0, 0]`，误差 ≤ 1e-16）；
/// - **曲面面片**分两层误差：
///   1. 三角求积自适应容差 `tolerance`（相对）；
///   2. UV 环弦高采样：多边形逼近光滑边界的面积亏欠是 `O(chord × 模型尺度)`，
///      取 `chord = tolerance` 时质心误差量级为 `O(tolerance)`（对整圆相对误差
///      约 `chord/r`）。
/// - 退化/开壳/裸边/零体积显式报错（`centroid.*`），绝不返回伪造质心。
///
/// 与 `solid_volume` 一样按 shell 分组累加（空腔壳贡献为负）；由于质心是两个
/// 积分之比，整体法向翻转（分子分母同时变号）不改变结果。
pub fn solid_centroid(brep: &Brep, tolerance: f64) -> OpsResult<Vec3> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(OpsError::new(
            "centroid.tolerance",
            format!("质心积分容差必须是有限正数，实际 {tolerance}"),
        ));
    }
    if !brep.flags.closed || brep.shells.iter().any(|shell| !shell.closed) {
        return Err(OpsError::new(
            "centroid.open",
            "质心只对闭合实体有意义（flags.closed=false 或存在开放 shell）",
        ));
    }
    if brep.faces.is_empty() {
        return Err(OpsError::new(
            "centroid.empty",
            "闭合实体没有面，无法计算质心",
        ));
    }
    let naked = naked_edges(brep);
    if !naked.is_empty() {
        return Err(OpsError::new(
            "centroid.naked-edge",
            "实体存在裸边（edge 使用次数 != 2），无法计算质心",
        ));
    }
    crate::surface_edit::validate_volume_topology(brep)?;
    validate_quality_surfaces(brep)?;
    let reference = volume_reference_point(brep, tolerance)?;
    let bounds = brep_bounds(brep);
    let scale = if bounds.is_empty() {
        1.0
    } else {
        bounds.size().length().max(1.0)
    };
    let tolerance = tolerance.max(1e-15);
    let chord_tolerance = tolerance;
    let nodes = crate::surface_edit::triangle_gauss_nodes();
    let groups = shell_face_groups(brep);
    let mut total = CentroidIntegral::default();
    for faces in &groups {
        for face in faces {
            let surface = brep
                .surfaces
                .get(brep.faces[*face].surface)
                .ok_or_else(|| OpsError::new("centroid.surface", "面曲面索引越界"))?
                .clone();
            let orientation = face_orientation_sign(brep, *face, tolerance)?;
            let contribution = face_centroid_integral(
                brep,
                *face,
                &surface,
                orientation,
                reference,
                chord_tolerance,
                tolerance,
                &nodes,
            )?;
            total.add(contribution);
        }
    }
    if !total.volume.is_finite() || !total.moments.iter().all(|value| value.is_finite()) {
        return Err(OpsError::new(
            "centroid.non-finite",
            "质心积分结果非有限（NaN/Inf）",
        ));
    }
    let volume = total.volume / 3.0;
    if volume.abs() <= 1e-12 * scale.powi(3) {
        return Err(OpsError::new(
            "centroid.degenerate",
            format!("实体体积退化（{volume}），质心没有定义"),
        ));
    }
    let centroid = Vec3::new(
        reference.x + 1.5 * total.moments[0] / total.volume,
        reference.y + 1.5 * total.moments[1] / total.volume,
        reference.z + 1.5 * total.moments[2] / total.volume,
    );
    if !centroid.is_finite() {
        return Err(OpsError::new(
            "centroid.non-finite",
            "质心结果非有限（NaN/Inf）",
        ));
    }
    Ok(centroid)
}

#[allow(clippy::too_many_arguments)]
fn face_centroid_integral(
    brep: &Brep,
    face: usize,
    surface: &Surface,
    orientation: f64,
    reference: Point3,
    chord_tolerance: f64,
    tolerance: f64,
    nodes: &[(f64, f64, f64)],
) -> OpsResult<CentroidIntegral> {
    let loops = match crate::surface_edit::face_uv_loops(brep, face, chord_tolerance) {
        Ok(loops) => loops,
        Err(_) => {
            return legacy_curved_centroid_integral(
                brep,
                face,
                surface,
                orientation,
                reference,
                tolerance,
            )
        }
    };
    let mut total_abs_area = 0.0_f64;
    for loop_ in &loops {
        let signed = signed_area(&loop_.points);
        if !signed.is_finite() {
            return Err(OpsError::new(
                "centroid.orientation",
                format!("面 {face} 的 UV 环面积非有限（{signed}）"),
            ));
        }
        total_abs_area += signed.abs();
    }
    if let Ok((u_domain, v_domain)) = face_parameter_domain(brep, face, tolerance) {
        let span = (u_domain[1] - u_domain[0]).abs() * (v_domain[1] - v_domain[0]).abs();
        if total_abs_area <= span * 1e-12 + 1e-30 {
            return legacy_curved_centroid_integral(
                brep,
                face,
                surface,
                orientation,
                reference,
                tolerance,
            );
        }
    }
    let mut total = CentroidIntegral::default();
    for loop_ in &loops {
        let sign = match loop_.kind {
            LoopKind::Outer => 1.0,
            LoopKind::Inner => -1.0,
        };
        for triangle in triangulate_uv_region(&loop_.points) {
            let integral = adaptive_triangle_centroid(
                surface, reference, &triangle, tolerance, nodes, 0, None,
            )?;
            total.add(integral.scaled(sign));
        }
    }
    Ok(total.scaled(orientation))
}

fn legacy_curved_centroid_integral(
    brep: &Brep,
    face: usize,
    surface: &Surface,
    orientation: f64,
    reference: Point3,
    tolerance: f64,
) -> OpsResult<CentroidIntegral> {
    let (u_domain, v_domain) = face_parameter_domain(brep, face, tolerance)?;
    let u_edges = knot_edges(surface_breaks_u(surface, u_domain), u_domain);
    let v_edges = knot_edges(surface_breaks_v(surface, v_domain), v_domain);
    let mut total = CentroidIntegral::default();
    for u_pair in u_edges.windows(2) {
        let (u0, u1) = (u_pair[0], u_pair[1]);
        if u1 <= u0 {
            continue;
        }
        for v_pair in v_edges.windows(2) {
            let (v0, v1) = (v_pair[0], v_pair[1]);
            if v1 <= v0 {
                continue;
            }
            total.add(adaptive_rectangle_centroid(
                surface,
                reference,
                [u0, u1],
                [v0, v1],
                tolerance,
                0,
            )?);
        }
    }
    Ok(total.scaled(orientation))
}

fn rectangle_centroid_integral(
    surface: &Surface,
    reference: Point3,
    u_range: [f64; 2],
    v_range: [f64; 2],
    nodes: &[GaussNode],
) -> OpsResult<CentroidIntegral> {
    if u_range[1] <= u_range[0] || v_range[1] <= v_range[0] {
        return Ok(CentroidIntegral::default());
    }
    let u_middle = 0.5 * (u_range[0] + u_range[1]);
    let u_half = 0.5 * (u_range[1] - u_range[0]);
    let v_middle = 0.5 * (v_range[0] + v_range[1]);
    let v_half = 0.5 * (v_range[1] - v_range[0]);
    let mut total = CentroidIntegral::default();
    for node_u in nodes {
        let u = u_middle + u_half * node_u.x;
        for node_v in nodes {
            let v = v_middle + v_half * node_v.x;
            let partials = surface_derivatives(surface, u, v)?;
            let normal = partials.du.cross(partials.dv);
            if normal.length() <= 1e-300 {
                continue;
            }
            let weight = node_u.weight * node_v.weight;
            let relative = partials.point - reference;
            total.volume += relative.dot(normal) * weight;
            for (component, slot) in total.moments.iter_mut().enumerate() {
                let value = component_of(relative, component);
                *slot += value * value * component_of(normal, component) * weight;
            }
        }
    }
    let factor = 0.25 * (u_range[1] - u_range[0]) * (v_range[1] - v_range[0]);
    Ok(total.scaled(factor))
}

fn adaptive_rectangle_centroid(
    surface: &Surface,
    reference: Point3,
    u_range: [f64; 2],
    v_range: [f64; 2],
    tolerance: f64,
    depth: usize,
) -> OpsResult<CentroidIntegral> {
    let coarse = rectangle_centroid_integral(surface, reference, u_range, v_range, &gauss8())?;
    if !coarse.volume.is_finite() {
        return Err(OpsError::new(
            "centroid.non-finite",
            "非平面面片的 8×8 质心积分非有限",
        ));
    }
    let cheap = rectangle_centroid_integral(surface, reference, u_range, v_range, &gauss4())?;
    if cheap.volume.is_finite() && centroid_integral_close(coarse, cheap, 1e-13) {
        return Ok(coarse);
    }
    let fine = rectangle_centroid_integral(surface, reference, u_range, v_range, &gauss16())?;
    if !fine.volume.is_finite() {
        return Err(OpsError::new(
            "centroid.non-finite",
            "非平面面片的 16×16 质心积分非有限",
        ));
    }
    let error_tolerance =
        (tolerance * (1.0 + fine.volume.abs())).max(1e-14 * (1.0 + fine.volume.abs()));
    if centroid_integral_close(fine, coarse, error_tolerance) || depth >= VOLUME_MAX_DEPTH {
        return Ok(fine);
    }
    let u_middle = 0.5 * (u_range[0] + u_range[1]);
    let v_middle = 0.5 * (v_range[0] + v_range[1]);
    let children = [
        ([u_range[0], u_middle], [v_range[0], v_middle]),
        ([u_middle, u_range[1]], [v_range[0], v_middle]),
        ([u_range[0], u_middle], [v_middle, v_range[1]]),
        ([u_middle, u_range[1]], [v_middle, v_range[1]]),
    ];
    let mut total = CentroidIntegral::default();
    for (child_u, child_v) in children {
        total.add(adaptive_rectangle_centroid(
            surface,
            reference,
            child_u,
            child_v,
            tolerance * 0.25,
            depth + 1,
        )?);
    }
    Ok(total)
}

fn centroid_integral_close(
    left: CentroidIntegral,
    right: CentroidIntegral,
    tolerance: f64,
) -> bool {
    if (left.volume - right.volume).abs() > tolerance {
        return false;
    }
    for component in 0..3 {
        let scale = 1.0
            + left.moments[component]
                .abs()
                .max(right.moments[component].abs());
        if (left.moments[component] - right.moments[component]).abs() > tolerance * scale {
            return false;
        }
    }
    true
}

fn triangle_centroid_estimate(
    surface: &Surface,
    reference: Point3,
    triangle: &[Uv; 3],
    nodes: &[(f64, f64, f64)],
) -> OpsResult<CentroidIntegral> {
    let area = signed_area(triangle).abs();
    if area <= 0.0 {
        return Ok(CentroidIntegral::default());
    }
    let mut average = CentroidIntegral::default();
    for (weight, r, s) in nodes {
        let u = triangle[0][0]
            + (triangle[1][0] - triangle[0][0]) * r
            + (triangle[2][0] - triangle[0][0]) * s;
        let v = triangle[0][1]
            + (triangle[1][1] - triangle[0][1]) * r
            + (triangle[2][1] - triangle[0][1]) * s;
        let partials = surface_derivatives(surface, u, v)?;
        let normal = partials.du.cross(partials.dv);
        let relative = partials.point - reference;
        average.volume += weight * relative.dot(normal);
        for (component, slot) in average.moments.iter_mut().enumerate() {
            let value = component_of(relative, component);
            *slot += weight * value * value * component_of(normal, component);
        }
    }
    Ok(average.scaled(area))
}

fn adaptive_triangle_centroid(
    surface: &Surface,
    reference: Point3,
    triangle: &[Uv; 3],
    tolerance: f64,
    nodes: &[(f64, f64, f64)],
    depth: usize,
    coarse: Option<CentroidIntegral>,
) -> OpsResult<CentroidIntegral> {
    let coarse = match coarse {
        Some(value) => value,
        None => triangle_centroid_estimate(surface, reference, triangle, nodes)?,
    };
    if depth >= crate::surface_edit::UV_AREA_MAX_DEPTH {
        return Ok(coarse);
    }
    let [p0, p1, p2] = *triangle;
    let middle = |a: Uv, b: Uv| -> Uv { [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])] };
    let m01 = middle(p0, p1);
    let m12 = middle(p1, p2);
    let m20 = middle(p2, p0);
    let children = [
        [p0, m01, m20],
        [m01, p1, m12],
        [m20, m12, p2],
        [m01, m12, m20],
    ];
    let mut estimates = [CentroidIntegral::default(); 4];
    let mut fine = CentroidIntegral::default();
    for (index, child) in children.iter().enumerate() {
        estimates[index] = triangle_centroid_estimate(surface, reference, child, nodes)?;
        fine.add(estimates[index]);
    }
    let error_tolerance =
        (tolerance * (1.0 + fine.volume.abs())).max(1e-14 * (1.0 + fine.volume.abs()));
    if centroid_integral_close(fine, coarse, error_tolerance) {
        return Ok(fine);
    }
    let child_tolerance = tolerance * 0.25;
    let mut total = CentroidIntegral::default();
    for (index, child) in children.iter().enumerate() {
        total.add(adaptive_triangle_centroid(
            surface,
            reference,
            child,
            child_tolerance,
            nodes,
            depth + 1,
            Some(estimates[index]),
        )?);
    }
    Ok(total)
}
