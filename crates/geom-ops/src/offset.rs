//! M4.2 曲线 offset（基础）：平面曲线的左/右偏移。
//!
//! 设计约定：
//! - 只支持**平面曲线**：先在采样点上拟合平面并检查离面距离；非平面曲线返回
//!   `offset.unsupported`（3D 曲线偏移留到后续里程碑），绝不静默输出错误结果；
//! - `Left` / `Right` 以平面法向 `n` 为观察方向：左法向 = `n × tangent`；
//!   `Line` 的平面不唯一，调用方可显式给 [`OffsetOptions::plane_normal`]；
//! - **解析曲线保持类型**：Line/Polyline 用线段偏移 + 斜接（miter）交点；
//!   Arc 用半径增减（左偏半径减小、右偏半径增大）；**Ellipse 只有圆（长短轴
//!   相等）能解析保型**，非圆椭圆的平行曲线不是椭圆，退回采样 + 拟合并在
//!   `warnings` 显式说明；
//! - **PolyCurve 逐段偏移**（每段走各自的解析/拟合路径），偏移后重新检查
//!   接点 G0/G1 并记录；G1 退化会给出 warning，接点不接则显式报错；
//! - **NURBS 采样 + 拟合**：按弦长参数化做全局三次 B 样条插值，返回一次
//!   `Nurbs`，并在 [`OffsetReport::max_error`] 报告采样/拟合最大偏差估计；
//! - **自交不静默**：偏移结果在平面内自交（或闭合曲线面积符号翻转）时返回
//!   `offset.self-intersection`；M4.2 不实现自交裁剪；
//! - 报告同时给出偏移前后的长度与（闭合曲线的）围成面积（解析曲线精确，
//!   NURBS 面积由采样折线估计，`is_approximate = true`）。
//!
//! ## M6.1 曲面 offset
//!
//! - [`offset_surface`]（默认选项用 [`offset_surface_default`]）/ [`offset_surface_report`]：
//!   沿曲面法向偏移（正/负距离），输出**单面开放 Brep**；
//! - plane/cylinder/cone/sphere/torus 保持类型：cylinder/sphere 半径 ±d、torus 管半径 ±d、
//!   cone 同半顶角且顶点沿轴平移 `d/sinα`（v 参数同时平移 `d·cos²α/sinα`，保证几何对拍）；
//! - NURBS/旋转/拉伸曲面采样法向后做张量积 B 样条插值，报告 `max_error` 与
//!   `is_approximate`；
//! - 自交/退化显式：半径不足 `offset.radius`、圆环 spindle `offset.self-intersection`、
//!   一般曲面折叠 `offset.self-intersection`、法向退化 `offset.degenerate`、
//!   无界参数域 `offset.domain`；零距离 `offset.distance`。

use std::f64::consts::{FRAC_PI_2, TAU};

use geom_core::brep::Brep;
use geom_core::curve::{ArcCurve, Curve, EllipseCurve, LineCurve, PolyCurve, PolylineCurve};
use geom_core::math::{Point3, Vec3};
use geom_core::surface::{
    ConeSurface, CylinderSurface, NurbsSurface, PlaneSurface, SphereSurface, TorusSurface,
};
use geom_core::Surface;
use geom_nurbs::{
    any_domain, arc_length, ellipse as ellipse_ops, evaluate_any, evaluate_surface,
    polycurve as polycurve_ops, surface_derivatives, tangent_any,
};

use crate::construct::{curve_scale, fit_plane, polyline_self_intersects, sample_curve_points};
use crate::error::{OpsError, OpsResult};
use crate::uv::Uv;

/// 偏移方向。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OffsetSide {
    /// 沿曲线前进方向看，向左侧偏移。
    Left,
    /// 沿曲线前进方向看，向右侧偏移。
    Right,
}

impl OffsetSide {
    fn sign(self) -> f64 {
        match self {
            Self::Left => 1.0,
            Self::Right => -1.0,
        }
    }

    fn flipped(self) -> Self {
        match self {
            Self::Left => Self::Right,
            Self::Right => Self::Left,
        }
    }
}

/// 曲线 offset 选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OffsetOptions {
    /// 曲线所在平面的法向；`None` 时自动推断（Arc 用自身法向、闭合曲线用
    /// Newell 法向、其它曲线用拟合平面）。
    pub plane_normal: Option<Vec3>,
    /// 平面/自交判定容差（模型单位）。
    pub tolerance: f64,
    /// NURBS 偏移采样点数（解析曲线不使用）。
    pub samples: usize,
    /// NURBS 拟合次数（默认 3）。
    pub fit_degree: usize,
}

impl Default for OffsetOptions {
    fn default() -> Self {
        Self {
            plane_normal: None,
            tolerance: 1e-6,
            samples: 64,
            fit_degree: 3,
        }
    }
}

/// offset 报告。
#[derive(Clone, Debug, PartialEq)]
pub struct OffsetReport {
    /// 偏移后的曲线（解析曲线保持类型，NURBS 返回拟合 NURBS）。
    pub curve: Curve,
    /// 是否为采样/拟合近似（NURBS 偏移为 `true`）。
    pub is_approximate: bool,
    /// 采样/拟合最大偏差估计（解析曲线为 0）。
    pub max_error: f64,
    pub length_before: f64,
    pub length_after: f64,
    /// 闭合平面曲线围成的面积（非闭合返回 `None`）。
    pub area_before: Option<f64>,
    pub area_after: Option<f64>,
    /// 可读说明（近似拟合、退化回退等）。
    pub warnings: Vec<String>,
}

/// 曲线偏移（默认选项）。
pub fn offset_curve(curve: &Curve, side: OffsetSide, distance: f64) -> OpsResult<OffsetReport> {
    offset_curve_with_options(curve, side, distance, &OffsetOptions::default())
}

/// 带选项的曲线偏移。
pub fn offset_curve_with_options(
    curve: &Curve,
    side: OffsetSide,
    distance: f64,
    options: &OffsetOptions,
) -> OpsResult<OffsetReport> {
    if !distance.is_finite() || distance <= 0.0 {
        return Err(OpsError::new(
            "offset.distance",
            format!("偏移距离必须是有限正数，实际为 {distance}"),
        ));
    }
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(OpsError::new(
            "offset.tolerance",
            format!("偏移容差必须是有限正数，实际为 {}", options.tolerance),
        ));
    }
    let plane = analyze_plane(curve, options)?;
    let scale = plane.scale;
    let length_before = curve_length(curve)?;
    let area_before = enclosed_area(curve, &plane);
    let mut warnings = Vec::new();

    let (offset, is_approximate, max_error) = match curve {
        Curve::Line(line) => {
            let curve = offset_line(line, side, distance, &plane)?;
            (curve, false, 0.0)
        }
        Curve::Arc(arc) => {
            let curve = offset_arc(arc, side, distance, &plane)?;
            (curve, false, 0.0)
        }
        Curve::Ellipse(ellipse) => {
            let (curve, approximate, error, mut notes) =
                offset_ellipse(ellipse, side, distance, options, &plane)?;
            warnings.append(&mut notes);
            (curve, approximate, error)
        }
        Curve::Polyline(polyline) => {
            let curve = offset_polyline(polyline, side, distance, &plane, scale)?;
            (curve, false, 0.0)
        }
        Curve::PolyCurve(polycurve) => {
            let (curve, approximate, error, mut notes) =
                offset_polycurve(polycurve, side, distance, options, &plane)?;
            warnings.append(&mut notes);
            (curve, approximate, error)
        }
        Curve::Nurbs(_) => {
            let (curve, error) = offset_nurbs(curve, side, distance, options, &plane)?;
            warnings.push(format!(
                "NURBS 偏移为采样 + {degree} 次 B 样条插值近似，最大偏差估计 {error}",
                degree = options.fit_degree.clamp(1, 8),
            ));
            (curve, true, error)
        }
    };
    let length_after = curve_length(&offset)?;
    let area_after = enclosed_area(&offset, &plane);
    Ok(OffsetReport {
        curve: offset,
        is_approximate,
        max_error,
        length_before,
        length_after,
        area_before,
        area_after,
        warnings,
    })
}

/* ───────────────────────── 平面分析 ───────────────────────── */

struct PlaneBasis {
    origin: Point3,
    normal: Vec3,
    x_axis: Vec3,
    y_axis: Vec3,
    scale: f64,
    closed: bool,
}

impl PlaneBasis {
    fn project(&self, point: Point3) -> Uv {
        let relative = point - self.origin;
        [relative.dot(self.x_axis), relative.dot(self.y_axis)]
    }

    fn unproject(&self, point: Uv) -> Point3 {
        self.origin + self.x_axis * point[0] + self.y_axis * point[1]
    }
}

/// 闭合折线的 Newell 法向（带方向）。
fn newell_normal(points: &[Point3], tolerance: f64) -> Option<Vec3> {
    let mut unique = points;
    if points.len() > 1 {
        let first = points[0];
        let last = *points.last().unwrap();
        if first.distance_to(last) <= tolerance {
            unique = &points[..points.len() - 1];
        }
    }
    if unique.len() < 3 {
        return None;
    }
    let mut normal = Vec3::ZERO;
    for index in 0..unique.len() {
        let current = unique[index];
        let next = unique[(index + 1) % unique.len()];
        normal.x += (current.y - next.y) * (current.z + next.z);
        normal.y += (current.z - next.z) * (current.x + next.x);
        normal.z += (current.x - next.x) * (current.y + next.y);
    }
    normal.normalized()
}

fn analyze_plane(curve: &Curve, options: &OffsetOptions) -> OpsResult<PlaneBasis> {
    let scale = curve_scale(curve)?;
    let samples = sample_curve_points(curve, (scale * 1e-4).max(1e-9))?;
    if samples.len() < 2 {
        return Err(OpsError::new(
            "offset.degenerate",
            "曲线采样点少于 2 个，无法偏移",
        ));
    }
    let first = samples[0];
    let last = *samples.last().unwrap();
    let closed = first.distance_to(last) <= scale * 1e-9;
    let tolerance = options.tolerance.max(scale * 1e-9);

    let (origin, normal, hint) = match (options.plane_normal, curve) {
        (Some(normal), _) => {
            let normal = normal
                .normalized()
                .ok_or_else(|| OpsError::new("offset.plane", "指定的平面法向不能是零向量"))?;
            let hint = (first - samples.get(1).copied().unwrap_or(first))
                .cross(normal)
                .normalized()
                .or_else(|| {
                    if normal.x.abs() < 0.9 {
                        normal.cross(Vec3::X).normalized()
                    } else {
                        normal.cross(Vec3::Y).normalized()
                    }
                })
                .ok_or_else(|| OpsError::new("offset.plane", "无法构造平面参考轴"))?;
            (first, normal, hint)
        }
        (None, Curve::Arc(arc)) => {
            let normal = arc
                .normal
                .normalized()
                .ok_or_else(|| OpsError::new("offset.plane", "圆弧法向退化（零向量）"))?;
            let hint = arc.x_axis.normalized().unwrap_or(Vec3::X);
            (arc.center, normal, hint)
        }
        (None, Curve::Ellipse(ellipse)) => {
            let normal = ellipse
                .normal
                .normalized()
                .ok_or_else(|| OpsError::new("offset.plane", "椭圆法向退化（零向量）"))?;
            let hint = ellipse.x_axis.normalized().unwrap_or(Vec3::X);
            (ellipse.center, normal, hint)
        }
        (None, _) => {
            let (origin, fitted, _) = fit_plane(&samples)?;
            // 闭合曲线用 Newell 法向，保证「左/右」与曲线走向一致。
            let normal = if closed {
                newell_normal(&samples, scale * 1e-9).unwrap_or(fitted)
            } else {
                fitted
            };
            let hint = (first - origin).normalized().unwrap_or(Vec3::X);
            (origin, normal, hint)
        }
    };
    let mut x_axis = hint - normal * hint.dot(normal);
    x_axis = x_axis
        .normalized()
        .ok_or_else(|| OpsError::new("offset.plane", "参考轴与平面法向平行，无法构造平面基"))?;
    let y_axis = normal.cross(x_axis);
    let mut max_deviation = 0.0_f64;
    for point in &samples {
        max_deviation = max_deviation.max((*point - origin).dot(normal).abs());
    }
    if max_deviation > tolerance {
        return Err(OpsError::new(
            "offset.unsupported",
            format!(
                "3D 曲线 offset 未实现：曲线不在同一平面内（最大离面距离 {max_deviation} 超过容差 {tolerance}）"
            ),
        ));
    }
    Ok(PlaneBasis {
        origin,
        normal,
        x_axis,
        y_axis,
        scale,
        closed,
    })
}

/* ───────────────────────── 解析偏移 ───────────────────────── */

fn offset_line(
    line: &LineCurve,
    side: OffsetSide,
    distance: f64,
    plane: &PlaneBasis,
) -> OpsResult<Curve> {
    let direction = line.end - line.start;
    let unit = direction
        .normalized()
        .ok_or_else(|| OpsError::new("offset.degenerate", "直线长度为 0，无法偏移"))?;
    let left =
        plane.normal.cross(unit).normalized().ok_or_else(|| {
            OpsError::new("offset.plane", "直线方向与平面法向平行，无法确定偏移方向")
        })?;
    let offset = left * (side.sign() * distance);
    Ok(Curve::Line(LineCurve {
        reversed: line.reversed,
        start: line.start + offset,
        end: line.end + offset,
    }))
}

fn offset_arc(
    arc: &ArcCurve,
    side: OffsetSide,
    distance: f64,
    plane: &PlaneBasis,
) -> OpsResult<Curve> {
    let arc_normal = arc
        .normal
        .normalized()
        .ok_or_else(|| OpsError::new("offset.plane", "圆弧法向退化（零向量）"))?;
    // 平面法向与圆弧法向相反时，左右关系互换。
    let effective = if plane.normal.dot(arc_normal) >= 0.0 {
        side
    } else {
        side.flipped()
    };
    let radius = match effective {
        OffsetSide::Left => arc.radius - distance,
        OffsetSide::Right => arc.radius + distance,
    };
    if !radius.is_finite() || radius <= 0.0 {
        return Err(OpsError::new(
            "offset.radius",
            format!(
                "圆弧偏移后半径非正（原半径 {}，偏移 {}，方向 {:?}），会退化为自交/反转",
                arc.radius, distance, effective
            ),
        ));
    }
    Ok(Curve::Arc(ArcCurve {
        reversed: arc.reversed,
        center: arc.center,
        radius,
        normal: arc.normal,
        x_axis: arc.x_axis,
        start_angle: arc.start_angle,
        end_angle: arc.end_angle,
    }))
}

/// 椭圆偏移。
///
/// - **圆（长短轴相等）**：平行曲线仍是圆，解析保型（半径 ± 距离）；
/// - **非圆椭圆**：平行曲线一般**不是椭圆**（数学上不是有理二次曲线），
///   退回“解析采样 + B 样条拟合”，返回 `Nurbs` 并显式标记近似/给 warning，
///   不伪造一个“椭圆”结果。
fn offset_ellipse(
    ellipse: &EllipseCurve,
    side: OffsetSide,
    distance: f64,
    options: &OffsetOptions,
    plane: &PlaneBasis,
) -> OpsResult<(Curve, bool, f64, Vec<String>)> {
    ellipse_ops::validate(ellipse)?;
    let ellipse_normal = ellipse
        .normal
        .normalized()
        .ok_or_else(|| OpsError::new("offset.plane", "椭圆法向退化（零向量）"))?;
    // 平面法向与椭圆法向相反时，左右关系互换。
    let effective = if plane.normal.dot(ellipse_normal) >= 0.0 {
        side
    } else {
        side.flipped()
    };
    let symmetric =
        (ellipse.major_radius - ellipse.minor_radius).abs() <= ellipse.major_radius * 1e-9;
    if symmetric {
        let radius = ellipse.major_radius;
        let radius = match effective {
            OffsetSide::Left => radius - distance,
            OffsetSide::Right => radius + distance,
        };
        if !radius.is_finite() || radius <= 0.0 {
            return Err(OpsError::new(
                "offset.radius",
                format!(
                    "椭圆（圆）偏移后半径非正（原半径 {}，偏移 {}，方向 {:?}），会退化为自交/反转",
                    ellipse.major_radius, distance, effective
                ),
            ));
        }
        return Ok((
            Curve::Ellipse(EllipseCurve {
                reversed: ellipse.reversed,
                center: ellipse.center,
                normal: ellipse.normal,
                x_axis: ellipse.x_axis,
                major_radius: radius,
                minor_radius: radius,
                start_angle: ellipse.start_angle,
                end_angle: ellipse.end_angle,
            }),
            false,
            0.0,
            Vec::new(),
        ));
    }
    // 非圆椭圆：解析采样（evaluate_any/tangent_any 走椭圆解析式）+ 拟合。
    let (curve, error) = offset_nurbs(
        &Curve::Ellipse(ellipse.clone()),
        side,
        distance,
        options,
        plane,
    )?;
    let notes = vec![format!(
        "非圆椭圆的平行曲线一般不是椭圆，已按解析采样 + {degree} 次 B 样条插值近似（最大偏差估计 {error}）",
        degree = options.fit_degree.clamp(1, 8),
    )];
    Ok((curve, true, error, notes))
}

/// 复合曲线逐段偏移：每段保持自己的解析/拟合策略，再检查接点 G0/G1。
fn offset_polycurve(
    polycurve: &PolyCurve,
    side: OffsetSide,
    distance: f64,
    options: &OffsetOptions,
    plane: &PlaneBasis,
) -> OpsResult<(Curve, bool, f64, Vec<String>)> {
    polycurve_ops::validate(polycurve)?;
    let mut segments = Vec::with_capacity(polycurve.segments.len());
    let mut approximate = false;
    let mut max_error = 0.0_f64;
    let mut warnings = Vec::new();
    for (index, segment) in polycurve.segments.iter().enumerate() {
        let (curve, segment_approximate, segment_error, mut notes) =
            offset_segment(segment, side, distance, options, plane)?;
        approximate |= segment_approximate;
        max_error = max_error.max(segment_error);
        for note in &mut notes {
            *note = format!("第 {index} 段：{note}");
        }
        warnings.append(&mut notes);
        segments.push(curve);
    }

    // 接点检查：G0 不接 → 显式报错；G1 退化 → warning（保留 G0）。
    let tolerance = options.tolerance.max(plane.scale * 1e-9);
    let mut continuity = Vec::with_capacity(segments.len().saturating_sub(1));
    for index in 0..segments.len().saturating_sub(1) {
        let joint = geom_nurbs::polycurve::junction_continuity(
            &segments[index],
            &segments[index + 1],
            tolerance,
        )
        .map_err(|error| {
            OpsError::new(
                "offset.polycurve-gap",
                format!("第 {index} 段偏移后与下一段接不上：{}", error.message),
            )
        })?;
        if !joint.is_g1() {
            let original = polycurve
                .continuity
                .get(index)
                .copied()
                .unwrap_or(geom_core::PolyCurveContinuity::G0);
            if original.is_g1() {
                warnings.push(format!(
                    "第 {index} 接点偏移后由 G1 退化为 G0（相邻段偏移方向不同）"
                ));
            }
        }
        continuity.push(joint);
    }

    let mut result = PolyCurve::new(segments, continuity).ok_or_else(|| {
        OpsError::new(
            "offset.polycurve",
            "复合曲线偏移结果构造失败（段参数域非法）",
        )
    })?;
    result.closed = polycurve.closed;
    let offset = Curve::PolyCurve(result);
    // 自交检查（与原折线偏移同口径：平面投影 + 线段相交）。
    let dense = sample_curve_points(&offset, (plane.scale * 1e-4).max(1e-9))?;
    let uv: Vec<Uv> = dense.iter().map(|point| plane.project(*point)).collect();
    if polyline_self_intersects(&uv, plane.closed || polycurve.closed, plane.scale * 1e-9) {
        return Err(OpsError::new(
            "offset.self-intersection",
            "复合曲线偏移结果在平面内自交（偏移距离可能过大），不实现自交裁剪",
        ));
    }
    Ok((offset, approximate, max_error, warnings))
}

/// 逐段偏移分派。
fn offset_segment(
    segment: &Curve,
    side: OffsetSide,
    distance: f64,
    options: &OffsetOptions,
    plane: &PlaneBasis,
) -> OpsResult<(Curve, bool, f64, Vec<String>)> {
    match segment {
        Curve::Line(line) => Ok((
            offset_line(line, side, distance, plane)?,
            false,
            0.0,
            Vec::new(),
        )),
        Curve::Arc(arc) => Ok((
            offset_arc(arc, side, distance, plane)?,
            false,
            0.0,
            Vec::new(),
        )),
        Curve::Ellipse(ellipse) => offset_ellipse(ellipse, side, distance, options, plane),
        Curve::Polyline(polyline) => Ok((
            offset_polyline(polyline, side, distance, plane, plane.scale)?,
            false,
            0.0,
            Vec::new(),
        )),
        Curve::PolyCurve(polycurve) => offset_polycurve(polycurve, side, distance, options, plane),
        Curve::Nurbs(_) => {
            let (curve, error) = offset_nurbs(segment, side, distance, options, plane)?;
            Ok((
                curve,
                true,
                error,
                vec![format!(
                    "NURBS 偏移为采样 + {degree} 次 B 样条插值近似，最大偏差估计 {error}",
                    degree = options.fit_degree.clamp(1, 8),
                )],
            ))
        }
    }
}

fn offset_polyline(
    polyline: &PolylineCurve,
    side: OffsetSide,
    distance: f64,
    plane: &PlaneBasis,
    scale: f64,
) -> OpsResult<Curve> {
    let points = crate::construct::polyline_points(polyline);
    if points.len() < 2 {
        return Err(OpsError::new(
            "offset.degenerate",
            "折线少于 2 个点，无法偏移",
        ));
    }
    let closed = polyline.closed;
    let unique_count = if closed {
        let first = points[0];
        let last = *points.last().unwrap();
        if first.distance_to(last) <= scale * 1e-12 {
            points.len().saturating_sub(1)
        } else {
            points.len()
        }
    } else {
        points.len()
    };
    if unique_count < if closed { 3 } else { 2 } {
        return Err(OpsError::new(
            "offset.degenerate",
            "折线唯一顶点数不足以偏移",
        ));
    }
    let uv: Vec<Uv> = points[..unique_count]
        .iter()
        .map(|point| plane.project(*point))
        .collect();
    let sign = side.sign();
    let segments = if closed {
        unique_count
    } else {
        unique_count - 1
    };
    let mut normals: Vec<Uv> = Vec::with_capacity(segments);
    for index in 0..segments {
        let start = uv[index];
        let end = uv[(index + 1) % unique_count];
        let direction = [end[0] - start[0], end[1] - start[1]];
        let length = (direction[0] * direction[0] + direction[1] * direction[1]).sqrt();
        if length <= 1e-300 {
            return Err(OpsError::new(
                "offset.degenerate",
                format!("折线第 {index} 段长度为 0，无法偏移"),
            ));
        }
        normals.push([-direction[1] / length * sign, direction[0] / length * sign]);
    }
    let mut result: Vec<Uv> = Vec::with_capacity(unique_count);
    if closed {
        for index in 0..unique_count {
            let previous = (index + unique_count - 1) % unique_count;
            let point = intersect_offset_lines(
                uv[index],
                uv[(index + 1) % unique_count],
                normals[index],
                uv[previous],
                uv[index],
                normals[previous],
                distance,
            )
            .unwrap_or([
                uv[index][0] + normals[previous][0] * distance,
                uv[index][1] + normals[previous][1] * distance,
            ]);
            result.push(point);
        }
    } else {
        result.push([
            uv[0][0] + normals[0][0] * distance,
            uv[0][1] + normals[0][1] * distance,
        ]);
        for index in 1..unique_count - 1 {
            let point = intersect_offset_lines(
                uv[index],
                uv[(index + 1) % unique_count],
                normals[index],
                uv[index - 1],
                uv[index],
                normals[index - 1],
                distance,
            )
            .unwrap_or([
                uv[index][0] + normals[index][0] * distance,
                uv[index][1] + normals[index][1] * distance,
            ]);
            result.push(point);
        }
        let last = unique_count - 1;
        result.push([
            uv[last][0] + normals[segments - 1][0] * distance,
            uv[last][1] + normals[segments - 1][1] * distance,
        ]);
    }
    let tolerance = scale * 1e-9;
    if polyline_self_intersects(&result, closed, tolerance) {
        return Err(OpsError::new(
            "offset.self-intersection",
            "折线偏移结果在平面内自交（偏移距离可能超过最小特征尺寸），M4.2 不做自交裁剪",
        ));
    }
    if closed {
        let before = crate::uv::signed_area(&uv);
        let after = crate::uv::signed_area(&result);
        if before.abs() > tolerance * tolerance && after.abs() <= tolerance * tolerance {
            return Err(OpsError::new(
                "offset.degenerate",
                "折线偏移后围成面积退化（偏移距离过大）",
            ));
        }
        if before * after < 0.0 {
            return Err(OpsError::new(
                "offset.self-intersection",
                "折线偏移后闭合方向翻转（偏移距离超过最小特征尺寸），结果自交",
            ));
        }
    }
    let points_3d: Vec<Point3> = result.iter().map(|point| plane.unproject(*point)).collect();
    Ok(Curve::Polyline(PolylineCurve {
        reversed: polyline.reversed,
        points: points_3d,
        closed,
    }))
}

/// 求两条偏移直线的交点（斜接 miter）；平行时返回 `None`。
#[allow(clippy::too_many_arguments)]
fn intersect_offset_lines(
    first_start: Uv,
    first_end: Uv,
    first_normal: Uv,
    second_start: Uv,
    second_end: Uv,
    second_normal: Uv,
    distance: f64,
) -> Option<Uv> {
    let a0 = [
        first_start[0] + first_normal[0] * distance,
        first_start[1] + first_normal[1] * distance,
    ];
    let a1 = [
        first_end[0] + first_normal[0] * distance,
        first_end[1] + first_normal[1] * distance,
    ];
    let b0 = [
        second_start[0] + second_normal[0] * distance,
        second_start[1] + second_normal[1] * distance,
    ];
    let b1 = [
        second_end[0] + second_normal[0] * distance,
        second_end[1] + second_normal[1] * distance,
    ];
    let r = [a1[0] - a0[0], a1[1] - a0[1]];
    let s = [b1[0] - b0[0], b1[1] - b0[1]];
    let denominator = r[0] * s[1] - r[1] * s[0];
    let r_length = (r[0] * r[0] + r[1] * r[1]).sqrt();
    let s_length = (s[0] * s[0] + s[1] * s[1]).sqrt();
    if denominator.abs() <= 1e-14 * r_length * s_length {
        return None;
    }
    let offset = [b0[0] - a0[0], b0[1] - a0[1]];
    let t = (offset[0] * s[1] - offset[1] * s[0]) / denominator;
    Some([a0[0] + r[0] * t, a0[1] + r[1] * t])
}

/* ───────────────────────── NURBS 采样 + 拟合偏移 ───────────────────────── */

fn offset_nurbs(
    curve: &Curve,
    side: OffsetSide,
    distance: f64,
    options: &OffsetOptions,
    plane: &PlaneBasis,
) -> OpsResult<(Curve, f64)> {
    let domain =
        any_domain(curve).ok_or_else(|| OpsError::new("offset.domain", "NURBS 曲线参数域非法"))?;
    let samples = options.samples.max(8);
    let mut parameters = Vec::with_capacity(samples);
    let mut points = Vec::with_capacity(samples);
    for index in 0..samples {
        let parameter = domain[0] + (domain[1] - domain[0]) * index as f64 / (samples - 1) as f64;
        parameters.push(parameter);
        let point = evaluate_any(curve, parameter)?;
        let tangent = tangent_any(curve, parameter)?;
        let unit = tangent.normalized().ok_or_else(|| {
            OpsError::new(
                "offset.degenerate",
                format!("NURBS 曲线在参数 {parameter} 处切向退化为零"),
            )
        })?;
        let left = plane.normal.cross(unit).normalized().ok_or_else(|| {
            OpsError::new("offset.plane", "曲线切向与平面法向平行，无法确定偏移方向")
        })?;
        points.push(point + left * (side.sign() * distance));
    }
    let closed = plane.closed;
    let degree = options.fit_degree.clamp(1, 8);
    let fitted = fit_b_spline(&points, degree, closed)?;
    let fitted_nurbs = match &fitted {
        Curve::Nurbs(nurbs) => nurbs.clone(),
        _ => {
            return Err(OpsError::new(
                "offset.fit",
                "NURBS 偏移拟合失败（内部错误：结果不是 NURBS）",
            ))
        }
    };
    // 偏差估计：取真实偏移曲线上相邻采样点之间的探测点，求到拟合曲线的最近
    // 距离（几何偏差，不受参数化对应关系影响）。
    let projection = geom_nurbs::ProjectionOptions {
        samples_per_span: 8,
        ..geom_nurbs::ProjectionOptions::default()
    };
    let mut max_error = 0.0_f64;
    for index in 0..samples - 1 {
        for step in [1, 2, 3] {
            let fraction = step as f64 / 4.0;
            let parameter =
                parameters[index] + (parameters[index + 1] - parameters[index]) * fraction;
            let point = evaluate_any(curve, parameter)?;
            let tangent = tangent_any(curve, parameter)?;
            let unit = tangent
                .normalized()
                .ok_or_else(|| OpsError::new("offset.degenerate", "NURBS 曲线切向退化"))?;
            let left = plane
                .normal
                .cross(unit)
                .normalized()
                .ok_or_else(|| OpsError::new("offset.plane", "曲线切向与平面法向平行"))?;
            let exact = point + left * (side.sign() * distance);
            let projection = geom_nurbs::closest_point(&fitted_nurbs, exact, projection)?;
            max_error = max_error.max(projection.distance);
        }
    }
    // 拟合曲线自交检查（密集采样折线）。
    let dense = sample_curve_points(&fitted, (plane.scale * 1e-4).max(1e-9))?;
    let uv: Vec<Uv> = dense.iter().map(|point| plane.project(*point)).collect();
    if polyline_self_intersects(&uv, closed, plane.scale * 1e-9) {
        return Err(OpsError::new(
            "offset.self-intersection",
            "NURBS 偏移拟合结果自交（偏移距离可能过大），M4.2 不做自交裁剪",
        ));
    }
    Ok((fitted, max_error))
}

/// 全局插值：构造通过所有点的 B 样条曲线（弦长参数化 + 平均结点）。
fn fit_b_spline(points: &[Point3], degree: usize, closed: bool) -> OpsResult<Curve> {
    let count = points.len();
    if count < 2 {
        return Err(OpsError::new(
            "offset.fit",
            "拟合点数少于 2 个，无法构造曲线",
        ));
    }
    let degree = degree.clamp(1, count - 1);
    // 弦长参数化。
    let mut parameters = Vec::with_capacity(count);
    parameters.push(0.0);
    let mut total = 0.0;
    for index in 1..count {
        total += points[index - 1].distance_to(points[index]);
        parameters.push(total);
    }
    if total <= 0.0 {
        return Err(OpsError::new(
            "offset.fit",
            "拟合点全部重合（总弦长为 0），无法构造曲线",
        ));
    }
    for value in &mut parameters {
        *value /= total;
    }
    // 平均结点向量。
    let last = count - 1;
    let mut knots = vec![0.0; degree + 1];
    for index in 1..=(last - degree) {
        let average: f64 = parameters[index..(index + degree)].iter().sum::<f64>() / degree as f64;
        knots.push(average);
    }
    knots.extend(std::iter::repeat(1.0).take(degree + 1));
    if knots.len() != count + degree + 1 {
        return Err(OpsError::new(
            "offset.fit",
            format!(
                "B 样条结点数 {} 与控制点数 {count} / 次数 {degree} 不匹配",
                knots.len()
            ),
        ));
    }
    // 系数矩阵 A[i][j] = N_{j,p}(u_i)。
    let mut matrix = vec![vec![0.0_f64; count]; count];
    for (row, parameter) in parameters.iter().enumerate() {
        let span = find_span(last, degree, *parameter, &knots);
        let basis = basis_functions(span, *parameter, degree, &knots);
        for (offset, value) in basis.iter().enumerate() {
            matrix[row][span - degree + offset] = *value;
        }
    }
    let rhs = points
        .iter()
        .map(|point| point.to_array())
        .collect::<Vec<_>>();
    let solution = solve_linear_system(matrix, &rhs)?;
    let control_points: Vec<Point3> = solution
        .iter()
        .map(|value| Point3::new(value[0], value[1], value[2]))
        .collect();
    Ok(Curve::Nurbs(geom_core::NurbsCurve {
        reversed: false,
        degree,
        knots,
        control_points,
        weights: Vec::new(),
        rational: false,
        closed,
        periodic: false,
    }))
}

/// 找到参数 `u` 所在的结点区间（de Boor A2.1）。
fn find_span(last: usize, degree: usize, value: f64, knots: &[f64]) -> usize {
    if value >= knots[last + 1] {
        return last;
    }
    if value <= knots[degree] {
        return degree;
    }
    let (mut low, mut high) = (degree, last + 1);
    let mut middle = (low + high) / 2;
    let mut guard = 0usize;
    while (value < knots[middle] || value >= knots[middle + 1]) && guard < knots.len() * 2 + 8 {
        guard += 1;
        if value < knots[middle] {
            high = middle;
        } else {
            low = middle;
        }
        middle = (low + high) / 2;
        if middle == low || middle == high {
            break;
        }
    }
    middle
}

/// 非零 B 样条基函数（de Boor A2.2）。
fn basis_functions(span: usize, value: f64, degree: usize, knots: &[f64]) -> Vec<f64> {
    let mut basis = vec![0.0_f64; degree + 1];
    let mut left = vec![0.0_f64; degree + 1];
    let mut right = vec![0.0_f64; degree + 1];
    basis[0] = 1.0;
    for level in 1..=degree {
        left[level] = value - knots[span + 1 - level];
        right[level] = knots[span + level] - value;
        let mut saved = 0.0;
        for index in 0..level {
            let denominator = right[index + 1] + left[level - index];
            let temp = if denominator == 0.0 {
                0.0
            } else {
                basis[index] / denominator
            };
            basis[index] = saved + right[index + 1] * temp;
            saved = left[level - index] * temp;
        }
        basis[level] = saved;
    }
    basis
}

/// 高斯消元（部分主元）解 `A * X = B`，`B` 为 `n × 3`。
fn solve_linear_system(mut matrix: Vec<Vec<f64>>, rhs: &[[f64; 3]]) -> OpsResult<Vec<[f64; 3]>> {
    let count = matrix.len();
    let mut result: Vec<[f64; 3]> = rhs.to_vec();
    for column in 0..count {
        let mut pivot = column;
        for row in (column + 1)..count {
            if matrix[row][column].abs() > matrix[pivot][column].abs() {
                pivot = row;
            }
        }
        if matrix[pivot][column].abs() <= 1e-14 {
            return Err(OpsError::new(
                "offset.fit",
                "B 样条插值线性方程组奇异（采样点可能重合/参数化退化）",
            ));
        }
        if pivot != column {
            matrix.swap(pivot, column);
            result.swap(pivot, column);
        }
        let divisor = matrix[column][column];
        for value in matrix[column].iter_mut().skip(column) {
            *value /= divisor;
        }
        for value in result[column].iter_mut() {
            *value /= divisor;
        }
        let pivot_result = result[column];
        for row in 0..count {
            if row == column {
                continue;
            }
            let factor = matrix[row][column];
            if factor == 0.0 {
                continue;
            }
            let pivot_row = matrix[column].clone();
            for (value, pivot) in matrix[row].iter_mut().zip(pivot_row.iter()) {
                *value -= factor * pivot;
            }
            for (value, pivot) in result[row].iter_mut().zip(pivot_result.iter()) {
                *value -= factor * pivot;
            }
        }
    }
    Ok(result)
}

/* ───────────────────────── 曲面 offset（M6.1） ───────────────────────── */

/// 曲面参数域 `(u, v)`。
type SurfaceDomain = ([f64; 2], [f64; 2]);

/// 曲面 offset 选项。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SurfaceOffsetOptions {
    /// 输出面参数域；`None` 时用曲面自然域，无界方向取默认窗口并在报告里 warning。
    pub domain: Option<([f64; 2], [f64; 2])>,
    /// 容差（模型单位）：参数域校验 + NURBS 采样/拟合配置（拟合误差另行报告）。
    pub tolerance: f64,
    /// 一般曲面 u 方向采样数（>= 4）。
    pub samples_u: usize,
    /// 一般曲面 v 方向采样数（>= 4）。
    pub samples_v: usize,
    /// NURBS 拟合次数（每方向 clamp 到 `[1, samples - 1]`）。
    pub fit_degree: usize,
}

impl Default for SurfaceOffsetOptions {
    fn default() -> Self {
        Self {
            domain: None,
            tolerance: 1e-6,
            samples_u: 17,
            samples_v: 17,
            fit_degree: 3,
        }
    }
}

/// 曲面 offset 报告。
#[derive(Clone, Debug, PartialEq)]
pub struct SurfaceOffsetReport {
    /// 单面、开放（无封盖）的 offset 结果 Brep。
    pub brep: Brep,
    /// 输出曲面（解析曲面保持类型；NURBS/一般曲面为拟合结果）。
    pub surface: Surface,
    /// 输出面参数域。
    pub domain: ([f64; 2], [f64; 2]),
    /// 是否为采样 + 拟合（解析曲面为 `false`）。
    pub is_approximate: bool,
    /// 拟合最大偏差（解析曲面为 0；在更密的检查网格上估计）。
    pub max_error: f64,
    /// 可读说明（无界参数域默认窗口、周期拟合等）。
    pub warnings: Vec<String>,
}

/// 曲面沿法向偏移（带选项）；成功返回单面 Brep。
///
/// 正距离沿 `S_u × S_v` 方向（解析曲面即外法向）；负距离向内。解析曲面
/// （plane/cylinder/cone/sphere/torus）保持类型与参数窗口；NURBS/旋转/拉伸曲面
/// 采样偏移后用张量积 B 样条拟合，误差见 [`SurfaceOffsetReport::max_error`]。
///
/// 输出是**单面开放 Brep**（一个面 + 4 条边界 trim），不裁剪自交；自交/退化
/// 显式返回 `offset.self-intersection` / `offset.degenerate` / `offset.radius`。
pub fn offset_surface(
    surface: &Surface,
    distance: f64,
    options: &SurfaceOffsetOptions,
) -> OpsResult<Brep> {
    Ok(offset_surface_report(surface, distance, options)?.brep)
}

/// 默认选项的曲面偏移便捷入口；语义与 [`offset_surface`] 相同。
pub fn offset_surface_default(surface: &Surface, distance: f64) -> OpsResult<Brep> {
    offset_surface(surface, distance, &SurfaceOffsetOptions::default())
}

/// 带选项的曲面偏移（[`offset_surface`] 的别名，保留既有命名习惯）。
pub fn offset_surface_with_options(
    surface: &Surface,
    distance: f64,
    options: &SurfaceOffsetOptions,
) -> OpsResult<Brep> {
    offset_surface(surface, distance, options)
}

/// 曲面偏移（带报告：类型、参数域、误差与 warning）。
pub fn offset_surface_report(
    surface: &Surface,
    distance: f64,
    options: &SurfaceOffsetOptions,
) -> OpsResult<SurfaceOffsetReport> {
    validate_surface_offset_inputs(surface, distance, options)?;
    let (mut domain, mut warnings) = resolve_surface_offset_domain(surface, options)?;
    let (offset, is_approximate, max_error) = match surface {
        Surface::Plane(plane) => (offset_plane(plane, distance)?, false, 0.0),
        Surface::Cylinder(cylinder) => (offset_cylinder(cylinder, distance)?, false, 0.0),
        Surface::Cone(cone) => {
            let (surface, shift) = offset_cone(cone, distance, domain)?;
            // 锥面法向含轴向分量：offset 后同形锥的 v 参数整体平移 shift，
            // 否则输出的参数窗口不对应原窗口的偏移面。
            domain.1[0] += shift;
            domain.1[1] += shift;
            (surface, false, 0.0)
        }
        Surface::Sphere(sphere) => (offset_sphere(sphere, distance)?, false, 0.0),
        Surface::Torus(torus) => (offset_torus(torus, distance)?, false, 0.0),
        _ => {
            let (offset, error) = offset_general_surface(surface, distance, domain, options)?;
            if matches!(surface, Surface::Nurbs(_)) {
                warnings.push(
                    "NURBS 曲面 offset 为采样 + 张量积 B 样条近似拟合（is_approximate=true），不裁剪自交"
                        .to_string(),
                );
            } else {
                warnings.push(format!(
                    "{} 曲面 offset 为采样 + 张量积 B 样条近似拟合（输出类型为 NURBS，is_approximate=true）",
                    surface.kind()
                ));
            }
            (offset, true, error)
        }
    };
    let brep = build_surface_patch_brep(&offset, domain, options.tolerance)?;
    Ok(SurfaceOffsetReport {
        brep,
        surface: offset,
        domain,
        is_approximate,
        max_error,
        warnings,
    })
}

fn validate_surface_offset_inputs(
    surface: &Surface,
    distance: f64,
    options: &SurfaceOffsetOptions,
) -> OpsResult<()> {
    let _ = surface;
    if !distance.is_finite() || distance == 0.0 {
        return Err(OpsError::new(
            "offset.distance",
            format!("曲面偏移距离必须是非零有限数，实际为 {distance}（零距离没有编辑意义）"),
        ));
    }
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(OpsError::new(
            "offset.tolerance",
            format!("曲面偏移容差必须是有限正数，实际为 {}", options.tolerance),
        ));
    }
    if options.samples_u < 4 || options.samples_v < 4 {
        return Err(OpsError::new(
            "offset.samples",
            format!(
                "曲面偏移采样数每个方向至少 4，实际 u={} / v={}",
                options.samples_u, options.samples_v
            ),
        ));
    }
    if options.fit_degree == 0 {
        return Err(OpsError::new("offset.fit-degree", "曲面拟合次数必须 >= 1"));
    }
    if let Some((u, v)) = options.domain {
        for range in [u, v] {
            if !range[0].is_finite() || !range[1].is_finite() || range[0] >= range[1] {
                return Err(OpsError::new(
                    "offset.domain",
                    format!(
                        "曲面偏移参数域必须有限且递增，实际为 [{}, {}]",
                        range[0], range[1]
                    ),
                ));
            }
        }
    }
    Ok(())
}

/// 解析输出参数域：显式选项优先，否则自然域；无界方向给默认窗口并 warning。
fn resolve_surface_offset_domain(
    surface: &Surface,
    options: &SurfaceOffsetOptions,
) -> OpsResult<(SurfaceDomain, Vec<String>)> {
    let mut warnings = Vec::new();
    if let Some(domain) = options.domain {
        return Ok((domain, warnings));
    }
    if let Some((u, v)) = surface.natural_domain() {
        if u[0].is_finite() && u[1].is_finite() && v[0].is_finite() && v[1].is_finite() {
            return Ok(((u, v), warnings));
        }
    }
    match surface {
        Surface::Plane(_) => {
            warnings.push(
                "平面参数域无界：默认输出 [-1,1]×[-1,1] 方形面片；可用 SurfaceOffsetOptions::domain 指定"
                    .to_string(),
            );
            Ok((([-1.0, 1.0], [-1.0, 1.0]), warnings))
        }
        Surface::Cylinder(_) => {
            warnings.push(
                "圆柱 v（轴向）无界：默认输出 u∈[0,2π]、v∈[0,1] 的柱面片；可用 SurfaceOffsetOptions::domain 指定"
                    .to_string(),
            );
            Ok((([0.0, TAU], [0.0, 1.0]), warnings))
        }
        Surface::Cone(_) => {
            warnings.push(
                "圆锥 v（轴向）无界：默认输出单叶 u∈[0,2π]、v∈[0,1] 的锥面片；负 v 表示另一叶，显式拒绝"
                    .to_string(),
            );
            Ok((([0.0, TAU], [0.0, 1.0]), warnings))
        }
        _ => Err(OpsError::new(
            "offset.domain",
            format!(
                "曲面 {} 的参数域在至少一个方向无界，曲面 offset 需要显式 SurfaceOffsetOptions::domain",
                surface.kind()
            ),
        )),
    }
}

fn unit_vector(vector: Vec3, code: &'static str) -> OpsResult<Vec3> {
    vector
        .normalized()
        .ok_or_else(|| OpsError::new(code, "曲面轴/法向退化（长度为 0）"))
}

fn offset_plane(plane: &PlaneSurface, distance: f64) -> OpsResult<Surface> {
    let normal = unit_vector(plane.normal, "offset.plane")?;
    Ok(Surface::Plane(PlaneSurface {
        origin: plane.origin + normal * distance,
        normal: plane.normal,
        x_axis: plane.x_axis,
    }))
}

fn offset_cylinder(cylinder: &CylinderSurface, distance: f64) -> OpsResult<Surface> {
    let radius = cylinder.radius + distance;
    if !radius.is_finite() || radius <= 0.0 {
        return Err(OpsError::new(
            "offset.radius",
            format!(
                "圆柱向内偏移后半径退化为 {radius}（原半径 {}，距离 {distance}）",
                cylinder.radius
            ),
        ));
    }
    Ok(Surface::Cylinder(CylinderSurface {
        radius,
        ..cylinder.clone()
    }))
}

fn offset_sphere(sphere: &SphereSurface, distance: f64) -> OpsResult<Surface> {
    let radius = sphere.radius + distance;
    if !radius.is_finite() || radius <= 0.0 {
        return Err(OpsError::new(
            "offset.radius",
            format!(
                "球面向内偏移后半径退化为 {radius}（原半径 {}，距离 {distance}）",
                sphere.radius
            ),
        ));
    }
    Ok(Surface::Sphere(SphereSurface {
        radius,
        ..sphere.clone()
    }))
}

fn offset_torus(torus: &TorusSurface, distance: f64) -> OpsResult<Surface> {
    let minor = torus.minor_radius + distance;
    if !minor.is_finite() || minor <= 0.0 {
        return Err(OpsError::new(
            "offset.radius",
            format!(
                "圆环管半径偏移后退化为 {minor}（原管半径 {}，距离 {distance}）",
                torus.minor_radius
            ),
        ));
    }
    if minor >= torus.major_radius {
        return Err(OpsError::new(
            "offset.self-intersection",
            format!(
                "圆环管半径偏移到 {minor} ≥ 主半径 {}，结果自交（spindle/horn torus）",
                torus.major_radius
            ),
        ));
    }
    Ok(Surface::Torus(TorusSurface {
        minor_radius: minor,
        ..torus.clone()
    }))
}

fn offset_cone(
    cone: &ConeSurface,
    distance: f64,
    domain: ([f64; 2], [f64; 2]),
) -> OpsResult<(Surface, f64)> {
    let half_angle = cone.half_angle;
    if !half_angle.is_finite() || half_angle <= 0.0 || half_angle >= FRAC_PI_2 {
        return Err(OpsError::new(
            "offset.cone",
            format!("圆锥半顶角必须在 (0, π/2) 内，实际 {half_angle}"),
        ));
    }
    if domain.1[0] < -1e-9 {
        return Err(OpsError::new(
            "offset.cone-nappe",
            "圆锥 offset 只支持单叶（v ≥ 0）；参数域跨到负 v 的另一叶时请拆分曲面",
        ));
    }
    let sine = half_angle.sin();
    if sine <= 1e-12 {
        return Err(OpsError::new(
            "offset.cone",
            "圆锥半顶角过小（sin 半角 ≈ 0），法向 offset 退化",
        ));
    }
    let axis = unit_vector(cone.axis, "offset.cone")?;
    // 锥面沿外法向偏移 d：同半顶角、顶点沿 -axis 平移 d/sin(α)，且 v 参数
    // 整体平移 d·cos²α/sin(α)（法向的轴向分量改变了 v 的零点）。
    let apex = cone.apex - axis * (distance / sine);
    if !apex.is_finite() {
        return Err(OpsError::new("offset.cone", "圆锥偏移后顶点坐标非有限"));
    }
    let shift = distance * half_angle.cos() * half_angle.cos() / sine;
    if !shift.is_finite() {
        return Err(OpsError::new("offset.cone", "圆锥偏移后的参数平移量非有限"));
    }
    // 向内偏移超过该窗口的最小半径 → 参数平移把 v 推过顶点，锥面折叠（另一叶）。
    let minimum_v = domain.1[0] + shift;
    let scale = domain.1[1].abs().max(domain.1[0].abs()).max(1.0);
    if minimum_v <= 1e-12 * scale {
        return Err(OpsError::new(
            "offset.self-intersection",
            format!(
                "圆锥向内偏移 {distance} 后 v 平移 {shift}，窗口最小 v 变为 {minimum_v}（≤0，越过顶点/另一叶），拒绝输出折叠面"
            ),
        ));
    }
    Ok((
        Surface::Cone(ConeSurface {
            apex,
            ..cone.clone()
        }),
        shift,
    ))
}

/// 一般曲面：采样法向 → 偏移点 → 张量积 B 样条拟合并报告最大偏差。
fn offset_general_surface(
    surface: &Surface,
    distance: f64,
    domain: ([f64; 2], [f64; 2]),
    options: &SurfaceOffsetOptions,
) -> OpsResult<(Surface, f64)> {
    let (u_range, v_range) = domain;
    let samples_u = options.samples_u.max(4);
    let samples_v = options.samples_v.max(4);
    let u_parameters: Vec<f64> = (0..samples_u)
        .map(|index| u_range[0] + (u_range[1] - u_range[0]) * index as f64 / (samples_u - 1) as f64)
        .collect();
    let v_parameters: Vec<f64> = (0..samples_v)
        .map(|index| v_range[0] + (v_range[1] - v_range[0]) * index as f64 / (samples_v - 1) as f64)
        .collect();

    let mut offset_points = Vec::with_capacity(samples_u);
    let mut normals = Vec::with_capacity(samples_u);
    for u in &u_parameters {
        let mut row = Vec::with_capacity(samples_v);
        let mut normal_row = Vec::with_capacity(samples_v);
        for v in &v_parameters {
            let (point, normal) = offset_point_and_normal(surface, *u, *v, distance)?;
            row.push(point);
            normal_row.push(normal);
        }
        offset_points.push(row);
        normals.push(normal_row);
    }

    detect_offset_fold(surface, distance, &u_parameters, &v_parameters, &normals)?;

    let fitted = fit_offset_nurbs(
        &offset_points,
        &u_parameters,
        &v_parameters,
        options.fit_degree,
    )?;
    let max_error = offset_fit_max_error(surface, distance, &fitted, domain, options.tolerance)?;
    Ok((Surface::Nurbs(fitted), max_error))
}

fn offset_point_and_normal(
    surface: &Surface,
    u: f64,
    v: f64,
    distance: f64,
) -> OpsResult<(Point3, Vec3)> {
    let partials = surface_derivatives(surface, u, v)?;
    let normal = partials.du.cross(partials.dv);
    let length = normal.length();
    let scale = partials.du.length().max(partials.dv.length()).max(1.0);
    if !length.is_finite() || length <= 1e-12 * scale * scale {
        return Err(OpsError::new(
            "offset.degenerate",
            format!(
                "曲面 {} 在参数 ({u}, {v}) 处法向退化（|S_u×S_v| = {length}），无法定义 offset",
                surface.kind()
            ),
        ));
    }
    let unit = normal / length;
    Ok((partials.point + unit * distance, unit))
}

/// 偏移曲面在参数网格上折叠（曲率半径不足）→ 显式自交错误。
///
/// 平行曲面在对应参数点的单位法向不变（`P_u, P_v ⟂ n`），所以只要用偏移点的
/// 差分叉积与原始法向点积 <= 0，就说明参数化 Jacobian 变号、曲面已经折叠。
fn detect_offset_fold(
    surface: &Surface,
    distance: f64,
    u_parameters: &[f64],
    v_parameters: &[f64],
    normals: &[Vec<Vec3>],
) -> OpsResult<()> {
    let samples_u = u_parameters.len();
    let samples_v = v_parameters.len();
    let u_span = u_parameters[samples_u - 1] - u_parameters[0];
    let v_span = v_parameters[samples_v - 1] - v_parameters[0];
    let u_step = u_span / (samples_u - 1).max(1) as f64 * 0.5;
    let v_step = v_span / (samples_v - 1).max(1) as f64 * 0.5;
    if u_step <= 0.0 || v_step <= 0.0 {
        return Ok(());
    }
    for index_u in 0..samples_u {
        for index_v in 0..samples_v {
            let u = u_parameters[index_u];
            let v = v_parameters[index_v];
            let (u_a, u_b) = if index_u == 0 {
                (u, u + u_step)
            } else {
                (u - u_step, u)
            };
            let (v_a, v_b) = if index_v == 0 {
                (v, v + v_step)
            } else {
                (v - v_step, v)
            };
            let (point_ua, _) = offset_point_and_normal(surface, u_a, v, distance)?;
            let (point_ub, _) = offset_point_and_normal(surface, u_b, v, distance)?;
            let (point_va, _) = offset_point_and_normal(surface, u, v_a, distance)?;
            let (point_vb, _) = offset_point_and_normal(surface, u, v_b, distance)?;
            let tangent_u = point_ub - point_ua;
            let tangent_v = point_vb - point_va;
            let cross = tangent_u.cross(tangent_v);
            let reference = normals[index_u][index_v];
            if cross.dot(reference) <= 0.0 {
                return Err(OpsError::new(
                    "offset.self-intersection",
                    format!(
                        "曲面 offset 在参数 ({u}, {v}) 附近折叠（偏移距离 {distance} 超过局部曲率半径），拒绝输出自交面"
                    ),
                ));
            }
        }
    }
    Ok(())
}

/// 张量积 B 样条插值：先按 u 插值每一列，再按 v 插值中间控制点。
fn fit_offset_nurbs(
    points: &[Vec<Point3>],
    u_parameters: &[f64],
    v_parameters: &[f64],
    fit_degree: usize,
) -> OpsResult<NurbsSurface> {
    let samples_u = points.len();
    let samples_v = points.first().map_or(0, Vec::len);
    if samples_u < 2 || samples_v < 2 || points.iter().any(|row| row.len() != samples_v) {
        return Err(OpsError::new(
            "offset.fit",
            "曲面拟合点网格非法（不是至少 2×2 的矩形网格）",
        ));
    }
    if u_parameters.len() != samples_u || v_parameters.len() != samples_v {
        return Err(OpsError::new(
            "offset.fit",
            "曲面拟合参数数与采样点数不一致",
        ));
    }
    let degree_u = fit_degree.clamp(1, samples_u - 1);
    let degree_v = fit_degree.clamp(1, samples_v - 1);

    // 1) 每一列（固定 v）沿 u 插值。
    let mut knots_u: Option<Vec<f64>> = None;
    let mut intermediate: Vec<Vec<Point3>> = Vec::with_capacity(samples_u);
    for _ in 0..samples_u {
        intermediate.push(Vec::with_capacity(samples_v));
    }
    let columns: Vec<Vec<Point3>> = (0..samples_v)
        .map(|index_v| points.iter().map(|row| row[index_v]).collect())
        .collect();
    for column in columns {
        let (knots, control) = interpolate_bspline(&column, u_parameters, degree_u)?;
        match &knots_u {
            None => knots_u = Some(knots),
            Some(existing) if existing == &knots => {}
            Some(_) => {
                return Err(OpsError::new(
                    "offset.fit",
                    "u 方向插值得到了不同的结点向量（内部错误）",
                ))
            }
        }
        for index_u in 0..samples_u {
            intermediate[index_u].push(control[index_u]);
        }
    }
    let knots_u = knots_u.ok_or_else(|| OpsError::new("offset.fit", "u 方向插值没有结果"))?;

    // 2) 每个中间控制点行沿 v 插值。
    let mut knots_v: Option<Vec<f64>> = None;
    let mut control_points: Vec<Vec<Point3>> = Vec::with_capacity(samples_u);
    for row in &intermediate {
        let (knots, control) = interpolate_bspline(row, v_parameters, degree_v)?;
        match &knots_v {
            None => knots_v = Some(knots),
            Some(existing) if existing == &knots => {}
            Some(_) => {
                return Err(OpsError::new(
                    "offset.fit",
                    "v 方向插值得到了不同的结点向量（内部错误）",
                ))
            }
        }
        control_points.push(control);
    }
    let knots_v = knots_v.ok_or_else(|| OpsError::new("offset.fit", "v 方向插值没有结果"))?;

    Ok(NurbsSurface {
        degree_u,
        degree_v,
        knots_u,
        knots_v,
        control_points,
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    })
}

/// 全局 B 样条插值（clamped、平均结点、实际参数轴）。
fn interpolate_bspline(
    points: &[Point3],
    parameters: &[f64],
    degree: usize,
) -> OpsResult<(Vec<f64>, Vec<Point3>)> {
    let count = points.len();
    if count < 2 || parameters.len() != count {
        return Err(OpsError::new(
            "offset.fit",
            "B 样条插值点数/参数数非法（至少 2 个且一一对应）",
        ));
    }
    if parameters.windows(2).any(|pair| pair[1] <= pair[0]) {
        return Err(OpsError::new("offset.fit", "B 样条插值参数必须严格递增"));
    }
    let degree = degree.clamp(1, count - 1);
    let mut knots = Vec::with_capacity(count + degree + 1);
    for _ in 0..=degree {
        knots.push(parameters[0]);
    }
    let interior = count.saturating_sub(degree + 1);
    for index in 1..=interior {
        let average: f64 = parameters[index..(index + degree)].iter().sum::<f64>() / degree as f64;
        knots.push(average);
    }
    for _ in 0..=degree {
        knots.push(parameters[count - 1]);
    }
    if knots.len() != count + degree + 1 {
        return Err(OpsError::new(
            "offset.fit",
            format!(
                "B 样条结点数 {} 与控制点数 {count} / 次数 {degree} 不匹配",
                knots.len()
            ),
        ));
    }
    let last = count - 1;
    let mut matrix = vec![vec![0.0_f64; count]; count];
    for (row, parameter) in parameters.iter().enumerate() {
        let span = find_span(last, degree, *parameter, &knots);
        let basis = basis_functions(span, *parameter, degree, &knots);
        for (offset, value) in basis.iter().enumerate() {
            matrix[row][span - degree + offset] += *value;
        }
    }
    let rhs: Vec<[f64; 3]> = points.iter().map(|point| point.to_array()).collect();
    let solution = solve_linear_system(matrix, &rhs)?;
    let control_points: Vec<Point3> = solution
        .iter()
        .map(|value| Point3::new(value[0], value[1], value[2]))
        .collect();
    Ok((knots, control_points))
}

/// 在更密的参数网格上估计拟合最大偏差。
fn offset_fit_max_error(
    surface: &Surface,
    distance: f64,
    fitted: &NurbsSurface,
    domain: ([f64; 2], [f64; 2]),
    tolerance: f64,
) -> OpsResult<f64> {
    let fitted = Surface::Nurbs(fitted.clone());
    let check_u = 2usize * 17 + 1;
    let check_v = 2usize * 17 + 1;
    let (u_range, v_range) = domain;
    let mut maximum = 0.0_f64;
    for index_u in 0..check_u {
        let u = u_range[0] + (u_range[1] - u_range[0]) * index_u as f64 / (check_u - 1) as f64;
        for index_v in 0..check_v {
            let v = v_range[0] + (v_range[1] - v_range[0]) * index_v as f64 / (check_v - 1) as f64;
            let (exact, _) = offset_point_and_normal(surface, u, v, distance)?;
            let fitted_point = evaluate_surface(&fitted, u, v)?;
            let error = fitted_point.distance_to(exact);
            if !error.is_finite() {
                return Err(OpsError::new(
                    "offset.fit",
                    format!("拟合误差在参数 ({u}, {v}) 处非有限"),
                ));
            }
            maximum = maximum.max(error);
        }
    }
    let _ = tolerance;
    Ok(maximum)
}

/// 单面开放 Brep：4 条边界 trim（UV 直线 + 3D 折线），自然域显式记录。
fn build_surface_patch_brep(
    surface: &Surface,
    domain: ([f64; 2], [f64; 2]),
    tolerance: f64,
) -> OpsResult<Brep> {
    let (u_range, v_range) = domain;
    if !u_range[0].is_finite()
        || !u_range[1].is_finite()
        || !v_range[0].is_finite()
        || !v_range[1].is_finite()
        || u_range[0] >= u_range[1]
        || v_range[0] >= v_range[1]
    {
        return Err(OpsError::new(
            "offset.domain",
            format!("输出面参数域非法：u={u_range:?}, v={v_range:?}"),
        ));
    }
    let evaluate = |u: f64, v: f64| -> OpsResult<Point3> {
        let point = evaluate_surface(surface, u, v)?;
        if !point.is_finite() {
            return Err(OpsError::new(
                "offset.output",
                format!("offset 曲面在参数 ({u}, {v}) 处给出非有限点"),
            ));
        }
        Ok(point)
    };
    let corner_00 = evaluate(u_range[0], v_range[0])?;
    let corner_10 = evaluate(u_range[1], v_range[0])?;
    let corner_11 = evaluate(u_range[1], v_range[1])?;
    let corner_01 = evaluate(u_range[0], v_range[1])?;

    let side_curve = |from: (f64, f64), to: (f64, f64)| -> OpsResult<Curve> {
        const SIDE_SAMPLES: usize = 64;
        let mut points = Vec::with_capacity(SIDE_SAMPLES + 1);
        for index in 0..=SIDE_SAMPLES {
            let fraction = index as f64 / SIDE_SAMPLES as f64;
            let u = from.0 + (to.0 - from.0) * fraction;
            let v = from.1 + (to.1 - from.1) * fraction;
            points.push(evaluate(u, v)?);
        }
        Ok(Curve::Polyline(PolylineCurve {
            reversed: false,
            points,
            closed: false,
        }))
    };
    let bottom = side_curve((u_range[0], v_range[0]), (u_range[1], v_range[0]))?;
    let right = side_curve((u_range[1], v_range[0]), (u_range[1], v_range[1]))?;
    let top = side_curve((u_range[1], v_range[1]), (u_range[0], v_range[1]))?;
    let left = side_curve((u_range[0], v_range[1]), (u_range[0], v_range[0]))?;

    let mut builder = crate::construct::Builder::new();
    let surface_index = builder.add_surface(surface.clone());
    let vertex_00 = builder.add_vertex(corner_00);
    let vertex_10 = builder.add_vertex(corner_10);
    let vertex_11 = builder.add_vertex(corner_11);
    let vertex_01 = builder.add_vertex(corner_01);

    let bottom_curve = builder.add_curve(bottom);
    let bottom_edge = builder.add_edge(bottom_curve, vertex_00, vertex_10);
    let right_curve = builder.add_curve(right);
    let right_edge = builder.add_edge(right_curve, vertex_10, vertex_11);
    let top_curve = builder.add_curve(top);
    let top_edge = builder.add_edge(top_curve, vertex_11, vertex_01);
    let left_curve = builder.add_curve(left);
    let left_edge = builder.add_edge(left_curve, vertex_01, vertex_00);

    let bottom_uv = builder.add_curve(crate::construct::uv_line(
        [u_range[0], v_range[0]],
        [u_range[1], v_range[0]],
    ));
    let right_uv = builder.add_curve(crate::construct::uv_line(
        [u_range[1], v_range[0]],
        [u_range[1], v_range[1]],
    ));
    let top_uv = builder.add_curve(crate::construct::uv_line(
        [u_range[1], v_range[1]],
        [u_range[0], v_range[1]],
    ));
    let left_uv = builder.add_curve(crate::construct::uv_line(
        [u_range[0], v_range[1]],
        [u_range[0], v_range[0]],
    ));
    let trims = vec![
        builder.add_trim(bottom_uv, bottom_edge, false),
        builder.add_trim(right_uv, right_edge, false),
        builder.add_trim(top_uv, top_edge, false),
        builder.add_trim(left_uv, left_edge, false),
    ];
    let loop_index = builder.add_loop(geom_core::brep::LoopKind::Outer, trims);
    let face = builder.add_face(surface_index, vec![loop_index]);
    builder.set_natural_domain(face, geom_core::brep::NaturalDomain::new(u_range, v_range));
    let brep = builder.finish();
    crate::construct::validate_constructed(&brep, "offset")?;
    let _ = tolerance;
    Ok(brep)
}

/* ───────────────────────── 长度/面积 ───────────────────────── */

fn curve_length(curve: &Curve) -> OpsResult<f64> {
    match curve {
        Curve::Line(line) => Ok(line.start.distance_to(line.end)),
        Curve::Arc(arc) => {
            let sweep = (arc.end_angle - arc.start_angle).abs();
            Ok(arc.radius * sweep)
        }
        Curve::Ellipse(ellipse) => Ok(ellipse_ops::arc_length(ellipse, 1e-10)?),
        Curve::Polyline(polyline) => {
            let points = crate::construct::polyline_points(polyline);
            Ok(points
                .windows(2)
                .map(|pair| pair[0].distance_to(pair[1]))
                .sum())
        }
        Curve::PolyCurve(polycurve) => Ok(polycurve_ops::arc_length(polycurve, 1e-10)?),
        Curve::Nurbs(nurbs) => Ok(arc_length(nurbs, 1e-10)?),
    }
}

/// 闭合平面曲线围成的面积；非闭合返回 `None`。
fn enclosed_area(curve: &Curve, plane: &PlaneBasis) -> Option<f64> {
    match curve {
        Curve::Line(_) => None,
        Curve::Arc(arc) => {
            let sweep = (arc.end_angle - arc.start_angle).abs();
            if (sweep - std::f64::consts::TAU).abs() <= 1e-9 {
                Some(std::f64::consts::PI * arc.radius * arc.radius)
            } else {
                None
            }
        }
        Curve::Ellipse(ellipse) => {
            let sweep = (ellipse.end_angle - ellipse.start_angle).abs();
            if (sweep - std::f64::consts::TAU).abs() <= 1e-9 {
                Some(std::f64::consts::PI * ellipse.major_radius * ellipse.minor_radius)
            } else {
                None
            }
        }
        Curve::Polyline(polyline) => {
            if !polyline.closed {
                return None;
            }
            let points = crate::construct::polyline_points(polyline);
            let uv: Vec<Uv> = points.iter().map(|point| plane.project(*point)).collect();
            Some(crate::uv::signed_area(&uv).abs())
        }
        Curve::PolyCurve(polycurve) => {
            if !polycurve.closed {
                return None;
            }
            let samples = sample_curve_points(curve, (plane.scale * 1e-5).max(1e-10)).ok()?;
            if samples.len() < 3 {
                return None;
            }
            let uv: Vec<Uv> = samples.iter().map(|point| plane.project(*point)).collect();
            Some(crate::uv::signed_area(&uv).abs())
        }
        Curve::Nurbs(_) => {
            let samples = sample_curve_points(curve, (plane.scale * 1e-5).max(1e-10)).ok()?;
            if samples.len() < 3 {
                return None;
            }
            let first = samples[0];
            let last = *samples.last().unwrap();
            if first.distance_to(last) > plane.scale * 1e-6 {
                return None;
            }
            let uv: Vec<Uv> = samples.iter().map(|point| plane.project(*point)).collect();
            Some(crate::uv::signed_area(&uv).abs())
        }
    }
}
