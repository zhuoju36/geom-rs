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

use geom_core::curve::{ArcCurve, Curve, EllipseCurve, LineCurve, PolyCurve, PolylineCurve};
use geom_core::math::{Point3, Vec3};
use geom_nurbs::{
    any_domain, arc_length, ellipse as ellipse_ops, evaluate_any, polycurve as polycurve_ops,
    tangent_any,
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
