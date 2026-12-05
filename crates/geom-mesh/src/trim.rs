//! 面参数域环提取、带孔三角化（耳切 + 桥接）、周期展开。
//!
//! 输入是 `geom_core::Brep` 的一张 face：每个 loop 的 trim 都要求有 2D
//! pcurve；按 loop 顺序把 pcurve 采样成参数点列，outer 环逆时针、inner 环
//! 顺时针，inner 环用「可见桥」并入 outer 后做耳切。

use std::cmp::Ordering;

use geom_core::curve::Curve;
use geom_core::{Brep, LoopKind, Point2, Surface};

use geom_nurbs::evaluate_surface;

/// 一张面的参数域三角化计划。
#[derive(Clone, Debug)]
pub(crate) struct ParamFace {
    pub surface: Surface,
    pub reversed: bool,
    /// 合并孔洞/桥接后的参数域多边形（含桥接重复点）。
    pub vertices: Vec<Point2>,
    pub triangles: Vec<[usize; 3]>,
    pub base_max_edge: f64,
}

impl ParamFace {
    pub fn bbox(&self) -> ([f64; 2], [f64; 2]) {
        let mut umin = f64::INFINITY;
        let mut umax = f64::NEG_INFINITY;
        let mut vmin = f64::INFINITY;
        let mut vmax = f64::NEG_INFINITY;
        for point in &self.vertices {
            umin = umin.min(point.x);
            umax = umax.max(point.x);
            vmin = vmin.min(point.y);
            vmax = vmax.max(point.y);
        }
        ([umin, umax], [vmin, vmax])
    }
}

/// 从 Brep 提取一张面的参数域三角化计划；不可处理时返回可读原因。
pub(crate) fn extract_face(
    brep: &Brep,
    face_index: usize,
    chord_tolerance: f64,
) -> Result<ParamFace, String> {
    let face = brep
        .faces
        .get(face_index)
        .ok_or_else(|| format!("faces[{face_index}] 越界"))?;
    let surface = brep
        .surfaces
        .get(face.surface)
        .ok_or_else(|| format!("faces[{face_index}].surface 索引 {} 越界", face.surface))?
        .clone();

    let mut outer: Option<Vec<Point2>> = None;
    let mut inner: Vec<Vec<Point2>> = Vec::new();
    for (position, loop_index) in face.loops.iter().enumerate() {
        let loop_ = brep.loops.get(*loop_index).ok_or_else(|| {
            format!("faces[{face_index}].loops[{position}] 索引 {loop_index} 越界")
        })?;
        let mut points: Vec<Point2> = Vec::new();
        for (trim_position, trim_index) in loop_.trims.iter().enumerate() {
            let trim = brep
                .trims
                .get(*trim_index)
                .ok_or_else(|| format!("loops 引用的 trim {trim_index} 越界"))?;
            let curve_index = trim.curve_2d.ok_or_else(|| {
                format!(
                    "face[{face_index}] loop[{position}] trim[{trim_position}] 缺 curve2d，M2-A 跳过"
                )
            })?;
            let curve = brep
                .curves
                .get(curve_index)
                .ok_or_else(|| format!("trim 的 curve2d 索引 {curve_index} 越界"))?;
            let mut samples = sample_trim_curve(curve, &surface, chord_tolerance)?;
            if curve.reversed() {
                samples.reverse();
            }
            for point in samples {
                push_unique(&mut points, point);
            }
        }
        if points.len() < 3 {
            return Err(format!(
                "face[{face_index}] loop[{position}] 采样后不足 3 个点"
            ));
        }
        // 不主动展开周期参数：3dm/ON 的 pcurve 已是连续参数化；一条 0→2π 的
        // 直参数线本身就表示整周（例如圆柱底圆），展开会把它错误压成一个点。
        if distance2(points[0], *points.last().unwrap()) <= 1e-9 {
            points.pop();
        }
        // 参数域共线点可以安全删除：曲面弯曲由全局细分在参数中点求值恢复，
        // 而 pcurve 在参数域就是直线，保留它们只会让耳切产生大量窄三角形。
        simplify_collinear(&mut points);
        if points.len() < 3 {
            return Err(format!(
                "face[{face_index}] loop[{position}] 去重后不足 3 个点"
            ));
        }
        let area = signed_area(&points);
        if area.abs() < 1e-14 {
            return Err(format!(
                "face[{face_index}] loop[{position}] 面积退化（{area}）"
            ));
        }
        match loop_.kind {
            LoopKind::Outer => {
                if area < 0.0 {
                    points.reverse();
                }
                if outer.replace(points).is_some() {
                    return Err(format!("face[{face_index}] 有多个 outer 环"));
                }
            }
            LoopKind::Inner => {
                if area > 0.0 {
                    points.reverse();
                }
                inner.push(points);
            }
        }
    }

    let mut outer = outer.ok_or_else(|| format!("face[{face_index}] 缺 outer 环"))?;
    // 孔洞必须在 outer 内部；否则桥接会生成自交多边形，直接跳过该面。
    for (index, hole) in inner.iter().enumerate() {
        if !point_in_polygon(hole[0], &outer) {
            return Err(format!(
                "face[{face_index}] inner 环 {index} 不在 outer 内，M2-A 跳过"
            ));
        }
    }
    for hole in &inner {
        bridge_hole(&mut outer, hole);
    }
    let (vertices, triangles) = ear_clip(&outer)
        .map_err(|message| format!("face[{face_index}] 参数域耳切失败：{message}"))?;
    let base_max_edge = triangles
        .iter()
        .map(|triangle| {
            let a = vertices[triangle[0]];
            let b = vertices[triangle[1]];
            let c = vertices[triangle[2]];
            distance2(a, b).max(distance2(b, c)).max(distance2(c, a))
        })
        .fold(0.0_f64, f64::max);

    Ok(ParamFace {
        surface,
        reversed: face.reversed,
        vertices,
        triangles,
        base_max_edge,
    })
}

/* ───────────────────────── pcurve 采样 ───────────────────────── */

fn sample_trim_curve(
    curve: &Curve,
    surface: &Surface,
    chord_tolerance: f64,
) -> Result<Vec<Point2>, String> {
    let domain = curve_domain_any(curve).ok_or_else(|| "2D pcurve 无法确定参数域".to_string())?;
    if !(domain[0].is_finite() && domain[1].is_finite()) || domain[0] >= domain[1] {
        return Err(format!(
            "2D pcurve 参数域非法：[{}, {}]",
            domain[0], domain[1]
        ));
    }
    let uv0 = curve_point_2d(curve, domain[0])?;
    let uv1 = curve_point_2d(curve, domain[1])?;
    let p0 = evaluate_surface(surface, uv0.x, uv0.y)
        .map_err(|error| format!("trim 起点曲面求值失败：{error}"))?;
    let p1 = evaluate_surface(surface, uv1.x, uv1.y)
        .map_err(|error| format!("trim 终点曲面求值失败：{error}"))?;
    let tolerance = chord_tolerance.max(1e-12);
    let mut points = vec![uv0];
    sample_segment(
        curve,
        surface,
        domain[0],
        p0,
        domain[1],
        uv1,
        p1,
        tolerance,
        0,
        &mut points,
    )?;
    Ok(points)
}

#[allow(clippy::too_many_arguments)]
fn sample_segment(
    curve: &Curve,
    surface: &Surface,
    start: f64,
    point_start: geom_core::Point3,
    end: f64,
    uv_end: Point2,
    point_end: geom_core::Point3,
    tolerance: f64,
    depth: usize,
    points: &mut Vec<Point2>,
) -> Result<(), String> {
    let middle = 0.5 * (start + end);
    let uv_middle = curve_point_2d(curve, middle)?;
    let point_middle = evaluate_surface(surface, uv_middle.x, uv_middle.y)
        .map_err(|error| format!("trim 中点曲面求值失败：{error}"))?;
    let chord_middle = point_start.lerp(point_end, 0.5);
    let deviation = point_middle.distance_to(chord_middle);
    if deviation <= tolerance || depth >= 20 || points.len() >= 1_000_000 {
        points.push(uv_end);
        return Ok(());
    }
    sample_segment(
        curve,
        surface,
        start,
        point_start,
        middle,
        uv_middle,
        point_middle,
        tolerance * 0.5,
        depth + 1,
        points,
    )?;
    sample_segment(
        curve,
        surface,
        middle,
        point_middle,
        end,
        uv_end,
        point_end,
        tolerance * 0.5,
        depth + 1,
        points,
    )?;
    Ok(())
}

fn curve_domain_any(curve: &Curve) -> Option<[f64; 2]> {
    match curve {
        Curve::Line(_) => Some([0.0, 1.0]),
        Curve::Arc(arc) => Some([arc.start_angle, arc.end_angle]),
        Curve::Polyline(_) => Some([0.0, 1.0]),
        Curve::Nurbs(nurbs) => geom_nurbs::curve_domain(nurbs).ok(),
    }
}

fn curve_point_2d(curve: &Curve, parameter: f64) -> Result<Point2, String> {
    match curve {
        Curve::Line(line) => {
            let t = parameter.clamp(0.0, 1.0);
            let point = line.start.lerp(line.end, t);
            Ok(Point2::new(point.x, point.y))
        }
        Curve::Arc(arc) => {
            let point = arc.point_at(parameter);
            Ok(Point2::new(point.x, point.y))
        }
        Curve::Polyline(polyline) => {
            if polyline.points.is_empty() {
                return Err("折线没有点".to_string());
            }
            if polyline.points.len() == 1 {
                return Ok(Point2::new(polyline.points[0].x, polyline.points[0].y));
            }
            let segments = polyline.points.len() - 1;
            let scaled = parameter.clamp(0.0, 1.0) * segments as f64;
            let index = (scaled.floor() as usize).min(segments - 1);
            let local = scaled - index as f64;
            let point = polyline.points[index].lerp(polyline.points[index + 1], local);
            Ok(Point2::new(point.x, point.y))
        }
        Curve::Nurbs(nurbs) => {
            let point = geom_nurbs::evaluate(nurbs, parameter)
                .map_err(|error| format!("2D pcurve 求值失败：{error}"))?;
            Ok(Point2::new(point.x, point.y))
        }
    }
}

/* ───────────────────────── 周期展开/环工具 ───────────────────────── */

/// 删除参数域上近似共线的中间点（保留角点）。
fn simplify_collinear(points: &mut Vec<Point2>) {
    if points.len() <= 3 {
        return;
    }
    let scale = points
        .iter()
        .map(|point| point.x.abs().max(point.y.abs()))
        .fold(1.0_f64, f64::max);
    let tolerance = 1e-10 * scale;
    let mut changed = true;
    while changed && points.len() > 3 {
        changed = false;
        let mut index = 0;
        while points.len() > 3 && index < points.len() {
            let count = points.len();
            let previous = points[(index + count - 1) % count];
            let current = points[index];
            let next = points[(index + 1) % count];
            let direction = sub(next, previous);
            let length = (direction.x * direction.x + direction.y * direction.y).sqrt();
            if length <= 1e-15 {
                points.remove(index);
                changed = true;
                continue;
            }
            let cross = cross2(sub(current, previous), direction) / length;
            if cross.abs() <= tolerance {
                points.remove(index);
                changed = true;
            } else {
                index += 1;
            }
        }
    }
}

fn push_unique(points: &mut Vec<Point2>, point: Point2) {
    if points
        .last()
        .map_or(true, |last| distance2(*last, point) > 1e-9)
    {
        points.push(point);
    }
}

fn distance2(a: Point2, b: Point2) -> f64 {
    let dx = a.x - b.x;
    let dy = a.y - b.y;
    (dx * dx + dy * dy).sqrt()
}

/// 有符号面积（逆时针为正）。
pub(crate) fn signed_area(points: &[Point2]) -> f64 {
    let mut area = 0.0;
    for index in 0..points.len() {
        let current = points[index];
        let next = points[(index + 1) % points.len()];
        area += current.x * next.y - next.x * current.y;
    }
    0.5 * area
}

/// 射线法点在多边形内（边界行为不保证，用于孔洞包含检查）。
pub(crate) fn point_in_polygon(point: Point2, polygon: &[Point2]) -> bool {
    let mut inside = false;
    let count = polygon.len();
    for index in 0..count {
        let a = polygon[index];
        let b = polygon[(index + 1) % count];
        if (a.y > point.y) != (b.y > point.y) {
            let x = a.x + (point.y - a.y) / (b.y - a.y) * (b.x - a.x);
            if point.x < x {
                inside = !inside;
            }
        }
    }
    inside
}

/* ───────────────────────── 孔洞桥接 + 耳切 ───────────────────────── */

fn bridge_hole(polygon: &mut Vec<Point2>, hole: &[Point2]) {
    // 选孔洞最右点作为桥接起点。
    let mut hole_index = 0;
    for (index, point) in hole.iter().enumerate() {
        if point.x > hole[hole_index].x
            || (point.x == hole[hole_index].x && point.y > hole[hole_index].y)
        {
            hole_index = index;
        }
    }
    let anchor = hole[hole_index];
    let mut order: Vec<usize> = (0..polygon.len()).collect();
    order.sort_by(|left, right| {
        distance2(polygon[*left], anchor)
            .partial_cmp(&distance2(polygon[*right], anchor))
            .unwrap_or(Ordering::Equal)
    });
    let mut chosen = order.first().copied().unwrap_or(0);
    for candidate in order {
        if bridge_visible(polygon, candidate, anchor, hole, hole_index) {
            chosen = candidate;
            break;
        }
    }
    let mut merged = Vec::with_capacity(polygon.len() + hole.len() + 2);
    merged.extend_from_slice(&polygon[..=chosen]);
    merged.extend_from_slice(&hole[hole_index..]);
    merged.extend_from_slice(&hole[..=hole_index]);
    merged.push(polygon[chosen]);
    merged.extend_from_slice(&polygon[chosen + 1..]);
    *polygon = merged;
}

fn bridge_visible(
    polygon: &[Point2],
    outer_index: usize,
    anchor: Point2,
    hole: &[Point2],
    hole_index: usize,
) -> bool {
    let target = polygon[outer_index];
    // 桥线不能穿过 outer 的边（排除与 target 相邻的两条边）。
    let count = polygon.len();
    for index in 0..count {
        let next = (index + 1) % count;
        if index == outer_index || next == outer_index {
            continue;
        }
        if segments_properly_intersect(anchor, target, polygon[index], polygon[next]) {
            return false;
        }
    }
    // 也不能穿过孔洞自身的边（排除与 anchor 相邻的两条边）。
    let hole_count = hole.len();
    for index in 0..hole_count {
        let next = (index + 1) % hole_count;
        if index == hole_index || next == hole_index {
            continue;
        }
        if segments_properly_intersect(anchor, target, hole[index], hole[next]) {
            return false;
        }
    }
    true
}

fn segments_properly_intersect(a: Point2, b: Point2, c: Point2, d: Point2) -> bool {
    let d1 = cross2(sub(c, a), sub(b, a));
    let d2 = cross2(sub(d, a), sub(b, a));
    let d3 = cross2(sub(a, c), sub(d, c));
    let d4 = cross2(sub(b, c), sub(d, c));
    (d1 * d2 < 0.0) && (d3 * d4 < 0.0)
}

fn cross2(a: Point2, b: Point2) -> f64 {
    a.x * b.y - a.y * b.x
}

fn sub(a: Point2, b: Point2) -> Point2 {
    Point2::new(a.x - b.x, a.y - b.y)
}

fn ear_clip(points: &[Point2]) -> Result<(Vec<Point2>, Vec<[usize; 3]>), String> {
    if points.len() < 3 {
        return Err(format!("多边形只有 {} 个点", points.len()));
    }
    let scale = points
        .iter()
        .map(|point| point.x.abs().max(point.y.abs()))
        .fold(1.0_f64, f64::max);
    let epsilon = 1e-13 * scale * scale;
    let mut remaining: Vec<usize> = (0..points.len()).collect();
    let mut triangles = Vec::with_capacity(points.len().saturating_sub(2));
    let mut guard = 0usize;
    let guard_limit = points.len() * points.len() * 4 + 64;
    while remaining.len() > 3 {
        guard += 1;
        if guard > guard_limit {
            return Err("耳切迭代次数超限".to_string());
        }
        let count = remaining.len();
        let mut clipped = false;
        for position in 0..count {
            let previous = remaining[(position + count - 1) % count];
            let current = remaining[position];
            let next = remaining[(position + 1) % count];
            let cross = cross2(
                sub(points[current], points[previous]),
                sub(points[next], points[current]),
            );
            if cross <= epsilon {
                continue;
            }
            let mut contains = false;
            for candidate in &remaining {
                if *candidate == previous || *candidate == current || *candidate == next {
                    continue;
                }
                if point_in_triangle(
                    points[*candidate],
                    points[previous],
                    points[current],
                    points[next],
                    epsilon,
                ) {
                    contains = true;
                    break;
                }
            }
            if contains {
                continue;
            }
            triangles.push([previous, current, next]);
            remaining.remove(position);
            clipped = true;
            break;
        }
        if clipped {
            continue;
        }
        // 没有耳朵：删掉共线/重复点后重试。
        let mut removed = false;
        for position in 0..count {
            let previous = remaining[(position + count - 1) % count];
            let current = remaining[position];
            let next = remaining[(position + 1) % count];
            let cross = cross2(
                sub(points[current], points[previous]),
                sub(points[next], points[current]),
            );
            if cross.abs() <= epsilon || distance2(points[current], points[next]) <= 1e-12 {
                remaining.remove(position);
                removed = true;
                break;
            }
        }
        if !removed {
            return Err(format!("耳切在剩余 {} 个点时卡住", remaining.len()));
        }
    }
    if remaining.len() == 3 {
        let triangle = [remaining[0], remaining[1], remaining[2]];
        let area = cross2(
            sub(points[triangle[1]], points[triangle[0]]),
            sub(points[triangle[2]], points[triangle[0]]),
        );
        if area.abs() > epsilon {
            triangles.push(triangle);
        }
    }
    // 统一成逆时针。
    for triangle in &mut triangles {
        let area = cross2(
            sub(points[triangle[1]], points[triangle[0]]),
            sub(points[triangle[2]], points[triangle[0]]),
        );
        if area < 0.0 {
            triangle.swap(1, 2);
        }
    }
    Ok((points.to_vec(), triangles))
}

fn point_in_triangle(point: Point2, a: Point2, b: Point2, c: Point2, epsilon: f64) -> bool {
    let d1 = cross2(sub(b, a), sub(point, a));
    let d2 = cross2(sub(c, b), sub(point, b));
    let d3 = cross2(sub(a, c), sub(point, c));
    d1 > epsilon && d2 > epsilon && d3 > epsilon
}
