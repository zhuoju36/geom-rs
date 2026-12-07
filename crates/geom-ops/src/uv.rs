//! 2D 参数平面（UV）基础：多边形几何、线段求交、三角形化。
//!
//! 约定：
//! - 点用 `[u, v]`；多边形点列**不重复首点**，按顺序闭合成环；
//! - 面积用有符号 shoelace（逆时针为正）；
//! - 本模块只处理二维数值，不理解曲面/拓扑；曲面求值在
//!   [`crate::surface_edit`] 里做。

use geom_core::math::Point3;

/// UV 点。
pub type Uv = [f64; 2];

pub fn sub(a: Uv, b: Uv) -> Uv {
    [a[0] - b[0], a[1] - b[1]]
}

pub fn cross(a: Uv, b: Uv) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

pub fn dot(a: Uv, b: Uv) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

pub fn norm(a: Uv) -> f64 {
    dot(a, a).sqrt()
}

pub fn distance(a: Uv, b: Uv) -> f64 {
    norm(sub(a, b))
}

pub fn lerp(a: Uv, b: Uv, t: f64) -> Uv {
    [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t]
}

/// 二维点 → 3D 点（`z = 0`，用于 2D pcurve 存储）。
pub fn uv_to_point3(point: Uv) -> Point3 {
    Point3::new(point[0], point[1], 0.0)
}

/// `point3` 的 `(x, y)` 作为 UV 点。
pub fn point3_to_uv(point: Point3) -> Uv {
    [point.x, point.y]
}

/// 多边形有符号面积（逆时针为正）。
pub fn signed_area(polygon: &[Uv]) -> f64 {
    if polygon.len() < 3 {
        return 0.0;
    }
    let mut total = 0.0;
    for index in 0..polygon.len() {
        let next = (index + 1) % polygon.len();
        total += cross(polygon[index], polygon[next]);
    }
    0.5 * total
}

/// 多边形面积（绝对值）。
pub fn polygon_area(polygon: &[Uv]) -> f64 {
    signed_area(polygon).abs()
}

/// 是否逆时针（面积为正）。
pub fn is_counter_clockwise(polygon: &[Uv]) -> bool {
    signed_area(polygon) > 0.0
}

/// 把多边形规整为逆时针（面积符号为负时就地反转）。
pub fn make_counter_clockwise(polygon: &mut [Uv]) {
    if signed_area(polygon) < 0.0 {
        polygon.reverse();
    }
}

/// 把多边形规整为顺时针（面积符号为正时就地反转）。
pub fn make_clockwise(polygon: &mut [Uv]) {
    if signed_area(polygon) > 0.0 {
        polygon.reverse();
    }
}

/// 包围盒 `([umin, vmin], [umax, vmax])`；空多边形返回 `None`。
pub fn bounding_box(polygon: &[Uv]) -> Option<(Uv, Uv)> {
    let first = *polygon.first()?;
    let mut minimum = first;
    let mut maximum = first;
    for point in polygon.iter().skip(1) {
        minimum[0] = minimum[0].min(point[0]);
        minimum[1] = minimum[1].min(point[1]);
        maximum[0] = maximum[0].max(point[0]);
        maximum[1] = maximum[1].max(point[1]);
    }
    Some((minimum, maximum))
}

/// 点到线段的最近距离。
pub fn distance_point_segment(point: Uv, start: Uv, end: Uv) -> f64 {
    let direction = sub(end, start);
    let length_squared = dot(direction, direction);
    if length_squared <= 0.0 {
        return distance(point, start);
    }
    let t = (dot(sub(point, start), direction) / length_squared).clamp(0.0, 1.0);
    distance(point, lerp(start, end, t))
}

/// 点是否在多边形内（射线法；落在边界上按“在内”处理）。
pub fn point_in_polygon(point: Uv, polygon: &[Uv]) -> bool {
    if polygon.len() < 3 {
        return false;
    }
    // 边界优先：避免射线法在边/顶点上的数值抖动。
    for index in 0..polygon.len() {
        let next = (index + 1) % polygon.len();
        if distance_point_segment(point, polygon[index], polygon[next]) <= 1e-12 {
            return true;
        }
    }
    let mut inside = false;
    let mut previous = polygon.len() - 1;
    for current in 0..polygon.len() {
        let a = polygon[current];
        let b = polygon[previous];
        if (a[1] > point[1]) != (b[1] > point[1]) {
            let x = (b[0] - a[0]) * (point[1] - a[1]) / (b[1] - a[1]) + a[0];
            if point[0] < x {
                inside = !inside;
            }
        }
        previous = current;
    }
    inside
}

/// 两条线段的交点。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SegmentCross {
    /// 线段 A 上的参数（`0 = a0`，`1 = a1`）。
    pub t: f64,
    /// 线段 B 上的参数（`0 = b0`，`1 = b1`）。
    pub s: f64,
    /// 交点。
    pub point: Uv,
}

/// 线段求交（含端点相交；平行/共线返回 `None`）。
///
/// `tolerance` 是 3D/UV 长度容差：交点落到线段外的距离超过它就不算相交。
pub fn segment_cross(a0: Uv, a1: Uv, b0: Uv, b1: Uv, tolerance: f64) -> Option<SegmentCross> {
    let r = sub(a1, a0);
    let s = sub(b1, b0);
    let r_length = norm(r);
    let s_length = norm(s);
    if r_length <= 0.0 || s_length <= 0.0 {
        return None;
    }
    let denominator = cross(r, s);
    // 相对判定平行：共线重叠不产生离散交点。
    if denominator.abs() <= 1e-14 * r_length * s_length {
        return None;
    }
    let offset = sub(b0, a0);
    let t = cross(offset, s) / denominator;
    let u = cross(offset, r) / denominator;
    let epsilon = (tolerance / r_length.max(s_length)).max(1e-12);
    if t < -epsilon || t > 1.0 + epsilon || u < -epsilon || u > 1.0 + epsilon {
        return None;
    }
    let t = t.clamp(0.0, 1.0);
    let u = u.clamp(0.0, 1.0);
    let point = lerp(a0, a1, t);
    // 端点数值保护：同时到两条线段足够近才接受。
    if distance_point_segment(point, a0, a1) > tolerance.max(1e-12)
        || distance_point_segment(point, b0, b1) > tolerance.max(1e-12)
    {
        return None;
    }
    Some(SegmentCross { t, s: u, point })
}

/// 两个多边形边界的最小距离（含顶点到对方边）；用于孔与外环的间隙判定。
pub fn polygon_boundary_distance(first: &[Uv], second: &[Uv]) -> f64 {
    if first.len() < 2 || second.len() < 2 {
        return f64::INFINITY;
    }
    let mut minimum = f64::INFINITY;
    for index in 0..first.len() {
        let a = first[index];
        let b = first[(index + 1) % first.len()];
        for other in 0..second.len() {
            let c = second[other];
            let d = second[(other + 1) % second.len()];
            for point in [a, b] {
                minimum = minimum.min(distance_point_segment(point, c, d));
            }
            for point in [c, d] {
                minimum = minimum.min(distance_point_segment(point, a, b));
            }
        }
    }
    minimum
}

/// 开放折线的共线简化：保留首末点，去掉对形状无贡献的中间共线点。
///
/// 与 [`clean_polygon`] 不同，这里不做首尾闭合假设（切割线是开放曲线）。
pub fn simplify_open_polyline(points: &[Uv], tolerance: f64) -> Vec<Uv> {
    // 去重只去掉真正重合的点：采样在 C0 拐点附近会收敛到很近但不同的点，
    // 用几何容差去重会把精确拐点吃掉，导致面积出现 ~1e-8 的偏差。
    let dedupe_tolerance = (tolerance * 1e-6).max(1e-15);
    let degenerate = (tolerance * 1e-9).max(1e-15);
    let deduped = dedupe_open_polyline(points, dedupe_tolerance);
    if deduped.len() <= 2 {
        return deduped;
    }
    let mut result: Vec<Uv> = Vec::with_capacity(deduped.len());
    result.push(deduped[0]);
    for index in 1..deduped.len() - 1 {
        let previous = deduped[index - 1];
        let current = deduped[index];
        let next = deduped[index + 1];
        let direction_a = sub(current, previous);
        let direction_b = sub(next, current);
        let length_a = norm(direction_a);
        let length_b = norm(direction_b);
        // 只跳过真正退化的段：用几何容差会把拐点旁的密集采样点连同拐点一起
        // 当成“太短”删掉（实测会让面积偏差 ~1e-8）。
        if length_a <= degenerate || length_b <= degenerate {
            continue;
        }
        let sine = cross(direction_a, direction_b) / (length_a * length_b);
        if sine.abs() > 1e-12 {
            result.push(current);
        }
    }
    result.push(*deduped.last().unwrap());
    result
}

/// 开放折线去重（保留最后一个点，不做首尾合并）。
pub fn dedupe_open_polyline(points: &[Uv], tolerance: f64) -> Vec<Uv> {
    let mut result: Vec<Uv> = Vec::with_capacity(points.len());
    for &point in points {
        if result
            .last()
            .map_or(true, |last| distance(*last, point) > tolerance)
        {
            result.push(point);
        }
    }
    result
}

/// 两个多边形边界是否有**真正穿越**（交点位于双方线段内部，端点接触不算）。
pub fn polygons_cross_transversally(first: &[Uv], second: &[Uv], tolerance: f64) -> bool {
    if first.len() < 2 || second.len() < 2 {
        return false;
    }
    let epsilon = 1e-9;
    for index in 0..first.len() {
        let a0 = first[index];
        let a1 = first[(index + 1) % first.len()];
        for other in 0..second.len() {
            let b0 = second[other];
            let b1 = second[(other + 1) % second.len()];
            if let Some(hit) = segment_cross(a0, a1, b0, b1, tolerance.max(1e-12)) {
                if hit.t > epsilon
                    && hit.t < 1.0 - epsilon
                    && hit.s > epsilon
                    && hit.s < 1.0 - epsilon
                {
                    return true;
                }
            }
        }
    }
    false
}

/// 两个多边形边界是否相交（含端点接触，容差内视为相交）。
pub fn polygons_intersect(first: &[Uv], second: &[Uv], tolerance: f64) -> bool {
    if first.len() < 2 || second.len() < 2 {
        return false;
    }
    for index in 0..first.len() {
        let a0 = first[index];
        let a1 = first[(index + 1) % first.len()];
        for other in 0..second.len() {
            let b0 = second[other];
            let b1 = second[(other + 1) % second.len()];
            if segment_cross(a0, a1, b0, b1, tolerance.max(1e-12)).is_some() {
                return true;
            }
        }
    }
    false
}

/// 去掉连续重复点（容差内），保留首点唯一性。
pub fn dedupe_polygon(polygon: &[Uv], tolerance: f64) -> Vec<Uv> {
    let mut result: Vec<Uv> = Vec::with_capacity(polygon.len());
    for &point in polygon {
        if result
            .last()
            .map_or(true, |last| distance(*last, point) > tolerance)
        {
            result.push(point);
        }
    }
    // 首尾重复时去掉尾点（多边形隐含闭合）。
    while result.len() > 1 && distance(result[0], *result.last().unwrap()) <= tolerance {
        result.pop();
    }
    result
}

/// 去掉连续共线点（中间点对面积/形状没有贡献）。
pub fn drop_collinear(polygon: &[Uv], tolerance: f64) -> Vec<Uv> {
    if polygon.len() < 3 {
        return polygon.to_vec();
    }
    let degenerate = (tolerance * 1e-9).max(1e-15);
    let mut result: Vec<Uv> = Vec::with_capacity(polygon.len());
    for index in 0..polygon.len() {
        let previous = polygon[(index + polygon.len() - 1) % polygon.len()];
        let current = polygon[index];
        let next = polygon[(index + 1) % polygon.len()];
        let direction_a = sub(current, previous);
        let direction_b = sub(next, current);
        let length_a = norm(direction_a);
        let length_b = norm(direction_b);
        // 只跳过真正退化的段：用几何容差会把拐点旁的密集采样点连同拐点一起
        // 当成“太短”删掉（实测会让面积偏差 ~1e-8）。
        if length_a <= degenerate || length_b <= degenerate {
            continue;
        }
        let sine = cross(direction_a, direction_b) / (length_a * length_b);
        if sine.abs() > 1e-12 {
            result.push(current);
        }
    }
    if result.len() < 3 {
        polygon.to_vec()
    } else {
        result
    }
}

/// 多边形“干净化”：去重 + 去共线；仍退化时返回去重结果。
pub fn clean_polygon(polygon: &[Uv], tolerance: f64) -> Vec<Uv> {
    let deduped = dedupe_polygon(polygon, tolerance);
    let cleaned = drop_collinear(&deduped, tolerance);
    if cleaned.len() >= 3 {
        cleaned
    } else {
        deduped
    }
}

/* ───────────────────────── 三角形化 ───────────────────────── */

fn point_in_triangle(point: Uv, a: Uv, b: Uv, c: Uv, tolerance: f64) -> bool {
    let area = cross(sub(b, a), sub(c, a));
    if area.abs() <= tolerance {
        return false;
    }
    let d1 = cross(sub(b, a), sub(point, a)) / area;
    let d2 = cross(sub(c, b), sub(point, b)) / area;
    let d3 = cross(sub(a, c), sub(point, c)) / area;
    // 允许边界（耳切时共线点不应算“在内”，用严格正/负）。
    d1 > -1e-12 && d2 > -1e-12 && d3 > -1e-12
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

/// 面积质心扇形三角化（只用于覆盖度被破坏时的兜底）。
///
/// 接受条件是「多边形关于质心星形」：质心在环内、每个三角形与环同向、
/// 三角形面积和等于环面积。任一不满足返回 `None`，调用方据此保留原结果。
fn fan_triangulate(points: &[Uv]) -> Option<Vec<[Uv; 3]>> {
    let signed = signed_area(points);
    if signed.abs() <= 1e-16 {
        return None;
    }
    let center = polygon_area_centroid(points)?;
    if !point_in_polygon(center, points) {
        return None;
    }
    let mut triangles: Vec<[Uv; 3]> = Vec::with_capacity(points.len());
    let mut sum = 0.0;
    for index in 0..points.len() {
        let next = (index + 1) % points.len();
        let triangle = [center, points[index], points[next]];
        let area = signed_area(&triangle);
        if area.abs() <= 1e-18 {
            continue;
        }
        if area * signed <= 0.0 {
            return None;
        }
        sum += area;
        triangles.push(triangle);
    }
    if (sum - signed).abs() <= signed.abs() * 1e-9 + 1e-18 {
        Some(triangles)
    } else {
        None
    }
}

/// 简单多边形耳切三角形化。
///
/// 输入可以是非凸的；内部会规整为逆时针并去重/去共线。退化输入（面积过小）
/// 返回空表，调用方据此报错。
///
/// 耳切在近共线环上可能找不到可切耳而提前放弃，返回覆盖不足的残片；这里用
/// 覆盖度不变量兜底：只有三角形面积和与环面积不符时才改用质心扇形，
/// 正常场合的返回值与纯耳切逐位相同。
pub fn triangulate(polygon: &[Uv], tolerance: f64) -> Vec<[Uv; 3]> {
    let mut points = clean_polygon(polygon, tolerance);
    if points.len() < 3 {
        return Vec::new();
    }
    make_counter_clockwise(&mut points);
    if signed_area(&points) <= tolerance * tolerance {
        return Vec::new();
    }
    let mut indices: Vec<usize> = (0..points.len()).collect();
    let mut triangles = Vec::with_capacity(points.len().saturating_sub(2));
    let mut guard = 0;
    while indices.len() > 3 {
        guard += 1;
        if guard > indices.len() * indices.len() + 16 {
            // 数值退化兜底：扇形切分（可能重叠，但不死循环）。
            break;
        }
        let count = indices.len();
        let mut clipped = false;
        for position in 0..count {
            let previous = indices[(position + count - 1) % count];
            let current = indices[position];
            let next = indices[(position + 1) % count];
            let a = points[previous];
            let b = points[current];
            let c = points[next];
            let turn = cross(sub(b, a), sub(c, b));
            if turn <= 0.0 {
                continue;
            }
            // 耳内不能包含其他顶点。
            let mut contains = false;
            for &other in &indices {
                if other == previous || other == current || other == next {
                    continue;
                }
                if point_in_triangle(points[other], a, b, c, 1e-18) {
                    contains = true;
                    break;
                }
            }
            if contains {
                continue;
            }
            triangles.push([a, b, c]);
            indices.remove(position);
            clipped = true;
            break;
        }
        if !clipped {
            break;
        }
    }
    if indices.len() == 3 {
        triangles.push([points[indices[0]], points[indices[1]], points[indices[2]]]);
    }
    // 覆盖度不变量：耳切提前 break 时三角化面积会明显小于环面积。
    // 只有覆盖度被破坏才换质心扇形，覆盖正常时返回值与纯耳切逐位相同。
    let target = signed_area(&points).abs();
    let produced: f64 = triangles.iter().map(|t| signed_area(t).abs()).sum();
    let covered = target > 0.0 && (produced - target).abs() <= target * 1e-9 + 1e-18;
    if !covered {
        if let Some(fan) = fan_triangulate(&points) {
            return fan;
        }
    }
    triangles
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square() -> Vec<Uv> {
        vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]
    }

    #[test]
    fn signed_area_and_orientation() {
        assert_eq!(signed_area(&square()), 1.0);
        let mut reversed = square();
        reversed.reverse();
        assert_eq!(signed_area(&reversed), -1.0);
        assert!(is_counter_clockwise(&square()));
    }

    #[test]
    fn point_in_polygon_handles_inside_boundary_outside() {
        let polygon = square();
        assert!(point_in_polygon([0.5, 0.5], &polygon));
        assert!(point_in_polygon([0.0, 0.5], &polygon));
        assert!(!point_in_polygon([1.5, 0.5], &polygon));
    }

    #[test]
    fn segment_cross_basic_cases() {
        let hit =
            segment_cross([0.0, 0.0], [2.0, 0.0], [1.0, -1.0], [1.0, 1.0], 1e-12).expect("应相交");
        assert!((hit.t - 0.5).abs() < 1e-15);
        assert!((hit.s - 0.5).abs() < 1e-15);
        assert_eq!(hit.point, [1.0, 0.0]);
        // 平行。
        assert!(segment_cross([0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0], 1e-12).is_none());
        // 不相交。
        assert!(segment_cross([0.0, 0.0], [1.0, 0.0], [2.0, -1.0], [2.0, 1.0], 1e-12).is_none());
    }

    #[test]
    fn triangulate_convex_and_concave() {
        let convex = triangulate(&square(), 1e-12);
        assert_eq!(convex.len(), 2);
        let total: f64 = convex.iter().map(|triangle| polygon_area(triangle)).sum();
        assert!((total - 1.0).abs() < 1e-15);

        // L 形（非凸）。
        let l_shape = vec![
            [0.0, 0.0],
            [2.0, 0.0],
            [2.0, 1.0],
            [1.0, 1.0],
            [1.0, 2.0],
            [0.0, 2.0],
        ];
        let triangles = triangulate(&l_shape, 1e-12);
        assert_eq!(triangles.len(), 4);
        let total: f64 = triangles
            .iter()
            .map(|triangle| polygon_area(triangle))
            .sum();
        assert!((total - 3.0).abs() < 1e-15);
    }

    #[test]
    fn orientation_helpers_flip_only_when_needed() {
        let mut polygon = square();
        make_counter_clockwise(&mut polygon);
        assert_eq!(polygon, square(), "已逆时针不应被改动");
        make_clockwise(&mut polygon);
        assert!(signed_area(&polygon) < 0.0);
        make_clockwise(&mut polygon);
        assert!(signed_area(&polygon) < 0.0, "再次规整应保持结果");
        make_counter_clockwise(&mut polygon);
        assert!(signed_area(&polygon) > 0.0);
        // 已顺时针时 counter-clockwise 需反转。
        let mut clockwise = square();
        clockwise.reverse();
        make_counter_clockwise(&mut clockwise);
        assert!(signed_area(&clockwise) > 0.0);
    }

    #[test]
    fn bounding_box_handles_empty_and_single_point() {
        assert_eq!(bounding_box(&[]), None);
        assert_eq!(
            bounding_box(&[[1.0, -2.0]]),
            Some(([1.0, -2.0], [1.0, -2.0]))
        );
        assert_eq!(
            bounding_box(&[[0.0, 0.0], [2.0, -1.0], [-1.0, 3.0]]),
            Some(([-1.0, -1.0], [2.0, 3.0]))
        );
    }

    #[test]
    fn distance_point_segment_degenerate_and_interior() {
        // 零长度线段退化为点到点距离。
        assert!((distance_point_segment([1.0, 0.0], [0.0, 0.0], [0.0, 0.0]) - 1.0).abs() < 1e-15);
        // 垂足在线段内。
        assert!((distance_point_segment([0.5, 1.0], [0.0, 0.0], [1.0, 0.0]) - 1.0).abs() < 1e-15);
        // 垂足在线段外：夹到端点。
        assert!((distance_point_segment([2.0, 0.0], [0.0, 0.0], [1.0, 0.0]) - 1.0).abs() < 1e-15);
    }

    #[test]
    fn point_in_polygon_rejects_degenerate_polygon() {
        assert!(!point_in_polygon([0.0, 0.0], &[]));
        assert!(!point_in_polygon([0.0, 0.0], &[[0.0, 0.0], [1.0, 0.0]]));
        // 凹多边形内部点（射线法会多次穿越边界）。
        let concave = vec![
            [0.0, 0.0],
            [2.0, 0.0],
            [2.0, 1.0],
            [1.0, 1.0],
            [1.0, 2.0],
            [0.0, 2.0],
        ];
        assert!(point_in_polygon([0.5, 0.5], &concave));
        assert!(point_in_polygon([1.5, 0.5], &concave));
        assert!(!point_in_polygon([1.5, 1.5], &concave), "凹口外部");
    }

    #[test]
    fn segment_cross_degenerate_and_endpoint_cases() {
        // 退化为点的线段 → None。
        assert!(segment_cross([0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [1.0, 0.0], 1e-12).is_none());
        // 端点相交：t/s 都必须夹到 [0,1]。
        let hit = segment_cross([0.0, 0.0], [1.0, 0.0], [1.0, 0.0], [1.0, 1.0], 1e-12)
            .expect("端点相交应被接受");
        assert!((hit.t - 1.0).abs() < 1e-15);
        assert!(hit.s.abs() < 1e-15);
        // 交点在线段延长线上 → None。
        assert!(segment_cross([0.0, 0.0], [1.0, 0.0], [2.0, -1.0], [2.0, 1.0], 1e-12).is_none());
    }

    #[test]
    fn boundary_distance_and_crossing_classification() {
        let outer = square();
        let inner = vec![[0.5, 0.5], [1.5, 0.5], [1.5, 1.5], [0.5, 1.5]];
        // 嵌套：最近距离 = 0.5。
        assert!((polygon_boundary_distance(&outer, &inner) - 0.5).abs() < 1e-15);
        // 太短的多边形 → 无穷远。
        assert_eq!(
            polygon_boundary_distance(&[[0.0, 0.0]], &inner),
            f64::INFINITY
        );
        // 真正穿越：内嵌多边形与本方形的边交叉（内嵌方形的边穿过 y=1? 否，用偏移方形）。
        let crossing = vec![[0.5, -1.0], [0.5, 2.0], [1.5, 2.0], [1.5, -1.0]];
        assert!(polygons_cross_transversally(&outer, &crossing, 1e-12));
        // 仅角点接触：不算真正穿越，但算相交。
        let touching = vec![[1.0, 1.0], [2.0, 1.0], [2.0, 2.0], [1.0, 2.0]];
        assert!(!polygons_cross_transversally(&outer, &touching, 1e-12));
        assert!(polygons_intersect(&outer, &touching, 1e-12));
        // 完全分离。
        let far = vec![[5.0, 5.0], [6.0, 5.0], [6.0, 6.0], [5.0, 6.0]];
        assert!(!polygons_intersect(&outer, &far, 1e-12));
        assert!(!polygons_cross_transversally(&outer, &far, 1e-12));
        // 多边形点数不足。
        assert!(!polygons_intersect(&[], &far, 1e-12));
        assert!(!polygons_cross_transversally(&[[0.0, 0.0]], &far, 1e-12));
    }

    #[test]
    fn simplify_open_polyline_removes_collinear_and_duplicates() {
        // 共线中间点被删除，首末点保留。
        let points = vec![[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [2.0, 1.0]];
        let simplified = simplify_open_polyline(&points, 1e-9);
        assert_eq!(simplified, vec![[0.0, 0.0], [2.0, 0.0], [2.0, 1.0]]);
        // 连续重复点先去重；仅两点时原样返回。
        let duplicate = vec![[0.0, 0.0], [0.0, 0.0], [1.0, 0.0]];
        assert_eq!(
            simplify_open_polyline(&duplicate, 1e-9),
            vec![[0.0, 0.0], [1.0, 0.0]]
        );
        assert_eq!(simplify_open_polyline(&[], 1e-9), Vec::<Uv>::new());
        assert_eq!(
            simplify_open_polyline(&[[0.0, 0.0]], 1e-9),
            vec![[0.0, 0.0]]
        );
        // 极短段会被跳过；末端点仍保留。
        let short = vec![[0.0, 0.0], [1e-20, 0.0], [1.0, 0.0], [1.0, 1.0]];
        let simplified = simplify_open_polyline(&short, 1e-9);
        assert_eq!(simplified.first(), Some(&[0.0, 0.0]));
        assert_eq!(simplified.last(), Some(&[1.0, 1.0]));
    }

    #[test]
    fn dedupe_open_polyline_keeps_last_point() {
        let points = vec![[0.0, 0.0], [0.0, 0.0], [1.0, 0.0], [1.0, 0.0]];
        assert_eq!(
            dedupe_open_polyline(&points, 1e-12),
            vec![[0.0, 0.0], [1.0, 0.0]]
        );
        // 容差内的不同点按重复处理。
        assert_eq!(
            dedupe_open_polyline(&[[0.0, 0.0], [1e-9, 0.0]], 1e-6),
            vec![[0.0, 0.0]]
        );
    }

    #[test]
    fn dedupe_and_clean_polygon_helpers() {
        // 首尾重复 + 共线中间点：都去掉。
        let polygon = vec![
            [0.0, 0.0],
            [1.0, 0.0],
            [2.0, 0.0],
            [2.0, 2.0],
            [0.0, 2.0],
            [0.0, 0.0],
        ];
        let deduped = dedupe_polygon(&polygon, 1e-12);
        assert_eq!(deduped.len(), 5);
        let cleaned = clean_polygon(&polygon, 1e-12);
        assert_eq!(
            cleaned,
            vec![[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]]
        );
        // 全共线：drop_collinear 保留原多点，clean 退回去重结果。
        let collinear = vec![[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0]];
        assert_eq!(drop_collinear(&collinear, 1e-12).len(), 4);
        assert_eq!(drop_collinear(&[[0.0, 0.0], [1.0, 0.0]], 1e-12).len(), 2);
        assert_eq!(clean_polygon(&collinear, 1e-12).len(), 4);
        // 三点且中间点共线：清理后剩 2 点 → 退回去重结果（3 点）。
        let three = vec![[0.0, 0.0], [0.5, 0.0], [1.0, 0.0]];
        assert_eq!(clean_polygon(&three, 1e-12).len(), 3);
    }

    #[test]
    fn triangulate_degenerate_inputs_return_empty() {
        assert!(triangulate(&[], 1e-12).is_empty());
        assert!(triangulate(&[[0.0, 0.0], [1.0, 0.0]], 1e-12).is_empty());
        // 面积为零的共线多边形。
        assert!(triangulate(&[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0]], 1e-12).is_empty());
        // 顺时针输入：内部规整为逆时针，面积仍为正。
        let mut clockwise = square();
        clockwise.reverse();
        let triangles = triangulate(&clockwise, 1e-12);
        let total: f64 = triangles
            .iter()
            .map(|triangle| polygon_area(triangle))
            .sum();
        assert!((total - 1.0).abs() < 1e-15);
    }

    #[test]
    fn point_in_triangle_boundary_and_degenerate() {
        let a = [0.0, 0.0];
        let b = [1.0, 0.0];
        let c = [0.0, 1.0];
        assert!(point_in_triangle([0.2, 0.2], a, b, c, 1e-18));
        assert!(!point_in_triangle([0.8, 0.8], a, b, c, 1e-18));
        // 退化三角形（面积为 0）直接返回 false。
        assert!(!point_in_triangle([0.0, 0.0], a, b, [2.0, 0.0], 1e-18));
    }
}
