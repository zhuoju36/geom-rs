//! 曲线构造：过点插值样条与三点圆弧。
//!
//! 两个入口都只做**几何构造**，不修改调用方输入：
//! - [`interpolate_points`]：弦长参数化 + 全局插值（Piegl & Tiller A9.1 开放 /
//!   A9.2 周期），点位足够时三次、点数不足自动降次；
//! - [`arc_from_three_points`]：三点定圆 + 按方向选取扫角，返回解析
//!   [`ArcCurve`]（不是 NURBS 拟合，精度就是解析精度）。
//!
//! 周期表示约定（与 `geom_core::NurbsCurve` 的求值器一致）：`periodic = true`
//! 的曲线在参数域 `[U[p], U[n]]` 上按周期回绕；本模块构造的周期插值样条用
//! **扩展控制点**表示——独立控制点 `P_0..P_{k-1}`，再在末尾接上
//! `P_0..P_{p-1}` 共 `k + p` 个控制点，结点向量按周期 `k` 平移。因此存储的
//! 控制点列**不会**额外重复首点形成闭合段，首点是靠周期回绕闭合的。

use std::f64::consts::TAU;

use geom_core::{ArcCurve, NurbsCurve, Point3};

use crate::basis::{basis_functions, find_span};
use crate::curve::curve_domain;
use crate::error::{NurbsError, NurbsResult};

/// 点位足够时优先使用的插值次数。
const MAX_INTERPOLATION_DEGREE: usize = 3;

/// 过点插值样条。
///
/// 曲线**精确经过** `points` 中每一个点：按**弦长参数化**（相邻点距离累加归一）
/// 建立并求解 `N_{i,p}(u_j) = δ_{ij}` 的配置矩阵。
///
/// - 开放曲线：`degree = min(3, points.len() - 1)`（2 点 → 一次直线，3 点 → 二次，
///   ≥4 点 → 三次）；两端结点重数 `p + 1`（clamped），首末点即首末控制点。
/// - 闭合曲线：`degree = min(3, points.len() - 1)`（≥3 点），周期 B 样条，
///   `periodic = true`、`closed = true`；参数域长度为闭合多边形总弦长，参数按
///   该周期回绕，首点在首尾只出现一次（不额外存重复首点）。
///
/// 错误（`NurbsError`）：
/// - `curve.points`：点数不足（开放 < 2、闭合 < 3）或坐标非有限；
/// - `curve.degenerate`：相邻点重合（闭合包含末点→首点这一对）；
/// - `curve.interpolate-singular`：配置矩阵奇异（极端聚点的病态输入）。
///
/// # 精度
///
/// 非有理 B 样条，插值残差只来自线性方程求解（部分主元 Gauss 消元），
/// 常规点位（点距与曲线尺度同量级）实测 ≤ 1e-12；点位极端聚簇时残差随配置
/// 矩阵条件数放大，此时返回奇异/病态错误而不会静默给出发散曲线。
pub fn interpolate_points(points: &[Point3], closed: bool) -> NurbsResult<NurbsCurve> {
    if let Some(index) = points.iter().position(|point| !point.is_finite()) {
        return Err(NurbsError::new(
            "curve.points",
            format!("插值点 [{index}] 的坐标必须是有限数"),
        ));
    }
    if closed {
        interpolate_closed(points)
    } else {
        interpolate_open(points)
    }
}

/// 开放曲线插值（Piegl & Tiller A9.1）。
fn interpolate_open(points: &[Point3]) -> NurbsResult<NurbsCurve> {
    if points.len() < 2 {
        return Err(NurbsError::new(
            "curve.points",
            format!("开放插值至少需要 2 个点，实际 {}", points.len()),
        ));
    }
    let parameters = open_chord_parameters(points)?;
    let count = points.len();
    let n = count - 1;
    let degree = MAX_INTERPOLATION_DEGREE.min(n);

    // clamped 结点：p+1 个 0，内部 u_1..u_{n-p}，p+1 个 1。
    let mut knots = vec![0.0; degree + 1];
    if n > degree {
        knots.extend_from_slice(&parameters[1..=n - degree]);
    }
    knots.extend(std::iter::repeat(1.0).take(degree + 1));

    let mut matrix = vec![vec![0.0; count]; count];
    for (row, parameter) in parameters.iter().enumerate() {
        let span = find_span(n, degree, *parameter, &knots);
        let mut basis = vec![0.0; degree + 1];
        basis_functions(span, *parameter, degree, &knots, &mut basis);
        for (offset, value) in basis.iter().enumerate() {
            matrix[row][span - degree + offset] = *value;
        }
    }
    let control_points = solve_control_points(&mut matrix, points)?;

    let curve = NurbsCurve {
        reversed: false,
        degree,
        knots,
        control_points,
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    };
    // 结构校验（结点数/单调/参数域长度）。
    curve_domain(&curve)?;
    Ok(curve)
}

/// 闭合曲线插值（Piegl & Tiller A9.2 的周期形式，扩展控制点表示）。
fn interpolate_closed(points: &[Point3]) -> NurbsResult<NurbsCurve> {
    let count = points.len();
    if count < 3 {
        return Err(NurbsError::new(
            "curve.points",
            format!("闭合插值至少需要 3 个点，实际 {count}"),
        ));
    }
    let parameters = closed_chord_parameters(points)?;
    let period = *parameters.last().expect("闭合弦长参数至少 1 个");
    let degree = MAX_INTERPOLATION_DEGREE.min(count - 1);
    let control_count = count + degree;

    // 周期结点 U_j = t(j - p)，t(i) = floor(i/k)·T + s_{i mod k}。
    let knot_count = control_count + degree + 1;
    let extended_parameter = |index: isize| -> f64 {
        let quotient = index.div_euclid(count as isize);
        let remainder = index.rem_euclid(count as isize) as usize;
        quotient as f64 * period + parameters[remainder]
    };
    let knots: Vec<f64> = (0..knot_count)
        .map(|index| extended_parameter(index as isize - degree as isize))
        .collect();

    // k 个插值条件对应 k 个独立控制点；第 i 行的基函数落在扩展下标 e 上，
    // 再按 e mod k 累加到独立控制点。
    let mut matrix = vec![vec![0.0; count]; count];
    for (row, parameter) in parameters[..count].iter().enumerate() {
        let span = find_span(control_count - 1, degree, *parameter, &knots);
        let mut basis = vec![0.0; degree + 1];
        basis_functions(span, *parameter, degree, &knots, &mut basis);
        for (offset, value) in basis.iter().enumerate() {
            let extended = span - degree + offset;
            matrix[row][extended % count] += *value;
        }
    }
    let independent = solve_control_points(&mut matrix, &points[..count])?;

    let control_points: Vec<Point3> = (0..control_count)
        .map(|index| independent[index % count])
        .collect();
    let curve = NurbsCurve {
        reversed: false,
        degree,
        knots,
        control_points,
        weights: Vec::new(),
        rational: false,
        closed: true,
        periodic: true,
    };
    // 结构校验；参数域必须是 [0, T] 且长度为闭合多边形总弦长。
    let domain = curve_domain(&curve)?;
    if (domain[0] - 0.0).abs() > 1e-12 * period || (domain[1] - period).abs() > 1e-12 * period {
        return Err(NurbsError::new(
            "curve.interpolate",
            format!("周期插值参数域 {domain:?} 与总弦长 {period} 不一致"),
        ));
    }
    Ok(curve)
}

/// 开放曲线弦长参数：`u_0 = 0`、`u_i = 累计弦长 / 总弦长`，末参数为 1。
fn open_chord_parameters(points: &[Point3]) -> NurbsResult<Vec<f64>> {
    let mut parameters = Vec::with_capacity(points.len());
    parameters.push(0.0);
    for index in 1..points.len() {
        let gap = points[index].distance_to(points[index - 1]);
        if gap <= 0.0 {
            return Err(NurbsError::new(
                "curve.degenerate",
                format!("插值点 {index} 与前一点重合，弦长参数化无法进行"),
            ));
        }
        let previous = *parameters.last().expect("参数非空");
        parameters.push(previous + gap);
    }
    let total = *parameters.last().expect("参数非空");
    for parameter in parameters.iter_mut() {
        *parameter /= total;
    }
    Ok(parameters)
}

/// 闭合曲线弦长参数：返回 `s_0..s_{k-1}` 与收尾参数 `s_k = 总弦长`。
fn closed_chord_parameters(points: &[Point3]) -> NurbsResult<Vec<f64>> {
    let count = points.len();
    let mut parameters = Vec::with_capacity(count + 1);
    parameters.push(0.0);
    for index in 1..count {
        let gap = points[index].distance_to(points[index - 1]);
        if gap <= 0.0 {
            return Err(NurbsError::new(
                "curve.degenerate",
                format!("闭合插值点 {index} 与前一点重合，弦长参数化无法进行"),
            ));
        }
        let previous = *parameters.last().expect("参数非空");
        parameters.push(previous + gap);
    }
    let closing = points[0].distance_to(points[count - 1]);
    if closing <= 0.0 {
        return Err(NurbsError::new(
            "curve.degenerate",
            "闭合插值的末点与首点重合（闭合点列不应重复存储首点）",
        ));
    }
    let previous = *parameters.last().expect("参数非空");
    parameters.push(previous + closing);
    Ok(parameters)
}

/// 用部分主元 Gauss 消元解 `A·P = Q`（`A` 为 n×n，`Q` 每行一个三维点）。
fn solve_control_points(matrix: &mut [Vec<f64>], points: &[Point3]) -> NurbsResult<Vec<Point3>> {
    let count = matrix.len();
    if count == 0 || points.len() != count {
        return Err(NurbsError::new(
            "curve.interpolate",
            "配置矩阵与插值点数不一致",
        ));
    }
    let mut rhs: Vec<[f64; 3]> = points
        .iter()
        .map(|point| [point.x, point.y, point.z])
        .collect();
    for column in 0..count {
        let mut pivot = column;
        for row in column + 1..count {
            if matrix[row][column].abs() > matrix[pivot][column].abs() {
                pivot = row;
            }
        }
        let pivot_value = matrix[pivot][column];
        if !pivot_value.is_finite() || pivot_value.abs() <= 1e-14 {
            return Err(NurbsError::new(
                "curve.interpolate-singular",
                format!("插值配置矩阵在列 {column} 上奇异（主元 {pivot_value}）"),
            ));
        }
        matrix.swap(column, pivot);
        rhs.swap(column, pivot);
        let diagonal = matrix[column][column];
        for row in column + 1..count {
            let factor = matrix[row][column] / diagonal;
            if factor == 0.0 {
                continue;
            }
            matrix[row][column] = 0.0;
            for inner in column + 1..count {
                matrix[row][inner] -= factor * matrix[column][inner];
            }
            for axis in 0..3 {
                rhs[row][axis] -= factor * rhs[column][axis];
            }
        }
    }

    let mut solution = vec![[0.0_f64; 3]; count];
    for row in (0..count).rev() {
        let mut value = rhs[row];
        for inner in row + 1..count {
            let factor = matrix[row][inner];
            for axis in 0..3 {
                value[axis] -= factor * solution[inner][axis];
            }
        }
        let diagonal = matrix[row][row];
        if !diagonal.is_finite() || diagonal == 0.0 {
            return Err(NurbsError::new(
                "curve.interpolate-singular",
                "插值配置矩阵回代时出现零主元",
            ));
        }
        for axis in 0..3 {
            solution[row][axis] = value[axis] / diagonal;
        }
    }
    Ok(solution
        .into_iter()
        .map(|value| Point3::new(value[0], value[1], value[2]))
        .collect())
}

/// 由三点构造圆弧（三点定圆 + 方向选取）。
///
/// 圆心为三点外接圆圆心，`x_axis` 从圆心指向 `start`，`normal` 为
/// `(through - start) × (end - start)` 的单位化方向。`start_angle = 0`，
/// `end_angle` 的**符号与大小选取使扫角方向经过 `through`**：
/// 若 `through` 在从 `start` 逆时针到 `end` 的弧上，扫角为 `(0, 2π)`；
/// 否则取顺时针扫角 `(-2π, 0)`（接近整圈）。
///
/// 错误（`NurbsError`）：
/// - `arc.points`：坐标非有限；
/// - `arc.degenerate`：三点有重合，或三点共线（无法定圆）。
pub fn arc_from_three_points(start: Point3, through: Point3, end: Point3) -> NurbsResult<ArcCurve> {
    if !start.is_finite() || !through.is_finite() || !end.is_finite() {
        return Err(NurbsError::new("arc.points", "三点坐标必须是有限数"));
    }
    let first = through - start;
    let second = end - start;
    let third = end - through;
    let scale = first.length().max(second.length()).max(third.length());
    let coincident_tolerance = 1e-12 * scale;
    if first.length() <= coincident_tolerance
        || second.length() <= coincident_tolerance
        || third.length() <= coincident_tolerance
    {
        return Err(NurbsError::new(
            "arc.degenerate",
            "三点中存在重合点，无法定义圆弧",
        ));
    }
    let cross = first.cross(second);
    let sine = cross.length() / (first.length() * second.length());
    if !sine.is_finite() || sine <= 1e-12 {
        return Err(NurbsError::new(
            "arc.degenerate",
            format!("三点共线（夹角正弦 {sine}），无法定义圆弧"),
        ));
    }

    // 外接圆圆心：A + (|a|²(b×n) + |b|²(n×a)) / (2|n|²)，n = a×b。
    let normal_squared = cross.length_squared();
    let center = start
        + (first.length_squared() * second.cross(cross)
            + second.length_squared() * cross.cross(first))
            / (2.0 * normal_squared);
    let radius = start.distance_to(center);
    if !center.is_finite() || !radius.is_finite() || radius <= 0.0 {
        return Err(NurbsError::new(
            "arc.degenerate",
            "三点外接圆退化（圆心/半径非有限）",
        ));
    }

    let normal = cross
        .normalized()
        .ok_or_else(|| NurbsError::new("arc.degenerate", "三点所在平面的法向退化，无法定义圆弧"))?;
    let x_axis = (start - center)
        .normalized()
        .ok_or_else(|| NurbsError::new("arc.degenerate", "起点与圆心重合，无法定义圆弧"))?;
    let y_axis = normal.cross(x_axis);

    let angle_of = |point: Point3| -> f64 {
        let offset = point - center;
        offset.dot(y_axis).atan2(offset.dot(x_axis))
    };
    let through_angle = angle_of(through).rem_euclid(TAU);
    let end_angle = angle_of(end).rem_euclid(TAU);
    // 逆时针弧 [0, end_angle] 覆盖 through 时取正扫角，否则取顺时针负扫角。
    // 三点顺序已由 normal 的构造保证 A→B→C 为逆时针，正常输入走正扫角；
    // 保留负扫角分支处理数值上角度回绕的边界情形。
    let sweep = if through_angle <= end_angle + 1e-12 {
        end_angle
    } else {
        end_angle - TAU
    };
    if !sweep.is_finite() || sweep.abs() <= f64::EPSILON {
        return Err(NurbsError::new(
            "arc.degenerate",
            "三点确定的扫角为 0，无法定义圆弧",
        ));
    }

    let arc = ArcCurve {
        reversed: false,
        center,
        radius,
        normal,
        x_axis,
        start_angle: 0.0,
        end_angle: sweep,
    };
    // 自检：起点/终点/经过点必须落在解析弧上（防止病态三点给出错弧）。
    let tolerance = 1e-9 * radius;
    if arc.point_at(arc.start_angle).distance_to(start) > tolerance
        || arc.point_at(arc.end_angle).distance_to(end) > tolerance
    {
        return Err(NurbsError::new(
            "arc.degenerate",
            "三点定圆自检失败（端点不在解析弧上）",
        ));
    }
    if arc.point_at(through_angle).distance_to(through) > tolerance {
        return Err(NurbsError::new(
            "arc.degenerate",
            "三点定圆自检失败（经过点不在解析弧上）",
        ));
    }
    Ok(arc)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    use geom_core::Vec3;

    #[test]
    fn open_two_points_is_a_line_segment() {
        let curve = interpolate_points(
            &[Point3::new(0.0, 0.0, 0.0), Point3::new(3.0, 4.0, 0.0)],
            false,
        )
        .unwrap();
        assert_eq!(curve.degree, 1);
        assert!(!curve.periodic);
        assert!(crate::curve::evaluate(&curve, 0.5)
            .unwrap()
            .approx_eq(Point3::new(1.5, 2.0, 0.0), 1e-12));
    }

    #[test]
    fn open_points_interpolate_exactly() {
        let points = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
            Point3::new(2.0, 0.5, 1.0),
            Point3::new(4.0, 3.0, 0.0),
            Point3::new(5.0, -1.0, 2.0),
        ];
        let curve = interpolate_points(&points, false).unwrap();
        assert_eq!(curve.degree, 3);
        for point in points {
            let projection =
                crate::curve::closest_point(&curve, point, Default::default()).unwrap();
            assert!(
                projection.distance <= 1e-12,
                "点 {point:?} 到曲线距离 {}",
                projection.distance
            );
        }
    }

    #[test]
    fn closed_points_interpolate_and_wrap() {
        let points = [
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(-1.0, 0.0, 0.0),
            Point3::new(0.0, -0.5, 0.0),
            Point3::new(0.5, -0.25, 0.0),
        ];
        let curve = interpolate_points(&points, true).unwrap();
        assert!(curve.periodic && curve.closed);
        assert_eq!(curve.degree, 3);
        let domain = crate::curve::curve_domain(&curve).unwrap();
        let start = crate::curve::evaluate(&curve, domain[0]).unwrap();
        let end = crate::curve::evaluate(&curve, domain[1]).unwrap();
        assert!(start.approx_eq(end, 1e-12));
        for point in points {
            let projection =
                crate::curve::closest_point(&curve, point, Default::default()).unwrap();
            assert!(
                projection.distance <= 1e-12,
                "点 {point:?} 到周期曲线距离 {}",
                projection.distance
            );
        }
    }

    #[test]
    fn degenerate_inputs_are_rejected() {
        assert!(interpolate_points(&[], false).is_err());
        assert!(interpolate_points(&[Point3::ORIGIN], false).is_err());
        assert!(interpolate_points(&[Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)], true).is_err());
        // 相邻点重合。
        assert!(interpolate_points(
            &[Point3::ORIGIN, Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0),],
            false
        )
        .is_err());
        // 闭合时末点→首点这一对重合。
        assert!(interpolate_points(
            &[
                Point3::ORIGIN,
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::ORIGIN,
            ],
            true
        )
        .is_err());
        // 非有限坐标。
        assert!(
            interpolate_points(&[Point3::ORIGIN, Point3::new(f64::NAN, 0.0, 0.0)], false).is_err()
        );
    }

    #[test]
    fn arc_through_third_point_counter_clockwise() {
        let arc = arc_from_three_points(
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(-1.0, 0.0, 0.0),
        )
        .unwrap();
        assert!(arc.center.approx_eq(Point3::ORIGIN, 1e-12));
        assert!((arc.radius - 1.0).abs() <= 1e-12);
        assert!(arc.normal.approx_eq(Vec3::Z, 1e-12));
        assert!((arc.end_angle - PI).abs() <= 1e-12);
        assert!(arc
            .point_at(arc.start_angle)
            .approx_eq(Point3::new(1.0, 0.0, 0.0), 1e-12));
        assert!(arc
            .point_at(arc.end_angle)
            .approx_eq(Point3::new(-1.0, 0.0, 0.0), 1e-12));
    }

    #[test]
    fn arc_through_third_point_major_arc() {
        // A→B→C 逆时针；B 在 π/2、C 在 3π/2，扫角必须是大弧 3π/2 而不是劣弧。
        let arc = arc_from_three_points(
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, -1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        assert!(
            (arc.end_angle - 1.5 * PI).abs() <= 1e-12,
            "{}",
            arc.end_angle
        );
        // 经过点在弧上（角度 π/2，与法向 y 轴同向）。
        let through = Point3::new(0.0, -1.0, 0.0);
        assert!(arc.point_at(0.5 * PI).distance_to(through) <= 1e-12);
    }

    #[test]
    fn arc_axis_and_radius_match_analytic_solution() {
        // (2,1)/(0,1) 是直径两端，(1,2) 在弧上：圆心 (1,1,0)、半径 1 的半圆。
        let arc = arc_from_three_points(
            Point3::new(2.0, 1.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        assert!(arc.center.approx_eq(Point3::new(1.0, 1.0, 0.0), 1e-12));
        assert!((arc.radius - 1.0).abs() <= 1e-12);
        assert!((arc.end_angle - PI).abs() <= 1e-12);
        assert!(arc.normal.approx_eq(Vec3::Z, 1e-12));
    }

    #[test]
    fn arc_degenerate_inputs_are_rejected() {
        // 共线。
        assert!(arc_from_three_points(
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
        )
        .is_err());
        // 重合。
        assert!(
            arc_from_three_points(Point3::ORIGIN, Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0),)
                .is_err()
        );
        // 起点=终点。
        assert!(
            arc_from_three_points(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0), Point3::ORIGIN,)
                .is_err()
        );
        // 非有限。
        assert!(arc_from_three_points(
            Point3::new(f64::INFINITY, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(-1.0, 0.0, 0.0),
        )
        .is_err());
    }
}
