//! 3–4 边填充面（Coons patch）：`surface.create` 的 `patch` kind 的内核实现。
//!
//! 输入是 3 或 4 条按环顺序首尾相接的边界折线（每条 ≥ 2 点）。输出是一个单面
//! `Brep`：底层 `NurbsSurface` 是双线性 Coons 曲面的**精确**张量积表示，因此
//! 边界折线上的任意点都严格落在曲面上（实测误差 ~1e-15，只受浮点运算影响）。
//!
//! ## 算法
//!
//! 4 边：按累积弦长把 4 条边界归一化到 `[0, 1]`，做双线性混合 Coons 插值
//! ```text
//! S(u,v) = (1-v) C0(u) + v C1(u) + (1-u) D0(v) + u D1(v)
//!          - [(1-u)(1-v) P00 + u(1-v) P10 + (1-u)v P01 + u v P11]
//! ```
//! 三条边界折线都是**分段线性**函数，所以 `S` 在每个由「所有边界折线拐点参数
//! 的并集」张成的参数网格单元上都是双线性的。把该网格的所有拐点参数作为
//! 1 次 B 样条结点（内部简单结点、两端重复），控制点取网格点上的 `S` 值，就
//! 得到与 Coons 曲面**逐点相同**的 NURBS 曲面——不是拟合，也没有采样误差。
//!
//! 3 边：把第 3 条边界按累积弦长在中点劈成两段，得到一个有一条边“退化成
//! 直线段”的 4 边环，再走同一套 4 边 Coons。3D 区域仍是三角形，边界仍由
//! 3 条输入折线精确覆盖（第 3 条被拆成两段 trim）。
//!
//! ## 拓扑
//!
//! 面外环是单位参数正方形 `(0,0)-(1,0)-(1,1)-(0,1)`；每条 trim 的 3D 边由
//! [`crate::face::build_standalone_loop`] 在曲面上采样得到，和 `planar_face_from_polygon`
//! 走同一条建环路径，因此可以直接被 `geom_mesh::tessellate` / `face_area` 消费。
//!
//! ## 限制
//!
//! - 边界折线必须是**开放**折线（首尾不重合）且整体按环顺序闭合；单条边界
//!   自身闭合、相邻端点间隙超过容差、或某条边界退化成点都报明确错误；
//! - 3 边情形在拆分点处有一个 180° 的退化角，极端狭长三角形可能让参数化
//!   雅可比接近 0（见测试报告）；不影响边界贴合，但网格质量会下降；
//! - 曲面次数固定为 1（双线性 Coons）；这是“按累积弦长归一化 + 离散成 NURBS
//!   控制网”的精确表示，不做双三次平滑。

use std::fmt;

use geom_core::brep::{Brep, Face, LoopKind, NaturalDomain};
use geom_core::math::Point3;
use geom_core::surface::{NurbsSurface, Surface};

use crate::error::OpsError;
use crate::face::build_standalone_loop;

/// 填充面错误：稳定错误码 + 可读中文说明。
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PatchError {
    /// 稳定错误码，例如 `patch.boundaries`、`patch.closed`。
    pub code: &'static str,
    /// 面向人的中文说明。
    pub message: String,
}

impl PatchError {
    pub fn new(code: &'static str, message: impl Into<String>) -> Self {
        Self {
            code,
            message: message.into(),
        }
    }
}

impl fmt::Display for PatchError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{}: {}", self.code, self.message)
    }
}

impl std::error::Error for PatchError {}

impl From<PatchError> for OpsError {
    fn from(error: PatchError) -> Self {
        Self {
            code: error.code,
            message: error.message,
        }
    }
}

/// 便捷结果类型。
pub type PatchResult<T> = Result<T, PatchError>;

/// 3–4 边填充面：输入按环顺序首尾相接的边界折线，返回单面 `Brep`。
///
/// 输入要求：
/// - `boundaries.len() == 3 || boundaries.len() == 4`；
/// - 每条折线至少 2 点、所有点有限，首尾**不**重合（单条边界自身不闭合）；
/// - 相邻折线满足 `end(i) ≈ start(i + 1)`，最后一条的终点 ≈ 第一条的起点，
///   间隙容差 = `1e-10 × 边界包围盒对角线`（最小 `1e-12`）；在容差内的
///   端点会被吸附到同一个环角点。
///
/// 返回的 Brep 只有 1 张面，底层是 `Surface::Nurbs`（双线性 Coons 曲面），
/// 外环为参数单位正方形，`face_attributes[0].natural_domain = ([0,1],[0,1])`。
pub fn patch_surface(boundaries: &[Vec<Point3>]) -> PatchResult<Brep> {
    if boundaries.len() != 3 && boundaries.len() != 4 {
        return Err(PatchError::new(
            "patch.boundaries",
            format!(
                "填充面需要 3 或 4 条边界折线（当前 {} 条）",
                boundaries.len()
            ),
        ));
    }
    for (index, boundary) in boundaries.iter().enumerate() {
        if boundary.len() < 2 {
            return Err(PatchError::new(
                "patch.points",
                format!("边界 {index} 至少需要 2 个点（当前 {} 个）", boundary.len()),
            ));
        }
        for (position, point) in boundary.iter().enumerate() {
            if !point.is_finite() {
                return Err(PatchError::new(
                    "patch.points",
                    format!("边界 {index} 的点 {position} 不是有限数"),
                ));
            }
        }
    }

    let scale = coordinate_scale(boundaries);
    if !scale.is_finite() || scale <= 0.0 {
        return Err(PatchError::new(
            "patch.degenerate",
            "边界折线全部退化成点，无法构造填充面",
        ));
    }
    let tolerance = (scale * 1e-9).max(1e-12);
    let close_tolerance = (scale * 1e-10).max(1e-12);

    // 去掉连续重合点（零长线段会让参数化退化），并校验每条边界仍有 ≥2 点。
    let mut cleaned: Vec<Vec<Point3>> = Vec::with_capacity(boundaries.len());
    for (index, boundary) in boundaries.iter().enumerate() {
        let points = dedupe_consecutive(boundary, scale * 1e-12);
        if points.len() < 2 {
            return Err(PatchError::new(
                "patch.degenerate",
                format!("边界 {index} 去掉重合点后少于 2 个点"),
            ));
        }
        cleaned.push(points);
    }

    // 环闭合校验：end(i) ≈ start(i + 1)。
    for index in 0..cleaned.len() {
        let end = *cleaned[index].last().expect("边界至少 2 点");
        let next_start = cleaned[(index + 1) % cleaned.len()][0];
        let gap = end.distance_to(next_start);
        if gap > close_tolerance {
            return Err(PatchError::new(
                "patch.closed",
                format!(
                    "边界 {index} 的终点与边界 {} 的起点不闭合（间隙 {gap:e} > {close_tolerance:e}）",
                    (index + 1) % cleaned.len()
                ),
            ));
        }
    }

    // 统一环角点，并把每条边界的首末点吸附过去（间隙在容差内）。
    let ring_count = cleaned.len();
    let mut corners: [Point3; 4] = [
        cleaned[0][0],
        *cleaned[0].last().unwrap(),
        *cleaned[1].last().unwrap(),
        Point3::ORIGIN,
    ];
    if ring_count == 4 {
        corners[3] = *cleaned[2].last().unwrap();
    }
    let mut rings: Vec<Vec<Point3>> = (0..ring_count)
        .map(|index| {
            let mut snapped = cleaned[index].clone();
            snapped[0] = corners[index];
            *snapped.last_mut().unwrap() = corners[(index + 1) % ring_count];
            snapped
        })
        .collect();

    // 3 边：把第 3 条边界（corners[2] → corners[0]）在中点劈成两段，得到
    // 一个 4 边环；第 4 个角点 M 在参数 0.5 处。
    if ring_count == 3 {
        let (first, second, split) = split_polyline(&rings[2], 0.5).ok_or_else(|| {
            PatchError::new("patch.degenerate", "边界 2 无法在中点劈开（长度为零）")
        })?;
        corners[3] = split;
        rings[2] = first;
        rings.push(second);
    }

    let c0 = Boundary::new(&rings[0])
        .ok_or_else(|| PatchError::new("patch.degenerate", "边界 0 长度为零"))?;
    let d1 = Boundary::new(&rings[1])
        .ok_or_else(|| PatchError::new("patch.degenerate", "边界 1 长度为零"))?;
    let top = reversed(&rings[2]);
    let c1 = Boundary::new(&top)
        .ok_or_else(|| PatchError::new("patch.degenerate", "边界 2 长度为零"))?;
    let left = reversed(&rings[3]);
    let d0 = Boundary::new(&left)
        .ok_or_else(|| PatchError::new("patch.degenerate", "边界 3 长度为零"))?;

    let u_breaks = union_breaks(&[c0.parameters(), c1.parameters()]);
    let v_breaks = union_breaks(&[d0.parameters(), d1.parameters()]);
    if u_breaks.len() < 2 || v_breaks.len() < 2 {
        return Err(PatchError::new(
            "patch.degenerate",
            "参数化拐点不足，无法构造 Coons 控制网",
        ));
    }

    let mut control_points: Vec<Vec<Point3>> = Vec::with_capacity(u_breaks.len());
    for &u in &u_breaks {
        let mut row = Vec::with_capacity(v_breaks.len());
        for &v in &v_breaks {
            row.push(coons_point(&c0, &c1, &d0, &d1, &corners, u, v));
        }
        control_points.push(row);
    }

    let surface = Surface::Nurbs(NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: degree_one_knots(&u_breaks),
        knots_v: degree_one_knots(&v_breaks),
        control_points,
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    });

    let mut brep = Brep::new(tolerance);
    brep.flags.topology_complete = true;
    let surface_index = brep.surfaces.len();
    brep.surfaces.push(surface.clone());
    let polygon = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let chord_tolerance = (scale * 1e-6).max(tolerance);
    let loop_index = build_standalone_loop(
        &mut brep,
        &surface,
        &polygon,
        LoopKind::Outer,
        chord_tolerance,
        tolerance,
    )
    .map_err(|error| PatchError::new("patch.topology", error.to_string()))?;
    let face_index = brep.faces.len();
    brep.faces.push(Face {
        surface: surface_index,
        loops: vec![loop_index],
        reversed: false,
    });
    brep.ensure_face_attributes();
    brep.face_attributes[face_index].natural_domain =
        Some(NaturalDomain::new([0.0, 1.0], [0.0, 1.0]));
    brep.validate().map_err(|errors| {
        PatchError::new(
            "patch.topology",
            format!("填充面结果未通过拓扑校验：{errors}"),
        )
    })?;
    Ok(brep)
}

/* ───────────────────────── 参数化边界 ───────────────────────── */

/// 按累积弦长归一化参数化的分段线性边界。
#[derive(Clone, Debug)]
struct Boundary {
    points: Vec<Point3>,
    /// 归一化参数，`[0] = 0`、`last = 1`，严格递增（构造时已去重）。
    parameters: Vec<f64>,
}

impl Boundary {
    fn new(points: &[Point3]) -> Option<Self> {
        let mut parameters = Vec::with_capacity(points.len());
        let mut total = 0.0_f64;
        parameters.push(0.0);
        for window in points.windows(2) {
            total += window[0].distance_to(window[1]);
            parameters.push(total);
        }
        if total <= 0.0 || !total.is_finite() {
            return None;
        }
        for parameter in parameters.iter_mut().skip(1) {
            *parameter /= total;
        }
        *parameters.last_mut()? = 1.0;
        Some(Self {
            points: points.to_vec(),
            parameters,
        })
    }

    fn parameters(&self) -> &[f64] {
        &self.parameters
    }

    /// 参数 `t` 处的点（`t` 夹到 `[0, 1]`）。
    fn evaluate(&self, t: f64) -> Point3 {
        let t = t.clamp(0.0, 1.0);
        let last = self.parameters.len() - 1;
        let mut low = 0usize;
        let mut high = last;
        while high - low > 1 {
            let middle = (low + high) / 2;
            if self.parameters[middle] <= t {
                low = middle;
            } else {
                high = middle;
            }
        }
        let span = self.parameters[high] - self.parameters[low];
        if span <= 0.0 {
            return self.points[low];
        }
        let alpha = (t - self.parameters[low]) / span;
        self.points[low].lerp(self.points[high], alpha)
    }
}

/// 反向折线（保持首末点交换）。
fn reversed(points: &[Point3]) -> Vec<Point3> {
    points.iter().rev().copied().collect()
}

/// 双线性混合 Coons 插值。
fn coons_point(
    c0: &Boundary,
    c1: &Boundary,
    d0: &Boundary,
    d1: &Boundary,
    corners: &[Point3; 4],
    u: f64,
    v: f64,
) -> Point3 {
    let bottom = c0.evaluate(u).to_array();
    let top = c1.evaluate(u).to_array();
    let left = d0.evaluate(v).to_array();
    let right = d1.evaluate(v).to_array();
    let [p00, p10, p11, p01] = corners.map(Point3::to_array);
    let mut value = [0.0_f64; 3];
    for axis in 0..3 {
        let blending = (1.0 - u) * (1.0 - v) * p00[axis]
            + u * (1.0 - v) * p10[axis]
            + (1.0 - u) * v * p01[axis]
            + u * v * p11[axis];
        value[axis] =
            (1.0 - v) * bottom[axis] + v * top[axis] + (1.0 - u) * left[axis] + u * right[axis]
                - blending;
    }
    Point3::from_array(value)
}

/// 1 次 B 样条的完整结点向量：两端重复、内部为所有参数拐点（简单结点）。
fn degree_one_knots(breaks: &[f64]) -> Vec<f64> {
    let mut knots = Vec::with_capacity(breaks.len() + 2);
    knots.push(breaks[0]);
    knots.push(breaks[0]);
    knots.extend_from_slice(&breaks[1..breaks.len() - 1]);
    knots.push(breaks[breaks.len() - 1]);
    knots.push(breaks[breaks.len() - 1]);
    knots
}

/// 合并多组参数拐点：升序、去掉**逐位相同**的重复值。
fn union_breaks(groups: &[&[f64]]) -> Vec<f64> {
    let mut breaks: Vec<f64> = groups
        .iter()
        .flat_map(|group| group.iter().copied())
        .collect();
    breaks.sort_by(|left, right| left.partial_cmp(right).expect("参数必须是有限数"));
    breaks.dedup();
    breaks
}

/// 在累积弦长参数 `t` 处把折线劈成两段；返回 `(左段, 右段, 劈点)`。
fn split_polyline(points: &[Point3], t: f64) -> Option<(Vec<Point3>, Vec<Point3>, Point3)> {
    let boundary = Boundary::new(points)?;
    let t = t.clamp(0.0, 1.0);
    let parameters = &boundary.parameters;
    let mut low = 0usize;
    let mut high = parameters.len() - 1;
    while high - low > 1 {
        let middle = (low + high) / 2;
        if parameters[middle] <= t {
            low = middle;
        } else {
            high = middle;
        }
    }
    if high == 0 {
        return None;
    }
    // t 正好落在已有拐点上：直接在该点劈开，不重复插入。
    let split = if (parameters[high] - t).abs() <= f64::EPSILON {
        points[high]
    } else {
        let span = parameters[high] - parameters[low];
        if span <= 0.0 {
            return None;
        }
        let alpha = (t - parameters[low]) / span;
        points[low].lerp(points[high], alpha)
    };
    let mut left: Vec<Point3> = points[..=low].to_vec();
    let mut right: Vec<Point3> = points[high..].to_vec();
    if left
        .last()
        .map_or(true, |point| point.distance_to(split) > f64::EPSILON * 8.0)
    {
        left.push(split);
    }
    if right
        .first()
        .map_or(true, |point| point.distance_to(split) > f64::EPSILON * 8.0)
    {
        right.insert(0, split);
    }
    Some((left, right, split))
}

/// 去掉连续重合点。
fn dedupe_consecutive(points: &[Point3], tolerance: f64) -> Vec<Point3> {
    let mut cleaned: Vec<Point3> = Vec::with_capacity(points.len());
    for point in points {
        if cleaned
            .last()
            .map_or(true, |last| last.distance_to(*point) > tolerance)
        {
            cleaned.push(*point);
        }
    }
    cleaned
}

/// 所有边界点的坐标尺度（包围盒对角线；全重合时返回 0）。
fn coordinate_scale(boundaries: &[Vec<Point3>]) -> f64 {
    let mut minimum = [f64::INFINITY; 3];
    let mut maximum = [f64::NEG_INFINITY; 3];
    for point in boundaries.iter().flatten() {
        for (axis, value) in point.to_array().into_iter().enumerate() {
            minimum[axis] = minimum[axis].min(value);
            maximum[axis] = maximum[axis].max(value);
        }
    }
    ((maximum[0] - minimum[0]).powi(2)
        + (maximum[1] - minimum[1]).powi(2)
        + (maximum[2] - minimum[2]).powi(2))
    .sqrt()
}
