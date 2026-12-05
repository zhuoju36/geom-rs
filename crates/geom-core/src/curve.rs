//! 曲线：`Line` / `Arc` / `Polyline` / `NurbsCurve`。
//!
//! `reversed` 表示**使用方向**与几何自然方向相反（例如 trim 在 loop 中的走向），
//! 不改变曲线自身的参数化；导出/消费方需要按该标志交换起点/终点。
//! 2D trim 曲线仍用本模块的 3D 结构表示，控制点 `z = 0`。

use serde::{Deserialize, Serialize};

use crate::math::{Point3, Vec3};

/// 一条曲线。以 `kind` 区分变体（`line` / `arc` / `polyline` / `nurbs`）。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "kebab-case")]
pub enum Curve {
    Line(LineCurve),
    Arc(ArcCurve),
    Polyline(PolylineCurve),
    Nurbs(NurbsCurve),
}

impl Curve {
    pub fn kind(&self) -> &'static str {
        match self {
            Self::Line(_) => "line",
            Self::Arc(_) => "arc",
            Self::Polyline(_) => "polyline",
            Self::Nurbs(_) => "nurbs",
        }
    }

    /// 使用方向是否与几何自然方向相反。
    pub fn reversed(&self) -> bool {
        match self {
            Self::Line(curve) => curve.reversed,
            Self::Arc(curve) => curve.reversed,
            Self::Polyline(curve) => curve.reversed,
            Self::Nurbs(curve) => curve.reversed,
        }
    }

    /// 几何自然方向的起点；无法在不求值的情况下确定时返回 `None`。
    pub fn natural_start(&self) -> Option<Point3> {
        match self {
            Self::Line(curve) => Some(curve.start),
            Self::Arc(curve) => Some(curve.point_at(curve.start_angle)),
            Self::Polyline(curve) => curve.points.first().copied(),
            Self::Nurbs(curve) => curve.natural_start(),
        }
    }

    /// 几何自然方向的终点。
    pub fn natural_end(&self) -> Option<Point3> {
        match self {
            Self::Line(curve) => Some(curve.end),
            Self::Arc(curve) => Some(curve.point_at(curve.end_angle)),
            Self::Polyline(curve) => curve.points.last().copied(),
            Self::Nurbs(curve) => curve.natural_end(),
        }
    }

    /// 按使用方向（`reversed`）返回起点。
    pub fn directed_start(&self) -> Option<Point3> {
        if self.reversed() {
            self.natural_end()
        } else {
            self.natural_start()
        }
    }

    /// 按使用方向（`reversed`）返回终点。
    pub fn directed_end(&self) -> Option<Point3> {
        if self.reversed() {
            self.natural_start()
        } else {
            self.natural_end()
        }
    }
}

/// 直线段。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct LineCurve {
    #[serde(default)]
    pub reversed: bool,
    pub start: Point3,
    pub end: Point3,
}

/// 圆弧。角度单位为弧度，平面由 `normal` 与 `x_axis` 确定（`y = normal × x_axis`）。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ArcCurve {
    #[serde(default)]
    pub reversed: bool,
    pub center: Point3,
    pub radius: f64,
    pub normal: Vec3,
    pub x_axis: Vec3,
    pub start_angle: f64,
    pub end_angle: f64,
}

impl ArcCurve {
    /// 圆弧上参数角（弧度）对应的点。
    pub fn point_at(&self, angle: f64) -> Point3 {
        let y_axis = self.normal.cross(self.x_axis);
        self.center
            + self.x_axis * (self.radius * angle.cos())
            + y_axis * (self.radius * angle.sin())
    }
}

/// 折线。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PolylineCurve {
    #[serde(default)]
    pub reversed: bool,
    pub points: Vec<Point3>,
    #[serde(default)]
    pub closed: bool,
}

/// NURBS 曲线。
///
/// `knots` 为**完整**结点向量（长度 = 控制点数 + degree + 1），
/// 不是“distinct knots + multiplicities”压缩形式；3dm sidecar 的压缩形式在
/// `geom_core::io::three_dm` 中展开/压缩。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct NurbsCurve {
    #[serde(default)]
    pub reversed: bool,
    /// 次数 `p`（不是阶 `p + 1`）。
    pub degree: usize,
    /// 完整结点向量 `U`，长度 `m + 1 = n + p + 2`（`n + 1` 个控制点）。
    pub knots: Vec<f64>,
    pub control_points: Vec<Point3>,
    /// 权重；`rational == false` 时为空。
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub weights: Vec<f64>,
    #[serde(default)]
    pub rational: bool,
    #[serde(default)]
    pub closed: bool,
    #[serde(default)]
    pub periodic: bool,
}

impl NurbsCurve {
    pub fn control_count(&self) -> usize {
        self.control_points.len()
    }

    /// 曲线参数域 `[U[p], U[n + 1]]`；结点数不足时返回 `None`。
    pub fn knot_domain(&self) -> Option<[f64; 2]> {
        let last = self.control_points.len();
        let start = *self.knots.get(self.degree)?;
        let end = *self.knots.get(last)?;
        Some([start, end])
    }

    /// 两端是否均为 `p + 1` 重结点（clamped）。只有 clamped 曲线才能
    /// 在没有求值器的情况下用首末控制点作为端点。
    pub fn is_clamped(&self) -> bool {
        let degree = self.degree;
        let count = self.control_points.len();
        let expected = count + degree + 1;
        if degree == 0 || count < degree + 1 || self.knots.len() != expected {
            return false;
        }
        let first = self.knots[0];
        if !self.knots[..=degree].iter().all(|value| *value == first) {
            return false;
        }
        let last = self.knots[self.knots.len() - 1];
        let tail_start = self.knots.len() - degree - 1;
        self.knots[tail_start..].iter().all(|value| *value == last)
    }

    pub fn natural_start(&self) -> Option<Point3> {
        if self.is_clamped() {
            self.control_points.first().copied()
        } else {
            None
        }
    }

    pub fn natural_end(&self) -> Option<Point3> {
        if self.is_clamped() {
            self.control_points.last().copied()
        } else {
            None
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn line(reversed: bool) -> Curve {
        Curve::Line(LineCurve {
            reversed,
            start: Point3::new(0.0, 0.0, 0.0),
            end: Point3::new(1.0, 0.0, 0.0),
        })
    }

    #[test]
    fn directed_endpoints_respect_reversed() {
        let forward = line(false);
        assert_eq!(forward.directed_start(), Some(Point3::ORIGIN));
        assert_eq!(forward.directed_end(), Some(Point3::new(1.0, 0.0, 0.0)));
        let backward = line(true);
        assert_eq!(backward.directed_start(), Some(Point3::new(1.0, 0.0, 0.0)));
        assert_eq!(backward.directed_end(), Some(Point3::ORIGIN));
    }

    #[test]
    fn clamped_nurbs_detection() {
        let curve = NurbsCurve {
            reversed: false,
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            control_points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.5, 1.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
            ],
            weights: Vec::new(),
            rational: false,
            closed: false,
            periodic: false,
        };
        assert!(curve.is_clamped());
        assert_eq!(curve.knot_domain(), Some([0.0, 1.0]));
        assert_eq!(curve.natural_start(), Some(Point3::ORIGIN));
        assert_eq!(curve.natural_end(), Some(Point3::new(1.0, 0.0, 0.0)));
    }

    #[test]
    fn arc_point_uses_axes() {
        let arc = ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius: 2.0,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::FRAC_PI_2,
        };
        assert!(arc
            .point_at(0.0)
            .approx_eq(Point3::new(2.0, 0.0, 0.0), 1e-12));
        assert!(arc
            .point_at(std::f64::consts::FRAC_PI_2)
            .approx_eq(Point3::new(0.0, 2.0, 0.0), 1e-12));
    }
}
