//! 曲面：解析曲面 + NURBS 曲面，以及 3dm sidecar 适配用的旋转/拉伸曲面。
//!
//! 解析曲面（plane/cylinder/cone/sphere/torus）字段与 OpenNURBS 语义对齐；
//! `revolution` / `extrusion` 是 3dm sidecar `WriteSurfaceJson` 的实际输出变体，
//! 为 M0 **无损 round-trip** 保留，M1 再决定是否转成解析曲面/NURBS。

use serde::{Deserialize, Serialize};

use crate::curve::Curve;
use crate::math::{Point3, Vec3};

/// 曲面。以 `kind` 区分变体。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "kebab-case")]
pub enum Surface {
    Plane(PlaneSurface),
    Cylinder(CylinderSurface),
    Cone(ConeSurface),
    Sphere(SphereSurface),
    Torus(TorusSurface),
    Nurbs(NurbsSurface),
    /// 3dm sidecar 的旋转曲面（整周、参数域与源一致时才由 C++ 输出）。
    Revolution(RevolutionSurface),
    /// 3dm sidecar 的线性拉伸曲面（轮廓整体平移）。
    Extrusion(ExtrusionSurface),
}

impl Surface {
    pub fn kind(&self) -> &'static str {
        match self {
            Self::Plane(_) => "plane",
            Self::Cylinder(_) => "cylinder",
            Self::Cone(_) => "cone",
            Self::Sphere(_) => "sphere",
            Self::Torus(_) => "torus",
            Self::Nurbs(_) => "nurbs",
            Self::Revolution(_) => "revolution",
            Self::Extrusion(_) => "extrusion",
        }
    }
}

/// 平面：`origin + u * x_axis + v * y_axis`，`y_axis = normal × x_axis`。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PlaneSurface {
    pub origin: Point3,
    pub normal: Vec3,
    pub x_axis: Vec3,
}

impl PlaneSurface {
    pub fn y_axis(&self) -> Vec3 {
        self.normal.cross(self.x_axis)
    }

    pub fn point_at(&self, u: f64, v: f64) -> Point3 {
        self.origin + self.x_axis * u + self.y_axis() * v
    }
}

/// 无限圆柱：`origin` 为轴上一点，`axis` 为单位轴。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct CylinderSurface {
    pub origin: Point3,
    pub axis: Vec3,
    pub x_axis: Vec3,
    pub radius: f64,
}

/// 圆锥：`apex` 为顶点，`axis` 为从顶点向外的轴，`half_angle` 为半顶角（弧度）。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ConeSurface {
    pub apex: Point3,
    pub axis: Vec3,
    pub x_axis: Vec3,
    pub half_angle: f64,
}

/// 球。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct SphereSurface {
    pub center: Point3,
    pub radius: f64,
}

/// 圆环：`center` 为环心，`axis` 为环轴，`major_radius` 为环半径，
/// `minor_radius` 为管半径。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct TorusSurface {
    pub center: Point3,
    pub axis: Vec3,
    pub x_axis: Vec3,
    pub major_radius: f64,
    pub minor_radius: f64,
}

/// NURBS 曲面（张量积）。
///
/// `knots_u` / `knots_v` 是**完整**结点向量，长度分别为
/// `control_points.len() + degree_u + 1` 与
/// `control_points[0].len() + degree_v + 1`。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct NurbsSurface {
    pub degree_u: usize,
    pub degree_v: usize,
    pub knots_u: Vec<f64>,
    pub knots_v: Vec<f64>,
    /// `control_points[u][v]`，行优先。
    pub control_points: Vec<Vec<Point3>>,
    /// `weights[u][v]`；`rational == false` 时为空。
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub weights: Vec<Vec<f64>>,
    #[serde(default)]
    pub rational: bool,
    #[serde(default)]
    pub periodic_u: bool,
    #[serde(default)]
    pub periodic_v: bool,
}

impl NurbsSurface {
    pub fn control_count_u(&self) -> usize {
        self.control_points.len()
    }

    pub fn control_count_v(&self) -> usize {
        self.control_points.first().map_or(0, Vec::len)
    }

    /// u 方向参数域 `[U[p], U[n + 1]]`。
    pub fn knot_domain_u(&self) -> Option<[f64; 2]> {
        let last = self.control_count_u();
        Some([*self.knots_u.get(self.degree_u)?, *self.knots_u.get(last)?])
    }

    /// v 方向参数域 `[V[p], V[n + 1]]`。
    pub fn knot_domain_v(&self) -> Option<[f64; 2]> {
        let last = self.control_count_v();
        Some([*self.knots_v.get(self.degree_v)?, *self.knots_v.get(last)?])
    }
}

/// 旋转曲面：轮廓曲线绕 `axis_origin + t * axis_direction` 旋转。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct RevolutionSurface {
    pub curve: Curve,
    pub axis_origin: Point3,
    pub axis_direction: Vec3,
}

/// 线性拉伸曲面：轮廓曲线沿 `vector` 平移。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ExtrusionSurface {
    pub profile: Curve,
    pub vector: Vec3,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn plane_y_axis_is_cross_product() {
        let plane = PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        };
        assert_eq!(plane.y_axis(), Vec3::Y);
        assert_eq!(plane.point_at(2.0, 3.0), Point3::new(2.0, 3.0, 0.0));
    }

    #[test]
    fn nurbs_dims() {
        let surface = NurbsSurface {
            degree_u: 1,
            degree_v: 1,
            knots_u: vec![0.0, 0.0, 1.0, 1.0],
            knots_v: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![
                vec![Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)],
                vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
            ],
            weights: Vec::new(),
            rational: false,
            periodic_u: false,
            periodic_v: false,
        };
        assert_eq!(surface.control_count_u(), 2);
        assert_eq!(surface.control_count_v(), 2);
        assert_eq!(surface.knot_domain_u(), Some([0.0, 1.0]));
        assert_eq!(surface.knot_domain_v(), Some([0.0, 1.0]));
    }
}
