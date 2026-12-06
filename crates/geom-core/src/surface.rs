//! 曲面：解析曲面 + NURBS 曲面，以及 3dm sidecar 适配用的旋转/拉伸曲面。
//!
//! 解析曲面（plane/cylinder/cone/sphere/torus）字段与 OpenNURBS 语义对齐；
//! `revolution` / `extrusion` 是 3dm sidecar `WriteSurfaceJson` 的实际输出变体，
//! 为 M0 **无损 round-trip** 保留，M1 再决定是否转成解析曲面/NURBS。

use std::f64::consts::{FRAC_PI_2, TAU};

use serde::{Deserialize, Serialize};

use crate::curve::Curve;
use crate::math::{Point3, Vec3};

/// 曲面参数域/周期/接缝的**统一查询结果**（R7）。
///
/// `natural` 是无界方向为 `None` 的自然参数域（与 `geom_nurbs::surface_domain`
/// 同口径）；`seam_*` 只在对应方向周期时给出——周期曲面的接缝就是自然域起点，
/// 与 OpenNURBS 的“闭曲面 u/v 方向首末重合”一致。
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct SurfaceDomainInfo {
    /// 未修剪自然参数域 `(u, v)`；无界方向为 `None`。
    pub natural: Option<([f64; 2], [f64; 2])>,
    pub periodic_u: bool,
    pub periodic_v: bool,
    /// u 方向接缝参数（周期时 = `natural.0[0]`）；非周期为 `None`。
    pub seam_u: Option<f64>,
    /// v 方向接缝参数（周期时 = `natural.1[0]`）；非周期为 `None`。
    pub seam_v: Option<f64>,
}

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

    /// 未修剪自然参数域 `(u, v)`（R7 统一入口，与 `geom_nurbs::surface_domain`
    /// 同口径）。
    ///
    /// 解析曲面的无界方向以 `±∞` 表示（plane 两个方向都无界 → `None`）；
    /// 旋转/拉伸曲面的域优先用显式记录（3dm 导入或重参数化写入），否则按
    /// “整周旋转 + 轮廓自然域 / 无界 u + 轮廓自然域”推导。
    pub fn natural_domain(&self) -> Option<([f64; 2], [f64; 2])> {
        match self {
            Self::Plane(_) => None,
            Self::Cylinder(_) | Self::Cone(_) => {
                Some(([0.0, TAU], [f64::NEG_INFINITY, f64::INFINITY]))
            }
            Self::Sphere(_) => Some(([0.0, TAU], [-FRAC_PI_2, FRAC_PI_2])),
            Self::Torus(_) => Some(([0.0, TAU], [0.0, TAU])),
            Self::Nurbs(nurbs) => Some((nurbs.knot_domain_u()?, nurbs.knot_domain_v()?)),
            Self::Revolution(revolution) => {
                let u = revolution.u_domain.unwrap_or([0.0, TAU]);
                let v = revolution
                    .v_domain
                    .or_else(|| revolution.curve.domain())
                    .unwrap_or([0.0, 1.0]);
                Some((u, v))
            }
            Self::Extrusion(extrusion) => {
                let u = extrusion
                    .u_domain
                    .unwrap_or([f64::NEG_INFINITY, f64::INFINITY]);
                let v = extrusion
                    .v_domain
                    .or_else(|| extrusion.profile.domain())
                    .unwrap_or([0.0, 1.0]);
                Some((u, v))
            }
        }
    }

    /// 曲面 u/v 是否周期（参数按周期回绕，不是“几何闭合”）。
    pub fn periodic(&self) -> (bool, bool) {
        match self {
            Self::Plane(_) => (false, false),
            Self::Cylinder(_) | Self::Cone(_) | Self::Sphere(_) => (true, false),
            Self::Torus(_) => (true, true),
            Self::Nurbs(nurbs) => (nurbs.periodic_u, nurbs.periodic_v),
            // 旋转曲面天然周期（整周参数按 2π 回绕）；显式 u_domain 只改变
            // 参数刻度，不改变“首末重合”的拓扑事实。
            Self::Revolution(_) => (true, false),
            Self::Extrusion(_) => (false, false),
        }
    }

    /// 周期方向的接缝参数（= 自然域起点）；非周期方向为 `None`。
    pub fn seam(&self) -> (Option<f64>, Option<f64>) {
        let (periodic_u, periodic_v) = self.periodic();
        let domain = self.natural_domain();
        let seam_u = periodic_u.then(|| domain.map(|(u, _)| u[0])).flatten();
        let seam_v = periodic_v.then(|| domain.map(|(_, v)| v[0])).flatten();
        (seam_u, seam_v)
    }

    /// 参数域 + 周期 + 接缝的一次性快照（3dm 契约与查询 API 用）。
    pub fn domain_info(&self) -> SurfaceDomainInfo {
        let (periodic_u, periodic_v) = self.periodic();
        let (seam_u, seam_v) = self.seam();
        SurfaceDomainInfo {
            natural: self.natural_domain(),
            periodic_u,
            periodic_v,
            seam_u,
            seam_v,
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

    /// 两个方向的参数域（一次取全，便于 3dm 往返与重参数化断言）。
    pub fn knot_domain(&self) -> Option<([f64; 2], [f64; 2])> {
        Some((self.knot_domain_u()?, self.knot_domain_v()?))
    }
}

/// 旋转曲面：轮廓曲线绕 `axis_origin + t * axis_direction` 旋转。
///
/// `u_domain` / `v_domain` 是 R7 加法字段：3dm sidecar 输出源曲面的显式参数域，
/// 重参数化也写在这里。缺省（`None`）时按“u = 整周 `[0, 2π]`、v = 轮廓曲线
/// 自然域”推导，与 M0 行为逐位一致。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct RevolutionSurface {
    pub curve: Curve,
    pub axis_origin: Point3,
    pub axis_direction: Vec3,
    /// u（旋转角）方向参数域；缺省 = `[0, 2π]`。
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub u_domain: Option<[f64; 2]>,
    /// v（轮廓参数）方向参数域；缺省 = 轮廓曲线自然域。
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub v_domain: Option<[f64; 2]>,
}

/// 线性拉伸曲面：轮廓曲线沿 `vector` 平移。
///
/// `u_domain` / `v_domain` 语义同 [`RevolutionSurface`]：缺省时 u 无界、v 为
/// 轮廓自然域；3dm（`ON_Extrusion`）导入的有限路径会显式记录 `u ∈ [0, 1]`。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ExtrusionSurface {
    pub profile: Curve,
    pub vector: Vec3,
    /// u（沿 `vector` 的比例）参数域；缺省 = 无界。
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub u_domain: Option<[f64; 2]>,
    /// v（轮廓参数）方向参数域；缺省 = 轮廓曲线自然域。
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub v_domain: Option<[f64; 2]>,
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
    fn domain_info_reports_periodic_seam_and_stored_domains() {
        // 圆柱：u 整周期、v 无界。
        let cylinder = Surface::Cylinder(CylinderSurface {
            origin: Point3::ORIGIN,
            axis: Vec3::Z,
            x_axis: Vec3::X,
            radius: 1.0,
        });
        let info = cylinder.domain_info();
        assert_eq!(
            info.natural,
            Some(([0.0, TAU], [f64::NEG_INFINITY, f64::INFINITY]))
        );
        assert!(info.periodic_u);
        assert!(!info.periodic_v);
        assert_eq!(info.seam_u, Some(0.0));
        assert_eq!(info.seam_v, None);

        // 平面无界：没有自然矩形域。
        let plane = Surface::Plane(PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        });
        assert_eq!(plane.natural_domain(), None);
        assert_eq!(plane.seam(), (None, None));

        // 旋转曲面：显式域优先；周期/接缝从域推导。
        let revolution = Surface::Revolution(RevolutionSurface {
            curve: Curve::Line(crate::curve::LineCurve {
                reversed: false,
                start: Point3::new(1.0, 0.0, 0.0),
                end: Point3::new(1.0, 0.0, 2.0),
            }),
            axis_origin: Point3::ORIGIN,
            axis_direction: Vec3::Z,
            u_domain: Some([0.0, 1.0]),
            v_domain: Some([0.0, 2.0]),
        });
        let info = revolution.domain_info();
        assert_eq!(info.natural, Some(([0.0, 1.0], [0.0, 2.0])));
        assert!(info.periodic_u);
        assert_eq!(info.seam_u, Some(0.0));

        // 拉伸曲面：缺省 u 无界，显式 uDomain 可给出有限路径域。
        let extrusion = Surface::Extrusion(ExtrusionSurface {
            profile: Curve::Line(crate::curve::LineCurve {
                reversed: false,
                start: Point3::ORIGIN,
                end: Point3::new(0.0, 1.0, 0.0),
            }),
            vector: Vec3::X,
            u_domain: Some([0.0, 1.0]),
            v_domain: None,
        });
        assert_eq!(extrusion.natural_domain(), Some(([0.0, 1.0], [0.0, 1.0])));
        assert_eq!(extrusion.periodic(), (false, false));
    }

    #[test]
    fn nurbs_surface_knot_domain_is_exposed() {
        let nurbs = NurbsSurface {
            degree_u: 1,
            degree_v: 1,
            knots_u: vec![2.0, 2.0, 5.0, 5.0],
            knots_v: vec![-1.0, -1.0, 1.0, 1.0],
            control_points: vec![
                vec![Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)],
                vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
            ],
            weights: Vec::new(),
            rational: false,
            periodic_u: false,
            periodic_v: false,
        };
        assert_eq!(nurbs.knot_domain(), Some(([2.0, 5.0], [-1.0, 1.0])));
        let surface = Surface::Nurbs(nurbs);
        assert_eq!(surface.natural_domain(), Some(([2.0, 5.0], [-1.0, 1.0])));
        assert_eq!(surface.seam(), (None, None));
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

    fn line_curve(start: Point3, end: Point3) -> Curve {
        Curve::Line(crate::curve::LineCurve {
            reversed: false,
            start,
            end,
        })
    }

    fn empty_polycurve() -> Curve {
        // 空复合曲线的自然域为 None，用来覆盖“域缺省时回退 [0,1]”的分支。
        Curve::PolyCurve(crate::curve::PolyCurve {
            reversed: false,
            segments: Vec::new(),
            segment_domains: Vec::new(),
            continuity: Vec::new(),
            closed: false,
        })
    }

    fn curved_surface(kind: &str) -> Surface {
        match kind {
            "cylinder" => Surface::Cylinder(CylinderSurface {
                origin: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::X,
                radius: 1.0,
            }),
            "cone" => Surface::Cone(ConeSurface {
                apex: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::X,
                half_angle: 0.5,
            }),
            "sphere" => Surface::Sphere(SphereSurface {
                center: Point3::ORIGIN,
                radius: 1.0,
            }),
            "torus" => Surface::Torus(TorusSurface {
                center: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::X,
                major_radius: 2.0,
                minor_radius: 0.5,
            }),
            other => panic!("未知曲面 {other}"),
        }
    }

    #[test]
    fn kind_names_cover_every_variant() {
        assert_eq!(
            Surface::Plane(PlaneSurface {
                origin: Point3::ORIGIN,
                normal: Vec3::Z,
                x_axis: Vec3::X,
            })
            .kind(),
            "plane"
        );
        assert_eq!(curved_surface("cylinder").kind(), "cylinder");
        assert_eq!(curved_surface("cone").kind(), "cone");
        assert_eq!(curved_surface("sphere").kind(), "sphere");
        assert_eq!(curved_surface("torus").kind(), "torus");
        assert_eq!(
            Surface::Nurbs(NurbsSurface {
                degree_u: 1,
                degree_v: 1,
                knots_u: Vec::new(),
                knots_v: Vec::new(),
                control_points: Vec::new(),
                weights: Vec::new(),
                rational: false,
                periodic_u: false,
                periodic_v: false,
            })
            .kind(),
            "nurbs"
        );
        assert_eq!(
            Surface::Revolution(RevolutionSurface {
                curve: line_curve(Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)),
                axis_origin: Point3::ORIGIN,
                axis_direction: Vec3::Z,
                u_domain: None,
                v_domain: None,
            })
            .kind(),
            "revolution"
        );
        assert_eq!(
            Surface::Extrusion(ExtrusionSurface {
                profile: line_curve(Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)),
                vector: Vec3::X,
                u_domain: None,
                v_domain: None,
            })
            .kind(),
            "extrusion"
        );
    }

    #[test]
    fn analytic_natural_domains_match_opennurbs_conventions() {
        assert_eq!(
            curved_surface("cylinder").natural_domain(),
            Some(([0.0, TAU], [f64::NEG_INFINITY, f64::INFINITY]))
        );
        assert_eq!(
            curved_surface("cone").natural_domain(),
            Some(([0.0, TAU], [f64::NEG_INFINITY, f64::INFINITY]))
        );
        assert_eq!(
            curved_surface("sphere").natural_domain(),
            Some(([0.0, TAU], [-FRAC_PI_2, FRAC_PI_2]))
        );
        assert_eq!(
            curved_surface("torus").natural_domain(),
            Some(([0.0, TAU], [0.0, TAU]))
        );
    }

    #[test]
    fn periodic_flags_match_geometry() {
        assert_eq!(curved_surface("cylinder").periodic(), (true, false));
        assert_eq!(curved_surface("cone").periodic(), (true, false));
        assert_eq!(curved_surface("sphere").periodic(), (true, false));
        assert_eq!(curved_surface("torus").periodic(), (true, true));
        assert_eq!(
            Surface::Plane(PlaneSurface {
                origin: Point3::ORIGIN,
                normal: Vec3::Z,
                x_axis: Vec3::X,
            })
            .periodic(),
            (false, false)
        );
        assert_eq!(
            Surface::Extrusion(ExtrusionSurface {
                profile: line_curve(Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)),
                vector: Vec3::X,
                u_domain: None,
                v_domain: None,
            })
            .periodic(),
            (false, false)
        );
        assert_eq!(
            Surface::Revolution(RevolutionSurface {
                curve: line_curve(Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)),
                axis_origin: Point3::ORIGIN,
                axis_direction: Vec3::Z,
                u_domain: None,
                v_domain: None,
            })
            .periodic(),
            (true, false)
        );

        // NURBS 的周期标志来自数据本身。
        let nurbs = Surface::Nurbs(NurbsSurface {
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
            periodic_u: true,
            periodic_v: true,
        });
        assert_eq!(nurbs.periodic(), (true, true));
    }

    #[test]
    fn seams_are_period_start_or_none() {
        // 圆柱/球：只有 u 周期，接缝 = u 域起点 0。
        assert_eq!(curved_surface("cylinder").seam(), (Some(0.0), None));
        assert_eq!(curved_surface("sphere").seam(), (Some(0.0), None));
        // 圆环：两个方向都周期，v 接缝也是 0。
        assert_eq!(curved_surface("torus").seam(), (Some(0.0), Some(0.0)));
        // 平面无周期也无接缝。
        assert_eq!(
            Surface::Plane(PlaneSurface {
                origin: Point3::ORIGIN,
                normal: Vec3::Z,
                x_axis: Vec3::X,
            })
            .seam(),
            (None, None)
        );
        // 旋转曲面显式 u 域时接缝仍取域起点。
        let revolution = Surface::Revolution(RevolutionSurface {
            curve: line_curve(Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)),
            axis_origin: Point3::ORIGIN,
            axis_direction: Vec3::Z,
            u_domain: Some([1.0, 4.0]),
            v_domain: None,
        });
        assert_eq!(revolution.seam(), (Some(1.0), None));

        // NURBS 周期但结点不足以确定域：周期为真、接缝为 None。
        let incomplete = Surface::Nurbs(NurbsSurface {
            degree_u: 1,
            degree_v: 1,
            knots_u: Vec::new(),
            knots_v: Vec::new(),
            control_points: Vec::new(),
            weights: Vec::new(),
            rational: false,
            periodic_u: true,
            periodic_v: true,
        });
        assert_eq!(incomplete.periodic(), (true, true));
        assert_eq!(incomplete.natural_domain(), None);
        assert_eq!(incomplete.seam(), (None, None));
    }

    #[test]
    fn domain_info_snapshot_contains_all_fields() {
        let info = curved_surface("torus").domain_info();
        assert_eq!(info.natural, Some(([0.0, TAU], [0.0, TAU])));
        assert!(info.periodic_u && info.periodic_v);
        assert_eq!(info.seam_u, Some(0.0));
        assert_eq!(info.seam_v, Some(0.0));

        // 快照可 JSON 往返（camelCase 字段名）。
        let text = serde_json::to_string(&info).unwrap();
        assert!(text.contains("\"periodicU\":true"), "{text}");
        assert!(text.contains("\"seamV\":0.0"), "{text}");
        let parsed: SurfaceDomainInfo = serde_json::from_str(&text).unwrap();
        assert_eq!(parsed, info);
    }

    #[test]
    fn revolution_domains_fall_back_to_curve_and_whole_turn() {
        // 两个域都缺省：u = 整周，v = 轮廓自然域。
        let revolution = Surface::Revolution(RevolutionSurface {
            curve: line_curve(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 2.0)),
            axis_origin: Point3::ORIGIN,
            axis_direction: Vec3::Z,
            u_domain: None,
            v_domain: None,
        });
        assert_eq!(revolution.natural_domain(), Some(([0.0, TAU], [0.0, 1.0])));

        // 轮廓曲线无自然域时再回退 [0,1]。
        let revolution = Surface::Revolution(RevolutionSurface {
            curve: empty_polycurve(),
            axis_origin: Point3::ORIGIN,
            axis_direction: Vec3::Z,
            u_domain: None,
            v_domain: None,
        });
        assert_eq!(revolution.natural_domain(), Some(([0.0, TAU], [0.0, 1.0])));

        // 显式 v 域优先于轮廓自然域。
        let revolution = Surface::Revolution(RevolutionSurface {
            curve: line_curve(Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)),
            axis_origin: Point3::ORIGIN,
            axis_direction: Vec3::Z,
            u_domain: None,
            v_domain: Some([2.0, 5.0]),
        });
        assert_eq!(revolution.natural_domain(), Some(([0.0, TAU], [2.0, 5.0])));
    }

    #[test]
    fn extrusion_domains_default_to_unbounded_path() {
        let extrusion = Surface::Extrusion(ExtrusionSurface {
            profile: line_curve(Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)),
            vector: Vec3::X,
            u_domain: None,
            v_domain: None,
        });
        assert_eq!(
            extrusion.natural_domain(),
            Some(([f64::NEG_INFINITY, f64::INFINITY], [0.0, 1.0]))
        );

        // 轮廓无自然域时 v 回退 [0,1]。
        let extrusion = Surface::Extrusion(ExtrusionSurface {
            profile: empty_polycurve(),
            vector: Vec3::X,
            u_domain: Some([0.0, 1.0]),
            v_domain: None,
        });
        assert_eq!(extrusion.natural_domain(), Some(([0.0, 1.0], [0.0, 1.0])));
    }

    #[test]
    fn nurbs_domain_none_when_knots_are_insufficient() {
        let nurbs = NurbsSurface {
            degree_u: 2,
            degree_v: 1,
            knots_u: vec![0.0, 1.0],
            knots_v: Vec::new(),
            control_points: vec![vec![Point3::ORIGIN]],
            weights: Vec::new(),
            rational: false,
            periodic_u: false,
            periodic_v: false,
        };
        assert_eq!(nurbs.control_count_v(), 1);
        // 结点数不足以取 U[degree] / U[control_count]。
        assert_eq!(nurbs.knot_domain_u(), None);
        assert_eq!(nurbs.knot_domain_v(), None);
        assert_eq!(nurbs.knot_domain(), None);
        // 控制点网格为空时 v 向控制点数为 0。
        let empty = NurbsSurface {
            degree_u: 1,
            degree_v: 1,
            knots_u: Vec::new(),
            knots_v: Vec::new(),
            control_points: Vec::new(),
            weights: Vec::new(),
            rational: false,
            periodic_u: false,
            periodic_v: false,
        };
        assert_eq!(empty.control_count_u(), 0);
        assert_eq!(empty.control_count_v(), 0);
        assert_eq!(Surface::Nurbs(empty).natural_domain(), None);
    }
}
