//! B-Rep 数据模型（ON_Brep 语义）。
//!
//! 拓扑采用**扁平数组 + 索引**表示，和 ON_Brep 的 `m_S/m_C/m_T/m_L/m_F/m_E/m_V`
//! 表一致：`Brep { surfaces, curves, trims, loops, faces, edges, vertices, shells, ... }`。
//! 3dm sidecar 有两种行：
//! - 旧行（无 `topology`）：嵌套 face → loops → trims，曲线内联，导入后
//!   `edges/vertices/shells` 为空、`flags.topologyComplete=false`；
//! - 新行（有 `topology`）：全局索引表，导入后完整填充并置 `topologyComplete=true`。

use serde::{Deserialize, Serialize};

use crate::error::ValidationErrors;
use crate::math::Point3;

fn default_tolerance() -> f64 {
    1e-6
}

/// 环类型：`outer` 或 `inner`。
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum LoopKind {
    Outer,
    Inner,
}

/// 环：引用若干 trim（顺序即环的走向）。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Loop {
    pub kind: LoopKind,
    /// `trims` 表下标；顺序即遍历方向。
    pub trims: Vec<usize>,
}

/// 一条 trim：2D 参数曲线、3D 边曲线、所属 edge 以及使用方向。
///
/// `start` / `end` 是 3dm 旧行额外提供的 3D 端点（用于环闭合校验与回写）；
/// `topology` 行的 trim 不带端点，由 [`crate::brep::Brep::trim_start_point`] 从
/// edge 顶点推导。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Trim {
    /// `curves` 表下标，2D `(u, v)` 参数曲线。
    #[serde(rename = "curve2d", default, skip_serializing_if = "Option::is_none")]
    pub curve_2d: Option<usize>,
    /// `curves` 表下标，3D 边曲线（`topology` 行与 `edge.curve` 相同）。
    #[serde(rename = "curve3d", default, skip_serializing_if = "Option::is_none")]
    pub curve_3d: Option<usize>,
    /// `edges` 表下标；旧 3dm 行不填。
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub edge: Option<usize>,
    /// 使用方向是否与曲线自然方向相反。
    ///
    /// `topology` 行里 sidecar 给的是 `m_bRev3d`（相对 edge 方向），导入时已与
    /// `edge.domain` 的递减方向异或成“相对曲线参数方向”，与旧行口径一致。
    #[serde(default)]
    pub reversed: bool,
    /// trim 容差（建模单位）。
    #[serde(default = "default_tolerance")]
    pub tolerance: f64,
    /// 3dm 旧行给出的 3D 起点。
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start: Option<Point3>,
    /// 3dm 旧行给出的 3D 终点。
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub end: Option<Point3>,
}

/// 面：一张曲面 + 若干环。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Face {
    /// `surfaces` 表下标。
    pub surface: usize,
    /// `loops` 表下标；至少 1 个，且 outer 环唯一。
    pub loops: Vec<usize>,
    /// 面方向是否与曲面法向相反。
    #[serde(default)]
    pub reversed: bool,
}

/// 边：一条 3D 曲线 + 可选起止顶点。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Edge {
    /// `curves` 表下标。
    pub curve: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vertex_start: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vertex_end: Option<usize>,
    #[serde(default = "default_tolerance")]
    pub tolerance: f64,
    /// 边在曲线参数空间的区间，**按边自身方向排列**：`[t0, t1]` 递增表示边与
    /// 曲线参数同向，递减表示反向。3dm `topology` 提供；其它来源可留空。
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub domain: Option<[f64; 2]>,
}

impl Edge {
    /// 边方向是否与曲线参数方向相反（`domain` 递减）。
    pub fn reversed_relative_to_curve(&self) -> bool {
        self.domain.is_some_and(|domain| domain[0] > domain[1])
    }
}

/// 壳：一组通过共享边连通的面。
///
/// `closed` 表示该壳没有裸边（每条边至少被两条 trim 使用）；由 3dm
/// `topology.shells[].closed` 提供，几何正确性（是否真的封闭）不做求值验证。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Shell {
    /// `faces` 表下标。
    pub faces: Vec<usize>,
    #[serde(default)]
    pub closed: bool,
}

/// 顶点。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Vertex {
    pub point: Point3,
    #[serde(default = "default_tolerance")]
    pub tolerance: f64,
}

/// Brep 级标志。
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct BrepFlags {
    /// 是否闭合实体。
    #[serde(default)]
    pub solid: bool,
    /// 是否闭合（不一定是实体）。
    #[serde(default)]
    pub closed: bool,
    /// 拓扑是否完整（有 edges/vertices/shells）。
    ///
    /// 3dm `topology` 行导入后为 `true`；没有 `topology` 的旧行仍为 `false`。
    /// 手工构造的 Brep 默认 `true`。
    #[serde(default = "default_true")]
    pub topology_complete: bool,
    /// 曲面在 u 方向是否周期；`None` 表示上游未提供（不猜，如 ON_Brep 无全局
    /// 周期标志时）。
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub periodic_u: Option<bool>,
    /// 曲面在 v 方向是否周期；语义同 `periodic_u`。
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub periodic_v: Option<bool>,
}

fn default_true() -> bool {
    true
}

impl Default for BrepFlags {
    fn default() -> Self {
        Self {
            solid: false,
            closed: false,
            topology_complete: true,
            periodic_u: None,
            periodic_v: None,
        }
    }
}

/// 规模统计，便于 sidecar 输出和测试断言。
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct BrepCounts {
    pub surfaces: usize,
    pub curves: usize,
    pub trims: usize,
    pub loops: usize,
    pub faces: usize,
    pub edges: usize,
    pub vertices: usize,
}

/// 中性 B-Rep。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Brep {
    pub surfaces: Vec<crate::surface::Surface>,
    pub curves: Vec<crate::curve::Curve>,
    pub trims: Vec<Trim>,
    pub loops: Vec<Loop>,
    pub faces: Vec<Face>,
    #[serde(default)]
    pub edges: Vec<Edge>,
    #[serde(default)]
    pub vertices: Vec<Vertex>,
    /// 壳表；没有 `topology` 的旧 3dm 行为空（空表不序列化，保持旧 JSON 不变）。
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub shells: Vec<Shell>,
    /// 全局建模容差。
    #[serde(default = "default_tolerance")]
    pub tolerance: f64,
    #[serde(default)]
    pub flags: BrepFlags,
}

impl Default for Brep {
    fn default() -> Self {
        Self {
            surfaces: Vec::new(),
            curves: Vec::new(),
            trims: Vec::new(),
            loops: Vec::new(),
            faces: Vec::new(),
            edges: Vec::new(),
            vertices: Vec::new(),
            shells: Vec::new(),
            tolerance: default_tolerance(),
            flags: BrepFlags::default(),
        }
    }
}

impl Brep {
    pub fn new(tolerance: f64) -> Self {
        Self {
            tolerance,
            ..Self::default()
        }
    }

    pub fn counts(&self) -> BrepCounts {
        BrepCounts {
            surfaces: self.surfaces.len(),
            curves: self.curves.len(),
            trims: self.trims.len(),
            loops: self.loops.len(),
            faces: self.faces.len(),
            edges: self.edges.len(),
            vertices: self.vertices.len(),
        }
    }

    /// 校验索引范围、NURBS 结点/权重、环闭合、容差、outer 唯一性等。
    pub fn validate(&self) -> Result<(), ValidationErrors> {
        crate::validate::validate_brep(self)
    }

    /// 取 trim 的 3D 起点。
    ///
    /// 优先级：`trim.start`（3dm 旧行）→ 所属 edge 的起止顶点（topology 行，
    /// 按 `trim.reversed` 与 `edge.domain` 的组合方向选端点）→ clamped 3D 曲线
    /// 的首个（按方向）控制点。
    pub fn trim_start_point(&self, trim_index: usize) -> Option<Point3> {
        let trim = self.trims.get(trim_index)?;
        if trim.start.is_some() {
            return trim.start;
        }
        if let Some(point) = self.trim_edge_vertex(trim, true) {
            return Some(point);
        }
        trim.curve_3d
            .and_then(|curve| self.curves.get(curve))
            .and_then(crate::curve::Curve::directed_start)
    }

    /// 取 trim 的 3D 终点；优先级同 [`Brep::trim_start_point`]。
    pub fn trim_end_point(&self, trim_index: usize) -> Option<Point3> {
        let trim = self.trims.get(trim_index)?;
        if trim.end.is_some() {
            return trim.end;
        }
        if let Some(point) = self.trim_edge_vertex(trim, false) {
            return Some(point);
        }
        trim.curve_3d
            .and_then(|curve| self.curves.get(curve))
            .and_then(crate::curve::Curve::directed_end)
    }

    /// 用 edge 的起止顶点求 trim 的 3D 端点。
    ///
    /// `trim.reversed` 是相对曲线参数方向的方向；`edge.domain` 递减表示 edge
    /// 相对曲线反向。两者异或后得到 trim 相对 edge 的方向，再取对应 vertex。
    fn trim_edge_vertex(&self, trim: &Trim, start: bool) -> Option<Point3> {
        let edge = self.edges.get(trim.edge?)?;
        let trim_reversed_to_edge = trim.reversed ^ edge.reversed_relative_to_curve();
        let vertex_index = if start == !trim_reversed_to_edge {
            edge.vertex_start
        } else {
            edge.vertex_end
        };
        vertex_index
            .and_then(|index| self.vertices.get(index))
            .map(|vertex| vertex.point)
    }
}

/// 便捷构造：从点列表建一个顶点。
pub fn vertex(point: Point3) -> Vertex {
    Vertex {
        point,
        tolerance: default_tolerance(),
    }
}

/// 便捷构造：直线边。
pub fn line_edge(start: Point3, end: Point3) -> crate::curve::LineCurve {
    crate::curve::LineCurve {
        reversed: false,
        start,
        end,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_are_sane() {
        let brep = Brep::default();
        assert_eq!(brep.tolerance, 1e-6);
        assert!(brep.flags.topology_complete);
        assert!(!brep.flags.solid);
        assert_eq!(brep.counts(), BrepCounts::default());
    }

    #[test]
    fn trim_json_uses_curve2d_and_curve3d_keys() {
        let trim = Trim {
            curve_2d: Some(1),
            curve_3d: Some(2),
            edge: None,
            reversed: true,
            tolerance: 1e-6,
            start: Some(Point3::ORIGIN),
            end: None,
        };
        let value = serde_json::to_value(&trim).unwrap();
        assert_eq!(value["curve2d"], 1);
        assert_eq!(value["curve3d"], 2);
        assert_eq!(value["reversed"], true);
        assert!(value.get("edge").is_none());
        assert!(value.get("end").is_none());
    }
}
