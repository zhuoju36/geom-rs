//! B-Rep 数据模型（ON_Brep 语义）。
//!
//! 拓扑采用**扁平数组 + 索引**表示，和 ON_Brep 的 `m_S/m_C/m_T/m_L/m_F/m_E/m_V`
//! 表一致：`Brep { surfaces, curves, trims, loops, faces, edges, vertices, shells, ... }`。
//! 3dm sidecar 有两种行：
//! - 旧行（无 `topology`）：嵌套 face → loops → trims，曲线内联，导入后
//!   `edges/vertices/shells` 为空、`flags.topologyComplete=false`；
//! - 新行（有 `topology`）：全局索引表，导入后完整填充并置 `topologyComplete=true`。

use std::collections::BTreeMap;

use serde::ser::SerializeSeq;
use serde::{Deserialize, Deserializer, Serialize, Serializer};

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

/// 面：一张曲面 + 若干环 + 可选自然域与裁剪历史。
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Face {
    /// `surfaces` 表下标。
    pub surface: usize,
    /// `loops` 表下标；至少 1 个，且 outer 环唯一。
    pub loops: Vec<usize>,
    /// 面方向是否与曲面法向相反。
    #[serde(default)]
    pub reversed: bool,
    /// 底层曲面的未修剪域（可能来自曲面自然域，也可能由原外环包围盒推导）。
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub natural_domain: Option<NaturalDomain>,
    /// 裁剪历史；未裁剪的面为空。
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub trim_history: Option<TrimHistory>,
}

impl Face {
    /// 构造不带附加域与裁剪历史的平面/拓扑面。
    pub fn new(surface: usize, loops: Vec<usize>, reversed: bool) -> Self {
        Self {
            surface,
            loops,
            reversed,
            natural_domain: None,
            trim_history: None,
        }
    }
}

/// 曲面自然参数域（面未修剪时的 `(u, v)` 矩形域）。
///
/// M4.1 的 trim 在裁剪前把面域记录到 [`FaceAttributes::natural_domain`]，
/// untrim 据此恢复；两段区间均要求有限且**递增**（`low < high`）。
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct NaturalDomain {
    pub u: [f64; 2],
    pub v: [f64; 2],
}

impl NaturalDomain {
    pub const fn new(u: [f64; 2], v: [f64; 2]) -> Self {
        Self { u, v }
    }

    /// 是否所有端点有限且区间递增。
    pub fn is_valid(&self) -> bool {
        self.u[0].is_finite()
            && self.u[1].is_finite()
            && self.v[0].is_finite()
            && self.v[1].is_finite()
            && self.u[0] < self.u[1]
            && self.v[0] < self.v[1]
    }

    /// 参数点是否落在域内（含边界）。
    pub fn contains(&self, u: f64, v: f64) -> bool {
        u >= self.u[0] && u <= self.u[1] && v >= self.v[0] && v <= self.v[1]
    }

    pub fn u_span(&self) -> f64 {
        self.u[1] - self.u[0]
    }

    pub fn v_span(&self) -> f64 {
        self.v[1] - self.v[0]
    }
}

/// trim 历史：记录裁剪前的环，供 untrim 精确恢复。
///
/// `original_loops` 是**裁剪前** `loops` 表下标的集合（按面原来的环顺序）；
/// trim 会保留这些环对象，因此历史在同一个 Brep 内（含 JSON round-trip）
/// 仍然有效。未修剪自然域直接保存在 [`Face::natural_domain`]。
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct TrimHistory {
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub original_loops: Vec<Vec<usize>>,
}

/// 面级附加属性视图（便于整体读写 [`Face::natural_domain`] 与 [`Face::trim_history`]）。
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct FaceAttributes {
    /// 底层曲面的未修剪域（可能来自曲面自然域，也可能由原外环包围盒推导）。
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub natural_domain: Option<NaturalDomain>,
    /// 裁剪历史；未裁剪的面为空。
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub trim_history: Option<TrimHistory>,
}

/// v1 历史 JSON 迁移用中间结构（v2 直接把 `naturalDomain`/`trimHistory` 内聚在 `Face` 上）。
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
struct LegacyFaceAttributes {
    #[serde(default)]
    natural_domain: Option<NaturalDomain>,
    #[serde(default)]
    trim_history: Option<LegacyTrimHistory>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
struct LegacyTrimHistory {
    #[serde(default)]
    original_loops: Vec<Vec<usize>>,
    #[serde(default)]
    natural_domain: Option<NaturalDomain>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
struct LegacyCurveAttributes {
    #[serde(default)]
    source_domain: Option<[f64; 2]>,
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
#[derive(Clone, Debug, PartialEq)]
pub struct Brep {
    pub surfaces: Vec<crate::surface::Surface>,
    pub curves: Vec<crate::curve::Curve>,
    pub trims: Vec<Trim>,
    pub loops: Vec<Loop>,
    pub faces: Vec<Face>,
    pub edges: Vec<Edge>,
    pub vertices: Vec<Vertex>,
    /// 壳表；没有 `topology` 的旧 3dm 行为空（空表不序列化，保持旧 JSON 不变）。
    pub shells: Vec<Shell>,
    /// 稀疏曲线源参数域映射（`curve_index -> sourceDomain`），序列化时内联到 `curves[i].sourceDomain`。
    pub curve_source_domains: BTreeMap<usize, [f64; 2]>,
    /// 全局建模容差。
    pub tolerance: f64,
    pub flags: BrepFlags,
}

struct CurvesOut<'a> {
    curves: &'a [crate::curve::Curve],
    source_domains: &'a BTreeMap<usize, [f64; 2]>,
}

impl Serialize for CurvesOut<'_> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let mut seq = serializer.serialize_seq(Some(self.curves.len()))?;
        for (index, curve) in self.curves.iter().enumerate() {
            if let Some(domain) = self.source_domains.get(&index) {
                let mut value = serde_json::to_value(curve).map_err(serde::ser::Error::custom)?;
                if let Some(map) = value.as_object_mut() {
                    map.insert(
                        "sourceDomain".to_string(),
                        serde_json::json!([domain[0], domain[1]]),
                    );
                }
                seq.serialize_element(&value)?;
            } else {
                seq.serialize_element(curve)?;
            }
        }
        seq.end()
    }
}

impl Serialize for Brep {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        #[derive(Serialize)]
        #[serde(rename_all = "camelCase")]
        struct BrepOut<'a> {
            surfaces: &'a [crate::surface::Surface],
            curves: CurvesOut<'a>,
            trims: &'a [Trim],
            loops: &'a [Loop],
            faces: &'a [Face],
            edges: &'a [Edge],
            vertices: &'a [Vertex],
            #[serde(skip_serializing_if = "Vec::is_empty")]
            shells: &'a Vec<Shell>,
            tolerance: f64,
            flags: BrepFlags,
        }

        BrepOut {
            surfaces: &self.surfaces,
            curves: CurvesOut {
                curves: &self.curves,
                source_domains: &self.curve_source_domains,
            },
            trims: &self.trims,
            loops: &self.loops,
            faces: &self.faces,
            edges: &self.edges,
            vertices: &self.vertices,
            shells: &self.shells,
            tolerance: self.tolerance,
            flags: self.flags,
        }
        .serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for Brep {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        #[derive(Deserialize)]
        #[serde(rename_all = "camelCase")]
        struct BrepIn {
            surfaces: Vec<crate::surface::Surface>,
            curves: Vec<serde_json::Value>,
            trims: Vec<Trim>,
            loops: Vec<Loop>,
            faces: Vec<Face>,
            #[serde(default)]
            edges: Vec<Edge>,
            #[serde(default)]
            vertices: Vec<Vertex>,
            #[serde(default)]
            shells: Vec<Shell>,
            /// v1 历史平行表兼容读取。
            #[serde(default)]
            face_attributes: Vec<LegacyFaceAttributes>,
            /// v1 历史平行表兼容读取。
            #[serde(default)]
            curve_attributes: Vec<LegacyCurveAttributes>,
            #[serde(default = "default_tolerance")]
            tolerance: f64,
            #[serde(default)]
            flags: BrepFlags,
        }

        let input = BrepIn::deserialize(deserializer)?;
        let mut curves = Vec::with_capacity(input.curves.len());
        let mut curve_source_domains = BTreeMap::new();
        for (index, mut item) in input.curves.into_iter().enumerate() {
            if let Some(map) = item.as_object_mut() {
                if let Some(domain_val) = map.remove("sourceDomain") {
                    if !domain_val.is_null() {
                        let domain: [f64; 2] =
                            serde_json::from_value(domain_val).map_err(serde::de::Error::custom)?;
                        curve_source_domains.insert(index, domain);
                    }
                }
            }
            let curve: crate::curve::Curve =
                serde_json::from_value(item).map_err(serde::de::Error::custom)?;
            curves.push(curve);
        }

        let mut faces = input.faces;
        for (index, legacy) in input.face_attributes.into_iter().enumerate() {
            let Some(face) = faces.get_mut(index) else {
                break;
            };
            if face.natural_domain.is_none() {
                face.natural_domain = legacy.natural_domain.or_else(|| {
                    legacy
                        .trim_history
                        .as_ref()
                        .and_then(|history| history.natural_domain)
                });
            }
            if face.trim_history.is_none() {
                if let Some(history) = legacy.trim_history {
                    if !history.original_loops.is_empty() {
                        face.trim_history = Some(TrimHistory {
                            original_loops: history.original_loops,
                        });
                    }
                }
            }
        }
        for (index, legacy) in input.curve_attributes.into_iter().enumerate() {
            if index < curves.len() {
                if let Some(domain) = legacy.source_domain {
                    curve_source_domains.entry(index).or_insert(domain);
                }
            }
        }

        Ok(Self {
            surfaces: input.surfaces,
            curves,
            trims: input.trims,
            loops: input.loops,
            faces,
            edges: input.edges,
            vertices: input.vertices,
            shells: input.shells,
            curve_source_domains,
            tolerance: input.tolerance,
            flags: input.flags,
        })
    }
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
            curve_source_domains: BTreeMap::new(),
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

    /// 取面级附加属性视图；索引越界时返回 `None`。
    pub fn face_attributes(&self, face: usize) -> Option<FaceAttributes> {
        let face = self.faces.get(face)?;
        Some(FaceAttributes {
            natural_domain: face.natural_domain,
            trim_history: face.trim_history.clone(),
        })
    }

    /// 取面的未修剪自然域（没有记录时返回 `None`，由调用方推导）。
    pub fn face_natural_domain(&self, face: usize) -> Option<NaturalDomain> {
        self.faces.get(face)?.natural_domain
    }

    /// 写入面级附加属性；面索引越界时返回 `false`。
    pub fn set_face_attributes(&mut self, face: usize, attributes: FaceAttributes) -> bool {
        let Some(target) = self.faces.get_mut(face) else {
            return false;
        };
        target.natural_domain = attributes.natural_domain;
        target.trim_history = attributes.trim_history;
        true
    }

    /// 写入面的未修剪自然域；面索引越界时返回 `false`。
    pub fn set_face_natural_domain(&mut self, face: usize, domain: NaturalDomain) -> bool {
        let Some(target) = self.faces.get_mut(face) else {
            return false;
        };
        target.natural_domain = Some(domain);
        true
    }

    /// 取类型化曲线的源参数域（未记录时返回 `None`）。
    pub fn curve_source_domain(&self, curve: usize) -> Option<[f64; 2]> {
        self.curve_source_domains.get(&curve).copied()
    }

    /// 记录类型化曲线的源参数域；曲线索引越界或域非法时返回 `false`。
    pub fn set_curve_source_domain(&mut self, curve: usize, domain: [f64; 2]) -> bool {
        if !domain[0].is_finite() || !domain[1].is_finite() || domain[0] >= domain[1] {
            return false;
        }
        if curve >= self.curves.len() {
            return false;
        }
        self.curve_source_domains.insert(curve, domain);
        true
    }

    /// 清除曲线的源参数域记录。
    pub fn clear_curve_source_domain(&mut self, curve: usize) {
        self.curve_source_domains.remove(&curve);
    }

    /// 从另一个 Brep 复制指定曲线的源参数域记录（若存在）。
    pub fn copy_curve_source_domain(&mut self, dst: usize, src_brep: &Brep, src: usize) {
        if let Some(domain) = src_brep.curve_source_domain(src) {
            if dst < self.curves.len() {
                self.curve_source_domains.insert(dst, domain);
            }
        }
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
    fn natural_domain_validation_and_containment() {
        let domain = NaturalDomain::new([0.0, 4.0], [0.0, 3.0]);
        assert!(domain.is_valid());
        assert_eq!(domain.u_span(), 4.0);
        assert_eq!(domain.v_span(), 3.0);
        assert!(domain.contains(2.0, 1.5));
        assert!(!domain.contains(-0.1, 1.5));
        assert!(!NaturalDomain::new([1.0, 1.0], [0.0, 1.0]).is_valid());
        assert!(!NaturalDomain::new([0.0, f64::INFINITY], [0.0, 1.0]).is_valid());
    }

    #[test]
    fn face_attributes_are_skipped_when_absent_and_v1_migrates() {
        let brep = Brep::default();
        let value = serde_json::to_value(&brep).unwrap();
        assert!(
            value.get("faceAttributes").is_none(),
            "v2 不应再输出平行表 faceAttributes：{value}"
        );
        assert!(
            value.get("curveAttributes").is_none(),
            "v2 不应再输出平行表 curveAttributes：{value}"
        );

        let parsed: Brep = serde_json::from_value(value).unwrap();
        assert_eq!(parsed.face_natural_domain(0), None);

        // v1 历史 JSON 仍能迁移读取到 Face / curve_source_domains。
        let legacy = serde_json::json!({
            "surfaces": [],
            "curves": [{ "kind": "line", "start": [0.0, 0.0, 0.0], "end": [1.0, 0.0, 0.0] }],
            "trims": [],
            "loops": [],
            "faces": [{ "surface": 0, "loops": [3], "reversed": false }],
            "faceAttributes": [{
                "naturalDomain": { "u": [0.0, 4.0], "v": [0.0, 3.0] },
                "trimHistory": { "originalLoops": [[3]], "naturalDomain": { "u": [0.0, 4.0], "v": [0.0, 3.0] } }
            }],
            "curveAttributes": [{ "sourceDomain": [2.0, 5.0] }]
        });
        let migrated: Brep = serde_json::from_value(legacy).unwrap();
        assert_eq!(
            migrated.face_natural_domain(0),
            Some(NaturalDomain::new([0.0, 4.0], [0.0, 3.0]))
        );
        assert_eq!(
            migrated.faces[0]
                .trim_history
                .as_ref()
                .map(|h| h.original_loops.clone()),
            Some(vec![vec![3]])
        );
        assert_eq!(migrated.curve_source_domain(0), Some([2.0, 5.0]));
    }

    #[test]
    fn face_attributes_serialize_inline_camel_case_domain_and_history() {
        let mut brep = Brep::default();
        brep.faces.push(Face::new(0, vec![3], false));
        let domain = NaturalDomain::new([0.0, 4.0], [0.0, 3.0]);
        assert!(brep.set_face_attributes(
            0,
            FaceAttributes {
                natural_domain: Some(domain),
                trim_history: Some(TrimHistory {
                    original_loops: vec![vec![3]],
                }),
            }
        ));
        assert_eq!(brep.face_natural_domain(0), Some(domain));

        let value = serde_json::to_value(&brep).unwrap();
        assert!(value.get("faceAttributes").is_none());
        let face_json = &value["faces"][0];
        assert_eq!(
            face_json["naturalDomain"]["u"],
            serde_json::json!([0.0, 4.0])
        );
        assert_eq!(
            face_json["naturalDomain"]["v"],
            serde_json::json!([0.0, 3.0])
        );
        assert_eq!(
            face_json["trimHistory"]["originalLoops"],
            serde_json::json!([[3]])
        );

        let parsed: Brep = serde_json::from_value(value).unwrap();
        assert_eq!(parsed, brep);
    }

    #[test]
    fn curve_source_domains_serialize_inline_and_roundtrip() {
        let mut brep = Brep::default();
        brep.curves
            .push(crate::curve::Curve::Line(crate::curve::LineCurve {
                reversed: false,
                start: Point3::ORIGIN,
                end: Point3::new(1.0, 0.0, 0.0),
            }));
        let value = serde_json::to_value(&brep).unwrap();
        assert!(value.get("curveAttributes").is_none());
        assert!(value["curves"][0].get("sourceDomain").is_none());
        assert_eq!(brep.curve_source_domain(0), None);

        assert!(brep.set_curve_source_domain(0, [2.0, 5.0]));
        assert_eq!(brep.curve_source_domain(0), Some([2.0, 5.0]));
        // 非法域拒绝写入。
        assert!(!brep.set_curve_source_domain(0, [5.0, 2.0]));
        assert!(!brep.set_curve_source_domain(0, [1.0, 1.0]));
        assert_eq!(brep.curve_source_domain(0), Some([2.0, 5.0]));

        let value = serde_json::to_value(&brep).unwrap();
        assert!(value.get("curveAttributes").is_none());
        assert_eq!(
            value["curves"][0]["sourceDomain"],
            serde_json::json!([2.0, 5.0])
        );
        let parsed: Brep = serde_json::from_value(value).unwrap();
        assert_eq!(parsed.curve_source_domain(0), Some([2.0, 5.0]));
        assert_eq!(parsed.curves, brep.curves);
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

    #[test]
    fn curve_source_domain_accessors_and_line_edge() {
        let mut brep = Brep::default();
        assert_eq!(brep.curve_source_domain(0), None);
        assert!(!brep.set_curve_source_domain(0, [0.0, 1.0]));

        let edge_curve = line_edge(Point3::ORIGIN, Point3::new(3.0, 4.0, 0.0));
        assert!(!edge_curve.reversed);
        assert_eq!(edge_curve.start, Point3::ORIGIN);
        assert_eq!(edge_curve.end, Point3::new(3.0, 4.0, 0.0));
        brep.curves.push(crate::curve::Curve::Line(edge_curve));
        brep.curves.push(crate::curve::Curve::Line(line_edge(
            Point3::new(3.0, 4.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
        )));

        assert!(brep.set_curve_source_domain(1, [10.0, 20.0]));
        assert_eq!(brep.curve_source_domain(0), None);
        assert_eq!(brep.curve_source_domain(1), Some([10.0, 20.0]));
        assert!(!brep.set_curve_source_domain(2, [0.0, 1.0]));
        brep.clear_curve_source_domain(1);
        assert_eq!(brep.curve_source_domain(1), None);
    }
}
