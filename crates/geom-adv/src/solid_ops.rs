//! P3 实体算子：面加厚 `thicken`、实体截面 `section`、实体偏移 `offset_solid`。
//!
//! # 为什么放在 `geom-adv` 而不是 `geom-ops`
//!
//! 这三个算子是**实体级**操作：加厚/偏移要复用 `geom-adv` 已有的解析抽壳
//! 装配器（[`crate::shell`] / `shell_general` 的偏移曲面、顶点/边偏移与
//! [`crate::curved::CurvedSolidBuilder`]），截面要复用 `geom-adv` 的
//! 半空间布尔。`geom-adv` 依赖 `geom-ops`，反向依赖会形成循环；若放在
//! `geom-ops` 只能把约 1.7k 行的装配逻辑复制一份，违背“只新增 API、复用已有
//! 实现”的要求。因此公开 API 落在这里，并在 `geom-adv::lib` 重新导出。
//!
//! # 三个算子的实现路径（精度口径）
//!
//! - [`thicken`]：闭合输入直接复用 `shell_solid(brep, -t, &[])`（沿外法向
//!   加厚 = 向外抽壳，解析面精确）；开放输入的每一面用解析偏移曲面
//!   （plane 平移 / cylinder、sphere 半径 ±t），顶点取**所有相邻偏移曲面**的
//!   正交投影交点，边界环用“原始边界 → 偏移边界”的侧壁缝合，最后交给
//!   [`crate::curved::CurvedSolidBuilder`] 装配并要求水密。平面/圆柱解析面
//!   上的直线/圆弧边界是**精确**的；不支持的侧壁（如平面圆盘 → 圆柱带、
//!   球面边界 → 圆锥台）显式返回 `thicken.unsupported`，绝不返回开放壳。
//! - [`section`]：**半空间盒布尔**路径。在平面正侧造一个大盒（顶面精确落在
//!   切割平面上），全平面输入走精确的平面布尔 `difference`，含解析曲面输入
//!   走 `difference_curved`；然后只取结果中落在切割平面上的面，把它们的
//!   **边界 trim**（成对共享的内部切分边剔除）按端点重新串成闭环，去掉共线
//!   分裂点后在平面上补成面片。对全平面输入（盒/多面体）交线是精确直线，
//!   面积误差只有浮点舍入（~1e-15）；对曲面输入，`difference_curved` 的数值
//!   交线默认按弦高 `chord_tolerance=5e-6` 采样成折线，截面边界因此是折线
//!   近似，面积误差随弦高（O(chord²) 量级，实测见模块测试）。这是
//!   **有意的近似**：`section` 不伪造解析边界，误差会写进测试断言。
//!   平面完全在实体外 → 显式 `section.outside`；平面与实体某面共面 →
//!   `section.tangent`；零/非有限法向 → `section.normal`。
//! - [`offset_solid`]：闭合实体每张面沿**外法向**偏移 `distance`（正 = 外扩、
//!   负 = 内缩），顶点取相邻偏移曲面交点、边取相邻偏移曲面解析交线（直线/
//!   圆），再用 `CurvedSolidBuilder` 重新装配。凸性预检（每个顶点必须在每张
//!   面支撑面的外侧）保证凹实体显式返回 `offset.concave`；内缩过深/偏移面
//!   反转/体积非正返回 `offset.self-intersection`。支持范围：凸的
//!   plane/cylinder/sphere 解析实体（含杆件、圆柱、球、D 形柱等）；NURBS/
//!   旋转/拉伸/圆锥/圆环与一般凹实体显式报错。
//!
//! # 误差与“诚实失败”
//!
//! 所有结果都过 `Brep::validate` 与 `naked_edge_count == 0` 检查；体积/面积
//! 由解析积分核对。任何一步失败都返回稳定错误码，不返回开放壳、薄片或自交
//! 实体冒充成功。

use geom_core::codes;
use std::collections::BTreeMap;
use std::fmt;

use geom_core::brep::{Brep, LoopKind, NaturalDomain};
use geom_core::math::{plane_basis, Point3, Transform, Vec3};
use geom_core::surface::PlaneSurface;
use geom_core::Surface;
use geom_nurbs::surface_surface::{
    intersect_surface_surface, IntersectionCurve, SsAnalytic, SsOptions,
};

use crate::curved::{CurvedSolidBuilder, SegmentGeom};
use crate::error::{AdvError, AdvResult};
use crate::planar::PlanarSolid;
use crate::shell::shell_solid;
use crate::shell_general as sg;

/* ───────────────────────── 错误类型 ───────────────────────── */

/// `thicken` 错误：稳定错误码 + 可读中文说明。
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ThickenError {
    /// 稳定错误码，例如 `thicken.thickness`、`thicken.not-watertight`。
    pub code: &'static str,
    /// 面向人的中文说明。
    pub message: String,
}

impl ThickenError {
    fn new(code: &'static str, message: impl Into<String>) -> Self {
        Self {
            code,
            message: message.into(),
        }
    }
}

impl fmt::Display for ThickenError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{}: {}", self.code, self.message)
    }
}

impl std::error::Error for ThickenError {}

/// `section` 错误。
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SectionError {
    /// 稳定错误码，例如 `section.outside`、`section.normal`。
    pub code: &'static str,
    /// 面向人的中文说明。
    pub message: String,
}

impl SectionError {
    fn new(code: &'static str, message: impl Into<String>) -> Self {
        Self {
            code,
            message: message.into(),
        }
    }
}

impl fmt::Display for SectionError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{}: {}", self.code, self.message)
    }
}

impl std::error::Error for SectionError {}

/// `offset_solid` 错误。
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OffsetError {
    /// 稳定错误码，例如 `offset.distance`、`offset.concave`。
    pub code: &'static str,
    /// 面向人的中文说明。
    pub message: String,
}

impl OffsetError {
    fn new(code: &'static str, message: impl Into<String>) -> Self {
        Self {
            code,
            message: message.into(),
        }
    }
}

impl fmt::Display for OffsetError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{}: {}", self.code, self.message)
    }
}

impl std::error::Error for OffsetError {}

fn thicken_error(error: AdvError) -> ThickenError {
    let code = match error.code {
        "solid.thickness" | codes::SHELL_THICKNESS => "thicken.thickness",
        "solid.empty" => "thicken.empty",
        "solid.non-manifold" => "thicken.non-manifold",
        "solid.non-finite" | "blend.non-finite" => "thicken.non-finite",
        "solid.self-intersection" | "shell.self-intersection" | "shell.circle" => {
            "thicken.self-intersection"
        }
        "solid.not-watertight" | "blend.not-watertight" => "thicken.not-watertight",
        "solid.invalid-brep" | "blend.invalid-brep" => "thicken.invalid-brep",
        "solid.unsupported"
        | codes::SHELL_UNSUPPORTED
        | codes::BLEND_UNSUPPORTED
        | "blend.loop"
        | "blend.pcurve"
        | "solid.surface" => "thicken.unsupported",
        "solid.degenerate" | "blend.degenerate-edge" | "blend.loop-not-closed" => {
            "thicken.degenerate"
        }
        _ => "thicken.internal",
    };
    ThickenError {
        code,
        message: error.message,
    }
}

fn offset_error(error: AdvError) -> OffsetError {
    let code = match error.code {
        "solid.thickness" => "offset.distance",
        "solid.concave" => "offset.concave",
        codes::SHELL_THICKNESS
        | "solid.self-intersection"
        | "shell.self-intersection"
        | "shell.circle" => "offset.self-intersection",
        "solid.empty" => "offset.empty",
        "solid.open" => "offset.open",
        "solid.non-manifold" => "offset.non-manifold",
        "solid.non-finite" | "blend.non-finite" => "offset.non-finite",
        "solid.not-watertight" | "blend.not-watertight" => "offset.not-watertight",
        "solid.invalid-brep" | "blend.invalid-brep" => "offset.invalid-brep",
        "solid.unsupported"
        | codes::SHELL_UNSUPPORTED
        | codes::BLEND_UNSUPPORTED
        | "blend.loop"
        | "blend.pcurve"
        | "solid.surface" => "offset.unsupported",
        "solid.degenerate" | "blend.degenerate-edge" | "blend.loop-not-closed" => {
            "offset.degenerate"
        }
        _ => "offset.internal",
    };
    OffsetError {
        code,
        message: error.message,
    }
}

/* ───────────────────────── 公开 API ───────────────────────── */

/// 面/壳加厚成闭合实体：沿**外法向**偏移 `thickness`（必须 > 0），用边界环
/// 生成侧壁并缝合成闭合实体。
///
/// - 输入为开放壳（有裸边）时：原曲面 + 外偏移曲面 + 侧壁，输出**单个闭合
///   实体**（`naked_edges == 0`、`Brep::validate` 通过）；
/// - 输入本身就是闭合实体时：等价于沿外法向抽壳，输出由“原表面（内腔壁）+
///   外偏移表面（外壳）”两个闭合壳围成的实体；
/// - `thickness == 0`、负数、NaN/∞ → `thicken.thickness`；输入为空 →
///   `thicken.empty`；非流形边 → `thicken.non-manifold`；侧壁无法用直线/圆
///   精确表达（如平面圆盘、球面边界） → `thicken.unsupported`；组装不水密 →
///   `thicken.not-watertight`。
///
/// 正方向定义：沿输入面的**外法向**（`face.reversed`/环方向共同决定）偏移。
pub fn thicken(brep: &Brep, thickness: f64) -> Result<Brep, ThickenError> {
    if !thickness.is_finite() || thickness <= 0.0 {
        return Err(ThickenError::new(
            "thicken.thickness",
            format!("加厚厚度必须是有限正数，实际为 {thickness}（负/零厚度无物理意义）"),
        ));
    }
    if brep.faces.is_empty() {
        return Err(ThickenError::new("thicken.empty", "输入 Brep 没有面"));
    }
    let tolerance = brep.tolerance.max(1e-9);
    // 闭合输入：向外抽壳（解析面精确），直接复用已回归的抽壳实现。
    if geom_ops::naked_edges(brep).is_empty() {
        let result = shell_solid(brep, -thickness, &[]).map_err(thicken_error)?;
        if crate::naked_edge_count(&result) != 0 {
            return Err(ThickenError::new(
                "thicken.not-watertight",
                "闭合输入加厚结果存在裸边",
            ));
        }
        return Ok(result);
    }
    let input = SolidInput::extract(brep).map_err(|error| thicken_error(error.error))?;
    let distance = thickness;
    let outer_surfaces = offset_surfaces(&input, distance).map_err(thicken_error)?;
    let outer_vertices =
        offset_vertices(&input, distance).map_err(|error| thicken_error(error.error))?;
    let outer_segments = offset_segments(&input, distance, &outer_vertices)
        .map_err(|error| thicken_error(error.error))?;

    let mut builder = CurvedSolidBuilder::new(tolerance);
    builder.allow_single_edge_loops();
    for (face_index, face) in input.faces.iter().enumerate() {
        let keep_domain = face.keep_natural_domain();
        let outer_loops = face_loops(face, |use_| outer_segments[use_])
            .ok_or_else(|| ThickenError::new("thicken.internal", "偏移边界段缺失（外表面）"))?;
        builder
            .add_face_multi(
                outer_surfaces[face_index].clone(),
                &outer_loops,
                face.outward_sign < 0.0,
                if keep_domain {
                    face.natural_domain
                } else {
                    None
                },
            )
            .map_err(thicken_error)?;
        let inner_loops = face_loops(face, |use_| Some(input.uses[use_].segment))
            .ok_or_else(|| ThickenError::new("thicken.internal", "原始边界段缺失（内表面）"))?;
        builder
            .add_face_multi(
                face.surface.clone(),
                &inner_loops,
                face.outward_sign >= 0.0,
                if keep_domain {
                    face.natural_domain
                } else {
                    None
                },
            )
            .map_err(thicken_error)?;
    }
    // 边界侧壁：每条裸边（恰好使用 1 次）一条。
    for uses in input.uses_by_edge.values() {
        if uses.len() != 1 {
            continue;
        }
        add_boundary_wall(
            &mut builder,
            &input,
            uses[0],
            &outer_segments,
            &outer_vertices,
        )
        .map_err(thicken_error)?;
    }
    let brep = builder.finish(true).map_err(thicken_error)?;
    verify_solid(&brep, tolerance, "thicken").map_err(thicken_error)?;
    Ok(brep)
}

/// 实体 × 平面 → 截面面片（平面上的闭合面，面积可积分）。
///
/// 实现路径见模块文档：半空间盒布尔 → 取切割平面上的面 → 边界环重串 → 在
/// 平面上补面。返回值是**面片**（`flags.solid = false`，没有侧壁/厚度），
/// 不是薄片实体；面积用 [`geom_ops::solid_area`] / [`geom_ops::face_area`]
/// 在返回的 Brep 上积分。
///
/// - 平面完全在实体外 → `section.outside`（明确错误，不返回空 Brep）；
/// - 平面与实体某张平面面共面 → `section.tangent`；
/// - 零/非有限法向、非有限原点 → `section.normal`；
/// - 全平面输入走精确平面布尔（误差 ~1e-15）；曲面输入走
///   `difference_curved`，截面边界是弦高 5e-6 的折线近似（球面斜切实测面积
///   相对误差 ~9.7e-7）；
/// - 已知限制：切割平面与球面赤道这类**解析接缝边**共面时，曲面布尔会把它
///   判成相切/重合（`section.boolean`），平移平面即可；本函数不做静默补面。
pub fn section(
    brep: &Brep,
    plane_origin: Point3,
    plane_normal: Vec3,
) -> Result<Brep, SectionError> {
    if !plane_origin.is_finite() {
        return Err(SectionError::new(
            "section.origin",
            "截面平面原点必须是有限点",
        ));
    }
    let Some(normal) = plane_normal.normalized() else {
        return Err(SectionError::new(
            "section.normal",
            format!("截面平面法向不能为零/非有限向量，实际为 {plane_normal:?}"),
        ));
    };
    if brep.faces.is_empty() {
        return Err(SectionError::new("section.empty", "输入 Brep 没有面"));
    }
    let tolerance = brep.tolerance.max(1e-9);
    // 与输入某张平面面共面：截面退化，显式拒绝（不返回“零厚度截面”）。
    for face in &brep.faces {
        if let Some(Surface::Plane(plane)) = brep.surfaces.get(face.surface) {
            let Some(face_normal) = plane.normal.normalized() else {
                continue;
            };
            if face_normal.dot(normal).abs() > 1.0 - 1e-9
                && (plane_origin - plane.origin).dot(face_normal).abs() <= tolerance * 10.0
            {
                return Err(SectionError::new(
                    "section.tangent",
                    "截面平面与实体已有平面面共面，截面退化（请平移切割平面）",
                ));
            }
        }
    }
    let bounds = geom_ops::brep_bounds(brep);
    if bounds.is_empty() {
        return Err(SectionError::new(
            "section.empty",
            "输入 Brep 没有可用的几何",
        ));
    }
    let diagonal = bounds.size().length().max(1.0);
    let half = diagonal * 2.0 + 1.0;
    let slab = halfspace_box(plane_origin, normal, half)
        .map_err(|error| SectionError::new("section.slab", error.message))?;

    let all_planar = brep
        .faces
        .iter()
        .all(|face| matches!(brep.surfaces.get(face.surface), Some(Surface::Plane(_))));
    let result = if all_planar {
        let first = PlanarSolid::from_brep(brep).map_err(|error| {
            SectionError::new(
                "section.unsupported",
                format!("输入不是可布尔运算的平面实体：{}", error.message),
            )
        })?;
        let second = PlanarSolid::from_brep(&slab).map_err(|error| {
            SectionError::new("section.slab", format!("半空间盒非法：{}", error.message))
        })?;
        crate::difference(&first, &second, &crate::BooleanOptions::default())
            .map_err(|error| {
                SectionError::new(
                    "section.boolean",
                    format!("平面布尔失败：{}", error.message),
                )
            })?
            .brep
    } else {
        crate::difference_curved(brep, &slab, &crate::CurvedBooleanOptions::default())
            .map_err(|error| {
                SectionError::new(
                    "section.boolean",
                    format!("曲面布尔失败：{}", error.message),
                )
            })?
            .brep
    };
    if result.faces.is_empty() {
        return Err(SectionError::new(
            "section.outside",
            "切割平面完全在实体之外（半空间布尔结果为空）",
        ));
    }
    let cap_faces = cap_face_indices(&result, plane_origin, normal, tolerance);
    if cap_faces.is_empty() {
        return Err(SectionError::new(
            "section.outside",
            "切割平面完全在实体之外（布尔结果在平面上没有截面）",
        ));
    }
    let boundary = cap_boundary_loops(&result, &cap_faces, tolerance).map_err(|error| {
        SectionError::new(
            "section.assembly",
            format!("截面边界环重串失败：{}", error.message),
        )
    })?;
    let patch = build_section_patch(plane_origin, normal, &boundary, tolerance)
        .map_err(|error| SectionError::new("section.assembly", error.message))?;
    patch.validate().map_err(|errors| {
        SectionError::new(
            "section.invalid-brep",
            format!("截面面片未通过 geom-core 校验：{errors}"),
        )
    })?;
    Ok(patch)
}

/// 实体按距离偏移：`distance > 0` 外扩、`distance < 0` 内缩（每张面沿外法向
/// 偏移 `|distance|` 后与相邻面重新缝合）。
///
/// 支持范围：凸的 plane/cylinder/sphere 解析实体（单位盒、圆柱、球、D 形柱、
/// 带直边/圆边的凸组合）；输出为闭合实体（`naked_edges == 0`）。
///
/// - `distance == 0`、NaN/∞ → `offset.distance`；
/// - 非闭合输入 → `offset.open`；NURBS/旋转/拉伸/圆锥/圆环面 →
///   `offset.unsupported`；
/// - 凹实体 → `offset.concave`（**不返回自交实体**）；
/// - 内缩过深/偏移面反转/体积非正 → `offset.self-intersection`；
/// - 组装不水密 → `offset.not-watertight`。
///
/// 体积口径：每张面沿外法向移动 `|distance|`，所以单位盒外扩 0.1 的边长是
/// `1 + 2×0.1 = 1.2`（体积 **1.728**）、内缩 0.1 是 `0.8`（体积 **0.512**）。
/// 需求里“外扩 0.1 → 1.1³ = 1.331”对应的是**总边长增加 0.1**（每面 0.05），
/// 不是标准的面偏移距离；`offset_solid(&unit_box, 0.05)` 才会得到 1.331。
/// 这里按标准 CAD 语义实现，并在测试里同时给出两种口径的数字。
pub fn offset_solid(brep: &Brep, distance: f64) -> Result<Brep, OffsetError> {
    if !distance.is_finite() || distance == 0.0 {
        return Err(OffsetError::new(
            "offset.distance",
            format!("偏移距离必须是有限非零数，实际为 {distance}（零距离没有编辑意义）"),
        ));
    }
    if brep.faces.is_empty() {
        return Err(OffsetError::new("offset.empty", "输入 Brep 没有面"));
    }
    let tolerance = brep.tolerance.max(1e-9);
    let open_edges = geom_ops::naked_edges(brep);
    if !open_edges.is_empty() {
        return Err(OffsetError::new(
            "offset.open",
            format!(
                "实体偏移要求闭合输入：存在 {} 条裸边，请先用厚壳/缝合得到闭合实体",
                open_edges.len()
            ),
        ));
    }
    let input = SolidInput::extract(brep).map_err(|error| offset_error(error.error))?;
    require_convex(&input).map_err(offset_error)?;
    let outer_surfaces = offset_surfaces(&input, distance).map_err(offset_error)?;
    let vertices = offset_vertices(&input, distance).map_err(|error| offset_error(error.error))?;
    let segments =
        offset_segments(&input, distance, &vertices).map_err(|error| offset_error(error.error))?;
    let mut builder = CurvedSolidBuilder::new(tolerance);
    builder.allow_single_edge_loops();
    for (face_index, face) in input.faces.iter().enumerate() {
        let loops = face_loops(face, |use_| segments[use_])
            .ok_or_else(|| OffsetError::new("offset.internal", "偏移边界段缺失"))?;
        builder
            .add_face_multi(
                outer_surfaces[face_index].clone(),
                &loops,
                face.outward_sign < 0.0,
                if face.keep_natural_domain() {
                    face.natural_domain
                } else {
                    None
                },
            )
            .map_err(offset_error)?;
    }
    let brep = builder.finish(true).map_err(offset_error)?;
    verify_solid(&brep, tolerance, "offset").map_err(offset_error)?;
    Ok(brep)
}

/// 只抽取 `brep` 中指定面的子 Brep（保留 trim/edge/curve 的精确类型）。
///
/// 仅测试使用（构造开放壳/端盖输入）；不对外公开。
#[cfg(test)]
pub(crate) fn extract_faces(brep: &Brep, faces: &[usize]) -> AdvResult<Brep> {
    let mut output = Brep::new(brep.tolerance);
    output.flags = BrepFlags {
        solid: false,
        closed: false,
        topology_complete: true,
        periodic_u: None,
        periodic_v: None,
    };
    let mut surface_map = vec![None; brep.surfaces.len()];
    let mut curve_map = vec![None; brep.curves.len()];
    let mut edge_map = vec![None; brep.edges.len()];
    let mut vertex_map = vec![None; brep.vertices.len()];
    let mut attributes: Vec<Option<geom_core::FaceAttributes>> = Vec::with_capacity(faces.len());
    for face_index in faces {
        let face = brep.faces.get(*face_index).ok_or_else(|| {
            AdvError::new(
                "solid.face-index",
                format!(
                    "faces[{face_index}] 越界（faces 长度 {}）",
                    brep.faces.len()
                ),
            )
        })?;
        let surface = map_surface(brep, &mut output, &mut surface_map, face.surface)?;
        let mut loop_indices = Vec::with_capacity(face.loops.len());
        for loop_index in &face.loops {
            let loop_ = brep.loops.get(*loop_index).ok_or_else(|| {
                AdvError::new("solid.loop-index", format!("loops[{loop_index}] 越界"))
            })?;
            let mut trims = Vec::with_capacity(loop_.trims.len());
            for trim_index in &loop_.trims {
                let trim = brep.trims.get(*trim_index).ok_or_else(|| {
                    AdvError::new("solid.trim-index", format!("trims[{trim_index}] 越界"))
                })?;
                let curve_2d = match trim.curve_2d {
                    Some(index) => Some(map_curve(brep, &mut output, &mut curve_map, index)?),
                    None => None,
                };
                let curve_3d = match trim.curve_3d {
                    Some(index) => Some(map_curve(brep, &mut output, &mut curve_map, index)?),
                    None => None,
                };
                let edge = match trim.edge {
                    Some(index) => Some(map_edge(
                        brep,
                        &mut output,
                        &mut curve_map,
                        &mut edge_map,
                        &mut vertex_map,
                        index,
                    )?),
                    None => None,
                };
                output.trims.push(Trim {
                    curve_2d,
                    curve_3d,
                    edge,
                    reversed: trim.reversed,
                    tolerance: trim.tolerance,
                    start: trim.start,
                    end: trim.end,
                });
                trims.push(output.trims.len() - 1);
            }
            output.loops.push(Loop {
                kind: loop_.kind,
                trims,
            });
            loop_indices.push(output.loops.len() - 1);
        }
        output.faces.push(Face {
            surface,
            loops: loop_indices,
            reversed: face.reversed,
        });
        attributes.push(brep.face_attributes(*face_index).cloned());
    }
    output.ensure_face_attributes();
    for (slot, attribute) in attributes.into_iter().enumerate() {
        if let Some(attribute) = attribute {
            output.face_attributes[slot] = attribute;
        }
    }
    Ok(output)
}

/* ───────────────────────── 输入提取 ───────────────────────── */

struct Use {
    face: usize,
    segment: SegmentGeom,
    start_vertex: usize,
    end_vertex: usize,
}

struct InputFace {
    /// 已归一化的曲面（`Extrusion` 圆轮廓 → 解析圆柱），参数法向保持原样。
    surface: Surface,
    /// 面外法向相对曲面参数法向的符号（+1 = 同向，−1 = 反向）。
    outward_sign: f64,
    /// 每个环的 `uses` 下标（顺序即环走向，沿曲面参数自然方向）。
    loops: Vec<(LoopKind, Vec<usize>)>,
    natural_domain: Option<NaturalDomain>,
}

impl InputFace {
    /// 只有球面的 `(u, v)` 参数域不会随解析偏移变化；平面/圆柱交给装配器
    /// 从边界重新推导。
    fn keep_natural_domain(&self) -> bool {
        matches!(self.surface, Surface::Sphere(_))
    }
}

struct SolidInput {
    tolerance: f64,
    scale: f64,
    vertices: Vec<Point3>,
    faces: Vec<InputFace>,
    uses: Vec<Use>,
    uses_by_edge: BTreeMap<usize, Vec<usize>>,
    vertex_faces: BTreeMap<usize, Vec<usize>>,
}

impl SolidInput {
    fn extract(brep: &Brep) -> StandardResult<Self> {
        if brep.faces.is_empty() {
            return Err(SolidFailure::new("solid.empty", "输入 Brep 没有面"));
        }
        let tolerance = brep.tolerance.max(1e-9);
        if !tolerance.is_finite() || tolerance <= 0.0 {
            return Err(SolidFailure::new(
                "solid.tolerance",
                format!("Brep 容差非法：{}", brep.tolerance),
            ));
        }
        let mut vertices: Vec<Point3> = Vec::new();
        let weld = |point: Point3, vertices: &mut Vec<Point3>| -> StandardResult<usize> {
            if !point.is_finite() {
                return Err(SolidFailure::new(
                    "solid.non-finite",
                    "输入拓扑存在非有限点",
                ));
            }
            for (index, existing) in vertices.iter().enumerate() {
                if existing.distance_to(point) <= tolerance {
                    return Ok(index);
                }
            }
            vertices.push(point);
            Ok(vertices.len() - 1)
        };
        let mut uses: Vec<Use> = Vec::new();
        let mut uses_by_edge: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        let mut faces = Vec::with_capacity(brep.faces.len());
        for (face_index, face) in brep.faces.iter().enumerate() {
            let raw_surface = brep
                .surfaces
                .get(face.surface)
                .ok_or_else(|| {
                    SolidFailure::new(
                        "solid.surface",
                        format!("faces[{face_index}].surface={} 索引越界", face.surface),
                    )
                })?
                .clone();
            let (surface, converted) = match sg::normalize_surface(&raw_surface) {
                Some(normalized) => (normalized, true),
                None => (raw_surface, false),
            };
            if !matches!(
                surface,
                Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_)
            ) {
                return Err(SolidFailure::new(
                    "solid.unsupported",
                    format!(
                        "faces[{face_index}] 是 {} 曲面；thicken/offset 只支持 plane/cylinder/sphere 解析面",
                        surface.kind()
                    ),
                ));
            }
            let loop_sign = if converted {
                1.0
            } else {
                sg::loop_orientation_sign(brep, face_index, tolerance)
            };
            let face_sign = if face.reversed { -1.0 } else { 1.0 };
            let outward_sign = loop_sign * face_sign;
            if outward_sign == 0.0 || !outward_sign.is_finite() {
                return Err(SolidFailure::new(
                    "solid.degenerate",
                    format!("faces[{face_index}] 无法确定外法向方向"),
                ));
            }
            let mut loop_data = Vec::with_capacity(face.loops.len());
            for loop_index in &face.loops {
                let loop_ = brep.loops.get(*loop_index).ok_or_else(|| {
                    SolidFailure::new(
                        "solid.topology",
                        format!("faces[{face_index}] 的环索引 {loop_index} 越界"),
                    )
                })?;
                let mut slots = Vec::with_capacity(loop_.trims.len());
                for trim_index in &loop_.trims {
                    let segment = sg::trim_segment(brep, *trim_index, tolerance)
                        .map_err(|error| SolidFailure::new(error.code, error.message))?;
                    let start_vertex = weld(segment.start(), &mut vertices)?;
                    let end_vertex = weld(segment.end(), &mut vertices)?;
                    if start_vertex == end_vertex
                        && segment.start().distance_to(segment.midpoint()) <= tolerance
                    {
                        return Err(SolidFailure::new(
                            "solid.degenerate",
                            format!("trims[{trim_index}] 是退化边"),
                        ));
                    }
                    let use_index = uses.len();
                    slots.push(use_index);
                    uses.push(Use {
                        face: faces.len(),
                        segment,
                        start_vertex,
                        end_vertex,
                    });
                    if let Some(edge) = brep.trims[*trim_index].edge {
                        uses_by_edge.entry(edge).or_default().push(use_index);
                    }
                }
                loop_data.push((loop_.kind, slots));
            }
            faces.push(InputFace {
                surface,
                outward_sign,
                loops: loop_data,
                natural_domain: brep.face_natural_domain(face_index),
            });
        }
        for (edge, list) in &uses_by_edge {
            if list.len() > 2 {
                return Err(SolidFailure::new(
                    "solid.non-manifold",
                    format!("边 {edge} 被使用 {} 次（要求 1 或 2 次）", list.len()),
                ));
            }
        }
        let mut vertex_faces: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for use_ in &uses {
            for vertex in [use_.start_vertex, use_.end_vertex] {
                let entry = vertex_faces.entry(vertex).or_default();
                if !entry.contains(&use_.face) {
                    entry.push(use_.face);
                }
            }
        }
        let scale = sg::bbox_diagonal(&vertices).max(1.0);
        Ok(Self {
            tolerance,
            scale,
            vertices,
            faces,
            uses,
            uses_by_edge,
            vertex_faces,
        })
    }
}

/// 内部失败：`SolidInput` 与几何求解共用，公开 API 再映射成各自的错误类型。
struct SolidFailure {
    error: AdvError,
}

impl SolidFailure {
    fn new(code: &'static str, message: impl Into<String>) -> Self {
        Self {
            error: AdvError::new(code, message),
        }
    }
}

type StandardResult<T> = Result<T, SolidFailure>;

/* ───────────────────────── 偏移曲面 / 顶点 / 边 ───────────────────────── */

/// 沿外法向偏移 `distance` 的几何曲面（`shell_general` 的约定是“向外为负
/// 厚度”，这里换成实体算子的“正 = 外法向”）。
fn offset_one_surface(
    surface: &Surface,
    outward_sign: f64,
    distance: f64,
    tolerance: f64,
) -> AdvResult<Surface> {
    sg::offset_surface(surface, -distance * outward_sign, tolerance)
}

fn offset_surfaces(input: &SolidInput, distance: f64) -> AdvResult<Vec<Surface>> {
    input
        .faces
        .iter()
        .map(|face| offset_one_surface(&face.surface, face.outward_sign, distance, input.tolerance))
        .collect()
}

/// 每个顶点：所有相邻偏移曲面的交点（正交投影迭代 = 到交集最近点）。
///
/// 2 张曲面时交集是曲线，迭代收敛到离“顶点 + 平均外法向 × 距离”最近的
/// 交点（开放壳的边角 miter）；≥3 张曲面时收敛到唯一交点。
fn offset_vertices(input: &SolidInput, distance: f64) -> StandardResult<Vec<Point3>> {
    let mut output = Vec::with_capacity(input.vertices.len());
    for vertex in 0..input.vertices.len() {
        let point = input.vertices[vertex];
        let incident = input.vertex_faces.get(&vertex).cloned().unwrap_or_default();
        if incident.is_empty() {
            output.push(point);
            continue;
        }
        let mut surfaces = Vec::with_capacity(incident.len());
        let mut seed = point;
        for face_index in &incident {
            let face = &input.faces[*face_index];
            surfaces.push(
                offset_one_surface(&face.surface, face.outward_sign, distance, input.tolerance)
                    .map_err(|error| SolidFailure::new(error.code, error.message))?,
            );
            let (_, gradient) = sg::signed_distance(&face.surface, point)
                .map_err(|error| SolidFailure::new(error.code, error.message))?;
            seed += gradient * (distance * face.outward_sign / incident.len() as f64);
        }
        let solved = project_to_surfaces(&surfaces, seed, input.tolerance, input.scale)
            .map_err(|error| SolidFailure::new(error.code, error.message))?;
        if !solved.is_finite() {
            return Err(SolidFailure::new(
                "solid.self-intersection",
                format!("顶点 {vertex} 的偏移点非有限"),
            ));
        }
        output.push(solved);
    }
    Ok(output)
}

/// 交替正交投影到多张曲面的交：收敛到离 `seed` 最近的交点。
fn project_to_surfaces(
    surfaces: &[Surface],
    seed: Point3,
    tolerance: f64,
    scale: f64,
) -> AdvResult<Point3> {
    let residual_tolerance = tolerance.max(scale * 1e-9);
    let mut point = seed;
    let mut last_residual = f64::INFINITY;
    for _ in 0..512 {
        let mut max_residual = 0.0_f64;
        for surface in surfaces {
            let (residual, gradient) = sg::signed_distance(surface, point)?;
            max_residual = max_residual.max(residual.abs());
            point -= gradient * residual;
        }
        if max_residual <= residual_tolerance * 1e-3 {
            return Ok(point);
        }
        if (last_residual - max_residual).abs() <= residual_tolerance * 1e-6 {
            break;
        }
        last_residual = max_residual;
    }
    let max_residual = surfaces
        .iter()
        .map(|surface| {
            sg::signed_distance(surface, point)
                .map(|(residual, _)| residual.abs())
                .unwrap_or(f64::INFINITY)
        })
        .fold(0.0_f64, f64::max);
    if max_residual <= residual_tolerance * 100.0 {
        Ok(point)
    } else {
        Err(AdvError::new(
            "solid.self-intersection",
            format!(
                "偏移曲面求交未收敛（残差 {max_residual} > {}；距离过大或曲面反转）",
                residual_tolerance * 100.0
            ),
        ))
    }
}

/// 每条边使用对应的偏移边界段。
fn offset_segments(
    input: &SolidInput,
    distance: f64,
    vertices: &[Point3],
) -> StandardResult<Vec<Option<SegmentGeom>>> {
    let mut segments = vec![None; input.uses.len()];
    for (edge, uses) in &input.uses_by_edge {
        match uses.as_slice() {
            [use_index] => {
                let use_ = &input.uses[*use_index];
                let face = &input.faces[use_.face];
                let mapped = sg::map_segment_to_offset(
                    &face.surface,
                    -distance * face.outward_sign,
                    use_.segment,
                )
                .map_err(|error| SolidFailure::new(error.code, error.message))?;
                segments[*use_index] = Some(
                    sg::trim_mapped_segment(
                        mapped,
                        vertices[use_.start_vertex],
                        vertices[use_.end_vertex],
                        input.tolerance,
                    )
                    .map_err(|error| SolidFailure::new(error.code, error.message))?,
                );
            }
            [first, second] => {
                let first_use = &input.uses[*first];
                let second_use = &input.uses[*second];
                let first_face = &input.faces[first_use.face];
                let second_face = &input.faces[second_use.face];
                let first_surface = offset_one_surface(
                    &first_face.surface,
                    first_face.outward_sign,
                    distance,
                    input.tolerance,
                )
                .map_err(|error| SolidFailure::new(error.code, error.message))?;
                let second_surface = offset_one_surface(
                    &second_face.surface,
                    second_face.outward_sign,
                    distance,
                    input.tolerance,
                )
                .map_err(|error| SolidFailure::new(error.code, error.message))?;
                if first_use.face == second_use.face
                    || sg::surfaces_coincident(&first_surface, &second_surface, input.tolerance)
                {
                    // 接缝/重合面：沿各自面的法向映射整段，再把端点收到偏移顶点。
                    for use_index in uses {
                        let use_ = &input.uses[*use_index];
                        let face = &input.faces[use_.face];
                        let mapped = sg::map_segment_to_offset(
                            &face.surface,
                            -distance * face.outward_sign,
                            use_.segment,
                        )
                        .map_err(|error| SolidFailure::new(error.code, error.message))?;
                        segments[*use_index] = Some(
                            sg::trim_mapped_segment(
                                mapped,
                                vertices[use_.start_vertex],
                                vertices[use_.end_vertex],
                                input.tolerance,
                            )
                            .map_err(|error| SolidFailure::new(error.code, error.message))?,
                        );
                    }
                    continue;
                }
                let intersection = intersect_surface_surface(
                    &first_surface,
                    &second_surface,
                    &SsOptions {
                        tolerance: (input.tolerance * 10.0).max(1e-9),
                        closed_samples: 256,
                        ..SsOptions::default()
                    },
                );
                if !intersection.supported {
                    return Err(SolidFailure::new(
                        "solid.unsupported",
                        format!(
                            "边 {edge} 的偏移曲面求交（{} × {}）未支持：{}",
                            first_surface.kind(),
                            second_surface.kind(),
                            intersection.warnings.join("; ")
                        ),
                    ));
                }
                if intersection.curves.is_empty() {
                    return Err(SolidFailure::new(
                        "solid.self-intersection",
                        format!("边 {edge} 的相邻偏移曲面没有交线（距离过大/曲面反转）"),
                    ));
                }
                let candidates: Vec<&IntersectionCurve> = intersection
                    .curves
                    .iter()
                    .filter(|curve| {
                        matches!(
                            curve.analytic,
                            Some(SsAnalytic::Line { .. }) | Some(SsAnalytic::Circle { .. })
                        )
                    })
                    .collect();
                if candidates.is_empty() {
                    return Err(SolidFailure::new(
                        "solid.unsupported",
                        format!(
                            "边 {edge} 的偏移曲面交线不是直线/圆（{}）；只支持直线/圆边界",
                            intersection
                                .curves
                                .iter()
                                .map(|curve| curve.kind.as_str())
                                .collect::<Vec<_>>()
                                .join(", ")
                        ),
                    ));
                }
                let reference = (vertices[first_use.start_vertex]
                    + (vertices[first_use.end_vertex] - vertices[first_use.start_vertex]) * 0.5)
                    .to_vec3();
                let best = candidates
                    .iter()
                    .min_by(|left, right| {
                        distance_to_curve(left, reference)
                            .partial_cmp(&distance_to_curve(right, reference))
                            .unwrap_or(std::cmp::Ordering::Equal)
                    })
                    .expect("候选非空");
                for use_index in uses {
                    let use_ = &input.uses[*use_index];
                    segments[*use_index] = Some(
                        sg::build_inner_segment(
                            best,
                            vertices[use_.start_vertex],
                            vertices[use_.end_vertex],
                            &use_.segment,
                            input.tolerance,
                        )
                        .map_err(|error| SolidFailure::new(error.code, error.message))?,
                    );
                }
            }
            _ => unreachable!("extract() 已拒绝 >2 次使用的边"),
        }
    }
    Ok(segments)
}

fn distance_to_curve(curve: &IntersectionCurve, point: Vec3) -> f64 {
    curve
        .point_list()
        .into_iter()
        .map(|sample| (sample - Point3::new(point.x, point.y, point.z)).length())
        .fold(f64::INFINITY, f64::min)
}

/// 把面的一组环替换成 `segment_for(use)` 给出的偏移段；任一段缺失返回 `None`。
fn face_loops(
    face: &InputFace,
    segment_for: impl Fn(usize) -> Option<SegmentGeom>,
) -> Option<Vec<(LoopKind, Vec<SegmentGeom>)>> {
    let mut loops = Vec::with_capacity(face.loops.len());
    for (kind, uses) in &face.loops {
        let mut segments = Vec::with_capacity(uses.len());
        for use_index in uses {
            segments.push(segment_for(*use_index)?);
        }
        loops.push((*kind, segments));
    }
    Some(loops)
}

/* ───────────────────────── 侧壁 ───────────────────────── */

fn add_boundary_wall(
    builder: &mut CurvedSolidBuilder,
    input: &SolidInput,
    use_index: usize,
    outer_segments: &[Option<SegmentGeom>],
    outer_vertices: &[Point3],
) -> AdvResult<()> {
    let use_ = &input.uses[use_index];
    let face = &input.faces[use_.face];
    let inner_start = input.vertices[use_.start_vertex];
    let inner_end = input.vertices[use_.end_vertex];
    let outer_start = outer_vertices[use_.start_vertex];
    let outer_end = outer_vertices[use_.end_vertex];
    match use_.segment {
        SegmentGeom::Line { .. } => {
            if inner_start.distance_to(inner_end) <= input.tolerance {
                return Err(AdvError::new("solid.degenerate", "边界直线段起止点重合"));
            }
            let direction = (inner_end - inner_start)
                .normalized()
                .ok_or_else(|| AdvError::new("solid.degenerate", "边界直线段方向退化"))?;
            let midpoint = inner_start + (inner_end - inner_start) * 0.5;
            let normal = outward_unit_normal(&face.surface, face.outward_sign, midpoint)?;
            let wall_normal = direction
                .cross(normal)
                .normalized()
                .ok_or_else(|| AdvError::new("solid.degenerate", "侧壁法向退化"))?;
            for point in [outer_end, outer_start] {
                let distance = (point - inner_start).dot(wall_normal).abs();
                if distance > input.tolerance * 100.0 {
                    return Err(AdvError::new(
                        "solid.unsupported",
                        format!(
                            "边界侧壁不是平面（端点离侧壁平面 {distance}）；M5 加厚只支持平面/圆柱侧壁"
                        ),
                    ));
                }
            }
            let surface = Surface::Plane(PlaneSurface {
                origin: inner_start,
                normal: wall_normal,
                x_axis: direction,
            });
            let segments = vec![
                SegmentGeom::line(inner_start, inner_end),
                SegmentGeom::line(inner_end, outer_end),
                SegmentGeom::line(outer_end, outer_start),
                SegmentGeom::line(outer_start, inner_start),
            ];
            builder.add_face(surface, &segments)?;
        }
        SegmentGeom::Arc {
            center,
            radius,
            normal,
            x_axis,
            start_angle,
            end_angle,
        } => {
            let outer = outer_segments[use_index]
                .ok_or_else(|| AdvError::new("solid.internal", "边界圆弧缺少偏移段"))?;
            let SegmentGeom::Arc {
                center: outer_center,
                radius: outer_radius,
                normal: outer_normal,
                x_axis: outer_x_axis,
                start_angle: outer_start_angle,
                end_angle: outer_end_angle,
            } = outer
            else {
                return Err(AdvError::new(
                    "solid.unsupported",
                    "圆弧边界的偏移段不是圆弧",
                ));
            };
            if center.distance_to(outer_center) > input.tolerance * 100.0 {
                return Err(AdvError::new(
                    "solid.unsupported",
                    "圆弧边界的偏移圆弧不同心（球面边界 → 圆锥台侧壁未支持）",
                ));
            }
            let normal_unit = sg::unit(normal, "solid.circle")?;
            if normal_unit
                .dot(sg::unit(outer_normal, "solid.circle")?)
                .abs()
                < 1.0 - 1e-9
            {
                return Err(AdvError::new(
                    "solid.unsupported",
                    "圆弧边界的偏移圆弧不共面",
                ));
            }
            if x_axis.cross(outer_x_axis).length() > 1e-9 * x_axis.length() * outer_x_axis.length()
            {
                return Err(AdvError::new(
                    "solid.unsupported",
                    "圆弧边界的偏移圆弧参考轴不一致",
                ));
            }
            let middle_angle = 0.5 * (start_angle + end_angle);
            let middle_point = arc_point(center, radius, normal_unit, x_axis, middle_angle);
            let tangent = arc_tangent(normal_unit, x_axis, middle_angle)?;
            let normal_at = outward_unit_normal(&face.surface, face.outward_sign, middle_point)?;
            let wall_normal = tangent
                .cross(normal_at)
                .normalized()
                .ok_or_else(|| AdvError::new("solid.degenerate", "环带侧壁法向退化"))?;
            if wall_normal.dot(normal_unit).abs() < 1.0 - 1e-9 {
                return Err(AdvError::new(
                    "solid.unsupported",
                    "圆弧边界的侧壁不是平面环带（只支持圆柱端面圆 / 轴向直边）",
                ));
            }
            let surface = Surface::Plane(PlaneSurface {
                origin: center,
                normal: wall_normal,
                x_axis,
            });
            let closed =
                inner_start.distance_to(inner_end) <= input.tolerance && radius > input.tolerance;
            if closed {
                let inner_arc =
                    SegmentGeom::arc(center, radius, normal, x_axis, start_angle, end_angle)?;
                let outer_arc = SegmentGeom::arc(
                    outer_center,
                    outer_radius,
                    outer_normal,
                    outer_x_axis,
                    outer_end_angle,
                    outer_start_angle,
                )?;
                let loops: Vec<(LoopKind, Vec<SegmentGeom>)> = vec![
                    (LoopKind::Outer, vec![outer_arc]),
                    (LoopKind::Inner, vec![inner_arc]),
                ];
                builder.add_face_multi(surface, &loops, false, None)?;
            } else {
                let inner_arc =
                    SegmentGeom::arc(center, radius, normal, x_axis, start_angle, end_angle)?;
                let outer_arc = SegmentGeom::arc(
                    outer_center,
                    outer_radius,
                    outer_normal,
                    outer_x_axis,
                    outer_end_angle,
                    outer_start_angle,
                )?;
                // 端点用偏移顶点（miter 可能改变弧端点角度，必须与邻接侧壁一致）。
                let segments = vec![
                    inner_arc,
                    SegmentGeom::line(inner_end, outer_end),
                    outer_arc,
                    SegmentGeom::line(outer_start, inner_start),
                ];
                for (slot, segment) in segments.iter().enumerate() {
                    let next = segments[(slot + 1) % segments.len()];
                    if segment.end().distance_to(next.start()) > input.tolerance * 100.0 {
                        return Err(AdvError::new(
                            "solid.unsupported",
                            "圆弧侧壁环不闭合（端点不一致）",
                        ));
                    }
                }
                builder.add_face(surface, &segments)?;
            }
        }
    }
    Ok(())
}

fn outward_unit_normal(surface: &Surface, outward_sign: f64, point: Point3) -> AdvResult<Vec3> {
    let (_, gradient) = sg::signed_distance(surface, point)?;
    gradient
        .normalized()
        .map(|normal| normal * outward_sign.signum())
        .ok_or_else(|| AdvError::new("solid.degenerate", "曲面法向退化"))
}

fn arc_point(center: Point3, radius: f64, normal: Vec3, x_axis: Vec3, angle: f64) -> Point3 {
    let y_axis = normal.cross(x_axis);
    center + x_axis * (radius * angle.cos()) + y_axis * (radius * angle.sin())
}

fn arc_tangent(normal: Vec3, x_axis: Vec3, angle: f64) -> AdvResult<Vec3> {
    let y_axis = normal.cross(x_axis);
    (-x_axis * angle.sin() + y_axis * angle.cos())
        .normalized()
        .ok_or_else(|| AdvError::new("solid.degenerate", "圆弧切向退化"))
}

/* ───────────────────────── 凸性 / 结果校验 ───────────────────────── */

/// 凸性预检（解析面的推广）：每个顶点都必须在每张面支撑面的外侧。
fn require_convex(input: &SolidInput) -> AdvResult<()> {
    let check_tolerance = input.tolerance.max(input.scale * 1e-9) * 10.0;
    for (face_index, face) in input.faces.iter().enumerate() {
        for (vertex, point) in input.vertices.iter().enumerate() {
            let (distance, _) = sg::signed_distance(&face.surface, *point)
                .map_err(|error| AdvError::new(error.code, error.message))?;
            let outward = distance * face.outward_sign;
            if outward > check_tolerance {
                return Err(AdvError::new(
                    "solid.concave",
                    format!(
                        "输入不是凸实体：顶点 {vertex} 在 faces[{face_index}] 支撑面外侧 {}；一般凹实体的偏移会自交（显式拒绝）",
                        outward
                    ),
                ));
            }
        }
    }
    Ok(())
}

/// 输出实体自检：水密 + 体积正 + 有限。
fn verify_solid(brep: &Brep, tolerance: f64, label: &str) -> AdvResult<()> {
    brep.validate().map_err(|errors| {
        AdvError::new(
            "solid.invalid-brep",
            format!("{label} 结果未通过 geom-core 校验：{errors}"),
        )
    })?;
    let naked = crate::naked_edge_count(brep);
    if naked != 0 {
        return Err(AdvError::new(
            "solid.not-watertight",
            format!("{label} 结果存在 {naked} 条裸边，拒绝输出非水密实体"),
        ));
    }
    let volume = crate::solid_volume_analytic(brep, tolerance.max(1e-9)).map_err(|error| {
        AdvError::new(
            "solid.self-intersection",
            format!("{label} 体积积分失败（面法向反转/退化）：{}", error.message),
        )
    })?;
    if !volume.is_finite() || volume <= 0.0 {
        return Err(AdvError::new(
            "solid.self-intersection",
            format!("{label} 结果体积 {volume} 非正（距离过大导致偏移面反转/自交）"),
        ));
    }
    Ok(())
}

/* ───────────────────────── 截面实现 ───────────────────────── */

/// 正侧半空间盒：沿 `normal` 从平面延伸到 `2*half`，截面落在盒的底面上。
fn halfspace_box(origin: Point3, normal: Vec3, half: f64) -> AdvResult<Brep> {
    let (u, v) = plane_basis(normal)
        .ok_or_else(|| AdvError::new("section.normal", "平面法向无法构造正交基"))?;
    let center = origin + normal * half;
    let local = geom_ops::box_solid(
        Point3::ORIGIN,
        Vec3::new(2.0 * half, 2.0 * half, 2.0 * half),
    )
    .map_err(|error| AdvError::new(error.code, error.message))?;
    let matrix = [
        [u.x, v.x, normal.x, center.x],
        [u.y, v.y, normal.y, center.y],
        [u.z, v.z, normal.z, center.z],
        [0.0, 0.0, 0.0, 1.0],
    ];
    geom_ops::transform_solid(&local, &Transform::from_matrix(matrix))
        .map_err(|error| AdvError::new(error.code, error.message))
}

fn cap_face_indices(brep: &Brep, origin: Point3, normal: Vec3, tolerance: f64) -> Vec<usize> {
    let mut output = Vec::new();
    for (index, face) in brep.faces.iter().enumerate() {
        let Some(Surface::Plane(plane)) = brep.surfaces.get(face.surface) else {
            continue;
        };
        let Some(face_normal) = plane.normal.normalized() else {
            continue;
        };
        if face_normal.dot(normal).abs() < 1.0 - 1e-7 {
            continue;
        }
        let distance = (origin - plane.origin).dot(face_normal).abs();
        if distance <= tolerance * 100.0 {
            output.push(index);
        }
    }
    output
}

/// 把切割平面上的所有面边界（去掉成对共享的内部切分边）串成闭环。
fn cap_boundary_loops(
    brep: &Brep,
    cap_faces: &[usize],
    tolerance: f64,
) -> AdvResult<Vec<Vec<Point3>>> {
    let mut counts: BTreeMap<usize, usize> = BTreeMap::new();
    let mut trims: Vec<usize> = Vec::new();
    for face_index in cap_faces {
        let face = &brep.faces[*face_index];
        for loop_index in &face.loops {
            let loop_ = &brep.loops[*loop_index];
            for trim_index in &loop_.trims {
                let trim = &brep.trims[*trim_index];
                if let Some(edge) = trim.edge {
                    *counts.entry(edge).or_default() += 1;
                    trims.push(*trim_index);
                }
            }
        }
    }
    let mut pieces: Vec<Vec<Point3>> = Vec::new();
    for trim_index in trims {
        let trim = &brep.trims[trim_index];
        let Some(edge) = trim.edge else {
            continue;
        };
        if counts.get(&edge).copied().unwrap_or(0) != 1 {
            continue;
        }
        let start = brep.trim_start_point(trim_index);
        let end = brep.trim_end_point(trim_index);
        let mut points = geom_ops::edge_polyline(brep, edge, tolerance.max(1e-9))
            .map_err(|error| AdvError::new(error.code, error.message))?;
        if points.len() < 2 {
            return Err(AdvError::new(
                "section.boundary",
                format!("截面边界边 {edge} 的采样点不足"),
            ));
        }
        let closed = points[0].distance_to(points[points.len() - 1]) <= tolerance * 10.0;
        if closed {
            points.pop();
        } else if let (Some(start), Some(end)) = (start, end) {
            let forward = points[0].distance_to(start) <= tolerance * 100.0
                && points[points.len() - 1].distance_to(end) <= tolerance * 100.0;
            let backward = points[0].distance_to(end) <= tolerance * 100.0
                && points[points.len() - 1].distance_to(start) <= tolerance * 100.0;
            if backward && !forward {
                points.reverse();
            } else if !forward {
                return Err(AdvError::new(
                    "section.boundary",
                    format!("截面边界边 {edge} 的采样方向与 trim 不一致"),
                ));
            }
        }
        if points.len() < 2 {
            return Err(AdvError::new(
                "section.boundary",
                format!("截面边界边 {edge} 退化（采样点不足 2 个）"),
            ));
        }
        pieces.push(points);
    }
    if pieces.is_empty() {
        return Err(AdvError::new(
            "section.boundary",
            "截面没有可用的边界边（全是成对内部切分边）",
        ));
    }
    // 端点焊接索引：每个 piece 的起点/终点对应一个焊接点。
    let mut welded: Vec<Point3> = Vec::new();
    let weld = |point: Point3, welded: &mut Vec<Point3>| -> AdvResult<usize> {
        for (index, existing) in welded.iter().enumerate() {
            if existing.distance_to(point) <= tolerance * 100.0 {
                return Ok(index);
            }
        }
        welded.push(point);
        Ok(welded.len() - 1)
    };
    let mut starts = Vec::with_capacity(pieces.len());
    let mut ends = Vec::with_capacity(pieces.len());
    for piece in &pieces {
        starts.push(weld(piece[0], &mut welded)?);
        ends.push(weld(piece[piece.len() - 1], &mut welded)?);
    }
    let mut used = vec![false; pieces.len()];
    let mut loops = Vec::new();
    for seed in 0..pieces.len() {
        if used[seed] {
            continue;
        }
        used[seed] = true;
        let mut loop_points = pieces[seed].clone();
        let mut current_end = ends[seed];
        let start_vertex = starts[seed];
        let mut guard = 0;
        loop {
            if current_end == start_vertex {
                break;
            }
            let Some(next) = (0..pieces.len())
                .find(|candidate| !used[*candidate] && starts[*candidate] == current_end)
            else {
                return Err(AdvError::new(
                    "section.boundary",
                    format!("截面边界环在焊接点 {current_end} 处无法继续（非闭合/非流形）"),
                ));
            };
            used[next] = true;
            for point in pieces[next].iter().skip(1) {
                loop_points.push(*point);
            }
            current_end = ends[next];
            guard += 1;
            if guard > pieces.len() {
                return Err(AdvError::new(
                    "section.boundary",
                    "截面边界环重串超过边数上限（拓扑异常）",
                ));
            }
        }
        if loop_points.len() >= 2
            && loop_points[0].distance_to(loop_points[loop_points.len() - 1]) <= tolerance * 100.0
        {
            loop_points.pop();
        }
        let simplified = simplify_loop(&loop_points, tolerance);
        if simplified.len() >= 3 {
            loops.push(simplified);
        }
    }
    if loops.is_empty() {
        return Err(AdvError::new("section.boundary", "截面边界环全部退化"));
    }
    Ok(loops)
}

/// 去掉共线的布尔分裂点；保留真实转角。
fn simplify_loop(points: &[Point3], tolerance: f64) -> Vec<Point3> {
    let mut output: Vec<Point3> = Vec::with_capacity(points.len());
    for point in points {
        while output.len() >= 2 {
            let first = output[output.len() - 2];
            let second = output[output.len() - 1];
            let direction = second - first;
            let length = direction.length();
            if length <= tolerance * 1e-3 {
                output.pop();
                continue;
            }
            let deviation = (*point - second).cross(direction / length).length();
            if deviation <= tolerance.max(length * 1e-9) {
                output.pop();
            } else {
                break;
            }
        }
        output.push(*point);
    }
    // 首尾共线也要折叠（环的闭合边可能落在直边上）。
    loop {
        let count = output.len();
        if count < 4 {
            break;
        }
        let first = output[0];
        let second = output[1];
        let second_last = output[count - 2];
        let last = output[count - 1];
        let first_direction = (second - last).normalized();
        if let Some(direction) = first_direction {
            let deviation = (first - second).cross(direction).length();
            if deviation <= tolerance.max((second - first).length() * 1e-9) {
                output.remove(0);
                continue;
            }
        }
        let last_direction = (first - second_last).normalized();
        if let Some(direction) = last_direction {
            let deviation = (last - first).cross(direction).length();
            if deviation <= tolerance.max((last - first).length() * 1e-9) {
                output.pop();
                continue;
            }
        }
        break;
    }
    output
}

/// 在平面上把闭环补成面片（外环 + 内环）。
fn build_section_patch(
    origin: Point3,
    normal: Vec3,
    loops: &[Vec<Point3>],
    tolerance: f64,
) -> AdvResult<Brep> {
    let (u, v) = plane_basis(normal)
        .ok_or_else(|| AdvError::new("section.normal", "平面法向无法构造正交基"))?;
    let plane = Surface::Plane(PlaneSurface {
        origin,
        normal,
        x_axis: u,
    });
    // 平面上 2D 坐标。
    let projected: Vec<Vec<[f64; 2]>> = loops
        .iter()
        .map(|loop_points| {
            loop_points
                .iter()
                .map(|point| [(*point - origin).dot(u), (*point - origin).dot(v)])
                .collect()
        })
        .collect();
    let areas: Vec<f64> = projected
        .iter()
        .map(|points| {
            let mut area = 0.0;
            for index in 0..points.len() {
                let next = (index + 1) % points.len();
                area += points[index][0] * points[next][1] - points[next][0] * points[index][1];
            }
            area * 0.5
        })
        .collect();
    // 分组：面积绝对值最大的为外环；被它包含的小环为内环。
    let mut order: Vec<usize> = (0..loops.len()).collect();
    order.sort_by(|left, right| {
        areas[*right]
            .abs()
            .partial_cmp(&areas[*left].abs())
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let mut groups: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut assigned = vec![false; loops.len()];
    for index in order {
        if assigned[index] {
            continue;
        }
        assigned[index] = true;
        let mut group = (index, Vec::new());
        for other in 0..loops.len() {
            if assigned[other] {
                continue;
            }
            if point_in_loop(projected[other][0], &projected[index]) {
                assigned[other] = true;
                group.1.push(other);
            }
        }
        groups.push(group);
    }
    let mut builder = CurvedSolidBuilder::new(tolerance);
    builder.allow_single_edge_loops();
    for (outer, holes) in groups {
        let mut loop_data: Vec<(LoopKind, Vec<SegmentGeom>)> = Vec::new();
        loop_data.push((
            LoopKind::Outer,
            orient_loop(&loops[outer], origin, u, v, true)?,
        ));
        for hole in holes {
            loop_data.push((
                LoopKind::Inner,
                orient_loop(&loops[hole], origin, u, v, false)?,
            ));
        }
        builder.add_face_multi(plane.clone(), &loop_data, false, None)?;
    }
    let brep = builder.finish(false)?;
    let area: f64 = (0..brep.faces.len())
        .map(|face| geom_ops::face_area(&brep, face, tolerance.max(1e-9)).unwrap_or(0.0))
        .sum();
    if !area.is_finite() || area <= tolerance * tolerance {
        return Err(AdvError::new(
            "section.degenerate",
            format!("截面面积 {area} 非正（切割平面只擦到实体）"),
        ));
    }
    Ok(brep)
}

/// 按目标绕向（外环逆时针、内环顺时针，均相对平面法向 +n）生成线段环。
fn orient_loop(
    points: &[Point3],
    origin: Point3,
    u: Vec3,
    v: Vec3,
    outer: bool,
) -> AdvResult<Vec<SegmentGeom>> {
    let mut signed = 0.0;
    let projected: Vec<[f64; 2]> = points
        .iter()
        .map(|point| [(*point - origin).dot(u), (*point - origin).dot(v)])
        .collect();
    for index in 0..projected.len() {
        let next = (index + 1) % projected.len();
        signed +=
            projected[index][0] * projected[next][1] - projected[next][0] * projected[index][1];
    }
    let want_positive = outer;
    let ordered: Vec<Point3> = if (signed > 0.0) == want_positive {
        points.to_vec()
    } else {
        points.iter().rev().copied().collect()
    };
    let mut segments = Vec::with_capacity(ordered.len());
    for index in 0..ordered.len() {
        let next = (index + 1) % ordered.len();
        segments.push(SegmentGeom::line(ordered[index], ordered[next]));
    }
    Ok(segments)
}

/// 2D 点在多边形内（射线奇偶；边界按在内部处理）。
fn point_in_loop(point: [f64; 2], polygon: &[[f64; 2]]) -> bool {
    let mut inside = false;
    let count = polygon.len();
    for index in 0..count {
        let next = (index + 1) % count;
        let (x1, y1) = (polygon[index][0], polygon[index][1]);
        let (x2, y2) = (polygon[next][0], polygon[next][1]);
        if (y1 > point[1]) != (y2 > point[1]) {
            let crossing = x1 + (point[1] - y1) * (x2 - x1) / (y2 - y1);
            if point[0] < crossing {
                inside = !inside;
            }
        }
    }
    inside
}

/* ───────────────────────── 子 Brep 映射 ───────────────────────── */

#[cfg(test)]
use geom_core::brep::{BrepFlags, Edge, Face, Loop, Trim, Vertex};

#[cfg(test)]
fn map_surface(
    brep: &Brep,
    output: &mut Brep,
    map: &mut [Option<usize>],
    index: usize,
) -> AdvResult<usize> {
    if index >= map.len() {
        return Err(AdvError::new(
            "solid.surface",
            format!("曲面索引 {index} 越界"),
        ));
    }
    if let Some(mapped) = map[index] {
        return Ok(mapped);
    }
    let surface = brep.surfaces[index].clone();
    output.surfaces.push(surface);
    map[index] = Some(output.surfaces.len() - 1);
    Ok(output.surfaces.len() - 1)
}

#[cfg(test)]
fn map_curve(
    brep: &Brep,
    output: &mut Brep,
    map: &mut [Option<usize>],
    index: usize,
) -> AdvResult<usize> {
    if index >= map.len() {
        return Err(AdvError::new(
            "solid.curve",
            format!("曲线索引 {index} 越界"),
        ));
    }
    if let Some(mapped) = map[index] {
        return Ok(mapped);
    }
    let curve = brep.curves[index].clone();
    output.curves.push(curve);
    map[index] = Some(output.curves.len() - 1);
    Ok(output.curves.len() - 1)
}

#[cfg(test)]
fn map_vertex(
    brep: &Brep,
    output: &mut Brep,
    map: &mut [Option<usize>],
    index: usize,
) -> AdvResult<usize> {
    if index >= map.len() {
        return Err(AdvError::new(
            "solid.vertex",
            format!("顶点索引 {index} 越界"),
        ));
    }
    if let Some(mapped) = map[index] {
        return Ok(mapped);
    }
    let vertex = brep.vertices[index].clone();
    output.vertices.push(Vertex {
        point: vertex.point,
        tolerance: vertex.tolerance,
    });
    map[index] = Some(output.vertices.len() - 1);
    Ok(output.vertices.len() - 1)
}

#[cfg(test)]
fn map_edge(
    brep: &Brep,
    output: &mut Brep,
    curve_map: &mut [Option<usize>],
    edge_map: &mut [Option<usize>],
    vertex_map: &mut [Option<usize>],
    index: usize,
) -> AdvResult<usize> {
    if index >= edge_map.len() {
        return Err(AdvError::new("solid.edge", format!("边索引 {index} 越界")));
    }
    if let Some(mapped) = edge_map[index] {
        return Ok(mapped);
    }
    let edge = brep.edges[index].clone();
    let curve = map_curve(brep, output, curve_map, edge.curve)?;
    let vertex_start = match edge.vertex_start {
        Some(vertex) => Some(map_vertex(brep, output, vertex_map, vertex)?),
        None => None,
    };
    let vertex_end = match edge.vertex_end {
        Some(vertex) => Some(map_vertex(brep, output, vertex_map, vertex)?),
        None => None,
    };
    output.edges.push(Edge {
        curve,
        vertex_start,
        vertex_end,
        tolerance: edge.tolerance,
        domain: edge.domain,
    });
    edge_map[index] = Some(output.edges.len() - 1);
    Ok(output.edges.len() - 1)
}

/* ───────────────────────── 测试 ───────────────────────── */

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{assert_close, point};

    fn plane_face(size: f64) -> Brep {
        let half = size * 0.5;
        let points = vec![
            point(-half, -half, 0.0),
            point(half, -half, 0.0),
            point(half, half, 0.0),
            point(-half, half, 0.0),
        ];
        geom_ops::planar_face_from_polygon(&points, 1e-9).expect("平面面")
    }

    fn cylinder_brep() -> Brep {
        geom_ops::cylinder_solid(Point3::ORIGIN, Vec3::Z, Vec3::X, 1.0, 2.0).expect("圆柱")
    }

    fn cylinder_side(brep: &Brep) -> Brep {
        let index = brep
            .faces
            .iter()
            .position(|face| matches!(brep.surfaces[face.surface], Surface::Cylinder(_)))
            .expect("圆柱侧面");
        extract_faces(brep, &[index]).expect("抽取侧面")
    }

    fn assert_watertight(brep: &Brep) {
        brep.validate().expect("Brep 校验");
        assert_eq!(
            crate::naked_edge_count(brep),
            0,
            "naked_edge_count 必须为 0"
        );
        assert!(brep.flags.closed && brep.flags.solid);
        assert!(!brep.shells.is_empty() && brep.shells.iter().all(|shell| shell.closed));
    }

    #[test]
    fn thicken_planar_face_makes_closed_slab() {
        let brep = plane_face(2.0);
        let result = thicken(&brep, 0.5).expect("平面加厚");
        assert_watertight(&result);
        let volume = crate::solid_volume_analytic(&result, 1e-10).expect("体积");
        assert_close(volume, 2.0, 1e-9, "2×2 面加厚 0.5 体积");
        let area = crate::solid_area_analytic(&result, 1e-10).expect("面积");
        // 上下 2×2×2 = 8 + 侧壁 4×(2×0.5) = 4 → 12。
        assert_close(area, 12.0, 1e-9, "2×2 面加厚 0.5 面积");
    }

    #[test]
    fn thicken_cylinder_side_matches_side_area_times_thickness() {
        let solid = cylinder_brep();
        let side = cylinder_side(&solid);
        let thickness = 0.1;
        let result = thicken(&side, thickness).expect("圆柱侧面加厚");
        assert_watertight(&result);
        let volume = crate::solid_volume_analytic(&result, 1e-10).expect("体积");
        let radius = 1.0_f64;
        let height = 2.0_f64;
        let expected =
            std::f64::consts::PI * ((radius + thickness).powi(2) - radius * radius) * height;
        assert_close(volume, expected, 1e-9, "圆柱侧面加厚体积");
        // 侧面积 × 厚度 的近似误差 = π·t²·h（相对 t/(2r) = 5%）。
        let side_area = 2.0 * std::f64::consts::PI * radius * height;
        let approximation_error = (volume - side_area * thickness).abs();
        assert_close(
            approximation_error,
            std::f64::consts::PI * thickness * thickness * height,
            1e-9,
            "侧面积×厚度近似误差",
        );
        assert!(approximation_error / (side_area * thickness) < 0.06);
    }

    #[test]
    fn thicken_closed_box_makes_shell() {
        let box_brep =
            geom_ops::box_solid(point(0.5, 0.5, 0.5), Vec3::new(1.0, 1.0, 1.0)).expect("单位盒");
        let result = thicken(&box_brep, 0.1).expect("闭合盒加厚");
        assert_watertight(&result);
        let volume = crate::solid_volume_analytic(&result, 1e-10).expect("体积");
        assert_close(volume, 1.2_f64.powi(3) - 1.0, 1e-9, "向外加厚盒体积");
    }

    #[test]
    fn thicken_rejects_invalid_thickness() {
        let brep = plane_face(1.0);
        for thickness in [0.0, -0.1, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let error = thicken(&brep, thickness).unwrap_err();
            assert_eq!(error.code, "thicken.thickness", "{error}");
        }
    }

    #[test]
    fn thicken_rejects_unsupported_boundary_walls() {
        // 圆柱端盖：边界是一条整圆，加厚的侧壁是圆柱带（非平面环带），
        // 显式 unsupported，而不是返回开放壳。
        let solid = cylinder_brep();
        let cap_index = solid
            .faces
            .iter()
            .position(|face| matches!(solid.surfaces[face.surface], Surface::Plane(_)))
            .expect("圆柱端盖");
        let cap = extract_faces(&solid, &[cap_index]).expect("抽取端盖");
        let error = thicken(&cap, 0.1).unwrap_err();
        assert_eq!(error.code, "thicken.unsupported", "{error}");
    }

    #[test]
    fn section_unit_cube_midplane_has_area_one() {
        let cube =
            geom_ops::box_solid(point(0.5, 0.5, 0.5), Vec3::new(1.0, 1.0, 1.0)).expect("单位盒");
        let patch = section(&cube, point(0.0, 0.0, 0.5), Vec3::Z).expect("z=0.5 截面");
        patch.validate().expect("截面校验");
        assert!(!patch.faces.is_empty());
        assert!(patch
            .faces
            .iter()
            .all(|face| { matches!(patch.surfaces[face.surface], Surface::Plane(_)) }));
        let area = geom_ops::solid_area(&patch, 1e-10).expect("截面面积");
        assert_close(area, 1.0, 1e-9, "单位立方体 z=0.5 截面面积");
        let vertex_count = patch
            .faces
            .iter()
            .flat_map(|face| face.loops.iter())
            .map(|loop_index| patch.loops[*loop_index].trims.len())
            .sum::<usize>();
        assert_eq!(vertex_count, 4, "截面应为四边形（4 条边）");
    }

    #[test]
    fn section_oblique_cube_is_hexagon_with_analytic_area() {
        let cube =
            geom_ops::box_solid(point(0.5, 0.5, 0.5), Vec3::new(1.0, 1.0, 1.0)).expect("单位盒");
        let normal = Vec3::new(1.0, 1.0, 1.0);
        let patch = section(&cube, point(0.5, 0.5, 0.5), normal).expect("斜切截面");
        patch.validate().expect("截面校验");
        let area = geom_ops::solid_area(&patch, 1e-10).expect("截面面积");
        let expected = 3.0_f64 * 3.0_f64.sqrt() / 4.0;
        assert_close(area, expected, 1e-9, "斜切立方体六边形面积");
        let edges: usize = patch
            .faces
            .iter()
            .flat_map(|face| face.loops.iter())
            .map(|loop_index| patch.loops[*loop_index].trims.len())
            .sum();
        assert_eq!(edges, 6, "斜切立方体截面应为六边形");
    }

    #[test]
    fn section_cylinder_radial_cut_is_rectangle() {
        let cylinder = cylinder_brep();
        let patch = section(&cylinder, Point3::ORIGIN, Vec3::X).expect("径向截面");
        patch.validate().expect("截面校验");
        let area = geom_ops::solid_area(&patch, 1e-9).expect("截面面积");
        // 径向切圆柱：矩形 2r × h = 2 × 2 = 4。
        assert_close(area, 4.0, 1e-6, "圆柱径向截面面积（曲面布尔折线近似）");
    }

    #[test]
    fn section_oblique_sphere_is_circle_with_polyline_error() {
        // 曲面布尔路径：球面 × 斜切平面 = 圆，边界是 chord_tolerance=5e-6 的
        // 折线近似；面积相对误差应在 1e-6 量级（实测 9.7e-7）。
        let sphere = crate::test_support::analytic_sphere_brep(1.0);
        let patch =
            section(&sphere, Point3::ORIGIN, Vec3::new(0.3, 0.4, 0.5)).expect("球面斜切截面");
        patch.validate().expect("截面校验");
        let area = geom_ops::solid_area(&patch, 1e-9).expect("截面面积");
        let expected = std::f64::consts::PI;
        let relative = (area - expected).abs() / expected;
        assert!(
            relative < 5e-6,
            "球面截面面积相对误差 {relative} 超过折线近似上限 5e-6（实际 {area}）"
        );
        assert_eq!(patch.faces.len(), 1, "球面斜切应得到单个圆盘面");
    }

    #[test]
    fn section_outside_plane_is_explicit_error() {
        let cube =
            geom_ops::box_solid(point(0.5, 0.5, 0.5), Vec3::new(1.0, 1.0, 1.0)).expect("单位盒");
        let error = section(&cube, point(0.0, 0.0, 5.0), Vec3::Z).unwrap_err();
        assert_eq!(error.code, "section.outside", "{error}");
        let error = section(&cube, point(0.0, 0.0, -5.0), Vec3::Z).unwrap_err();
        assert_eq!(error.code, "section.outside", "{error}");
    }

    #[test]
    fn section_rejects_zero_normal_and_coplanar_plane() {
        let cube =
            geom_ops::box_solid(point(0.5, 0.5, 0.5), Vec3::new(1.0, 1.0, 1.0)).expect("单位盒");
        let error = section(&cube, point(0.0, 0.0, 0.5), Vec3::ZERO).unwrap_err();
        assert_eq!(error.code, "section.normal", "{error}");
        let error = section(&cube, point(0.0, 0.0, 0.0), Vec3::Z).unwrap_err();
        assert_eq!(error.code, "section.tangent", "{error}");
    }

    #[test]
    fn offset_box_outward_and_inward_match_analytic_volume() {
        let cube =
            geom_ops::box_solid(point(0.5, 0.5, 0.5), Vec3::new(1.0, 1.0, 1.0)).expect("单位盒");
        let outward = offset_solid(&cube, 0.1).expect("外扩");
        assert_watertight(&outward);
        let volume = crate::solid_volume_analytic(&outward, 1e-10).expect("体积");
        // 每个面沿外法向外移 0.1：边长 1 + 2×0.1 = 1.2（不是 1.1；见报告）。
        assert_close(volume, 1.2_f64.powi(3), 1e-9, "单位盒外扩 0.1 体积");
        let inward = offset_solid(&cube, -0.1).expect("内缩");
        assert_watertight(&inward);
        let volume = crate::solid_volume_analytic(&inward, 1e-10).expect("体积");
        assert_close(volume, 0.8_f64.powi(3), 1e-9, "单位盒内缩 0.1 体积");
    }

    #[test]
    fn offset_box_half_of_brief_distance_matches_1_1_cubed() {
        // 需求示例 1.331 = 1.1³ 对应“总边长 +0.1”（每面移动 0.05）；
        // 标准按面偏移 0.1 得到的是 1.2³ = 1.728（见上一个测试）。
        let cube =
            geom_ops::box_solid(point(0.5, 0.5, 0.5), Vec3::new(1.0, 1.0, 1.0)).expect("单位盒");
        let result = offset_solid(&cube, 0.05).expect("每面外扩 0.05");
        let volume = crate::solid_volume_analytic(&result, 1e-10).expect("体积");
        assert_close(volume, 1.1_f64.powi(3), 1e-9, "每面外扩 0.05 体积");
        assert_close(volume, 1.331, 1e-9, "需求示例 1.331 的口径");
    }

    #[test]
    fn offset_cylinder_and_sphere_match_analytic() {
        let cylinder = cylinder_brep();
        let outward = offset_solid(&cylinder, 0.1).expect("圆柱外扩");
        assert_watertight(&outward);
        let volume = crate::solid_volume_analytic(&outward, 1e-9).expect("体积");
        let expected = std::f64::consts::PI * 1.1_f64.powi(2) * 2.2;
        assert_close(volume, expected, 1e-8, "圆柱外扩体积");

        let sphere = crate::test_support::analytic_sphere_brep(1.0);
        let outward = offset_solid(&sphere, 0.1).expect("球外扩");
        assert_watertight(&outward);
        let volume = crate::solid_volume_analytic(&outward, 1e-9).expect("体积");
        let expected = 4.0 / 3.0 * std::f64::consts::PI * 1.1_f64.powi(3);
        assert_close(volume, expected, 1e-8, "球外扩体积");
    }

    #[test]
    fn offset_rejects_invalid_distance_and_open_input() {
        let cube =
            geom_ops::box_solid(point(0.5, 0.5, 0.5), Vec3::new(1.0, 1.0, 1.0)).expect("单位盒");
        for distance in [0.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let error = offset_solid(&cube, distance).unwrap_err();
            assert_eq!(error.code, "offset.distance", "{error}");
        }
        let open = plane_face(1.0);
        let error = offset_solid(&open, 0.1).unwrap_err();
        assert_eq!(error.code, "offset.open", "{error}");
    }

    #[test]
    fn offset_rejects_concave_and_too_deep() {
        // L 形截面棱柱：凹多面体，必须显式失败而不是返回自交体。
        let l_shape = crate::test_support::l_prism_brep();
        let error = offset_solid(&l_shape, 0.1).unwrap_err();
        assert_eq!(error.code, "offset.concave", "{error}");

        // 内缩超过半边长：偏移面反转，必须显式失败。
        let cube =
            geom_ops::box_solid(point(0.5, 0.5, 0.5), Vec3::new(1.0, 1.0, 1.0)).expect("单位盒");
        let error = offset_solid(&cube, -0.6).unwrap_err();
        assert!(
            matches!(
                error.code,
                "offset.self-intersection" | "offset.degenerate" | "offset.unsupported"
            ),
            "{error}"
        );
    }
}
