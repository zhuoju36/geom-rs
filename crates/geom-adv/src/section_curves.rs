//! P1：**两实体交线**（bio 契约的 `section`）。
//!
//! # 范围
//!
//! [`section_curves`] 求两个封闭 Brep 的**表面-表面交线**：逐面对调用
//! [`geom_nurbs::intersect_surface_surface`]（M5.0），把每条交线投影到两张面
//! 的参数域、按两张面域**双向裁剪**，最后按连通性拼成
//! [`geom_nurbs::intersect_types::IntersectionCurve`]（与 P0 统一出口同一个
//! 类型，crate 根别名为 `UnifiedIntersectionCurve`）。本函数**不装配实体**、
//! 不改输入、不写回 Brep；需要布尔结果时用 [`crate::boolean_curved`]。
//!
//! 允许的面类型与 [`crate::boolean_curved`] 一致：
//! `plane / cylinder / cone / sphere / torus / nurbs / revolution / extrusion`。
//! 不支持的曲面 → `section.curves-unsupported-surface`；只会数值求解的面对
//! 在 `allow_numeric=false` 时 → `section.curves-numeric`（与布尔
//! `boolean.curved-numeric` 同口径）。
//!
//! # 算法（全部复用 `boolean_curved` 的面域分析，不新写求交算法）
//!
//! 1. **输入准备**：与布尔入口相同的表示归一化（极点球经线切片 /
//!    「管壁+端盖压成一张闭合旋转面」重建 / 单张环面拆环带 /
//!    cone/torus/revolution/extrusion 精确转 NURBS）。归一化前后维护
//!    「结果面 → 输入面」映射，输出 `provenance` 用**输入实体**的面下标。
//! 2. **面域分析**（[`crate::boolean_curved::Analysis`]）：每张面的外环/内环
//!    UV 多边形、周期、自然域、包围盒、边源采样。
//! 3. **逐面对求交**：bbox 相交的面对按「曲面对」分组（同一曲面被切成多片
//!    时只算一次 S-S），解析对保持原顺序、数值对用与操作数顺序无关的规范
//!    顺序；解析/数值、重合/相切/数值告警按 `section.*` 口径处理。
//! 4. **贴边剔除**：交线整条贴在某个面的边界源上（圆柱侧面底圆、环面
//!    `v=0` 接缝等）时，它与该面边界重合、不可能落在面域内部，且会让事件
//!    求交在边界源的每个采样点上报命中；这一步在进入事件阶段前按 3D 距离
//!    剔除该面对，并写 `boundary:` warning。
//! 5. **双向裁剪**：每条交线按面边界事件切开，逐段投影到**两张具体面**的
//!    UV 域并做周期对齐；只有**两张面域都包含**的片段才保留（与布尔
//!    `split_face` 的「共享边界」判据一致）。事件正规化沿用布尔的全局
//!    3D 近邻聚类，因此相邻片段端点逐位相同。
//! 6. **输出**：按端点连通性跨面对拼接片段（可反向），闭环标
//!    `closed=true`（不重复首点），数值交线标 `approximate=true`，
//!    `provenance = (第一个实体的面下标, 第二个实体的面下标)`。分析阶段
//!    产生的诊断（`tangent:` / `coincident:` / `approximate:` /
//!    `boundary:` / `dedupe:` / `pole-normalized:`）原样进 `warnings`。
//!
//! # 语义与已知限制
//!
//! - **只报「两张面域内部」的曲线**：交线恰好落在某张面的边界上（例如
//!   圆柱侧面的底圆、单张环面的 `v=0` 接缝、极点归一化球面的赤道接缝）时，
//!   该面对不贡献片段——这类曲线与实体的**边**重合，不是两实体表面的
//!   横截交线。工程上需要它们时请配合 `section` 的面边界使用。
//!   贴边判定只对采样点 ≥ 8 的曲线生效；S-S 只给 2 个代表点的无界直线
//!   （例如平行轴圆柱的两条母线）不做预剔除，若确实与面边界重合会由
//!   `section.curves-tangent` 显式失败，而不是静默丢线。
//! - **相切**：真正相切（`tangent`，无横截交线）不报错，写
//!   `tangent: ...` warning 并跳过该面对；若内核同时给出了退化曲线（例如
//!   两平行轴圆柱相切成一条母线），曲线保留、warning 仍写。
//! - **重合**：S-S 报 `coincident` 的面对（共面/同轴同半径等）交线不唯一，
//!   写 `coincident: ...` warning 并跳过，不伪造曲线。
//! - **周期接缝**：交线跨接缝/缠绕超过一个周期由布尔的周期展开 + 接缝事件
//!   处理；单片仍跨超过一周时显式 `section.curves-seam`，不静默截断。
//! - **数值解误差**：`approximate=true` 的曲线是 S-S 数值采样（弦高由
//!   `2×tolerance` 目标反解，点列精度约 `tolerance` 量级，不是解析曲线）；
//!   数值采样与事件端点的误差随 `tolerance` 变化，不保证逐点落在闭式几何
//!   上（见测试里的实测数值）。
//! - **拼接后的 `provenance`**：一条闭环可能由多个面对（甚至多个输入面）
//!   的片段拼成，`provenance` 记录**起点片段**的面对下标（其余片段见
//!   `warnings` 之外的原始片段，不另设字段）；`analytic` 只在整条曲线来自
//!   单个片段时填写，拼接曲线填 `None`（形状仍是精确采样，`approximate`
//!   不因此置 true）。
//! - 极点退化球面会被正规化成经线切片；若截面恰好落在归一化接缝（赤道）
//!   上，按上面的「面边界」规则不报该曲线——请改用经线切片表示。

use geom_core::brep::Brep;
use geom_core::math::Point3;
use geom_nurbs::intersect_types::IntersectionCurve;
use geom_nurbs::{intersect_surface_surface, SsAnalytic};

use crate::boolean_curved::{
    align_piece_uv, boxes_overlap, check_input_solid, check_surface, collect_uv,
    normalize_closed_revolve_solid, normalize_numeric_surfaces, normalize_pole_solid,
    normalize_single_torus_solid, piece_inside_face, point_polyline_distance, polylines_coincide,
    solid_name, ss_options_for_faces, surface_pair_swapped, Analysis, CurvedBooleanOptions,
    SolidId, POLE_LUNE_COUNT,
};
use crate::error::{AdvError, AdvResult};

/* ───────────────────────── 公开类型 ───────────────────────── */

/// 两实体交线选项。
#[derive(Clone, Debug, PartialEq)]
pub struct SectionCurvesOptions {
    /// 3D 建模容差（模型单位）：输出采样弦高、事件归并、端点拼接都按它定
    /// 尺度。必须有限且 > 0。
    pub tolerance: f64,
    /// 是否允许数值 S-S 交线（无闭式解的面类型对）。关闭时遇到只能数值求解
    /// 的面对显式报 `section.curves-numeric`。
    pub allow_numeric: bool,
}

impl Default for SectionCurvesOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-7,
            allow_numeric: true,
        }
    }
}

/// 两实体交线报告。
#[derive(Clone, Debug, PartialEq)]
pub struct SectionCurvesReport {
    /// 交线（统一出口类型）。
    ///
    /// `provenance = (第一个实体的面下标, 第二个实体的面下标)`；多条面对拼成
    /// 的曲线取起点片段的面配（见模块文档）。
    pub curves: Vec<IntersectionCurve>,
    /// 可读 warning（`tangent:` / `coincident:` / `approximate:` /
    /// `dedupe:` / `pole-normalized:` 等前缀稳定）。
    pub warnings: Vec<String>,
}

/* ───────────────────────── 公开入口 ───────────────────────── */

/// 两个封闭 Brep 的表面-表面交线。
///
/// 输入要求与 [`crate::boolean_curved`] 相同：封闭、水密、定向一致；允许
/// 的面类型见模块文档。输出是按连通性拼接的交线点列，不装配实体。
///
/// # 错误
///
/// - `section.curves-tolerance`：选项容差非法；
/// - `section.curves-unsupported-surface`：输入含不支持的曲面类型；
/// - `section.curves-numeric`：`allow_numeric=false` 且该面对只能数值求解；
/// - `section.curves-open` / `-empty` / `-degenerate-loop` / `-seam` /
///   `-project` 等：复用布尔面域分析时的输入/表示错误（见错误消息）。
pub fn section_curves(
    first: &Brep,
    second: &Brep,
    options: &SectionCurvesOptions,
) -> AdvResult<SectionCurvesReport> {
    validate_options(options)?;
    check_surfaces(first, SolidId::First)?;
    check_surfaces(second, SolidId::Second)?;
    check_input_solid(first, "A（first）").map_err(section_error)?;
    check_input_solid(second, "B（second）").map_err(section_error)?;

    let boolean_options = boolean_options(options);
    let first_input = prepare_input(first, SolidId::First, &boolean_options)?;
    let second_input = prepare_input(second, SolidId::Second, &boolean_options)?;

    let mut analysis = Analysis::new(boolean_options.clone(), false);
    analysis
        .add_solid(&first_input.brep, SolidId::First)
        .map_err(section_error)?;
    analysis
        .add_solid(&second_input.brep, SolidId::Second)
        .map_err(section_error)?;

    let mut report = ReportBuilder::default();
    report.warnings.extend(first_input.warnings.iter().cloned());
    report
        .warnings
        .extend(second_input.warnings.iter().cloned());

    intersect_face_pairs(&mut analysis, &boolean_options, &mut report)?;
    analysis.build_events().map_err(section_error)?;
    let fragments = clip_cuts(
        &analysis,
        &boolean_options,
        &first_input.face_map,
        &second_input.face_map,
    )?;
    let curves = stitch_fragments(fragments, stitch_tolerance(&boolean_options));

    Ok(SectionCurvesReport {
        curves,
        warnings: report.warnings,
    })
}

/* ───────────────────────── 选项与校验 ───────────────────────── */

fn validate_options(options: &SectionCurvesOptions) -> AdvResult<()> {
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(AdvError::new(
            "section.curves-tolerance",
            format!("tolerance 必须是有限正数，实际 {}", options.tolerance),
        ));
    }
    Ok(())
}

/// 内部布尔选项：只借它的面域分析 / S-S 调用 / 事件正规化实现。
///
/// - 交线是**交付物**（不是布尔的中间边），采样密度按 `tolerance` 定：
///   弦高目标 `2×tolerance`，S-S 闭式曲线反解到 4096 点上限；
/// - `classification_offset` 只用于布尔分类，本路径不用，给一个不小于
///   容差的正值即可；
/// - UV 容差按 `10×tolerance`（下限 `1e-6`）取，使裁剪边界带足够紧、
///   又不会被数值噪声放大。
fn boolean_options(options: &SectionCurvesOptions) -> CurvedBooleanOptions {
    let tolerance = options.tolerance;
    CurvedBooleanOptions {
        tolerance,
        classification_offset: (tolerance * 100.0).max(1e-5),
        chord_tolerance: tolerance,
        uv_tolerance: (tolerance * 10.0).max(1e-6),
        allow_numeric: options.allow_numeric,
        strict: false,
        fit_nurbs: false,
        fit_tolerance: tolerance,
    }
}

/// 逐面校验曲面类型（错误码换成 `section.curves-*`）。
fn check_surfaces(brep: &Brep, solid: SolidId) -> AdvResult<()> {
    for (index, face) in brep.faces.iter().enumerate() {
        let surface = brep.surfaces.get(face.surface).ok_or_else(|| {
            AdvError::new(
                "section.curves-surface",
                format!("{} faces[{index}] 的曲面索引越界", solid_name(solid)),
            )
        })?;
        check_surface(surface, solid, index).map_err(section_error)?;
    }
    Ok(())
}

/* ───────────────────────── 输入表示归一化 ───────────────────────── */

/// 归一化后的输入 + 「结果面 → 输入面」映射 + 归一化 warning。
struct PreparedInput {
    brep: Brep,
    /// `face_map[i]` = 结果 Brep 第 `i` 张面对应的**输入**实体面下标。
    face_map: Vec<usize>,
    warnings: Vec<String>,
}

/// 与 [`crate::boolean_curved::boolean_curved`] 相同的表示归一化流水线
/// （顺序也相同）：
///
/// 1. 极点退化球面 → 固定经线切片（每张输入极点面产出
///    [`POLE_LUNE_COUNT`] 张切片，按输入面顺序）；
/// 2. 「管壁 + 端盖压成一张闭合旋转面」→ 管壁面 + 平面端盖；
/// 3. 单张 `Surface::Torus` → u 向环带；
/// 4. cone/torus/revolution/extrusion → 精确 NURBS（面下标不变）。
///
/// 归一化只换**表示**、不改几何；面映射用于输出 `provenance`。
fn prepare_input(
    brep: &Brep,
    solid: SolidId,
    options: &CurvedBooleanOptions,
) -> AdvResult<PreparedInput> {
    let label = solid_name(solid);
    let mut current = brep.clone();
    let mut face_map: Vec<usize> = (0..brep.faces.len()).collect();
    let mut warnings: Vec<String> = Vec::new();

    if let Some((normalized, normalized_warnings)) =
        normalize_pole_solid(&current, label, options).map_err(section_error)?
    {
        face_map = pole_face_map(&face_map, normalized.faces.len());
        current = normalized;
        warnings.extend(normalized_warnings);
    }
    if let Some(normalized) =
        normalize_closed_revolve_solid(&current, solid).map_err(section_error)?
    {
        face_map = single_face_map(&face_map, normalized.faces.len());
        current = normalized;
    }
    if let Some(normalized) =
        normalize_single_torus_solid(&current, solid).map_err(section_error)?
    {
        face_map = single_face_map(&face_map, normalized.faces.len());
        current = normalized;
    }
    // 面下标保持不变（只换曲面参数化 / 交换 u/v）。
    if let Some(normalized) = normalize_numeric_surfaces(&current, solid).map_err(section_error)? {
        current = normalized;
    }
    Ok(PreparedInput {
        brep: current,
        face_map,
        warnings,
    })
}

/// 极点归一化后的面映射：每张输入极点面按顺序产出 [`POLE_LUNE_COUNT`] 张
/// 经线切片。数量对不上时退化为「全部归到第一张输入面」（不让 `provenance`
/// 越界；正常路径不会发生）。
fn pole_face_map(previous_map: &[usize], output_faces: usize) -> Vec<usize> {
    let fallback = previous_map.first().copied().unwrap_or(0);
    if previous_map.is_empty() || output_faces != previous_map.len() * POLE_LUNE_COUNT {
        return vec![fallback; output_faces];
    }
    (0..output_faces)
        .map(|index| previous_map[index / POLE_LUNE_COUNT])
        .collect()
}

/// 单面实体拆分成多面（闭合旋转面 / 单张环面）后的面映射：全部归到那张
/// 输入面。其它情况退化为第一张输入面（正常路径不会发生）。
fn single_face_map(previous_map: &[usize], output_faces: usize) -> Vec<usize> {
    let fallback = previous_map.first().copied().unwrap_or(0);
    if previous_map.len() == 1 {
        vec![previous_map[0]; output_faces]
    } else {
        vec![fallback; output_faces]
    }
}

/* ───────────────────────── 逐面对求交 ───────────────────────── */

/// 按「曲面对」分组（与 `boolean_curved::Analysis::build_cuts` 同口径），
/// 每对曲面只调用一次 S-S，再把结果挂到所有 bbox 相交的面配上。
fn intersect_face_pairs(
    analysis: &mut Analysis,
    options: &CurvedBooleanOptions,
    report: &mut ReportBuilder,
) -> AdvResult<()> {
    let first_faces: Vec<usize> = analysis
        .faces
        .iter()
        .enumerate()
        .filter(|(_, face)| face.solid == SolidId::First)
        .map(|(index, _)| index)
        .collect();
    let second_faces: Vec<usize> = analysis
        .faces
        .iter()
        .enumerate()
        .filter(|(_, face)| face.solid == SolidId::Second)
        .map(|(index, _)| index)
        .collect();

    type SurfacePairGroup = ((usize, usize), Vec<(usize, usize)>);
    let mut groups: Vec<SurfacePairGroup> = Vec::new();
    for &first_index in &first_faces {
        for &second_index in &second_faces {
            let first_face = &analysis.faces[first_index];
            let second_face = &analysis.faces[second_index];
            if !boxes_overlap(first_face.bbox, second_face.bbox, options.tolerance) {
                continue;
            }
            let key = (first_face.surface_index, second_face.surface_index);
            match groups.iter_mut().find(|(existing, _)| *existing == key) {
                Some((_, pairs)) => pairs.push((first_index, second_index)),
                None => groups.push((key, vec![(first_index, second_index)])),
            }
        }
    }

    for (_key, pairs) in groups {
        let (first_face_index, second_face_index) = pairs[0];
        let (first_surface, second_surface) = {
            let first_face = &analysis.faces[first_face_index];
            let second_face = &analysis.faces[second_face_index];
            (first_face.surface.clone(), second_face.surface.clone())
        };
        let ss_options = ss_options_for_faces(
            analysis.faces[first_face_index].bbox,
            analysis.faces[second_face_index].bbox,
            options,
        );
        // 数值对用与操作数顺序无关的规范顺序（与布尔可选路径一致）；
        // 解析对保持原顺序（闭式结果与角色无关）。
        let swapped = surface_pair_swapped(&first_surface, &second_surface, false);
        let (surface_a, surface_b) = if swapped {
            (&second_surface, &first_surface)
        } else {
            (&first_surface, &second_surface)
        };
        let result = intersect_surface_surface(surface_a, surface_b, &ss_options);
        if !result.supported {
            return Err(AdvError::new(
                "section.curves-unsupported-pair",
                format!(
                    "{} 面 × {} 面 S-S 求交不受支持：{:?}",
                    first_surface.kind(),
                    second_surface.kind(),
                    result.warnings
                ),
            ));
        }
        if result
            .warnings
            .iter()
            .any(|warning| warning.starts_with("coincident"))
        {
            report.warn(format!(
                "coincident: {} 面 × {} 面重合，交线不唯一（不伪造曲线），已跳过该面对",
                first_surface.kind(),
                second_surface.kind()
            ));
            continue;
        }
        // `allow_numeric=false` 的拒绝口径与布尔一致：内核给出 `approximate`
        // 告警或返回 approximate 曲线即拒绝，即使该对最终没有交线。
        let numeric = result
            .warnings
            .iter()
            .any(|warning| warning.starts_with("approximate"))
            || result.curves.iter().any(|curve| curve.approximate);
        if numeric && !options.allow_numeric {
            return Err(AdvError::new(
                "section.curves-numeric",
                format!(
                    "数值 S-S 交线被 allow_numeric=false 拒绝（{} 面 × {} 面）：{:?}",
                    first_surface.kind(),
                    second_surface.kind(),
                    result.warnings
                ),
            ));
        }
        if numeric {
            report.warn(format!(
                "approximate: {}×{} 使用数值交线（allow_numeric=true）",
                first_surface.kind(),
                second_surface.kind()
            ));
        }
        // 真正相切（无横截交线）不报错：写 warning 并跳过；若内核同时给出
        // 退化曲线（如平行轴圆柱相切的一条母线），曲线保留、warning 仍写。
        // `tangential` 只是「沿交线法向夹角小」的诊断，不在此列（与布尔同口径）。
        let tangent = result
            .warnings
            .iter()
            .find(|warning| warning.starts_with("tangent") && !warning.starts_with("tangential"));
        if let Some(warning) = tangent {
            report.warn(format!(
                "tangent: {} 面 × {} 面 相切（{warning}），无横截交线{}",
                first_surface.kind(),
                second_surface.kind(),
                if result.curves.is_empty() {
                    "，已跳过该面对"
                } else {
                    "；内核给出的退化曲线仍保留"
                }
            ));
            if result.curves.is_empty() {
                continue;
            }
        }
        if result.curves.is_empty() {
            continue;
        }

        // 数值 S-S 在 C0 曲面 / 角色交换时可能返回几何重合的重复链；与布尔
        // 同口径按双向 Hausdorff 距离去重（容差 `10×tolerance`）。
        let duplicate_tolerance = options.tolerance * 10.0;
        let boundary_tolerance = (options.tolerance * 10.0).max(options.chord_tolerance * 8.0);
        let mut accepted: Vec<Vec<Point3>> = Vec::new();
        let mut duplicates = 0usize;
        let mut boundary_coincident = 0usize;
        for curve in &result.curves {
            let points: Vec<Point3> = curve.points.iter().map(|sample| sample.point).collect();
            if accepted
                .iter()
                .any(|existing| polylines_coincide(existing, &points, duplicate_tolerance))
            {
                duplicates += 1;
                continue;
            }
            accepted.push(points.clone());
            // 交线整条贴在某个面的边界上（例如圆柱侧面的底圆、环面 v=0 接缝）
            // 时，它与该面边界重合、不可能落在面域内部；这类「贴边曲线」不是
            // 两实体表面的横截交线，且会让事件求交退化（边界源上的每个采样点
            // 都在交线上）。按语义直接剔除该面对，不进入事件/裁剪阶段。
            let active_pairs: Vec<(usize, usize)> = pairs
                .iter()
                .copied()
                .filter(|(first_index, second_index)| {
                    !polyline_on_face_boundary(analysis, &points, *first_index, boundary_tolerance)
                        && !polyline_on_face_boundary(
                            analysis,
                            &points,
                            *second_index,
                            boundary_tolerance,
                        )
                })
                .collect();
            if active_pairs.is_empty() {
                boundary_coincident += 1;
                continue;
            }
            let mut active_facets: [Vec<usize>; 2] = [Vec::new(), Vec::new()];
            for (first_index, second_index) in &active_pairs {
                if !active_facets[0].contains(first_index) {
                    active_facets[0].push(*first_index);
                }
                if !active_facets[1].contains(second_index) {
                    active_facets[1].push(*second_index);
                }
            }
            let (first_face, second_face) = active_pairs[0];
            analysis
                .add_cut(
                    first_face,
                    second_face,
                    swapped,
                    curve,
                    &active_pairs,
                    &active_facets,
                )
                .map_err(section_error)?;
        }
        if duplicates > 0 {
            report.warn(format!(
                "dedupe: {}×{} 的 S-S 返回了 {duplicates} 条与已接受交线几何重合的重复链，已剔除",
                first_surface.kind(),
                second_surface.kind()
            ));
        }
        if boundary_coincident > 0 {
            report.warn(format!(
                "boundary: {}×{} 的 {boundary_coincident} 条交线整条贴在面边界上（与实体边重合），按「只报面域内部曲线」的语义不输出",
                first_surface.kind(),
                second_surface.kind()
            ));
        }
    }
    Ok(())
}

/// 一条 3D 折线是否整条贴在 `face` 的边界上（到面边界源折线的距离都不超过
/// `tolerance`）。
///
/// 用于在**进入事件/裁剪阶段前**剔除「贴边曲线」：交线与某张面的边界重合时
/// （圆柱侧面的底圆、单张环面的 v=0 接缝、极点归一化球面的赤道接缝等），
/// 它不可能落在该面的参数域内部，也不是两实体表面的横截交线；而且它会让
/// `build_events` 的「交线 × 面边界」折线求交在边界源的**每个采样点**上报
/// 命中（>8 直接判相切），必须提前排除。
///
/// 只抽最多 33 个**实际采样点**（交线采样可能上千点，逐点求距离太贵）；只要
/// 有一个采样点离边界超过容差就返回 `false`（保守保留，宁可多算不可漏报）。
/// 采样点少于 8 个的曲线（无界直线的 2 个代表点）不做判定，直接保留。
fn polyline_on_face_boundary(
    analysis: &Analysis,
    points: &[Point3],
    face_index: usize,
    tolerance: f64,
) -> bool {
    // 采样点太少（<= 4）的曲线不做贴边判定：无界直线的 S-S 输出只有 2 个
    // 代表点，不能代表延长后的整条线；这种情况保守保留（宁可进入事件阶段
    // 由 `section.curves-tangent` 显式失败，也不静默丢真实交线）。
    if points.len() < 8 {
        return false;
    }
    let mut boundary_sources: Vec<usize> = Vec::new();
    for usage in &analysis.faces[face_index].usages {
        if !boundary_sources.contains(&usage.source) {
            boundary_sources.push(usage.source);
        }
    }
    if boundary_sources.is_empty() {
        return false;
    }
    // 只取**实际采样点**（不插值）：折线插值点落在弦上，离真实曲面最多一个
    // 弦高（数值交线采样稀疏时可达 1e-3），会把贴边判定误判成「不在边界」。
    let samples = points.len().min(33);
    for sample in 0..samples {
        let index = sample * (points.len() - 1) / (samples - 1);
        let point = points[index];
        let mut distance = f64::INFINITY;
        for source in &boundary_sources {
            distance = distance.min(point_polyline_distance(
                point,
                &analysis.sources[*source].points,
            ));
            if distance <= tolerance {
                break;
            }
        }
        if distance > tolerance {
            return false;
        }
    }
    true
}

/* ───────────────────────── 双向裁剪与输出点列 ───────────────────────── */

/// 一个已裁剪片段：3D 点列 + 它所属的输入面对 + 曲线语义标签。
#[derive(Clone, Debug)]
struct Fragment {
    points: Vec<Point3>,
    provenance: (usize, usize),
    closed: bool,
    approximate: bool,
    analytic: Option<&'static str>,
}

/// 把每条交线按面边界事件切开，逐段做「两张具体面」的 UV 周期对齐与面域
/// 包含判定；只有两张面域都包含的区间保留（与布尔 `split_face` 的
/// 「交线片只在两侧面域内才是共享边界」判据一致）。
fn clip_cuts(
    analysis: &Analysis,
    options: &CurvedBooleanOptions,
    first_map: &[usize],
    second_map: &[usize],
) -> AdvResult<Vec<Fragment>> {
    let mut fragments: Vec<Fragment> = Vec::new();
    for cut in &analysis.cuts {
        let source = &analysis.sources[cut.source];
        if source.events.len() < 2 {
            continue;
        }
        let analytic = if cut.approximate {
            None
        } else {
            analytic_name(cut.analytic)
        };
        for &(first_face_index, second_face_index) in &cut.pairs {
            let first_side = if cut.facets[0].contains(&first_face_index) {
                0
            } else {
                1
            };
            let second_side = 1 - first_side;
            let mut runs: Vec<(f64, f64)> = Vec::new();
            for pair in source.events.windows(2) {
                let (t0, t1) = (pair[0].t, pair[1].t);
                if t1 - t0 <= 1e-12 {
                    continue;
                }
                let Some(uv_first) = align_piece_uv(
                    collect_uv(&cut.uv[first_side], &source.params, t0, t1),
                    &analysis.faces[first_face_index],
                    options,
                )
                .map_err(section_error)?
                else {
                    continue;
                };
                let Some(uv_second) = align_piece_uv(
                    collect_uv(&cut.uv[second_side], &source.params, t0, t1),
                    &analysis.faces[second_face_index],
                    options,
                )
                .map_err(section_error)?
                else {
                    continue;
                };
                if !piece_inside_face(
                    &uv_first,
                    &analysis.faces[first_face_index],
                    options.uv_tolerance,
                ) || !piece_inside_face(
                    &uv_second,
                    &analysis.faces[second_face_index],
                    options.uv_tolerance,
                ) {
                    continue;
                }
                // 相邻「都在面域内」的区间（中间只隔一个贴边事件）合并成一段。
                match runs.last_mut() {
                    Some(last) if t0 <= last.1 + 1e-12 => last.1 = t1,
                    _ => runs.push((t0, t1)),
                }
            }
            let provenance = (
                first_map[analysis.faces[first_face_index].input],
                second_map[analysis.faces[second_face_index].input],
            );
            for (t0, t1) in runs {
                let mut points = source.range_points(t0, t1);
                let closed = source.closed && t0 <= 1e-9 && t1 >= 1.0 - 1e-9;
                if closed && points.len() >= 2 {
                    // 统一出口的闭曲线约定：不重复首点（与 P0 适配器一致）。
                    if points[0].approx_eq(*points.last().unwrap(), options.tolerance * 10.0) {
                        points.pop();
                    }
                }
                points.dedup_by(|left, right| left.approx_eq(*right, options.tolerance * 10.0));
                if points.len() < 2 {
                    continue;
                }
                fragments.push(Fragment {
                    points,
                    provenance,
                    closed,
                    approximate: cut.approximate,
                    analytic,
                });
            }
        }
    }
    Ok(fragments)
}

/// 闭式交线的类型名（与 P0 `surface_surface_report` 同口径）。
fn analytic_name(analytic: Option<SsAnalytic>) -> Option<&'static str> {
    match analytic {
        Some(SsAnalytic::Line { .. }) => Some("line"),
        Some(SsAnalytic::Circle { .. }) => Some("circle"),
        Some(SsAnalytic::Ellipse { .. }) => Some("ellipse"),
        None => None,
    }
}

/// 片段端点拼接容差：覆盖事件正规化的 3D 阈值（与布尔
/// `event_snap_distance` 同口径）。
fn stitch_tolerance(options: &CurvedBooleanOptions) -> f64 {
    (options.tolerance * 10.0).max(options.chord_tolerance * 4.0)
}

/// 按端点连通性把片段拼成交线（可反向），闭环去掉重复首点。
///
/// 同一闭环可能跨多个面对（例如两个偏置盒子 → 正六边形闭环、球面 × 平面
/// → 整圆）；`provenance` 取起点片段的面配，`analytic` 只在整条曲线来自
/// 单片段时保留（拼接后不再是单一闭式曲线）。
fn stitch_fragments(fragments: Vec<Fragment>, tolerance: f64) -> Vec<IntersectionCurve> {
    let mut used = vec![false; fragments.len()];
    let mut curves: Vec<IntersectionCurve> = Vec::new();
    for start in 0..fragments.len() {
        if used[start] {
            continue;
        }
        used[start] = true;
        let mut points = fragments[start].points.clone();
        let mut approximate = fragments[start].approximate;
        let mut analytic = fragments[start].analytic;
        let mut closed = fragments[start].closed;
        let provenance = fragments[start].provenance;
        let mut merged = 1usize;

        if !closed {
            // 向尾部延伸。
            while let Some((index, at_start)) =
                nearest_free_endpoint(&fragments, &used, *points.last().unwrap(), tolerance)
            {
                used[index] = true;
                let mut next = fragments[index].points.clone();
                if !at_start {
                    next.reverse();
                }
                if let Some(first) = next.first() {
                    if first.approx_eq(*points.last().unwrap(), tolerance) {
                        next.remove(0);
                    }
                }
                points.extend(next);
                approximate |= fragments[index].approximate;
                merged += 1;
            }
            // 向头部延伸。
            while let Some((index, _at_start)) =
                nearest_free_endpoint(&fragments, &used, points[0], tolerance)
            {
                used[index] = true;
                let mut next = fragments[index].points.clone();
                // 需要 `next` 的尾部接当前头部：端点对上即可，方向随几何决定。
                let tail_matches = next
                    .last()
                    .is_some_and(|point| point.approx_eq(points[0], tolerance));
                if !tail_matches {
                    next.reverse();
                }
                if next
                    .last()
                    .is_some_and(|point| point.approx_eq(points[0], tolerance))
                {
                    next.pop();
                }
                next.extend(points);
                points = next;
                approximate |= fragments[index].approximate;
                merged += 1;
            }
            if points.len() >= 2 {
                let head = points[0];
                if head.approx_eq(*points.last().unwrap(), tolerance) {
                    closed = true;
                    points.pop();
                }
            }
        }
        if merged > 1 {
            // 拼接曲线不再是单一闭式曲线（形状仍由精确/数值采样给出）。
            analytic = None;
        }
        if points.len() < 2 {
            continue;
        }
        curves.push(IntersectionCurve {
            points,
            closed,
            approximate,
            analytic,
            provenance: Some(provenance),
        });
    }
    curves
}

/// 在未使用的**开片段**里找离 `target` 最近的端点（返回片段下标与端点是否
/// 是片段首点）。已闭合的片段不参与拼接。
fn nearest_free_endpoint(
    fragments: &[Fragment],
    used: &[bool],
    target: Point3,
    tolerance: f64,
) -> Option<(usize, bool)> {
    let mut best: Option<(usize, bool, f64)> = None;
    for (index, fragment) in fragments.iter().enumerate() {
        if used[index] || fragment.closed {
            continue;
        }
        let first = fragment.points[0];
        let last = *fragment.points.last().unwrap();
        let first_distance = first.distance_to(target);
        let last_distance = last.distance_to(target);
        let (at_start, distance) = if first_distance <= last_distance {
            (true, first_distance)
        } else {
            (false, last_distance)
        };
        if distance > tolerance {
            continue;
        }
        if best
            .map(|(_, _, best_distance)| distance < best_distance)
            .unwrap_or(true)
        {
            best = Some((index, at_start, distance));
        }
    }
    best.map(|(index, at_start, _)| (index, at_start))
}

/* ───────────────────────── 报告构造 ───────────────────────── */

#[derive(Default)]
struct ReportBuilder {
    warnings: Vec<String>,
}

impl ReportBuilder {
    fn warn(&mut self, message: impl Into<String>) {
        let message = message.into();
        if !self.warnings.contains(&message) {
            self.warnings.push(message);
        }
    }
}

/* ───────────────────────── 错误码映射 ───────────────────────── */

/// 把复用布尔面域分析时得到的 `boolean.curved-*` / `boolean.*` 错误码换成
/// 稳定的 `section.curves-*` 命名空间；已是 `section.*` 的错误原样返回。
///
/// 错误消息不改写（保留实体/面号/曲面种类等定位信息），只在无法归类时把
/// 原错误码附在消息末尾，避免静默丢失来源。
fn section_error(error: AdvError) -> AdvError {
    let code = match error.code {
        "boolean.curved-empty" => "section.curves-empty",
        "boolean.curved-open" => "section.curves-open",
        "boolean.curved-tolerance" => "section.curves-tolerance",
        "boolean.curved-surface" => "section.curves-surface",
        "boolean.curved-unsupported-surface" => "section.curves-unsupported-surface",
        "boolean.curved-unsupported" => "section.curves-unsupported-pair",
        "boolean.curved-loop" => "section.curves-loop",
        "boolean.curved-loop-orientation" => "section.curves-loop-orientation",
        "boolean.curved-degenerate-loop" => "section.curves-degenerate-loop",
        "boolean.curved-closed-surface" => "section.curves-closed-surface",
        "boolean.curved-pole-domain" => "section.curves-pole-domain",
        "boolean.curved-pole-mixed" => "section.curves-pole-mixed",
        "boolean.curved-pole-reversed" => "section.curves-pole-reversed",
        "boolean.curved-pole-radius" => "section.curves-pole-radius",
        "boolean.curved-pole-degenerate" => "section.curves-pole-degenerate",
        "boolean.curved-bbox" => "section.curves-bbox",
        "boolean.curved-edge" => "section.curves-edge",
        "boolean.curved-trim" => "section.curves-trim",
        "boolean.curved-project" => "section.curves-project",
        "boolean.curved-surface-domain" => "section.curves-surface-domain",
        "boolean.curved-seam" => "section.curves-seam",
        "boolean.curved-tangent" => "section.curves-tangent",
        "boolean.curved-numeric" => "section.curves-numeric",
        "boolean.curved-coincident" => "section.curves-coincident",
        "boolean.curved-line-uv" => "section.curves-line-uv",
        "boolean.curved-non-manifold" => "section.curves-non-manifold",
        "boolean.curved-invalid"
        | "boolean.curved-region"
        | "boolean.curved-region-count"
        | "boolean.curved-classify"
        | "boolean.curved-orientation" => "section.curves-invalid",
        other if other.starts_with("section.") => return error,
        other if other.starts_with("boolean.") => "section.curves-invalid",
        _ => return error,
    };
    if code == "section.curves-invalid" {
        return AdvError::new(
            code,
            format!("{}（原错误码 {}）", error.message, error.code),
        );
    }
    AdvError::new(code, error.message)
}
