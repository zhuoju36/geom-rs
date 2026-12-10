//! M5.2 一般抽壳：解析曲面（平面 / 圆柱 / 球面）的偏移 + 开口面。
//!
//! 语义与 [`crate::shell::shell_solid`] 一致：`thickness > 0` 向内（原表面在外），
//! `thickness < 0` 向外（原表面为内腔壁）；`open_faces` 为被移除的开口面。
//!
//! 支持矩阵（MVP，M5.2）：
//! - 输入：闭合、单壳、每面单 outer 环、`face.reversed == false` 的平面/圆柱/球面；
//! - 闭合抽壳：外壳 = 原始面，内壳 = 解析偏移面（平面平移 / 圆柱半径 −t /
//!   球面半径 −t）；
//! - 开口面：MVP 只支持**平面**开口面（曲面开口显式 `shell.unsupported`），
//!   开口 rim 由「原外环 + 内环」单张平面面片表示；
//! - 厚度符号：闭合壳支持正/负；开口只支持正（向外 + 开口显式 unsupported）。
//!
//! 算法：
//! 1. 提取拓扑（焊接顶点、面的 3D 边界段、每条边的两次使用）；
//! 2. 每个顶点求「所有关联偏移曲面」的交点：≥3 个曲面用 Newton（最小二乘），
//!    2 个曲面若是接缝用沿接缝的一维求根，否则仅在两偏移面重合（如同球的
//!    两个半球）时按法向偏移取点；
//! 3. 每条边：同一面的两个使用 → 沿法向映射原边界段；两个不同面 → 对两张
//!    偏移曲面做解析 S-S 求交（复用 `geom-nurbs`），只接受直线/圆交线，
//!    按与原始边的距离选分支、按原始边方向在两条候选圆弧中选方向；
//! 4. 用 [`CurvedSolidBuilder`] 重建全部面（原始面 + 偏移面 + rim）并装配；
//! 5. 体积自检（[`crate::solid_volume_analytic`]）+ `Brep::validate`。
//!
//! 显式 unsupported：NURBS/旋转/拉伸/圆锥/圆环面；带内环面；多壳输入；
//! 非平面开口面；曲面开口；相邻两个开口面；输入面 `reversed=true`。

use geom_core::codes;
use std::collections::BTreeMap;

use geom_core::brep::{Brep, LoopKind, NaturalDomain};
use geom_core::curve::Curve;
use geom_core::math::Point3;
use geom_core::surface::{CylinderSurface, PlaneSurface, SphereSurface};
use geom_core::Surface;
use geom_nurbs::surface_surface::{intersect_surface_surface, SsAnalytic, SsOptions};

use crate::curved::{CurvedSolidBuilder, SegmentGeom};
use crate::error::{AdvError, AdvResult};
use crate::topology::is_straight;

/// 一般解析曲面抽壳入口（由 [`crate::shell::shell_solid`] 在非全平面输入时调用）。
pub(crate) fn shell_solid_analytic(
    brep: &Brep,
    thickness: f64,
    open_faces: &[usize],
) -> AdvResult<Brep> {
    if !thickness.is_finite() || thickness == 0.0 {
        return Err(AdvError::new(
            codes::SHELL_THICKNESS,
            format!("抽壳厚度必须是非零有限数，实际 {thickness}"),
        ));
    }
    let input = AnalyticInput::extract(brep)?;
    let tolerance = input.tolerance;
    if thickness.abs() >= input.scale {
        return Err(AdvError::new(
            codes::SHELL_THICKNESS,
            format!(
                "厚度 {} 不小于模型尺度 {}，偏移必然自交",
                thickness.abs(),
                input.scale
            ),
        ));
    }
    let mut open = vec![false; input.faces.len()];
    for face in open_faces {
        if *face >= input.faces.len() {
            return Err(AdvError::new(
                "shell.open-face",
                format!("开口面索引 {face} 越界（faces 长度 {}）", input.faces.len()),
            ));
        }
        if open[*face] {
            return Err(AdvError::new(
                "shell.open-face",
                format!("开口面 {face} 被重复指定"),
            ));
        }
        open[*face] = true;
    }
    if open.iter().all(|flag| *flag) {
        return Err(AdvError::new(
            "shell.open-face",
            "所有面都开口，抽壳没有材料（请至少保留一个面）",
        ));
    }
    if thickness < 0.0 && open.iter().any(|flag| *flag) {
        return Err(AdvError::new(
            codes::SHELL_UNSUPPORTED,
            "向外抽壳（thickness < 0）与开口面组合在 M5.2 未支持；请改用向内抽壳",
        ));
    }

    // 偏移曲面（保留面）与开口面约束（原始面）。
    let mut offset_surfaces: Vec<Option<Surface>> = Vec::with_capacity(input.faces.len());
    for (face_index, face) in input.faces.iter().enumerate() {
        if open[face_index] {
            offset_surfaces.push(None);
        } else {
            offset_surfaces.push(Some(offset_surface(&face.surface, thickness, tolerance)?));
        }
    }
    let constraint = |face_index: usize| -> &Surface {
        match &offset_surfaces[face_index] {
            Some(surface) => surface,
            None => &input.faces[face_index].surface,
        }
    };

    // 开口面必须为平面，且不能两个开口面共边。
    for (face_index, face) in input.faces.iter().enumerate() {
        if open[face_index] && !matches!(face.surface, Surface::Plane(_)) {
            return Err(AdvError::new(
                codes::SHELL_UNSUPPORTED,
                format!(
                    "开口面 {face_index} 是 {} 曲面；M5.2 一般抽壳只支持平面开口面",
                    face.surface.kind()
                ),
            ));
        }
    }
    for (edge, uses) in &input.uses_by_edge {
        if uses.len() != 2 {
            return Err(AdvError::new(
                codes::SHELL_UNSUPPORTED,
                format!("边 {edge} 被使用 {} 次（要求 2）", uses.len()),
            ));
        }
        let first = input.uses[uses[0]].face;
        let second = input.uses[uses[1]].face;
        if open[first] && open[second] {
            return Err(AdvError::new(
                codes::SHELL_UNSUPPORTED,
                format!("边 {edge} 两侧都是开口面；相邻开口面在 M5.2 未支持"),
            ));
        }
    }

    // 1) 内顶点。
    let mut inner_vertices: Vec<Option<Point3>> = vec![None; input.vertices.len()];
    for vertex in 0..input.vertices.len() {
        let incident_faces = input.vertex_faces.get(&vertex).cloned().unwrap_or_default();
        if incident_faces.is_empty() {
            continue;
        }
        let point = input.vertices[vertex];
        let active: Vec<usize> = incident_faces
            .iter()
            .copied()
            .filter(|face| !open[*face])
            .collect();
        if active.is_empty() {
            return Err(AdvError::new(
                codes::SHELL_UNSUPPORTED,
                format!("顶点 {vertex} 只关联开口面，内腔没有材料约束"),
            ));
        }
        let mut surfaces: Vec<Surface> = Vec::new();
        for face in &incident_faces {
            surfaces.push(constraint(*face).clone());
        }
        let inner = if surfaces.len() >= 3 {
            solve_multi_surface(&surfaces, point, tolerance, input.scale)?
        } else if surfaces.len() == 2 {
            solve_two_surface_vertex(
                &input,
                vertex,
                &surfaces,
                &incident_faces,
                thickness,
                tolerance,
                point,
            )?
        } else {
            map_point_to_offset(&input.faces[incident_faces[0]].surface, thickness, point)?
        };
        if !inner.is_finite() {
            return Err(AdvError::new(
                "shell.self-intersection",
                format!("顶点 {vertex} 的内点非有限"),
            ));
        }
        inner_vertices[vertex] = Some(inner);
    }

    // 2) 每条边的内边界段（按每个 use 的走向分别构造）。
    let mut inner_segments: Vec<Option<SegmentGeom>> = vec![None; input.uses.len()];
    for (edge, uses) in &input.uses_by_edge {
        let first_use = &input.uses[uses[0]];
        let second_use = &input.uses[uses[1]];
        if first_use.face == second_use.face {
            // 接缝：沿法向映射整段，再把端点收到内顶点（如管壳接缝被端面截短）。
            let surface = &input.faces[first_use.face].surface;
            for use_index in uses {
                let use_ = &input.uses[*use_index];
                let mapped = map_segment_to_offset(surface, thickness, use_.segment)?;
                let start = inner_vertices[use_.start_vertex]
                    .ok_or_else(|| AdvError::new("shell.internal", "内顶点缺失（接缝起点）"))?;
                let end = inner_vertices[use_.end_vertex]
                    .ok_or_else(|| AdvError::new("shell.internal", "内顶点缺失（接缝终点）"))?;
                inner_segments[*use_index] =
                    Some(trim_mapped_segment(mapped, start, end, tolerance)?);
            }
            continue;
        }
        let surface_first = constraint(first_use.face);
        let surface_second = constraint(second_use.face);
        if surfaces_coincident(surface_first, surface_second, tolerance) {
            // 两张偏移面几何重合（如同球的两个半球共享赤道、同一圆柱的
            // 两个接缝面）：沿法向映射原边界段。
            let first_surface = &input.faces[first_use.face].surface;
            let second_surface = &input.faces[second_use.face].surface;
            for use_index in uses {
                let use_ = &input.uses[*use_index];
                let surface = if use_.face == first_use.face {
                    first_surface
                } else {
                    second_surface
                };
                let mapped = map_segment_to_offset(surface, thickness, use_.segment)?;
                let start = inner_vertices[use_.start_vertex]
                    .ok_or_else(|| AdvError::new("shell.internal", "内顶点缺失（重合面起点）"))?;
                let end = inner_vertices[use_.end_vertex]
                    .ok_or_else(|| AdvError::new("shell.internal", "内顶点缺失（重合面终点）"))?;
                inner_segments[*use_index] =
                    Some(trim_mapped_segment(mapped, start, end, tolerance)?);
            }
            continue;
        }
        let ss = intersect_surface_surface(
            surface_first,
            surface_second,
            &SsOptions {
                tolerance: (tolerance * 10.0).max(1e-9),
                closed_samples: 256,
                ..SsOptions::default()
            },
        );
        if !ss.supported {
            return Err(AdvError::new(
                codes::SHELL_UNSUPPORTED,
                format!(
                    "边 {edge} 的偏移曲面求交（{} × {}）未支持：{}",
                    surface_first.kind(),
                    surface_second.kind(),
                    ss.warnings.join("; ")
                ),
            ));
        }
        if ss.curves.is_empty() {
            return Err(AdvError::new(
                "shell.self-intersection",
                format!("边 {edge} 的两张偏移曲面没有交线（厚度过大/相离）"),
            ));
        }
        let original = first_use.segment;
        let candidates: Vec<&geom_nurbs::surface_surface::IntersectionCurve> = ss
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
            return Err(AdvError::new(
                codes::SHELL_UNSUPPORTED,
                format!(
                    "边 {edge} 的偏移曲面交线不是直线/圆（{}），M5.2 抽壳只支持直边/圆边",
                    ss.curves
                        .iter()
                        .map(|curve| curve.kind.as_str())
                        .collect::<Vec<_>>()
                        .join(", ")
                ),
            ));
        }
        let midpoint = original.midpoint();
        let best = candidates
            .iter()
            .min_by(|a, b| {
                let distance_a = a
                    .point_list()
                    .into_iter()
                    .map(|point| point.distance_to(midpoint))
                    .fold(f64::INFINITY, f64::min);
                let distance_b = b
                    .point_list()
                    .into_iter()
                    .map(|point| point.distance_to(midpoint))
                    .fold(f64::INFINITY, f64::min);
                distance_a
                    .partial_cmp(&distance_b)
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .expect("候选非空");
        for use_index in uses {
            let use_ = &input.uses[*use_index];
            let start_vertex = use_.start_vertex;
            let end_vertex = use_.end_vertex;
            let start = inner_vertices[start_vertex]
                .ok_or_else(|| AdvError::new("shell.internal", "内顶点缺失（起点）"))?;
            let end = inner_vertices[end_vertex]
                .ok_or_else(|| AdvError::new("shell.internal", "内顶点缺失（终点）"))?;
            let segment = build_inner_segment(best, start, end, &use_.segment, tolerance)?;
            inner_segments[*use_index] = Some(segment);
        }
    }

    // 3) 装配。
    let mut builder = CurvedSolidBuilder::new(tolerance);
    builder.allow_single_edge_loops();
    let mut original_face_indices = Vec::with_capacity(input.faces.len());
    let mut offset_face_indices = Vec::with_capacity(input.faces.len());
    let mut rim_face_indices = Vec::new();
    for (face_index, face) in input.faces.iter().enumerate() {
        if open[face_index] {
            continue;
        }
        let original_reversed = thickness < 0.0;
        let mut original_loop_data: Vec<(LoopKind, Vec<SegmentGeom>)> = Vec::new();
        for segments in face.loop_segments() {
            original_loop_data.push((LoopKind::Outer, segments));
        }
        let original_face = builder.add_face_multi(
            face.surface.clone(),
            &original_loop_data,
            original_reversed,
            face.natural_domain,
        )?;
        original_face_indices.push(original_face);
        let offset = offset_surfaces[face_index]
            .clone()
            .expect("保留面应有偏移曲面");
        let inner_loops = face.inner_loops(&inner_segments)?;
        let inner_domain = if matches!(offset, Surface::Sphere(_)) {
            face.natural_domain
        } else {
            None
        };
        let mut inner_loop_data: Vec<(LoopKind, Vec<SegmentGeom>)> = Vec::new();
        for segments in inner_loops {
            inner_loop_data.push((LoopKind::Outer, segments));
        }
        let offset_face =
            builder.add_face_multi(offset, &inner_loop_data, thickness > 0.0, inner_domain)?;
        offset_face_indices.push(offset_face);
    }
    // 开口 rim：平面面 + 外环（原始）+ 内环（内边界反向）。
    for (face_index, face) in input.faces.iter().enumerate() {
        if !open[face_index] {
            continue;
        }
        let outer = face.loop_segments();
        let inner = face.inner_loops(&inner_segments)?;
        if inner.len() != outer.len() {
            return Err(AdvError::new(
                codes::SHELL_UNSUPPORTED,
                "开口面的内环数量与原始环数量不一致",
            ));
        }
        let mut loops: Vec<(LoopKind, Vec<SegmentGeom>)> = Vec::new();
        for segments in &outer {
            loops.push((LoopKind::Outer, segments.clone()));
        }
        for segments in &inner {
            // 环面（annulus）的内环必须与外环反向：外环沿用开放面边界方向，
            // 内环若也沿用同一方向，内外环在平面内同向卷绕，rim 面的外向定向
            // 就与相邻内腔面冲突（validate 报 shell.orientation）。原注释假设
            // “开放面 trim 方向本身与保留面相反”，这对带 face.reversed 的内腔面
            // 不成立，因此这里把内环整体反向（倒序 + 每段反向）。
            let reversed: Vec<SegmentGeom> = segments
                .iter()
                .rev()
                .map(|segment| segment.reversed())
                .collect();
            loops.push((LoopKind::Inner, reversed));
        }
        let rim = builder.add_face_multi(face.surface.clone(), &loops, false, None)?;
        rim_face_indices.push(rim);
    }

    let mut brep = builder.finish(true)?;
    if !open.iter().any(|flag| *flag) {
        brep.shells = if thickness > 0.0 {
            vec![
                geom_core::brep::Shell {
                    faces: original_face_indices,
                    closed: true,
                },
                geom_core::brep::Shell {
                    faces: offset_face_indices,
                    closed: true,
                },
            ]
        } else {
            vec![
                geom_core::brep::Shell {
                    faces: offset_face_indices,
                    closed: true,
                },
                geom_core::brep::Shell {
                    faces: original_face_indices,
                    closed: true,
                },
            ]
        };
    } else {
        let mut faces = original_face_indices;
        faces.extend(rim_face_indices);
        faces.extend(offset_face_indices);
        brep.shells = vec![geom_core::brep::Shell {
            faces,
            closed: true,
        }];
    }
    brep.flags.closed = true;
    brep.flags.solid = true;
    brep.validate().map_err(|errors| {
        AdvError::new(
            "shell.invalid-brep",
            format!("解析曲面抽壳结果未通过 geom-core 校验：{errors}"),
        )
    })?;
    if crate::naked_edge_count(&brep) != 0 {
        return Err(AdvError::new(
            "shell.not-watertight",
            format!(
                "解析曲面抽壳结果存在 {} 条裸边；拒绝输出非水密实体",
                crate::naked_edge_count(&brep)
            ),
        ));
    }
    let volume = crate::solid_volume_analytic(&brep, tolerance.max(1e-9)).map_err(|error| {
        AdvError::new(
            "shell.invalid-volume",
            format!("抽壳结果体积自检失败：{}", error.message),
        )
    })?;
    if !volume.is_finite() || volume <= 0.0 {
        return Err(AdvError::new(
            codes::SHELL_THICKNESS,
            format!("抽壳结果体积 {volume} 非正，厚度/开口非法"),
        ));
    }
    Ok(brep)
}

/* ───────────────────────── 输入提取 ───────────────────────── */

struct InputFace {
    surface: Surface,
    loops: Vec<Vec<SegmentGeom>>,
    uses: Vec<Vec<usize>>,
    natural_domain: Option<NaturalDomain>,
}

impl InputFace {
    fn loop_segments(&self) -> Vec<Vec<SegmentGeom>> {
        self.loops.clone()
    }

    fn inner_loops(
        &self,
        inner_segments: &[Option<SegmentGeom>],
    ) -> AdvResult<Vec<Vec<SegmentGeom>>> {
        let mut output = Vec::with_capacity(self.loops.len());
        for loop_uses in &self.uses {
            let mut segments = Vec::with_capacity(loop_uses.len());
            for use_index in loop_uses {
                segments.push(
                    inner_segments[*use_index]
                        .ok_or_else(|| AdvError::new("shell.internal", "内边界段缺失"))?,
                );
            }
            output.push(segments);
        }
        Ok(output)
    }
}

struct Use {
    face: usize,
    segment: SegmentGeom,
    start_vertex: usize,
    end_vertex: usize,
}

struct AnalyticInput {
    tolerance: f64,
    scale: f64,
    vertices: Vec<Point3>,
    faces: Vec<InputFace>,
    uses: Vec<Use>,
    uses_by_edge: BTreeMap<usize, Vec<usize>>,
    vertex_faces: BTreeMap<usize, Vec<usize>>,
}

impl AnalyticInput {
    fn extract(brep: &Brep) -> AdvResult<Self> {
        if !brep.flags.closed || brep.shells.len() != 1 {
            return Err(AdvError::new(
                codes::SHELL_UNSUPPORTED,
                "解析曲面抽壳要求闭合、单壳输入（多壳/带空腔输入未支持）",
            ));
        }
        let tolerance = brep.tolerance.max(1e-9);
        let mut vertices: Vec<Point3> = Vec::new();
        let weld = |point: Point3, vertices: &mut Vec<Point3>| -> AdvResult<usize> {
            if !point.is_finite() {
                return Err(AdvError::new("shell.non-finite", "输入拓扑存在非有限点"));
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
            if face.reversed {
                return Err(AdvError::new(
                    codes::SHELL_UNSUPPORTED,
                    format!(
                        "faces[{face_index}] 带 reversed 标志；M5.2 解析抽壳要求 reversed=false"
                    ),
                ));
            }
            let surface = brep
                .surfaces
                .get(face.surface)
                .ok_or_else(|| {
                    AdvError::new(
                        "shell.surface",
                        format!("faces[{face_index}].surface 索引越界"),
                    )
                })?
                .clone();
            // 圆轮廓的拉伸面（`geom_ops::extrude_solid` 的圆柱侧面）等价于解析
            // 圆柱面：归一化后走解析偏移；其它拉伸/旋转曲面仍显式 unsupported。
            let (surface, converted) = match normalize_surface(&surface) {
                Some(normalized) => (normalized, true),
                None => (surface, false),
            };
            if !matches!(
                surface,
                Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_)
            ) {
                // 保持 M4.4 的既有错误码：非平面面片的抽壳一律 `blend.unsupported`，
                // 由上层回退 OCCT（M5.1/一般 NURBS 偏移显式 unsupported）。
                return Err(AdvError::new(
                    codes::BLEND_UNSUPPORTED,
                    format!(
                        "faces[{face_index}] 是 {} 曲面；解析抽壳只支持 plane/cylinder/sphere（NURBS/旋转/拉伸/圆锥/圆环显式 unsupported）",
                        surface.kind()
                    ),
                ));
            }
            // 面的外法向由环方向决定（`geom_ops` 构造的端盖可能用「参数法向朝
            // 内 + 反向环」表达外法向）。平面可以安全翻法向；曲面要求参数法向
            // 已朝外，否则显式 unsupported。归一化后的解析圆柱/球面参数法向
            // 天然朝外，不再参考原拉伸/旋转面的 UV 环符号。
            let loop_sign = if converted {
                1.0
            } else {
                loop_orientation_sign(brep, face_index, tolerance)
            };
            let (surface, _flipped) = if loop_sign < 0.0 {
                match &surface {
                    Surface::Plane(plane) => (
                        Surface::Plane(PlaneSurface {
                            origin: plane.origin,
                            normal: -plane.normal,
                            x_axis: plane.x_axis,
                        }),
                        true,
                    ),
                    other => {
                        return Err(AdvError::new(
                            codes::SHELL_UNSUPPORTED,
                            format!(
                                "faces[{face_index}] 的环方向表明外法向与 {} 曲面参数法向相反；M5.2 只支持参数法向朝外的曲面",
                                other.kind()
                            ),
                        ))
                    }
                }
            } else {
                (surface, false)
            };
            if face.loops.len() != 1 {
                return Err(AdvError::new(
                    codes::SHELL_UNSUPPORTED,
                    format!(
                        "faces[{face_index}] 有 {} 个环；带内环的面（孔）未支持",
                        face.loops.len()
                    ),
                ));
            }
            let loop_index = face.loops[0];
            let loop_object = brep.loops.get(loop_index).ok_or_else(|| {
                AdvError::new("shell.loop", format!("faces[{face_index}] 的环索引越界"))
            })?;
            if loop_object.kind != LoopKind::Outer {
                return Err(AdvError::new(
                    codes::SHELL_UNSUPPORTED,
                    format!("faces[{face_index}] 的首环不是 outer 环"),
                ));
            }
            let mut segments = Vec::with_capacity(loop_object.trims.len());
            let mut slots = Vec::with_capacity(loop_object.trims.len());
            for trim_index in &loop_object.trims {
                let trim = brep.trims.get(*trim_index).ok_or_else(|| {
                    AdvError::new("shell.trim", format!("trim {trim_index} 索引越界"))
                })?;
                let edge_index = trim.edge.ok_or_else(|| {
                    AdvError::new(
                        codes::SHELL_UNSUPPORTED,
                        format!("trims[{trim_index}] 没有 edge 引用；要求完整拓扑"),
                    )
                })?;
                let segment = trim_segment(brep, *trim_index, tolerance)?;
                let start_vertex = weld(segment.start(), &mut vertices)?;
                let end_vertex = weld(segment.end(), &mut vertices)?;
                if start_vertex == end_vertex
                    && segment.midpoint().distance_to(segment.start()) <= tolerance
                {
                    return Err(AdvError::new(
                        "shell.degenerate-edge",
                        format!("trims[{trim_index}] 是退化边"),
                    ));
                }
                segments.push(segment);
                let use_index = uses.len();
                slots.push(use_index);
                uses.push(Use {
                    face: face_index,
                    segment,
                    start_vertex,
                    end_vertex,
                });
                uses_by_edge.entry(edge_index).or_default().push(use_index);
            }
            let is_plane = matches!(surface, Surface::Plane(_));
            faces.push(InputFace {
                surface,
                loops: vec![segments],
                uses: vec![slots],
                natural_domain: if converted || is_plane {
                    None
                } else {
                    brep.face_natural_domain(face_index)
                },
            });
        }
        for (edge, list) in &uses_by_edge {
            if list.len() != 2 {
                return Err(AdvError::new(
                    codes::SHELL_UNSUPPORTED,
                    format!("边 {edge} 被使用 {} 次（要求恰好 2）", list.len()),
                ));
            }
        }
        let mut vertex_faces: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for use_ in &uses {
            let entry = vertex_faces.entry(use_.start_vertex).or_default();
            if !entry.contains(&use_.face) {
                entry.push(use_.face);
            }
            let entry = vertex_faces.entry(use_.end_vertex).or_default();
            if !entry.contains(&use_.face) {
                entry.push(use_.face);
            }
        }
        let scale = bbox_diagonal(&vertices).max(1.0);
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

/// 面外环在参数域内的有符号面积符号（+1 = 与曲面参数法向一致）。
///
/// 周期 pcurve（整圆柱/半球）无法构成闭合 UV 多边形时返回 +1（M5.2 的解析
/// 输入曲面参数法向已朝外）。
pub(crate) fn loop_orientation_sign(brep: &Brep, face_index: usize, tolerance: f64) -> f64 {
    let Ok(loops) = geom_ops::face_uv_loops(brep, face_index, (tolerance * 1e-3).max(1e-7)) else {
        return 1.0;
    };
    let Some(outer) = loops.iter().find(|loop_| loop_.kind == LoopKind::Outer) else {
        return 1.0;
    };
    let area = geom_ops::uv::signed_area(&outer.points);
    if area.abs() <= tolerance * tolerance {
        1.0
    } else {
        area.signum()
    }
}

/// 圆轮廓的拉伸面 → 解析圆柱面（`extrude_solid(circle)` 的圆柱侧面）。
pub(crate) fn normalize_surface(surface: &Surface) -> Option<Surface> {
    let Surface::Extrusion(extrusion) = surface else {
        return None;
    };
    let Curve::Arc(arc) = &extrusion.profile else {
        return None;
    };
    let full_circle =
        ((arc.end_angle - arc.start_angle).abs() - std::f64::consts::TAU).abs() <= 1e-9;
    if !full_circle {
        return None;
    }
    let axis = extrusion.vector.normalized()?;
    let plane_normal = arc.normal.normalized()?;
    if axis.dot(plane_normal).abs() < 1.0 - 1e-9 {
        return None;
    }
    Some(Surface::Cylinder(CylinderSurface {
        origin: arc.center,
        axis,
        x_axis: arc.x_axis,
        radius: arc.radius,
    }))
}

pub(crate) fn bbox_diagonal(points: &[Point3]) -> f64 {
    let mut minimum = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut maximum = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for point in points {
        minimum = Point3::new(
            minimum.x.min(point.x),
            minimum.y.min(point.y),
            minimum.z.min(point.z),
        );
        maximum = Point3::new(
            maximum.x.max(point.x),
            maximum.y.max(point.y),
            maximum.z.max(point.z),
        );
    }
    (maximum - minimum).length()
}

/// 从输入的 trim 提取按环方向（起→止）的 Line/Arc 段。
pub(crate) fn trim_segment(
    brep: &Brep,
    trim_index: usize,
    _tolerance: f64,
) -> AdvResult<SegmentGeom> {
    let trim = brep
        .trims
        .get(trim_index)
        .ok_or_else(|| AdvError::new("shell.trim", format!("trim {trim_index} 越界")))?;
    let edge_index = trim
        .edge
        .ok_or_else(|| AdvError::new(codes::SHELL_UNSUPPORTED, "trim 没有 edge 引用"))?;
    let edge = brep
        .edges
        .get(edge_index)
        .ok_or_else(|| AdvError::new("shell.edge", format!("edge {edge_index} 越界")))?;
    let curve = brep
        .curves
        .get(edge.curve)
        .ok_or_else(|| AdvError::new("shell.curve", format!("curve {} 越界", edge.curve)))?;
    let start = brep
        .trim_start_point(trim_index)
        .ok_or_else(|| AdvError::new("shell.trim", "trim 缺起点"))?;
    let end = brep
        .trim_end_point(trim_index)
        .ok_or_else(|| AdvError::new("shell.trim", "trim 缺终点"))?;
    if is_straight(curve) {
        return Ok(SegmentGeom::line(start, end));
    }
    if let Curve::Arc(arc) = curve {
        // 方向：trim.reversed 是相对曲线参数方向；闭合圆（起止同点）只能靠它
        // 判向，不能用端点几何比较。
        let edge_domain_reversed = edge
            .domain
            .map(|domain| domain[1] < domain[0])
            .unwrap_or(false);
        let reversed_to_curve = trim.reversed ^ edge_domain_reversed;
        let (base_start, base_end) = if arc.reversed {
            (arc.end_angle, arc.start_angle)
        } else {
            (arc.start_angle, arc.end_angle)
        };
        let (start_angle, end_angle) = if reversed_to_curve {
            (base_end, base_start)
        } else {
            (base_start, base_end)
        };
        return SegmentGeom::arc(
            arc.center,
            arc.radius,
            arc.normal,
            arc.x_axis,
            start_angle,
            end_angle,
        );
    }
    Err(AdvError::new(
        codes::SHELL_UNSUPPORTED,
        format!(
            "边 {edge_index} 的 3D 曲线是 {}；解析抽壳只支持直线/圆弧边界",
            curve.kind()
        ),
    ))
}

/* ───────────────────────── 解析偏移 ───────────────────────── */

pub(crate) fn offset_surface(
    surface: &Surface,
    thickness: f64,
    tolerance: f64,
) -> AdvResult<Surface> {
    match surface {
        Surface::Plane(plane) => Ok(Surface::Plane(PlaneSurface {
            origin: plane.origin - plane.normal * thickness,
            ..plane.clone()
        })),
        Surface::Cylinder(cylinder) => {
            let radius = cylinder.radius - thickness;
            if radius <= tolerance * 10.0 {
                return Err(AdvError::new(
                    codes::SHELL_THICKNESS,
                    format!(
                        "厚度 {thickness} 使圆柱面半径从 {} 变为 {radius}（非正）",
                        cylinder.radius
                    ),
                ));
            }
            Ok(Surface::Cylinder(CylinderSurface {
                radius,
                ..cylinder.clone()
            }))
        }
        Surface::Sphere(sphere) => {
            let radius = sphere.radius - thickness;
            if radius <= tolerance * 10.0 {
                return Err(AdvError::new(
                    codes::SHELL_THICKNESS,
                    format!(
                        "厚度 {thickness} 使球面半径从 {} 变为 {radius}（非正）",
                        sphere.radius
                    ),
                ));
            }
            Ok(Surface::Sphere(SphereSurface {
                radius,
                ..sphere.clone()
            }))
        }
        other => Err(AdvError::new(
            codes::SHELL_UNSUPPORTED,
            format!("{} 曲面的解析偏移未支持", other.kind()),
        )),
    }
}

/// 沿外法向的反方向（向内为正）把表面点映射到偏移面。
fn map_point_to_offset(surface: &Surface, thickness: f64, point: Point3) -> AdvResult<Point3> {
    match surface {
        Surface::Plane(plane) => Ok(point - plane.normal * thickness),
        Surface::Cylinder(cylinder) => {
            let axis = unit(cylinder.axis, "cylinder.axis")?;
            let relative = point - cylinder.origin;
            let v = relative.dot(axis);
            let radial = relative - axis * v;
            let radial_unit = radial
                .normalized()
                .ok_or_else(|| AdvError::new("shell.self-intersection", "点落在圆柱轴上"))?;
            let radius = cylinder.radius - thickness;
            Ok(cylinder.origin + axis * v + radial_unit * radius)
        }
        Surface::Sphere(sphere) => {
            let relative = point - sphere.center;
            if relative.length() <= 1e-15 {
                return Err(AdvError::new("shell.self-intersection", "点落在球心"));
            }
            let radius = sphere.radius - thickness;
            Ok(sphere.center + relative * (radius / sphere.radius))
        }
        other => Err(AdvError::new(
            codes::SHELL_UNSUPPORTED,
            format!("{} 曲面的点偏移未支持", other.kind()),
        )),
    }
}

pub(crate) fn map_segment_to_offset(
    surface: &Surface,
    thickness: f64,
    segment: SegmentGeom,
) -> AdvResult<SegmentGeom> {
    match segment {
        SegmentGeom::Line { .. } => Ok(SegmentGeom::line(
            map_point_to_offset(surface, thickness, segment.start())?,
            map_point_to_offset(surface, thickness, segment.end())?,
        )),
        SegmentGeom::Arc {
            center,
            radius,
            normal,
            x_axis,
            start_angle,
            end_angle,
        } => {
            let (center, radius) = match surface {
                Surface::Plane(plane) => (center - plane.normal * thickness, radius),
                Surface::Cylinder(cylinder) => (
                    center,
                    radius * (cylinder.radius - thickness) / cylinder.radius,
                ),
                Surface::Sphere(sphere) => (
                    sphere.center,
                    radius * (sphere.radius - thickness) / sphere.radius,
                ),
                other => {
                    return Err(AdvError::new(
                        codes::SHELL_UNSUPPORTED,
                        format!("{} 曲面的圆弧边界偏移未支持", other.kind()),
                    ))
                }
            };
            SegmentGeom::arc(center, radius, normal, x_axis, start_angle, end_angle)
        }
    }
}

pub(crate) fn signed_distance(
    surface: &Surface,
    point: Point3,
) -> AdvResult<(f64, geom_core::Vec3)> {
    match surface {
        Surface::Plane(plane) => Ok(((point - plane.origin).dot(plane.normal), plane.normal)),
        Surface::Cylinder(cylinder) => {
            let axis = unit(cylinder.axis, "cylinder.axis")?;
            let relative = point - cylinder.origin;
            let v = relative.dot(axis);
            let radial = relative - axis * v;
            let length = radial.length();
            if length <= 1e-15 {
                return Err(AdvError::new("shell.self-intersection", "点落在圆柱轴上"));
            }
            Ok((length - cylinder.radius, radial / length))
        }
        Surface::Sphere(sphere) => {
            let relative = point - sphere.center;
            let length = relative.length();
            if length <= 1e-15 {
                return Err(AdvError::new("shell.self-intersection", "点落在球心"));
            }
            Ok((length - sphere.radius, relative / length))
        }
        other => Err(AdvError::new(
            codes::SHELL_UNSUPPORTED,
            format!("{} 曲面的符号距离未支持", other.kind()),
        )),
    }
}

pub(crate) fn unit(vector: geom_core::Vec3, code: &'static str) -> AdvResult<geom_core::Vec3> {
    vector
        .normalized()
        .ok_or_else(|| AdvError::new(code, "曲面轴向量退化（零向量）"))
}

fn solve3(matrix: [[f64; 3]; 3], rhs: [f64; 3]) -> Option<[f64; 3]> {
    let mut augmented = [[0.0_f64; 4]; 3];
    for row in 0..3 {
        for column in 0..3 {
            augmented[row][column] = matrix[row][column];
        }
        augmented[row][3] = rhs[row];
    }
    for pivot in 0..3 {
        let mut best = pivot;
        for row in (pivot + 1)..3 {
            if augmented[row][pivot].abs() > augmented[best][pivot].abs() {
                best = row;
            }
        }
        if augmented[best][pivot].abs() <= 1e-14 {
            return None;
        }
        augmented.swap(pivot, best);
        for row in (pivot + 1)..3 {
            let factor = augmented[row][pivot] / augmented[pivot][pivot];
            for column in pivot..4 {
                augmented[row][column] -= factor * augmented[pivot][column];
            }
        }
    }
    let mut solution = [0.0_f64; 3];
    for row in (0..3).rev() {
        let mut value = augmented[row][3];
        for column in (row + 1)..3 {
            value -= augmented[row][column] * solution[column];
        }
        solution[row] = value / augmented[row][row];
    }
    solution
        .iter()
        .all(|value| value.is_finite())
        .then_some(solution)
}

/// ≥3 张曲面求交点（Gauss-Newton，最小二乘 3×3）。
fn solve_multi_surface(
    surfaces: &[Surface],
    seed: Point3,
    tolerance: f64,
    scale: f64,
) -> AdvResult<Point3> {
    let mut point = seed;
    let residual_tolerance = tolerance.max(scale * 1e-9);
    for _ in 0..64 {
        let mut matrix = [[0.0_f64; 3]; 3];
        let mut rhs = [0.0_f64; 3];
        let mut max_residual: f64 = 0.0;
        for surface in surfaces {
            let (residual, gradient) = signed_distance(surface, point)?;
            max_residual = max_residual.max(residual.abs());
            let g = gradient.to_array();
            for row in 0..3 {
                for column in 0..3 {
                    matrix[row][column] += g[row] * g[column];
                }
                rhs[row] -= g[row] * residual;
            }
        }
        if max_residual <= residual_tolerance {
            return Ok(point);
        }
        let solution = solve3(matrix, rhs).ok_or_else(|| {
            AdvError::new(
                "shell.self-intersection",
                "顶点处偏移曲面线性相关（切触/退化），无法求交",
            )
        })?;
        let step = geom_core::Vec3::new(solution[0], solution[1], solution[2]);
        let step_length = step.length();
        let limit = scale * 0.5;
        let step = if step_length > limit {
            step * (limit / step_length)
        } else {
            step
        };
        point += step;
        if step_length <= 1e-15 * scale {
            break;
        }
    }
    let max_residual = surfaces
        .iter()
        .map(|surface| {
            signed_distance(surface, point)
                .map(|(residual, _)| residual.abs())
                .unwrap_or(f64::INFINITY)
        })
        .fold(0.0_f64, f64::max);
    if max_residual <= residual_tolerance * 100.0 {
        Ok(point)
    } else {
        Err(AdvError::new(
            "shell.self-intersection",
            format!("顶点偏移曲面求交未收敛（残差 {max_residual}）"),
        ))
    }
}

/// 2 个曲面：接缝（同一面的两次使用）沿接缝一维求根；否则要求两偏移面重合。
#[allow(clippy::too_many_arguments)]
fn solve_two_surface_vertex(
    input: &AnalyticInput,
    vertex: usize,
    surfaces: &[Surface],
    incident_faces: &[usize],
    thickness: f64,
    tolerance: f64,
    original: Point3,
) -> AdvResult<Point3> {
    // 找该顶点处「同一面两次使用」的接缝边。
    for (edge, uses) in &input.uses_by_edge {
        let first = &input.uses[uses[0]];
        let second = &input.uses[uses[1]];
        if first.face != second.face {
            continue;
        }
        if first.start_vertex != vertex && first.end_vertex != vertex {
            continue;
        }
        let seam_face = first.face;
        if !incident_faces.contains(&seam_face) {
            continue;
        }
        let others: Vec<&Surface> = surfaces
            .iter()
            .enumerate()
            .filter(|(index, _)| incident_faces[*index] != seam_face)
            .map(|(_, surface)| surface)
            .collect();
        if others.is_empty() {
            return map_point_to_offset(&input.faces[seam_face].surface, thickness, original);
        }
        let seam_surface = &input.faces[seam_face].surface;
        let segment = first.segment;
        let evaluate = |fraction: f64| -> AdvResult<f64> {
            let point = segment.point_at_unclamped(fraction);
            let mapped = map_point_to_offset(seam_surface, thickness, point)?;
            let mut total = 0.0;
            for surface in &others {
                let (residual, _) = signed_distance(surface, mapped)?;
                total += residual;
            }
            Ok(total)
        };
        let low = evaluate(0.0)?;
        let high = evaluate(1.0)?;
        if low.signum() == high.signum() {
            // 向外抽壳时内顶点可能落在原边延长线上：用割线法外推。
            let mut a = 0.0;
            let mut fa = low;
            let mut b = 1.0;
            let mut fb = high;
            let mut root = 0.0;
            let mut found = false;
            for _ in 0..32 {
                if (fb - fa).abs() <= 1e-18 {
                    break;
                }
                let next = b - fb * (b - a) / (fb - fa);
                let value = evaluate(next)?;
                if value.abs() <= tolerance.max(1e-9) {
                    root = next;
                    found = true;
                    break;
                }
                a = b;
                fa = fb;
                b = next;
                fb = value;
                root = next;
            }
            if !found && evaluate(root)?.abs() > tolerance.max(1e-9) * 100.0 {
                return Err(AdvError::new(
                    "shell.self-intersection",
                    format!(
                        "接缝边 {edge} 与偏移邻面在顶点 {vertex} 附近无交点（{low} → {high}，厚度过大？）"
                    ),
                ));
            }
            let point = segment.point_at_unclamped(root);
            return map_point_to_offset(seam_surface, thickness, point);
        }
        let mut a = 0.0;
        let mut b = 1.0;
        for _ in 0..80 {
            let middle = 0.5 * (a + b);
            let value = evaluate(middle)?;
            if value.signum() == low.signum() {
                a = middle;
            } else {
                b = middle;
            }
        }
        let fraction = 0.5 * (a + b);
        let point = segment.point_at(fraction);
        return map_point_to_offset(seam_surface, thickness, point);
    }
    // 非接缝：两张偏移曲面必须重合（如同球的两个半球）。
    if surfaces.len() == 2 && surfaces_coincident(&surfaces[0], &surfaces[1], tolerance) {
        return map_point_to_offset(&input.faces[incident_faces[0]].surface, thickness, original);
    }
    Err(AdvError::new(
        codes::SHELL_UNSUPPORTED,
        format!("顶点 {vertex} 只关联 2 个曲面且不存在可求根接缝；M5.2 抽壳未支持该拓扑"),
    ))
}

pub(crate) fn surfaces_coincident(first: &Surface, second: &Surface, tolerance: f64) -> bool {
    match (first, second) {
        (Surface::Plane(a), Surface::Plane(b)) => {
            a.normal.dot(b.normal) > 1.0 - 1e-12
                && (b.origin - a.origin).dot(a.normal).abs() <= tolerance
        }
        (Surface::Cylinder(a), Surface::Cylinder(b)) => {
            (a.radius - b.radius).abs() <= tolerance
                && a.axis
                    .normalized()
                    .zip(b.axis.normalized())
                    .is_some_and(|(x, y)| x.dot(y) > 1.0 - 1e-12)
                && (b.origin - a.origin).cross(a.axis).length() <= tolerance
        }
        (Surface::Sphere(a), Surface::Sphere(b)) => {
            (a.radius - b.radius).abs() <= tolerance && a.center.distance_to(b.center) <= tolerance
        }
        _ => false,
    }
}

/* ───────────────────────── 内边界段 ───────────────────────── */

/// 把沿法向映射得到的边界段端点收到内顶点（接缝/重合面被邻面截短）。
pub(crate) fn trim_mapped_segment(
    mapped: SegmentGeom,
    start: Point3,
    end: Point3,
    tolerance: f64,
) -> AdvResult<SegmentGeom> {
    if mapped.start().distance_to(start) <= tolerance * 10.0
        && mapped.end().distance_to(end) <= tolerance * 10.0
    {
        return Ok(mapped);
    }
    match mapped {
        SegmentGeom::Line { .. } => {
            let direction = mapped.end() - mapped.start();
            let length = direction.length();
            if length <= 0.0 {
                return Err(AdvError::new("shell.self-intersection", "映射边退化"));
            }
            let unit = direction / length;
            let offset_start = (start - mapped.start()).cross(unit).length();
            let offset_end = (end - mapped.start()).cross(unit).length();
            if offset_start > tolerance * 100.0 || offset_end > tolerance * 100.0 {
                return Err(AdvError::new(
                    "shell.self-intersection",
                    "内顶点不在映射后的接缝直线上",
                ));
            }
            Ok(SegmentGeom::line(start, end))
        }
        SegmentGeom::Arc {
            center,
            radius,
            normal,
            x_axis,
            start_angle,
            end_angle,
        } => {
            let normal = unit(normal, "shell.circle")?;
            let x_axis = unit(x_axis, "shell.circle")?;
            let y_axis = normal.cross(x_axis);
            let angle_of = |point: Point3| -> f64 {
                let relative = point - center;
                relative.dot(y_axis).atan2(relative.dot(x_axis))
            };
            if start.distance_to(end) <= tolerance * 10.0 {
                let angle = angle_of(start);
                return SegmentGeom::arc(
                    center,
                    radius,
                    normal,
                    x_axis,
                    angle,
                    angle + (end_angle - start_angle),
                );
            }
            let start_angle_new = angle_of(start);
            let end_angle_new = angle_of(end);
            let positive = end_angle - start_angle > 0.0;
            let sweep = if positive {
                (end_angle_new - start_angle_new).rem_euclid(std::f64::consts::TAU)
            } else {
                -(start_angle_new - end_angle_new).rem_euclid(std::f64::consts::TAU)
            };
            SegmentGeom::arc(
                center,
                radius,
                normal,
                x_axis,
                start_angle_new,
                start_angle_new + sweep,
            )
        }
    }
}

pub(crate) fn build_inner_segment(
    curve: &geom_nurbs::surface_surface::IntersectionCurve,
    start: Point3,
    end: Point3,
    original: &SegmentGeom,
    tolerance: f64,
) -> AdvResult<SegmentGeom> {
    match curve.analytic {
        Some(SsAnalytic::Line { .. }) => {
            if start.distance_to(end) <= tolerance {
                return Err(AdvError::new(
                    "shell.self-intersection",
                    "直线交线的两个内顶点重合",
                ));
            }
            Ok(SegmentGeom::line(start, end))
        }
        Some(SsAnalytic::Circle {
            center,
            normal,
            radius,
        }) => {
            let normal = unit(normal, "shell.circle")?;
            let radial_start = start - center;
            let radial_end = end - center;
            if (radial_start.length() - radius).abs() > tolerance * 10.0
                || (radial_end.length() - radius).abs() > tolerance * 10.0
            {
                return Err(AdvError::new(
                    "shell.self-intersection",
                    "内顶点不在偏移曲面交圆上（厚度过大/分支选错）",
                ));
            }
            let closed = start.distance_to(end) <= tolerance;
            let candidates = circle_candidates(center, radius, normal, start, end, closed)?;
            let mut best: Option<(f64, SegmentGeom)> = None;
            for candidate in candidates {
                let mut score = 0.0;
                for fraction in [0.125, 0.375, 0.625, 0.875] {
                    score += candidate
                        .point_at(fraction)
                        .distance_to(original.point_at(fraction));
                }
                if best.as_ref().map_or(true, |(value, _)| score < *value) {
                    best = Some((score, candidate));
                }
            }
            Ok(best.expect("至少一条候选弧").1)
        }
        Some(SsAnalytic::Ellipse { .. }) => Err(AdvError::new(
            codes::SHELL_UNSUPPORTED,
            "偏移曲面交线是椭圆；M5.2 抽壳只支持直线/圆交线",
        )),
        None => Err(AdvError::new(
            codes::SHELL_UNSUPPORTED,
            "偏移曲面交线只有采样点（非解析）；M5.2 抽壳未支持",
        )),
    }
}

fn circle_candidates(
    center: Point3,
    radius: f64,
    normal: geom_core::Vec3,
    start: Point3,
    end: Point3,
    closed: bool,
) -> AdvResult<Vec<SegmentGeom>> {
    let x_axis = (start - center)
        .normalized()
        .ok_or_else(|| AdvError::new("shell.circle", "圆交线起点径向退化"))?;
    if closed {
        return Ok(vec![
            SegmentGeom::arc(center, radius, normal, x_axis, 0.0, std::f64::consts::TAU)?,
            SegmentGeom::arc(center, radius, normal, x_axis, 0.0, -std::f64::consts::TAU)?,
        ]);
    }
    let end_vector = end - center;
    let y_axis = normal.cross(x_axis);
    let end_angle = end_vector.dot(y_axis).atan2(end_vector.dot(x_axis));
    let sweep = end_angle.rem_euclid(std::f64::consts::TAU);
    let mut candidates = Vec::with_capacity(2);
    // 两条候选弧：正向扫掠 sweep 与反向 sweep - 2π（二者经过不同的圆侧）。
    if sweep.abs() > 1e-12 {
        candidates.push(SegmentGeom::arc(
            center, radius, normal, x_axis, 0.0, sweep,
        )?);
    }
    let alternate = sweep - std::f64::consts::TAU;
    if alternate.abs() > 1e-12 {
        candidates.push(SegmentGeom::arc(
            center, radius, normal, x_axis, 0.0, alternate,
        )?);
    }
    Ok(candidates)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::shell::shell_solid;
    use crate::test_support::{
        analytic_cylinder_brep, analytic_sphere_brep, assert_close, assert_euler_solid,
        assert_watertight_solid, d_shape_brep, error_code, point,
    };
    use std::f64::consts::PI;

    fn assert_watertight(brep: &Brep) {
        assert_watertight_solid(brep);
    }

    fn find_face(brep: &Brep, predicate: impl Fn(&Surface) -> bool) -> usize {
        brep.faces
            .iter()
            .position(|face| predicate(&brep.surfaces[face.surface]))
            .expect("找不到目标面")
    }

    #[test]
    fn closed_cylinder_shell_matches_analytic() {
        let radius = 1.0;
        let height = 2.0;
        let thickness = 0.1;
        let brep = analytic_cylinder_brep(radius, height);
        let result = shell_solid(&brep, thickness, &[]).expect("圆柱闭合抽壳");
        assert_watertight(&result);
        let inner_radius = radius - thickness;
        let inner_height = height - 2.0 * thickness;
        let volume = crate::solid_volume_analytic(&result, 1e-10).expect("体积");
        let expected_volume =
            PI * radius * radius * height - PI * inner_radius * inner_radius * inner_height;
        assert_close(volume, expected_volume, 1e-9, "圆柱抽壳体积");
        let area = crate::solid_area_analytic(&result, 1e-10).expect("面积");
        let expected_area = 2.0 * PI * radius * height
            + 2.0 * PI * radius * radius
            + 2.0 * PI * inner_radius * inner_height
            + 2.0 * PI * inner_radius * inner_radius;
        assert_close(area, expected_area, 1e-8, "圆柱抽壳面积");
    }

    #[test]
    fn outward_cylinder_shell_matches_analytic_volume() {
        let radius = 1.0;
        let height = 2.0;
        let thickness = -0.1;
        let brep = analytic_cylinder_brep(radius, height);
        let result = shell_solid(&brep, thickness, &[]).expect("圆柱向外抽壳");
        assert_watertight(&result);
        let outer_radius = radius - thickness;
        let outer_height = height - 2.0 * thickness;
        let volume = crate::solid_volume_analytic(&result, 1e-10).expect("体积");
        let expected =
            PI * outer_radius * outer_radius * outer_height - PI * radius * radius * height;
        assert_close(volume, expected, 1e-8, "向外抽壳体积");
    }

    #[test]
    fn open_top_cylinder_shell_matches_analytic() {
        let radius = 1.0;
        let height = 2.0;
        let thickness = 0.1;
        let brep = analytic_cylinder_brep(radius, height);
        let top = find_face(
            &brep,
            |surface| matches!(surface, Surface::Plane(plane) if plane.normal.z > 0.5),
        );
        let result = shell_solid(&brep, thickness, &[top]).expect("圆柱开口抽壳");
        assert_watertight(&result);
        let inner_radius = radius - thickness;
        let inner_height = height - thickness;
        let volume = crate::solid_volume_analytic(&result, 1e-10).expect("体积");
        let expected_volume =
            PI * radius * radius * height - PI * inner_radius * inner_radius * inner_height;
        assert_close(volume, expected_volume, 1e-9, "开口圆柱体积");
        let area = crate::solid_area_analytic(&result, 1e-10).expect("面积");
        let expected_area = 2.0 * PI * radius * height
            + PI * radius * radius
            + PI * (radius * radius - inner_radius * inner_radius)
            + 2.0 * PI * inner_radius * inner_height
            + PI * inner_radius * inner_radius;
        assert_close(area, expected_area, 1e-8, "开口圆柱面积");
    }

    #[test]
    fn sphere_shell_matches_analytic() {
        let radius = 1.0;
        let thickness = 0.1;
        let brep = analytic_sphere_brep(radius);
        let result = shell_solid(&brep, thickness, &[]).expect("球壳");
        assert_watertight(&result);
        let inner_radius = radius - thickness;
        let volume = crate::solid_volume_analytic(&result, 1e-10).expect("体积");
        let expected = 4.0 * PI / 3.0 * (radius.powi(3) - inner_radius.powi(3));
        assert_close(volume, expected, 1e-8, "球壳体积");
        let area = crate::solid_area_analytic(&result, 1e-10).expect("面积");
        let expected_area = 4.0 * PI * (radius * radius + inner_radius * inner_radius);
        assert_close(area, expected_area, 1e-8, "球壳面积");
    }

    fn segment_area(radius: f64, cut: f64) -> f64 {
        radius * radius * (cut / radius).acos() - cut * (radius * radius - cut * cut).sqrt()
    }

    #[test]
    fn closed_d_shape_shell_matches_analytic() {
        let radius = 1.0;
        let height = 2.0;
        let thickness = 0.1;
        let brep = d_shape_brep(radius, height);
        let result = shell_solid(&brep, thickness, &[]).expect("D 形柱闭合抽壳");
        assert_watertight(&result);
        let inner_radius = radius - thickness;
        let inner_height = height - 2.0 * thickness;
        let cavity_area = segment_area(inner_radius, thickness);
        let outer_volume = PI * radius * radius * 0.5 * height;
        let expected_volume = outer_volume - cavity_area * inner_height;
        let volume = crate::solid_volume_analytic(&result, 1e-10).expect("体积");
        assert_close(volume, expected_volume, 1e-9, "D 形柱抽壳体积");
        let angle = 2.0 * (thickness / inner_radius).acos();
        let chord = 2.0 * (inner_radius * inner_radius - thickness * thickness).sqrt();
        let expected_area = PI * radius * height
            + 2.0 * radius * height
            + PI * radius * radius
            + inner_radius * angle * inner_height
            + chord * inner_height
            + 2.0 * cavity_area;
        let area = crate::solid_area_analytic(&result, 1e-10).expect("面积");
        assert_close(area, expected_area, 1e-8, "D 形柱抽壳面积");
    }

    #[test]
    fn open_top_d_shape_shell_matches_analytic() {
        let radius = 1.0;
        let height = 2.0;
        let thickness = 0.1;
        let brep = d_shape_brep(radius, height);
        let top = find_face(
            &brep,
            |surface| matches!(surface, Surface::Plane(plane) if plane.normal.z > 0.5),
        );
        let result = shell_solid(&brep, thickness, &[top]).expect("D 形柱开口抽壳");
        assert_watertight(&result);
        let inner_radius = radius - thickness;
        let cavity_area = segment_area(inner_radius, thickness);
        let expected_volume =
            PI * radius * radius * 0.5 * height - cavity_area * (height - thickness);
        let volume = crate::solid_volume_analytic(&result, 1e-10).expect("体积");
        assert_close(volume, expected_volume, 1e-9, "D 形柱开口体积");
        let angle = 2.0 * (thickness / inner_radius).acos();
        let chord = 2.0 * (inner_radius * inner_radius - thickness * thickness).sqrt();
        let expected_area = PI * radius * height
            + 2.0 * radius * height
            + PI * radius * radius
            + inner_radius * angle * (height - thickness)
            + chord * (height - thickness);
        let area = crate::solid_area_analytic(&result, 1e-10).expect("面积");
        assert_close(area, expected_area, 1e-8, "D 形柱开口面积");
    }

    #[test]
    fn analytic_shell_rejects_bad_arguments_and_unsupported_inputs() {
        let brep = analytic_cylinder_brep(1.0, 2.0);
        for thickness in [0.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(
                error_code(shell_solid(&brep, thickness, &[])),
                codes::SHELL_THICKNESS
            );
        }
        assert_eq!(
            error_code(shell_solid(&brep, 1.2, &[])),
            codes::SHELL_THICKNESS
        );
        let all: Vec<usize> = (0..brep.faces.len()).collect();
        assert_eq!(error_code(shell_solid(&brep, 0.1, &all)), "shell.open-face");
        assert_eq!(
            error_code(shell_solid(&brep, 0.1, &[brep.faces.len()])),
            "shell.open-face"
        );
        let side = find_face(&brep, |surface| matches!(surface, Surface::Cylinder(_)));
        assert_eq!(
            error_code(shell_solid(&brep, 0.1, &[side])),
            codes::SHELL_UNSUPPORTED
        );
        let top = find_face(
            &brep,
            |surface| matches!(surface, Surface::Plane(plane) if plane.normal.z > 0.5),
        );
        assert_eq!(
            error_code(shell_solid(&brep, 0.1, &[top, top])),
            "shell.open-face"
        );
        assert_eq!(
            error_code(shell_solid(&brep, -0.1, &[top])),
            codes::SHELL_UNSUPPORTED
        );
        // D 形柱的平面侧壁与顶面是相邻的两个平面，同时开口触发相邻开口面 unsupported。
        let d_shape = d_shape_brep(1.0, 2.0);
        let d_flat = find_face(
            &d_shape,
            |surface| matches!(surface, Surface::Plane(plane) if plane.normal.x > 0.5),
        );
        let d_top = find_face(
            &d_shape,
            |surface| matches!(surface, Surface::Plane(plane) if plane.normal.z > 0.5),
        );
        assert_eq!(
            error_code(shell_solid(&d_shape, 0.1, &[d_flat, d_top])),
            codes::SHELL_UNSUPPORTED
        );
        use geom_core::curve::{Curve, PolylineCurve};
        let profile = Curve::Polyline(PolylineCurve {
            reversed: false,
            points: vec![
                point(0.0, 0.0, 0.0),
                point(1.0, 0.0, 0.0),
                point(1.0, 1.0, 0.0),
                point(0.0, 1.0, 0.0),
            ],
            closed: true,
        });
        let extruded = geom_ops::extrude_solid(&profile, geom_core::Vec3::Z).expect("拉伸实体");
        assert_eq!(
            error_code(shell_solid(&extruded, 0.1, &[])),
            codes::BLEND_UNSUPPORTED
        );
    }

    #[test]
    fn shell_fixtures_are_watertight_and_have_expected_volumes() {
        let cylinder = analytic_cylinder_brep(1.0, 2.0);
        assert_euler_solid(&cylinder, 0);
        assert_close(
            crate::solid_volume_analytic(&cylinder, 1e-10).expect("圆柱体积"),
            2.0 * PI,
            1e-9,
            "圆柱体积",
        );
        let sphere = analytic_sphere_brep(1.0);
        assert_euler_solid(&sphere, 0);
        assert_close(
            crate::solid_volume_analytic(&sphere, 1e-10).expect("球体积"),
            4.0 * PI / 3.0,
            1e-9,
            "球体积",
        );
        let d_shape = d_shape_brep(1.0, 2.0);
        assert_euler_solid(&d_shape, 0);
        assert_close(
            crate::solid_volume_analytic(&d_shape, 1e-10).expect("D 形体积"),
            PI,
            1e-9,
            "D 形柱体积",
        );
    }

    #[test]
    fn m52_operations_are_fast() {
        use crate::fillet_corner::fillet_edges_corner;
        use crate::fillet_variable::fillet_edges_variable;
        use crate::test_support::{find_edge, unit_box_brep};
        use std::time::Instant;

        let box_ = unit_box_brep();
        let vertical = find_edge(&box_, point(1.0, 1.0, 0.0), point(1.0, 1.0, 1.0));
        let corner_edges = vec![
            vertical,
            find_edge(&box_, point(1.0, 0.0, 1.0), point(1.0, 1.0, 1.0)),
            find_edge(&box_, point(0.0, 1.0, 1.0), point(1.0, 1.0, 1.0)),
        ];
        let cylinder = analytic_cylinder_brep(1.0, 2.0);
        // 预热，避免首次分配/缓存冷启动干扰均值。
        let _ = fillet_edges_variable(
            &box_,
            &[vertical],
            0.1,
            0.3,
            &crate::fillet_variable::VariableFilletOptions::default(),
        )
        .expect("预热变半径");
        let _ = fillet_edges_corner(&box_, &corner_edges, 0.2).expect("预热角部");
        let _ = shell_solid(&cylinder, 0.1, &[]).expect("预热抽壳");
        let iterations = 5;

        let mut variable_ms = 0.0;
        let mut corner_ms = 0.0;
        let mut shell_ms = 0.0;
        for _ in 0..iterations {
            let start = Instant::now();
            let _ = fillet_edges_variable(
                &box_,
                &[vertical],
                0.1,
                0.3,
                &crate::fillet_variable::VariableFilletOptions::default(),
            )
            .expect("变半径");
            variable_ms += start.elapsed().as_secs_f64() * 1000.0;

            let start = Instant::now();
            let _ = fillet_edges_corner(&box_, &corner_edges, 0.2).expect("角部");
            corner_ms += start.elapsed().as_secs_f64() * 1000.0;

            let start = Instant::now();
            let _ = shell_solid(&cylinder, 0.1, &[]).expect("抽壳");
            shell_ms += start.elapsed().as_secs_f64() * 1000.0;
        }
        let variable_ms = variable_ms / iterations as f64;
        let corner_ms = corner_ms / iterations as f64;
        let shell_ms = shell_ms / iterations as f64;
        println!(
            "M5.2 性能（debug，{iterations} 次平均）：变半径 {variable_ms:.3} ms, 角部 {corner_ms:.3} ms, 圆柱抽壳 {shell_ms:.3} ms"
        );
        // debug 构建阈值（release 下会快数倍；这里只防明显回归）。
        let threshold = if cfg!(debug_assertions) { 500.0 } else { 50.0 };
        assert!(variable_ms < threshold, "变半径圆角 {variable_ms:.3} ms");
        assert!(corner_ms < threshold, "角部混合 {corner_ms:.3} ms");
        assert!(shell_ms < threshold, "圆柱抽壳 {shell_ms:.3} ms");
    }

    #[test]
    fn extruded_circle_solid_is_shelled_as_analytic_cylinder() {
        use geom_core::curve::ArcCurve;
        let radius = 1.0;
        let height = 2.0;
        let profile = geom_core::Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius,
            normal: geom_core::Vec3::Z,
            x_axis: geom_core::Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::TAU,
        });
        let brep =
            geom_ops::extrude_solid(&profile, geom_core::Vec3::Z * height).expect("拉伸圆柱");
        let result = shell_solid(&brep, 0.1, &[]).expect("拉伸圆柱抽壳");
        assert_watertight(&result);
        let inner_radius = radius - 0.1;
        let inner_height = height - 0.2;
        let expected =
            PI * radius * radius * height - PI * inner_radius * inner_radius * inner_height;
        let volume = crate::solid_volume_analytic(&result, 1e-10).expect("体积");
        assert_close(volume, expected, 1e-8, "拉伸圆柱抽壳体积");
    }
}
