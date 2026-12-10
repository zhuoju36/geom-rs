//! Brep 一致性校验。
//!
//! 校验不 fail-fast：收集所有可定位的问题后一次返回。每条错误同时带
//! 稳定错误码与 JSON 路径（如 `faces[2].loops[0].trims[3]`）。
//!
//! 校验边界：
//! - 索引范围、NURBS 结点/控制点/权重数量、单调性与结重数（<= degree + 1）、
//!   容差正数、面 loop 非空、
//!   outer 环唯一、环闭合（用 trim 端点 / edge 顶点 / clamped 3D 曲线端点）；
//! - 完整拓扑（edges/vertices/shells）：edge 曲线/顶点引用、`edge.domain` 在
//!   曲线参数域内、trim→edge 与 trim→curve3d 一致、shell→face 引用与归属、
//!   `flags.closed/solid` 与 shells 一致；闭合壳内每条边恰被 2 条 trim 使用且
//!   两次走向相反（走向 = `trim.reversed XOR edge.reversed_relative_to_curve()
//!   XOR face.reversed`，见 `docs/schema.md`）；
//! - **不做**曲面/曲线求值，因此不校验 trim 是否真的落在曲面上、环是否自交，
//!   也不验证 `shells[].closed` 的**几何**正确性（它来自 3dm 上游）；只在
//!   `closed == true` 的壳上校验边使用次数与定向的**标志自洽性**。

use std::collections::{BTreeMap, BTreeSet};

use crate::brep::{Brep, Face, Loop, LoopKind, Trim};
use crate::curve::Curve;
use crate::error::{ValidationError, ValidationErrors};
use crate::math::Point3;
use crate::surface::{NurbsSurface, Surface};
use crate::tolerance::is_positive_finite;

/// 校验整个 Brep（全量，错误内容与顺序与拆分前逐位一致）。
pub fn validate_brep(brep: &Brep) -> Result<(), ValidationErrors> {
    let mut errors = Vec::new();
    validate_brep_into(brep, &mut errors);
    finish(errors)
}

/// 组合校验入口的公共收口。
fn finish(errors: Vec<ValidationError>) -> Result<(), ValidationErrors> {
    if errors.is_empty() {
        Ok(())
    } else {
        Err(ValidationErrors::new(errors))
    }
}

/// 几何类校验：全局容差 + 所有曲面/曲线的数值合法性（控制网、权重、结点、
/// 解析参数）。面积/体积这类**只在数值上**依赖几何的入口用这一入口。
pub fn validate_geometry(brep: &Brep) -> Result<(), ValidationErrors> {
    let mut errors = Vec::new();
    validate_geometry_into(brep, &mut errors);
    finish(errors)
}

/// 拓扑类校验：索引引用 + trim/环/面/边/顶点结构 + 环闭合 + 面级属性表。
///
/// 面积这类**依赖面边界拓扑**的量用这一入口：它不检查几何数值，也不检查
/// `shells`/`flags` 的自洽性（兼容 faces-only 旧行、开放壳与手建 fixture）。
pub fn validate_topology(brep: &Brep) -> Result<(), ValidationErrors> {
    let mut errors = Vec::new();
    validate_topology_into(brep, &mut errors);
    finish(errors)
}

/// 按面粒度的拓扑校验：只检查 `face_index` 直接引用的结构（面→曲面/环、
/// 环→trim、trim→曲线/边）及其索引。
///
/// 与 [`validate_topology`] 的差别：
/// - 不检查未被本面引用的对象（批量逐面入口可避免 O(面数²)）；
/// - 不做环闭合检查（环闭合是**整条环**的属性，`solid_area` 这类批量入口
///   仍应先用 [`validate_topology`] 全量查一次）；
/// - 面索引越界时报 `index.out-of-range`（path 为 `faces[face_index]`）。
pub fn validate_face_topology(brep: &Brep, face_index: usize) -> Result<(), ValidationErrors> {
    let mut errors = Vec::new();
    validate_face_topology_into(brep, face_index, &mut errors);
    finish(errors)
}

/// [`validate_face_topology`] 的实现。
fn validate_face_topology_into(brep: &Brep, face_index: usize, errors: &mut Vec<ValidationError>) {
    let Some(face) = brep.faces.get(face_index) else {
        push(
            errors,
            crate::codes::INDEX_OUT_OF_RANGE,
            format!("faces[{face_index}]"),
            format!(
                "面索引 {face_index} 越界（faces 表长度 {}）",
                brep.faces.len()
            ),
        );
        return;
    };
    let path = format!("faces[{face_index}]");
    check_index(
        face.surface,
        brep.surfaces.len(),
        &format!("{path}.surface"),
        "surface",
        errors,
    );
    if face.loops.is_empty() {
        push(
            errors,
            "face.no-loops",
            format!("{path}.loops"),
            "面至少需要 1 个环",
        );
        return;
    }
    let mut outer_count = 0;
    for (position, loop_index) in face.loops.iter().enumerate() {
        if !check_index(
            *loop_index,
            brep.loops.len(),
            &format!("{path}.loops[{position}]"),
            "loop",
            errors,
        ) {
            continue;
        }
        let loop_ = &brep.loops[*loop_index];
        if loop_.kind == LoopKind::Outer {
            outer_count += 1;
        }
        let loop_path = format!("loops[{loop_index}]");
        if loop_.trims.is_empty() {
            push(
                errors,
                "loop.empty",
                format!("{loop_path}.trims"),
                "环至少需要 1 条 trim",
            );
        }
        let mut seen = BTreeSet::new();
        for (slot, trim_index) in loop_.trims.iter().enumerate() {
            check_index(
                *trim_index,
                brep.trims.len(),
                &format!("{loop_path}.trims[{slot}]"),
                "trim",
                errors,
            );
            if !seen.insert(*trim_index) {
                push(
                    errors,
                    "loop.duplicate-trim",
                    format!("{loop_path}.trims[{slot}]"),
                    format!("同一环重复引用了 trim {trim_index}"),
                );
            }
            if let Some(trim) = brep.trims.get(*trim_index) {
                validate_trim(trim, &format!("trims[{trim_index}]"), brep, errors);
            }
        }
    }
    if outer_count != 1 {
        push(
            errors,
            "face.outer-loop-count",
            format!("{path}.loops"),
            format!("面必须恰好有 1 个 outer 环，实际为 {outer_count}"),
        );
    }
}

/// 闭合壳的边使用次数与朝向（R1 的边-面关联部分）。
///
/// 与 [`validate_shells_and_flags`] 分开暴露：它不涉及 flags/开放壳的兼容性
/// 判断，是纯粹的「边被恰好两条方向相反的 trim 使用」不变量。面积这类依赖
/// 面边界的入口除 [`validate_topology`] 外还需要它——例如从环里删掉一条
/// trim 后，端点仍可能首尾相接（环闭合检查放过），但闭合壳的边使用次数已经
/// 被破坏。
pub fn validate_closed_shell_topology(brep: &Brep) -> Result<(), ValidationErrors> {
    let mut errors = Vec::new();
    validate_closed_shell_edge_uses(brep, &mut errors);
    finish(errors)
}

/// 壳与标志类校验：shell→face 引用、壳闭合一致性、闭合壳边使用次数与朝向
/// （R1）、`flags.closed`/`flags.solid` 与 shells 的一致性。
pub fn validate_shells_and_flags(brep: &Brep) -> Result<(), ValidationErrors> {
    let mut errors = Vec::new();
    validate_shells_and_flags_into(brep, &mut errors);
    finish(errors)
}

/// 全量校验的唯一实现。
///
/// 阶段顺序与拆分前逐位一致：
///   几何（tolerance → surfaces → curves）
///   → 拓扑实体（trims → loops → faces → edges → vertices）
///   → 壳与标志（shells，含 R1 边使用/定向与 flags）
///   → 拓扑属性/环闭合（face_attributes → loops_closed）
///
/// 注意：`face_attributes` 与 `loops_closed` 在原实现里排在 `shells` 之后，
/// 而语义上属于拓扑类。因此这里**不是**三个公开入口的朴素 `Vec` 拼接，而是
/// 把「拓扑类」拆成实体段与尾部段、让壳段插在两者之间——这样既保证全量错误
/// 顺序逐位不变，又让 [`validate_topology`] 覆盖完整拓扑（其中环闭合是面积
/// 入口拒绝「环不闭合」的唯一依据）。
fn validate_brep_into(brep: &Brep, errors: &mut Vec<ValidationError>) {
    validate_geometry_into(brep, errors);
    validate_topology_entities_into(brep, errors);
    validate_shells_and_flags_into(brep, errors);
    validate_topology_attributes_into(brep, errors);
}

/// 几何类的实现：全局 tolerance → surfaces → curves。
fn validate_geometry_into(brep: &Brep, errors: &mut Vec<ValidationError>) {
    if !is_positive_finite(brep.tolerance) {
        push(
            errors,
            "tolerance.non-positive",
            "tolerance",
            format!("全局容差必须是有限正数，实际为 {}", brep.tolerance),
        );
    }

    for (index, surface) in brep.surfaces.iter().enumerate() {
        validate_surface(surface, &format!("surfaces[{index}]"), errors);
    }
    for (index, curve) in brep.curves.iter().enumerate() {
        validate_curve(curve, &format!("curves[{index}]"), errors);
    }
}

/// 拓扑类实体段的实现：trims → loops → faces → edges → vertices。
fn validate_topology_entities_into(brep: &Brep, errors: &mut Vec<ValidationError>) {
    for (index, trim) in brep.trims.iter().enumerate() {
        validate_trim(trim, &format!("trims[{index}]"), brep, errors);
    }
    for (index, loop_) in brep.loops.iter().enumerate() {
        validate_loop(loop_, &format!("loops[{index}]"), brep, errors);
    }
    for (index, face) in brep.faces.iter().enumerate() {
        validate_face(face, &format!("faces[{index}]"), brep, errors);
    }
    for (index, edge) in brep.edges.iter().enumerate() {
        let path = format!("edges[{index}]");
        check_index(
            edge.curve,
            brep.curves.len(),
            &format!("{path}.curve"),
            "curve",
            errors,
        );
        if let Some(vertex) = edge.vertex_start {
            check_index(
                vertex,
                brep.vertices.len(),
                &format!("{path}.vertexStart"),
                "vertex",
                errors,
            );
        }
        if let Some(vertex) = edge.vertex_end {
            check_index(
                vertex,
                brep.vertices.len(),
                &format!("{path}.vertexEnd"),
                "vertex",
                errors,
            );
        }
        if !is_positive_finite(edge.tolerance) {
            push(
                errors,
                "tolerance.non-positive",
                format!("{path}.tolerance"),
                format!("边容差必须是有限正数，实际为 {}", edge.tolerance),
            );
        }
        if let Some(domain) = edge.domain {
            validate_edge_domain(domain, &format!("{path}.domain"), brep, edge, errors);
        }
    }
    for (index, vertex) in brep.vertices.iter().enumerate() {
        let path = format!("vertices[{index}]");
        if !vertex.point.is_finite() {
            push(
                errors,
                crate::codes::VALUE_NON_FINITE,
                format!("{path}.point"),
                "顶点坐标必须是有限数",
            );
        }
        if !is_positive_finite(vertex.tolerance) {
            push(
                errors,
                "tolerance.non-positive",
                format!("{path}.tolerance"),
                format!("顶点容差必须是有限正数，实际为 {}", vertex.tolerance),
            );
        }
    }
}

/// 拓扑类尾部段的实现：face_attributes → curve_attributes → loops_closed。
fn validate_topology_attributes_into(brep: &Brep, errors: &mut Vec<ValidationError>) {
    validate_face_attributes(brep, errors);
    validate_curve_attributes(brep, errors);
    validate_loops_closed(brep, errors);
}

/// 壳与标志类的实现：现有 [`validate_shells`]（含 R1 与 flags 一致性）。
fn validate_shells_and_flags_into(brep: &Brep, errors: &mut Vec<ValidationError>) {
    validate_shells(brep, errors);
}

/// [`validate_topology`] 的实现：实体段 + 尾部段（不含 shells/flags）。
fn validate_topology_into(brep: &Brep, errors: &mut Vec<ValidationError>) {
    validate_topology_entities_into(brep, errors);
    validate_topology_attributes_into(brep, errors);
}

/// 面级附加属性校验：平行表长度、自然域、trim 历史引用。
fn validate_face_attributes(brep: &Brep, errors: &mut Vec<ValidationError>) {
    if brep.face_attributes.is_empty() {
        return;
    }
    if brep.face_attributes.len() != brep.faces.len() {
        push(
            errors,
            "face-attributes.count",
            "faceAttributes",
            format!(
                "面级附加属性表长度 {} 与面数 {} 不一致（要么为空，要么与 faces 平行）",
                brep.face_attributes.len(),
                brep.faces.len()
            ),
        );
    }
    for (index, attributes) in brep.face_attributes.iter().enumerate() {
        let path = format!("faceAttributes[{index}]");
        if let Some(domain) = attributes.natural_domain {
            validate_natural_domain(domain, &format!("{path}.naturalDomain"), errors);
        }
        if let Some(history) = &attributes.trim_history {
            if let Some(domain) = history.natural_domain {
                validate_natural_domain(
                    domain,
                    &format!("{path}.trimHistory.naturalDomain"),
                    errors,
                );
            }
            for (position, loops) in history.original_loops.iter().enumerate() {
                for (slot, loop_index) in loops.iter().enumerate() {
                    check_index(
                        *loop_index,
                        brep.loops.len(),
                        &format!("{path}.trimHistory.originalLoops[{position}][{slot}]"),
                        "loop",
                        errors,
                    );
                }
            }
        }
    }
}

fn validate_natural_domain(
    domain: crate::brep::NaturalDomain,
    path: &str,
    errors: &mut Vec<ValidationError>,
) {
    if !domain.is_valid() {
        push(
            errors,
            "natural-domain.invalid",
            path,
            format!(
                "自然参数域必须是有限递增区间，实际 u = [{}, {}]、v = [{}, {}]",
                domain.u[0], domain.u[1], domain.v[0], domain.v[1]
            ),
        );
    }
}

/// 曲线级附加属性校验：平行表长度、源参数域合法性。
fn validate_curve_attributes(brep: &Brep, errors: &mut Vec<ValidationError>) {
    if brep.curve_attributes.is_empty() {
        return;
    }
    if brep.curve_attributes.len() != brep.curves.len() {
        push(
            errors,
            "curve-attributes.count",
            "curveAttributes",
            format!(
                "曲线级附加属性表长度 {} 与曲线数 {} 不一致（要么为空，要么与 curves 平行）",
                brep.curve_attributes.len(),
                brep.curves.len()
            ),
        );
    }
    for (index, attributes) in brep.curve_attributes.iter().enumerate() {
        if let Some(domain) = attributes.source_domain {
            if !domain[0].is_finite() || !domain[1].is_finite() || domain[0] >= domain[1] {
                push(
                    errors,
                    "source-domain.invalid",
                    format!("curveAttributes[{index}].sourceDomain"),
                    format!(
                        "曲线源参数域必须是有限递增区间，实际为 [{}, {}]",
                        domain[0], domain[1]
                    ),
                );
            }
        }
    }
}

/// edge 参数域校验：有限、非退化、落在 3D 曲线参数域内（NURBS 才能判断）。
fn validate_edge_domain(
    domain: [f64; 2],
    path: &str,
    brep: &Brep,
    edge: &crate::brep::Edge,
    errors: &mut Vec<ValidationError>,
) {
    if !domain[0].is_finite() || !domain[1].is_finite() {
        push(
            errors,
            crate::codes::VALUE_NON_FINITE,
            path,
            format!(
                "edge 参数域必须是有限数，实际为 [{}, {}]",
                domain[0], domain[1]
            ),
        );
        return;
    }
    if domain[0] == domain[1] {
        push(
            errors,
            "edge.domain-degenerate",
            path,
            format!("edge 参数域长度不能为 0（实际为 {}）", domain[0]),
        );
        return;
    }
    let Some(curve) = brep.curves.get(edge.curve) else {
        return;
    };
    let Some(curve_domain) = curve_parameter_domain(curve) else {
        return;
    };
    let low = domain[0].min(domain[1]);
    let high = domain[0].max(domain[1]);
    let scale = curve_domain[0].abs().max(curve_domain[1].abs()).max(1.0);
    let tolerance = 1e-9 * scale;
    if low < curve_domain[0] - tolerance || high > curve_domain[1] + tolerance {
        push(
            errors,
            "edge.domain-out-of-range",
            path,
            format!(
                "edge 参数域 [{low}, {high}] 超出曲线参数域 [{}, {}]",
                curve_domain[0], curve_domain[1]
            ),
        );
    }
}

/// 曲线参数域；只有 NURBS 有不求值即可确定的结点域。
fn curve_parameter_domain(curve: &Curve) -> Option<[f64; 2]> {
    match curve {
        Curve::Nurbs(nurbs) => nurbs.knot_domain(),
        _ => None,
    }
}

fn push(
    errors: &mut Vec<ValidationError>,
    code: &'static str,
    path: impl Into<String>,
    message: impl Into<String>,
) {
    errors.push(ValidationError::new(code, path, message));
}

fn check_index(
    index: usize,
    length: usize,
    path: &str,
    what: &str,
    errors: &mut Vec<ValidationError>,
) -> bool {
    if index < length {
        true
    } else {
        push(
            errors,
            crate::codes::INDEX_OUT_OF_RANGE,
            path,
            format!("{what} 索引 {index} 越界（表长度 {length}）"),
        );
        false
    }
}

fn validate_finite_point(point: Point3, path: &str, what: &str, errors: &mut Vec<ValidationError>) {
    if !point.is_finite() {
        push(
            errors,
            crate::codes::VALUE_NON_FINITE,
            path,
            format!("{what} 坐标必须是有限数，实际为 {point}"),
        );
    }
}

fn validate_nonzero_vector(
    vector: crate::math::Vec3,
    path: &str,
    what: &str,
    errors: &mut Vec<ValidationError>,
) {
    if !vector.is_finite() {
        push(
            errors,
            crate::codes::VALUE_NON_FINITE,
            path,
            format!("{what} 分量必须是有限数，实际为 {vector}"),
        );
    } else if vector.length() <= 0.0 {
        push(
            errors,
            "vector.zero-length",
            path,
            format!("{what} 不能是零向量"),
        );
    }
}

fn validate_curve(curve: &Curve, path: &str, errors: &mut Vec<ValidationError>) {
    match curve {
        Curve::Line(line) => {
            validate_finite_point(line.start, &format!("{path}.start"), "起点", errors);
            validate_finite_point(line.end, &format!("{path}.end"), "终点", errors);
            if line.start.is_finite() && line.end.is_finite() && line.start == line.end {
                push(errors, "curve.degenerate", path, "直线起点与终点重合");
            }
        }
        Curve::Arc(arc) => {
            validate_finite_point(arc.center, &format!("{path}.center"), "圆心", errors);
            if !is_positive_finite(arc.radius) {
                push(
                    errors,
                    "radius.non-positive",
                    format!("{path}.radius"),
                    format!("圆弧半径必须是有限正数，实际为 {}", arc.radius),
                );
            }
            validate_nonzero_vector(arc.normal, &format!("{path}.normal"), "圆弧法向", errors);
            validate_nonzero_vector(arc.x_axis, &format!("{path}.xAxis"), "圆弧 x 轴", errors);
            if !arc.start_angle.is_finite() || !arc.end_angle.is_finite() {
                push(
                    errors,
                    crate::codes::VALUE_NON_FINITE,
                    format!("{path}.startAngle"),
                    "圆弧角度必须是有限数",
                );
            }
        }
        Curve::Polyline(polyline) => {
            if polyline.points.len() < 2 {
                push(
                    errors,
                    "curve.control-points",
                    format!("{path}.points"),
                    format!("折线至少需要 2 个点，实际为 {}", polyline.points.len()),
                );
            }
            for (index, point) in polyline.points.iter().enumerate() {
                validate_finite_point(*point, &format!("{path}.points[{index}]"), "折线点", errors);
            }
        }
        Curve::Ellipse(ellipse) => {
            validate_finite_point(
                ellipse.center,
                &format!("{path}.center"),
                "椭圆中心",
                errors,
            );
            if !is_positive_finite(ellipse.major_radius) {
                push(
                    errors,
                    "radius.non-positive",
                    format!("{path}.majorRadius"),
                    format!("椭圆长半轴必须是有限正数，实际为 {}", ellipse.major_radius),
                );
            }
            if !is_positive_finite(ellipse.minor_radius) {
                push(
                    errors,
                    "radius.non-positive",
                    format!("{path}.minorRadius"),
                    format!("椭圆短半轴必须是有限正数，实际为 {}", ellipse.minor_radius),
                );
            }
            if is_positive_finite(ellipse.major_radius)
                && is_positive_finite(ellipse.minor_radius)
                && ellipse.major_radius < ellipse.minor_radius
            {
                push(
                    errors,
                    "ellipse.radius-order",
                    path,
                    format!(
                        "椭圆长半轴 {} 小于短半轴 {}（xAxis 应指向长轴）",
                        ellipse.major_radius, ellipse.minor_radius
                    ),
                );
            }
            validate_nonzero_vector(
                ellipse.normal,
                &format!("{path}.normal"),
                "椭圆法向",
                errors,
            );
            validate_nonzero_vector(ellipse.x_axis, &format!("{path}.xAxis"), "椭圆长轴", errors);
            if !ellipse.start_angle.is_finite() || !ellipse.end_angle.is_finite() {
                push(
                    errors,
                    crate::codes::VALUE_NON_FINITE,
                    format!("{path}.startAngle"),
                    "椭圆角度必须是有限数",
                );
            } else {
                let sweep = (ellipse.end_angle - ellipse.start_angle).abs();
                if sweep > std::f64::consts::TAU + 1e-9 {
                    push(
                        errors,
                        "ellipse.sweep",
                        path,
                        format!("椭圆扫角 {sweep} 超过一圈（2π），参数区间有歧义"),
                    );
                }
            }
        }
        Curve::PolyCurve(polycurve) => validate_polycurve(polycurve, path, errors),
        Curve::Nurbs(nurbs) => validate_nurbs_curve(nurbs, path, errors),
    }
}

/// 复合曲线：段/参数域/连续性长度与参数化不变量。
fn validate_polycurve(
    polycurve: &crate::curve::PolyCurve,
    path: &str,
    errors: &mut Vec<ValidationError>,
) {
    let count = polycurve.segments.len();
    if count == 0 {
        push(errors, "polycurve.empty", path, "复合曲线至少需要 1 段");
        return;
    }
    if polycurve.segment_domains.len() != count {
        push(
            errors,
            "polycurve.domains",
            format!("{path}.segmentDomains"),
            format!(
                "段数 {count} 与参数域数 {} 不一致",
                polycurve.segment_domains.len()
            ),
        );
        return;
    }
    if !polycurve.continuity.is_empty() && polycurve.continuity.len() != count - 1 {
        push(
            errors,
            "polycurve.continuity",
            format!("{path}.continuity"),
            format!(
                "接点数应为 {} 个，实际 {} 个",
                count - 1,
                polycurve.continuity.len()
            ),
        );
    }
    let scale = polycurve
        .segment_domains
        .iter()
        .flat_map(|domain| [domain[0].abs(), domain[1].abs()])
        .fold(1.0_f64, f64::max);
    for (index, (segment, domain)) in polycurve
        .segments
        .iter()
        .zip(polycurve.segment_domains.iter())
        .enumerate()
    {
        validate_curve(segment, &format!("{path}.segments[{index}]"), errors);
        if !domain[0].is_finite() || !domain[1].is_finite() || domain[1] <= domain[0] {
            push(
                errors,
                "polycurve.domain",
                format!("{path}.segmentDomains[{index}]"),
                format!("段参数域必须有限且递增，实际 {domain:?}"),
            );
            continue;
        }
        if let Some(natural) = segment.natural_domain() {
            let natural_span = (natural[1] - natural[0]).abs();
            if !natural_span.is_finite() || natural_span <= 0.0 {
                push(
                    errors,
                    "polycurve.segment-domain",
                    format!("{path}.segments[{index}]"),
                    format!("段自然参数域长度必须为正，实际 {natural:?}"),
                );
            }
        }
        if index > 0 {
            let previous = polycurve.segment_domains[index - 1];
            if (domain[0] - previous[1]).abs() > 1e-12 * scale {
                push(
                    errors,
                    "polycurve.domain-gap",
                    format!("{path}.segmentDomains[{index}]"),
                    format!(
                        "段参数域不连续：上一段结束 {}，本段开始 {}",
                        previous[1], domain[0]
                    ),
                );
            }
        }
    }
}

fn validate_nurbs_curve(
    nurbs: &crate::curve::NurbsCurve,
    path: &str,
    errors: &mut Vec<ValidationError>,
) {
    let control_count = nurbs.control_points.len();
    if nurbs.degree == 0 {
        push(
            errors,
            "nurbs.degree",
            format!("{path}.degree"),
            "NURBS 曲线次数必须 >= 1",
        );
    }
    if control_count < nurbs.degree + 1 {
        push(
            errors,
            "nurbs.degree",
            path,
            format!(
                "NURBS 曲线控制点数 {control_count} 小于 degree + 1 = {}",
                nurbs.degree + 1
            ),
        );
    }

    let expected = control_count.saturating_add(nurbs.degree).saturating_add(1);
    if nurbs.knots.len() != expected {
        push(
            errors,
            crate::codes::NURBS_KNOT_COUNT,
            format!("{path}.knots"),
            format!(
                "结点数 {} 不等于 n + p + 1 = {expected}（n = 控制点数 {control_count}，p = {}）",
                nurbs.knots.len(),
                nurbs.degree
            ),
        );
    }
    validate_knots(&nurbs.knots, nurbs.degree, &format!("{path}.knots"), errors);

    for (index, point) in nurbs.control_points.iter().enumerate() {
        validate_finite_point(
            *point,
            &format!("{path}.controlPoints[{index}]"),
            "NURBS 控制点",
            errors,
        );
    }

    if nurbs.rational {
        if nurbs.weights.len() != control_count {
            push(
                errors,
                crate::codes::NURBS_WEIGHTS,
                format!("{path}.weights"),
                format!(
                    "权重数 {} 与有理曲线控制点数 {control_count} 不一致",
                    nurbs.weights.len()
                ),
            );
        }
        validate_weights(&nurbs.weights, &format!("{path}.weights"), errors);
    } else if !nurbs.weights.is_empty() {
        push(
            errors,
            "nurbs.weights-unexpected",
            format!("{path}.weights"),
            "非有理曲线不应带权重（请同时把 rational 置为 true）",
        );
    }
}

fn validate_nurbs_surface(nurbs: &NurbsSurface, path: &str, errors: &mut Vec<ValidationError>) {
    let rows = nurbs.control_points.len();
    let columns = nurbs.control_points.first().map_or(0, Vec::len);
    if rows == 0 || columns == 0 {
        push(
            errors,
            "nurbs.control-points",
            format!("{path}.controlPoints"),
            "NURBS 曲面控制点网格不能为空",
        );
        return;
    }
    for (row, points) in nurbs.control_points.iter().enumerate() {
        if points.len() != columns {
            push(
                errors,
                "nurbs.control-points",
                format!("{path}.controlPoints[{row}]"),
                format!(
                    "控制点网格不是矩形：第 {row} 行有 {} 个点，期望 {columns}",
                    points.len()
                ),
            );
        }
        for (column, point) in points.iter().enumerate() {
            validate_finite_point(
                *point,
                &format!("{path}.controlPoints[{row}][{column}]"),
                "NURBS 控制点",
                errors,
            );
        }
    }

    if nurbs.degree_u == 0 || nurbs.degree_v == 0 {
        push(
            errors,
            "nurbs.degree",
            format!("{path}.degreeU"),
            "NURBS 曲面 u/v 次数都必须 >= 1",
        );
    }
    if rows < nurbs.degree_u + 1 {
        push(
            errors,
            "nurbs.degree",
            path,
            format!(
                "u 向控制点数 {rows} 小于 degreeU + 1 = {}",
                nurbs.degree_u + 1
            ),
        );
    }
    if columns < nurbs.degree_v + 1 {
        push(
            errors,
            "nurbs.degree",
            path,
            format!(
                "v 向控制点数 {columns} 小于 degreeV + 1 = {}",
                nurbs.degree_v + 1
            ),
        );
    }

    let expected_u = rows.saturating_add(nurbs.degree_u).saturating_add(1);
    if nurbs.knots_u.len() != expected_u {
        push(
            errors,
            crate::codes::NURBS_KNOT_COUNT,
            format!("{path}.knotsU"),
            format!(
                "u 向结点数 {} 不等于 nU + pU + 1 = {expected_u}（nU = 控制点行数 {rows}）",
                nurbs.knots_u.len()
            ),
        );
    }
    validate_knots(
        &nurbs.knots_u,
        nurbs.degree_u,
        &format!("{path}.knotsU"),
        errors,
    );

    let expected_v = columns.saturating_add(nurbs.degree_v).saturating_add(1);
    if nurbs.knots_v.len() != expected_v {
        push(
            errors,
            crate::codes::NURBS_KNOT_COUNT,
            format!("{path}.knotsV"),
            format!(
                "v 向结点数 {} 不等于 nV + pV + 1 = {expected_v}（nV = 控制点列数 {columns}）",
                nurbs.knots_v.len()
            ),
        );
    }
    validate_knots(
        &nurbs.knots_v,
        nurbs.degree_v,
        &format!("{path}.knotsV"),
        errors,
    );

    if nurbs.rational {
        if nurbs.weights.len() != rows
            || nurbs
                .weights
                .iter()
                .any(|row_weights| row_weights.len() != columns)
        {
            push(
                errors,
                crate::codes::NURBS_WEIGHTS,
                format!("{path}.weights"),
                format!("权重网格必须与 {rows}×{columns} 控制点网格同形"),
            );
        }
        for (row, row_weights) in nurbs.weights.iter().enumerate() {
            validate_weights(row_weights, &format!("{path}.weights[{row}]"), errors);
        }
    } else if !nurbs.weights.is_empty() {
        push(
            errors,
            "nurbs.weights-unexpected",
            format!("{path}.weights"),
            "非有理曲面不应带权重（请同时把 rational 置为 true）",
        );
    }
}

fn validate_knots(knots: &[f64], degree: usize, path: &str, errors: &mut Vec<ValidationError>) {
    // 重数 <= degree + 1 等价于：任意 i，knots[i + degree + 1] - knots[i] > 0
    // （若某结重数超过 degree + 1，该差会变成 0）。结点数已由 `nurbs.knot-count`
    // 单独校验，这里用 saturating_sub 保护；同一向量只报一次，避免刷屏。
    if knots.len() > degree {
        for index in 0..knots.len().saturating_sub(degree + 1) {
            if knots[index + degree + 1] - knots[index] <= 0.0 {
                push(
                    errors,
                    "nurbs.knot-multiplicity",
                    format!("{path}[{index}]"),
                    format!(
                        "结点重数超过 degree + 1 = {}：U[{}] = {} 与 U[{}] = {} 相差 {}",
                        degree + 1,
                        index,
                        knots[index],
                        index + degree + 1,
                        knots[index + degree + 1],
                        knots[index + degree + 1] - knots[index]
                    ),
                );
                break;
            }
        }
    }

    for (index, value) in knots.iter().enumerate() {
        if !value.is_finite() {
            push(
                errors,
                crate::codes::VALUE_NON_FINITE,
                format!("{path}[{index}]"),
                format!("结点必须是有限数，实际为 {value}"),
            );
        }
    }
    if let Some(index) = knots.windows(2).position(|pair| pair[0] > pair[1]) {
        push(
            errors,
            "nurbs.knot-order",
            format!("{path}[{index}]"),
            format!(
                "结点向量必须单调不减：U[{}] = {} > U[{}] = {}",
                index,
                knots[index],
                index + 1,
                knots[index + 1]
            ),
        );
    }
}

fn validate_weights(weights: &[f64], path: &str, errors: &mut Vec<ValidationError>) {
    for (index, weight) in weights.iter().enumerate() {
        if !is_positive_finite(*weight) {
            push(
                errors,
                crate::codes::NURBS_WEIGHTS,
                format!("{path}[{index}]"),
                format!("权重必须是有限正数，实际为 {weight}"),
            );
        }
    }
}

fn validate_surface(surface: &Surface, path: &str, errors: &mut Vec<ValidationError>) {
    match surface {
        Surface::Plane(plane) => {
            validate_finite_point(plane.origin, &format!("{path}.origin"), "平面原点", errors);
            validate_nonzero_vector(plane.normal, &format!("{path}.normal"), "平面法向", errors);
            validate_nonzero_vector(plane.x_axis, &format!("{path}.xAxis"), "平面 x 轴", errors);
        }
        Surface::Cylinder(cylinder) => {
            validate_finite_point(
                cylinder.origin,
                &format!("{path}.origin"),
                "圆柱轴点",
                errors,
            );
            validate_nonzero_vector(cylinder.axis, &format!("{path}.axis"), "圆柱轴", errors);
            validate_nonzero_vector(
                cylinder.x_axis,
                &format!("{path}.xAxis"),
                "圆柱 x 轴",
                errors,
            );
            if !is_positive_finite(cylinder.radius) {
                push(
                    errors,
                    "radius.non-positive",
                    format!("{path}.radius"),
                    format!("圆柱半径必须是有限正数，实际为 {}", cylinder.radius),
                );
            }
        }
        Surface::Cone(cone) => {
            validate_finite_point(cone.apex, &format!("{path}.apex"), "圆锥顶点", errors);
            validate_nonzero_vector(cone.axis, &format!("{path}.axis"), "圆锥轴", errors);
            validate_nonzero_vector(cone.x_axis, &format!("{path}.xAxis"), "圆锥 x 轴", errors);
            if !cone.half_angle.is_finite()
                || cone.half_angle <= 0.0
                || cone.half_angle >= std::f64::consts::FRAC_PI_2
            {
                push(
                    errors,
                    "angle.out-of-range",
                    format!("{path}.halfAngle"),
                    format!(
                        "圆锥半顶角必须在 (0, π/2) 弧度内，实际为 {}",
                        cone.half_angle
                    ),
                );
            }
        }
        Surface::Sphere(sphere) => {
            validate_finite_point(sphere.center, &format!("{path}.center"), "球心", errors);
            if !is_positive_finite(sphere.radius) {
                push(
                    errors,
                    "radius.non-positive",
                    format!("{path}.radius"),
                    format!("球半径必须是有限正数，实际为 {}", sphere.radius),
                );
            }
        }
        Surface::Torus(torus) => {
            validate_finite_point(torus.center, &format!("{path}.center"), "圆环中心", errors);
            validate_nonzero_vector(torus.axis, &format!("{path}.axis"), "圆环轴", errors);
            validate_nonzero_vector(torus.x_axis, &format!("{path}.xAxis"), "圆环 x 轴", errors);
            if !is_positive_finite(torus.major_radius) {
                push(
                    errors,
                    "radius.non-positive",
                    format!("{path}.majorRadius"),
                    format!("圆环主半径必须是有限正数，实际为 {}", torus.major_radius),
                );
            }
            if !is_positive_finite(torus.minor_radius) {
                push(
                    errors,
                    "radius.non-positive",
                    format!("{path}.minorRadius"),
                    format!("圆环管半径必须是有限正数，实际为 {}", torus.minor_radius),
                );
            }
        }
        Surface::Nurbs(nurbs) => validate_nurbs_surface(nurbs, path, errors),
        Surface::Revolution(revolution) => {
            validate_curve(&revolution.curve, &format!("{path}.curve"), errors);
            validate_nonzero_vector(
                revolution.axis_direction,
                &format!("{path}.axisDirection"),
                "旋转轴方向",
                errors,
            );
            validate_finite_point(
                revolution.axis_origin,
                &format!("{path}.axisOrigin"),
                "旋转轴起点",
                errors,
            );
        }
        Surface::Extrusion(extrusion) => {
            validate_curve(&extrusion.profile, &format!("{path}.profile"), errors);
            validate_nonzero_vector(
                extrusion.vector,
                &format!("{path}.vector"),
                "拉伸向量",
                errors,
            );
        }
    }
}

fn validate_trim(trim: &Trim, path: &str, brep: &Brep, errors: &mut Vec<ValidationError>) {
    let mut has_curve = false;
    if let Some(index) = trim.curve_2d {
        check_index(
            index,
            brep.curves.len(),
            &format!("{path}.curve2d"),
            "curve",
            errors,
        );
        has_curve = true;
    }
    if let Some(index) = trim.curve_3d {
        check_index(
            index,
            brep.curves.len(),
            &format!("{path}.curve3d"),
            "curve",
            errors,
        );
        has_curve = true;
    }
    if let Some(index) = trim.edge {
        check_index(
            index,
            brep.edges.len(),
            &format!("{path}.edge"),
            "edge",
            errors,
        );
        // trim 的 3D 曲线必须就是 edge 的曲线；完整拓扑里不允许各存一份副本。
        if let Some(edge) = brep.edges.get(index) {
            match trim.curve_3d {
                Some(curve_index) if curve_index != edge.curve => push(
                    errors,
                    "trim.edge-curve-mismatch",
                    format!("{path}.curve3d"),
                    format!(
                        "trim 的 curve3d 索引 {curve_index} 与 edge[{index}].curve {} 不一致",
                        edge.curve
                    ),
                ),
                None => push(
                    errors,
                    "trim.edge-curve-missing",
                    format!("{path}.curve3d"),
                    format!("trim 引用了 edge[{index}] 但没有 curve3d"),
                ),
                _ => {}
            }
        }
        has_curve = true;
    }
    if !has_curve {
        push(
            errors,
            "trim.no-curve",
            path,
            "trim 至少需要 curve2d / curve3d / edge 之一",
        );
    }
    if !is_positive_finite(trim.tolerance) {
        push(
            errors,
            "tolerance.non-positive",
            format!("{path}.tolerance"),
            format!("trim 容差必须是有限正数，实际为 {}", trim.tolerance),
        );
    }
    if let Some(start) = trim.start {
        validate_finite_point(start, &format!("{path}.start"), "trim 起点", errors);
    }
    if let Some(end) = trim.end {
        validate_finite_point(end, &format!("{path}.end"), "trim 终点", errors);
    }
}

fn validate_loop(loop_: &Loop, path: &str, brep: &Brep, errors: &mut Vec<ValidationError>) {
    if loop_.trims.is_empty() {
        push(
            errors,
            "loop.empty",
            format!("{path}.trims"),
            "环至少需要 1 条 trim",
        );
    }
    let mut seen = BTreeSet::new();
    for (index, trim) in loop_.trims.iter().enumerate() {
        check_index(
            *trim,
            brep.trims.len(),
            &format!("{path}.trims[{index}]"),
            "trim",
            errors,
        );
        if !seen.insert(*trim) {
            push(
                errors,
                "loop.duplicate-trim",
                format!("{path}.trims[{index}]"),
                format!("同一环重复引用了 trim {trim}"),
            );
        }
    }
}

fn validate_face(face: &Face, path: &str, brep: &Brep, errors: &mut Vec<ValidationError>) {
    check_index(
        face.surface,
        brep.surfaces.len(),
        &format!("{path}.surface"),
        "surface",
        errors,
    );
    if face.loops.is_empty() {
        push(
            errors,
            "face.no-loops",
            format!("{path}.loops"),
            "面至少需要 1 个环",
        );
        return;
    }
    let mut outer_count = 0;
    for (index, loop_index) in face.loops.iter().enumerate() {
        if check_index(
            *loop_index,
            brep.loops.len(),
            &format!("{path}.loops[{index}]"),
            "loop",
            errors,
        ) && brep.loops[*loop_index].kind == LoopKind::Outer
        {
            outer_count += 1;
        }
    }
    if outer_count != 1 {
        push(
            errors,
            "face.outer-loop-count",
            format!("{path}.loops"),
            format!("面必须恰好有 1 个 outer 环，实际为 {outer_count}"),
        );
    }
}

/// 校验 shell→face 引用、面归属，以及 `flags.closed/solid` 与 shells 的一致性。
///
/// 规则（只在 `shells` 非空时生效，兼容 M0 的旧 Brep）：
/// - 每个 shell 至少 1 个面，面索引在表内且同一 shell 内不重复；
/// - 一个面最多属于一个 shell；`topologyComplete` 时要求每个面恰好属于一个 shell；
/// - `shells` 全部 closed ⇔ `flags.closed`；
/// - `flags.solid` 必须蕴含 `flags.closed`。
fn validate_shells(brep: &Brep, errors: &mut Vec<ValidationError>) {
    let mut owner: Vec<Option<usize>> = vec![None; brep.faces.len()];
    for (shell_index, shell) in brep.shells.iter().enumerate() {
        let path = format!("shells[{shell_index}]");
        if shell.faces.is_empty() {
            push(
                errors,
                "shell.empty",
                format!("{path}.faces"),
                "壳至少需要 1 个面",
            );
        }
        let mut seen = BTreeSet::new();
        for (position, face_index) in shell.faces.iter().enumerate() {
            let face_path = format!("{path}.faces[{position}]");
            if !check_index(*face_index, brep.faces.len(), &face_path, "face", errors) {
                continue;
            }
            if !seen.insert(*face_index) {
                push(
                    errors,
                    "shell.duplicate-face",
                    face_path.clone(),
                    format!("同一壳重复引用了 face {face_index}"),
                );
            }
            if let Some(previous) = owner[*face_index] {
                if previous != shell_index {
                    push(
                        errors,
                        "shell.face-overlap",
                        face_path,
                        format!("face {face_index} 同时属于 shells[{previous}] 和 shells[{shell_index}]"),
                    );
                }
            } else {
                owner[*face_index] = Some(shell_index);
            }
        }
    }
    if brep.shells.is_empty() {
        return;
    }
    validate_closed_shell_edge_uses(brep, errors);

    let all_closed = brep.shells.iter().all(|shell| shell.closed);
    if brep.flags.closed != all_closed {
        push(
            errors,
            "flags.closed-mismatch",
            "flags.closed",
            format!(
                "flags.closed = {}，但 shells 的 closed 状态为 {}",
                brep.flags.closed, all_closed
            ),
        );
    }
    if brep.flags.solid && !brep.flags.closed {
        push(
            errors,
            "flags.solid-open",
            "flags.solid",
            "flags.solid=true 要求 flags.closed=true",
        );
    }
    if brep.flags.topology_complete {
        for (face_index, shell) in owner.iter().enumerate() {
            if shell.is_none() {
                push(
                    errors,
                    "shell.face-uncovered",
                    format!("faces[{face_index}]"),
                    "topologyComplete 的 Brep 要求每个面恰好属于一个 shell",
                );
            }
        }
    }
}

/// 闭合壳内的边使用次数与定向（R1）。
///
/// 只在 `closed == true` 的壳上生效；开放壳必有裸边，不能按恰好 2 次要求。
/// 环（`loop.trims`）沿**曲面参数自然方向**存储，`Face.reversed` 才表示外法向
/// 相对曲面法向翻转，因此一条 trim 沿边的实际（外向一致）走向是
/// `trim.reversed XOR edge.reversed_relative_to_curve() XOR face.reversed`。
///
/// 规则：
/// - 闭合壳内每条边必须恰好被 2 条 trim 使用 → 否则 `shell.edge-use-count`；
/// - 两次使用的走向必须相反 → 否则 `shell.orientation`。
///
/// `trim.edge == None`（3dm 旧行没有 edges）不可评估，跳过；edge 索引越界已由
/// `check_index` 单独报错，这里也跳过。
fn validate_closed_shell_edge_uses(brep: &Brep, errors: &mut Vec<ValidationError>) {
    for (shell_index, shell) in brep.shells.iter().enumerate() {
        if !shell.closed {
            continue;
        }
        // edge 下标 → [(face 下标, 该次使用的外向一致走向)]。
        let mut uses: BTreeMap<usize, Vec<(usize, bool)>> = BTreeMap::new();
        for face_index in &shell.faces {
            let Some(face) = brep.faces.get(*face_index) else {
                continue;
            };
            for loop_index in &face.loops {
                let Some(loop_) = brep.loops.get(*loop_index) else {
                    continue;
                };
                for trim_index in &loop_.trims {
                    let Some(trim) = brep.trims.get(*trim_index) else {
                        continue;
                    };
                    let Some(edge_index) = trim.edge else {
                        continue;
                    };
                    let Some(edge) = brep.edges.get(edge_index) else {
                        continue;
                    };
                    // face.reversed 不能省：环按曲面参数自然方向存储，只有带上它
                    // 才得到实体边界上的实际走向。
                    let dir = trim.reversed ^ edge.reversed_relative_to_curve() ^ face.reversed;
                    uses.entry(edge_index).or_default().push((*face_index, dir));
                }
            }
        }
        for (edge_index, edge_uses) in uses {
            if edge_uses.len() != 2 {
                push(
                    errors,
                    "shell.edge-use-count",
                    format!("shells[{shell_index}]"),
                    format!(
                        "闭合壳内边 {edge_index} 被 {} 条 trim 使用（闭合壳要求恰好 2 条）",
                        edge_uses.len()
                    ),
                );
            } else if edge_uses[0].1 == edge_uses[1].1 {
                push(
                    errors,
                    "shell.orientation",
                    format!("shells[{shell_index}]"),
                    format!(
                        "边 {edge_index} 被 faces[{}] 与 faces[{}] 同向使用（闭合壳要求一正一反）",
                        edge_uses[0].0, edge_uses[1].0
                    ),
                );
            }
        }
    }
}

/// 环闭合校验：上一条 trim 的终点与下一条 trim 的起点距离不得超过容差。
///
/// 端点来源：`trim.start/end`（3dm 旧行提供）→ edge 起止顶点（`topology` 行）
/// → clamped 3D 曲线的首末控制点。无法确定端点时跳过该对。
fn validate_loops_closed(brep: &Brep, errors: &mut Vec<ValidationError>) {
    for (face_index, face) in brep.faces.iter().enumerate() {
        for (local_loop_index, loop_index) in face.loops.iter().enumerate() {
            let Some(loop_) = brep.loops.get(*loop_index) else {
                continue;
            };
            let trim_count = loop_.trims.len();
            if trim_count == 0 {
                continue;
            }
            for (trim_position, trim_index) in loop_.trims.iter().enumerate() {
                let Some(trim) = brep.trims.get(*trim_index) else {
                    continue;
                };
                let next_index = loop_.trims[(trim_position + 1) % trim_count];
                let Some(next_trim) = brep.trims.get(next_index) else {
                    continue;
                };
                let (Some(end), Some(start)) = (
                    brep.trim_end_point(*trim_index),
                    brep.trim_start_point(next_index),
                ) else {
                    continue;
                };
                let tolerance = brep.tolerance.max(trim.tolerance).max(next_trim.tolerance);
                let gap = end.distance_to(start);
                if gap.is_finite() && gap > tolerance {
                    push(
                        errors,
                        "loop.not-closed",
                        format!(
                            "faces[{face_index}].loops[{local_loop_index}].trims[{trim_position}]"
                        ),
                        format!(
                            "trim {trim_index} 终点与下一条 trim {next_index} 起点相距 {gap}，超过容差 {tolerance}"
                        ),
                    );
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::brep::{Face, Loop, LoopKind, Trim, Vertex};
    use crate::curve::{Curve, LineCurve, PolyCurveContinuity};
    use crate::math::Vec3;
    use crate::surface::{NurbsSurface, PlaneSurface, Surface};

    fn plane() -> Surface {
        Surface::Plane(PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
        })
    }

    fn square_brep() -> Brep {
        // 一个平面 + 一个由 4 条直线 trim 组成的闭合 loop。
        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ];
        let mut brep = Brep::new(1e-6);
        brep.surfaces.push(plane());
        for (index, corner) in corners.iter().enumerate() {
            let next = corners[(index + 1) % 4];
            brep.curves.push(Curve::Line(LineCurve {
                reversed: false,
                start: *corner,
                end: next,
            }));
            brep.trims.push(Trim {
                curve_2d: None,
                curve_3d: Some(index),
                edge: None,
                reversed: false,
                tolerance: 1e-6,
                start: Some(*corner),
                end: Some(next),
            });
        }
        brep.loops.push(Loop {
            kind: LoopKind::Outer,
            trims: vec![0, 1, 2, 3],
        });
        brep.faces.push(Face {
            surface: 0,
            loops: vec![0],
            reversed: false,
        });
        brep
    }

    #[test]
    fn valid_square_passes() {
        let brep = square_brep();
        assert_eq!(brep.validate(), Ok(()));
        assert_eq!(brep.counts().faces, 1);
        assert_eq!(brep.counts().trims, 4);
    }

    #[test]
    fn knot_count_mismatch_is_reported_with_path() {
        let mut brep = square_brep();
        brep.curves.push(Curve::Nurbs(crate::curve::NurbsCurve {
            reversed: false,
            degree: 2,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)],
            weights: Vec::new(),
            rational: false,
            closed: false,
            periodic: false,
        }));
        let errors = brep.validate().unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == crate::codes::NURBS_KNOT_COUNT
                && error.path == "curves[4].knots"));
    }

    #[test]
    fn broken_loop_reports_face_path() {
        let mut brep = square_brep();
        // 把第 2 段线的起点挪开，制造闭合缺口。
        brep.trims[2].start = Some(Point3::new(1.5, 1.0, 0.0));
        let errors = brep.validate().unwrap_err();
        let closure: Vec<_> = errors
            .as_slice()
            .iter()
            .filter(|error| error.code == "loop.not-closed")
            .collect();
        assert!(!closure.is_empty());
        assert!(closure[0].path.starts_with("faces[0].loops[0].trims["));
    }

    #[test]
    fn missing_outer_loop_is_rejected() {
        let mut brep = square_brep();
        brep.loops[0].kind = LoopKind::Inner;
        let errors = brep.validate().unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "face.outer-loop-count"));
    }

    #[test]
    fn bad_index_is_rejected() {
        let mut brep = square_brep();
        brep.faces[0].surface = 99;
        let errors = brep.validate().unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == crate::codes::INDEX_OUT_OF_RANGE
                && error.path == "faces[0].surface"));
    }

    #[test]
    fn non_positive_tolerances_are_rejected() {
        let mut brep = square_brep();
        brep.tolerance = 0.0;
        brep.vertices.push(Vertex {
            point: Point3::ORIGIN,
            tolerance: -1.0,
        });
        let errors = brep.validate().unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "tolerance.non-positive" && error.path == "tolerance"));
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "tolerance.non-positive"
                && error.path == "vertices[0].tolerance"));
    }

    /// 给 square_brep 补一套完整拓扑（1 条 open shell、4 条边、4 个顶点）。
    ///
    /// 单张平面 face 的边界都是裸边（每条 edge 只被 1 条 trim 使用），按
    /// [`crate::brep::Shell`] 的约定它不是闭合壳，因此这里必须把 `closed` 置为
    /// `false`；闭合壳的正值路径由 [`closed_box_brep`] 覆盖。
    fn square_brep_with_topology() -> Brep {
        let mut brep = square_brep();
        brep.edges.clear();
        brep.vertices.clear();
        brep.flags.topology_complete = true;
        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ];
        for corner in corners {
            brep.vertices.push(Vertex {
                point: corner,
                tolerance: 1e-6,
            });
        }
        for index in 0..4 {
            brep.edges.push(crate::brep::Edge {
                curve: index,
                vertex_start: Some(index),
                vertex_end: Some((index + 1) % 4),
                tolerance: 1e-6,
                domain: Some([0.0, 1.0]),
            });
            // 旧 fixture 的 trim 是曲线副本；这里改成共享 edge 曲线。
            brep.trims[index].edge = Some(index);
            brep.trims[index].reversed = false;
        }
        brep.shells.push(crate::brep::Shell {
            faces: vec![0],
            closed: false,
        });
        brep.flags.closed = false;
        brep.flags.solid = false;
        brep
    }

    /// 一个几何与标志都自洽的闭合单位盒：6 个平面、12 条边、8 个顶点、1 个闭壳。
    ///
    /// 每个面 `reversed = false`，环按外法向的右手方向存储，因此每条边恰好被
    /// 两个面各用一次且走向相反。用作 R1 的基准合法输入（M1/M2 变异都从它出发）。
    fn closed_box_brep() -> Brep {
        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 1.0),
            Point3::new(1.0, 0.0, 1.0),
            Point3::new(1.0, 1.0, 1.0),
            Point3::new(0.0, 1.0, 1.0),
        ];
        // 12 条边：(起点顶点, 终点顶点)；边方向 = 3D 曲线参数方向（domain 递增）。
        let edge_vertices = [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 0),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 4),
            (0, 4),
            (1, 5),
            (2, 6),
            (3, 7),
        ];
        /// 面定义：(外法向, xAxis, [(边号, trim.reversed)])。
        type BoxFace = ([f64; 3], [f64; 3], [(usize, bool); 4]);
        // 6 个面：环按外法向右手方向。
        let faces: [BoxFace; 6] = [
            (
                [0.0, 0.0, -1.0],
                [1.0, 0.0, 0.0],
                [(3, true), (2, true), (1, true), (0, true)],
            ),
            (
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 0.0],
                [(4, false), (5, false), (6, false), (7, false)],
            ),
            (
                [0.0, -1.0, 0.0],
                [1.0, 0.0, 0.0],
                [(0, false), (9, false), (4, true), (8, true)],
            ),
            (
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [(1, false), (10, false), (5, true), (9, true)],
            ),
            (
                [0.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
                [(11, false), (6, true), (10, true), (2, false)],
            ),
            (
                [-1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [(8, false), (7, true), (11, true), (3, false)],
            ),
        ];

        let mut brep = Brep::new(1e-6);
        for point in corners {
            brep.vertices.push(Vertex {
                point,
                tolerance: 1e-6,
            });
        }
        for (start, end) in edge_vertices {
            let curve_index = brep.curves.len();
            brep.curves.push(Curve::Line(LineCurve {
                reversed: false,
                start: corners[start],
                end: corners[end],
            }));
            brep.edges.push(crate::brep::Edge {
                curve: curve_index,
                vertex_start: Some(start),
                vertex_end: Some(end),
                tolerance: 1e-6,
                domain: Some([0.0, 1.0]),
            });
        }
        for (normal, x_axis, trims) in faces {
            let surface_index = brep.surfaces.len();
            brep.surfaces.push(Surface::Plane(PlaneSurface {
                origin: Point3::ORIGIN,
                normal: Vec3::new(normal[0], normal[1], normal[2]),
                x_axis: Vec3::new(x_axis[0], x_axis[1], x_axis[2]),
            }));
            let mut trim_indices = Vec::new();
            for (edge_index, reversed) in trims {
                let curve_index = brep.edges[edge_index].curve;
                let trim_index = brep.trims.len();
                brep.trims.push(Trim {
                    curve_2d: None,
                    curve_3d: Some(curve_index),
                    edge: Some(edge_index),
                    reversed,
                    tolerance: 1e-6,
                    start: None,
                    end: None,
                });
                trim_indices.push(trim_index);
            }
            let loop_index = brep.loops.len();
            brep.loops.push(Loop {
                kind: LoopKind::Outer,
                trims: trim_indices,
            });
            brep.faces.push(Face {
                surface: surface_index,
                loops: vec![loop_index],
                reversed: false,
            });
        }
        brep.shells.push(crate::brep::Shell {
            faces: vec![0, 1, 2, 3, 4, 5],
            closed: true,
        });
        brep.flags.closed = true;
        brep.flags.solid = true;
        brep.flags.topology_complete = true;
        brep
    }

    #[test]
    fn closed_box_passes_edge_orientation_check() {
        let brep = closed_box_brep();
        brep.validate().expect("自洽闭合盒应通过校验");
    }

    /// M1（真定向冲突）：把一个合法闭合盒的某个面 `face.reversed` 取反。
    ///
    /// 该面的 4 条边因此与相邻面同向使用，`validate()` 必须报 `shell.orientation`。
    #[test]
    fn m1_single_face_flip_is_orientation_error() {
        let mut brep = closed_box_brep();
        brep.faces[2].reversed = true;
        let errors = brep.validate().unwrap_err();
        let orientations: Vec<_> = errors
            .as_slice()
            .iter()
            .filter(|error| error.code == "shell.orientation")
            .collect();
        assert_eq!(
            orientations.len(),
            4,
            "翻转一个面应让它的 4 条边都同向：{errors:?}"
        );
        assert!(orientations.iter().all(|error| error.path == "shells[0]"));
        assert!(
            !errors
                .as_slice()
                .iter()
                .any(|error| error.code == "shell.edge-use-count"),
            "M1 只应改变定向，不应改变边的使用次数：{errors:?}"
        );
    }

    /// M2（等价表示）：所有面 `face.reversed` 取反，同时把每条环真正反向
    /// （`loop.trims` 倒序 + 每条 `Trim.reversed` 取反）——实体几何与定向不变。
    ///
    /// 注意：只把 `loop.trims` 倒序而不翻转 `Trim.reversed` 会破坏环的端点衔接
    /// （`validate()` 会报 `loop.not-closed`），在本数据模型里**不是**等价表示；
    /// 真正等价的是「环遍历方向 × `Face.reversed` 同时取反」，即 ON_Brep
    /// `m_bRev` 与 `m_bRev3d` 同步翻转。规则必须对这种表示不敏感。
    #[test]
    fn m2_equivalent_representation_still_passes() {
        let mut brep = closed_box_brep();
        for face in &mut brep.faces {
            face.reversed = !face.reversed;
            for loop_index in &face.loops {
                let loop_ = &mut brep.loops[*loop_index];
                loop_.trims.reverse();
                for trim_index in &loop_.trims {
                    brep.trims[*trim_index].reversed = !brep.trims[*trim_index].reversed;
                }
            }
        }
        brep.validate()
            .expect("face.reversed × 环方向同时取反的等价表示必须通过");
    }

    #[test]
    fn complete_topology_passes() {
        let brep = square_brep_with_topology();
        brep.validate().expect("完整拓扑应通过校验");
    }

    #[test]
    fn trim_edge_curve_mismatch_is_rejected() {
        let mut brep = square_brep_with_topology();
        brep.trims[1].curve_3d = Some(2);
        let errors = brep.validate().unwrap_err();
        assert!(errors.as_slice().iter().any(|error| {
            error.code == "trim.edge-curve-mismatch" && error.path == "trims[1].curve3d"
        }));
    }

    #[test]
    fn closed_flags_must_match_shells() {
        let mut brep = square_brep_with_topology();
        brep.flags.closed = true;
        let errors = brep.validate().unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "flags.closed-mismatch"));

        let mut brep = square_brep_with_topology();
        brep.flags.solid = true;
        brep.flags.closed = false;
        let errors = brep.validate().unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "flags.solid-open"));
    }

    #[test]
    fn degenerate_edge_domain_is_rejected() {
        let mut brep = square_brep_with_topology();
        brep.edges[0].domain = Some([1.0, 1.0]);
        let errors = brep.validate().unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "edge.domain-degenerate"));
    }

    #[test]
    fn face_not_covered_by_shell_is_rejected() {
        let mut brep = square_brep_with_topology();
        brep.shells.clear();
        brep.flags.closed = false;
        // shells 为空时不做一致性检查（兼容旧 Brep），但 topologyComplete 下
        // 空 shells 不触发 face-uncovered；这里显式加一个空壳验证报告。
        brep.shells.push(crate::brep::Shell {
            faces: Vec::new(),
            closed: true,
        });
        brep.flags.closed = true;
        let errors = brep.validate().unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "shell.empty"));
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "shell.face-uncovered"));
    }

    #[test]
    fn face_attributes_parallel_table_is_validated() {
        let mut brep = square_brep();
        brep.ensure_face_attributes();
        assert_eq!(brep.face_attributes.len(), brep.faces.len());
        assert_eq!(brep.face_natural_domain(0), None);
        assert_eq!(brep.validate(), Ok(()));

        // 长度不一致。
        brep.face_attributes.push(Default::default());
        let errors = brep.validate().unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "face-attributes.count"));

        // 自然域非法。
        let mut brep = square_brep();
        assert!(brep.set_face_attributes(
            0,
            crate::brep::FaceAttributes {
                natural_domain: Some(crate::brep::NaturalDomain::new([1.0, 1.0], [0.0, 1.0])),
                trim_history: None,
            }
        ));
        let errors = brep.validate().unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "natural-domain.invalid"));

        // trim 历史引用越界。
        assert!(brep.set_face_attributes(
            0,
            crate::brep::FaceAttributes {
                natural_domain: None,
                trim_history: Some(crate::brep::TrimHistory {
                    original_loops: vec![vec![99]],
                    natural_domain: None,
                }),
            }
        ));
        let errors = brep.validate().unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == crate::codes::INDEX_OUT_OF_RANGE));
    }

    #[test]
    fn curve_attributes_parallel_table_is_validated() {
        let mut brep = square_brep();
        brep.ensure_curve_attributes();
        assert_eq!(brep.curve_attributes.len(), brep.curves.len());
        assert_eq!(brep.curve_source_domain(0), None);
        assert_eq!(brep.validate(), Ok(()));

        // 长度不一致。
        brep.curve_attributes.push(Default::default());
        assert_error(&brep, "curve-attributes.count", "curveAttributes");
        assert!(validate_topology(&brep)
            .unwrap_err()
            .as_slice()
            .iter()
            .any(|error| error.code == "curve-attributes.count"));

        // source_domain 非法（零长度、逆序、NaN、Inf）。
        for invalid in [
            [1.0, 1.0],
            [2.0, 1.0],
            [f64::NAN, 1.0],
            [0.0, f64::INFINITY],
        ] {
            let mut brep = square_brep();
            assert!(brep.set_curve_attributes(
                0,
                crate::brep::CurveAttributes {
                    source_domain: Some(invalid),
                }
            ));
            assert_error(
                &brep,
                "source-domain.invalid",
                "curveAttributes[0].sourceDomain",
            );
            assert!(validate_topology(&brep)
                .unwrap_err()
                .as_slice()
                .iter()
                .any(|error| error.code == "source-domain.invalid"));
        }

        // 合法 source_domain 应通过。
        let mut valid_brep = square_brep();
        assert!(valid_brep.set_curve_source_domain(0, [2.0, 5.0]));
        assert_eq!(valid_brep.validate(), Ok(()));
    }

    /* ───────────────── 低覆盖分支补测（按错误码逐条断言） ───────────────── */

    fn assert_error(brep: &Brep, code: &str, path: &str) {
        let errors = brep
            .validate()
            .expect_err(&format!("应校验失败：{code} at {path}"));
        assert!(
            errors
                .as_slice()
                .iter()
                .any(|error| error.code == code && error.path == path),
            "缺少错误 {code} at {path}；实际：{:?}",
            errors
                .as_slice()
                .iter()
                .map(|error| (&error.code, &error.path))
                .collect::<Vec<_>>()
        );
    }

    fn curve_errors(curve: Curve) -> Vec<ValidationError> {
        let mut brep = square_brep();
        brep.curves.push(curve);
        brep.validate().unwrap_err().into_vec()
    }

    fn assert_curve_error(curve: Curve, code: &str, path: &str) {
        let errors = curve_errors(curve);
        assert!(
            errors
                .iter()
                .any(|error| error.code == code && error.path == path),
            "缺少错误 {code} at {path}；实际：{:?}",
            errors
                .iter()
                .map(|error| (&error.code, &error.path))
                .collect::<Vec<_>>()
        );
    }

    fn assert_surface_error(surface: Surface, code: &str, path: &str) {
        let mut brep = square_brep();
        brep.surfaces.push(surface);
        let errors = brep.validate().unwrap_err();
        assert!(
            errors
                .as_slice()
                .iter()
                .any(|error| error.code == code && error.path == path),
            "缺少错误 {code} at {path}；实际：{:?}",
            errors
                .as_slice()
                .iter()
                .map(|error| (&error.code, &error.path))
                .collect::<Vec<_>>()
        );
    }

    fn line(start: Point3, end: Point3) -> Curve {
        Curve::Line(LineCurve {
            reversed: false,
            start,
            end,
        })
    }

    fn arc() -> crate::curve::ArcCurve {
        crate::curve::ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius: 1.0,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: 0.0,
            end_angle: std::f64::consts::FRAC_PI_2,
        }
    }

    fn ellipse() -> crate::curve::EllipseCurve {
        crate::curve::EllipseCurve {
            reversed: false,
            center: Point3::ORIGIN,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            major_radius: 2.0,
            minor_radius: 1.0,
            start_angle: 0.0,
            end_angle: std::f64::consts::PI,
        }
    }

    fn nurbs_curve() -> crate::curve::NurbsCurve {
        crate::curve::NurbsCurve {
            reversed: false,
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)],
            weights: Vec::new(),
            rational: false,
            closed: false,
            periodic: false,
        }
    }

    fn nurbs_surface() -> NurbsSurface {
        NurbsSurface {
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
        }
    }

    #[test]
    fn edge_references_tolerances_and_domains_are_validated() {
        // 顶点索引越界（起点与终点两条路径）。
        let mut brep = square_brep_with_topology();
        brep.edges[0].vertex_start = Some(99);
        brep.edges[0].vertex_end = Some(99);
        assert_error(
            &brep,
            crate::codes::INDEX_OUT_OF_RANGE,
            "edges[0].vertexStart",
        );
        assert_error(
            &brep,
            crate::codes::INDEX_OUT_OF_RANGE,
            "edges[0].vertexEnd",
        );

        // edge 曲线索引越界。
        let mut brep = square_brep_with_topology();
        brep.edges[0].curve = 99;
        assert_error(&brep, crate::codes::INDEX_OUT_OF_RANGE, "edges[0].curve");

        // edge 容差非正。
        let mut brep = square_brep_with_topology();
        brep.edges[0].tolerance = 0.0;
        assert_error(&brep, "tolerance.non-positive", "edges[0].tolerance");

        // edge 参数域非有限 / 退化。
        let mut brep = square_brep_with_topology();
        brep.edges[0].domain = Some([f64::NAN, 1.0]);
        assert_error(&brep, crate::codes::VALUE_NON_FINITE, "edges[0].domain");
        let mut brep = square_brep_with_topology();
        brep.edges[0].domain = Some([1.0, 1.0]);
        assert_error(&brep, "edge.domain-degenerate", "edges[0].domain");

        // edge 域超出 NURBS 曲线结点域。
        let mut brep = square_brep_with_topology();
        let nurbs_index = brep.curves.len();
        brep.curves.push(Curve::Nurbs(nurbs_curve()));
        brep.edges[0].curve = nurbs_index;
        brep.edges[0].domain = Some([0.0, 2.0]);
        assert_error(&brep, "edge.domain-out-of-range", "edges[0].domain");

        // 递减但落在结点域内的域合法（方向由 domain 递减表达）。
        let mut brep = square_brep_with_topology();
        let nurbs_index = brep.curves.len();
        brep.curves.push(Curve::Nurbs(nurbs_curve()));
        brep.edges[0].curve = nurbs_index;
        brep.edges[0].domain = Some([1.0, 0.0]);
        brep.trims[0].curve_3d = Some(nurbs_index);
        assert!(brep.edges[0].reversed_relative_to_curve());
        assert_eq!(brep.trim_start_point(0), Some(Point3::new(0.0, 0.0, 0.0)));
        assert_eq!(brep.trim_end_point(0), Some(Point3::new(1.0, 0.0, 0.0)));
        assert_eq!(brep.validate(), Ok(()));
    }

    #[test]
    fn vertex_point_must_be_finite() {
        let mut brep = square_brep_with_topology();
        brep.vertices[0].point = Point3::new(f64::NAN, 0.0, 0.0);
        assert_error(&brep, crate::codes::VALUE_NON_FINITE, "vertices[0].point");
    }

    #[test]
    fn loops_must_have_trims_and_not_repeat_them() {
        let mut brep = square_brep();
        brep.loops[0].trims.clear();
        assert_error(&brep, "loop.empty", "loops[0].trims");

        let mut brep = square_brep();
        brep.loops[0].trims = vec![0, 0, 1, 2, 3];
        assert_error(&brep, "loop.duplicate-trim", "loops[0].trims[1]");
    }

    #[test]
    fn trim_references_tolerances_and_endpoints_are_validated() {
        // 2D / 3D 曲线与 edge 索引越界。
        let mut brep = square_brep();
        brep.trims[0].curve_2d = Some(99);
        assert_error(&brep, crate::codes::INDEX_OUT_OF_RANGE, "trims[0].curve2d");

        let mut brep = square_brep();
        brep.trims[0].curve_3d = Some(99);
        assert_error(&brep, crate::codes::INDEX_OUT_OF_RANGE, "trims[0].curve3d");

        let mut brep = square_brep();
        brep.trims[0].edge = Some(99);
        assert_error(&brep, crate::codes::INDEX_OUT_OF_RANGE, "trims[0].edge");

        // 一条曲线都没有的 trim。
        let mut brep = square_brep();
        brep.trims[0].curve_2d = None;
        brep.trims[0].curve_3d = None;
        assert_error(&brep, "trim.no-curve", "trims[0]");

        // 容差与端点。
        let mut brep = square_brep();
        brep.trims[0].tolerance = -1.0;
        assert_error(&brep, "tolerance.non-positive", "trims[0].tolerance");
        let mut brep = square_brep();
        brep.trims[0].start = Some(Point3::new(f64::INFINITY, 0.0, 0.0));
        assert_error(&brep, crate::codes::VALUE_NON_FINITE, "trims[0].start");
        let mut brep = square_brep();
        brep.trims[0].end = Some(Point3::new(0.0, f64::NAN, 0.0));
        assert_error(&brep, crate::codes::VALUE_NON_FINITE, "trims[0].end");

        // 引用 edge 但缺少 curve3d。
        let mut brep = square_brep_with_topology();
        brep.trims[1].curve_3d = None;
        assert_error(&brep, "trim.edge-curve-missing", "trims[1].curve3d");
    }

    #[test]
    fn shells_reject_duplicate_overlap_and_bad_face_indices() {
        // 同一 shell 重复引用同一 face。
        let mut brep = square_brep_with_topology();
        brep.shells[0].faces = vec![0, 0];
        assert_error(&brep, "shell.duplicate-face", "shells[0].faces[1]");

        // 一个 face 同时属于两个 shell。
        let mut brep = square_brep_with_topology();
        brep.shells.push(crate::brep::Shell {
            faces: vec![0],
            closed: true,
        });
        assert_error(&brep, "shell.face-overlap", "shells[1].faces[0]");

        // shell 引用越界 face。
        let mut brep = square_brep_with_topology();
        brep.shells[0].faces = vec![99];
        assert_error(
            &brep,
            crate::codes::INDEX_OUT_OF_RANGE,
            "shells[0].faces[0]",
        );
    }

    #[test]
    fn trim_history_natural_domain_is_validated() {
        let mut brep = square_brep();
        assert!(brep.set_face_attributes(
            0,
            crate::brep::FaceAttributes {
                natural_domain: None,
                trim_history: Some(crate::brep::TrimHistory {
                    original_loops: vec![vec![0]],
                    natural_domain: Some(crate::brep::NaturalDomain::new([0.0, 1.0], [2.0, 1.0])),
                }),
            }
        ));
        assert_error(
            &brep,
            "natural-domain.invalid",
            "faceAttributes[0].trimHistory.naturalDomain",
        );
    }

    #[test]
    fn line_curve_finite_and_degenerate_checks() {
        assert_curve_error(
            line(Point3::ORIGIN, Point3::ORIGIN),
            "curve.degenerate",
            "curves[4]",
        );
        assert_curve_error(
            line(Point3::new(f64::NAN, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)),
            crate::codes::VALUE_NON_FINITE,
            "curves[4].start",
        );
        assert_curve_error(
            line(Point3::ORIGIN, Point3::new(f64::INFINITY, 0.0, 0.0)),
            crate::codes::VALUE_NON_FINITE,
            "curves[4].end",
        );
    }

    #[test]
    fn arc_curve_checks_radius_axes_and_angles() {
        let mut curve = arc();
        curve.radius = 0.0;
        assert_curve_error(Curve::Arc(curve), "radius.non-positive", "curves[4].radius");

        let mut curve = arc();
        curve.normal = Vec3::ZERO;
        assert_curve_error(Curve::Arc(curve), "vector.zero-length", "curves[4].normal");

        let mut curve = arc();
        curve.x_axis = Vec3::new(f64::NAN, 0.0, 0.0);
        assert_curve_error(
            Curve::Arc(curve),
            crate::codes::VALUE_NON_FINITE,
            "curves[4].xAxis",
        );

        let mut curve = arc();
        curve.center = Point3::new(f64::NAN, 0.0, 0.0);
        assert_curve_error(
            Curve::Arc(curve),
            crate::codes::VALUE_NON_FINITE,
            "curves[4].center",
        );

        let mut curve = arc();
        curve.start_angle = f64::NAN;
        assert_curve_error(
            Curve::Arc(curve),
            crate::codes::VALUE_NON_FINITE,
            "curves[4].startAngle",
        );
    }

    #[test]
    fn polyline_curve_needs_two_points_and_finite_coordinates() {
        let polyline = crate::curve::PolylineCurve {
            reversed: false,
            points: vec![Point3::ORIGIN],
            closed: false,
        };
        assert_curve_error(
            Curve::Polyline(polyline),
            "curve.control-points",
            "curves[4].points",
        );

        let polyline = crate::curve::PolylineCurve {
            reversed: false,
            points: vec![Point3::ORIGIN, Point3::new(f64::NAN, 0.0, 0.0)],
            closed: false,
        };
        assert_curve_error(
            Curve::Polyline(polyline),
            crate::codes::VALUE_NON_FINITE,
            "curves[4].points[1]",
        );
    }

    #[test]
    fn ellipse_curve_checks_radii_order_axes_and_sweep() {
        let mut curve = ellipse();
        curve.major_radius = 0.0;
        assert_curve_error(
            Curve::Ellipse(curve),
            "radius.non-positive",
            "curves[4].majorRadius",
        );

        let mut curve = ellipse();
        curve.minor_radius = f64::NAN;
        assert_curve_error(
            Curve::Ellipse(curve),
            "radius.non-positive",
            "curves[4].minorRadius",
        );

        // 长短轴颠倒（xAxis 应指向长轴）。
        let mut curve = ellipse();
        curve.major_radius = 1.0;
        curve.minor_radius = 2.0;
        assert_curve_error(Curve::Ellipse(curve), "ellipse.radius-order", "curves[4]");

        let mut curve = ellipse();
        curve.normal = Vec3::ZERO;
        assert_curve_error(
            Curve::Ellipse(curve),
            "vector.zero-length",
            "curves[4].normal",
        );

        let mut curve = ellipse();
        curve.x_axis = Vec3::ZERO;
        assert_curve_error(
            Curve::Ellipse(curve),
            "vector.zero-length",
            "curves[4].xAxis",
        );

        let mut curve = ellipse();
        curve.end_angle = f64::NAN;
        assert_curve_error(
            Curve::Ellipse(curve),
            crate::codes::VALUE_NON_FINITE,
            "curves[4].startAngle",
        );

        // 扫角超过一圈（参数区间有歧义）。
        let mut curve = ellipse();
        curve.start_angle = 0.0;
        curve.end_angle = 3.0 * std::f64::consts::PI;
        assert_curve_error(Curve::Ellipse(curve), "ellipse.sweep", "curves[4]");

        let mut curve = ellipse();
        curve.center = Point3::new(f64::NAN, 0.0, 0.0);
        assert_curve_error(
            Curve::Ellipse(curve),
            crate::codes::VALUE_NON_FINITE,
            "curves[4].center",
        );
    }

    #[test]
    fn polycurve_structure_and_parameterisation_are_validated() {
        // 空复合曲线。
        assert_curve_error(
            Curve::PolyCurve(crate::curve::PolyCurve {
                reversed: false,
                segments: Vec::new(),
                segment_domains: Vec::new(),
                continuity: Vec::new(),
                closed: false,
            }),
            "polycurve.empty",
            "curves[4]",
        );

        // 段数与参数域数不一致。
        assert_curve_error(
            Curve::PolyCurve(crate::curve::PolyCurve {
                reversed: false,
                segments: vec![line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0))],
                segment_domains: Vec::new(),
                continuity: Vec::new(),
                closed: false,
            }),
            "polycurve.domains",
            "curves[4].segmentDomains",
        );

        // continuity 长度应为段数 - 1。
        assert_curve_error(
            Curve::PolyCurve(crate::curve::PolyCurve {
                reversed: false,
                segments: vec![
                    line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)),
                    line(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)),
                ],
                segment_domains: vec![[0.0, 1.0], [1.0, 2.0]],
                continuity: vec![PolyCurveContinuity::G0, PolyCurveContinuity::G0],
                closed: false,
            }),
            "polycurve.continuity",
            "curves[4].continuity",
        );

        // 段参数域非递增。
        assert_curve_error(
            Curve::PolyCurve(crate::curve::PolyCurve {
                reversed: false,
                segments: vec![line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0))],
                segment_domains: vec![[2.0, 1.0]],
                continuity: Vec::new(),
                closed: false,
            }),
            "polycurve.domain",
            "curves[4].segmentDomains[0]",
        );

        // 段参数域不连续。
        assert_curve_error(
            Curve::PolyCurve(crate::curve::PolyCurve {
                reversed: false,
                segments: vec![
                    line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)),
                    line(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)),
                ],
                segment_domains: vec![[0.0, 1.0], [2.0, 3.0]],
                continuity: Vec::new(),
                closed: false,
            }),
            "polycurve.domain-gap",
            "curves[4].segmentDomains[1]",
        );

        // 段自然域长度为 0（退化圆弧）无法作为复合曲线的一段。
        let mut degenerate_arc = arc();
        degenerate_arc.start_angle = 0.0;
        degenerate_arc.end_angle = 0.0;
        assert_curve_error(
            Curve::PolyCurve(crate::curve::PolyCurve {
                reversed: false,
                segments: vec![Curve::Arc(degenerate_arc)],
                segment_domains: vec![[0.0, 1.0]],
                continuity: Vec::new(),
                closed: false,
            }),
            "polycurve.segment-domain",
            "curves[4].segments[0]",
        );

        // 段自身的校验错误用嵌套路径上报。
        assert_curve_error(
            Curve::PolyCurve(crate::curve::PolyCurve {
                reversed: false,
                segments: vec![line(Point3::ORIGIN, Point3::ORIGIN)],
                segment_domains: vec![[0.0, 1.0]],
                continuity: Vec::new(),
                closed: false,
            }),
            "curve.degenerate",
            "curves[4].segments[0]",
        );
    }

    #[test]
    fn nurbs_curve_degree_knots_and_weights_are_validated() {
        // 次数为 0。
        let mut curve = nurbs_curve();
        curve.degree = 0;
        curve.knots = vec![0.0, 1.0];
        curve.control_points = vec![Point3::ORIGIN];
        assert_curve_error(Curve::Nurbs(curve), "nurbs.degree", "curves[4].degree");

        // 控制点少于 degree + 1。
        let mut curve = nurbs_curve();
        curve.degree = 3;
        curve.knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0];
        assert_curve_error(Curve::Nurbs(curve), "nurbs.degree", "curves[4]");

        // 结点非有限。
        let mut curve = nurbs_curve();
        curve.knots[1] = f64::NAN;
        assert_curve_error(
            Curve::Nurbs(curve),
            crate::codes::VALUE_NON_FINITE,
            "curves[4].knots[1]",
        );

        // 结点不单调。
        let mut curve = nurbs_curve();
        curve.knots = vec![0.0, 2.0, 1.0, 1.0];
        assert_curve_error(
            Curve::Nurbs(curve),
            "nurbs.knot-order",
            "curves[4].knots[1]",
        );

        // 控制点非有限。
        let mut curve = nurbs_curve();
        curve.control_points[0] = Point3::new(f64::NAN, 0.0, 0.0);
        assert_curve_error(
            Curve::Nurbs(curve),
            crate::codes::VALUE_NON_FINITE,
            "curves[4].controlPoints[0]",
        );

        // 有理曲线权重数不匹配。
        let mut curve = nurbs_curve();
        curve.rational = true;
        curve.weights = vec![1.0];
        assert_curve_error(
            Curve::Nurbs(curve),
            crate::codes::NURBS_WEIGHTS,
            "curves[4].weights",
        );

        // 权重非正。
        let mut curve = nurbs_curve();
        curve.rational = true;
        curve.weights = vec![1.0, 0.0];
        assert_curve_error(
            Curve::Nurbs(curve),
            crate::codes::NURBS_WEIGHTS,
            "curves[4].weights[1]",
        );

        // 非有理曲线带权重。
        let mut curve = nurbs_curve();
        curve.rational = false;
        curve.weights = vec![1.0, 1.0];
        assert_curve_error(
            Curve::Nurbs(curve),
            "nurbs.weights-unexpected",
            "curves[4].weights",
        );
    }

    #[test]
    fn knot_multiplicity_above_degree_plus_one_is_rejected() {
        // M3 变异：degree = 1、knots = [0,0,0,1]，重数 3 > degree + 1 = 2。
        let mut curve = nurbs_curve();
        curve.knots = vec![0.0, 0.0, 0.0, 1.0];
        assert_curve_error(
            Curve::Nurbs(curve.clone()),
            "nurbs.knot-multiplicity",
            "curves[4].knots[0]",
        );

        // 同一结向量只报一次，不刷屏。
        let errors = curve_errors(Curve::Nurbs(curve));
        assert_eq!(
            errors
                .iter()
                .filter(|error| error.code == "nurbs.knot-multiplicity")
                .count(),
            1
        );

        // 合法的 clamped 端点重数 = degree + 1 = 2 必须通过。
        let mut brep = square_brep();
        brep.curves.push(Curve::Nurbs(nurbs_curve()));
        assert_eq!(brep.validate(), Ok(()));
    }

    #[test]
    fn surface_knot_multiplicity_is_rejected_in_both_directions() {
        // u 向重数 3 > degreeU + 1 = 2。
        let mut surface = nurbs_surface();
        surface.knots_u = vec![0.0, 0.0, 0.0, 1.0];
        assert_surface_error(
            Surface::Nurbs(surface),
            "nurbs.knot-multiplicity",
            "surfaces[1].knotsU[0]",
        );

        // v 向重数 3 > degreeV + 1 = 2。
        let mut surface = nurbs_surface();
        surface.knots_v = vec![0.0, 0.0, 0.0, 1.0];
        assert_surface_error(
            Surface::Nurbs(surface),
            "nurbs.knot-multiplicity",
            "surfaces[1].knotsV[0]",
        );

        // 合法（clamped 端点重数 = 2 = degree + 1）曲面必须通过。
        let mut brep = square_brep();
        brep.surfaces.push(Surface::Nurbs(nurbs_surface()));
        assert_eq!(brep.validate(), Ok(()));
    }

    #[test]
    fn analytic_surfaces_validate_geometry_fields() {
        // 平面。
        assert_surface_error(
            Surface::Plane(PlaneSurface {
                origin: Point3::new(f64::NAN, 0.0, 0.0),
                normal: Vec3::Z,
                x_axis: Vec3::X,
            }),
            crate::codes::VALUE_NON_FINITE,
            "surfaces[1].origin",
        );
        assert_surface_error(
            Surface::Plane(PlaneSurface {
                origin: Point3::ORIGIN,
                normal: Vec3::ZERO,
                x_axis: Vec3::X,
            }),
            "vector.zero-length",
            "surfaces[1].normal",
        );
        assert_surface_error(
            Surface::Plane(PlaneSurface {
                origin: Point3::ORIGIN,
                normal: Vec3::Z,
                x_axis: Vec3::new(f64::NAN, 0.0, 0.0),
            }),
            crate::codes::VALUE_NON_FINITE,
            "surfaces[1].xAxis",
        );

        // 圆柱。
        assert_surface_error(
            Surface::Cylinder(crate::surface::CylinderSurface {
                origin: Point3::new(f64::NAN, 0.0, 0.0),
                axis: Vec3::Z,
                x_axis: Vec3::X,
                radius: 1.0,
            }),
            crate::codes::VALUE_NON_FINITE,
            "surfaces[1].origin",
        );
        assert_surface_error(
            Surface::Cylinder(crate::surface::CylinderSurface {
                origin: Point3::ORIGIN,
                axis: Vec3::ZERO,
                x_axis: Vec3::X,
                radius: 1.0,
            }),
            "vector.zero-length",
            "surfaces[1].axis",
        );
        assert_surface_error(
            Surface::Cylinder(crate::surface::CylinderSurface {
                origin: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::ZERO,
                radius: 1.0,
            }),
            "vector.zero-length",
            "surfaces[1].xAxis",
        );
        assert_surface_error(
            Surface::Cylinder(crate::surface::CylinderSurface {
                origin: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::X,
                radius: 0.0,
            }),
            "radius.non-positive",
            "surfaces[1].radius",
        );

        // 圆锥。
        assert_surface_error(
            Surface::Cone(crate::surface::ConeSurface {
                apex: Point3::new(f64::NAN, 0.0, 0.0),
                axis: Vec3::Z,
                x_axis: Vec3::X,
                half_angle: 0.5,
            }),
            crate::codes::VALUE_NON_FINITE,
            "surfaces[1].apex",
        );
        assert_surface_error(
            Surface::Cone(crate::surface::ConeSurface {
                apex: Point3::ORIGIN,
                axis: Vec3::ZERO,
                x_axis: Vec3::X,
                half_angle: 0.5,
            }),
            "vector.zero-length",
            "surfaces[1].axis",
        );
        assert_surface_error(
            Surface::Cone(crate::surface::ConeSurface {
                apex: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::ZERO,
                half_angle: 0.5,
            }),
            "vector.zero-length",
            "surfaces[1].xAxis",
        );
        for half_angle in [0.0, std::f64::consts::FRAC_PI_2, f64::NAN] {
            assert_surface_error(
                Surface::Cone(crate::surface::ConeSurface {
                    apex: Point3::ORIGIN,
                    axis: Vec3::Z,
                    x_axis: Vec3::X,
                    half_angle,
                }),
                "angle.out-of-range",
                "surfaces[1].halfAngle",
            );
        }

        // 球。
        assert_surface_error(
            Surface::Sphere(crate::surface::SphereSurface {
                center: Point3::new(f64::NAN, 0.0, 0.0),
                radius: 1.0,
            }),
            crate::codes::VALUE_NON_FINITE,
            "surfaces[1].center",
        );
        assert_surface_error(
            Surface::Sphere(crate::surface::SphereSurface {
                center: Point3::ORIGIN,
                radius: -1.0,
            }),
            "radius.non-positive",
            "surfaces[1].radius",
        );

        // 圆环。
        assert_surface_error(
            Surface::Torus(crate::surface::TorusSurface {
                center: Point3::new(f64::NAN, 0.0, 0.0),
                axis: Vec3::Z,
                x_axis: Vec3::X,
                major_radius: 1.0,
                minor_radius: 0.5,
            }),
            crate::codes::VALUE_NON_FINITE,
            "surfaces[1].center",
        );
        assert_surface_error(
            Surface::Torus(crate::surface::TorusSurface {
                center: Point3::ORIGIN,
                axis: Vec3::ZERO,
                x_axis: Vec3::X,
                major_radius: 1.0,
                minor_radius: 0.5,
            }),
            "vector.zero-length",
            "surfaces[1].axis",
        );
        assert_surface_error(
            Surface::Torus(crate::surface::TorusSurface {
                center: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::ZERO,
                major_radius: 1.0,
                minor_radius: 0.5,
            }),
            "vector.zero-length",
            "surfaces[1].xAxis",
        );
        assert_surface_error(
            Surface::Torus(crate::surface::TorusSurface {
                center: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::X,
                major_radius: 0.0,
                minor_radius: 0.5,
            }),
            "radius.non-positive",
            "surfaces[1].majorRadius",
        );
        assert_surface_error(
            Surface::Torus(crate::surface::TorusSurface {
                center: Point3::ORIGIN,
                axis: Vec3::Z,
                x_axis: Vec3::X,
                major_radius: 1.0,
                minor_radius: 0.0,
            }),
            "radius.non-positive",
            "surfaces[1].minorRadius",
        );
    }

    #[test]
    fn revolution_and_extrusion_surfaces_validate_axis_and_profile() {
        // 旋转曲面的轮廓曲线错误沿用曲线校验路径。
        assert_surface_error(
            Surface::Revolution(crate::surface::RevolutionSurface {
                curve: line(Point3::ORIGIN, Point3::ORIGIN),
                axis_origin: Point3::ORIGIN,
                axis_direction: Vec3::Z,
                u_domain: None,
                v_domain: None,
            }),
            "curve.degenerate",
            "surfaces[1].curve",
        );
        assert_surface_error(
            Surface::Revolution(crate::surface::RevolutionSurface {
                curve: line(Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)),
                axis_origin: Point3::ORIGIN,
                axis_direction: Vec3::ZERO,
                u_domain: None,
                v_domain: None,
            }),
            "vector.zero-length",
            "surfaces[1].axisDirection",
        );
        assert_surface_error(
            Surface::Revolution(crate::surface::RevolutionSurface {
                curve: line(Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)),
                axis_origin: Point3::new(f64::NAN, 0.0, 0.0),
                axis_direction: Vec3::Z,
                u_domain: None,
                v_domain: None,
            }),
            crate::codes::VALUE_NON_FINITE,
            "surfaces[1].axisOrigin",
        );

        // 拉伸曲面：轮廓与拉伸向量。
        assert_surface_error(
            Surface::Extrusion(crate::surface::ExtrusionSurface {
                profile: line(Point3::ORIGIN, Point3::ORIGIN),
                vector: Vec3::X,
                u_domain: None,
                v_domain: None,
            }),
            "curve.degenerate",
            "surfaces[1].profile",
        );
        assert_surface_error(
            Surface::Extrusion(crate::surface::ExtrusionSurface {
                profile: line(Point3::ORIGIN, Point3::new(0.0, 1.0, 0.0)),
                vector: Vec3::ZERO,
                u_domain: None,
                v_domain: None,
            }),
            "vector.zero-length",
            "surfaces[1].vector",
        );
    }

    #[test]
    fn nurbs_surface_grid_degrees_knots_and_weights_are_validated() {
        // 空控制点网格。
        let mut surface = nurbs_surface();
        surface.control_points.clear();
        assert_surface_error(
            Surface::Nurbs(surface),
            "nurbs.control-points",
            "surfaces[1].controlPoints",
        );

        // 控制点网格不是矩形。
        let mut surface = nurbs_surface();
        surface.control_points[1].pop();
        assert_surface_error(
            Surface::Nurbs(surface),
            "nurbs.control-points",
            "surfaces[1].controlPoints[1]",
        );

        // 次数为 0（u / v 两个分支）。
        let mut surface = nurbs_surface();
        surface.degree_u = 0;
        assert_surface_error(
            Surface::Nurbs(surface.clone()),
            "nurbs.degree",
            "surfaces[1].degreeU",
        );
        let mut surface = nurbs_surface();
        surface.degree_v = 0;
        assert_surface_error(
            Surface::Nurbs(surface),
            "nurbs.degree",
            "surfaces[1].degreeU",
        );

        // 控制点数少于 degree + 1。
        let mut surface = nurbs_surface();
        surface.degree_u = 3;
        surface.knots_u = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0];
        assert_surface_error(Surface::Nurbs(surface), "nurbs.degree", "surfaces[1]");

        let mut surface = nurbs_surface();
        surface.degree_v = 3;
        surface.knots_v = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0];
        assert_surface_error(Surface::Nurbs(surface), "nurbs.degree", "surfaces[1]");

        // 结点数不匹配。
        let mut surface = nurbs_surface();
        surface.knots_u.pop();
        assert_surface_error(
            Surface::Nurbs(surface),
            crate::codes::NURBS_KNOT_COUNT,
            "surfaces[1].knotsU",
        );
        let mut surface = nurbs_surface();
        surface.knots_v.pop();
        assert_surface_error(
            Surface::Nurbs(surface),
            crate::codes::NURBS_KNOT_COUNT,
            "surfaces[1].knotsV",
        );

        // 结点非有限 / 不单调。
        let mut surface = nurbs_surface();
        surface.knots_u[1] = f64::NAN;
        assert_surface_error(
            Surface::Nurbs(surface),
            crate::codes::VALUE_NON_FINITE,
            "surfaces[1].knotsU[1]",
        );
        let mut surface = nurbs_surface();
        surface.knots_v = vec![0.0, 2.0, 1.0, 1.0];
        assert_surface_error(
            Surface::Nurbs(surface),
            "nurbs.knot-order",
            "surfaces[1].knotsV[1]",
        );

        // 有理曲面权重网格形状 / 数值。
        let mut surface = nurbs_surface();
        surface.rational = true;
        surface.weights = vec![vec![1.0]];
        assert_surface_error(
            Surface::Nurbs(surface),
            crate::codes::NURBS_WEIGHTS,
            "surfaces[1].weights",
        );
        let mut surface = nurbs_surface();
        surface.rational = true;
        surface.weights = vec![vec![1.0, 1.0], vec![1.0, -1.0]];
        assert_surface_error(
            Surface::Nurbs(surface),
            crate::codes::NURBS_WEIGHTS,
            "surfaces[1].weights[1][1]",
        );

        // 非有理曲面带权重。
        let mut surface = nurbs_surface();
        surface.rational = false;
        surface.weights = vec![vec![1.0, 1.0], vec![1.0, 1.0]];
        assert_surface_error(
            Surface::Nurbs(surface),
            "nurbs.weights-unexpected",
            "surfaces[1].weights",
        );

        // 合法有理曲面用于确认上面的失败不是校验器过严。
        let mut surface = nurbs_surface();
        surface.rational = true;
        surface.weights = vec![vec![1.0, 1.0], vec![1.0, 1.0]];
        let mut brep = square_brep();
        brep.surfaces.push(Surface::Nurbs(surface));
        assert_eq!(brep.validate(), Ok(()));
    }

    fn mixed_corruption_for_order() -> Brep {
        let mut brep = square_brep_with_topology();
        brep.tolerance = 0.0;
        brep.surfaces[0] = Surface::Plane(PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::ZERO,
            x_axis: Vec3::X,
        });
        brep.curves[0] = line(Point3::ORIGIN, Point3::ORIGIN);
        brep.trims[0].curve_2d = Some(99);
        brep.loops[0].kind = LoopKind::Inner;
        brep.faces[0].surface = 99;
        brep.edges[0].vertex_start = Some(99);
        brep.vertices[0].tolerance = 0.0;
        brep.shells[0].closed = true;
        brep.ensure_face_attributes();
        brep.face_attributes.push(Default::default());
        brep.trims[0].start = Some(Point3::new(0.5, 0.5, 0.0));
        brep
    }

    fn signatures(errors: &ValidationErrors) -> Vec<(String, String)> {
        errors
            .as_slice()
            .iter()
            .map(|error| (error.code.clone(), error.path.clone()))
            .collect()
    }

    fn sorted_signatures(errors: &ValidationErrors) -> Vec<(String, String)> {
        let mut signatures = signatures(errors);
        signatures.sort();
        signatures
    }

    /// 三个类别入口的并集必须与全量校验逐条一致（忽略顺序）。
    #[test]
    fn category_entries_partition_brep_errors() {
        let mut flags_only = square_brep_with_topology();
        flags_only.flags.closed = true;
        let mut geometry_only = square_brep_with_topology();
        geometry_only.tolerance = -1.0;
        let mut topology_only = square_brep_with_topology();
        topology_only.loops[0].trims.remove(0);
        let mut shells_only = closed_box_brep();
        shells_only.faces[2].reversed = true;
        let fixtures = [
            square_brep(),
            square_brep_with_topology(),
            closed_box_brep(),
            mixed_corruption_for_order(),
            flags_only,
            geometry_only,
            topology_only,
            shells_only,
        ];
        for brep in fixtures {
            let mut union = Vec::new();
            for outcome in [
                validate_geometry(&brep),
                validate_topology(&brep),
                validate_shells_and_flags(&brep),
            ] {
                if let Err(errors) = outcome {
                    union.extend(errors.into_vec());
                }
            }
            let union = ValidationErrors::new(union);
            match brep.validate() {
                Ok(()) => assert!(union.is_empty(), "全量通过但类别报错：{union}"),
                Err(all) => assert_eq!(
                    sorted_signatures(&union),
                    sorted_signatures(&all),
                    "类别并集与全量错误不一致"
                ),
            }
        }
    }

    /// 全量校验的错误顺序在拆分后必须逐位不变（基线取自拆分前实测）。
    #[test]
    fn validate_brep_preserves_error_order_after_split() {
        let expected = [
            ("tolerance.non-positive", "tolerance"),
            ("vector.zero-length", "surfaces[0].normal"),
            ("curve.degenerate", "curves[0]"),
            (crate::codes::INDEX_OUT_OF_RANGE, "trims[0].curve2d"),
            (crate::codes::INDEX_OUT_OF_RANGE, "faces[0].surface"),
            ("face.outer-loop-count", "faces[0].loops"),
            (crate::codes::INDEX_OUT_OF_RANGE, "edges[0].vertexStart"),
            ("tolerance.non-positive", "vertices[0].tolerance"),
            ("shell.edge-use-count", "shells[0]"),
            ("shell.edge-use-count", "shells[0]"),
            ("shell.edge-use-count", "shells[0]"),
            ("shell.edge-use-count", "shells[0]"),
            ("flags.closed-mismatch", "flags.closed"),
            ("face-attributes.count", "faceAttributes"),
            ("loop.not-closed", "faces[0].loops[0].trims[3]"),
        ];
        let expected: Vec<(String, String)> = expected
            .into_iter()
            .map(|(code, path)| (code.to_string(), path.to_string()))
            .collect();
        let actual = signatures(&mixed_corruption_for_order().validate().unwrap_err());
        assert_eq!(actual, expected);
    }

    #[test]
    fn geometry_entry_covers_surfaces_and_curves_only() {
        let mut brep = square_brep();
        brep.surfaces[0] = Surface::Plane(PlaneSurface {
            origin: Point3::ORIGIN,
            normal: Vec3::ZERO,
            x_axis: Vec3::X,
        });
        let errors = validate_geometry(&brep).unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "vector.zero-length" && error.path == "surfaces[0].normal"));
        assert!(validate_topology(&brep).is_ok());
        assert!(validate_shells_and_flags(&brep).is_ok());
    }

    #[test]
    fn topology_entry_covers_trim_indices_and_loop_closure() {
        // trim 的 curve3d 越界（G-2 破坏案例 2）。
        let mut brep = square_brep();
        brep.trims[0].curve_3d = Some(9999);
        let errors = validate_topology(&brep).unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == crate::codes::INDEX_OUT_OF_RANGE
                && error.path == "trims[0].curve3d"));
        assert!(validate_geometry(&brep).is_ok());
        assert!(validate_shells_and_flags(&brep).is_ok());

        // 移除环上一条 trim（环不闭合，G-2 破坏案例 1）。
        let mut brep = square_brep();
        brep.loops[0].trims.remove(1);
        let errors = validate_topology(&brep).unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "loop.not-closed"));
        assert!(validate_geometry(&brep).is_ok());
        assert!(validate_shells_and_flags(&brep).is_ok());
    }

    #[test]
    fn topology_entry_ignores_shells_and_flags() {
        // R2/R1 之前的手建 fixture：flags 不自洽但拓扑合法。
        let mut brep = square_brep_with_topology();
        brep.flags.closed = true;
        assert!(validate_topology(&brep).is_ok());
        assert!(validate_shells_and_flags(&brep).is_err());
    }

    #[test]
    fn face_topology_checks_only_the_requested_face() {
        // trim 0 属于 face 0：只坏它时，面级校验只让 face 0 失败。
        let mut brep = closed_box_brep();
        brep.trims[0].curve_3d = Some(9999);
        let errors = validate_face_topology(&brep, 0).unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == crate::codes::INDEX_OUT_OF_RANGE
                && error.path == "trims[0].curve3d"));
        assert!(validate_face_topology(&brep, 1).is_ok());
        assert!(validate_topology(&brep).is_err());

        // 面索引越界。
        let errors = validate_face_topology(&brep, 99).unwrap_err();
        assert!(errors.as_slice().iter().any(|error| error.code
            == crate::codes::INDEX_OUT_OF_RANGE
            && error.path == "faces[99]"));
    }

    #[test]
    fn face_topology_skips_closure_and_global_checks() {
        let mut brep = closed_box_brep();
        brep.loops[0].trims.remove(0);
        // 面级入口只看引用，不看环闭合/壳一致性（这是它与 validate_topology 的分工）。
        assert!(validate_face_topology(&brep, 0).is_ok());
        assert!(validate_topology(&brep).is_err());
        assert!(validate_shells_and_flags(&brep).is_err());
    }

    #[test]
    fn closed_shell_topology_reports_edge_incidence_only() {
        assert!(validate_closed_shell_topology(&closed_box_brep()).is_ok());
        // 删一条 trim 后边使用次数被破坏；该入口只报关联类错误。
        let mut brep = closed_box_brep();
        brep.loops[0].trims.remove(0);
        let errors = validate_closed_shell_topology(&brep).unwrap_err();
        assert!(
            errors
                .as_slice()
                .iter()
                .all(|error| error.code == "shell.edge-use-count"
                    || error.code == "shell.orientation")
        );
        assert!(errors
            .as_slice()
            .iter()
            .any(|error| error.code == "shell.edge-use-count"));
        // 开放壳 fixture 不受 R1 约束。
        assert!(validate_closed_shell_topology(&square_brep_with_topology()).is_ok());
    }

    #[test]
    fn shells_entry_covers_r1_orientation_only() {
        let mut brep = closed_box_brep();
        brep.faces[2].reversed = true;
        let errors = validate_shells_and_flags(&brep).unwrap_err();
        assert!(errors
            .as_slice()
            .iter()
            .all(|error| error.code == "shell.orientation" && error.path == "shells[0]"));
        assert_eq!(errors.len(), 4);
        assert!(validate_geometry(&brep).is_ok());
        assert!(validate_topology(&brep).is_ok());
    }
}
