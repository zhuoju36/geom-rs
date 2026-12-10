//! 曲面/形状 op 的通用构造与采样辅助（`geom-sidecar --model` 的 `surface.*` /
//! `shape.*` 族使用）。
//!
//! 这里的三个能力都不依赖 sidecar 的会话状态，属于对 `Brep` 的通用几何操作：
//!
//! - [`planar_face_from_polygon`]：共面多边形 → 单面 `Brep`（一张平面 + 一个
//!   外环）。trim/join 的环构造复用了同一套 `build_loop_from_polygon`，因此
//!   产物的拓扑与 `geom-ops` 其它算子完全同构（可被 `face_area`/三角化直接
//!   消费）。
//! - [`edge_polyline`]：按 `Edge::domain` 采样一条拓扑边的 3D 折线（弦高自适应；
//!   无 `domain` 时按曲线自然域采样）。协议里的 `edges[]` 用它。
//! - [`edge_face_ids`] / [`seam_edge_count`]：一条边被哪些面使用、以及「同一张
//!   面内被两条 trim 使用」的接缝边数量（协议里的 `edges[].faceIds` 与
//!   `seamCount`）。
//!
//! 约定：多边形按顺序给点、**不重复首点**（重复首点会明确报错而不是静默丢弃）；
//! 相邻点重合、非相邻重复点、共线退化、自交都会报出可读错误码，绝不返回伪造
//! 拓扑。

use std::collections::HashMap;

use geom_core::brep::{Brep, Face, LoopKind};
use geom_core::curve::{Curve, PolylineCurve};
use geom_core::math::Point3;
use geom_core::surface::{PlaneSurface, Surface};
use geom_nurbs::evaluate_any;

use crate::construct::analyze_planar_profile;
use crate::curve::curve_domain;
use crate::error::{OpsError, OpsResult};
use crate::face::build_standalone_loop;
use crate::surface_edit::natural_domain_from_polygon;

/// 自适应参数细分的最大递归深度（`2^16` 段上限，防止病态容差下的爆炸）。
const SAMPLE_MAX_DEPTH: u32 = 16;

/// 共面多边形 → 单面 `Brep`（平面 + 一个外环 + 完整 edges/vertices）。
///
/// - `points` 按多边形走向排列，**不重复首点**（首尾重合显式报
///   `polygon.repeated-first`）；
/// - `tolerance` 是共面容差（模型单位）；传 `0` 或非有限数会被拒绝；
/// - 点数 < 3、任意两点重合、点共线（围不出面积）、自交、非共面都会返回
///   `polygon.*` / `profile.*` 错误。
///
/// 返回的 Brep 满足 `topology_complete = true`，且已通过 `Brep::validate`。
pub fn planar_face_from_polygon(points: &[Point3], tolerance: f64) -> OpsResult<Brep> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(OpsError::new(
            "polygon.tolerance",
            format!("多边形建面容差必须是有限正数，实际为 {tolerance}"),
        ));
    }
    if points.len() < 3 {
        return Err(OpsError::new(
            "polygon.points",
            format!("多边形至少需要 3 个点，实际 {} 个", points.len()),
        ));
    }
    for (index, point) in points.iter().enumerate() {
        if !point.is_finite() {
            return Err(OpsError::new(
                "polygon.points",
                format!("多边形点 points[{index}] 必须是有限数"),
            ));
        }
    }
    let scale = coordinate_scale(points);
    let close_tolerance = scale * 1e-9;
    if points[0].distance_to(points[points.len() - 1]) <= close_tolerance {
        return Err(OpsError::new(
            "polygon.repeated-first",
            "闭合多边形不需要重复首点（首尾点重合）；内核会自动补闭合段",
        ));
    }
    for index in 0..points.len() {
        for other in (index + 1)..points.len() {
            if points[index].distance_to(points[other]) <= close_tolerance {
                return Err(OpsError::new(
                    "polygon.duplicate",
                    format!("多边形的点不能重复（points[{other}] 与 points[{index}] 重合）"),
                ));
            }
        }
    }

    let curve = Curve::Polyline(PolylineCurve {
        reversed: false,
        points: points.to_vec(),
        closed: true,
    });
    let profile = analyze_planar_profile(&curve, None, tolerance.max(scale * 1e-12))?;
    if !profile.closed {
        return Err(OpsError::new(
            "polygon.closed",
            "多边形首尾点不重合，无法按闭合轮廓建面",
        ));
    }
    if profile.uv.len() < 3 {
        return Err(OpsError::new(
            "polygon.degenerate",
            format!("多边形闭合去重后只有 {} 个顶点，无法建面", profile.uv.len()),
        ));
    }
    if profile.self_intersects {
        return Err(OpsError::new(
            "polygon.self-intersection",
            "多边形自交，无法生成合法的平面面",
        ));
    }
    if profile.signed_area.abs() <= scale * scale * 1e-12 {
        return Err(OpsError::new(
            "polygon.degenerate",
            "多边形围成的面积为零（退化轮廓），无法建面",
        ));
    }

    let surface = Surface::Plane(PlaneSurface {
        origin: profile.origin,
        normal: profile.normal,
        x_axis: profile.x_axis,
    });
    let mut brep = Brep::new(tolerance);
    brep.flags.topology_complete = true;
    let surface_index = brep.surfaces.len();
    brep.surfaces.push(surface.clone());
    let chord_tolerance = (scale * 1e-4).max(tolerance * 1e-3);
    let loop_index = build_standalone_loop(
        &mut brep,
        &surface,
        &profile.uv,
        LoopKind::Outer,
        chord_tolerance,
        tolerance,
    )?;
    let face_index = brep.faces.len();
    brep.faces.push(Face {
        surface: surface_index,
        loops: vec![loop_index],
        reversed: false,
    });
    let domain = natural_domain_from_polygon(&profile.uv).ok_or_else(|| {
        OpsError::new(
            "polygon.domain",
            "多边形投影到参数域后包围盒退化，无法确定自然域",
        )
    })?;
    brep.ensure_face_attributes();
    brep.face_attributes[face_index].natural_domain = Some(domain);
    brep.validate().map_err(|errors| {
        OpsError::new(
            "polygon.topology",
            format!("多边形建面结果未通过拓扑校验：{errors}"),
        )
    })?;
    Ok(brep)
}

/// 采样一条拓扑边的 3D 折线（自适应弦高）。
///
/// - `edge.domain` 为 `None`：按曲线自然参数域采样（折线/直线取精确顶点）；
/// - `edge.domain` 为 `Some([t0, t1])`：按边自身方向采样 `t0 → t1`（递减即
///   反向），端点用精确求值，内部点按 `chord_tolerance` 自适应细分；
/// - 曲线缺失/边索引越界/参数域退化返回 `edge.*` 错误码。
pub fn edge_polyline(
    brep: &Brep,
    edge_index: usize,
    chord_tolerance: f64,
) -> OpsResult<Vec<Point3>> {
    if !chord_tolerance.is_finite() || chord_tolerance <= 0.0 {
        return Err(OpsError::new(
            "edge.chord",
            format!("边采样弦高容差必须是有限正数，实际为 {chord_tolerance}"),
        ));
    }
    let edge = brep.edges.get(edge_index).ok_or_else(|| {
        OpsError::new(
            "edge.index",
            format!(
                "边索引 {edge_index} 越界（edges 表长度 {}）",
                brep.edges.len()
            ),
        )
    })?;
    let curve = brep.curves.get(edge.curve).ok_or_else(|| {
        OpsError::new(
            "edge.curve",
            format!("边 {edge_index} 的曲线索引 {} 越界", edge.curve),
        )
    })?;
    match (curve, edge.domain) {
        // 直线/折线的自然域采样就是精确顶点，不需要（也不该）过 NURBS 自适应
        // 细分：`adaptive_polyline` 在折线拐点处会因单侧切向不连续过度加密。
        (Curve::Line(line), None) => Ok(vec![line.start, line.end]),
        (Curve::Polyline(polyline), None) => Ok(polyline.effective_points()),
        (_, None) => {
            let domain = curve_domain(curve)?;
            sample_curve_range(curve, domain[0], domain[1], chord_tolerance)
        }
        (_, Some([start, end])) => sample_curve_range(curve, start, end, chord_tolerance),
    }
}

/// 一条边被哪些面使用（按 `faces` 表顺序，去重后升序）。
pub fn edge_face_ids(brep: &Brep, edge: usize) -> Vec<usize> {
    let mut faces = Vec::new();
    for (face_index, face) in brep.faces.iter().enumerate() {
        let used = face.loops.iter().any(|loop_index| {
            brep.loops.get(*loop_index).is_some_and(|loop_| {
                loop_.trims.iter().any(|trim_index| {
                    brep.trims
                        .get(*trim_index)
                        .is_some_and(|trim| trim.edge == Some(edge))
                })
            })
        });
        if used {
            faces.push(face_index);
        }
    }
    faces
}

/// 「同一张面内出现两次」的边数（协议 `seamCount`，检测值）。
///
/// 口径：对每张面统计其全部 trim 引用的 `edge`，出现次数**恰好为 2** 的边计
/// 一条；同一张面内出现 1 次（普通边界）或 3 次以上（异常拓扑）都不计。跨面
/// 共享边（每张面各出现 1 次）不是接缝，不计。
pub fn seam_edge_count(brep: &Brep) -> usize {
    let mut total = 0usize;
    for face in &brep.faces {
        let mut uses: HashMap<usize, usize> = HashMap::new();
        for loop_index in &face.loops {
            let Some(loop_) = brep.loops.get(*loop_index) else {
                continue;
            };
            for trim_index in &loop_.trims {
                let Some(trim) = brep.trims.get(*trim_index) else {
                    continue;
                };
                if let Some(edge) = trim.edge {
                    *uses.entry(edge).or_insert(0) += 1;
                }
            }
        }
        total += uses.values().filter(|count| **count == 2).count();
    }
    total
}

/* ───────────────────────── 内部工具 ───────────────────────── */

/// 坐标量级（最大分量绝对值，至少 1），用于相对容差。
fn coordinate_scale(points: &[Point3]) -> f64 {
    let mut scale = 1.0_f64;
    for point in points {
        for component in [point.x, point.y, point.z] {
            scale = scale.max(component.abs());
        }
    }
    scale
}

/// 按参数区间 `start → end` 采样曲线（端点精确，内部点弦高自适应）。
fn sample_curve_range(
    curve: &Curve,
    start: f64,
    end: f64,
    chord_tolerance: f64,
) -> OpsResult<Vec<Point3>> {
    if !start.is_finite() || !end.is_finite() {
        return Err(OpsError::new("edge.domain", "边参数域端点必须是有限数"));
    }
    if (end - start).abs() <= f64::EPSILON {
        return Err(OpsError::new(
            "edge.domain",
            format!("边参数域长度为零（start = end = {start}）"),
        ));
    }
    let first = evaluate_any(curve, start)?;
    let last = evaluate_any(curve, end)?;
    let mut points = vec![first];
    sample_parameter_segment(
        curve,
        start,
        end,
        first,
        last,
        chord_tolerance.max(1e-12),
        0,
        &mut points,
    )?;
    Ok(points)
}

#[allow(clippy::too_many_arguments)]
fn sample_parameter_segment(
    curve: &Curve,
    start: f64,
    end: f64,
    first: Point3,
    last: Point3,
    chord_tolerance: f64,
    depth: u32,
    out: &mut Vec<Point3>,
) -> OpsResult<()> {
    if depth >= SAMPLE_MAX_DEPTH {
        push_distinct(out, last);
        return Ok(());
    }
    let middle = (start + end) * 0.5;
    let middle_point = evaluate_any(curve, middle)?;
    if point_segment_distance(middle_point, first, last) <= chord_tolerance {
        push_distinct(out, last);
        return Ok(());
    }
    sample_parameter_segment(
        curve,
        start,
        middle,
        first,
        middle_point,
        chord_tolerance,
        depth + 1,
        out,
    )?;
    sample_parameter_segment(
        curve,
        middle,
        end,
        middle_point,
        last,
        chord_tolerance,
        depth + 1,
        out,
    )
}

/// 点到线段的最短距离（线段退化时退化为点到点距离）。
fn point_segment_distance(point: Point3, start: Point3, end: Point3) -> f64 {
    let direction = end - start;
    let length_squared = direction.length_squared();
    if length_squared <= f64::EPSILON {
        return point.distance_to(start);
    }
    let parameter = ((point - start).dot(direction) / length_squared).clamp(0.0, 1.0);
    point.distance_to(start + direction * parameter)
}

fn push_distinct(points: &mut Vec<Point3>, point: Point3) {
    let distinct = match points.last() {
        Some(last) => last.distance_to(point) > 0.0,
        None => true,
    };
    if distinct {
        points.push(point);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::construct::{extrude_surface, CONSTRUCT_TOLERANCE};
    use crate::surface_edit::face_area;
    use geom_core::math::Vec3;

    fn square(size: f64) -> Vec<Point3> {
        vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(size, 0.0, 0.0),
            Point3::new(size, size, 0.0),
            Point3::new(0.0, size, 0.0),
        ]
    }

    #[test]
    fn planar_face_from_polygon_builds_valid_single_face() {
        let brep = planar_face_from_polygon(&square(2.0), CONSTRUCT_TOLERANCE).unwrap();
        assert_eq!(brep.faces.len(), 1);
        assert_eq!(brep.loops.len(), 1);
        assert_eq!(brep.trims.len(), 4);
        assert_eq!(brep.edges.len(), 4);
        // 环构造按段追加顶点（与 trim/join 的输出同构）：4 段 → 8 个端点顶点。
        assert_eq!(brep.vertices.len(), 8);
        assert!(brep.flags.topology_complete);
        assert!(brep.validate().is_ok());
        let area = face_area(&brep, 0, CONSTRUCT_TOLERANCE).unwrap();
        assert!((area - 4.0).abs() <= 1e-12, "面积 {area} 应为 4");
        // 顶点必须精确落在输入多边形上（`brep_bounds` 对平面会按自然域采样，
        // 对裁剪面是松包围盒；这里直接用顶点验证紧包围）。
        let mut minimum = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut maximum = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for vertex in &brep.vertices {
            minimum = Point3::new(
                minimum.x.min(vertex.point.x),
                minimum.y.min(vertex.point.y),
                minimum.z.min(vertex.point.z),
            );
            maximum = Point3::new(
                maximum.x.max(vertex.point.x),
                maximum.y.max(vertex.point.y),
                maximum.z.max(vertex.point.z),
            );
        }
        for corner in square(2.0) {
            assert!(brep
                .vertices
                .iter()
                .any(|vertex| vertex.point.distance_to(corner) <= 1e-12));
        }
        assert!(minimum.distance_to(Point3::new(0.0, 0.0, 0.0)) <= 1e-12);
        assert!(maximum.distance_to(Point3::new(2.0, 2.0, 0.0)) <= 1e-12);
    }

    #[test]
    fn planar_face_from_polygon_works_off_origin_and_tilted() {
        // 倾斜平面上的正方形：y = z 平面（x 轴 (1,0,0)，另一个方向 (0,1,1)/√2）。
        let side = 2.0_f64.sqrt();
        let points = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, side, side),
            Point3::new(0.0, side, side),
        ];
        let brep = planar_face_from_polygon(&points, CONSTRUCT_TOLERANCE).unwrap();
        let area = face_area(&brep, 0, CONSTRUCT_TOLERANCE).unwrap();
        assert!((area - 2.0).abs() <= 1e-12, "面积 {area} 应为 2");
    }

    #[test]
    fn planar_face_from_polygon_rejects_invalid_polygons() {
        let non_coplanar = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.5),
            Point3::new(0.0, 1.0, 0.0),
        ];
        let error = planar_face_from_polygon(&non_coplanar, CONSTRUCT_TOLERANCE).unwrap_err();
        assert_eq!(error.code, "profile.non-planar");

        let repeated_first = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 0.0),
        ];
        let error = planar_face_from_polygon(&repeated_first, CONSTRUCT_TOLERANCE).unwrap_err();
        assert_eq!(error.code, "polygon.repeated-first");

        let too_few = vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)];
        let error = planar_face_from_polygon(&too_few, CONSTRUCT_TOLERANCE).unwrap_err();
        assert_eq!(error.code, "polygon.points");

        let collinear = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
        ];
        let error = planar_face_from_polygon(&collinear, CONSTRUCT_TOLERANCE).unwrap_err();
        assert_eq!(error.code, "profile.degenerate");
    }

    #[test]
    fn edge_polyline_samples_line_edges_and_spans() {
        let profile = Curve::Polyline(PolylineCurve {
            reversed: false,
            points: square(1.0),
            closed: true,
        });
        let surface = extrude_surface(&profile, Vec3::new(0.0, 0.0, 2.0)).unwrap();
        assert!(!surface.edges.is_empty());
        // edge 0 是闭合的 profile 边（一条闭合折线曲线）：保留闭合重复首点。
        let points = edge_polyline(&surface, 0, 1e-3).unwrap();
        assert_eq!(points.len(), 5, "闭合 profile 边应有 4+1 个点：{points:?}");
        assert!(points[0].distance_to(*points.last().unwrap()) <= 1e-15);
        let perimeter: f64 = points
            .windows(2)
            .map(|pair| pair[0].distance_to(pair[1]))
            .sum();
        assert!((perimeter - 4.0).abs() <= 1e-12, "周长 {perimeter} 应为 4");
    }

    #[test]
    fn edge_polyline_respects_reversed_domain() {
        let curve = Curve::Line(geom_core::curve::LineCurve {
            reversed: false,
            start: Point3::new(0.0, 0.0, 0.0),
            end: Point3::new(1.0, 0.0, 0.0),
        });
        let mut brep = Brep::new(1e-6);
        let curve_index = 0usize;
        brep.curves.push(curve);
        brep.edges.push(geom_core::brep::Edge {
            curve: curve_index,
            vertex_start: None,
            vertex_end: None,
            tolerance: 1e-6,
            domain: Some([1.0, 0.0]),
        });
        let points = edge_polyline(&brep, 0, 1e-3).unwrap();
        assert_eq!(points.len(), 2);
        assert!(points[0].distance_to(Point3::new(1.0, 0.0, 0.0)) <= 1e-15);
        assert!(points[1].distance_to(Point3::new(0.0, 0.0, 0.0)) <= 1e-15);
    }

    #[test]
    fn seam_and_face_use_counts_for_closed_extrusion() {
        let profile = Curve::Polyline(PolylineCurve {
            reversed: false,
            points: square(1.0),
            closed: true,
        });
        let surface = extrude_surface(&profile, Vec3::new(0.0, 0.0, 2.0)).unwrap();
        // 闭合截面拉伸：v 方向两条边界重合，共用 1 条 seam edge。
        assert_eq!(seam_edge_count(&surface), 1);
        // 每条边都只属于这张单面。
        for edge in 0..surface.edges.len() {
            assert_eq!(edge_face_ids(&surface, edge), vec![0]);
        }
        // 开放边界的平面面无接缝边。
        let planar = planar_face_from_polygon(&square(1.0), CONSTRUCT_TOLERANCE).unwrap();
        assert_eq!(seam_edge_count(&planar), 0);
        for edge in 0..planar.edges.len() {
            assert_eq!(edge_face_ids(&planar, edge), vec![0]);
        }
    }
}
