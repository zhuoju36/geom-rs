//! 射线求交（raycast）：B-Rep 面的最近命中、参数距离与面序号。
//!
//! ## 契约口径
//!
//! - **`face`（faceId）是 0 基 B-Rep 面序号**，即 [`Brep::faces`] 的下标，
//!   与三角化 `faceOfTriangle` / `faceCount` 的“面序号”同口径；
//! - **`distance` 沿射线方向、以模型单位计**：内部先把 `direction` 归一化，
//!   所以 `distance` 是米（欧氏距离），`point = origin + normalize(direction) *
//!   distance`，与 bio `rayTriangleIntersection` 的口径一致。`direction`
//!   不必归一化；只有 `distance > 0`（射线前方）的命中参与最近点比较；
//! - **`normal` 是命中处面法线，未定向**：可能朝内、也可能与射线同向。本实现
//!   不做背面剔除，也不按 `face.reversed` 翻转法线；
//! - **零方向向量是参数错误**，返回 [`RaycastError::DegenerateRay`]，不是“没命中”
//!   （`Ok(None)`）。
//!
//! ## 平面精确 / 非平面近似的边界
//!
//! 这是本模块最重要的精度约定：
//!
//! - **平面面（`Surface::Plane`）用解析求交**：射线 × 平面 → 唯一交点，再用
//!   [`face_uv_loops`] 把面环采样成 UV 多边形、用 [`point_in_polygon`] 判断交点
//!   是否落在该面的 trim 边界内。平面类模型（`box_solid` 等）的命中点与
//!   `distance` 没有三角化误差，只受浮点运算与 trim 采样容差影响；
//! - **非平面面（NURBS / 圆柱 / 圆锥 / 球 / 圆环 / 旋转面 / 拉伸面）用三角化近似**：
//!   对每张面用 [`geom_mesh::tessellate`] 按弦高容差 `deflection` 三角化，再做
//!   ray-triangle 求交，`face` 取面序号，`normal` 取命中三角形的几何法线。
//!   **这是近似求交**：真正命中点与三角形表面的偏差上界由弦高容差
//!   [`RaycastOptions::deflection`] 决定（三角形是曲面的内接平面片，命中点
//!   会落在曲面**内侧**，法向也随之有 O(deflection / 曲率半径) 的偏差）；
//!   默认弦高是模型包围盒对角线的 `1e-3`。需要更紧的误差时显式传更小的
//!   `deflection`，代价是三角形数与建场景时间上升。**不要把非平面路径当精确
//!   求交使用**。
//!
//! ## 加速结构
//!
//! [`RaycastScene`] 在构造时预计算每张面的解析/三角化数据与 AABB；查询时先做
//! 面级 AABB 剪枝，再对三角形做逐三角形 AABB 剪枝。`raycast_brep` 是“一次性”
//! 便捷入口，每次调用都会重新建场景（重新三角化）；同一 Brep 上反复投射射线
//! 应复用 [`RaycastScene`]。1 万三角面量级模型的单次查询远低于 10 ms
//! （见 `tests/raycast.rs` 的 `raycast_scene_is_fast`）。
//!
//! ## 已知限制
//!
//! - **只有 `Surface::Plane` 走解析路径**：平面型 NURBS、平面型拉伸/旋转面
//!   仍按非平面路径三角化近似（它们的曲面类型不是 `Plane`）；
//! - 非平面命中距离/法线只有三角化精度（见上）；NURBS 面同样走三角化路径；
//! - trim 边界判断用 UV 多边形近似，pcurve 采样弦高容差与边界容差分别由
//!   [`RaycastOptions::chord_tolerance`] / [`RaycastOptions::boundary_tolerance`]
//!   控制；正好落在 trim 边界上的点按“命中”处理（含内环边界）；
//! - 三角化失败的面（缺 pcurve、耳切失败等）不会被伪造几何，记入
//!   [`RaycastScene::skipped_faces`]，这些面的射线会穿透（本模块没有把
//!   三角化失败升级为错误，以保持 `Result` 只承载参数错误）；
//! - 目前没有做 BVH/网格分桶，只做两级 AABB；10 万级三角面以上建议再加 BVH。

use std::collections::HashMap;
use std::fmt;

use geom_core::brep::{Brep, Edge, Face, Loop, LoopKind, Trim, Vertex};
use geom_core::math::{Box3, Point3, Vec3};
use geom_core::surface::PlaneSurface;
use geom_core::{Curve, Surface};
use geom_mesh::{tessellate, TessellationOptions};

use crate::surface_edit::face_uv_loops;
use crate::uv::{distance_point_segment, point_in_polygon, Uv};

/// 射线与 B-Rep 的最近命中。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RayHit {
    /// 命中的 B-Rep 面序号（0 基，`brep.faces` 下标）。
    pub face: usize,
    /// 命中点（世界坐标）。
    pub point: Point3,
    /// 沿归一化射线的参数距离（模型单位，`> 0`）。
    ///
    /// `point = origin + normalize(direction) * distance`；传入未归一化的
    /// `direction` 时，`distance` 不是原始方向向量的倍数。
    pub distance: f64,
    /// 命中处面法线（单位向量，未定向；平面取曲面法线，三角化面取命中三角形法线）。
    pub normal: Option<Vec3>,
}

/// 射线求交错误。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RaycastError {
    /// 方向向量为零长度（或非有限），无法确定射线方向。
    ///
    /// 这是**参数错误**，不是“没命中”；无交会返回 `Ok(None)`。
    DegenerateRay,
}

impl fmt::Display for RaycastError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DegenerateRay => write!(
                formatter,
                "raycast.degenerate-ray: 射线方向向量长度为零或非有限"
            ),
        }
    }
}

impl std::error::Error for RaycastError {}

/// 射线求交选项。
///
/// 默认值面向“一般模型”：弦高取包围盒对角线的 `1e-3`，pcurve 采样与 UV
/// 边界容差取 Brep 容差。需要可重复的精度断言时显式给 `deflection`。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RaycastOptions {
    /// 非平面面三角化的弦高容差（模型单位）；`None` = `1e-3 × 包围盒对角线`。
    pub deflection: Option<f64>,
    /// 三角化相邻三角形法向夹角上限（弧度）；默认 `0.35`。
    pub angle: f64,
    /// 三角化三角形数上限；默认 `1_000_000`。只约束自适应细分，不删减基础三角形。
    pub max_triangles: usize,
    /// 平面面 trim pcurve 的采样弦高容差（参数平面单位）；
    /// `None` = `max(brep.tolerance, 1e-9 × 包围盒对角线)`。
    pub chord_tolerance: Option<f64>,
    /// 平面面 UV 边界判定容差（参数平面单位）；`None` = `chord_tolerance`
    /// 与 `brep.tolerance` 的较大者。落在容差内的点按 trim 边界（命中）处理。
    pub boundary_tolerance: Option<f64>,
}

impl Default for RaycastOptions {
    fn default() -> Self {
        Self {
            deflection: None,
            angle: 0.35,
            max_triangles: 1_000_000,
            chord_tolerance: None,
            boundary_tolerance: None,
        }
    }
}

/// 预计算好的射线求交场景。
///
/// 构造时按面预计算：平面面 → 解析平面 + UV trim 多边形；其它面 → 单面三角化
/// 网格 + 逐三角形 AABB。查询只做 AABB 剪枝与解析/三角形求交，不再三角化。
///
/// 同一 Brep 上反复投射射线应复用它；[`raycast_brep`] 是每次重建场景的便捷入口。
#[derive(Clone, Debug)]
pub struct RaycastScene {
    faces: Vec<SceneFace>,
    skipped_faces: Vec<usize>,
    boundary_tolerance: f64,
    triangle_count: usize,
}

impl RaycastScene {
    /// 用默认选项为整个 Brep 建立求交场景。
    pub fn new(brep: &Brep) -> Self {
        Self::with_options(brep, RaycastOptions::default())
    }

    /// 用显式选项为整个 Brep 建立求交场景。
    ///
    /// 平面面优先走解析路径；平面路径不可用（面环采样失败等）时回退到三角化。
    /// 所有路径都失败的面记入 [`Self::skipped_faces`]。
    pub fn with_options(brep: &Brep, options: RaycastOptions) -> Self {
        let scale = model_scale(brep);
        let chord_tolerance = options
            .chord_tolerance
            .filter(|value| value.is_finite() && *value > 0.0)
            .unwrap_or_else(|| brep.tolerance.max(1e-9 * scale));
        let boundary_tolerance = options
            .boundary_tolerance
            .filter(|value| value.is_finite() && *value > 0.0)
            .unwrap_or_else(|| chord_tolerance.max(brep.tolerance));
        let deflection = options
            .deflection
            .filter(|value| value.is_finite() && *value > 0.0)
            .unwrap_or_else(|| (1e-3 * scale).max(1e-12));
        let angle = if options.angle.is_finite() && options.angle > 0.0 {
            options.angle
        } else {
            0.35
        };
        let tessellation = TessellationOptions {
            deflection,
            angle,
            max_triangles: options.max_triangles.max(1),
            weld_tolerance: None,
        };

        let mut faces = Vec::with_capacity(brep.faces.len());
        let mut skipped_faces = Vec::new();
        let mut triangle_count = 0;
        for face_index in 0..brep.faces.len() {
            let is_plane = matches!(
                brep.faces
                    .get(face_index)
                    .and_then(|face| brep.surfaces.get(face.surface)),
                Some(Surface::Plane(_))
            );
            let scene_face = if is_plane {
                plane_face(brep, face_index, chord_tolerance)
                    .or_else(|| mesh_face(brep, face_index, tessellation))
            } else {
                mesh_face(brep, face_index, tessellation)
            };
            match scene_face {
                Some(face) => {
                    triangle_count += face.triangle_count();
                    faces.push(face);
                }
                None => skipped_faces.push(face_index),
            }
        }
        Self {
            faces,
            skipped_faces,
            boundary_tolerance,
            triangle_count,
        }
    }

    /// 投射射线并返回最近命中；无交返回 `Ok(None)`。
    ///
    /// `direction` 不必归一化；零方向（或非有限方向）返回
    /// [`RaycastError::DegenerateRay`]。
    pub fn raycast(&self, origin: Point3, direction: Vec3) -> Result<Option<RayHit>, RaycastError> {
        let unit = unit_direction(direction)?;
        let mut best: Option<RayHit> = None;
        for face in &self.faces {
            if !ray_hits_box(&face.bounds, origin, unit) {
                continue;
            }
            match &face.geometry {
                FaceGeometry::Plane(plane) => {
                    let Some((distance, point)) =
                        raycast_plane(plane, origin, unit, self.boundary_tolerance)
                    else {
                        continue;
                    };
                    if is_closer(&best, distance) {
                        best = Some(RayHit {
                            face: face.index,
                            point,
                            distance,
                            normal: Some(plane.normal),
                        });
                    }
                }
                FaceGeometry::Triangles(triangles) => {
                    for triangle in triangles {
                        if !ray_hits_box(&triangle.bounds, origin, unit) {
                            continue;
                        }
                        let Some(distance) = ray_triangle(origin, unit, triangle) else {
                            continue;
                        };
                        if is_closer(&best, distance) {
                            best = Some(RayHit {
                                face: face.index,
                                point: origin + unit * distance,
                                distance,
                                normal: Some(triangle.normal),
                            });
                        }
                    }
                }
            }
        }
        Ok(best)
    }

    /// 参与求交的三角化面三角形总数（平面面不计入；性能诊断用）。
    pub fn triangle_count(&self) -> usize {
        self.triangle_count
    }

    /// 无法构建求交几何、因而会被射线穿透的面序号（已排序）。
    pub fn skipped_faces(&self) -> &[usize] {
        &self.skipped_faces
    }
}

/// 一站式射线求交：为 `brep` 建临时场景后投射射线。
///
/// 这是便捷入口，**每次调用都会重新三角化非平面面**；同一 Brep 上多次求交
/// 应复用 [`RaycastScene`]。
///
/// 语义见模块文档：平面精确、非平面按弦高容差三角化近似、零方向返回
/// [`RaycastError::DegenerateRay`]。
pub fn raycast_brep(
    brep: &Brep,
    origin: Point3,
    direction: Vec3,
) -> Result<Option<RayHit>, RaycastError> {
    // 先校验方向：零方向时不应该白做一次三角化。
    unit_direction(direction)?;
    RaycastScene::new(brep).raycast(origin, direction)
}

/// 带选项的一站式射线求交。
pub fn raycast_brep_with_options(
    brep: &Brep,
    origin: Point3,
    direction: Vec3,
    options: RaycastOptions,
) -> Result<Option<RayHit>, RaycastError> {
    unit_direction(direction)?;
    RaycastScene::with_options(brep, options).raycast(origin, direction)
}

/* ───────────────────────── 场景数据 ───────────────────────── */

#[derive(Clone, Debug)]
struct SceneFace {
    /// 原始 `brep.faces` 下标；场景里可能跳过失败面，不能拿 `Vec` 下标当 faceId。
    index: usize,
    bounds: Box3,
    geometry: FaceGeometry,
}

impl SceneFace {
    fn triangle_count(&self) -> usize {
        match &self.geometry {
            FaceGeometry::Plane(_) => 0,
            FaceGeometry::Triangles(triangles) => triangles.len(),
        }
    }
}

#[derive(Clone, Debug)]
enum FaceGeometry {
    Plane(PlaneFace),
    Triangles(Vec<SceneTriangle>),
}

#[derive(Clone, Debug)]
struct PlaneFace {
    origin: Point3,
    normal: Vec3,
    x_axis: Vec3,
    y_axis: Vec3,
    x_axis_length_squared: f64,
    y_axis_length_squared: f64,
    loops: Vec<(LoopKind, Vec<Uv>)>,
}

#[derive(Clone, Debug)]
struct SceneTriangle {
    a: Point3,
    b: Point3,
    c: Point3,
    normal: Vec3,
    bounds: Box3,
}

/// 平面面：解析平面 + UV trim 多边形；失败返回 `None`（调用方回退三角化）。
fn plane_face(brep: &Brep, face_index: usize, chord_tolerance: f64) -> Option<SceneFace> {
    let face = brep.faces.get(face_index)?;
    let Surface::Plane(plane) = brep.surfaces.get(face.surface)? else {
        return None;
    };
    let plane = PlaneFace::new(plane)?;
    let loops = face_uv_loops(brep, face_index, chord_tolerance).ok()?;
    if loops.is_empty() {
        return None;
    }
    let mut uv_loops: Vec<(LoopKind, Vec<Uv>)> = Vec::with_capacity(loops.len());
    let mut bounds: Option<Box3> = None;
    for uv_loop in loops {
        // 少于 3 点的环无法构成面积；宁可回退三角化，也不静默丢洞。
        if uv_loop.points.len() < 3 {
            return None;
        }
        for uv in &uv_loop.points {
            let point = plane.origin + plane.x_axis * uv[0] + plane.y_axis * uv[1];
            if !point.is_finite() {
                return None;
            }
            bounds = Some(match bounds {
                Some(bounds) => bounds.union_point(point),
                None => Box3::new(point, point),
            });
        }
        uv_loops.push((uv_loop.kind, uv_loop.points));
    }
    if !uv_loops.iter().any(|(kind, _)| *kind == LoopKind::Outer) {
        return None;
    }
    Some(SceneFace {
        index: face_index,
        bounds: bounds?,
        geometry: FaceGeometry::Plane(PlaneFace {
            loops: uv_loops,
            ..plane
        }),
    })
}

impl PlaneFace {
    fn new(plane: &PlaneSurface) -> Option<Self> {
        let normal = plane.normal.normalized()?;
        let x_axis = plane.x_axis;
        let x_axis_length_squared = x_axis.length_squared();
        if x_axis_length_squared <= 0.0 || !x_axis_length_squared.is_finite() {
            return None;
        }
        // 与 `PlaneSurface::point_at` / `plane_uv` 同口径：UV 的 y 轴用**原始**
        // `normal × x_axis`（normal 未归一化时与单位法向叉乘的结果差一个缩放，
        // 会让 v 参数整体偏移），解析求交另用归一化法线。
        let y_axis = plane.normal.cross(x_axis);
        let y_axis_length_squared = y_axis.length_squared();
        if y_axis_length_squared <= 0.0 || !y_axis_length_squared.is_finite() {
            return None;
        }
        Some(Self {
            origin: plane.origin,
            normal,
            x_axis,
            y_axis,
            x_axis_length_squared,
            y_axis_length_squared,
            loops: Vec::new(),
        })
    }
}

/// 单面三角化：把一张面从 Brep 里摘出来单独三角化，保证 `face` 序号不串面。
///
/// 不能对整个 Brep 三角化后按 `face_stats` 前缀和认领三角形：`tessellate` 的
/// 顶点焊接与 T 接缝缝合会增删/重排三角形，外部无法稳定还原 triangle → face。
fn mesh_face(brep: &Brep, face_index: usize, options: TessellationOptions) -> Option<SceneFace> {
    let single = single_face_brep(brep, face_index)?;
    let result = tessellate(&single, options);
    let mesh = result.mesh;
    if mesh.indices.is_empty() {
        return None;
    }
    let mut triangles = Vec::with_capacity(mesh.indices.len());
    let mut bounds: Option<Box3> = None;
    for indices in &mesh.indices {
        let a = *mesh.positions.get(indices[0] as usize)?;
        let b = *mesh.positions.get(indices[1] as usize)?;
        let c = *mesh.positions.get(indices[2] as usize)?;
        let Some(normal) = (b - a).cross(c - a).normalized() else {
            continue;
        };
        let triangle_bounds = Box3::new(a, b).union_point(c);
        bounds = Some(match bounds {
            Some(bounds) => bounds.union(triangle_bounds),
            None => triangle_bounds,
        });
        triangles.push(SceneTriangle {
            a,
            b,
            c,
            normal,
            bounds: triangle_bounds,
        });
    }
    if triangles.is_empty() {
        return None;
    }
    Some(SceneFace {
        index: face_index,
        bounds: bounds?,
        geometry: FaceGeometry::Triangles(triangles),
    })
}

/// 把一张面复制成一个只含该面的临时 Brep（索引重映射，不复制无关表项）。
fn single_face_brep(source: &Brep, face_index: usize) -> Option<Brep> {
    let face = source.faces.get(face_index)?;
    let surface = source.surfaces.get(face.surface)?.clone();
    let mut builder = SingleFaceBuilder::new(source);
    builder.mini.surfaces.push(surface);

    let mut face_loops = Vec::with_capacity(face.loops.len());
    for loop_index in &face.loops {
        let source_loop = source.loops.get(*loop_index)?;
        let mut loop_ = Loop {
            kind: source_loop.kind,
            trims: Vec::with_capacity(source_loop.trims.len()),
        };
        for trim_index in &source_loop.trims {
            let source_trim = source.trims.get(*trim_index)?;
            let trim = Trim {
                curve_2d: builder.curve(source_trim.curve_2d)?,
                curve_3d: builder.curve(source_trim.curve_3d)?,
                edge: match source_trim.edge {
                    Some(edge) => Some(builder.edge(edge)?),
                    None => None,
                },
                reversed: source_trim.reversed,
                tolerance: source_trim.tolerance,
                start: source_trim.start,
                end: source_trim.end,
            };
            let mapped_trim = builder.mini.trims.len();
            builder.mini.trims.push(trim);
            loop_.trims.push(mapped_trim);
        }
        let loop_index = builder.mini.loops.len();
        builder.mini.loops.push(loop_);
        face_loops.push(loop_index);
    }
    builder.mini.faces.push(Face {
        surface: 0,
        loops: face_loops,
        reversed: face.reversed,
    });
    Some(builder.mini)
}

/// 单面 Brep 的索引重映射器：只复制该面引用的曲线/边/顶点。
struct SingleFaceBuilder<'a> {
    source: &'a Brep,
    mini: Brep,
    curves: HashMap<usize, usize>,
    edges: HashMap<usize, usize>,
    vertices: HashMap<usize, usize>,
}

impl<'a> SingleFaceBuilder<'a> {
    fn new(source: &'a Brep) -> Self {
        let mut mini = Brep::new(source.tolerance);
        mini.flags = source.flags;
        Self {
            source,
            mini,
            curves: HashMap::new(),
            edges: HashMap::new(),
            vertices: HashMap::new(),
        }
    }

    fn curve(&mut self, index: Option<usize>) -> Option<Option<usize>> {
        let Some(index) = index else {
            return Some(None);
        };
        if let Some(mapped) = self.curves.get(&index) {
            return Some(Some(*mapped));
        }
        let curve: Curve = self.source.curves.get(index)?.clone();
        let mapped = self.mini.curves.len();
        self.mini.curves.push(curve);
        self.curves.insert(index, mapped);
        Some(Some(mapped))
    }

    fn vertex(&mut self, index: Option<usize>) -> Option<Option<usize>> {
        let Some(index) = index else {
            return Some(None);
        };
        if let Some(mapped) = self.vertices.get(&index) {
            return Some(Some(*mapped));
        }
        let vertex: Vertex = self.source.vertices.get(index)?.clone();
        let mapped = self.mini.vertices.len();
        self.mini.vertices.push(vertex);
        self.vertices.insert(index, mapped);
        Some(Some(mapped))
    }

    fn edge(&mut self, index: usize) -> Option<usize> {
        if let Some(mapped) = self.edges.get(&index) {
            return Some(*mapped);
        }
        let edge: Edge = self.source.edges.get(index)?.clone();
        let mut mapped_edge = edge.clone();
        mapped_edge.curve = self.curve(Some(edge.curve))??;
        mapped_edge.vertex_start = self.vertex(edge.vertex_start)?;
        mapped_edge.vertex_end = self.vertex(edge.vertex_end)?;
        let mapped = self.mini.edges.len();
        self.mini.edges.push(mapped_edge);
        self.edges.insert(index, mapped);
        Some(mapped)
    }
}

/* ───────────────────────── 求交数学 ───────────────────────── */

/// 方向归一化；零长度或非有限 → [`RaycastError::DegenerateRay`]。
fn unit_direction(direction: Vec3) -> Result<Vec3, RaycastError> {
    if !direction.is_finite() {
        return Err(RaycastError::DegenerateRay);
    }
    direction.normalized().ok_or(RaycastError::DegenerateRay)
}

fn is_closer(best: &Option<RayHit>, distance: f64) -> bool {
    match best {
        Some(best) => distance < best.distance,
        None => true,
    }
}

/// 射线 × 平面：返回沿单位方向的参数距离与交点（`distance > 0`）。
fn raycast_plane(
    plane: &PlaneFace,
    origin: Point3,
    direction: Vec3,
    boundary_tolerance: f64,
) -> Option<(f64, Point3)> {
    let denominator = direction.dot(plane.normal);
    // 与平面平行（方向在平面内）：无唯一交点。
    if !denominator.is_finite() || denominator.abs() <= PARALLEL_EPSILON {
        return None;
    }
    let distance = (plane.origin - origin).dot(plane.normal) / denominator;
    if distance <= 0.0 || !distance.is_finite() {
        return None;
    }
    let point = origin + direction * distance;
    if !point.is_finite() {
        return None;
    }
    let offset = point - plane.origin;
    let u = offset.dot(plane.x_axis) / plane.x_axis_length_squared;
    let v = offset.dot(plane.y_axis) / plane.y_axis_length_squared;
    if !plane_contains(&plane.loops, [u, v], boundary_tolerance) {
        return None;
    }
    Some((distance, point))
}

/// UV 点相对面 trim 环的位置。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum UvContainment {
    Inside,
    Boundary,
    Outside,
}

fn classify_uv_point(point: Uv, polygon: &[Uv], tolerance: f64) -> UvContainment {
    if polygon.len() < 3 {
        return UvContainment::Outside;
    }
    let mut minimum = f64::INFINITY;
    for index in 0..polygon.len() {
        let next = (index + 1) % polygon.len();
        let distance = distance_point_segment(point, polygon[index], polygon[next]);
        if distance < minimum {
            minimum = distance;
        }
    }
    if minimum <= tolerance {
        return UvContainment::Boundary;
    }
    if point_in_polygon(point, polygon) {
        UvContainment::Inside
    } else {
        UvContainment::Outside
    }
}

/// 交点是否落在面的 trim 区域内：在 outer 环内（含边界）且不在内环内部。
///
/// 内环边界上的点算作面的 trim 边界（按命中处理），只有严格落在洞内部才排除。
fn plane_contains(loops: &[(LoopKind, Vec<Uv>)], point: Uv, tolerance: f64) -> bool {
    let mut inside_outer = false;
    let mut inside_inner = false;
    for (kind, polygon) in loops {
        match (classify_uv_point(point, polygon, tolerance), *kind) {
            (UvContainment::Outside, _) => {}
            (UvContainment::Boundary, LoopKind::Outer) => inside_outer = true,
            (UvContainment::Boundary, LoopKind::Inner) => {}
            (UvContainment::Inside, LoopKind::Outer) => inside_outer = true,
            (UvContainment::Inside, LoopKind::Inner) => inside_inner = true,
        }
    }
    inside_outer && !inside_inner
}

/// 射线 × 三角形（Möller–Trumbore，双面，不做背面剔除）。
fn ray_triangle(origin: Point3, direction: Vec3, triangle: &SceneTriangle) -> Option<f64> {
    let edge1 = triangle.b - triangle.a;
    let edge2 = triangle.c - triangle.a;
    let pvec = direction.cross(edge2);
    let determinant = edge1.dot(pvec);
    let scale = edge1.length() * edge2.length();
    if scale <= 0.0 || !determinant.is_finite() {
        return None;
    }
    // 相对阈值：绝对阈值会让很小但合法的三角形被误判为退化。
    if determinant.abs() <= TRIANGLE_DETERMINANT_EPSILON * scale {
        return None;
    }
    let inverse = 1.0 / determinant;
    let tvec = origin - triangle.a;
    let u = tvec.dot(pvec) * inverse;
    if u < -BARYCENTRIC_EPSILON || u > 1.0 + BARYCENTRIC_EPSILON {
        return None;
    }
    let qvec = tvec.cross(edge1);
    let v = direction.dot(qvec) * inverse;
    if v < -BARYCENTRIC_EPSILON || u + v > 1.0 + BARYCENTRIC_EPSILON {
        return None;
    }
    let distance = edge2.dot(qvec) * inverse;
    if distance <= 0.0 || !distance.is_finite() {
        return None;
    }
    Some(distance)
}

/// 射线 × AABB（slab 法）；`tmin` 从 0 开始，只关心射线前方。
fn ray_hits_box(bounds: &Box3, origin: Point3, direction: Vec3) -> bool {
    let mut minimum = 0.0_f64;
    let mut maximum = f64::INFINITY;
    let origins = [origin.x, origin.y, origin.z];
    let directions = [direction.x, direction.y, direction.z];
    let lower = [bounds.min.x, bounds.min.y, bounds.min.z];
    let upper = [bounds.max.x, bounds.max.y, bounds.max.z];
    for axis in 0..3 {
        let origin_axis = origins[axis];
        let direction_axis = directions[axis];
        if direction_axis.abs() <= SLAB_EPSILON {
            if origin_axis < lower[axis] || origin_axis > upper[axis] {
                return false;
            }
            continue;
        }
        let first = (lower[axis] - origin_axis) / direction_axis;
        let second = (upper[axis] - origin_axis) / direction_axis;
        let (near, far) = if first <= second {
            (first, second)
        } else {
            (second, first)
        };
        if near > minimum {
            minimum = near;
        }
        if far < maximum {
            maximum = far;
        }
        if minimum > maximum {
            return false;
        }
    }
    maximum >= 0.0
}

/// 模型尺度（包围盒对角线）；无有效包围盒时退化为 1。
fn model_scale(brep: &Brep) -> f64 {
    let bounds = crate::brep_bounds(brep);
    let diagonal = bounds.size().length();
    if diagonal.is_finite() && diagonal > 0.0 {
        diagonal
    } else {
        1.0
    }
}

/// 与平面平行的判定阈值（单位方向 · 单位法向）。
const PARALLEL_EPSILON: f64 = 1e-12;
/// 三角形行列式的相对阈值（`|det| <= eps * |e1| |e2|` 视为平行/退化）。
const TRIANGLE_DETERMINANT_EPSILON: f64 = 1e-14;
/// 重心坐标容差：允许浮点误差命中共享边/顶点。
const BARYCENTRIC_EPSILON: f64 = 1e-12;
/// slab 法里方向分量的“视为 0”阈值。
const SLAB_EPSILON: f64 = 1e-15;
