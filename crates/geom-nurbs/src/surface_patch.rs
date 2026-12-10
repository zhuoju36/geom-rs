//! 曲面 patch 分解与射线/包围盒粗筛（P4 射线×曲面复用）。
//!
//! 本模块把 `geom-nurbs` 内部已有的 Bezier patch 分解（M5.0 `ss_numeric`）与
//! `curve_surface::Bvh` 暴露成一个**只读粗筛接口**，供 `geom-ops` 的射线×曲面
//! 求交复用：
//!
//! - [`SurfacePatchSet::build`] / [`SurfacePatchSet::for_ray`] 把一张曲面拆成
//!   参数矩形 patch：NURBS 优先按结点精确拆成有理 Bezier patch（控制点凸包
//!   给出保守 AABB），旋转/拉伸曲面按工作参数域切网格（5×5 采样 + 半格边距）；
//! - [`SurfacePatchSet::query_ray`] 用 patch AABB BVH 做射线粗筛，返回可能被
//!   命中的 patch 下标；**不做精确求交**，精确化由调用方完成，结果 `analytic`
//!   也由调用方按曲面类型标记。
//!
//! 边界：
//! - patch 的 AABB 是**保守**包围盒，不保证最紧；
//! - 无界方向（拉伸 u、圆柱/圆锥 v、平面）需要 `hint`（例如射线搜索段）反推
//!   有限窗口；没有 hint 且曲面自身也没有有限参考盒时返回 `None`；
//! - 接口只给粗筛，不承诺 patch 数量、划分方式或 AABB 在版本间稳定。

use geom_core::math::{Point3, Vec3};
use geom_core::surface::Surface;

use crate::curve_surface::{Aabb, Bvh};
use crate::ss_numeric::{aabb_corners, hint_diagonal, patches_with_hint, reference_box};

/// 世界坐标包围盒（`min`/`max` 逐分量最小/最大）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SurfaceBounds {
    pub min: Point3,
    pub max: Point3,
}

impl SurfaceBounds {
    /// 由两个角点构造（不要求参数顺序）。
    pub fn from_points(first: Point3, second: Point3) -> Self {
        let mut min = first.to_array();
        let mut max = second.to_array();
        for axis in 0..3 {
            if min[axis] > max[axis] {
                std::mem::swap(&mut min[axis], &mut max[axis]);
            }
        }
        Self {
            min: Point3::from_array(min),
            max: Point3::from_array(max),
        }
    }

    /// 两个包围盒的并集。
    pub fn union(self, other: Self) -> Self {
        Self {
            min: Point3::new(
                self.min.x.min(other.min.x),
                self.min.y.min(other.min.y),
                self.min.z.min(other.min.z),
            ),
            max: Point3::new(
                self.max.x.max(other.max.x),
                self.max.y.max(other.max.y),
                self.max.z.max(other.max.z),
            ),
        }
    }

    fn to_aabb(self) -> Aabb {
        Aabb {
            min: self.min.to_array(),
            max: self.max.to_array(),
        }
    }

    fn from_aabb(bounds: Aabb) -> Self {
        Self {
            min: Point3::from_array(bounds.min),
            max: Point3::from_array(bounds.max),
        }
    }
}

/// 一个参数矩形 patch：参数域 + 保守世界 AABB + 参数中心。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SurfacePatch {
    /// u 参数区间 `[u0, u1]`。
    pub u: [f64; 2],
    /// v 参数区间 `[v0, v1]`。
    pub v: [f64; 2],
    /// 保守包围盒最小角点。
    pub min: Point3,
    /// 保守包围盒最大角点。
    pub max: Point3,
    /// 参数域中心 `(u, v)`（可作为数值迭代初值）。
    pub center_parameters: (f64, f64),
    /// AABB 三个方向跨度都 ≤ 1e-12（参数域退化成一个点）。
    pub degenerate: bool,
}

impl SurfacePatch {
    /// 保守 AABB 中心（世界坐标）。
    pub fn center(&self) -> Point3 {
        Point3::new(
            0.5 * (self.min.x + self.max.x),
            0.5 * (self.min.y + self.max.y),
            0.5 * (self.min.z + self.max.z),
        )
    }

    /// 保守 AABB 对角线长度。
    pub fn diagonal(&self) -> f64 {
        self.min.distance_to(self.max)
    }

    /// 参数 `(u, v)` 是否落在 patch 内（含边界，按区间长度的相对容差放宽）。
    pub fn contains_parameters(&self, u: f64, v: f64, relative_tolerance: f64) -> bool {
        let tolerance = relative_tolerance.max(0.0);
        let u_tolerance = (self.u[1] - self.u[0]).abs() * tolerance + 1e-12;
        let v_tolerance = (self.v[1] - self.v[0]).abs() * tolerance + 1e-12;
        u >= self.u[0] - u_tolerance
            && u <= self.u[1] + u_tolerance
            && v >= self.v[0] - v_tolerance
            && v <= self.v[1] + v_tolerance
    }
}

/// 一张曲面的 patch 集合 + patch AABB BVH。
///
/// 构造代价 O(patch 数)；同一曲面反复投射射线应复用本集合。
pub struct SurfacePatchSet {
    patches: Vec<SurfacePatch>,
    tree: Bvh,
}

impl SurfacePatchSet {
    /// 用调用方给的参考包围盒（无界方向的工作窗口）分解曲面。
    ///
    /// 返回 `None`：曲面自身没有有限参考盒、`hint` 又不足以建立窗口，或 patch
    /// 分解失败。空 patch 集也返回 `None`。
    pub fn build(
        surface: &Surface,
        hint: Option<SurfaceBounds>,
        max_patches: usize,
    ) -> Option<Self> {
        let hint = hint.map(SurfaceBounds::to_aabb);
        let raw = patches_with_hint(surface, hint, max_patches)?;
        if raw.is_empty() {
            return None;
        }
        let boxes: Vec<Aabb> = raw.iter().map(|patch| patch.bbox).collect();
        let tree = Bvh::build(boxes);
        let patches = raw
            .iter()
            .map(|patch| SurfacePatch {
                u: patch.u,
                v: patch.v,
                min: Point3::from_array(patch.bbox.min),
                max: Point3::from_array(patch.bbox.max),
                center_parameters: patch.center_params,
                degenerate: patch.degenerate,
            })
            .collect();
        Some(Self { patches, tree })
    }

    /// 按射线搜索段建立 patch 集合：用曲面参考盒 ∪ 射线段（`[0, max_distance]`，
    /// 未给上限时取“参考盒最远角距离 + 4 倍盒对角线”）给无界方向反推窗口。
    ///
    /// `direction` 应为单位向量。**这是粗筛窗口**：无界拉伸面在窗口之外的远处
    /// 命中不会被枚举（调用方应把这点写进已知限制）。
    pub fn for_ray(
        surface: &Surface,
        origin: Point3,
        direction: Vec3,
        max_distance: Option<f64>,
        max_patches: usize,
    ) -> Option<Self> {
        let own = reference_box(surface)?;
        let diagonal = hint_diagonal(own).max(1e-12);
        let window = match max_distance {
            Some(value) if value.is_finite() && value >= 0.0 => value,
            _ => {
                let mut farthest: f64 = 0.0;
                for corner in aabb_corners(own) {
                    farthest = farthest.max(origin.distance_to(corner));
                }
                farthest + 4.0 * diagonal
            }
        };
        let segment = Aabb::from_two(origin, origin + direction * window);
        Self::build(
            surface,
            Some(SurfaceBounds::from_aabb(own.union(segment))),
            max_patches,
        )
    }

    /// patch 列表。
    pub fn patches(&self) -> &[SurfacePatch] {
        &self.patches
    }

    /// patch 数。
    pub fn len(&self) -> usize {
        self.patches.len()
    }

    /// 是否没有 patch。
    pub fn is_empty(&self) -> bool {
        self.patches.is_empty()
    }

    /// 射线粗筛：把 AABB 可能被命中的 patch 下标追加到 `out`。
    ///
    /// `direction` 应为单位向量；`max_distance` 为 `None` 表示不限制。
    pub fn query_ray(
        &self,
        origin: Point3,
        direction: Vec3,
        max_distance: Option<f64>,
        out: &mut Vec<usize>,
    ) {
        self.tree.query_ray(origin, direction, max_distance, out);
    }
}
