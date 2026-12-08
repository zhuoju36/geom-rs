//! `geom-mesh`：B-Rep 逐面裁剪三角化、焊接、质量检查与 LOD（M2-A）。
//!
//! 算法概要：
//! 1. 每个 face 把 trim 的 2D pcurve 采样成参数域环（outer + inner）；
//! 2. 用耳切法在参数域三角化（inner 环经桥接并入 outer，得到带孔的简单多边形）；
//! 3. 按曲面二阶导/法向变化估计所需细分级别 `K`（全局统一，保证跨面边界顶点
//!    在同一细分下对齐），对每个三角形做 `1→4` 均匀细分；
//! 4. 把参数三角形映射到 3D（解析曲面或 NURBS 求值），剔除退化/翻转三角形；
//! 5. 跨 face 按容差焊接顶点，输出 `positions / indices / normals`。
//!
//! 设计取舍（M2-A）：
//! - 参数域三角化用耳切而不是约束 Delaunay：边界严格取自 pcurve，孔洞由桥接
//!   处理，三角形覆盖区域与裁剪区域一致；
//! - 细分用**全局** `K`：相邻面共享边在同一细分级别下参数中点一致，便于焊接；
//!   代价是平面/低曲率面也会被细分（由 `maxTriangles` 预算约束）；
//! - 某类面缺 2D pcurve、环退化或耳切失败时**跳过该面并记录原因**，不伪造网格；
//! - 质量检查（洞/翻转/自交）在 [`check_mesh`] 里单独做，默认不阻塞三角化。
//!
//! P4（并行）：[`tessellate`] 内部按 **face** 并行（面提取/状态建立/自适应
//! 细分），并把顶点求值/3D 映射展平后按顶点/三角形并行；结果按下标/face 顺序
//! 合并，与串行路径逐位一致。小模型（基础三角形 < 512 等）自动保持串行；
//! 并行执行器见私有模块 `parallel`（只用 `std::thread::scope`，不新增依赖）。
//!
//! M6.2（规模与性能）：在不改算法语义的前提下压常数——
//! - 细分/缝合的边索引表换成内部 `FxHash` + 内联 2 槽（`edgetris`）+
//!   中点 arena（`fasthash`），消除百万级小 `Vec` 分配与 SipHash；
//! - 焊接改为“并行收集候选 + 顺序贪心决策”，与顺序实现逐位一致；
//! - 单面网格跳过 T 接缝空操作；面积估计按面并行、顶点 3D 只求一次；
//! - 线程数按工作量缩放（每线程最少工作量），小 brep 不付线程创建开销。
//!
//! 输出与串行参考逐位一致（见 `tessellate_parallel_tests`）。
//!
//! ## 快速示例
//!
//! ```rust
//! use geom_core::{Curve, Point3, PolylineCurve, Vec3};
//! use geom_mesh::{check_mesh, tessellate, TessellationOptions};
//! use geom_ops::extrude_solid;
//!
//! let rect = Curve::Polyline(PolylineCurve {
//!     reversed: false,
//!     points: vec![
//!         Point3::new(0.0, 0.0, 0.0),
//!         Point3::new(2.0, 0.0, 0.0),
//!         Point3::new(2.0, 2.0, 0.0),
//!         Point3::new(0.0, 2.0, 0.0),
//!     ],
//!     closed: true,
//! });
//! let box_brep = extrude_solid(&rect, Vec3::new(0.0, 0.0, 2.0)).unwrap();
//! let res = tessellate(&box_brep, TessellationOptions::default());
//! assert!(res.is_complete());
//! assert!(res.mesh.triangle_count() >= 12);
//! let check = check_mesh(&res.mesh);
//! assert_eq!(check.boundary_edges, 0);
//! assert_eq!(check.degenerate_triangles, 0);
//! ```

#![forbid(unsafe_code)]

mod edgetris;
mod fasthash;
pub mod mesh;
mod parallel;
pub mod quality;
pub mod tessellate;
pub mod trim;

pub use mesh::{FaceStats, Mesh, MeshStats, TessellationOptions, TessellationResult};
pub use quality::{check_mesh, MeshCheck};
pub use tessellate::tessellate;
