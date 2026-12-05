# geom-mesh

B-Rep 逐面自适应三角化、裁剪、焊接、接缝缝合、质量检查与 LOD（M2-A / M3.5）。

## 流程

1. **拓扑边规范采样**：每条拓扑边只按 3D 边曲线做一次恒定弦高自适应采样，
   端点强制吸附到拓扑顶点；同一条边的两个 trim 共享同一批 3D 点（参数域位置
   由各自 2D pcurve 的弧长参数对应得到）。
2. **边界面积收敛**（`refine_edge_samples_for_area`）：边界折线是曲线的内接
   多边形，面积系统性偏小 O(deflection × 周长)。按“曲线-弦面积亏欠
   ≈ (2/3)·sagitta·chord”给每段分配配额，只细分亏欠超配额的段，把总亏欠压到
   基础面积估计的 2e-5；亏欠小于 5e-4 时不触发（避免把耳切扇形变细长）。
3. **参数域环**：trim 按 pcurve 采样/方向整理；闭合边（circle seam）用链尾点
   做环连通性校正；参数域共线点先压缩成链，耳切后再以扇形插回，保证 3D 曲线
   上的采样点不被静默丢弃。环内**不做 3D 共线删除**——那会让共享边两侧删除
   不同步、产生 T 型接缝。
4. **带孔三角化**：inner 环用可见桥并入 outer，耳切得到参数域基础三角形。
5. **自适应细分**（有完整拓扑的 3D 行）：逐面维护顶点/活三角形/边邻接；
   三角形误差 = max(弦高/deflection, 法向夹角/angle)，弦高用三条边 3D 中点的
   曲面求值与弦中点之差。全局优先队列从误差最大的三角形开始**长边二分**，
   并把共享该边的邻接三角形一起二分（面内共形）；受 `maxTriangles` 约束。
   旧 faces-only 行（无 edges/vertices）仍走 M2-A 的全局 K 轮 `1→4`（周期面
   接缝没有拓扑可配对）。
6. **3D 映射/定向**：边界点用规范 3D 位置，其余解析曲面或 NURBS 求值；按面
   朝向决定绕向，只剔除严格 3D 退化三角形（小面积三角形必须保留，否则会在
   水密曲面上凿洞）。
7. **焊接 + T 型接缝缝合**：空间哈希按容差合并顶点；`stitch_t_junctions` 把
   落在边界边内部的顶点插入对面三角形（原三角形二分），不删除任何三角形，
   直到没有 T 顶点（自适应/跨面细分级别不同产生的悬挂点）。
8. **pcurve 修复**：2D pcurve 与拓扑端点/面内采样不一致时，解析曲面按 3D 边
   解析反投影、一般 NURBS 面用“粗网格初值 + 沿边热启动 Gauss-Newton”反投影
   重建参数环，并把修复写进 `warnings`；无法恢复时显式报错，不静默留洞。

## API

```rust
use geom_mesh::{tessellate, TessellationOptions};

let result = tessellate(&brep, TessellationOptions {
    deflection: 0.05,   // 弦高
    angle: 0.35,        // 法向夹角（弧度）
    max_triangles: 1_000_000,
    weld_tolerance: None,
});
println!("{} triangles, complete={}", result.mesh.triangle_count(), result.is_complete());
```

`MeshStats` 里 `base_triangles` / `refinement_level`（自适应路径为最大二分
深度）/ `welded_vertices` / `stitched_vertices` 便于诊断。失败面不会伪造网格：
`result.face_stats[i].skipped/reason` 与 `result.warnings` 列出原因（缺 2D
pcurve、环退化、耳切失败、3D 求值失败等）。

`check_mesh(&mesh)` 返回洞/非流形边、退化、朝向不一致、自交数量；大网格自交
检查有配对上限，超限时 `self_intersection_checked=false`。

## 测试

`tests/tessellate.rs`（8 个）：

- plane/box/cylinder/sphere/torus 面积 vs 解析，相对误差 < 1e-3；
- 立方体焊接后 8 顶点、0 裸边；球/圆环闭合 0 裸边；
- 带孔平面面积 8/9、孔内无三角形；
- 周期接缝（圆柱 u=0/2π）焊接后只在上下圆环留边界；
- fixture（10 faces / 48 trims）三角化成功、0 裸边；
- LOD 粗/细三角形数递增，`maxTriangles` 预算生效。

`tests/volume_regression.rs`（3 个，新增）：人工构造的 box / 正六边形棱柱 /
不规则五边形棱柱 Brep（平面+直线），断言水密、体积与面积和解析值相对差
**<1e-12**（两档 deflection 都跑）。

`tests/corpus5.rs`（1 个）：206 MiB 3dm 抽样的 5 个真实 Brep（`tests/fixtures/
cmp-topo5.ndjson`）与 OCCT 对拍——水密实体边界边/非流形边为 0，面积相对差
<1e-4、体积相对差 <1e-4、包围盒相对差 <1e-6；Brep 2 的 pcurve 单位不一致
按 3D 反投影修复，并断言修复告警可见。

`tests/corpus/`（仓库根）：20 例真实 Brep 的 geom-rs vs OCCT 可重复对拍脚本，
见 `tests/corpus/README.md` 与 `docs/watertight-report.md`。

## 限制

- 闭合圆边（circle seam）以单条 trim 形式夹在环里时，参数域环自接触
  （同一个拓扑顶点出现两次）；现有拓扑路径对这类面（#8/#13）仍会漏边，
  旧 faces-only 路径可以闭合。M4 需要把闭合边 trim 单独建环或做环切分。
- 旧 faces-only 行（无拓扑）仍用全局 K，周期面（cylinder/sphere/torus）不能
  走自适应细分（双周期参数化会折叠）。
- 耳切+桥接对极端自交 trim 环可能失败（跳过并记录）；
- 自交检查是基础版（共面重叠只做边-三角形相交）。

## 许可

MIT OR Apache-2.0。
