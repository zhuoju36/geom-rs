# geom-mesh

B-Rep 逐面自适应三角化、裁剪、焊接、质量检查与 LOD（M2-A）。

## 流程

1. **参数域环**：每张 face 的 trim 2D pcurve 按 3D 弦高自适应采样；outer/inner
   环按方向整理，参数域共线点简化。
2. **带孔三角化**：inner 环用可见桥并入 outer，耳切得到参数域基础三角形。
3. **全局细分**：按曲面二阶导/法向变化估计 `K`，所有面统一做 `K` 轮 `1→4`
   细分；统一 `K` 保证相邻面共享边在同一细分下顶点一致，便于焊接。
4. **3D 映射/定向**：解析曲面或 NURBS 求值；按面朝向决定绕向，剔除退化三角形。
5. **焊接**：空间哈希按容差合并顶点，删除重复下标三角形，重算面积加权法向。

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

失败面不会伪造网格：`result.face_stats[i].skipped/reason` 与 `result.warnings`
列出原因（缺 2D pcurve、环退化、耳切失败、3D 求值失败等）。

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

## 限制

- 缺 2D pcurve 的 trim/面直接跳过（M2-A 不反投影 3D 边）；
- 耳切+桥接对极端自交 trim 环可能失败（跳过并记录）；
- 细分是全局 `K`，同一 Brep 内平面面也会随曲面面一起细分（受预算约束）；
- 自交检查是基础版（共面重叠只做边-三角形相交）。

## 许可

MIT OR Apache-2.0。
