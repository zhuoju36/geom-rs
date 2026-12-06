# 性能修复总结（P1–P4）

状态：P1–P4 完成并提交；P5（病态面 maxTriangles）经复测已无必要。
基线口径：同机 release、单线程、warm-up 后中位；旧 debug 数字已纠正。

## 结果

| 项 | 修复前 | 修复后 | 加速 | 提交 |
|---|---:|---:|---:|---|
| `cap_boundaries` tol=1e-6 | 1.15–1.39 s | **1.9–2.4 ms** | ~500× | `3fd3127` |
| 分配（cap） | 16.3M / 586 MB | **50k / 2.34 MB** | — | `3fd3127` |
| pipe `solid_volume@1e-8` | 1038.5 ms | **48.9 ms** | 21× | `43d80bc` |
| pipe `solid_area@1e-8` | 964.3 ms | **50.1 ms** | 19× | `43d80bc` |
| 99×9 有理曲面 evaluate | 5.44 µs | **0.29 µs** | 18.5× | `43d80bc` |
| box-cylinder 布尔 | 21.14 ms | **5.52 ms** | 3.83× | `3da2b14` |
| cylinder-cylinder 布尔 | 47.94 ms | **10.11 ms** | 4.74× | `3da2b14` |
| sphere-box 布尔 | 60.16 ms | **21.63 ms** | 2.78× | `3da2b14` |
| 20 例细档三角化 | 1.135 s | **0.768 s** | 1.48× | `da551b2` |
| 20 例 coarse 三角化 | 0.480 s | **0.282 s** | 1.70× | `da551b2` |
| 332 Brep 三角化 | 20.58 s | **15.19 s** | 1.35× | `da551b2` |
| 900 Brep 三角化 | 30.33 s | **21.89 s** | 1.39× | `da551b2` |
| 病态面 #14 | 5.15 s | **0.212 s** | 24× | P2+P4 附带 |

## 修复要点

- **P1 cap**：`LoopPlan::analyze` 改解析特征采样（每环 131,073→17 点）；有符号面积定向；cap pcurve 尺度弦高。
- **P2 NURBS 求值**：单点求值只校验当前 span；批量入口 `validate_surface` 一次；basis 定长缓冲/专用一阶导数。
- **P3 布尔**：`polyline_intersections` CSR 分箱 + bbox 剪枝 + 量化哈希去重；`point_in_polygon` 单遍融合 + PolygonIndex；`split_face` 去 clone/空间哈希。
- **P4 三角化**：`std::thread::scope` 面级并行（阈值/预算回退/确定性合并）；无外部依赖。

## 正确性

- 51 组曲面布尔 V/A/拓扑与修复前 **逐位一致**；OCCT **27/27 PASS**（V 1.87e-7~5.74e-5）；
- cap 输出 volume/area **逐位相同**，拓扑/曲线类型不变；
- pipe V=19.505070557、A=78.038557703 全容差不变；
- 三角化 corpus20/332/900 逐字段 diff **0**；
- 全量：workspace **1028 tests**；corpus **147 例 146 pass/1 na**；fmt/clippy 绿；
- 覆盖率（debug，跳过插桩性能用例）**91.33%**（33,373 / 36,543）。

## 剩余限制

- 单面内部自适应细分仍串行（332 约 50%）；
- 焊接/T 接缝缝合串行（顺序语义强相关）；
- 332 wall 约 4 s 在 sidecar serde/248 MB 序列化；
- cap/pipe 仍然只支持各自文档化拓扑；性能优化未放宽错误/阈值。
