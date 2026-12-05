# M4 阶段总结（曲线/曲面/B-Rep 编辑内核）

状态：M4.0–M4.4 完成；geom-rs 本地提交（未推送）。
对应 ADR：`bio/docs/adr/0060-brep-kernel-openNURBS-storage.md`
计划：`bio/docs/geom-kernel-plan.md`

## 提交

| 里程碑 | 提交 | 内容 |
|---|---|---|
| M2-A | `8ba5e07` | NURBS 求值/导数、曲线求交、Brep 三角化 |
| M3.5b | `0b44405` | 水密第二轮（T 接缝、自适应细分、NURBS 反投影） |
| M3.5c | `c348318` | 闭合圆边 seam 收口（geom 自检 20/20） |
| M4.0 | `86ef95f` | 曲线-曲面求交、曲线 split/trim/join/extend/reverse |
| M4.1 | `d6a7873` | 曲面 trim/untrim、split/join/explode、面内孔 |
| M4.2 | `15ad88a` | extrude/revolve/loft + 封盖实体、曲线 offset |
| M4.3 | `8478943` | 解析 S-S + 平面体布尔 |
| M4.4 | `35de173` | sweep1/sweep2/rail revolve、圆角/倒角/抽壳 |

## 能力与精度

| 能力 | 精度/验证 |
|---|---|
| C-S 求交 | 残差 0–2.2e-16；单对 0.014–0.94 ms |
| 曲线编辑 | split/trim/join/extend/reverse；周期跨周期 trim |
| trim/untrim/孔 | 面积 <1e-12；平面 0.36 ms、圆柱 6.4 ms |
| extrude/revolve/loft | 体积/面积 <1e-9；0.04–0.14 ms |
| 曲线 offset | 解析 <1e-12；NURBS 近似 max_error <1e-3 |
| 解析 S-S | max_distance ~1e-15；平面/圆柱/球/锥/环/圆柱-圆柱 |
| 平面体布尔 | 体积/面积 <1e-6；120 盒 + 64 网格 fuzz；0.37–1.06 ms |
| sweep/rail | 圆柱 V=12π/A=20π；矩形沿弧 V=3.927；0.05–2.54 ms |
| 圆角/倒角/抽壳 | 解析体积/面积 <1e-9/1e-12；0.21–0.27 ms |

## 水密与 20 例对拍

- geom 自检 **20/20**（0 边界边/0 非流形；#14 输入开放，明确 8 条边界）；
- 对 OCCT **17/20**，3 个 N/A（OCCT 三角化失败/参考无效/拒绝导入）；
- 闭合实体体积 13 例 **1e-6~2e-5**；解析体积回归 **<1e-12**；
- 20 例细档 **6.08–6.54 s**（coarse 2.13 s）。

## 当前限制（M5）

- NURBS/一般曲面 S-S 与布尔；
- 带孔面布尔、共面碎片合并；
- 变半径/角部圆角、凹边、斜端面；
- 闭合轨道 sweep、sweep2 闭合截面、rail 径向缩放/扭转；
- 一般曲面抽壳、复杂周期面接缝；
- **bio 产品尚未接线**（仍用 OCCT 做实体），下一步 `GeomKernel` API + 命令接入。

## 测试

- geom-rs：`cargo test --workspace` **303 passed**；fmt/clippy 通过；
- bio 全仓（M4 收尾）：src 5627/5621/6 skip、test 345、client 1159、
  client/test 2677、examples 1799/1784/15；tsc -b 0；typecheck 0。
