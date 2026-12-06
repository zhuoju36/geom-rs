# M5 阶段总结：一般曲面能力

状态：M5.0–M5.4 完成；geom-rs 本地提交（未推送）。
计划：`docs/m5-plan.md`；各子报告见 `docs/m5.*.md`。

## 提交

| 里程碑 | 提交 | 内容 |
|---|---|---|
| M5.0 | `ef99868` | NURBS/解析/Rev/Ext 曲面-曲面求交（Bezier 细分+BVH+marching+Newton） |
| M5.2 | `628dcfa` | 变半径/三边角部/凹边圆角；plane/cylinder/sphere 一般抽壳 |
| M5.3 | `0302ff3` | 闭合轨道 sweep1、sweep2 闭合截面、rail 径向缩放/扭转 |
| M5.4 | `d80dc20` | pipe_curve、sew_faces、cap_boundaries |
| M5.1 | `6d3ad7d` | 一般曲面布尔（plane/cylinder/sphere/NURBS 混合） |

## 能力与精度

| 能力 | 结果 |
|---|---|
| NURBS S-S | 残差 1.9e-15~9.2e-13（<1e-8）；闭环/开链/多分支；球×球 30ms、环×平面 27ms |
| 曲面布尔 | box-cylinder 交/并/差 3.803643/12.720246/8.196357（相对 1e-6）；Steinmetz 0.666667=16r³/3；成功用例 naked_edges=0+validate；0.028s/0.917s |
| 变半径/角部/凹边圆角 | V 1e-9/1e-6/1e-12；A 1e-6/1e-8/1e-9；naked_edges=0 |
| 一般抽壳 | 圆柱/球/D 形柱 V 1e-9、A 1e-8；正/负厚度、平面开口 |
| 高级扫掠 | 环面 2π²Rr²、闭合管、sweep2 圆柱/环面、rail 缩放/扭转；30 tests；环面 1.95ms |
| pipe | 环面/圆柱 V/A 1e-9；45 tests；闭合 seam 单面/平面端盖 |
| 封盖/缝合 | 开口盒/圆柱加盖、半盒缝合；naked_edges=0；45 tests |

## 测试与门禁

- geom-rs `cargo test --workspace` **954 passed**（M5 前 406）；
- `cargo fmt --all --check`、`cargo clippy --workspace --all-targets -D warnings` 通过；
- 覆盖率（debug，跳过插桩超时性能用例）：**90.90%**（30,421/33,468），M5 前 91.54%；
  新增 M5 代码摊薄约 0.6pp；
- 既有 M0–M4 测试无回归；M5.1 错误码/退化显式。

## 明确限制

- S-S：未裁剪曲面、相切邻域点列、分支拓扑 approximate、无界窗口有限；
- 曲面布尔：输入面单 outer 环；球极点退化表示不支持；重合/真相切显式拒绝；
  垂直轴交圆柱并/差 `-non-manifold`（交集正确/水密）；输出折线近似；未做 OCCT 对拍；
- 圆角：变半径仅线性/凸边/垂直端面；角部仅轴对齐盒角；凹边单边定半径；
- 抽壳：单壳/单 outer/无内环；NURBS/旋转/锥/环面 unsupported；
- 扫掠：闭合轨道要求 twist=0/scale=1；sweep2 闭合附件；rail 扭转语义为角域重分布；
- pipe：不做 miter；自交仅局部曲率型；一般曲线采样近似；
- sew：边界 1:1、无 T 节点；cap 仅平面独立盖。

## 下一步

- M5.1 与 OCCT 布尔对拍（目前解析/高密参考）；
- 垂直圆柱并/差接缝正规化；
- 带孔面输入、球极点表示、NURBS 拟合输出；
- bio 产品接线（GeomKernel API + 命令）。
