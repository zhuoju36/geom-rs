# geom-ops

基础几何编辑算子。

## 职责

变换、控制点/节点/权重编辑、trim/延伸/join/split/explode、基础 2D/3D 偏移、子对象选择、不可变编辑模型。

## M4.0 状态：曲线编辑基础（已实现）

当前实现纯 Rust、不接 `bio` UI / C++ sidecar，也不修改几何数据模型：

| API | 行为 |
|---|---|
| `curve_domain` / `curve_evaluate` / `curve_tangent` | 统一 Line/Arc/Polyline/Nurbs 的参数域、求值、切向 |
| `curve_is_periodic` / `curve_is_closed` | 周期/闭合判定（闭合按 G0 容差） |
| `split_curve(curve, t)` | 按参数切两段；Line/Arc/Polyline 保持同类型，NURBS 走结点插入/控制点切分 |
| `trim_curve(curve, start, end, mode)` | `TrimMode::Keep` 保留区间（1 段）；`Remove` 删除区间（0..2 段）；周期曲线允许 `start > end` 跨周期 |
| `join_curves(first, second, tolerance)` | 端点相接（G0 ≤ tolerance）+ 同次数 + clamped 非周期，接点重数 = degree 的 NURBS；有理曲线统一权重尺度 |
| `extend_curve(curve, length, side, mode)` | `Tangent` 沿端点切向直线延伸（G1）；`Curvature` 沿端点密切圆采样构造同次数 Bezier 段（端点 G0 精确、G1 由首个新增控制点保证，曲率为近似；一次曲线退化为切线） |
| `reverse_curve(curve)` | 只翻转 `reversed` 使用方向标志，几何/参数化不变 |

约定：

- 参数用**自然参数域**：Line/Polyline `[0,1]`，Arc 为角度 `[startAngle, endAngle]`
  （要求递增），Nurbs 为结点域；
- 类型尽量保持：split/trim 对 Line/Arc/Polyline 返回同类型子曲线；NURBS 在齐次
  空间切分，有理几何不变；
- `join`/`extend` 返回 NURBS；曲线闭合时按使用方向解释，不做自动缝合；
- 错误使用稳定错误码（`split.domain`、`trim.empty`、`join.gap`、`join.degree`、
  `extend.length` 等）并给出中文说明。

## 测试

```sh
cargo test -p geom-ops
```

`tests/curve_edit.rs`（21 个测试）覆盖：

- split/trim 后各段长度之和 = 原长（Line/Arc/闭合有理圆/折线）；
- trim 保留/删除/跨周期（周期圆）；参数越界、零长度区间报错；
- join 端点误差 < 1e-9、长度与几何对拍，端点不接/次数不同/周期曲线报错；
- extend 切线延伸端点/G1 连续，曲率延伸端点落在密切圆上（实测误差 2e-16）、G1；
- reverse 两次往返相等、`directedStart/End` 互换；周期/闭合/非法曲线查询。

## 未实现 / 下一步

- untrim（恢复被裁掉的原曲线段）需要保留原曲线 + 参数区间历史，等 trim/求交
  在 Brep 边（`geom-brep` 编辑模型）落地后再做；
- 2D pcurve 的 trim/join、曲面/面编辑、控制点/权重编辑；
- join 的跨次数连接（degree elevation）与接点 G1/C1 约束（当前只保证 G0）；
- 与 `bio` UI / sidecar 的导出留到 M4.x。

## 许可

MIT OR Apache-2.0。
