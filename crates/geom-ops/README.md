# geom-ops

基础几何编辑算子。

## 职责

变换、控制点/节点/权重编辑、trim/延伸/join/split/explode、基础 2D/3D 偏移、子对象选择、不可变编辑模型。

## M4.1 状态：面 trim/untrim + split/join/explode + 面内孔（已实现）

在 M4.0 曲线编辑与 C-S 求交之上，新增面级编辑（纯 Rust，不接 `bio` UI /
sidecar，不改几何结构体字段）：

| API | 行为 |
|---|---|
| `project_curve_to_surface(curve, surface, options)` | 3D 曲线 → 曲面参数域。平面/圆柱/圆锥/球/圆环用解析反解；NURBS/旋转/拉伸用 M4.0 C-S 命中做 Newton 种子并解最小距离。返回每个采样点的 `(t, u, v, residual)`，残差超限报 `project.off-surface` |
| `face_uv_loops(brep, face, tol)` | 把面环采样成 UV 多边形（优先 `curve2d`，只有 3D 时投影）；环不闭合/退化可读报错 |
| `face_natural_domain(brep, face, tol)` | 未修剪自然域：优先读 `faceAttributes.naturalDomain`，否则“曲面有限参数域 + 外环包围盒”推导（平面/圆柱 v 等无界方向用包围盒） |
| `face_area(brep, face, tol)` | 面面积（扣内环）：平面走 Green 公式（Line/Arc/Polyline 闭式、NURBS 自适应 Simpson），圆柱走 `R·UV 面积`，其它曲面走 UV 多边形耳切 + 7 点 Gauss |
| `trim_face(brep, face, curve, options)` | 开放切割线（3D 或 UV）裁剪面，`TrimSide::{Left,Right}` 选保留侧；闭合曲线按区域解释（Left=保留内部、Right=圆外区域成内环）；2 交点约束、相切/多分支/无交可读报错；写 `naturalDomain` + `trimHistory` |
| `untrim_face(brep, face, tol)` | 恢复自然域：优先用 trim 历史里的原外环精确恢复，否则自然域矩形重建；去掉内环；返回 `UntrimReport`（前后面积、自然域、是否走历史） |
| `split_face(brep, face, spec, options)` | 等参线 `u=c`/`v=c`、3D 曲线或 UV 折线把面切成两张；两张面**共享同一条切割 edge**（trim 方向相反），返回 `SplitReport` |
| `join_faces(brep, a, b, tol)` | 同曲面、共边（G0 容差）、方向一致的两张面无孔合并；共享边链必须逐段反向重合；面积不一致报 `join.area-mismatch` |
| `explode(brep)` | 每面拆成一个自包含单面 `Brep`（重映射 surface/curve/trim/loop/edge/vertex 索引，带一个 open shell） |
| `add_hole(brep, face, curve, options)` | 面内闭合孔：投影成 inner loop（平面上的 Line/Arc/Polyline/NURBS 走仿射精确映射，圆孔面积可精确对拍）；越界/相交/相切/不闭合可读报错 |
| `add_circle_hole(brep, face, center, normal, radius, options)` | 圆孔便捷入口：构造完整圆弧后转 `add_hole`（显式半径参数） |

约定：

- 所有面算子**不可变**：输入 `Brep` 不变，返回新 `Brep`；
- 生成的外环 UV 逆时针、内环顺时针；`face.reversed` 原样保留；
- 生成 trim 的 `curve2d` 按 loop 使用方向存储（`curve2d.reversed=false`），
  `curve3d/edge` 保持自然方向，方向差由 `trim.reversed` 表达；
- 每个算子结束前调用 `Brep::validate()`，失败返回错误码 `trim`/`untrim`/
  `split`/`join`/`hole`/`explode`，不返回伪造拓扑；
- 稳定错误码：`trim.no-intersection`、`trim.multiple-intersections`、
  `trim.closed-outside`、`trim.closed-crosses-outer`、`trim.side-ambiguous`、`untrim.no-domain`、
  `split.parameter-range`、`join.surface-mismatch`、`join.no-shared-edge`、
  `join.multiple-shared-chains`、`hole.outside-outer`、`hole.intersects-outer`、
  `hole.tangent-outer`、`hole.not-closed`、`project.off-surface` 等。

## M4.0 状态：曲线编辑基础（已实现）

| API | 行为 |
|---|---|
| `curve_domain` / `curve_evaluate` / `curve_tangent` | 统一 Line/Arc/Polyline/Nurbs 的参数域、求值、切向 |
| `curve_is_periodic` / `curve_is_closed` | 周期/闭合判定（闭合按 G0 容差） |
| `split_curve(curve, t)` | 按参数切两段；Line/Arc/Polyline 保持同类型，NURBS 走结点插入/控制点切分 |
| `trim_curve(curve, start, end, mode)` | `TrimMode::Keep` 保留区间（1 段）；`Remove` 删除区间（0..2 段）；周期曲线允许 `start > end` 跨周期 |
| `join_curves(first, second, tolerance)` | 端点相接（G0 ≤ tolerance）+ 同次数 + clamped 非周期，接点重数 = degree 的 NURBS |
| `extend_curve(curve, length, side, mode)` | 切线延伸精确 G1；曲率延伸用端点密切圆采样（G0 精确、G1 保证、曲率近似） |
| `reverse_curve(curve)` | 只翻转 `reversed` 使用方向标志，几何/参数化不变 |

参数约定：Line/Polyline `[0,1]`，Arc 为角度 `[startAngle, endAngle]`（要求
递增），Nurbs 为结点域；类型尽量保持，join/extend 返回 NURBS。

## 测试

```sh
cargo test -p geom-ops
```

- `tests/curve_edit.rs`（21 个）：split/trim 长度守恒、跨周期、join G0、
  extend G1/曲率、reverse 往返；
- `tests/face_edit.rs`（20 个）：
  - 平面矩形 trim 成 L 形，面积 9 与解析差 < 1e-12；左右两侧互补；
  - 闭合区域 trim：保留圆内（≈πr²）/ 保留圆外（12−πr²，内环）/ 圆在面外报错；
  - 圆柱面按曲线 trim，面积与 `R·Δu·Δv` 对拍；
  - untrim 用 naturalDomain/历史恢复面积 < 1e-12；带孔面 untrim 去掉内环；
  - split → join 往返面积 12、拓扑（共享 edge、单面）一致；
  - explode 后单面 Brep 数正确、面积和守恒；
  - 圆孔面积 `12 − πr²` 误差 < 1e-12；L 形面内圆孔面积 `9 − πr²`；
    越界/相交/相切/不闭合错误路径；
  - 单次平面 L 形 trim < 10 ms（debug 实测约 0.36 ms；圆柱面约 6.4 ms）。

## 未实现 / 下一步

- 实体布尔/曲面-曲面求交（M4.3+）、圆角；trim 暂不保留原内环（孔请用 `add_hole`）；
- UV 环跨周期 seam 未处理；join 只支持共享边逐段一致的无孔面；
- 闭合曲线 trim 只支持“完全在面内”的区域，不支持闭合曲线与外环相交的平面布尔；
- trim 后的边界以折线（`curve2d` + 3D 采样）重建，曲边面积精度为采样弦高量级；
  需要解析 pcurve 精度的场景（本文件里的直边/圆孔）走精确路径；
- 与 `bio` UI / sidecar 的导出留到 M4.x。

## 许可

MIT OR Apache-2.0。
