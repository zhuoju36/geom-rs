# geom-adv

净室高级几何算子：布尔、倒角/圆角、偏置实体/加厚/抽壳、扫掠/放样/旋转/拉伸、
缝合/修复；每个算子按 Native/OCCT backend 灰度，OCCT 永久兜底。（M4–M5）

## 职责

高级算子的**纯 Rust**实现层，不依赖 C++ sidecar / `bio` UI。输入输出都是
`geom-core` 的中性数据结构；解析/数值能力不足时返回显式 `unsupported`，
由上层路由到 OCCT（M5）。

## M4.4 状态：定半径圆角 / 定距倒角 / 基础抽壳（已实现）

在 M4.3 平面体底座之上新增三个纯 Rust 实体编辑算子（输入必须是**凸平面
多面体**；一般曲面/变半径/复杂角部显式错误，不影响 M4.3 布尔）：

| API | 行为 |
|---|---|
| `fillet_edges(brep, edges, radius)` | 平面-平面**直边**定半径圆角：圆角轴 `C=e−r(n1+n2)/(1+n1·n2)`、半径 `r` 的圆柱面；两侧面沿切点直线修剪、端面插入圆角弧；输出水密 Brep（`naked_edges=0`、`validate`）|
| `chamfer_edges(brep, edges, distance)` | 平面-平面直边定距倒角：倒角平面 `normal=normalize(n1+n2)` 过两侧退让点；用 Sutherland–Hodgman 把每个面裁到半空间，再补四边形倒角面；输出仍是平面体 |
| `shell_solid(brep, thickness, open_faces)` | 基础抽壳：`thickness>0` 向内、`<0` 向外；每个顶点取关联面的偏移平面求交，开口面用**原平面**（内腔在开口处不再收缩）；保留面生成「原/偏移」两张面，开口边补 rim 四边形 |
| `topology`（内部） | 圆角/倒角/抽壳共用的平面体拓扑提取：焊接顶点、单 outer 环、每条边恰好两面反向使用、直边校验、凸性校验 |

支持边界（失败一律可读错误、不伪造拓扑）：

- 输入必须是**凸平面多面体**（`PlanarInput::require_convex`）：非平面面片、带孔面
  显式 `blend.unsupported`；
- 圆角/倒角只支持**直线边**与**凸二面角**；凹边 `fillet.reflex`/`chamfer.reflex`
  （M5）；多条被处理边**不能共享顶点**（角部 `*.corner`，M5）；圆角还要求边的
  两个端面**垂直于该边**（斜端面 `fillet.end-face`，M5）；
- 半径/距离必须能放进两侧邻边与端面：圆角 `2r<L`、端点缩短落在邻边内部，
  否则 `fillet.radius`；倒角退让点到不了邻边内部或倒角平面切到其它顶点时
  `chamfer.distance`；
- 抽壳：`thickness=0`、所有面都开口、偏移点不满足 `(x−p)·n ≤ −t`（厚度过大
  导致内腔/外扩体反转）都显式报错；顶点处偏移平面不共点（>3 个面相交且不
  兼容）`shell.unsupported`。

几何语义（README/报告同步）：

- 圆角切点 `t_i(V)=C(V)+r·n_i`；圆柱面 `origin=C(V_lo)`、`axis=normalize(n1×n2)`、
  `x_axis=n1`、`radius=r`；端面圆弧在包含轴的端平面上；
- 倒角 `distance` 是沿**两侧面内**从边量起的退让距离；倒角面四边形由两侧
  退让线与两个端面切线围成；
- 抽壳 `thickness>0` 时原表面在外、偏移面在内；`<0` 反之；开口面无材料，
  开口平面把内腔切开，rim 连接内外边界。

精度/性能（`tests/blend_shell.rs`）：

- 单位盒子单边圆角 `r=0.2`：体积 `V−缺角`、面积 `6−2r+πr/2−2·缺角`，误差 < 1e-9；
  两条对边圆角同时进行（不共享顶点）体积/面积同样对拍；
- 单边倒角 `d=0.2`：体积 `V−d²h/2`、面积 `6−2d+√2d−d²`，误差 < 1e-12；
- 封闭抽壳 `t=0.1`：体积 `1−0.8³=0.488`、面积 `6+6·0.8²=9.84`，误差 < 1e-12；
  顶面开口：体积 `1−0.8²·0.9=0.424`、面积 `5+0.64+4·0.8·0.9+0.36=8.88`；
  `t=−0.1` 向外：体积 `1.2³−1=0.728`、面积 `6·1.2²+6=14.64`；
- release 实测：fillet 0.24 ms、chamfer 0.21 ms、shell 0.27 ms（均低于
  10/20 ms 目标）。

限制（M4.4 显式跳过并报告，不伪造数据）：

- 变半径圆角、角部相交（多条圆角边共享顶点）、凹边圆角/倒角、斜端面圆角、
  一般曲面（NURBS/圆柱交界）圆角 → M5；
- 抽壳只支持凸平面体、单 outer 环；凹多面体/带孔面/一般曲面抽壳 → M5；
- 抽壳结果可能含内腔（多个闭合壳）；M4.5 起 `geom_ops::solid_volume` 按环
  方向定号、空腔为负贡献，与 `PlanarSolid::from_brep(&brep)?.volume()` /
  `BooleanReport.volume` 口径一致（F1 已修复）。

## M4.3 状态：平面体布尔（已实现）

在 M4.0 C-S 求交、M4.1 面编辑/M4.2 构造之上，新增：

| API | 行为 |
|---|---|
| `PlanarSolid::box_from_corners(min, max)` | 轴对齐盒子的平面体（6 个平面面） |
| `PlanarSolid::new(faces)` / `new_with_tolerance` | 从 `PlanarFace` 构造：面在平面上、环非退化/不自交、边恰好被两面反向使用（水密+定向一致）；整体定向错误按有符号体积自动翻面，零体积报错 |
| `PlanarSolid::to_brep()` / `to_brep_with_tolerance` | 装配成 `geom-core` Brep：每碎片一张平面面 + outer 环，2D pcurve 为参数平面直线段，写自然参数域；`naked_edges=0` 校验不过直接报错 |
| `PlanarSolid::from_brep(brep)` | 只接受所有面都是平面、每个面恰好一个 outer 环的 Brep；NURBS/圆柱面/带孔面显式 `planar.unsupported` |
| `PlanarSolid::volume()/area()/bounds()/is_watertight()` | 质量属性与拓扑自检 |
| `boolean(a, b, op, options)` | `union` / `intersection` / `difference`；`BooleanResult { brep, report }` |
| `union` / `intersection` / `difference` | 便捷包装 |
| `BooleanOptions` | `tolerance`、`classification_offset`、`strict` |
| `BooleanReport` | 体积/面积/面边顶点数/壳数/裸边数/S-S 面-面交线数/切割线数/warnings |
| `naked_edge_count`、`solid_reference`、`count_face_pair_lines` | 诊断/交叉校验辅助 |

### 算法

1. **S-S 求面-面交线**：两个实体的全部平面按平面分组，两两调用
   `geom-nurbs` 的 `intersect_surface_surface`（plane-plane → 直线）；同时收集
   S-S 的 `coincident/parallel` warning 识别共面面对。
2. **面片切分**：每个面在自身参数平面里耳切三角形，再用所有切割线做
   `Sutherland-Hodgman` 二分，得到凸碎片。所有面共享同一组切割线，等价于
   M4.1 的 UV 多边形 trim，但避免 2D 多边形布尔。
3. **T 顶点修复**：每个面独立耳切会让 S-S 交线在两侧被对角线在不同位置细分；
   装配前把所有落在边内部的顶点插入该边（几何容差 1e-3 倍），两侧得到同一组边。
4. **分类**：每个碎片质心沿外法向两侧各偏移 `classification_offset`，对另一
   实体做多方向 ray casting 点在体内判定，得到 `(外侧在体内, 内侧在体内)`。
5. **选择**（`out` = 外侧在另一实体内，`in` = 内侧在另一实体内）：
   - 并：A/B 都保留 `!out`；
   - 交：A/B 都保留 `in`；
   - 差 A-B：A 保留 `!in`；B 保留 `out && in`（B 在 A 内部的表面）并翻转法向；
   - 并/交时 B 的共面同向碎片若落在 A 的某个面内，丢弃 B 副本（保留 A 的），
     避免重叠面。
6. **装配**：碎片焊接顶点 → 共享边 → loops/trims/faces/shells，检查每条边
   恰好被两个面反向使用；`naked_edges != 0` 直接返回 `boolean.non-manifold`
   （`strict=false` 时保留为非闭合诊断结果）。

### 支持与退化矩阵

| 输入/bin | 并 | 交 | 差 | 说明 |
|---|---|---|---|---|
| 两个盒子体积重叠 | ✅ 15 | ✅ 1 | ✅ 7 | 解析对拍（2³ 偏移 1） |
| 包含（B 完全在 A 内） | ✅ 8 | ✅ 1 | ✅ 7（空腔 2 壳） | 差集带内壳 |
| 相离 | ✅ 2（2 壳） | ✅ 空 | ✅ 1 | 空结果不伪造 |
| 共面贴合（上下/并排） | ✅ | ✅ 空（零体积） | ✅ | 内部贴合面删除，共面同向副本去重 |
| 面接触（仅贴合一个面） | ✅ 2（1 壳） | ✅ 空 | ✅ 1 | 共享面删除 |
| 共边接触（零厚度） | ❌ 可读错误 `boolean.non-manifold` | ✅ 空 | ✅ 1 | 边被 4 面使用，不伪造 |
| 共点接触 | ✅ 2 壳（共享顶点） | ✅ 空 | ✅ 1 | 无共享边，naked_edges=0 |
| 旋转盒子 / 凹多面体（L 棱柱） | ✅ | ✅ | ✅ | 体积/面积恒等式对拍 |
| 同一实体两次 | ✅ = A | ✅ = A | ✅ 空 | 全部面共面，走副本去重 |
| NURBS/圆柱面/带孔面 | ❌ `planar.unsupported` | ❌ | ❌ | M5 + OCCT 兜底 |

### 精度、性能与测试

- 体积对拍：解析包含-排斥 `V(A∪B)=VA+VB−V∩`、`V(A∩B)=V∩`、`V(A−B)=VA−V∩`；
  相对误差 < 1e-6；`geom-ops::solid_area` 与报告面积交叉校验 < 1e-6 相对；
- 拓扑：每个成功结果跑 `Brep::validate()`、`naked_edge_count=0`、
  `geom-ops::naked_edges` 空；
- fuzz：120 组连续随机盒子 × 3 运算 + 64 组离散网格（覆盖共面/共边/共点接触）
  全部通过，无 panic；
- 性能（release，本机）：重叠盒并 0.85 ms、交 0.37 ms、差 0.61 ms；
  包含并 1.06 ms、差 1.23 ms；debug 重叠并 ~3.9 ms。

```sh
cargo test -p geom-adv
cargo test --release -p geom-adv
```

详见 [`docs/m4.3-report.md`](../../docs/m4.3-report.md)。

### 限制（M4.3）

- 只做**平面面片**实体；NURBS/解析曲面面、带内环（孔）的平面面显式
  `planar.unsupported`（M5 做 NURBS 布尔；在此之前走 OCCT）；
- 不合并共面碎片（输出面数多于最小面数），但保证水密与 `naked_edges=0`；
- 零厚度共边接触是非流形，返回可读错误；共点接触输出两个共享顶点的壳，
  没有共享边，`naked_edges` 仍为 0；
- 分类偏移默认 `10 × tolerance`：比偏移量还薄的特征可能被误分类；
- 不支持自交/非流形输入；退化输入在构造期即可读报错。

## 许可

MIT OR Apache-2.0。
