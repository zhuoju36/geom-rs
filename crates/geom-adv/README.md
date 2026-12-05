# geom-adv

净室高级几何算子：布尔、倒角/圆角、偏置实体/加厚/抽壳、扫掠/放样/旋转/拉伸、
缝合/修复；每个算子按 Native/OCCT backend 灰度，OCCT 永久兜底。（M4–M5）

## 职责

高级算子的**纯 Rust**实现层，不依赖 C++ sidecar / `bio` UI。输入输出都是
`geom-core` 的中性数据结构；解析/数值能力不足时返回显式 `unsupported`，
由上层路由到 OCCT（M5）。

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
