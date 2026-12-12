# geom-core schema（v2，ADR-0001）

本文是 `geom-core` 中性几何 JSON 的字段规范、与 OpenNURBS `ON_Brep` 的对照、
3dm sidecar 映射以及 M1-A 的已知缺口。实现见 `crates/geom-core`，测试见
`crates/geom-core/tests/fixture_roundtrip.rs` 与 `crates/geom-sidecar/tests/cli.rs`。
M2-A 新增：3dm 有理 `poles` 齐次→欧氏修正、`bio-geom-mesh` 网格行格式
（见第 9 节）、`geom-sidecar --tessellate`。

M1-A 相对 M0 的变化（**加法式**，旧 JSON 仍可解析）：

- 3dm sidecar 新增 `--breps-topology`：Brep 行内追加 `topology` 全局索引表；
- 中性 `Brep` 新增 `shells`、`Edge.domain`、`flags.periodicU/V`（均可缺省）；
- 有 `topology` 时导入后 `edges/vertices/shells` 非空、`topologyComplete=true`；
  没有时保持 M0 行为（`edges=[]`、`topologyComplete=false`）。

## 1. 文档格式

```json
{
  "format": "bio-geom",
  "version": 1,
  "brep": { "...": "见下文" }
}
```

| 字段 | 类型 | 说明 |
|---|---|---|
| `format` | string | 固定 `"bio-geom"`；不匹配报 `UnknownFormat` |
| `version` | u32 | 当前固定 `1`；其他值报 `UnsupportedVersion` |
| `brep` | object | 单个中性 B-Rep |

通用约定：

- 字段 **camelCase**；
- 未知字段 **忽略**（向前兼容；主仓 TS 侧可先加字段再升级 Rust）；
- 点/向量写成 JSON 数组：`Point3`/`Vec3` → `[x, y, z]`，`Point2` → `[x, y]`；
- 2D trim 曲线用同一 `NurbsCurve` 结构，控制点 `z = 0`；
- 浮点数按 IEEE-754 double 保存。`serde_json` 启用 `float_roundtrip` feature，
  保证 `f64 → JSON → f64` 逐位一致（否则会破坏 round-trip 相等性）；
- `format`/`version` 之外的文档级未知字段忽略；几何校验与格式解析分离，
  `BrepDocument::from_json_str` 后需调用 `validate()`。

## 2. B-Rep 结构

完整拓扑（M1-A 新 3dm 行）示例：

```json
{
  "surfaces": [ ... ],
  "curves": [ ... ],
  "trims": [ ... ],
  "loops": [ ... ],
  "faces": [ ... ],
  "edges": [ ... ],
  "vertices": [ ... ],
  "shells": [ ... ],
  "tolerance": 1e-6,
  "flags": {
    "solid": true, "closed": true, "topologyComplete": true,
    "periodicU": false, "periodicV": false
  }
}
```

| 字段 | 类型 | 对应 ON_Brep | 说明 |
|---|---|---|---|
| `surfaces` | `Surface[]` | `m_S` | 曲面表 |
| `curves` | `Curve[]` | `m_C2` + `m_C3` | 2D/3D 曲线合并成一张表，trim 用索引区分 |
| `trims` | `Trim[]` | `m_T` | 参数域 trim |
| `loops` | `Loop[]` | `m_L` | 环 |
| `faces` | `Face[]` | `m_F` | 面 |
| `edges` | `Edge[]` | `m_E` | 旧 3dm 行为空；`topology` 行为 1:1 子集 |
| `vertices` | `Vertex[]` | `m_V` | 旧 3dm 行为空；`topology` 行为 1:1 子集 |
| `shells` | `Shell[]` | 无（由 face 连通分量推导） | 空表不序列化（保持旧 JSON 不变） |
| `tolerance` | f64 | `m_tolerance` | 全局建模容差 |
| `flags.solid` | bool | `ON_Brep::IsSolid()` | 是否闭合实体 |
| `flags.closed` | bool | 由 shells 推导 | 是否闭合（实体/壳） |
| `flags.topologyComplete` | bool | — | 是否有完整 edges/vertices/shells；旧 3dm 行为 `false` |
| `flags.periodicU/V` | bool? | 无全局标志 | 缺省（不猜）表示上游未提供 |

### 2.1 Trim

```json
{
  "curve2d": 0,
  "curve3d": 1,
  "edge": 3,
  "reversed": false,
  "tolerance": 1e-6,
  "start": [0.0, 0.0, 0.0],
  "end": [1.0, 0.0, 0.0]
}
```

| 字段 | 对应 ON_Brep | 说明 |
|---|---|---|
| `curve2d` | `m_c2i` | 2D `(u,v)` 曲线索引 |
| `curve3d` | `m_c3i` | 3D 边曲线索引；完整拓扑里等于 `edges[edge].curve` |
| `edge` | `m_ei` | edge 索引；旧 3dm 行为空 |
| `reversed` | `m_bRev3d` | **使用方向是否与曲线参数方向相反**（见下） |
| `tolerance` | `m_tolerance[2]` | trim 容差 |
| `start` / `end` | — | 旧 3dm 行提供的 3D 端点；`topology` 行不提供，由 edge 顶点推导 |

方向约定：

- 3dm `topology.trims[].reversed` 是 ON_Brep 的 `m_bRev3d`，即 **trim 相对 edge
  方向**；`edges[].domain` 递减又表示 edge 相对曲线反向；
- 导入时中性层统一成“相对曲线参数方向”：
  `Trim.reversed = m_bRev3d XOR (edges[].domain 是否为递减)`；
- 回写 `topology` 时再异或回 `m_bRev3d`；回写旧 `faces` 时 `edge3d.reversed`
  就是中性 `Trim.reversed`（旧协议口径）。

### 2.2 Loop / Face / Edge / Vertex / Shell

| 结构 | 字段 | 对应 ON_Brep |
|---|---|---|
| `Loop` | `kind` (`outer`/`inner`), `trims: usize[]` | `m_type`, `m_ti` |
| `Face` | `surface`, `loops: usize[]`, `reversed`, `naturalDomain?`, `trimHistory?` | `m_si`, `m_li`, `m_bRev` |
| `Edge` | `curve`, `vertexStart?`, `vertexEnd?`, `tolerance`, `domain?: [t0,t1]` | `m_c3i`, `m_vi[2]`, `m_tolerance` |
| `Vertex` | `point`, `tolerance` | `m_V`, `m_tolerance` |
| `Shell` | `faces: usize[]`, `closed: bool` | 无（face 连通分量） |

`Edge.domain`：

- 是 edge 在曲线参数空间的区间，**按 edge 自身方向排列**；
- `[t0,t1]` 递增 = edge 与曲线参数同向；递减 = 反向；
- `topology` 行提供；其它来源可缺省（缺省时视为与曲线同向，回写时用曲线完整域）。

`Shell.closed`：

- 由 C++ sidecar 计算：该壳引用的每条 edge 都至少被 2 条 trim 使用（没有裸边）；
- 中性层只存储/校验一致性，不做几何求值验证。

### 2.2.1 环方向与 `Face.reversed`（闭合壳定向约定）

环（`loop.trims`）沿**曲面参数自然方向**存储；`Face.reversed` 才表示“外法向相对
曲面法向翻转”（ON_Brep `m_bRev`）。因此一条 trim 在实体边界上的实际（外法向一致）
走向必须用三项异或：

```text
dir = trim.reversed XOR edge.reversed_relative_to_curve() XOR face.reversed
```

只看前两项会把合法的反向面误判为定向冲突（实测 103 个真实样本中 77 条边 / 14 个
样本会误报；计入 `face.reversed` 后 0 条）。`Brep::validate()` 只在
`shells[].closed == true` 的壳上（且 `shells` 非空时）检查该约定：

- 每条被引用的 edge 必须**恰好被 2 条 trim 使用**，否则 `shell.edge-use-count`；
- 两次使用的 `dir` 必须**相反**，否则 `shell.orientation`；
- `trim.edge == None`（3dm 旧行没有 edges）不可评估，跳过；开放壳不检查。

因此 `Shell.closed=true` 的壳必须真的“每条边两次使用、一正一反”；开放壳
（`closed=false`）不适用该检查。

### 2.3 Face 的内联扩展属性（`naturalDomain` / `trimHistory`，ADR-0001 Phase 1）

历史版本（v1 JSON）曾使用与 `faces` 平行的顶层可选表 `faceAttributes`；Phase 1 起直接内联到 `Face` 字段，缺省时不序列化，从而保持 M0/M1/M4.0 的旧 JSON 逐字节兼容，并消除平行表长度错位问题：

```json
{
  "surface": 0,
  "loops": [0],
  "reversed": false,
  "naturalDomain": { "u": [0.0, 4.0], "v": [0.0, 3.0] },
  "trimHistory": {
    "originalLoops": [[0]]
  }
}
```

| 字段 | 类型 | 说明 |
|---|---|---|
| `naturalDomain` | `{u:[low,high], v:[low,high]}`? | 底层曲面未修剪域；有限且递增。缺省表示未记录，可由曲面自然域 + 外环包围盒推导 |
| `trimHistory.originalLoops` | `usize[][]`? | 裁剪前的环索引（每个元素是一条环的 trim 列表下标）；供 untrim 精确恢复 |

约定：

- trim 在裁剪前把自然域与原环分别写入 `face.natural_domain` 和 `face.trim_history`（不再在 `trimHistory` 中重复冗余 `naturalDomain`）；untrim 优先用历史外环恢复，否则用自然域矩形重建；
- 读取兼容：反序列化仍兼容旧 `faceAttributes` 平行表以及旧 `trimHistory.naturalDomain`（若 `face.naturalDomain` 为空则回填），并保留旧错误码语义：`natural-domain.invalid`（非有限/非递增区间）、`trim-history` loop 索引越界（`index.out-of-range`），以及旧 v1 `faceAttributes` 长度不匹配时的 `face-attributes.count`。

## 3. 曲线

以 `kind` 区分：

| `kind` | 结构 | 关键字段 |
|---|---|---|
| `line` | `LineCurve` | `start`, `end` |
| `arc` | `ArcCurve` | `center`, `radius`, `normal`, `xAxis`, `startAngle`, `endAngle`（弧度） |
| `ellipse` | `EllipseCurve` | `center`, `normal`, `xAxis`（长轴方向）、`majorRadius`, `minorRadius`, `startAngle`, `endAngle`（弧度） |
| `polyline` | `PolylineCurve` | `points[]`, `closed` |
| `polycurve` | `PolyCurve` | `segments[]`、`segmentDomains[]`、`continuity[]`、`closed` |
| `nurbs` | `NurbsCurve` | `degree`（次数 p）、`knots`、`controlPoints`、`weights?`、`rational`、`closed`、`periodic` |

所有曲线都有 `reversed: bool`（使用方向与几何自然方向相反）。

### 3.1 类型化曲线（R1）

曲线**按几何类型存储**，不再统一压成 NURBS + `primitive` 提示；类型本身是
编辑 / trim / join / offset / 3dm 往返的语义载体。

- **自然参数域**：`line`/`polyline` 为 `[0,1]`；`arc`/`ellipse` 为角度区间
  `[startAngle, endAngle]`（绕 `normal` 逆时针为正，要求递增；整圆/整椭圆为
  `[0, 2π)`）；`nurbs` 为结点域；`polycurve` 为各段区间首尾相接累加。
- **`EllipseCurve`**：参数化
  `P(θ) = center + a·cosθ·xAxis + b·sinθ·(normal × xAxis)`。`xAxis` 是长轴方向
  （单位向量），即“绕 `normal` 的 rotation”；`rotation()` / `from_plane_rotation()`
  按 `plane_basis` 的确定约定与角度互转。`majorRadius >= minorRadius`。
  Rhino 的 `ON_Ellipse` 只有整椭圆；本类型额外允许角度区间，用来让
  trim/split 保型（3dm 导出时整椭圆 → `ON_Ellipse`，椭圆弧 → NURBS）。
- **`PolyCurve`**：`segments[]` 每段保持自身类型；`segmentDomains[i]` 是段在总
  参数域中的区间（首尾相接、严格递增）。新建时区间长度 = 段自然域长度；
  trim/split 出的子段允许比例缩放，求值按比例映射到段内参数。
  `continuity[]` 记录相邻接点 G0/G1（长度 = 段数 - 1；空 = 全部按 G0）。
  周期 NURBS 不能作为段（`to_nurbs` 显式报错）。
- **`geom_nurbs::to_nurbs`**：`ellipse` 走有理二次精确转换；`polycurve` 逐段
  拆 Bézier → 齐次升次 → 拼接成单条 clamped NURBS（几何精确，段边界参数保持，
  接点 C0）。
- **`geom_nurbs::typed_from_nurbs(curve, tol)`**：结构 + 容差验证的**精确**
  识别，只认规范 knot 结构（一次曲线 / 每段独立有理二次 Bézier），认不出
  （自由 NURBS、一般二次 B 样条、抛物线/双曲线）返回 `None`，不拟合、不硬转。

`NurbsCurve` 的 `knots` 是**完整结点向量**：

```text
len(knots) = controlPoints.len() + degree + 1      // m = n + p + 1（0-based）
```

`weights` 仅在 `rational: true` 时存在，长度等于控制点数；非有理曲线必须为空。

**有理控制点口径（M2-A 修正）**：3dm sidecar `--breps/--breps-topology` 的
`poles` 对有理曲线是 **齐次坐标**（`[w*x, w*y]` 或 `[w*x, w*y, w*z]`），权重
另放在 `weights`；上游也允许把 `w` 追加成第 `dimension + 1` 个分量。中性层
`controlPoints` 是**欧氏坐标**：导入时除以 `w`，回写时乘回 `w`。非有理曲线
不带 `weights`，坐标原样使用。M1-B2 的 TS 侧同样按欧氏坐标消费。

## 4. 曲面

以 `kind` 区分：

| `kind` | 结构 | 关键字段 |
|---|---|---|
| `plane` | `PlaneSurface` | `origin`, `normal`, `xAxis`（`yAxis = normal × xAxis`） |
| `cylinder` | `CylinderSurface` | `origin`, `axis`, `xAxis`, `radius` |
| `cone` | `ConeSurface` | `apex`, `axis`, `xAxis`, `halfAngle` |
| `sphere` | `SphereSurface` | `center`, `radius` |
| `torus` | `TorusSurface` | `center`, `axis`, `xAxis`, `majorRadius`, `minorRadius` |
| `nurbs` | `NurbsSurface` | `degreeU/V`, `knotsU/V`, `controlPoints[u][v]`, `weights?`, `rational`, `periodicU/V` |
| `revolution` | `RevolutionSurface` | `curve`, `axisOrigin`, `axisDirection`（3dm 适配） |
| `extrusion` | `ExtrusionSurface` | `profile`, `vector`（3dm 适配） |

`NurbsSurface` 的结点数量约束：

```text
len(knotsU) = controlPoints.len()      + degreeU + 1
len(knotsV) = controlPoints[0].len()   + degreeV + 1
```

`weights` 与 `controlPoints` 同形，且仅在 `rational: true` 时存在。
`poles` 的有理口径与曲线相同：3dm sidecar 输出齐次坐标（`w` 另放在 `weights`），
中性 `controlPoints` 存欧氏坐标（导入除以 `w`，回写乘回 `w`）。

> `revolution` / `extrusion` 不在 ADR 的解析曲面清单里，但它们是 C++ sidecar
> 实际输出的 surface 变体。为了无损 round-trip，中性层原样保留；转解析曲面或
> NURBS 需要求值/节点转换，留待后续。

## 5. 校验规则与错误

`Brep::validate()` 收集全部错误后返回 `Result<(), ValidationErrors>`；
`ValidationError` 形如：

```text
loop.not-closed at faces[2].loops[0].trims[3]: trim 3 终点与下一条 trim 4 起点相距 0.002，超过容差 1e-06
```

| 错误码 | 规则 |
|---|---|
| `tolerance.non-positive` | Brep/Trim/Edge/Vertex 容差必须是有限正数 |
| `index.out-of-range` | surface/curve/trim/loop/edge/vertex/face 索引必须在表内 |
| `value.non-finite` | 点、向量、结点、角度、edge 参数域必须是有限数 |
| `vector.zero-length` | 平面法向/轴/旋转轴/拉伸向量不能为零 |
| `curve.degenerate` | 直线起点终点不能重合 |
| `curve.control-points` | 折线至少 2 点；NURBS 控制点不能为空 |
| `radius.non-positive` | 圆/弧/椭圆/圆柱/球/圆环半径必须是有限正数 |
| `ellipse.radius-order` | `majorRadius >= minorRadius`（`xAxis` 指向长轴） |
| `ellipse.sweep` | 椭圆扫角不得超过一圈（`2π`） |
| `polycurve.empty` | 复合曲线至少 1 段 |
| `polycurve.domains` | `segmentDomains` 长度必须等于段数 |
| `polycurve.continuity` | `continuity` 长度必须为 0 或段数 - 1 |
| `polycurve.domain` | 段参数域有限且严格递增 |
| `polycurve.domain-gap` | 相邻段参数域必须首尾相接 |
| `polycurve.segment-domain` | 段自然参数域长度必须为正 |
| `angle.out-of-range` | 圆锥半顶角必须在 `(0, π/2)` |
| `nurbs.degree` | 曲线/曲面次数 >= 1，控制点数 >= degree + 1 |
| `nurbs.knot-count` | `len(knots) = n + p + 1`（曲线 u/v 各自） |
| `nurbs.knot-order` | 结点向量单调不减 |
| `nurbs.knot-multiplicity` | 任一结的重数不超过 `degree + 1`（等价于 `knots[i + degree + 1] - knots[i] > 0`） |
| `nurbs.weights` | 有理曲线/曲面权重数量匹配且为有限正数 |
| `nurbs.weights-unexpected` | 非有理曲线/曲面不得带权重 |
| `trim.no-curve` | trim 至少有 `curve2d` / `curve3d` / `edge` 之一 |
| `trim.edge-curve-mismatch` | trim 的 `curve3d` 必须等于 `edges[edge].curve` |
| `trim.edge-curve-missing` | trim 有 `edge` 时必须同时有 `curve3d` |
| `edge.domain-degenerate` | `Edge.domain` 长度不能为 0 |
| `edge.domain-out-of-range` | `Edge.domain` 必须落在曲线参数域内（NURBS 可判断） |
| `loop.empty` | 环至少 1 条 trim |
| `loop.duplicate-trim` | 同一环不能重复引用同一 trim |
| `loop.not-closed` | 相邻 trim 端点距离不得超过 `max(brep.tolerance, 两 trim 容差)` |
| `face.no-loops` | 面至少 1 个环 |
| `face.outer-loop-count` | 面必须恰好 1 个 `outer` 环（outer 唯一） |
| `face-attributes.count` | `faceAttributes` 表为空或与 `faces` 等长 |
| `natural-domain.invalid` | 自然域端点有限且 `low < high` |
| `shell.empty` | 壳至少 1 个面 |
| `shell.duplicate-face` | 同一壳不能重复引用同一面 |
| `shell.face-overlap` | 一个面最多属于一个壳 |
| `shell.face-uncovered` | `topologyComplete` 时每个面必须恰好属于一个壳 |
| `shell.edge-use-count` | 闭合壳内每条边必须恰好被 2 条 trim 使用 |
| `shell.orientation` | 闭合壳内同一条边的两次使用走向必须相反（`trim.reversed XOR edge.reversed_relative_to_curve() XOR face.reversed`） |
| `flags.closed-mismatch` | `shells` 非空时，`flags.closed` 必须等于“所有 shell 都 closed” |
| `flags.solid-open` | `flags.solid=true` 必须蕴含 `flags.closed=true` |

**不做**曲面/曲线求值，因此不校验 trim 是否落在曲面上、环是否自交、shell 的
`closed` 是否**几何**正确；只在 `closed=true` 的壳上校验边使用次数与定向的**标志
自洽性**（见 2.2.1）。环闭合端点来源优先级：

1. `trim.start/end`（旧 3dm 行）；
2. 所属 edge 的起止顶点（`topology` 行；按 `trim.reversed XOR edge.domain` 选端点）；
3. clamped 3D 曲线的首末控制点。

三者都不可用时跳过该对端点检查。

## 6. 3dm sidecar 映射

输入是 C++ `bio/tools/3dm-sidecar` 的 `--breps` 行；`--breps-topology` 会在
同一行追加 `topology`。

### 6.1 Surface（两条路径共用）

| 3dm `surface.kind` | 3dm 字段 | 中性 `Surface` |
|---|---|---|
| `plane` | `origin`, `normal`, `xAxis` | `PlaneSurface`（同名） |
| `bspline` | `degreeU/V`, `poles`, `weights?`, `knotsU/V`, `multiplicitiesU/V` | `NurbsSurface`；`poles` 行优先且为齐次坐标（除以 `w`）；展开结点 |
| `revolution` | `curve`, `axis.origin`, `axis.direction` | `RevolutionSurface` |
| `extrusion` | `profile`, `vector` | `ExtrusionSurface` |

### 6.2 Curve（两条路径共用）

| 3dm `curve.kind` | 3dm 字段 | 中性 `Curve` |
|---|---|---|
| `bspline` | `degree`, `poles`, `weights?`, `knots`, `multiplicities`, `domain`, `reversed` | `NurbsCurve`；有理 `poles` 为齐次坐标（导入除以 `w`，回写乘回） |

3dm sidecar 在写 brep 前把所有 2D/3D 曲线转成 NURBS（几何真值），R3 起再
追加**加法字段** `curveType` / `typedCurve`：

| `curveType` | `typedCurve` 字段 | 中性 `Curve` |
|---|---|---|
| `line` | `start`, `end` | `LineCurve` |
| `arc` / `circle` | `center`, `normal`（2D 省略 = +Z）, `xAxis`, `radius`, `startAngle`, `endAngle` | `ArcCurve` |
| `ellipse` | `center`, `normal`（2D 省略）, `xAxis`（长轴）, `majorRadius`, `minorRadius`, `startAngle`, `endAngle` | `EllipseCurve` |
| `polyline` | `points`, `closed` | `PolylineCurve` |
| `bspline` | —（自由 NURBS / 椭圆弧 / PolyCurve） | `NurbsCurve`（兜底） |

导入规则：typed 优先；缺字段/字段非法/不是整条曲线（`domain` 是结点域真子集）
时回退 NURBS。被 edge 引用的曲线只有在**每条** edge 都带 `typedDomain` 时才
切换，`edge.domain` 随之于类型参数域取值（`typedDomain`）；否则整条曲线保持
NURBS，`edge.domain` 仍是 NURBS 参数域。

回写规则：类型化曲线写成 `kind` 即类型名的 typed-only 形态（`typedCurve`
参数对象，`reversed` 在外层）；`Nurbs` 仍写 `kind:"bspline"`；`PolyCurve`
没有单条 NURBS 表示，回写报 `UnsupportedCurve`（3dm 写回通道不接受它）。

`poles` 为 2 个分量表示 2D trim 曲线（`z=0`），3 个分量表示 3D 边曲线。
`domain` 必须是结点域 `[U[p], U[n+1]]` 内的递增子区间（edge 可能只用曲线的
一段）；中性层参数域仍由结点推导。结点压缩形式按 OCCT 口径（端点重数已 +1）
展开后 `len = 控制点数 + degree + 1`。

### 6.3 旧行：嵌套 faces（无 `topology`）

| 3dm | 中性 |
|---|---|
| `face.surface` | 每个 face 向 `surfaces` 追加一项，`Face.surface` 指向它 |
| `face.orientation` | `"forward"` → `Face.reversed=false`；`"reversed"` → `true` |
| `face.loops[].kind` | `LoopKind::Outer` / `Inner` |
| `trims[].curve2d` | 追加到 `curves`，`Trim.curve2d` 指向它 |
| `trims[].edge3d` | 追加到 `curves`，`Trim.curve3d` 指向它；其 `reversed` 同时写入 `Trim.reversed`（**副本**） |
| `trims[].start/end` | `Trim.start/end` |
| `trims[].tolerance` | `Trim.tolerance`；缺省 `1e-6` |
| `warnings` | `ImportedBrep.warnings` |
| 行级 `id/index/layer/name/color` | 忽略（中性 Brep 不存文档属性） |

该路径 `edges/vertices/shells` 为空、`flags.topologyComplete=false`；
`ImportedBrep.gaps` 返回 3 条 M0 缺口说明。

### 6.4 新行：`topology` 索引表

C++ 输出（字段顺序固定）：

```jsonc
"topology": {
  "surfaces": [ {surface…} ],                  // 与 faces[].surface 同构
  "curves":   [ {curve…} ],                    // m_C3 原始参数化
  "vertices": [ {"point":[x,y,z],"tolerance":1e-6} ],
  "edges":    [ {"curve":0,"vertexStart":0,"vertexEnd":1,
                 "tolerance":1e-6,"domain":[t0,t1]} ],
  "trims":    [ {"curve2d":{…}|null,"curve3d":0|null,"edge":0,
                 "reversed":false,"tolerance":1e-6} ],
  "loops":    [ {"kind":"outer","trims":[0,1,2,3]} ],
  "faces":    [ {"surface":0,"loops":[0],"orientation":"forward"} ],
  "shells":   [ {"faces":[0,1,2],"closed":true} ],
  "flags":    {"closed":true,"solid":true,"periodicU":false,"periodicV":false}
}
```

映射：

| 3dm `topology` | 中性 |
|---|---|
| `surfaces[i]` | `brep.surfaces[i]`（按首次出现顺序 1:1） |
| `curves[i]` | 3D 曲线，先入 `brep.curves`；随后每条 trim 的 2D 曲线依次追加 |
| `vertices[i]` | `brep.vertices[i]`；`tolerance` 缺省 `1e-6` |
| `edges[i]` | `brep.edges[i]`；`curve`/`vertexStart/End`/`tolerance`/`domain` 原样 |
| `trims[i]` | `brep.trims[i]`；`curve3d` 指向共享 3D 曲线、`edge` 指向 edge；`reversed` 转成相对曲线方向 |
| `loops[i]` | `brep.loops[i]`（`kind` + trim 索引） |
| `faces[i]` | `brep.faces[i]`（surface/loops/orientation） |
| `shells[i]` | `brep.shells[i]` |
| `flags.closed/solid/periodicU/V` | `brep.flags`；`closed/solid` 缺省 `false`，periodic 缺省 `None` |
| `warnings` | `ImportedBrep.warnings`；`gaps` 为空 |

导入时的结构检查（失败返回带 JSON 路径的 `ThreeDmError`）：

- `edges[].curve` 在 `topology.curves` 内；`vertexStart/End` 在 `vertices` 内；
- `trims[].curve3d` 在 `curves` 内；`trims[].edge` 在 `edges` 内；
- `trims[].edge` 存在时 `curve3d == edges[edge].curve`，否则报
  `trim.edge-curve-mismatch` / `trim.edge-curve-missing`；
- `trims[].curve3d` 存在但 `edge` 缺失时报 `trim.curve3d-without-edge`
  （3dm 拓扑里 3D 曲线一定挂在 edge 上）；
- `loops[].trims`、`faces[].surface/loops`、`shells[].faces` 全部在范围内。

`closed/solid` 与 shells 的一致性、面是否被 shell 覆盖等交给 `validate()`。

### 6.5 回写（`to_three_dm_json` / `to_three_dm_value`）

按 `flags.topologyComplete` 分两条路径：

**完整拓扑（`true`）**

- 先 `validate()`，避免把悬空引用/不一致拓扑写成 JSON；
- 输出旧 `faces`（重建嵌套结构，旧消费方仍可用）**和** `topology`；
- `topology.curves` 只收录被 edge 引用的 3D 曲线（按首次出现去重）；trim 的
  `curve2d` 仍内联；
- `topology.edges[].domain` 用中性 `Edge.domain`；缺省时用曲线完整参数域；
- `topology.trims[].reversed` = 中性 `Trim.reversed` XOR edge 递减方向；
- `topology.flags.periodicU/V` 仅在中性 flags 为 `Some` 时输出；
- `faces[].loops[].trims[].start/end` 由 edge 顶点/曲线端点推导。

**旧路径（`false`）**

- 只输出嵌套 `faces`；`edges`/`vertices`/`shells` 非空时返回
  `UnsupportedTopology`（提示设置 `topologyComplete=true`）；
- `curve2d.reversed` 取中性曲线自身 `reversed`；`edge3d.reversed` 取
  `Trim.reversed`；
- NURBS 完整结点向量重新压缩成 `distinct knots + multiplicities`。

两条路径都只支持 `plane` / `nurbs` / `revolution` / `extrusion` 曲面与 `nurbs`
曲线；其它变体返回可读错误。

### 6.6 Round-trip 结果

fixture（`tests/fixtures/`，都来自真实 1.73 GiB 文件同一 Brep）：

| 指标 | 旧行（faces-only） | 新行（topology） |
|---|---|---|
| 源 3dm | `230927-951-AJN-SD-3D-ENV.3dm`（1.73 GiB，不提交） | 同左 |
| sidecar 命令 | `--breps --breps-limit 1` | `--breps --breps-topology --breps-limit 1` |
| Brep 行字节 | 35,787 | 63,710 |
| faces / loops / trims | 10 / 10 / 48 | 10 / 10 / 48 |
| surfaces | 10（全 `bspline`，degree `(1,1)`） | 10（同左） |
| curves | 96（每条 trim 独立副本） | 72 = 24 条共享 3D 边曲线 + 48 条 2D |
| edges / vertices / shells | 0 / 0 / 0 | 24 / 16 / 1 |
| `trims[].reversed=true` | 24 | 24 |
| 环闭合最大间隙 | 0 | 0 |
| 中性 JSON 字节 | 41,488（debug 约 11 ms） | 32,434（共享曲线后更小，debug 约 13 ms） |
| `flags` | solid/closed false，topologyComplete false | solid/closed true，topologyComplete true，periodicU/V false |
| warnings | 0 | 1（ON 容差未设置，按 1e-6 缺省） |
| 中性 JSON round-trip | 通过（`Brep` 逐字段相等） | 通过（`Brep` 逐字段相等） |
| 3dm JSON 回写再导入 | 通过 | 通过（`Brep` 逐字段相等） |
| 校验 | 通过 | 通过 |

M2-A 另加 `tests/fixtures/brep-rational-circle.json`：单位圆（degree 2、9 个
齐次控制点 + 权重、闭合 edge），用于验证“导入除以 w、回写乘回 w”与有理曲线
求值/弧长；它不对应真实 3dm 文件，是协议 fixture。

## 7. 已知缺口 / 边界（M1-A 之后）

1. **3dm 二进制写回未实现**（M1-B）：当前只回写 sidecar JSON，不写 `.3dm`。
2. **`ON_Brep` 没有全局 periodic 标志**：所有面曲面非周期时输出 `false`；
   存在周期曲面时 C++ 省略**对应方向**的 `flags.periodicU/V` 并写 warning，不猜。
3. **容差**：真实文件里 `ON_UNSET_VALUE` 很常见；C++ 省略 `tolerance` 字段并
   写计数 warning，中性层按 `1e-6` 缺省。未继承 3dm 模型绝对容差。
4. **退化/奇异拓扑**：退化 edge（无 3D 曲线）、`ptonsrf` trim（无 2D 曲线也
   无 edge）无法用 `topology` 表达；C++ 不输出 topology，保留旧 `faces` 并写
   warning。
5. **slit / crvonsrf loop、周期 NURBS 曲面**：C++ 面级输出仍拒绝（旧行为），
   这些 Brep 的 topology 也不会出现（不半输出）。
6. **不做求值**：不校验 trim 是否落在曲面上、不自交、shell `closed` 的几何
   正确性；只做索引/方向/引用一致性校验。
7. **分析曲线/曲面**：3dm brep 行只会有 `bspline`；line/arc/polyline 与
   cylinder/cone/sphere/torus 的回写需要先转 NURBS。
8. **文档属性**：`id/name/layer/color/units` 未进入中性 Brep（后续文档层承载）。
9. **`topology` 只收录从 faces 可达的组件**：ON_Brep 里不可达的孤立
   edges/vertices/curves 不输出（不丢语义）。

## 8. M1-B 方向（3dm 写回）

- 用 OpenNURBS 构造 `ON_Brep` 并从 `topology` 索引表填 `m_S/m_C3/m_V/m_E/m_T/m_L/m_F`；
- `m_vi`/`m_bRev3d`/`m_tolerance` 由 `Edge.domain`、`Trim.reversed`、容差字段恢复；
- 壳信息不写入 3dm（ON_Brep 由面连通性推导），写回后重新计算校验；
- 补 `geo-3dm` 写回 CLI/Node API，并用本 schema 的 fixture 做 golden 回归；
- 文档 v9 的 `brep` 对象复用本 schema，补 mesh 缓存/文档属性；
- `bio-geom` TS 包按本 schema 生成类型与校验；
- 增加 50 模型 round-trip 黄金回归与 OCCT 差分。


## 9. 网格格式（M2-A，`bio-geom-mesh` v1）

`geom-sidecar --tessellate` 每个输入 Brep 输出一行：

```json
{
  "format": "bio-geom-mesh",
  "version": 1,
  "positions": [[x, y, z], ...],
  "normals": [[nx, ny, nz], ...],
  "indices": [[i0, i1, i2], ...],
  "triangleCount": 28,
  "stats": {
    "faces": 10,
    "skippedFaces": 0,
    "refinementLevel": 0,
    "weldedVertices": 32,
    "elapsedMs": 8
  }
}
```

| 字段 | 说明 |
|---|---|
| `format` | 固定 `"bio-geom-mesh"` |
| `version` | 当前 `1` |
| `positions` | `Point3[]`，顶点坐标（模型单位） |
| `normals` | `Vec3[]`，与 positions 同长；面积加权顶点法向，已归一化 |
| `indices` | `[u32;3][]`，逆时针为正面；跨面焊接后共享下标 |
| `triangleCount` | `indices.length` |
| `stats.skippedFaces` | 显式跳过的面数（原因见 stderr 警告） |
| `stats.refinementLevel` | 全局 1→4 细分轮数 `K` |
| `stats.weldedVertices` | 焊接合并掉的顶点数 |
| `stats.elapsedMs` | 该 Brep 三角化耗时 |

网格不写入中性 Brep 文档；`bio-geom` v1 Brep 仍只描述几何/拓扑。M2-B 的
文档 v9 再决定 mesh 缓存字段。三角化失败的面不会伪造三角形：`skippedFaces > 0`
且 stderr 有 `faces[i] ...` 原因；调用方应把该 Brep 视为部分网格。

### 9.1 参数域约定

- 解析曲面 `(u,v)`：
  - plane：`origin + u*xAxis + v*(normal × xAxis)`；
  - cylinder：`origin + r(cos u·x + sin u·y) + v·axis`，u∈[0,2π]；
  - sphere：`center + r(cos v·(cos u·X + sin u·Y) + sin v·Z)`，v∈[-π/2,π/2]；
  - torus：`center + (R + r cos v)(cos u·x + sin u·y) + r sin v·axis`，u/v∈[0,2π]；
  - cone/revolution/extrusion 见 `geom-nurbs::surface` 文档。
- NURBS 曲面用结点域；`periodicU/V` 为真时 `(u,v)` 按周期平移。
- trim 的 `curve2d` 必须是参数域曲线；M2-A 缺少 2D pcurve 的面会跳过。

## 10. R7 参数域字段（加法）

R7 起 3dm 契约与中性模型**显式**携带参数域/周期/接缝（缺省不写，旧 JSON 不变）。

### 10.1 曲线

```json
{
  "kind": "bspline",
  "degree": 1,
  "poles": [[0,0,0],[1,0,0]],
  "weights": null,
  "knots": [2, 5],
  "multiplicities": [2, 2],
  "domain": [2, 5],
  "reversed": false,
  "curveType": "line",
  "typedCurve": { "start": [0,0,0], "end": [1,0,0] },
  "sourceDomain": [2, 5]
}
```

| 字段 | 适用 | 说明 |
|---|---|---|
| `domain` | NURBS / typed | NURBS 参数域，必须落在结点域内；中性层以结点为权威 |
| `sourceDomain` | typed 曲线（可选） | 类型化曲线的**源**参数域；与类型自然域不同时由消费方显式映射 |
| `curveType` / `typedCurve` | typed（R3） | 不变 |
| `typedDomain`（edge） | typed edge（R3） | 不变 |

中性层内部用稀疏表 `Brep.curve_source_domains: BTreeMap<usize, [f64; 2]>` 存储，序列化时直接内联为 `curves[i].sourceDomain`（缺省时不写），反序列化同时兼容旧 v1 平行表 `curveAttributes`。
`sourceDomain` 与类型自然域不同时，`import_value` 追加一条聚合 warning，但域不丢。

### 10.2 曲面

```json
{
  "kind": "revolution",
  "curve": { "kind": "bspline", "...": "..." },
  "axis": { "origin": [0,0,0], "direction": [0,0,1] },
  "domainU": [0, 6.283185307179586],
  "domainV": [0, 1],
  "periodicU": true,
  "periodicV": false,
  "seamU": 0
}
```

| 字段 | 适用 | 说明 |
|---|---|---|
| `domainU` / `domainV` | nurbs/revolution/extrusion | 显式 u/v 参数域；NURBS 必须与结点域一致（`surface.domain-mismatch`） |
| `periodicU` / `periodicV` | nurbs/revolution/extrusion | 周期标志；周期 NURBS 曲面 sidecar 仍显式不支持（不伪造 true） |
| `seamU` / `seamV` | 周期方向 | 接缝参数 = 自然域起点 |

**u/v 约定差异**：`ON_Extrusion` 的 u = 轮廓参数、v = 路径参数；中性
`ExtrusionSurface` 的 u = 沿 `vector` 的比例、v = 轮廓参数。IO 在边界交换
（`3dm.domainU → vDomain`、`3dm.domainV → uDomain`），revolution 不交换。
中性侧字段：`RevolutionSurface.uDomain/vDomain`、`ExtrusionSurface.uDomain/vDomain`
（均 `Option`，缺省按“整周/轮廓自然域”或“u 无界”推导）。

### 10.3 查询 API

`Curve::domain()`、`Surface::natural_domain()` / `periodic()` / `seam()` /
`domain_info()`；重参数化与规范域见 `geom-nurbs::reparam`
（`reparameterize_curve/surface`、`normalize_domain`、`domain_is_natural`）。
详见 `docs/r7-parameterization.md`。

## 11. Model NDJSON 协议收口（ADR-0001 Phase 1）

外层传输保持 `geom-sidecar --model` NDJSON，对象与快照契约在 Phase 1 做了以下轻量收口（所有旧名与 `@1` 格式继续双读兼容）：

- **快照编解码 `geom-brep@2`**：
  - `capture_snapshot` / `brep.capture` 默认输出 `codec: "geom-brep@2"`，其中 `data` 为结构化 `Brep` JSON 对象（不再对 JSON 再做 Base64 套壳；`dataBase64` / `geom-brep@1` 双读兼容）；
  - 可选参数 `includeSummary: false` 可跳过附带的 `topology` 摘要计算（如仅持久化快照时节省一次三角化）。
- **统一基础操作**：
  - 统一 `tessellate`（支持 `id` 跨 `body`/`brep`/`surface`/`shape`、`flat: true` 返回一维数组、`includeEdges: true` 携带 `edges`、输出 `faceCount` 与原生 `faceOfTriangle`）、统一 `raycast`、统一 `dispose`；
  - 既有 `body.tessellate` / `brep.tessellate` / `surface.tessellate` / `shape.tessellate` 及各命名空间 `raycast` / `dispose` 继续保留为别名。

## 12. 二进制帧 IPC 协议（ADR-0001 Phase 2 路线 A，`--model --frame`）

启动 `geom-sidecar --model --frame` 时，stdin/stdout 由 NDJSON 文本切换为 `BIOF` v1 长度前缀二进制帧，消除百万级浮点 JSON 格式化与解析开销：

- **16 字节对齐帧头（全小端）**：
  `magic = b"BIOF"`（4B）| `version = 1`（1B）| `flags`（1B）| `reserved`（2B）| `meta_len: u32 LE`（4B）| `bin_len: u32 LE`（4B）
- **载荷布局**：`meta` UTF-8 JSON + `0..3` 字节零填充（保证 `bin` 起始按 4 字节对齐）+ `bin`（小端连续原始 `f32`/`u32` 数组）。
- **网格帧语义**：`tessellate` / `surface.tessellate` / `shape.tessellate` / `brep.tessellate` 返回 `binaryMesh: { positionsFloats, normalsFloats, indicesInts, faceOfTriangleInts, edgePointFloats }`（`edges[]` 只保留 `pointCount` 与 `faceIds`），全部顶点/法线/边点以小端 `f32`、下标/面号以小端 `u32` 依次写入 `bin`。
- **`status` 识别**：`--frame` 模式下 `status` 额外携带 `"framing": "bio-frame@1"`。
