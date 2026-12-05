# geom-core schema（M0，v1）

本文是 `geom-core` 中性几何 JSON 的字段规范、与 OpenNURBS `ON_Brep` 的对照、
3dm sidecar 映射以及 M0 已知缺口。实现见 `crates/geom-core`，测试见
`crates/geom-core/tests/fixture_roundtrip.rs` 与 `crates/geom-sidecar/tests/cli.rs`。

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

```json
{
  "surfaces": [ ... ],
  "curves": [ ... ],
  "trims": [ ... ],
  "loops": [ ... ],
  "faces": [ ... ],
  "edges": [],
  "vertices": [],
  "tolerance": 1e-6,
  "flags": { "solid": false, "closed": false, "topologyComplete": false }
}
```

| 字段 | 类型 | 对应 ON_Brep | 说明 |
|---|---|---|---|
| `surfaces` | `Surface[]` | `m_S` | 曲面表 |
| `curves` | `Curve[]` | `m_C2` + `m_C3` | M0 把 2D/3D 曲线合并成一张表，trim 用索引区分 |
| `trims` | `Trim[]` | `m_T` | 参数域 trim |
| `loops` | `Loop[]` | `m_L` | 环 |
| `faces` | `Face[]` | `m_F` | 面 |
| `edges` | `Edge[]` | `m_E` | M0 从 3dm 导入时为空 |
| `vertices` | `Vertex[]` | `m_V` | M0 从 3dm 导入时为空 |
| `tolerance` | f64 | `m_tolerance` | 全局建模容差 |
| `flags.solid` | bool | `m_bSolid` 等 | 是否闭合实体 |
| `flags.closed` | bool | — | 是否闭合（实体/壳） |
| `flags.topologyComplete` | bool | — | 是否有完整 edges/vertices/shells；3dm 导入为 `false` |

### 2.1 Trim

```json
{
  "curve2d": 0,
  "curve3d": 1,
  "edge": null,
  "reversed": false,
  "tolerance": 1e-6,
  "start": [0.0, 0.0, 0.0],
  "end": [1.0, 0.0, 0.0]
}
```

| 字段 | 对应 ON_Brep | 说明 |
|---|---|---|
| `curve2d` | `m_c2i` | 2D `(u,v)` 曲线索引 |
| `curve3d` | `m_ei` / `m_C3` | 3D 边曲线索引；M0 是边曲线副本 |
| `edge` | `m_ei` | edge 索引；M0 为空 |
| `reversed` | `m_bRev3d` | 使用方向是否与曲线自然方向相反 |
| `tolerance` | `m_tolerance[2]` | trim 容差 |
| `start` / `end` | — | **3dm 适配扩展**：sidecar 提供的 3D 端点，用于环闭合校验/回写；非 3dm 来源可留空 |

### 2.2 Loop / Face / Edge / Vertex

| 结构 | 字段 | 对应 ON_Brep |
|---|---|---|
| `Loop` | `kind` (`outer`/`inner`), `trims: usize[]` | `m_type`, `m_ti` |
| `Face` | `surface`, `loops: usize[]`, `reversed` | `m_si`, `m_li`, `m_bRev` |
| `Edge` | `curve`, `vertexStart?`, `vertexEnd?`, `tolerance` | `m_c3i`, `m_vi[2]`, `m_tolerance` |
| `Vertex` | `point`, `tolerance` | `m_V`, `m_tolerance` |

## 3. 曲线

以 `kind` 区分：

| `kind` | 结构 | 关键字段 |
|---|---|---|
| `line` | `LineCurve` | `start`, `end` |
| `arc` | `ArcCurve` | `center`, `radius`, `normal`, `xAxis`, `startAngle`, `endAngle`（弧度） |
| `polyline` | `PolylineCurve` | `points[]`, `closed` |
| `nurbs` | `NurbsCurve` | `degree`（次数 p）、`knots`、`controlPoints`、`weights?`、`rational`、`closed`、`periodic` |

所有曲线都有 `reversed: bool`（使用方向与几何自然方向相反）。

`NurbsCurve` 的 `knots` 是**完整结点向量**：

```text
len(knots) = controlPoints.len() + degree + 1      // m = n + p + 1（0-based）
```

`weights` 仅在 `rational: true` 时存在，长度等于控制点数；非有理曲线必须为空。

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

> `revolution` / `extrusion` 不在 ADR 的解析曲面清单里，但它们是 C++ sidecar
> 实际输出的 surface 变体。为了 M0 **无损 round-trip**，中性层先原样保留；
> M1 再决定转解析曲面或 NURBS（需要求值/节点转换）。

## 5. 校验规则与错误

`Brep::validate()` 收集全部错误后返回 `Result<(), ValidationErrors>`；
`ValidationError` 形如：

```text
loop.not-closed at faces[2].loops[0].trims[3]: trim 3 终点与下一条 trim 4 起点相距 0.002，超过容差 1e-06
```

| 错误码 | 规则 |
|---|---|
| `tolerance.non-positive` | Brep/Trim/Edge/Vertex 容差必须是有限正数 |
| `index.out-of-range` | surface/curve/trim/loop/edge/vertex 索引必须在表内 |
| `value.non-finite` | 点、向量、结点、角度必须是有限数 |
| `vector.zero-length` | 平面法向/轴/旋转轴/拉伸向量不能为零 |
| `curve.degenerate` | 直线起点终点不能重合 |
| `curve.control-points` | 折线至少 2 点；NURBS 控制点不能为空 |
| `radius.non-positive` | 圆/弧/圆柱/球/圆环半径必须是有限正数 |
| `angle.out-of-range` | 圆锥半顶角必须在 `(0, π/2)` |
| `nurbs.degree` | 曲线/曲面次数 >= 1，控制点数 >= degree + 1 |
| `nurbs.knot-count` | `len(knots) = n + p + 1`（曲线 u/v 各自） |
| `nurbs.knot-order` | 结点向量单调不减 |
| `nurbs.weights` | 有理曲线/曲面权重数量匹配且为有限正数 |
| `nurbs.weights-unexpected` | 非有理曲线/曲面不得带权重 |
| `trim.no-curve` | trim 至少有 `curve2d` / `curve3d` / `edge` 之一 |
| `loop.empty` | 环至少 1 条 trim |
| `loop.duplicate-trim` | 同一环不能重复引用同一 trim |
| `loop.not-closed` | 相邻 trim 端点距离不得超过 `max(brep.tolerance, 两 trim 容差)` |
| `face.no-loops` | 面至少 1 个环 |
| `face.outer-loop-count` | 面必须恰好 1 个 `outer` 环（outer 唯一） |

M0 **不做**曲面/曲线求值，因此不校验 trim 是否落在曲面上、环是否自交；
环闭合端点优先用 `trim.start/end`，其次用 clamped 3D 曲线的首末控制点，
两者都不可用时跳过该对端点检查。

## 6. 3dm sidecar 映射

输入是 C++ `bio/tools/3dm-sidecar` 的 `--breps` 行：

```json
{"type":"object","kind":"brep","id":"…","index":0,
 "faces":[{"surface":{...},"orientation":"forward",
           "loops":[{"kind":"outer","trims":[
             {"curve2d":{...},"edge3d":{...},"start":[...],"end":[...],"tolerance":1e-6}
           ]}]}],
 "warnings":[]}
```

### 6.1 Surface

| 3dm `surface.kind` | 3dm 字段 | 中性 `Surface` |
|---|---|---|
| `plane` | `origin`, `normal`, `xAxis` | `PlaneSurface`（同名） |
| `bspline` | `degreeU/V`, `poles`, `weights?`, `knotsU/V`, `multiplicitiesU/V` | `NurbsSurface`；`poles` 行优先；展开结点 |
| `revolution` | `curve`, `axis.origin`, `axis.direction` | `RevolutionSurface` |
| `extrusion` | `profile`, `vector` | `ExtrusionSurface` |

### 6.2 Curve

| 3dm `curve.kind` | 3dm 字段 | 中性 `Curve` |
|---|---|---|
| `bspline` | `degree`, `poles`, `weights?`, `knots`, `multiplicities`, `domain`, `reversed` | `NurbsCurve` |

3dm sidecar 在写 brep 前把所有 2D/3D 曲线转成 NURBS，所以 M0 的 brep 行只会
出现 `bspline`。`poles` 为 2 个分量表示 2D trim 曲线（`z=0`），3 个分量表示
3D 边曲线。`domain` 仅用于和结点域做一致性检查，中性层不单独存；参数域由
`[U[p], U[n+1]]` 推导。结点压缩形式按 OCCT 口径（端点重数已 +1）展开后
`len = 控制点数 + degree + 1`。

### 6.3 Trim / Loop / Face

| 3dm | 中性 |
|---|---|
| `face.surface` | 每个 face 向 `surfaces` 追加一项，`Face.surface` 指向它 |
| `face.orientation` | `"forward"` → `Face.reversed=false`；`"reversed"` → `true` |
| `face.loops[].kind` | `LoopKind::Outer` / `Inner` |
| `trims[].curve2d` | 追加到 `curves`，`Trim.curve2d` 指向它 |
| `trims[].edge3d` | 追加到 `curves`，`Trim.curve3d` 指向它；其 `reversed` 同时写入 `Trim.reversed` |
| `trims[].start/end` | `Trim.start/end` |
| `trims[].tolerance` | `Trim.tolerance`；缺省 `1e-6` |
| `warnings` | `ImportedBrep.warnings` |
| 行级 `id/index/layer/name/color` | 忽略（M0 中性 Brep 不存文档属性） |

### 6.4 回写（`to_three_dm_json` / `to_three_dm_value`）

- 按 `faces → loops → trims` 重建嵌套结构；
- `curve2d.reversed` 取中性曲线自身的 `reversed`；`edge3d.reversed` 取 `Trim.reversed`
  （sidecar 的 edge3d 方向就是 trim 在 loop 中的方向）；
- `start/end` 优先用 `Trim.start/end`，否则用 clamped 3D 曲线端点；
- NURBS 完整结点向量重新压缩成 `distinct knots + multiplicities`；
- 只支持 `plane` / `nurbs` / `revolution` / `extrusion` 曲面与 `nurbs` 曲线；
  其它变体返回可读错误（M1 转 NURBS 后再扩展）；
- `edges`/`vertices` 非空时拒绝回写（3dm sidecar JSON 没有对应结构）。

### 6.5 Round-trip 结果

fixture（见 `tests/fixtures/`）：

| 指标 | 值 |
|---|---|
| 源 3dm | `230927-951-AJN-SD-3D-ENV.3dm`（1.73 GiB，不提交） |
| Brep 行字节 | 35,787 |
| faces | 10 |
| loops | 10（全 outer） |
| trims | 48（每条都有 curve2d + edge3d） |
| surfaces | 10（全 `bspline`，degree `(1,1)`） |
| curves | 96（全 `bspline`） |
| edges / vertices | 0 / 0（M0 缺口） |
| `trims[].reversed=true` | 24 |
| 环闭合最大间隙 | 0 |
| 中性 JSON 字节 | 41,488（单行；debug 版 sidecar 约 12 ms） |
| 中性 JSON round-trip | 通过（`Brep` 逐字段相等） |
| 3dm JSON 回写再导入 | 通过（`Brep` 逐字段相等） |
| 校验 | 通过 |

## 7. 已知缺口（M0）

1. **完整拓扑缺失**：3dm sidecar 只输出 face/loop/trim，没有全局
   `edges`/`vertices`/`shells`。导入后 `edges=[]`、`vertices=[]`、
   `flags.topologyComplete=false`；M1 扩展 C++ sidecar 后再填。
2. **共享关系丢失**：每条 trim 的 3D 曲线是边曲线副本，不是共享 edge；
   每个 face 的曲面单独一份，同一曲面被多面共享的信息丢失。
3. **closed/periodic/solid 标志缺失**：sidecar 未输出，M0 一律 `false`；
   `closed/periodic` 需要 M1 由 sidecar 或后续求值补齐。
4. **`domain` 不存**：只校验输入 domain 与结点域一致，中性层由结点推导。
5. **2D 曲线用 3D 结构**：`z=0`；回写时强制校验 `z == 0`。
6. **分析曲线/曲面**：3dm brep 行只会有 `bspline`；line/arc/polyline 与
   cylinder/cone/sphere/torus 的回写需要先转 NURBS（M1）。
7. **文档属性**：`id/name/layer/color/units` 未进入中性 Brep（后续文档层承载）。
8. **容差策略**：导入全局容差固定 `1e-6`，trim 缺省 `1e-6`；未继承 3dm 单位/
   模型容差。M1 需要与主仓统一容差策略。
9. **不做求值**：不校验 trim 是否落在曲面上、不自交、不判断 outer/inner 几何
   方向是否真的正确。

## 8. M1 方向

- 扩展 C++ `3dm-sidecar`：输出全局 surfaces/curves/edges/vertices/loops/trims/
  faces 索引表（或至少 edges/vertices），补 `closed/solid/periodic`；
- 若 sidecar 仍不输出拓扑，则在 Rust 侧用 trim 3D 端点 + 容差并查集重建
  edges/vertices（需要同时处理非 clamped 曲线与退化 trim）；
- 文档 v9 的 `brep` 对象直接复用本 schema，补 mesh 缓存/文档属性；
- `bio-geom` TS 包按本 schema 生成类型与校验；
- 增加 50 模型 round-trip 黄金回归与 OCCT 差分。
