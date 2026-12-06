# R7：曲线/曲面参数化补齐

> 范围：geom-core / geom-nurbs / geom-ops / 3dm 契约（C++ sidecar + geom-core IO）。
> 约束：不 commit/push、净室、不改 geom-mesh 算法、不伪造域；不能保域的地方
> 显式 unsupported / warning。完成度与限制见 §7。

## 1. 域查询 API（geom-core）

统一入口，避免“查询 / 求值 / 3dm IO”各写一份域定义：

| API | 返回 | 说明 |
|---|---|---|
| `Curve::natural_domain()` | `Option<[f64;2]>` | 类型自然域（既有） |
| `Curve::domain()` | `Option<[f64;2]>` | R7 统一入口，与 `natural_domain` 同值 |
| `Curve::is_periodic()` | `bool` | 参数按周期回绕（不是仅几何闭合） |
| `Surface::natural_domain()` | `Option<([f64;2],[f64;2])>` | u/v 域；无界方向 `±∞`，plane 整体 `None` |
| `Surface::periodic()` | `(bool,bool)` | u/v 是否周期 |
| `Surface::seam()` | `(Option<f64>,Option<f64>)` | 周期方向接缝 = 自然域起点 |
| `Surface::domain_info()` | `SurfaceDomainInfo` | 上述四项的合并快照（可 serde） |
| `NurbsSurface::knot_domain()` | `Option<([f64;2],[f64;2])>` | 直接从结点取域 |

类型化曲线自然域（与 R1/R3 一致）：

- `Line` / `Polyline`：`[0,1]`；
- `Arc` / `Ellipse`：`[startAngle, endAngle]`（整圆/整椭圆 `[0,2π]`）；
- `PolyCurve`：`segmentDomains` 首尾相接的总区间（全局参数域）；
- `Nurbs`：结点域 `[U[p], U[n+1]]`。

曲面：

- plane 无界（`natural_domain() == None`）；
- cylinder/cone：u 一周期、v 无界；sphere：u 一周期、v `[-π/2,π/2]`；
- torus：u/v 各一周期；
- revolution：u 一周期（显式 `uDomain` 优先）、v = 轮廓自然域（显式 `vDomain` 优先）；
- extrusion：u = 沿 `vector` 的比例（显式 `uDomain` 优先，缺省无界）、v = 轮廓自然域；
- NURBS：结点域，`periodicU/V` 原样暴露。

`Face.naturalDomain` 仍保存在 `Brep.face_attributes`（M4.1）；R7 补了曲线侧的平行表
`Brep.curve_attributes`（`sourceDomain: Option<[f64;2]>`），空表不落盘，旧 JSON 逐字节不变。

## 2. 重参数化（geom-nurbs）

```rust
reparameterize_curve(curve, new_domain) -> NurbsResult<Curve>
reparameterize_curve_with_plan(curve, new_domain) -> NurbsResult<(Curve, ReparameterizePlan)>
reparameterize_surface(surface, u_domain, v_domain) -> NurbsResult<Surface>
reparameterize_surface_with_plan(...) -> NurbsResult<(Surface, ReparameterizePlan)>
normalize_domain(curve) -> NurbsResult<Curve>          // 归一到规范域
domain_is_natural(curve) -> bool
normalize_surface_domain(surface) / surface_domain_is_natural(surface)
```

| 输入 | 策略（`ReparameterizePlan`） | 精确性 |
|---|---|---|
| NURBS 曲线/曲面 | `KnotAffine`：结点仿射 `k' = a + (k-k0)·scale` | 逐点精确（B-spline 基函数在仿射参数变换下不变） |
| `PolyCurve` | `SegmentDomains`：仿射映射所有段域，段类型/连续性/闭合保留 | 精确（段内映射按比例，几何不变） |
| `Line` / `Polyline` | `RebuildNurbs`：先 `to_nurbs`（精确），再结点仿射；结果类型变 `Nurbs` | 精确 |
| `Arc` / `Ellipse` | 目标域 = 自然角度域 → `Identity`；否则 **unsupported** | 角度是类型参数；换域无法在保角语义下仿射表达 |
| `Revolution` / `Extrusion` | `SurfaceDomain`：只写显式 `uDomain`/`vDomain`，求值/导数按链式映射回内在参数 | 精确 |
| plane/cylinder/cone/sphere/torus | 目标域 = 自然域 → `Identity`；否则 **unsupported** | 解析参数化不可存储 |

规范域（`domain_is_natural`）：Line/Polyline `[0,1]`；Arc/Ellipse 角度区间；
PolyCurve 各段自然域长度累加、首段从 0 起；NURBS `[0,1]`（非 `[0,1]` 的结点域仍合法，
只是“未归一”）。`normalize_domain` 对 NURBS/PolyCurve 精确归一；类型化曲线本来就在
规范域上，原样返回。

`Surface::natural_domain` 与 `geom_nurbs::surface_domain` 现在是同一实现
（后者委托前者），避免两套口径漂移。

## 3. trim / split / join 的域语义（geom-ops）

新增映射结构（不改变既有 `split_curve` / `trim_curve` 签名）：

```rust
struct CurveDomainMap {
    source_domain: [f64;2],   // 结果在父曲线参数域中的区间
    result_domain: [f64;2],   // 结果自身的自然域
    scale: f64, offset: f64,  // source = offset + scale·result
}
split_curve_with_domains(curve, t) -> (MappedCurve, MappedCurve)
trim_curve_with_domains(curve, start, end, mode) -> Vec<MappedCurve>
```

规则：

| 曲线 | split | trim(Keep) | trim(Remove) |
|---|---|---|---|
| NURBS | 两段域 = `[d0,t]` / `[t,d1]`（父域子区间，不归一） | 保留区间 `[a,b]` | 两侧区间，各自保留父参数 |
| Arc/Ellipse | 角度区间 `[a0,t]` / `[t,a1]` | 同上 | 同上 |
| PolyCurve | 段域保留父全局区间，分割点成为右段起点 | 子曲线保留父全局区间 | 两侧同左 |
| Line/Polyline | 结果自然域回到 `[0,1]`；用 `CurveDomainMap` 记录父区间 | 同左 | 同左 |

`join` 的变化：输入里的 `PolyCurve` 被**摊平**成段序列，结果 `segmentDomains`
按“每段原区间长度”连续排列并整体平移到 0 起（`source = 0 + span` 结构），因此
“trim 过的 NURBS/PolyCurve 再 join”仍能看出每段原来占多长参数区间。接点连续性
仍按几何重新检查（`polycurve_continuity`），不伪造 G1。

面域：

- trim 只改环，不动 `faceAttributes.naturalDomain`；`face_natural_domain` 在 trim
  前后返回同一个父曲面域；
- untrim 用 trim 历史恢复原环，并恢复同一自然域；
- split face 的两半各自记录自己的参数域（左半 `[0,u]`、右半 `[u,U]`，v 保持父域），
  并集 = split 前父域；两者都不伪造“整张父域”；
- 构造实体（拉伸/旋转/扫掠）的每个 face 都有可查询自然域；`face_natural_domain`
  对旋转实体返回“u 一个整周期 + seam=0”。

## 4. 3dm 契约

### 4.1 C++ sidecar（读 `import.cpp`）

| 对象 | 新字段（加法） | 说明 |
|---|---|---|
| NURBS 曲线（`kind:"bspline"`） | `domain`（既有） | NURBS 参数域；`sourceDomain` 只对 typed 曲线追加 |
| typed 曲线（Brep/普通 object） | `sourceDomain: [a,b]` | 源 NURBS 参数域；普通曲线行与 `--breps-topology` 的 `topology.curves[]` 都输出 |
| NURBS 曲面 | `domainU` / `domainV` / `periodicU` / `periodicV`（周期时 `seamU`/`seamV`） | 域名与 `surface.Domain(0/1)` 一致；周期 NURBS 曲面仍按既有能力**显式不支持**（不伪造 periodic） |
| revolution | `domainU`（=角度域=`m_t`）、`domainV`（轮廓域）、`periodicU:true`、`seamU` | 整周 + `m_t == m_angle` 才输出（旧判定不变） |
| extrusion | `domainU`（=轮廓参数域=`Domain(0)`）、`domainV`（=路径域=`Domain(1)`）、`periodicU/V:false` | 与 OpenNURBS `ON_Extrusion` 的 u/v 约定一致 |

### 4.2 geom-core IO（`crates/geom-core/src/io/three_dm.rs`）

- 曲线：NURBS 域由结点保存；读到 `domain` 只做“落在结点域内”的校验，中性层仍以
  结点为权威。typed 曲线读 `sourceDomain`（没有则回退 `domain` / 结点域），记录到
  `Brep.curve_attributes[i].source_domain`；回写时作为 `sourceDomain` 输出。源域与类型
  自然域不同时给**一条聚合 warning**（不是逐条刷屏），域本身不丢。
- 曲面：`domainU/V` 必须与展开后的结点域一致，否则 `surface.domain-mismatch`；
  `periodicU/V` 原样写入 `NurbsSurface`。revolution/extrusion 的显式域存进
  `RevolutionSurface/ExtrusionSurface.u_domain/v_domain`（加法字段）。
- **u/v 约定**：`ON_Extrusion` 的 u 是轮廓参数、v 是路径参数；中性
  `ExtrusionSurface` 的 u 是“沿 vector 的比例”、v 是轮廓参数，所以 IO 在边界处
  **交换**：3dm `domainU → v_domain`、3dm `domainV → u_domain`。revolution 的 u/v
  语义一致，不交换。
- 无法保域：NURBS 周期曲面（sidecar 既有能力缺口）、无 `sourceDomain` 的旧 typed
  数据按类型自然域处理，并在文档/报告里写明，不伪造。

## 5. 数值

测试断言与结果（全部相对误差）：

| 项 | 断言 | 结果 |
|---|---|---|
| NURBS 曲线重参数化求值点 | `distance ≤ 1e-12`（11 个采样） | 通过 |
| NURBS 曲面重参数化求值点 | `distance ≤ 1e-12`（5×5 网格） | 通过 |
| PolyCurve 段域仿射后求值点 | `distance ≤ 1e-12`（11 个采样） | 通过 |
| Revolution/Extrusion 显式域求值 | `distance ≤ 1e-12` | 通过 |
| split/trim 后同参数求值 | `distance ≤ 1e-15`（NURBS 参数不变） | 通过 |
| 3dm 曲线域 round-trip | 结点/域逐位相等（`serde_json float_roundtrip`） | 通过 |
| 3dm 曲面域 round-trip | `|Δ| ≤ 1e-12`（sidecar `compare_topology.py`） | 通过 |
| typed 曲线 sourceDomain round-trip | 逐位相等 | 通过 |
| 3dm 周期/接缝 | `domainU=[0,2π]`、`seamU=0`、`periodicU=true` | 通过 |

覆盖测试：

- `crates/geom-nurbs/src/reparam.rs`（9 个单测：策略/求值不变/unsupported）；
- `crates/geom-nurbs/tests/r7_domain_api.rs`（4 个：域查询一致、周期跨 seam、PolyCurve 归一）；
- `crates/geom-ops/tests/r7_domains.rs`（11 个：split/trim/join/面域/构造实体/周期曲面）；
- `crates/geom-core`：`surface.rs`/`brep.rs`/`io::three_dm` 新增 8 个单测（域信息、
  curveAttributes、NURBS/typed/曲面 3dm round-trip、mismatch 拒绝）；
- `bio/tools/3dm-sidecar/test/r7-domains.sh`（5 项：RevSurface/Extrusion 域、typed
  sourceDomain、二次写回域不丢）。

## 6. 与既有契约的关系

- R2/R3 typed 曲线：类型、`typedCurve`、`typedDomain` 字段与切换规则不变；
  `sourceDomain` 是**追加可选字段**，旧消费方忽略即可。中性层仍是“typed 优先，
  缺 typedDomain/子区间/非法时回退 NURBS”。
- R5 blocks/组字段：未改动。
- R1 类型化编辑：`split_curve`/`trim_curve` 签名与返回类型不变，新增的 `_with_domains`
  是加法 API。
- `Face.naturalDomain`（M4.1）语义不变；新增曲线平行表同样“空表不序列化”。

## 7. 限制（如实）

1. **periodic NURBS 曲线/曲面**：C++ sidecar 读路径仍显式拒绝（既有能力缺口），
   因此 3dm 里不会出现周期 NURBS 的域字段；周期曲线跨 seam 的重参数化只在
   进程内 API/测试覆盖。周期 NURBS 曲面写回时 `periodicU/V` 不会凭空置 true。
2. **Arc/Ellipse 重参数化**：角度是类型自然参数，换到任意 `[a,b]` 无法在“角度线性”
   语义下仿射表达，显式 `unsupported`；需要自由参数化时先转 NURBS。
3. **解析曲面（plane/cylinder/cone/sphere/torus）**：参数化不可存储，只能恒等；
   换域显式 `unsupported`。
4. **On_Extrusion 的域**：3dm 只表达有限路径域（`Domain(1)` 由路径长度决定）；核心
   构造的“无限拉伸曲面”写 3dm 后域会具体化为 `[0, |vector|]`。3dm 读入的 canonical
   域 round-trip 精确，但“无界 → 有限”这一层无法保持。
5. **闭合 Polyline 的非自然域**：闭合折线转 NURBS 是周期曲线，结点窗口的域仿射
   需要另写周期窗口换算（本轮未做）；闭合折线按 3dm 自然域 `[0, n]` 输出，非自然域
   给出 warning。开放折线支持精确换域。
6. **面域**：split face 的两半记录各自参数域（不是父域）；这是“可查询的域”而不是
   “两半都声称拥有整张父域”。布尔/圆角/抽壳后的 face 域通过既有
   `face_natural_domain` 兜底（记录缺失时由外环/曲面域推导），本轮未逐算子新增
   记录字段。
7. **sidecar-write 通道**：`--write-brep-json` 对 revolution/extrusion 仍按 canonical
   域重建（`m_angle/m_t=[0,2π]`、路径长度域）；非 canonical 的显式域在写回时被重置
   为 canonical，读回后与写前不同——这是既有写回能力缺口，R7 未扩展到“按域重建
   ON_RevSurface/ON_Extrusion”。
8. **JSON 体积**：普通 3dm 曲线行追加 `sourceDomain`（每条约 30 字节）；全量 206 MiB
   夹具的体积/RSS 未重测（本轮未跑真实大文件）。

## 8. 复现命令

```bash
# geom-rs
export PATH="$HOME/.cargo/bin:$PATH"
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace

# C++ sidecar
cmake --build tools/3dm-sidecar/build/cmake --target 3dm-sidecar -j8
bash tools/3dm-sidecar/test/write-brep.sh      # 22 项
bash tools/3dm-sidecar/test/typed-curves.sh    # 3 项
bash tools/3dm-sidecar/test/r5-blocks.sh       # 8 项
bash tools/3dm-sidecar/test/r7-domains.sh      # 5 项（R7 新增）
```
