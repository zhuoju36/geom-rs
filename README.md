# geom-rs

净室 Rust 几何内核：**NURBS / B-Rep / 网格** 的存储、求值、编辑与高级算子。

- 许可：**MIT OR Apache-2.0**（净室实现，不复制 OCCT 源码）；
- 定位：独立仓库，与 `fem-rs` 同工程约定；3dm 二进制 IO 仍由 C++ `3dm-sidecar`
  （OpenNURBS）负责，Rust 侧只消费/产出中性结构；
- 关联：ADR-0060 / `geom-kernel-plan.md`（主仓 `bio/docs`）。

当前里程碑：**M4.4 sweep1/sweep2/rail revolve + 定半径圆角/倒角 + 基础抽壳**
（在 M4.3 平面体布尔、M4.2 构造/封盖、M4.1 面 trim、M4.0 C-S 求交、M3.5 水密
之上）。M0/M1-A 的数据模型、完整拓扑与 3dm 中性 JSON 闭环保持兼容。

## crate 列表

| crate | M2-A 状态 | 职责 |
|---|---|---|
| [`geom-core`](crates/geom-core) | **实现** | 数学基础、容差、曲线/曲面/B-Rep 数据模型、校验、`bio-geom` v1 JSON、3dm 中性结构适配（含有理齐次控制点修正） |
| [`geom-nurbs`](crates/geom-nurbs) | **实现（M4.3 S-S）** | NURBS/解析曲线曲面求值、导数、弧长、最近点、折线化、结点插入/分裂、曲线求交、解析曲面-曲面求交（M4.0/M4.3） |
| [`geom-mesh`](crates/geom-mesh) | **实现** | 逐面裁剪三角化、孔洞/周期接缝、焊接、质量检查、LOD |
| [`geom-sidecar`](crates/geom-sidecar) | **M2 原型** | NDJSON：3dm Brep 行 → 校验 → 中性 JSON / `bio-geom-mesh` 网格 + 统计 |
| [`geom-brep`](crates/geom-brep) | 空壳 | B-Rep 构建/编辑/缝合/质量属性（后续）；模型暂在 `geom-core` |
| [`geom-ops`](crates/geom-ops) | **实现（曲线/面编辑 + 构造 + 扫掠）** | 曲线 split/trim/join/extend/offset、面 trim/untrim/split/join/explode/孔、曲面投影与面积（M4.0/M4.1）、extrude/revolve/loft 构造与封盖实体（M4.2）、sweep1/sweep2/rail revolve（M4.4，M5.3 扩展闭合轨道/闭合截面/径向缩放与扭转） |
| [`geom-adv`](crates/geom-adv) | **实现（M4.3 布尔 + M4.4 圆角/倒角/抽壳）** | 平面体 union/intersection/difference（S-S 求交驱动）、定半径圆角/定距倒角/基础抽壳（凸平面体）、Brep 装配/退化校验；NURBS 布尔/变半径/复杂角部留 M5（M4–M5） |
| [`geom-kernel`](crates/geom-kernel) | 空壳 | 算子注册、backend 路由/回退、能力协商（M3） |
| [`geom-wasm`](crates/geom-wasm) | 空壳 | 可选 wasm 绑定（M3+） |

## 构建与测试

需要 Rust >= 1.80（`rust-toolchain.toml` 使用 stable）。若 `cargo` 不在默认
PATH（例如只装了 `~/.cargo/bin`）：

```sh
export PATH="$HOME/.cargo/bin:$PATH"

cargo build --workspace
cargo test --workspace
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
```

CI：[`.github/workflows/ci.yml`](.github/workflows/ci.yml) 执行 fmt / clippy / test。

统一内核算例库（15 个功能、133 例，解析/OCCT 参考预计算，一键 fast/full）：

```sh
node tests/corpus/runners/run-all.mjs run-fast   # CI 子集（无 OCCT 依赖）
node tests/corpus/runners/run-all.mjs run-full   # 全量 + 写 reports/
```

详见 [`tests/corpus/README.md`](tests/corpus/README.md)。

## 快速开始

从 3dm 提取一个 Brep（只需要一次，约 35 s；1.73 GiB 源文件不提交）：

```sh
/path/to/3dm-sidecar model.3dm --breps --breps-limit 1 > /tmp/breps.ndjson

# 逐行规范化；非 brep 行跳过，统计写 stderr
cargo run -p geom-sidecar -- --input /tmp/breps.ndjson --stats > /tmp/breps.geom.ndjson
```

输出每行：

```json
{"format":"bio-geom","version":1,"brep":{"surfaces":[...],"curves":[...],...}}
```

三角化（M2-A）：

```sh
cargo run -p geom-sidecar --release -- --input /tmp/breps.ndjson \
  --tessellate --deflection 0.5 --max-triangles 1000000 --stats \
  > /tmp/meshes.ndjson
```

每行是 `format:"bio-geom-mesh"` 的 positions/normals/indices；`--stats` 追加
`triangles/meshVertices/tessellationMs/peakMemoryMb`。sidecar 参数与行为见
[`crates/geom-sidecar/README.md`](crates/geom-sidecar/README.md)，schema/字段
对照见 [`docs/schema.md`](docs/schema.md)。

## M2-A 成果与边界

**做**：

- NURBS 曲线：de Boor 求值、1/2 阶导数（有理商法则）、domain/周期、自适应
  Gauss 弧长、最近点（采样+Newton）、自适应折线化（弦高/角度）、结点插入/分裂；
- NURBS 曲面 + 解析曲面（plane/cylinder/cone/sphere/torus/revolution/extrusion）：
  求值、u/v 偏导、法向、Gauss 面积、周期处理；
- 曲线-曲线求交（P1：折线区间 + Newton，报告残差；横截相交可靠）；
- B-Rep 逐面参数域三角化：2D pcurve 裁剪、outer/inner 环（桥接+耳切）、
  周期接缝、退化三角形剔除、跨面焊接、法向、LOD/`maxTriangles`；
- 网格质量检查：洞/非流形、退化、绕向不一致、自交（基础）；
- `geom-sidecar --tessellate/--mesh-out` 批量 NDJSON + 统计/内存；
- 3dm sidecar 有理 `poles`（齐次坐标）→ 中性欧氏控制点：导入除以 `w`、回写
  乘回 `w`，新增有理圆/闭合边 fixture。

**不做/限制**（M2-A 明确跳过并报告，不伪造数据）：

- 布尔/倒角/偏置（M4）；不接 `bio` UI（M2-B）；
- 缺 2D pcurve 的 trim/面、极端自交 trim 环、部分退化拓扑：跳过该面并记录原因；
- 曲线求交相切/重合交线不保证完整枚举；面积只对参数矩形积分；
- 自交检查是基础版（共面重叠只做边-三角形相交），大网格有配对上限。

精度/性能数字与 fixture 网格见 [`docs/m2a-report.md`](docs/m2a-report.md)；
三角化基准脚本见 [`bench/tessellate_bench.sh`](bench/tessellate_bench.sh)。


## M4.3 成果与边界

**做**：

- `geom-nurbs::intersect_surface_surface`：解析优先的 S-S 求交。plane-plane 直线；
  plane-cylinder 圆/椭圆/母线；plane-cone 圆锥曲线（过顶点母线、无界分支截断）；
  plane-sphere 圆；plane-torus 四次曲线（v 闭式解 + 分支追踪）；sphere-sphere 圆；
  cylinder-cylinder 同轴/平行母线/相交轴分支追踪。输出每点带两张曲面的 `u/v`，
  报告 `max_distance`、`tangent_error`、`surface_normal_angle`、`closed/bounded/
  approximate`；点-曲面距离本机 ~1e-15，默认容差 1e-8。相切/重合/平行/无界都有
  稳定前缀 warning，NURBS/一般曲面显式 `supported=false`（M5）。
- `geom-adv`：`PlanarSolid`（平面面片 + 3D 外环，水密/定向校验、Brep 双向转换）
  与 `union/intersection/difference`。算法：S-S 面-面交线 → 耳切 + 全切割线
  二分 → T 顶点修复 → 双侧偏移点在体内分类 → 过滤/翻面/共面副本去重 → 焊接
  装配 Brep。输出 `naked_edges=0` 且通过 `Brep::validate()`；体积/面积与解析
  包含-排斥对拍；120 组随机盒子 + 64 组离散接触 fuzz 通过。
- 性能（release）：典型重叠盒子并 0.85 ms、交 0.37 ms、差 0.61 ms。

**不做/限制**（M4.3 明确跳过并报告，不伪造数据）：

- NURBS/一般曲面 S-S、曲面体布尔、带孔平面面（M5）；
  定半径圆角/倒角/基础抽壳已在 M4.4 另行实现（仅凸平面体，见下节）；
- 平面体布尔只接受平面面片；零厚度共边接触返回 `boolean.non-manifold`；
  共点接触输出两个共享顶点的壳（无共享边，naked_edges 仍为 0）；
- 不合并共面碎片（输出面数偏多，但水密）；分类偏移 = 10×容差，更薄特征需
  调小偏移或放大模型单位。

精度/支持矩阵/fuzz/性能详见 [`docs/m4.3-report.md`](docs/m4.3-report.md)。

## M4.4 成果与边界

**做**：

- `geom-ops::sweep1(profile, rail, options)`：沿 rail 的移动标架扫掠。默认
  **平行传输**（rotation-minimizing frame，最小扭转），也可给 `up` 用「保持 up」
  模式；profile 每站按标架刚体变换。闭合 profile → 两端平面端盖的封盖实体
  （`naked_edges=0`），开放 → 单张曲面。站参数：`Line` 2 站、`Polyline` 每顶点
  （逐段精确）、`Arc`/NURBS 均匀 `stations`（默认 48）。尖角（>45°）、零切向、
  up 平行、标架翻转、profile 越过曲率中心都是可读错误（闭合轨道自 M5.3 起支持，
  见下文）。
- `sweep2(profile, rail1, rail2, options)`：双轨扫掠。profile 两端贴合两轨
  起点；站位用 `Q=A_i+s_norm·(B_i−A_i)+λ_i(t·U_i+w·V_i)` 的**线性插值标架 +
  统一尺度**；闭合截面与双闭合轨道自 M5.3 起支持（见下文）。
- `rail_revolve(profile, rail, axis_origin, axis_dir, options)`：语义显式定义为
  「profile 绕轴旋转、rail 的**轴向坐标**控制沿轴缩放」：`k(u)=a(u)/a(0)`，
  `Q=O+R((p−O)+axis·((k−1)(p−O)·axis), axis, u)`。轴向坐标恒定（rail 与轴垂直）
  时 `k≡1`，直接输出精确的 `revolution` 解析曲面（=普通 revolve，圆柱/圆锥
  解析对拍）；整周要求 `a(1)=a(0)`，否则接缝不闭合显式报错。M5.3 新增
  径向缩放与 twist（见下文）。
- `geom-adv::fillet_edges(brep, edges, radius)`：平面-平面**直边**定半径圆角。
  圆角轴 `C=e−r(n1+n2)/(1+n1·n2)`、半径 `r` 的圆柱面；两侧面沿切点直线修剪、
  端面插入圆角弧；输出水密 Brep。单边/两条对边（不共享顶点）体积/面积对解析
  值误差 < 1e-9。
- `geom-adv::chamfer_edges(brep, edges, distance)`：平面-平面直边定距倒角；
  倒角平面 `normal=normalize(n1+n2)` 过两侧退让点，Sutherland–Hodgman 裁剪 +
  四边形倒角面，输出仍是平面体；体积/面积对解析值误差 < 1e-12。
- `geom-adv::shell_solid(brep, thickness, open_faces)`：基础抽壳。`thickness>0`
  向内、`<0` 向外；每顶点取关联面偏移平面求交，开口面用原平面（内腔在开口处
  不收缩）；保留面生成原/偏移两张面，开口边补 rim 四边形。封闭抽壳
  `1−0.8³`、一面开口 `1−0.8²·0.9`、`t=−0.1` 向外 `1.2³−1`，误差 < 1e-12。
- 顺带修复 M4.1 潜在缺陷：`integrate_green_nurbs` 对有理圆弧 pcurve 的自适应
  Simpson 会在等距结点上误判收敛（整圆面积只得到 90%），改为**按结点分片**
  积分并新增回归测试。
- 性能（release）：sweep1 圆柱 2.54 ms、sweep1 矩形沿圆弧 0.12 ms、
  rail_revolve 恒定轴向 0.05 ms；fillet 0.24 ms、chamfer 0.21 ms、shell 0.27 ms。

**不做/限制**（M4.4 明确跳过并报告，不伪造数据）：

- 闭合轨道扫掠、sweep2 闭合截面、rail revolve 的径向缩放/扭转 → 已在 M5.3
  实现，见 [`docs/m5.3-sweep.md`](docs/m5.3-sweep.md)；
- 圆角/倒角只支持**凸平面体**的**直线边**：变半径、角部相交（多条边共享顶点）、
  凹边、斜端面圆角、一般曲面转接 → M5；抽壳只支持凸平面体/单 outer 环，
  凹多面体/带孔面/一般曲面抽壳 → M5；
- 抽壳输出是多壳/薄壁实体；M4.5 起 `geom_ops::solid_volume` 按环方向定号
  （空腔为负贡献），与 `PlanarSolid::from_brep(..)?.volume()` 一致；扫掠面沿 u
  方向是一次插值（站位直纹），曲轨精度由站数控制。

细节（语义/算法/支持矩阵/精度与性能）见 [`docs/m4.4-report.md`](docs/m4.4-report.md)。

## M5.3 高级扫掠（已完成，2026-12-06）

**做**：

- **sweep1 闭合轨道**：轨道首末点重合时（圆/闭合 NURBS/闭合 Polyline）合并
  首末站与 u seam；平行传输的 holonomy 残差角按站号线性摊回整圈，接缝两侧
  profile 逐点重合、不复制接缝。闭合 profile → 环面/闭合管**实体**（单张侧面、
  无端盖、`naked_edges=0`）；开放 profile → `u` 向闭合的管面。闭合轨道要求
  `twist=0`、终端 `scale=1`，否则 `sweep.closed-twist` / `sweep.closed-scale`。
- **sweep2 闭合截面**：闭合 profile 必须经过两条轨道起点（`closest_point`
  距离 ≤ 贴合容差，否则 `sweep2.closed-attachment`）；开放双轨加 2 个平面端盖
  成实体，两条闭合轨道则无缝闭合（环面/管）。两轨一闭一开报
  `sweep2.closed-mismatch`；`up/twist/scale` 对 sweep2 显式报 `sweep2.option`。
- **rail_revolve 径向缩放/扭转**：`radial_scale=true` 时 rail 径向坐标控制
  `k_r(f)=ρ(f)/ρ(0)`（默认关闭以保持 M4.4 行为）；`twist` 是绕轴附加旋转角，
  实际扫掠角 `W=angle+twist`，要求 `0<W≤2π`、整周不能叠加 twist。由于 profile
  位于含轴平面内，twist 的显式语义是「角域加宽/收窄 + rail 缩放重分布」，不是
  独立扭转自由度（见报告 §2.3）。
- **自交检测**：步长（`sweep.degenerate-step`）、尖角（`sweep.sharp-corner`）、
  profile 越过曲率半径（`sweep.self-intersection`）、轨道折线自交
  （`sweep.self-intersection`，≤128 采样点）；sweep2 另有弦翻转/弦长退化。
- **SweepOptions**：`tolerance`、`up`、`twist`、`scale`、`closed`
  （`ClosedRailPolicy::{Auto,Reject}`）、`stations`；非法值显式报错。
- 精度/性能（`tests/sweep_m53.rs`，30 个用例）：环面 `2π²Rr²` / 环面面积
  `4π²Rr`、闭合管 `A·2πR`、sweep2 圆柱 `πr²L`、sweep2 环面、rail_revolve
  径向扇区/圆锥解析积分对拍；release 环面 1.95 ms、sweep2 圆柱 1.75 ms、
  rail_revolve 径向 0.12 ms（均 <10 ms）。完整语义/精度表/限制见
  [`docs/m5.3-sweep.md`](docs/m5.3-sweep.md)。

**限制**（不伪造）：轨道自交检测是采样级（≤128 点）；站间 u 方向仍为一次
直纹插值；闭合轨道的 twist/终端 scale 被拒绝；sweep2 闭合截面不做隐式裁剪；
rail_revolve 的 twist 是角域语义。

## M2-B 建议

1. **三角化稳健性**：缺 pcurve 时用 3D 边反投影到参数域；耳切失败回退到
   约束 Delaunay；周期面的 pcurve 展开策略用真实 3dm 数据回归。
2. **曲线求交**：Bezier clipping / 细分求交，补相切与重合；曲面-曲面求交。
3. **与 OCCT 差分**：用 C++ sidecar 的 `BRepMesh` 输出做包围盒/面积/体积/法向
   对拍；补 50 模型黄金回归。
4. **bio 接入**：`bio-geom` TS 包消费 `bio-geom-mesh`；文档 v9 增加 mesh 缓存。
5. **性能**：批量基准 332/900 Brep（见报告），profile 热点（耳切/细分/焊接），
   目标 900 Brep <60 s 并可并行。

## 仓库布局

```text
geom-rs/
  crates/            # 9 个 crate
  docs/schema.md     # 字段规范 / ON_Brep 对照 / 3dm 映射 / 网格格式 / 缺口
  tests/fixtures/    # 3dm sidecar 单 Brep fixture（含有理圆；不含 1.73 GiB 源文件）
  bench/             # 基准计划/结果（M2-A 起有实测）
  .github/workflows/ci.yml
```

## 许可

MIT OR Apache-2.0，见 [LICENSE-MIT](LICENSE-MIT) 与 [LICENSE-APACHE](LICENSE-APACHE)。
OCCT 仅以独立进程 sidecar 使用（LGPL-2.1+ 例外），不进入本仓库源码。
