# 性能剖析报告：cap / pipe / 曲面布尔 / sew / 质量属性

状态：**只测量，未改任何几何源码**（不改 `src`、不改 `Cargo.toml`、不 commit）。
测量对象：`cap_boundaries`、`pipe_curve`、曲面布尔（`boolean_curved`）、
`sew_faces`、`solid_volume`/`solid_area`，外加既有的大 Brep 三角化数据。

---

## 0. 环境与口径（先读）

| 项 | 值 |
|---|---|
| 机器 | WSL2，Linux 6.18.54.1-microsoft-standard-WSL2，16 vCPU，31 GiB |
| 编译 | `--release`（workspace `lto="thin"`, `codegen-units=1`），单线程 |
| 基线 | 测量时工作区含 K4/K5 改动（`geom-ops/{construct,face}.rs`、`geom-mesh/trim*`），其后已落为 `f1fabb0`/`7ce0673`（HEAD）；build 与实际测量同源 |
| 计时 | 每项 warm-up 后取多次中位；corpus 端到端 5 次取中位；probe 3 次取中位 |
| 变量 | 同机还有 K4/K5 的编译/测试负载，单次波动约 ±10–15%，结论只用中位与量级 |
| perf | `perf record/stat` 可用，但该环境里 **perf 的符号解析不可用**（连 libc 都显示 `[unknown]`，`ldd perf` 也没有 libelf/libdw）；因此用手写符号化脚本把 perf.data 的 IP 映射回 `nm` 符号（脚本见 §8/§9.3），**不是估算** |
| 分配统计 | example 里换了一个计数 `GlobalAlloc`（只做原子加，不落盘）；它会略微拖慢测量（cap 的 probe 1.15–1.39 s vs corpus 干净值 0.95–1.15 s），已注明 |

**一个重要更正**：任务里“cap ≈ 7.2 s / pipe ≈ 10.8 s”是 **debug** corpus 数字；
release 同机仍可复现 **秒级**（cap 0.95–1.15 s、pipe 1.90–2.37 s），但成因不同（见 §2/§3）。
同机复现：

| 用例 | debug (`cargo run`) | release |
|---|---:|---:|
| `sew_cap.cap_extruded_cylinder_01` | **8 946.9 ms**（单次） | **0.95–1.15 s**（4 批 ×5 次中位：1 140.5 / 1 080.6 / 989.4 / 968.7 ms） |
| `pipe.stadium_rail_01` | **11 133.5 ms**（单次） | **1.90–2.37 s**（4 批 ×5 次中位：2 231.1 / 2 374.1 / 1 954.2 / 1 922.1 ms） |

debug/release 比例约 6.6×/5.0×，正好解释 7.2/10.8 与本次 debug 的 8.9/11.1。
**结论：两个“秒级”大部分不是算法复杂度，而是 (a) debug 构建 + (b) 把
`volume/area` 质量属性也算进 corpus 端到端。** 下面拆开。

---

## 1. 结论速览（release，同机中位）

| 对象 | 单独耗时 | corpus 端到端 | 热点定位 |
|---|---:|---:|---|
| `cap_boundaries`（拉伸圆柱 r=2,h=5，tol=1e-6） | **1.15–1.39 s**（probe，含计数分配器开销） | 0.95–1.15 s（干净） | **99.6%** 在 `LoopPlan::analyze` 的边界采样（每环 131 073 点，弦高 1e-9） |
| `pipe_curve`（跑道轨道 r=3/管 0.5） | **0.32–0.54 ms** | — | 不是瓶颈；98–99 站 × 9 控制点 |
| `pipe` 的 `solid_volume` @1e-8 | **0.95–1.20 s**（probe，含计数开销） | 端到端约 2.0–2.4 s（两项合计） | 392 个单元 × 336 次 Gauss 求值；**80.6% 采样在 NURBS 每次求值的结构校验** |
| `pipe` 的 `solid_area` @1e-8 | **1.01–1.15 s**（probe，含计数开销） | 同上 | 同上 |
| 曲面布尔 box-cylinder | 19.5 ms（51 组压力中位） | 51.3 ms（union） | `polyline_intersections` 34%、`split_face` 18%、`point_in_polygon` 9% |
| 曲面布尔 sphere-box | 60.5 ms（中位） | 126.9 ms（union） | 同上 |
| 曲面布尔 cyl-cyl | 53.5 ms（中位） | 66.6 ms | 同上 |
| NURBS 圆柱 × box | **0.83–0.92 s**（3 次） | — | 分配器约 50% + 每次 NURBS 求值校验 14% + S-S 数值迭代 |
| `sew_faces`（6/10/14 面） | **0.10 / 0.16 / 0.29 ms** | 4.6 ms（含构 box+质量属性） | 无瓶颈 |
| `solid_volume/area` 球面/环（解析 `Revolution`） | **0.12–0.67 ms** | — | 解析曲面无 NURBS 校验，量级正常 |

### 1.1 Top 3 热点（都有测量证据）与修复入口

| # | 热点 | 证据 | 修复入口（文件/函数） | 预期 |
|---|---|---|---|---|
| 1 | **cap 边界采样 1e-9 弦高** | 占 cap 99.6%（instrumented 单次 1 284/1 290 ms；probe 1.15–1.39 s）；每环 131 073 点；容差扫描 36 ms 时输出逐位相同 | `crates/geom-ops/src/sew.rs::LoopPlan::analyze` 的 `chord = (tolerance*1e-3).max(1e-9)` | 1.15–1.39 s → 5–36 ms（30–250×），**已由扫描间接证实** |
| 2 | **NURBS 每次求值都做结构校验** | pipe 质量属性 80.6% self 在 `validate_nurbs_surface`；微基准同 degree 下 99×9 比 3×2 慢 5–14×；每次求值 23 次分配 | `crates/geom-nurbs/src/surface.rs::nurbs_surface_evaluate` / `nurbs_surface_partials` 开头的 `validate_nurbs_surface(nurbs)?` | pipe 2.2 s → 0.3–0.5 s；NURBS 布尔 0.9 s → 0.4–0.5 s（**估算**） |
| 3 | **2D 线段求交 O(n²) + 逐点射线分类 O(n)** | 曲面布尔 self：`polyline_intersections` 34.2%、`split_face` 17.7%、`point_in_polygon` 9.3%；`build_events` 仅 0.44% | `crates/geom-adv/src/boolean_curved.rs::polyline_intersections`（+ `geom-ops/src/uv.rs::point_in_polygon`） | 布尔整体 1.4–2×（**估算**） |

### 1.2 对任务假设的核对

| 假设 | 结论 |
|---|---|
| cap/pipe 有 O(n²) 边界配对 | **否**。cap 用顶点→入射 `BTreeMap` 串环（O(E)）；`sew_faces::match_boundaries` 是 O(b²) 但 b=8–72（使用次数），实测 <0.3 ms |
| 有自交检查拖慢 | **否**。cap 不做自交；`polyline_self_intersects` 只在 `construct::planar_profile`/`offset` 出现，未进 perf 前 25 |
| 重复重建 shell / 重复 validate | **否**。cap `rebuild_shells` 0.003 ms、`validate_solid` 0.027 ms；pipe `validate` 0.2 ms；corpus 端到端里 validate 与重建都是亚毫秒 |
| 采样站数过高或固定 | **否**。跑道 98–99 站，半径 1→12 都是 99（尺度不变）；总采样 0.13 ms；构造总耗时 0.32–0.54 ms |
| 曲面布尔事件聚类/射线分类复杂度 | **部分证实**。`build_events` 只 0.44%，但 `polyline_intersections`（段-段 O(n²)）34%、`split_face` 18%、点分类（`point_in_polygon`）9% 是热点 |
| 结构体克隆 / 大 Vec 分配 | **证实（cap/pipe 侧是临时采样）**。cap 单次 16.3M 次分配/586 MB（采样点用完即弃）；pipe 每次质量属性 3.0M 次/86 MB；NURBS 布尔约 50% 采样在分配器 |

---

## 2. `cap_boundaries`：**已证实**热点 = 1e-9 弦高的边界采样

### 2.1 阶段耗时（临时副本插桩，release，单次）

| 阶段 | 耗时 | 说明 |
|---|---:|---|
| `clone + prune_unreferenced` | 0.019 ms | 输入只有 1 面 3 边 |
| `edge_usage` + 找边界 | 0.001 ms | boundary=2（两个圆环） |
| `chain_boundary_loops` | 0.003 ms | 顶点→入射表串接，O(E) |
| **`LoopPlan::analyze`（2 个环）** | **1 284.4 ms** | 每环 `sample_curve_points(chord=1e-9)`：**131 073 点**（618.2 + 654.8 ms） |
| `add_planar_cap_face` | 4.58 ms | 其中 `sample_pcurve` 2×2.2 ms（4 097 点） |
| `compact_edges_and_vertices` | 0.017 ms | |
| `rebuild_shells` | 0.003 ms | |
| `validate_solid` | 0.027 ms | |
| `naked_edges` | 0.001 ms | |
| **合计** | **1 289.5 ms** | 单次 instrumented run，含计数分配器开销；无计数开销的 corpus 端到端 0.95–1.15 s |

**99.6% 的时间只做了一件事**：`LoopPlan::analyze` 里

```rust
// crates/geom-ops/src/sew.rs: LoopPlan::analyze
let chord = (tolerance * 1e-3).max(1e-9);           // tol=1e-6 → chord=1e-9
...
let samples = sample_curve_points(curve, chord)?;   // 每个边界环 131 073 点
```

`tolerance*1e-3` 让 1e-6 的封盖容差变成 **1e-9 的弦高**；整圆 r=2 要
`2π / (2·acos(1−chord/r)) ≈ 10 万`段，`adaptive_polyline` 的 `max_depth=16`
× 4 个 NURBS span 把每环顶到 131 073 点。这 13 万点**只用于** `fit_plane`
（共面拟合）和 `natural_domain_from_polygon`（包围盒），随后就被丢弃——
最终 cap 面的 trim 曲线仍是解析 `Arc`（TOPO 显示 `analytic_curves=4`，
`polyline/nurbs control points=0`）。

### 2.2 perf 证据（未符号化 → 手工符号化，cap 单次 625 样本）

inclusive：`cap_boundaries` 73.4% → `LoopPlan::analyze` 72.8% →
`sample_curve_points` 72.8% → `adaptive_polyline` 72.8% →
`refine_segment` 72.8%；其下 `derivatives` 38.4%。
self 按函数：`basis_derivatives` 20.2%、libc `morecore` 15.8%、
`<Vec<f64>>::from_elem` 13.9%、**`curve::curve_domain` 13.3%**、
`derivatives` 6.9%、`calloc`+`malloc`+`free` 14.4%。
`curve_domain` 的 13.3% 是 `curve.rs::curve_domain → validate_structure` 的
逐次结构校验（与 §3 的曲面 `validate_nurbs_surface` 同一类问题），说明
cap 的采样成本 = 小 `Vec` 分配 + **逐次校验** × 50 万次求值。

### 2.3 分配证据

单次 `cap_boundaries`（instrumented，release）：**16 302 087 次分配 /
586.6 MB**；probe 用计数分配器测 4 次（1 warm-up + 3）共 65 208 345 次，
摊到单次一致。13 万点 × 2 环 ≈ 50 万次曲线求值 ⇒ 约 **130 次分配/求值**
（`basis_derivatives` 返回 `Vec<Vec<f64>>`、`vec![0.0; p+1]` 等）。

### 2.4 容差扫描：**输出完全不变，36 ms 就够**（已证实）

同一个开口圆柱，只改 `CapOptions::tolerance`（内部 chord = tol·1e-3）：

| cap tolerance | 内部弦高 | 耗时 | volume | area |
|---|---:|---:|---:|---:|
| 1e-3 | 1e-6 | **36.2 ms** | 62.831853071796 | 87.964594300514 |
| 1e-4 | 1e-7 | 142.8 ms | 62.831853071796 | 87.964594300514 |
| 1e-5 | 1e-8 | 360.3 ms | 62.831853071796 | 87.964594300514 |
| 1e-6（corpus） | 1e-9 | 1 212.6 ms | 62.831853071796 | 87.964594300514 |
| 1e-7 | 1e-10 | 1 382.8 ms | 同上 | 同上 |
| 1e-8 / 1e-9 | 1e-11 / 1e-12 | 1 263 / 1 435 ms | 同上 | 同上 |

volume/area 在 12 位小数上**逐位相同**（解析值 20π、28π）。也就是说 1e-9
采样没有换来任何可测精度，只是把 `adaptive_polyline` 顶到深度上限。

> 注：上表通过“改 cap 容差”间接改内部弦高；`planar_tolerance` 同时变松，
> 但输入边界本来就精确共面，所以拓扑/体积/面积不受影响（已用上表数值验证）。

### 2.5 建议（按收益排序）

1. **（最高优先级，已证实量级）** `crates/geom-ops/src/sew.rs::LoopPlan::analyze`：
   把 `chord = (tolerance*1e-3).max(1e-9)` 改为**尺度相关**下限，例如
   `chord = (tolerance*1e-3).max(scale*1e-6)`（`scale` 用环包围盒对角线），
   或更彻底：平面拟合只用每条边的端点/1-4 分点（`fit_plane` 只需 3 个不共线点），
   `natural_domain` 由投影后的解析 UV 曲线包围盒给出，完全不采样。
   预期：**1.15–1.39 s → 5–36 ms（30–250×）**，输出不变；只动 `sew.rs` 一个函数。
2. 次要：`add_planar_cap_face` 的 `sample_pcurve(..., tolerance.max(1e-9))`
   2×2.2 ms，可复用上面的解析 UV 包围盒，节省约 4 ms（<1%）。
3. **不要**改 `validate`/`rebuild_shells`/`match_boundaries`：实测 0.027 ms /
   0.003 ms，且 cap 的边界串接是 `BTreeMap` 顶点入射，**不是 O(n²) 配对**。

---

## 3. `pipe_curve`：构造 0.32–0.54 ms，慢的是**质量属性**

### 3.1 构造（已证实，不是瓶颈）

| 阶段（instrumented） | 耗时 |
|---|---:|
| `adaptive_parameter_samples`（弦高 `scale*2e-4`=2.163e-3、0.1 rad） | 0.130 ms |
| 站数裁剪 / `point_check` | <0.001 ms |
| 切线 + 半径插值 | 0.022 ms |
| RMF 标架 | 0.011 ms |
| `Station` 组装 | 0.010 ms |
| 曲率/转角自交检查 | 0.006 ms |
| `assemble_sampled_pipe`（NURBS 曲面 + 4 trim） | 0.269 ms |
| **合计** | **0.535 ms**（instrumented 单次；无计数开销 probe 0.32–0.42 ms） |

- 采样站数：**98–99 站**（闭合去重后 98），NURBS 控制网 **99×9**。
- 站数不是“固定常数”也不是“过高”：圆弧半径 1→12 的等比跑道，站数都是
  99（弦高 `scale*2e-4` 与几何同比缩放）——站数由容差决定，且总采样只要
  0.13 ms，**与本问题无关**。
- 解析路径对照：直线 rail（圆柱）0.02–0.05 ms，整圆 rail（环面）0.04 ms。

### 3.2 corpus 的约 2 s 全部在 `solid_volume` + `solid_area`

`any_metrics()` 对实体用 **1e-8** 容差算体积和面积（用例自身容差是 2e-3）：

| 调用 | 耗时（probe 中位） | 分配 |
|---|---:|---:|
| `solid_volume(&pipe, 1e-8)` | **1 200 ms**（probe，计数开销 ≈15%） | 3 029 736 次 / 86.4 MB |
| `solid_area(&pipe, 1e-8)` | **1 120 ms**（同上） | 3 051 716 次 / 88.3 MB |

> 口径：probe 的计数分配器对单次质量属性会加约 15%（2 次原子 RMW/分配 × 3M
> 分配）；无计数的 corpus 端到端 1.95–2.37 s 里，两项质量属性合计约 1.9–2.3 s。
| `brep.validate()` | 0.20 ms | — |

instrumented 计数器：每次积分 **392 个参数单元、131 712 次 `surface_derivatives`**
（392×336，恰好 8×8+4×4+16×16 三档全跑，未递归）。3.03M 分配 / 131 712 次
≈ **23 次分配/求值**（与微基准一致），单次求值约 8–9 µs。

**perf（pipe 单次，56 667 样本）：**

| self | 函数 |
|---:|---|
| **80.62%** | `geom_nurbs::surface::validate_nurbs_surface` |
| 5.31% | `geom_nurbs::basis::basis_derivatives` |
| 4.06% | `<Vec<f64>>::from_elem` |
| 3.63% / 1.19% / 1.15% / 0.81% | `morecore` / `free` / `calloc` / `malloc` |
| 1.74% | `surface_derivatives` |

原因：`crates/geom-nurbs/src/surface.rs` 的 `nurbs_surface_evaluate` /
`nurbs_surface_partials` **每次求值都调用 `validate_nurbs_surface`**，该函数
逐点检查 99×9 控制点有限性 + 891 个权重 + 结点单调性——O(rows×cols)/次。

### 3.3 微基准（同一 degree，不同控制网）

| grid | `evaluate_surface` µs/次 | `surface_derivatives` µs/次 | 分配/次 |
|---|---:|---:|---:|
| 3×2 | 0.49 | 1.46 | 23 次 / 656 B |
| 99×9 | **6.82** | **7.79** | 23 次 / 656 B |

同 degree 下大网格慢 5–14×，几何求值本身与网格规模无关 ⇒ **差值是逐次结构
校验**。分配次数相同，说明小 `Vec` 分配是固定的（basis 工作数组）。

### 3.4 容差扫描：**耗时与容差无关**（已证实）

| 积分容差 | volume 中位 | area 中位 | volume | area |
|---|---:|---:|---:|---:|
| 1e-4 | 1 163.7 ms | 1 181.6 ms | 19.505070557 | 78.038557703 |
| 1e-6 | 1 205.0 ms | 1 111.9 ms | 19.505070557 | 78.038557703 |
| 1e-8 | 1 119.4 ms | 1 152.8 ms | 19.505070557 | 78.038557703 |

（另两批重复运行同样在 1.05–1.23 s 区间、volume/area 逐位相同。）

即 **放宽积分容差不能省时间**：误差判据在 4×4/8×8/16×16 之间就收敛，单元
数由 NURBS 结点跨数决定（392），每个单元固定 336 次求值。要降时间只能
(a) 降低单次求值成本（去掉逐次校验/分配），或 (b) 换算法（解析公式/少求积）。

（模型离散误差：V=19.505070557 vs 解析 19.516795582，相对 6.0e-4；
A=78.038557703 vs 78.067182328，相对 3.7e-4，均远小于用例容差 2e-3。）

### 3.5 建议

1. **（最高优先级，未改代码，收益按 profile 估算）** `geom-nurbs/src/surface.rs`：
   把 `nurbs_surface_evaluate` / `nurbs_surface_partials` 开头的
   `validate_nurbs_surface(nurbs)?` 去掉，改为“入口校验一次”（公共 API 边界 /
   `Surface` 构造），内部循环用 `debug_assert!`；**同一处也适用于
   `geom-nurbs/src/curve.rs::curve_domain → validate_structure`**（cap 采样里
   13.3% self，每条曲线求值都校验一次）。按 80.6% self 估计，pipe 的
   **2.2 s → 0.3–0.5 s**；NURBS 布尔 0.9 s → 约 0.5 s。风险低（结构在
   `geom-core::Brep::validate` 与构造入口已校验）。
2. 同文件：`basis` 工作数组改定长（degree ≤ 3 时 `[f64; 4]`）或复用缓冲，
   消掉 23 次/求值的小 `Vec`；预计再省 10–20%。
3. pipe 专用：`pipe_curve` 已有直线/整圆解析路径（`solid_volume` 20–40 µs），
   可把 **折线+圆弧的 G1 复合 rail** 组合成圆柱段/环面段，体积/面积按段解析
   累加；或至少在构造时把解析量缓存进 `Brep` 属性。预期 **2.2 s → <1 ms**。
4. corpus 口径问题：`pipe.stadium_rail_01` 的参考容差是 2e-3，但 runner 用
   固定 1e-8 测质量属性（`corpus_lib.rs::any_metrics`）。即使保留 NURBS 积分，
   改成与用例匹配的 1e-6 也不省时间（§3.4），所以这条只是口径一致性，
   **不是性能修复**。

---

## 4. 曲面布尔：**已证实**热点在 2D 线段求交与点分类

### 4.1 量级（同机 release）

- M5 压力套件（51 组，`boolean_curved` 单次，含内部质量属性）：
  **box-cylinder 19.53 ms、cyl-cylinder 53.45 ms、sphere-box 60.46 ms**（中位）。
  与任务给的 26/62/57 ms 同量级（机器/负载差异）。
- corpus 端到端（含 runner 另算的 `trimmed_solid_volume/area` @1e-7）：
  box-cyl union 51.3 / inter 65.1 ms；sphere-box union 126.9 / inter 104.4 ms；
  cyl-cyl 66.6 ms；平面布尔 6 ms。
- **NURBS 圆柱 × box：0.831 / 0.889 / 0.917 s**（3 次），对应任务里的 ~0.9 s。

### 4.2 perf（51 组压力套件，8 028 样本；self 按函数聚合）

| self | 函数 | 判断 |
|---:|---|---|
| **34.17%** | `geom_adv::boolean_curved::polyline_intersections` | 双重循环 O(n_a·n_b) 段-段求交；只有 AABB 预筛，输出去重还是 O(k²) |
| **17.73%** | `<Analysis>::split_face` | 2D 面切分/裁剪主体 |
| **9.27%** | `geom_ops::uv::point_in_polygon` | 每次分类 O(n)（先 O(n) 边界距离，再 O(n) 射线法） |
| 6.58% | `sincosf64` | 事件/角度归一化 |
| 5.93% | `<Analysis>::add_solid` | |
| 4.41% | `integrate_uv_triangle` | 面积积分 |
| 3.25% | `piece_inside_face` | 每个区域候选点做分类 |
| 2.02% | `geom_nurbs::surface::surface_derivatives` | |
| 1.76% | `segment_closest` | |
| ~1.4% | `alloc::fmt::format` + `String` | `Brep::validate`/错误路径的 `format!`（本套件断言会 validate） |
| **0.44%** | `<Analysis>::build_events` | **事件聚类本身不是热点** |

NURBS 圆柱 × box 的 perf（1 041 样本）另有一层：

| self | 函数 |
|---:|---|
| ~50% | 分配器（`morecore` 28.4% + `calloc` 16.1% + `free` 5.0% + `malloc` 2.4%） |
| 14.1% | `geom_nurbs::surface::validate_nurbs_surface`（同 §3，逐次求值校验） |
| 6.8% / 2.0% | `basis_derivatives` / `basis_functions` |
| 3.8% | `<Analysis>::split_face`；3.75% `surface_derivatives`；2.7% `evaluate_surface` |
| 2.6% | `geom_ops::uv::point_in_polygon` |

即：解析对（box-cylinder/cyl-cyl/sphere-box）的成本在**2D 线段求交 + 点分类**；
NURBS 对额外被**分配器 + 逐次校验**支配（S-S 数值迭代本身又被它们放大）。

### 4.3 建议

1. `crates/geom-adv/src/boolean_curved.rs::polyline_intersections`：改成按
   bbox 的均匀网格/扫描线（sweep）索引，段-段只比较同桶；输出去重改
   `BTreeMap<有序参数>`。按 34% self 估计，**布尔整体 1.4–2×**。
2. `crates/geom-ops/src/uv.rs::point_in_polygon`：被 `piece_inside_face`
   逐点调用；把“边界距离预检 + 射线”合并为一次带 bbox 的遍历，或对同一
   多边形缓存边界段网格。按 9.3% + 3.25% 估计再省 5–10%。
3. `split_face`（17.7%）是剩余大头，需要更细的 2D 布尔结构分析（本轮只
   定位到函数级，未拆内部阶段，标为**推测**：预计与 UV 多边形规模线性以上）。
4. NURBS 对：与 §3.5 相同的 `validate_nurbs_surface` 修复 + 复用 `Vec`
   缓冲，预计 NURBS 布尔 0.9 s → 0.4–0.5 s（**推测**，按自耗比例）。
5. 不要动 `build_events`（0.44%）。

---

## 5. `sew_faces`：**已证实**不是问题

| 输入 | 面数 | 边界使用次数（= match_boundaries 输入规模） | 耗时（probe，中位） | 输出 |
|---|---:|---:|---:|---|
| 盒拆散 | 6 | 24（12 条几何边 × 2 侧） | **0.097 ms** | 6 面 / 12 边 / 8 顶点，naked=0 |
| 两半盒（各缺一面） | 10 | 8 | **0.157 ms** | 10 面 / 20 边 / 12 顶点，naked=0 |
| 正十二棱柱拆散 | 14 | 72（36 条几何边 × 2 侧） | **0.287 ms** | 14 面 / 36 边 / 24 顶点，naked=0 |

- `match_boundaries` 确实是 O(boundary²)（`for first in 0..count { for second ... }`），
  但这里 boundary 使用次数只有 8–72（几何边 8–36），实测 <0.3 ms，**不构成问题**；
- `merge_duplicate_vertices` 是 O(V²)，V 也很小；
- corpus `sew_exploded_box_01` 端到端 4.6 ms，主要花在构 box（`PlanarSolid`）与
  质量属性上，不是 sew。

---

## 6. `solid_volume` / `solid_area`：球/环（**顺带**）

用 `revolve_solid`（环，闭合圆母线）与 `revolve_surface`（球面，半圆母线）构造；
输出是解析 `Surface::Revolution`，不走 NURBS 路径：

| 调用 | 1e-3 | 1e-6 | 1e-9 |
|---|---:|---:|---:|
| 环 volume（R=2,r=0.5） | 0.119 ms | 0.649 ms | 0.673 ms |
| 环 area | 0.170 ms | 0.144 ms | 0.120 ms |
| 球面 area（r=1） | 0.116 ms | 0.116 ms | 0.118 ms |

- 解析曲面的面积/体积是 **亚毫秒**，和 pipe 的 NURBS 路径（1.1 s）差 3 个量级，
  进一步说明 §3 的慢在 NURBS 求值，不在积分框架。
- 说明：`geom-ops` 公共 API **没有闭合解析球实体构造器**（`revolve_solid`
  要求 profile 闭合，半圆母线是开的），所以球只测了表面积；球实体体积在
  M5 里由 `geom-adv` 的测试用球切片构造，未在本报告重测（不伪造）。
- 另注意 `face_area` 也有 `chord = (tolerance*1e-3).max(1e-6)` 的 1e-3 因子，
  但有 1e-6 下限兜底，对解析面（Green 公式）无影响；只对 NURBS pcurve 采样
  有影响，量级远小于 §3 的求值成本。

---

## 7. 既有大 Brep 三角化数据（**记录，未重测**）

仓库里已有、可引用的数字（没有在本轮重复跑，不伪造）：

| 数据 | 值 | 出处 |
|---|---:|---|
| 20 例真实 Brep 细档（deflection 0.01）geom 总耗时 | **6.35 s**（同轮 coarse 2.10 s；修复前 27.4 / 25.7 s） | `docs/watertight-report.md` §4/§7 |
| 20 例里最大单例 #14（5 面大 NURBS 细档） | 5.15 s / 87 108 三角（修复前 22.5 s / 544 249 三角） | 同上 |
| 20 例里 #3（378 m 单面细档） | 0.61 s / 57 865 三角 | 同上 |
| 332 / 900 Brep sidecar 三角化目标 | `< 30 s` / `< 90 s`（OCCT 参考 94 s / 249 s） | `bench/README.md` |
| 细/coarse 档整体结论 | `docs/m4-summary.md`：细档 6.08–6.54 s、coarse 2.13 s | `docs/m4-summary.md` |

**没有找到“200 例细档”的现成记录**（仓库里 200 量级的三角化数据只有上述
332/900 Brep 目标与 OCCT 参照）。如果 K3/K5 手上有 200 例数据，请补进
`tests/bench/`；本报告不编造该行。

---

## 8. 已证实 vs 推测

**已证实（有测量/计数器/perf 证据）**

1. 7.2 s / 10.8 s 是 debug + 端到端（含质量属性）的数字；release 为 0.95–1.15 s / 1.90–2.37 s（多批 ×5 次中位）。
2. `cap_boundaries` 1.15–1.39 s 中 99.6% 在 `LoopPlan::analyze` 的 1e-9 弦高采样；
   容差扫描显示 1e-3 容差 36 ms 且体积/面积逐位不变。
3. `pipe_curve` 构造 0.32–0.54 ms；约 2 s 是 2×约 1.0 s 的质量属性；每次积分
   392 单元 × 336 求值；80.6% 求值时间在 `validate_nurbs_surface`；单次
   质量属性约 3.0M 次分配。
4. 微基准：同 degree 下 99×9 网格求值比 3×2 慢 5–14×，分配次数相同 ⇒
   逐次结构校验是主因。
5. 曲面布尔热点：`polyline_intersections` 34.2%、`split_face` 17.7%、
   `point_in_polygon` 9.3%；`build_events` 仅 0.44%。
6. NURBS 布尔约 50% 采样在分配器。
7. `sew_faces` 6/10/14 面为 0.10/0.16/0.29 ms；解析环/球质量属性亚毫秒。

**推测（未改源码验证，仅按 profile 比例估算）**

1. 去掉逐次 `validate_nurbs_surface` 后：pipe 质量属性 2.2 s → 0.3–0.5 s；
   NURBS 布尔 0.9 s → 0.4–0.5 s（80.6% / 14% self 的外推，受缓存/分支影响）。
2. `polyline_intersections` 换扫描线/网格索引 + `point_in_polygon` 优化后，
   解析曲面布尔整体 1.4–2×（34% + 9% self 的外推）。
3. pipe 复合轨道按解析段拼体积/面积可到 <1 ms（依据：直线/整圆解析路径
   实测 20–40 µs；未实现）。
4. `split_face` 内部阶段未拆（只到函数级），其 17.7% 里各子步骤占比未知。

---

## 9. 复现

### 9.1 探针（仓库内新增，example 自动发现，不改 Cargo.toml）

```sh
export PATH="$HOME/.cargo/bin:$PATH"
cd /home/zhuoju36/software-automation/geom-rs

# 全量：cap / pipe / sew / 球环 质量属性 + 容差扫描 + 站数扫描 + NURBS 微基准
cargo run --release -p geom-ops --example perf_probe -- --iters 3 --warmup 1
cargo run --release -p geom-ops --example perf_probe -- --case cap --tolerance-sweep --iters 1
cargo run --release -p geom-ops --example perf_probe -- --case pipe --pipe-scaling --iters 2
cargo run --release -p geom-ops --example perf_probe -- --case micro
```

`crates/geom-ops/examples/perf_probe.rs`：现场构造与 corpus 同口径的几何，
warm-up 后多次取中位；换计数分配器统计分配次数/字节；输出 `RESULT/TOPO/
SWEEP/MICRO/ALLOC` 机读行。

### 9.2 corpus 端到端

```sh
cargo build --release -p geom-adv --example corpus_runner
for i in 1 2 3 4 5; do
  ./target/release/examples/corpus_runner --mode full \
    --case sew_cap.cap_extruded_cylinder_01 --no-write
done
./target/release/examples/corpus_runner --mode full --case pipe.stadium_rail_01 --no-write
```

### 9.3 perf（手工符号化）

```sh
# 计时用 fp 构建（否则无 callchain；flat IP 仍可用于 self 统计）
RUSTFLAGS="-C force-frame-pointers=yes" cargo build --release -p geom-ops --example perf_probe
perf record -q -o /tmp/perf-cap-pipe/cap.data -e cycles:u -g --call-graph fp -F 500 \
  ./target/release/examples/perf_probe --case cap --iters 1 --warmup 0
# 本机 perf 无 libelf，符号全 [unknown]：用脚本把 IP 映射回 nm 符号
python3 /tmp/perf-cap-pipe/symbolize.py /tmp/perf-cap-pipe/cap.data \
  /tmp/perf-cap-pipe/perf_probe.fp   # 必须传“录制时那个二进制”，否则 vaddr 对不上
```

（符号化按 IP→ELF vaddr→nm，二进制一换旧 perf.data 就会错位；所以录制时把
二进制复制一份放在数据旁边。）

布尔压力与 NURBS 布尔在临时副本里跑（避免改 `tests/bench/*.json`）：

```sh
cd /tmp/geom-rs-perf
cargo test --release -p geom-adv --lib m5_stress_curved_boolean -- --ignored --nocapture
BIN=target/release/build/geom-adv/*/out/geom_adv-*   # 见 §9.4
$BIN --ignored --nocapture m51_performance_smoke
```

### 9.4 临时副本插桩（不改工作区源码）

`/tmp/geom-rs-perf/` 是工作区的 rsync 副本（排除了 `target/.git`），只在副本里给
`sew.rs` / `pipe.rs` / `construct.rs` / `surface_edit.rs` 加了 `Instant` 计时和
Gauss 求值计数器（`CAPPHASE/CAPLOOP/CAPFACE/PIPEPHASE/METRIC` 输出），用于
§2.1/§3.1/§3.2 的阶段表。工作区源码未改。

### 9.5 数据位置

- `/tmp/perf-cap-pipe/probe.txt`、`probe_final.txt`：全量探针输出（本报告数字来源之一）
- `/tmp/perf-cap-pipe/{cap,pipe,boolean_stress,nurbsbool}.data`：perf 数据
- `/tmp/perf-cap-pipe/perf_probe.fp`：录制 cap/pipe 时的二进制（符号化必须配对）
- `/tmp/perf-cap-pipe/perf_tops.txt`：四组 perf 的 self 文本 top（可直接当火焰图文本看）
- `/tmp/perf-cap-pipe/symbolize.py`：perf IP → 符号（无 libelf 环境用）
- `/tmp/geom-rs-perf/`：插桩副本（可删）
- `tests/bench/perf-cap-pipe.sh` + `tests/bench/perf-cap-pipe.json`：可复现入口与汇总
- `tests/bench/perf-symbolize.py`：perf.data IP → 符号（perf 无 libelf 时用）

---

## 10. P3 后续（已实施）：曲面布尔热点优化

P0 的“推测”项（§1.1 表 #3、§4.3）已有后续实现与同机实测，详见
[`docs/p3-boolean-perf.md`](p3-boolean-perf.md)。要点：

- 只改 `crates/geom-adv` 的 `boolean_curved` 内部实现；
  `geom-nurbs` / `geom-ops` / `geom-mesh` 算法未动，51 组压力与 OCCT 27 例
  的体积/面积/拓扑逐位不变。
- 51 组压力中位（release，同机，前后各 3 次取中位）：box-cylinder
  **21.14 → 5.52 ms**、cylinder-cylinder **47.94 → 10.11 ms**、sphere-box
  **60.16 → 21.63 ms**（3.83× / 4.74× / 2.78×），优于 P0 §1.1 的 1.4–2×
  估算；目标 ≤12 / ≤30 / ≤35 ms 全部达成。
- 主要手段：`polyline_intersections` 改“B 段 bbox 分箱 + 候选段 + 1e-9 量化
  参数哈希去重”（P0 记录的 34% self 降到 ~2.7%）；点在多边形内改“奇偶 + 最近
  距离单遍融合 + 每面一次 `PolygonIndex`（bbox/边表/v 分箱）”；极点搜索去掉
  第二遍 O(n) 距离；`split_face` 去掉节点焊接 O(n²)、片段 clone 与长度 Vec
  分配。
- NURBS 圆柱 × box（P0 同口径）0.83–0.92 s → HEAD(P2) 0.292 s → P3 0.297 s：
  收益来自 P2，P3 持平不拖慢。
- 复现入口：`crates/geom-adv/src/p3_boolean_perf_tests.rs` 的
  `p3_boolean_snapshot`（`#[ignore]`，支持 `P3_FILTER` 按类别过滤）与 3 个
  结构性 perf 回归测试；命令见 P3 报告 §7。


---

## 11. P4 后续（已实施）：大模型 Brep 三角化面级并行

详见 [`docs/p4-tessellation-parallel.md`](p4-tessellation-parallel.md)。要点：

- 只改 `crates/geom-mesh`：新增内部并行执行器（`std::thread::scope`，无外部
  依赖）与面级并行流程；公共 API、几何算法/阈值均未变。
- 20 例真实 Brep 细档（release，同机交替 A/B）：三角化 **1.135 s → 0.768 s
  （1.48×）**，整进程 wall ~1.26 → 1.04 s。任务书里的 6.35 s 是 P2 之前的
  数字；P2 后 HEAD 已是 1.13 s（`#14` 5.29 s → 0.49 s），本报告不把旧数字
  当基线。
- 332 Brep：20.58 → **15.19 s（1.35×）**；900（206 MiB 模型）：30.33 →
  **21.89 s（1.39×）**；20 例 coarse：0.480 → **0.282 s（1.70×）**。
- 332/900 收益受限于数据本身：重曲面集里 195 个 3 面 Brep 实际只有 1 张有效
  面（另 2 张退化端盖被跳过），单面内部细分是顺序优先队列，面级并行用不上；
  “面内细分并行”按任务要求先不做。
- 确定性：corpus20（20/20）、332（332/332）、900 重/轻（900/900）的网格输出
  与 HEAD 逐字段一致；7 个结构性测试（串行 vs 并行逐位、预算截断回退、
  faces-only 旧路径、重复运行确定性）+ 5 个执行器单测。
- 剩余串行热点：单面内部细分（332 约 50%）、焊接/T 接缝缝合（约 25%）、
  sidecar 的 JSON 解析/序列化（wall 与三角化的差）。

## M6.2 之后（2026-12-07）

P4 剩下的两个串行热点（单面内部细分、焊接/T 接缝）已按“压常数 + 可行处并行”
处理，详见 **[`docs/m6.2-scale-perf.md`](m6.2-scale-perf.md)**：

- 单面细分：中点 arena + 内联只追加边表 + 只入堆 `score>1`（1.73×），
  出队顺序/输出逐位不变；面内并行因会改变顶点编号/顺序而**未做**（报告 §6.1）。
- 焊接：并行收集候选 + 顺序贪心决策（语义逐位一致，3.7×）；
  T 接缝：单面网格空操作快路径 + 内联边表（≈40×）。
- sidecar：网格行改流式序列化（复用缓冲，字节不变）。
- 实测：332 三角化 14.95→8.23 s、900（206 MiB）21.06→11.48 s、
  20 例细档 0.678→0.350 s；wall 分别 −40% / −39% / −38%；4 组语料 diff=0。
