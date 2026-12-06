# P2：NURBS 求值重复校验导致 pipe 质量属性慢

状态：**已修复**。只改 `crates/geom-nurbs` 与 `crates/geom-ops` 的批量入口；
不改 `geom-mesh`/`geom-adv`；不 commit / 不 push。

---

## 0. 结论

| 指标（release，同机，中位） | 修复前（3 次） | 修复后（5 次） | 变化 |
|---|---:|---:|---:|
| `pipe_curve` 后 `solid_volume@1e-8` | **1 038.5 ms** | **48.9 ms** | **21.2×** |
| `pipe_curve` 后 `solid_area@1e-8` | **964.3 ms** | **50.1 ms** | **19.2×** |
| `solid_volume` 单次分配 | 3 029 736 次 / 86.4 MB | **210 次 / 36 KB** | ~14 400× |
| `solid_area` 单次分配 | 3 051 716 次 / 88.3 MB | **22 300 次 / 1.85 MB** | ~137× |
| micro：`evaluate_surface` 99×9 | 5.438 µs/次 | **0.294 µs/次** | **18.5×** |
| micro：`surface_derivatives` 99×9 | 6.328 µs/次 | **0.392 µs/次** | **16.1×** |
| micro：`surface_derivatives` 每调用分配 | 23 次 / 656 B | **0 次 / 0 B** | 0 分配 |
| pipe `volume` / `area` 数值 | 19.505070557 / 78.038557703 | **逐位相同** | 不变 |

- pipe 质量属性目标 **< 0.5 s**：实测 **~50 ms**，留出 10× 余量。
- NURBS 布尔 < 0.5 s 为**估算、未强制**：P0 测得 NURBS 圆柱×box 0.83–0.92 s，
  perf 里约 50% 在分配器、14% 在 per-eval 校验；本次两类成本对公共求值都是
  线性消除，按求值次数估算可到 0.3–0.5 s（**未做端到端实测**）。
- 非法 NURBS 仍在 API 边界返回错误：单点入口做 O(degree²) 局部检查，批量入口
  （`area`/`solid_volume`/`solid_area`/`face_area`/求交）做一次完整校验。

基线用独立 worktree（`HEAD = 9d381f3`）跑同一 `perf_probe`，与 P0 报告
（0.95–1.20 s、6.8–11 µs、23 allocs/656 B）一致；修复后在主工作区同一探针复测。

---

## 1. 根因（代码级）

### 1.1 每次求值都扫描整张控制网（主因）

旧 `crates/geom-nurbs/src/surface.rs`：

```rust
fn nurbs_surface_evaluate(...) {
    validate_nurbs_surface(nurbs)?;   // ← 每次求值都跑
    ...
}
fn nurbs_surface_partials(...) {
    validate_nurbs_surface(nurbs)?;   // ← 每次偏导都跑
    ...
}
```

`validate_nurbs_surface` 是 O(rows×cols)：检查矩形网格、891 个控制点的
`is_finite`、891 个权重的有限正数。pipe 侧面是 99×9 有理环面：

- `solid_volume`/`solid_area` 各约 **131,712 次**求值；
- 每次额外读 ~99×9×(`Point3` 24 B + `f64` 8 B) ≈ 28 KB，131,712 次 ≈ **3.7 GB**
  的额外内存流量，且这些数据多数落在 L1 之外；
- P0 的 perf self 有 **80.6%** 落在 `validate_nurbs_surface`，微基准同 degree 下
  99×9 比 3×2 慢 5–14×，都是这个 O(网格规模) 项的指纹。

### 1.2 basis 层每次求值 23 次分配（次因，且与校验独立）

- `basis_functions` 每次分配 `left`/`right` 2 个 Vec；
- `basis_derivatives` 再分配 `ders`（外层 + 2 行）、`ndu`（外层 + p+1 行）、
  `left`、`right`、`a`（外层 + 2 行），单方向约 13 个 Vec；
- 曲面偏导要算 u、v 两个方向，于是约 **23 次分配 / 656 B 每次**。
  131,712 次求值 → **~303 万次分配 / 86 MB**，与 P0 的
  `ALLOC pipe.solid_volume_1e-8 allocs=3029736 bytes=86442032` 完全吻合。

只删校验只能去掉一半成本；只改分配也仍会被整网格扫描拖住。两项必须一起修。

---

## 2. 修复

### 2.1 校验分层：单点 O(degree²)，批量 O(控制网) 一次

| 位置 | 校验内容 | 频率 |
|---|---|---|
| `evaluate_surface` / `surface_derivatives`（公共单点入口） | 结构 O(1) + 当前 span `(p+1)` 行形状 + 当前 span 控制点/权重的有限性 | 每次求值 |
| `surface::validate_surface`（**新增**，完整扫描） | 整张控制网/权重/次数/结点 | 批量入口循环外一次 |
| `area`（geom-nurbs 批量）、`intersect_curve_surface_report`、`check_general_surface` | 循环前调用一次 `validate_surface` | 每次批量调用 |
| geom-ops `solid_area`、`solid_volume`、`face_area` | 循环前调用一次 `validate_surface` | 每次批量调用 |

新增的 `validate_surface(&Surface)` 只有 NURBS 分支做 O(rows×cols) 扫描；
解析曲面（plane/cylinder/…）的轴向量本来就在单点求值里 O(1) 检查，不重复扫描。

完整校验复用原来的 `validate_nurbs_surface`，错误码保持
`surface.control-points` / `surface.degree` / `surface.knot-count` /
`surface.weights` / `surface.zero-weight` 不变。

### 2.2 单点入口只检查会被索引的 `(p+1)` 行

`nurbs_evaluation_spans`（`crates/geom-nurbs/src/surface.rs`）：

1. O(1) 结构：网格非空、次数 ≥ 1、控制点数 ≥ degree+1、结点数 = 控制点数 +
   degree + 1、有理曲面 `weights.len() == rows`、非有理 `weights` 必须为空；
2. `find_span` 求 u/v 的 span（它保证结果在 `[degree, count-1]`）；
3. 只检查 `span-degree ..= span` 这 `p+1` 行的行宽（以及有理权重的行宽）——
   这是释放版**防越界 panic** 所必需的最小检查；
4. 张量积循环里对真正读到的控制点/权重做有限性/正数检查，非法时返回与旧版
   相同的错误码，不会把 NaN 静默传出去。

因此单点求值的检查量只与 **degree** 有关，与控制网规模无关：
99×9 与 3×2 的 `evaluate_surface` 现在是同一量级（0.294 vs 0.196 µs）。

### 2.3 basis 定长缓冲（0 分配）

`crates/geom-nurbs/src/basis.rs`：

- 新增 `INLINE_DEGREE = 15` / `INLINE_STRIDE = 16`；
- `basis_functions` 的 `left`/`right` 改成栈数组（次数 > 15 回退 Vec，保留任意
  次数可求值）；
- 新增 `basis_derivatives_1`：把 A2.3 的 `(order = 1)` 结果直接写进调用方缓冲，
  内部 `ndu`/`left`/`right`/`a` 全部栈数组；这是曲面偏导的专用零分配路径；
- `basis_derivatives`（Vec 版）原样保留给曲线/高阶回退使用。

正确性用单测 `inline_basis_matches_generic` 逐位（`to_bits`）对比 1..=8 次、
非均匀结点、41 个参数点的值与一阶导，与通用 A2.3 完全一致。

### 2.4 geom-ops 入口

- `solid_area` / `solid_volume`：循环前 `validate_quality_surfaces` 对**面实际
  引用的曲面**完整校验一次（Brep 会保留面编辑的历史表面，未被引用的不校验）；
- `face_area`：取到曲面后完整校验一次，下面的自适应三角形/矩形积分不再重复
  扫整网格；
- 误差优先级基本不变：`solid_volume` 仍在容差/闭合/裸边检查**之后**才做曲面
  校验。

---

## 3. 修复前后数据（同机 release，`perf_probe`）

### 3.1 pipe 质量属性

```
修复前（独立 worktree HEAD=9d381f3，--iters 3）:
pipe.solid_volume_1e-8  median 1038.463 ms  (999.090 / 1060.473)
pipe.solid_area_1e-8    median  964.296 ms  (960.173 /  991.752)
ALLOC volume allocs=3029736 bytes=86442032
ALLOC area   allocs=3051716 bytes=88251824

修复后（主工作区，--iters 5）:
pipe.solid_volume_1e-8  median   48.907 ms  (42.382 / 59.269)
pipe.solid_area_1e-8    median   50.145 ms  (48.477 / 51.740)
ALLOC volume allocs=210    bytes=35960
ALLOC area   allocs=22300  bytes=1848112
```

容差扫描 1e-4…1e-8 全部 ~46–56 ms（旧版 ~0.95–1.10 s），且每个容差的
`volume=19.505070557 area=78.038557703` 与旧版逐位相同；也与 P0 记录一致
（解析值 19.516795582 / 78.067182328，相对 6.0e-4 / 3.7e-4，属模型离散误差）。

剩下的 210 次分配来自质量属性入口的少量 Vec/错误路径；`solid_area` 的 2.2 万次
来自 UV 多边形切分/递归细分的容器，已不在逐点求值路径上。

### 3.2 微基准（99×9 pipe 有理曲面 vs 3×2 双线性）

```
修复前:
evaluate_surface    3x2  0.396 us/call   99x9  5.438 us/call
surface_derivatives 3x2  1.187 us/call   99x9  6.328 us/call
surface_derivatives allocs/call=23.00 bytes/call=656.0

修复后:
evaluate_surface    3x2  0.196 us/call   99x9  0.294 us/call
surface_derivatives 3x2  0.294 us/call   99x9  0.392 us/call
surface_derivatives allocs/call=0.00 bytes/call=0.0
```

**99×9 的求值成本已与小网格同量级**，说明结构校验不再随控制网规模增长。

---

## 4. 数值一致性

- 求值公式、张量积展开顺序、有理商法则、Gauss 积分节点/自适应判据全部未改；
- `basis_derivatives_1` 与通用 A2.3 逐位一致（`to_bits` 单测）；
- pipe 的 `volume`/`area` 在 1e-4…1e-8 全部容差下与修复前逐位相同；
- 全 workspace `cargo test --release --workspace` 通过（含 geom-adv 布尔、
  geom-mesh、sidecar），既有数值断言无一变化。

---

## 5. 安全边界与行为差异

### 5.1 仍然报错的非法输入（有测试）

`crates/geom-nurbs/tests/surface_eval_validation.rs` 覆盖：空控制网、非矩形
网格、次数 0、控制点数不足 degree+1、结点数不符、权重网格不同形、非有理曲面
带 weights、权重 0/负/NaN/Inf、当前 span 内控制点 NaN/±Inf。这些在
`evaluate_surface`、`surface_derivatives`、`validate_surface` 三处都返回原错误码。

释放版不会 panic/UB：所有被索引的行/列都在索引前检查；`find_span` 的 span
恒在合法范围；`debug_assert!` 只用于额外不变量（A2.2/A2.3 缓冲长度、次数 ≥ 1），
不承担释放版防越界职责。`#![forbid(unsafe_code)]` 不变。

### 5.2 明确的语义收窄（有意）

单次 `evaluate_surface(u, v)` 只保证“**本次求值用到的那部分控制网**合法”。
如果坏控制点/权重在**当前 span 之外**，单点求值不会报错（这正是性能来源）；
批量入口 `validate_surface` 仍会完整扫描并报错。

测试 `evaluation_stays_local_but_full_validation_catches_off_span_data` 固定了
这个契约：8×2 网格第 0 行放 NaN，`u=1.0` 的单点求值成功（span 只到 5..7 行），
`u=0.0` 的求值报 `surface.control-points`，`validate_surface` 也报错。

因此“非法 NURBS 在 API 边界报错”由批量入口保证：
`area`、`intersect_curve_surface(_report)`、`intersect_surface_surface` 的
曲面检查、`solid_area`、`solid_volume`、`face_area` 都会先做完整校验。

### 5.3 公共 API

- 既有公共函数签名/语义/错误码未改（`evaluate_surface`、`surface_derivatives`、
  `area`、geom-ops 各入口）；
- **新增** `geom_nurbs::surface::validate_surface`（additive，供批量入口复用
  同一套校验规则）；未改 `lib.rs` 的既有 re-export 列表；
- 未改 `Cargo.toml`、未新增依赖（没有引入 `smallvec` 等），未改 mesh/adv。

---

## 6. 回归

```sh
# 任务要求
cargo test -p geom-nurbs -p geom-ops
# 全仓（release）
cargo test --release --workspace
```

| 范围 | 结果 |
|---|---|
| `cargo test -p geom-nurbs -p geom-ops` | 全绿（geom-nurbs 245 项 / geom-ops 319 项；新增 13 项） |
| `cargo test --release --workspace` | 全绿（geom-core/brep/mesh/adv/sidecar/wasm 等） |
| `cargo fmt --all -- --check` | 通过 |
| `cargo check -p geom-nurbs -p geom-ops --release` | 无 warning |

新增结构性测试（不写墙钟断言）：

- `crates/geom-nurbs/tests/surface_eval_validation.rs`（11 项）：非法曲面在
  单点/完整校验两层的错误码；span 外坏点不被单点求值扫描、但被
  `validate_surface` 捕获；
- `crates/geom-nurbs/tests/surface_eval_alloc.rs`（1 项）：99×9 曲面 512 次
  `evaluate + derivatives` 的堆分配数 **必须为 0**（计数 `GlobalAlloc`），
  有理/非有理各一遍；
- `crates/geom-nurbs/src/basis.rs::inline_basis_matches_generic`：定长缓冲与
  通用 A2.3 逐位一致。

---

## 7. 复现

```sh
# 修复后（主工作区）
cargo run --release -p geom-ops --example perf_probe -- --case pipe --iters 5 --warmup 1
cargo run --release -p geom-ops --example perf_probe -- --case micro

# 修复前基线：在任意 HEAD=9d381f3 的独立 worktree 里跑同样命令即可
```

---

## 8. 未做 / 后续

- **NURBS 布尔未端到端实测**（任务标“估算，不强制”）。本次改动对公共
  `surface_derivatives`/`evaluate_surface` 生效，布尔里的曲面采样自动受益；
  若要在报告里给出硬数字，可对 `boolean_curved` 的 NURBS 圆柱×box 用例补一条
  探针。
- **曲线路径未改**：`curve::derivatives` 仍走 Vec 版 `basis_derivatives`。
  cap 的曲线采样热点已由 P1 单独处理（`3fd3127`）；如后续还要压曲线求值，
  可复用同一定长缓冲思路。
- `basis_derivatives` 的通用 Vec 版可作为下一轮优化对象（次数 > 15 的曲面
  或高阶曲线导数才会走到，当前不是热点）。
