# P4：大模型 Brep 三角化面级并行

状态：**已实现并回归**。只改 `crates/geom-mesh`（新增内部并行 helper、面级并行
流程与结构性测试）；不改 `geom-core` / `geom-nurbs` / `geom-ops` / `geom-adv`
的算法；不改公共 API（`tessellate` 签名/`TessellationOptions` 字段不变）；未
commit / 未 push。

---

## 0. 结论（先看这一节）

### 0.1 一个必须先说明的口径问题

任务背景里的“**20 例真实 Brep 细档 6.35 s**”是 **P2 之前**的数字。当前 HEAD
（`3da2b14`，P1/P2/P3 已落）同机、同参数实测已经是 **1.13 s**：P2 的 NURBS
求值优化把 20 例里最重的 `#14`（开放 NURBS 5 面）从 5.29 s 降到 ~0.49 s，正好
解释了 6.35 → 1.13 的差。本报告所有“前后”都用**同一台机器、同一天、同一
release 配置、交替运行**的 HEAD 与 P4 对比，不拿旧数字当基线。

- 对任务书写的 6.35 s：P4 后 0.77 s（三角化）/ 1.04 s（整进程 wall），
  即 **优于 6.35 s 的 8.2× / 6.1×**，`< 3.2 s` 的目标早已满足（而且 P2 之后
  HEAD 本身就已满足）。
- 对**当前** HEAD 基线：P4 的增量是 **1.48×**（20 例细档，三角化）。

### 0.2 实测结果（release，同机交替 A/B，各 2–3 次取中位）

| 数据集 | 参数 | HEAD 三角化 | **P4 三角化** | 三角化加速 | HEAD wall | **P4 wall** | wall 加速 |
|---|---|---:|---:|---:|---:|---:|---:|
| 20 例真实 Brep（细档） | d=0.01, angle=0.35, maxTri=1e6 | 1.135 s | **0.768 s** | **1.48×** | ~1.26 s | **1.04 s** | 1.21× |
| 20 例真实 Brep（coarse） | d=0.05 | 0.480 s | **0.282 s** | **1.70×** | ~0.67 s | **0.47 s** | 1.43× |
| 332 Brep（重曲面集） | d=1.0, maxTri=100k | 20.58 s | **15.19 s** | **1.35×** | 21.87 s | **19.33 s** | 1.13× |
| 900 Brep（206 MiB 模型） | d=1.0, maxTri=100k | 30.33 s | **21.89 s** | **1.39×** | ~34.4 s | **26.81 s** | 1.28× |
| 900 Brep（1.73 GiB 模型，轻量集） | d=1.0, maxTri=100k | 0.669 s | **0.653 s** | 1.02×（持平） | 1.92–2.07 s | 2.07–2.22 s | 持平 |

- 逐 Brep（20 例，三角化中位）：`#14` 493→**212 ms（2.33×）**、`#13` 162→
  **86 ms（1.88×）**、`#8` 100→**78 ms（1.28×）**、`#3`（单面 378 m 大面）
  425→**380 ms（1.12×，不退化）**；小模型 `#0/#6/#11` 0–1 ms → 0–1 ms
  （走串行阈值路径，不付线程开销）。
- **逐位一致**：`corpus20` 20/20 行、332 332/332 行、900（重/轻）900/900 行的
  网格输出（positions/indices/triangleCount/stats 除 `elapsedMs` 外）与 HEAD
  **逐字节相同**（`cmp` 级：JSON 解析逐字段相等 0 差异）。
- **为什么 332/900 只有 1.35–1.39×**：这两个重曲面集里占大头的 3 面 Brep
  （195 个、15.5 s / 18.6 s）实际只有 **1 张有效面**，另外 2 张是退化端盖
  （`采样后不足 3 个点` / `面积退化`，HEAD 也跳过 417 张面）。单面内部的
  自适应细分是**顺序优先队列**，面级并行用不上；任务书把“面内细分并行”列为
  高风险可选项且要求先不做，本轮遵守。单面大模型仍能从“面内 3D 映射/顶点
  求值展平并行”拿到 1.1–1.2×。

### 0.3 关键取舍

- 并行粒度 = **face**（提取/建状态/自适应细分）与**展平后的顶点/三角形**
  （状态建立/3D 映射）；线程用 `std::thread::scope` 临时创建，**不驻留线程池**。
- 合并顺序固定：结果按下标写回、按 face→三角形顺序合并，因此**并行输出与
  串行逐位相同**，与线程数无关。
- 自适应细分的**全局优先队列语义**必须保留：预算不受限时按面并行“各自二分
  到收敛”与全局队列的逐面子序列完全一致；预算会被触及时**整条流水线自动改用
  串行参考路径重算**，保证 `maxTriangles` 截断语义逐位不变（见 §3.4）。
- 小模型阈值：基础三角形 < 512（400 维以下）/ 顶点 < 512 / 最终三角形 < 4096
  走原串行路径，不创建线程；线程数硬上限 32。

---

## 1. 口径与环境

| 项 | 值 |
|---|---|
| 机器 | WSL2，Linux 6.18.54.1-microsoft-standard-WSL2，16 vCPU，31 GiB |
| 编译 | workspace `--release`（`lto="thin"`, `codegen-units=1`） |
| 基线 | `git HEAD = 3da2b14`（P1/P2/P3 已落）；基线二进制由 HEAD 源码另建并复制到 `/tmp/sidecar-head`，与 P4 二进制交替运行 |
| 计时 | 进程内 `tessellationMs`（`tessellate()` 调用区间）+ `/usr/bin/time` wall；同参数交替跑 2–3 次取中位 |
| 输入 | `tests/corpus/corpus20.ndjson`（20 例，5.5 MB）；`/tmp/breps332-only.ndjson`（332 行，重曲面集，来自 206 MiB 3dm）；`/tmp/breps216-900-only.ndjson`（900 行，同源）；`/tmp/breps900-only.ndjson`（900 行，来自 1.73 GiB 模型，轻量平面集） |
| 参数 | 20 例：`--deflection 0.01/0.05 --angle 0.35 --max-triangles 1000000`；332/900：`--deflection 1.0 --angle 0.35 --max-triangles 100000`（与 `docs/m2a-report.md` §4.2 一致） |
| 正确性 | `cargo test -p geom-mesh -p geom-core -p geom-ops` 全绿；另做 4 组语料逐字段 diff 与 7 个结构性单测 |
| 变量 | 同机负载波动约 ±5–10%；只把“中位 / 量级 / 交替 A/B”当结论 |

**术语**：`三角化` = `geom_mesh::tessellate()` 的 `tessellationMs`（不含 JSON
解析与输出序列化）；`wall` = 整进程（含 serde 解析/序列化）。332 的 248 MB
输出序列化约 1–2 s，wall 与三角化的差主要来自这里。

---

## 2. 现状测量（HEAD，P4 之前）

### 2.1 20 例细档：逐 Brep 分布（临时探针，串行）

| 指标 | 值 |
|---|---:|
| 三角化总耗时 | 1.07–1.16 s |
| 4 个重例占比 | `#14` 415 ms、`#3` 355 ms、`#13` 137 ms、`#8` 62 ms ≈ 91% |
| 其余 16 例合计 | < 60 ms |
| 最大单面占比 | `#3` 单面 355 ms / 总 1071 ms = **33%**（单面内部细分 263 ms） |

细档阶段分布（4 个重例合计）：`heap_refine` 约 55%、`weld+stitch` 约 16%、
`map3d` 约 12%、`face_new` 约 9%、extract/area 约 1%。

### 2.2 332 Brep：阶段分布（临时探针，串行）

| 阶段 | 耗时 | 占比 |
|---|---:|---:|
| 拓扑边采样 `build_edge_samples` | 2.4 ms | 0.0% |
| 首遍面提取 `extract_all` | 174 ms | 0.8% |
| 边界面积收敛 + 重提取 | 579 ms | 2.7% |
| 逐面状态建立 `FaceRefinement::new` | 5.26 s | **24.7%** |
| 自适应细分（全局优先队列） | 8.24 s | **38.7%** |
| 3D 映射/定向 | 2.81 s | **13.2%** |
| 焊接 + T 接缝缝合 + 法线 | 4.24 s | **19.9%** |

**关键数据观察**（决定了 P4 的收益上限）：332 的 1199 张面里有 **417 张被
HEAD 跳过**（退化端盖/采样不足），其中重活几乎都在“1 张有效面 + 2 张跳过端盖”
的 3 面 Brep 上；单面内部的自适应细分串行占 332 总时间的 ~50%，而面级并行
对它无能为力。

---

## 3. 实现

### 3.1 新增内部并行执行器（`crates/geom-mesh/src/parallel.rs`）

只依赖 `std`，不新增外部依赖：

- `parallel_map_owned(items, threads, f)`：按值并行映射。原子下标动态领任务
  （面级任务耗时不均，避免固定分块拖尾），结果**按下标写回**。
- `parallel_map_ref(items, threads, f)`：只读并行映射。同质大批量工作（顶点
  求值、三角形定向）按连续区间静态切块，无每任务锁。
- `thread_count / clamp_threads / face_stage_threads / work_stage_threads /
  map_stage_threads`：并行度判定。硬上限 **32**；`GEOM_TESS_THREADS` 仅供
  基准/排查覆盖（`1` = 全串行）。
- **panic 传播**：`std::thread::scope` 在 join 阶段重新抛出工作线程 panic，
  调用方拿不到半成品网格；共享槽位取锁时用 `into_inner` 避免锁中毒再叠一层
  panic 掩盖原始 panic（有单测）。
- **资源上限**：线程数 ≤ 32；每个 `tessellate` 调用结束即 join，不驻留、
  不漏线程；每个面的状态/求值仍是纯局部数据，无跨线程共享可变状态。

阈值（结构性单测覆盖）：

| 阶段 | 并行条件 |
|---|---|
| 面提取（重提取） | `基础三角形数 >= 512` 且 `threads > 1`，且 ≤ 面数 |
| 状态建立（顶点求值） | `总基础顶点数 >= 512`（**单面也并行**），≤ 顶点数 |
| 自适应细分 | `面数 >= 2` 且 `基础三角形数 >= 512` 且预算未触发 |
| 3D 映射 | `最终三角形数 >= 4096`（**单面也并行**），≤ 三角形数 |

### 3.2 面级并行的四个阶段

1. **重提取**（`extract_all_parallel`）：边界面积收敛修改采样后，逐面独立
   重提取；结果按下标排列。
2. **状态建立**（`build_states`）：把每个面的每个顶点 3D 位置/法向/折痕探测
   展平成 `(face, vertex)` 任务；失败原因取**最小顶点下标**（与串行“遇到
   第一个失败顶点即返回”一致）。
3. **自适应细分**（`refine_faces_in_parallel`）：每个面用自己的优先队列按
   “分数降序、同分三角形下标升序”二分到收敛。与串行全局队列在**同一面**上
   的子序列完全相同（分数只依赖本面状态，跨面互不影响），因此预算不受限时
   逐位一致。另有一个副产物：单面优先队列条目是 16 B（全局条目 24 B），
   单面重细分反而比全局队列快 ~20%。
4. **3D 映射**（`map_faces`）：先把每个面的网格压实、按面前缀和确定全局顶点
   偏移，再把 `(面, 三角形)` 展平成定向任务并行；结果仍按 face→三角形顺序
   合并。单面大模型也能用满线程。

### 3.3 串行参考路径保持不变

`threads == 1`（或低于所有阈值）时，所有阶段走 P4 之前的代码路径：
`extract_all` / `FaceRefinement::new`（串行装配）/ 原全局优先队列 /
原 3D 映射。这条路径既是“小模型不退化”的保证，也是预算截断的精确语义与
测试参考。`legacy`（faces-only 旧行，无拓扑）继续走全局 K 轮 1→4，细分本身
不并行，只并行状态建立/3D 映射。

### 3.4 预算截断的精确处理

串行全局队列 `while triangle_count < budget` 会在预算处截断，按面并行“各自
跑到收敛”则可能越过预算。处理方式：

- 并行细分把“新增三角形数”累加，若 `base_total + added <= budget`，结果与
  串行一致，直接采用；
- 否则返回 `BudgetOverflow`，外层**丢弃本次全部中间结果**，用
  `threads = 1` 把整条流水线重跑一次（`tessellate_with_threads` 里的
  `match`）。串行路径永远不会溢出，因此一定能终止。

代价是“预算真正受限”的输入会跑两遍（正确性优先）。注意串行计数器
`triangle_count` 累加的是**子三角形数**（不是净增数），所以并行预演的总数
约为 `2 × 最终存活三角形数 − 基础三角形数`：当某个 Brep 的最终三角形接近
预算的一半时就会触发重跑。332/900 的重例最终 51922 个三角形，预演总数
99998 ≤ 100000，刚好不触发；20 例（预算 1M）不会触发。若后续遇到贴近预算的
大模型，这是“正确性优先”的性能悬崖，可改成边细分边检查预算提前中止预演。

### 3.5 不改的东西

- 不改 deflection/角度/水密/面积收敛/耳切/细分准则/焊接容差/T 接缝规则。
- 不改公共 API：`tessellate()`、`TessellationOptions`、`Mesh`/`FaceStats`/
  `MeshStats` 结构不变；`tessellate_with_threads` 是 `pub(crate)`，仅测试用。
- 不改 `geom-core`/`geom-nurbs`/`geom-ops`/`geom-adv`。
- 输出 warnings 的**拼接顺序**有一处差别：串行全局队列跨面交错产生，P4 按
  face 顺序收集（集合相同、每次运行确定）。网格/统计不受影响，测试按集合比较。

---

## 4. 前后对照

### 4.1 20 例细档：逐 Brep（三角化中位，3 次）

| Brep | 面数 | HEAD | **P4** | 加速 | 说明 |
|---|---:|---:|---:|---:|---|
| `#14` | 5 | 493 ms | **212 ms** | **2.33×** | 5 张有效面：面级细分/状态/映射全并行 |
| `#13` | 4 | 162 ms | **86 ms** | **1.88×** | 基础网格已足够，收益来自状态/映射并行 |
| `#8` | 3 | 100 ms | **78 ms** | **1.28×** | 同上，面数少 |
| `#3` | 1 | 425 ms | **380 ms** | **1.12×** | 单面 378 m 大面：细分串行，3D 映射面内并行 |
| `#0/#6/#11` | 1/6/11 | 0–1 ms | **0–1 ms** | 持平 | 基础三角形 < 512，走串行阈值路径 |

### 4.2 332 Brep：阶段前后（同一临时探针，t=1 vs 默认 16 线程）

| 阶段 | 串行 | **并行** | 说明 |
|---|---:|---:|---|
| 首遍提取 | 174 ms | 178 ms | 首遍串行（用于判定阈值），持平 |
| 面积收敛 + 重提取 | 579 ms | **535 ms** | 重提取按面并行；收敛本身仍串行 |
| 状态建立 | 5.26 s | **1.78 s** | 3.0×；逐顶点跨面展平 |
| 自适应细分 | 8.24 s | **7.90 s** | 1.04×；195 个 3 面重例只有 1 张有效面 |
| 3D 映射 | 2.81 s | **1.58 s** | 1.8×；逐三角形跨面展平 |
| 焊接 + 缝合 | 4.24 s | **4.10 s** | 串行（全局语义，见 §6） |
| **合计（探针）** | 21.32 s | **16.08 s** | 干净测量：20.58 → 15.19 s |

4 面且 4 张都有效的 24000 基础三角形 Brep（11 个）能拿到 1.45×
（HEAD 126–130 ms → P4 84–93 ms）。

### 4.3 900 / coarse

- 900（206 MiB 模型）：三角化 30.33 → 21.89 s（1.39×），wall ~34.4 → 26.8 s。
- 900（1.73 GiB 模型轻量集）：三角化 0.669 → 0.653 s（持平）。该集以平面/
  低曲率小 Brep 为主，多数低于并行阈值，走串行路径，不退化。
- 20 例 coarse：三角化 0.480 → 0.282 s（1.70×），wall ~0.67 → 0.47 s。

---

## 5. 确定性证据

### 5.1 语料逐字段 diff（HEAD 二进制 vs P4 二进制）

| 语料 | 行数 | 差异行 | 比较字段 |
|---|---:|---:|---|
| `corpus20`（细档） | 20 | **0** | positions/indices/triangleCount/stats（除 `elapsedMs`） |
| 332 Brep | 332 | **0** | 同上 |
| 900（206 MiB 模型） | 900 | **0** | 同上 |
| 900（1.73 GiB 模型） | 900 | **0** | 同上 |

即除耗时统计外输出逐字段相同；P4 的串行路径与并行路径（1/2/3/4/8/16 线程）
也都在单测里和串行参考逐位比对。

### 5.2 结构性测试（`cargo test -p geom-mesh`）

`crates/geom-mesh/src/tessellate_parallel_tests.rs`（7 个，秒级，不做墙钟断言）：

1. `multi_face_corpus_matches_serial_bitwise`：`#8/#13/#14`，串行 vs 8 线程，
   网格/面积（`to_bits`）/逐面统计/细分级别/警告集合全一致。
2. `single_large_face_matches_serial_bitwise`：`#3` 单面 5.7 万三角形，覆盖
   “面内 3D 映射并行”仍逐位一致。
3. `small_models_stay_serial_and_unchanged`：`#0/#1/#6/#11` 低于阈值 →
   `face_stage_threads == 1`，输出与串行一致（小模型不付线程开销）。
4. `budget_limited_refinement_falls_back_to_serial_path`：`#14` 预算 20000
   会截断细分 → 触发 `BudgetOverflow` → 串行重算，结果与串行参考一致。
5. `budget_skipped_refinement_matches_serial`：预算 1024 < 基础三角形数
   （14852）→ 不细分，并行/串行一致。
6. `legacy_faces_only_path_matches_serial`：faces-only 旧行（全局 K 轮路径）
   并行/串行一致。
7. `repeated_parallel_runs_are_bitwise_identical`：同一输入重复跑 3 次，
   顶点/索引/面积逐位相同（防调度不确定性）。

`crates/geom-mesh/src/parallel.rs` 另有 5 个单测：线程数上限/夹取、阈值行为、
两种 map 的顺序保持、工作线程 panic 传播。

### 5.3 既有回归

- `cargo test -p geom-mesh -p geom-core -p geom-ops`：全绿（含 `corpus5`、
  `seam_corpus`、`volume_regression`、`construct_tessellation` 等）。
- `cargo fmt -p geom-mesh -- --check`、`cargo clippy -p geom-mesh --all-targets
  --no-deps`：干净。

---

## 6. 限制与未做（如实记录）

1. **单面内部的自适应细分仍串行**，这是 332/900 只拿到 1.35–1.39× 的主因：
   重曲面集的大头是“1 张有效面”的 3 面 Brep，单面细分占其 ~50–70% 时间。
   任务书把“面内细分并行”列为高风险可选项并建议先不做，本轮遵守；它也是
   后续最大的剩余优化点（需要在不改变二分顺序/输出顶点编号的前提下做
   推测预取或批量求值，风险高）。
2. **焊接 + T 接缝缝合串行**（332 约 25%、20 例约 16%）：`Mesh::weld` 的
   “先出现者为代表”语义与 `stitch_t_junctions` 的逐轮插入顺序都与顺序强相关；
   本轮没有改动，避免输出变化。它现在已是单一最大串行阶段。
3. **JSON 解析/输出序列化在 geom-mesh 之外**：332 的 wall 20.3 s 里约 4 s 是
   serde（输入解析 + 248 MB 输出序列化），所以 wall 加速（1.13×）明显低于
   三角化加速（1.35×）。要压 wall 需要 sidecar 侧并行/流式输出，不在本任务
   授权范围。
4. **预算受限的输入会跑两遍**：并行预演越过 `maxTriangles` 时整条流水线改用
   串行重算（§3.4）。这是为了逐位一致而付的 2× 代价，只在预算真正截断时发生。
5. **warnings 顺序**按 face 收集，与串行全局队列的跨面交错顺序不同（集合
   相同、确定性相同）；网格/统计不受影响。
6. **嵌套并行**：本实现默认 `tessellate` 由单线程调用；若外部已经多线程地
   逐 Brep 调 `tessellate`，可能出现超订（每调用最多 32 线程）。当前
   `geom-sidecar` 是逐 Brep 串行调用，不受影响。
7. **未改几何算法/阈值**：deflection 收紧规则、面积收敛目标、折痕/角度准则、
   焊接容差、T 接缝规则全部原样保留。

---

## 7. 复现

```sh
export PATH="$HOME/.cargo/bin:$PATH"
cd /home/zhuoju36/software-automation/geom-rs

# 0) 基线二进制（HEAD 源码）与 P4 二进制交替跑
git stash            # 若工作区有 P4 改动
cargo build --release -p geom-sidecar
cp target/release/geom-sidecar /tmp/sidecar-head
git stash pop
cargo build --release -p geom-sidecar

# 1) 20 例细档（三角化 + wall）
/usr/bin/time -f 'wall=%e' /tmp/sidecar-head --tessellate --deflection 0.01 --angle 0.35 \
  --max-triangles 1000000 --input tests/corpus/corpus20.ndjson --stats >/dev/null
/usr/bin/time -f 'wall=%e' target/release/geom-sidecar --tessellate --deflection 0.01 \
  --angle 0.35 --max-triangles 1000000 --input tests/corpus/corpus20.ndjson --stats >/dev/null

# 2) 332 / 900（重曲面集；输入按 docs/m2a-report.md §4.2 生成，不入库）
/usr/bin/time -f 'wall=%e' target/release/geom-sidecar --tessellate --deflection 1.0 \
  --angle 0.35 --max-triangles 100000 --input /tmp/breps332-only.ndjson --stats >/dev/null

# 3) 串行对照（验证并行不改变结果；也可用来复现阈值）
GEOM_TESS_THREADS=1 target/release/geom-sidecar --tessellate ... 

# 4) 确定性 diff（忽略每行 stats.elapsedMs）
python3 - <<'PY'
import json
def load(f):
    out=[]
    for line in open(f):
        v=json.loads(line)
        if isinstance(v.get('stats'), dict):
            v['stats'].pop('elapsedMs', None)
        out.append(v)
    return out
print(load('/tmp/head-332.ndjson') == load('/tmp/mesh332.ndjson'))
PY

# 5) 测试 / 格式 / clippy
cargo test -p geom-mesh -p geom-core -p geom-ops
cargo fmt -p geom-mesh -- --check
cargo clippy -p geom-mesh --all-targets --no-deps
```

**测量数据**（`/tmp`，未入库）：`/tmp/sidecar-head`（HEAD 二进制）、
`/tmp/head-{fine,332,900h,900}.ndjson`（HEAD 输出）、
`/tmp/final-{20,332,900h,900l}.ndjson`（P4 输出）、`/tmp/ab.log`（交替 A/B）、
`/tmp/p4prof332*.prof`（阶段探针，已从源码移除）。

---

## 8. 改动文件

| 文件 | 内容 |
|---|---|
| `crates/geom-mesh/src/parallel.rs` | **新增**：面级并行执行器（scoped thread、两种 map、线程数/阈值判定、5 个单测） |
| `crates/geom-mesh/src/tessellate.rs` | 面级并行主流程：`tessellate_with_threads`/`tessellate_impl`、预算溢出串行重算、`build_states`（跨面展平）、`refine_faces_in_parallel`/`refine_to_exhaustion`、`map_faces`/`orient_triangle`、`extract_all_parallel`；串行路径保持原样 |
| `crates/geom-mesh/src/tessellate_parallel_tests.rs` | **新增**：7 个结构性/逐位一致性测试（真实 corpus20 + faces-only fixture） |
| `crates/geom-mesh/src/lib.rs` | 注册 `mod parallel`（私有）；模块文档补 P4 说明 |
| `docs/p4-tessellation-parallel.md` | 本报告 |
| `docs/perf-profile.md` | 追加 P4 后续说明与指针 |
