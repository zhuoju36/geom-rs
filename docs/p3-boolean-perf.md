# P3：曲面布尔热点优化（折线求交 / 面片切分 / 点分类）

状态：**已优化并回归**。只改 `crates/geom-adv`（`boolean_curved.rs` 及其内部
helper、P3 探针/回归测试）；不改 `geom-nurbs` / `geom-ops` / `geom-mesh` 的
算法；不改公共 API；未 commit / 未 push。

---

## 0. 结论

release、同机、51 组 M5 曲面布尔压力（每组 3 次取中位）：

| 类别 | P0 记录 | P3 基线（HEAD `43d80bc`，3 次中位） | **P3 后（3 次中位）** | 目标 | 相对基线加速 | 相对目标余量 |
|---|---:|---:|---:|---:|---:|---:|
| box-cylinder | 19.5 ms | 21.14 ms | **5.52 ms** | ≤ 12 ms | **3.83×** | 2.17× |
| cylinder-cylinder | 53.5 ms | 47.94 ms | **10.11 ms** | ≤ 30 ms | **4.74×** | 2.97× |
| sphere-box | 60.5 ms | 60.16 ms | **21.63 ms** | ≤ 35 ms | **2.78×** | 1.62× |
| 全 51 组总耗时 | — | 6.48 s（3 次：6.42–6.53） | **~2.4 s**（2.36–2.39） | — | ~2.7× | — |

（P3 后三次复测：box 5.23/5.52/5.59 ms、cyl 10.11/8.86/10.12 ms、
sphere 21.63/22.99/20.96 ms；取中位。基线三次：box 21.14/20.94/23.71、
cyl 47.94/50.49/47.30、sphere 60.16/63.26/59.85。）

- 三个目标全部达成，且相对 P0 记录分别为 **3.53× / 5.29× / 2.80×**。
- 51 组仍是 **48 成功 / 3 显式错误**，失败仍是同 3 个
  `boolean.curved-tangent`（`box-cylinder[4]-r1-h2.5-z0` 的并/交/差），
  没有为性能放宽任何错误路径。
- 51 组的体积/面积（`{:.17e}`，18 位有效数字）与拓扑计数（面/边/顶点/trim/环/shell/
  naked）**逐例逐位一致**（`CASE` 快照 diff 为空；见 §3.1）。
- OCCT 27 例：geom 侧体积/面积/面数/naked **逐位不变**；对 OCCT 的最大相对
  误差 体积 **5.74e-5**、面积 **2.14e-5**（容差 1e-4），**27/27 仍通过**。
- NURBS 圆柱 × box 的收益主要来自 P2：P0 的 0.83–0.92 s → HEAD(P2) 中位
  **0.292 s**；P3 后中位 **0.297 s**（噪声内，P3 探针 3 次中位 0.2715 s），
  即 **P3 不拖慢 NURBS 对**。详见 §4。

---

## 1. 口径与环境

| 项 | 值 |
|---|---|
| 机器 | WSL2，Linux 6.18.54.1-microsoft-standard-WSL2，16 vCPU，31 GiB |
| 编译 | workspace `--release`（`lto="thin"`, `codegen-units=1`），单线程 |
| 基线 | `git HEAD = 43d80bc`（P2 已落）；基线用同机独立 worktree 检出同一 commit、同一 release 配置测量，P3 后在主工作区测量 |
| 计时 | 每类 51 组用例各 3 次取中位（`Instant`，与 P0/M5 压力同一口径）；探针另做 3 次取中位 |
| 正确性 | `cargo test -p geom-adv`、51 组压力（含 `Brep::validate` + `naked_edges=0` + 报告≈独立质量属性）、OCCT 27 例、51 例快照逐位 diff |
| perf | LBR callgraph（本机 perf 无 libelf，仍用 `tests/bench/perf-symbolize.py` 手工符号化） |
| 变量 | 同机负载波动约 ±5–10%；结论只用中位/量级，不把单次小差异当收益 |

基线数字与 P0 记录（19.5/53.5/60.5 ms）同量级但略慢，属于 P0 报告写明的
同机负载波动；本报告的所有“前后”一律用**同一台机器、同一套用例、同一口径**
的 P3 基线与 P3 后对比。

---

## 2. 热点与修复

P0 已定位（51 组压力，self）：`polyline_intersections` 34.2%、
`split_face` 17.7%、`point_in_polygon` 9.3%、`sincos` 6.6%、`add_solid` 5.9%、
`integrate_uv_triangle` 4.4%；`build_events` 仅 0.44%。P3 基线复测一致
（34.1% / 17.7% / 9.5% / 6.5% / 6.3% / 4.2%，`build_events` self 0.6%）。

### 2.1 `polyline_intersections`：包围盒分箱候选 + 量化参数去重

旧实现：

```text
for i in A 段:
  for j in B 段:                 // O(n_a·n_b)，每对都重算 B 段 bbox
    精确 3D bbox 判定 → segment_closest
    output.iter().any(...)       // O(k²)，按 A 参数 1e-9 去重
```

新实现（`SegmentBins` + `ParameterDedup`，见 `boolean_curved.rs`）：

- B 段的 bbox 只算一次；取 B 包围盒跨度最大的轴，把每段按 `[min−tol, max+tol]`
  放进均匀桶（CSR 扁平结构，桶数 `≈ 4·√n`，上限 512；小输入仍走原双层循环，
  阈值 `min(n_a,n_b) ≤ 2` 或 `n_a·n_b ≤ 1024`）。
- A 段只查它 `[min−tol, max+tol]` 覆盖的桶，候选段去重后仍按 `j` 升序；
  桶内段照旧走**逐位相同**的精确 3D bbox 判定与 `segment_closest`。
  因此候选集是旧段对集合的**超集**，交点/参数/顺序不变。
- 去重改为参数 `1e-9` 量化哈希：新交点与已接受交点的 A 参数相差
  `≤ 1e-9` 即丢弃，查相邻 3 个桶精确比较（相差一个量化单位的参数必然落在
  `k−1..=k+1`），语义与旧线性扫描逐位一致，但不再 O(k²)。
- `build_events` 另加两层 O(1) 剪枝：`Source` 缓存的 3D 包围盒（交线 × 面边界、
  交线 × 交线），以及端点事件对 `nearest_on_source` 的包围盒预判；与
  `polyline_intersections` 的相交判定容差一致，不会漏事件。

效果：该函数 self 从 34.1% 降到全量 profile 的 **2.7%**；box-cylinder 分类
profile 里 2.5%，且 51 组压力里绝大多数“交线 × 面边界”调用在进入分箱前就被
bbox 剪掉。

### 2.2 点在多边形内（`point_in_polygon` / `polygon_contains`）：单遍融合 + 复用索引

旧实现每次查询：

1. `polygon_contains`：O(n) 边界距离（**每边一次 sqrt**）；
2. 未命中再进 `geom_ops::uv::point_in_polygon`：又一遍 O(n) 边界距离；
3. 再一遍 O(n) 射线奇偶。

新实现（`point_in_polygon_fast`、`PolygonIndex`）：

- **单遍融合**：一次遍历同时算射线奇偶和最近边平方距离；`sqrt` 只在最后做一次。
  距离公式与 `geom_ops::uv::distance_point_segment` 的运算顺序一致，所以
  `sqrt(最小值²)` 与旧最小距离逐位相同；射线交点仍按旧 `(current, previous)`
  取向公式计算，比较逐位一致。
- **`PolygonIndex`**：包围盒 + 边表 + 按 `v` 的均匀分箱，**每个多边形只建一次**。
  - 射线奇偶只扫 `v` 所在桶（跨过该 `v` 的边必然在该桶）；
  - 边界距离只扫 `|dv| ≤ tolerance` 的桶（距离 ≤ tolerance 的边必在其中）；
  - `contains` / `inside_or_boundary` / `min_distance_sq_all` 分别对应旧的
    `polygon_contains` / `point_in_polygon` / `distance_to_polygon_boundary`。
- 使用点：
  - `add_solid` 的面包围盒 7×7 内部采样（每面 49 次，旧实现每次 3 遍 O(n)）；
  - `piece_inside_face`（每片段 3 个点，复用面索引）；
  - `trace_regions` 的区域过滤、洞归属；
  - `SolidClassifier::region_test`（直接复用分析阶段的索引，容差覆盖时不再重建）；
  - `pole_of_inaccessibility`（256 网格点，见 2.3）；
  - `side_sample` 只查 1–2 个候选就返回，保持单遍直接判定（不建索引）。

效果：51 组压力 self 从 9.5% 降到全量 profile 的 **2.2% min-distance +
少量 parity/floor**；box-cylinder 里对应约 12%（`min_distance_sq_near` 8.2% +
`parity` 4.2%），但都被 `PolygonIndex` 的桶化限制在局部边。

### 2.3 `pole_of_inaccessibility`：去掉第二遍 O(n) 距离

旧实现每个区域 256 个网格点，每点：`point_in_polygon`（2 遍 O(n)）+
`distance_to_polygon_boundary`（第 3 遍 O(n)，每边 sqrt）+ 洞判定。
新实现：

- `coarse` 多边形建一次 `PolygonIndex`，洞也各建一次；
- `inside_or_boundary` 用桶判定；内点的 clearance 用 `min_distance_sq_all`
  一次全边遍历（**不再有第二遍距离**）；
- 网格点顺序、`clearance > best` 的严格比较、最终完整多边形复核全部保留。

效果：`pole` 被内联进 `trace_regions`；区域分类的总成本显著下降，且
`trace_regions` 从内联在 `split_face` 里的 17.7% 变成可单独符号化的
12.0%（全量）/ 21.9–26.1%（两类解析各占的剩余主体）。

### 2.4 `split_face`：去重复采样/分配

- `NodeIndex`：节点焊接改空间哈希（按 `weld` 分格 + 相邻 27 格，命中多个时仍
  返回下标最小者），替代每次插入线性扫全部节点 + 3D 距离的 O(n²)；
- `cycle_polygon` / `piece_outgoing_angle`：不再为每个片段 `clone`/反序
  `collect` 一份点列，直接按方向遍历（首点重合判定和角度公式不变）；
- `polyline_midpoint` / 折线弧长取点：去掉长度 `Vec` 分配，改两遍遍历
  （累加顺序与旧实现相同）；
- `split_face` 里 `cut.facets[other_side].clone()` 改为借用；
- `Source::event_at`：线性扫描改二分（`events` 天然按 `t` 升序，等价）。

这些改动只减少分配/扫描，不改变片段顺序、节点编号、环顺序或浮点表达式。

---

## 3. 正确性证据

### 3.1 51 组压力：体积/面积/拓扑逐位一致

P3 探针 `p3_boolean_snapshot`（`#[ignore]`）对 51 组逐例打印：

```text
CASE <label> op=<op> status=ok V=<{:.17e}> A=<{:.17e}> faces= edges= verts= trims= loops= shells= naked=
CASE <label> op=<op> status=err code=<code>
```

P3 前（HEAD）与 P3 后各跑一次，`diff` 只比较 `CASE` 行：

```text
$ diff before.cases after.cases
# 空（51 行全部一致）
```

即 51 例的 `V/A`（`{:.17e}`，18 位有效数字）与 面/边/顶点/trim/环/shell/naked 全部一致；
`P3STRESS ... success=48 errors=3`，错误码与错误用例也完全一致。

### 3.2 OCCT 27 例

- geom 侧 `tests/bench/m5-occt-geom.json` 的 volume/area/faces/naked_edges
  与 HEAD 逐位相同（脚本对比 27 例，差异 0）；
- 对 `tests/bench/m5-occt-results.json` 里 OCCT 结果：最大相对误差
  **volume 5.735e-5、area 2.143e-5**，均在 1e-4 容差内 ⇒ 27/27 仍通过；
- 该测试同时断言 `naked_edges=0`、`Brep::validate`、体积/面积 > 0。

### 3.3 NURBS 对（受益于 P2，记录数字）

用 P0/`m51_performance_smoke` 同口径（NURBS 圆柱 r=1.2/h=1.0 ×
box `[-1,1]×[-1,1]×[-1,2]` 的交集）：

| 构建 | 中位 |
|---|---:|
| P0 记录（P2 前） | **0.831 / 0.889 / 0.917 s**（3 次） |
| HEAD（P2 后） | **0.292 s**（5 次：0.273/0.284/0.292/0.297/0.312） |
| P3 后 | **0.297 s**（5 次：0.254/0.278/0.297/0.299/0.308；探针 3 次中位 **0.2715 s**） |

结论：P2 把该 NURBS 用例从 ~0.89 s 降到 ~0.29 s（约 3.1×）；P3 对它是噪声内
持平（不拖慢）。结果值：`V=3.8036433568`、`A=14.8311245083`、`faces=10`，
对解析盒-圆柱交集 `3.8036436326` 的相对体积差 **7.25e-8**（远小于 1e-4）；
既有单测 `nurbs_cylinder_intersection_matches_analytic` 仍通过。

---

## 4. 修复前后 profile 对照

同一台机器，LBR callgraph，self 聚合。

**P3 基线（HEAD，51 组压力，6 658 样本）**

| self | 函数 |
|---:|---|
| 34.1% | `polyline_intersections` |
| 17.7% | `<Analysis>::split_face`（含内联的面追踪/极点搜索） |
| 9.5% | `geom_ops::uv::point_in_polygon` |
| 6.5% | libm（`sincos` 等，质量属性求导） |
| 6.3% | `<Analysis>::add_solid` |
| 4.2% | `integrate_uv_triangle` |
| 3.4% | `piece_inside_face` |
| 1.9% | `segment_closest` |

**P3 后（快照探针，3 148 样本；含末尾 NURBS 探针，故 NURBS 求值栈占比偏高）**

| self | 函数 |
|---:|---|
| 12.0% | `trace_regions`（面追踪/极点搜索主体） |
| 9.5% | `sincos`（质量属性求导） |
| 7.3% | `morecore`（分配器） |
| 5.4% | `integrate_uv_triangle` |
| ~4.5% / 3.8% / 2.5% | `surface_derivatives` / NURBS 累加 / basis |
| 2.7% | `polyline_intersections_with_stats` |
| 2.2% | `PolygonIndex::min_distance_sq_near` |
| 1.8% | `PolygonIndex::new` |

**按类别（P3 后）**

- box-cylinder（476 样本）：`trace_regions` 26.1%、`min_distance_sq_near` 8.2%、
  分配器 ~10.7%、`PolygonIndex::new` 5.5%、`parity` 4.2%、`Projector::project` 3.4%、
  `polyline` 2.5%；
- cylinder-cylinder（301 样本）：`trace_regions` 21.9%、分配器 ~13%、
  `min_distance_sq_near` 6.6%、`sincos` 4.6%、`polyline` 4.3%、`subdivide_curve` 4.3%；
- sphere-box（1 260 样本）：`sincos` 21.8% + `integrate_uv_triangle` 14.3% +
  `surface_derivatives`/`normalize_parameters`/`fmod` ~16% + 分配器 ~6%
  ≈ **报告体积/面积积分**；`trace_regions` 12.1%、`polyline` 4.5%。

即：解析对（box-cyl/cyl-cyl）剩下的最大块是面追踪/区域分类本身；球面盒的
剩余大头是 `boolean_curved` 内部**报告质量属性**的 UV 积分（P3 未动，见 §6）。

---

## 5. 结构性性能回归测试

新增 `crates/geom-adv/src/p3_boolean_perf_tests.rs`（普通 `#[test]`，秒级，
不写墙钟断言）：

1. `p3_polyline_intersections_index_matches_brute_force_and_bounds_candidates`
   - 两条 512 点空间圆：分箱输出与旧双层循环实现**逐位相等**；
   - 断言走分箱（`brute_force=false`）、候选段对 `< n_a·n_b / 8`
     （实测远低于该界）、`aabb_passed ≤ candidate_pairs`、`hits == 输出数`、
     `dedup_buckets ≤ hits`。
2. `p3_polyline_intersections_small_stays_brute_force`
   - 小输入保持直接双层循环；V 形交点产生的重复命中被去重为 1，
     去重哈希只占 1 个桶（结构性断言，不是计时）。
3. `p3_point_in_polygon_index_matches_reference`
   - 64 边星形 + 4 边方形，25×25 网格 + 顶点/边中点/±容差偏移；
   - `PolygonIndex::contains` 与旧 `geom_ops::uv` 组合语义逐点相等；
     `inside_or_boundary` 与 `point_in_polygon` 逐点相等。

另有 `p3_boolean_snapshot`（`#[ignore]`，手动跑）：51 组逐例快照 + 三档中位
+ NURBS 对；支持 `P3_FILTER=box-cylinder|cylinder-cylinder|sphere-box` 只看
一类（perf 调优/逐类复现）。

---

## 6. 未做 / 边界（如实记录）

- **不改 `build_events` 的事件聚类**：P0 已证实 self 仅 0.44%，P3 只在其外层
  加了 bbox 剪枝与二分事件查找，聚类算法本身未动。
- **不优化报告质量属性的 UV 积分**（`integrate_uv_polygon` /
  `integrate_uv_triangle` / `surface_derivatives`）：它现在占到 sphere-box 的
  约 50%（sincos+integrate+求导），但改动其求积规则会改变报告体积/面积的
  数值，超出 P3“只优化求交/切分/分类、结果逐位不变”的范围；目标已在未动它
  的前提下达成。若后续要再降 sphere-box，应单独立项并重新建立数值对拍基线。
- **`trace_regions`** 仍是解析对的最大剩余项（box-cyl 26%、cyl-cyl 22%）：
  本次只去掉了它内部的重复点分类/分配（极点搜索、洞归属、片段反序 clone）。
  进一步收益需要改平面图追踪结构本身（例如按区域缓存半边/边表），本轮未做。
- **NURBS 对**：P3 的改动对它是噪声内持平；其 0.29 s 主要受益于 P2 的求值
  去重复校验。若需继续降，应继续在 `geom-nurbs` 的数值 S-S/求值路径上做，
  不在本任务授权范围内。
- 未 commit / 未 push；`tests/bench/*.json` 是测试运行时生成的产物，
  测量后已恢复为仓库原状（数字只记录在本报告）。

---

## 7. 复现

```sh
export PATH="$HOME/.cargo/bin:$PATH"
cd /home/zhuoju36/software-automation/geom-rs

# 1) 51 组逐例快照（体积/面积 17 位 + 拓扑）与三档中位 + NURBS 对
cargo test -p geom-adv --release --lib p3_boolean_snapshot -- --ignored --nocapture
#    只跑一类（perf 用）
P3_FILTER=box-cylinder \
  cargo test -p geom-adv --release --lib p3_boolean_snapshot -- --ignored --nocapture

# 2) 51 组 M5 压力（48 成功 / 3 显式错误；中位）
cargo test -p geom-adv --release --lib m5_stress_curved_boolean -- --ignored --nocapture

# 3) OCCT 27 例（geom 侧数据；再与 tests/bench/m5-occt-results.json 对比）
cargo test -p geom-adv --release --lib m5_occt_compare_geom_side -- --ignored --nocapture

# 4) 结构与正确性回归（默认测试集，含 3 个结构性 perf 用例）
cargo test -p geom-adv

# 5) NURBS 对（P0 同口径单测）
cargo test -p geom-adv --release --lib m51_performance_smoke -- --ignored --nocapture

# 6) fmt / clippy
cargo fmt --all -- --check
cargo clippy -p geom-adv --all-targets --no-deps
```

perf（本机 perf 无 libelf，需要手工符号化；LBR callgraph 可用）：

```sh
BIN=$(ls -t target/release/build/geom-adv/*/out/geom_adv-* | grep -v '\.d$' | head -1)
perf record -q -o /tmp/p3.data -e cycles:u --call-graph lbr -F 999 \
  "$BIN" --ignored --nocapture p3_boolean_snapshot
python3 tests/bench/perf-symbolize.py /tmp/p3.data "$BIN"
```

P3 测量数据（本报告数字来源，均在 `/tmp`，未入库）：

- `/tmp/p3-baseline-snapshot.txt`、`/tmp/p3-final-snapshot.txt`：51 组前后快照
  （`CASE` 行 diff 为空）；
- `/tmp/p3-baseline-occt-geom.json`、P3 后 `tests/bench/m5-occt-geom.json`：
  OCCT 27 例 geom 侧前后（逐位相同，测量后已 git restore）；
- `/tmp/p3-baseline-stress.json`、`/tmp/p3-final-stress.txt`：51 组压力前后；
- `/tmp/p3-perf/`：`lbr.data`（基线 LBR callgraph；`base.data` 为同次无 callgraph 的 flat 记录）、`final2-*.data`（P3 后按类别）。

---

## 8. 改动文件

| 文件 | 内容 |
|---|---|
| `crates/geom-adv/src/boolean_curved.rs` | P3 主体：`SegmentBins`/`ParameterDedup`/`polyline_intersections_with_stats`、`PolygonIndex`/`point_in_polygon_fast`、`NodeIndex`、`Source.bbox`、`AnalysisFace.loop_index`、`pole`/`side_sample`/`cycle_polygon`/`piece_outgoing_angle`/`event_at` 去分配、`build_events` bbox 剪枝 |
| `crates/geom-adv/src/p3_boolean_perf_tests.rs` | 新增：51 组快照探针（`#[ignore]`）+ 3 个结构性性能回归测试 |
| `crates/geom-adv/src/m5_stress_tests.rs` | 仅把 `curved_boolean_cases` / `BoolCase` 提升为 `pub(crate)` 供 P3 探针复用（无算法改动） |
| `crates/geom-adv/src/lib.rs` | 注册 P3 测试模块 |
| `docs/p3-boolean-perf.md` | 本报告 |
| `docs/perf-profile.md` | 追加 P3 后续说明与指针 |
