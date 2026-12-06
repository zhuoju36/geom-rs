# M5 验证与 OCCT 对拍报告

状态：完成（2026-12-06）。本报告只做**验证/对拍**：新增测试、基准脚本与结果 JSON，
不改 geom-rs 几何算法与公共 API；未 commit / push。

- 机器：Linux 6.18 WSL2 x64，Intel Xeon E5-2620 v4 @ 2.10 GHz，16 vCPU；
  Rust 1.100.0（release，`lto = "thin"`、`codegen-units = 1`）；
  Node v24.19.0；bio sidecar OCCT **7.9.1**（`/tmp/bio-occt-sidecar-build/bio-occt-sidecar`）。
- 计时口径：同机 release、warm-up 后取中位；计时轮次为**空载**（无其它编译/测试
  并发）。geom 侧只计算子调用本身，OCCT 侧只计 `bodyBoolean` RPC，质量属性
  `bodyQuery` 不计入耗时。
- 所有 JSON/脚本都在 [`tests/bench/`](../tests/bench/)，报告中的表可由
  `tests/bench/m5-occt-table.md` 直接复核。

## 1. 全量测试

| 仓库 | 命令 | 结果 |
|---|---|---|
| geom-rs | `cargo test --workspace` | **954 passed / 0 failed**（修复前基线）；5 ignored（4 个 M5 手跑用例 + 既有 `m51_performance_smoke`）。M5.1 修复后 `cargo test -p geom-adv --lib --test blend_shell --test m45_volume_cavity --test planar_boolean` 为 lib 160 + 集成 44 全绿（新增 2 个用例） |
| geom-rs | `cargo fmt --all --check` | 通过 |
| bio | `pnpm test`（含 `tsc -b`、AI 工具手册/品牌检查） | **11,752 tests / 11,731 pass / 0 fail / 21 skipped**（201 suites） |
| bio | `pnpm run typecheck`（全部 tsconfig + 检查脚本） | 通过（exit 0） |

说明：

- geom-rs 新增的 3 个压力测试与 1 个 OCCT 数据采集测试均标 `#[ignore]`，
  默认 `cargo test --workspace` 不跑重活，全量通过数保持 954；
  显式运行命令见 §7。
- bio 的 `pnpm test` 从 `tsc -b` 开始，因此 TypeScript 构建也覆盖在内；
  `pnpm run typecheck` 额外覆盖全部包的 `--noEmit` 检查。两条命令均 exit 0。

## 2. M5 正确性压力测试（geom-rs，release）

脚本：[`tests/bench/m5-stress.sh`](../tests/bench/m5-stress.sh)。
结果 JSON：`tests/bench/m5-stress-{curved-boolean,surface-surface,pipe-sew-cap}.json`。

### 2.1 曲面布尔（51 组）

覆盖 box-cylinder（轴穿盒，8 种半径/高度/轴向位置 × 3 op）、sphere-box
（球冠/赤道带/角落/完全内含/偏心，6 种 × 3 op）、cylinder-cylinder
（垂直轴 Steinmetz 2 种 + 平行轴偏心 1 种，各 3 op）。

| 类别 | 成功 | 显式错误 | 中位耗时 |
|---|---:|---:|---:|
| box-cylinder | 21 | 3（`boolean.curved-tangent`） | 10.67 ms |
| sphere-box | 18 | 0 | 27.90 ms |
| cylinder-cylinder | 2 | 7（`boolean.curved-non-manifold`） | 21.91 ms |
| **合计** | **41**（含 1 个显式空结果） | **10** | 总 3.53 s |

> 上表是**修复前**基线。M5.1 修复后复测：box-cylinder 21/3、sphere-box 18/0、
> cylinder-cylinder 9/0，合计 **48 成功 / 3 显式错误**（仅剩相切），总 7.17 s；
> 详见 §6.1。

断言口径：

- 非空成功结果：`naked_edges=0`、`Brep::validate()` 通过、体积/面积 > 0；
  另用 `trimmed_solid_volume/area` 独立复算，和 `report` 的相对差 ≤ `1e-6`；
- 显式空结果（完全内含的球−盒差集）：体积 0、面数 0，记为成功空结果，不伪造实体；
- 失败只接受 `boolean.*` 显式错误码且错误说明非空；**无 panic**；
- 10 个显式错误均为已知输入退化/限制：
  - `boolean.curved-tangent`：圆柱半径恰等于盒半宽（r=1.0，侧面与盒面相切），
    按约定显式拒绝，不伪造；
  - `boolean.curved-non-manifold`：垂直轴圆柱的并/差（M5 总结已记录的限制），
    以及本组平行轴偏心圆柱的并/交/差；交集（Steinmetz）本身成功。

### 2.2 曲面-曲面 S-S（30 组）

覆盖 NURBS×NURBS（12）、NURBS×平面（8）、NURBS×球（3）、NURBS×圆柱（3）、
Revolution/Extrusion 组合（4）；NURBS 控制网/相位由固定种子 LCG 生成。

| 类别 | 组数 | 中位耗时 |
|---|---:|---:|
| nurbs-nurbs | 12 | 50.94 ms |
| nurbs-plane | 8 | 22.36 ms |
| nurbs-sphere | 3 | 26.28 ms |
| nurbs-cylinder | 3 | 16.19 ms |
| revolution-extrusion | 4 | 8.05 ms |
| **合计** | **30** | 总 1.04 s |

- 共 **82 条交线**，每条交线的每个采样点都在两张曲面上重新求值：
  **最大残差 9.39e-9 < 1e-8**（库自报 `max_distance` 同样 < 1e-8）；
- 单对最大耗时 72.8 ms（< 30 s 看门狗），无 panic、无死循环；
- 组合全部 `supported=true`；相切/截断只给 warning，不伪造曲线。

### 2.3 pipe / sew / cap（34 + 8 组）

| 类别 | 组数 | 中位耗时 | 断言 |
|---|---:|---:|---|
| line pipe（随机 r∈[0.1,1]、L∈[0.5,5]） | 16 | 0.019 ms | 水密；V=πr²L、A=2πrL+2πr²（1e-9 相对） |
| arc pipe（随机 R/r/张角） | 10 | 0.28 ms | 水密；V=πr²·Rθ（1e-9） |
| 闭合圆环面 pipe | 4 | 0.085 ms | 水密；V=2π²Rr²、A=4π²Rr（1e-9） |
| 无端盖圆管 | 2 | 0.020 ms | 显式开放（flags/solid 关闭 + 有裸边）；侧面积 2πrL |
| 线性渐变圆台 | 2 | 0.026 ms | 水密；V=πL(r₁²+r₁r₂+r₂²)/3（1e-9） |
| 两半盒 `sew_faces` | 3 | — | 水密；V=2·size²（1e-9） |
| 开口盒 `cap_boundaries` | 3 | — | 先断言有裸边，封盖后水密；V=size³ |
| 开口圆柱 `cap_boundaries` | 2 | — | 两端裸边 → 封盖后水密；V=πr²h |

合计 **34 组 pipe + 8 组 sew/cap**，全部通过，总耗时 2.80 s；未出现 panic/死循环。

## 3. 与 OCCT 对拍（重点：曲面布尔）

用例尺寸只在 [`m5-occt-cases.json`](../tests/bench/m5-occt-cases.json) 写一份，两侧共用；
脚本 [`m5-occt-compare.sh`](../tests/bench/m5-occt-compare.sh)：
geom 侧 `boolean_curved` + `trimmed_solid_volume/area`，OCCT 侧 bio
`NativeOcctSidecar`：`bodyCreate`（box/cylinder/sphere）→ `bodyBoolean`
（union/common/cut）→ `bodyQuery(kind:"mass")`（`BRepGProp` B-rep 积分，
**不是网格/顶点口径**）。

| case | geom V | OCCT V | ΔV/V | geom A | OCCT A | ΔA/A | geom ms | OCCT ms | status |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| box-cyl-r1.2-h1-union | 12.720246 | 12.720249 | 2.11e-7 | 33.756467 | 33.756479 | 3.69e-7 | 31.65 | 37.76 | PASS |
| box-cyl-r1.2-h1-intersection | 3.803643 | 3.803645 | 4.45e-7 | 14.831122 | 14.831130 | 5.10e-7 | 33.90 | 31.89 | PASS |
| box-cyl-r1.2-h1-difference | 8.196357 | 8.196355 | 2.06e-7 | 36.217928 | 36.217931 | 6.55e-8 | 26.74 | 35.73 | PASS |
| box-cyl-r0.6-h2.5-union | 12.565530 | 12.565487 | 3.44e-6 | 33.885062 | 33.884956 | 3.14e-6 | 8.85 | 11.33 | PASS |
| box-cyl-r0.6-h2.5-intersection | 2.261906 | 2.261947 | 1.78e-5 | 9.801648 | 9.801769 | 1.23e-5 | 9.50 | 8.41 | PASS |
| box-cyl-r0.6-h2.5-difference | 9.738111 | 9.738053 | 5.95e-6 | 39.539929 | 39.539822 | 2.69e-6 | 9.78 | 9.96 | PASS |
| sphere-box-r0.75-cap-union | 17.636227 | 17.636246 | 1.10e-6 | 52.908695 | 52.908739 | 8.19e-7 | 36.72 | 13.34 | PASS |
| sphere-box-r0.75-cap-intersection | 0.130895 | 0.130900 | 3.84e-5 | 2.159724 | 2.159845 | 5.59e-5 | 17.60 | 11.81 | PASS |
| sphere-box-r0.75-cap-difference | 1.636183 | 1.636246 | 3.83e-5 | 6.871993 | 6.872234 | 3.50e-5 | 38.50 | 11.65 | PASS |
| sphere-box-r1.0-corner-union | 12.084556 | 12.084486 | 5.80e-6 | 33.982111 | 33.981748 | 1.07e-5 | 34.51 | 20.87 | PASS |
| sphere-box-r1.0-corner-intersection | 3.354227 | 3.354305 | 2.33e-5 | 11.584248 | 11.584623 | 3.23e-5 | 26.54 | 15.15 | PASS |
| sphere-box-r1.0-corner-difference | 0.834556 | 0.834486 | 8.40e-5 | 8.442644 | 8.443030 | 4.57e-5 | 32.17 | 18.90 | PASS |
| cyl-cyl-r0.5-steinmetz-intersection | 0.666633 | 0.666667 | 5.02e-5 | 3.999799 | 4.000000 | 5.02e-5 | 25.73 | 33.50 | PASS |
| cyl-cyl-r0.4-steinmetz-intersection | 0.341316 | 0.341333 | 5.02e-5 | 2.559871 | 2.560000 | 5.02e-5 | 27.75 | 29.37 | PASS |

- **14/14 PASS**：体积相对误差 2.06e-7 ~ 8.40e-5，全部 < 1e-4；OCCT
  `query(valid)` 14/14 为 `true`；没有放宽阈值。
> 上表是修复前（14 组）的记录。M5.1 修复后用例扩到 **27 组**（新增 corner
> phase 0.0/0.27/0.4 与垂直轴交圆柱 union/difference r=0.4/0.5），
> **27/27 PASS**，体积相对误差 1e-9 ~ 5.74e-5；复测表见
> [`tests/bench/m5-occt-table.md`](../tests/bench/m5-occt-table.md)。

- 误差最大的三个用例都来自 geom-rs 的**输出折线/面片近似**（与 M5 总结一致，
  不是对拍口径差异）：
  - `cyl-cyl-*-steinmetz` 5.02e-5：geom 输出折线近似，解析值 16r³/3；OCCT
    体积与解析值一致到 1e-9；
  - sphere cap difference 3.83e-5、sphere corner difference 8.40e-5：
    球面裁剪区域的面积分误差，随几何配置放大但仍 < 1e-4。
- 耗时（同机、空载、warm-up 后中位）：geom 8.85–38.50 ms（中位 27.25），
  OCCT 8.41–37.76 ms（中位 17.02）。**两者口径不等价**：OCCT 是 sidecar
  RPC 墙钟（含 NDJSON 编解码 + 进程往返），geom 是进程内算子；因此不把
  毫秒差解读为“快慢”，只作数量级记录。体积/面积才是对拍结论。

## 4. 其它 M5 能力的对拍状态（N/A 及原因）

| 能力 | 状态 | 原因 |
|---|---|---|
| pipe / sweep / shell | N/A | 该 sidecar（OCCT 7.9.1 最小构建）握手能力表没有 pipe/sweep/shell 方法，body 核心只有 create/boolean/transform/tessellate/query/import/export。无可对拍 API。 |
| `brepFillet` 圆角（变/定半径） | N/A | sidecar 没有 `brepFillet` 方法；有 `filletBox`（自建盒）与 `filletBrepEdges`/`blendBrepEdges`（输入 BREP 文本字节）。geom-rs 没有 BREP 文本读取器，无法把 geom-rs 的圆角实体送入 OCCT 做同实体对拍；各自对解析值不构成真实对拍，故 N/A。 |
| S-S 曲线长度/拓扑 | N/A | sidecar 没有曲面-曲面求交 API（只有 `blendBrepSurfaces` 建过渡面），曲线长度/闭环/分支拓扑没有外部参照。 |

## 5. 性能记录（release，warm-up 后中位，空载）

| 场景 | 组数 | 中位 / 极值 | 总耗时 |
|---|---:|---|---:|
| 曲面布尔（全部成功+错误） | 51 | 类别中位 10.67 / 21.91 / 27.90 ms | 3.53 s |
| S-S | 30 | 类别中位 8.05–50.94 ms；单对最大 72.8 ms | 1.04 s |
| pipe / sew / cap | 34+8 | 0.019–0.28 ms | 2.80 s |
| OCCT 对拍 geom 侧 | 14 | 8.85–38.50 ms（中位 27.25） | — |
| OCCT 对拍 OCCT 侧（RPC） | 14 | 8.41–37.76 ms（中位 17.02） | — |

注：并发负载已注明——上述计时轮次均在下述重活结束后单独执行：geom 全量测试、
bio `pnpm test` 与 `pnpm run typecheck` 均已结束；未同时跑编译器/测试。

## 6. 失败 / 已知问题（不伪造、不修改算法）

> **2026-12-06 修复说明**：本节第 1、2 条记录的问题已在 M5.1 正确性修复中解决，
> 详见 [`m5.1-curved-boolean.md` §7 修复记录](./m5.1-curved-boolean.md)。
> 修复只动 `crates/geom-adv/src/boolean_curved.rs` 与 `boolean_curved_tests.rs`，
> 未改 geom-core/nurbs/ops 算法；修复后复测数据见本节末尾的「复测」小节。

1. **球切片接缝相位敏感（已修复）**：
   同一 corner 几何（球 r=1.0 @ (0.2,0,0)，盒 `[-1.5,-1.5,-0.75]..[1.5,1.5,0.5]`），
   修复前 `sphere_slices_brep` 的 phase = 0.0 与 0.27 时 `boolean_curved` 三个 op
   都返回 `boolean.curved-non-manifold`；phase = 0.14711199234250705（压力测试同
   相位）正常。根因是交线折线弦高（~6.5e-5）大于事件求交容差（4e-5），事件时有时
   无；另外 phase=0.4/0.6 修复前会「水密但静默少一个球冠」。修复后任意相位三个 op
   一致且与解析体积对拍（OCCT 用例已加入 phase=0.0/0.27/0.4）。
2. 曲面布尔的显式拒绝（修复后 3/51，均无 panic、带可读原因）：
   - `boolean.curved-tangent`：圆柱半径恰等于盒半宽（相切）；
   - 完全内含的球−盒差集 → 显式空结果（`empty=true`，V=0），不是失败。
   修复前另有 7 组 `boolean.curved-non-manifold`（垂直轴圆柱并/差、平行轴偏心
   圆柱），现已全部成功且水密。
3. OCCT 最小构建不支持 STEP/IGES（DataExchange 未编译），与本任务对拍项无关；
   N/A 项已在 §4 逐条给出原因。
4. 未发现死循环：S-S 单对 30 s 看门狗正常结束；修复后曲面布尔 51 组总耗时 7.17 s
   （交线采样加密的代价）。

### 6.1 修复后复测（release，2026-12-06）

| 类别 | 修复前成功/错误 | 修复后成功/错误 | 中位耗时（修复前 → 后） |
|---|---:|---:|---:|
| box-cylinder | 21 / 3 | 21 / 3（仅相切） | 10.67 → 25.95 ms |
| sphere-box | 18 / 0 | 18 / 0 | 27.90 → 62.30 ms |
| cylinder-cylinder | 2 / 7 | **9 / 0** | 21.91 → 56.85 ms |
| 合计 | 41 / 10 | **48 / 3** | 3.53 → 7.17 s（总） |

- OCCT 对拍扩到 **27 组**（corner phase 0.0/0.27/0.4/0.1471 三种 op，垂直轴交
  圆柱 union/difference r=0.4/0.5），体积相对误差 1e-9 ~ 5.74e-5，**27/27 PASS**；
  表见 [`tests/bench/m5-occt-table.md`](../tests/bench/m5-occt-table.md)。
- 球切片 phase 0.0/0.1471/0.27/0.4/0.9 与开发期 20 个相位（0…6 rad）三种 op
  全部成功/水密，体积对拍解析值 <1e-4。
- 上述「中位耗时」是同一台机器 release、空载下 `m5_stress` 复测；耗时增加来自
  交线采样加密（弦高目标 2×`chord_tolerance`）与事件正规化，属正确性修复的代价。

## 7. 复现

```sh
cd /home/zhuoju36/software-automation/geom-rs
export PATH="$HOME/.cargo/bin:$PATH"

# 全量测试
cargo test --workspace

# M5 压力（release；写 tests/bench/m5-stress-*.json）
tests/bench/m5-stress.sh

# OCCT 对拍（geom 侧 + bio NativeOcctSidecar；写 m5-occt-*.json/table.md）
tests/bench/m5-occt-compare.sh
```

前置：`bio/node_modules` 已安装；sidecar 可执行（默认
`/tmp/bio-occt-sidecar-build/bio-occt-sidecar`，可用 `BIO_OCCT_SIDECAR_BIN` 覆盖）；
Node ≥24（直接运行 bio 的 TS 客户端，可用 `BIO_OCCT_CLIENT` 覆盖）。
`m5-occt-compare.sh` 先跑 geom 侧 `m5_occt_compare_geom_side` 写
`m5-occt-geom.json`，再运行 `m5-occt-compare.mjs` 用同一份
`m5-occt-cases.json` 驱动 OCCT sidecar，合并写 `m5-occt-results.json` 并打印上表。

## 8. 产物与改动范围

新增（未改公共 API / 未改几何算法；未 commit / push）：

- 测试：`crates/geom-adv/src/m5_stress_tests.rs`（3 个 `#[ignore]` 压力测试）、
  `crates/geom-adv/src/m5_occt_compare_tests.rs`（geom 侧对拍数据采集）；
  `crates/geom-adv/src/lib.rs` 仅加 `#[cfg(test)] mod` 声明，
  `crates/geom-adv/Cargo.toml` 仅加 `[dev-dependencies] serde_json`；
- 脚本/数据：`tests/bench/m5-*.sh`、`m5-occt-compare.mjs`、`m5-occt-cases.json`、
  `m5-stress-*.json`、`m5-occt-{geom,results}.json`、`m5-occt-table.md`；
- 文档：本文件 + `tests/bench/README.md` 的 M5 段。

产物都是 KB 级 JSON/Markdown，不含大文件。

## 9. 验收对照

| 验收项 | 结果 |
|---|---|
| 全量测试绿 | geom-rs 954/0；bio 11,752/0 fail（`pnpm test`、`typecheck` 均 exit 0） |
| 曲面布尔 ≥50 组、成功水密、失败显式不 panic | 51 组；41 成功（1 空结果）全部 `naked_edges=0`+validate+V/A>0；10 个显式 `boolean.*` 错误，无 panic |
| S-S ≥30 组、无 panic/死循环、残差 <1e-8 | 30 组 / 82 条交线；最大残差 9.39e-9；单对最大 72.8 ms |
| pipe/sew/cap ≥20 组、体积对拍/水密 | 34 + 8 组；解析体积 1e-9 相对，全部水密 |
| OCCT 对拍真实体积/面积/耗时 | 14/14 PASS；ΔV/V 2.06e-7–8.40e-5；OCCT 7.9.1 B-rep `BRepGProp` |
| N/A 有原因 | pipe/sweep/shell、brepFillet、S-S 曲线长度/拓扑均已列原因 |
| 不改算法/API、不 commit/push | 仅测试/基准/文档；无算法/公共 API 改动；未 commit/push |
