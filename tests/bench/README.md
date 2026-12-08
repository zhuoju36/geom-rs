# tests/bench（M4.5 起）

`tests/bench/` 放**跨内核差分基准**的脚本与结果（与 `bench/` 的性能基准、
`tests/corpus/` 的统一内核算例库是三条不同的线）。

> 统一内核算例入口（15 个功能、200 例 / 188 fast、一键 fast/full + OCCT 参考回填）见
> [`tests/corpus/README.md`](../corpus/README.md)；本目录保留 M4.5/M5 的
> 历史差分基准与口径。

## M4.5：geom-rs vs OCCT 同输入差分

报告：[`docs/m4.5-benchmark.md`](../../docs/m4.5-benchmark.md)。

| 文件 | 作用 |
|---|---|
| `compare-m45.mjs` | 编排脚本：跑 geom 侧 example、驱动 OCCT sidecar、合并写 JSON、打印 Markdown 表 |
| `results-boolean.json` | 6 个布尔用例 × 并/交/差，两侧体积/面积/拓扑/耗时 + 解析值 |
| `results-construct.json` | box/圆柱/圆锥/球 + 扫掠放样 N/A 理由 |
| `results-fillet.json` | 圆角真差分 + 倒角/抽壳 N/A 理由 |
| `results-m45.json` | 上面三段的合并快照（一次跑的全部数据） |
| `results-summary.json` | 逐行对照（机器可读，25 行） |

geom 侧数据由
[`crates/geom-adv/examples/m45_bench.rs`](../../crates/geom-adv/examples/m45_bench.rs)
产出：**用例坐标/解析值/OCCT 构造描述只在 Rust 里写一份**，脚本读它的 `inputs`
字段去构造 OCCT 侧，避免两侧各维护一份坐标。

## 复现

```sh
cd <geom-rs>
export PATH="$HOME/.cargo/bin:$PATH"

# 一键（编译 geom → 驱动 OCCT → 写 JSON + 打印表）
node tests/bench/compare-m45.mjs

# 只跑 geom 侧
cargo run --release -p geom-adv --example m45_bench > /tmp/geom-m45.json

# 复用已有 geom JSON
GEOM_JSON=/tmp/geom-m45.json node tests/bench/compare-m45.mjs
```

环境变量：

| 变量 | 缺省 | 说明 |
|---|---|---|
| `BIO_OCCT_BIN` | `/tmp/bio-occt-sidecar-build/bio-occt-sidecar` | OCCT sidecar 可执行文件 |
| `BIO_OCCT_CLIENT` | `../bio/packages/bio-occt-native/src/index.ts` | bio 的 TS 客户端入口 |
| `GEOM_JSON` | 空 | 给了就直接读，不重新编译 geom |
| `CARGO` | `$HOME/.cargo/bin/cargo` | cargo 路径 |
| `BENCH_REPS` / `BENCH_WARMUP` | `10` / `3` | 计时采样（中位） |

前置：Node ≥24（直接运行 bio 的 `.ts` 客户端）、`bio/node_modules` 已安装
（`bio-occt-native` 依赖 `@building-in-one/bio-solid` 的 workspace 软链）、
sidecar 握手 `capabilities.filletBrepEdges === true`。

## 口径（细节见报告 §2）

- 体积/面积用 **B-rep 积分**，不用网格：OCCT 走 `bodyQuery(kind:"mass")`
  （`BRepGProp`），geom 走 `BooleanReport` / `PlanarSolid::volume` /
  `geom_ops::solid_volume`；
- 计时是**端到端调用**：geom 进程内算子、OCCT sidecar RPC 墙钟（含 NDJSON 与
  进程往返，`meta.rpcBaseline` 给了最轻 `status` 调用的中位）；
- 失败/空结果/不支持一律进 JSON（`ok:false` + 错误码 + 原文），不填 0、不估算；
- OCCT 没导出的量（壳数/裸边数/边数/顶点数）留 `null`，不用 BREP 文本反解析凑数。

## M5：一般曲面能力验证

报告：[`docs/m5-validation.md`](../../docs/m5-validation.md)。只加测试/基准，
不改几何算法与公共 API。

| 文件 | 作用 |
|---|---|
| `m5-stress.sh` | 跑 51 组曲面布尔 + 30 组 S-S + 34 pipe/8 sew-cap（release，#[ignore]） |
| `m5-stress-curved-boolean.json` | 曲面布尔成功/显式错误分类、中位耗时 |
| `m5-stress-surface-surface.json` | S-S 组数、交线数、最大残差、单对最大耗时 |
| `m5-stress-pipe-sew-cap.json` | pipe/sew/cap 分组中位耗时 |
| `m5-occt-cases.json` | OCCT 对拍用例（两侧唯一尺寸来源） |
| `m5-occt-compare.sh` | 先跑 geom 侧测试，再用 Node 驱动 bio `NativeOcctSidecar` |
| `m5-occt-compare.mjs` | OCCT 侧 bodyCreate/bodyBoolean/bodyQuery + 合并/打印/写 JSON |
| `m5-occt-geom.json` | geom 侧体积/面积/耗时（`m5_occt_compare_geom_side` 产出） |
| `m5-occt-results.json` | 合并结果：体积/面积/相对误差/耗时/状态 + N/A 原因 |
| `m5-occt-table.md` | 报告用 Markdown 表 |

复现：

```sh
cd <geom-rs>
export PATH="$HOME/.cargo/bin:$PATH"

# 压力（写 m5-stress-*.json）
tests/bench/m5-stress.sh

# OCCT 对拍（写 m5-occt-*.json / m5-occt-table.md）
tests/bench/m5-occt-compare.sh
```

环境变量：`BIO_OCCT_SIDECAR_BIN`（默认 `/tmp/bio-occt-sidecar-build/bio-occt-sidecar`）、
`BIO_OCCT_CLIENT`（默认 bio 的 TS 客户端源码入口）。

口径：geom 侧体积/面积用 `boolean_curved` 的 `trimmed_solid_volume/area`；
OCCT 侧用 `bodyQuery(kind:"mass")` 的 B-rep 积分（非网格）。计时为同机 release、
warm-up 后中位，只计 `boolean`/`bodyBoolean` 本身，不含质量属性查询。
