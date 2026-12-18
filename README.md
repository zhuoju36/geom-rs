# geom-rs

简体中文 | [English](README.en.md)

[![CI](https://github.com/zhuoju36/geom-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/zhuoju36/geom-rs/actions/workflows/ci.yml)
[![license](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue)](LICENSE-MIT)
[![MSRV](https://img.shields.io/badge/rust-1.80%2B-orange)](rust-toolchain.toml)

**净室 Rust 三维几何内核（NURBS / B-Rep / 多边形网格）→ NDJSON / `BIOF` 二进制帧**

已支持：**曲线与曲面（Line / Polyline / Arc / Ellipse / PolyCurve / NURBS · Plane / Cylinder / Cone / Sphere / Torus / Revolution / Extrusion）**、
**C-C / C-S / S-S（解析闭式 + Bezier 凸包 BVH + RK2/Newton 数值）与两实体交线 / 射线求交**、
**曲线与曲面编辑（split / trim / join / extend / offset / 投影 / Coons 填充 / 重参数化）**、
**实体构造与特征（extrude / revolve / loft / sweep1 / sweep2 / rail revolve / pipe 含斜接 / sew / cap / thicken / section / offset solid）**、
**平面体与一般曲面布尔（含球极点正规化、带孔面、可选 Householder QR NURBS 拟合）、定/变半径/角部/凹边圆角与倒角/抽壳**、
**一等 Tri/Quad/N-gon 多边形网格（`geom-poly` 半边编辑与 `TriCache`）**，以及**并行水密 B-Rep 裁剪三角化（`geom-mesh`）**与**`geom-sidecar --model --frame`（`BIOF` 二进制帧 IPC）**。

用纯 Rust 编写的一个范围收敛的净室三维 CAD / 网格几何内核（全仓 `#![forbid(unsafe_code)]`，MSRV 1.80），不复制 OCCT 或其他开源内核源码；`.3dm` 二进制读写由独立进程 C++ sidecar 负责，Rust 侧消费与产出中性的 `bio-geom` / `geom-poly` 结构。

> 格式与 Sidecar 协议演进见 **[docs/schema.md](./docs/schema.md)** 与 **[ADR-0001](./docs/adr/0001-format-and-protocol-two-stage-evolution.md)**；统一算例与基准验证见 **[tests/corpus/README.md](./tests/corpus/README.md)** 与 **[docs/perf-summary.md](./docs/perf-summary.md)**。

---

## 可行性

1. **纯 Rust 零 C/C++ 内核依赖。**
   全部 7 个核心与工具 crate 均采用纯 Rust 2021 实现并开启 `#![forbid(unsafe_code)]`（`MSRV 1.80`），不链接 OCCT 或 OpenNURBS 静态库。唯一外置边界是 `.3dm` 二进制文件 IO，由独立 `3dm-sidecar` 进程按中性 NDJSON/JSON schema 桥接。

2. **解析闭式优先 + 数值兜底 + 诚实失败。**
   C-S、S-S、曲面 offset、pipe 等核心算子优先走解析闭式公式（相对精度通常 `< 1e-12 ~ 1e-16`）；一般 NURBS 与自由曲面自动转入 Bezier patch 拆分、控制点凸包 BVH 剔除、RK2 marching + Newton/LM 精化或 Householder QR 拟合；不支持、相切重合或退化输入一律返回显式错误码，绝不静默伪造拓扑。

3. **并行加速与逐位可复现兼得。**
   - `geom-core` 对 `serde_json` 强制开启 `float_roundtrip`，确保 `f64 → JSON → f64` 无 1-ulp 漂移；
   - `geom-mesh` 基于标准库 `std::thread::scope` 按面并行细分与焊接候选收集，配合 `FxHash` + 2-slot 内联边表与中点 arena，在 332/900 真实 Brep 上较 P4 基线再提速 `1.8–1.9×`，同时输出与串行路径**逐位一致**。

## 可靠性

1. 与成熟开源几何库（OpenNURBS 随机指标生成 + `OCCT 7.9.1` 同输入 B-Rep 积分）持续开展独立对拍检验。
2. 现代 CI 质量门禁（[`.github/workflows/ci.yml`](./.github/workflows/ci.yml)）：每次推送与 PR 自动运行 `cargo fmt --check`、`cargo clippy -D warnings`、`cargo test --workspace`、`MSRV 1.80` 编译验证与统一算例库审计/回归。
3. 大规模解析/真实 3dm 模型语料验证（200 例统一算例库 + 20 / 332 / 900 真实 Brep 网格基准 + 随机几何 fuzz），所有已知边界与限制均显式建档。

## 仓库结构

```text
geom-rs/
├── crates/
│   ├── geom-core/      # 数据模型（曲线/曲面/B-Rep v2）、validate 校验、bio-geom JSON 与 3dm 适配
│   ├── geom-nurbs/     # NURBS/解析求值、微分积分、插值、结操作、C-C/C-S/S-S 求交与自交检测
│   ├── geom-mesh/      # B-Rep 逐面裁剪耳切、自适应细分、T 接缝缝合、并发三角化、质量检查
│   ├── geom-poly/      # 一等 tri/quad/N-gon 多边形网格内核（CSR + 半边拓扑 + OBJ/PLY + M0–M3 算子）
│   ├── geom-ops/       # 曲线/面编辑、Coons patch、extrude/revolve/loft/sweep/pipe/sew/cap、射线与快照
│   ├── geom-adv/       # 平面/曲面体布尔（可选 NURBS 拟合）、圆角/倒角/抽壳、thicken/section/offset_solid
│   └── geom-sidecar/   # 3dm 规范化、--tessellate 批处理、--model 会话（含 mesh.*）与 --frame BIOF IPC
├── tools/
│   └── openurbs-validate/ # OpenNURBS 随机几何指标只读对拍工具
├── tests/
│   ├── corpus/         # 统一内核算例库（15 功能 / 200 例，fast 188 例，无运行时 OCCT 依赖）
│   ├── bench/          # M4.5 / M5 跨内核差分基准脚本与结果
│   └── fixtures/       # 3dm sidecar 单 Brep 回归样本
├── bench/              # 332 / 900 Brep 大规模三角化性能基准
└── docs/               # 里程碑报告、ADR、覆盖率、性能剖析与 schema 规范
```

## 快速开始

> 国内网络：`static.rust-lang.org` 与 `index.crates.io` 直连可能超时，可配置镜像：
> ```bash
> export RUSTUP_DIST_SERVER=https://mirrors.tuna.tsinghua.edu.cn/rustup
> export RUSTUP_UPDATE_ROOT=https://mirrors.tuna.tsinghua.edu.cn/rustup/rustup
> # ~/.cargo/config.toml 使用 tuna 稀疏索引：
> #   [source.crates-io] replace-with = "tuna"
> #   [source.tuna] registry = "sparse+https://mirrors.tuna.tsinghua.edu.cn/crates.io-index/"
> ```

```bash
# 构建与质量门禁（Rust >= 1.80）
cargo build --workspace
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace

# 统一内核算例库与审计（无 OCCT 运行时依赖）
node tests/corpus/runners/audit.mjs --reports
node tests/corpus/runners/run-all.mjs run-fast   # CI 188 例快速集
node tests/corpus/runners/run-all.mjs run-full   # 全量 200 例 + 输出 reports/report.md

# Sidecar：3dm 中性 JSON 规范化 / 批量三角化 / 常驻建模会话
cargo run -p geom-sidecar -- --input /tmp/breps.ndjson --stats > /tmp/breps.geom.ndjson
cargo run -p geom-sidecar --release -- --input /tmp/breps.ndjson \
  --tessellate --deflection 0.5 --max-triangles 1000000 --stats > /tmp/meshes.ndjson
cargo run -p geom-sidecar --release -- --model --frame
```

详细 CLI 与协议参数见 [`crates/geom-sidecar/README.md`](./crates/geom-sidecar/README.md) 与 [`docs/schema.md`](./docs/schema.md)。

## 测试算例与基准验证结果

当前全仓自动化测试基线：`cargo test --workspace` **1,492 passed / 0 failed / 6 ignored**（单元与集成测试）+ **6 个 doc-tests passed**（6 个 `#[ignore]` 均为 `geom-adv` 显式压力 / OCCT / 性能快照测试）；`tests/corpus` 审计 `PASS（FAIL=0 WARN=0）`，`run-fast` **188 例（186 pass / 0 fail / 2 na，100.0%）**，`run-full` **200 例（198 pass / 0 fail / 2 na，100.00%）**。以下汇总各核心模块与代表性解析 / 参考基准验证结果：

### 1. 曲线、曲面求值、求交与 OpenNURBS 指标对拍

| 算例 / 指标 | 解析解 / 参考解 | 实测结果 / 误差 | 说明 |
|---|---|---|---|
| 曲线弧长对拍（6 类 × 40，共 **240 条**） | OpenNURBS 构造 + 独立 8 点自适应 Gauss / 解析 | **240/240 通过**，最大相对误差 **1.929e-14** | 含 line/polyline/arc/circle/ellipse/nurbs（[docs/openurbs-validation.md](./docs/openurbs-validation.md)） |
| 未裁剪曲面面积对拍（4 类 × 27，共 **108 张**） | 独立 8×8 自适应 Gauss / 解析 | **108/108 通过**，最大相对误差 **2.426e-11** | plane / cylinder-ext / revolution / nurbs |
| 裁剪曲面面积对拍（**24 张**） | 矩形减圆孔/方孔、圆柱侧面 `2πRh` 解析解 | **24/24 通过**，最大相对误差 **1.097e-15** | 3dm topology 导入 → `face_area` |
| B-Rep 面积与体积对拍（5 类，共 **68 个**） | 解析公式 / 散度定理参考 | **68/68 通过**，面积 **1.438e-13**、体积 **1.420e-10** | 盒、棱柱、NURBS 棱柱、四边形球、垫圈 |
| 曲线-曲面求交（M4.0 `C-S`） | 线/圆弧/NURBS × 平面/柱/球解析点 | 交点残差 **0 ~ 2.2e-16** | 单对 **0.014–0.94 ms**；切点标 `transverse=false` |
| 曲面-曲面解析求交（M4.3 `S-S`） | plane/cylinder/cone/sphere/torus/cyl-cyl | 点-曲面残差 **~1e-15**（容差 `1e-8`） | 闭式圆/椭圆/直线/四次枝追踪 |
| 一般 NURBS / Rev / Ext `S-S`（M5.0 **30 组 / 82 条**） | 两曲面各自重新求值 `|S1(u1,v1)-S2(u2,v2)|` | 最大残差 **9.39e-9 < 1e-8**（典型 `1.9e-15~9.2e-13`） | Bezier BVH + RK2 + Newton/LM（[docs/m5.0-ss-nurbs.md](./docs/m5.0-ss-nurbs.md)） |

### 2. 实体构造、扫掠、管道、封盖与表面编辑

| 算例 | 解析解 / 参考解 | 实测结果 / 误差 | 说明 |
|---|---|---|---|
| `extrude` / `revolve` / `loft`（盒/柱/锥/环/方台） | 体积/面积解析公式；OCCT `box/cyl/cone` 差分 | 相对误差 **≤ 1.2e-15**（一般构造 **< 1e-9**） | `0.011–0.14 ms`（[docs/m4.5-benchmark.md](./docs/m4.5-benchmark.md)） |
| `sweep1` / `sweep2` / `rail_revolve`（M4.4 + M5.3，30 用例） | 环面 `2π²Rr²` & `4π²Rr`、闭合管 `A·2πR`、圆柱 `πr²L` | 体积/面积与解析全对拍 | 闭合轨 holonomy 摊平；ring 环面 **1.95 ms**（[docs/m5.3-sweep.md](./docs/m5.3-sweep.md)） |
| `pipe_curve`（34 组）& `pipe_curve_mitered`（斜接） | 圆柱 `πr²L`、圆台、环面、直角 miter `V=πr²ΣL` | 相对误差 **< 1e-9**；`naked_edges = 0` | 线性管 **0.019 ms**、圆环 **0.085 ms**（[docs/m6.1-surface-editing.md](./docs/m6.1-surface-editing.md)） |
| `sew_faces` & `cap_boundaries`（平面 + 球面/旋转面盖） | 封闭盒 `size³`、圆柱 `πr²h`、月牙拼完整球 `4πR³/3` | 相对误差 **< 1e-9**；全水密 | 支持非平面周期旋转/球补片（[docs/m5.4-pipe-cap.md](./docs/m5.4-pipe-cap.md)） |
| `offset_surface` / `project_curve_to_surface_along` / `patch` | plane/cyl/sphere/torus/cone 精确保型；Coons 插值 | 解析 offset **≤ 1e-9**；NURBS Coons 边界 **~1e-15** | NURBS offset 走张量积 B 样条拟合 + 折叠拒绝 |
| `thicken` / `section` / `offset_solid` / `section_curves` | 半空间切割、解析偏移与两实体双向裁剪交线 | 全平面 `section` **~1e-15**；曲线体交线对齐 | 均强制 `Brep::validate` 与水密检查 |

### 3. 布尔运算、圆角/倒角/抽壳与 OCCT 7.9.1 对拍

| 算例 | 解析解 / 参考解 | 实测结果 / 误差 | 说明 |
|---|---|---|---|
| 平面体布尔 `PlanarSolid`（**15 组**配对 + 120 盒/64 网格 fuzz） | OCCT `7.9.1` B-rep 积分 + 包含-排斥解析 | 体积最大相对差 **1.8e-15**；面积 **ΔA = 0** | `naked_edges = 0` + `validate`（[docs/m4.5-benchmark.md](./docs/m4.5-benchmark.md)） |
| 一般曲面布尔（**33 组** × union/intersection/difference） | OCCT `7.9.1` B-rep 积分（含斜交柱/极点球/拟合） | **33/33 PASS**（相对误差 **< 1e-4**）；60° 斜柱 **3.3e-6** | 详见 [docs/m6.0-boolean-precision.md](./docs/m6.0-boolean-precision.md) |
| 布尔输出可选 NURBS 拟合（`fit_nurbs = true`） | 源折线与拟合 NURBS 边偏差 + OCCT 体积 | `fit_max_error` **1.57e-5**（`ΔV/V = 2.51e-7`） | Householder QR 最小二乘，失败显式回退折线 |
| 定/变半径、三边角部与凹边圆角（`fillet_edges*`） | 单边与 OCCT `ΔV 1.1e-16`；线性变径斜圆锥 | 体积 **1e-12 ~ 1e-6**；面积 **1e-9 ~ 1e-6** | 顶点数与 OCCT 一致（10 顶点，[docs/m5.2-fillet-shell.md](./docs/m5.2-fillet-shell.md)） |
| 倒角 `chamfer_edges` & 一般抽壳 `shell_solid` | 截角立方体/棱柱、内外偏封闭与开口圆柱/球 | 倒角 **< 1e-12**；一般抽壳 V **1e-9** / A **1e-8** | 抽壳覆盖 plane/cylinder/sphere |

### 4. B-Rep 水密三角化与多边形网格（`geom-mesh` / `geom-poly`）

| 算例 / 指标 | 参考口径 | 实测结果 | 说明 |
|---|---|---|---|
| 20 例真实 3dm Brep 细档水密回归 | geom 自检 + OCCT `BRepMesh` 对拍 | **0 个 geom 失败**（对 OCCT **17/20**，余 3 为 OCCT 侧限制） | T 接缝缝合 + 自适应长边二分（[docs/watertight-report.md](./docs/watertight-report.md)） |
| 串行 vs 多线程三角化确定性（M6.2 / P4） | 单/多面并行路径（20 / 332 / 900 Brep） | 与串行路径 **逐字段 / 逐位 diff = 0** | 内部 `FxHash` + 2-slot `edgetris` + 并行焊接 |
| 多边形网格 `geom-poly`（ADR-0069 M0a–M3） | 四边立方体欧拉示性数 / 体积 / 面积 / 流形检验 | `χ = 2`，`boundary = 0`，`V/A < 1e-12` | CSR N-gon + `corner_normals` + `extrude`/`knife`/`loop_cut` 等 14 算子 |

### 5. 统一内核算例库（`tests/corpus`，200 例 / 15 功能）

| 指标 | 结果 | 说明 |
|---|---|---|
| 覆盖范围 | **15 个功能模块 / 200 例**（CI fast 子集 **188 例**） | 含 `blend / boolean / construct / curve_surface / face_edit / io_3dm / nurbs_* / offset_curve / parameterization / pipe / sew_cap / surface_surface / sweep / tessellation` |
| 全量运行结果 | **198 pass / 0 fail / 0 error / 2 na**（通过率 **100.00%**） | 最大相对误差 **2.995e-3**；`run-fast` **186 pass / 2 na**（3.4 s debug） |
| 独立审计（`audit.mjs`） | **PASS（FAIL=0 WARN=0）** | 解析参考由 Python/mpmath 独立生成，OCCT 参考预计算入库不回填被测输出（[docs/corpus-audit.md](./docs/corpus-audit.md)） |

> 2 个已知显式 N/A：`io_3dm.block_group_userdata_na_01`（块/组/userData 由上游 3dm sidecar 管理）与 `sew_cap.sew_exploded_cylinder_na_01`（圆柱炸开缝合后侧面自然域积分缺口，按原则显式标 N/A 不伪造）。

## 性能

以下性能数据来自同机 release 构建（`lto = "thin"`，`codegen-units = 1`；详情见 [docs/perf-summary.md](./docs/perf-summary.md) 与 [docs/m6.2-scale-perf.md](./docs/m6.2-scale-perf.md)）：

| 基准项 | 优化前 / 参照 | 实测耗时（release） | 倍数 / 说明 |
|---|---:|---:|---|
| `cap_boundaries`（`tol=1e-6`） | 1.15–1.39 s | **1.9–2.4 ms** | **~500×**；`LoopPlan::analyze` 解析采样（131k→17 点） |
| `pipe` `solid_volume@1e-8` | 1038.5 ms | **48.9 ms** | **21×**；`solid_area@1e-8` 964.3 → **50.1 ms** |
| `99×9` 有理 NURBS `evaluate` | 5.44 µs | **0.29 µs** | **18.5×**；单点 span 局部校验与定长缓冲 |
| 曲面布尔（box-cyl / cyl-cyl / sphere-box） | 21.14 / 47.94 / 60.16 ms | **5.52 / 10.11 / 21.63 ms** | **2.78–4.74×**；CSR 分箱 + BVH 剪枝 |
| 平面体布尔 / 构造 / 单边圆角 | OCCT sidecar 3.43–19.87 ms | **0.063–1.677 ms** | 构造 0.011–0.040 ms；单边圆角 0.080 vs 8.61 ms |
| 20 例真实 Brep 细档三角化（`d=0.01`） | P4 0.678 s（初始 27.4 s） | **0.350 s**（wall 0.54 s） | 较 P4 再提速 **1.94×**（coarse 档 **0.151 s**） |
| 332 Brep 重曲面集三角化（`d=1.0`） | OCCT `BRepMesh` 94 s（P4 14.95 s） | **8.231 s**（wall 10.96 s） | 较 OCCT 提速 **> 11×**；焊接与缝合耗时 −87% |
| 900 Brep 大模型集（206 MiB，100k 上限） | OCCT `BRepMesh` 249 s（P4 21.06 s） | **11.480 s**（wall 15.75 s） | 较 OCCT 提速 **> 21×**；900 轻量集 **0.168 s** |

此外，`geom-sidecar --model --frame` 已实现长度前缀的 **`BIOF` v1 二进制帧传输**（16 字节对齐头 + 紧凑小端 `f32`/`u32` buffer），Node/TS 侧可直接切片为零拷贝 `Float32Array` / `Uint32Array`，消除网格文本 JSON 序列化与解析开销。

## 许可

本项目采用 **`MIT OR Apache-2.0`** 双重开源许可，见 [LICENSE-MIT](LICENSE-MIT) 与 [LICENSE-APACHE](LICENSE-APACHE)。

本项目为净室独立实现，不包含 OCCT 或任何外部商业/GPL 几何内核源码；OCCT 仅作为独立进程 sidecar 用于差分验证基准，`.3dm` 二进制文件读写仍由外置 C++ sidecar（OpenNURBS）承担。
