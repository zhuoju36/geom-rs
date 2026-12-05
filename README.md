# geom-rs

净室 Rust 几何内核：**NURBS / B-Rep / 网格** 的存储、求值、编辑与高级算子。

- 许可：**MIT OR Apache-2.0**（净室实现，不复制 OCCT 源码）；
- 定位：独立仓库，与 `fem-rs` 同工程约定；3dm 二进制 IO 仍由 C++ `3dm-sidecar`
  （OpenNURBS）负责，Rust 侧只消费/产出中性结构；
- 关联：ADR-0060 / `geom-kernel-plan.md`（主仓 `bio/docs`）。

当前里程碑：**M4.2 extrude/revolve/loft 构造 + 封盖实体 + 曲线 offset**（在
M4.1 面 trim/untrim、M4.0 C-S 求交/曲线编辑、M3.5b 水密之上）。M0/M1-A 的
数据模型、完整拓扑与 3dm 中性 JSON 闭环保持兼容。

## crate 列表

| crate | M2-A 状态 | 职责 |
|---|---|---|
| [`geom-core`](crates/geom-core) | **实现** | 数学基础、容差、曲线/曲面/B-Rep 数据模型、校验、`bio-geom` v1 JSON、3dm 中性结构适配（含有理齐次控制点修正） |
| [`geom-nurbs`](crates/geom-nurbs) | **实现** | NURBS/解析曲线曲面求值、导数、弧长、最近点、折线化、结点插入/分裂、曲线求交 |
| [`geom-mesh`](crates/geom-mesh) | **实现** | 逐面裁剪三角化、孔洞/周期接缝、焊接、质量检查、LOD |
| [`geom-sidecar`](crates/geom-sidecar) | **M2 原型** | NDJSON：3dm Brep 行 → 校验 → 中性 JSON / `bio-geom-mesh` 网格 + 统计 |
| [`geom-brep`](crates/geom-brep) | 空壳 | B-Rep 构建/编辑/缝合/质量属性（后续）；模型暂在 `geom-core` |
| [`geom-ops`](crates/geom-ops) | **实现（曲线/面编辑 + 构造）** | 曲线 split/trim/join/extend/offset、面 trim/untrim/split/join/explode/孔、曲面投影与面积（M4.0/M4.1）、extrude/revolve/loft 构造与封盖实体（M4.2） |
| [`geom-adv`](crates/geom-adv) | 空壳 | 布尔/倒角/偏置/扫掠等净室高级算子（M4–M5） |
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
