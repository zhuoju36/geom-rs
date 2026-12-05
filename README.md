# geom-rs

净室 Rust 几何内核：**NURBS / B-Rep / 网格** 的存储、求值、编辑与高级算子。

- 许可：**MIT OR Apache-2.0**（净室实现，不复制 OCCT 源码）；
- 定位：独立仓库，与 `fem-rs` 同工程约定；3dm 二进制 IO 仍由 C++ `3dm-sidecar`
  （OpenNURBS）负责，Rust 侧只消费/产出中性结构；
- 关联：ADR-0060 / `geom-kernel-plan.md`（主仓 `bio/docs`）。

当前里程碑：**M0 脚手架**（数据模型 + 校验 + 序列化 + 3dm 单 Brep 解析/回写原型）。

## crate 列表

| crate | M0 状态 | 职责 |
|---|---|---|
| [`geom-core`](crates/geom-core) | **实现** | 数学基础、容差、曲线/曲面/B-Rep 数据模型、校验、`bio-geom` v1 JSON、3dm 中性结构适配 |
| [`geom-sidecar`](crates/geom-sidecar) | **原型** | NDJSON sidecar：3dm Brep 行 → 校验 → 规范化 JSON + 统计 |
| [`geom-nurbs`](crates/geom-nurbs) | 空壳 | 曲线/曲面求值、导数、分裂、裁剪、投影、求交、偏移（M2–M3） |
| [`geom-brep`](crates/geom-brep) | 空壳 | B-Rep 构建/编辑/缝合/质量属性（M1+）；M0 模型暂在 `geom-core` |
| [`geom-mesh`](crates/geom-mesh) | 空壳 | 自适应三角化、LOD、网格质量/距离（M2–M3） |
| [`geom-ops`](crates/geom-ops) | 空壳 | 变换、控制点/trim/join/split/explode、基础偏移（M1–M2） |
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

## 快速开始（M0）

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

sidecar 参数与行为见 [`crates/geom-sidecar/README.md`](crates/geom-sidecar/README.md)，
schema/字段对照见 [`docs/schema.md`](docs/schema.md)。

## M0 边界

**做**：

- workspace + 9 个 crate + CI + 许可；
- `geom-core`：Vec3/Point3/Point2/Transform/Box3、容差、line/arc/polyline/
  nurbs 曲线、plane/cylinder/cone/sphere/torus/nurbs 曲面、ON_Brep 语义的
  Brep/Face/Loop/Trim/Edge/Vertex、索引与 NURBS 校验、`bio-geom` v1 JSON；
- 3dm sidecar Brep 行 → 中性 Brep → 校验 → 规范化 JSON → 3dm 兼容 JSON 回写；
- 单 Brep fixture round-trip 与畸形输入错误路径测试。

**不做**（M1+）：

- 曲面求值/求交/布尔/三角化/投影；
- 3dm 二进制读写（仍由 C++ sidecar）；
- edges/vertices/shells 的完整重建（M0 置 `topologyComplete:false`）；
- 文档 v9 / `bio-geom` TS 包 / UI 接入。

已知缺口与 M1 建议的完整清单在 [`docs/schema.md`](docs/schema.md#7-已知缺口m0)。
M0 的核心结论：**10 faces / 48 trims / 96 NURBS curves / 10 NURBS surfaces 的
单 Brep 可以无损导入、校验并回写**；缺口集中在 sidecar 未输出的全局拓扑与
closed/periodic 标志。

## M1 下一步（建议）

1. **C++ sidecar 完整拓扑**：输出全局 surfaces/curves/edges/vertices 索引表
   （至少 edges/vertices），补 `closed/solid/periodic`；Rust 侧去掉
   `topologyComplete:false`。
2. **文档 v9**：主仓新增 `brep` / `nurbs-curve` / `nurbs-surface` / `mesh`
   对象，`brep` 复用本 schema；v8 `polysurface` 一次性迁移。
3. **`bio-geom` TS 包**：按 `docs/schema.md` 生成类型/校验/映射，替代
   `brepBase64` 真值路径。
4. **导出 3dm**：中性 JSON → C++ sidecar → 3dm，建立黄金 round-trip。
5. **分析与网格**：`geom-mesh` 三角化、`geom-nurbs` 求值/求交、与 OCCT 差分。

## 仓库布局

```text
geom-rs/
  crates/            # 9 个 crate
  docs/schema.md     # 字段规范 / ON_Brep 对照 / 3dm 映射 / 缺口
  tests/fixtures/    # 3dm sidecar 单 Brep fixture（不含 1.73 GiB 源文件）
  bench/             # 基准计划（M1 起）
  .github/workflows/ci.yml
```

## 许可

MIT OR Apache-2.0，见 [LICENSE-MIT](LICENSE-MIT) 与 [LICENSE-APACHE](LICENSE-APACHE)。
OCCT 仅以独立进程 sidecar 使用（LGPL-2.1+ 例外），不进入本仓库源码。
