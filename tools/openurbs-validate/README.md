# opennurbs-validate：OpenNURBS 随机几何指标对拍（geom-rs 侧）

读 `bio/tools/geom-fuzz` 生成的数据集，用 geom-rs 自研内核计算长度/面积/体积，
与 OpenNURBS 参考值比较，输出机器可读的 `report.json` 与
`docs/openurbs-validation.md`。

**只读验证工具**：不修改 `geom-core` / `geom-nurbs` / `geom-ops` / `geom-adv`
的任何几何算法；它也**不在 `cargo test` 里执行**，日常测试不依赖 3dm/NDJSON
数据文件。

## 用法

```sh
# 先生成数据（见 bio/tools/geom-fuzz/README.md），再：
cargo run --release -p opennurbs-validate -- \
  --data ../bio/tools/geom-fuzz/out \
  --report ../bio/tools/geom-fuzz/out/report.json \
  --doc docs/openurbs-validation.md
```

参数：

| 参数 | 说明 |
|---|---|
| `--data DIR` | geom-fuzz 输出目录（必须有 `expected-metrics.json`；可选 `curves.ndjson` / `surfaces.ndjson` / `breps.ndjson`） |
| `--report PATH` | 机器可读结果（JSON） |
| `--doc PATH` | 生成的 Markdown 报告 |

## 数据路径

| 对象 | 几何来源 | geom-rs 读取 |
|---|---|---|
| 曲线 | `expected-metrics.json` 内嵌的精确几何 | `serde_json::from_value::<geom_core::Curve>` → `geom_nurbs::to_nurbs` → `arc_length` |
| 未裁剪曲面 | 同上 | `geom_core::Surface` → `geom_nurbs::area`（平面/拉伸用数据里的 `uRange`/`vRange`，其余用自然参数域） |
| 裁剪曲面 | `surfaces.ndjson`（`3dm-sidecar --breps-topology`） | `geom_core::io::import_line` → `geom_ops::face_area` |
| B-Rep | `breps.ndjson`（同上） | `geom_core::io::import_line` → `geom_ops::solid_area` / `solid_volume` |

通过阈值：曲线/未裁剪曲面 `1e-6`（相对误差），裁剪曲面/B-Rep `1e-4`；
积分器绝对容差 `1e-9`。失败项如实记录，缺失的 NDJSON 行记为 `missing`，
不伪造通过。

## 输出

- `report.json`：分类统计（通过/失败/最大相对误差）、失败项（id/期望/实测/
  相对误差/原因）、sidecar 覆盖情况、拓扑标志核对；
- Markdown 报告：结论、指标 API 路径与口径、逐类统计、失败归因与样例、
  sidecar 覆盖缺口、复现命令、对内核的改进建议。
