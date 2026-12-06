# geom-rs 内核覆盖率（2026-12-06）

目标：尽可能提高单元/集成测试对内核的覆盖，不靠删除断言或改阈值。

## 结论

| 口径 | 结果 |
|---|---:|
| 补测前（release, tarpaulin） | **81.42%**（9,699 / 11,912） |
| 补测后（debug, tarpaulin, workspace） | **91.54%**（23,011 / 25,139） |
| 补测后（剔除 `tools/openurbs-validate` 工具） | **93.70%**（23,011 / 24,557） |
| release 插桩（行映射受优化影响，仅供参考） | 89.15%（13,224 / 14,833） |

说明：tarpaulin 在 `--release` 下对优化后的行映射不准确（同一文件 debug/release 分母不同），
最终以 **debug + 独立 target-dir** 为准确口径；release 数字保留作趋势。

## 本轮新增测试

| 批次 | 提交 | 新增 | 重点 |
|---|---|---:|---|
| A | `b5a51f7` | 92 | sidecar CLI、three_dm、validate、surface、error、math |
| B | `aa73e23` | 104 | C-S 分支、重参数化、surface_edit、construct、trim/hole、sweep/offset、uv；修复 UV 投影无限递归 |
| C | `a0916df` | 105 | adv topology/planar/curved/boolean/fillet/chamfer/shell/error |
| D | `4212da0` | 42 | C-S 深度分支、polycurve、error、gauss |
| E | `8d28267` | 45 | mesh trim 白盒、mesh、sidecar、ops/adv error、Surface::kind |

合计 **388 个新增测试**；workspace `cargo test` 全绿。

## 关键文件覆盖（debug，补测后）

| 文件 | before | after |
|---|---:|---:|
| `geom-core/src/validate.rs` | 62.4% | **100%** |
| `geom-core/src/error.rs` | 52.5% | **100%** |
| `geom-core/src/math.rs` | 66.9% | **100%** |
| `geom-core/src/io/three_dm.rs` | 73.9% | **96.8%** |
| `geom-core/src/surface.rs` | 79.7% | **98.4%** |
| `geom-adv` src 合计 | 85.8% | **96.0%** |
| `geom-nurbs/src/curve_surface.rs` | 81.1% | **92.0%** |
| `geom-nurbs/src/polycurve.rs` | 83.0% | **95.9%** |
| `geom-ops/src/surface_edit.rs` | 72.9% | **94.9%** |
| `geom-ops/src/construct.rs` | 79.2% | **95.6%** |
| `geom-mesh/src/trim.rs` | 73.9% | **98.1%** |
| `geom-sidecar/src/main.rs` | 80.5% | 80.5%（入口/信号/flush 失败不可达） |

## 复现

```sh
cd geom-rs
cargo tarpaulin --workspace --debug --out Stdout --target-dir target-tarp-final -- \
  --skip sweep_operations_are_fast \
  --skip construct_operations_run_under_five_milliseconds \
  --skip construct_operations_run_under_five_minutes \
  --skip performance_one_thousand_candidates \
  --skip performance_typical_single_pairs_under_10ms \
  --skip blend_operations_are_fast \
  --skip single_trim_is_fast
```

性能测试在 ptrace 单步插桩下必然超时，故 coverage 运行跳过；普通 `cargo test` 不跳过。

## 剩余未覆盖

- 入口 `main()`、stdin/信号/flush 失败、非 Linux VmHWM；
- 前置校验后的防御/不可达分支（如 fillet.reflex、nan/Inf serde、迭代上限保护）；
- `tools/openurbs-validate` 工具本身（582 行，独立 crate，非内核）；
- 高级能力未实现路径（NURBS S-S/布尔、变半径圆角、一般抽壳）只有 `unsupported` 分支。
