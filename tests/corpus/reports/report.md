# geom-rs 内核算例报告

- 模式：`full`
- 用例：141（pass 140 / fail 0 / error 0 / na 1）
- 通过率（不含 N/A）：100.00%
- 总耗时：36769.9 ms
- 最大相对误差（数值/点）：6.031e-3

> 参考值由解析公式/OCCT/OpenNURBS 预先算出并入库；不是 geom-rs 自身输出。

## 按功能

| feature | pass | fail | na | error | 通过率 | 最大相对误差 |
|---|---|---|---|---|---|---|
| `blend` | 10 | 0 | 0 | 0 | 100.0% | 2.864e-15 |
| `boolean` | 9 | 0 | 0 | 0 | 100.0% | 5.434e-6 |
| `construct` | 8 | 0 | 0 | 0 | 100.0% | 6.031e-3 |
| `curve_surface` | 10 | 0 | 0 | 0 | 100.0% | 0.000e0 |
| `face_edit` | 8 | 0 | 0 | 0 | 100.0% | 1.110e-16 |
| `io_3dm` | 6 | 0 | 1 | 0 | 100.0% | 0.000e0 |
| `nurbs_curve` | 14 | 0 | 0 | 0 | 100.0% | 2.827e-16 |
| `nurbs_surface` | 17 | 0 | 0 | 0 | 100.0% | 2.827e-16 |
| `offset_curve` | 8 | 0 | 0 | 0 | 100.0% | 2.000e-3 |
| `parameterization` | 8 | 0 | 0 | 0 | 100.0% | 0.000e0 |
| `pipe` | 8 | 0 | 0 | 0 | 100.0% | 6.008e-4 |
| `sew_cap` | 5 | 0 | 0 | 0 | 100.0% | 4.441e-16 |
| `surface_surface` | 9 | 0 | 0 | 0 | 100.0% | 1.669e-4 |
| `sweep` | 8 | 0 | 0 | 0 | 100.0% | 2.995e-3 |
| `tessellation` | 12 | 0 | 0 | 0 | 100.0% | 4.015e-4 |

## 最慢算例（前 8）

| id | 耗时 (ms) | 状态 |
|---|---|---|
| `pipe.stadium_rail_01` | 10672.5 | pass |
| `sew_cap.cap_extruded_cylinder_01` | 7041.9 | pass |
| `tessellation.torus_01` | 4129.2 | pass |
| `sweep.sweep1_circle_closed_rail_01` | 2947.6 | pass |
| `sweep.sweep1_nurbs_rail_01` | 2924.6 | pass |
| `tessellation.cylinder_01` | 1014.4 | pass |
| `tessellation.sphere_01` | 926.0 | pass |
| `offset_curve.nurbs_line_01` | 914.9 | pass |

## 失败/错误明细

无。

## N/A 原因

- `io_3dm.block_group_userdata_na_01`：geom-core 的 3dm 适配层只消费 sidecar 的 kind=brep 行：块定义（block-definition）/组（group）/实例引用（instance-reference）和 userData 由 3dm sidecar/上游管理，不在 Rust 中性 Brep 模型里；本算例无 geom-rs 侧 API 可对拍（fixture 里的 userStrings 也被忽略）。
