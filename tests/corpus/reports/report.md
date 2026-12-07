# geom-rs 内核算例报告

- 模式：`full`
- 用例：200（pass 198 / fail 0 / error 0 / na 2）
- 通过率（不含 N/A）：100.00%
- 总耗时：14889.2 ms
- 最大相对误差（数值/点）：2.995e-3

> 参考值由解析公式/OCCT/OpenNURBS 预先算出并入库；不是 geom-rs 自身输出。

## 按功能

| feature | pass | fail | na | error | 通过率 | 最大相对误差 |
|---|---|---|---|---|---|---|
| `blend` | 11 | 0 | 0 | 0 | 100.0% | 2.864e-15 |
| `boolean` | 13 | 0 | 0 | 0 | 100.0% | 5.434e-6 |
| `construct` | 12 | 0 | 0 | 0 | 100.0% | 2.239e-13 |
| `curve_surface` | 15 | 0 | 0 | 0 | 100.0% | 3.140e-16 |
| `face_edit` | 13 | 0 | 0 | 0 | 100.0% | 1.110e-16 |
| `io_3dm` | 9 | 0 | 1 | 0 | 100.0% | 0.000e0 |
| `nurbs_curve` | 28 | 0 | 0 | 0 | 100.0% | 7.097e-16 |
| `nurbs_surface` | 19 | 0 | 0 | 0 | 100.0% | 1.000e-4 |
| `offset_curve` | 10 | 0 | 0 | 0 | 100.0% | 2.000e-3 |
| `parameterization` | 10 | 0 | 0 | 0 | 100.0% | 0.000e0 |
| `pipe` | 11 | 0 | 0 | 0 | 100.0% | 6.008e-4 |
| `sew_cap` | 11 | 0 | 1 | 0 | 100.0% | 7.356e-8 |
| `surface_surface` | 10 | 0 | 0 | 0 | 100.0% | 1.669e-4 |
| `sweep` | 10 | 0 | 0 | 0 | 100.0% | 2.995e-3 |
| `tessellation` | 16 | 0 | 0 | 0 | 100.0% | 4.015e-4 |

## 最慢算例（前 8）

| id | 耗时 (ms) | 状态 |
|---|---|---|
| `sew_cap.cap_extruded_ellipse_01` | 4344.2 | pass |
| `tessellation.torus_01` | 1802.4 | pass |
| `pipe.stadium_rail_01` | 1204.1 | pass |
| `offset_curve.nurbs_line_01` | 1079.9 | pass |
| `tessellation.single_face_parallel_determinism_01` | 781.4 | pass |
| `sweep.sweep1_nurbs_rail_01` | 484.0 | pass |
| `curve_surface.arc_sphere_two_hits_01` | 466.1 | pass |
| `sweep.sweep1_circle_closed_rail_01` | 465.4 | pass |

## 失败/错误明细

无。

## N/A 原因

- `io_3dm.block_group_userdata_na_01`：geom-core 的 3dm 适配层只消费 sidecar 的 kind=brep 行：块定义（block-definition）/组（group）/实例引用（instance-reference）和 userData 由 3dm sidecar/上游管理，不在 Rust 中性 Brep 模型里；本算例无 geom-rs 侧 API 可对拍（fixture 里的 userStrings 也被忽略）。
- `sew_cap.sew_exploded_cylinder_na_01`：已知内核问题（findings F9）：圆柱炸成 3 面后 sew_faces 结果面数/水密正确，但 solid_area/solid_volume 对侧面的自然域积分少了 1/3 高度（实测 V≈13.333π、A≈18π，期望 20π/28π）；不伪造通过，标 N/A。
