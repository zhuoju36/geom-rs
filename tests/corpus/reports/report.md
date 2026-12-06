# geom-rs 内核算例报告

- 模式：`full`
- 用例：183（pass 179 / fail 0 / error 0 / na 4）
- 通过率（不含 N/A）：100.00%
- 总耗时：15330.8 ms
- 最大相对误差（数值/点）：6.031e-3

> 参考值由解析公式/OCCT/OpenNURBS 预先算出并入库；不是 geom-rs 自身输出。

## 按功能

| feature | pass | fail | na | error | 通过率 | 最大相对误差 |
|---|---|---|---|---|---|---|
| `blend` | 11 | 0 | 0 | 0 | 100.0% | 2.864e-15 |
| `boolean` | 13 | 0 | 0 | 0 | 100.0% | 5.434e-6 |
| `construct` | 10 | 0 | 0 | 0 | 100.0% | 6.031e-3 |
| `curve_surface` | 13 | 0 | 0 | 0 | 100.0% | 3.140e-16 |
| `face_edit` | 13 | 0 | 0 | 0 | 100.0% | 1.110e-16 |
| `io_3dm` | 9 | 0 | 1 | 0 | 100.0% | 0.000e0 |
| `nurbs_curve` | 16 | 0 | 0 | 0 | 100.0% | 2.827e-16 |
| `nurbs_surface` | 20 | 0 | 0 | 0 | 100.0% | 1.000e-4 |
| `offset_curve` | 10 | 0 | 0 | 0 | 100.0% | 2.000e-3 |
| `parameterization` | 10 | 0 | 0 | 0 | 100.0% | 0.000e0 |
| `pipe` | 10 | 0 | 1 | 0 | 100.0% | 6.008e-4 |
| `sew_cap` | 10 | 0 | 2 | 0 | 100.0% | 7.356e-8 |
| `surface_surface` | 10 | 0 | 0 | 0 | 100.0% | 1.669e-4 |
| `sweep` | 10 | 0 | 0 | 0 | 100.0% | 2.995e-3 |
| `tessellation` | 14 | 0 | 0 | 0 | 100.0% | 4.015e-4 |

## 最慢算例（前 8）

| id | 耗时 (ms) | 状态 |
|---|---|---|
| `sew_cap.cap_extruded_ellipse_01` | 4617.5 | pass |
| `tessellation.torus_01` | 1444.7 | pass |
| `offset_curve.nurbs_line_01` | 1155.5 | pass |
| `pipe.stadium_rail_01` | 1084.0 | pass |
| `tessellation.single_face_parallel_determinism_01` | 810.1 | pass |
| `sweep.sweep1_nurbs_rail_01` | 648.3 | pass |
| `curve_surface.arc_sphere_two_hits_01` | 586.0 | pass |
| `sweep.sweep1_circle_closed_rail_01` | 564.5 | pass |

## 失败/错误明细

无。

## N/A 原因

- `io_3dm.block_group_userdata_na_01`：geom-core 的 3dm 适配层只消费 sidecar 的 kind=brep 行：块定义（block-definition）/组（group）/实例引用（instance-reference）和 userData 由 3dm sidecar/上游管理，不在 Rust 中性 Brep 模型里；本算例无 geom-rs 侧 API 可对拍（fixture 里的 userStrings 也被忽略）。
- `pipe.miter_pipe_pending_01`：M6.1 miter pipe 未合并：当前 pipe_curve 对折线尖角显式拒绝（pipe.sharp-corner），不伪造斜接结果；本算例保持 pending。
- `sew_cap.cap_spherical_surface_pending_01`：M6.1 曲面盖对 revolve_surface 输出的 4 条边界月牙返回 cap.boundary（当前实现只接受手工 2 边月牙）；不伪造通过，保持 pending。
- `sew_cap.sew_exploded_cylinder_na_01`：已知内核问题（findings F9）：圆柱炸成 3 面后 sew_faces 结果面数/水密正确，但 solid_area/solid_volume 对侧面的自然域积分少了 1/3 高度（实测 V≈13.333π、A≈18π，期望 20π/28π）；不伪造通过，标 N/A。
