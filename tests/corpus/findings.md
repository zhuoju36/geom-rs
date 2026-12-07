# 语料发现 / 内核限制（只报告，不改几何算法）

记录本次建库过程中可复现的**内核问题/限制**。真 bug 已按“先报告”处理：
算例里改用合法替代输入或标 N/A，并在 `notes`/本文件写清原因；没有为了让
语料变绿而修改 `geom-adv` / `geom-ops` / `geom-mesh` / `geom-nurbs` 源码。

复现统一用：

```sh
export PATH="$HOME/.cargo/bin:$PATH"
```

## F1. `tessellate` 对 construct 生成的 topology-complete Brep 自适应细分失控（已修复，K3）

> **K3 更新（已修复）**：根因在 geom-mesh 的接缝/折线处理（闭合折线漏闭合段、
> 周期面接缝排列识别不全、折点不在 dyadic 参数上），construct 的 pcurve 与
> `Extrusion/Revolution` 参数化一致。修复后圆柱 6π、棱柱 52、整周/半周旋转体
> 与圆锥均 <1e-3 面积误差、三角形数 10³ 量级；新增算例见
> `tests/corpus/cases/tessellation/*`。详见 `docs/k3-construct-tessellation.md`。
> 下文保留修复前记录。
>
> **K5 更新（已修复 F1 的开放轮廓残留）**：`extrude_surface` + 开放轮廓
> （半圆弧）不共享接缝，走的是“非周期四边面”而不是接缝路径；旧代码耳切生成
> 跨整条弧长的长对角线，deflection=0.01 时面积 +5.2%（6.610 vs 2π）、17,294
> 个三角形。geom-mesh 现在对单 outer 环、4 条不同拓扑边的矩形参数域建规则
> 网格（边界用规范 3D 采样、内部按曲面求值），面积误差 1.6e-6、1,024 个三角形；
> 算例 `tessellation.extrude_open_arc_01`。详见
> `docs/k5-open-extrude-tessellation.md`。

**现象**：`geom_ops::extrude_solid` / `extrude_surface` / `revolve_solid` 生成
的 `topology_complete=true` Brep，在 `geom_mesh::tessellate` 里
`refinement_level` 直接顶到 `MAX_LEVEL=14`，三角形数 10^5 量级，网格面积
严重偏大；`revolve_solid` 的圆柱甚至得到空网格。

**复现**（把下列 spec 放进任意算例的 `params.solid`，再跑
`cargo run -p geom-adv --example corpus_runner -- --case <id>`）：

| solid spec | deflection | 期望面积 | 实测面积 | 三角形 | refinement |
|---|---|---|---|---|---|
| `{"kind":"extrude","profile":circle(r=1),"vector":[0,0,2]}` | 0.01 | 18.85 | 797.87 | 162922 | 14 |
| `{"kind":"extrude_surface","profile":circle(r=1),"vector":[0,0,2]}` | 0.005 | 12.57 | 792.47 | 269152 | 14 |
| `{"kind":"uv_face", cylinder r=1,h=2}`（对照，合法） | 0.01 | 12.57 | 12.571 | ~1.4k | 3 |
| `{"kind":"revolve","profile":rect xz ...}` | 0.01 | — | 空网格（`mesh.empty`） | 0 | — |

对照：`geom-mesh` 自带 synthetic 用例（`topology_complete=false`）与
`tests/corpus/corpus20.ndjson` 的真实 3dm Brep（`topology_complete=true`）
面积都正常，所以问题更像 **construct 产出的 pcurve/参数域与曲面参数化
不一致**，而不是三角化算法全局失效。

**影响**：语料的 `tessellation` 用 `uv_face`（合法参数矩形面）与
`PlanarSolid` 盒做确定性面积/水密对拍；未把上述构造直接写进通过算例。
建议 `geom-ops`/`geom-mesh` 属主复核 construct 生成的 pcurve 是否与
`Surface::Extrusion/Revolution` 的 `(u,v)` 同口径，以及自适应误差估计在该
pcurve 下为何不收敛。

## F2. `trim_face` / `add_hole` 在闭合实体面上返回 `flags.closed-mismatch`（K4 已修复）

> **K3 核查**：与 F1 不同源（F1 是三角化接缝，F2 是面编辑后的 flags/shells
> 未同步），K3 未修改。详见 `docs/k3-construct-tessellation.md` §7。
>
> **K4 更新（已修复）**：`f1fabb0` 在 trim/hole/split/join 后按活跃拓扑重建
> shells 并同步 `flags.closed/solid`；闭合实体面编辑不再报 flags-mismatch。
> 语料 `face_edit.solid_*`（5 例）覆盖该路径，均为显式开放或恢复闭合。

对 `PlanarSolid::to_brep()` 的闭合盒子取一个面做 `trim_face`，返回错误：

```
trim: trim 生成的 Brep 未通过拓扑校验，已放弃结果：
  - flags.closed-mismatch at flags.closed: flags.closed = false，但 shells 的 closed 状态为 true
```

`geom-ops` 的面编辑用例用的是**单面 Brep**（`topology_complete=false`），语料
因此也改用单张 `plane_rect` 面做 trim/untrim/hole/split/join（解析面积断言），
闭合盒只用于 explode/sew。若闭合体上的面编辑是预期能力，这里是
`flags`/`shells` 不一致的候选 bug；若只支持单面输入，建议在文档/错误码里
明确。

## F3. 曲面布尔对球切片 `phase` 敏感（M5 已知问题，沿用）

同一球/盒几何，`sphere_slices_brep` 的经线起点 `phase=0` 或 `0.27` 时
`boolean_curved` 显式返回 `boolean.curved-non-manifold`；`phase≈0.1471` 成功。
OCCT 球旋转对称、无 phase 概念。语料 `boolean.sphere_box_*` 用
`phase=0.14711199234250705` 并在 `notes` 标注；这是**表示敏感点**，不是语料
造假。详见 `docs/m5-validation.md` §6 / `tests/bench/m5-occt-results.json`
的 findings。

## F4. `cap_boundaries` 对拉伸圆弧边界偏慢（P1 已修复）

> **P1 更新（已修复）**：cap 的边界采样从 `tolerance*1e-3` 弦高改为解析
> 特征点后，`sew_cap.cap_extruded_cylinder_01` 从约 7.2s 降到约 22ms
> （full 报告实测）。下文保留修复前记录。

`cap_boundaries`（`sew_cap.cap_extruded_cylinder_01`）单例 debug 约 7.2s，
是 fast 子集里最慢的算例（已移出 fast，只进 full）。结果正确
（体积/面积/水密都对），归为性能观察，不影响正确性判定。

## F4c. `cap_boundaries` 对椭圆截面偏慢（性能观察）

`sew_cap.cap_extruded_ellipse_01`（椭圆 a=1.5,b=1、拉伸 2）单例 debug 约
5.0s：结果正确（V/A 都在 1e-6 内），但 cap 的椭圆边界/ trim 投影是当前
full 子集最慢项。已移出 fast，只进 full；建议后续对椭圆 pcurve 做解析映射
或复用边界采样缓存。

## F4b. `pipe_curve` 对复合（PolyCurve）闭合轨道偏慢（性能观察）

> **P1 更新（已修复）**：`pipe_curve` 的轨道/站采样优化后，该算例从约
> 10.8s 降到约 1.0s（full 报告实测）。

`pipe.stadium_rail_01`（跑道形：2 直线 + 2 半圆、G1 连续、管 r=0.5）单例
debug 约 10.8s，是语料里最慢的算例（已移出 fast，只进 full）。结果正确
（V≈πr²L、A=2πrL、水密），归为复合轨道采样/装配的性能观察。

## F5. loft 对 Arc 截面按站重采样成多边形（表示差异，非 bug）

`loft_solid` 对非 Polyline 截面“参数均匀重采样”（默认 33 站），圆 →
圆放样实际是 33 边形直纹面。语料 `construct.loft_circles_01` 的参考已改成
**33 边形圆台**：体积按 `V=h/3(A1+A2+√(A1A2))`，面积按 33 个双线性直纹扇区
`∫|S_u×S_v|`（mpmath 独立积分）+ 两个 33 边形端盖；与 33 边形表示逐项一致
（1e-9 容差），不再用 1e-2 容差把 `(33/2π)·sin(2π/33)≈0.6%` 的表示差当成
算法精度。

## F6. `offset_curve` 的开放折线在缺省平面法向时可能落到另一侧

同一条 L 形开放折线 `(0,0)→(4,0)→(4,3)`、`side=left`、`distance=1`：

- 显式 `plane_normal=[0,0,1]`：内角斜接，`length_after=5`（与 geom-ops
  单测一致）；
- 不给平面法向（自动推断）：`length_after=9`（外角）。

自动推断对开放折线的平面方向有歧义，几何仍是合法偏移，但“左/右”会翻转。
语料对开放折线显式给 `plane_normal`，并在 `notes` 记录；建议文档强调
开放折线需显式平面法向。

## F7. Arc/Ellipse 重参数化显式不支持

`reparameterize_curve` 对 `Curve::Arc/Ellipse` 返回
`reparameterize.unsupported`（角度参数不能仿射换域，需先转 NURBS）。
语料 `parameterization.reparameterize_curve_01` 改用 NURBS 直线；这是
文档化限制，N/A 不适用。

## F8. 3dm 块/组/用户数据不在 Rust 中性模型内（N/A）

`geom-core::io::three_dm` 只消费 sidecar 的 `kind:"brep"` 行；块定义
（`block-definition`）、组（`group`）、实例引用（`instance-reference`）与
`userData` 由 3dm sidecar/上游管理，不进入 `Brep`。sidecar 输出里的
`userStrings` 也会被忽略。语料 `io_3dm.block_group_userdata_na_01` 标记 N/A
并写原因，不伪造对拍。

## F9. `sew_faces` 重组炸开的解析圆柱后面积/体积少 1/3 高度（未修）

`sew_cap.sew_exploded_cylinder_na_01`：圆柱（r=2,h=5，`cylinder_brep` 侧面
+ 上下平面盘）经 `geom_ops::explode` 成 3 面后再 `sew_faces(1e-7)`：

- 结果 `face_count=3`、`naked_edges=0`、`closed/solid=true`、`validate` 通过；
- 但 `solid_volume` 实测 ≈ 41.888 = 40π/3（期望 20π），`solid_area` 实测
  ≈ 56.549 = 18π（期望 28π）；恰好都少了 1/3 高度对应的量。

同一几何用 `cap_boundaries`（`sew_cap.cap_extruded_cylinder_01`）结果正确，
说明问题在 **sew 后侧面 naturalDomain/trim 归属**（或面积/体积积分取域）而
不是圆柱表示本身。语料不伪造通过：该例标 `na` 并在此记录；建议 `geom-ops`
属主核对 `sew_faces` 对周期侧面的 `face_attributes.natural_domain`/trim 映射。

## F10. `extrude_surface` + 闭合 PolyCurve（Arc+Line）封盖时 pcurve 投影失败（未修）

曾尝试 `sew_cap.cap_extruded_semicircle_01`：半圆（Arc 0→π）+ 直径（Line）
组成闭合 `PolyCurve`，`extrude_surface` 后 `cap_boundaries` 返回：

```
trim.polycurve: 复合曲线投影到参数域后无法重建（段参数域非法）
```

解析 V=π、A=3π+4 本可直接对拍，但当前 cap 无法消费这种闭合复合轮廓。
语料移除该通过算例，保留此限制；替代覆盖用 `cap_extruded_ellipse_01` /
`cap_extruded_trapezoid_01`。

## F11. `cap_boundaries` 曲面盖对公开 `revolve_surface` 的 4 边月牙（已修复）

> **M6.1 更新（已修复）**：`cap_boundaries` 现在能消费公开
> `revolve_surface(半圆母线, z, π/2)` 生成的 1/4 球面月牙（4 条边界边，
> seam/极点被拆开），用球面补片补成完整球。语料新增通过算例
> `sew_cap.cap_spherical_surface_01`（R=2：V=32π/3、A=16π、2 面、水密）。
> 下文保留修复前记录。

修复前的行为：手工构造的 `spherical_lune_patch`（两条经线、2 条裸边）可以
通过；但公开 `revolve_surface` 得到的月牙是 4 条边界边（seam 与极点被拆开），
`cap_boundaries` 返回：

```
cap.boundary: 边界顶点 2 关联 1 条边界边使用（开放边界应恰好 2，非流形/断链）
```

输入本身 `validate` 通过、`naked_edges=4`，属 cap 对 seam/pole 拆分的边界
串接限制，不是输入非法。

## F12. M6.0 极点正规化要求 u=2π 极点球冠；语料球表示改为两半球（已适配）

M6.0 的 `boolean_curved` 在面域分析前把“u 跨度 = 2π、v 到达极点”的球面片
正规化成固定 4 片经线切片。旧的 `sphere_brep` 用 4 片经线球（每片 u 跨度
π/2），新代码报 `boolean.curved-pole-domain`；改成 4 片经线表达又会让
`boolean_curved-pole-mixed`/体积少一半。

语料 `corpus_lib.rs::sphere_brep` 因此改为**北/南两个球冠**（每片 u 覆盖
2π、v 到极点，接缝边在环里正反各用一次，南北共享赤道边）：几何仍是同一个
精确球，所有边使用次数 = 2。OCCT 参考不变，`boolean.sphere_box_{union,
intersection}_01` 恢复通过。这不是改源码，也不改参考值，只是把测试几何
换成 M6.0 接受的等价表示。

## F13. `closest_point` 对闭合折线/NURBS 在斜接拐角返回局部极小（未修）

`offset_curve.rectangle_outward_01` 的偏移曲线是**闭合折线**（4 段）。
把偏移折线先 `to_nurbs` 再 `geom_nurbs::closest_point` 时，外凸斜接拐角
`(-0.5,-0.5)` 到原矩形 `[0,3]×[0,2]` 的真实最近距离是 `0.5√2=0.7071`，
但 `closest_point` 返回 `0.9718`（局部解，非全局最小），使“9 点采样距离
误差”达到 0.4718。这不是斜接几何错，而是折线 NURBS 化后的最近点反解问题。

语料侧不掩盖：偏移自检对 **Line/Polyline 用解析线段距离**；逐段中点断言
`distance_error_max=0`，斜接拐角单独断言解析值 `corner_distance_max`
（外凸 `d√2`，内缩 `d`）。建议 `geom-nurbs` 属主复核 degree-1 NURBS 的
closest_point（尤其 `closed=true`）的初值/区间定位。

## F14. `intersect_curves` 对闭合曲线接缝不去重（未修）

`geom_nurbs::intersect_curves` 按参数去重，但闭合圆在接缝 `u=0` 与
`u=2π` 是同一个点；当交点正好落在接缝上时会返回 3 个命中（[−2,0,0]、
[2,0,0]、[2,0,0]），其中后两个是同一几何点。语料
`nurbs_curve.intersect_circle_line_01` 改用角度域 `0.3..0.3+2π` 的整圆
把接缝移开交点，断言 2 个横截交；这是测试几何选择，不是放宽断言。
建议按 **几何点** 去重（或把接缝参数视为同一点）。

## M6 API 状态（算例侧，2026-12-07）

M6.1 的 miter pipe 与非平面曲面盖 API 已可用，两个 pending 算例已改为
解析参考的通过算例，当前 200 例中**没有 `status:"pending"`**：

| 原 pending 算例 | 现算例 | 覆盖 |
|---|---|---|
| `pipe.miter_pipe_pending_01` | `pipe.miter_pipe_01` | `pipe_curve_mitered`：直角斜接 V=π/2、A=5π/2、4 面水密 |
| `sew_cap.cap_spherical_surface_pending_01` | `sew_cap.cap_spherical_surface_01` | `revolve_surface` 球面月牙 → cap 补成完整球 V=4πR³/3、A=4πR² |

runner 仍支持 `status:"pending"`（按 N/A 计，且要求 `reference.kind:"na"`、
校验几何参数可解析），但不应再用来掩盖已实现的 API。

已可用的 M6 相关覆盖（均为 pass，不用 pending 充数）：

- 曲面 offset 3 例（`nurbs_surface.surface_offset_{plane,cylinder,nurbs_plane}_01`）：
  平面/圆柱保持解析类型，NURBS 平面走采样+拟合（`is_approximate=true`，
  实测 `max_error≈7e-16`，面积 1）；
- 方向投影 2 例（`curve_surface.line_plane_along_{direction,diagonal}_01`）：
  正交/斜向投影到平面，解析端点与 0 残差；
- 布尔输出 NURBS 拟合 1 例（`boolean.box_cylinder_intersection_nurbs_fit_01`）：
  `fit_nurbs=true`，实测 24 条边 / 48 条 trim、`fit_failures=0`、
  `fit_max_error≈1.57e-5`，体积/面积对 OCCT 5e-4；
- 任意轴圆柱布尔 3 例（`boolean.box_oblique_cylinder_*`，OCCT 对拍）；
- 单面三角化串行/并行逐位一致 1 例
  （`tessellation.single_face_parallel_determinism_01`）。

OCCT sidecar 没有方向投影 / 非平面 cap / miter API；这些能力已用解析参考
（方向投影端点/残差、曲面 offset 位置、球面月牙 V/A、miter V/A）覆盖，
不再依赖 pending 占位。
