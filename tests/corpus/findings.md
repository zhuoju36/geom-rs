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

## F2. `trim_face` / `add_hole` 在闭合实体面上返回 `flags.closed-mismatch`

> **K3 核查**：与 F1 不同源（F1 是三角化接缝，F2 是面编辑后的 flags/shells
> 未同步），K3 未修改。详见 `docs/k3-construct-tessellation.md` §7。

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

## F4. `cap_boundaries` 对拉伸圆弧边界偏慢（性能观察）

`cap_boundaries`（`sew_cap.cap_extruded_cylinder_01`）单例 debug 约 7.2s，
是 fast 子集里最慢的算例（已移出 fast，只进 full）。结果正确
（体积/面积/水密都对），归为性能观察，不影响正确性判定。

## F4b. `pipe_curve` 对复合（PolyCurve）闭合轨道偏慢（性能观察）

`pipe.stadium_rail_01`（跑道形：2 直线 + 2 半圆、G1 连续、管 r=0.5）单例
debug 约 10.8s，是语料里最慢的算例（已移出 fast，只进 full）。结果正确
（V≈πr²L、A≈2πrL、水密），归为复合轨道采样/装配的性能观察。

## F5. loft 对 Arc 截面按站重采样成多边形（表示差异，非 bug）

`loft_solid` 对非 Polyline 截面“参数均匀重采样”（默认约 33 站），圆 →
圆放样实际是 33 边形直纹面：体积比解析圆台小
`(33/2π)·sin(2π/33) ≈ 0.6%`。语料 `construct.loft_circles_01` 因此用 1e-2
容差并在 `notes` 说明；解析参考仍是理想圆台 `14π/3`。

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
