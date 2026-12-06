# K3：construct 实体三角化修复（面积爆炸 / 空网格）

对应语料发现：`tests/corpus/findings.md` §F1。  
结论：**construct 生成的 pcurve/参数域本身与 `Surface::Extrusion/Revolution`
的自然参数化一致**；问题在 geom-mesh 的三角化入口：

1. 闭合折线的 pcurve / 边采样漏掉闭合段，导致 revolve 面被判定“pcurve 与
   拓扑不一致”而整面跳过（空网格）；
2. 周期面（extrude/revolve/loft 的闭合轮廓侧面）的 UV 环里有一对对边是
   **同一条拓扑边**，旧代码只识别其中一种 trim 排列，其余走耳切，生成跨越
   整周的长对角线，自适应细分一路顶到 `MAX_LEVEL=14`（10^5 三角形、面积数十倍）；
3. 折线拐点不在 1/2 的幂次参数上，自适应 pcurve 采样永远落不到折点，把折痕
   推进网格单元内部；角度准则无法收敛，还会把折痕两侧三角形翻成不同绕向。

修复集中在 `geom-mesh`（`trim.rs` / `tessellate.rs`），并对 `geom-core` 做
一个**加法** API（`PolylineCurve::effective_points`）统一折线求值口径。
`geom-ops::construct` 未改动：`solid_volume` / `solid_area` 的几何与数值
不作任何调整；全部既有测试保持通过。

## 1. 复现（修复前）

```sh
export PATH="$HOME/.cargo/bin:$PATH"
cargo run -p geom-adv --example corpus_runner -- --case tessellation.extrude_cylinder_01
```

修复前（deflection=0.01，angle=0.35）：

| 对象 | 期望面积 | 实测面积 | 三角形 | refinement | 备注 |
|---|---|---|---|---|---|
| extrude_solid 圆柱 r=1,h=2 | 6π≈18.8496 | **797.87** | 162,922 | 14 | 面积 42× |
| extrude_surface 圆柱侧面 | 4π≈12.566 | **791.58** | 161,894 | 14 | 面积 63× |
| extrude_solid 长方体 2×3×4 | 52 | **43.08** | 7,694 | 14 | 偏小，含 2 条“反投影修复” |
| revolve_solid 整周圆柱 | 28π≈87.965 | **空网格** | 0 | — | 面被跳过 |
| revolve_solid 半圆柱 | 14π+20≈63.982 | **34.97** | 5,689 | 14 | 面积偏小 |
| revolve_solid 整周圆锥 | 2π√13+4π≈35.221 | **空网格** | 0 | — | 面被跳过 |
| revolve_solid 空心圆柱 | 36π≈113.097 | **空网格** | 0 | — | 面被跳过 |
| revolve_surface 半圆柱面 | 14π≈43.982 | **空网格** | 0 | — | 面被跳过 |
| revolve_surface 整周圆台 | π(r₁+r₂)L≈38.859 | **40.327** | 135,880 | 10 | 面积 3.8% |
| loft_solid 圆-圆放样 | 26.3113（曲面数值积分） | **881.15** | 116,804 | 14 | 面积 33× |
| pipe_curve 直线（带端盖） | 5.5π≈17.2788 | 17.278 | 1,000 | 0 | 本已正确 |

## 2. 根因

### 2.1 闭合折线少一个闭合段（`geom-mesh` pcurve 契约）

`PolylineCurve` 的参数域是 `[0,1]`，按**线段数均分**；`closed=true` 时求值点列
应在末尾补回首点（`geom_nurbs::evaluate_any`、3dm sidecar 都是这个口径）。
`geom-mesh/src/trim.rs` 自己的 `curve_point_2d` / `curve_point_3d` 直接读
`polyline.points`，少了闭合段：边采样/参数域映射与曲面求值错位，revolve 的
轮廓 trim 触发“面内偏差超限 → 曲面不支持反投影”，整面跳过。

### 2.2 周期面的接缝没有被识别成规则网格

construct 的 extrude/revolve/loft 闭合截面侧面是单张周期面：UV 参数域是矩形，
但**一对对边在 3D 里是同一条接缝边**，且同一条拓扑边被两条 trim 正反使用：

- extrude（闭合轮廓）：接缝在 v 方向，`trim_b`/`trim_d` 共用纵向 seam edge；
- revolve 整周（闭合轮廓）：u、v 两个方向都闭合，两对对边各自共用一条边；
- revolve 整周（开放轮廓）/ 直纹 loft：接缝在 u 方向，`trim_a`/`trim_c` 共用
  轮廓边。

旧 `seam_pattern` 只认“第 0/2 条同边、第 1/3 条都是闭合圆边”这一种排列，
且假定接缝沿 u 展开（`umax > umin`）。闭合轮廓 extrude（接缝在 v）、闭合轮廓
revolve（u/v 都闭）、开放轮廓整周 revolve（接缝沿 v）都不满足，落到耳切路径：
耳切会在矩形上生成横跨半周/整周的长对角线；对角线弦高不随局部细分正常收敛，
自适应细分顶到 `MAX_LEVEL`，面积严重偏大（或折叠）。

### 2.3 非 dyadic 折点与折痕

折线参数按线段数均分，长方体/三角形轮廓的拐点参数是 `1/3`、`1/4` 等：
自适应采样的 1/2 二分只有在拐点是二进分数时才落得到。落不到时折痕落在某个
网格单元内部，法向在单元内跳变；顶点法向被相邻面片污染，角度准则 >1 且细分
不收敛（还会让折痕两侧三角形绕向不一致）。

### 2.4 面朝向不能只看“曲面法向”

construct 的端盖用 UV 环方向定外法向（`solid_volume` 的
`face_orientation_sign`），两个端盖的曲面法向可以相同而外法向相反。
tessellate 原来用顶点法向/曲面法向定向，会把其中一个端盖翻成内法向。

## 3. 修复

### geom-core（加法 API）

- `PolylineCurve::effective_points()`：`closed` 时补闭合点；作为折线求值的
  唯一口径。`geom-mesh` 的 2D/3D pcurve 求值改用该方法（未闭合时借用原切片，
  不复制）。

### geom-mesh/src/trim.rs

1. **边采样**：`build_edge_samples` 对 `Curve::Polyline`（自然域 `[0,1]`）直接
   取 `effective_points()`，参数按折线段数均分——折点精确落在采样点上，不再
   产生 dyadic 逼近。
2. **接缝识别**：`seam_quad` 检查单 outer 环 4 条 trim 中**任意一对对边共用
   同一个拓扑边**，返回 `[seam_a, trans_a, seam_b, trans_b]`；支持接缝沿 u
   或沿 v（转置）、也支持两个方向都闭合。
3. **规则网格**：`extract_seam_face` 用 trim 的 UV 轨迹判断接缝轴/横向轴，
   统一方向、对齐两条接缝的 3D 顺序、校验四角；接缝两行共用规范 3D 点，
   横向两端用规范边点（与端盖/相邻面逐点一致），内部按曲面求值。
4. **退化方向补采样**：轮廓贴轴的端面圆在 3D 退化成一点，规范采样只有两个
   重合端点。按 `0.3·sqrt(8·deflection/|S_tt|)`（弦高）与 0.4% 跨度（面积）
   两个目标补中间采样。
5. **直映射**：`Extrusion/Revolution` 的接缝/轮廓 pcurve 是 UV 直线，边参数与
   曲面参数只差仿射刻度；规范点的 UV 直接由边参数线性映射（含退化 0..1
   圆边到 0..2π 角度的映射），避免弧长插值落不到非 dyadic 折点。映射后用
   曲面求值逐点验证，不成立就回退通用弧长映射（保护外部 3dm 任意 pcurve）。
6. **接缝方向加密**：直纹面（loft/extrude）沿接缝方向 3D 是线性的，但
   “横向弯曲 × 接缝跨度”使网格单元对角线偏离曲面；按单元对角线弦高
   均匀加密接缝方向（仅当规范样本很少时做）。
7. **整周旋转的横向重采样**：`trans` 两端共用同一条端面圆时（闭合轮廓整周
   revolve / 带端盖 pipe），横向按曲率+面积目标重采样，边界两列改为曲面
   求值（焊接后逐点重合），把内半径圆也纳入面积收敛。
8. **面朝向**：`ParamFace` 增加 `orientation`（UV 环方向 × `Face.reversed`），
   与 geom-ops `face_orientation_sign` 同口径；三角化最终朝向用
   `orientation × (S_u × S_v)`，折痕/端盖不再翻面。

### geom-mesh/src/tessellate.rs

- 折痕探测：顶点 UV 沿两方向各偏移一个小量比较法向；结构性跳变（折线拐角 /
  C0 折痕）标记为 `crease`。带折痕顶点的三角形只按弦高准则细分，不再被
  角度准则逼到 `MAX_LEVEL`。
- 朝向：用三角形 UV 质心处 `S_u × S_v` 乘面 `orientation`；取不到时回退
  顶点法向累加。跨折痕的绕向保持一致（`check_mesh.flipped_triangles=0`）。

## 4. 修复后数字

同一 deflection=0.01 / angle=0.35 / maxTriangles=1e6：

| 对象 | 解析/参考面积 | 三角化面积 | 相对误差 | 三角形 | refinement | 水密 |
|---|---|---|---|---|---|---|
| extrude_solid 圆柱 | 18.8495559 | 18.849319 | 1.25e-5 | 2,052 | 0 | 是 |
| extrude_surface 圆柱侧面 | 12.5663706 | 12.566292 | 6.27e-6 | 1,024 | 0 | 开面 |
| extrude_solid 长方体 | 52 | 52.000000 | 0 | 12 | 0 | 是 |
| revolve_solid 整周圆柱 | 87.9645943 | 87.963904 | 7.85e-6 | 6,240 | 0 | 是 |
| revolve_solid 半圆柱 | 63.9822972 | 63.981956 | 5.32e-6 | 1,260 | 0 | 是 |
| revolve_solid 整周圆锥 | 35.2207174 | 35.220098 | 1.76e-5 | 2,994 | 0 | 是 |
| revolve_solid 空心圆柱 | 113.0973355 | 113.096619 | 6.34e-6 | 4,992 | 0 | 是 |
| revolve_surface 半圆柱面 | 43.9822972 | 43.981956 | 7.75e-6 | 1,256 | 0 | 开面 |
| revolve_surface 整周圆台 | 38.8593550 | 38.859068 | 7.38e-6 | 1,024 | 0 | 开面 |
| loft_solid 圆-圆放样 | 26.311253（曲面数值积分） | 26.309857 | 5.3e-5 | 672 | 14 | 是（flipped=0） |
| pipe_curve 直线（带端盖） | 17.278760（曲面数值积分） | 17.278181 | 3.3e-5 | 1,000 | 0 | 是 |

三角形数从 10^5 量级降到 10^3 量级（长方体 12 个，全平面精确）。loft 的
`refinement_level=14` 仍会出现（C0 直纹面片附近的个别三角形），但三角形数
672、面积与 `solid_area` 相对差 5e-5、水密且无翻面，不再失控。

## 5. 回归与算例

新增通过算例（`tests/corpus/cases/tessellation/`，均带 `fast` 标签）：

- `tessellation.extrude_cylinder_01`：extrude 圆柱（闭合圆轮廓）；
- `tessellation.extrude_prism_01`：extrude 长方体（闭合折线轮廓）；
- `tessellation.revolve_cylinder_01`：整周旋转圆柱（贴轴闭合轮廓）；
- `tessellation.revolve_half_cylinder_01`：半周旋转圆柱（带端盖）；
- `tessellation.revolve_cone_01`：整周旋转圆锥；
- `tessellation.revolve_annulus_01`：整周旋转空心圆柱。

新增单元/集成回归 `crates/geom-mesh/tests/construct_tessellation.rs`
（8 个测试）：解析面积 <1e-3、非空、水密、无翻面、三角形数上限；
loft/pipe 与 `geom_ops::solid_area` 数值参考对拍。

执行结果：

```text
cargo test -p geom-core -p geom-mesh -p geom-ops     全绿
cargo test --workspace                               全绿
cargo run -p geom-adv --example corpus_runner -- --feature tessellation
  corpus fast: 10 例，pass 10 / fail 0 / error 0 / na 0
cargo test -p geom-adv --test corpus_fast            通过
cargo fmt --all                                      已格式化
cargo clippy -p geom-core -p geom-mesh -p geom-ops --all-targets   无警告
```

注意：`geom-adv` 未修改（K1 已提交，避免冲突）；`geom-ops::construct` 的
pcurve/参数域也未改，构造实体的体积/面积测试全部保持通过。

## 6. 参数域口径核对（为什么不是 construct 的 pcurve 错）

打印 construct Brep 得到：

| 曲面 | 自然域（`Surface::natural_domain`） | 面 `natural_domain` 属性 | trim pcurve |
|---|---|---|---|
| extrude | `u=(-∞,∞)`（无显式 uDomain），`v=轮廓域` | `u∈[0,1]`、`v=轮廓域` | u 方向 0..1，v=轮廓参数 |
| revolve | `u∈[0,2π]`（整周），`v=轮廓域` | `u∈[0,angle]`、`v=轮廓域` | u=角度（弧度），v=轮廓参数 |
| 平面端盖 | 无界 | 端盖 UV 包围盒 | 轮廓投影到端盖基 |

修复后的直映射（边参数 → pcurve 变化坐标的仿射映射）在全部 construct 用例上
逐点通过曲面求值验证（误差 ≤1e-6·尺度）；若口径不一致，直映射会失败并回退到
弧长映射。说明 construct 的 pcurve 与 `Extrusion`/`Revolution` 的
`(u,v)` 口径一致，问题只在 geom-mesh 的接缝/折线处理。

## 7. 相关发现 §F2（`trim_face`/`add_hole` 的 `flags.closed-mismatch`）

与本次修复**不同源**，未修改：

- F1 是三角化对“周期面 + 闭合轮廓”的拓扑处理；
- F2 是 `trim_face` 从闭合实体上取面后，返回的 Brep 仍保留原 shell
  （`shells[].closed=true`）但重算后的 `flags.closed=false`，
  `geom-core::validate` 的 `flags.closed-mismatch` 正确报错。属于面编辑的
  拓扑/标志维护问题，不是 pcurve/参数化问题，也不影响三角化结果。
  建议 geom-ops 属主在 `trim_face`/`add_hole` 收尾时按剩余 faces 重算
  `flags.closed/solid`（或明确“闭合实体上的面编辑只返回单面 Brep”的契约）。

## 8. 已知残留（K5 已修复开放轮廓一条）

- ~~`extrude_surface` + **开放**轮廓（如半圆弧）走通用耳切路径，deflection=0.01
  时面积约 +5%（6.610 vs 2π）、17k 三角形~~ —— **K5 已修复**：根因是参数域矩形
  上的耳切扇形生成跨整条弧长的长对角线（不属于周期接缝，没有共用边），
  与 F1 的闭合轮廓实体问题不同源。修复给“非周期四边面”增加规则网格提取
  （四条边界轨迹张量网格、边界规范采样、内部曲面求值），半圆弧
  `extrude_surface` 面积误差 1.57e-6、1,024 个三角形；闭合实体/接缝路径不变。
  详见 `docs/k5-open-extrude-tessellation.md` 与算例
  `tessellation.extrude_open_arc_01`。
