# tests/corpus 独立审查报告

- 审查对象：`tests/corpus/`（183 例、15 feature、`runners/corpus_lib.rs`、`run-all.mjs`、`gen_cases.py`、`gen-occt-references.mjs`）
- 审查方式：只读；独立跑 full/fast、双跑确定性、独立重算 41 个参考指标、独立核验 12 个 OCCT 参考的实体/体积/面积、临时副本回归 `gen` 流程
- 结论摘要：**参考值本身可信，未发现伪造参考或当前代码可证明的假通过（无 P0）；但“100% 通过”不等于“算例足够强”**。存在 6 个 P1（2 个已过时的 N/A、重参数化断言打错对象、曲面布尔/三角化弱断言、OCCT 三角化口径误标、`gen` 破坏 OCCT 参考）和十余个 P2（弱参考、重复用例、容差过松、覆盖缺口等）

> 文中所有数字均为本次审查在同一 checkout（`1a60834`）实测；`run-full` 会重写 `reports/`，审查后已恢复，未提交。

---

## 0. 结论

### 0.1 可信的部分（有证据）

| 检查 | 结果 | 证据 |
|---|---|---|
| full 数字 | 183 例，pass 179 / fail 0 / error 0 / na 4，通过率 100% | 独立 `run-full`，与 `reports/report.md` 一致 |
| fast 数字 | 172 例，pass 168 / na 4，0 fail/error | 独立 `run-fast`，与 README 一致 |
| 确定性 | 两次 full 的 `actual`/`mismatches` 除 `elapsedMs` 外逐字段相同 | `summary.json` 对比（`same_mesh` 串并行案例也稳定） |
| 参考独立性 | 解析参考用 mpmath/闭式公式；OCCT 参考由 sidecar `bodyQuery(mass)` 预计算；未发现由 geom-rs 输出回填 | `gen_cases.py` 全部闭式/mpmath；`gen-occt-references.mjs` 只调用 sidecar |
| 抽样重算 | 41 个指标、14 个 feature 全部与 JSON 一致（40 个 <1e-12，Steinmetz OCCT 值 1.3e-9，属 OCCT 数值精度） | §3 表 |
| OCCT 实体一致性 | 12 例 OCCT 中 9 例布尔体积/1 例面积被独立解析/数值积分复现（≤1e-16 或 ≤5e-6） | §3.2 表 |
| fixture 入库/路径 | 3 个 fixture 均 `git ls-files` 入库；路径相对 `tests/corpus/fixtures/...`，缺失会 `error` 而非静默 pass | `corpus_lib.rs:3236-3249`；`audit.mjs` |
| fast 无 OCCT 运行依赖 | runner 无 sidecar/网络调用；OCCT 值已 baked 进 JSON | `grep occt corpus_lib.rs` 仅注释/报告文字 |

### 0.2 问题的部分

- **P0：无**。没有发现“参考值由被测内核生成”“当前算例把已知失败判成 pass”“伪造数值”这类问题。
- **P1 × 6**：见 §2.1。核心是：**2 个 N/A 已过时**（`pipe_curve_mitered`、曲面 `cap_boundaries` 实际已实现并有单测通过）；**1 个 runner 断言打错对象**（重参数化/归一化只查域，点仍在原对象上求值）；**曲面布尔/三角化的拓扑/水密断言缺失**；**2 个“OCCT 三角化”参考其实是 B-rep 精确面积**；**`gen` 会丢掉 12 个 OCCT 参考**。
- **P2 × 16**：见 §2.2。主要是弱参考、重复用例、容差过松、失败码/尺度覆盖缺口、空过滤假绿等。

---

## 1. 方法与复现

```sh
cd <geom-rs>
export PATH="$HOME/.cargo/bin:$PATH"

# 1) 全量/快速
node tests/corpus/runners/run-all.mjs run-full
node tests/corpus/runners/run-all.mjs run-fast

# 2) 只读审计（结构/重复/弱参考/容差/独立重算；--reports 额外核对 summary）
node tests/corpus/runners/audit.mjs --reports

# 3) 独立重算（审查时用 Python/mpmath；脚本未入库，公式见 §3）
#    41 项指标：椭圆弧长 mpmath 40 位、球/柱/环面积、圆锥/棱台/圆台体积面积、
#    管道、倒角、offset、Steinmetz、fixture 计数等
```

`audit.mjs` 输出（本次）：`cases=183 feature=15 refKinds=analytic:155 error:8 occt:12 behavior:4 na:4`；`PASS`（FAIL=0 WARN=8 NOTE=8）。

---

## 2. 问题清单（按严重度）

### 2.1 P1（建议在宣称“覆盖完成”前修）

#### P1-1 `pipe.miter_pipe_pending_01` 是过时的 N/A：`pipe_curve_mitered` 已实现且有 11 个通过的单测

- 证据：
  - `crates/geom-ops/src/pipe.rs:318` 已实现 `pub fn pipe_curve_mitered`；`crates/geom-ops/src/lib.rs:36` 已导出。
  - `crates/geom-ops/tests/m6_1_miter_pipe.rs:67` `miter_right_angle_matches_analytic_volume_and_area` 等 **11 个测试全部通过**（本次实跑 `cargo test -p geom-ops --test m6_1_miter_pipe`）。
  - 语料 `tests/corpus/cases/pipe/miter_pipe_pending_01.json:34` 的 reason 仍写“M6.1 miter pipe 未合并 … pipe.sharp-corner”；`status:"pending"`（第 44 行）。
  - runner `tests/corpus/runners/corpus_lib.rs:2580-2612` 的 `eval_pipe` **根本不读 `params.miter`**，只认 `radius/caps/radius_end/closed`。所以即使把参考值填上，该 case 也只会调用 `pipe_curve` 并得到 `pipe.sharp-corner`。
- 影响：一个已可用的公共 API 没有通过算例；`findings.md:207-210` 的 M6 状态表同样过时；README 的“pipe 11（1 N/A）”里这 1 个 N/A 是可消除的。
- 修复（不伪造）：在 `eval_pipe` 增加 `miter: bool` 分支调用 `pipe_curve_mitered`；用解析值 `V=πr²ΣL`、`A=2πrΣL+2πr²`。按当前 pending 参数（两段各长 1、r=0.5）：`V=π/2`、`A=5π/2`，与 `m6_1_miter_pipe.rs` 的 90° 测试同几何。改完后把该 case 从 `na_case` 改成普通 `case`。

#### P1-2 `sew_cap.cap_spherical_surface_pending_01` 既过时、参数也与 reason 不符

- 证据：
  - `crates/geom-ops/tests/m6_1_cap_surface.rs:363` `cap_partial_revolve_lune_uses_surface_cap` 已用公开 `revolve_surface`（半圆母线绕 z 转 90°）跑通 `cap_boundaries`，并断言完整球 `V=4πR³/3`、`A=4πR²`（7 个测试全部通过）。
  - 但语料 case 的 `params.solid` 是 `uv_face` + 球面，`u∈[0,π]`、`v∈[0,π]`（`cases/sew_cap/cap_spherical_surface_pending_01.json`），reason 却写“M6.1 曲面盖对 **revolve_surface** 输出的 4 条边界月牙返回 cap.boundary”。
  - runner 的 `parse_solid`（`corpus_lib.rs:803-890`）**没有 `revolve_surface` 类型**；`uv_face` 生成的 Brep 没有 edge。本次用临时 probe 复现：对该 case 的 `uv_face` 输入，`cap_boundaries` 实际返回 **`cap.topology: 输入 Brep 没有 edge（topology 不完整）`**，不是 reason 写的 `cap.boundary`。
- 影响：这个 N/A 既掩盖了“曲面盖已可用”，其 fixture 本身也永远无法启用（输入与 op 不匹配）；`findings.md:207-209` 的 F11 描述与 fixture 不一致。
- 修复：给 `parse_solid`/runner 增加 `revolve_surface`（或 `spherical_lune_patch`）输入；用 `revolve_surface(半圆母线, z, π/2)` + 解析 `V=4πR³/3, A=4πR²` 建通过算例；删除 pending。若暂不能加输入类型，至少把 reason 改成真实的 `cap.topology` 并注明“runner 无法表达 revolve_surface”。

#### P1-3 重参数化/归一化：`point` 在**原对象**上求值，映射后的几何没有被断言

- 证据（`corpus_lib.rs`）：
  - `normalize_curve`：`3114-3116` 用 `curve`（原始）求点；只比较 `normalized` 的域。
  - `reparameterize_curve`：`3145-3147` 用 `curve`（原始）求点；只比较 `mapped` 的 `u0/u1`。
  - `reparameterize_surface`：`3174-3177` 用 `surface`（原始）求点；只比较 `mapped` 的域。
- 影响：这三个 case 的 `point` 参考（`cases/parameterization/reparameterize_curve_01.json:43`、`normalize_curve_01.json:39`、`reparameterize_surface_01.json`）只能证明“原曲线/原曲面在旧参数处正确”，**不能证明重参数化后的对象在对应新参数处几何正确**。一个只改 knot 域、没有保持参数对应的实现，只要域对就能过。
- 修复：对新对象在映射后的参数处求值（如 `new_t = new_domain[0] + fraction*(new_domain[1]-new_domain[0])`），或同时断言 `evaluate(mapped, new_t) == evaluate(original, old_t)` 的残差。

#### P1-4 曲面布尔与多数实体算例只比体积/面积，不校验 runner 已经产出的拓扑/水密指标

- 证据：
  - `eval_boolean` 的 `curved_boolean` 已产出 `naked_edges/face_count/nurbs_edges/nurbs_trims/fit_failures/fit_max_error`（`corpus_lib.rs:2745-2771`），但 9 个 OCCT 布尔 case 的 `reference.values` **只有 `volume`/`area`**（如 `cases/boolean/box_cylinder_union_01.json:40-41`）。本次实际值 `naked_edges=0`、`face_count=19` 均未断言。
  - `solid_metrics`（`corpus_lib.rs:2375-2387`）只算 `volume/area/naked_edges/face_count/closed/solid`，**不调用 `Brep::validate()`，也不统计非流形边**；`construct/sweep/pipe/sew_cap/blend` 全部走这条路径（只有 `face_edit`/`io_3dm` 调了 `validate`，见 `2121`、`3276`）。
  - `tessellation.box_01` 的 note 写“水密、无退化三角形”（`cases/tessellation/box_01.json:44`），但参考只有 `area`；`mesh_metrics` 已算 `complete/boundary_edges/non_manifold_edges/degenerate_triangles`（`corpus_lib.rs:900-936`），`sphere_01` 也只断言 `area`。`degenerate_triangles` 在 14 个三角化 case 里**一次都没被断言**。
- 影响：体积/面积正确但拓扑破（重复面、非流形缝、多出的面、退化三角形）的回归不会被发现；这正是 K3/K4 一类历史 bug 的形态。
- 修复：给 curved boolean 参考补 `naked_edges:0`、`face_count`（OCCT 可用 `bodyInfo` 或固定值）；给 `solid_metrics` 增加 `validate()` + `non_manifold_edges`；给 tess 的 box/sphere 补 `complete/non_manifold_edges/boundary_edges/degenerate_triangles`。

#### P1-5 “OCCT 三角化 2 例”实际是 B-rep 精确面积，不是 OCCT 网格面积

- 证据：
  - `gen_cases.py:1574-1595` 的 `occt_area_case` 用 `{"op":"mass","a":occt_solid,"fields":["area"]}`；`gen-occt-references.mjs:146-148` 对 `mass` 走 `bodyCreate → queryBody(mass)`，得到的是 **B-rep 的 GProp 面积**，不是三角化后的网格面积。
  - `cases/tessellation/sphere_01.json:33` 参考 `area=4π=12.566370614359172`（精确球面积），而 geom 网格实测 `12.562901523138583`（内接多面体，低 2.76e-4）；`box_01` 参考恰好 6。
  - README `README.md:168-172` 把这两例归入“OCCT 参考……三角化 2 例（盒/球面积）”，`sphere_01` note 写“面积对 OCCT（4π）”（第 50 行）。
- 影响：这 2 例**没有验证 OCCT 三角化**，只用“精确 B-rep 面积”当三角化参考；口径说明误导后续维护者。测试本身仍有效（网格应收敛到精确面积），但 provenance 标错。
- 修复：要么把 README/notes 改成“OCCT B-rep 精确面积”，要么用 OCCT `mesh` 接口取三角化面积作参考（并注明 deflection）；不要继续叫“三角化参考”。

#### P1-6 `gen` 会丢掉全部 12 个 OCCT 参考；`occt-refs` 依赖不入库的机器特定 sidecar

- 证据：
  - `gen_cases.py:1249-1277` 的 `occt_case` 生成 `reference.kind="pending-occt"`、无 values；`write_all`（`80-103`）先删旧 JSON 再写。
  - `gen-occt-references.mjs:137-139` 只处理 `kind=="pending-occt"`；`37-41` 默认 sidecar `/tmp/bio-occt-sidecar-build/bio-occt-sidecar` 且默认 client 路径指向 workspace 外的 `bio/...`。
  - 本次在 `/tmp/audit_corpus` 副本实跑 `python3 runners/gen_cases.py` 后：183 例中 **12 个变成 pending-occt**；`--root /tmp/audit_corpus --mode full` 得到 **pass 167 / fail 12 / na 4**（fast 为 pass 159 / fail 9 / na 4）。失败信息只是 `<reference.objects>: expected null actual null`。
  - 本机 `/tmp/bio-occt-sidecar-build/` 不存在，无法回填。
- 影响：README 的“新增算例 → 跑 gen”流程在无 sidecar 的开发机上会把仓库从 179 pass 变成 167 pass；`occt-refs` 的默认路径不可移植。
- 修复：`gen` 对已有 `kind:"occt"` 的 case 保留旧 reference（或在 manifest 里缓存 OCCT 值）；把 OCCT 参考的生成放到 CI/nightly 并把 sidecar 版本/构建方式入库（或允许从 `tests/bench` 的已提交 JSON 复用）；README 明确“gen 会暂时打断 OCCT 参考”。

### 2.2 P2（弱断言 / 覆盖 / 可维护性）

1. **`status:pending` 不是 runner 的判定口径**：`Case::from_value`（`corpus_lib.rs:296-355`）不读顶层 `status`；`run_case` 只认 `reference.kind=="na"`（`1552-1570`）。当前 2 个 pending 恰好都是 `kind:na`，所以能工作；但如果有人写 `status:pending` + analytic 参考，它会照常执行。建议：`status=="pending"` 一律按 N/A（并校验其 reference 必须 na）。
2. **N/A 案例完全不执行**：`run_case` 在 `compute_metrics` 之前 `return Na`（`1553-1570`）。因此 N/A 的 `params` 再错也不会被发现——P1-2 的 `uv_face` 坏参数正是这样潜伏的。建议至少对 N/A 做一次 `parse_solid/parse_curve` 的“可解析性”检查。
3. **`offset_curve.nurbs_line_01` 把上界当等式**：参考 `distance_error_max: 0.002`（`cases/offset_curve/nurbs_line_01.json:61`），容差 `relative=1e-3, absolute=2e-3`（第 64-66 行），实际值 `3.3e-16`。断言允许 `actual ∈ [-1e-3, 5e-3]`，而 note（第 71 行）写“误差 ≤2e-3”。应改用 `distance_error_max@max: 2e-3`。
4. **`rectangle_outward_01` 的 offset 自检被刻意省略**：runner 的 9 点自检（`corpus_lib.rs:2937-2961`）对「外扩 + 斜接拐角」在几何上不成立（角点到原曲线距离 = `d·√2`），实测 `distance_error_max=0.4718`（`/tmp/summary_run1.json`），但该 case 的参考**没有这个指标**；`rectangle_inward/open_polyline` 同样省略。这不是当前算例的假 pass（length/area 仍在查），但说明自检对斜接拐角的“点到曲线距离”口径是错的；建议自检排除 miter 拐角点，或改成“到角点/到边”的分段断言。
5. **`surface_offset_nurbs_plane_01` 不校验偏移距离**：`eval_nurbs_surface` 的 `surface_offset` 只在输出是 `Plane`/`Cylinder` 时补 `origin`/`radius`（`corpus_lib.rs:1901-1906`）；NURBS 输出只查 `area/kind/is_approximate/max_error/warnings`。一个“没有真正偏移、返回原平面拟合”的实现也能通过（area 仍 1、max_error 0）。建议补一个采样点到原曲面的距离/平面位置断言。
6. **只查体积不查面积的实体算例**：`sweep.rail_revolve_{quarter,radial_scale}_01`、`sweep.sweep1_nurbs_rail_01` 的参考只有 `volume`（+拓扑标志）；`construct.loft_circles_01` 没有 `area`。这些 runner 都算了 `area`，但未被断言（见 §2.3 的“产出未断言”统计）。面积回归（接缝/端盖/截面形状）会漏。
7. **`degenerate_triangles` 从不被断言**：`mesh_metrics` 为全部 14 个 tess case 产出该指标（`corpus_lib.rs:927-934`），参考里一次都没出现；`tessellation.sphere_01` note 说“极点退化三角形被剔除”，但没有断言 `degenerate_triangles==0`。
8. **`warnings_nonempty` 只在小部分 case 断言**：4 个 behavior + 若干投影/offset；曲线-曲面/曲面-曲面 happy path 的 `warnings` 不查（如 `line_cylinder_tangent_01`），任何 warning 都能通过。
9. **`boundary_edges@min` 过弱**：`tessellation.cylinder_01/plane_face_01/cylinder_coarse_01` 用 `@min:1`（仅为非零），而实际是确定的 256/4/128；等于只验证“有边界”，不验证“边界数正确”。
10. **io_3dm 回写只比计数，不比几何**：`writeback_roundtrip` 只比 `faces/edges/trims`，`same_counts` 只比 faces（`corpus_lib.rs:3326-3340`）；一个把几何打乱但计数不变的回写能过。另外 9 个 io 参考的 `reference.kind` 是 `"analytic"`，实际上来自 fixture/OpenNURBS 计数；README 定义的 `opennurbs` kind（`README.md:129`）从未使用。
11. **重复用例**：`nurbs_surface.nurbs_domain_01` 与 `parameterization.surface_domain_nurbs_01` 的 `op+params+values` 完全相同（仅 id/feature/notes 不同）；`io_3dm.typed_brep_writeback_roundtrip_01` 与 `io_3dm.writeback_roundtrip_01` 也相同（同 fixture、同 op）。`audit.mjs` 会打印。建议删掉/改其中一份，避免“计数虚高”。
12. **`run_fast_for_test` 的阈值过松**：只断言 `results.len() >= 40`（`corpus_lib.rs:3714-3718`），而 README 声称 172；如果 `fast` 标签大批丢失，CI 仍绿。建议固定断言 172（或至少 168 个非 na），并核对 feature 数。
13. **过滤到 0 例仍退出 0**：`run()` 对 `--case no_such_case` 返回空 `Summary`（`3418-3445`），`main` 只在 fail/error 时 `exit(1)`（`3697-3699`）。本次实测 `--case no_such_case` 输出 `0 例 … 通过率 0.0%`、`EXIT=0`。建议 0 例视为错误。
14. **容差过松/余量不均**：`sweep.sweep1_circle_scale_line_01` area 的允许误差 `2.7e-1` 而实测误差 `1.4e-14`（12 个数量级余量）；`sweep.sweep2_cylinder_01` volume 同理（`allowed 6.3e-2` vs `1e-14`）；`sweep.sweep1_circle_closed_rail_01`/`sweep2_annulus_01` tol 2e-2 而实测 0.3%（6.7 倍余量）；`loft_circles_01` 1e-2 而实测 6.03e-3（仅 0.4% 余量，且这 6.03e-3 全是 33 边形表示差，见 §3.3）。建议按“表示误差 + 数值余量”分档，而不是 sweep 一律 5e-3/2e-2。
15. **覆盖缺口（失败码/尺度/公共 API）**：
    - 失败码只覆盖 `construct`(2)/`offset_curve`(2)/`pipe`(2)/`blend`(1)/`parameterization`(1)；`face_edit`/`sew_cap`/`boolean`/`sweep`/`tessellation`/`nurbs_curve`/`nurbs_surface`/`curve_surface`/`surface_surface` **没有 error case**。
    - 没有 empty/退化/自交/重合布尔（`empty:false` 是唯一取值）、没有 multiple-component、没有超大/超小坐标（全部 O(0.1)–O(10)）、没有 seam/pole 参数求值、没有薄壁/近退化。
    - 公共 API 无算例：`geom_nurbs::intersect_curves`、`insert_knot(..)`、`split`（曲线-曲线层）；`geom_ops::curve::split_curve/trim_curve/extend_curve/join_curves/reverse_curve/curve_tangent`；`geom_ops::construct::loft_surface(..)`；`geom_ops::surface_edit::project_curve_to_surface`（正交投影，只有 along-direction 有 2 例）、`sample_pcurve/sample_surface_segment/face_uv_loops`；`geom_mesh::check_mesh`；`geom_ops::revolve_surface`（见 P1-2）。其中部分在 crate 单测里有覆盖，但 corpus 这一层没有。
16. **元数据/文档不一致**：README 说 `analytic` 是 mpmath 独立公式，但实际 155 个 analytic 里含 9 个 io fixture 计数 + 12 个手写 K3/K4/K5 用例；`opennurbs` kind 定义了但 0 使用；`findings.md:202-210` 的 M6 状态表对 miter/曲面盖已过时；`gen-occt-references.mjs:37` 的 sidecar 路径 `source.sidecar` 写进 JSON 的是机器特定绝对路径 `/tmp/...`。

### 2.3 “产出但从未断言”的指标（用 `summary.json` 的 `actual` 对参考 key 统计）

| 指标 | 未断言 case 数 | 典型位置 |
|---|---|---|
| `face_count` | 59 | 全部 curved boolean、construct/sweep/pipe/sew_cap/blend |
| `naked_edges` | 18 | 9 个 curved boolean、`extrude_open_sheet` 等 |
| `warnings_nonempty` | 15 | 曲线-曲面/曲面-曲面 happy path |
| `degenerate_triangles` | 14 | 全部 tessellation |
| `complete` | 3 | `tessellation.box_01/sphere_01` |
| `non_manifold_edges` | 3 | `box_01/sphere_01/plane_face_01` |
| `distance_error_max` | 3 | `offset_curve.rectangle_{inward,outward}_01`、`open_polyline_01` |

> 说明：未断言不一定错（有些指标只是中间量），但 `face_count`/`naked_edges`/`degenerate_triangles` 是**因果上直接对应历史 bug** 的指标，建议优先补。

---

## 3. 抽样复核

### 3.1 独立重算（41 个指标 / 14 个 feature）

方法：只读 case JSON 的 `params`，用闭式公式或 mpmath 40 位积分独立计算，再与 `reference.values` 比。`audit.mjs` 内置 40 项（JS/Simpson），下表补充 mpmath 项。全部匹配。

| feature | case | 指标 | 独立算法 | 独立值 | JSON | rel |
|---|---|---|---|---|---|---|
| nurbs_curve | ellipse_arc_length_01 | length | mp.quad √(4sin²t+cos²t), 0..π/2 | 2.422112055136919 | 2.422112055136919 | 0 |
| nurbs_curve | rational_circle_arc_length_01 | length | 2πr, r=2 | 12.566370614359172 | 12.566370614359172 | 0 |
| nurbs_surface | sphere_area_01 | area | 4πR², R=2 | 50.26548245743669 | 50.26548245743669 | 0 |
| nurbs_surface | torus_area_01 | area | 4π²Rr, R=3,r=1 | 118.435252813072 | 118.435252813072 | 0 |
| nurbs_surface | cylinder_area_01 | area | 2πRh, r=2,h=4 | 50.26548245743669 | 50.26548245743669 | 0 |
| curve_surface | rational_circle_cylinder_01 | points | x=1.125, y=±√(2.25−1.265625) | (1.125, ±0.9921567416) | 同 | 0 |
| curve_surface | line_sphere_two_hits_01 | points | x²+y²+z²=1 ∩ y=z=0 | (±1,0,0) | 同 | 0 |
| surface_surface | sphere_sphere_circle_01 | length | 2π√(R²−(d/2)²), R=2,d=1 | 12.167336027920836 | 12.167336027920836 | 0 |
| surface_surface | sphere_plane_circle_01 | length | 2π√(R²−z²), R=2,z=1 | 10.882796185405306 | 10.882796185405306 | 0 |
| construct | revolve_cone_01 | volume | πr²h/3, r=2,h=3 | 12.566370614359172 | 12.566370614359172 | 0 |
| construct | revolve_cone_01 | area | πrL+πr², L=√13 | 35.22071741263713 | 35.22071741263713 | 0 |
| construct | loft_squares_01 | volume | h/6(A1+4Am+A2) | 2.3333333333333335 | 2.3333333333333335 | 0 |
| construct | loft_squares_01 | area | 4 梯形 + 2 端盖 | 11.708203932499369 | 11.708203932499369 | 0 |
| construct | extrude_cylinder_01 | volume/area | 20π / 28π | 62.83185307179586 / 87.96459430051421 | 同 | 0 |
| sweep | sweep1_circle_scale_line_01 | volume | πh/3(r0²+r0r1+r1²) | 29.321531433504735 | 29.321531433504735 | 0 |
| sweep | sweep1_circle_scale_line_01 | area | π(r0+r1)L+πr0²+πr1², L=√17 | 54.567318298194536 | 54.567318298194536 | 0 |
| pipe | variable_radius_01 | volume | 7π/3 | 7.330382858376184 | 7.330382858376184 | 0 |
| pipe | variable_radius_01 | area | π·1.5·√16.25+1.25π | 22.923238102038823 | 22.923238102038823 | 0 |
| pipe | arc_capped_01 | volume/area | π²/4 / π²+π/2 | 2.4674011002723395 / 11.440400727884255 | 同 | 0 |
| pipe | line_capped_01 | volume/area | 3π / 8π | 9.42477796076938 / 25.132741228718345 | 同 | 0 |
| sew_cap | cap_extruded_hexagon_01 | volume/area | (3√3/2)·2 / 3√3+12 | 5.196152422706632 / 17.196152422706632 | 同 | 0 |
| sew_cap | cap_extruded_triangle_01 | volume/area | 12 / 26+4√13 | 12 / 40.42220510185596 | 同 | 0 |
| blend | chamfer_single_01 | volume/area | 1−d²/2 / 6−2d+√2d−d² | 0.98 / 5.842842712474619 | 同 | 0 |
| offset_curve | circle_outward_01 | length/area | 2π(r+d) / π(r+d)², r=2,d=0.7 | 16.964600329384883 / 22.902210444669596 | 同 | 0 |
| boolean | cyl_cyl_steinmetz_01 | volume/area | 16r³/3 / 16r², r=0.5 | 0.6666666666666666 / 4 | 0.6666666658058249 / 3.9999999948349516 | 8.6e-10 / 1.3e-9 |
| boolean | planar_union_01 | volume/area | 3×2×1 / 2(6+2+3) | 6 / 22 | 6 / 22 | 0 |
| tessellation | sphere_01 | area | 4π | 12.566370614359172 | 12.566370614359172 | 0 |
| tessellation | box_01 | area | 6 | 6 | 6 | 0 |
| parameterization | curve_domain_ellipse_01 | u1 | 2π | 6.283185307179586 | 6.283185307179586 | 0 |
| io_3dm | typed_line_brep_counts_01 | faces/edges/trims | 直接数 fixture `topology` | 10 / 24 / 48 | 10 / 24 / 48 | 0 |

> 补充：`blend.fillet_variable_01` 的参考是 400² 中点积分（`gen_cases.py:1395-1418`），本次用不同 N（50/100/200/400/800/1600）独立重算，N=1600 与 JSON 差 2.8e-14，确认参考收敛；`fillet_single/concave/corner/chamfer/shell_*` 的闭式值也逐项核对一致。

### 3.2 OCCT 参考的实体/单位/口径核验（12 例）

| case 组 | geom spec | OCCT spec（`gen_cases.py`） | 独立核验 | 结论 |
|---|---|---|---|---|
| `box_cylinder_{union,intersection,difference}_01` | box [-1,1]×[-1,1]×[-1,2]、cyl r=1.2 h=1 origin (0,0,0) +z | 同尺寸/同位置 | disk∩square 面积（解析/quad）=3.8036445231404326，反推 union=12.720248898、diff=8.196355477；**面积** 14.8311298622764 vs OCCT 14.831129862276361（rel 1e-16） | 同实体，单位一致；体积/面积均独立复现 |
| `sphere_box_{union,intersection}_01` | sphere r=1 center (0.2,0,0)、box [-1.5,1.5]×[-1.5,1.5]×[-0.75,0.5] | 同球（无 phase）/同 box | 球缺 z∈[-0.75,0.5] 体积 =3.3543046561766023；union=12.084485548609788 | 同实体；phase 只是参数化表示，体积/面积旋转不变 |
| `cyl_cyl_steinmetz_01` | 两垂直圆柱 r=0.5 h=2（z/x 轴） | 同 | V=16r³/3=2/3、A=16r²=4；OCCT 0.6666666658/3.9999999948 | 同实体 |
| `box_oblique_cylinder_{u,i,d}_01` | box [-1,1]³、cyl r=0.6 h=8 origin(-4,-4,0) axis(1,1,0) | 同 | 2D 数值积分：I=2.6228629（2D quad）、D=5.3771371、U=14.4249240；OCCT 2.6228756/5.3771243/14.4249112（差≤5e-6） | 同实体；任意轴旋转脚本与 spec 一致 |
| `tessellation.box_01` | 单位盒 1³ | 同 | B-rep 面积 6 | 同实体；**口径是 B-rep 不是三角化** |
| `tessellation.sphere_01` | 球 r=1（uv_face 全域） | 同 | B-rep 面积 4π；geom 网格 12.5629015（低 2.76e-4） | 同实体；**口径是 B-rep 不是三角化**（P1-5） |

> 未重新生成 OCCT 参考：本机 `/tmp/bio-occt-sidecar-build/bio-occt-sidecar` 不存在（P1-6），因此上表用独立解析/数值积分核对**已入库的 OCCT 数值**，而不是重跑 sidecar。

### 3.3 loft 6.03e-3 是否合理

- `construct.loft_circles_01` 的 33 站多边形面积比 `(33/2π)·sin(2π/33)=0.9939689438662983`；理想圆台 `V=14π/3`，33 边形放样应为 `14π/3×ratio=14.572345815751584`，实测 `14.572345815751586`（§3.1）。所以 6.031e-3 的“误差”**完全是 33 边形表示差，不是数值误差**；1e-2 容差留 0.4% 余量。结论：容差可接受，但参考应改标为“33 边形圆台”或把表示差单独记录，避免把 6e-3 当成算法精度。

---

## 4. 覆盖矩阵 vs 公共 API

- feature 维度：15 个 feature 均 ≥10 例，**没有“只有 1 例却声称 10”**；统计数与 `cases/**` 完全一致（`audit.mjs` 校验）。
- op 维度：多个 op 只有 1 例（`fillet_variable`/`fillet_corner`/`fillet_concave`/`surface_normal`/`normalize_curve`/`trimmed_face_domain`），feature 的“≥10”是 feature 级而非 op 级，不算虚高，但单例 op 的回归保护有限。
- corpus 未覆盖的公共 API（部分有 crate 单测，但不在 corpus 层）：
  - `geom-nurbs`：`intersect_curves`（曲线-曲线）、`insert_knot(_times)`、`split`（NURBS 层）
  - `geom-ops`：`curve::{split_curve, trim_curve, extend_curve, join_curves, reverse_curve, curve_tangent}`、`construct::loft_surface`、`surface_edit::{project_curve_to_surface, sample_pcurve, sample_surface_segment, face_uv_loops}`、`revolve_surface`
  - `geom-mesh`：`check_mesh`
- 边界覆盖对照：

| 边界 | 现状 |
|---|---|
| 空/空结果 | 无（boolean 只有 `empty:false`） |
| 退化（零半径/零向量/半径过大/内偏过大） | 有（5 个 error case） |
| 相切/重合/平行/无交 | 有（curve_surface/surface_surface 的 behavior） |
| 开壳/带孔 | 有（extrude_surface/pipe open、add_hole、box−cyl） |
| 周期/极点 | 部分（domain 有周期；极点只有 tessellation/boolean 间接覆盖，无 seam 求值） |
| 超大/超小坐标 | 无（全部 O(0.1)–O(10)） |
| 自交/薄壁/多连通 | 无 |
| 失败码 | 5 个 feature 有，9 个 feature 无 |

---

## 5. 建议修复顺序（可直接落地）

1. **去掉两个假 N/A**（P1-1/P1-2）：`eval_pipe` 接 `pipe_curve_mitered`；`parse_solid` 接 `revolve_surface`（或直接支持 2 边/4 边月牙），用解析 V/A 建通过 case。
2. **修 runner 断言对象**（P1-3）：`normalize_curve`/`reparameterize_curve`/`reparameterize_surface` 对新对象求值。
3. **补拓扑断言**（P1-4）：curved boolean 加 `naked_edges:0` + `face_count`；`solid_metrics` 加 `validate()`/`non_manifold_edges`；tess box/sphere 加 `complete/non_manifold/degenerate_triangles`。
4. **修 OCCT 三角化口径**（P1-5）：改 README/notes 为 B-rep 面积，或改用 OCCT 网格面积。
5. **修 `gen` 流程**（P1-6）：保留已有 OCCT 参考 / 把 sidecar 版本入库 / CI 生成。
6. P2 按 §2.2 逐项：`@max` 上界、offset 拐角自检、NURBS offset 位置、sweep 面积、重复 case、`run_fast` 阈值、空过滤、容差分档、补充 error/尺度/API case。

---

## 6. 本次审查未做的事 / 限制

- 未重新生成 OCCT 参考（sidecar 不在 `/tmp`，见 P1-6），因此 OCCT 侧是“独立解析/数值核验已入库值”，不是重跑 OCCT。
- 未修改 `cases/`、`fixtures/`、runner 逻辑或源码；`audit.mjs` 只读。`run-full` 重写的 `reports/` 已恢复，未 commit/push。
- 未对 mesh20（`corpus20.ndjson`/`manifest.json`/`compare-occt.mjs`）做逐例复核；它是独立历史线，不参与 183/fast 的计数。
