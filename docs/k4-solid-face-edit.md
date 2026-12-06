# K4 F2：闭合实体面上的 trim/add_hole 返回 `flags.closed-mismatch`

## 1. 复现与根因

用 `PlanarSolid::box_from_corners(..).to_brep()` 造一个闭合盒子（6 张平面面、
1 个 `closed=true` 的 shell），对任一实体面做 `trim_face` 或 `add_hole`，旧代码
返回：

```text
flags.closed-mismatch: flags.closed = false，但 shells 的 closed 状态为 true
```

根因不是 `validate` 太严，而是面编辑后的 **flags 与 shells 被分别更新**：

- 面编辑函数末尾统一调用 `mark_surface_edit`，它只做
  `brep.flags.closed = false; brep.flags.solid = false;`
- 但 `brep.shells` 原样保留，`shells[].closed` 仍是输入实体上的 `true`；
- `Brep::validate` 的 `validate_shells` 规则是「所有 shell closed ⇔
  `flags.closed`」，因此必然报 `flags.closed-mismatch`；
- 旧的面编辑测试只用 `topology_complete=false` 的单面 Brep（`shells` 为空），
  `validate_shells` 在空 shell 时提前返回，所以从未覆盖这个矛盾。

另一个同源问题是 shell 的**面列表**也会过期：`split_face` 会追加一张面，
`join_faces` 会删除一张面，旧代码只改 `faces` 表，不重建 shell 归属；对
`topology_complete=true` 的实体，这会进一步触发 `shell.face-uncovered`。

## 2. 契约（本次实现）

**闭合实体上的面编辑返回「拓扑自洽」的 Brep，而不是伪造闭合。**

1. 每个编辑结果都通过 `Brep::validate()`；
2. `shells` 按**当前活跃拓扑**重建：
   - 活跃引用只走 `faces → loops → trims → edges`；
   - trim 历史里为 `untrim` 保留的孤儿 loop/trim/edge 不参与；
   - 同一既有 shell 的面保持同组；共享 edge 的面归入同一壳（`split` 新面
     由此并入原壳）；
3. `shell.closed` 按实际拓扑计算：壳内每个面至少有一条活跃 edge，且每条活跃
   edge 恰好被 2 条活跃 trim 使用；
4. `flags.closed = shells 全部 closed`（`shells` 为空时为 `false`）；
5. `flags.solid = flags.closed`（面编辑的输入是实体/闭合壳；`validate` 只要求
   `solid ⇒ closed`，这里给出更强的一致结果）；
6. 编辑导致开放时（trim 出新边界、开孔、split/join 重建边界、explode），
   flags 与 shells 同步为 `false`，并留下真实的裸边；
7. 只有 `untrim` 精确恢复 trim 历史里的原环时，壳才重新闭合，flags/shells
   一起回到 `true`；
8. 旧式单面 Brep（`shells` 为空、`topology_complete=false`）保持
   `shells` 为空、flags 为 false，不凭空造壳。

### 为什么 trim/开孔/split 的结果是开放的？

面编辑只重建**目标面**的 loop/trim/edge，不重铺相邻面，也不做重新缝合：

- 目标面新边界是新 edge，只被该面使用 1 次；
- 相邻面仍引用旧 edge，旧 edge 的活跃使用次数变成 1 次（或 0 次孤儿）；
- 因此结果按定义不是水密的，`naked_edges` 非空。

这不是 bug，而是当前面编辑算子的能力边界。本次修复保证这种开放结果被**显式、
一致地报告**，绝不会出现「flags 说开放、shells 说闭合」的矛盾拓扑。真正把编辑
后的实体重新缝合（re-sew）属于后续算子，不在 F2 范围。

## 3. 修复内容

### 3.1 `geom-ops/src/face.rs`

删除只改 flags 的 `mark_surface_edit`，新增
`synchronize_face_edit_topology(&mut Brep)`：

- 统计活跃 edge 使用次数与每张面的活跃 edge 列表；
- 用并查集重建 shell：先并既有 shell 的面，再并共享 edge 的面；
- 逐壳计算 `shell.closed`（流形内部边 = 活跃使用恰好 2 次）；
- 重算 `flags.closed` / `flags.solid`；
- `topology_complete` 不被改写；`shells` 为空时保持空壳表。

调用点（全部 6 个面编辑收尾）：

| 算子 | 位置 | 结果 |
| --- | --- | --- |
| `trim_face`（开放切割） | `face.rs` | 开放，flags/shells 一致 |
| `trim_face`（闭合区域） | `face.rs` | 开放，flags/shells 一致 |
| `untrim_face` | `face.rs` | 有历史原环时重新闭合；否则自然域重建，开放 |
| `split_face` | `face.rs` | 新面并入原 shell；开放 |
| `join_faces` | `face.rs` | 合并面 + 删除面后重建 shell；开放 |
| `add_hole` / `add_circle_hole` | `face.rs` | 开放（孔边界只被一张面使用） |

`explode` 原本就把每个单面 Brep 的 `shells[0].closed` 与 flags 都设为
`false`，行为不变（新增测试锁定）。

### 3.2 `geom-ops/src/construct.rs`：裸边只统计活跃拓扑

`edge_trim_counts` / `naked_edges` 旧实现遍历 `brep.trims` 全表。trim 流程会
把原 loop/trim/edge 留在表里供 `untrim` 恢复，这些**孤儿 trim** 会把已不在
拓扑里的旧 edge 算成「使用 2 次」，掩盖真实裸边，也让 `untrim` 恢复闭合后
残留的孤儿 edge 被误报为裸边。

改为只统计 `faces → loops → trims` 可达的活跃 trim：

- `edge_trim_counts`：活跃使用次数；
- `naked_edges`：活跃使用次数既不是 0（孤儿，不属于当前拓扑）也不是 2 的
  edge。水密实体仍为空；开放结果非空。

该改动只影响带 trim 历史的 Brep（构造器/单面 Brep 没有孤儿 trim，结果不变），
`cargo test -p geom-ops` 全部既有构造/缝合/扫掠测试保持通过。

## 4. 测试

### 4.1 新增 `crates/geom-ops/tests/solid_face_edit.rs`（15 个）

夹具是真实闭合实体：`extrude_solid` 的 2×3×4 长方体（3 面、1 个 closed
shell）、`revolve_solid` 的半圆柱实体（3 面、1 个 closed shell）。

| # | 测试 | 覆盖 |
| --- | --- | --- |
| 1 | `extruded_box_baseline_is_closed_and_watertight` | 实体基线：validate、shell closed、flags、naked_edges=0、体积/面积 |
| 2 | `trim_cap_of_closed_box_returns_consistent_open_brep` | 盒盖切角：validate、flags/shells 全 false、shell 面列表、面积 5.25、两侧互补 |
| 3 | `trim_side_face_of_closed_box_is_open_and_consistent` | 盒侧面等参 trim：面积 20、开放一致 |
| 4 | `trim_cap_by_closed_region_returns_disk_and_open_flags` | 闭合区域 trim：结果圆盘面积 πr²、开放一致 |
| 5 | `trim_then_untrim_restores_closed_shell_and_flags` | trim→untrim 历史原环：壳重新闭合、flags/solid true、naked_edges 空 |
| 6 | `untrim_after_trim_and_hole_restores_closed_shell` | trim→加孔→untrim：丢孔、面积恢复、重新闭合 |
| 7 | `add_circle_hole_on_closed_box_cap_keeps_flags_consistent` | 盒盖圆孔：面积 1−πr²、内环 1 个、开放一致 |
| 8 | `add_hole_on_closed_cylinder_cap_is_open_and_consistent` | 圆柱端盖开孔：面积扣 πr²、开放一致 |
| 9 | `split_cap_of_closed_box_updates_shell_membership` | 盒盖 split：新面并入 shell（无 uncovered）、面积和 1、共享边 2 次 |
| 10 | `split_then_join_cap_round_trip_keeps_area_and_consistent_flags` | split→join 往返：面数/面积恢复、shell 同步、开放一致 |
| 11 | `explode_closed_box_yields_open_single_face_breps` | explode：每片单面 Brep 显式 open、面积和 52 |
| 12 | `single_face_trim_still_has_no_shells_and_open_flags` | 旧式单面平面 Brep 不回归：不造壳、开放、面积 0.5 |
| 13 | `single_face_cylinder_trim_matches_analytic_area_and_stays_open` | 圆柱单面 Brep 对照：面积 `R·Δu·Δv/2`、不造壳、开放 |
| 14 | `face_edit_errors_on_closed_box_do_not_return_broken_topology` | 错误输入：`trim.no-intersection` / `hole.outside-outer` / `split.parameter-range` / `face.index`，且原 Brep 不被污染 |
| 15 | `all_edits_keep_flags_in_sync_with_shells` | 链式 trim→add_circle_hole→add_hole→untrim 每步都满足契约 |

每个测试都走 `assert_topology_contract`：`validate()` + flags/shells 一致 +
每个面恰好属于一个 shell。

### 4.2 corpus `face_edit`（fast 标签，5 个新算例）

`tests/corpus/cases/face_edit/` 新增，全部使用 **PlanarSolid 闭合盒子**
（6 面实体，正是 F2 的复现输入）：

| 算例 | op | 断言 |
| --- | --- | --- |
| `face_edit.solid_trim_01` | `trim_face` | 面积 0.5、face_count 6、closed/solid/shells_closed=false、flags_match_shells=true、naked_edges ≥ 1 |
| `face_edit.solid_hole_01` | `add_circle_hole` | 面积 1−πr²、loop=2、开放一致 |
| `face_edit.solid_untrim_01` | `untrim_face` | trim 后 0.5，untrim 回 1.0、restored=true、closed/solid=true、naked_edges=0 |
| `face_edit.solid_split_01` | `split_face` | 两半各 0.5、face_count 7、共享边、开放一致（新面已入 shell） |
| `face_edit.solid_split_join_01` | `join_faces` | 往返面积 1.0、face_count 6、开放一致 |

corpus runner（`tests/corpus/runners/corpus_lib.rs`）为 `trim_face`/`untrim_face`/
`add_hole`/`add_circle_hole`/`split_face`/`join_faces` 增加统一的
`face_edit_topology_metrics`：**硬校验 `validate()`**，并输出
`valid` / `closed` / `solid` / `shells_closed` / `flags_match_shells` /
`naked_edges` / `face_count`。`explode` 增加 `all_valid` / `all_open`。
既有算例未引用这些新指标，不受影响。

## 5. 验证命令与结果

```sh
export PATH="$HOME/.cargo/bin:$PATH"

cargo test -p geom-ops
# 全部通过（新增 solid_face_edit 15 个）

cargo test -p geom-adv --test corpus_fast
# ok（fast 子集，含新增 5 个实体面算例）

cargo clippy -p geom-ops --all-targets -- -D warnings
# ok

rustfmt --check --edition 2021 \
  tests/corpus/runners/corpus_lib.rs \
  crates/geom-ops/src/face.rs \
  crates/geom-ops/src/construct.rs \
  crates/geom-ops/tests/solid_face_edit.rs
# ok
```

> 说明：共享工作区里同时有并行的 K5（geom-mesh）改动。F2 只改
> `geom-ops` + corpus 测试/文档；corpus runner 的 clippy 用
> `cargo clippy -p geom-adv --test corpus_fast --no-deps -- -D warnings`
> 校验，避免把并行任务的 WIP 代码卷进本次检查。

## 6. 限制与非目标

- **不重新缝合**：trim/split/join/hole 后的开放结果是当前算子的真实能力边界，
  本次只保证拓扑自洽；把编辑后的边界重新缝合回实体是后续算子。
- **没有公开的 delete-face API**：`remove_face` 是 `join_faces` 内部函数，它
  已同步收缩 `shells` 与面属性表；本次重建 shell 会在此基础上再校验一致。
  若将来新增公开删面 API，应复用同一 `synchronize_face_edit_topology`。
- **加孔 ≠ 通孔**：`add_hole` 只在目标面加内环，不生成孔壁，因此结果按
  B-rep 语义是开放的（孔边界只有一张面使用）。需要通孔应使用布尔差。
- **untrim 无历史**：沿用既有语义，用自然域矩形重建（对旋转过的平面基，
  自然域是外环包围盒，面积可能大于实际面片）；有 trim 历史时精确恢复原环。
- **explode**：语义上就是每面一个独立单面 Brep，显式 `closed=false` /
  `solid=false`，已在文档与测试中固定。
- 本次 F2 的代码改动只涉及 `geom-ops` + corpus runner/算例 + 文档；工作区里
  `geom-mesh` 的改动来自并行的 K5 任务，不属于 F2。未 commit / push。
