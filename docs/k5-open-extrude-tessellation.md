# K5：开放轮廓 `extrude_surface`（半圆弧）三角化面积修复

对应残留：`docs/k3-construct-tessellation.md` §8 / `tests/corpus/findings.md` F1
的“开放轮廓 extrude_surface 走通用耳切路径，面积 +5%”一条。

结论：**不是周期接缝问题**（开放半圆弧拉伸面的四条边界是四条不同拓扑边，
没有共用边，`seam_quad` 本来就不该命中）。根因是**参数域矩形上的耳切扇形**
在曲面弯曲方向生成了跨越整条弧长的长对角线；自适应细分按“边中点弦高”判定
收敛，但扇形拓扑下这些跨弧长三角形不再保证面积守恒，细分到 8 级仍有 +5.2%
的面积系统偏差。修复在 `geom-mesh`：给“非周期四边面”增加规则网格提取
（四条边界轨迹张量网格），边界逐点用规范 3D 采样，内部按曲面求值。

## 1. 复现（修复前）

```sh
export PATH="$HOME/.cargo/bin:$PATH"
cargo run -p geom-adv --example corpus_runner -- --case tessellation.extrude_open_arc_01
```

输入：`extrude_surface(半圆弧 r=1, start 0 → end π, vector (0,0,2))`，
deflection=0.01 / angle=0.35 / max_triangles=1e6。解析面积 = 弧长 π × 高 2 = 2π。

| 指标 | 修复前 | 期望 |
|---|---|---|
| 三角化面积 | **6.610447253**（+5.209%） | 2π = 6.283185307 |
| 三角形数 | **17,294** | 10³ 量级 |
| 基础三角形 / refinement | 512 / 8 | — |
| 顶点 / 边界边 | 8,905 / 514 | — |
| `complete` / 跳过面 | true / 0 | true |
| 相对误差 | 5.21e-2 | < 1e-3 |

对照：同源闭合圆轮廓 `extrude_surface`（走 K3 接缝网格）修复前后都是
12.566292 / 1,024 三角、相对误差 6.3e-6，本次未改变。

## 2. 根因

### 2.1 construct 的拓扑：四条不同边界，参数域是矩形

`extrude_surface`（开放 profile）生成单张 `Surface::Extrusion` 面、单 outer 环、
4 条 trim：

- trim0：u=0 的 profile（半圆弧），v 0→π；
- trim1：v=π 的纵向直边，u 0→1；
- trim2：u=1 的平移 profile（半圆弧），v π→0；
- trim3：v=0 的纵向直边，u 1→0。

对边是**不同**的拓扑边（两条平移圆弧、两条不同直边），所以
`seam_quad`（要求一对对边共用同一条边）不会命中，落到通用耳切路径。
参数域仍然是 `u∈[0,1] × v∈[0,π]` 的矩形。

### 2.2 耳切扇形 + 跨弧长对角线

边界面积收敛（`refine_edge_samples_for_area`）把两条半圆弧各加密到 513 个
采样点（`build_edge_samples` 的 17 点 → 面积目标 2e-5 触发 4 轮二分），
参数域外环变成 514 点多边形。`ear_clip` 对凸矩形按扇形切分，得到 **512 个
基础三角形**，它们全部共享一个角点、并跨越整条 u 方向与一大段 v 弧长。

半圆弧拉伸面是直纹面：沿 u 是直线，沿 v 是圆弧。单个跨弧长三角形的三个
顶点都在曲面上，但它的平面在弯曲方向上可以“探出”曲面之外（例如两个弧
端点 + 一个平移端点组成的三角形），三角化面积可以**大于**真实曲面面积；
这类误差不随“边中点弦高 ≤ deflection”线性收敛。

### 2.3 为什么自适应细分停在 8 级

`FaceRefinement` 按最长边二分，评分取“三条边中点的曲面点 vs 弦中点”的
最大弦高。耳切扇形里最长的是角点→远端边界点的跨弧长对角线；二分这些边
确实在细化，但：

- 所有基础三角形都粘在同一个角点上，扇形本身不会变成各向同性网格；
- 弦高 ≤ deflection（0.01）时评分 ≤1 就停止，而面积是二阶量，在跨弧长
  三角形上仍残留 10⁻² 量级误差；
- 结果就是 17,294 个三角形、refinement=8 仍 +5.2%。

所以修复方向不是“把误差准则调松/删三角形”，而是**换掉基础三角化**：
让网格单元沿边界采样、不跨弧长对角线。

## 3. 修复（`geom-mesh/src/trim.rs`）

在 `extract_face` 里、`seam_quad` 之后增加一条“非周期四边面”路径：

1. **拓扑识别** `open_quad`：单 outer 环 + 4 条 trim + 四条**不同**的拓扑边。
   对边共享同一条边的周期接缝仍先由 `seam_quad` 处理，互不影响。

2. **轨迹检测** `extract_quad_face`：对四条 trim 分别用
   `sample_trim_from_edge` 取规范采样，用 `uv_track` 判轴：
   - 0/2 两条 s 边沿同一参数轴变化，1/3 两条 t 边沿正交轴变化；
   - 两条 s 边的参数值序列必须**逐点相同**，两条 t 边同理；对角、斜边、
     对边采样不匹配（例如方-圆放样）都返回 `None`，回退原耳切路径；
   - 四条边分别落在参数域两端，四角 3D 点成对重合（与接缝路径同口径校验）。

3. **张量网格**：`s` 采样列 × `t` 采样行建规则网格（每个格子 2 个三角形）。
   - 四条边界顶点直接用拓扑边的规范 3D 采样，与相邻面逐点一致；
   - 内部顶点按 `evaluate_surface` 求值（不是弦中点，不离开曲面）；
   - 单元对角线只跨一个 s 步长，其弦高不超过边界采样自身的弦高（面积收敛
     已经把它压到 2e-5 目标），不再出现跨整条弧长的长对角线；
   - `boundary_locked = true`：边界点锁定，内部只按弦高自适应细分（与 K3
     接缝网格同一约定）；面朝向仍用 `loop_uv_orientation × Face.reversed`。

4. 不改变 `seam_quad`/`extract_seam_face` 的闭合实体/接缝路径；不降低任何
   误差准则；没有删除或跳过三角形；`geom-ops`/`geom-core` 未改。

## 4. 修复后数字

同一 deflection=0.01 / angle=0.35 / max_triangles=1e6：

| 对象 | 解析/参考面积 | 三角化面积 | 相对误差 | 三角形 | refinement | 边界边 | 状态 |
|---|---|---|---|---|---|---|---|
| `extrude_surface` 半圆弧 r=1,h=2 | 6.283185307 | **6.283175451** | **1.57e-6** | **1,024** | 0 | 1,026 | 非空、无翻面/退化/非流形 |
| 四分之一圆弧 r=2,h=3 | 9.424777961 | 9.424763176 | 1.57e-6 | 512 | 0 | 514 | 同上 |
| 半椭圆 a=2,b=1,h=2 | 9.688448221（曲面数值积分） | 9.688430029 | 1.88e-6 | 924 | 0 | 926 | 同上 |
| 开放 L 折线（长 2）× 高 3 | 6 | 6.000000000 | 0 | 4 | 0 | 6 | 同上 |
| 开放 NURBS 曲线 × 高 1.5 | 3.443380724（曲面数值积分） | 3.443375329 | 1.57e-6 | 512 | 0 | 514 | 同上 |
| 对照：闭合圆 extrude_surface h=2（K3 接缝路径） | 12.566370614 | 12.566291761 | 6.28e-6 | 1,024 | 0 | 1,024 | 未改变 |

修复前/后对比（目标算例）：

| 指标 | 修复前 | 修复后 |
|---|---|---|
| 面积 | 6.610447253（+5.209%） | 6.283175451（−1.57e-6） |
| 三角形 | 17,294 | 1,024 |
| 基础三角形 | 512 | 1,024 |
| refinement | 8 | 0 |
| 顶点 | 8,905 | 1,026 |
| 边界边 | 514 | 1,026 |

上表 1,026 条边界边 = 两条半圆弧各 512 段 + 两条纵向直边各 1 段；单面开放
曲面，网格非空、无翻面/退化/非流形，边界完整。

## 5. 回归与验证

新增/修改：

- `crates/geom-mesh/tests/construct_tessellation.rs`：
  `extrude_surface_open_arc_area_and_boundary`（面积 <1e-3、三角形 <10⁴、
  非空、边界存在、无翻面/退化/非流形）；
- 语料 `tests/corpus/cases/tessellation/extrude_open_arc_01.json`（`fast` 标签，
  解析面积 2π，相对容差 1e-3）；
- `crates/geom-mesh/src/trim/tests.rs`：平面四边面现在走规则网格，
  `boundary_locked` 断言同步更新；
- `crates/geom-mesh/tests/corpus5.rs`：真实 3dm Brep 2 的 face[1]（pcurve 修复
  后是矩形四边面）三角数从 130 降到 52，面积/体积仍在原 1e-5/1e-4 锁定内，
  三角数区间放宽为防失控（不锁定具体三角化方式）。

执行结果：

```text
cargo test -p geom-mesh -p geom-ops -p geom-core                    全绿（30 个测试目标）
cargo test --workspace                                              全绿
cargo run -p geom-adv --example corpus_runner -- --feature tessellation
  corpus fast: 11 例 pass 11 / fail 0 / error 0 / na 0
cargo run -p geom-adv --example corpus_runner -- --mode full --feature tessellation
  corpus full: 13 例 pass 13 / fail 0 / error 0 / na 0
cargo test -p geom-adv --test corpus_fast                           通过
cargo fmt -p geom-mesh -- --check                                   通过
cargo clippy -p geom-core -p geom-mesh -p geom-ops --all-targets    无警告
```

## 6. 已知限制 / 后续

- 规则网格只在“对边采样一一对应”时启用；对边采样数/参数值不匹配（例如
  方-圆放样、任意裁剪的四边面）仍回退耳切，行为与修复前一致。若要覆盖这些
  形状，需要在保持共享边规范采样的前提下做跨边重采样 + T 型接缝处理。
- 横向（t）方向只取两条边界的规范采样；若该方向曲面弯曲但边界本身采样很
  少，基础网格面积可能略粗，仍由内部自适应细分收敛（边界锁定，内部可细分）。
- 闭合实体/周期接缝路径（K3）未改动，所有既有数字保持不变。
