# K2：质量属性（solid_volume / solid_area）与抽壳错误码正确性

日期：2026-12-06  
范围：`geom-ops`（体积/面积） + `geom-adv` 仅 `shell.rs`（错误码边界）  
约束：不改公共函数签名、不改其它 crate、不 commit/push。

## 1. 问题

1. `geom_ops::solid_volume` 只支持 `plane / cylinder / nurbs / revolution /
   extrusion`，对 `sphere / cone / torus` 明确返回 `volume.unsupported`。
   于是 M5.2 的球面角部、解析曲面抽壳等结果无法用内核统一 API 算体积，
   只能在 `geom-adv` 里另写 `solid_volume_analytic` helper。
2. `geom_adv::shell_solid` 在厚度恰好压到偏移边界（单位盒向内 `t=0.5`）时，
   偏移点全部收缩到同一点，`PlanarFace::new` 的去重/面积校验先返回
   `planar.loop`。这是**厚度越界**而不是平面环拓扑错误，错误码族不一致。

## 2. 体积算法

### 2.1 散度定理与分壳累加

对闭合实体，`V = (1/3) ∮ (S − ref)·n dA`。实现：

- **平面面片**：`(1/3)·orientation·(p̂−ref)·n·Area`，`Area` 由
  `surface_edit::face_area` 的 Green 公式给出（内环扣减）；
- **参数曲面面片**：在参数域的分片矩形上做张量 Gauss 积分
  `∬ (S−ref)·(S_u×S_v) du dv / 3`；
- **定向**：`orientation = ±1` 由「UV 环方向」× `Face.reversed` 决定
  （ON_Brep `m_bRev` 语义）。空腔壁的外法向指向空腔，贡献自动为负；
- **多壳**：按 `brep.shells` 分壳（壳表非法时按共享 edge 求连通分量），
  外层壳为正、空腔壳为负，最后 `total.abs()` 只兜底“整体法向朝内”的输入；
- **参考点**：所有面自然域粗采样平均，仅用于减小大坐标消减误差，不参与定号。

### 2.2 参数域

`face_parameter_domain` 的优先级：

1. `FaceAttributes.natural_domain`（显式记录，构造器/布尔/抽壳都会写）；
2. `surface_edit::face_natural_domain`：有限方向取曲面自然域，无界方向
   （圆柱/圆锥 `v`、拉伸 `u`、平面 `u/v`）取外环 UV 包围盒；
3. 两者都失败 → `volume.domain`（不猜域、不伪造体积）。

### 2.3 自适应 Gauss

- 每个参数矩形先算 **8×8** Gauss；由于低阶解析被积函数（球/锥/环/圆柱）
  在 4×4 与 8×8 上已一致到机器精度，满足条件时直接采用 8×8；
- 否则算 **16×16** 细档；两档差超过 `tolerance·(1+|I|)` 时把矩形 4 等分
  递归（`VOLUME_MAX_DEPTH = 5`，子容差 ×0.25）；
- NURBS 在 `knots_u/knots_v` 处分片，旋转/拉伸在轮廓曲线结点/折线处分片，
  不跨折角积分；
- 极点/退化参数处 `S_u×S_v=0` 的节点贡献为 0（球极点、圆锥顶点）。

### 2.4 支持矩阵

| 曲面 | 体积 | 面积 |
| --- | --- | --- |
| `plane` | Green 面积精确 | Green 面积精确（含内环） |
| `cylinder` | 参数 Gauss | 解析 `R·Area_uv`（原有） / 接缝环兜底 |
| `cone` | 参数 Gauss | UV 环数值 / 接缝环解析 |
| `sphere` | 参数 Gauss | UV 环数值 / 接缝环解析 |
| `torus` | 参数 Gauss | UV 环数值 / 接缝环解析 |
| `nurbs` | 按结点分片 Gauss | 自适应矩形/三角形数值（原有） |
| `revolution` | 按轮廓结点分片 Gauss | 自适应数值（原有） |
| `extrusion` | 按轮廓结点分片 Gauss | 自适应数值（原有） |

`Surface` 目前所有变体都已支持，`volume.unsupported` 不再用于任何现存曲面。
未来新增变体在 `match` 中必须显式补分支（不再有 wildcard 兜底）。

## 3. 面积算法

`solid_area` 仍以 `face_area` 为主：平面/圆柱 Green 积分，其余曲面按 UV 环
做自适应张量 Gauss / 三角形 Gauss（含内环扣减）。

补充一层**接缝环兜底**：整圆柱/半球/圆环在 Brep 里经常只用一条闭合接缝边
表示整块参数矩形，UV 环面积退化为 0，`face_area` 只能给 0 或报
`area.degenerate`。这类面有显式自然域，直接用解析公式在矩形上积分：

- 圆柱：`A = R·Δu·Δv`；
- 球：`A = r²·Δu·(sin v₁ − sin v₀)`；
- 圆锥：`A = Δu·tanα/cosα·∫|v| dv`（`v` 可取负，取绝对值）；
- 圆环：`A = Δu·r·(R·Δv + r(sin v₁ − sin v₀))`，仅当 `R ≥ r`。

兜底只对 `cylinder/cone/sphere/torus` 且**有显式自然域**的面生效；平面、
NURBS、旋转、拉伸不兜底，避免把裁剪区域误当整块曲面而虚增面积。

## 4. 精度与回归

新增 `crates/geom-ops/tests/analytic_quality.rs`（13 个测试），fixture 均为
手工构造的闭合 Brep（解析曲面 + 平面端盖，显式自然域，通过
`Brep::validate`）：

| 测试 | 期望 | 实测（阈值） |
| --- | --- | --- |
| 球半径 1.5 | `V=4/3πr³`, `A=4πr²` | < 1e-9 |
| 接缝环球（2D/3D 赤道接缝两种形态） | 同上 | < 1e-9 |
| 圆锥 r=1.25,h=3 | `V=πr²h/3`, `A=πrL+πr²` | < 1e-9 |
| 圆环 R=2.5,r=0.6 | `V=2π²Rr²`, `A=4π²Rr` | < 1e-9 |
| 解析圆柱 r=1.1,h=2.2 | `V=πr²h`, `A=2πrh+2πr²` | < 1e-9 |
| 空心圆柱 R=1.4,r=0.7,h=2 | `V=π(R²−r²)h` + 对应面积 | < 1e-9 |
| 带孔盒 4×3×2，孔 r=0.5 | 盒体积 − 孔体积 / 面积相应扣减 | < 1e-9 |
| 多壳 10³ 盒 + 2³ 空腔 | `V=992`, `A=624` | < 1e-9 |
| 凹 L 拉伸（面积 5、周长 12、高 2） | `V=10`, `A=34` | < 1e-9 |
| `Face.reversed` × 环方向同时取反的球 | 体积不变 | < 1e-9 |

**M5.2 交叉对拍**：测试内复刻 `geom_adv::solid_volume_analytic` 的口径
（固定 8×8、记录自然域矩形、`Face.reversed`×外环符号）。`geom-adv` 依赖
`geom-ops`，不能反向作为 dev-dependency，因此这里是同算法口径的参考实现；
真正的跨 crate 对拍由 `geom-adv` 自身测试覆盖。

对拍结果：

- 球、接缝球、圆锥、圆柱、空心圆柱、带孔盒：相对误差 ≤ 1e-10；
- **整圈圆环**：M5.2 固定 8×8 的相对误差约 **1.2e-6**。原因是圆环被积函数
  含完整 2π 周期的 `cos²v`，固定 8 点 Gauss 无法压到 1e-9；统一 API 用
  8×8→16×16 自适应，几何值仍 < 1e-9。测试 `torus_analytic_value_beats_fixed_gauss_reference`
  同时锁定“解析值 < 1e-9”和“固定 8×8 有 ~1e-6 偏差”这两个事实，文档记录为
  M5.2 helper 的已知局限，而不是把误差藏进容差。

## 5. 错误码

| 错误码 | 触发条件 |
| --- | --- |
| `volume.tolerance` | 容差非有限/非正 |
| `volume.open` | `flags.closed=false` 或存在开放 shell |
| `volume.empty` | 闭合实体没有面 |
| `volume.naked-edge` | edge 使用次数 ≠ 2 |
| `volume.reference` | 所有面都取不到有限参数域，无法采样参考点 |
| `volume.domain` | 面没有记录域，且曲面域无界、外环包围盒也不可用 |
| `volume.orientation` | 平面面的 UV 环面积退化/相互抵消（拓扑错误） |
| `volume.non-finite` | 分壳/总积分非有限 |
| `area.degenerate` | `face_area` 无法从 UV 环得到有效面积，且该面没有解析兜底 |
| `shell.thickness` | 抽壳厚度非零有限检查、过大/反转、**偏移边界退化** |

非平面闭合面片的 UV 接缝环面积为 0 时，`face_orientation_sign` 退回到
`Face.reversed`（与 M5.2 同口径）；平面面片不接受该兜底，仍显式报
`volume.orientation`。这保留了既有“退化平面环必须失败”的回归契约。

## 6. 抽壳错误码修复（`geom-adv/src/shell.rs`）

在偏移点求交之后、构造偏移面之前增加面积检查：

```rust
let offset_area = planar_polygon_area(&offset_polygon, &face.plane);
if offset_area <= (tolerance * tolerance).max(1e-24) {
    return Err(AdvError::new("shell.thickness", ...));
}
```

- 单位盒 `t=0.5`：所有偏移点收缩到中心，面积 0 → `shell.thickness`；
- 开口抽壳 `t=0.5, open_faces=[0]`：同样先报 `shell.thickness`；
- `t=0.49` 仍成功（内腔 `[0.49,0.51]³`，体积 `1−0.02³` 不变）；
- `t=0.51` 仍由既有的偏移半空间检查报 `shell.thickness`；
- 成功路径的几何完全不变（检查只在原本必然失败的面片上触发）。

回归：`shell::tests::thickness_boundary_rejects_degenerate_or_inverted_cavity`
（已从旧的 `planar.loop` 断言更新为 `shell.thickness`）。

## 7. 限制

- 参数曲面体积按**自然域矩形**积分；要求一张面片在自己的自然域矩形内
  被完整覆盖（构造器/布尔/抽壳/导入的解析面片满足）。带孔/斜切裁剪的
  面片仍按矩形积分，属于既有 M4.2 口径，不在 K2 范围内；
- `NURBS/revolution/extrusion` 的面积仍走 UV 环自适应；只有解析曲面有
  接缝环解析兜底；
- 球面参数化固定为世界 Z 轴（与 `geom-nurbs` 一致），因此球面积公式只对
  `v∈[−π/2,π/2]` 有效，超出直接拒绝；
- 圆环面积解析兜底要求 `R ≥ r`（环线不穿轴），否则退回 `face_area`；
- 抽壳仍只支持凸平面体（原 M4.4 限制），K2 只改错误码边界。

## 8. 验证命令

```bash
cargo test -p geom-ops
cargo test -p geom-adv --lib shell::tests
cargo test -p geom-adv --test blend_shell
cargo clippy -p geom-ops --all-targets -- -D warnings
rustfmt --edition 2021 --check \
  crates/geom-ops/src/construct.rs \
  crates/geom-ops/tests/construct_volume_branches.rs \
  crates/geom-ops/tests/analytic_quality.rs \
  crates/geom-adv/src/shell.rs
```

`geom-ops` 全部测试（新增 13 个解析质量属性测试 + 1 个 `volume.domain`
回归）通过；M4.5/M5 既有体积/面积测试无回归。
