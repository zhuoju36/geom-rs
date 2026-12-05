# geom-nurbs

自研 NURBS 曲线/曲面求值、微分与求交基础库（M2-A 求值，M4.0 曲线-曲面求交，
M4.3 增加解析曲面-曲面求交）。

## 内容

| 模块 | 能力 |
|---|---|
| `basis` | find span、B-spline 基函数、基函数 0..k 阶导数（de Boor A2.2/A2.3） |
| `curve` | de Boor 求值、1/2 阶导数（有理商法则）、domain/周期、自适应 Gauss 弧长、最近点（采样+Newton）、自适应折线化（弦高/角度）；`evaluate_any`/`tangent_any`/`to_nurbs` 统一 Line/Arc/Polyline/Nurbs |
| `surface` | NURBS 曲面求值、u/v 偏导、法向、自适应 Gauss 面积、周期处理；解析曲面（plane/cylinder/cone/sphere/torus/revolution/extrusion）的同一套参数化 |
| `knot` | Boehm 结点插入、曲线分裂（有理曲线在齐次空间做） |
| `intersect` | 曲线-曲线求交（折线区间 + 2×2 Newton，报告残差；P1） |
| `curve_surface` | 曲线-曲面求交（M4.0）：自适应折线 + 曲面 u/v 网格/BVH 粗筛 → 3×3 Newton/LM 精化 → 去重/相切判定；返回残差、切向、法向、`transverse` 与 warning |
| `surface_surface` | 曲面-曲面求交（M4.3，解析优先）：plane-plane/cylinder/cone/sphere/torus、sphere-sphere、cylinder-cylinder；输出参数化点列（每点带两张曲面的 `u/v`）、闭环/开链、`max_distance`/`tangent_error`/`approximate` 与 warning；NURBS/一般曲面显式 `unsupported` |

## 有理控制点

`geom_core::NurbsCurve/NurbsSurface` 的 `control_points` 是**欧氏坐标**，权重在
`weights`。本 crate 内部升到齐次坐标 `(w*x,w*y,w*z,w)` 求值/求导，再按商法则
还原；不要在这里再乘一次 `w`（3dm sidecar 的齐次口径已在 `geom_core::io::three_dm`
导入时除回）。求值/偏导只展开当前 span 的 `(p+1)`（曲面 `(p+1)×(q+1)`）个控制点，
不随整条曲线/整张曲面的控制点数线性分配。

## 曲线-曲面求交

```rust
use geom_nurbs::{intersect_curve_surface, IntersectOptions};

let hits = intersect_curve_surface(&curve, &surface, &IntersectOptions::default())?;
for hit in hits {
    // hit.t / hit.u / hit.v / hit.point / hit.residual / hit.transverse
}
```

- 输入：`Curve`（Line/Arc/Polyline/Nurbs）与 `Surface`（NURBS + 全部解析曲面）；
- 粗筛：曲线自适应折线；曲面在参数域切 `(u,v)` 网格，单元 AABB 由 5×5 采样 +
  一阶导保守扩张，单元建 BVH；平面走折线段与平面符号距离过零/近零的解析候选；
- 精化：`F(t,u,v) = C(t) - S(u,v) = 0`，雅可比 `[C', -S_u, -S_v]`，带主元 3×3
  Newton，近奇异时退化为 Levenberg–Marquardt；
- 相切/奇异：3D Newton 无法沿零空间移动，对残差接近的可疑候选再做「点到曲面
  距离」1D 极小化；最小距离 ≤ 容差才接受，并标 `transverse=false`；
- 重合（曲线整体落在曲面上）不返回离散点，给 warning；未收敛候选跳过并计入 warning，
  不伪造交点。

诊断信息用 `intersect_curve_surface_report`（`hits`/`warnings`/`candidates`）。


## 曲面-曲面求交（M4.3，解析优先）

```rust
use geom_nurbs::{intersect_surface_surface, SsOptions};

let result = intersect_surface_surface(&first, &second, &SsOptions::default());
if !result.supported {
    // 交给上层回退 OCCT（M5 再做 NURBS S-S）
}
for curve in &result.curves {
    // curve.kind / closed / bounded / approximate / analytic
    // curve.points: 每点 { point, u1, v1, u2, v2, distance }
    // curve.max_distance（≤ tolerance，默认 1e-8）、curve.tangent_error、
    // curve.surface_normal_angle、curve.length
}
```

| 组合 | 结果 | 类型/闭式 |
|---|---|---|
| plane-plane | 直线 / 平行无交 / 重合 warning | 闭式 |
| plane-cylinder | 圆（⊥轴）/ 椭圆（斜截）/ 2 条母线（平行轴）/ 相切 1 条母线 | 闭式 |
| plane-cone | 圆/椭圆（闭式采样）；过顶点 → 2 条母线；双曲线/抛物线 → 截断 + `unbounded` warning | 采样 |
| plane-sphere | 圆（含大圆）/ 相切点 warning | 闭式 |
| plane-torus | v 的闭式解按 u 追踪（0/1/2 支），四次曲线 | 采样 |
| sphere-sphere | 圆 / 相切点 / 同心 warning | 闭式 |
| cylinder-cylinder 同轴 | 异半径无交；同半径 → 重合 warning | 闭式 |
| cylinder-cylinder 平行异轴 | 0/1/2 条母线（相切 1 条） | 闭式 |
| cylinder-cylinder 相交轴 | v 的二次方程解 + 分支追踪，`approximate=true` | 采样 |
| 其它（NURBS/旋转/拉伸/一般解析对） | `supported=false` + `unsupported` warning | M5 |

约定与精度：

- 参数化与 `evaluate_surface` 完全一致；每个采样点重新求值两张曲面，
  `max_distance` 是本机实测的 `|S1−S2|`（解析曲线 ~1e-15，默认容差 1e-8）；
- 闭曲线 `closed=true` 且点列不重复首点（长度包含闭合弦）；无界直线
  `bounded=false`，点列只是代表段；
- 相切/重合/平行不会伪造曲线：只给前缀稳定的 warning
  （`tangent`/`tangential`/`coincident`/`parallel`/`unbounded`/`approximate`/
  `unsupported`/`invalid-surface`）；
- `approximate=true` 表示“拓扑靠参数采样/分支追踪、几何没有闭式描述”，
  采样点仍满足 `max_distance ≤ tolerance`；
- plane-cone 的无界分支按 `SsOptions::max_extent` 截断并明确 warning。

测试见 `tests/surface_surface.rs`（25 个）：平面-平面、平面-圆柱（圆/椭圆/母线/
相切/无交）、平面-球、球-球、平面-圆锥（圆/母线/双曲线截断）、平面-圆环
（两圆/相切单圆/偏移两圆）、圆柱-圆柱（同轴/平行/相交轴）、支持矩阵、
NURBS 显式 `unsupported`、长度/半径/参数对拍、交换顺序一致性。

## 测试与精度

```sh
cargo test -p geom-nurbs
```

`tests/numeric.rs`（25 个数值测试）覆盖：

- 有理圆 vs cos/sin：< 1e-12；半径误差 < 1e-12；
- 弧长 vs `2πr`：< 1e-12；球/圆柱/圆环/有理圆柱面面积 vs 解析：相对 < 1e-9；
- 导数 vs 中心差商：一阶 < 5e-8、二阶 < 1e-6（h=1e-4）；
- 曲线求交残差：< 1e-9（直线-直线、直线-圆、圆-圆）；
- 分裂/结点插入前后逐点误差 < 1e-11。

`tests/curve_surface.rs`（20 个测试）覆盖：

- 直线-平面（斜交/平行/共面/端点）、直线-圆柱/球/圆环、圆弧-圆柱；
- 圆锥、旋转曲面、拉伸曲面；
- NURBS 曲线-NURBS 曲面（已知参数构造）、有理 NURBS 圆柱面；
- 平面相切（抛物线切平面）、球切线（1 个非横截交点）；
- 精度：解析交点残差实测 0，参数误差 < 1e-8；
- 错误路径（非法曲线/曲面/选项）与 1.5k 候选 BVH 性能基准。

## 限制

- 曲线-曲面求交只枚举**离散横截/相切点**；曲线整体落在曲面上（重合）只给
  warning，不给出连续交线；部分重合、极端相切（距离略大于容差）跳过；
- 相切点参数精度受残差平方根限制（例如 `z = 4(t-1/2)^2` 的切点，残差 2e-16
  对应参数误差 ~7e-9）；
- 曲线-曲线求交只保证横截相交（M2-B 换 Bezier clipping/细分）；
- 面积只对参数矩形积分，裁剪区域由 `geom-mesh` 负责；
- `cone` 参数化沿用 OpenNURBS `(u,v)` 约定，尚未用真实 3dm 数据对拍。

## 许可

MIT OR Apache-2.0。
