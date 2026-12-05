# geom-nurbs

自研 NURBS 曲线/曲面求值、微分与求交基础库（M2-A 求值，M4.0 增加曲线-曲面求交）。

## 内容

| 模块 | 能力 |
|---|---|
| `basis` | find span、B-spline 基函数、基函数 0..k 阶导数（de Boor A2.2/A2.3） |
| `curve` | de Boor 求值、1/2 阶导数（有理商法则）、domain/周期、自适应 Gauss 弧长、最近点（采样+Newton）、自适应折线化（弦高/角度）；`evaluate_any`/`tangent_any`/`to_nurbs` 统一 Line/Arc/Polyline/Nurbs |
| `surface` | NURBS 曲面求值、u/v 偏导、法向、自适应 Gauss 面积、周期处理；解析曲面（plane/cylinder/cone/sphere/torus/revolution/extrusion）的同一套参数化 |
| `knot` | Boehm 结点插入、曲线分裂（有理曲线在齐次空间做） |
| `intersect` | 曲线-曲线求交（折线区间 + 2×2 Newton，报告残差；P1） |
| `curve_surface` | 曲线-曲面求交（M4.0）：自适应折线 + 曲面 u/v 网格/BVH 粗筛 → 3×3 Newton/LM 精化 → 去重/相切判定；返回残差、切向、法向、`transverse` 与 warning |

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
