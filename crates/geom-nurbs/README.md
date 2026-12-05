# geom-nurbs

自研 NURBS 曲线/曲面求值与微分基础库（M2-A）。

## 内容

| 模块 | 能力 |
|---|---|
| `basis` | find span、B-spline 基函数、基函数 0..k 阶导数（de Boor A2.2/A2.3） |
| `curve` | de Boor 求值、1/2 阶导数（有理商法则）、domain/周期、自适应 Gauss 弧长、最近点（采样+Newton）、自适应折线化（弦高/角度） |
| `surface` | NURBS 曲面求值、u/v 偏导、法向、自适应 Gauss 面积、周期处理；解析曲面（plane/cylinder/cone/sphere/torus/revolution/extrusion）的同一套参数化 |
| `knot` | Boehm 结点插入、曲线分裂（有理曲线在齐次空间做） |
| `intersect` | 曲线-曲线求交（折线区间 + 2×2 Newton，报告残差；P1） |

## 有理控制点

`geom_core::NurbsCurve/NurbsSurface` 的 `control_points` 是**欧氏坐标**，权重在
`weights`。本 crate 内部升到齐次坐标 `(w*x,w*y,w*z,w)` 求值/求导，再按商法则
还原；不要在这里再乘一次 `w`（3dm sidecar 的齐次口径已在 `geom_core::io::three_dm`
导入时除回）。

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

## 限制

- 求交只保证横截相交；相切/重合交线不保证完整枚举（M2-B 换 Bezier clipping/细分）；
- 面积只对参数矩形积分，裁剪区域由 `geom-mesh` 负责；
- `cone` 参数化沿用 OpenNURBS `(u,v)` 约定，尚未用真实 3dm 数据对拍。

## 许可

MIT OR Apache-2.0。
