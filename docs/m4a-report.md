# M4.0 报告：曲线-曲面求交（C-S）+ 曲线编辑基础

日期：2026-12-06  
范围：`geom-nurbs`（曲线-曲面求交 + 任意曲线统一求值/转 NURBS）、
`geom-ops`（曲线 split/trim/join/extend/reverse）  
基线：M2-A `8ba5e07`；未 commit/push。  
边界：**未修改 `geom-mesh` / `geom-core` / C++ sidecar / `bio` UI**。

## 1. 交付内容

### 1.1 geom-nurbs

- 新增 `curve_surface` 模块：
  - `CurveSurfaceHit { t, u, v, point, curve_tangent, surface_normal, transverse, residual, iterations, converged }`
  - `intersect_curve_surface(&Curve, &Surface, &IntersectOptions) -> Result<Vec<CurveSurfaceHit>, IntersectError>`
  - `intersect_curve_surface_report(...) -> Result<IntersectReport, IntersectError>`
    （额外返回 `warnings: Vec<String>`、实际候选数 `candidates`）
  - `IntersectOptions`：`tolerance=1e-9`、`convergence_tolerance=1e-10`、
    `parameter_tolerance=1e-8`、折线弦高、迭代上限、网格分辨率/候选上限、
    横截阈值、相切补偿开关。
- `curve` 模块新增统一入口：`evaluate_any`/`tangent_any`/`any_domain`/`to_nurbs`。
  `to_nurbs` 支持 Line/Polyline→一次 NURBS（闭合折线补闭合点）、Arc→按 ≤90°
  分段的有理二次 NURBS（`P1 = P0 + P'(θ0)·tan(Δ/2)`，权重 `cos(Δ/2)`）。
- 内部性能优化：曲线求值/导数、NURBS 曲面求值/偏导只展开当前 span 的
  `(p+1)` / `(p+1)×(q+1)` 个控制点，不再每次构造整条/整张齐次控制点网格。
  既有 25 个数值测试全部保持通过（面积/导数/求交精度不变）。

### 1.2 geom-ops（由空壳变为曲线编辑基础）

- `split_curve`：Line/Arc/Polyline 保持同类型；NURBS 走结点插入 + 控制点切分
  （有理曲线在齐次空间，几何不变）。
- `trim_curve(curve, start, end, TrimMode::{Keep, Remove})`：Keep 返回 1 段，
  Remove 返回 0/1/2 段；周期曲线允许 `start > end` 跨周期。
- `join_curves(first, second, tolerance)`：G0（端点距离 ≤ tolerance）+ 同次数 +
  clamped 非周期；接点重数 = degree（C0），返回 NURBS；有理曲线用「整体权重
  缩放不改变几何」对齐接点权重。
- `extend_curve(curve, length, CurveEnd::{Start,End}, ExtendMode::{Tangent,Curvature})`：
  切线延伸精确 G1；曲率延伸用端点密切圆采样构造同次数 Bezier 段（端点 G0 精确，
  G1 由首个新增控制点保证，曲率近似；一次曲线退化为切线）。
- `reverse_curve`：只翻转 `reversed` 使用方向标志（几何/参数化不变）。
- 稳定错误码：`split.domain`、`split.degenerate`、`trim.domain`、`trim.empty`、
  `join.gap`、`join.degree`、`join.periodic`、`extend.length`、`extend.curve` 等。

## 2. 算法

### 2.1 曲线-曲面粗筛

1. 曲线自适应折线化（弦高 + 角度），得到 `(t_i, P_i)`。
2. 曲面参数域切 `(u,v)` 网格：
   - 自然域有限的方向直接用结点域/解析域；无界方向从曲线折线点反推：
     cylinder/cone 的轴向坐标 = `dot(P-origin, axis)`，extrusion 的 u 用轮廓
     包围盒投影界，plane 直接投影到 `(x_axis, y_axis)`；
   - 每个单元用 5×5 采样求 AABB，再用一阶导上界做保守扩张
     `margin = step·(max|S_u|·Δu + max|S_v|·Δv)`（2 倍安全系数）；
   - 单元入 BVH（叶 8 个，按最长轴中位数分裂）。
3. 曲线折线段 AABB 查 BVH 得到候选 `(段, 单元)`，初值 `t` 取单元中心点在
   线段上的投影，`(u,v)` 取单元中心。
4. 平面没有曲率，跳过网格：折线段两端到平面的符号距离过零给穿交候选，
   距离近零给相切候选；共面直线由重合检测直接排除。

### 2.2 精化

解 `F(t,u,v) = C(t) - S(u,v) = 0`，雅可比列 `[C'(t), -S_u, -S_v]`：

- 带主元的 3×3 高斯消元做 Newton；矩阵近奇异时退化为
  Levenberg–Marquardt `(JᵀJ + λ·trace/3·I)δ = -JᵀF`，逐步放大 λ；
- 周期方向绕回、非周期方向夹到候选参数范围；
- 收敛条件：残差 ≤ `convergence_tolerance` 且参数相对步长 ≤
  `parameter_tolerance`；最终残差 ≤ `tolerance` 才接受。

### 2.3 相切/奇异

横截相交时 Jacobian 满秩，Newton 二次收敛。相切时 `C'` 落在切平面内，
Jacobi 矩阵秩 2，GN/LM 的步长沿零空间分量为 0（一阶模型无信息），会停在
残差 ~κ·Δ² 的平台。处理：

1. 先正常 3D Newton；
2. 对「残差接近、但仍超限」的候选，在所属折线段上对
   `d(t) = distance(C(t), Surface)` 做粗采样 + 黄金分割极小化（点到曲面
   距离：平面/圆柱/球用解析投影，其余用「粗采样 + 2D Newton」数值投影）；
3. 最小距离 ≤ `tolerance` 才重新尝试 3D Newton；仍不收敛则按非横截接触
   报告（`transverse=false, converged=false`），不伪造。

### 2.4 去重/重合

- 空间容差 `max(10·tolerance, 1e-9·scale)` + 参数容差（周期方向按环距）去重；
  重复命中保留「收敛优先、横截优先、残差更小」者。
- 重合检测：曲线上 17 个采样点到曲面的最小距离全部 ≤
  `max(10·tolerance, 1e-8·scale)` 视为重合，返回空交点 + warning，
  避免把“整条线在平面上”伪造成离散交点。

## 3. 精度（实测）

| 测试 | 断言 | 实测 |
|---|---|---|
| 直线-平面斜交（解析参数 t=0.5,u=0.2,v=0.3） | 残差 < 1e-9、参数误差 < 1e-8 | 残差 0、t/u/v 误差 0 |
| 直线-圆柱 2 交点 | 残差 < 1e-9 | ~1e-16（`line_cylinder_two_hits`） |
| 圆弧-圆柱（θ=π/6、5π/6） | 点误差 < 1e-8 | < 1e-8 |
| 直线-圆环 4 交点 | x 误差 < 1e-7 | 通过 |
| 有理 NURBS 圆柱面 2 交点 | 残差 < 1e-8、v 误差 < 1e-7 | 通过（u=0/2 已知参数） |
| 球切线（1 个非横截点） | 点误差 < 1e-7、`transverse=false` | 通过 |
| 抛物线切平面 | t 误差 < 1e-7、残差 < 1e-9 | t 误差 7.5e-9、残差 2.2e-16、`transverse=false` |
| split/trim 长度和 = 原长 | < 1e-11 | ~1e-16 |
| join 端点误差 | < 1e-9 | 0（精确接点） |
| 曲率延伸端点（270° 圆弧 + 0.2） | 落在密切圆上、误差 < 1e-3 | 1.9e-16 |

说明：相切点的参数精度受残差平方根限制（`z = 4(t-1/2)²` 的切点，残差 2e-16
对应 `Δt ≈ 7e-9`），这是相切本身的病态性，不是 Newton 停止过早。

## 4. 性能（本机，单线程）

典型单对（`tests/curve_surface.rs::performance_typical_single_pairs_under_10ms`，
200 次平均）：

| 场景 | debug | release |
|---|---|---|
| 直线-平面 | ≈0.1 ms | 0.014 ms |
| 直线-圆柱（轴 z） | ≈5.5 ms（单次最优 4.1 ms） | 0.94 ms |
| 直线-球 | ≈1.6 ms（单次最优 1.1 ms） | 0.37 ms |

大量候选（`performance_one_thousand_candidates`：200 段折线穿过 NURBS 双线性
面片，BVH 粗筛 1486 候选、200 交点）：debug 0.82 s，release 100 ms
（≈67 µs/候选；该场景每个候选都要跑 NURBS 曲面求值/偏导，属压力测试）。
解析曲面的候选筛成本主要在网格构建（5×5 采样），平面路径无网格、最快。

## 5. 测试

- `geom-nurbs/tests/curve_surface.rs`：20 个测试（覆盖任务书的直线-平面
  斜交/平行/共面、直线-圆柱/球/圆环、圆弧-圆柱、NURBS-NURBS、相切、端点、
  无交、精度、错误路径、性能）。
- `geom-ops/tests/curve_edit.rs`：21 个测试（split/trim/join/extend/reverse、
  闭合/周期、长度守恒、G0/G1、错误路径）。
- `tests/numeric.rs` 原有 25 个测试保持通过（求值/偏导/面积/曲线求交精度不变）。
- 全仓：`cargo test --workspace` 全绿（41 个新增测试）；
  `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -D warnings` 通过。

## 6. 已知限制

1. **只枚举离散交**：曲线整体落在曲面上（重合）只给 warning；部分重合、
   自交曲面、重合区间不枚举。
2. **相切/奇异**：依赖相切补偿搜索；多个相切点在同一折线段内、或距离略大于
   `tolerance` 的擦边情况可能跳过；相切参数精度受残差平方根限制。
3. **候选参数范围**：解析无界方向（cylinder/cone v、extrusion u、plane u/v）
   由曲线折线点反推 + 弦高/容差余量，属于保守范围；若调用方只关心曲面上
   一段，应先用有界曲面/裁剪参数域。
4. **网格分辨率**：曲面网格是固定分辨率（默认每方向 6，周期×2，上限 1024
   单元）；极大曲面或极端曲率单元靠 AABB 扩张保证不漏，但会增加候选。
5. **join 限制**：要求同次数、clamped、非周期；只保证 G0，不保证接点 G1/C1；
   跨次数需 degree elevation（未实现）。
6. **extend 限制**：曲率延伸只保证端点 G0 与接点 G1，段内曲率为近似；一次
   曲线退化为切线延伸；不做尖角/自交检查。
7. **trim 限制**：Arc 要求 `endAngle > startAngle`；只支持自然参数域；trim
   结果不保留“被裁掉部分”的历史，因此 **untrim 尚未实现**。
8. `cone` 参数化沿用 OpenNURBS `(u,v)` 约定，尚未用真实 3dm 数据对拍。

## 7. 下一步（依赖）

- **untrim 依赖**：需要在编辑模型中同时保存原曲线（或其 NURBS 表示）+
  被保留的参数区间/方向；trim 时写 `TrimRecord { source, kept: [t0,t1] }`，
  untrim 用 knot split 恢复。当前 `geom-ops` 是无状态函数式 API，未引入编辑
  模型，因此 untrim 留到 Brep/边编辑模型（`geom-brep` 或后续 `geom-ops` 状态层）。
- **Brep 集成**：曲线-曲面求交结果可直接支撑 M4.x 的边-面求交/打断
  （把 `t` 映射回边参数、`(u,v)` 映射到 face pcurve），但本里程碑不接
  `bio`/sidecar。
- **稳健性**：相切/重合的完整枚举可换 Bezier clipping / 细分求交；曲面-曲面
  求交（M4.3）可复用本模块的 BVH + Newton 框架。
- **性能**：BVH/网格可在多曲线对同一曲面时复用；相切补偿的距离投影可预计算
  解析投影（cone/torus）以进一步降本。

## 8. 净室与边界声明

- 算法来自公开数学定义（de Boor B-spline、Newton/LM、黄金分割、AABB BVH），
  未读取/复制 OCCT 源码；
- 未修改 `geom-mesh`、`geom-core`、`geom-sidecar`；
- 未接入 `bio` UI，未 commit/push。
