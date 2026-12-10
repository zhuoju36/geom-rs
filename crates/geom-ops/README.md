# geom-ops

基础几何编辑算子。

## 职责

变换、控制点/节点/权重编辑、trim/延伸/join/split/explode、基础 2D 曲线偏移、
拉伸/旋转/loft 构造与封盖实体、子对象选择、不可变编辑模型。

## 快速示例

```rust
use geom_core::{Curve, Point3, PolylineCurve, Vec3};
use geom_ops::{extrude_solid, naked_edges, solid_area, solid_volume};

let rect = Curve::Polyline(PolylineCurve {
    reversed: false,
    points: vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(2.0, 3.0, 0.0),
        Point3::new(0.0, 3.0, 0.0),
    ],
    closed: true,
});
let solid = extrude_solid(&rect, Vec3::new(0.0, 0.0, 4.0)).unwrap();
assert!(naked_edges(&solid).is_empty());
assert!((solid_volume(&solid, 1e-6).unwrap() - 24.0).abs() < 1e-6);
assert!((solid_area(&solid, 1e-6).unwrap() - 52.0).abs() < 1e-6);
```

## P4 状态：射线 × 曲面（已实现）

不依赖 B-Rep，直接对 [`geom_core::Surface`] 求交：

| API | 行为 |
|---|---|
| `ray_surface(surface, origin, direction, &RaySurfaceOptions)` | 最近命中；无交 `Ok(None)`，零/非有限方向 `Err(RaySurfaceError::DegenerateRay)` |
| `ray_surface_all(...)` | 全部命中，按 `distance` 升序（同距离去重） |
| `RaySurfaceHit` | `point / distance / u / v / normal / analytic`；`distance` 沿**归一化方向**、`>= 0`（起点在曲面上时为 0） |
| `RaySurfaceOptions` | `max_distance: Option<f64>`（解析面无界，靠它截断）、`deflection`（数值路径弦高，默认 `1e-3`） |

**路径与 `analytic` 判定**：

- `plane / cylinder / cone / sphere / torus` → 解析闭式，`analytic = true`；
  torus 用隐式四次多项式（实根隔离 + 二分 + Newton 抛光），目标精度 `≤ 1e-9`；
- `nurbs / revolution / extrusion` → patch AABB BVH 粗筛 + 按 `deflection` 自适应
  三角化给初值 + 3×3 Newton 精化，`analytic = false`；NURBS 的 patch 来自
  `geom-nurbs` 的精确 Bezier 分解（控制点凸包 AABB），旋转/拉伸按自然参数域
  切网格。Newton 失败（相切/奇异）时保留三角形兜底命中，误差上界为 `deflection`；
- 有限参数域按自然域裁剪；无界解析面只受 `max_distance` 限制；无界拉伸面的
  数值搜索窗口由“曲面参考盒 ∪ 射线搜索段”反推，窗口外远处命中不枚举。

详细的精度/限制与实测数字见 `crates/geom-ops/tests/ray_surface.rs`（19 个测试）。
主入口 `raycast_brep` 的既有 B-Rep 语义不变（仍优先只对 `Surface::Plane` 走解析）。

## M6.1 状态：一般曲面编辑（已实现）

| API | 行为 |
|---|---|
| `offset_surface(surface, distance, &SurfaceOffsetOptions)` / `offset_surface_default` / `offset_surface_report` | 沿曲面法向偏移（正/负）：plane/cylinder/cone/sphere/torus 解析保型（球/柱半径、环管半径、锥顶点与 v 平移）；NURBS/旋转/拉伸采样 + 张量积 B 样条拟合，报告 `max_error`/`is_approximate`；折叠/半径不足/无界域/零距离显式错误；输出单面开放 Brep |
| `project_curve_to_surface_along(curve, surface, direction, &AlongProjectionOptions)` | 沿方向投影：解析曲面闭式二次求根，圆环/NURBS/旋转/拉伸用参数三角化 + 3×3 Newton；返回 UV 曲线/点、有符号距离、残差；无交/相切/多解/平行/重合显式 |
| `cap_boundaries`（扩展） | 非平面开口若为周期解析曲面（球面/旋转面）补片，生成曲面盖并复用边界 edge；封盖前清理退化极点 trim、合并重合顶点；其它非平面开口 `cap.unsupported` |
| `pipe_curve_mitered(rail, radius, &PipeOptions)` | 开放、等半径 Polyline 的 miter 斜接管道：每段精确有理 NURBS 柱面片 + 平面端盖，相邻段共享斜接椭圆；体积 `πr²ΣL`、面积 `2πrΣL+2πr²`；闭合折线/渐变半径/过短/近反向显式错误；`pipe_curve` 默认仍 `pipe.sharp-corner` |

详细语义、公式、误差码与测试见 `docs/m6.1-surface-editing.md`。

## M4.2 状态：extrude/revolve/loft 构造 + 封盖实体 + 曲线 offset（已实现）

在 M4.1 面编辑与 M3.5 网格之上，新增纯 Rust 的构造几何与平面曲线偏移（不依赖
`geom-mesh`，不改 `geom-core` 结构体字段）：

| API | 行为 |
|---|---|
| `extrude_surface(profile, vector)` | 直纹拉伸曲面：`S(u,v) = profile(v) + u·vector`，`u ∈ [0,1]`；profile 闭合/开放都支持；单面 + 4 trim，闭合时复用一条 seam edge |
| `extrude_solid(profile, vector)` | 拉伸实体：侧面 + 2 个平面端盖；要求 profile 闭合、共面、无自交；闭合 shell + `solid/closed` |
| `revolve_surface(profile, axis_origin, axis_direction, angle)` | 旋转曲面：`u ∈ (0, 2π]` 为弧度；整周时 u=0/2π 合并成 seam edge；轴必须与 profile 共面 |
| `revolve_solid(...)` | 旋转实体：整周无端盖（闭合），部分角度时加 2 个平面端盖；profile 必须闭合、共面、不穿越轴、无自交 |
| `loft_surface(sections)` / `loft_surface_with_options` | ≥2 截面 ruled 直纹曲面（u/v 均一次）；`Polyline` 用自身顶点、其它曲线按参数采样；点数不一致报 `loft.point-count`，可用 `LoftOptions::resample` 显式重采样；方向自动对齐，无法判定报 `loft.direction` |
| `loft_solid(...)` / `loft_solid_with_options` | 直纹实体：侧面 + 首尾平面端盖；要求截面闭合、首尾截面共面 |
| `solid_volume(brep, tol)` / `solid_area(brep, tol)` | 闭合实体体积/表面积：平面端盖用精确 Green 积分；拉伸/旋转/NURBS 侧面在断点处分片 8×8 Gauss 积分；`solid_area` 逐面 `face_area` |
| `naked_edges(brep)` / `edge_trim_counts(brep)` | 拓扑水密检查：每条 edge 被多少条 trim 使用；裸边 = 使用次数 ≠ 2 |
| `offset_curve(curve, side, distance)` / `offset_curve_with_options` | 平面曲线左/右偏移：Line/Polyline 斜接（miter）保型；Arc 半径增减；NURBS 采样 + 弦长参数化三次 B 样条插值，报告 `max_error`；自交/半径退化/非平面曲线显式报错 |
| `OffsetSide` / `OffsetOptions` / `OffsetReport` | 偏移方向、平面法向/容差/采样数/拟合次数；报告前后长度、闭合面积、近似标志与偏差 |

约定：

- 构造算子是**不可变**的；失败返回 `OpsError`（稳定错误码 + 中文说明），
  每个实体在返回前调用 `Brep::validate()`；
- **周期/闭合 seam**：闭合截面在 v 方向的两条边界几何重合，复用同一条 edge
  （两条 trim 方向相反）；整周旋转的 u=0/2π 也复用 seam edge。这是实体
  「每条 edge 恰好两条 trim、无裸边」的来源；
- 构造曲面 `flags.solid = flags.closed = false`；封盖实体 `true`，并带一个
  `closed = true` 的 shell；
- 平面端盖通过 `curve_to_uv_curve` 把边界仿射映射到端盖参数域（Line/Arc/
  Polyline/NURBS 均精确），`face_area` 走解析 Green 积分；
- 稳定错误码：`extrude.vector`、`extrude.open-profile`、`revolve.axis`、
  `revolve.angle`、`revolve.coplanar`、`revolve.cross-axis`、
  `revolve.open-profile`、`profile.non-planar`、`profile.self-intersection`、
  `profile.degenerate`、`loft.section-count`、`loft.point-count`、
  `loft.direction`、`loft.closed-mismatch`、`cap.degenerate`、
  `volume.open`、`volume.naked-edge`、`volume.orientation`、`volume.unsupported`、
  `offset.distance`、`offset.radius`、`offset.unsupported`、
  `offset.self-intersection`、`offset.fit` 等。

精度/性能（debug 实测，`tests/construct_solid.rs`）：

- 拉伸长方体 2×3×4：体积 24、面积 52，误差 < 1e-9；
- 圆柱 `πr²h` / `2πrh+2πr²`、半圆柱体积减半、圆锥 `πr²h/3` / `πrL+πr²`、
  空心圆柱 `π(R²−r²)h`、圆环扇段 `α·A·形心半径`，误差均 < 1e-9；
- 两矩形 loft 棱柱体积 24、面积 52，误差 < 1e-9；
- 一次构造（含自交/共面检查 + `validate`）debug 实测：extrude ≈ 0.16 ms、
  revolve ≈ 0.11 ms、loft ≈ 0.21 ms，均远低于 5 ms 目标；
- 直线偏移长度误差 < 1e-12；圆/矩形偏移长度/面积误差 < 1e-12；NURBS 偏移
  在 `max_error` 报告几何偏差（实测 < 1e-3）。

限制：

- 端盖必须是平面；`revolve`/`loft` 的闭合截面必须共面，否则报错；
- loft 目前只实现 ruled（u/v 一次），smooth loft 留到 M5；非 `Polyline`
  截面按参数均匀重采样（默认 33 站），重采样会带来弦高量级近似；
- 曲线 offset 只支持平面曲线；NURBS 偏移返回拟合 NURBS（近似），不保持原
  曲线次数/结点；自交不裁剪，显式报 `offset.self-intersection`；
- `solid_volume` 面向 M4.2/M4.4 构造的闭合实体（平面/拉伸/旋转/圆柱/NURBS
  侧面），其它曲面类型返回 `volume.unsupported`；面定向由环方向确定，不依赖
  内部参考点，因此凹体/多壳/空腔/带孔实体都正确（M4.5 修复）；
- sweep/rail revolve 已在 M4.4 实现、M5.3 扩展闭合轨道/闭合截面/径向缩放与
  扭转（见下节）；实体布尔在 `geom-adv`（M4.3）；不伪造闭合——拓扑不水密时
  `validate` 直接报错。

## M5.3 状态：高级扫掠（闭合轨道 / 闭合截面 / 径向缩放与扭转 / 自交检测）

在 M4.4 的 sweep1 / sweep2 / rail revolve 之上新增（纯 Rust，不依赖
`geom-mesh`；详细语义与推导见 `docs/m5.3-sweep.md`）：

| API | 行为 |
|---|---|
| `sweep1(profile, rail, &SweepOptions)` | 单轨扫掠：`S(u,v)=F(u)(profile(v))`，`u∈[0,1]`。默认平行传输；`SweepOptions::up` 用「保持 up」模式。**闭合轨道**（`ClosedRailPolicy::Auto`）合并首末站与 seam：闭合 profile → 环面/闭合管实体（无端盖、`naked_edges=0`），开放 profile → `u` 向闭合的单张管面；开放轨道沿用两端平面端盖实体/开放曲面 |
| `sweep2(profile, rail1, rail2, &SweepOptions)` | 双轨扫掠：profile 的贴合点落到两轨起点，标架按 `Q=A_i+s_norm·(B_i−A_i)+λ_i(t·U_i+w·V_i)` 线性插值。**闭合 profile**：曲线须经过两轨起点（最近点 ≤ 贴合容差），开放轨道封 2 个端盖成实体，两条闭合轨道则无缝闭合；开放 profile 沿用端点贴合 |
| `rail_revolve(profile, rail, axis_origin, axis_dir, &RailRevolveOptions)` | 轨道旋转：rail 的轴向坐标控制 `k_a(f)=a(f)/a(0)`；`radial_scale=true` 时径向坐标再控制 `k_r(f)=ρ(f)/ρ(0)`；`twist` 是绕轴附加旋转角，实际扫掠角 `W=angle+twist`（显式语义，见下） |
| `SweepOptions` | `stations`（曲轨站数，默认 48）、`up`、`tolerance`、`twist`（总扭转角，默认 0）、`scale`（终端缩放，默认 1）、`closed`（`ClosedRailPolicy::{Auto, Reject}`） |
| `RailRevolveOptions` | `stations`、`angle`、`tolerance`、`radial_scale`（默认 false）、`twist`（默认 0） |

**闭合轨道语义**：末站与首站合并为同一站；平行传输绕闭合轨道一周的 holonomy
残差角按站号线性摊回整圈（`up` 模式同样修正），使接缝的 profile 逐点重合；
u=0/u=1 复用同一条 seam edge。闭合轨道要求 `twist = 0`、终端 `scale = 1`
（`sweep.closed-twist` / `sweep.closed-scale`），否则接缝两侧不再相同。
`ClosedRailPolicy::Reject` 保留 M4.4 的 `sweep.closed-rail` / `sweep2.closed-rail`。

**twist/scale 语义**：`twist` 是绕轨道切向的总扭转角，第 i 站扭
`twist·i/(n−1)`；`scale` 是 profile 相对轨道点（标架原点）的终端缩放，第 i 站
`1+(scale−1)·i/(n−1)`。`Line`/`Polyline` 轨道在有 twist 时细分到 `stations` 站
（否则整段扭转被压进一次旋转插值，中途截面会按 `cos(Δ/2)` 收缩）。

**sweep2 闭合截面**：profile 必须经过两条轨道起点（曲线上 `closest_point`
距离 ≤ `max(tolerance, scale·1e-6)`），否则 `sweep2.closed-attachment`；两条轨道
必须同为闭合或同为开放（`sweep2.closed-mismatch`）。`up/twist/scale` 由 sweep1
的截面控制定义，sweep2 显式报 `sweep2.option`。

**rail_revolve 径向缩放/扭转**：`k_a(f)=a(f)/a(0)`；开启 `radial_scale` 时
`k_r(f)=ρ(f)/ρ(0)`；每站
`Q = O + R(axis·(k_a·(p−O)·axis) + k_r·((p−O)−axis·a), axis, W·f)`，
`W = angle + twist`。因为 profile 位于含轴平面内，绕轴的额外旋转等价于把扫掠
扇区从 `angle` 加宽/收窄到 `W` 并在更宽角域内重分布 rail 缩放——这是本实现
**显式定义**的 twist 语义。要求 `0 < angle + twist ≤ 2π`；整周 `angle=2π` 时
不能再叠加 twist（`rail-revolve.twist`）。恒定 `k_a=k_r=1` 的整周旋转仍直接
输出精确 `revolution` 解析曲面；其余用 NURBS 站网。

**自交检测**（可读错误，不伪造结果）：相邻站步长 ≤ 容差
（`sweep.degenerate-step`）；相邻切向 > 45°（`sweep.sharp-corner`，闭合轨道
接缝同规则）；profile（含 `scale` 保守放大）越过轨道曲率中心
（`sweep.self-intersection`）；轨道折线非相邻线段最近距离 ≤ 容差
（`sweep.self-intersection`，最多 128 个采样点）；sweep2 另有弦方向翻转
（`sweep2.flip`）与弦长退化（`sweep2.degenerate`）。

**校验/拓扑**：闭合 profile 实体共享 v seam；闭合轨道再共享 u seam，整条边
恰好两条 trim、`naked_edges = 0`，返回前 `Brep::validate()`；不水密直接报
`not-watertight`，不返回伪造实体。新增错误码：`sweep.stations`、
`sweep.twist`、`sweep.scale`、`sweep.closed-twist`、`sweep.closed-scale`、
`sweep.degenerate-step`、`sweep2.option`、`sweep2.closed-attachment`、
`sweep2.closed-mismatch`、`sweep2.closed-rail`、`rail-revolve.twist`、
`rail-revolve.rail-radial`。

精度/性能（`tests/sweep_m53.rs`，30 个用例；体积/面积对解析值）：

- 半径 3 的圆沿闭合圆轨道 = 环面：体积 `2π²Rr²`（48 站相对误差 < 5e-3）、
  面积 `4π²Rr`（< 1.5e-2）；闭合 NURBS/48 边形轨道同样水密；
- 矩形沿闭合圆轨道 = 闭合等截面管：体积 `A·2πR` 相对误差 < 5e-3，单面、无端盖；
- 开放 profile + 闭合圆轨道 = 无缝管面：面积 `2πRH`（< 1e-2），2 条环形裸边；
- sweep2 闭合截面 + 双平行直线轨 = 圆柱：体积 `πr²L`（< 1e-6）、面积
  `2πrL+2πr²`（< 5e-3）；两条同心闭合轨 = 环面（体积 < 3e-3）；
- rail_revolve 径向缩放扇区/圆锥：`∫ A·k_r²·r_c` 解析对拍（< 1e-3）；
  整周腰部 `7π/12`（< 1e-2）；twist 扇区 `3π/8`（< 1e-3）；
- release 实测（普通 `cargo test --release`）：闭合环面、sweep2 闭合截面圆柱、
  rail_revolve 径向缩放均 < 10 ms/call（具体数值见报告）。

限制：

- 轨道自交检测是采样级的（≤128 点），非常短的局部打结可能落在采样点之间；
- 站间 u 方向仍是一次插值（直纹），曲轨精度由站数控制；
- 闭合轨道的 twist≠0 / 终端 scale≠1 被拒绝（接缝无法逐点重合）；
- sweep2 闭合截面必须经过两条轨道起点，不做隐式裁剪/投影；
- `rail_revolve` 的 twist 是角域语义（W=angle+twist），不是独立扭转自由度。

## M4.1 状态：面 trim/untrim + split/join/explode + 面内孔（已实现）

在 M4.0 曲线编辑与 C-S 求交之上，新增面级编辑（纯 Rust，不接 `bio` UI /
sidecar，不改几何结构体字段）：

| API | 行为 |
|---|---|
| `project_curve_to_surface(curve, surface, options)` | 3D 曲线 → 曲面参数域。平面/圆柱/圆锥/球/圆环用解析反解；NURBS/旋转/拉伸用 M4.0 C-S 命中做 Newton 种子并解最小距离。返回每个采样点的 `(t, u, v, residual)`，残差超限报 `project.off-surface` |
| `face_uv_loops(brep, face, tol)` | 把面环采样成 UV 多边形（优先 `curve2d`，只有 3D 时投影）；环不闭合/退化可读报错 |
| `face_natural_domain(brep, face, tol)` | 未修剪自然域：优先读 `faceAttributes.naturalDomain`，否则“曲面有限参数域 + 外环包围盒”推导（平面/圆柱 v 等无界方向用包围盒） |
| `face_area(brep, face, tol)` | 面面积（扣内环）：平面走 Green 公式（Line/Arc/Polyline 闭式、NURBS 自适应 Simpson），圆柱走 `R·UV 面积`，其它曲面走 UV 多边形耳切 + 7 点 Gauss |
| `trim_face(brep, face, curve, options)` | 开放切割线（3D 或 UV）裁剪面，`TrimSide::{Left,Right}` 选保留侧；闭合曲线按区域解释（Left=保留内部、Right=圆外区域成内环）；2 交点约束、相切/多分支/无交可读报错；写 `naturalDomain` + `trimHistory` |
| `untrim_face(brep, face, tol)` | 恢复自然域：优先用 trim 历史里的原外环精确恢复，否则自然域矩形重建；去掉内环；返回 `UntrimReport`（前后面积、自然域、是否走历史） |
| `split_face(brep, face, spec, options)` | 等参线 `u=c`/`v=c`、3D 曲线或 UV 折线把面切成两张；两张面**共享同一条切割 edge**（trim 方向相反），返回 `SplitReport` |
| `join_faces(brep, a, b, tol)` | 同曲面、共边（G0 容差）、方向一致的两张面无孔合并；共享边链必须逐段反向重合；面积不一致报 `join.area-mismatch` |
| `explode(brep)` | 每面拆成一个自包含单面 `Brep`（重映射 surface/curve/trim/loop/edge/vertex 索引，带一个 open shell） |
| `add_hole(brep, face, curve, options)` | 面内闭合孔：投影成 inner loop（平面上的 Line/Arc/Polyline/NURBS 走仿射精确映射，圆孔面积可精确对拍）；越界/相交/相切/不闭合可读报错 |
| `add_circle_hole(brep, face, center, normal, radius, options)` | 圆孔便捷入口：构造完整圆弧后转 `add_hole`（显式半径参数） |

约定：

- 所有面算子**不可变**：输入 `Brep` 不变，返回新 `Brep`；
- 生成的外环 UV 逆时针、内环顺时针；`face.reversed` 原样保留；
- 生成 trim 的 `curve2d` 按 loop 使用方向存储（`curve2d.reversed=false`），
  `curve3d/edge` 保持自然方向，方向差由 `trim.reversed` 表达；
- 每个算子结束前调用 `Brep::validate()`，失败返回错误码 `trim`/`untrim`/
  `split`/`join`/`hole`/`explode`，不返回伪造拓扑；
- 稳定错误码：`trim.no-intersection`、`trim.multiple-intersections`、
  `trim.closed-outside`、`trim.closed-crosses-outer`、`trim.side-ambiguous`、`untrim.no-domain`、
  `split.parameter-range`、`join.surface-mismatch`、`join.no-shared-edge`、
  `join.multiple-shared-chains`、`hole.outside-outer`、`hole.intersects-outer`、
  `hole.tangent-outer`、`hole.not-closed`、`project.off-surface` 等。

## M4.0 状态：曲线编辑基础（已实现）

| API | 行为 |
|---|---|
| `curve_domain` / `curve_evaluate` / `curve_tangent` | 统一 Line/Arc/Polyline/Nurbs 的参数域、求值、切向 |
| `curve_is_periodic` / `curve_is_closed` | 周期/闭合判定（闭合按 G0 容差） |
| `split_curve(curve, t)` | 按参数切两段；Line/Arc/Polyline 保持同类型，NURBS 走结点插入/控制点切分 |
| `trim_curve(curve, start, end, mode)` | `TrimMode::Keep` 保留区间（1 段）；`Remove` 删除区间（0..2 段）；周期曲线允许 `start > end` 跨周期 |
| `join_curves(first, second, tolerance)` | 端点相接（G0 ≤ tolerance）+ 同次数 + clamped 非周期，接点重数 = degree 的 NURBS |
| `extend_curve(curve, length, side, mode)` | 切线延伸精确 G1；曲率延伸用端点密切圆采样（G0 精确、G1 保证、曲率近似） |
| `reverse_curve(curve)` | 只翻转 `reversed` 使用方向标志，几何/参数化不变 |

参数约定：Line/Polyline `[0,1]`，Arc 为角度 `[startAngle, endAngle]`（要求
递增），Nurbs 为结点域；类型尽量保持，join/extend 返回 NURBS。

## 测试

```sh
cargo test -p geom-ops
```

- `tests/curve_edit.rs`（21 个）：split/trim 长度守恒、跨周期、join G0、
  extend G1/曲率、reverse 往返；
- `tests/construct_solid.rs`（15 个）：拉伸长方体/开放 profile 面积、
  圆柱/半圆柱/圆锥/空心圆柱/圆环扇段体积面积、loft 棱柱、点数不匹配、
  开放 profile / 零向量 / 不共面 / 角度越界 / 自交错误路径、部分旋转端盖
  拓扑（无裸边）、构造性能；
- `tests/curve_offset.rs`（11 个）：直线/圆/矩形/开放折线偏移的长度与面积
  解析对拍（< 1e-12）、NURBS 偏移拟合精度、非平面曲线 unsupported、
  超量内缩自交、距离/半径错误路径；
- `tests/face_edit.rs`（20 个）：
  - 平面矩形 trim 成 L 形，面积 9 与解析差 < 1e-12；左右两侧互补；
  - 闭合区域 trim：保留圆内（≈πr²）/ 保留圆外（12−πr²，内环）/ 圆在面外报错；
  - 圆柱面按曲线 trim，面积与 `R·Δu·Δv` 对拍；
  - untrim 用 naturalDomain/历史恢复面积 < 1e-12；带孔面 untrim 去掉内环；
  - split → join 往返面积 12、拓扑（共享 edge、单面）一致；
  - explode 后单面 Brep 数正确、面积和守恒；
  - 圆孔面积 `12 − πr²` 误差 < 1e-12；L 形面内圆孔面积 `9 − πr²`；
    越界/相交/相切/不闭合错误路径；
  - 单次平面 L 形 trim < 10 ms（debug 实测约 0.36 ms；圆柱面约 6.4 ms）。

## 未实现 / 下一步

- 实体布尔/曲面-曲面求交在 M4.3/`geom-adv` 实现；sweep/rail revolve 已在 M4.4
  实现；smooth loft 与一般圆角/抽壳（M5）；trim 暂不保留原内环（孔请用 `add_hole`）；
- UV 环跨周期 seam 未处理；join 只支持共享边逐段一致的无孔面；
- 闭合曲线 trim 只支持“完全在面内”的区域，不支持闭合曲线与外环相交的平面布尔；
- trim 后的边界以折线（`curve2d` + 3D 采样）重建，曲边面积精度为采样弦高量级；
  需要解析 pcurve 精度的场景（本文件里的直边/圆孔）走精确路径；
- 3D 曲线 offset 未实现（显式 `offset.unsupported`）；offset 自交不做裁剪；
- 与 `bio` UI / sidecar 的导出留到 M4.x。

## 许可

MIT OR Apache-2.0。
