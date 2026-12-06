# P1：`cap_boundaries` 慢——根因、修复与回归

状态：**已修复**。只改 `crates/geom-ops`（`sew.rs` 为主 + `m5_4_sew_cap.rs` 测试 +
本文档）；公共 API 不变；未 commit/push。

---

## 1. 结论速览

`cap_boundaries`（开口圆柱 r=2、h=5、tol=1e-6，release，同机计数分配器）：
**约 1.15–1.39 s → 1.9–2.4 ms**（中位，probe 5 次；约 500–600×）。

| 指标 | 修复前（P0） | 修复后 | 变化 |
|---|---:|---:|---:|
| `cap_boundaries` 中位 | 1.15–1.39 s（probe，含计数分配器） | **1.9–2.4 ms** | ~500–600× |
| 单次分配次数 | 16,302,087 | **50,419** | 323× 更少 |
| 单次分配字节 | 586.6 MB | **2.34 MB** | 251× 更少 |
| `LoopPlan::analyze` 每环采样点 | **131,073** | **17**（整圆 1 条边） | 7,710× 更少 |
| 容差扫描 1e-3 → 1e-9 | 36 → 1 435 ms（随容差变慢） | 2.2–2.6 ms（**与容差无关**） | 平坦 |
| volume / area | 62.831853071796 / 87.964594300514 | 逐位相同 | 不变 |
| 面/边/trim/环/顶点 | 3 / 3 / 6 / 3 / 2 | 相同 | 不变 |
| cap 面曲线类型 | 解析曲线（无 NURBS/折线） | 相同 | 不变 |

输出一致性：12 位小数上 volume/area 与修复前**逐位相同**，也等于解析值
`20π = 62.831853071796`、`28π = 87.964594300514`。

---

## 2. 根因（P0 已证实，复述关键证据）

`LoopPlan::analyze`（`crates/geom-ops/src/sew.rs`）在拟合平面之前，用

```rust
let chord = (tolerance * 1e-3).max(1e-9);   // tol=1e-6 → chord=1e-9
let samples = sample_curve_points(curve, chord)?;
```

把每个边界环自适应折线化：tol=1e-6 时内部弦高 1e-9，整圆 r=2 每环采
**131,073 点**；`adaptive_polyline` 每次求值还伴随 NURBS 结构校验和一堆
`Vec` 分配，单次 `cap_boundaries` 达到 **16.3M 次分配 / 586 MB**。

但这些点**只用于**：

1. `fit_plane`（平面拟合：任意 3 个不共线点就够）；
2. `natural_domain_from_polygon`（包围盒）；
3. 共面偏差检查。

最终 cap 面的 trim/pcurve 仍由**原解析曲线**映射得到（P0 的 TOPO 显示
`analytic_curves=4`、`polyline/nurbs control points=0`），也就是说 1e-9 弦高
没有换来任何 cap 几何精度，只把采样顶到了自适应深度上限。容差扫描进一步
证明：tol 从 1e-3 扫到 1e-9，输出 volume/area 12 位小数逐位相同。

---

## 3. 修复

### 3.1 `LoopPlan::analyze`：解析特征采样 + 尺度相关弦高

`crates/geom-ops/src/sew.rs` 新增 `boundary_samples` / `collect_boundary_samples`：

- **直线**：只取两个端点；
- **折线**：取其顶点（折线的几何就是这些点，不存在加密收益）；
- **圆弧/椭圆**：沿自然参数域取 `0/1/16/…/16/16` 共 **17 个特征点**
  （`FEATURE_SAMPLES`）。整圆必含四个四分点，包围盒与解析值一致；
  采样点都**落在曲线上**，平面拟合精度与点距无关；
- **复合曲线**：逐段递归；
- **NURBS**（没有解析特征点）：退化为**尺度相关**弦高
  `chord = max(tolerance*1e-3, scale*1e-6)`，`scale` 为该曲线包围盒对角线
  （`curve_scale`）。关键是下限 `scale*1e-6` 与容差无关，采样点数随模型尺寸
  收敛，不会随 `tolerance → 1e-9` 无界增长。

### 3.2 法向定向与采样解耦

`fit_plane` 的法向符号由“最远点/最宽垂直方向”决定，采样集变化可能翻转，
进而让 cap 的 pcurve 环方向、体积符号/壳定向跟着翻。修复后用环在
`(x_axis, y_axis)` 基中的**有符号面积**把法向校正为“外环逆时针”
（`crate::uv::signed_area`），使成功输出的定向**与采样密度无关**。
这一步对全部既有成功用例输出一致（见 §4）。

### 3.3 `add_planar_cap_face`：pcurve 采样也改为尺度相关

cap 面的 pcurve 本身保持解析曲线；`sample_pcurve` 只用于求自然域包围盒。
旧代码用 `tolerance.max(1e-9)` 作弦高，tol=1e-9 时实际弦高 1e-9，仅这一项
就要约 200 ms。现改为与封盖尺度相关：

```rust
let pcurve_chord = plane_scale * NURBS_CHORD_SCALE; // 1e-6，随平面包围盒尺度
```

自然域包围盒相对精度仍为 `1e-6` 量级，点数与容差无关。这样整个容差扫描
（1e-3…1e-9）都在 ~2 ms，而不是只有默认容差快。

### 3.4 没改什么

- 不改公共 API、不改 `CapOptions`；
- 不改 `add_planar_cap_face` 的曲线映射：cap 的 trim 3D 曲线与 pcurve 仍是
  **解析曲线**（Line/Arc/Ellipse），采样变粗不会降低 cap 几何；
- 不动边界串接（O(E)）、`rebuild_shells`、`validate`（P0 实测亚毫秒）；
- 非平面边界、孔盖（嵌套共面边界）仍显式 `cap.unsupported`。

---

## 4. 输出一致性

同一个开口圆柱（`extrude_surface` + 整圆，与 corpus
`sew_cap.cap_extruded_cylinder_01` 同口径），cap 容差 1e-3…1e-9：

| cap tolerance | 修复前耗时 | 修复后耗时 | volume | area |
|---:|---:|---:|---:|---:|
| 1e-3 | 36.2 ms | 2.40 ms | 62.831853071796 | 87.964594300514 |
| 1e-4 | 142.8 ms | 2.26 ms | 同上 | 同上 |
| 1e-5 | 360.3 ms | 2.25 ms | 同上 | 同上 |
| 1e-6（默认） | 1 212.6 ms | 2.59 ms | 同上 | 同上 |
| 1e-7 | 1 382.8 ms | 2.60 ms | 同上 | 同上 |
| 1e-8 | ~1 263 ms | 2.43 ms | 同上 | 同上 |
| 1e-9 | ~1 435 ms | 2.37 ms | 同上 | 同上 |

（修复前数字取自 `docs/perf-profile.md` §2.4 的同口径扫描；修复后为本机
release probe，计数分配器，5 次中位，多次运行间波动约 ±20%。）

拓扑同样不变：`faces=3 surfaces=3 curves=9 edges=3 trims=6 loops=3
vertices=2`；cap 面 trim 只引用 Line/Arc/Ellipse，`polyline/nurbs` 控制点为 0
（保留的 1 条 2 点折线是输入侧面自带的辅助 seam，不是 cap 引入的）。

盒/六边形/三角形/管道补盖等既有 cap 用例的 volume/area 也保持不变
（`cargo test -p geom-ops` 全绿，含 corpus 参考值）。

---

## 5. 回归

新增/加强的测试：

1. `crates/geom-ops/src/sew.rs`（单元测试）
   `cap_plan_sampling_is_bounded_and_tolerance_independent`：
   **结构性断言**，不依赖墙钟——开口圆柱每环采样点数
   `≤ FEATURE_SAMPLES × 边数` 且 `< 1000`，并且 tol=1e-3/1e-6/1e-9 下点数
   完全相同。这是对 P0 回归（131,073 点）的直接结构性锁。
2. `crates/geom-ops/tests/m5_4_sew_cap.rs`
   - `cap_cylinder_output_is_stable_across_tolerance_sweep`：tol 1e-3…1e-9，
     水密 + volume/area 精确到 1e-12 等于 `62.831853071796` /
     `87.964594300514`，各容差结果互相一致；并断言 cap 面 trim 只引用解析曲线；
   - `cap_box_output_is_stable_across_tolerance_sweep`：盒开口 tol 扫描
     volume=24、area=52；
   - `cap_partial_arc_profile_is_stable_across_tolerance`：D 形截面（半圆 + 直径
     线）柱体去端盖后补回，tol=1e-3/1e-6/1e-9 下 volume=4π、area=8π+8；
   - `cap_nested_coplanar_hole_is_unsupported`：带孔面（嵌套共面边界）在
     1e-3/1e-6/1e-9 都显式报 `cap.unsupported`；
   - 既有非平面边界 `cap.unsupported`、开口盒/圆柱/管端补盖用例继续通过。

验证命令（本机）：

```sh
export PATH="$HOME/.cargo/bin:$PATH"
cargo test -p geom-ops                     # 全绿
cargo fmt -p geom-ops -- --check           # 干净
cargo clippy --no-deps -p geom-ops --all-targets -- -D warnings   # 干净
cargo run --release -p geom-ops --example perf_probe -- --case cap --tolerance-sweep
cargo run --release -p geom-adv --example corpus_runner -- --feature sew_cap
```

> 注：工作区同时存在其他 P2（NURBS 求值校验）改动，`cargo clippy -p geom-ops`
> 会连带 lint `geom-nurbs` 的进行中代码；本文档使用 `--no-deps` 只 lint
> `geom-ops`。cap 性能测量路径（`cap_boundaries`）不经过 P2 改动的
> `solid_volume/solid_area`。

---

## 6. 复现与已知限制

- 复现：`cargo run --release -p geom-ops --example perf_probe -- --case cap --tolerance-sweep`
  （输出 `RESULT phase=cap.cap_boundaries ...` 与 `SWEEP cap ...` 行）。
- **NURBS 边界**的共面检测分辨率约为 `scale*1e-6`（与封盖容差同量级），
  而不是旧实现的 `tolerance*1e-3`。对解析曲线（Line/Arc/Ellipse/Polyline/
  PolyCurve）没有分辨率损失：特征点直接落在曲线上，且解析曲线本身严格共面
  或严格非共面。若将来需要更高分辨率的 NURBS 非共面检测，应改用控制网
  凸包/区间包围盒，而不是回退到密集折线化。
- 限制不变：曲面盖、非平面边界、孔盖（嵌套共面边界）仍然显式
  `cap.unsupported`，本次没有扩展支持范围。
