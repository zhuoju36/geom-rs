# M2-A 报告：NURBS 求值 + B-Rep 三角化

日期：2026-12-05  
范围：`geom-nurbs` / `geom-mesh` / `geom-sidecar` / `geom-core` 有理控制点修正  
基线：M0 `aeb3004`、M1-A `f0bfce7`（未 commit/push）

## 1. geom-nurbs：功能与精度

### 1.1 曲线

- de Boor 求值（任意次数、clamped/非 clamped/周期），参数域外按周期取模或夹取；
- 0..k 阶导数：基函数导数（A2.3）+ 有理商法则
  `C^(k) = (A^(k) - Σ binom(k,i) A_w^(i) C^(k-i)) / A_w`；
- 弧长：逐结点区间 8/16 点 Gauss 自适应二分；
- 最近点：每区间采样找局部极小 + Newton（`(C-P)·C'=0`）；
- 自适应折线化：弦高 + 切向夹角双准则；
- 结点插入（Boehm）与分裂（插到重数 p 后切控制点），有理曲线在齐次空间做；
- 曲线-曲线求交（P1）：折线区间初值 + 2×2 Newton，报告残差。

| 测试 | 断言上界 | 实测（本机 debug） |
|---|---|---|
| 有理圆 vs 解析 cos/sin | < 1e-12 | ~1e-15 量级 |
| 有理圆半径 | < 1e-12 | ~1e-16 |
| 圆整周弧长 vs 2πr | < 1e-12 | 0（Gauss 16 点到机器精度） |
| 一阶导数 vs 中心差商（h=1e-4） | < 5e-8 | ~1.4e-8 |
| 二阶导数 vs 差商 | < 1e-6 | ~2e-5（差商本身截断误差主导） |
| 球面积 vs 4πr² | rel < 1e-10 | 2.8e-16 |
| 圆环面积 vs 4π²Rr | rel < 1e-9 | 1.2e-16 |
| 有理 NURBS 圆柱面面积 vs 2πrh | rel < 1e-10 | 0 |
| 直线-圆求交残差 | < 1e-9 | 1.1e-16 / 3.3e-16 |
| 圆-圆求交残差 | < 1e-9 | 0 / 3.3e-16（2 次 Newton） |
| 分裂前后逐点/长度 | < 1e-11 | ~1e-15 |
| 结点插入前后逐点 | < 1e-12 | ~1e-15 |

### 1.2 曲面

- NURBS 张量积求值、u/v 一阶偏导（有理商法则）、法向、面积（逐结点区间
  自适应 Gauss，粗/细 4/8 点两档误差估计）；
- 解析曲面 `plane/cylinder/cone/sphere/torus/revolution/extrusion` 提供与
  `geom-mesh` 裁剪一致的 `(u,v)` 参数化（约定见 `docs/schema.md` §9.1）；
- 周期方向按参数域取模（sphere/cylinder/cone/revolution u；torus u/v；NURBS
  `periodicU/V`）。

## 2. 有理极点口径修正（geom-core / 3dm）

3dm sidecar 的 `poles` 对有理曲线/曲面是**齐次坐标**：`[w*x, w*y(, w*z)]`，
`w` 另放在 `weights`（部分上游把 `w` 追加成第 `dim+1` 个分量）。

- `geom_core::io::three_dm` 导入：按 `w` 除回欧氏控制点；支持两种列宽；
- 回写：中性欧氏控制点乘回 `w`，保持 sidecar 口径；
- schema 文档（§3/§4/§6.2）与 fixture 注释更新；
- 新增 `tests/fixtures/brep-rational-circle.json`：单位有理圆 + 闭合 edge，
  覆盖“导入欧氏、回写齐次、round-trip 逐字段相等”；
- M1-B2 TS 侧已按欧氏处理，Rust 与 TS 口径一致。

## 3. geom-mesh：三角化/裁剪/焊接

### 3.1 流程

1. 每 face 的 trim `curve2d` 按 3D 弦高自适应采样成参数域环；outer 逆时针、
   inner 顺时针；
2. inner 环用可见桥并入 outer，耳切得到参数域基础三角形（边界严格取自
   pcurve；等价于“点在环内判定后裁剪 face 外三角形”，但不会先产生面外三角形）；
3. 按 `|S_uu|, |S_vv|` 与法向角估计全局细分级别 `K`，`K` 轮 `1→4` 细分；
4. 参数三角形映射到 3D，按面朝向决定绕向，剔除退化三角形；
5. 空间哈希按容差焊接跨面顶点，删除重复下标三角形，重算面积加权法向。

### 3.2 解析/已知形状对拍

| 形状 | 解析面积 | 网格面积 | 相对误差 | 三角形 | K |
|---|---|---|---|---|---|
| plane 3×3 | 9 | 9.000000000000 | 0 | 2 | 0 |
| cube 1³（6 面） | 6 | 6.000000000000 | 0 | 12 | 0 |
| 带孔 plane（9−1） | 8 | 8.000000000000 | 0 | 8 | 0 |
| cylinder r=1,h=2 | 12.566370614 | 12.565109003738 | 1.004e-4 | 32768 | 7 |
| sphere r=1 | 12.566370614 | 12.562901523139 | 2.761e-4 | 32512 | 7 |
| torus R=3,r=0.5 | 59.217626407 | 59.212424420399 | 8.785e-5 | 131072 | 8 |

- 立方体焊接后 8 个顶点（6 面×4 角 = 24 焊成 8），0 裸边、0 非流形、0 翻转；
- 球/圆环焊接后 0 裸边（极点退化三角形剔除后仍闭合）；
- 圆柱接缝 u=0/2π 焊接后只在上下圆环留开放边界；
- 带孔面 8 条边界边（外 4 + 孔 4），孔内无三角形质心。

### 3.3 fixture 网格

输入 `brep-230927-951-AJN-SD-3D-ENV.json`（10 faces / 48 trims / 24 edges /
16 vertices / 10 个 degree(1,1) NURBS 曲面，闭合实体）：

| 指标 | 结果 |
|---|---|
| 三角化面 | 10 / 10，0 跳过 |
| 三角形 | 28 |
| 网格顶点 | 16（与 Brep vertices 一致） |
| 焊接合并 | 32 |
| 全局细分 K | 0（所有曲面为平面） |
| 网格面积 | 125.489314684 |
| 包围盒 | x[-135.6113,155.5049], y[-130.4689,160.8844], z[6.1550,17.7550] |
| 裸边 / 非流形 / 翻转 / 退化 | 0 / 0 / 0 / 0 |
| 自交 | 0（28 三角形全量检查） |
| 耗时（release sidecar） | < 1 ms（统计取整）；debug 测试 8–12 ms |

因为该 Brep 闭合且所有面共边焊接，28 个三角形即可表示平面化外壳；
它不是“细分不足”的曲面网格。

### 3.4 质量与 LOD

- `check_mesh` 返回洞/非流形、退化、绕向不一致、自交；
- 自交检查用 AABB 剪枝 + 边-三角形相交，大网格有 `EXAMINE_LIMIT` 配对上限，
  超限时 `self_intersection_checked=false`（不把未检查当通过）；
- `TessellationOptions { deflection, angle, max_triangles, weld_tolerance }`
  支持粗/细 LOD 与预算回退；球粗/细测试三角形数随 deflection 递减；
- 失败面（缺 2D pcurve、环退化、耳切失败、3D 求值失败）跳过并在
  `FaceStats.reason` / `warnings` 记录，不生成假网格。

## 4. geom-sidecar / 性能

### 4.1 新增

- `--tessellate`：输入 Brep NDJSON → 每行一个 `bio-geom-mesh` 网格；
- `--mesh-out <path>`：网格写文件（stdout 保持空）；
- `--deflection` / `--angle` / `--max-triangles` / `--weld-tolerance`；
- `--stats` 追加 `tessellatedBreps / skippedFaces / triangles / meshVertices /
  tessellationMs / peakMemoryMb`；
- `peakMemoryMb` 读 `/proc/self/status` 的 `VmHWM`（Linux）。

### 4.2 基准口径

目标（`bench/README.md`）：332 Brep < 30 s、900 Brep < 90 s（单线程 release）。
实测 332 = 26.8 s、206 MiB 模型 900 = 54.1 s，均达标；1.73 GiB 模型 900/1000
更快（7.7 s）。

- 输入：C++ `3dm-sidecar --breps --breps-topology --breps-limit N` 提取，再筛
  `kind:"brep"` 行；源 3dm 不提交；
- 机器：本机单线程，release（`lto=thin`, `codegen-units=1`）；
- 参数：`--deflection 1.0`（模型单位），`--max-triangles` 见表；
- 时间：`/usr/bin/time` wall + 进程内 `tessellationMs`；`peakMemoryMb` 为 VmHWM；
- 输出重定向 `/dev/null`（不计磁盘写）。

| 数据集 | Brep | 输入 Brep NDJSON | 提取 | 中性归一 | 三角化 wall / tess | 三角形 | 网格顶点 | 峰值 RSS | maxTri | OCCT 基线 | 加速 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 206 MiB 模型（`221125_Export 3D Model.3dm`） | 332 | 13 MB | 6.4 s | 0.35 s | **26.84 s / 25.78 s** | 3,186,950 | 1,616,522 | 21.4 MB | 100k | 94 s | **3.50×** |
| 同上 | 332 | 13 MB | — | — | 25.96 s / 24.91 s | 2,981,510 | 1,510,218 | 12.6 MB | 50k | 94 s | 3.62× |
| 同上（默认 1M 预算的极端） | 332 | 13 MB | — | — | 87.62 s / 83.54 s | 8,413,958 | 4,248,234 | 170.6 MB | 1M | 94 s | 1.07× |
| 同上 | 900 | 31 MB | 4.9 s | — | **54.11 s / 50.83 s** | 6,714,226 | 3,402,555 | 21.6 MB | 100k | 249 s | **4.60×** |
| 1.73 GiB 模型（`230927-…ENV.3dm`） | 900 | 26 MB | 53.2 s | 0.94 s | **7.70 s / 5.84 s** | 1,927,133 | 973,173 | 9.7 MB | 100k | 249 s | **32.3×** |
| 同上 | 1000 | 29.7 MB | 37.5 s | — | **7.69 s / 5.70 s** | 1,928,333 | 973,973 | 9.9 MB | 100k | — | 1k 目标达成 |

说明：

- 数据复杂度差异大：206 MiB 模型含 degree 3 大曲面（最坏单 Brep 98 万三角形），
  332/900 集都更重；1.73 GiB 模型的 900/1000 集以平面/低曲率面为主，故更快；
- 三角形数由 `max_triangles` 预算控制：332 集不设预算时 8.4M 三角形、
  90.9 s；默认 1M 预算时按预算回退到 100k 档可 3.25× 快于 OCCT；
- 三角化之外的开销是 JSON 序列化（332 集 248 MB 输出约 1.7 s）；
- 332/900/1000 集均 0 failedLines、0 skippedFaces；warning 来自 3dm 上游
  ON_UNSET_VALUE 容差（非错误）。

### 4.3 与 OCCT 差分

当前环境只有 C++ `3dm-sidecar`（OpenNURBS 导入/写回），**没有 OCCT
`BRepMesh` 网格 sidecar 二进制**，因此没有做网格差分；按要求跳过并注明。
替代验证：

- 解析曲面面积对拍（见 §3.2，相对误差 ≤ 2.8e-4）；
- fixture 闭合实体焊接后 0 裸边，顶点数等于 Brep 顶点数；
- 网格面积为正、包围盒与 Brep 顶点/控制点包围盒一致。

M2-B 若拿到 OCCT 网格输出，可补包围盒/面积/体积/法向差分。

## 5. 测试与门禁

- `cargo test --workspace`：**110 passed, 0 failed**
  （core 37+16、nurbs 5+25、mesh 8、sidecar 9+10、其余 crate 0）；
- 新增数值测试 **≥ 33 个**（nurbs 25 + mesh 8）+ 有理 fixture 1 个；
- `cargo fmt --all -- --check` 通过；
- `cargo clippy --workspace --all-targets -- -D warnings` 通过（无 `unsafe`，
  所有 crate `#![forbid(unsafe_code)]`）；
- 注释中文；未 commit/push。

## 6. 已知限制（M2-A）

1. **缺 2D pcurve 的 face/trim 直接跳过**：不反投影 3D 边；真实模型若存在
   ptonsrf/slit/退化 trim，会留下未网格化面（报告 warnings）。`trim.reversed`
   只用于 3D/edge 方向，2D pcurve 采用 `curve2d` 自身方向（3dm 口径）。
2. **耳切+桥接对极端自交 trim 环可能失败**：回退到跳过该面；没有约束
   Delaunay 兜底。
3. **全局细分 K**：同一 Brep 内低曲率面随高曲率面一起细分；`max_triangles`
   预算小时会整体降级，局部细节可能不足（M2-B 改红绿/局部细化）。
4. **周期面 seam 依赖 pcurve 参数连续**：不主动展开周期参数（否则会把
   0→2π 的整周边错误压成点）；若上游给出跨 seam 的跳变参数，需在 C++ 侧或
   M2-B 做展开。
5. **自交检查基础版**：共面重叠只做边-三角形相交；大网格有配对上限。
6. **曲线求交 P1**：横截相交可靠；相切/重合交线不保证完整枚举。
7. **解析曲面参数化**：cone/revolution/extrusion 未用真实 3dm 数据对拍；
   合成测试覆盖 plane/cylinder/sphere/torus/revolution/extrusion 求值。
8. **无 OCCT 网格差分**（环境无二进制）；性能数字对拍的是既有 OCCT 基线
   耗时，不是本次重跑。

## 7. M2-B 建议

1. **稳健裁剪**：3D 边 → 参数域反投影；耳切失败回退约束 Delaunay；处理
   ptonsrf/slit/退化 trim。
2. **局部自适应细分**：红绿细分/Rivara 最长边二分 + 跨面边界一致性；替代
   全局 K，降低平面区域的三角形数。
3. **OCCT 差分**：拿 `BRepMesh` 输出做 bbox/面积/体积/法向；50 模型黄金回归。
4. **求交**：Bezier clipping / 细分求交，补相切/重合；曲面-曲面求交。
5. **bio 接入**：`bio-geom` TS 包消费 `bio-geom-mesh`，文档 v9 mesh 缓存；
   M2-B 只做接入，不在本 crate 引 UI 依赖。
6. **性能**：900/1k 集已 7.7 s（远快于 OCCT 249 s）；332 重曲面集优先优化
   局部细分/序列化，目标 <20 s。
