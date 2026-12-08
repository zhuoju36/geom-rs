# geom-rs 统一内核算例库（tests/corpus）

一个目录集中放**全部内核功能**的算例：每个功能多组固定尺寸/固定几何的输入，
参考值由**解析公式或成熟库（OCCT / OpenNURBS）预先算出并入库**，统一 runner
批量执行、逐指标比较、生成可核查报告。

- 只加测试/基准/脚本/文档，**不修改几何算法**；
- 参考值不取被测内核自身输出；N/A / 已知限制显式记录，不伪造通过；
- 运行时（fast/full 对拍）**不依赖 OCCT**：OCCT 参考值只在需要时用 sidecar
  预计算一次并写回算例 JSON。

## 目录

```
tests/corpus/
├── README.md                 # 本文件：总入口/复现/格式/通过标准
├── findings.md               # 已发现的内核限制/问题（真 bug 优先报告，不修）
├── mesh20.md                 # mesh 20 例（真实 3dm 抽样）的旧说明，保留口径
├── cases/<feature>/*.json    # 算例（15 个 feature，见下表）
├── fixtures/
│   ├── three_dm/             # 小型真实 3dm sidecar 行（97KB typed Brep、35KB 旧行、2.6KB 有理圆）
│   └── (mesh 20 例用 corpus20.ndjson)
├── runners/
│   ├── corpus_lib.rs         # 统一 runner 实现（被 example/test include）
│   ├── gen_cases.py          # 生成解析参考算例（独立实现，不用 geom-rs）
│   ├── gen-occt-references.mjs # 用 OCCT sidecar 预计算并回填参考值
│   └── run-all.mjs           # 一键入口：gen / occt-refs / run-fast / run-full
├── reports/
│   ├── summary.json          # 生成结果（逐算例 actual/mismatch/耗时/最大误差）
│   └── report.md             # 人读报告（通过率/最大误差/失败明细/最慢算例）
├── corpus20.ndjson           # mesh 20 例（5.5MB 真实 Brep 语料，见 mesh20.md）
├── compare-occt.mjs          # mesh 20 例对拍脚本（保留原位，见 mesh20.md）
├── manifest.json             # mesh 20 例抽样说明
└── results-*.json            # mesh 20 例历史结果
```

`tests/bench/`（M4.5/M5 差分基准）与 `bench/`（性能基准）是另外两条线：
`tests/bench/README.md` 自身口径不变，并在开头指向本目录。mesh 20 例的抽样
来源、参考状态与判定口径见 [`mesh20.md`](mesh20.md) 与 `manifest.json`。

## 一键复现

```sh
cd <geom-rs>
export PATH="$HOME/.cargo/bin:$PATH"

# CI 子集（无 OCCT 依赖，约 6s debug；188 例）
node tests/corpus/runners/run-all.mjs run-fast

# 全量（200 例，约 16s debug；写 reports/summary.json + report.md）
node tests/corpus/runners/run-all.mjs run-full

# 等价 cargo 入口
cargo run -p geom-adv --example corpus_runner -- --mode fast
cargo run -p geom-adv --example corpus_runner -- --mode full
cargo test  -p geom-adv --test corpus_fast

# 过滤
cargo run -p geom-adv --example corpus_runner -- --case boolean.box_cylinder_union_01
cargo run -p geom-adv --example corpus_runner -- --feature curve_surface

# 重新生成解析算例（重建 cases/<feature>/*.json，保留 MANUAL_IDS）
# gen 会按 id 合并保留已入库的 OCCT 参考（没有 sidecar 也不会丢 12 个 OCCT 值）；
# 需要重算 OCCT 时再跑 occt-refs --refresh。
node tests/corpus/runners/run-all.mjs gen
node tests/corpus/runners/run-all.mjs occt-refs --refresh
```

环境变量：`GEOM_CORPUS_ROOT` 可覆盖语料根目录（默认 `tests/corpus`）；
`BIO_OCCT_SIDECAR_BIN` / `BIO_OCCT_CLIENT` 用于 OCCT 参考刷新（与
`tests/bench` 同口径，默认 `/tmp/bio-occt-sidecar-build/bio-occt-sidecar`）。

CI 接入：`crates/geom-adv/tests/corpus_fast.rs` 里的 `#[test]` 跑 fast 子集
（`cargo test --workspace` 会带上它）；全量手动/CI nightly：

```sh
cargo run -p geom-adv --example corpus_runner -- --mode full
```

## 覆盖矩阵（当前 200 例，fast 188 例）

| feature | 算例数 | 覆盖 |
|---|---|---|
| `nurbs_curve` | 28 | 求值/一二阶导数/弧长/最近点/有理圆/椭圆/PolyCurve/typed 识别；固定 seed 组；`intersect_curves`（线-线/圆-线）；`split_curve`/`trim_curve`/`extend_curve`/`join_curves`/`reverse_curve`/`curve_tangent` |
| `nurbs_surface` | 19 | 求值/偏导/法向/面积（平面/柱/球/环/NURBS）/域/周期；曲面 offset（平面/柱/NURBS 拟合，含偏移位置断言） |
| `curve_surface` | 15 | 直线/圆弧/NURBS(Bezier/有理圆) × 平面/柱/球；横截/相切/无交/重合/切点；沿方向投影（正交/斜向）；正交投影 `project_curve_to_surface`（平面/圆柱面） |
| `surface_surface` | 10 | 平面-平面/球-平面/柱-平面/球-球/NURBS柱-平面；闭环/开链/相切/重合/无交 |
| `face_edit` | 13 | trim/untrim/hole(圆/方)/split/join/explode；闭合实体面编辑 |
| `construct` | 12 | extrude(盒/柱/开放曲面)/revolve(柱/锥/半周)/loft(方/圆)/`loft_surface`(平面/双线性直纹)；零向量/开放轮廓拒绝 |
| `sweep` | 10 | sweep1(直线/闭合圆轨/NURBS 轨/圆弧轨/终端缩放)/sweep2(柱/环带)/rail revolve；体积+面积断言 |
| `pipe` | 11 | 直线/闭合圆/跑道形复合轨/圆弧(开/闭)/变半径/NURBS 圆轨；零半径拒绝；**miter 直角斜接通过算例**（V=π/2、A=5π/2、4 面水密） |
| `sew_cap` | 12 | cap_boundaries(盒/柱/三棱柱/六棱柱/五边形/梯形/椭圆/斜置矩形/**revolve_surface 球面月牙**)/sew_faces；圆柱炸开 N/A |
| `boolean` | 13 | 平面体 3 种运算；曲面体 box-cylinder×3 / sphere-box×2 / cyl-cyl / 任意轴圆柱×3 / NURBS 输出拟合，参考=OCCT；补 naked_edges/face_count/validate/closed/solid 断言 |
| `blend` | 11 | 定/变半径圆角、角部球面混合、凹边圆角、单/双倒角、封闭/开口/负厚度抽壳；过大半径拒绝 |
| `offset_curve` | 10 | 直线/整圆(内/外)/圆弧/矩形(内/外)/开放折线/NURBS 近似；逐段中点距离误差 + 斜接拐角距离（d 或 d√2）；零距离/过大内偏拒绝 |
| `tessellation` | 16 | 盒/球(OCCT B-rep 精确面积，**不是网格面积**)、柱/环/平面面片、细/粗 deflection；单面串行/并行逐位一致；`check_mesh` 质量检查（盒/球）；全部断言 complete/水密/退化/翻转 |
| `parameterization` | 10 | 曲线/曲面域、椭圆域、周期、normalize、reparam、trim 后 UV 域；Arc 换域拒绝；**映射后在映射参数处求值 + 采样残差** |
| `io_3dm` | 10 (1 N/A) | typed 曲线/Brep 拓扑/document+sidecar 往返/faces-only 回退/有理圆往返；回写比计数+几何指纹；块组用户数据 N/A |

## 算例格式

```json
{
 "schema": "geom-corpus/v1",
 "id": "boolean.box_cylinder_union_01",
 "feature": "boolean",
 "op": "curved_boolean",
 "params": { "op": "union", "first": { "…": "…" }, "second": { "…": "…" } },
 "reference": {
   "kind": "occt",
   "values": { "volume": 12.720248898, "area": 33.756479349 },
   "source": { "library": "OCCT", "version": "7.9.1", "operation": "union" }
 },
 "tolerance": { "relative": 5e-4, "absolute": 0.0 },
 "tags": ["fast"],
 "notes": "…",
 "repro": "cargo run -p geom-adv --example corpus_runner -- --case boolean.box_cylinder_union_01"
}
```

约定：

- **固定尺寸/固定 seed**。随机抽样必须在 `params.seed` 记录 seed，并在
  `notes` 写生成器；`nurbs_curve.seeded_*` 用 SplitMix64 生成参数组，runner
  与 `gen_cases.py` 逐位一致，参考值仍由解析曲线公式独立计算。
  （mesh 20 例的抽样口径见 `manifest.json`。）
- `reference.kind`：
  - `analytic`：解析公式/独立高精度积分（`gen_cases.py`，mpmath 40 位）；
  - `occt`：OCCT `bodyCreate → bodyBoolean/bodyQuery(mass)` 的 **B-rep 精确**
    体积/面积，由 `gen-occt-references.mjs` 预计算并写回；`source.operation`
    对三角化算例是 `brep-area`（B-rep GProp 面积，**不是三角化网格面积**），
    `source.query` 记录实际查询（`mass`）。
  - `opennurbs`：3dm/OpenNURBS sidecar 行（当前 IO 用例的 fixture 来源）；
  - `behavior`：验证**文档化的已知限制**（如重合曲线/切平面只给 warning、
    折线尖角显式拒绝），不算伪造参考；
  - `error`：期望内核显式拒绝，`values.error_code` 必须匹配；
  - `na`：无 geom-rs 侧 API 可对拍，`reason` 写原因，报告里单列不计失败。
    顶层 `"status":"pending"` 仍可用：runner 现在显式读取它并按 N/A 计，
    同时要求 `reference.kind:"na"` 并对其几何参数做可解析性检查（避免坏参数
    长期潜伏）。M6.1 的 miter pipe 与非平面曲面盖 API 已可用，对应 pending
    已改为解析参考的通过算例。
- 顶层 `expect`（可选）：**实现自产**的期望值，与 `reference` 分开记录。
  `reference.kind` 是对外声明的**真值来源**（`occt` / `analytic` / …），而 NURBS 拟合
  误差（`fit_max_error` / `fit_failures` / `nurbs_edges`）这类指标是我们自己的实现
  产出的，不属于任何外部真值。曾经它们被塞进 `reference.values`，于是
  `fit_max_error@max` 恰好等于 `params.fit_tolerance` —— **拿自家阈值当外部真值去
  断言自己**（审核报告 F-1）。现在 provenance 不同的值各归各位：比较口径与容差完全
  相同，但 `expect` 的键不允许与 `reference.values` 重名（`audit.mjs` 会 FAIL）。
  目前只有 `boolean.box_cylinder_intersection_nurbs_fit_01` 用到它。
- 指标名与 runner 的 `op` 对应；数值/点按容差比较，布尔/字符串精确比较。
  单边界参考用 `@min` / `@max` 后缀（如 `"boundary_edges@min": 1`）。
  拓扑契约（`valid`/`naked_edges`/`non_manifold_edges`/`face_count`）与
  三角化水密/退化/翻转指标都显式断言，不再只比体积/面积。
- 容差：解析 1e-9~1e-12（弧长/面积积分 1e-9）；NURBS 偏移拟合 2e-3（上界
  `@max`）；S-S 残差 1e-8（圆周长是采样近似，1e-4）；OCCT 布尔体积/面积
  5e-4；三角化网格面积 1e-3（球/环面）；扫掠直纹精确案例 1e-9，48/64 站
  近似案例按实测留 1.5~10 倍余量（4.5e-3/1e-3/5e-4）。
- 每个 op 的 `params` 几何 spec（曲线/曲面/实体）见 `gen_cases.py` 顶部
  构造器与 `corpus_lib.rs` 的 `parse_curve` / `parse_surface` / `parse_solid`；
  实体支持 `box` / `cylinder` / `sphere(phase)` / `l_prism` / `extrude` /
  `extrude_surface` / `revolve` / `revolve_surface` / `uv_face` / `plane_rect`。

## 通过标准

- `pass`：参考值全部指标在容差内；`fail`：有指标超差；`error`：算例执行
  失败（内核错误/几何构造失败，且未在 `error` 期望里声明）；`na`：无参考。
- 报告 `reports/summary.json` 逐算例记录 `actual`、`mismatches`、`elapsedMs`、
  `maxRelativeError`；`reports/report.md` 记录总通过率（不含 N/A）、按功能
  最大相对误差、失败明细、N/A 原因、最慢算例。
- 当前基线（2026-12-07，debug 构建，本机）：
  - **full：200 例，pass 198 / fail 0 / error 0 / na 2，通过率 100%，
    最大相对误差 2.995e-3（`sweep.sweep1_nurbs_rail_01`，48 站直纹近似），
    总耗时约 16s（debug，同机负载相关）**；
  - fast：188 例，pass 186 / na 2，通过率 100%，约 6s。
- 已知内核限制/问题见 [`findings.md`](findings.md)（不改算法，先报告）。

## 参考值是怎么来的（可核查）

- 解析算例：`gen_cases.py` 内用闭式公式或 mpmath 自适应积分独立计算；例如
  椭圆弧长 `mp.quad`、有理圆参数→角度映射、球/柱/环面积、圆角/倒角/抽壳的
  解析体积面积、S-S 交圆半径/周长、扫掠/管道旋转体体积。33 站圆放样的体积
  按 **33 边形棱台**公式、面积按 33 个双线性直纹扇区 `∫|S_u×S_v|` 独立积分，
  不再把 6e-3 表示差当算法精度。
- OCCT 算例：`reference.kind = "occt"` 且带 `source.version/operation`；
  回填脚本只改 `reference`，不碰 `params`。当前 OCCT 覆盖 12 例：
  曲面布尔 10 例（box-cylinder×3、sphere-box×2、cyl-cyl、任意轴圆柱×3、
  box-cylinder 的 NURBS 输出拟合，体积+面积）、三角化 2 例（盒/球）。
  **三角化这 2 例的 `source.operation="brep-area"`：参考是 OCCT B-rep 的
  GProp 精确面积，不是 OCCT 三角化后的网格面积**（网格内接面积略小于 4π；
  算例仍验证网格收敛到精确面积）。sidecar 没有方向投影 / 非平面 cap /
  miter pipe API；方向投影、曲面 offset、非平面 cap 与 miter 已用解析参考
  覆盖，不再使用 pending。`gen` 会保留已有 OCCT 参考，没有 sidecar 也能重跑
  解析算例；`occt-refs --refresh` 用于重算。
- OpenNURBS/3dm：`io_3dm` 的 fixture 是真实 3dm 经 bio `3dm-sidecar`
  导出的 NDJSON 行（`--breps --breps-topology --typed-curves`），计数/类型
  断言对拍 sidecar 输出，不用 geom-rs 反推；回写/文档往返同时比较计数与
  几何指纹（面曲面类型、面环数、面采样点）。
- mesh 20 例：`corpus20.ndjson` 由两份真实 3dm（1.73GiB/206MiB，**不入库**）
  分层抽样；参考状态与抽样理由见 `manifest.json`。大文件不下载/不入库；
  fixture 只保留 ≤100KB 的裁剪行。

## 新增一个算例

1. 在 `tests/corpus/runners/gen_cases.py` 对应 `gen_<feature>()` 里加一个
   `case(...)`（解析参考）或 `occt_case(...)`（OCCT 参考待回填）；
2. 跑 `node tests/corpus/runners/run-all.mjs gen`（已有 OCCT 参考按 id 保留）；
   如新增/需要重算 OCCT 参考，再跑
   `node tests/corpus/runners/run-all.mjs occt-refs`（或 `--refresh`）；M6 API
   未合并且确无参考时可用 `pending_case(...)`（`status:"pending"`，报告 N/A，
   runner 仍会校验几何参数可解析），不要写假参考；
3. `node tests/corpus/runners/run-all.mjs run-fast` 验证；需要更新
   `reports/` 时跑 `run-full`。

不要直接长期手改 `cases/**/*.json`（`gen` 会覆盖生成目录）；纯手写算例可放
`cases/_manual/`（runner 同样会读）。K3/K4/K5 的 12 个手写算例仍在
`cases/<feature>/`，由 `gen_cases.py` 的 `MANUAL_IDS` 白名单保留；新增手写
算例时把 `(feature, cid)` 加进 `MANUAL_IDS`，否则 `gen` 会删掉。
