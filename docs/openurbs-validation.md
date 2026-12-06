# OpenNURBS 随机几何指标对拍报告（geom-rs）

> 本文件由 `geom-rs/tools/openurbs-validate` 从真实运行结果生成，数字与 `report.json` 同源；重跑会覆盖。

- 数据：`/home/zhuoju36/software-automation/bio/tools/geom-fuzz/out`（seed = 20261206，格式 `geom-fuzz/openurbs-metrics` v1）
- 规模：曲线 240 / 曲面 132（其中裁剪 24）/ B-Rep 68；生成失败 0
- 参考值：由 `bio/tools/geom-fuzz` 用 OpenNURBS 求值 + 独立自适应 Gauss/解析公式计算。
- geom-rs 侧：`geom_nurbs::arc_length` / `geom_nurbs::area` / `geom_ops::face_area` / `geom_ops::solid_area` / `geom_ops::solid_volume`；B-Rep 拓扑来自 `3dm-sidecar --breps-topology` 的 NDJSON，经 `geom_core::io::import_line` 导入。

## 0. 结论

- 曲线弧长：**240/240** 通过（通过率 100.0%），最大相对误差 1.929e-14。
- 未裁剪曲面面积：**108/108** 通过（100.0%），最大相对误差 2.426e-11。
- 裁剪曲面面积：**24/24** 通过（100.0%），最大相对误差 1.323e-15。
- B-Rep 面积：**55/68** 通过（80.9%），最大相对误差 1.206e-3。
- B-Rep 体积：**41/68** 通过（60.3%），最大相对误差 3.333e-1。
- 失败项合计 **40**；sidecar 缺失 B-Rep 行 **0** 个。
- 生成器自检（参考值 vs 解析值）：曲线 160 条，最大相对差 6.158e-16；曲面 81 张，最大相对差 7.935e-16。

## 1. 指标 API 路径与口径

开源 OpenNURBS 的公共 API **不含** `ON_Curve::Length()`、`ON_Surface::Area()`、`ON_Brep::Area()/Volume()` 或 `ON_MassProperties`（这些是 Rhino 商业内核的能力）；`opennurbs` 头文件与静态库里只有几何求值（`EvPoint`/`Ev1Der`/`GetNurbForm`）和拓扑（`IsValid`/`IsSolid`）。因此参考口径是：

| 指标 | 参考值来源（geom-fuzz） | geom-rs 读取路径 | 通过阈值 |
|---|---|---|---:|
| 曲线弧长 | span 切分 + 自适应 8 点 Gauss 积分 `\|C'(t)\|`；直线/折线/圆弧/圆另有解析值自检 | expected JSON 的内嵌几何 → `geom_nurbs::arc_length` | 1e-6 |
| 未裁剪曲面面积 | 自适应 8×8 Gauss 积分 `∬\|S_u×S_v\|` | expected JSON 的内嵌几何 → `geom_nurbs::area` | 1e-6 |
| 裁剪曲面面积 | 生成规则已知的解析面积（矩形 - 圆孔/矩形孔、圆柱侧面 2πRh） | `3dm-sidecar --breps-topology` → `geom_core::io::import_line` → `geom_ops::face_area` | 1e-4 |
| B-Rep 面积/体积 | 解析公式（长方体/棱柱/旋转壳/NURBS 棱柱）或散度定理数值积分（四边形球） | 同上 → `geom_ops::solid_area` / `solid_volume` | 1e-4 |

> 说明：开源 OpenNURBS 没有质量属性 API，"用 OpenNURBS 计算"在本轮的实际含义是"用 OpenNURBS 构造/求值几何，参考指标由 geom-fuzz 独立积分"；这与"调用 `ON_Brep::Volume()`"不同，报告不把两者混为一谈。

## 2. 对拍结果

### 2.1 曲线弧长

| 类型 | 数量 | 通过 | 失败 | 通过率 | 最大相对误差 |
|---|---:|---:|---:|---:|---:|
| arc | 40 | 40 | 0 | 100.0% | 4.223e-16 |
| circle | 40 | 40 | 0 | 100.0% | 4.375e-16 |
| ellipse | 40 | 40 | 0 | 100.0% | 4.505e-15 |
| line | 40 | 40 | 0 | 100.0% | 3.625e-16 |
| nurbs | 40 | 40 | 0 | 100.0% | 1.929e-14 |
| polyline | 40 | 40 | 0 | 100.0% | 3.223e-16 |
| **合计** | 240 | 240 | 0 | 100.0% | 1.929e-14 |

### 2.2 未裁剪曲面面积

| 类型 | 数量 | 通过 | 失败 | 通过率 | 最大相对误差 |
|---|---:|---:|---:|---:|---:|
| extrusion | 27 | 27 | 0 | 100.0% | 9.515e-16 |
| nurbs | 27 | 27 | 0 | 100.0% | 2.426e-11 |
| plane | 27 | 27 | 0 | 100.0% | 7.959e-16 |
| revolution | 27 | 27 | 0 | 100.0% | 1.010e-15 |
| **合计** | 108 | 108 | 0 | 100.0% | 2.426e-11 |

### 2.3 裁剪曲面面积

| 类型 | 数量 | 通过 | 失败 | 通过率 | 最大相对误差 |
|---|---:|---:|---:|---:|---:|
| trimmed-plane-circle-hole | 8 | 8 | 0 | 100.0% | 2.429e-16 |
| trimmed-plane-rect-hole | 8 | 8 | 0 | 100.0% | 2.397e-16 |
| trimmed-tube | 8 | 8 | 0 | 100.0% | 1.323e-15 |
| **合计** | 24 | 24 | 0 | 100.0% | 1.323e-15 |

### 2.4 B-Rep 面积与体积

| 类型 | 数量 | 面积通过 | 面积最大相对误差 | 体积通过 | 体积最大相对误差 |
|---|---:|---:|---:|---:|---:|
| box | 14 | 14 | 1.204e-15 | 14 | 1.318e-15 |
| nurbs-prism | 13 | 13 | 7.700e-5 | 0 | 3.333e-1 |
| prism | 14 | 14 | 1.115e-15 | 0 | 3.333e-1 |
| quad-sphere | 13 | 0 | 1.206e-3 | 13 | 1.420e-10 |
| washer | 14 | 14 | 1.143e-15 | 14 | 2.517e-15 |
| **合计** | 68 | 55 | 1.206e-3 | 41 | 3.333e-1 |

## 3. 失败项明细

共 40 项失败，按 (类型, 类别) 聚合为 3 组；逐条记录见 `report.json` 的 `failures`。

| 类型 | 类别 | 数量 | 相对误差范围 | 样例 id |
|---|---|---:|---:|---|
| nurbs-prism | brep.volume | 13 | 3.333e-1 ~ 3.333e-1 | `b10f0000-0000-4000-8000-000000000178` |
| prism | brep.volume | 14 | 3.333e-1 ~ 3.333e-1 | `b10f0000-0000-4000-8000-000000000176` |
| quad-sphere | brep.area | 13 | 1.206e-3 ~ 1.206e-3 | `b10f0000-0000-4000-8000-000000000179` |

### 3.1 本轮失败归因（人工分析）

1. **B-Rep 体积在 `prism` / `nurbs-prism` 上恒为参考值的 2/3（27 项）**：这两类实体的底面在 ON_Brep 里是 `m_bRev=true`（sidecar 写成 `"orientation":"reversed"`）。`geom_ops::solid_volume` 的面定向 `face_orientation_sign` 只按 UV 环方向定号、没有合并 `Face.reversed`，于是底面的贡献符号取反，两块端盖的贡献相互抵消，体积恰好少 1/3。诊断实验（只在一次性 worktree 里做、未提交）：在 `face_orientation_sign` 返回前对 `face.reversed` 再取反，体积从 **41/68** 变为 **68/68** 通过、最大相对误差 1.42e-10。
2. **B-Rep 面积在 `quad-sphere` 上偏大约 1.206e-3（13 项）**：`quad-sphere` 是 6 张高曲率有理二次 NURBS 曲面片。`geom_ops::face_area` 对非平面曲面用"UV 耳切 + 每三角形固定 7 点 Dunavant"，不随曲率自适应，因此在大曲率面上留下 1e-3 量级的积分误差（本数据里 13 个不同半径的四边形球相对误差几乎恒为 1.206e-3，说明是系统性的求积阶次问题，不是随机几何问题）。同一原因也解释了 `nurbs-prism` 面积最大相对误差 7.70e-5（未超过 1e-4 阈值但比解析路径差 3 个数量级）。
3. 其余类别（曲线、未裁剪曲面、裁剪曲面、长方体/旋转壳的 B-Rep 面积与体积）全部在 1e-14 ~ 2e-11 量级，属于双精度浮点噪声。

### 3.2 具体失败样例（每组最多 3 条）

| id | 类型 | 类别 | 期望值 | 实测值 | 相对误差 | 原因 |
|---|---|---|---:|---:|---:|---|
| `b10f0000-0000-4000-8000-000000000178` | nurbs-prism | brep.volume | 4.414883680e1 | 2.943255786e1 | 3.333e-1 | 相对误差 3.333e-1 > 1e-4 |
| `b10f0000-0000-4000-8000-00000000017d` | nurbs-prism | brep.volume | 1.628921874e2 | 1.085947916e2 | 3.333e-1 | 相对误差 3.333e-1 > 1e-4 |
| `b10f0000-0000-4000-8000-000000000182` | nurbs-prism | brep.volume | 2.021492028e1 | 1.347661352e1 | 3.333e-1 | 相对误差 3.333e-1 > 1e-4 |
| `b10f0000-0000-4000-8000-000000000176` | prism | brep.volume | 2.940207146e1 | 1.960138097e1 | 3.333e-1 | 相对误差 3.333e-1 > 1e-4 |
| `b10f0000-0000-4000-8000-00000000017b` | prism | brep.volume | 1.139287330e2 | 7.595248870e1 | 3.333e-1 | 相对误差 3.333e-1 > 1e-4 |
| `b10f0000-0000-4000-8000-000000000180` | prism | brep.volume | 1.530776371e2 | 1.020517581e2 | 3.333e-1 | 相对误差 3.333e-1 > 1e-4 |
| `b10f0000-0000-4000-8000-000000000179` | quad-sphere | brep.area | 4.503638881e2 | 4.509071285e2 | 1.206e-3 | 相对误差 1.206e-3 > 1e-4 |
| `b10f0000-0000-4000-8000-00000000017e` | quad-sphere | brep.area | 4.556618322e1 | 4.562114632e1 | 1.206e-3 | 相对误差 1.206e-3 > 1e-4 |
| `b10f0000-0000-4000-8000-000000000183` | quad-sphere | brep.area | 1.834134375e2 | 1.836346755e2 | 1.206e-3 | 相对误差 1.206e-3 > 1e-4 |

## 4. sidecar / NDJSON 覆盖缺口

| 曲线类型 | 记录数 | NDJSON 精确 | NDJSON 近似 | 长度不符/缺失 | 最大相对误差 |
|---|---:|---:|---:|---:|---:|
| arc | 40 | 40 | 0 | 0 | 8.219e-16 |
| circle | 40 | 40 | 0 | 0 | 5.631e-16 |
| ellipse | 40 | 0 | 40 | 0 | 0.000e0 |
| line | 40 | 40 | 0 | 0 | 2.888e-16 |
| nurbs | 40 | 0 | 40 | 0 | 0.000e0 |
| polyline | 40 | 40 | 0 | 0 | 3.703e-16 |

- `3dm-sidecar` 默认曲线输出把 NURBS 曲线降级为 `kind:"spline"`（只给控制点，无结点/权重），无法还原精确弧长；椭圆/随机 NURBS 因此只能从 expected JSON 的几何直接求值。
- 独立曲面对象（plane/revolution/NURBS surface）不在 sidecar 默认输出里（`skippedByKind`），所以未裁剪曲面面积走 expected JSON 几何；extrusion 对象会作为 `kind:"extrusion"` 输出，但轮廓几何同样被降级。
- 裁剪曲面与 B-Rep 依赖 `--breps-topology`：任一面的曲面/曲线无法精确输出时，整条 brep 没有 topology，本工具记录为 `missing`，不伪造通过。
- 本轮 `breps.ndjson` 输出 B-Rep 行 68 条、`surfaces.ndjson` 输出裁剪单面 B-Rep 行（本报告按 id 匹配）；缺失 0 条。
- 拓扑标志核对：0 处期望/导入不一致（期望来自生成器 `ON_Brep::IsSolid()` 与边使用计数）。

## 5. 复现命令

```sh
# 1) 构建并生成数据集 + 用 sidecar 抽 NDJSON + 跑本报告
bio/tools/geom-fuzz/run.sh

# 2) 只生成（固定种子）
bio/tools/geom-fuzz/build/geom-fuzz --out bio/tools/geom-fuzz/out --seed 20261206

# 3) 只对拍
cd geom-rs && cargo run --release -p opennurbs-validate -- \
  --data ../bio/tools/geom-fuzz/out \
  --report ../bio/tools/geom-fuzz/out/report.json \
  --doc docs/openurbs-validation.md
```

## 6. 对内核的改进建议

- **F1（体积，符号级 bug）**：`geom_ops::solid_volume` 的面定向要合并 `geom_core::Face.reversed`（ON_Brep 的 `m_bRev`）。最小修法是在 `face_orientation_sign` 末尾返回 `if face.reversed { -sign } else { sign }`；验证口径：`prism` / `nurbs-prism` 体积相对误差应从 1/3 回到 ≤1e-9。这项修复会改变所有"有反向面"的实体体积，需要回归 `crates/geom-adv/tests/m45_volume_cavity.rs` 与 OCCT 基准。
- **F2（面积，精度不足）**：`geom_ops::face_area` 对非平面曲面的 UV 积分是固定 7 点 Dunavant、无自适应。建议按"7 点 vs 4×7 点细分比较"做自适应细分（或直接复用 `geom_nurbs` 的双档 Gauss 策略），把高曲率有理曲面面积误差从 1e-3 压到 1e-9 量级。
- 与本轮指标无关但值得记录：`3dm-sidecar` 的默认曲线输出无法表达精确 NURBS（无结点/权重），若后续要做"3dm → geom-rs"的端到端弧长验证，需要 sidecar 提供一个带完整 NURBS 的曲线通道（而不是复用面/边的 `bspline` 输出）。

