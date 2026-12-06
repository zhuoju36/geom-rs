# 真实 Brep 对拍语料（geom-rs vs OCCT）

## 语料来源与抽样

- `230927-951-AJN-SD-3D-ENV.3dm`（1.73 GiB，311 图层）与
  `221125_Export 3D Model.3dm`（206 MiB，67 图层），均用
  `bio/tools/3dm-sidecar` 的 `--breps --breps-topology` 导出。
- 先分别扫描前 5000 / 3000 个 Brep 做多样性统计（面数、曲面类型、内环、
  开放/闭合、尺度）。两份文件的前若干 Brep 高度同质（多为 3/6/10 面幕墙
  板），因此 `corpus20.ndjson` 在这 8000 个里按“面数 × 曲面类型 × 开放/闭合
  × 内环 × 尺度”分层抽 20 个；`manifest.json` 记录来源文件、对象 id、
  模型 index、面数、曲面类型、内环数与选择理由，以及参考值状态
  （`referenceStatus`）。
- 覆盖：单面开放（平面/NURBS、小/大）、3/4/5/6/10/11/12/14 面、纯平面 /
  纯 NURBS / 混合、2 个内环（孔）的 11/14 面 Brep、跨 378 m 的大面。
- 第一份文件前 8000 个 Brep 没有 `inner loop` 以外的周期面标志；唯一的内环
  样本是 11/14 面两个 Brep（`manifest.json` 的 `innerLoops=2`）。

## 复现

```bash
# 1) release 构建 geom sidecar
cargo build --release -p geom-sidecar

# 2) 跑对拍（默认 deflection=0.01, angle=0.35, maxTriangles=1e6）
node tests/corpus/compare-occt.mjs

# 环境变量：GEOM_SIDECAR / BIO_OCCT_CLIENT / BIO_OCCT_BIN / RESULTS_FILE
DEFLECTION=0.05 RESULTS_FILE=results-coarse.json node tests/corpus/compare-occt.mjs
```

脚本输出 20 行表（面数、曲面类型、闭合标志、两侧三角形数、边界边、面积/
体积/包围盒相对差、耗时、判定）与汇总，明细写 `results*.json`。

## 判定口径

- `closed` 列取 Brep 自身 `topology.flags.closed`（不用 OCCT sidecar 的
  `closed`：它对单面也会报 closed）。
- **OCCT 参考网格**：sidecar 的显示网格逐面独立、绕向不一致，直接算体积
  会错。脚本先按坐标焊接（包围盒对角线 1e-6）再沿共享边统一绕向，得到
  闭合网格后计算面积/体积；只有两侧都闭合（边界边 0、非流形 0）才比较体积。
- 闭合 Brep：geom 边界边 = 0、非流形边 = 0；面积相对 OCCT 精确 B-rep 面积
  < 1e-4；包围盒相对差 < 1e-6；体积相对差 < 5e-4（参考侧是 Float32 顶点，
  精度约 1e-4；解析 fixture 的严格回归 <1e-12）。
- 开放 Brep：geom 边界边 > 0 且非流形边 = 0；面积（网格-网格或精确-网格任一）
  < 1e-4；包围盒 < 1e-6；不比较体积。
- OCCT 自身失败（重建/三角化异常）或**参考值不可信**单独记为
  `occt-failed-*` / `reference-*`，只做 geom 自检，不算 geom 失败；
  不可信原因写在 `manifest.json` 的 `referenceStatus`/`referenceNote`。

## 当前结果（2026-12-06，release，M3.5c 第三轮）

- 细档（deflection=0.01）：**17 / 20 对 OCCT 通过，geom 自检 20 / 20**
  （`summary.geomClean`；0 个 geom 失败）；3 个参考不可用：
  `#8` OCCT 三角化失败（geom 0 边界边/0 非流形）、`#14` OCCT 拒绝导入
  （控制点 256 上限；geom 开放网格 8 条边界边，非流形 0）、
  `#13` OCCT 重建参考失效（geom 0 边界边/0 非流形，面积 22.276 m² 与
  输入曲面数值积分真值相对差 4e-8）。
  geom 总 6.08–6.54 s / OCCT 4.5–4.9 s（M3.5b 6.35 s，0.96–1.03×，≤1.2×）。
- coarse（deflection=0.05）：**17 / 20 对 OCCT 通过，geom 自检 20 / 20**；
  #3 面积 8.70e-5（M3.5b 1.66e-4，已达标）、#6 8.91e-5；geom 总 2.1 s。
- 体积：13 个闭合例全部拿到参考（焊接+定向的 OCCT 网格），
  `volRel` 多为 1e-6~2e-5；#5/#16/#17 的 1.2e-4~2.7e-4 是参考侧 Float32
  精度（deflection 从 0.01 到 0.0005 差值不变）。解析体积 fixture
  （`crates/geom-mesh/tests/volume_regression.rs`）<1e-12。
- 闭合圆边（circle seam）修复见 `docs/watertight-report.md` §10：
  #13 边界边 272→0、非流形 1→0；#8 边界边 260→0、非流形 1476→0。
  新增回归 `crates/geom-mesh/tests/seam_corpus.rs`。
- 已知参考缺口：`#14` OCCT sidecar 拒绝导入（开放网格 8 条边界边，geom
  明确开放）；`#13` OCCT 重建参考自身失效；`#8` 没有外部面积真值（用
  输入曲面数值积分量级锁定）。
