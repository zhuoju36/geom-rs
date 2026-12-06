# 测试 fixture

`brep-230927-951-AJN-SD-3D-ENV.json` 是 C++ `3dm-sidecar` 从真实 3dm 文件中
提取的**单行 Brep JSON**（NDJSON 的一行），不是完整 NDJSON 输出。

## 生成

```sh
/path/to/bio/tools/3dm-sidecar/build/cmake/3dm-sidecar \
  /path/to/bio-workspaces/230927-951-AJN-SD-3D-ENV.3dm \
  --breps --breps-limit 1 > /tmp/breps.ndjson
```

源文件 **1.73 GiB**，不提交；只保留 `kind:"brep"` 的那一行：

```sh
python3 - <<'PY'
import json
with open('/tmp/breps.ndjson') as source, open(
    'tests/fixtures/brep-230927-951-AJN-SD-3D-ENV.json', 'w'
) as target:
    for line in source:
        if json.loads(line).get('kind') == 'brep':
            target.write(line)
            break
PY
```

该行 35,787 字节，10 faces / 48 trims / 96 NURBS curves / 10 NURBS surfaces，
无 sidecar warnings。用于：

- `crates/geom-core/tests/fixture_roundtrip.rs`：导入 → 校验 → 中性 JSON →
  再解析；回写 3dm JSON → 再导入；
- `crates/geom-sidecar/tests/cli.rs`：命令行端到端与统计。

## 注意

- `brep-rational-circle.json`：协议 fixture（单位有理圆 + 闭合 edge），
  用于验证 3dm 齐次 `poles` → 中性欧氏控制点；
- 原始 3dm 不提交，fixture 足以复现 M0/M2-A 数字；
- 3dm sidecar 解析约 35 s，fixture 生成只需一次；
- 若 M1 扩展 sidecar 输出完整拓扑，需要重新生成 fixture 并更新期望数字。

## OpenNURBS 随机几何指标对拍（独立工具，不在 `cargo test` 里跑）

数据由 `bio/tools/geom-fuzz` 用 OpenNURBS 生成（固定种子），对拍器是独立 crate
`tools/openurbs-validate`（只读内核 API，不改几何算法）。它**不注册进
`cargo test`**，日常测试不依赖 3dm/NDJSON 数据文件：

```sh
# 在父目录（geom-rs 与 bio 同级）一键：
bio/tools/geom-fuzz/run.sh

# 或只对拍（先由 geom-fuzz 生成 out/）：
cd geom-rs
cargo run --release -p opennurbs-validate -- \
  --data ../bio/tools/geom-fuzz/out \
  --report ../bio/tools/geom-fuzz/out/report.json \
  --doc docs/openurbs-validation.md
```

结果见 `docs/openurbs-validation.md`（逐类通过率/最大相对误差/失败样例）与
数据集目录下的 `report.json`。
