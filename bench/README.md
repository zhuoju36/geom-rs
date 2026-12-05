# bench

M2-A 起提供实测；数字随机器/编译器/输入变化，记录命令与口径便于复现。

## 三角化基准（332 / 900 Brep）

数据用 C++ `3dm-sidecar --breps --breps-topology --breps-limit N` 提取，再筛出
`kind:"brep"` 行（不提交大文件）：

```sh
3dm-sidecar "221125_Export 3D Model.3dm" --breps --breps-topology --breps-limit 332 \
  > /tmp/breps332.ndjson
# 只保留 brep 行后作为 geom-sidecar 输入
cargo build -p geom-sidecar --release
/usr/bin/time -f 'wall=%e maxrss=%M' target/release/geom-sidecar \
  --input /tmp/breps332-only.ndjson --tessellate --deflection 0.5 --stats \
  > /tmp/mesh332.ndjson
```

对比口径：OCCT `BRepMesh` 332 个 94 s / 900 个 249 s（既有 sidecar 流水线）。
本仓库目标：332 < 30 s、900 < 90 s（单线程，release）；实测见
[`docs/m2a-report.md`](../docs/m2a-report.md)。

## 已有基准表

| 基准 | 目标 |
|---|---|
| 3dm Brep 导入（单行/批量） | 206 MiB ≤10 s、1.73 GiB ≤45 s（C++ sidecar 侧） |
| 中性 JSON 序列化/反序列化 | 单 Brep <10 ms |
| NURBS 求值/导数 | 解析对拍 <1e-9 相对（实测 1e-12） |
| 三角化 | 1,000 Brep 单线程；无洞/翻转/自交 |
