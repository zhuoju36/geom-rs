# bench

M0 不提供基准；先锁定数据模型与协议，避免为未稳定的 API 写基准。

M1 起计划：

| 基准 | 目标 |
|---|---|
| 3dm Brep 导入（单行/批量） | 与 sidecar 时间拆分，206 MiB ≤10 s、1.73 GiB ≤45 s 的导入预算 |
| 中性 JSON 序列化/反序列化 | 单 Brep <10 ms；大文档流式 |
| 全 Brep 导入（50 模型） | round-trip 黄金回归 |
| NURBS 求值/导数 | 与解析/OCCT 对拍 <1e-9 相对 |
| 三角化 | 1,000 Brep <2 s；无洞/翻转/自交 |

建议工具：`criterion`（M1 加入 workspace dev-dependencies）。基准应复用
`tests/fixtures/` 的轻量 fixture 与单独的 3dm 生成脚本，不提交大文件。
