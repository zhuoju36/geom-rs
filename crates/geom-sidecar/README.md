# geom-sidecar

读取 C++ `3dm-sidecar --breps [--breps-topology]` 的 NDJSON，逐行把
`kind:"brep"` 规范化成 `geom-core` 的 `format:"bio-geom"` v1 JSON，写到 stdout。
带 `topology` 的行会展开成完整 `edges/vertices/shells` 索引表
（`topologyComplete=true`）；旧行保持 M0 行为。

## 用法

```sh
# stdin → stdout
3dm-sidecar model.3dm --breps --breps-topology --breps-limit 1 \
  | geom-sidecar --stats > brep.geom.json

# 或从文件读
geom-sidecar --input brep.ndjson --stats > brep.geom.json
```

参数：

| 参数 | 说明 |
|---|---|
| `--input <path>` | 输入 NDJSON 文件；省略时读 stdin |
| `--stats` | 结束时向 stderr 输出一行统计 JSON |
| `--fail-fast` | 遇到第一条非法/校验失败的行立即退出；默认继续处理后续行 |
| `--help` / `--version` | 帮助/版本 |

## 行为

- 非 `kind:"brep"` 的行（header/done/曲线对象等）**跳过**，计入 `skippedLines`；
- 非法 JSON、3dm 字段错误、几何校验失败：stderr 输出行号 + 错误码/路径，继续下一行；
- 只要有错误，最终退出码为 `1`；正常为 `0`；参数/IO 错误为 `2`；
- stdout 每个 Brep 一行紧凑 JSON，可继续用 NDJSON 工具处理。

`--stats` 示例：

```json
{"format":"bio-geom","version":1,"inputBytes":63710,"outputBytes":32434,
 "lines":1,"breps":1,"skippedLines":0,"failedLines":0,
 "faces":10,"loops":10,"trims":48,"surfaces":10,"curves":72,
 "edges":24,"vertices":16,"warnings":1,"elapsedMs":13}
```

同一个 Brep 的旧行（无 `topology`）仍可读：`curves=96`、`edges=0`、
`vertices=0`、`topologyComplete=false`、`warnings=0`。

## 边界

只做“解析 → 校验 → 归一化序列化”，不做求值/三角化/3dm 二进制 IO。
3dm 二进制写回（把 `topology` 填回 `ON_Brep`）是 M1-B。

## 许可

MIT OR Apache-2.0。
