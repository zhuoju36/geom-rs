# geom-sidecar

读取 C++ `3dm-sidecar --breps [--breps-topology]` 的 NDJSON，逐行处理
`kind:"brep"`：

- 默认：规范化为 `geom-core` 的 `format:"bio-geom"` v1 JSON；
- `--tessellate`（M2-A）：三角化为 `format:"bio-geom-mesh"` v1 网格行。

## 用法

```sh
# 中性 JSON 规范化
3dm-sidecar model.3dm --breps --breps-topology --breps-limit 1 \
  | geom-sidecar --stats > brep.geom.json

# 三角化（stdout 每行一个网格）
3dm-sidecar model.3dm --breps --breps-topology --breps-limit 332 \
  | geom-sidecar --tessellate --deflection 0.05 --max-triangles 1000000 --stats \
  > meshes.ndjson

# 网格写单独文件；stderr 仍是统计 JSON
geom-sidecar --input breps.ndjson --tessellate --mesh-out meshes.ndjson --stats
```

参数：

| 参数 | 说明 |
|---|---|
| `--input <path>` | 输入 NDJSON 文件；省略时读 stdin |
| `--tessellate` | 三角化模式，输出 `bio-geom-mesh` 行 |
| `--mesh-out <path>` | 网格写该文件（默认 stdout） |
| `--deflection <f64>` | 弦高（模型单位），默认 0.01 | 
| `--angle <f64>` | 法向夹角（弧度），默认 0.35 |
| `--max-triangles <n>` | 三角形预算，默认 1,000,000 |
| `--weld-tolerance <f64>` | 顶点焊接容差；默认 `max(10×Brep容差, 1e-9×尺寸)` |
| `--stats` | 结束时向 stderr 输出一行统计 JSON |
| `--fail-fast` | 第一条非法/失败行立即退出 |
| `--help` / `--version` | 帮助/版本 |

`--deflection/--angle/--max-triangles/--weld-tolerance` 必须与 `--tessellate` 同用。

## 网格行格式

```json
{"format":"bio-geom-mesh","version":1,
 "positions":[[x,y,z],...],"normals":[[nx,ny,nz],...],
 "indices":[[i,j,k],...],"triangleCount":28,
 "stats":{"faces":10,"skippedFaces":0,"refinementLevel":0,
          "weldedVertices":32,"elapsedMs":8}}
```

`--stats` 在原有字段上追加 `tessellatedBreps / skippedFaces / triangles /
meshVertices / tessellationMs / peakMemoryMb`。

## 行为

- 非 `kind:"brep"` 行跳过并计入 `skippedLines`；
- 非法 JSON/字段错误/几何校验失败：stderr 报行号与错误码/路径，继续下一行；
- 有失败行时退出码 `1`，正常 `0`，参数/IO 错误 `2`；
- 3dm 二进制 IO 与写回仍由 C++ sidecar 负责（M1-B/M2-B）。

## 许可

MIT OR Apache-2.0。
