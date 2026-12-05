# geom-core

几何内核 M0 的**数据模型、校验、版本化序列化与 3dm 中性结构适配**。

本 crate 只做存储与一致性检查，不做曲面求值/求交/布尔/三角化。

## 内容

| 模块 | 内容 |
|---|---|
| `math` | `Vec3` / `Point3` / `Point2` / `Transform` / `Box3` |
| `tolerance` | 建模/缝合/比较容差 |
| `curve` | `Line` / `Arc` / `Polyline` / `NurbsCurve` |
| `surface` | `Plane` / `Cylinder` / `Cone` / `Sphere` / `Torus` / `NurbsSurface` + 3dm 适配的 `Revolution` / `Extrusion` |
| `brep` | ON_Brep 语义的 `Brep` / `Face` / `Loop` / `Trim` / `Edge` / `Vertex` / flags |
| `document` | `format:"bio-geom"`、`version:1` 的版本化 JSON |
| `validate` | 索引、NURBS 结点/权重、环闭合、容差、outer 唯一性 |
| `io::three_dm` | 3dm sidecar `kind:"brep"` JSON ↔ 中性 `Brep` |

## 约定

- JSON 字段 **camelCase**；未知字段**忽略**（向前兼容），`format`/`version` 严格校验；
- 2D 曲线控制点存为 `Point3`，`z = 0`；
- 3dm sidecar 不输出全局 edges/vertices/shells，导入后 `flags.topologyComplete=false`，
  详见仓库 `docs/schema.md`；
- 错误码 + JSON 路径（如 `faces[2].loops[0].trims[3]`）；
- **有理控制点**：中性 `controlPoints` 是欧氏坐标，3dm sidecar 的齐次 `poles`
  在导入时除以 `w`、回写时乘回 `w`（M2-A 修正，见 `docs/schema.md`）。

## 测试

```sh
cargo test -p geom-core
```

fixture 位于仓库根 `tests/fixtures/`（3dm sidecar `--breps --breps-limit 1` 的单 Brep 行）。

## 许可

MIT OR Apache-2.0。
