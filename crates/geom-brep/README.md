# geom-brep

B-Rep 构建、编辑与质量属性

## 职责

B-Rep 构建/编辑（trim、untrim、sew、explode、join/split）、质量属性、从曲面+trim 建面与缝合。M0 的数据模型暂时放在 `geom-core::brep`（见 crates/geom-core），M1 稳定后可按需迁移到本 crate。

## M0 状态

空壳。当前只保留 crate 边界与文档，避免 M3 之前出现跨层依赖倒挂；
`cargo test --workspace` 会编译本 crate。

## 许可

MIT OR Apache-2.0。
