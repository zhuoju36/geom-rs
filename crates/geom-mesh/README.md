# geom-mesh

NURBS 自适应三角化与网格运算

## 职责

NURBS 曲面自适应三角化（弦高/角度/曲率）、周期面/接缝/退化处理、洞/翻转/自交检查、LOD、网格简化、网格-B-Rep 距离。（M2–M3）

## M0 状态

空壳。当前只保留 crate 边界与文档，避免 M3 之前出现跨层依赖倒挂；
`cargo test --workspace` 会编译本 crate。

## 许可

MIT OR Apache-2.0。
