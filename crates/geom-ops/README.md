# geom-ops

基础几何编辑算子

## 职责

变换、控制点/节点/权重编辑、trim/延伸/join/split/explode、基础 2D/3D 偏移、子对象选择、不可变编辑模型。（M1–M2）

## M0 状态

空壳。当前只保留 crate 边界与文档，避免 M3 之前出现跨层依赖倒挂；
`cargo test --workspace` 会编译本 crate。

## 许可

MIT OR Apache-2.0。
