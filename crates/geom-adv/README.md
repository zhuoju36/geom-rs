# geom-adv

净室高级几何算子

## 职责

布尔、倒角/圆角、偏置实体/加厚/抽壳、扫掠/放样/旋转/拉伸、缝合/修复；每个算子按 Native/OCCT backend 灰度，OCCT 永久兜底。（M4–M5）

## M0 状态

空壳。当前只保留 crate 边界与文档，避免 M3 之前出现跨层依赖倒挂；
`cargo test --workspace` 会编译本 crate。

## 许可

MIT OR Apache-2.0。
