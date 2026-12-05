# geom-wasm

可选 wasm 绑定（空壳）

## 职责

为网页演示提供 wasm-bindgen 绑定；M0 不启用，避免把 wasm 目标带进主测试路径。

## M0 状态

空壳。当前只保留 crate 边界与文档，避免 M3 之前出现跨层依赖倒挂；
`cargo test --workspace` 会编译本 crate。

## 许可

MIT OR Apache-2.0。
