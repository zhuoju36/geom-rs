# geom-kernel

几何内核算子注册与 backend 路由

## 职责

算子注册、能力协商、Native/OCCT backend 选择、超时/失败回退、容差与错误码、进度/取消、NDJSON 服务协议。（M3）

## M0 状态

空壳。当前只保留 crate 边界与文档，避免 M3 之前出现跨层依赖倒挂；
`cargo test --workspace` 会编译本 crate。

## 许可

MIT OR Apache-2.0。
