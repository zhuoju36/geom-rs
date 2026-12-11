# ADR-0001：`geom-rs` 内容格式与 Sidecar 协议两阶段演进

- **状态**：已接受（2026-12-11）
- **关联主仓 ADR**：`bio/docs/adr/0063-geom-format-and-protocol-two-stage-evolution.md`
- **影响范围**：`geom-core`（`Brep` / `Document` schema）、`geom-mesh`（`TessellationResult`）、`geom-ops`（`snapshot`）、`geom-sidecar`（`--model` 会话与输出格式）、`docs/schema.md`

## 背景

`geom-rs` 在 M0–M6 及协议 §9/§10/§11 演进期间，为了保持早期 3dm 行格式与既有结构体字面量兼容，内容格式与 `geom-sidecar` 协议积累了四类结构性冗余：

1. **快照双重编码与口径分裂**：`BrepSnapshot.data` 将 `Brep` 先序列化成 JSON 字符串再嵌进外层 JSON；`brep.restore` 读 JSON 字符串 `data`，而 `brep.chain` 底步骤读 `dataBase64`；`capture` 每次附带全量边折线与逐面三角化统计。
2. **`Brep` 平行补丁表与冗余字段**：`Brep.face_attributes` / `Brep.curve_attributes` 与主表平行维护且需额外下标长度校验；`TrimHistory.natural_domain` 重复保存；`Trim` 同时背负旧 3dm 行端点（`start`/`end`）与完整拓扑字段。
3. **`tessellate` 按面克隆且传输嵌套 JSON 数组**：`geom-sidecar` 为输出 `faceOfTriangle` 对每个面执行 `body.clone()` 后逐面三角化再拼接，导致跨面顶点不焊接与额外克隆开销；网格数组以嵌套二维 JSON 传输。
4. **`--model` 五套命名空间分裂**：`bodies` / `breps` / `surfaces` / `shapes` / `curves` 分离存储，使同类算子（`tessellate` / `raycast` / `dispose`）分散成多个前缀变体并依赖 ID 前缀猜测分发。

## 决策

将优化拆分为两个阶段顺序推进，先做低风险的内容与协议整理，再按实测性能瓶颈切入高性能传输/绑定：

### 阶段一：轻量整理（保留 NDJSON 通信壳）

1. **收敛 `Brep` schema（`v2`，兼容读取 v1）**
   - `FaceAttributes`（`natural_domain` / `trim_history`）内聚回 `Face`，`CurveAttributes`（`source_domain`）内聚回 `Curve`，删除平行表及 `TrimHistory.natural_domain` 重复字段；
   - 3dm 无拓扑旧行适配彻底收敛至 `geom_core::io::three_dm`，核心结构保持单一规范形态；反序列化兼容旧 JSON 迁移。
2. **统一快照与链式载荷（`geom-brep@2`，过渡期双读 `@1`）**
   - `brep.capture` / `brep.restore` / `brep.chain` 统一载荷表示，消除 JSON 文本嵌转义字符串与 `dataBase64` 的双口径；
   - 拓扑摘要（`edges` 折线、`faceTriangleCounts`）支持按需开关（`includeSummary`），将状态持久化与渲染摘要解耦。
3. **`geom-mesh` 原生输出 `face_of_triangle` 与一致网格响应**
   - `geom_mesh::tessellate` 在单次整体三角化内直接记录并输出每个三角形对应的面索引（`face_of_triangle`），移除 `geom-sidecar` 中逐面 `body.clone()` 拼接路径；
   - `geom-sidecar` 响应补齐 `faceCount` 与一致的 `edges` 语义，并支持扁平一维数组以减小 JSON 体积。
4. **收敛 `--model` 对象句柄与统一算子入口**
   - 会话内部合并为统一对象表（`Handle -> GeometryObject`），收敛 `tessellate` / `raycast` / `dispose` 为统一入口，按对象类型自动分发（旧 `surface.*` / `shape.*` / `brep.*` / `body.*` 保留薄兼容别名过渡）。

### 阶段二：高性能演进（替换跨边界载体）

基于阶段一稳定的统一句柄、扁平网格与去冗余快照模型，按交互与部署诉求演进传输层：

- **路线 A（二进制帧 IPC）**：`geom-sidecar` 新增长度前缀二进制帧模式（MessagePack / `bincode` 头部 + 原始 `f32`/`u32` 网格 buffer），快照持久化切到紧凑二进制编解码。
- **路线 B（`napi-rs` 原生绑定）**：将统一会话与算子直接以 N-API 暴露给 Node/TS，直接返回 `Float32Array` / `Uint32Array`，彻底消除跨进程管道与序列化开销。

## 理由与后果

- 阶段一改动边界清晰、向后过渡可控，直接消除逐面 `body.clone()` 与平行表心智负担，同时继续享有 NDJSON 易于日志排障和单测的优势；
- 阶段二在干净契约上零返工替换传输壳；
- `bio` 侧通过 `bio-geom-kernel` 等独立适配层跟随阶段一简并，上层建模与 UI 契约保持稳定。
