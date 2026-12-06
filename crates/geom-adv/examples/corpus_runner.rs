//! 统一内核算例库 runner（见 `tests/corpus/README.md`）。
//!
//! ```sh
//! cargo run -p geom-adv --example corpus_runner -- --mode fast
//! cargo run -p geom-adv --example corpus_runner -- --mode full
//! ```
//!
//! 只做测试编排/指标计算，不修改几何算法。

#[path = "../../../tests/corpus/runners/corpus_lib.rs"]
mod corpus;

fn main() {
    corpus::main();
}
