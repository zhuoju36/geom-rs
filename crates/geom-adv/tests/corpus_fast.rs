//! CI fast 子集：跑 `tests/corpus/cases/` 里带 `fast` 标签的算例。
//!
//! 不依赖 OCCT/OpenNURBS sidecar，也不写报告文件；失败会列出指标差异。
//! 全量（含 OCCT 参考的曲面布尔等）用：
//! `cargo run -p geom-adv --example corpus_runner -- --mode full`

#[path = "../../../tests/corpus/runners/corpus_lib.rs"]
mod corpus;

#[test]
fn corpus_fast_subset_passes() {
    corpus::run_fast_for_test();
}
