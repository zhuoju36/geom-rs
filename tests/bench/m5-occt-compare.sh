#!/usr/bin/env bash
# M5 OCCT 对拍：先跑 geom 侧（写 m5-occt-geom.json），再由 Node 驱动 bio sidecar
# 做 union/intersection/difference 并合并成 m5-occt-results.json + Markdown 表。
set -euo pipefail
cd "$(dirname "$0")/../.."
export PATH="$HOME/.cargo/bin:$PATH"
cargo test -p geom-adv --release -- --ignored --nocapture m5_occt_compare_geom_side
node tests/bench/m5-occt-compare.mjs
