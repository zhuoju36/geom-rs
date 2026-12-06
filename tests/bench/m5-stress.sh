#!/usr/bin/env bash
# M5 正确性压力测试（曲面布尔 / S-S / pipe-sew-cap）。
#
# 默认测试是 #[ignore]，这里显式跑；release 下计时才可比。
set -euo pipefail
cd "$(dirname "$0")/../.."
export PATH="$HOME/.cargo/bin:$PATH"
cargo test -p geom-adv --release -- --ignored --nocapture m5_stress
