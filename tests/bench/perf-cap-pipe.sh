#!/usr/bin/env bash
# 可复现入口：cap / pipe / sew / 质量属性 + corpus 端到端 + 容差/规模扫描。
#
# 只测量，不改几何源码；产物写到 $OUT（默认 /tmp/perf-cap-pipe），
# 不写仓库里的 tests/corpus/reports。
#
# 用法：
#   tests/bench/perf-cap-pipe.sh
#   OUT=/tmp/my-perf tests/bench/perf-cap-pipe.sh
#
# 依赖：bash、cargo（PATH 里没有时用 $HOME/.cargo/bin）、python3。
# 可选：perf（本机 perf 无 libelf，profile 见 perf-symbolize.py）。
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
OUT="${OUT:-/tmp/perf-cap-pipe}"
mkdir -p "$OUT"

if ! command -v cargo >/dev/null 2>&1; then
  export PATH="$HOME/.cargo/bin:$PATH"
fi

cd "$ROOT"
echo "[perf] 构建 release 探针与 corpus runner（不改 Cargo.toml）"
cargo build --release -p geom-ops --example perf_probe >/dev/null
cargo build --release -p geom-adv --example corpus_runner >/dev/null

PROBE=./target/release/examples/perf_probe
CORPUS=./target/release/examples/corpus_runner

echo "[perf] 探针（cap/pipe/sew/球环 + 微基准），输出 $OUT/probe.txt"
{
  "$PROBE" --iters 3 --warmup 1
  echo
  "$PROBE" --case cap --tolerance-sweep --sweep-only --iters 1
  echo
  "$PROBE" --case pipe --pipe-scaling --sweep-only --iters 2
  echo
  "$PROBE" --case micro
} >"$OUT/probe.txt" 2>&1

echo "[perf] corpus 端到端 ×5（release，单线程），输出 $OUT/corpus_runs.txt"
: >"$OUT/corpus_runs.txt"
for case_id in \
  sew_cap.cap_extruded_cylinder_01 \
  sew_cap.cap_extruded_box_01 \
  sew_cap.sew_exploded_box_01 \
  pipe.stadium_rail_01 \
  pipe.line_capped_01 \
  pipe.circle_torus_01; do
  for _ in 1 2 3 4 5; do
    printf '%s ' "$case_id" >>"$OUT/corpus_runs.txt"
    "$CORPUS" --mode full --case "$case_id" --no-write 2>&1 \
      | grep "corpus full" >>"$OUT/corpus_runs.txt"
  done
done

echo "[perf] 汇总 -> $OUT/perf-summary.json"
python3 - "$OUT" "$ROOT" <<'PY'
import json
import re
import statistics
import subprocess
import sys
from pathlib import Path

out = Path(sys.argv[1])
root = Path(sys.argv[2])
probe_text = (out / "probe.txt").read_text(encoding="utf-8", errors="replace")

# RESULT phase=... iters=N median_ms=M min_ms=.. max_ms=.. [allocs=.. ...]
result_re = re.compile(
    r"RESULT phase=(\S+) iters=(\d+) median_ms=([\d.]+) min_ms=([\d.]+) max_ms=([\d.]+)"
    r"(?: allocs=(\d+) alloc_bytes=(\d+) reallocs=(\d+))?"
)
results = {}
for match in result_re.finditer(probe_text):
    phase, iters, median, low, high = match.group(1, 2, 3, 4, 5)
    entry = {
        "iters": int(iters),
        "median_ms": float(median),
        "min_ms": float(low),
        "max_ms": float(high),
    }
    if match.group(6) is not None:
        entry["allocs"] = int(match.group(6))
        entry["alloc_bytes"] = int(match.group(7))
        entry["reallocs"] = int(match.group(8))
    results[phase] = entry

sweeps = {"cap_tolerance": [], "pipe_metric_tolerance": [], "pipe_station_scaling": []}
for line in probe_text.splitlines():
    if line.startswith("SWEEP cap "):
        fields = dict(re.findall(r"(\w+)=([^\s]+)", line))
        sweeps["cap_tolerance"].append(
            {
                "tolerance": float(fields["tolerance"]),
                "ms": float(fields["ms"]),
                "faces": int(fields["faces"]),
                "volume": float(fields["volume"]),
                "area": float(fields["area"]),
            }
        )
    elif line.startswith("SWEEP pipe_metric "):
        fields = dict(re.findall(r"(\w+)=([^\s]+)", line))
        sweeps["pipe_metric_tolerance"].append(
            {
                "tolerance": float(fields["tolerance"]),
                "volume_median_ms": float(fields["volume_median_ms"]),
                "area_median_ms": float(fields["area_median_ms"]),
                "volume": float(fields["volume"]),
                "area": float(fields["area"]),
            }
        )
    elif line.startswith("SCALING pipe "):
        fields = dict(re.findall(r"(\w+)=([^\s]+)", line))
        sweeps["pipe_station_scaling"].append(
            {
                "arc_radius": float(fields["arc_radius"]),
                "median_ms": float(fields["median_ms"]),
                "nurbs_grid": fields["nurbs_grid"],
            }
        )

micro = {}
for line in probe_text.splitlines():
    fields = dict(re.findall(r"(\w+)=([^\s]+)", line))
    if line.startswith("MICRO surface_derivatives ") and "us_per_call" in fields:
        micro.setdefault(fields["grid"], {})["derivatives_us_per_call"] = float(
            fields["us_per_call"]
        )
    elif line.startswith("MICRO surface_derivatives ") and "allocs_per_call" in fields:
        micro.setdefault(fields["grid"], {})["allocs_per_call"] = float(
            fields["allocs_per_call"]
        )
    elif line.startswith("MICRO evaluate_surface "):
        micro.setdefault(fields["grid"], {})["evaluate_us_per_call"] = float(
            fields["us_per_call"]
        )

corpus = {}
for line in (out / "corpus_runs.txt").read_text(encoding="utf-8").splitlines():
    match = re.match(r"(\S+) .*?([\d.]+) ms", line)
    if match:
        corpus.setdefault(match.group(1), []).append(float(match.group(2)))
corpus_summary = {
    case: {
        "runs_ms": values,
        "median_ms": statistics.median(values),
        "min_ms": min(values),
        "max_ms": max(values),
    }
    for case, values in sorted(corpus.items())
}

try:
    rustc = subprocess.run(["rustc", "--version"], capture_output=True, text=True).stdout.strip()
except Exception:  # noqa: BLE001
    rustc = "unknown"

summary = {
    "schema": "geom-perf-profile/v1",
    "generatedBy": "tests/bench/perf-cap-pipe.sh",
    "note": "只测量；release；warm-up + 多次中位；同机有并行负载，单次波动 ±10-15%",
    "env": {
        "uname": subprocess.run(["uname", "-srm"], capture_output=True, text=True).stdout.strip(),
        "rustc": rustc,
        "nproc": subprocess.run(["nproc"], capture_output=True, text=True).stdout.strip(),
        "repo": str(root),
    },
    "probe_results": results,
    "sweeps": sweeps,
    "nurbs_micro": micro,
    "corpus_end_to_end": corpus_summary,
}
(out / "perf-summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
print(json.dumps({k: v for k, v in summary.items() if k != "corpus_end_to_end"}, indent=2, ensure_ascii=False))
print("corpus_end_to_end:")
for case, entry in corpus_summary.items():
    print(f"  {case}: median {entry['median_ms']:.1f} ms  (runs {entry['runs_ms']})")
PY

echo "[perf] 完成：$OUT/probe.txt, $OUT/corpus_runs.txt, $OUT/perf-summary.json"
