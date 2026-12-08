#!/usr/bin/env bash
# M2-A 三角化基准：从 3dm 提取 Brep → geom-sidecar --tessellate → 计时/统计。
#
# 用法：
#   bench/tessellate_bench.sh <3dm> <brep-count> [deflection] [max-triangles] [out.ndjson]
#
# 例：
#   bench/tessellate_bench.sh "/data/model.3dm" 332 1.0 100000 /tmp/mesh332.ndjson
set -euo pipefail

MODEL="${1:?3dm 文件路径}"
COUNT="${2:?Brep 数量}"
DEFLECTION="${3:-1.0}"
MAX_TRIANGLES="${4:-100000}"

WORK_DIR="$(mktemp -d "${TMPDIR:-/tmp}/geom-tessellate-bench.XXXXXX")"
cleanup() {
  rm -rf "$WORK_DIR"
}
trap cleanup EXIT

OUT="${5:-$WORK_DIR/geom-mesh-${COUNT}.ndjson}"

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
SIDECAR_3DM="${SIDECAR_3DM:-/path/to/3dm-sidecar}"
ALL_NDJSON="$WORK_DIR/all.ndjson"
CACHE="${CACHE:-$WORK_DIR/breps.ndjson}"
ERR_LOG="$WORK_DIR/bench.err"

if [[ ! -f "$CACHE" ]]; then
  if [[ "$SIDECAR_3DM" == "/path/to/3dm-sidecar" ]] || [[ ! -x "$SIDECAR_3DM" ]]; then
    echo "错误：SIDECAR_3DM 未设置为可执行文件（当前：$SIDECAR_3DM）" >&2
    exit 2
  fi
  echo "提取 $COUNT 个 Brep：$MODEL"
  "$SIDECAR_3DM" "$MODEL" --breps --breps-topology --breps-limit "$COUNT" \
    > "$ALL_NDJSON"
  python3 - "$COUNT" "$ALL_NDJSON" "$CACHE" <<'PY'
import json, sys
count = int(sys.argv[1])
src = sys.argv[2]
dst = sys.argv[3]
n = 0
with open(src) as source, open(dst, "w") as target:
    for line in source:
        try:
            value = json.loads(line)
        except json.JSONDecodeError:
            continue
        if value.get("kind") == "brep":
            target.write(line)
            n += 1
            if n >= count:
                break
print(f"brep 行：{n}")
PY
fi

cargo build -p geom-sidecar --release >/dev/null
echo "三角化：deflection=$DEFLECTION maxTriangles=$MAX_TRIANGLES"
/usr/bin/time -f 'wall=%e s maxrss_kb=%M' \
  "$ROOT/target/release/geom-sidecar" \
  --input "$CACHE" --tessellate \
  --deflection "$DEFLECTION" --max-triangles "$MAX_TRIANGLES" --stats \
  > "$OUT" 2> "$ERR_LOG"
tail -1 "$ERR_LOG"
echo "输出：$OUT ($(wc -l < "$OUT") 行，$(du -h "$OUT" | cut -f1))"
