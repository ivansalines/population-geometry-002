#!/usr/bin/env bash
# Verified run and compact sendback, launched from the folder with the v58 parent.
set -euo pipefail
B=$(cd -- "$(dirname -- "$0")/.." && pwd)
export PYTHON_BIN=${PYTHON_BIN:-python3.13}
export OPENBLAS_NUM_THREADS=1
NAME=$(basename "$B")
OUT=population_geometry_v100
ARCHIVE=${NAME%_bundle}_sendback.zip
ARGS=()
if [[ ${1:-} == --self-test ]]; then
    OUT=synthetic_v100
    ARCHIVE=${NAME%_bundle}_synthetic_sendback.zip
    ARGS+=(--self-test)
    shift
else
    if [[ -d population_geometry_v84 ]]; then ARGS+=(--parent-v84 population_geometry_v84); fi
    if [[ -d population_geometry_v99 ]]; then ARGS+=(--parent-v99 population_geometry_v99); fi
    ARGS+=(--parent "${V58_PARENT:-population_geometry_v58}")
fi
if (($#)); then echo 'Usage: run_verified.sh [--self-test]' >&2; exit 2; fi
if [[ -e "$OUT" || -e "$OUT.log" || -e "$ARCHIVE" ]]; then
    echo "Output already exists. Run from a fresh directory or use the separate commands in README.md." >&2
    exit 2
fi
bash "$B/scripts/run_on_server.sh" "${ARGS[@]}" --verify --out-dir "$OUT" 2>&1 | tee "$OUT.log"
bash "$B/scripts/make_sendback.sh" "$OUT" "$OUT.log"
