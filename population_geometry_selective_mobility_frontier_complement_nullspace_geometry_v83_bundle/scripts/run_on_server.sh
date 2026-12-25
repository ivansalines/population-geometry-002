#!/usr/bin/env bash
set -euo pipefail
B=$(cd -- "$(dirname -- "$0")/.." && pwd)
(cd "$B" && sha256sum -c SOURCE_SHA256.txt)
export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-1}
PY=${PYTHON_BIN:-python3}
OUT=population_geometry_v83; PARENT=population_geometry_v58; VERIFY=0; SYN=0; ARGS=()
while (($#)); do
  case "$1" in
    --parent) PARENT="$2"; shift 2;;
    --verify) VERIFY=1; shift;;
    --out-dir) OUT="$2"; ARGS+=("$1" "$2"); shift 2;;
    --self-test) SYN=1; ARGS+=("$1"); shift;;
    *) ARGS+=("$1"); shift;;
  esac
done
"$PY" "$B/scripts/inspect_population_geometry_v83.py" "${ARGS[@]}"
if ((VERIFY)); then
  if ((SYN)); then "$PY" "$B/scripts/verify_population_geometry_v83.py" --self-test --out-dir "$OUT"
  else "$PY" "$B/scripts/verify_population_geometry_v83.py" --parent "$PARENT" --out-dir "$OUT"; fi
fi
