#!/usr/bin/env bash
set -euo pipefail
B=$(cd -- "$(dirname -- "$0")/.." && pwd)
(cd "$B" && sha256sum -c SOURCE_SHA256.txt)
export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-1}
PY=${PYTHON_BIN:-python3}
VERIFY=0; P=population_geometry_v58; OUT=population_geometry_v86; SUBSET=0; SYN=0; ARGS=()
while (($#)); do
  case "$1" in
    --verify) VERIFY=1; shift;;
    --parent) P="$2"; shift 2;;
    --out-dir) OUT="$2"; shift 2;;
    --subset) SUBSET=1; ARGS+=("$1"); shift;;
    --self-test) SYN=1; ARGS+=("$1"); shift;;
    *) ARGS+=("$1"); shift;;
  esac
done
if ((VERIFY && SUBSET && !SYN)); then echo 'Real --verify requires full scan (not --subset)' >&2; exit 2; fi
"$PY" "$B/scripts/inspect_population_geometry_v86.py" "${ARGS[@]}" --out-dir "$OUT"
if ((VERIFY)); then
  if ((SYN)); then "$PY" "$B/scripts/verify_population_geometry_v86.py" --self-test --out-dir "$OUT";
  else "$PY" "$B/scripts/verify_population_geometry_v86.py" --parent "$P" --out-dir "$OUT"; fi
fi
