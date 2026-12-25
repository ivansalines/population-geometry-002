#!/usr/bin/env bash
set -euo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
(cd "$ROOT" && sha256sum -c SOURCE_SHA256.txt)
export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-1}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
export MKL_NUM_THREADS=${MKL_NUM_THREADS:-1}
export PYTHONDONTWRITEBYTECODE=1
exec "${PYTHON_BIN:-python3}" "$ROOT/scripts/inspect_population_geometry_v58.py" "$@"
