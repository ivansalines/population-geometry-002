#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
base=$(cd "$(dirname "$0")/.." && pwd)
name=population_geometry_v109
args=()
case "${1:-}" in
 --preflight) name=${name}_preflight; args=(--preflight);;
 "") ;;
 *) echo "Use --preflight or no argument"; exit 2;;
esac
zipname="$(basename "$base" _bundle)${name#population_geometry_v109}_sendback.zip"
for f in "$name" "$name.log" "$zipname"; do [[ ! -e "$f" ]] || { echo "Existing $f, choose a fresh directory"; exit 1; }; done
(cd "$base"; sha256sum -c --quiet SOURCE_SHA256.txt)
"${PYTHON_BIN:-python3}" -u "$base/scripts/inspect_population_geometry_v109.py" "${args[@]}" --out-dir "$name" 2>&1 | tee "$name.log"
cp -r "$base"/{scripts,design108.json,design109.json,SOURCE_SHA256.txt,README.md,requirements.txt,csv_dictionary.json} "$name/"
cp "$name.log" "$name/"
(cd "$name"; find . -type f ! -name output_sha256.txt -print0 | sort -z | xargs -0 sha256sum > output_sha256.txt)
zip -qr "$zipname" "$name"
echo "V109 VERIFIED $zipname"
