#!/usr/bin/env bash
set -euo pipefail
B=$(cd -- "$(dirname -- "$0")/.." && pwd)
OUT=${1:-population_geometry_v59}
LOG=${2:-population_geometry_v59.log}
NAME=$(basename "$B")
ARCHIVE="${NAME%_bundle}_sendback.zip"
"${PYTHON_BIN:-python3}" - "$B" "$OUT" "$LOG" "$ARCHIVE" <<'PY'
import sys,zipfile,hashlib
from pathlib import Path
b,o,l,a=map(Path,sys.argv[1:]); assert l.is_file(); assert o.is_dir()
for line in (o/'output_sha256.txt').read_text().splitlines():
    h,p=line.split('  ',1); assert hashlib.sha256((o/p).read_bytes()).hexdigest()==h,p
# Source manifest describes the full original bundle. Also make a manifest for the actual sendback contents.
with zipfile.ZipFile(a,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    rows=[]
    for f in sorted(o.rglob('*')):
        if f.is_file():
            assert f.suffix not in ('.npz','.zip'),f
            name=str(Path(o.name)/f.relative_to(o));z.write(f,name);rows.append((hashlib.sha256(f.read_bytes()).hexdigest(),name))
    for f in sorted(b.rglob('*')):
        if not f.is_file() or 'preflight' in f.relative_to(b).parts or '__pycache__' in f.parts:continue
        name=str(Path(b.name)/f.relative_to(b));z.write(f,name);rows.append((hashlib.sha256(f.read_bytes()).hexdigest(),name))
    z.write(l,l.name);rows.append((hashlib.sha256(l.read_bytes()).hexdigest(),l.name))
    z.writestr('sendback_sha256.txt',''.join(f'{h}  {n}\n' for h,n in rows))
with zipfile.ZipFile(a) as z:assert z.testzip() is None
print(f'{a}: {a.stat().st_size} bytes, verified')
PY
