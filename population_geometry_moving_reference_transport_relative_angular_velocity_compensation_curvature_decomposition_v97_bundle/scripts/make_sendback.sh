#!/usr/bin/env bash
set -euo pipefail
B=$(cd -- "$(dirname -- "$0")/.." && pwd)
OUT=${1:-population_geometry_v97}
LOG=${2:-population_geometry_v97.log}
NAME=$(basename "$B")
"${PYTHON_BIN:-python3}" - "$B" "$OUT" "$LOG" "${NAME%_bundle}_sendback.zip" <<'PY'
import sys,zipfile,hashlib
from pathlib import Path
b,o,l,a=map(Path,sys.argv[1:]);assert l.is_file();assert o.is_dir()
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
for line in (o/'output_sha256.txt').read_text().splitlines():
    h,p=line.split('  ',1);assert sha(o/p)==h,p
rows=[];omitted=[]
with zipfile.ZipFile(a,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    def add(f,n):z.write(f,n);rows.append((sha(f),n))
    for f in sorted(o.rglob('*')):
        if not f.is_file():continue
        n=str(Path(o.name)/f.relative_to(o))
        if f.suffix in ('.npz','.zip'):omitted.append(f'{sha(f)}  {n}');continue
        add(f,n)
    for f in sorted(b.rglob('*')):
        if not f.is_file() or '__pycache__' in f.parts or f.suffix in ('.npz','.zip','.html'):continue
        add(f,str(Path(b.name)/f.relative_to(b)))
    add(l,l.name)
    s='\n'.join(omitted)+'\n' if omitted else '# No output arrays omitted.\n';z.writestr('omitted_server_arrays.txt',s);rows.append((hashlib.sha256(s.encode()).hexdigest(),'omitted_server_arrays.txt'))
    z.writestr('sendback_sha256.txt',''.join(f'{h}  {n}\n' for h,n in rows))
with zipfile.ZipFile(a) as z:assert z.testzip() is None
print(f'{a}: {a.stat().st_size} bytes, verified; {len(omitted)} arrays retained on server only')
PY
