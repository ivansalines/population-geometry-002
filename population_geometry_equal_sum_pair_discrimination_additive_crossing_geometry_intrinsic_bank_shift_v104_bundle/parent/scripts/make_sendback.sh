#!/usr/bin/env bash
set -euo pipefail
B=$(cd -- "$(dirname -- "$0")/.." && pwd)
OUT=${1:-population_geometry_v100}
LOG=${2:-population_geometry_v100.log}
NAME=$(basename "$B")
"${PYTHON_BIN:-python3}" - "$B" "$OUT" "$LOG" "${NAME%_bundle}_sendback.zip" <<'PY'
import sys,zipfile,hashlib,json
from pathlib import Path
b,o,l,a=map(Path,sys.argv[1:]);assert l.is_file();assert o.is_dir()
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
for line in (o/'output_sha256.txt').read_text().splitlines():
    h,p=line.split('  ',1);assert sha(o/p)==h,p
report=json.loads((o/'run_report.json').read_text())
assert report['classification']=='WEIGHTED_ARCLENGTH_QUARTIC_ZERO_LOCUS_V100'
assert report['consistent']==len((o/'banks.csv').read_text().splitlines())-1
if report['arguments']['self_test']:
    a=a.with_name(a.name[:-len('_sendback.zip')]+'_synthetic_sendback.zip')
if a.exists():raise SystemExit('Existing archive: '+str(a))
rows=[];omitted=[]
with zipfile.ZipFile(a,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    def add(f,n):z.write(f,n);rows.append((sha(f),n))
    for f in sorted(o.rglob('*')):
        if not f.is_file():continue
        n=str(Path(o.name)/f.relative_to(o))
        if f.suffix in ('.npz','.zip'):omitted.append(f'{sha(f)}  {n}');continue
        add(f,n)
    # Keep all scripts, live parents and the fixtures needed to replay v100.
    # Older, unused preflight outputs and the regenerable board stay in the original ZIP.
    manifest=(b/'SOURCE_SHA256.txt').read_text()
    kept=[]
    for line in manifest.splitlines():
        h,path=line.split('  ',1)
        rel=Path(path);parts=rel.parts;f=b/rel
        if rel.suffix=='.html':continue
        if parts[0]=='preflight' and rel.suffix=='.png':continue
        if parts[0].startswith('parent_v') and parts[0] not in ('parent_v96_preflight','parent_v97_preflight','parent_v98_preflight','parent_v99_preflight'):continue
        assert sha(f)==h,path
        add(f,str(Path(b.name)/rel));kept.append(line)
    def put(n,s):
        z.writestr(n,s);rows.append((hashlib.sha256(s.encode()).hexdigest(),n))
    put(b.name+'/SOURCE_SHA256.txt','\n'.join(kept)+'\n')
    put('original_source_sha256.txt',manifest)
    add(l,l.name)
    s='\n'.join(omitted)+'\n' if omitted else '# No output arrays omitted.\n';z.writestr('omitted_server_arrays.txt',s);rows.append((hashlib.sha256(s.encode()).hexdigest(),'omitted_server_arrays.txt'))
    z.writestr('sendback_sha256.txt',''.join(f'{h}  {n}\n' for h,n in rows))
with zipfile.ZipFile(a) as z:assert z.testzip() is None
print(f'{a}: {a.stat().st_size} bytes, verified; {len(omitted)} arrays retained on server only')
PY
