"""Preserve original lines from the two required v84 CSVs after checking their complete hashes."""
import argparse,csv,hashlib
from pathlib import Path
from zipfile import ZipFile
ROOT=Path(__file__).resolve().parents[1]
def select(src,dest):
    archive=ZipFile(src) if src.is_file() else None
    def read(n):return archive.read('population_geometry_v84/'+n) if archive else (src/n).read_bytes()
    mf=(ROOT/'PARENT_V84_OUTPUT_SHA256.txt').read_bytes()
    if read('output_sha256.txt')!=mf:raise ValueError('v84 manifest differs')
    hashes={n:h for h,n in (s.split('  ',1) for s in mf.decode().splitlines())}
    def cols(r):return (int(r['Q']),r['group'],r['experiment'],r['geometry'],float(r['target_delta']),r['observable'],float(r['z']))
    with (ROOT/'v98_measured/release.csv').open() as fp:
        keys={cols(r)+(int(r['target_channel']),) for r in csv.DictReader(fp)}
    dest.mkdir(exist_ok=True,parents=True)
    for name in ['bank_matrices.csv','gram_matrices.csv']:
        raw=read(name)
        if hashlib.sha256(raw).hexdigest()!=hashes[name]:raise ValueError(name)
        lines=raw.splitlines(keepends=True)
        selected=[lines[0]]
        for r,line in zip(csv.DictReader([v.decode() for v in lines]),lines[1:]):
            if name.startswith('bank'):
                keep=cols(r) in {k[:-1] for k in keys}
            else:keep=r['region']=='whole' and cols(r)+(int(r['target_channel']),) in keys
            if keep:selected.append(line)
        if len(selected)!=1+len(keys)*(144 if name.startswith('bank') else 300):raise ValueError(name+' row count')
        (dest/name).write_bytes(b''.join(selected))
        print(name,len(selected)-1,hashlib.sha256((dest/name).read_bytes()).hexdigest())
    entries=['bank_matrices.csv','gram_matrices.csv']
    (dest/'output_sha256.txt').write_text(''.join(hashlib.sha256((dest/n).read_bytes()).hexdigest()+'  '+n+'\n' for n in entries))
    if archive:archive.close()
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('parent',type=Path);ap.add_argument('dest',type=Path)
    a=ap.parse_args();select(a.parent,a.dest)
