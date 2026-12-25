"""Finite samples from the parent, no new branch optimization."""
import sys,hashlib
from pathlib import Path
import pandas as pd
import numpy as np
p=Path(sys.argv[1]);m=p/'output_sha256.txt'
assert m.read_bytes()==(Path(__file__).resolve().parents[1]/'PARENT_V95_OUTPUT_SHA256.txt').read_bytes()
for line in m.read_text().splitlines():
    h,n=line.split('  ',1);assert hashlib.sha256((p/n).read_bytes()).hexdigest()==h
a=pd.read_csv(p/'handover.csv',float_precision='round_trip')
a=a[a.gain_offset.isin([1e-5,1e-4,5e-4,.002])].copy()
a['K_finite']=a.ratio_gap/np.deg2rad(a.witness_angle_aligned)**2
a[['Q','z','target_delta','error','gain_offset','ratio_gap','witness_angle_aligned','K_finite']].to_csv(sys.argv[2],index=False)
