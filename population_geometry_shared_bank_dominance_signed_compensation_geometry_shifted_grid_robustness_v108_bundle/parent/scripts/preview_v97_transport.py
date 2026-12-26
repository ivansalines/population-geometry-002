"""Reproduce the v96 tangent-only preview with the frozen parent results."""
from pathlib import Path
import numpy as np
import pandas as pd
import hashlib,sys
ROOT=Path(__file__).resolve().parents[1]
KEY='Q group experiment geometry target_delta observable z target_channel'.split()
V=[f'v{i}' for i in range(24)]
def auth(p,syn=False):
    m=p/'output_sha256.txt'
    if not syn and m.read_bytes()!=(ROOT/'PARENT_V96_OUTPUT_SHA256.txt').read_bytes():raise ValueError('Wrong v96 manifest')
    for line in m.read_text().splitlines():
        h,n=line.split('  ',1)
        if hashlib.sha256((p/n).read_bytes()).hexdigest()!=h:raise ValueError(n)
    return hashlib.sha256(m.read_bytes()).hexdigest()
def split(r,h):
    a=float(r@r);b=float(h@h);dot=float(r@h);c=-2*dot;D=float((r-h)@(r-h))
    if min(a,b,D)<1e-22:raise ValueError('Unresolved tangent direction')
    return dict(regular_sq=a,hard_sq=b,transport_cross=c,relative_sq=D,tangent_angle_deg=np.degrees(np.arccos(np.clip(dot/np.sqrt(a*b),-1,1))),regular_share=a/D,hard_share=b/D,cross_share=c/D,closure=abs(a+b+c-D)/D,fixed_over_moving=D/a,reference_only_increase=b/a,cross_increase=c/a)
def tangents(t):
    if set(t.quantity)!={'hard_d','regular_d','relative_d','regular_c','hard_c'} or len(t)!=5:raise ValueError('v96 tangent set incomplete')
    return {row.quantity:row[V].to_numpy(float) for _,row in t.iterrows()}
if __name__=='__main__':
    p=Path(sys.argv[1]);auth(p);out=[]
    st=pd.read_csv(p/'stiffness.csv',float_precision='round_trip').set_index(KEY)
    for key,t in pd.read_csv(p/'tangents.csv',float_precision='round_trip').groupby(KEY):
        w=tangents(t);e=t.error.iloc[0];row=st.loc[key];bal=split(w['regular_d']/e,w['hard_d']/e)
        assert abs(bal['fixed_over_moving']-row.K_fixed/row.K_theta)<1e-8
        out.append(dict(**dict(zip(KEY,key)),error=e,eta0=row.eta0,B=row.gap_quadratic,K_fixed=row.K_fixed,K_moving=row.K_theta,**bal))
    pd.DataFrame(out).to_csv(sys.argv[2],index=False)
