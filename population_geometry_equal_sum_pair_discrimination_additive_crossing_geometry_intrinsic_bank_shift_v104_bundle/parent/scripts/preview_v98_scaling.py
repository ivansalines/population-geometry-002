"""Descriptive window fits from v97 alone, separate from the analytic v98 jets."""
from pathlib import Path
import numpy as np
import pandas as pd
import hashlib,sys
from preview_v97_transport import KEY,ROOT
def auth97(p,syn=False):
    m=p/'output_sha256.txt'
    if not syn and m.read_bytes()!=(ROOT/'PARENT_V97_OUTPUT_SHA256.txt').read_bytes():raise ValueError('Wrong v97 manifest')
    for line in m.read_text().splitlines():
        h,n=line.split('  ',1)
        if hashlib.sha256((p/n).read_bytes()).hexdigest()!=h:raise ValueError(n)
    return hashlib.sha256(m.read_bytes()).hexdigest()
def preview(p):
    auth97(p)
    start=pd.read_csv(p/'transport.csv',float_precision='round_trip').set_index(KEY)
    finite=pd.read_csv(p/'finite_transport.csv',float_precision='round_trip')
    rows=[]
    for key,t in finite.groupby(KEY):
        s=start.loc[key];a,b,c=s.regular_sq,s.hard_sq,-s.transport_cross/2
        C2=.5*np.sqrt(b*(a*b-c*c))
        for lo in [.0001,.0002]:
            f=t[(t.gain_offset>=lo)&(t.gain_offset<=10*lo)]
            h=f.gain_offset.to_numpy();tr=f.transverse.to_numpy();path=f.via_release_difference.to_numpy()
            assert len(f)==4
            def slope(x):return np.polyfit(np.log(h),np.log(x),1)[0]
            t1=np.polynomial.polynomial.polyfit(h,tr/h,2)[0]
            c3=np.polynomial.polynomial.polyfit(h,path/h**2-C2,2)[1]
            # Scalar v97 velocity observations suffice to estimate the leading split.
            def first(y,y0):
                return np.polynomial.polynomial.polyfit(h/h.max(),(y-y0)/h,2)[0]
            gr=first(np.sqrt(f.regular_sq.to_numpy()/a),1.)
            gh=first(np.sqrt(f.hard_sq.to_numpy()/b),1.)
            phi=np.deg2rad(s.tangent_angle_deg)
            dp=first(np.deg2rad(f.tangent_angle_deg.to_numpy()),phi)
            pace=C2*(gr+3*gh)/2
            bend=.5*C2*dp/np.tan(phi)
            rows.append(dict(**dict(zip(KEY,key)),h_min=lo,h_max=lo*10,T1_fit=t1,C2=C2,C3_fit=c3,C3_pace_fit=pace,C3_bend_fit=bend,angle_rate_fit=dp,split_difference=c3-pace-bend,transverse_power=slope(tr),path_power=slope(path),residual_power=slope(np.abs(path-C2*h**2)),min_path_over_step=min(path/f.velocity_change.to_numpy())))
    return pd.DataFrame(rows)
if __name__=='__main__':preview(Path(sys.argv[1])).to_csv(sys.argv[2],index=False)
