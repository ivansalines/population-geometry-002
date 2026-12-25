#!/usr/bin/env python3
"""Light targeted authentic-trace replay: Newton, real arclength and optional complex loop."""
import argparse
from pathlib import Path
import io
import numpy as np
import pandas as pd
import inspect_population_geometry_v67 as v
p=argparse.ArgumentParser();p.add_argument('--parent',required=True);p.add_argument('--parent-v66',required=True);p.add_argument('--out-dir',required=True);p.add_argument('--q',type=int,default=216);p.add_argument('--case',default='close90');p.add_argument('--complex',action='store_true');a=p.parse_args()
v.selftest();bd,fit,_=v.auth66(a.parent_v66);parent=v.v66.v65.v59.Parent(a.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')));row,b,r,x=v.v66.v65.v63.get_seed(parent,table,a.q,a.case);lam=float(row.multiplier);mu,V,_,_=v.v66.v65.v61.basis(b,lam,float(row.kappa_discrete));t=np.exp(-2*np.arcsinh(b.dz*np.sqrt(mu-lam)/2));w=b.w[:,0];R=float(fit.query('Q==@a.q and case==@a.case and observable=="field_face" and window==8').iloc[0].radius_estimate);P=v.Problem(v.v66.Shell(V,t,w,b.dz,40.),np.asarray(r[:,-1]*w,float),R,np.asarray(x[:,-1]*w,float));a.arc_step=.055;a.arc_min=2e-5;a.max_steps=100;a.post_steps=7;a.max_p=1.5;a.mode_stride=10;a.skip_complex=not a.complex;a.angles=[.5];a.order=24
out=Path(a.out_dir);out.mkdir(parents=True,exist_ok=False)
ans=v.continuation(P,a);ss=v.series(P,a)
for name,rows in zip(['arc','folds','fixed_newton','complex_probes','local_scaling','complex_loops','coefficients','radius_fits','pade_candidates'],(*ans,*ss)):pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False)
print('V67 TRACE REPLAY',a.q,a.case,ans[1],flush=True)
