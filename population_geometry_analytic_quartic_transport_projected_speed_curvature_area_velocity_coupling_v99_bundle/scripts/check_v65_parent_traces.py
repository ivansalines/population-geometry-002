#!/usr/bin/env python3
"""Lightweight full-basis trace-only checks; not an equilibrium or Ritz replay."""
import argparse,io
from pathlib import Path
import pandas as pd
import numpy as np
import inspect_population_geometry_v65 as m
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent',required=True);p.add_argument('--output',required=True);a=p.parse_args()
parent=m.v59.Parent(a.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')));results=[];series=[]
for q in [216,1269]:
    row,b,r,x=m.v63.get_seed(parent,table,q,'close90');mu,V,_,_=m.v61.basis(b,float(row.multiplier),float(row.kappa_discrete));g=m.make(b,mu,V,m.ld(row.multiplier),5,1e-9);t=g.tail
    y=r[:,-1]*g.wl[:,-1];d=x[:,-1]*g.wl[:,-1];u=t.coefficients(y,8);v=t.action_series(u,d,8)
    for z in m.series_probe(t,y,d):series.append(dict(Q=q,**z))
    es=[];ts=[]
    for f in [1.,.5,.25]:
        c,dc,info=t.shell(f*y,f*d,40.);ef=np.linalg.norm(c-sum(f**k*u[k][:,0] for k in range(2,6)));et=np.linalg.norm(dc-sum(f**k*v[k][:,0] for k in range(2,6)));es.append(ef);ts.append(et)
        results.append(dict(Q=q,source='v58 base cropped 90 axial cells, not re-equilibrated',factor=f,field_error=float(ef),tangent_error=float(et),explicit_correction_norm=float(np.linalg.norm(c)),explicit_action_norm=float(np.linalg.norm(dc)),**info))
    print(q,'field ratios',np.array(es[:-1])/es[1:],'tangent ratios',np.array(ts[:-1])/ts[1:],flush=True)
    print(q,'coefficient norms order 1..8',[float(np.linalg.norm(u[k][:,0])) for k in range(1,9)],flush=True)
out=Path(a.output);out.mkdir(parents=True,exist_ok=True);pd.DataFrame(results).to_csv(out/'parent_trace_checks.csv',index=False);pd.DataFrame(series).to_csv(out/'parent_trace_series.csv',index=False)
