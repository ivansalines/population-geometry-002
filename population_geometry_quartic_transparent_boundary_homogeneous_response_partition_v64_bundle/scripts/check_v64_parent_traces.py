#!/usr/bin/env python3
"""Lightweight check of quartic map on v58 traces, not a v64 equilibrium or eigenvalue replay."""
import argparse,io,json
import pandas as pd
import numpy as np
import inspect_population_geometry_v64 as m
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent',required=True);p.add_argument('--output',required=True);p.add_argument('--already-authenticated',action='store_true');a=p.parse_args()
parent=m.v59.Parent(a.parent)
if not a.already_authenticated:parent.authenticate()
table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')));results=[]
for q in [216,1269]:
    row,b,r,x=m.v63.get_seed(parent,table,q,'close50');mu,V,_,_=m.v61.basis(b,float(row.multiplier),float(row.kappa_discrete));g=m.make(b,mu,V,m.ld(row.multiplier),4,1e-9);t=g.tail
    y=r[:,-1]*g.wl[:,-1];d=x[:,-1]*g.wl[:,-1];B,C,_,_=t.terms(y);D=t.quartic(y)[0];jd=t.quartic_action(y,d)
    V,w,h=t.V,t.w[:,None],t.h;u=V@((V.T@np.asarray(y,float))[:,None]*t.p);v=V@((V.T@np.asarray(d,float))[:,None]*t.p)
    u2=t.solve(h*h*u*u/w);v2=t.solve(2*h*h*u*v/w);j2=v2[:,0];j3=t.solve(h*h*(2*(v*u2+u*v2)/w-1.5*u*u*v/w**2))[:,0]
    es=[];ts=[]
    for f in [1.,.5,.25]:
        c,dc,info=t.shell(f*y,f*d,40.);ef=np.linalg.norm(c-f**2*B-f**3*C-f**4*D);et=np.linalg.norm(dc-f**2*j2-f**3*j3-f**4*jd);es.append(ef);ts.append(et)
        results.append(dict(Q=q,source='v58 base cropped 50 axial cells, not re-equilibrated',factor=f,field_error=float(ef),tangent_error=float(et),**info))
    print(q,'field ratios',np.array(es[:-1])/es[1:],'tangent ratios',np.array(ts[:-1])/ts[1:],flush=True)
pd.DataFrame(results).to_csv(a.output,index=False)
