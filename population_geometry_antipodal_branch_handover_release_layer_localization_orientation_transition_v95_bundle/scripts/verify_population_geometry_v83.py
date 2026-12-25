#!/usr/bin/env python3
"""Independent physical solves of selected v83 directions (not Gram evaluation)."""
import argparse, io, json, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
import inspect_population_geometry_v82 as v82
import inspect_population_geometry_v83 as v83
v70,v71,v66,v72,v80=v82.v70,v82.v71,v82.v66,v82.v72,v82.v80
ROOT=Path(__file__).resolve().parents[1]

def verify(P,rows):
    out=[]; y,p,phi,md,_=v71.locate_free(P);jets=v70.jets(P,y,p,phi,md,order=4); a=md['square_root_factor'];h=P.h; z=(np.arange(P.shape[1])+1)*h
    V=P.sh.V.copy();V*=np.sign(V[np.argmax(abs(V),axis=0),np.arange(V.shape[1])])[None,:]
    for d,rr in rows.groupby('target_delta'):
        states=[]
        def state(t):return v70.local_state(P,jets,a*t)
        for branch in (-1,1):
            t0=np.sqrt(d);r=branch*brentq(lambda r:p-state(branch*r)[1]-d,.6*t0,1.5*t0,xtol=2e-11,rtol=1e-12)
            yy,pp,mm,ph,ell,pr,e=state(r);states.append((branch,yy,pp,mm['generalized_gap'],ph,ell,pr,e,P.deriv(yy)))
        for row in rr.itertuples(index=False):
            j=int(row.target_channel);c=np.array([getattr(row,f'c{i}') for i in range(6)]);center=row.source_center; env=np.maximum(1-((z-center)/.5)**2,0)**2
            F=np.stack([(V[:,k,None]*env[None,:]).ravel() for k in range(6)],axis=1);F/=np.linalg.norm(F,axis=0)
            fields,checks=v82.solve(P,states,phi,F@c);u=fields[v82.OBS.index(row.observable)];M=(V.T@u.reshape(P.shape)).T/np.sqrt(h);av=v80.slice_at(M.T,z,row.z);mask=np.arange(V.shape[1])!=j;tail=z>center+.5+1e-10
            actual={};predicted={}
            for region,ar in [('slice',av[None,:]),('tail',M[tail]*np.sqrt(h)),('whole',M*np.sqrt(h))]:
                t=np.linalg.norm(ar[:,j]);cc=np.linalg.norm(ar[:,mask]);actual[region+'_target_norm']=t;actual[region+'_complement_norm']=cc;actual[region+'_leakage']=cc/t if t else np.nan
                for suffix,val in [('target_norm',t),('complement_norm',cc),('leakage',cc/t if t else np.nan)]:predicted['predicted_'+region+'_'+suffix]=getattr(row,region+'_'+suffix)
            ref=np.array([getattr(row,f'y{i}') for i in range(6)]); out.append(dict(**{k:getattr(row,k) for k in v83.KEY+['target_channel','region','min_efficiency','optimizer_status']},**actual,**predicted,visible_vector_relative_error=np.linalg.norm(av[:6]-ref)/max(np.linalg.norm(av[:6]),1e-300),max_physical_error=max(x[3] for x in checks),**{f'c{i}':c[i] for i in range(6)}))
        print('V83 INDEPENDENT LEVEL',d,len(rr),flush=True)
    return out

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parent',default='population_geometry_v58');ap.add_argument('--out-dir',default='population_geometry_v83');ap.add_argument('--self-test',action='store_true');args=ap.parse_args();out=Path(args.out_dir)
    for line in (out/'output_sha256.txt').read_text().splitlines():
        h,n=line.split('  ',1);assert v83.sha((out/n).read_bytes())==h,n
    f=pd.read_csv(out/'frontier.csv');f=f[f.observable=='regular_orthogonal_odd'];f=f[f.target_channel.isin([0,2,5])&f.min_efficiency.isin([.1,.5])]
    if args.self_test:f=f[(f.source_center==6)&(f.z==10)&(f.target_delta==.036)]
    else:
        # Both grids at delta .036; most selective near-fold example at delta .006.
        f=f[((f.source_center==6)&(f.z==10)&(f.target_delta==.036))|((f.Q==1269)&(f.group=='base')&(f.geometry=='reference')&(f.target_delta==.006)&(f.source_center==8)&(f.z==14)&(f.target_channel==0))]
    assert len(f)>0
    rows=[]
    if args.self_test:
        gaps,V=np.linalg.eigh(np.diag([.10,.15,.25,.4,.6,.8])+np.diag([-0.025]*5,1)+np.diag([-0.025]*5,-1));trace=np.array([.1,.035,.02,.012,.008,.004])
        for geo,g in f.groupby('geometry'):
            h=.1 if geo=='reference' else .2;P=v71.make_problem(V,gaps,np.sqrt(h)*np.ones(6),h,12.,trace,2.,trace);rows+=verify(P,g)
    else:
        parent=v66.v65.v59.Parent(args.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')));mf=(ROOT/'PARENT_V71_OUTPUT_SHA256.txt').read_bytes();assert v83.sha(mf)==v72.MAN71;expected={n:h for h,n in (l.split('  ',1) for l in mf.decode().splitlines())};assert v83.sha((ROOT/'PARENT_V71_FROZEN_FOLDS.csv').read_bytes())==expected['folds.csv'];seed=pd.read_csv(ROOT/'PARENT_V71_FROZEN_FOLDS.csv')
        for (q,case),g in f.groupby(['Q','group']):
            ref=seed.query('Q==@q and group==@case and grid=="h"').iloc[0];row,b,r,x=v66.v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);assert abs(lam-ref.multiplier)<1e-10;mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));h=b.dz
            for geo,gg in g.groupby('geometry'):
                hh=h/4 if geo=='reference' else h/2;w=b.w[:,0]*np.sqrt(hh/h);P=v71.make_problem(V,mu-lam,w,hh,float(ref.shell_length)-hh*1e-8,np.asarray(r[:,-1],float),float(ref.radius_scale),np.asarray(x[:,-1],float));rows+=verify(P,gg);del P
    df=pd.DataFrame(rows);df.to_csv(out/'independent_checks.csv',index=False)
    assert df.max_physical_error.max()<1e-7 and df.visible_vector_relative_error.max()<1e-3
    rep=json.loads((out/'run_report.json').read_text());rep['rows']['independent_checks']=len(df);rep['independent_checks']=dict(max_physical_error=float(df.max_physical_error.max()),max_visible_vector_relative_error=float(df.visible_vector_relative_error.max()),scope='Sampled direct solves, not full frontier verification');(out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n')
    with (out/'SCIENTIFIC_REPORT.md').open('a') as h:h.write('\n## Independent physical solves\n'+json.dumps(rep['independent_checks'],indent=2)+'\n')
    (out/'output_sha256.txt').write_text(''.join(f'{v83.sha(x.read_bytes())}  {x.name}\n' for x in sorted(out.iterdir()) if x.is_file() and x.name!='output_sha256.txt'));print('V83 INDEPENDENT PASS',len(df),rep['independent_checks'],flush=True)
if __name__=='__main__':main()
