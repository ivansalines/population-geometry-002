#!/usr/bin/env python3
"""Independent physical replay of selected frozen and recovered v85 combinations."""
import argparse, io, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
import inspect_population_geometry_v84 as v84
import inspect_population_geometry_v85 as v85
ROOT=v85.ROOT; v70,v71,v66,v72,v80=v84.v70,v84.v71,v84.v66,v84.v72,v84.v80
norm=np.linalg.norm

def verify(P,group,geometry,d,zz,j,ab,re,rob,out):
    def select(df):
        return df[(df.Q==group['Q'])&(df.group==group['group'])&(df.geometry==geometry)&np.isclose(df.target_delta,d)&np.isclose(df.z,zz)&(df.target_channel==j)&(df.region=='whole')&np.isclose(df.min_efficiency,.1)]
    aa=select(ab);rr=select(re);bb=select(rob);assert len(aa)==15
    y,p,phi,md,_=v71.locate_free(P);jets=v70.jets(P,y,p,phi,md,order=4);a=md['square_root_factor'];h=P.h;z=(np.arange(P.shape[1])+1)*h
    V=P.sh.V.copy();V*=np.sign(V[np.argmax(abs(V),axis=0),np.arange(V.shape[1])])[None,:]; Fsrc,err=v84.source_bank(V,z);tail=z>8.5+1e-10;assert tail.any()
    states=[]
    def state(t):return v70.local_state(P,jets,a*t)
    for branch in (-1,1):
        t0=np.sqrt(d);r=branch*brentq(lambda r:p-state(branch*r)[1]-d,.6*t0,1.5*t0,xtol=2e-11,rtol=1e-12); yy,pp,mm,ph,ell,pr,e=state(r);states.append((branch,yy,pp,mm['generalized_gap'],ph,ell,pr,e,P.deriv(yy)))
    meta=dict(**group,geometry=geometry,target_delta=d,z=zz,target_channel=j,region='whole',min_efficiency=.1)
    cases=[]
    for mask in (15,14,13,11,7):
        r=aa[aa['mask']==mask].iloc[0];cases.append(('frozen',mask,r[v85.CC].to_numpy(float),r))
        if mask!=15:
            r=rr[rr['mask']==mask].iloc[0]
            if r.feasible:cases.append(('recovery',mask,r[v85.CC].to_numpy(float),r))
    b=bb[(bb.measurement_region=='whole')&np.isclose(bb.error,.01)].iloc[0];r=aa[aa['mask']==15].iloc[0];c=r[v85.CC].to_numpy(float);c*=np.repeat([1.01 if s=='+' else .99 for s in b.worst_vertex],6);cases.append(('block_error_1pct',15,c,None))
    for mode,mask,c,row in cases:
        fields,checks=v84.v82.solve(P,states,phi,Fsrc@c);actual=(V.T@fields[-1].reshape(P.shape)).T/np.sqrt(h);av=v80.slice_at(actual.T,z,zz);off=np.arange(V.shape[1])!=j
        rec=dict(**meta,mode=mode,mask=mask,source_norm=norm(Fsrc@c),max_physical_error=max(x[3] for x in checks),source_metric_error=err,**dict(zip(v85.CC,c)))
        for reg,ar in [('slice',av[None,:]),('tail',actual[tail]*np.sqrt(h)),('whole',actual*np.sqrt(h))]:
            t=norm(ar[:,j]);n=norm(ar[:,off]);val=v85.ratio(n,t);ref=(row[reg+'_leakage'] if row is not None else (b.vertex_max_leakage if reg=='whole' else np.nan));rec.update({reg+'_actual_leakage':val,reg+'_predicted_leakage':ref,reg+'_absolute_leakage_error':abs(val-ref),reg+'_actual_target_norm':t,reg+'_predicted_target_norm':row[reg+'_target_norm'] if row is not None else np.nan})
        out.append(rec)
    print('V85 INDEPENDENT LEVEL',meta,len(cases),flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parent',default='population_geometry_v58');ap.add_argument('--out-dir',default='population_geometry_v85');ap.add_argument('--self-test',action='store_true');args=ap.parse_args();out=Path(args.out_dir)
    # Verify v85 outputs before using coefficients; do not silently overwrite previous direct checks.
    for line in (out/'output_sha256.txt').read_text().splitlines():
        h,n=line.split('  ',1);assert v85.sha((out/n).read_bytes())==h,n
    assert not (out/'independent_checks.csv').exists()
    ab,re,rob=[pd.read_csv(out/(n+'.csv')) for n in ('ablation','recovery','robustness')];data=[]
    if args.self_test:
        gaps,V=np.linalg.eigh(np.diag([.10,.15,.25,.4,.6,.8])+np.diag([-0.025]*5,1)+np.diag([-0.025]*5,-1));trace=np.array([.1,.035,.02,.012,.008,.004]);h=.1;P=v71.make_problem(V,gaps,np.sqrt(h)*np.ones(6),h,12.,trace,2.,trace);verify(P,dict(Q=0,group='synthetic',experiment='frozen_trace'),'reference',.036,10.,0,ab,re,rob,data)
    else:
        parent=v66.v65.v59.Parent(args.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')));mf=(ROOT/'PARENT_V71_OUTPUT_SHA256.txt').read_bytes();assert v85.sha(mf)==v72.MAN71;expected={n:h for h,n in (l.split('  ',1) for l in mf.decode().splitlines())};assert v85.sha((ROOT/'PARENT_V71_FROZEN_FOLDS.csv').read_bytes())==expected['folds.csv'];seed=pd.read_csv(ROOT/'PARENT_V71_FROZEN_FOLDS.csv')
        for q in (216,1269):
            for case in ('close90','base'):
                group=dict(Q=q,group=case,experiment='frozen_trace');ref=seed.query('Q==@q and group==@case and grid=="h"').iloc[0];row,b,r,x=v66.v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);assert abs(lam-ref.multiplier)<1e-10;mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));h=b.dz;hh=h/4;w=b.w[:,0]*np.sqrt(hh/h);P=v71.make_problem(V,mu-lam,w,hh,float(ref.shell_length)-hh*1e-8,np.asarray(r[:,-1],float),float(ref.radius_scale),np.asarray(x[:,-1],float));verify(P,group,'reference',.036,10.,0,ab,re,rob,data)
                if q==1269 and case=='base':verify(P,group,'reference',.006,14.,0,ab,re,rob,data)
                del P
    df=pd.DataFrame(data);mx=float(df.max_physical_error.max());err=float(df[[r+'_absolute_leakage_error' for r in v85.REGIONS]].max().max());assert mx<1e-7 and err<1e-3,(mx,err)
    df.to_csv(out/'independent_checks.csv',index=False);rep=json.loads((out/'run_report.json').read_text());rep['independent_checks']=dict(rows=len(df),max_physical_error=mx,max_absolute_leakage_error=err,scope='sampled target 0 only, fixed states');rep['rows']['independent_checks']=len(df);(out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n');
    with (out/'SCIENTIFIC_REPORT.md').open('a') as f:f.write('\n## Independent physical checks\n'+json.dumps(rep['independent_checks'],indent=2)+'\n')
    v85.write_manifest(out);print('V85 INDEPENDENT PASS',rep['independent_checks'],flush=True)
if __name__=='__main__':main()
