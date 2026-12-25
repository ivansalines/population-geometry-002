#!/usr/bin/env python3
"""Sample independent physical reconstructions of final feasible source and adversarial witness."""
import argparse,io,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
import verify_population_geometry_v87 as parent
v84=parent.v84;v85=parent.v85;v86=parent.v86
v70,v71,v66,v72,v80=parent.v70,parent.v71,parent.v66,parent.v72,parent.v80
ROOT=parent.ROOT;norm=np.linalg.norm
def verify(P,group,delta,rows,data):
    if rows.empty:return
    y,p,phi,md,_=v71.locate_free(P);jets=v70.jets(P,y,p,phi,md,order=4);a=md['square_root_factor'];h=P.h;z=(np.arange(P.shape[1])+1)*h
    V=P.sh.V.copy();V*=np.sign(V[np.argmax(abs(V),axis=0),np.arange(V.shape[1])])[None,:];Fsrc,err=v84.source_bank(V,z);states=[]
    def state(t):return v70.local_state(P,jets,a*t)
    for branch in (-1,1):
        t0=np.sqrt(delta);r=branch*brentq(lambda r:p-state(branch*r)[1]-delta,.6*t0,1.5*t0,xtol=2e-11,rtol=1e-12); yy,pp,mm,ph,ell,pr,e=state(r);states.append((branch,yy,pp,mm['generalized_gap'],ph,ell,pr,e,P.deriv(yy)))
    for row in rows.itertuples(index=False):
        c=np.array([getattr(row,n) for n in v86.CC]);w=np.array([getattr(row,f'd{i}') for i in range(24)]);j=int(row.target_channel)
        tests=[('nominal',c,row.nominal_leakage,'slice_raw_'),('adversarial',c+w,row.witness_leakage,'witness_slice_raw_')]
        for mode,x,ref,prefix in tests:
            fields,checks=v84.v82.solve(P,states,phi,Fsrc@x);actual=(V.T@fields[-1].reshape(P.shape)).T/np.sqrt(h);av=v80.slice_at(actual.T,z,row.z);off=np.arange(V.shape[1])!=j;t=norm(actual[:,j])*np.sqrt(h);n=norm(actual[:,off])*np.sqrt(h);val=v85.ratio(n,t)
            pred=np.array([getattr(row,prefix+str(i)) for i in range(6)])
            scale=max(row.max_slice_gain,norm(pred),1e-300)
            data.append(dict(**group,geometry='reference',target_delta=delta,z=row.z,target_channel=j,min_efficiency=row.min_efficiency,branch=row.branch,error=row.error,mode=mode,source_norm=norm(Fsrc@x),source_metric_error=err,perturbation_norm=norm(x-c),actual_leakage=val,predicted_leakage=ref,absolute_leakage_error=abs(val-ref),signed_slice_scaled_error=norm(av[:6]-pred)/scale,max_physical_error=max(x[3] for x in checks),**{f'actual_slice_{i}':av[i] for i in range(6)},**{f'predicted_slice_{i}':pred[i] for i in range(6)},**dict(zip(v86.CC,x))))
            print('V93 INDEPENDENT',group,delta,row.z,j,row.error,mode,flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent',default='population_geometry_v58');p.add_argument('--out-dir',default='population_geometry_v93');p.add_argument('--self-test',action='store_true');a=p.parse_args();out=Path(a.out_dir)
    for line in (out/'output_sha256.txt').read_text().splitlines():
        h,n=line.split('  ',1);assert v85.sha((out/n).read_bytes())==h,n
    assert not (out/'independent_checks.csv').exists()
    d=pd.read_csv(out/'global_frontier.csv');d=d[(d.branch=='global_frontier')&(d.geometry=='reference')]
    data=[]
    if a.self_test:
        gaps,V=np.linalg.eigh(np.diag([.10,.15,.25,.4,.6,.8])+np.diag([-0.025]*5,1)+np.diag([-0.025]*5,-1));trace=np.array([.1,.035,.02,.012,.008,.004]);h=.1;P=v71.make_problem(V,gaps,np.sqrt(h)*np.ones(6),h,12.,trace,2.,trace)
        rows=d[(np.isclose(d.error,.04)|np.isclose(d.error,.12))&(d.scope=='dense_base')&(np.isclose(d.min_efficiency,.5)|np.isclose(d.min_efficiency,.8))]
        if rows.empty:rows=d[d.scope=='dense_base'].head(2)
        verify(P,dict(Q=0,group='synthetic',experiment='frozen_trace'),.036,rows,data)
    else:
        par=v66.v65.v59.Parent(a.parent);par.authenticate();table=pd.read_csv(io.BytesIO(par.read('case_comparison.csv')));mf=(ROOT/'PARENT_V71_OUTPUT_SHA256.txt').read_bytes();assert v85.sha(mf)==v72.MAN71;expected={n:h for h,n in (l.split('  ',1) for l in mf.decode().splitlines())};assert v85.sha((ROOT/'PARENT_V71_FROZEN_FOLDS.csv').read_bytes())==expected['folds.csv'];seed=pd.read_csv(ROOT/'PARENT_V71_FROZEN_FOLDS.csv')
        # Both matched v88 banks at 4%, parent offsets 0/.02 and extended floors .5/.8 (16 fields when present).
        for q,delta,zz,j in [(216,.006,14.,1),(1269,.006,14.,1)]:
            group=dict(Q=q,group='base',experiment='frozen_trace')
            rows=d[(d.Q==q)&(d.group=='base')&np.isclose(d.target_delta,delta)&np.isclose(d.z,zz)&(d.target_channel==j)&(np.isclose(d.error,.04)|np.isclose(d.error,.12))&(d.scope=='dense_base')&(np.isclose(d.min_efficiency,.5)|np.isclose(d.min_efficiency,.8))]
            if rows.empty:
                rows=d[(d.Q==q)&(d.group=='base')&np.isclose(d.target_delta,delta)&np.isclose(d.z,zz)&(d.target_channel==j)&(d.scope=='dense_base')].head(2)
            if rows.empty:continue
            ref=seed.query('Q==@q and group=="base" and grid=="h"').iloc[0];row,b,r,x=v66.v65.v63.get_seed(par,table,q,'base');lam=float(row.multiplier);assert abs(lam-ref.multiplier)<1e-10;mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));h=b.dz;hh=h/4;w=b.w[:,0]*np.sqrt(hh/h);P=v71.make_problem(V,mu-lam,w,hh,float(ref.shell_length)-hh*1e-8,np.asarray(r[:,-1],float),float(ref.radius_scale),np.asarray(x[:,-1],float));verify(P,group,delta,rows,data);del P
    assert data,'No requested verification radii present'
    t=pd.DataFrame(data);mx=float(t.max_physical_error.max());err=float(t.absolute_leakage_error.max());sg=float(t.signed_slice_scaled_error.max())
    assert mx<1e-7 and err<1e-3 and sg<1e-6,(mx,err,sg)
    t.to_csv(out/'independent_checks.csv',index=False)
    rep=json.loads((out/'run_report.json').read_text());rep['independent_checks']=dict(rows=len(t),max_physical_error=mx,max_absolute_leakage_error=err,max_signed_slice_scaled_error=sg,radii=sorted(float(x) for x in t.error.unique()),scope='final feasible source, nominal and ball oracle witness; dense base floors .5/.8 at 4% and 12% when present, otherwise available base samples; all six signed slices');rep['rows']['independent_checks']=len(t);(out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n')
    with (out/'SCIENTIFIC_REPORT.md').open('a') as f:f.write('\n## Independent checks\n'+json.dumps(rep['independent_checks'],indent=2)+'\n')
    v85.write_manifest(out);print('V93 INDEPENDENT PASS',rep['independent_checks'],flush=True)
if __name__=='__main__':main()
