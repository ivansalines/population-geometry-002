#!/usr/bin/env python3
"""Independent physical reconstruction of both hard release witnesses and selected global candidates."""
import argparse,io,json
from pathlib import Path
import numpy as np
import pandas as pd
import verify_population_geometry_v93 as v93
v85,v71,v66,v72=v93.v85,v93.v71,v93.v66,v93.v72
ROOT=v93.ROOT
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent',default='population_geometry_v58');p.add_argument('--out-dir',default='population_geometry_v95');p.add_argument('--self-test',action='store_true');a=p.parse_args();out=Path(a.out_dir)
    for line in (out/'output_sha256.txt').read_text().splitlines():
        h,n=line.split('  ',1);assert v85.sha((out/n).read_bytes())==h,n
    assert not (out/'independent_checks.csv').exists()
    w=pd.read_csv(out/'branch_vectors.csv');g=pd.read_csv(out/'global_frontier.csv')
    hard=w[w.branch.isin(['hard_aligned','hard_antialigned']) & (w.gain_offset.abs()<1e-14)]
    reg=w[(w.branch=='regular_signed') & (w.admissible==True) & (np.isclose(w.gain_offset,.0001)|np.isclose(w.gain_offset,.002))]
    g=g[np.isclose(g.gain_offset,-.0005)|np.isclose(g.gain_offset,.002)] if len(g) else g
    d=pd.concat([hard,reg,g],ignore_index=True);data=[]
    if a.self_test:
        gaps,V=np.linalg.eigh(np.diag([.10,.15,.25,.4,.6,.8])+np.diag([-0.025]*5,1)+np.diag([-0.025]*5,-1));trace=np.array([.1,.035,.02,.012,.008,.004]);h=.1;P=v71.make_problem(V,gaps,np.sqrt(h)*np.ones(6),h,12.,trace,2.,trace)
        v93.verify(P,dict(Q=0,group='synthetic',experiment='frozen_trace'),.036,d,data)
    else:
        par=v66.v65.v59.Parent(a.parent);par.authenticate();table=pd.read_csv(io.BytesIO(par.read('case_comparison.csv')));mf=(ROOT/'PARENT_V71_OUTPUT_SHA256.txt').read_bytes();assert v85.sha(mf)==v72.MAN71;expected={n:h for h,n in (l.split('  ',1) for l in mf.decode().splitlines())};assert v85.sha((ROOT/'PARENT_V71_FROZEN_FOLDS.csv').read_bytes())==expected['folds.csv'];seed=pd.read_csv(ROOT/'PARENT_V71_FROZEN_FOLDS.csv')
        # Both signed branches and the two sampled global candidates in all four real banks.
        for q,delta,zz,j in [(216,.006,10.,1),(216,.006,14.,1),(1269,.006,14.,1),(1269,.009,14.,1)]:
            group=dict(Q=q,group='base',experiment='frozen_trace')
            rows=d[(d.Q==q)&(d.group=='base')&np.isclose(d.target_delta,delta)&np.isclose(d.z,zz)&(d.target_channel==j)]
            if rows.empty:continue
            ref=seed.query('Q==@q and group=="base" and grid=="h"').iloc[0];row,b,r,x=v66.v65.v63.get_seed(par,table,q,'base');lam=float(row.multiplier);assert abs(lam-ref.multiplier)<1e-10;mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));h=b.dz;hh=h/4;ww=b.w[:,0]*np.sqrt(hh/h);P=v71.make_problem(V,mu-lam,ww,hh,float(ref.shell_length)-hh*1e-8,np.asarray(r[:,-1],float),float(ref.radius_scale),np.asarray(x[:,-1],float));v93.verify(P,group,delta,rows,data);del P
    if not data:
        print('V95 INDEPENDENT SKIPPED: no localized turning witnesses',flush=True);return
    t=pd.DataFrame(data);mx=float(t.max_physical_error.max());err=float(t.absolute_leakage_error.max());sg=float(t.signed_slice_scaled_error.max())
    assert mx<1e-7 and err<1e-3 and sg<1e-6,(mx,err,sg)
    t.to_csv(out/'independent_checks.csv',index=False)
    rep=json.loads((out/'run_report.json').read_text());rep['independent_checks']=dict(rows=len(t),max_physical_error=mx,max_absolute_leakage_error=err,max_signed_slice_scaled_error=sg,radii=sorted(float(x) for x in t.error.unique()),scope='nominal and both exact hard witnesses at zero offset, positive-excess regular roots at +.0001 and +.002, global oracle witnesses at -.0005 and +.002; all six signed slices');rep['rows']['independent_checks']=len(t);(out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n')
    with (out/'SCIENTIFIC_REPORT.md').open('a') as f:f.write('\n## Independent checks\n'+json.dumps(rep['independent_checks'],indent=2)+'\n')
    v85.write_manifest(out);print('V95 INDEPENDENT PASS',rep['independent_checks'],flush=True)
if __name__=='__main__':main()
