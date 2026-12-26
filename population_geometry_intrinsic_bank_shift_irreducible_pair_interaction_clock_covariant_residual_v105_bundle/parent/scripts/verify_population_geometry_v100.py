#!/usr/bin/env python3
"""Independent physical reconstruction of both aligned hard and positive regular candidates."""
import argparse,io,json
from pathlib import Path
import numpy as np
import pandas as pd
import verify_population_geometry_v93 as v93
v85,v71,v66,v72=v93.v85,v93.v71,v93.v66,v93.v72
ROOT=v93.ROOT
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent',default='population_geometry_v58');p.add_argument('--out-dir',default='population_geometry_v100');p.add_argument('--self-test',action='store_true');a=p.parse_args();out=Path(a.out_dir)
    for line in (out/'output_sha256.txt').read_text().splitlines():
        h,n=line.split('  ',1);assert v85.sha((out/n).read_bytes())==h,n
    if not __debug__:raise SystemExit('Python assertions must be enabled')
    report=json.loads((out/'run_report.json').read_text())
    assert report['classification']=='WEIGHTED_ARCLENGTH_QUARTIC_ZERO_LOCUS_V100' and a.self_test==report['arguments']['self_test']
    assert report['consistent']==(1 if a.self_test else 4)
    assert not (out/'independent_checks.csv').exists()
    d=pd.read_csv(out/'vectors.csv');data=[]
    assert len(d)==(8 if a.self_test else 32),'Missing verification vector'
    keys=['Q','z','target_delta','target_channel','gain_offset','branch']
    assert not d.duplicated(keys).any()
    assert set(d.branch)=={'hard_aligned','regular'} and set(d.gain_offset)=={.00125,.0025,.00425,.006}
    if a.self_test:
        gaps,V=np.linalg.eigh(np.diag([.10,.15,.25,.4,.6,.8])+np.diag([-0.025]*5,1)+np.diag([-0.025]*5,-1));trace=np.array([.1,.035,.02,.012,.008,.004]);h=.1;P=v71.make_problem(V,gaps,np.sqrt(h)*np.ones(6),h,12.,trace,2.,trace)
        v93.verify(P,dict(Q=0,group='synthetic',experiment='frozen_trace'),.036,d,data)
    else:
        par=v66.v65.v59.Parent(a.parent);par.authenticate();table=pd.read_csv(io.BytesIO(par.read('case_comparison.csv')));mf=(ROOT/'PARENT_V71_OUTPUT_SHA256.txt').read_bytes();assert v85.sha(mf)==v72.MAN71;expected={n:h for h,n in (l.split('  ',1) for l in mf.decode().splitlines())};assert v85.sha((ROOT/'PARENT_V71_FROZEN_FOLDS.csv').read_bytes())==expected['folds.csv'];seed=pd.read_csv(ROOT/'PARENT_V71_FROZEN_FOLDS.csv')
        # Reconstruct both witnesses at each selected gain.
        for q,delta,zz,j in [(216,.006,10.,1),(216,.006,14.,1),(1269,.006,14.,1),(1269,.009,14.,1)]:
            group=dict(Q=q,group='base',experiment='frozen_trace')
            rows=d[(d.Q==q)&(d.group=='base')&np.isclose(d.target_delta,delta)&np.isclose(d.z,zz)&(d.target_channel==j)]
            assert len(rows)==8,'Expected eight witnesses for each bank'
            ref=seed.query('Q==@q and group=="base" and grid=="h"').iloc[0];row,b,r,x=v66.v65.v63.get_seed(par,table,q,'base');lam=float(row.multiplier);assert abs(lam-ref.multiplier)<1e-10;mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));h=b.dz;hh=h/4;ww=b.w[:,0]*np.sqrt(hh/h);P=v71.make_problem(V,mu-lam,ww,hh,float(ref.shell_length)-hh*1e-8,np.asarray(r[:,-1],float),float(ref.radius_scale),np.asarray(x[:,-1],float));v93.verify(P,group,delta,rows,data);del P
    if not data:raise ValueError('No matching verification vectors')
    assert len(data)==2*len(d)
    checked=pd.DataFrame(data)
    cols=['Q','target_delta','z','target_channel','min_efficiency','branch']
    assert not checked.duplicated(cols+['mode']).any()
    assert len(checked.groupby(cols))==len(d)
    assert set(checked['mode'])=={'nominal','adversarial'}
    signs=sum(int((np.sign(checked[f'actual_slice_{k}'])==np.sign(checked[f'predicted_slice_{k}'])).sum()) for k in range(6))

    t=pd.DataFrame(data);mx=float(t.max_physical_error.max());err=float(t.absolute_leakage_error.max());sg=float(t.signed_slice_scaled_error.max())
    assert mx<1e-7 and err<1e-3 and sg<1e-6,(mx,err,sg)
    t.to_csv(out/'independent_checks.csv',index=False)
    rep=json.loads((out/'run_report.json').read_text());rep['independent_checks']=dict(rows=len(t),signed_channels=6*len(t),sign_agreement=signs,max_physical_error=mx,max_absolute_leakage_error=err,max_signed_slice_scaled_error=sg,radii=sorted(float(x) for x in t.error.unique()),scope='nominal and perturbed fields for hard aligned and regular witnesses at +.00125, +.0025, +.00425 and +.006 with all six signed slices');rep['rows']['independent_checks']=len(t);(out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n')
    with (out/'SCIENTIFIC_REPORT.md').open('a') as f:f.write(f"\n## Independent checks\n\nAll {len(t)} sampled fields passed. Signed agreement was {signs} of {6*len(t)} comparisons including exact zeros. The largest physical residual was {mx:.5g}, the largest absolute leakage discrepancy was {err:.5g} and the largest scaled six-channel discrepancy was {sg:.5g}.\n")
    v85.write_manifest(out);print('V100 INDEPENDENT PASS',rep['independent_checks'],flush=True)
if __name__=='__main__':main()
