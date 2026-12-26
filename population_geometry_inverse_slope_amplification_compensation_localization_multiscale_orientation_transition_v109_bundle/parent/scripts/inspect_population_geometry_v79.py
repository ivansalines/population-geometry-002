#!/usr/bin/env python3
"""Static field attribution and one-factor-at-a-time source/domain robustness."""
import argparse, io, json, zipfile, platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import brentq
import inspect_population_geometry_v78 as v78
import v79_root_attribution as root
v76,v75,v74,v70,v71,v66,v72=v78.v76,v78.v75,v78.v74,v78.v70,v78.v71,v78.v66,v78.v72
ROOT=Path(__file__).resolve().parents[1]; norm=np.linalg.norm; sha=v78.sha; frac=v78.frac
MAN77='07e5e512560cc9101884796da36bab039c1f8a9f9af9ade699d151493154ec92';MAN78='4c88ac287c1ba300afcc8f163fc9cf2c6cb63f5a4a625a07728857c14cbe522a'
CLASS='FINITE_RADIAL_FROZEN_TRACE_STATIC_ORTHOGONAL_TRANSMISSION_DIAGNOSTIC_ONLY'
NAMES=v78.NAMES+['geometry_attribution','root_spatial','root_radial','robustness_folds','body_checks','body_robustness','body_spatial','body_radial','parent_replay','robustness_ratios']
SOURCES={'original':(0.,8.),'narrow':(0.,4.),'shifted':(2.,10.),'broad':(0.,10.)}
def auth(path,version,manifest,names):
    p=Path(path); z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read(f'population_geometry_v{version}/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==manifest,f'v{version} manifest mismatch'
        for l in m.decode().splitlines():
            h,n=l.split('  ',1);assert sha(read(n))==h,n
        print(f'V79 V{version} AUTHENTICATED',len(m.splitlines()),flush=True)
        return {n:pd.read_csv(io.BytesIO(read(n+'.csv'))) for n in names}
    finally:
        if z:z.close()
def force(P,R,c,lo,hi):
    r=np.asarray(R)[:,None];z=(np.arange(P.shape[1])[None,:]+1)*P.h;centers=np.linspace(R[0],R[-1],6);width=max((centers[-1]-centers[0])/5,.1)
    t=(z-lo)/(hi-lo);mask=(t>=-1e-12)&(t<=1);t=np.clip(t,0,1);env=(1-t)**4*mask;f=np.zeros(P.shape)
    for i,center in enumerate(centers):f+=P.w*np.exp(-.5*((r-center)/width)**2)*env*sum(c[3*i+k]*t**k for k in range(3))
    return f.ravel()
def robustness(P,R,arch,group,out,deltas,variant):
    bc,bl,bk,_=v75.family(arch);y,p,phi,md,fold=v71.locate_free(P);j=v70.jets(P,y,p,phi,md,order=4);a=md['square_root_factor'];z=(np.arange(P.shape[1])+1)*P.h
    base=dict(**group,geometry=variant);out['robustness_folds'].append(dict(**base,h=P.h,shell_length=P.sh.length,fold_p=p,fold_gap=md['generalized_gap'],field_scale=P.scale,radial_cells=P.shape[0],axial_cells=P.shape[1]))
    kinds=SOURCES if variant=='reference' else {'original':SOURCES['original']};fs={key:(force(P,R,bl,*ends),ends) for key,ends in kinds.items()};bs={key:P.K(v[0]) for key,v in fs.items()}
    def state(t):return v70.local_state(P,j,a*t)
    for d in deltas:
        meta=dict(**base,target_delta=d);records={key:[] for key in fs}
        for branch in (-1,1):
            t0=np.sqrt(d);t=branch*brentq(lambda r:p-state(branch*r)[1]-d,.6*t0,1.5*t0,xtol=2e-11,rtol=1e-12);yy,pp,mm,ph,ell,pr,e=state(t);J=P.J(yy);g=mm['generalized_gap'];assert abs(g)>1e-9
            for key,(f,ends) in fs.items():
                b=bs[key];fn=norm(f);pole=ph*(ell@b)/g;reg=v70.solve(P,lambda x:J(x)+(1-g)*pr(x),b-pr(b));reg-=pr(reg);full=v70.solve(P,J,b);res=P.H(full)-P.deriv(yy)*full-f
                records[key].append(dict(full=full,regular=reg,pole=pole));out['body_checks'].append(dict(**meta,source=key,branch=branch,support_start=ends[0],support_end=ends[1],gap=g,force_norm=fn,critical_coupling=float(ell@b),equation_error=frac(norm(J(full)-b),norm(b)),pole_reconstruction_error=frac(norm(full-reg-pole),norm(full)),far_equation_error=frac(norm(res.reshape(P.shape)[:,z>ends[1]+1e-10]),fn),target_error=abs(p-pp-d)))
        for key,(f,ends) in fs.items():
            for kind in ('full','regular','pole'):
                vm,vp=[r[kind] for r in records[key]]
                for par,v in [('even',(vp+vm)/2),('odd',(vp-vm)/2)]:
                    for comp,u in [('total',v),('orthogonal',v-phi*(phi@v))]:
                        field=u.reshape(P.shape);ax=np.sum(field**2,axis=0);rad=np.sum((P.sh.V.T@field)**2,axis=1);total=float(ax.sum());far=float(ax[z>ends[1]+1e-10].sum());common=float(ax[z>10+1e-10].sum());m=dict(**meta,source=key,observable=kind,parity=par,component=comp)
                        out['body_robustness'].append(dict(**m,force_norm=norm(f),weighted_norm=np.sqrt(total),physical_weighted_norm=P.scale*np.sqrt(total),gain=frac(np.sqrt(total),norm(f)),far_fraction=frac(far,total),common_far_fraction=frac(common,total),common_far_gain=frac(np.sqrt(common),norm(f)),physical_common_far_norm=P.scale*np.sqrt(common),parseval_error=frac(abs(float(rad.sum())-total),total)))
                        for lo,hi in zip([0,2,4,8,10,12,20,40],[2,4,8,10,12,20,40,np.inf]):
                            e2=float(ax[(z>lo+1e-10)&(z<=hi+1e-10)].sum());out['body_spatial'].append(dict(**m,z_low=lo,z_high=hi,physical_squared_norm=P.scale**2*e2,squared_fraction=frac(e2,total)))
                        for i,en in enumerate(rad):out['body_radial'].append(dict(**m,channel=i,decay_kappa=-np.log(P.sh.t[i])/P.h,physical_squared_norm=P.scale**2*float(en),squared_fraction=frac(float(en),total)))
        print('V79 ROBUSTNESS LEVEL',meta,flush=True)
def summarize(out,ref78):
    df=pd.DataFrame(out['body_robustness']);keys=['Q','group','experiment','target_delta','observable','parity','component'];refs=df[(df.geometry=='reference')&(df.source=='original')].set_index(keys)
    for r in df.itertuples():
        rr=refs.loc[tuple(getattr(r,k) for k in keys)];out['robustness_ratios'].append(dict(**{k:getattr(r,k) for k in keys},geometry=r.geometry,source=r.source,gain_ratio=frac(r.gain,rr.gain),common_far_gain_ratio=frac(r.common_far_gain,rr.common_far_gain),far_fraction_difference=r.far_fraction-rr.far_fraction,common_far_fraction_difference=r.common_far_fraction-rr.common_far_fraction))
    old=ref78['parity_profiles'];new=pd.DataFrame(out['parity_profiles']);keys=['Q','group','experiment','target_delta','observable','parity'];joined=new.merge(old,on=keys,suffixes=('_new','_old'),validate='one_to_one')
    for r in joined.itertuples():out['parent_replay'].append(dict(**{k:getattr(r,k) for k in keys},old_norm=r.weighted_norm_old,new_norm=r.weighted_norm_new,relative_error=frac(abs(r.weighted_norm_new-r.weighted_norm_old),r.weighted_norm_old),replay_path='root_attribution'))
    # Independent j4 robustness path must reproduce v78's full/regular reference profiles.
    independent=df[(df.geometry=='reference')&(df.source=='original')&(df.component=='total')]
    for r in independent.merge(old,on=keys[:0]+['Q','group','experiment','target_delta','observable','parity'],suffixes=('_new','_old'),validate='one_to_one').itertuples():
        out['parent_replay'].append(dict(**{k:getattr(r,k) for k in ['Q','group','experiment','target_delta','observable','parity']},old_norm=r.weighted_norm_old,new_norm=r.weighted_norm_new,relative_error=frac(abs(r.weighted_norm_new-r.weighted_norm_old),r.weighted_norm_old),replay_path='independent_robustness'))
def save(out,data,args,synthetic=False):
    out.mkdir(parents=True,exist_ok=True);v76.write(out,data);report=dict(classification=CLASS,synthetic=synthetic,arguments=vars(args),synthetic_design=({'deltas':[.036,.024,.012],'geometries':{'reference':[.1,12.],'coarse':[.2,12.],'longer':[.1,16.]}} if synthetic else None),parent_v77=MAN77,parent_v78=MAN78,rows={k:len(v) for k,v in data.items()},environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),limitations=['Static, not causal propagation. Root attribution is reference grid only.','Fixed tangent v77 counterfactual is algebraic, not a new physical solution.','Body source support is varied on reference grid; h/2 coarsening and +10 length use original support only. No radial refinement.','Original source coefficients are fixed and not re-darkened on altered domains.','Common observation plane z>10; squared norm is not energy. Inherited root resolution flags are proxies.'])
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'SCIENTIFIC_REPORT.md').write_text('# V79 static deformation robustness\n\n'+json.dumps(report,indent=2)+'\n\n## Attribution\n'+pd.DataFrame(data['geometry_attribution']).to_string(index=False)+'\n\n## Robustness\n'+pd.DataFrame(data['robustness_ratios']).to_string(index=False)+'\n');(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'))
def selftest():
    arch={n:pd.read_csv(ROOT/'tests/v74_synthetic'/(n+'.csv')) for n in v75.ARCH};prev={n:pd.read_csv(ROOT/'tests/v76_synthetic'/(n+'.csv')) for n in ('folds','coincidence','sensitivity')};r77=pd.read_csv(ROOT/'tests/v77_synthetic/correction_coefficients.csv').iloc[0];r78={'parity_profiles':pd.read_csv(ROOT/'tests/v78_synthetic/parity_profiles.csv')}
    R=np.linspace(1.,4.,6);gaps,V=np.linalg.eigh(np.diag([.10,.15,.25,.4,.6,.8])+np.diag([-0.025]*5,1)+np.diag([-0.025]*5,-1));trace=np.array([.1,.035,.02,.012,.008,.004]);out={n:[] for n in NAMES};group=dict(Q=0,group='synthetic',experiment='frozen_trace');deltas=[.036,.024,.012]
    for variant,h,length in [('reference',.1,12.),('coarse',.2,12.),('longer',.1,16.)]:
        P=v71.make_problem(V,gaps,np.sqrt(h)*np.ones(6),h,length,trace,2.,trace)
        if variant=='reference':root.run(P,R,arch,prev,group,out,r77,deltas)
        robustness(P,R,arch,group,out,deltas,variant)
    summarize(out,r78);assert len(out['geometry_attribution'])==6 and len(out['body_robustness'])==216
    assert max(r['quadratic_closure'] for r in out['geometry_attribution'])<1e-9
    assert max(r['equation_error'] for r in out['body_checks'])<1e-8
    assert max(r['relative_error'] for r in out['parent_replay'] if r['observable']!='pole')<1e-7
    print('V79 SELF TEST PASS',flush=True);return out

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parent',default='population_geometry_v58');ap.add_argument('--parent-v74',default='population_geometry_v74');ap.add_argument('--parent-v76',default='population_geometry_v76');ap.add_argument('--parent-v77',default='population_geometry_v77');ap.add_argument('--parent-v78',default='population_geometry_v78');ap.add_argument('--out-dir',default='population_geometry_v79');ap.add_argument('--q',nargs='+',type=int,choices=[216,1269],default=[216,1269]);ap.add_argument('--cases',nargs='+',choices=['close90','base'],default=['close90','base']);ap.add_argument('--deltas',nargs='+',type=float,default=[.036,.018,.009,.006]);ap.add_argument('--self-test',action='store_true');ap.add_argument('--synthetic-output');args=ap.parse_args()
    if args.self_test:
        data=selftest()
        if args.synthetic_output:save(Path(args.synthetic_output),data,args,True)
        return
    assert len(set(args.q))==len(args.q) and len(set(args.cases))==len(args.cases) and len(set(args.deltas))==len(args.deltas)
    prev76=v78.auth76(args.parent_v76);prev74=v75.auth74(args.parent_v74);prev77=auth(args.parent_v77,77,MAN77,['correction_coefficients']);prev78=auth(args.parent_v78,78,MAN78,['parity_profiles']);parent=v66.v65.v59.Parent(args.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')))
    mf=(ROOT/'PARENT_V71_OUTPUT_SHA256.txt').read_bytes();assert sha(mf)==v72.MAN71;expected={n:h for h,n in (l.split('  ',1) for l in mf.decode().splitlines())};assert sha((ROOT/'PARENT_V71_FROZEN_FOLDS.csv').read_bytes())==expected['folds.csv'];seed=pd.read_csv(ROOT/'PARENT_V71_FROZEN_FOLDS.csv')
    out=Path(args.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True);data={n:[] for n in NAMES}
    for q in args.q:
        for case in args.cases:
            group=dict(Q=q,group=case,experiment='frozen_trace');arch=v75.subset(prev74,q,case);prev=v75.subset(prev76,q,case);r77=v75.subset(prev77,q,case)['correction_coefficients'].iloc[0];ref=seed.query('Q==@q and group==@case and grid=="h"').iloc[0];row,b,r,x=v66.v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);assert abs(lam-ref.multiplier)<1e-10;mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));h=b.dz
            assert all(any(abs(d-v)<1e-12 for v in prev['coincidence'].target_delta) for d in args.deltas)
            for variant in ('reference','coarse','longer'):
                hh=h/2 if variant=='coarse' else h/4;length=float(ref.shell_length)+(10. if variant=='longer' else 0.);w=b.w[:,0]*np.sqrt(hh/h);P=v71.make_problem(V,mu-lam,w,hh,length-hh*1e-8,np.asarray(r[:,-1],float),float(ref.radius_scale),np.asarray(x[:,-1],float))
                if variant=='reference':root.run(P,b.R,arch,prev,group,data,r77,args.deltas)
                robustness(P,b.R,arch,group,data,args.deltas,variant);del P
            v76.write(out,data)
    summarize(data,prev78);save(out,data,args);print('V79 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
