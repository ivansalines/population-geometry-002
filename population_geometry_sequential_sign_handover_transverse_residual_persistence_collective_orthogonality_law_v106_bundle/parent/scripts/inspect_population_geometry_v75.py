#!/usr/bin/env python3
"""Finite-distance coincidence on the authenticated v74 affine source plane."""
import argparse, io, json, zipfile, platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import brentq
import inspect_population_geometry_v74 as v74
v73,v72,v71,v70,v66=v74.v73,v74.v72,v74.v71,v74.v70,v74.v66
ROOT=Path(__file__).resolve().parents[1]
sha=v74.sha; norm=np.linalg.norm
MAN74='85e7024ea6f9817d0a070ce4617aab1dac68e4ebf9d45a165d1ba201999bbc04'
CLASS='FINITE_RADIAL_FROZEN_TRACE_AFFINE_SOURCE_COINCIDENCE_DIAGNOSTIC_ONLY'
NAMES='folds coincidence roots breathing scaling_fits source_coefficients parent_breathing'.split()
LEVELS=(.036,.024,.012,.006,.003,.0015,.00075)
ARCH=('folds','design','source_coefficients','separation','sensitivity')
def auth74(path):
    p=Path(path); z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v74/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==MAN74,'v74 manifest mismatch'
        for l in m.decode().splitlines():
            h,n=l.split('  ',1);assert sha(read(n))==h,n
        print('V75 V74 AUTHENTICATED',len(m.splitlines()),flush=True)
        return {n:pd.read_csv(io.BytesIO(read(n+'.csv'))) for n in ARCH}
    finally:
        if z:z.close()
def subset(data,q,case):return {n:d[(d.Q==q)&(d.group==case)].copy() for n,d in data.items()}
def family(arch):
    d=arch['design'];c=arch['source_coefficients']
    def get(level,variant):
        x=c[(c.level==level)&(c.variant==variant)].sort_values('index');assert list(x['index'])==list(range(18));return x.coefficient.to_numpy()
    k0=float(d[(d.level==0)&(d.variant=='balanced')].iloc[0].delta0)**2
    k1=float(d[(d.level==1)&(d.variant=='balanced')].iloc[0].delta0)**2
    b0=get(0,'balanced');bk=(get(1,'balanced')-b0)/(k1-k0);bc=b0-k0*bk
    bl=(get(0,'sensitivity_plus')-get(0,'sensitivity_minus'))/.2
    errs=[]
    for r in d.itertuples():
        if r.variant not in ('balanced','negative','positive','sensitivity_minus','sensitivity_plus'):continue
        l={'balanced':0,'negative':-1,'positive':1,'sensitivity_minus':-.1,'sensitivity_plus':.1}[r.variant]
        ref=get(r.level,r.variant);errs.append(norm(bc+l*bl+r.delta0**2*bk-ref)/max(norm(ref),1e-300))
    assert max(errs)<1e-7, max(errs)
    return bc,bl,bk,max(errs)
def run(P,R,arch,group,out,levels=LEVELS):
    bc,bl,bk,afferr=family(arch);ref=arch['folds'].iloc[0]
    y,p,phi,md,fold=v71.locate_free(P);assert abs(p-ref.fold_p)<2e-8
    B,F=v70.bank(P,R);G=F.T@F;del F
    old=arch['design'].query('level==0 and variant=="balanced"').iloc[0];c0=bc+old.delta0**2*bk;f0=np.sqrt(c0@G@c0)
    assert abs(f0/old.force_norm-1)<1e-7
    if ((v70.v68.projector(P,phi)[0]@B)@c0)*old.m0<0:phi=-phi
    j=v70.jets(P,y,p,phi,md,order=8);a=md['square_root_factor'];assert abs(a/ref.square_root_factor-1)<1e-6
    C=np.stack([e@B for e in j['ell']])*a**np.arange(9)[:,None];pp=np.asarray(j['p'])*a**np.arange(9);ss,tt,chart=v74.physical_chart(pp);M=v74.compose(C,tt)
    err=max(abs(M[k]@c0/f0-old[f'm{k}']) for k in range(8));assert err<1e-7,err
    m4=float(M[4]@bc);a5=float(M[5]@bl/m4);b7=float(M[7]@bc/m4);assert abs(m4)>0 and abs(a5)>0
    pred=-b7/a5
    out['folds'].append(dict(**group,fold_p=p,affine_replay_error=afferr,parent_jet_error=err,chart_inverse_error=chart,m4=m4,a5=a5,b7=b7,lambda_slope_prediction=pred,max_jet_residual=max(max(r['field_jet_residual'],r['eigen_jet_residual']) for r in j['rows'])))
    for r in arch['separation'].itertuples():
        if r.variant not in ('native','balanced','balanced_visible'):continue
        out['parent_breathing'].append(dict(**group,variant=r.variant,delta0=r.delta0,center=r.delta_mean,signed_width=r.signed_split,absolute_width=abs(r.signed_split),relative_width=r.relative_split,resolved=r.split_resolved))
    cache={}
    def state(t):
        t=float(t)
        if t not in cache:
            y1,p1,md1,ph,ell,_,e=v70.local_state(P,j,a*t);gap=md1['generalized_gap'];delta=p-p1
            floor=max(5e-12,10*norm(P.J(y1)(ph)-gap*ph),10*abs(j['g'][0]))*max(norm(ell),1.)
            cache[t]=(delta,gap,ell@B,floor,e)
        return cache[t]
    def at_delta(d,b):
        t0=abs(float(v70.poly_eval(tt,b*np.sqrt(d))))
        return b*brentq(lambda r:state(b*r)[0]-d,.8*t0,1.2*t0,xtol=2e-11,rtol=1e-12)
    def roots(c,target,tag,meta):
        force=float(np.sqrt(c@G@c));bs=norm(B@c)/force;pair={}
        def resp(t):
            d,g,L,fl,e=state(t);return d,float(L@c/force),fl*bs,e
        for b in (-1,1):
            tc=abs(float(v70.poly_eval(tt,b*np.sqrt(target))));lo=.75*tc;hi=1.25*tc
            fun=lambda r:resp(b*r)[1];L=resp(b*lo);H=resp(b*hi)
            row=dict(**meta,variant=tag,branch=b,status='NO_RESOLVED_BRACKET',force_norm=force)
            if L[1]*H[1]<0 and abs(L[1])>L[2] and abs(H[1])>H[2]:
                t=b*brentq(fun,lo,hi,xtol=2e-11,rtol=1e-12);d,N,fl,e=resp(t);dt=abs(t)*.001
                l=resp(t-dt);h=resp(t+dt);slope=(h[1]-l[1])/(2*dt);ds=(h[0]-l[0])/(2*dt);unc=abs(ds)*fl/max(abs(slope),1e-300)
                dl=float(state(t)[2]@bl/force);sens=-ds*dl/slope if slope else np.nan
                row.update(status='BRACKETED_NUMERICAL_ROOT',t=t,delta=d,numerator=N,numerator_floor=fl,delta_uncertainty_proxy=unc,implicit_lambda_sensitivity=sens,field_residual=e);pair[b]=row
            out['roots'].append(row)
        if len(pair)!=2:return None
        dm,dp=pair[-1]['delta'],pair[1]['delta'];mid=(dp+dm)/2;w=dp-dm;u=sum(r['delta_uncertainty_proxy'] for r in pair.values());sm=pair[-1]['implicit_lambda_sensitivity'];sp=pair[1]['implicit_lambda_sensitivity']
        row=dict(**meta,variant=tag,center=mid,signed_width=w,absolute_width=abs(w),relative_width=w/mid,width_uncertainty_proxy=u,split_resolved=abs(w)>3*u,center_sensitivity=(sp+sm)/2,halfwidth_sensitivity=(sp-sm)/2)
        out['breathing'].append(row);return row
    for level,d in enumerate(levels):
        meta=dict(**group,level=level,target_delta=d);tm,tp=at_delta(d,-1),at_delta(d,1);L=np.stack([state(tm)[2],state(tp)[2]])
        A=np.column_stack([L@bl,d*d*(L@bk)]);rhs=-L@bc
        col=norm(A,axis=0);An=A/col;cond=np.linalg.cond(An)
        if not np.isfinite(cond) or cond>1e12:
            out['coincidence'].append(dict(**meta,condition_scaled=cond,lambda_resolved=False,verified_within_proxy=False,positive_injection=False,reversal_resolved=False));continue
        sol=np.linalg.solve(An,rhs)/col;lam,kr=map(float,sol);k=kr*d*d;c=bc+lam*bl+k*bk;force=float(np.sqrt(c@G@c))
        fl=np.array([state(tm)[3],state(tp)[3]])*norm(B@c);unc=np.abs(np.linalg.inv(A))@fl
        r=dict(**meta,lambda_star=lam,injection_k=k,injection_ratio=kr,lambda_prediction=pred*d,lambda_uncertainty_proxy=float(unc[0]),injection_ratio_uncertainty_proxy=float(unc[1]),condition_scaled=cond,force_norm=force,construction_residual=float(norm(L@c)/force),target_match_error=max(abs(state(tm)[0]-d),abs(state(tp)[0]-d)),lambda_resolved=bool(abs(lam)>3*unc[0]),positive_injection=bool(k>0))
        for i,v in enumerate(c):out['source_coefficients'].append(dict(**meta,index=i,coefficient=v))
        zero=roots(c,d,'coincidence',dict(**meta,lambda_value=lam,injection_k=k));step=max(.02,abs(lam)*.25)
        minus=roots(c-step*bl,d,'minus',dict(**meta,lambda_value=lam-step,injection_k=k));plus=roots(c+step*bl,d,'plus',dict(**meta,lambda_value=lam+step,injection_k=k))
        roots(bc+k*bk,d,'balanced',dict(**meta,lambda_value=0.,injection_k=k))
        r.update(root_pair_available=zero is not None,verified_within_proxy=bool(zero and abs(zero['signed_width'])<=3*zero['width_uncertainty_proxy'] and abs(zero['center']-d)<=3*zero['width_uncertainty_proxy']),reversal_resolved=bool(minus and plus and minus['split_resolved'] and plus['split_resolved'] and minus['signed_width']*plus['signed_width']<0))
        if zero:r.update(verified_width=zero['signed_width'],verified_center_error=zero['center']-d,width_uncertainty_proxy=zero['width_uncertainty_proxy'])
        if minus and plus:r.update(fd_center=(plus['center']-minus['center'])/(2*step),fd_halfwidth=(plus['signed_width']-minus['signed_width'])/(4*step))
        out['coincidence'].append(r)
    rs=[r for r in out['coincidence'] if all(r[k]==v for k,v in group.items()) and r['lambda_resolved'] and r['verified_within_proxy'] and r['positive_injection']]
    exp=float(np.polyfit(np.log([r['target_delta'] for r in rs]),np.log([abs(r['lambda_star']) for r in rs]),1)[0]) if len(rs)>=3 and len(set(np.sign(r['lambda_star']) for r in rs))==1 else None
    out['scaling_fits'].append(dict(**group,resolved_levels=len(rs),lambda_exponent=exp,expected_exponent=1.,lambda_slope_prediction=pred))
    print('V75 GROUP COMPLETE',group,'states',len(cache),'verified',sum(r['verified_within_proxy'] for r in out['coincidence'] if all(r[k]==v for k,v in group.items())),flush=True)
def write(path,data):
    for k,rows in data.items():
        if rows:pd.DataFrame(rows).to_csv(path/(k+'.csv'),index=False)
def selftest():
    arch={n:pd.read_csv(ROOT/'tests/v74_synthetic'/(n+'.csv')) for n in ARCH}
    R=np.linspace(1.,4.,6);gaps,V=np.linalg.eigh(np.diag([.10,.15,.25,.4,.6,.8])+np.diag([-0.025]*5,1)+np.diag([-0.025]*5,-1));h=.1;trace=np.array([.1,.035,.02,.012,.008,.004]);P=v71.make_problem(V,gaps,np.sqrt(h)*np.ones(6),h,12.,trace,2.,trace);out={n:[] for n in NAMES};run(P,R,arch,dict(Q=0,group='synthetic',experiment='frozen_trace'),out,levels=(.036,.024,.012,.006));assert len(out['coincidence'])==4;assert any(r['verified_within_proxy'] for r in out['coincidence']);print('V75 SELF TEST PASS',flush=True);return out
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parent',default='population_geometry_v58');ap.add_argument('--parent-v74',default='population_geometry_v74');ap.add_argument('--out-dir',default='population_geometry_v75');ap.add_argument('--q',nargs='+',type=int,choices=[216,1269],default=[216,1269]);ap.add_argument('--cases',nargs='+',choices=['close90','base'],default=['close90','base']);ap.add_argument('--self-test',action='store_true');ap.add_argument('--synthetic-output');args=ap.parse_args()
    if args.self_test:
        data=selftest()
        if args.synthetic_output:
            o=Path(args.synthetic_output);o.mkdir(parents=True,exist_ok=True);write(o,data)
        return
    assert len(set(args.q))==len(args.q) and len(set(args.cases))==len(args.cases)
    prev=auth74(args.parent_v74);parent=v66.v65.v59.Parent(args.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')))
    mf=(ROOT/'PARENT_V71_OUTPUT_SHA256.txt').read_bytes();assert sha(mf)==v72.MAN71;expected={n:h for h,n in (l.split('  ',1) for l in mf.decode().splitlines())};assert sha((ROOT/'PARENT_V71_FROZEN_FOLDS.csv').read_bytes())==expected['folds.csv'];seed=pd.read_csv(ROOT/'PARENT_V71_FROZEN_FOLDS.csv')
    out=Path(args.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True);data={n:[] for n in NAMES}
    for q in args.q:
        for case in args.cases:
            group=dict(Q=q,group=case,experiment='frozen_trace');arch=subset(prev,q,case);ref=seed.query('Q==@q and group==@case and grid=="h"').iloc[0];row,b,r,x=v66.v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);assert abs(lam-ref.multiplier)<1e-10;mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));h=b.dz;hh=h/4;w=b.w[:,0]*np.sqrt(hh/h);P=v71.make_problem(V,mu-lam,w,hh,float(ref.shell_length)-hh*1e-8,np.asarray(r[:,-1],float),float(ref.radius_scale),np.asarray(x[:,-1],float));run(P,b.R,arch,group,data);del P;write(out,data)
    report=dict(classification=CLASS,arguments=vars(args),parent_v74=MAN74,rows={k:len(v) for k,v in data.items()},environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),limitations=['Finite radial and axial h/4 shell; fixed trace/multiplier.','Coincidence uses two adjustable source coefficients, not fixed injection.','Root searches use the same numerical continuation model; not an independent discretization.','Uncertainty proxies are not interval certificates.','Coincident scalar zeros do not imply coincident states or hysteresis.'])
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# V75 Transverse breathing and coincidence\n\n'+json.dumps(report,indent=2)+'\n\n## Scaling\n'+pd.DataFrame(data['scaling_fits']).to_string(index=False)+'\n\n## Coincidence\n'+pd.DataFrame(data['coincidence']).to_string(index=False)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V75 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
