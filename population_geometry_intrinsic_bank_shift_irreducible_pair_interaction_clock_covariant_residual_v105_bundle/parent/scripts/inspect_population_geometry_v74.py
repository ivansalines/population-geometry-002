#!/usr/bin/env python3
"""Fixed-source balance of physical-distance numerator parity; local finite-shell root sensitivity."""
import argparse, io, json, hashlib, platform, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import brentq
import inspect_population_geometry_v73 as v73
v72,v71,v70,v66=v73.v72,v73.v71,v73.v70,v73.v66
ROOT=Path(__file__).resolve().parents[1]
sha=lambda x: hashlib.sha256(x).hexdigest()
norm=np.linalg.norm
MAN73='d93d83d12b12d582e75ba23d3adc5f65d7a4484c6913ee61400411ec64efff61'
CLASS='FINITE_RADIAL_FROZEN_TRACE_ORIENTED_ROOT_BALANCE_DIAGNOSTIC_ONLY'
NAMES='folds design source_coefficients coordinate_jets roots separation sensitivity scaling_fits'.split()
LEVELS=(.036,.024,.012,.003,.00075,.0001875)

def auth73(path):
    p=Path(path); z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v73/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==MAN73,'v73 manifest mismatch'
        for l in m.decode().splitlines():
            h,n=l.split('  ',1);assert sha(read(n))==h,n
        f=pd.read_csv(io.BytesIO(read('folds.csv')));j=pd.read_csv(io.BytesIO(read('jets.csv')))
        assert set('Q group experiment fold_p delta_cubic square_root_factor'.split())<=set(f)
        assert set('Q group source order numerator gap parameter'.split())<=set(j)
        print('V74 V73 AUTHENTICATED',len(m.splitlines()),flush=True);return f,j
    finally:
        if z:z.close()

def compose(c,t,K=7):
    result=np.zeros((K+1,)+np.shape(c[0]));power=np.zeros(K+1);power[0]=1
    for a in c[:K+1]:
        result+=power.reshape((K+1,)+(1,)*np.ndim(a))*a
        power=np.convolve(power,t)[:K+1]
    return result

def physical_chart(p,K=7):
    # Ignore numerical fold residual p1; delta=t^2*(q0+q1*t+...).
    q=-np.asarray(p[2:K+2]);assert q[0]>0
    u=np.zeros(K);u[0]=np.sqrt(q[0])
    for i in range(1,K):u[i]=(q[i]-sum(u[j]*u[i-j] for j in range(1,i)))/(2*u[0])
    s=np.r_[0.,u];t=np.zeros(K+1);t[1]=1/u[0]
    for i in range(2,K+1):t[i]=-compose(s,t,K)[i]/u[0]
    expected=np.zeros(K+1);expected[1]=1
    err=norm(compose(s,t,K)-expected);assert err<1e-9
    return s,t,err

def unit(C):return v71.rows_unit(np.asarray(C))
def opt(C,obj):
    q,sv,r,a=v71.choose(unit(C),obj,1e-10)
    if q is None:raise RuntimeError('source direction exhausted')
    return q,r,a

def run(P,R,arch,group,out,ref73=None,jet73=None,levels=LEVELS):
    y,p,phi,md,fold=v71.locate_free(P);ref=arch['folds'].query('grid=="h4"').iloc[0];assert abs(p-ref.fold_p)<2e-8
    B,F=v70.bank(P,R);G=F.T@F;del F
    sc=arch['source_coefficients'].query('source=="inject_0_opposite"').sort_values('index');assert list(sc['index'])==list(range(B.shape[1]));oldc=sc.coefficient.to_numpy();old=arch['crossover_design'].query('source=="inject_0_opposite"').iloc[0];oldf=np.sqrt(oldc@G@oldc)
    assert abs(oldf/old.force_norm-1)<1e-7
    if ((v70.v68.projector(P,phi)[0]@B)@oldc)*old.t0_coupling<0:phi=-phi
    j=v70.jets(P,y,p,phi,md,order=8);a=md['square_root_factor'];assert abs(a/ref.square_root_factor-1)<1e-6
    C=np.stack([e@B for e in j['ell']])*a**np.arange(9)[:,None];pp=np.asarray(j['p'])*a**np.arange(9);gg=np.asarray(j['g'])*a**np.arange(9);d3=-pp[3]
    if ref73 is not None:
        assert abs(p-ref73.fold_p)<2e-8 and abs(d3-ref73.delta_cubic)<1e-6
        for k in range(7):
            prev=float(jet73.loc[k,'numerator']);assert abs(C[k]@oldc/oldf-prev)<max(1e-8,1e-5*abs(prev)),('archived numerator',k)
    ss,tt,chart_err=physical_chart(pp);M=compose(C,tt);W,eig=v71.whiten(G);D=M@W
    # Optimize native m4; correction preserves m0..m4, injection preserves m1..m5.
    q0,rank4,_=opt(D[:4],D[4]);v,rank5,vis5=opt(D[:5],D[5]);inj,rankinj,vis0=opt(D[1:6],D[0]);
    v=v/(D[5]@v);inj=inj/(D[0]@inj);m4=float(D[4]@q0);native_ratio=float(D[5]@q0/m4);assert m4>0
    qb=q0-(D[5]@q0)*v
    # Nullspace of m0..m5; optionally increase m7 without changing m4 or m5.
    # Use a fixed balanced source, not a per-root optimized source.
    bnorm=norm(qb);ratio_scale=max(.5*abs(native_ratio),.5);direction=m4*ratio_scale*v
    v7,rank6,vis7=opt(D[:6],D[7]); v7 *= 1 if D[7]@qb>=0 else -1
    qvis=qb+bnorm*v7
    variants={'native':q0,'balanced':qb,'balanced_visible':qvis,'negative':qb-direction,'positive':qb+direction}
    # Finite difference check in dimensionless lambda around balanced, at largest injection only.
    variants.update({'sensitivity_minus':qb-.1*direction,'sensitivity_plus':qb+.1*direction})
    maxjet=max(max(r['field_jet_residual'],r['eigen_jet_residual']) for r in j['rows'])
    out['folds'].append(dict(**group,fold_p=p,delta_cubic=d3,delta_quadratic=-pp[2],parameter_linear=pp[1],gap_fold=gg[0],square_root_factor=a,chart_inverse_error=chart_err,max_jet_residual=maxjet,force_rank=W.shape[1],gram_condition=eig[-1]/eig[eig>1e-12*eig[-1]][0],rank4=rank4,rank5=rank5,rank_injection=rankinj,rank6=rank6,seventh_visibility=vis7,native_ratio=native_ratio,balance_force_cost=bnorm,ratio_scale=ratio_scale,correction_visibility=vis5,injection_visibility=vis0))
    for k in range(8):out['coordinate_jets'].append(dict(**group,order=k,s_of_t=ss[k],t_of_s=tt[k],parameter=pp[k],gap=gg[k]))
    cache={}
    def state(t):
        t=float(t)
        if t not in cache:
            y1,p1,md1,ph,ell,_,e=v70.local_state(P,j,a*t);gap=md1['generalized_gap'];delta=p-p1
            if delta<=0 or abs(gap)<1e-9:raise RuntimeError('invalid local state')
            floor=max(5e-12,10*norm(P.J(y1)(ph)-gap*ph),10*abs(gg[0]))*max(norm(ell),1.)
            cache[t]=(delta,gap,ell@B,floor,e)
        return cache[t]
    pairmap={}
    for level,delta0 in enumerate(levels):
        r0=np.sqrt(delta0)
        for name,q in variants.items():
            if name.startswith('sensitivity_') and level!=0:continue
            q=q.copy();q+=(-m4*r0**4-float(D[0]@q))*inj;c=W@q;f=float(np.sqrt(c@G@c));m=M@c/f;n=C@c/f;bsize=norm(B@c)/f;target=-m4*r0**4
            out['design'].append(dict(**group,level=level,variant=name,delta0=delta0,force_norm=f,native_ratio=native_ratio,physical_ratio=m[5]/m[4],local_ratio=n[5]/n[4],coordinate_balance=2*d3,leading_balance=-m[5]/m[4],seventh_ratio=m[7]/m[4],low_relative=max(abs(m[1:4]))/abs(m[4]),injection_relative_error=abs((D[0]@q-target)/target),**{f'm{k}':m[k] for k in range(8)},**{f'n{k}':n[k] for k in range(8)}))
            for i,val in enumerate(c):out['source_coefficients'].append(dict(**group,level=level,variant=name,index=i,coefficient=val))
            def response(t):
                d,g,L,fl,e=state(t);return d,g,float(L@c/f),fl*bsize,e
            def modelroot(b,order):
                fun=lambda r:float(v70.poly_eval(m[:order+1],b*r));lo=.55*r0;hi=1.6*r0
                return brentq(fun,lo,hi,xtol=1e-14) if fun(lo)*fun(hi)<0 else np.nan
            pair={}
            for b in (-1,1):
                mr=modelroot(b,7);mr=mr if np.isfinite(mr) else r0
                tc=abs(float(v70.poly_eval(tt,b*mr)));lo=.82*tc;hi=1.18*tc
                def func(r):return response(b*r)[2]
                L=response(b*lo);H=response(b*hi)
                row=dict(**group,level=level,variant=name,branch=b,delta0=delta0,model4_delta=modelroot(b,4)**2,model5_delta=modelroot(b,5)**2,model7_delta=modelroot(b,7)**2,bracket_lo=lo,bracket_hi=hi,status='NO_RESOLVED_BRACKET')
                if L[2]*H[2]<0 and abs(L[2])>L[3] and abs(H[2])>H[3]:
                    r=brentq(func,lo,hi,xtol=2e-11,rtol=1e-12);t=b*r;d,g,N,fl,e=response(t);dh=min(r*.001,(hi-lo)*.02);lp=response(t-dh);hp=response(t+dh);slope=(hp[2]-lp[2])/(2*dh);dpdt=(hp[0]-lp[0])/(2*dh);unc=abs(dpdt)*fl/max(abs(slope),1e-300)
                    # At a root, derivative of normalization has no effect; keep exact coefficient derivative for sensitivity.
                    dl=float(state(t)[2]@(W@direction)/f);sens=-dpdt*dl/slope if slope else np.nan
                    row.update(status='BRACKETED_NUMERICAL_ROOT',t=t,delta=d,gap=g,numerator=N,numerator_floor=fl,field_residual=e,slope=slope,delta_slope=dpdt,delta_uncertainty_proxy=unc,implicit_delta_sensitivity=sens)
                    pair[b]=row
                out['roots'].append(row)
            if len(pair)==2:
                dm,dp=pair[-1]['delta'],pair[1]['delta'];mean=(dp+dm)/2;diff=dp-dm;u=pair[-1]['delta_uncertainty_proxy']+pair[1]['delta_uncertainty_proxy'];modm,modp=pair[-1]['model7_delta'],pair[1]['model7_delta'];modsplit=(modp-modm)/((modp+modm)/2);leading=-m[5]/m[4]*r0;seventh=-m[7]/m[4]*r0**3
                row=dict(**group,level=level,variant=name,delta0=delta0,delta_mean=mean,delta_minus=dm,delta_plus=dp,signed_split=diff,relative_split=diff/mean,relative_uncertainty=u/mean,split_resolved=abs(diff)>3*u,leading_relative=leading,seventh_relative=seventh,jet7_relative=modsplit,relative_model_error=diff/mean-modsplit)
                out['separation'].append(row);pairmap[(level,name)]=pair
        if level==0 and all((0,x) in pairmap for x in ('balanced','sensitivity_minus','sensitivity_plus')):
            for b in (-1,1):
                z=pairmap[(0,'balanced')][b];l=pairmap[(0,'sensitivity_minus')][b];h=pairmap[(0,'sensitivity_plus')][b];fd=(h['delta']-l['delta'])/.2;unc=(h['delta_uncertainty_proxy']+l['delta_uncertainty_proxy'])/.2
                out['sensitivity'].append(dict(**group,branch=b,delta0=delta0,implicit=z['implicit_delta_sensitivity'],finite_difference=fd,absolute_error=abs(fd-z['implicit_delta_sensitivity']),relative_error=abs(fd-z['implicit_delta_sensitivity'])/max(abs(fd),1e-300),fd_uncertainty_proxy=unc,fd_resolved=bool(abs(fd)>3*unc)))
    for name in ('native','balanced','balanced_visible','negative','positive'):
        rows=[r for r in out['separation'] if all(r[k]==v for k,v in group.items()) and r['variant']==name and r['split_resolved']]
        exponent=float(np.polyfit(np.log([r['delta_mean'] for r in rows]),np.log([abs(r['relative_split']) for r in rows]),1)[0]) if len(rows)>=3 else None
        out['scaling_fits'].append(dict(**group,variant=name,resolved_pairs=len(rows),relative_exponent=exponent,expected_exponent=1.5 if name.startswith('balanced') else .5))
    print('V74 GROUP COMPLETE',group,'states',len(cache),'native ratio',native_ratio,'balance cost',bnorm,flush=True)

def write(path,data):
    for k,rows in data.items():
        if rows:pd.DataFrame(rows).to_csv(path/(k+'.csv'),index=False)

def selftest():
    data={n:pd.read_csv(ROOT/'tests/v72_synthetic'/(n+'.csv')) for n in ('folds','source_coefficients','crossover_design','crossover_response')};v73.validate(data)
    R=np.linspace(1.,4.,6);gaps,V=np.linalg.eigh(np.diag([.10,.15,.25,.4,.6,.8])+np.diag([-0.025]*5,1)+np.diag([-0.025]*5,-1));trace=np.array([.1,.035,.02,.012,.008,.004]);h=.1;P=v71.make_problem(V,gaps,np.sqrt(h)*np.ones(6),h,12.,trace,2.,trace);out={n:[] for n in NAMES};run(P,R,data,dict(Q=0,group='synthetic',experiment='frozen_trace'),out)
    design=pd.DataFrame(out['design']);bal=design[design.variant.str.startswith('balanced')];assert bal.physical_ratio.abs().max()<1e-8;assert design.low_relative.max()<1e-7
    assert len(out['sensitivity'])==2 and len(out['separation'])>=8
    print('V74 SELF TEST PASS',json.dumps(dict(rows={k:len(v) for k,v in out.items()},max_balance_ratio=float(bal.physical_ratio.abs().max()),max_low_relative=float(design.low_relative.max()),fits=out['scaling_fits'],sensitivity=out['sensitivity'])),flush=True);return out

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parent',default='population_geometry_v58');ap.add_argument('--parent-v72',default='population_geometry_v72');ap.add_argument('--parent-v73',default='population_geometry_v73');ap.add_argument('--out-dir',default='population_geometry_v74');ap.add_argument('--q',nargs='+',type=int,choices=[216,1269],default=[216,1269]);ap.add_argument('--cases',nargs='+',choices=['close90','base'],default=['close90','base']);ap.add_argument('--self-test',action='store_true');ap.add_argument('--synthetic-output');args=ap.parse_args()
    if args.self_test:
        data=selftest()
        if args.synthetic_output:
            o=Path(args.synthetic_output);o.mkdir(parents=True,exist_ok=True);write(o,data)
        return
    assert len(set(args.q))==len(args.q) and len(set(args.cases))==len(args.cases)
    prev,jprev=auth73(args.parent_v73);p72=v73.auth72(args.parent_v72);parent=v66.v65.v59.Parent(args.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')))
    mf=(ROOT/'PARENT_V71_OUTPUT_SHA256.txt').read_bytes();assert sha(mf)==v72.MAN71;expected={n:h for h,n in (l.split('  ',1) for l in mf.decode().splitlines())};assert sha((ROOT/'PARENT_V71_FROZEN_FOLDS.csv').read_bytes())==expected['folds.csv'];seed=pd.read_csv(ROOT/'PARENT_V71_FROZEN_FOLDS.csv')
    out=Path(args.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True);data={n:[] for n in NAMES}
    for q in args.q:
        for case in args.cases:
            group=dict(Q=q,group=case,experiment='frozen_trace');arch=v73.subset(p72,q,case);ref=seed.query('Q==@q and group==@case and grid=="h"').iloc[0];r73=prev.query('Q==@q and group==@case').iloc[0];j73=jprev.query('Q==@q and group==@case and source=="inject_0_opposite"').set_index('order');row,b,r,x=v66.v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);assert abs(lam-ref.multiplier)<1e-10;mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));h=b.dz;hh=h/4;w=b.w[:,0]*np.sqrt(hh/h);P=v71.make_problem(V,mu-lam,w,hh,float(ref.shell_length)-hh*1e-8,np.asarray(r[:,-1],float),float(ref.radius_scale),np.asarray(x[:,-1],float));run(P,b.R,arch,group,data,r73,j73);del P;write(out,data)
    report=dict(classification=CLASS,arguments=vars(args),parent_v73=MAN73,parent_v72=v73.MAN72,rows={k:len(v) for k,v in data.items()},environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),limitations=['Finite radial and axial h/4 shell; fixed trace/multiplier.','Source-space interventions, not a nonlinear modification of the equilibrium.','Physical signed square-root coordinate ignores finite fold linear residual in the analytic chart.','Numerical brackets and heuristic uncertainty, not interval certificates.','Balanced exponent conditional on nonzero seventh coefficient and resolved lower-order residuals.'])
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# V74 Oriented opening–closure balance\n\n'+json.dumps(report,indent=2)+'\n\n## Scaling\n'+pd.DataFrame(data['scaling_fits']).to_string(index=False)+'\n\n## Root sensitivity\n'+pd.DataFrame(data['sensitivity']).to_string(index=False)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V74 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
