#!/usr/bin/env python3
"""Oriented critical dual drift, fixed source compensation and leakage crossover."""
import argparse, hashlib, io, json, platform, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
import inspect_population_geometry_v68 as v68
v67=v68.v67; v66=v68.v66
ROOT=Path(__file__).resolve().parents[1]
MAN68='a0a0b7bb8baa109926bf96b4c2c85a3c1a41677761e21a8b3be9b2c7a1750f66'
CLASS='FINITE_SHELL_DUAL_DRIFT_AND_FIXED_COMPENSATION_DIAGNOSTIC_ONLY'
norm=np.linalg.norm
sha=lambda x:hashlib.sha256(x).hexdigest()
def auth68(path):
    p=Path(path); z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v68/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==MAN68,'v68 manifest mismatch'
        for l in m.decode().splitlines():
            h,n=l.split('  ',1);assert sha(read(n))==h,n
        print('V69 V68 AUTHENTICATED',len(m.splitlines()),flush=True)
        return pd.read_csv(io.BytesIO(read('fold_replay.csv')))
    finally:
        if z:z.close()
def solve(P,A,b,tol=2e-11):
    v,flag,e,it=P.solve_lin(A,b,tol=tol)
    if flag or e>1e-8*max(norm(b),1e-12):raise RuntimeError(('linear solve',flag,e,norm(b)))
    return v

def derivatives(P,y,phi,md):
    ell,h,proj=v68.projector(P,phi);g=md['generalized_gap'];eta=1-g
    # t=branch sqrt(delta), y'=a phi; H fixed. Euclidean unit gauge.
    a=md['square_root_factor'];d1=((2-3*P.rho(y))*P.scale/P.w).ravel()*a*phi
    e1=float(phi@(d1*phi)/h);g1=-e1
    J=P.J(y);A=lambda v:J(v)-g*v+proj(v)
    rhs=P.K(d1*phi)-e1*phi
    q=solve(P,A,rhs);q-=phi*(phi@q)
    hp=P.H(q);h1=2*float(phi@hp);ell1=hp/h-ell*h1/h
    err=norm(J(q)-g*q-rhs)/max(norm(rhs),1e-300)
    return ell,ell1,q,g1,dict(gap_slope=g1,dual_slope_norm=norm(ell1),right_slope_norm=norm(q),derivative_residual=err,gauge_residual=abs(phi@q),pairing_derivative=abs(ell1@phi+ell@q))

def scan(P,ref,deltas,epsilons):
    yf,pf,phi0,md0,fold=v68.locate(P,ref);ell0,ell1,phi1,g1,diag=derivatives(P,yf,phi0,md0)
    assert abs(g1)>1e-9
    # Common physical sign convention: orient archived translation opposite to amplitude
    # in the H metric. Preserve the applied sign and original scalar overlap.
    overlap=float(ell0@P.direction); sign=-1. if overlap*(ell0@P.l)>0 else 1.
    trans0=sign*pf*P.direction;amp=P.l
    k0=float(ell0@trans0/(ell0@amp))
    rng=np.random.default_rng(69);rad=P.sh.V[:,min(1,P.shape[0]-1)]
    high=(P.sh.linear(rad)/P.scale).ravel();random=rng.normal(size=P.n)
    unit=lambda b:b/max(norm(b),1e-300)
    dark=high-phi0*(ell0@high)
    if norm(dark)<1e-12*norm(high):dark=random-phi0*(ell0@random)
    if abs(ell1@unit(dark))<1e-10*norm(ell1):dark=random-phi0*(ell0@random)
    b0=unit(dark);pair=trans0-k0*amp
    # Double-dark: Euclidean projection onto the nullspace of both dual covectors.
    # Use SVD in the two-row space, not a dense N x N matrix.
    U,s,V=np.linalg.svd(np.stack([ell0/norm(ell0),ell1/max(norm(ell1),1e-300)]),full_matrices=False)
    rank=int(np.sum(s>1e-10*s[0]));V=V[:rank];dd=random-V.T@(V@random)
    if norm(dd)<1e-8*norm(random):dd=high-V.T@(V@high)
    sources={'fold_dark':b0,'double_dark':unit(dd),'amplitude':unit(amp),'translation_fixed':unit(trans0)}
    if norm(pair)>1e-10*norm(trans0):sources['paired_fixed']=unit(pair)
    # Fold regular solution and analytic finite pole limit. Fixed bright leakage is phi0.
    J0=P.J(yf);gap0=md0['generalized_gap'];proj0=lambda x:phi0*(ell0@x)
    A0=lambda x:J0(x)+(1-gap0)*proj0(x)
    limits={}
    for name,b in sources.items():
        reg=solve(P,A0,b-proj0(b));reg-=proj0(reg)
        limits[name]=(reg,phi0*(ell1@b)/g1)
    fold.update(**diag,translation_sign=sign,archived_translation_overlap=overlap,fixed_pair_coefficient=k0,double_dark_rank=rank,fold_dark_coupling=float(ell0@b0),double_dark_coupling=float(ell0@sources['double_dark']),double_dark_drift=float(ell1@sources['double_dark']))
    drift=[]; responses=[]; leakage=[]; symmetry=[]
    for delta in deltas:
        states={}
        for branch in (-1,1):
            t=branch*np.sqrt(delta);p=pf-delta
            y,info=P.newton(yf+t*md0['square_root_factor']*phi0,p)
            if info['status']!='CONVERGED':raise RuntimeError(('branch Newton',info))
            assert (phi0@(y-yf))*t>0
            md,phi=P.mode(y,phi0);assert phi is not None
            if phi@phi0<0:phi=-phi
            ell,h,proj=v68.projector(P,phi);g=md['generalized_gap'];assert abs(g)>1e-9
            J=P.J(y);A=lambda x:J(x)+(1-g)*proj(x)
            meta=dict(delta_p=delta,t=float(t),branch=branch,p=float(p))
            drift.append(dict(**meta,gap=g,gap_over_t=g/t,gap_slope_error=abs(g/t-g1)/abs(g1),dual_drift_norm=norm(ell-ell0),dual_derivative_error=norm((ell-ell0)/t-ell1)/max(norm(ell1),1e-300),right_derivative_error=norm((phi-phi0)/t-phi1)/max(norm(phi1),1e-300),field_residual=info['residual'],eta_second=md['eta_second']))
            vs={};ps={}
            ss=dict(sources,moving_dark=unit(b0-proj(b0)))
            for name,b in ss.items():
                c=float(ell@b);pole=phi*c/g;reg=solve(P,A,b-proj(b));reg-=proj(reg)
                v=solve(P,J,b);reco=norm(v-pole-reg)/max(norm(v),1e-300)
                r0,p0=limits.get(name,(np.zeros(P.n),np.zeros(P.n)))
                fixed_dark=name in ('fold_dark','double_dark','paired_fixed')
                responses.append(dict(**meta,source=name,coupling=c,coupling_over_t=c/t,fold_coupling=float(ell0@b),predicted_coupling_slope=float(ell1@b),pole_gain=norm(pole),signed_pole=float(c/g),predicted_signed_limit=float(ell1@b/g1) if fixed_dark else np.nan,pole_limit_error=norm(pole-p0) if fixed_dark else np.nan,regular_gain=norm(reg),full_gain=norm(v),full_limit_error=norm(v-r0-p0) if fixed_dark else np.nan,reconstruction_error=reco,linear_residual=norm(J(v)-b),face_pole_gain=norm(pole.reshape(P.shape)[:,0])))
                vs[name]=v;ps[name]=pole
            # Exact linear superposition, with independent direct checks of selected points.
            bright=solve(P,J,phi0);cb=float(ell@phi0);c0=float(ell@b0);v0=vs['fold_dark']
            for eps in epsilons:
                for scaling in ('fixed','sqrt_delta','delta'):
                    e=eps*({'fixed':1.,'sqrt_delta':abs(t),'delta':delta}[scaling]);b=b0+e*phi0
                    v=v0+e*bright;c=c0+e*cb;pole=phi*c/g
                    direct_error=np.nan
                    if scaling=='fixed' and eps in (min(epsilons),max(epsilons)):
                        vd=solve(P,J,b);direct_error=norm(v-vd)/max(norm(vd),1e-300)
                    leakage.append(dict(**meta,scaling=scaling,epsilon=eps,actual_leakage=e,source_norm=norm(b),critical_coupling=c,signed_pole=c/g,pole_gain=norm(pole)/norm(b),full_gain=norm(v)/norm(b),extra_response_norm=norm(e*bright),extra_pole_signed=e*cb/g,predicted_extra_pole_signed=e/(g1*t),superposition_residual=norm(J(v)-b)/norm(b),direct_relative_error=direct_error,epsilon_for_unit_extra_pole=abs(g/cb)))
            states[branch]=(ell,phi,g,vs,ps)
        em,pm,gm,vm,rm=states[-1];ep,pp,gp,vp,rp=states[1];dt=2*np.sqrt(delta)
        symmetry.append(dict(delta_p=delta,central_dual_derivative_error=norm((ep-em)/dt-ell1)/max(norm(ell1),1e-300),central_right_derivative_error=norm((pp-pm)/dt-phi1)/max(norm(phi1),1e-300),central_gap_derivative_error=abs((gp-gm)/dt-g1)/abs(g1),fold_dark_pole_sheet_difference=norm(rp['fold_dark']-rm['fold_dark']),fold_dark_full_sheet_difference=norm(vp['fold_dark']-vm['fold_dark']),double_dark_max_pole=max(norm(rp['double_dark']),norm(rm['double_dark']))))
    return fold,drift,responses,leakage,symmetry

def selftest():
    sh=v66.Shell(np.eye(2),np.array([.95,.85]),np.ones(2),.2,12.)
    P=v67.Problem(sh,np.array([.1,.03]),2.,np.array([.2,-.01]))
    # Reference from the authenticated v68 synthetic benchmark, same parameters.
    f,d,r,l,s=scan(P,.5155308720853735,[1e-3,1e-5,1e-6],[-.001,0.,.001])
    assert f['derivative_residual']<1e-7 and f['pairing_derivative']<1e-9
    assert s[-1]['central_dual_derivative_error']<.01 and s[-1]['central_gap_derivative_error']<.01
    assert max(x['reconstruction_error'] for x in r)<1e-6
    assert max(x['superposition_residual'] for x in l)<1e-8
    assert s[-1]['double_dark_max_pole']<s[0]['double_dark_max_pole']
    assert s[-1]["fold_dark_pole_sheet_difference"]<s[0]["fold_dark_pole_sheet_difference"]
    print('V69 SELF TEST PASS',json.dumps(dict(derivative_residual=f['derivative_residual'],gap_slope=f['gap_slope'],central_dual_error=s[-1]['central_dual_derivative_error'],central_gap_error=s[-1]['central_gap_derivative_error'],dark_sheet_difference=[x['fold_dark_pole_sheet_difference'] for x in s],double_dark_pole=[x['double_dark_max_pole'] for x in s],max_reconstruction=max(x['reconstruction_error'] for x in r),max_superposition_residual=max(x['superposition_residual'] for x in l))),flush=True)

def main():
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('58','66','67','68'):a.add_argument('--parent' if n=='58' else '--parent-v'+n,default='population_geometry_v'+n)
    a.add_argument('--out-dir',default='population_geometry_v69');a.add_argument('--q',nargs='+',type=int,choices=[216,1269],default=[216,1269]);a.add_argument('--cases',nargs='+',choices=v66.CASES,default=v66.CASES);a.add_argument('--shell-lengths',nargs='+',type=float,default=[40.,50.]);a.add_argument('--deltas',nargs='+',type=float,default=[1e-2,1e-3,1e-4,1e-5,1e-6]);a.add_argument('--epsilons',nargs='+',type=float,default=[-.01,-.001,-.0001,0.,.0001,.001,.01]);a.add_argument('--self-test',action='store_true');a=a.parse_args();selftest()
    if a.self_test:return
    assert all(1e-6<=d<=.01 for d in a.deltas)
    folds=auth68(a.parent_v68);v68.auth67(a.parent_v67);_,fit,_=v67.auth66(a.parent_v66);parent=v66.v65.v59.Parent(a.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')))
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    data={n:[] for n in ('fold_derivatives','dual_drift','fixed_responses','leakage','sheet_symmetry')}
    for q in a.q:
        for case in a.cases:
            row,b,r,x=v66.v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));t=np.exp(-2*np.arcsinh(b.dz*np.sqrt(mu-lam)/2));w=b.w[:,0];trace=np.asarray(r[:,-1]*w,float)
            R=float(fit.query('Q==@q and case==@case and observable=="field_face" and window==8').iloc[0].radius_estimate)
            for length in a.shell_lengths:
                sh=v66.Shell(V,t,w,b.dz,length);P=v67.Problem(sh,trace,R,np.asarray(x[:,-1]*w,float));fr=folds[(folds.Q==q)&(folds.case==case)&np.isclose(folds.shell_length,sh.length)];assert len(fr)==1
                meta=dict(Q=q,case=case,L=float(b.z[-1]+b.dz/2),dz=b.dz,shell_length=sh.length,radius_v66=R,multiplier=lam)
                f,d,r,l,s=scan(P,float(fr.iloc[0].fold_p),a.deltas,a.epsilons)
                for name,rr in zip(data,([f],d,r,l,s)):data[name].extend(dict(**meta,**x) for x in rr)
                for name,rr in data.items():pd.DataFrame(rr).to_csv(out/(name+'.csv'),index=False)
                print('V69',q,case,sh.length,'gap slope',f['gap_slope'],'central dual error',s[-1]['central_dual_derivative_error'],'dark sheet difference',s[-1]['fold_dark_pole_sheet_difference'],flush=True)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained');d=pd.DataFrame(data['dual_drift']);r=pd.DataFrame(data['fixed_responses']);l=pd.DataFrame(data['leakage']);s=pd.DataFrame(data['sheet_symmetry'])
    for _,g in d.groupby(['Q','case','shell_length','branch']):ax[0,0].loglog(g.delta_p,g.dual_derivative_error,'.-')
    for _,g in r[r.source.isin(['fold_dark','double_dark'])].groupby(['Q','case','shell_length','branch','source']):ax[0,1].loglog(g.delta_p,g.pole_gain,'.-')
    for _,g in l[(l.epsilon==max(a.epsilons))].groupby(['Q','case','shell_length','branch','scaling']):ax[1,0].loglog(g.delta_p,g.extra_response_norm,'.-')
    for _,g in s.groupby(['Q','case','shell_length']):ax[1,1].loglog(g.delta_p,g.fold_dark_pole_sheet_difference,'.-')
    for x,yl in zip(ax.flat,['One-sided dual derivative error','Fixed/double dark pole gain','Leakage extra response','Fold-dark pole sheet difference']):x.set(xlabel='Distance from fold',ylabel=yl);x.grid(alpha=.2)
    fig.savefig(out/'dual_drift.png',dpi=150);plt.close(fig)
    report=dict(classification=CLASS,arguments=vars(a),parent_v68=MAN68,parent_v67=v68.MAN67,parent_v66=v67.MAN66,parent_v58=v66.v65.v59.PARENT,environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),rows={k:len(v) for k,v in data.items()},max_reconstruction=float(r.reconstruction_error.max()),max_superposition_residual=float(l.superposition_residual.max()),limitations=['Fixed multiplier, finite weighted exterior; no global equilibrium stability claim.','Double-dark constructed from computed dual and its derivative; finite precision and fold location limit asymptotic tests.','Leakage response uses exact linear superposition, with independent direct solves for signed extreme fixed errors; not finite nonlinear perturbation robustness.','Translation sign convention is relative to amplitude at the fold, not independent proof of a physical orientation.'])
    (out/'run_report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# V69 dual drift and compensation\n\n'+json.dumps(report,indent=2)+'\n\n## Minimum sampled distance by source\n\n'+r[r.delta_p==min(a.deltas)].groupby(['Q','source'])[['pole_gain','regular_gain','full_gain','pole_limit_error','full_limit_error']].agg(['min','max']).to_string()+'\n\n## Central derivative and sheet agreement\n\n'+s[s.delta_p==min(a.deltas)].groupby('Q').agg({'central_dual_derivative_error':['min','max'],'central_gap_derivative_error':['min','max'],'fold_dark_pole_sheet_difference':['min','max']}).to_string()+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V69 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
