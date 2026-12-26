#!/usr/bin/env python3
"""Critical residue geometry of the authenticated v67 finite exterior."""
import argparse, hashlib, io, json, platform, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.sparse.linalg import LinearOperator, eigsh
import inspect_population_geometry_v67 as v67
v66=v67.v66
ROOT=Path(__file__).resolve().parents[1]
MAN67='1d174f41da83b66f992c47e22fe3030b454eaa98441bce2930c9fdfd618a75ac'
CLASS='FINITE_SHELL_CRITICAL_MODE_RESIDUE_DIAGNOSTIC_ONLY'
sha=lambda b:hashlib.sha256(b).hexdigest()
norm=np.linalg.norm

def auth67(path):
    p=Path(path); z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v67/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt')
        if sha(m)!=MAN67:raise RuntimeError('v67 manifest mismatch')
        for l in m.decode().splitlines():
            h,n=l.split('  ',1)
            if sha(read(n))!=h:raise RuntimeError('v67 hash mismatch '+n)
        print('V68 V67 AUTHENTICATED',len(m.splitlines()),flush=True)
        return pd.read_csv(io.BytesIO(read('folds.csv')))
    finally:
        if z:z.close()

def locate(P,ref):
    # Reconstruct both sides by the archived arclength procedure; no fold state is archived.
    z=np.r_[np.zeros(P.n),0.];t=np.r_[P.l,1.];t/=norm(t);ds=.055; bracket=None
    for k in range(120):
        zn,info=P.arc(z,t,ds)
        if info['status']!='CONVERGED':
            ds*=.5
            if ds<2e-5:raise RuntimeError('fold arc failed')
            continue
        tn=P.tangent(zn,t)
        if t[-1]>0>tn[-1]:bracket=(z,t,zn,tn);break
        z,t=zn,tn
        if info['newton_iterations']<=4:ds=min(.055,ds*1.25)
    if bracket is None:raise RuntimeError('no fold bracket')
    l,tl,r,tr=bracket
    for k in range(35):
        d=r-l;dist=norm(d)
        if dist<2e-9:break
        m,info=P.arc(l,d/dist,dist*.5)
        if info['status']!='CONVERGED':raise RuntimeError('fold refinement failed')
        tm=P.tangent(m,tl)
        if tm[-1]>0:l,tl=m,tm
        else:r,tr=m,tm
    z,t=(l,tl) if abs(tl[-1])<abs(tr[-1]) else (r,tr)
    md,phi=P.mode(z[:-1]);assert phi is not None
    assert abs(md['generalized_gap'])<1e-6 and abs(t[-1])<1e-6
    assert abs(z[-1]-ref)<2e-8,('parent fold mismatch',z[-1],ref)
    return z[:-1],z[-1],phi,md,dict(fold_p=float(z[-1]),parent_fold_p=float(ref),fold_replay_error=float(abs(z[-1]-ref)),fold_residual=float(norm(P.F(z[:-1],z[-1]))),bracket_width=float(norm(r-l)),dp_darc=float(t[-1]),**md)

def projector(P,phi):
    hp=P.H(phi);h=float(phi@hp);assert h>0
    ell=hp/h
    return ell,h,lambda b:phi*(ell@b)

def measure(P,y,p,phi0,ell0,h0,md0,delta,branch,random_seed=68):
    md,phi=P.mode(y,phi0)
    if phi is None:raise RuntimeError('critical mode unavailable')
    if phi@phi0<0:phi=-phi
    ell,h,proj=projector(P,phi);g=md['generalized_gap'];J=P.J(y)
    if abs(g)<1e-9:raise RuntimeError('gap unresolved for selected delta')
    # J+eta P replaces only critical eigenvalue by one. Project out residual leakage.
    A=lambda x:J(x)+(1-g)*proj(x)
    rng=np.random.default_rng(random_seed)
    # Same deterministic shell sources at every delta; use independent boundary shapes.
    radial=np.asarray(P.sh.V[:,min(1,P.shape[0]-1)],float)
    high=(P.sh.linear(radial)/P.scale).ravel();random=rng.normal(size=P.n)
    # Euclidean normalization used only for probe-bank columns, not physical-source ratios.
    unit=lambda x:x/max(norm(x),1e-300)
    amp=P.l;trans=p*P.direction
    sources={'amplitude':amp,'translation':trans,'radial_probe':unit(high),'bulk_probe':unit(random)}
    # Exact dark source at this state, and fixed fold-dark source (tests boundedness).
    # Independent deterministic radial probe remains meaningful even if amp/trans nearly collinear.
    sources['moving_dark']=unit(high-proj(high)) if norm(high-proj(high))>1e-12*norm(high) else unit(random-proj(random))
    dark0=high-phi0*(ell0@high)
    if norm(dark0)<1e-12*norm(high):dark0=random-phi0*(ell0@random)
    sources['fold_dark']=unit(dark0)
    # Cancellation between the two historical physical sources; no invented external forcing.
    coeff=float(ell@trans/(ell@amp));combo=trans-coeff*amp
    if norm(combo)>1e-10*norm(trans):sources['paired_dark']=unit(combo)
    mode=dict(**md,gap=float(g),h_energy=h,dual_norm=float(norm(ell)),projector_norm=float(norm(phi)*norm(ell)),dual_pairing=float(ell@phi),right_eigen_residual=float(norm(J(phi)-g*phi)),left_eigen_residual=float(norm(ell-P.deriv(y)*P.K(ell)-g*ell)),mode_overlap=float(phi@phi0),dual_overlap=float(ell@ell0/(norm(ell)*norm(ell0))),gap_scaled=float(g/np.sqrt(delta)),gap_normal_form_prediction=float(branch*md0['square_root_factor']*md0['fold_curvature']/h0),translation_cancellation_coefficient=coeff,translation_cancellation_relative_source=float(norm(combo)/max(norm(trans),1e-300)),regular_H_bound=float(1/(1-md['eta_second'])) if md['eta_second']<1 else np.nan)
    rows=[];full=[];res=[];regular=[];face=[];faceres=[];basis=[]
    for name,b in sources.items():
        c=float(ell@b);pole=phi*c/g;rhs=b-proj(b)
        v,flag,e,it=P.solve_lin(J,b,tol=2e-11)
        reg,flag2,e2,it2=P.solve_lin(A,rhs,tol=2e-11);reg=reg-proj(reg)
        reco=pole+reg;foldres=phi0*(ell0@b);face_v=v.reshape(P.shape)[:,0];face_p=pole.reshape(P.shape)[:,0]
        nb=max(norm(b),1e-300);nv=max(norm(v),1e-300)
        rows.append(dict(source=name,source_norm=float(nb),critical_coupling=c,fold_coupling=float(ell0@b),normalized_coupling=float(c/(nb*norm(ell))),full_norm=float(nv),pole_norm=float(norm(pole)),regular_norm=float(norm(reg)),regular_gain=float(norm(reg)/nb),regular_H_gain=float(np.sqrt(max(0,reg@P.H(reg))/max(b@P.H(b),1e-300))),full_gain=float(nv/nb),signed_gap_response=float(g*(ell@v)/nb),gap_response_norm=float(norm(g*v)/nb),residue_error=float(norm(g*v-proj(b))/nb),fold_residue_error=float(norm(g*v-foldres)/nb),reconstruction_relative_error=float(norm(v-reco)/nv),full_linear_residual=float(e/nb),regular_linear_residual=float(norm(J(reg)-rhs)/nb),regular_dual_leakage=float(abs(ell@reg)/nb),full_status=int(flag),regular_status=int(flag2),full_iterations=it,regular_iterations=it2,face_norm=float(norm(face_v)),face_pole_norm=float(norm(face_p)),face_regular_norm=float(norm(reg.reshape(P.shape)[:,0])),face_reconstruction_relative_error=float(norm((v-reco).reshape(P.shape)[:,0])/max(norm(face_v),1e-300))))
        if name in ('amplitude','translation','radial_probe','bulk_probe'):
            full.append(v/nb);res.append(proj(b)/nb);regular.append(reg/nb);face.append(face_v/nb);faceres.append(face_p*g/nb);basis.append(b/nb)
    # Probe matrix is a restricted set of responses, NOT a full resolvent singular spectrum.
    U=np.column_stack(full);R=np.column_stack(res);W=np.column_stack(regular);B=np.column_stack(basis);F=np.column_stack(face);FR=np.column_stack(faceres)
    sv=np.linalg.svd(U,compute_uv=False);svf=np.linalg.svd(F,compute_uv=False);svb=np.linalg.svd(B,compute_uv=False)
    bank=dict(probe_count=len(full),source_matrix_sigma_min=float(svb[-1]),response_sigma1=float(sv[0]),response_sigma2=float(sv[1]),response_rank_ratio=float(sv[1]/sv[0]),face_sigma1=float(svf[0]),face_sigma2=float(svf[1]) if len(svf)>1 else 0.,face_rank_ratio=float(svf[1]/svf[0]) if len(svf)>1 else 0.,scaled_residue_error=float(norm(g*U-R)/max(norm(R),1e-300)),face_scaled_residue_error=float(norm(g*F-FR)/max(norm(FR),1e-300)),regular_matrix_norm=float(np.linalg.svd(W,compute_uv=False)[0]),physical_response_ratio=float(rows[1]['full_norm']/rows[0]['full_norm']),signed_coupling_ratio=coeff,fold_coupling_ratio=float((ell0@trans)/(ell0@amp)),signed_response_ratio=float((ell@full[1])*norm(trans)/((ell@full[0])*norm(amp))))
    return mode,rows,bank

def scan(P,ref,deltas):
    yf,pf,phi0,md0,fold=locate(P,ref);ell0,h0,_=projector(P,phi0);fold.update(fold_h_energy=h0,fold_dual_norm=float(norm(ell0)))
    modes=[];sources=[];banks=[]
    for delta in deltas:
        for branch in (-1,1):
            p=pf-delta;y,info=P.newton(yf+branch*md0['square_root_factor']*np.sqrt(delta)*phi0,p)
            if info['status']!='CONVERGED':raise RuntimeError(('local branch Newton failed',delta,branch,info))
            coord=float(phi0@(y-yf));assert coord*branch>0
            mode,rr,bank=measure(P,y,p,phi0,ell0,h0,md0,delta,branch)
            base=dict(delta_p=delta,branch=branch,p=float(p),field_residual=info['residual'],mode_displacement=coord)
            modes.append(dict(**base,**mode));sources.extend(dict(**base,**r) for r in rr);banks.append(dict(**base,**bank))
    return fold,modes,sources,banks

def selftest():
    # Exact non-Euclidean two-mode matrix, including a dark source and signed pole.
    H=np.array([[3.,.6],[.6,1.4]]);K=np.linalg.inv(H);D=np.diag([1.,.2]);ev=np.linalg.eigvals(K@D).max();D*=1/ev
    eta,vec=scipy.linalg.eigh(D,H);phi=vec[:,-1];phi/=norm(phi);ell=H@phi/(phi@H@phi);P0=np.outer(phi,ell);errs=[]
    for g in [.01,-.01,1e-5]:
        J=np.eye(2)-(1-g)*K@D;R=np.linalg.solve(J+(1-g)*P0,np.eye(2)-P0);v=np.linalg.inv(J);errs.append(norm(v-P0/g-R)/norm(v));assert norm(R@phi)<1e-10
    assert max(errs)<1e-9,errs
    # Nonlinear radial shell test, with genuine v67 geometry and actual solve paths.
    sh=v66.Shell(np.eye(2),np.array([.95,.85]),np.ones(2),.2,12.)
    P=v67.Problem(sh,np.array([.1,.03]),2.,np.array([.2,-.01]))
    # Find synthetic fold without a reference by scalar branch search, then locate using its own result.
    z=np.r_[np.zeros(P.n),0.];t=np.r_[P.l,1.];t/=norm(t)
    for i in range(200):
        zn,inf=P.arc(z,t,.055);assert inf['status']=='CONVERGED';tn=P.tangent(zn,t)
        if t[-1]>0>tn[-1]:break
        z,t=zn,tn
    else:raise RuntimeError('synthetic no fold')
    # Same independent bracket refinement, then full scan.
    l,tl,r,tr=z,t,zn,tn
    for i in range(35):
        d=r-l;ds=norm(d)
        if ds<2e-9:break
        m,inf=P.arc(l,d/ds,ds*.5);assert inf['status']=='CONVERGED';tm=P.tangent(m,tl)
        if tm[-1]>0:l,tl=m,tm
        else:r,tr=m,tm
    ref=float((l if abs(tl[-1])<abs(tr[-1]) else r)[-1]);fold,m,s,b=scan(P,ref,[1e-3,1e-5])
    assert max(x['reconstruction_relative_error'] for x in s)<1e-6
    assert max(x['full_linear_residual'] for x in s)<1e-8
    assert max(x['full_gain'] for x in s if x['source']=='moving_dark')<10
    print('V68 SELF TEST PASS',dict(dense_error=max(errs),synthetic_fold=ref,max_reconstruction=max(x['reconstruction_relative_error'] for x in s),dark_max_gain=max(x['full_gain'] for x in s if x['source']=='moving_dark')),flush=True)

def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--parent',default='population_geometry_v58');a.add_argument('--parent-v66',default='population_geometry_v66');a.add_argument('--parent-v67',default='population_geometry_v67');a.add_argument('--out-dir',default='population_geometry_v68');a.add_argument('--q',nargs='+',type=int,choices=[216,1269],default=[216,1269]);a.add_argument('--cases',nargs='+',choices=v66.CASES,default=v66.CASES);a.add_argument('--shell-lengths',nargs='+',type=float,default=[40.,50.]);a.add_argument('--deltas',nargs='+',type=float,default=[1e-2,1e-3,1e-4,1e-5,1e-6]);a.add_argument('--self-test',action='store_true');a=a.parse_args();selftest()
    if a.self_test:return
    assert all(1e-6<=d<=.01 for d in a.deltas)
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    folds=auth67(a.parent_v67);bd,fit,_=v67.auth66(a.parent_v66);parent=v66.v65.v59.Parent(a.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')))
    data={n:[] for n in ('fold_replay','mode_geometry','source_response','probe_rank')}
    for q in a.q:
        for case in a.cases:
            row,b,r,x=v66.v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));t=np.exp(-2*np.arcsinh(b.dz*np.sqrt(mu-lam)/2));w=b.w[:,0];trace=np.asarray(r[:,-1]*w,float)
            R=float(fit.query('Q==@q and case==@case and observable=="field_face" and window==8').iloc[0].radius_estimate)
            for length in a.shell_lengths:
                sh=v66.Shell(V,t,w,b.dz,length);P=v67.Problem(sh,trace,R,np.asarray(x[:,-1]*w,float));fr=folds[(folds.Q==q)&(folds.case==case)&np.isclose(folds.shell_length,sh.length)];assert len(fr)==1 and fr.iloc[0].classification=='NUMERICAL_SIMPLE_FOLD_CANDIDATE'
                meta=dict(Q=q,case=case,L=float(b.z[-1]+b.dz/2),dz=b.dz,shell_length=sh.length,radius_v66=R,multiplier=lam)
                f,m,s,k=scan(P,float(fr.iloc[0].p_real),a.deltas)
                for name,rr in zip(data,([f],m,s,k)):data[name].extend(dict(**meta,**x) for x in rr)
                for name,rr in data.items():pd.DataFrame(rr).to_csv(out/(name+'.csv'),index=False)
                print('V68',q,case,sh.length,'fold',f['fold_p'],'max reconstruction',max(x['reconstruction_relative_error'] for x in s),'min rank ratio',min(x['response_rank_ratio'] for x in k),flush=True)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained');df=pd.DataFrame(data['source_response']);bank=pd.DataFrame(data['probe_rank']);m=pd.DataFrame(data['mode_geometry'])
    for _,d in df.groupby(['Q','case','shell_length','branch','source']):
        if d.source.iloc[0] in ('amplitude','translation','moving_dark','fold_dark'):ax[0,0].loglog(d.delta_p,d.full_gain,'.-',label=d.source.iloc[0] if _[:4]==tuple(df.iloc[0][['Q','case','shell_length','branch']]) else None);ax[0,1].loglog(d.delta_p,d.regular_gain,'.-')
    for _,d in bank.groupby(['Q','case','shell_length','branch']):ax[1,0].loglog(d.delta_p,d.response_rank_ratio,'.-')
    for _,d in m.groupby(['Q','case','shell_length','branch']):ax[1,1].semilogx(d.delta_p,d.gap_scaled,'.-')
    for x,yl in zip(ax.flat,['Full response gain','Regular response gain','Restricted response sigma2/sigma1','Signed gap / sqrt(delta)']):x.set(xlabel='Distance from fold',ylabel=yl);x.grid(alpha=.2)
    fig.savefig(out/'residue_geometry.png',dpi=150);plt.close(fig)
    valid=df[(df.full_status==0)&(df.regular_status==0)&(df.full_linear_residual<1e-8)&(df.regular_linear_residual<1e-8)]
    limitations=['Finite weighted radial discretization and matched-linear finite exterior at fixed multiplier; not global constrained dynamics.','Generalized symmetric eigenpair, not full Euclidean singular spectrum; rank tests apply to the stated probe bank.','Deflation identity follows from self-adjointness in H; numerical residuals and bounded regular gain test its implementation, not independent proof of a continuum pole.','Dark sources are deliberately projected; fold-dark is fixed at the fold, moving-dark changes with the state. Paired-dark omitted when cancellation source is too small.','No claim that all complex singularities or all perturbations have been sampled; no interval certification.']
    report=dict(classification=CLASS,arguments=vars(a),parent_v67=MAN67,parent_v66=v67.MAN66,parent_v58=v66.v65.v59.PARENT,environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),rows={k:len(v) for k,v in data.items()},valid_source_rows=len(valid),max_reconstruction_relative_error=float(valid.reconstruction_relative_error.max()) if len(valid) else None,limitations=limitations)
    (out/'run_report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# V68 critical residue geometry\n\n'+json.dumps(report,indent=2)+'\n\n## Source-wise numerical ranges (valid rows only)\n\n'+valid.groupby(['Q','source'])[['full_gain','regular_gain','reconstruction_relative_error','residue_error']].agg(['min','max']).to_string()+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V68 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
