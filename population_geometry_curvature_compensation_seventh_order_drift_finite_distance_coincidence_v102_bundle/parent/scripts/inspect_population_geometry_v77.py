#!/usr/bin/env python3
"""Center/half-width scaling: analytic jets, parity quotient, independent local continuation."""
import argparse, io, json, zipfile, platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import brentq
import inspect_population_geometry_v75 as v75
import inspect_population_geometry_v76 as v76
v74,v70,v71,v66,v72=v75.v74,v75.v70,v75.v71,v75.v66,v75.v72
ROOT=Path(__file__).resolve().parents[1]; sha=v75.sha; norm=np.linalg.norm
MAN75='00b7ec90eef3d7636d2442df5e84bb146d5bd574ab30d86a12dab6dbf43f44ce'
NAMES=v76.NAMES+['correction_coefficients','shape_corrections','correction_fits','v76_replay']
MAN76='8d810545274d176b1d7de1357fda67e00e6771456679087fbfc73b2a2e8dd427'
LEVELS=(.036,.030,.024,.018,.015,.012,.009,.0075,.006,.0045,.003,.0015,.00075)
CLASS='FINITE_RADIAL_FROZEN_TRACE_CENTER_WIDTH_HIGHER_ORDER_SHAPE_CORRECTION_DIAGNOSTIC_ONLY'
def auth75(path):
    p=Path(path); z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v75/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==MAN75,'v75 manifest mismatch'
        for l in m.decode().splitlines():
            h,n=l.split('  ',1);assert sha(read(n))==h,n
        print('V76 V75 AUTHENTICATED',len(m.splitlines()),flush=True)
        return {n:pd.read_csv(io.BytesIO(read(n+'.csv'))) for n in ('folds','coincidence','source_coefficients','breathing')}
    finally:
        if z:z.close()
def parity(L,D):
    le,lo=(L[1]+L[0])/2,(L[1]-L[0])/2;de,do=(D[1]+D[0])/2,(D[1]-D[0])/2
    den=de*de-do*do
    return np.array([-le*de/den,lo*do/den,-lo*de/den,le*do/den]),(le,lo,de,do)
def run(P,R,arch,prev,group,out,levels=LEVELS,previous76=None):
    bc,bl,bk,afferr=v75.family(arch);ref=arch['folds'].iloc[0];old=arch['design'].query('level==0 and variant=="balanced"').iloc[0]
    y,p,phi,md,fold=v71.locate_free(P);assert abs(p-ref.fold_p)<2e-8
    B,F=v70.bank(P,R);G=F.T@F;del F
    c0=bc+old.delta0**2*bk;f0=np.sqrt(c0@G@c0);assert abs(f0/old.force_norm-1)<1e-7
    if ((v70.v68.projector(P,phi)[0]@B)@c0)*old.m0<0:phi=-phi
    j=v70.jets(P,y,p,phi,md,order=10);a=md['square_root_factor'];assert abs(a/ref.square_root_factor-1)<1e-6
    C=np.stack([e@B for e in j['ell']])*a**np.arange(11)[:,None];pp=np.asarray(j['p'])*a**np.arange(11);ss,tt,chart=v74.physical_chart(pp,K=9);M=v74.compose(C,tt,K=9)
    err=max(abs(M[k]@c0/f0-old[f'm{k}']) for k in range(8));assert err<1e-7,err
    m4=float(M[4]@bc);bb=M@bc/m4;aa=M@bl/m4;kk=M@bk/m4;cm=-aa[6]/2;cw=-aa[5]/2;pred=-bb[7]/aa[5]
    assert abs(m4)>0 and abs(cw)>0
    prevf=prev['folds'].iloc[0];assert abs(prevf.fold_p-p)<2e-8 and abs(prevf.a5-aa[5])<1e-6
    out['folds'].append(dict(**group,fold_p=p,m4=m4,a5=aa[5],a6=aa[6],center_prefactor=cm,halfwidth_prefactor=cw,dominance_prefactor=abs(cw/cm) if cm else np.nan,lambda_slope_prediction=pred,affine_replay_error=afferr,parent_jet_error=err,chart_inverse_error=chart,max_jet_residual=max(max(r['field_jet_residual'],r['eigen_jet_residual']) for r in j['rows'])))
    for i in range(10):out['coefficients'].append(dict(**group,order=i,balanced=bb[i],lambda_direction=aa[i],injection_direction=kk[i]))
    C1=-aa[8]/2+3*bb[6]*aa[6]/4+aa[5]*bb[7]/4
    T1=-aa[7]/2+3*bb[6]*aa[5]/4
    leakage=max(np.max(abs(bb[[0,1,2,3,5]])),np.max(abs(aa[:5])),np.max(abs(kk[1:6])),abs(kk[0]+1))
    out['correction_coefficients'].append(dict(**group,C0=cm,C1=C1,T0=cw,T1=T1,b6=bb[6],b7=bb[7],a5=aa[5],a6=aa[6],a7=aa[7],a8=aa[8],center_direct_correction=-aa[8]/2,center_even_denominator_correction=3*bb[6]*aa[6]/4,center_mixed_correction=aa[5]*bb[7]/4,width_direct_correction=-aa[7]/2,width_even_denominator_correction=3*bb[6]*aa[5]/4,normalized_constraint_leakage=leakage))
    if previous76 is not None:
        archived=previous76['coefficients'].sort_values('order')
        error=max(np.max(abs(archived[n].to_numpy()-v[:8])) for n,v in [('balanced',bb),('lambda_direction',aa),('injection_direction',kk)])
        assert error<1e-6,('v76 jet replay',error)
    cache={}
    def state(t):
        t=float(t)
        if t not in cache:
            y1,p1,md1,ph,ell,_,e=v70.local_state(P,j,a*t);gap=md1['generalized_gap'];delta=p-p1
            floor=max(5e-12,10*norm(P.J(y1)(ph)-gap*ph),10*abs(j['g'][0]))*max(norm(ell),1.)
            cache[t]=(delta,ell@B,floor,e)
        return cache[t]
    def at_delta(d,b):
        t0=abs(float(v70.poly_eval(tt,b*np.sqrt(d))))
        return b*brentq(lambda r:state(b*r)[0]-d,.8*t0,1.2*t0,xtol=2e-11,rtol=1e-12)
    def tangent(t,c):
        # Differentiate the bordered equilibrium and the generalized eigenpair in z.
        y1,p1,md1,ph,ell,proj,e=v70.local_state(P,j,a*t);J=P.J(y1);g=md1['generalized_gap'];phi0=j['phi'][0]
        A=lambda v:np.r_[J(v[:-1])-P.l*v[-1],phi0@v[:-1]]
        rhs=np.r_[np.zeros(P.n),1.];ans=v70.solve(P,A,rhs);yz,pz=ans[:-1],ans[-1]
        _,h,proj=v70.v68.projector(P,ph);d1=((2-3*P.rho(y1))*P.scale/P.w).ravel()*yz
        eta1=float(ph@(d1*ph)/h);rhs2=P.K(d1*ph)-eta1*ph
        op=lambda v:J(v)-g*v+proj(v);q=v70.solve(P,op,rhs2);q-=ph*(ph@q)
        hp=P.H(q);ellz=hp/h-ell*(2*float(ph@hp)/h)
        D=float(ellz@(B@c)/(-pz));return D,float(norm(A(ans)-rhs)),float(norm(J(q)-g*q-rhs2)/max(norm(rhs2),1e-300)),float(pz)
    for level,d in enumerate(levels):
        meta=dict(**group,level=level,target_delta=d);ts=[at_delta(d,b) for b in (-1,1)];L=np.stack([state(t)[1] for t in ts]);A=np.column_stack([L@bl,d*d*(L@bk)]);col=norm(A,axis=0);An=A/col;cond=np.linalg.cond(An)
        assert np.isfinite(cond) and cond<1e12
        lam,kr=np.linalg.solve(An,-L@bc)/col;k=kr*d*d;c=bc+lam*bl+k*bk;force=np.sqrt(c@G@c);bcsize=norm(B@c);blsize=norm(B@bl)
        unc=np.abs(np.linalg.inv(A))@np.array([state(t)[2]*bcsize for t in ts]);match=max(abs(state(t)[0]-d) for t in ts)
        cr=dict(**meta,lambda_star=lam,injection_k=k,lambda_uncertainty_proxy=unc[0],lambda_resolved=bool(abs(lam)>3*unc[0]),positive_injection=bool(k>0),condition_scaled=cond,target_match_error=match,construction_residual=norm(L@c)/force)
        out['coincidence'].append(cr)
        # Direct derivative in physical delta, at fixed source and k. Three nested stencils.
        Q=L@bl;Qu=np.array([state(t)[2]*blsize for t in ts]);ds=[];du=[]
        for rel in (.04,.02,.01):
            h=d*rel;D=[];U=[]
            for b in (-1,1):
                low=state(at_delta(d-h,b));high=state(at_delta(d+h,b));D.append(float((high[1]-low[1])@c/(2*h)));U.append((high[2]+low[2])*bcsize/(2*h))
            D=np.array(D);U=np.array(U);ds.append(D);du.append(U)
            for i,b in enumerate((-1,1)):out['derivative_stencil'].append(dict(**meta,branch=b,relative_step=rel,numerator_lambda=Q[i],numerator_delta=D[i],delta_derivative_uncertainty_proxy=U[i],lambda_derivative_uncertainty_proxy=Qu[i],root_sensitivity=-Q[i]/D[i]))
        D=(4*ds[-1]-ds[-2])/3;Dold=(4*ds[-2]-ds[-3])/3;U=(4*du[-1]+du[-2])/3+abs(D-Dold)
        S=-Q/D;Su=(Qu+abs(S)*U)/np.where(abs(D)>U,abs(D)-U,np.nan);su=float(sum(Su)/2)
        Dt=[]
        for i,(b,t) in enumerate(zip((-1,1),ts)):
            dt,fr,er,pz=tangent(t,c);Dt.append(dt);out['tangent_checks'].append(dict(**meta,branch=b,analytic_numerator_delta=dt,stencil_numerator_delta=D[i],absolute_difference=abs(dt-D[i]),stencil_uncertainty_proxy=U[i],field_tangent_residual=fr,eigen_tangent_relative_residual=er,parameter_derivative_z=pz))
        St=-Q/np.array(Dt);tc,tw=(St[1]+St[0])/2,(St[1]-St[0])/2
        center,half=(S[1]+S[0])/2,(S[1]-S[0])/2;terms,par=parity(Q,D)
        # Taylor jet prediction at the same physical distance, with the exact source coefficients.
        s=np.array([-np.sqrt(d),np.sqrt(d)]);num=(M@c)[:8];lamjet=(M@bl)[:8];der=np.arange(1,8)*num[1:];Lj=np.polynomial.polynomial.polyval(s,lamjet);Dj=np.polynomial.polynomial.polyval(s,der)/(2*s);Sj=-Lj/Dj;jc,jw=(Sj[1]+Sj[0])/2,(Sj[1]-Sj[0])/2
        valid=bool(k>0 and np.all(abs(D)>3*U) and np.isfinite(su));cres=bool(valid and abs(center)>3*su);wres=bool(valid and abs(half)>3*su)
        row=dict(**meta,center_sensitivity=center,halfwidth_sensitivity=half,center_uncertainty_proxy=su,halfwidth_uncertainty_proxy=su,center_resolved=cres,halfwidth_resolved=wres,lambda_resolved=cr['lambda_resolved'],center_leading=cm*d*d,halfwidth_leading=cw*d**1.5,center_jet7=jc,halfwidth_jet7=jw,center_scaled=center/d**2,halfwidth_scaled=half/d**1.5,dominance=abs(half/center) if center else np.nan,center_direct_term=terms[0],center_mixed_term=terms[1],halfwidth_direct_term=terms[2],halfwidth_mixed_term=terms[3],lambda_even=par[0],lambda_odd=par[1],delta_even=par[2],delta_odd=par[3],parity_residual=max(abs(center-sum(terms[:2])),abs(half-sum(terms[2:]))),minus_stencil_change=abs(D[0]-Dold[0]),plus_stencil_change=abs(D[1]-Dold[1]),center_tangent=tc,halfwidth_tangent=tw)
        out['sensitivity'].append(row)
        def jet_prediction(order):
            v=lambda x:np.polynomial.polynomial.polyval(s,x[:order+1])
            mat=np.column_stack([v(aa),v(kk)]);cl,ck=np.linalg.solve(mat,-v(bb))
            n=bb[:order+1]+cl*aa[:order+1]+ck*kk[:order+1]
            dd=np.polynomial.polynomial.polyval(s,np.arange(1,order+1)*n[1:])/(2*s);rr=-v(aa)/dd
            return (rr[1]+rr[0])/2,(rr[1]-rr[0])/2,cl,ck
        j7=jet_prediction(7);j8=jet_prediction(8);j9=jet_prediction(9)
        for idx,(name,powr,val,base,slope,res) in enumerate([('center',2.,center,cm,C1,cres),('halfwidth',1.5,half,cw,T1,wres)]):
            scale=d**powr;leading=base*scale;corrected=(base+slope*d)*scale;diff=val-leading
            out['shape_corrections'].append(dict(**meta,observable=name,power=powr,measured=val,uncertainty_proxy=su,resolved=res,correction_resolved=bool(res and abs(diff)>3*su),normalized=val/scale,normalized_uncertainty=su/scale,leading_prefactor=base,analytic_correction=slope,measured_correction=(val/scale-base)/d,correction_uncertainty=su/(scale*d),leading_prediction=leading,corrected_prediction=corrected,jet7_coincidence_prediction=j7[idx],jet8_coincidence_prediction=j8[idx],jet9_coincidence_prediction=j9[idx],leading_error=abs(diff),corrected_error=abs(val-corrected),jet9_error=abs(val-j9[idx]),correction_remainder_scaled=(val-corrected)/scale,jet9_lambda=j9[2],jet9_k=j9[3],jet9_lambda_error=abs(j9[2]-lam)))
        if previous76 is not None:
            match=previous76['sensitivity'][np.isclose(previous76['sensitivity'].target_delta,d,rtol=0,atol=1e-12)]
            if len(match):
                r=match.iloc[0];out['v76_replay'].append(dict(**meta,center_previous=r.center_sensitivity,center_current=center,center_abs_error=abs(center-r.center_sensitivity),halfwidth_previous=r.halfwidth_sensitivity,halfwidth_current=half,halfwidth_abs_error=abs(half-r.halfwidth_sensitivity),center_both_resolved=bool(cres and r.center_resolved),halfwidth_both_resolved=bool(wres and r.halfwidth_resolved)))
        # Independently solve perturbed fixed-k roots, centered at the exact coincidence. Two offsets.
        if level<3:
            for step in (.02,.01):
                pairs=[]
                for sign in (-1,1):
                    cc=c+sign*step*bl;size=norm(B@cc);rr=[];ru=[]
                    for b,t in zip((-1,1),ts):
                        lo=.8*abs(t);hi=1.2*abs(t);fl=state(b*lo);fh=state(b*hi);vl=fl[1]@cc;vh=fh[1]@cc
                        if vl*vh>=0 or abs(vl)<=fl[2]*size or abs(vh)<=fh[2]*size:break
                        root=b*brentq(lambda x:state(b*x)[1]@cc,lo,hi,xtol=2e-11,rtol=1e-12);st=state(root);rr.append(st[0]);ru.append(st[2]*size/max(abs(D[len(rr)-1]),1e-300))
                    if len(rr)==2:pairs.append((np.mean(rr),(rr[1]-rr[0])/2,sum(ru)/2))
                check=dict(**meta,lambda_step=step,available=len(pairs)==2)
                if len(pairs)==2:
                    fd=(np.array(pairs[1][:2])-np.array(pairs[0][:2]))/(2*step);fu=(pairs[0][2]+pairs[1][2])/(2*step)
                    check.update(fd_center=fd[0],fd_halfwidth=fd[1],fd_uncertainty_proxy=fu,center_error=abs(fd[0]-center),halfwidth_error=abs(fd[1]-half),center_fd_resolved=bool(abs(fd[0])>3*fu),halfwidth_fd_resolved=bool(abs(fd[1])>3*fu))
                out['root_checks'].append(check)
        oldr=prev['coincidence'][np.isclose(prev['coincidence'].target_delta,d,rtol=0,atol=1e-12)]
        if len(oldr):
            r=oldr.iloc[0];out['parent_comparison'].append(dict(**meta,parent_lambda=r.lambda_star,new_lambda=lam,lambda_difference=lam-r.lambda_star,parent_reversal_resolved=r.reversal_resolved,parent_fd_center=r.fd_center,parent_fd_halfwidth=r.fd_halfwidth,new_center=center,new_halfwidth=half))
    rows=[r for r in out['sensitivity'] if all(r[k]==v for k,v in group.items())]
    for name,power in [('center',2.),('halfwidth',1.5),('dominance',-.5)]:
        for maxd in (.036,.018,.009):
            rr=[r for r in rows if r['target_delta']<=maxd and (r['center_resolved'] and r['halfwidth_resolved'] if name=='dominance' else r[name+'_resolved'])];key=name if name=='dominance' else name+'_sensitivity';exp=np.nan
            if len(rr)>=3:exp=float(np.polyfit(np.log([r['target_delta'] for r in rr]),np.log([abs(r[key]) for r in rr]),1)[0])
            out['scaling_fits'].append(dict(**group,observable=name,max_delta=maxd,resolved_levels=len(rr),exponent=exp,expected_exponent=power))
    for name in ('center','halfwidth'):
        rr=sorted([r for r in out['shape_corrections'] if all(r[k]==v for k,v in group.items()) and r['observable']==name and r['correction_resolved']],key=lambda r:-r['target_delta'])
        for maxd in (.036,.024,.012):
            sub=[r for r in rr if r['target_delta']<=maxd];x=np.array([r['target_delta'] for r in sub]);y=np.array([r['normalized']-r['leading_prefactor'] for r in sub]);theory=C1 if name=='center' else T1
            fit=float(x@y/(x@x)) if len(x)>=2 else np.nan
            free_slope=free_intercept=holdout_error=np.nan
            if len(x)>=3:free_slope,free_intercept=np.polyfit(x,y,1)
            if len(x)>=4:
                n=(len(x)+1)//2;train=float(x[:n]@y[:n]/(x[:n]@x[:n]));holdout_error=float(np.sqrt(np.mean((y[n:]-train*x[n:])**2)))
            out['correction_fits'].append(dict(**group,observable=name,max_delta=maxd,correction_resolved_levels=len(x),analytic_slope=theory,fitted_slope_fixed_intercept=fit,free_slope=free_slope,free_intercept_offset=free_intercept,holdout_normalized_rmse=holdout_error,relative_slope_error=abs(fit-theory)/abs(theory) if theory else np.nan))
    print('V77 GROUP COMPLETE' ,group,'states',len(cache),'center',sum(r['center_resolved'] for r in rows),'halfwidth',sum(r['halfwidth_resolved'] for r in rows),'prefactors',cm,cw,flush=True)
def write(path,data):
    for k,rows in data.items():
        if rows:pd.DataFrame(rows).to_csv(path/(k+'.csv'),index=False)
def selftest():
    arch={n:pd.read_csv(ROOT/'tests/v74_synthetic'/(n+'.csv')) for n in v75.ARCH};prev={n:pd.read_csv(ROOT/'tests/v75_synthetic'/(n+'.csv')) for n in ('folds','coincidence','source_coefficients','breathing')}
    R=np.linspace(1.,4.,6);gaps,V=np.linalg.eigh(np.diag([.10,.15,.25,.4,.6,.8])+np.diag([-0.025]*5,1)+np.diag([-0.025]*5,-1));h=.1;trace=np.array([.1,.035,.02,.012,.008,.004]);P=v71.make_problem(V,gaps,np.sqrt(h)*np.ones(6),h,12.,trace,2.,trace);out={n:[] for n in NAMES};run(P,R,arch,prev,dict(Q=0,group='synthetic',experiment='frozen_trace'),out,levels=(.036,.024,.012,.006));assert len(out['sensitivity'])==4;assert max(r['parity_residual'] for r in out['sensitivity'])<1e-10;assert any(r['halfwidth_resolved'] for r in out['sensitivity']);print('V77 SELF TEST PASS',flush=True);return out
def auth76(path):
    p=Path(path);z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v76/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==MAN76,'v76 manifest mismatch'
        for line in m.decode().splitlines():
            h,n=line.split('  ',1);assert sha(read(n))==h,n
        print('V77 V76 AUTHENTICATED',len(m.splitlines()),flush=True)
        return {n:pd.read_csv(io.BytesIO(read(n+'.csv'))) for n in ('coefficients','sensitivity','folds')}
    finally:
        if z:z.close()
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parent',default='population_geometry_v58');ap.add_argument('--parent-v74',default='population_geometry_v74');ap.add_argument('--parent-v75',default='population_geometry_v75');ap.add_argument('--parent-v76',default='population_geometry_v76');ap.add_argument('--out-dir',default='population_geometry_v77');ap.add_argument('--q',nargs='+',type=int,choices=[216,1269],default=[216,1269]);ap.add_argument('--cases',nargs='+',choices=['close90','base'],default=['close90','base']);ap.add_argument('--self-test',action='store_true');ap.add_argument('--synthetic-output');args=ap.parse_args()
    if args.self_test:
        data=selftest()
        if args.synthetic_output:o=Path(args.synthetic_output);o.mkdir(parents=True,exist_ok=True);write(o,data)
        return
    prev76=auth76(args.parent_v76);prev75=auth75(args.parent_v75);prev74=v75.auth74(args.parent_v74);parent=v66.v65.v59.Parent(args.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')))
    mf=(ROOT/'PARENT_V71_OUTPUT_SHA256.txt').read_bytes();assert sha(mf)==v72.MAN71;expected={n:h for h,n in (l.split('  ',1) for l in mf.decode().splitlines())};assert sha((ROOT/'PARENT_V71_FROZEN_FOLDS.csv').read_bytes())==expected['folds.csv'];seed=pd.read_csv(ROOT/'PARENT_V71_FROZEN_FOLDS.csv')
    out=Path(args.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True);data={n:[] for n in NAMES}
    for q in args.q:
        for case in args.cases:
            group=dict(Q=q,group=case,experiment='frozen_trace');arch=v75.subset(prev74,q,case);prev=v75.subset(prev75,q,case);ref=seed.query('Q==@q and group==@case and grid=="h"').iloc[0];row,b,r,x=v66.v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);assert abs(lam-ref.multiplier)<1e-10;mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));h=b.dz;hh=h/4;w=b.w[:,0]*np.sqrt(hh/h);P=v71.make_problem(V,mu-lam,w,hh,float(ref.shell_length)-hh*1e-8,np.asarray(r[:,-1],float),float(ref.radius_scale),np.asarray(x[:,-1],float));run(P,b.R,arch,prev,group,data,previous76=v75.subset(prev76,q,case));del P;write(out,data)
    report=dict(classification=CLASS,arguments=vars(args),parent_v76=MAN76,parent_v75=MAN75,parent_v74=v75.MAN74,rows={k:len(v) for k,v in data.items()},environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),limitations=['Finite radial and axial h/4 shell; fixed trace/multiplier.','Coincidence uses two adjustable source coefficients. Derivatives hold injection fixed.','Numerical uncertainty proxies are not interval certificates; root FD proxy uses central slope.','Taylor truncation and stencil agreement are diagnostics; no dynamical memory.','Ideal constrained series neglects measured low-order leakage; full jet9 prediction retains it. Correction fits require resolved departure from leading law.'])
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# V77 Higher-order center and width corrections\n\n'+json.dumps(report,indent=2)+'\n\n## Scaling\n'+pd.DataFrame(data['scaling_fits']).to_string(index=False)+'\n\n## Correction coefficients\n'+pd.DataFrame(data['correction_coefficients']).to_string(index=False)+'\n\n## Correction fits\n'+pd.DataFrame(data['correction_fits']).to_string(index=False)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V77 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
