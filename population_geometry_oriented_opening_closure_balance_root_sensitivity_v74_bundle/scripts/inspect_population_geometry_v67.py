#!/usr/bin/env python3
"""Finite-shell continuation, fold discrimination, signed-series diagnostics."""
import argparse, hashlib, io, json, platform, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.sparse.linalg import LinearOperator, gmres, eigsh
from scipy.interpolate import pade
import inspect_population_geometry_v66 as v66

ROOT=Path(__file__).resolve().parents[1]
MAN66='0341b7baf0492428aa75ecb068f635113ec4245a93cd9ba3b96b0fb42dc5f746'
CLASS='FINITE_SHELL_ANALYTIC_CONTINUATION_FOLD_DIAGNOSTIC_ONLY'
sha=lambda b:hashlib.sha256(b).hexdigest()

def auth66(path):
    p=Path(path); z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v66/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==MAN66,'v66 manifest mismatch'
        for l in m.decode().splitlines():
            h,n=l.split('  ',1);assert sha(read(n))==h,n
        print('V67 V66 AUTHENTICATED',len(m.splitlines()),flush=True)
        return [pd.read_csv(io.BytesIO(read(n+'.csv'))) for n in ('bounds','radius_fits','coefficients')]
    finally:
        if z:z.close()

class Problem:
    # p=s/R_est. Normalize the field by ||linear(R_est*x)|| for balanced arclength.
    def __init__(self,sh,x,R,d=None):
        self.sh=sh;self.R=R;self.x=np.asarray(x,float);self.shape=sh.p.shape;self.n=np.prod(self.shape)
        lin=sh.linear(R*x);self.scale=np.linalg.norm(lin);self.l=(lin/self.scale).ravel();self.w=sh.w[:,None];self.h=sh.h
        self.rad=sh.V@np.diag(sh.diag)@sh.V.T
        self.T=(sh.V*sh.t)@sh.V.T
        # H/h² applied in weighted coordinates, using the same far closure as v66.
        self.direction=(sh.linear(R*d)/self.scale).ravel() if d is not None else self.l.copy()
        self.force=np.zeros(self.shape);self.force[:,0]=R*x/self.scale/self.h**2
    def K(self,a):return (self.h**2*self.sh.solve(a.reshape(self.shape))).ravel()
    def H(self,a):
        v=a.reshape(self.shape);z=self.rad@v;z[:,1:]-=v[:,:-1];z[:,:-1]-=v[:,1:];z[:,-1]-=self.T@v[:,-1];return (z/self.h**2).ravel()
    def rho(self,y):return self.scale*y.reshape(self.shape)/self.w
    def nonlin(self,y):
        r=self.rho(y);return ((r-.5*r*r)*y.reshape(self.shape)).ravel()
    def deriv(self,y):
        r=self.rho(y);return (2*r-1.5*r*r).ravel()
    def F(self,y,p):return y-p*self.l-self.K(self.nonlin(y))
    def J(self,y):
        d=self.deriv(y);return lambda v:v-self.K(d*v)
    def solve_lin(self,act,b,tol=2e-10):
        it=[0]
        def cb(_):it[0]+=1
        v,info=gmres(LinearOperator((len(b),len(b)),matvec=act,dtype=b.dtype),b,rtol=tol,atol=tol*1e-3,restart=40,maxiter=12,callback=cb,callback_type='pr_norm')
        err=float(np.linalg.norm(act(v)-b));return v,info,err,it[0]
    def newton(self,y,p,tol=2e-12,maxit=20):
        y=np.array(y,copy=True,dtype=np.result_type(y,p));work=0
        for i in range(maxit+1):
            f=self.F(y,p);e=np.linalg.norm(f)
            if e<=tol:return y,dict(status='CONVERGED',newton_iterations=i,linear_iterations=work,residual=float(e))
            if i==maxit or not np.isfinite(e):break
            v,info,err,it=self.solve_lin(self.J(y),-f);work+=it
            if info and err>max(1e-10,.01*e):break
            for k in range(12):
                yn=y+v*2.**(-k)
                if np.linalg.norm(self.F(yn,p))<e:y=yn;break
            else:break
        return y,dict(status='NEWTON_FAILED',newton_iterations=i,linear_iterations=work,residual=float(np.linalg.norm(self.F(y,p))))
    def arc(self,z0,t,ds,tol=2e-12,maxit=14):
        pred=z0+ds*t;z=pred.copy();work=0
        def f(z):return np.r_[self.F(z[:-1],z[-1]),np.dot(t,z-pred)]
        for i in range(maxit+1):
            r=f(z);e=np.linalg.norm(r)
            if e<=tol:return z,dict(status='CONVERGED',newton_iterations=i,linear_iterations=work,residual=float(e))
            if i==maxit or not np.isfinite(e):break
            J=self.J(z[:-1]);act=lambda v:np.r_[J(v[:-1])-self.l*v[-1],np.dot(t,v)]
            v,info,err,it=self.solve_lin(act,-r);work+=it
            if info and err>max(1e-10,.01*e):break
            for k in range(10):
                zn=z+v*2.**(-k)
                if np.linalg.norm(f(zn))<e:z=zn;break
            else:break
        return z,dict(status='ARC_FAILED',newton_iterations=i,linear_iterations=work,residual=float(np.linalg.norm(f(z))))
    def tangent(self,z,t):
        J=self.J(z[:-1]);act=lambda v:np.r_[J(v[:-1])-self.l*v[-1],np.dot(t,v)]
        v,info,err,it=self.solve_lin(act,np.r_[np.zeros(self.n),1.])
        if info or err>1e-8:raise RuntimeError('bordered tangent failed')
        return v/np.linalg.norm(v)
    def mode(self,y,v0=None):
        # D phi = eta H phi. Symmetric generalized problem: gap=1-eta_max.
        # eta_max=1 iff J_phys=H-D has zero mode, if it is the leading crossing.
        d=self.deriv(y);A=LinearOperator((self.n,self.n),matvec=lambda v:d*v,dtype=float)
        H=LinearOperator(A.shape,matvec=self.H,dtype=float);K=LinearOperator(A.shape,matvec=self.K,dtype=float)
        try:
            vals,vec=eigsh(A,k=2,M=H,Minv=K,which='LA',tol=2e-9,maxiter=400,v0=v0 if v0 is not None else self.l)
            phi=vec[:,-1];phi/=np.linalg.norm(phi);phi*=np.sign(np.dot(phi,self.l)) or 1
            hp=self.H(phi);jp=hp-d*phi;eta=float(vals[-1]);res=np.linalg.norm(d*phi-eta*hp)
            # Exact physical upper bound on smallest singular value from any unit trial vector.
            # Positive generalized gap also bounds lambda_min(J_phys) below by gap*min eig H.
            hmin=float(np.min(self.sh.diag-2)/self.h**2)
            curvature=-np.dot(phi,((2-3*self.rho(y))*self.scale/self.w).ravel()*phi**2)
            trans=-np.dot(phi,self.force.ravel())
            return dict(mode_status='CONVERGED',eta_max=eta,eta_second=float(vals[-2]),generalized_gap=1-eta,mode_residual=float(res),physical_sigma_upper=float(np.linalg.norm(jp)),physical_rayleigh=float(np.dot(phi,jp)),physical_spd_lower=max(0.,(1-eta)*hmin),fold_transversality=float(trans),fold_curvature=float(curvature),square_root_factor=float(np.sqrt(abs(2*trans/curvature))) if curvature else np.nan),phi
        except Exception as e:return dict(mode_status='FAILED:'+type(e).__name__),None
    def row(self,y,p,**kw):
        return dict(p_real=float(np.real(p)),p_imag=float(np.imag(p)),amplitude_real=float(np.real(p)*self.R),amplitude_imag=float(np.imag(p)*self.R),field_norm=float(np.linalg.norm(y)),max_physical_field=float(np.max(abs(self.rho(y)))),face_norm=float(np.linalg.norm(y.reshape(self.shape)[:,0])*self.scale),**kw)

def continuation(P,a):
    rows=[];folds=[];complex_rows=[];real=[];local=[];loops=[];z=np.zeros(P.n+1);t=np.r_[P.l,1.];t/=np.linalg.norm(t);ds=a.arc_step;arc=0.;bracket=None;post=0;prev_mode=None
    # First obtain fixed-amplitude Newton results independently of arclength.
    y=np.zeros(P.n)
    for p in [.5,.8,.95,.98,1.,1.02,1.05,1.1]:
        y1,info=P.newton(y,p);real.append(P.row(y1,p,**info))
        if info['status']=='CONVERGED':y=y1
    rows.append(P.row(z[:-1],z[-1],step=0,arc=0.,dp_darc=float(t[-1]),status='CONVERGED',residual=0.))
    for i in range(1,a.max_steps+1):
        zn,info=P.arc(z,t,ds)
        if info['status']!='CONVERGED':
            ds*=.5
            if ds<a.arc_min:break
            continue
        try:tn=P.tangent(zn,t)
        except RuntimeError:
            ds*=.5
            if ds<a.arc_min:break
            continue
        arc+=np.linalg.norm(zn-z);row=P.row(zn[:-1],zn[-1],step=i,arc=float(arc),dp_darc=float(tn[-1]),**info)
        if i%a.mode_stride==0 or abs(tn[-1])<.2 or (t[-1]*tn[-1]<0):
            md,phi=P.mode(zn[:-1],prev_mode);row.update(md)
            if phi is not None:prev_mode=phi
        rows.append(row)
        if bracket is None and t[-1]>0 and tn[-1]<0:bracket=(z.copy(),t.copy(),zn.copy(),tn.copy())
        if bracket is not None:post+=1
        z,t=zn,tn
        if post>=a.post_steps or z[-1]>a.max_p or z[-1]<0 or np.max(abs(P.rho(z[:-1])))>4:break
        if info['newton_iterations']<=4:ds=min(a.arc_step,ds*1.25)
    if bracket:
        l,tl,r,tr=bracket
        for k in range(32):
            delta=r-l;dist=np.linalg.norm(delta)
            if dist<2e-9:break
            mid,inf=P.arc(l,delta/dist,dist*.5)
            if inf['status']!='CONVERGED':break
            tm=P.tangent(mid,tl)
            if tm[-1]>0:l,tl=mid,tm
            else:r,tr=mid,tm
        zz,tt=(l,tl) if abs(tl[-1])<abs(tr[-1]) else (r,tr)
        md,phi=P.mode(zz[:-1],prev_mode);fr=P.row(zz[:-1],zz[-1],dp_darc=float(tt[-1]),bracket_width=float(np.linalg.norm(r-l)),residual=float(np.linalg.norm(P.F(zz[:-1],zz[-1]))),p_bracket_low=float(min(l[-1],r[-1])),p_bracket_high=float(max(l[-1],r[-1])),**md)
        fr['classification']='NUMERICAL_SIMPLE_FOLD_CANDIDATE' if md.get('mode_status')=='CONVERGED' and abs(md['generalized_gap'])<1e-5 and abs(md['fold_transversality'])>1e-9 and abs(md['fold_curvature'])>1e-9 and abs(tt[-1])<1e-5 else 'TURNING_POINT_UNRESOLVED';folds.append(fr)
        if fr['classification']=='NUMERICAL_SIMPLE_FOLD_CANDIDATE' and hasattr(P,'direction'):
            # Both local real branches, seeded by the measured normal form, not imposed on Newton.
            pf=zz[-1];yf=zz[:-1];factor=md['square_root_factor']
            for delta in [1e-2,3e-3,1e-3,3e-4,1e-4,3e-5,1e-5,3e-6,1e-6]:
                for branch in [-1,1]:
                    yn,info=P.newton(yf+branch*factor*np.sqrt(delta)*phi,pf-delta)
                    rr=P.row(yn,pf-delta,delta_p=delta,branch=branch,**info)
                    if info['status']=='CONVERGED':
                        aa,flag,err,it=P.solve_lin(P.J(yn),P.l);vv,flag2,err2,it2=P.solve_lin(P.J(yn),(pf-delta)*P.direction)
                        rr.update(field_displacement=float(np.linalg.norm(yn-yf)),mode_displacement=float(np.dot(phi,yn-yf)),normal_form_factor=float(np.linalg.norm(yn-yf)/np.sqrt(delta)),amplitude_tangent_norm=float(np.linalg.norm(aa)),amplitude_tangent_scaled=float(np.linalg.norm(aa)*np.sqrt(delta)),tangent_residual=err,tangent_status=int(flag),translation_tangent_norm=float(np.linalg.norm(vv)),translation_tangent_residual=err2,translation_tangent_status=int(flag2))
                    local.append(rr)
            if not a.skip_complex:
                # Encircle measured fold twice. A simple branch point swaps sheets after one loop.
                radius=.002;start,inf=P.newton(yf-factor*np.sqrt(radius)*phi,pf-radius)
                other,inf2=P.newton(yf+factor*np.sqrt(radius)*phi,pf-radius)
                if inf['status']=='CONVERGED' and inf2['status']=='CONVERGED':
                    y=start.astype(complex);sep=np.linalg.norm(other-start)
                    for k,angle in enumerate(np.linspace(np.pi,5*np.pi,81)):
                        pp=pf+radius*np.exp(1j*angle);yn,info=P.newton(y,pp)
                        loops.append(P.row(yn,pp,loop_index=k,angle_rad=float(angle),loop_radius=radius,dist_start_over_separation=float(np.linalg.norm(yn-start)/sep),dist_other_over_separation=float(np.linalg.norm(yn-other)/sep),**info))
                        if info['status']!='CONVERGED':break
                        y=yn

    # Complex rays use continuation from zero, no assertion about global analytic disk.
    if not a.skip_complex:
        for angle in a.angles:
            y=np.zeros(P.n,complex)
            for mag in [.5,.8,.95,1.,1.05,1.15]:
                p=mag*np.exp(1j*angle);yn,info=P.newton(y,p)
                row=P.row(yn,p,phase_rad=angle,modulus=mag,**info)
                if info['status']=='CONVERGED':
                    y=yn;v,flag,err,it=P.solve_lin(P.J(y),P.l.astype(complex));row.update(tangent_norm=float(np.linalg.norm(v)),tangent_linear_residual=err,tangent_status=int(flag))
                complex_rows.append(row)
    return rows,folds,real,complex_rows,local,loops

def series(P,a):
    # Reference scale 0.1*R avoids overflow; use signed projections rather than norms for Pade.
    scale=.1; u,v=P.sh.coeff(scale*P.R*P.x,scale*P.R*P.x,a.order)
    proj=u[1][:,0];proj=proj/np.linalg.norm(proj);cs=np.array([np.dot(proj,u[n][:,0]) for n in range(1,a.order+1)])
    norms=np.array([np.linalg.norm(u[n][:,0]) for n in range(1,a.order+1)])
    tn=np.array([np.linalg.norm(v[n][:,0]) for n in range(1,a.order+1)])
    # ratio in normalized p, fit r_n=c+b/n+d/n²; derivative along amplitude has exact n factor.
    fits=[];coeff=[];pades=[]
    for i in range(a.order):coeff.append(dict(order=i+1,signed_reference=float(cs[i]),reference_scale_p=scale,face_ratio_p=float(norms[i]/norms[i-1]/scale) if i else np.nan,tangent_ratio_p=float(tn[i]/tn[i-1]/scale) if i else np.nan))
    for label,seq in [('field_norm',norms),('radial_amplitude_tangent_norm',tn),('signed_projection',cs)]:
        ratio=seq[1:]/seq[:-1]/scale;n=np.arange(2,a.order+1)
        for window in (8,12,16):
            if len(n)<window:continue
            for degree in (1,2):
                f=np.polyfit(1/n[-window:],ratio[-window:],degree);c=f[-1];fits.append(dict(observable=label,window=window,degree=degree,radius_p=1/c if c>0 else np.nan,alpha=-f[-2]/c if c else np.nan,rms=float(np.linalg.norm(np.polyval(f,1/n[-window:])-ratio[-window:])/np.sqrt(window))))
    # Pade of logarithmic derivative of projected field derivative. Pole candidates only.
    # Taylor coefficients in p, normalized by the first coefficient; no complex branch inference from norms.
    c=cs/np.power(scale,np.arange(1,a.order+1));g=np.arange(1,a.order+1)*c;g=g/g[0];gp=np.arange(1,len(g))*g[1:];logd=[]
    for k in range(len(gp)):logd.append(gp[k]-sum(g[j]*logd[k-j] for j in range(1,k+1)))
    import warnings
    for k in (4,6,8,10,12):
        if 2*k+1>len(logd):continue
        try:
            with warnings.catch_warnings(record=True) as ww:
                warnings.simplefilter('always');num,den=pade(logd[:2*k+1],k)
            poles=np.roots(den);zeros=np.roots(num);dd=np.polyder(den)
            for root in sorted(poles,key=abs):
                residue=num(root)/dd(root);dist=min(abs(root-zeros)) if len(zeros) else np.inf
                pades.append(dict(degree=k,pole_real=float(root.real),pole_imag=float(root.imag),pole_modulus=float(abs(root)),residue_real=float(residue.real),residue_imag=float(residue.imag),nearest_zero_distance=float(dist),warning_count=len(ww)))
        except Exception:continue
    return coeff,fits,pades

def selftest():
    # Synthetic radial-independent shell with genuine positive fold in the cubic model.
    from types import SimpleNamespace
    sh=v66.Shell(np.eye(1),np.array([.8]),np.array([1.]),.2,12.)
    P=Problem(sh,np.array([.1]),2.)
    rng=np.random.default_rng(67);y=rng.normal(size=P.n)*.01;v=rng.normal(size=P.n);v/=np.linalg.norm(v)
    err=np.linalg.norm(P.K(P.H(v))-v);assert err<1e-11,err
    eps=1e-6;fd=np.linalg.norm((P.F(y+eps*v,.1)-P.F(y-eps*v,.1))/(2*eps)-P.J(y)(v));assert fd<1e-8,fd
    z=np.r_[np.zeros(P.n),0.];t=np.r_[P.l,1.];t/=np.linalg.norm(t);zn,info=P.arc(z,t,.05);assert info['status']=='CONVERGED';tn=P.tangent(zn,t);assert np.linalg.norm(P.J(zn[:-1])(tn[:-1])-P.l*tn[-1])<1e-8
    md,_=P.mode(zn[:-1]);assert md['mode_status']=='CONVERGED' and md['mode_residual']<1e-6
    y,info=P.newton(np.zeros(P.n,complex),.1+.2j);assert info['status']=='CONVERGED'
    # Scalar analytic fold independent of shell geometry: F=y-p-y²; p*=1/4.
    class Scalar(Problem):
        n=1;l=np.ones(1);R=1.;scale=1.;shape=(1,1);w=np.ones((1,1));force=np.ones((1,1))
        def F(self,y,p):return y-p-y*y
        def J(self,y):return lambda v:(1-2*y)*v
        def rho(self,y):return y.reshape(1,1)
        def mode(self,y,v0=None):return dict(mode_status='CONVERGED',generalized_gap=float(1-2*y[0]),fold_transversality=-1.,fold_curvature=-2.),np.ones(1)
    a=SimpleNamespace(arc_step=.05,arc_min=1e-5,max_steps=60,mode_stride=2,post_steps=5,max_p=2,skip_complex=True)
    _,f,_,_,_,_=continuation(Scalar.__new__(Scalar),a);assert f and abs(f[0]['p_real']-.25)<1e-9 and f[0]['classification']=='NUMERICAL_SIMPLE_FOLD_CANDIDATE',f
    # Independent exact scalar branch-point loop, with Newton correction at every node.
    scalar=Scalar.__new__(Scalar);radius=.002;start=np.array([.5-np.sqrt(radius)],complex);other=np.array([.5+np.sqrt(radius)],complex);yy=start.copy();swap=back=None
    for k,ang in enumerate(np.linspace(np.pi,5*np.pi,81)):
        yy,inf=scalar.newton(yy,.25+radius*np.exp(1j*ang));assert inf['status']=='CONVERGED'
        if k==40:swap=float(np.linalg.norm(yy-other))
        if k==80:back=float(np.linalg.norm(yy-start))
    assert max(swap,back)<1e-9
    print('V67 SELF TEST PASS',dict(inverse_error=err,fd_error=fd,scalar_fold=f[0]['p_real'],scalar_bracket=f[0]['bracket_width'],scalar_loop_swap=swap,scalar_loop_return=back),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent',default='population_geometry_v58');p.add_argument('--parent-v66',default='population_geometry_v66');p.add_argument('--out-dir',default='population_geometry_v67');p.add_argument('--q',nargs='+',type=int,choices=[216,1269],default=[216,1269]);p.add_argument('--cases',nargs='+',choices=v66.CASES,default=v66.CASES);p.add_argument('--shell-lengths',nargs='+',type=float,default=[40.,50.]);p.add_argument('--order',type=int,default=40);p.add_argument('--arc-step',type=float,default=.055);p.add_argument('--arc-min',type=float,default=2e-5);p.add_argument('--max-steps',type=int,default=100);p.add_argument('--post-steps',type=int,default=7);p.add_argument('--max-p',type=float,default=1.5);p.add_argument('--mode-stride',type=int,default=5);p.add_argument('--angles',nargs='+',type=float,default=[.15,.5,1.5707963267948966,3.141592653589793]);p.add_argument('--skip-complex',action='store_true');p.add_argument('--skip-series',action='store_true');p.add_argument('--self-test',action='store_true');a=p.parse_args();selftest()
    if a.self_test:return
    assert 16<=a.order<=48 and all(l>=20 for l in a.shell_lengths) and a.arc_step>a.arc_min>0 and a.mode_stride>0
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    bd,fit,old=v66_auth=auth66(a.parent_v66);parent=v66.v65.v59.Parent(a.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')))
    names=['arc','folds','fixed_newton','complex_probes','local_scaling','complex_loops','coefficients','radius_fits','pade_candidates'];data={n:[] for n in names};status=[]
    for q in a.q:
        for case in a.cases:
            row,b,r,x=v66.v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));t=np.exp(-2*np.arcsinh(b.dz*np.sqrt(mu-lam)/2));w=b.w[:,0];trace=np.asarray(r[:,-1]*w,float)
            R=float(fit.query('Q==@q and case==@case and observable=="field_face" and window==8').iloc[0].radius_estimate)
            assert np.isclose(float(bd.query('Q==@q and case==@case').iloc[0].trace_physical_max),np.max(abs(trace/w)),rtol=1e-9,atol=0)
            for length in a.shell_lengths:
                sh=v66.Shell(V,t,w,b.dz,length);P=Problem(sh,trace,R,np.asarray(x[:,-1]*w,float));meta=dict(Q=q,case=case,L=float(b.z[-1]+b.dz/2),dz=b.dz,multiplier=lam,shell_length=sh.length,radius_v66=R,trace_max=float(np.max(abs(trace/w))),source='v58_cropped_seed_fixed_multiplier')
                ans=continuation(P,a);s=series(P,a) if not a.skip_series else ([],[],[])
                for name,rows in zip(names,(*ans,*s)):data[name].extend(dict(**meta,**rr) for rr in rows)
                fr=ans[1][0] if ans[1] else {};st=dict(**meta,arc_points=len(ans[0]),fold_status=fr.get('classification','NO_BRACKET'),fold_p=fr.get('p_real'),fold_physical_trace=fr.get('p_real',np.nan)*R*meta['trace_max'],fixed_converged=sum(rr['status']=='CONVERGED' for rr in ans[2]),complex_converged=sum(rr['status']=='CONVERGED' for rr in ans[3]));status.append(st)
                for name in names:pd.DataFrame(data[name]).to_csv(out/(name+'.csv'),index=False)
                pd.DataFrame(status).to_csv(out/'case_summary.csv',index=False);print('V67',q,case,sh.length,st['fold_status'],st['fold_p'],flush=True)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained');df=pd.DataFrame(data['arc'])
    for key,d in df.groupby(['Q','case','shell_length']):
        lab=str(key);ax[0,0].plot(d.p_real,d.max_physical_field,label=lab);ax[0,1].plot(d.arc,d.dp_darc); 
        if 'generalized_gap' in d:ax[1,0].plot(d.p_real,d.generalized_gap,'.-')
    for key,d in pd.DataFrame(data['coefficients']).groupby(['Q','case','shell_length']) if data['coefficients'] else []:ax[1,1].plot(1/d.order,d.face_ratio_p,'.-')
    for x,xl,yl in zip(ax.flat,['p=s/R_v66','Arclength','p','1/order'],['Max physical field','dp/darc','Generalized gap','Coefficient ratio in p']):x.set(xlabel=xl,ylabel=yl);x.grid(alpha=.2)
    ax[0,0].legend(fontsize=5,ncol=2);fig.savefig(out/'continuation.png',dpi=150);plt.close(fig)
    report=dict(classification=CLASS,arguments=vars(a),parent_v66=MAN66,parent_v58=v66.v65.v59.PARENT,environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),rows={k:len(v) for k,v in data.items()},cases=status,limitations=['Finite radial grid and finite matched-linear exterior; fixed multiplier and cropped v58 trace, not global equilibrium.','Generalized gap is not a physical singular value. physical_sigma_upper is a trial-vector upper bound; positive SPD lower uses estimated eigenvalue, not interval certified. No full singular spectrum.','Complex rays and local loops are path-dependent Newton probes, not a proof of absence of complex singularities. Pade poles and residues are finite-order candidates, may be spurious.','Tangent series uses radial amplitude derivative (direction x), not the v66 translation direction; local_scaling reports both separately. Fold tests and numerical branch continuation do not certify infinite-dimensional or continuum bifurcation.','Failed Newton or arclength is not a proof of nonexistence; no-bracket is inconclusive.'])
    def clean(x):
        if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
        if isinstance(x,list):return [clean(v) for v in x]
        if isinstance(x,(float,np.floating)) and not np.isfinite(x):return None
        if isinstance(x,np.generic):return x.item()
        return x
    (out/'run_report.json').write_text(json.dumps(clean(report),indent=2,allow_nan=False)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# V67 finite-shell continuation\n\n'+pd.DataFrame(status).to_string(index=False)+'\n\n## Limitations\n'+'\n'.join('- '+v for v in report['limitations'])+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V67 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
