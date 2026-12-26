#!/usr/bin/env python3
"""All-order discrete exterior series, analytic majorant and finite-shell reference.
Trace-level audit; optional reconstruction of the v65 quintic equilibrium.
"""
import argparse, hashlib, io, json, platform, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.linalg import eigh_tridiagonal
import inspect_population_geometry_v65 as v65

ROOT=Path(__file__).resolve().parents[1]
MAN65='aa2d80ca62303c92accbb155ec6a7e2d51f11b41dfdcf99be8586f34fd050a37'
CLASS='FINITE_RADIAL_DISCRETE_EXTERIOR_ANALYTIC_MAJORANT_AND_SERIES_DIAGNOSTIC_ONLY'
sha=lambda b:hashlib.sha256(b).hexdigest()
CASES=v65.CASES

def auth65(p):
    p=Path(p); z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v65/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==MAN65,'Unexpected v65 manifest'
        for l in m.decode().splitlines():
            h,n=l.split('  ',1);assert sha(read(n))==h,n
        print('V66 V65 AUTHENTICATED',len(m.splitlines()),flush=True)
        return pd.read_csv(io.BytesIO(read('boundary_scan.csv'))),pd.read_csv(io.BytesIO(read('coefficient_series.csv')))
    finally:
        if z:z.close()

class Shell:
    """Fixed multiplier, full weighted radial eigenbasis, matched LINEAR far closure.
    Arrays are radial x exterior cells; all nonlinear products in physical rho.
    """
    def __init__(self,V,t,w,h,length):
        self.V=np.asarray(V,float);self.t=np.asarray(t,float);self.w=np.asarray(w,float);self.h=float(h)
        assert np.all((self.t>0)&(self.t<1)) and np.all(self.w>0)
        self.M=max(8,int(np.ceil(length/h)));self.length=self.M*h
        self.p=self.t[:,None]**np.arange(1,self.M+1)[None,:]
        self.diag=self.t+1/self.t;self.inv=np.empty_like(self.p);self.inv[:,0]=1/self.diag
        for m in range(1,self.M):self.inv[:,m]=1/(self.diag-(self.t if m==self.M-1 else 0)-self.inv[:,m-1])
    def linear(self,x):return self.V@((self.V.T@x)[:,None]*self.p)
    def solve(self,rhs):
        y=self.V.T@rhs;y[:,0]*=self.inv[:,0]
        for m in range(1,self.M):y[:,m]=(y[:,m]+y[:,m-1])*self.inv[:,m]
        for m in range(self.M-2,-1,-1):y[:,m]+=self.inv[:,m]*y[:,m+1]
        return self.V@y
    def coeff(self,x,d,N,positive_majorant=False):
        # Convolution is O(N^2), not O(N^3); q_n and dq_n cached.
        # Rescale in the caller, never by order here. v_n = DG_n(x)[d].
        w=self.w[:,None];u=[None,self.linear(x)];v=[None,self.linear(d)];q=[None,None];dq=[None,None]
        sign=.5 if positive_majorant else -.5
        for n in range(2,N+1):
            q.append(sum(u[i]*u[n-i] for i in range(1,n)))
            dq.append(2*sum(v[i]*u[n-i] for i in range(1,n)))
            c=sum((u[i]*q[n-i] for i in range(1,n-1)),start=np.zeros_like(q[n]))
            dc=sum((v[i]*q[n-i]+u[i]*dq[n-i] for i in range(1,n-1)),start=np.zeros_like(q[n]))
            u.append(self.solve(self.h**2*(q[n]/w+sign*c/w**2)))
            v.append(self.solve(self.h**2*(dq[n]/w+sign*dc/w**2)))
            if not np.isfinite(u[-1]).all() or not np.isfinite(v[-1]).all():raise FloatingPointError(f'nonfinite coefficient {n}')
        return u,v
    def residual(self,u,x,source):
        a=self.V.T@x;y=self.V.T@u
        left=np.c_[a,y[:,:-1]];right=np.c_[y[:,1:],self.t*y[:,-1]]
        return float(np.linalg.norm(left+right-self.diag[:,None]*y+self.h**2*(self.V.T@source)))
    def direct(self,x,d,tol=3e-14,maxit=180):
        # Independent nonlinear Picard iteration; tangent solves implicit derivative.
        # Return correction alone, avoiding subtraction of the leading linear term.
        w=self.w[:,None];u0=self.linear(x);v0=self.linear(d);c=np.zeros_like(u0);dc=np.zeros_like(v0)
        def N(u):return u*u/w-.5*u**3/w**2
        def D(u):return 2*u/w-1.5*u*u/w**2
        status='CONVERGED';it=jt=0
        for it in range(1,maxit+1):
            u=u0+c
            if np.max(abs(u/w))>10 or not np.isfinite(u).all():status='FIELD_DIVERGED';break
            z=self.solve(self.h**2*N(u));err=np.linalg.norm(z-c);c=z
            if err<=tol*max(np.linalg.norm(c),1e-300):break
        else:status='FIELD_MAXITER'
        if status!='CONVERGED':return None,None,dict(status=status,iterations=it,tangent_iterations=jt)
        u=u0+c;der=D(u)
        for jt in range(1,maxit+1):
            z=self.solve(self.h**2*der*(v0+dc));err=np.linalg.norm(z-dc);dc=z
            if not np.isfinite(dc).all() or np.linalg.norm(dc)>1e8*max(np.linalg.norm(v0),1e-300):status='TANGENT_DIVERGED';break
            if err<=tol*max(np.linalg.norm(dc),1e-300):break
        else:status='TANGENT_MAXITER'
        if status!='CONVERGED':return None,None,dict(status=status,iterations=it,tangent_iterations=jt)
        v=v0+dc;eqerr=np.linalg.norm(c-self.solve(self.h**2*N(u)));terr=np.linalg.norm(dc-self.solve(self.h**2*der*v))
        return c[:,0],dc[:,0],dict(status=status,iterations=it,tangent_iterations=jt,field_residual=self.residual(u,x,N(u)),tangent_residual=self.residual(v,d,der*v),field_fixedpoint_defect=float(eqerr),tangent_fixedpoint_defect=float(terr),max_physical_field=float(np.max(abs(u/w))),correction_norm=float(np.linalg.norm(c[:,0])),action_norm=float(np.linalg.norm(dc[:,0])))

def majorant(m,a):
    """Analytic sufficient disk in complex amplitude s for exact discrete operator.
    Physical max norm: ||L^-1|| <= 1/m, ||linear extension|| <= ||trace||.
    For b>0: |s| a + (b^2+b^3/2)/m <= b and (2b+1.5b^2)/m<1.
    Use 0.99*bcritical for strictness. This is a lower bound, never a radius estimate.
    """
    assert m>0 and a>0
    bc=m/(1+np.sqrt(1+1.5*m));b=.99*bc
    radius=(b-(b*b+.5*b**3)/m)/a
    return dict(potential_gap_min=m,trace_physical_max=a,majorant_ball=b,majorant_radius_lower=radius,majorant_contraction=(2*b+1.5*b*b)/m,unit_trace_inside_bound=bool(radius>1))

def estimate(norms,window):
    n=np.arange(1,len(norms)+1,dtype=float);v=np.asarray(norms,float);r=v[1:]/v[:-1];j=n[1:];keep=np.isfinite(r)&(r>0)
    if keep.sum()<window:return np.nan,np.nan,np.nan,np.nan
    k=np.flatnonzero(keep)[-window:];p,c=np.polyfit(1/j[k],r[k],1);pred=p/j[k]+c
    return (float(1/c) if c>0 else np.nan,float(c),float(np.sqrt(np.mean((r[k]-pred)**2))),float(1/r[k[-1]]))

def audit_trace(sh,sh2,x,d,m,meta,a):
    # Coefficients computed once at a known scale s0; extrapolations converted back to s.
    bound=majorant(m,float(np.max(abs(x/sh.w))));s0=.5*bound['majorant_radius_lower']
    # Reference amplitude is always inside the analytic disk. For remote traces it
    # can be large: this avoids underflow of high-order coefficients. Fits are
    # transformed back to the original amplitude parameter s, without rescaling arrays.
    u,v=sh.coeff(s0*x,s0*d,a.order);u2,v2=sh2.coeff(s0*x,s0*d,a.order)
    C=np.array([u[n][:,0] for n in range(1,a.order+1)]);D=np.array([v[n][:,0] for n in range(1,a.order+1)])
    C2=np.array([u2[n][:,0] for n in range(1,a.order+1)]);D2=np.array([v2[n][:,0] for n in range(1,a.order+1)])
    norms=np.linalg.norm(C,axis=1);tn=np.linalg.norm(D,axis=1);sn=np.array([np.linalg.norm(u[n]) for n in range(1,a.order+1)])
    direction=C[0]/norms[0];proj=C@direction
    co=[]
    for i in range(a.order):
        n=i+1
        def log_original(value):return np.log(value)-n*np.log(s0) if value>0 else -np.inf
        lf,lt,ls=map(log_original,(norms[i],tn[i],sn[i]));lp=log_original(abs(proj[i]))
        co.append(dict(**meta,order=n,face_norm=np.exp(lf),action_norm=np.exp(lt),shell_norm=np.exp(ls),log_face_norm=lf,log_action_norm=lt,log_shell_norm=ls,reference_face_norm=norms[i],reference_action_norm=tn[i],signed_projection=np.sign(proj[i])*np.exp(lp),face_ratio=norms[i]/norms[i-1]/s0 if i and norms[i-1]>0 else np.nan,action_ratio=tn[i]/tn[i-1]/s0 if i and tn[i-1]>0 else np.nan,root_radius=np.exp(-lf/n) if np.isfinite(lf) else np.nan,face_cut_relative=np.linalg.norm(C[i]-C2[i])/max(norms[i],1e-300),action_cut_relative=np.linalg.norm(D[i]-D2[i])/max(tn[i],1e-300)))
    del u,v,u2,v2
    fits=[]
    for label,seq in [('field_face',norms),('tangent_face',tn),('field_shell',sn),('absolute_projection',abs(proj))]:
        for win in [4,8,12]:
            if a.order<win+1:continue
            rad,intercept,rms,last=estimate(seq,win);fits.append(dict(**meta,observable=label,window=win,radius_estimate=rad*s0,ratio_intercept=intercept/s0,fit_rms=rms/s0,last_ratio_radius=last*s0))
    # Independent reference, direct real and complex amplitudes. Both x and d scaled.
    # No failed Picard solve is interpreted as a singularity or a radius upper bound.
    R=bound['majorant_radius_lower'];cap=min(a.max_scale,a.max_physical_trace/bound['trace_physical_max'])
    def permitted(s):return 0<s<=cap
    requests={(s,0.):'fixed_scale' for s in a.scales if permitted(s)}
    for s in [.5*R,.9*R]:
        if permitted(s):requests[(s,0.)]='analytic_disk'
    for angle in [np.pi/2,np.pi/4]:requests[(min(.8*R,cap),angle)]='analytic_disk_complex'
    if a.probe_estimated_radius:
        rad=next((f['radius_estimate'] for f in fits if f['observable']=='field_face' and f['window']==8),np.nan)
        if np.isfinite(rad) and rad>0:
            for frac in [.5,.8,.95,1.05]:
                s=frac*rad
                if permitted(s):requests[(s,0.)]='estimated_radius_real'
            for angle in [np.pi/2,np.pi]:
                if permitted(.8*rad):requests[(.8*rad,angle)]='estimated_radius_complex'
    probes=[];errors=[]
    for (s,angle),kind in sorted(requests.items()):
        z=s if angle==0 else s*np.exp(1j*angle)
        f,t,inf=sh.direct(z*x,z*d);f2,t2,inf2=sh2.direct(z*x,z*d)
        p=dict(**meta,amplitude=s,phase_rad=angle,within_majorant=bool(s<R),probe_kind=kind,**inf,long_status=inf2['status'])
        if f is not None and f2 is not None:
            cutf=np.linalg.norm(f-f2);cutt=np.linalg.norm(t-t2);p.update(field_shell_delta=cutf,action_shell_delta=cutt,long_field_residual=inf2['field_residual'],long_tangent_residual=inf2['tangent_residual'])
            # Conservative cancellation indicator, not a certified forward-error bound.
            floorf=max(cutf,inf['field_fixedpoint_defect'],inf2['field_fixedpoint_defect'],1e-13*np.linalg.norm(f2),1e-300)
            floort=max(cutt,inf['tangent_fixedpoint_defect'],inf2['tangent_fixedpoint_defect'],1e-13*np.linalg.norm(t2),1e-300)
            p.update(field_indicator=floorf,action_indicator=floort)
            cf=np.zeros_like(f2);ct=np.zeros_like(t2)
            for i in range(1,a.order):
                n=i+1;cf+=(z/s0)**n*C2[i];ct+=(z/s0)**n*D2[i]
                ef=np.linalg.norm(cf-f2);et=np.linalg.norm(ct-t2)
                errors.append(dict(**meta,amplitude=s,phase_rad=angle,order=n,field_error=ef,action_error=et,field_relative=ef/max(np.linalg.norm(f2),1e-300),action_relative=et/max(np.linalg.norm(t2),1e-300),field_above_indicator=bool(ef>10*floorf),action_above_indicator=bool(et>10*floort),field_last_term=np.linalg.norm((z/s0)**n*C2[i]),action_last_term=np.linalg.norm((z/s0)**n*D2[i])))
        probes.append(p)
    return dict(bounds=[dict(**meta,**bound,coefficient_scale=s0,shell_length=sh.length,long_shell_length=sh2.length)],coefficients=co,radius_fits=fits,direct_probes=probes,partial_sums=errors)

def selftest():
    rng=np.random.default_rng(66);R=np.linspace(.2,6,12);z=(np.arange(20)+.5)*.2;b=v65.v57.Grid(R,z,R[1]-R[0],.2,216);lam=.8;mu,V,_,_=v65.v61.basis(b,lam,.53);t=np.exp(-2*np.arcsinh(b.dz*np.sqrt(mu-lam)/2));w=b.w[:,0];s=Shell(V,t,w,b.dz,30);s2=Shell(V,t,w,b.dz,35)
    x=w*(.002+.003*rng.random(len(R)));d=x*.4;u,v=s.coeff(x,d,8)
    # Comparison to original recursion with identical cell count and modal factors.
    ref=v65.RecursiveTail(V,t,w,b.dz,1e-10);ur=ref.coefficients(x,8);vr=ref.action_series(ur,d,8)
    for n in range(2,9):
        assert np.linalg.norm(u[n][:,0]-ur[n][:,0])<1e-8*np.linalg.norm(ur[n][:,0]);assert np.linalg.norm(v[n][:,0]-vr[n][:,0])<1e-8*np.linalg.norm(vr[n][:,0])
    for n in range(1,9):assert np.linalg.norm(v[n]-.4*n*u[n])<1e-10*np.linalg.norm(u[n])
    for zz in [1.,.5,1j,.5+.5j]:
        f,tan,info=s2.direct(zz*x,zz*d);assert info['status']=='CONVERGED'
        ff=sum(zz**n*u[n][:,0] for n in range(2,9));tt=sum(zz**n*v[n][:,0] for n in range(2,9))
        assert np.linalg.norm(f-ff)<1e-8*np.linalg.norm(f);assert np.linalg.norm(tan-tt)<1e-8*np.linalg.norm(tan)
    bd=majorant(float(np.min(b.pot)-lam),float(np.max(abs(x/w))));assert bd['majorant_contraction']<1 and bd['majorant_radius_lower']>1
    print('V66 SELF TEST PASS: parent recurrence, Euler, real/complex direct solve, majorant',bd,flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent',default='population_geometry_v58');p.add_argument('--parent-v65',default='population_geometry_v65');p.add_argument('--out-dir',default='population_geometry_v66');p.add_argument('--q',nargs='+',type=int,choices=[216,1269],default=[216,1269]);p.add_argument('--cases',nargs='+',choices=CASES,default=CASES);p.add_argument('--order',type=int,default=24);p.add_argument('--shell-length',type=float,default=40.);p.add_argument('--shell-extension',type=float,default=10.);p.add_argument('--scales',nargs='+',type=float,default=[.25,.5,1.,2.,4.,8.]);p.add_argument('--max-scale',type=float,default=1e5);p.add_argument('--max-physical-trace',type=float,default=1.);p.add_argument('--probe-estimated-radius',action=argparse.BooleanOptionalAction,default=True);p.add_argument('--replay-equilibrium',action='store_true',help='Expensive: reconstruct quintic v65 equilibria and odd modes before trace scan');p.add_argument('--self-test',action='store_true');a=p.parse_args();selftest()
    if a.self_test:return
    assert 8<=a.order<=48 and a.shell_length>=20 and a.shell_extension>=5 and a.max_scale>0 and a.max_physical_trace>0 and all(s>0 for s in a.scales)
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    ref,oldseries=auth65(a.parent_v65);parent=v65.v59.Parent(a.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')))
    data={n:[] for n in ['bounds','coefficients','radius_fits','direct_probes','partial_sums']};replays=[]
    for q in a.q:
        for case in a.cases:
            row,b,r,x=v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);mu,V,_,_=v65.v61.basis(b,lam,float(row.kappa_discrete));source='v58_authenticated_seed_cropped_if_close_not_reequilibrated'
            if a.replay_equilibrium:
                from types import SimpleNamespace
                opt=SimpleNamespace(cut=1e-9,tol=2e-16,max_newton=15,shell_length=25.)
                g,r,F,l,hist,mm,_=v65.eq(b,mu,V,r,lam,5,opt);x,e,n=v65.v62.odd(g,r,l,x);lam=float(l);old=ref[(ref.Q==q)&(ref.case==case)&(ref.branch=='quintic_actual')].iloc[0];diff=abs(float(e)-old.lambda_odd);assert diff<10*(n+old.res_odd)+1e-18,('v65 replay',q,case,diff);replays.append(dict(Q=q,case=case,lambda_odd=float(e),res_odd=n,parent_lambda=old.lambda_odd,replay_error=diff,force=g.norm(F),map_mismatch=mm));source='v65_quintic_equilibrium_reconstructed_and_Ritz_replayed'
            t=np.exp(-2*np.arcsinh(b.dz*np.sqrt(mu-lam)/2));w=b.w[:,0];y=np.asarray(r[:,-1]*w,float);d=np.asarray(x[:,-1]*w,float);m=float(np.min(b.pot)-lam)
            sh=Shell(V,t,w,b.dz,a.shell_length);sh2=Shell(V,t,w,b.dz,a.shell_length+a.shell_extension)
            meta=dict(Q=q,case=case,L=float(b.z[-1]+b.dz/2),dz=b.dz,multiplier=lam,source=source)
            ans=audit_trace(sh,sh2,y,d,m,meta,a)
            for key,rows in ans.items():data[key]+=rows;pd.DataFrame(data[key]).to_csv(out/(key+'.csv'),index=False)
            if replays:pd.DataFrame(replays).to_csv(out/'replays.csv',index=False)
            bd=ans['bounds'][0];fit=[f for f in ans['radius_fits'] if f['observable']=='field_face' and f['window']==8];unit=[v for v in ans['partial_sums'] if v['amplitude']==1 and v['phase_rad']==0 and v['order']==a.order]
            print(f'Q{q} {case}: lower radius={bd["majorant_radius_lower"]:.6g} estimated={fit[0]["radius_estimate"] if fit else np.nan:.6g} last ratio={ans["coefficients"][-1]["face_ratio"]:.6g} unit relative error={unit[0]["field_relative"] if unit else np.nan:.3g}',flush=True)
    # Parent coefficients are included as separate evidence, never confused with new cropped traces.
    oldseries[(oldseries.amplitude_factor==1)&(oldseries.branch=='quintic_actual')&oldseries.Q.isin(a.q)&oldseries.case.isin(a.cases)].to_csv(out/'parent_v65_coefficients.csv',index=False)
    df={k:pd.DataFrame(v) for k,v in data.items()}
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    for (q,c),d in df['coefficients'].groupby(['Q','case']):
        label=f'Q{q} {c}';ax[0,0].semilogy(d.order,d.face_norm,'.-',label=label);ax[0,1].plot(1/d.order.iloc[1:],d.face_ratio.iloc[1:],'.-')
    for (q,c),d in df['partial_sums'].query('amplitude==1 and phase_rad==0').groupby(['Q','case']) if len(df['partial_sums']) else []:
        ax[1,0].semilogy(d.order,d.field_relative,'.-',label=f'Q{q} {c}');ax[1,1].semilogy(d.order,d.action_relative,'.-')
    ax[0,0].set(xlabel='Homogeneous order',ylabel='Face coefficient norm');ax[0,1].set(xlabel='1/order',ylabel='Successive face norm ratio');ax[1,0].set(xlabel='Truncation order',ylabel='Field relative error at unit amplitude');ax[1,1].set(xlabel='Truncation order',ylabel='Tangent relative error at unit amplitude')
    for x in ax.flat:x.grid(alpha=.25)
    ax[0,0].legend(fontsize=6,ncol=2);fig.savefig(out/'convergence.png',dpi=150);plt.close(fig)
    limits=['The analytic majorant applies to the exact discrete exterior operator at fixed multiplier and fixed radial grid, with matched linear far closure or the decaying infinite exterior. Floating-point inputs and computed values are not interval certified. It gives a sufficient lower bound, not an actual radius.','Norm ratios, root indicators and Domb-Sykes intercepts are finite-order diagnostics, not upper/lower bounds. Norm projections may mask cancellations. Failed direct Picard solves are not singularities.','Direct nonlinear and tangent solves use a finite exterior with matched linear far closure; two lengths quantify truncation sensitivity. The error indicator is not a rigorous forward bound. No claim of infinite-order numerical evaluation, global equilibrium transparency or continuum neutral eigenvalue.','By default traces are cropped v58 seeds, not re-equilibrated v65 fields. Optional replay reconstructs quintic equilibrium; no new all-order equilibrium or spectral correction is performed. Both trace and direction are scaled by the same complex amplitude.','The multiplier stays fixed during each amplitude scan. Reference coefficients are evaluated at half the analytic lower radius to reduce high-order underflow, then ratios are converted to the original amplitude parameter. Probes outside the majorant disk are empirical; their failure is not a radius upper bound. Radial resolution and finite radial boundary are inherited from v58. The analytic disk is along the selected trace, not a multivariable radius.']
    rep=dict(classification=CLASS,arguments=vars(a),parent_v58=v65.v59.PARENT,parent_v65=MAN65,rows={k:len(v) for k,v in data.items()},environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),limitations=limits)
    (out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n');(out/'scientific_summary.json').write_text(json.dumps(dict(rep,bounds=v65.v60.records(df['bounds']),radius_fits=v65.v60.records(df['radius_fits']),direct_probes=v65.v60.records(df['direct_probes'])),indent=2,allow_nan=False)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# V66 all-order exterior convergence audit\n\n'+df['bounds'].to_string(index=False)+'\n\n## Finite-order radius estimates (not certificates)\n'+df['radius_fits'].to_string(index=False)+'\n\n## Limitations\n'+'\n'.join('- '+s for s in limits)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V66 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
