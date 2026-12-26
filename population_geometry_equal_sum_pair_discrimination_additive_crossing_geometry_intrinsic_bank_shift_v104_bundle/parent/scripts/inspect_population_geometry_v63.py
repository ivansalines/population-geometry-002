#!/usr/bin/env python3
"""Discrete cubic stable-tail map, differentiated intervention and exterior charge audit."""
import argparse, hashlib, io, json, zipfile, platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.sparse.linalg import splu
import inspect_population_geometry_v57 as v57
import inspect_population_geometry_v59 as v59
import inspect_population_geometry_v60 as v60
import inspect_population_geometry_v61 as v61
import inspect_population_geometry_v62 as v62
ld=np.longdouble
ROOT=Path(__file__).resolve().parents[1]
MAN62='1f32081fb4cf0dd5e5e4e16a0221273b4315a13fa639c9701fc0618c8074f423'
CLASS='FINITE_DOMAIN_CUBIC_STABLE_TAIL_AND_EXTERIOR_CHARGE_DIAGNOSTIC_ONLY'
CASES=['close50','close25','base','add25_N','add50_N','axial2']

def sha(b):return hashlib.sha256(b).hexdigest()
def auth62(p):
    p=Path(p);z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v62/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==MAN62,'Unexpected v62 manifest'
        for l in m.decode().splitlines():
            h,n=l.split('  ',1);assert sha(read(n))==h,n
        print('V63 V62 AUTHENTICATED',len(m.splitlines()),flush=True)
        return pd.read_csv(io.BytesIO(read('boundary_scan.csv')))
    finally:
        if z:z.close()

class CubicTail(v62.Tail):
    """Perturbation of the discrete decaying exterior; no modal truncation in C.
    H u2 = h² u1²/w; H u3 = h²(2 u1 u2/w - u1³/(2w²)).
    H has zero boundary perturbation and a linear far closure. C=u3 at cell 1.
    Analytic Hessian uses block LDL of H in the modal basis, not finite differences.
    """
    def __init__(self,V,t,w,h,cut=1e-9):
        super().__init__(V,t,w,h);self.cut=cut
        self.nshell=max(8,int(np.ceil(np.log(cut)/np.log(self.t[0]))))
        self.p=self.t[:,None]**np.arange(1,self.nshell+1)[None,:]
        d=self.t+1/self.t;self.inv=np.empty_like(self.p);self.inv[:,0]=1/d
        for m in range(1,self.nshell):self.inv[:,m]=1/(d-(self.t if m==self.nshell-1 else 0)-self.inv[:,m-1])
        self._key=None;self._cache=None
    def solve(self,rhs):
        y=self.V.T@rhs;y[:,0]*=self.inv[:,0]
        for m in range(1,self.nshell):y[:,m]=(y[:,m]+y[:,m-1])*self.inv[:,m]
        for m in range(self.nshell-2,-1,-1):y[:,m]+=self.inv[:,m]*y[:,m+1]
        return self.V@y
    def terms(self,x,jac=False):
        x=np.asarray(x,float)
        if self._key is not None and np.array_equal(x,self._key) and (not jac or self._cache[3] is not None):return self._cache
        B,JB=super().eval(x,True) if jac else (super().eval(x),None)
        V,w,h=self.V,self.w,self.h;u=V@((V.T@x)[:,None]*self.p);v=self.solve(h*h*u*u/w[:,None]);s=2*u*v/w[:,None]-.5*u**3/w[:,None]**2
        # First row of H^{-1} equals T^m under the matched far closure.
        C=h*h*(V@np.sum(self.p*(V.T@s),axis=1));JC=None
        if jac:
            # J_C = h² sum P^T diag(2v/w-1.5u²/w²) P + 4 h^4 S^T H^{-1} S,
            # P=T^m, S=diag(u/w)P. Work entirely in modal coordinates.
            n=len(w);F=np.zeros((n,n));K=np.zeros_like(F);prev=None
            for m in range(self.nshell):
                p=self.p[:,m];U=u[:,m]/w;D=2*v[:,m]/w-1.5*U*U
                # No truncation: full weighted radial basis in both terms.
                P=V*p[None,:]
                K+=h*h*(P.T@(D[:,None]*P))
                S=V.T@(U[:,None]*P)
                F=S if prev is None else S+prev[:,None]*F
                inv=self.inv[:,m];K+=4*h**4*(F.T@(inv[:,None]*F));prev=inv
            JC=V@K@V.T;JC=(JC+JC.T)/2
        self._key=x.copy();self._cache=(B,C,JB,JC);return self._cache
    def exact_charge(self,x,length):
        # Parent independent nonlinear exterior solve, charge includes both halves in the weights.
        return super().shell(x,np.zeros_like(x),length)[2]['shell_charge_fraction']

class Boundary(v62.Nonlinear):
    def __init__(self,b,V,t,cubic,cut):
        super().__init__(b,V,t,1.);self.cubic=bool(cubic);self.tail=CubicTail(V,t,self.wl[:,-1],self.dz,cut)
    def boundary(self,r,jac=False):
        x=r[:,-1]*self.wl[:,-1]
        if not self.cubic:return v62.Tail.eval(self.tail,x,jac)
        B,C,JB,JC=self.tail.terms(x,jac);return (B+C,JB+JC) if jac else B+C
    def energy(self,r):
        if not self.cubic:return super().energy(r)
        x=r[:,-1]*self.wl[:,-1];B,C,_,_=self.tail.terms(x)
        return v57.Grid.energy(self,r)+float(np.dot(x,B.astype(ld)/6+C.astype(ld)/4)/ld(self.dz)**2)

def make(b,mu,V,l,cubic,cut):
    t=np.exp(-2*np.arcsinh(b.dz*np.sqrt(mu-float(l))/2).astype(ld));return Boundary(b,V,t,cubic,cut)

def relax_target(g,r,target,tol,maxit):
    # Fixed interior norm for this outer iteration. Total-charge derivative is not used as a dynamic mass metric.
    def norm(x):return g.normalize(x)*np.sqrt(ld(target))
    r=norm(r);hist=[]
    for i in range(maxit+1):
        F,l=g.force_raw(r);f=g.norm(F);hist.append(dict(iteration=i,force=f,multiplier=float(l),interior_target=float(target),interior_error=float(abs(g.ip(r,r)-target)),accepted_alpha=0.))
        if f<=tol:return r,hist
        if i==maxit:break
        u=g.pack(r);u/=np.linalg.norm(u);lu=splu(g.matrix(r,l,'even'));xy=lu.solve(np.column_stack((-g.pack(F),u)));del lu
        a,b=xy.T;den=u@b;assert abs(den)>1e-13
        d=g.unpack(a-b*(u@a)/den).astype(ld)
        for k in range(18):
            alpha=2.**(-k);p=norm(np.maximum(r+alpha*d,ld('1e-18')))
            if g.norm(g.force_raw(p)[0])<f*(1-1e-4*alpha):r=p;hist[-1]['accepted_alpha']=alpha;break
        else:raise RuntimeError(('line search stalled',g.q,f))
    raise RuntimeError(('max Newton',g.q,hist[-1]))

def equilibrate(b,mu,V,r,l,cubic,tol,maxit,cut,charge=False,length=25.):
    hist=[];target=ld(1);g=make(b,mu,V,l,cubic,cut)
    for k in range(12):
        r,h=relax_target(g,r,target,tol,maxit);hist.extend(dict(match_iteration=k,**v) for v in h)
        F,la=g.force_raw(r);t=np.exp(-2*np.arcsinh(b.dz*np.sqrt(mu-float(la))/2).astype(ld));mm=float(np.max(abs(t-g.ghosts)))
        # Charge branch solves fixed-point constraint including independent nonlinear exterior norm.
        ext=g.tail.exact_charge(r[:,-1]*g.wl[:,-1],length) if charge else 0.
        new=ld(1)-ld(ext);ce=abs(g.ip(r,r)-new)
        if mm<2e-15 and (not charge or ce<ld('2e-17')):return g,r,F,la,hist,mm,ext
        target=new;g=make(b,mu,V,la,cubic,cut)
    raise RuntimeError(('matching/charge failed',b.q,cubic,charge,mm,float(ce)))

def selftest():
    rng=np.random.default_rng(63);R=np.linspace(.2,6,12);z=(np.arange(20)+.5)*.2;b=v57.Grid(R,z,R[1]-R[0],.2,216);mu,V,_,_=v61.basis(b,.8,.53);g=make(b,mu,V,.8,True,1e-10)
    x=rng.normal(size=len(R))*.0003;d=rng.normal(size=len(R))*.0003;B,C,JB,JC=g.tail.terms(x,True)
    eps=1e-4;cp=g.tail.terms(x+eps*d)[1];cm=g.tail.terms(x-eps*d)[1];err=np.linalg.norm((cp-cm)/(2*eps)-JC@d)/np.linalg.norm(JC@d);assert err<1e-6,err
    assert np.linalg.norm(JC@x-3*C)<1e-10*np.linalg.norm(C)
    ratios=[];terrs=[];errs=[]
    for a in [1.,.5,.25]:
        c,dc,_=g.tail.shell(a*x,a*d,30);errs.append(np.linalg.norm(c-a*a*B-a**3*C));terrs.append(np.linalg.norm(dc-a*a*(JB@d)-a**3*(JC@d)))
    ratios=[errs[i]/errs[i+1] for i in range(2)];tr=[terrs[i]/terrs[i+1] for i in range(2)];assert all(13<v<19 for v in ratios+tr),(ratios,tr)
    r=np.abs(rng.normal(size=b.shape)).astype(ld)*.001;v=rng.normal(size=b.shape).astype(ld);_,J=g.boundary(r,True)
    op=g.tangent_lap(r,v,True,J)+(ld('.8')-1-16/g.R.astype(ld)[:,None]**2+2*r-ld(1.5)*r*r)*v
    assert np.linalg.norm(g.pack(op)-g.matrix(r,ld('.8'),'odd',True,J)@g.pack(v))<1e-10
    print('V63 SELF TEST PASS: cubic directional derivative, Euler homogeneity, fourth-order shell errors, sparse/flux parity',dict(fd=err,field_ratios=ratios,tangent_ratios=tr),flush=True)

def get_seed(parent,table,q,case):
    source='base' if case.startswith('close') else case;row=table[(table.Q==q)&(table.case==source)].iloc[0];r,x,R,z=parent.state(row);b=v57.grids(q,source)
    assert r.shape==b.shape and np.allclose(R,b.R) and np.allclose(z,b.z)
    if case.startswith('close'):
        n=len(z)-int(case[5:]);b=v57.Grid(b.R,b.z[:n],b.dr,b.dz,q);r=r[:,:n].copy();x=x[:,:n].copy()
    return row,b,r,x

def cross(g0,r0,l0,x0,e0,n0,g,r,l,x,e,n,include_cubic):
    if g.ip(x0,x)<0:x=-x
    ov=g.ip(x0,x);assert ov>.95
    a=g.V.T@(g.wl[:,-1]*x0[:,-1]);b=g.V.T@(g.wl[:,-1]*x[:,-1]);linear=np.sum((g.ghosts-g0.ghosts)*a*b,dtype=ld)/(ld(g.dz)**2*ov)
    xx=x[:,-1]*g.wl[:,-1];yy=x0[:,-1]*g.wl[:,-1]
    _,J0=v62.Tail.eval(g0.tail,r0[:,-1]*g0.wl[:,-1],True)
    if include_cubic:_,_,JB,JC=g.tail.terms(r[:,-1]*g.wl[:,-1],True)
    else:_,JB=v62.Tail.eval(g.tail,r[:,-1]*g.wl[:,-1],True);JC=np.zeros_like(JB)
    f=lambda J:np.dot(yy,J.astype(ld)@xx)/(ld(g.dz)**2*ov)
    qb=f(JB-J0);cb=f(JC);m=l-l0;p=g.ip(x0,(r-r0)*(2-ld(1.5)*(r+r0))*x)/ov;err=abs(e-e0-linear-qb-cb-m-p);bound=(n+n0)/ov
    assert err<=bound+ld(2e-18),(err,bound)
    return dict(cross_linear=float(linear),cross_quadratic=float(qb),cross_cubic=float(cb),cross_multiplier=float(m),cross_potential=float(p),cross_error=float(err),cross_bound=float(bound),overlap=float(ov))

def scan(parent,table,ref,q,case,a,out):
    row,b,rn,xn=get_seed(parent,table,q,case);mu,V,_,_=v61.basis(b,float(row.multiplier),float(row.kappa_discrete))
    # Reconstruct actual quadratic equilibrium directly from authenticated v58 seed; compare v62 where available.
    g0,r0,F0,l0,h0,mm0,_=equilibrate(b,mu,V,rn,float(row.multiplier),False,a.tol,a.max_newton,a.cut);x0,e0,n0=v62.odd(g0,r0,l0,xn)
    old=ref[(ref.Q==q)&(ref.case==case)&(ref.branch=='quadratic_actual')];replay=np.nan
    if len(old):
        old=old.iloc[0];replay=abs(float(e0)-old.lambda_odd);assert replay<10*(n0+old.res_odd)+1e-18,('v62 replay',q,case,replay)
    gc,rc,Fc,lc,hc,mmc,_=equilibrate(b,mu,V,r0,l0,True,a.tol,a.max_newton,a.cut)
    # Tangent-only: exact baseline multiplier/map; field-only: updated field/map but omit C derivative.
    gt=make(b,mu,V,l0,True,a.cut);gf=make(b,mu,V,lc,False,a.cut)
    configs=[('quadratic_actual',g0,r0,F0,l0,x0,e0,n0,False,mm0,0.),('tangent_only',gt,r0,F0,l0,None,None,None,True,mm0,0.),('field_only',gf,rc,Fc,lc,None,None,None,False,mmc,0.),('cubic_actual',gc,rc,Fc,lc,None,None,None,True,mmc,0.)]
    hist=[dict(Q=q,case=case,branch=name,**v) for name,hh in [('quadratic_actual',h0),('cubic_actual',hc)] for v in hh]
    if not a.skip_charge:
        ge,re,Fe,le,he,mme,ext=equilibrate(b,mu,V,rc,lc,True,a.tol,a.max_newton,a.cut,True,max(60.,a.shell_length))
        configs.append(('cubic_charge',ge,re,Fe,le,None,None,None,True,mme,ext));hist.extend(dict(Q=q,case=case,branch='cubic_charge',**v) for v in he)
    rows=[];shell=[]
    for name,g,r,F,l,x,e,n,enabled,mm,ext in configs:
        if x is None:x,e,n=v62.odd(g,r,l,x0)
        c=cross(g0,r0,l0,x0,e0,n0,g,r,l,x,e,n,enabled)
        dist=g.z[-1]+g.dz/2-g.z;take=(dist>=1)&(dist<=5);w=np.sqrt(4*ld(np.pi)*g.R.astype(ld)*ld(g.dr)/q);p=V[:,0]@(w[:,None]*r[:,take]);ka=2*np.arcsinh(g.dz*np.sqrt(mu[0]-float(l))/2)/g.dz;ba=np.exp(ka*dist[take]);A=float(np.dot(ba,p)/np.dot(ba,ba));shift=float(e-e0)
        rows.append(dict(Q=q,case=case,branch=name,L=float(g.z[-1]+g.dz/2),dz=g.dz,tail_amplitude=A,lambda_odd=float(e),res_odd=n,sign_resolved=bool(abs(e)>10*n),shift=shift,shift_resolved=bool(abs(shift)>10*(n+n0)),quadratic_lambda=float(e0),quadratic_residual=n0,v62_replay_error=replay,multiplier=float(l),map_mismatch=mm,force_equilibrium=g.norm(F),interior_charge=float(g.ip(r,r)),exterior_charge_used=ext,total_charge_error=float(abs(g.ip(r,r)+ld(ext)-1)),field_distance=g.norm(r-r0),**c))
        print(f'Q{q} {case} {name}: lambda={e:.9e} residual={n:.2e} shift={shift:.3e} exterior_charge={ext:.3e}',flush=True)
        if name=='cubic_charge':
            charge_len=max(60.,a.shell_length);xface=r[:,-1]*g.wl[:,-1];ex2=g.tail.exact_charge(xface,charge_len+5.)
            rows[-1]['charge_shell_length']=charge_len;rows[-1]['charge_shell_delta']=abs(ex2-ext)
        if name in ('quadratic_actual','cubic_actual'):
            tt=make(b,mu,V,l,True,a.cut).tail;y=r[:,-1]*g.wl[:,-1];d=x[:,-1]*g.wl[:,-1];B,C,JB,JC=tt.terms(y,True);j2=JB@np.asarray(d,float);j3=JC@np.asarray(d,float)
            for factor in [1.,.5,.25]:
                for ell in ([a.shell_length,a.shell_length+5] if factor==1 else [a.shell_length]):
                    cc,dd,info=tt.shell(y*factor,d*factor,ell);shell.append(dict(Q=q,case=case,branch=name,amplitude_factor=factor,cubic_shell_cells=tt.nshell,quadratic_error=float(np.linalg.norm(cc-factor**2*B)),cubic_error=float(np.linalg.norm(cc-factor**2*B-factor**3*C)),quadratic_tangent_error=float(np.linalg.norm(dd-factor**2*j2)),cubic_tangent_error=float(np.linalg.norm(dd-factor**2*j2-factor**3*j3)),cubic_norm=float(np.linalg.norm(factor**3*C)),cubic_tangent_norm=float(np.linalg.norm(factor**3*j3)),**info))
            # Independent stricter truncation check at the actual trace, both value and directional derivative.
            tighter=CubicTail(tt.V,tt.t,tt.w,tt.h,a.cut*.01);_,c2,_,j2t=tighter.terms(y,True)
            rows[-1]['cubic_cut_relative']=float(np.linalg.norm(c2-C)/max(np.linalg.norm(C),1e-300));rows[-1]['cubic_jac_cut_relative']=float(np.linalg.norm(j2t-JC)/max(np.linalg.norm(JC),1e-300))
            if a.save_checkpoints:
                pth=out/'checkpoints';pth.mkdir(exist_ok=True);np.savez_compressed(pth/f'Q{q}_{case}_{name}.npz',rho=r,odd_mode=x,R=g.R,z=g.z,ghosts=g.ghosts,multiplier=l)
    return rows,hist,shell

def summary(df,sh):
    fits=[];rat=[];sf=[]
    for (q,name),d in df[df.case!='axial2'].groupby(['Q','branch']):
        for obs,flag in [('lambda_odd','sign_resolved'),('shift','shift_resolved')]:
            v=d[d[flag] & (d.tail_amplitude>0)];n=len(v)
            if n<2:continue
            x=np.log(v.tail_amplitude);y=np.log(abs(v[obs]));p,c=np.polyfit(x,y,1);fits.append(dict(Q=q,branch=name,observable=obs,n_resolved=n,exponent=float(p),log_prefactor=float(c),log_rms=float(np.sqrt(np.mean((y-p*x-c)**2))),same_sign=len(set(np.sign(v[obs])))==1))
    for (q,case),d in df.groupby(['Q','case']):
        d=d.set_index('branch');t=d.loc['tangent_only'];f=d.loc['field_only'];c=d.loc['cubic_actual'];b=d.loc['quadratic_actual'];ok=bool(t.shift_resolved and f.shift_resolved)
        rat.append(dict(Q=q,case=case,tangent_shift=t['shift'],field_shift=f['shift'],ratio=t['shift']/f['shift'] if ok and f['shift'] else np.nan,ratio_resolved=ok,nonadditivity=c['shift']-t['shift']-f['shift'],quartic_coefficient=b.lambda_odd/b.tail_amplitude**4 if b.sign_resolved else np.nan,quintic_coefficient=c.lambda_odd/c.tail_amplitude**5 if c.sign_resolved else np.nan,charge_shift=d.loc['cubic_charge'].lambda_odd-c.lambda_odd if 'cubic_charge' in d.index else np.nan,charge_shift_resolved=bool(abs(d.loc['cubic_charge'].lambda_odd-c.lambda_odd)>10*(d.loc['cubic_charge'].res_odd+c.res_odd)) if 'cubic_charge' in d.index else False))
    for (q,c,b),d in sh.groupby(['Q','case','branch']):
        d=d.sort_values('shell_length').drop_duplicates('amplitude_factor',keep='first');x=np.log(d.amplitude_factor)
        for obs in ['quadratic_error','cubic_error','quadratic_tangent_error','cubic_tangent_error']:
            y=d[obs];p=np.polyfit(x,np.log(y),1)[0] if np.all(y>0) else np.nan;sf.append(dict(Q=q,case=c,branch=b,observable=obs,exponent=float(p)))
    return pd.DataFrame(fits,columns=['Q','branch','observable','n_resolved','exponent','log_prefactor','log_rms','same_sign']),pd.DataFrame(rat),pd.DataFrame(sf)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for v in range(58,63):p.add_argument('--parent' if v==58 else f'--parent-v{v}',default=f'population_geometry_v{v}')
    p.add_argument('--out-dir',default='population_geometry_v63');p.add_argument('--q',type=int,nargs='+',choices=[216,1269],default=[216,1269]);p.add_argument('--cases',nargs='+',choices=CASES,default=CASES);p.add_argument('--tol',type=float,default=2e-16);p.add_argument('--max-newton',type=int,default=15);p.add_argument('--shell-length',type=float,default=25.);p.add_argument('--cut',type=float,default=1e-9);p.add_argument('--save-checkpoints',action='store_true');p.add_argument('--skip-charge',action='store_true');p.add_argument('--self-test',action='store_true');a=p.parse_args();selftest()
    if a.self_test:return
    assert (ROOT/'csv_dictionary.json').is_file(), 'Missing CSV dictionary before execution'
    assert np.finfo(ld).nmant>np.finfo(float).nmant;assert a.shell_length>=15 and 0<a.cut<=1e-7;out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    parent=v59.Parent(a.parent);parent.authenticate();v60.authenticate59(a.parent_v59);v61.auth60(a.parent_v60);v62.auth61(a.parent_v61);ref=auth62(a.parent_v62);table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')));rows=[];hist=[];shell=[]
    for q in a.q:
        for case in a.cases:
            r,h,s=scan(parent,table,ref,q,case,a,out);rows+=r;hist+=h;shell+=s
            for name,data in [('boundary_scan',rows),('relaxation',hist),('explicit_shell',shell)]:pd.DataFrame(data).to_csv(out/(name+'.csv'),index=False)
    df=pd.DataFrame(rows);sh=pd.DataFrame(shell);sc,ra,ss=summary(df,sh);sc.to_csv(out/'residual_scaling.csv',index=False);ra.to_csv(out/'intervention_ratios.csv',index=False);ss.to_csv(out/'shell_scaling.csv',index=False)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    fig,ax=plt.subplots(len(a.q),1,figsize=(10,4*len(a.q)),squeeze=False,layout='constrained')
    for i,q in enumerate(a.q):
        for name,d in df[(df.Q==q)&(df.case!='axial2')].groupby('branch'):
            d=d.sort_values('L');v=d[d.sign_resolved];u=d[~d.sign_resolved];ax[i,0].plot(v.L,abs(v.lambda_odd),'o-',label=name);ax[i,0].scatter(u.L,10*u.res_odd,marker='v',facecolors='none',edgecolors='gray')
        ax[i,0].set_yscale('log');ax[i,0].set_title(f'Q{q}: resolved odd Ritz magnitude (open triangles: 10× residual limits)');ax[i,0].set_xlabel('Axial half-domain face');ax[i,0].set_ylabel('Magnitude');ax[i,0].legend();ax[i,0].grid(alpha=.25)
    fig.savefig(out/'boundary_intervention.png',dpi=150);plt.close(fig)
    limits=['Cubic Taylor approximation of discrete stable manifold, not exact nonlinear transparency. Finite exterior cut checked independently; all radial channels retained.','Exterior charge branch iterates interior norm against the independent nonlinear exterior norm; field boundary still cubic and exterior finite. Odd static Schur-complement operator uses interior metric, not global dynamical spectrum. No even global tangent claimed.','Tangent-only and field-only are deliberately inconsistent counterfactuals. Fixed multiplier in odd linearization by parity.','Mixed precision; 10× Ritz residual is a numerical resolution indicator, not continuum or equilibrium error certificate. Near-zero signs are unresolved. Radial grid unchanged.','Closer domains are cropped v58 seeds subsequently re-equilibrated, not historical v62 replay cases. Shell tangent scales both trace and direction.']
    rep=dict(classification=CLASS,arguments=vars(a),parent_v58=v59.PARENT,parent_v59=v60.MAN59,parent_v60=v61.MAN60,parent_v61=v62.MAN61,parent_v62=MAN62,rows=len(df),shell_rows=len(sh),max_cross_error=float(df.cross_error.max()),environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,longdouble_mantissa=int(np.finfo(ld).nmant)),limitations=limits)
    (out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n');(out/'scientific_summary.json').write_text(json.dumps(dict(rep,scan=v60.records(df),scaling=v60.records(sc),ratios=v60.records(ra),shell_scaling=v60.records(ss)),indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# V63 results\n\n'+df[['Q','case','branch','lambda_odd','res_odd','shift','cross_cubic','cross_error']].to_string(index=False)+'\n\n## Scaling\n'+sc.to_string(index=False)+'\n\n## Ratios\n'+ra.to_string(index=False)+'\n\n## Independent shell scaling\n'+ss.to_string(index=False)+'\n\n## Limitations\n'+'\n'.join('- '+s for s in limits)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V63 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
