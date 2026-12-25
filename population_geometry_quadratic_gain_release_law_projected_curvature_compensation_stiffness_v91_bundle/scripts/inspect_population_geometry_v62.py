#!/usr/bin/env python3
"""Discrete quadratic stable-tail map and differentiated boundary audit."""
import argparse, hashlib, io, json, zipfile, platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy import sparse
from scipy.sparse.linalg import splu
import inspect_population_geometry_v57 as v57
import inspect_population_geometry_v59 as v59
import inspect_population_geometry_v60 as v60
import inspect_population_geometry_v61 as v61
ld=np.longdouble
ROOT=Path(__file__).resolve().parents[1]
MAN61='5b2f1a42499807f9e8eacf25d927f314bed91fa7e40aad479f4d5d65fd48fe54'
CLASS='FINITE_DOMAIN_QUADRATIC_STABLE_TAIL_AND_TANGENT_DIAGNOSTIC_ONLY'
CASES=v60.CASES

def sha(b):return hashlib.sha256(b).hexdigest()
def auth61(p):
    p=Path(p);z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v61/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==MAN61,'Unexpected v61 manifest'
        for l in m.decode().splitlines():
            h,n=l.split('  ',1);assert sha(read(n))==h,n
        print('V62 V61 AUTHENTICATED',len(m.splitlines()),flush=True)
        return pd.read_csv(io.BytesIO(read('channel_scan.csv')))
    finally:
        if z:z.close()

class Tail:
    """x = weighted physical last cell; V diagonalizes the radial vacuum operator.
    G(x)=Tx+B(x,x), B=h² sum_{m>=1} T^m[(T^m x)^2/w].
    All products in physical weighted coordinates; no rank truncation beyond roundoff.
    """
    def __init__(self,V,t,w,h):
        self.V=np.asarray(V,float);self.t=np.asarray(t,float);self.w=np.asarray(w,float);self.h=float(h)
        assert 0<self.t[0]<1 and np.all(np.diff(self.t)<=0)
        self.M=int(np.ceil(np.log(1e-17)/(3*np.log(self.t[0]))));self.powers=self.t[None,:]**np.arange(1,self.M+1)[:,None]
    def eval(self,x,jac=False):
        a=self.V.T@np.asarray(x,float);b=np.zeros_like(a);J=np.zeros((len(a),len(a))) if jac else None
        for p in self.powers:
            # Skip only factors below absolute 1e-17. Fast low-rank contraction at large m.
            k=max(1,int(np.count_nonzero(p>1e-17)));v=self.V[:,:k];s=p[:k];u=v@(s*a[:k]);b[:k]+=s*(v.T@(u*u/self.w))
            if jac:J[:k,:k]+=(s[:,None]*(v.T@((2*u/self.w)[:,None]*v)))*s[None,:]
        b=self.h**2*(self.V@b)
        if jac:
            J=self.h**2*(self.V@J@self.V.T);return b,(J+J.T)/2
        return b
    def shell(self,x,direction,length):
        """Independent nonlinear finite exterior solve with linear closure at far end.
        Fixed last interior cell (Dirichlet data). Tangent solves exact directional
        linearization of the shell; both return only nonlinear correction to ghost.
        """
        V,t,w,h=self.V,self.t,self.w,self.h;M=max(8,int(np.ceil(length/h)))
        x=np.asarray(x,float);d=np.asarray(direction,float);a=V.T@x;ad=V.T@d
        powers=t[:,None]**np.arange(1,M+1)[None,:];u0=V@(a[:,None]*powers);v0=V@(ad[:,None]*powers)
        # H = diag(t+1/t) - nearest-neighbor; far closure y[M+1]=t*y[M].
        diag=t+1/t;inv=np.empty((len(t),M));inv[:,0]=1/diag
        for j in range(1,M):inv[:,j]=1/(diag-(t if j==M-1 else 0)-inv[:,j-1])
        def solve(rhs):
            y=V.T@rhs;y[:,0]*=inv[:,0]
            for j in range(1,M):y[:,j]=(y[:,j]+y[:,j-1])*inv[:,j]
            for j in range(M-2,-1,-1):y[:,j]+=inv[:,j]*y[:,j+1]
            return V@y
        def N(u):return u*u/w[:,None]-.5*u**3/w[:,None]**2
        def D(u):return 2*u/w[:,None]-1.5*u*u/w[:,None]**2
        c=np.zeros_like(u0)
        for it in range(1,81):
            c1=solve(h*h*N(u0+c));err=np.linalg.norm(c1-c);c=c1
            if err<=1e-13*max(np.linalg.norm(c),1e-300):break
        else:raise RuntimeError('exterior nonlinear solve did not converge')
        dc=np.zeros_like(v0);der=D(u0+c)
        for jt in range(1,81):
            dc1=solve(h*h*der*(v0+dc));errd=np.linalg.norm(dc1-dc);dc=dc1
            if errd<=1e-13*max(np.linalg.norm(dc),1e-300):break
        else:raise RuntimeError('exterior tangent solve did not converge')
        # Direct recurrence residual (weighted coordinates) including near and far ghosts.
        u=u0+c;v=v0+dc;ym=V.T@u;vm=V.T@v
        def resid(y,first,source):
            left=np.c_[first,y[:,:-1]];right=np.c_[y[:,1:],t*y[:,-1]]
            return np.linalg.norm(left+right-diag[:,None]*y+h*h*(V.T@source))
        return c[:,0],dc[:,0],dict(shell_cells=M,shell_length=M*h,shell_iterations=it,shell_tangent_iterations=jt,shell_residual=float(resid(ym,a,N(u))),shell_tangent_residual=float(resid(vm,ad,der*v)),shell_charge_fraction=float(np.sum(u*u)))

class Nonlinear(v61.Multi):
    def __init__(self,b,V,t,amplitude=1.):
        super().__init__(b,V,t,t[0]);self.tail=Tail(V,t,self.wl[:,-1],self.dz);self.amplitude=ld(amplitude)
        self.idx=np.arange(len(self.R))*len(self.z)+len(self.z)-1
    def boundary(self,r,jac=False):return self.tail.eval(r[:,-1]*self.wl[:,-1],jac)
    def lap(self,r,par='even'):
        if par!='even':raise ValueError('Nonlinear field map must not be used on odd perturbations')
        y=super().lap(r,par)
        if self.amplitude:y[:,-1]+=self.amplitude*self.boundary(r)/(self.wl[:,-1]*ld(self.dz)**2)
        return y
    def tangent_lap(self,r,x,enabled=True,J=None):
        y=super().lap(x,'odd')
        if enabled and self.amplitude:
            if J is None:_,J=self.boundary(r,True)
            y[:,-1]+=self.amplitude*(J.astype(ld)@(x[:,-1]*self.wl[:,-1]))/(self.wl[:,-1]*ld(self.dz)**2)
        return y
    def matrix(self,r,lam,par,enabled=True,J=None):
        A=super().matrix(r,lam,par)
        if enabled and self.amplitude:
            if J is None:_,J=self.boundary(r,True)
            face=sparse.coo_matrix((float(self.amplitude)*J.ravel()/self.dz**2,(np.repeat(self.idx,len(self.idx)),np.tile(self.idx,len(self.idx)))),shape=(self.N,self.N)).tocsc();A=A+face
        return A.tocsc()
    def energy(self,r):
        # Grid.energy uses lap(r) and would count nonlinear cubic energy with factor 1/2.
        # Correct to 1/3 for a quadratic force with symmetric tensor.
        val=super().energy(r)
        if self.amplitude:
            x=r[:,-1]*self.wl[:,-1];val+=float(self.amplitude*np.dot(x,self.boundary(r).astype(ld))/(6*ld(self.dz)**2))
        return val

def odd(g,r,l,x,enabled=True):
    J=g.boundary(r,True)[1] if enabled and g.amplitude else None
    def op(x):return g.tangent_lap(r,x,enabled,J)+(l-1-16/g.R.astype(ld)[:,None]**2+2*r-ld(1.5)*r*r)*x
    def ev(x):
        x=g.normalize(x);j=op(x);e=g.ip(x,j);v=j-e*x;return x,e,v,g.norm(v)
    x,e,v,n=ev(x);lu=splu(g.matrix(r,l,'odd',enabled,J)-(float(e)+.001)*sparse.eye(g.N,format='csc'))
    for _ in range(7):
        xx,ee,vv,nn=ev(x-g.unpack(lu.solve(g.pack(v))).astype(ld))
        if nn>=n:break
        x,e,v,n=xx,ee,vv,nn
    return x,e,n

def selftest():
    rng=np.random.default_rng(62);R=np.linspace(.2,6,12);z=(np.arange(20)+.5)*.2;b=v57.Grid(R,z,R[1]-R[0],.2,216);mu,V,k,t=v61.basis(b,.8,.53);t=np.exp(-2*np.arcsinh(b.dz*np.sqrt(mu-.8)/2).astype(ld));g=Nonlinear(b,V,t)
    a=rng.normal(size=len(R))*.0001;d=rng.normal(size=len(R));B,J=g.tail.eval(a,True);assert np.linalg.norm(J-J.T)<1e-15
    eps=1e-7;fd=(g.tail.eval(a+eps*d)-g.tail.eval(a-eps*d))/(2*eps);assert np.linalg.norm(fd-J@d)<1e-10*max(1,np.linalg.norm(J@d))
    T=(g.tail.V*g.tail.t)@g.tail.V.T;bb=g.tail.eval(T@a);D=(g.tail.V*(g.tail.t+1/g.tail.t))@g.tail.V.T
    assert np.linalg.norm(T@B+bb-D@B+b.dz**2*(T@a)**2/g.tail.w)<1e-12
    r=np.abs(rng.normal(size=b.shape)).astype(ld)*.001;x=rng.normal(size=b.shape).astype(ld);_,J=g.boundary(r,True)
    assert np.linalg.norm(g.pack(g.tangent_lap(r,x,True,J)+(ld('.8')-1-16/g.R.astype(ld)[:,None]**2+2*r-ld(1.5)*r*r)*x)-g.matrix(r,ld('.8'),'odd',True,J)@g.pack(x))<1e-10
    c,dc,info=g.tail.shell(a,d,20.);c2,dc2,_=g.tail.shell(a/2,d/2,20.);err=np.linalg.norm(c-B);err2=np.linalg.norm(c2-B/4);assert 6<err/err2<10,(err,err2)
    print('V62 SELF TEST PASS: quadratic invariance, differentiated map, symmetric tangent, sparse/flux parity, independent exterior cubic error ratio',err/err2,flush=True)

def make(b,mu,V,l,amplitude):
    t=np.exp(-2*np.arcsinh(b.dz*np.sqrt(mu-float(l))/2).astype(ld));return Nonlinear(b,V,t,amplitude)

def equilibrate(b,mu,V,r,l,amp,tol,maxit,actual):
    hist=[];g=make(b,mu,V,l,amp)
    for k in range(9):
        r,h,status=v57.relax(g,r,tol,maxit);hist.extend(dict(match_iteration=k,**v) for v in h)
        assert status=='TARGET_REACHED',(status,b.q,amp,k,h[-1]);F,la=g.force_raw(r)
        target=np.exp(-2*np.arcsinh(b.dz*np.sqrt(mu-float(la))/2).astype(ld))
        mismatch=float(np.max(abs(target-g.ghosts)))
        if not actual or mismatch<2e-15:return g,r,F,la,hist,mismatch
        g=make(b,mu,V,la,amp)
    raise RuntimeError('self-consistent boundary failed')

def cross(g0,r0,l0,x0,e0,n0,g,r,l,x,e,n,enabled):
    if g.ip(x0,x)<0:x=-x
    ov=g.ip(x0,x);assert ov>.95
    a=g.V.T@(g.wl[:,-1]*x0[:,-1]);b=g.V.T@(g.wl[:,-1]*x[:,-1]);linear=np.sum((g.ghosts-g0.ghosts)*a*b,dtype=ld)/(ld(g.dz)**2*ov)
    nonlinear=ld(0)
    if enabled and g.amplitude:
        _,J=g.boundary(r,True);nonlinear=g.amplitude*np.dot(x0[:,-1]*g.wl[:,-1],J.astype(ld)@(x[:,-1]*g.wl[:,-1]))/(ld(g.dz)**2*ov)
    m=l-l0;p=g.ip(x0,(r-r0)*(2-ld(1.5)*(r+r0))*x)/ov;err=abs(e-e0-linear-nonlinear-m-p);bound=(n+n0)/ov
    assert err<=bound+ld(2e-18),(err,bound)
    return dict(cross_linear_map=float(linear),cross_nonlinear_tangent=float(nonlinear),cross_multiplier=float(m),cross_potential=float(p),cross_error=float(err),cross_bound=float(bound),overlap=float(ov))

def scan(parent,table,ref,q,case,tol,maxit,length,save,out):
    row=table[(table.Q==q)&(table.case==case)].iloc[0];rn,xn,R,z=parent.state(row);b=v57.grids(q,case);assert rn.shape==b.shape and np.allclose(R,b.R) and np.allclose(z,b.z)
    mu,V,k,t=v61.basis(b,float(row.multiplier),float(row.kappa_discrete))
    # Reconstruct the v61 all_actual branch using the same fixed-point tolerance.
    g0,r0,F0,l0,h0,mm0=equilibrate(b,mu,V,rn,float(row.multiplier),0,tol,maxit,True);x0,e0,n0=odd(g0,r0,l0,xn)
    old=ref[(ref.Q==q)&(ref.case==case)&(ref.branch=='all_actual')].iloc[0];replay=abs(float(e0)-old.lambda_equilibrated);assert replay<10*(n0+old.res_equilibrated)+1e-18,('v61 replay',q,case,replay)
    g1,r1,F1,l1,h1,mm1=equilibrate(b,mu,V,r0,l0,1,tol,maxit,False)
    ga,ra,Fa,la,ha,mma=equilibrate(b,mu,V,r1,l1,1,tol,maxit,True)
    rows=[];hist=[];shell=[]
    for name,h in [('linear_actual',h0),('quadratic_fixed',h1),('quadratic_actual',ha)]:hist.extend(dict(Q=q,case=case,branch=name,**v) for v in h)
    configs=[('linear_actual',g0,r0,F0,l0,False,mm0),('tangent_only',g1,r0,F0,l0,True,mm0),('field_only',g1,r1,F1,l1,False,mm1),('quadratic_fixed',g1,r1,F1,l1,True,mm1),('quadratic_actual',ga,ra,Fa,la,True,mma)]
    for name,g,r,F,l,enabled,mm in configs:
        x,e,n=(x0,e0,n0) if name=='linear_actual' else odd(g,r,l,x0,enabled)
        c=cross(g0,r0,l0,x0,e0,n0,g,r,l,x,e,n,enabled)
        d=g.z[-1]+g.dz/2-g.z;take=(d>=1)&(d<=5);w=np.sqrt(4*ld(np.pi)*g.R.astype(ld)*ld(g.dr)/q);p=V[:,0]@(w[:,None]*r[:,take]);ka=2*np.arcsinh(g.dz*np.sqrt(mu[0]-float(l))/2)/g.dz;ba=np.exp(ka*d[take]);A=float(np.dot(ba,p)/np.dot(ba,ba))
        shift=float(e-e0);rows.append(dict(Q=q,case=case,branch=name,L=float(g.z[-1]+g.dz/2),dz=g.dz,tail_amplitude=A,lambda_odd=float(e),res_odd=n,sign_resolved=bool(abs(e)>10*n),shift=shift,shift_resolved=bool(abs(shift)>10*(n+n0)),linear_lambda=float(e0),linear_residual=n0,v61_replay_error=replay,multiplier=float(l),map_mismatch=mm,force_of_equilibrium=g.norm(F),force_in_branch=g.norm(g.force_raw(r)[0]),charge_error=float(abs(g.ip(r,r)-1)),field_distance=g.norm(r-r0),tangent_enabled=enabled,**c))
        print(f'Q{q} {case} {name}: lambda={e:.9e} residual={n:.2e} shift={shift:.3e} F={g.norm(F):.2e}',flush=True)
        if name in ('linear_actual','quadratic_actual'):
            # Independent explicit exterior at same multiplier (not coupled charge solve).
            matched=make(b,mu,V,l,1);y=r[:,-1]*matched.wl[:,-1];v=x[:,-1]*matched.wl[:,-1];B,J=matched.tail.eval(y,True);Jv=J@np.asarray(v,float)
            for factor in [1.,.5,.25]:
                for ell in ([length,length+5] if factor==1 else [length]):
                    cc,dd,info=matched.tail.shell(y*factor,v*factor,ell);bb=B*factor**2;jj=Jv*factor**2
                    shell.append(dict(Q=q,case=case,branch=name,amplitude_factor=factor,ghost_quadratic_norm=float(np.linalg.norm(bb)),ghost_exact_correction_norm=float(np.linalg.norm(cc)),ghost_error=float(np.linalg.norm(cc-bb)),tangent_quadratic_norm=float(np.linalg.norm(jj)),tangent_exact_correction_norm=float(np.linalg.norm(dd)),tangent_error=float(np.linalg.norm(dd-jj)),**info))
            if save:
                pth=out/'checkpoints';pth.mkdir(exist_ok=True);np.savez_compressed(pth/f'Q{q}_{case}_{name}.npz',rho=r,odd_mode=x,R=g.R,z=g.z,ghosts=g.ghosts,multiplier=l)
    return rows,hist,shell

def summaries(df,sh):
    rows=[]
    for (q,name),d in df[df.case!='axial2'].groupby(['Q','branch']):
        for obs,flag in [('lambda_odd','sign_resolved'),('shift','shift_resolved')]:
            v=d[d[flag] & (d.tail_amplitude>0)];n=len(v)
            if n<2:continue
            x=np.log(v.tail_amplitude);y=np.log(abs(v[obs]));p,c=np.polyfit(x,y,1);rows.append(dict(Q=q,branch=name,observable=obs,n_resolved=n,exponent=float(p),log_prefactor=float(c),log_rms=float(np.sqrt(np.mean((y-p*x-c)**2))),sign_constant=len(set(np.sign(v[obs])))==1))
    cs=[]
    for (q,c,b),d in sh.groupby(['Q','case','branch']):
        d=d.sort_values('shell_length').drop_duplicates('amplitude_factor',keep='first');x=np.log(d.amplitude_factor)
        for obs in ['ghost_error','tangent_error']:
            y=d[obs];p=np.polyfit(x,np.log(y),1)[0] if np.all(y>0) else np.nan;cs.append(dict(Q=q,case=c,branch=b,observable=obs,exponent=float(p)))
    return pd.DataFrame(rows,columns=['Q','branch','observable','n_resolved','exponent','log_prefactor','log_rms','sign_constant']),pd.DataFrame(cs)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent',default='population_geometry_v58');p.add_argument('--parent-v59',default='population_geometry_v59');p.add_argument('--parent-v60',default='population_geometry_v60');p.add_argument('--parent-v61',default='population_geometry_v61');p.add_argument('--out-dir',default='population_geometry_v62');p.add_argument('--q',type=int,nargs='+',choices=[216,1269],default=[216,1269]);p.add_argument('--cases',nargs='+',choices=CASES,default=CASES);p.add_argument('--tol',type=float,default=2e-16);p.add_argument('--max-newton',type=int,default=15);p.add_argument('--shell-length',type=float,default=20);p.add_argument('--save-checkpoints',action='store_true');p.add_argument('--self-test',action='store_true');a=p.parse_args();selftest()
    if a.self_test:return
    assert np.finfo(ld).nmant>np.finfo(float).nmant;assert a.shell_length>=5;out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    parent=v59.Parent(a.parent);parent.authenticate();v60.authenticate59(a.parent_v59);v61.auth60(a.parent_v60);ref=auth61(a.parent_v61);table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')));rows=[];hist=[];shell=[]
    for q in a.q:
        for case in a.cases:
            r,h,s=scan(parent,table,ref,q,case,a.tol,a.max_newton,a.shell_length,a.save_checkpoints,out);rows+=r;hist+=h;shell+=s
            for name,data in [('boundary_scan',rows),('relaxation',hist),('explicit_shell',shell)]:pd.DataFrame(data).to_csv(out/(name+'.csv'),index=False)
    df=pd.DataFrame(rows);sh=pd.DataFrame(shell);sc,ss=summaries(df,sh);sc.to_csv(out/'residual_scaling.csv',index=False);ss.to_csv(out/'shell_scaling.csv',index=False)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    fig,ax=plt.subplots(len(a.q),1,figsize=(10,4*len(a.q)),squeeze=False,layout='constrained')
    for i,q in enumerate(a.q):
        for case,d in df[df.Q==q].groupby('case'):ax[i,0].plot(d.branch,d.lambda_odd,'o-',label=case)
        ax[i,0].set_yscale('symlog',linthresh=1e-16);ax[i,0].set_title(f'Q{q}: quadratic boundary intervention');ax[i,0].set_ylabel('Odd Ritz value');ax[i,0].legend();ax[i,0].grid(alpha=.25);ax[i,0].tick_params(axis='x',rotation=20)
    fig.savefig(out/'boundary_intervention.png',dpi=150);plt.close(fig)
    limits=['Quadratic Taylor approximation to discrete stable manifold, not exact nonlinear transparency. Radial grid fixed.','Interior-only fixed charge as in v61; exterior shell charge is measured, not incorporated in the constraint. Shell solves fixed trace and fixed multiplier, not full coupled exterior equilibrium.','Tangent-only and field-only are deliberately inconsistent counterfactuals, not physical spectra. Matching multiplier held fixed when differentiating odd sector (parity).','Ritz residual threshold 10 times residual is an indicator, not equilibrium or continuum certificate. Mixed precision; near-zero signs may be unresolved.','Shell far linear closure tested at two lengths; finite shell and float64 accuracy limit high-order error fits. No radial refinement.']
    rep=dict(classification=CLASS,arguments=vars(a),parent_v58=v59.PARENT,parent_v59=v60.MAN59,parent_v60=v61.MAN60,parent_v61=MAN61,rows=len(df),shell_rows=len(sh),max_cross_error=float(df.cross_error.max()),environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,longdouble_mantissa=int(np.finfo(ld).nmant)),limitations=limits)
    (out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n');(out/'scientific_summary.json').write_text(json.dumps(dict(rep,scan=v60.records(df),scaling=v60.records(sc),shell_scaling=v60.records(ss)),indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# V62 results\n\n'+df[['Q','case','branch','lambda_odd','res_odd','shift','cross_nonlinear_tangent','cross_error']].to_string(index=False)+'\n\n## Scaling\n'+sc.to_string(index=False)+'\n\n## Independent shell scaling\n'+ss.to_string(index=False)+'\n\n## Limitations\n'+'\n'.join('- '+s for s in limits)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V62 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
