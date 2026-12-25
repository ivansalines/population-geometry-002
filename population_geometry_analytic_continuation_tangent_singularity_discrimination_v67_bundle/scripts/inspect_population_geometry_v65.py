#!/usr/bin/env python3
"""Quintic discrete stable-tail correction, general homogeneous series and partition audit."""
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
import inspect_population_geometry_v63 as v63
import inspect_population_geometry_v64 as v64
ld=np.longdouble
ROOT=Path(__file__).resolve().parents[1]
MAN64='6c3cbb6ad9c8ea8a8fee1b25b13900c693a969c89fb9abe037a5fcab86ee5113'
CLASS='FINITE_DOMAIN_QUINTIC_STABLE_TAIL_AND_ASYMPTOTIC_PARTITION_DIAGNOSTIC_ONLY'
CASES=['close90','close75','close60','close50','close40','close25','base','axial2']
sha=lambda b:hashlib.sha256(b).hexdigest()

def auth64(p):
    p=Path(p);z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v64/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==MAN64,'Unexpected v64 output manifest'
        for l in m.decode().splitlines():
            h,n=l.split('  ',1);assert sha(read(n))==h,n
        print('V65 V64 AUTHENTICATED',len(m.splitlines()),flush=True)
        return pd.read_csv(io.BytesIO(read('boundary_scan.csv')))
    finally:
        if z:z.close()

class RecursiveTail(v64.QuarticTail):
    """Finite-shell homogeneous series and analytic derivatives, full radial basis.
    Generic recurrence supports arbitrary positive order; dense Jacobian computed
    in input-column chunks to bound working memory. No numerical differentiation.
    """
    def __init__(self,V,t,w,h,cut=1e-9,chunk=24):
        super().__init__(V,t,w,h,cut);self.chunk=chunk;self.key5=None;self.cache5=None
    def coefficients(self,x,order):
        w=self.w[:,None];u=[None,self.V@((self.V.T@np.asarray(x,float))[:,None]*self.p)]
        for n in range(2,order+1):
            q=sum(u[i]*u[n-i] for i in range(1,n))
            c=sum((u[i]*u[j]*u[n-i-j] for i in range(1,n-1) for j in range(1,n-i)),start=np.zeros_like(q))
            u.append(self.solve(self.h**2*(q/w-.5*c/w**2)))
        return u
    def action_series(self,u,d,order):
        # Directional derivative recurrence, physical radial coordinates.
        w=self.w[:,None];v=[None,self.V@((self.V.T@np.asarray(d,float))[:,None]*self.p)]
        for n in range(2,order+1):
            q=2*sum(v[i]*u[n-i] for i in range(1,n))
            c=3*sum((v[i]*u[j]*u[n-i-j] for i in range(1,n-1) for j in range(1,n-i)),start=np.zeros_like(q))
            v.append(self.solve(self.h**2*(q/w-.5*c/w**2)))
        return v
    def solve_blocks(self,rhs):
        # Shape (shell, radial, input chunk); tridiagonal solve in modal basis.
        y=self.V.T@rhs
        y[0]*=self.inv[:,0,None]
        for m in range(1,self.nshell):y[m]=(y[m]+y[m-1])*self.inv[:,m,None]
        for m in range(self.nshell-2,-1,-1):y[m]+=self.inv[:,m,None]*y[m+1]
        return self.V@y
    def dense_order(self,u,order):
        # Generic forward differentiation in batches. All input directions are retained.
        nrad=len(self.w);J=np.empty((nrad,nrad));w=self.w[None,:,None]
        U=[None]+[v.T[:,:,None] for v in u[1:]]
        for lo in range(0,nrad,self.chunk):
            hi=min(nrad,lo+self.chunk)
            v=[None,self.V@(self.p.T[:,:,None]*self.V.T[None,:,lo:hi])]
            for n in range(2,order+1):
                q=2*sum(v[i]*U[n-i] for i in range(1,n))
                c=3*sum((v[i]*U[j]*U[n-i-j] for i in range(1,n-1) for j in range(1,n-i)),start=np.zeros_like(q))
                rhs=self.h**2*(q/w-.5*c/w**2)
                if n==order:
                    # Only first exterior cell required: first block row of H^-1.
                    J[:,lo:hi]=self.V@np.sum(self.p.T[:,:,None]*(self.V.T@rhs),axis=0)
                else:v.append(self.solve_blocks(rhs))
        anti=np.linalg.norm(J-J.T)/max(np.linalg.norm(J),1e-300)
        assert anti<1e-9,('quintic symmetry',anti)
        return (J+J.T)/2
    def quintic(self,x,jac=False):
        x=np.asarray(x,float)
        if self.key5 is not None and np.array_equal(x,self.key5) and (not jac or self.cache5[1] is not None):return self.cache5
        u=self.coefficients(x,5);D=u[5][:,0];J=self.dense_order(u,5) if jac else None
        self.key5=x.copy();self.cache5=(D,J);return self.cache5
    def quintic_action(self,x,d):return self.action_series(self.coefficients(x,5),d,5)[5][:,0]

class Boundary(v64.Boundary):
    def __init__(self,b,V,t,order,cut):
        super().__init__(b,V,t,order,cut);self.tail=RecursiveTail(V,t,self.wl[:,-1],self.dz,cut)
    def boundary(self,r,jac=False):
        base=super().boundary(r,jac)
        if self.order==4:return base
        D,J=self.tail.quintic(r[:,-1]*self.wl[:,-1],jac)
        return (base[0]+D,base[1]+J) if jac else base+D
    def energy(self,r):
        val=super().energy(r)
        if self.order==5:
            x=r[:,-1]*self.wl[:,-1];D=self.tail.quintic(x)[0]
            val+=float(np.dot(x,D.astype(ld))/(3*ld(self.dz)**2))
        return val

def make(b,mu,V,l,order,cut):
    t=np.exp(-2*np.arcsinh(b.dz*np.sqrt(mu-float(l))/2).astype(ld));return Boundary(b,V,t,order,cut)

def eq(b,mu,V,r,l,order,a,charge=False):
    hist=[];target=ld(1);g=make(b,mu,V,l,order,a.cut)
    for k in range(12):
        r,h=v63.relax_target(g,r,target,a.tol,a.max_newton);hist.extend(dict(match_iteration=k,**v) for v in h)
        F,la=g.force_raw(r);t=np.exp(-2*np.arcsinh(b.dz*np.sqrt(mu-float(la))/2).astype(ld));mm=float(np.max(abs(t-g.ghosts)))
        ext=g.tail.exact_charge(r[:,-1]*g.wl[:,-1],max(60.,a.shell_length)) if charge else 0.
        new=ld(1)-ld(ext)
        if mm<2e-15 and (not charge or abs(g.ip(r,r)-new)<ld('2e-17')):return g,r,F,la,hist,mm,ext
        target=new;g=make(b,mu,V,la,order,a.cut)
    raise RuntimeError(('matching/charge failed',b.q,order,charge,mm))

def series_probe(tt,y,d):
    rows=[]
    for scale in [1.,.5,.25]:
        u=tt.coefficients(y*scale,8);v=tt.action_series(u,d*scale,8)
        prev=None;pv=None
        for n in range(1,9):
            z=np.linalg.norm(u[n][:,0]);a=np.linalg.norm(v[n][:,0]);shell=np.linalg.norm(u[n])
            rows.append(dict(amplitude_factor=scale,order=n,coefficient_norm=float(z),action_norm=float(a),shell_norm=float(shell),successive_ratio=float(z/prev) if prev else np.nan,action_ratio=float(a/pv) if pv else np.nan))
            prev=z;pv=a
    return rows

def selftest():
    rng=np.random.default_rng(65);R=np.linspace(.2,6,12);z=(np.arange(20)+.5)*.2;b=v57.Grid(R,z,R[1]-R[0],.2,216);mu,V,_,_=v61.basis(b,.8,.53);g=make(b,mu,V,.8,5,1e-11)
    x=rng.normal(size=len(R))*.0015;d=rng.normal(size=len(R))*.0015;tt=g.tail;tt.chunk=5
    u=tt.coefficients(x,5);v=tt.action_series(u,d,5);B,C,JB,JC=tt.terms(x,True);D,JD=tt.quartic(x,True);E,JE=tt.quintic(x,True)
    for k,a,j in [(2,B,JB),(3,C,JC),(4,D,JD),(5,E,JE)]:
        assert np.linalg.norm(u[k][:,0]-a)<1e-7*np.linalg.norm(a)
        assert np.linalg.norm(v[k][:,0]-j@d)<1e-7*np.linalg.norm(j@d)
        assert np.linalg.norm(j@x-k*a)<1e-7*np.linalg.norm(a)
    eps=1e-4;fd=(tt.quintic(x+eps*d)[0]-tt.quintic(x-eps*d)[0])/(2*eps);err=np.linalg.norm(fd-JE@d)/np.linalg.norm(JE@d);assert err<1e-6,err
    es=[];ts=[]
    # Positive test trace at larger scale to avoid roundoff in sixth-order remainder.
    x=np.abs(x)*4;d=np.abs(d)*4;u=tt.coefficients(x,5);v=tt.action_series(u,d,5)
    for a in [1.,.5,.25]:
        c,dc,_=tt.shell(a*x,a*d,45);es.append(np.linalg.norm(c-sum(a**k*u[k][:,0] for k in range(2,6))));ts.append(np.linalg.norm(dc-sum(a**k*v[k][:,0] for k in range(2,6))))
    ratios=[es[i]/es[i+1] for i in range(2)];tr=[ts[i]/ts[i+1] for i in range(2)];assert all(50<z<80 for z in ratios+tr),(ratios,tr)
    r=np.abs(rng.normal(size=b.shape)).astype(ld)*.001;v=rng.normal(size=b.shape).astype(ld);_,J=g.boundary(r,True)
    op=g.tangent_lap(r,v,True,J)+(ld('.8')-1-16/g.R.astype(ld)[:,None]**2+2*r-ld(1.5)*r*r)*v
    assert np.linalg.norm(g.pack(op)-g.matrix(r,ld('.8'),'odd',True,J)@g.pack(v))<1e-10
    print('V65 SELF TEST PASS',dict(fd=err,field_ratios=ratios,tangent_ratios=tr),flush=True)

def cross(g0,r0,l0,x0,e0,n0,g,r,l,x,e,n):
    if g.ip(x0,x)<0:x=-x
    ov=g.ip(x0,x);assert ov>.95
    a=g.V.T@(g.wl[:,-1]*x0[:,-1]);b=g.V.T@(g.wl[:,-1]*x[:,-1]);linear=np.sum((g.ghosts-g0.ghosts)*a*b,dtype=ld)/(ld(g.dz)**2*ov)
    xx=x[:,-1]*g.wl[:,-1];yy=x0[:,-1]*g.wl[:,-1];_,_,J0,K0=g0.tail.terms(r0[:,-1]*g0.wl[:,-1],True)
    face=r[:,-1]*g.wl[:,-1];_,_,JB,JC=g.tail.terms(face,True);JD=g.tail.quartic(face,True)[1];J0D=g0.tail.quartic(r0[:,-1]*g0.wl[:,-1],True)[1];JE=g.tail.quintic(face,True)[1] if g.order==5 else np.zeros_like(JB)
    f=lambda J:np.dot(yy,J.astype(ld)@xx)/(ld(g.dz)**2*ov)
    qb=f(JB-J0);cb=f(JC-K0);db=f(JD-J0D);eb=f(JE);m=l-l0;p=g.ip(x0,(r-r0)*(2-ld(1.5)*(r+r0))*x)/ov;err=abs(e-e0-linear-qb-cb-db-eb-m-p);bound=(n+n0)/ov
    assert err<=bound+ld(2e-18),(err,bound)
    return dict(cross_linear=float(linear),cross_quadratic=float(qb),cross_cubic=float(cb),cross_quartic=float(db),cross_quintic=float(eb),cross_multiplier=float(m),cross_potential=float(p),cross_error=float(err),cross_bound=float(bound),overlap=float(ov))

def partition(g,r,l,x):
    # First variation at fixed matching multiplier in the exterior map. Interior multiplier remains constrained.
    y=r[:,-1]*g.wl[:,-1];d=x[:,-1]*g.wl[:,-1];D=g.tail.quintic(y)[0];dz=ld(g.dz);w=g.wl[:,-1]
    # Exact decomposition of J5 d using projection of d onto y. No assumption d parallel to y.
    a=np.dot(y,d)/np.dot(y,y);perp=d-a*y
    direct=np.dot(d,g.tail.quintic_action(y,d).astype(ld))/dz**2;parallel=5*a*np.dot(d,D.astype(ld))/dz**2;mis=np.dot(d,g.tail.quintic_action(y,perp).astype(ld))/dz**2
    force=np.zeros_like(r);force[:,-1]=D/(w*dz**2)
    u=g.pack(r);lu=splu(g.matrix(r,l,'even'));sol=lu.solve(np.column_stack((-g.pack(force),u)));del lu
    p,b=sol.T;dl=ld(np.dot(u,p)/np.dot(u,b));dr=g.unpack(p-float(dl)*b).astype(ld)
    # Sign: J dr + dl*r + force=0, so dr=p-dl*b.
    dy=dr[:,-1]*w;scale=float(np.linalg.norm(y)/max(np.linalg.norm(dy),ld('1e-300')));eps=1e-4
    # Directional derivative of lower order tangent; rescale very small response to avoid subtractive loss.
    def lower_action(z):
        vv=g.tail.action_series(g.tail.coefficients(z,4),d,4)
        return sum(vv[k][:,0] for k in range(2,5))
    dj=(lower_action(y+eps*scale*dy)-lower_action(y-eps*scale*dy))/(2*eps*scale)
    bt=np.dot(d,dj.astype(ld))/dz**2;pot=g.ip(x,(2-3*r)*dr*x);field=dl+pot+bt
    # This is fixed-exterior-multiplier linear response, not the full actual-matching continuation.
    # Discrete adjoint identity motivated by J rho_zz = -f''(rho) rho_z².
    # Use the actual quartic ghost for the second axial derivative; no continuous symmetry assumed.
    # Translation normalization from a centered derivative on the half grid with the actual ghost.
    gh=(g.V@(g.ghosts*(g.V.T@y))+g.boundary(r))/w
    prev=np.c_[r[:,0],r[:,:-1]];nxt=np.c_[r[:,1:],gh]
    vel=(nxt-prev)/(2*ld(g.dz));N2=g.ip(vel,vel);pp=(nxt-2*r+prev)/(dz**2*N2)
    _,Jlo=g.boundary(r,True)
    def even_op(v):
        vv=v61.Multi.lap(g,v,'even')+(l-1-16/g.R.astype(ld)[:,None]**2+2*r-ld(1.5)*r*r)*v
        vv[:,-1]+=(Jlo.astype(ld)@(v[:,-1]*w))/(w*dz**2)
        return vv
    rr=even_op(dr)+dl*r+force;linear_res=g.norm(rr)
    defect=even_op(pp)+(2-3*r)*x*x
    adj_boundary=g.ip(pp,force);adj_multiplier=dl*(1+g.ip(pp,r));adj_defect=g.ip(defect,dr);adj_solver=-g.ip(pp,rr)
    adj_total=adj_boundary+adj_multiplier+adj_defect+adj_solver+bt
    return dict(adjoint_boundary=float(adj_boundary),adjoint_multiplier=float(adj_multiplier),adjoint_translation_defect=float(adj_defect),adjoint_solver_residual=float(adj_solver),adjoint_closure=float(abs(field-adj_total)),adjoint_proxy_defect_norm=g.norm(defect),adjoint_boundary_ratio=float(direct/adj_boundary) if adj_boundary else np.nan,face_parallel_cosine=float(abs(np.dot(y,d))/(np.linalg.norm(y)*np.linalg.norm(d))),face_parallel_factor=float(a),direct_tangent=float(direct),euler_parallel=float(parallel),euler_remainder=float(mis),euler_closure=float(abs(direct-parallel-mis)),fixed_map_field=float(field),fixed_map_multiplier=float(dl),fixed_map_potential=float(pot),fixed_map_lower_tangent=float(bt),fixed_map_ratio=float(direct/field) if field else np.nan,linear_response_residual=float(linear_res),linear_charge_residual=float(abs(g.ip(r,dr))),response_norm=g.norm(dr))

def grid_defect(g,r,l,x):
    # Translation proxy, not a generator of an exact lattice symmetry. Interior only, two centered stencils.
    full=g.full(r);h=ld(g.dz);n=len(g.z);out=[]
    for order in [2,4]:
        d=(np.roll(full,-1,axis=1)-np.roll(full,1,axis=1))/(2*h) if order==2 else (np.roll(full,2,axis=1)-8*np.roll(full,1,axis=1)+8*np.roll(full,-1,axis=1)-np.roll(full,-2,axis=1))/(12*h)
        d=d[:,n:].copy();d[:,-3:]=0;norm=g.norm(d);d/=norm
        j=g.tangent_lap(r,d,True)+(l-1-16/g.R.astype(ld)[:,None]**2+2*r-ld(1.5)*r*r)*d
        j[:,-6:]=0;core=j.copy();core[:,g.z>min(10.,g.z[-1]-6*g.dz)]=0
        out.append(dict(stencil_order=order,proxy_norm=norm,proxy_mode_overlap=float(abs(g.ip(d,x))),bulk_defect=g.norm(j),core_defect=g.norm(core),bulk_projected=float(g.ip(x,j))))
    return out

def scan(parent,table,ref,q,case,a,out):
    row,b,rn,xn=v63.get_seed(parent,table,q,case);mu,V,_,_=v61.basis(b,float(row.multiplier),float(row.kappa_discrete))
    g0,r0,F0,l0,h0,mm0,_=eq(b,mu,V,rn,float(row.multiplier),4,a);x0,e0,n0=v62.odd(g0,r0,l0,xn)
    old=ref[(ref.Q==q)&(ref.case==case)&(ref.branch=='quartic_actual')];replay=np.nan
    if len(old):
        old=old.iloc[0];replay=abs(float(e0)-old.lambda_odd);assert replay<10*(n0+old.res_odd)+1e-18,('v64 replay',q,case,replay)
    p=partition(g0,r0,l0,x0);p.update(Q=q,case=case)
    print(f'Q{q} {case} baseline {e0:.9e} direct/field (fixed map) {p["fixed_map_ratio"]:.8g}',flush=True)
    g4,r4,F4,l4,h4,mm4,_=eq(b,mu,V,r0,l0,5,a)
    gt=make(b,mu,V,l0,5,a.cut);gf=make(b,mu,V,l4,4,a.cut)
    configs=[('quartic_actual',g0,r0,F0,l0,x0,e0,n0,mm0,0.),('tangent_only',gt,r0,F0,l0,None,None,None,mm0,0.),('field_only',gf,r4,F4,l4,None,None,None,mm4,0.),('quintic_actual',g4,r4,F4,l4,None,None,None,mm4,0.)]
    hist=[dict(Q=q,case=case,branch=name,**v) for name,hh in [('quartic_actual',h0),('quintic_actual',h4)] for v in hh]
    if not a.skip_charge:
        ge,re,Fe,le,he,mme,ext=eq(b,mu,V,r4,l4,5,a,True);configs.append(('quintic_charge',ge,re,Fe,le,None,None,None,mme,ext));hist.extend(dict(Q=q,case=case,branch='quintic_charge',**v) for v in he)
    rows=[];shell=[];grid=[];series=[]
    for name,g,r,F,l,x,e,n,mm,ext in configs:
        if x is None:x,e,n=v62.odd(g,r,l,x0)
        c=cross(g0,r0,l0,x0,e0,n0,g,r,l,x,e,n)
        dist=g.z[-1]+g.dz/2-g.z;take=(dist>=1)&(dist<=5);w=np.sqrt(4*ld(np.pi)*g.R.astype(ld)*ld(g.dr)/q);profile=V[:,0]@(w[:,None]*r[:,take]);ka=2*np.arcsinh(g.dz*np.sqrt(mu[0]-float(l))/2)/g.dz;ba=np.exp(ka*dist[take]);A=float(np.dot(ba,profile)/np.dot(ba,ba));shift=float(e-e0)
        rows.append(dict(Q=q,case=case,branch=name,L=float(g.z[-1]+g.dz/2),dz=g.dz,tail_amplitude=A,lambda_odd=float(e),res_odd=n,sign_resolved=bool(abs(e)>10*n),shift=shift,shift_resolved=bool(abs(shift)>10*(n+n0)),quartic_lambda=float(e0),quartic_residual=n0,v64_replay_error=replay,multiplier=float(l),map_mismatch=mm,force_equilibrium=g.norm(F),interior_charge=float(g.ip(r,r)),exterior_charge_used=ext,total_charge_error=float(abs(g.ip(r,r)+ld(ext)-1)),field_distance=g.norm(r-r0),**c))
        print(f'Q{q} {case} {name}: lambda={e:.9e} residual={n:.2e} shift={shift:.3e} exterior_charge={ext:.3e}',flush=True)
        if name in ('quartic_actual','quintic_actual'):
            y=r[:,-1]*g.wl[:,-1];d=x[:,-1]*g.wl[:,-1];tt=g.tail;B,C,JB,JC=tt.terms(y,True);D=tt.quartic(y)[0];j2=JB@np.asarray(d,float);j3=JC@np.asarray(d,float);j4=tt.quartic_action(y,d);E=tt.quintic(y)[0];j5=tt.quintic_action(y,d)
            series.extend(dict(Q=q,case=case,branch=name,**z) for z in series_probe(tt,y,d))
            for factor in [1.,.5,.25]:
                for ell in ([a.shell_length,a.shell_length+5] if factor==1 else [a.shell_length]):
                    cc,dd,info=tt.shell(y*factor,d*factor,ell);shell.append(dict(Q=q,case=case,branch=name,amplitude_factor=factor,explicit_correction_norm=float(np.linalg.norm(cc)),explicit_action_norm=float(np.linalg.norm(dd)),quintic_shell_cells=tt.nshell,quartic_error=float(np.linalg.norm(cc-factor**2*B-factor**3*C-factor**4*D)),quintic_error=float(np.linalg.norm(cc-factor**2*B-factor**3*C-factor**4*D-factor**5*E)),quartic_tangent_error=float(np.linalg.norm(dd-factor**2*j2-factor**3*j3-factor**4*j4)),quintic_tangent_error=float(np.linalg.norm(dd-factor**2*j2-factor**3*j3-factor**4*j4-factor**5*j5)),quintic_norm=float(np.linalg.norm(factor**5*E)),quintic_tangent_norm=float(np.linalg.norm(factor**5*j5)),**info))
            # Check value and directional derivative against a longer perturbative shell without a second dense Jacobian.
            tighter=RecursiveTail(tt.V,tt.t,tt.w,tt.h,a.cut*.01);D2=tighter.quintic(y)[0];eps=1e-4;ds=float(np.linalg.norm(y)/max(np.linalg.norm(d),ld('1e-300')));j4fd=(tighter.quintic(y+eps*ds*d)[0]-tighter.quintic(y-eps*ds*d)[0])/(2*eps*ds)
            rows[-1]['quintic_cut_relative']=float(np.linalg.norm(D2-E)/max(np.linalg.norm(E),1e-300));rows[-1]['quintic_directional_fd_relative']=float(np.linalg.norm(j4fd-j5)/max(np.linalg.norm(j5),1e-300))
            grid.extend(dict(Q=q,case=case,branch=name,**v) for v in grid_defect(g,r,l,x))
            if a.save_checkpoints:
                pth=out/'checkpoints';pth.mkdir(exist_ok=True);np.savez_compressed(pth/f'Q{q}_{case}_{name}.npz',rho=r,odd_mode=x,R=g.R,z=g.z,ghosts=g.ghosts,multiplier=l)
    return rows,hist,shell,[p],grid,series

def summary(df,sh,part):
    fits=[];rat=[];sf=[];local=[]
    for (q,name),d in df[df.case!='axial2'].groupby(['Q','branch']):
        for obs,flag in [('lambda_odd','sign_resolved'),('shift','shift_resolved')]:
            v=d[d[flag] & (d.tail_amplitude>0)].sort_values('L');n=len(v)
            if n<2:continue
            x=np.log(v.tail_amplitude.to_numpy());y=np.log(abs(v[obs].to_numpy()));p,c=np.polyfit(x,y,1);fits.append(dict(Q=q,branch=name,observable=obs,n_resolved=n,exponent=float(p),log_prefactor=float(c),log_rms=float(np.sqrt(np.mean((y-p*x-c)**2))),same_sign=len(set(np.sign(v[obs])))==1))
            for j in range(n-1):local.append(dict(Q=q,branch=name,observable=obs,L0=v.L.iloc[j],L1=v.L.iloc[j+1],exponent=(y[j+1]-y[j])/(x[j+1]-x[j])))
    for (q,case),d in df.groupby(['Q','case']):
        d=d.set_index('branch');t=d.loc['tangent_only'];f=d.loc['field_only'];c=d.loc['quintic_actual'];b=d.loc['quartic_actual'];ok=bool(t.shift_resolved and f.shift_resolved);pp=part[(part.Q==q)&(part.case==case)].iloc[0]
        rat.append(dict(Q=q,case=case,tangent_shift=t['shift'],field_shift=f['shift'],ratio=t['shift']/f['shift'] if ok and f['shift'] else np.nan,ratio_resolved=ok,nonadditivity=c['shift']-t['shift']-f['shift'],sextic_coefficient=b.lambda_odd/b.tail_amplitude**6 if b.sign_resolved else np.nan,septic_coefficient=c.lambda_odd/c.tail_amplitude**7 if c.sign_resolved else np.nan,charge_shift=d.loc['quintic_charge'].lambda_odd-c.lambda_odd if 'quintic_charge' in d.index else np.nan,charge_shift_resolved=bool(abs(d.loc['quintic_charge'].lambda_odd-c.lambda_odd)>10*(d.loc['quintic_charge'].res_odd+c.res_odd)) if 'quintic_charge' in d.index else False,direct_prediction_error=t['shift']-pp.direct_tangent,field_prediction_error=f['shift']-pp.fixed_map_field))
    for (q,c,b),d in sh.groupby(['Q','case','branch']):
        d=d.sort_values('shell_length').drop_duplicates('amplitude_factor',keep='first');x=np.log(d.amplitude_factor)
        for obs in ['quartic_error','quintic_error','quartic_tangent_error','quintic_tangent_error']:
            y=d[obs];base=d['explicit_action_norm' if 'tangent' in obs else 'explicit_correction_norm']; floor=1e-12*base;keep=(y>floor)&(y>0);p=np.polyfit(x[keep],np.log(y[keep]),1)[0] if keep.sum()>=2 else np.nan;sf.append(dict(Q=q,case=c,branch=b,observable=obs,n_above_cancellation_indicator=int(keep.sum()),exponent=float(p)))
    return dict(residual_scaling=pd.DataFrame(fits,columns=['Q','branch','observable','n_resolved','exponent','log_prefactor','log_rms','same_sign']),intervention_ratios=pd.DataFrame(rat),shell_scaling=pd.DataFrame(sf),adjacent_scaling=pd.DataFrame(local,columns=['Q','branch','observable','L0','L1','exponent']))

def partition_selftest():
    R=np.linspace(.2,6,12);z=(np.arange(20)+.5)*.2;b=v57.Grid(R,z,R[1]-R[0],.2,216);mu,V,_,_=v61.basis(b,.8,.53);g=make(b,mu,V,.8,4,1e-10)
    r=g.normalize((.03+np.exp(-((R[:,None]-3)**2+z[None,:]**2))).astype(ld));x=g.normalize((z[None,:]*r).astype(ld));p=partition(g,r,ld('.8'),x)
    assert p['adjoint_closure']<1e-10*max(abs(p['fixed_map_field']),1e-30)
    assert p['euler_closure']<1e-10*max(abs(p['direct_tangent']),1e-30)
    assert p['linear_response_residual']<1e-9*max(p['response_norm'],1e-30)
    print('V65 PARTITION AND ADJOINT TEST PASS',dict(adjoint_closure=p['adjoint_closure'],euler_closure=p['euler_closure'],linear_residual=p['linear_response_residual']),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for v in range(58,65):p.add_argument('--parent' if v==58 else f'--parent-v{v}',default=f'population_geometry_v{v}')
    p.add_argument('--out-dir',default='population_geometry_v65');p.add_argument('--q',type=int,nargs='+',choices=[216,1269],default=[216,1269]);p.add_argument('--cases',nargs='+',choices=CASES,default=CASES);p.add_argument('--tol',type=float,default=2e-16);p.add_argument('--max-newton',type=int,default=15);p.add_argument('--shell-length',type=float,default=25.);p.add_argument('--cut',type=float,default=1e-9);p.add_argument('--save-checkpoints',action='store_true');p.add_argument('--skip-charge',action='store_true');p.add_argument('--self-test',action='store_true');a=p.parse_args();selftest();partition_selftest()
    if a.self_test:return
    assert (ROOT/'csv_dictionary.json').is_file();assert np.finfo(ld).nmant>np.finfo(float).nmant;assert a.shell_length>=15 and 0<a.cut<=1e-7
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    parent=v59.Parent(a.parent);parent.authenticate();v60.authenticate59(a.parent_v59);v61.auth60(a.parent_v60);v62.auth61(a.parent_v61);v63.auth62(a.parent_v62);v64.auth63(a.parent_v63);ref=auth64(a.parent_v64);table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')))
    data={name:[] for name in ['boundary_scan','relaxation','explicit_shell','homogeneous_partition','grid_defect','coefficient_series']}
    for q in a.q:
        for case in a.cases:
            for name,r in zip(data,scan(parent,table,ref,q,case,a,out)):data[name]+=r
            for name,r in data.items():pd.DataFrame(r).to_csv(out/(name+'.csv'),index=False)
    dfs={name:pd.DataFrame(r) for name,r in data.items()};df=dfs['boundary_scan'];sh=dfs['explicit_shell'];stats=summary(df,sh,dfs['homogeneous_partition']);dfs.update(stats)
    for name,d in stats.items():d.to_csv(out/(name+'.csv'),index=False)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    fig,ax=plt.subplots(len(a.q),2,figsize=(12,4*len(a.q)),squeeze=False,layout='constrained')
    for i,q in enumerate(a.q):
        for name,d in df[(df.Q==q)&(df.case!='axial2')].groupby('branch'):
            d=d.sort_values('L');v=d[d.sign_resolved];u=d[~d.sign_resolved];ax[i,0].plot(v.L,abs(v.lambda_odd),'o-',label=name);ax[i,0].scatter(u.L,10*u.res_odd,marker='v',facecolors='none',edgecolors='gray')
        ax[i,0].set_yscale('log');ax[i,0].set_title(f'Q{q}: resolved odd Ritz magnitude');ax[i,0].set_xlabel('Axial half-domain face');ax[i,0].set_ylabel('Magnitude');ax[i,0].legend();ax[i,0].grid(alpha=.25)
        d=stats['intervention_ratios'];d=d[(d.Q==q)&(d.case!='axial2')].merge(df[df.branch=='quartic_actual'][['Q','case','L']],on=['Q','case']).sort_values('L');ax[i,1].plot(d.L,d.ratio,'o-',label='Finite intervention');ax[i,1].axhline(5,ls='--',color='gray',label='Hypothesis 5:1');ax[i,1].set_xlabel('Axial half-domain face');ax[i,1].set_ylabel('Tangent / field shift');ax[i,1].legend();ax[i,1].grid(alpha=.25)
    fig.savefig(out/'boundary_intervention.png',dpi=150);plt.close(fig)
    limits=['Quintic Taylor approximation of discrete stable manifold, not exact nonlinear transparency. Finite shell, full radial basis; directional cutoff checked by finite differences. Coefficients through order 8 are finite-series diagnostics, not a proof of convergence.','Exterior charge branch iterates internal norm against nonlinear exterior norm; static odd operator uses interior metric, not global dynamical spectrum.','Tangent-only and field-only are deliberately inconsistent counterfactuals. Fixed-map infinitesimal response holds matching multiplier of exterior fixed, while interior multiplier enforces charge; compare but do not identify with fully rematched finite response. Euler decomposition is exact algebra at fixed trace, not a proof of 5:1.','Grid defect uses centered discrete translation proxies with outer cells masked; does not identify a lattice pinning eigenvalue. Axial refinement only, radial resolution unchanged.','Mixed precision; 10× Ritz residual is a resolution indicator, not continuum or equilibrium error certificate. Near-zero signs and shifts unresolved by this convention.','New close90, close60, close40 geometries cropped from v58 seed and re-equilibrated. Shell tangent scales both trace and direction; sixth-order error may hit roundoff at small amplitude.']
    rep=dict(classification=CLASS,arguments=vars(a),parent_v58=v59.PARENT,parent_v59=v60.MAN59,parent_v60=v61.MAN60,parent_v61=v62.MAN61,parent_v62=v63.MAN62,parent_v63=v64.MAN63,parent_v64=MAN64,rows=len(df),shell_rows=len(sh),max_cross_error=float(df.cross_error.max()),environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,longdouble_mantissa=int(np.finfo(ld).nmant)),limitations=limits)
    (out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n');(out/'scientific_summary.json').write_text(json.dumps(dict(rep,**{n:v60.records(d) for n,d in dfs.items() if n!='relaxation'}),indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# V65 results\n\n'+df[['Q','case','branch','lambda_odd','res_odd','shift','cross_quartic','cross_quintic','cross_error']].to_string(index=False)+'\n\n'+ '\n\n'.join('## '+n+'\n'+d.to_string(index=False) for n,d in stats.items())+'\n\n## Homogeneous partition\n'+dfs['homogeneous_partition'].to_string(index=False)+'\n\n## Finite coefficient sequence (see coefficient_series.csv for every trace and scale)\n'+'Successive norms are diagnostic only; no convergence radius is inferred.\n'+'\n\n## Limitations\n'+'\n'.join('- '+s for s in limits)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V65 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
