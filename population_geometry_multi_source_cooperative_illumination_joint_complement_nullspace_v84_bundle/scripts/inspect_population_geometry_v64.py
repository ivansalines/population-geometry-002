#!/usr/bin/env python3
"""Quartic discrete stable-tail correction, homogeneous partition and grid-defect audit."""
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
ld=np.longdouble
ROOT=Path(__file__).resolve().parents[1]
MAN63='565b85c18dda26b9c1a0ed8b87399b25e9bd8be03efbcbca03778c60e4594184'
CLASS='FINITE_DOMAIN_QUARTIC_STABLE_TAIL_AND_HOMOGENEOUS_PARTITION_DIAGNOSTIC_ONLY'
CASES=['close75','close50','close25','base','add25_N','axial2']
sha=lambda b:hashlib.sha256(b).hexdigest()

def auth63(p):
    p=Path(p);z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v63/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==MAN63,'Unexpected v63 output manifest'
        for l in m.decode().splitlines():
            h,n=l.split('  ',1);assert sha(read(n))==h,n
        print('V64 V63 AUTHENTICATED',len(m.splitlines()),flush=True)
        return pd.read_csv(io.BytesIO(read('boundary_scan.csv')))
    finally:
        if z:z.close()

class QuarticTail(v63.CubicTail):
    """H u4 = h² [(2u1u3+u2²)/w - 1.5u1²u2/w²].
    H symmetric. J4 uses the adjoint elimination of D3, with D2=H^-1 h² diag(2u1/w) P.
    J4=h² sum(P' D P + P' E D2 + D2' E P + D2' A D2).
    D=diag(2u3/w-3u1u2/w²), E=diag(2u2/w-1.5u1²/w²), A=diag(2u1/w).
    Full radial basis; shell truncation explicitly checked. D2 stored in modal coordinates.
    """
    def __init__(self,V,t,w,h,cut=1e-8):
        super().__init__(V,t,w,h,cut);self.qkey=None;self.qcache=None
    def quartic(self,x,jac=False):
        x=np.asarray(x,float)
        if self.qkey is not None and np.array_equal(x,self.qkey) and (not jac or self.qcache[1] is not None):return self.qcache
        V,w,h=self.V,self.w[:,None],self.h
        u=V@((V.T@x)[:,None]*self.p)
        v=self.solve(h*h*u*u/w)
        s=self.solve(h*h*(2*u*v/w-.5*u**3/w**2))
        f=(2*u*s+v*v)/w-1.5*u*u*v/w**2
        D4=h*h*(V@np.sum(self.p*(V.T@f),axis=1));J4=None
        if jac:
            # Store a single block sequence. Forward/back solve in eigenbasis of H.
            # Shape (shell, radial output mode, radial input mode); avoid 4D tensors.
            M=self.nshell;n=len(self.w);Y=np.empty((M,n,n))
            for m in range(M):
                P=V*self.p[:,m][None,:]
                rhs=h*h*(V.T@((2*u[:,m]/self.w)[:,None]*P))
                if m:rhs+=Y[m-1]
                Y[m]=self.inv[:,m,None]*rhs
            for m in range(M-2,-1,-1):Y[m]+=self.inv[:,m,None]*Y[m+1]
            K=np.zeros((n,n));anti=0.
            for m in range(M):
                P=V*self.p[:,m][None,:];D2=V@Y[m]
                D=2*s[:,m]/self.w-3*u[:,m]*v[:,m]/self.w**2
                E=2*v[:,m]/self.w-1.5*u[:,m]**2/self.w**2
                A=2*u[:,m]/self.w
                cross=P.T@(E[:,None]*D2)
                K+=h*h*(P.T@(D[:,None]*P)+cross+cross.T+D2.T@(A[:,None]*D2))
            del Y
            J4=V@K@V.T;anti=np.linalg.norm(J4-J4.T)/max(np.linalg.norm(J4),1e-300)
            assert anti<1e-10,anti;J4=(J4+J4.T)/2
        self.qkey=x.copy();self.qcache=(D4,J4);return self.qcache


    def quartic_action(self,x,d):
        """Independent analytic directional differentiation, no dense Jacobian storage."""
        V,w,h=self.V,self.w[:,None],self.h
        u=V@((V.T@np.asarray(x,float))[:,None]*self.p)
        a=V@((V.T@np.asarray(d,float))[:,None]*self.p)
        v=self.solve(h*h*u*u/w);b=self.solve(2*h*h*u*a/w)
        s=self.solve(h*h*(2*u*v/w-.5*u**3/w**2))
        c=self.solve(h*h*(2*(a*v+u*b)/w-1.5*u*u*a/w**2))
        df=2*(a*s+u*c+v*b)/w-1.5*(2*u*a*v+u*u*b)/w**2
        return h*h*(V@np.sum(self.p*(V.T@df),axis=1))

class Boundary(v63.Boundary):
    def __init__(self,b,V,t,order,cut):
        super().__init__(b,V,t,True,cut);self.order=order;self.tail=QuarticTail(V,t,self.wl[:,-1],self.dz,cut)
    def boundary(self,r,jac=False):
        x=r[:,-1]*self.wl[:,-1];B,C,JB,JC=self.tail.terms(x,jac)
        if self.order==3:return (B+C,JB+JC) if jac else B+C
        D,JD=self.tail.quartic(x,jac);return (B+C+D,JB+JC+JD) if jac else B+C+D
    def energy(self,r):
        x=r[:,-1]*self.wl[:,-1];B,C,_,_=self.tail.terms(x);D=self.tail.quartic(x)[0] if self.order==4 else np.zeros_like(B)
        return v57.Grid.energy(self,r)+float(np.dot(x,B.astype(ld)/6+C.astype(ld)/4+ld('.3')*D.astype(ld))/ld(self.dz)**2)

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

def selftest():
    rng=np.random.default_rng(64);R=np.linspace(.2,6,12);z=(np.arange(20)+.5)*.2;b=v57.Grid(R,z,R[1]-R[0],.2,216);mu,V,_,_=v61.basis(b,.8,.53);g=make(b,mu,V,.8,4,1e-10)
    x=rng.normal(size=len(R))*.0008;d=rng.normal(size=len(R))*.0008;B,C,JB,JC=g.tail.terms(x,True);D,J=g.tail.quartic(x,True);eps=1e-4
    fd=(g.tail.quartic(x+eps*d)[0]-g.tail.quartic(x-eps*d)[0])/(2*eps);err=np.linalg.norm(fd-J@d)/np.linalg.norm(J@d);eu=np.linalg.norm(J@x-4*D)/np.linalg.norm(D);assert err<1e-6 and eu<1e-10,(err,eu)
    action_err=np.linalg.norm(g.tail.quartic_action(x,d)-J@d)/np.linalg.norm(J@d);assert action_err<1e-10,action_err
    es=[];ts=[]
    for a in [1.,.5,.25]:
        c,dc,_=g.tail.shell(a*x,a*d,40);es.append(np.linalg.norm(c-a*a*B-a**3*C-a**4*D));ts.append(np.linalg.norm(dc-a*a*(JB@d)-a**3*(JC@d)-a**4*(J@d)))
    ratios=[es[i]/es[i+1] for i in range(2)];tr=[ts[i]/ts[i+1] for i in range(2)];assert all(25<v<39 for v in ratios+tr),(ratios,tr)
    r=np.abs(rng.normal(size=b.shape)).astype(ld)*.001;v=rng.normal(size=b.shape).astype(ld);_,J=g.boundary(r,True)
    op=g.tangent_lap(r,v,True,J)+(ld('.8')-1-16/g.R.astype(ld)[:,None]**2+2*r-ld(1.5)*r*r)*v
    assert np.linalg.norm(g.pack(op)-g.matrix(r,ld('.8'),'odd',True,J)@g.pack(v))<1e-10
    print('V64 SELF TEST PASS',dict(fd=err,euler=eu,action_error=action_err,field_ratios=ratios,tangent_ratios=tr),flush=True)

def cross(g0,r0,l0,x0,e0,n0,g,r,l,x,e,n):
    if g.ip(x0,x)<0:x=-x
    ov=g.ip(x0,x);assert ov>.95
    a=g.V.T@(g.wl[:,-1]*x0[:,-1]);b=g.V.T@(g.wl[:,-1]*x[:,-1]);linear=np.sum((g.ghosts-g0.ghosts)*a*b,dtype=ld)/(ld(g.dz)**2*ov)
    xx=x[:,-1]*g.wl[:,-1];yy=x0[:,-1]*g.wl[:,-1];_,_,J0,K0=g0.tail.terms(r0[:,-1]*g0.wl[:,-1],True)
    face=r[:,-1]*g.wl[:,-1];_,_,JB,JC=g.tail.terms(face,True);JD=g.tail.quartic(face,True)[1] if g.order==4 else np.zeros_like(JB)
    f=lambda J:np.dot(yy,J.astype(ld)@xx)/(ld(g.dz)**2*ov)
    qb=f(JB-J0);cb=f(JC-K0);db=f(JD);m=l-l0;p=g.ip(x0,(r-r0)*(2-ld(1.5)*(r+r0))*x)/ov;err=abs(e-e0-linear-qb-cb-db-m-p);bound=(n+n0)/ov
    assert err<=bound+ld(2e-18),(err,bound)
    return dict(cross_linear=float(linear),cross_quadratic=float(qb),cross_cubic=float(cb),cross_quartic=float(db),cross_multiplier=float(m),cross_potential=float(p),cross_error=float(err),cross_bound=float(bound),overlap=float(ov))

def partition(g,r,l,x):
    # First variation at fixed matching multiplier in the exterior map. Interior multiplier remains constrained.
    y=r[:,-1]*g.wl[:,-1];d=x[:,-1]*g.wl[:,-1];D=g.tail.quartic(y)[0];dz=ld(g.dz);w=g.wl[:,-1]
    # Exact decomposition of J4 d using projection of d onto y. No assumption d parallel to y.
    a=np.dot(y,d)/np.dot(y,y);perp=d-a*y
    direct=np.dot(d,g.tail.quartic_action(y,d).astype(ld))/dz**2;parallel=4*a*np.dot(d,D.astype(ld))/dz**2;mis=np.dot(d,g.tail.quartic_action(y,perp).astype(ld))/dz**2
    force=np.zeros_like(r);force[:,-1]=D/(w*dz**2)
    u=g.pack(r);lu=splu(g.matrix(r,l,'even'));sol=lu.solve(np.column_stack((-g.pack(force),u)));del lu
    p,b=sol.T;dl=ld(np.dot(u,p)/np.dot(u,b));dr=g.unpack(p-float(dl)*b).astype(ld)
    # Sign: J dr + dl*r + force=0, so dr=p-dl*b.
    dy=dr[:,-1]*w;scale=float(np.linalg.norm(y)/max(np.linalg.norm(dy),ld('1e-300')));eps=1e-4
    # Directional derivative of lower order tangent; rescale very small response to avoid subtractive loss.
    _,_,jp,kp=g.tail.terms(y+eps*scale*dy,True);_,_,jm,km=g.tail.terms(y-eps*scale*dy,True)
    dj=((jp+kp)-(jm+km))/(2*eps*scale)
    bt=np.dot(d,dj.astype(ld)@d)/dz**2;pot=g.ip(x,(2-3*r)*dr*x);field=dl+pot+bt
    # This is fixed-exterior-multiplier linear response, not the full actual-matching continuation.
    # Discrete adjoint identity motivated by J rho_zz = -f''(rho) rho_z².
    # Use the actual cubic ghost for the second axial derivative; no continuous symmetry assumed.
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
    g0,r0,F0,l0,h0,mm0,_=eq(b,mu,V,rn,float(row.multiplier),3,a);x0,e0,n0=v62.odd(g0,r0,l0,xn)
    old=ref[(ref.Q==q)&(ref.case==case)&(ref.branch=='cubic_actual')];replay=np.nan
    if len(old):
        old=old.iloc[0];replay=abs(float(e0)-old.lambda_odd);assert replay<10*(n0+old.res_odd)+1e-18,('v63 replay',q,case,replay)
    p=partition(g0,r0,l0,x0);p.update(Q=q,case=case)
    print(f'Q{q} {case} baseline {e0:.9e} direct/field (fixed map) {p["fixed_map_ratio"]:.8g}',flush=True)
    g4,r4,F4,l4,h4,mm4,_=eq(b,mu,V,r0,l0,4,a)
    gt=make(b,mu,V,l0,4,a.cut);gf=make(b,mu,V,l4,3,a.cut)
    configs=[('cubic_actual',g0,r0,F0,l0,x0,e0,n0,mm0,0.),('tangent_only',gt,r0,F0,l0,None,None,None,mm0,0.),('field_only',gf,r4,F4,l4,None,None,None,mm4,0.),('quartic_actual',g4,r4,F4,l4,None,None,None,mm4,0.)]
    hist=[dict(Q=q,case=case,branch=name,**v) for name,hh in [('cubic_actual',h0),('quartic_actual',h4)] for v in hh]
    if not a.skip_charge:
        ge,re,Fe,le,he,mme,ext=eq(b,mu,V,r4,l4,4,a,True);configs.append(('quartic_charge',ge,re,Fe,le,None,None,None,mme,ext));hist.extend(dict(Q=q,case=case,branch='quartic_charge',**v) for v in he)
    rows=[];shell=[];grid=[]
    for name,g,r,F,l,x,e,n,mm,ext in configs:
        if x is None:x,e,n=v62.odd(g,r,l,x0)
        c=cross(g0,r0,l0,x0,e0,n0,g,r,l,x,e,n)
        dist=g.z[-1]+g.dz/2-g.z;take=(dist>=1)&(dist<=5);w=np.sqrt(4*ld(np.pi)*g.R.astype(ld)*ld(g.dr)/q);profile=V[:,0]@(w[:,None]*r[:,take]);ka=2*np.arcsinh(g.dz*np.sqrt(mu[0]-float(l))/2)/g.dz;ba=np.exp(ka*dist[take]);A=float(np.dot(ba,profile)/np.dot(ba,ba));shift=float(e-e0)
        rows.append(dict(Q=q,case=case,branch=name,L=float(g.z[-1]+g.dz/2),dz=g.dz,tail_amplitude=A,lambda_odd=float(e),res_odd=n,sign_resolved=bool(abs(e)>10*n),shift=shift,shift_resolved=bool(abs(shift)>10*(n+n0)),cubic_lambda=float(e0),cubic_residual=n0,v63_replay_error=replay,multiplier=float(l),map_mismatch=mm,force_equilibrium=g.norm(F),interior_charge=float(g.ip(r,r)),exterior_charge_used=ext,total_charge_error=float(abs(g.ip(r,r)+ld(ext)-1)),field_distance=g.norm(r-r0),**c))
        print(f'Q{q} {case} {name}: lambda={e:.9e} residual={n:.2e} shift={shift:.3e} exterior_charge={ext:.3e}',flush=True)
        if name in ('cubic_actual','quartic_actual'):
            y=r[:,-1]*g.wl[:,-1];d=x[:,-1]*g.wl[:,-1];tt=g.tail;B,C,JB,JC=tt.terms(y,True);D=tt.quartic(y)[0];j2=JB@np.asarray(d,float);j3=JC@np.asarray(d,float);j4=tt.quartic_action(y,d)
            for factor in [1.,.5,.25]:
                for ell in ([a.shell_length,a.shell_length+5] if factor==1 else [a.shell_length]):
                    cc,dd,info=tt.shell(y*factor,d*factor,ell);shell.append(dict(Q=q,case=case,branch=name,amplitude_factor=factor,quartic_shell_cells=tt.nshell,cubic_error=float(np.linalg.norm(cc-factor**2*B-factor**3*C)),quartic_error=float(np.linalg.norm(cc-factor**2*B-factor**3*C-factor**4*D)),cubic_tangent_error=float(np.linalg.norm(dd-factor**2*j2-factor**3*j3)),quartic_tangent_error=float(np.linalg.norm(dd-factor**2*j2-factor**3*j3-factor**4*j4)),quartic_norm=float(np.linalg.norm(factor**4*D)),quartic_tangent_norm=float(np.linalg.norm(factor**4*j4)),**info))
            # Check value and directional derivative against a longer perturbative shell without a second dense Jacobian.
            tighter=QuarticTail(tt.V,tt.t,tt.w,tt.h,a.cut*.01);D2=tighter.quartic(y)[0];eps=1e-4;ds=float(np.linalg.norm(y)/max(np.linalg.norm(d),ld('1e-300')));j4fd=(tighter.quartic(y+eps*ds*d)[0]-tighter.quartic(y-eps*ds*d)[0])/(2*eps*ds)
            rows[-1]['quartic_cut_relative']=float(np.linalg.norm(D2-D)/max(np.linalg.norm(D),1e-300));rows[-1]['quartic_directional_fd_relative']=float(np.linalg.norm(j4fd-j4)/max(np.linalg.norm(j4),1e-300))
            grid.extend(dict(Q=q,case=case,branch=name,**v) for v in grid_defect(g,r,l,x))
            if a.save_checkpoints:
                pth=out/'checkpoints';pth.mkdir(exist_ok=True);np.savez_compressed(pth/f'Q{q}_{case}_{name}.npz',rho=r,odd_mode=x,R=g.R,z=g.z,ghosts=g.ghosts,multiplier=l)
    return rows,hist,shell,[p],grid

def summary(df,sh,part):
    fits=[];rat=[];sf=[];local=[]
    for (q,name),d in df[df.case!='axial2'].groupby(['Q','branch']):
        for obs,flag in [('lambda_odd','sign_resolved'),('shift','shift_resolved')]:
            v=d[d[flag] & (d.tail_amplitude>0)].sort_values('L');n=len(v)
            if n<2:continue
            x=np.log(v.tail_amplitude.to_numpy());y=np.log(abs(v[obs].to_numpy()));p,c=np.polyfit(x,y,1);fits.append(dict(Q=q,branch=name,observable=obs,n_resolved=n,exponent=float(p),log_prefactor=float(c),log_rms=float(np.sqrt(np.mean((y-p*x-c)**2))),same_sign=len(set(np.sign(v[obs])))==1))
            for j in range(n-1):local.append(dict(Q=q,branch=name,observable=obs,L0=v.L.iloc[j],L1=v.L.iloc[j+1],exponent=(y[j+1]-y[j])/(x[j+1]-x[j])))
    for (q,case),d in df.groupby(['Q','case']):
        d=d.set_index('branch');t=d.loc['tangent_only'];f=d.loc['field_only'];c=d.loc['quartic_actual'];b=d.loc['cubic_actual'];ok=bool(t.shift_resolved and f.shift_resolved);pp=part[(part.Q==q)&(part.case==case)].iloc[0]
        rat.append(dict(Q=q,case=case,tangent_shift=t['shift'],field_shift=f['shift'],ratio=t['shift']/f['shift'] if ok and f['shift'] else np.nan,ratio_resolved=ok,nonadditivity=c['shift']-t['shift']-f['shift'],quintic_coefficient=b.lambda_odd/b.tail_amplitude**5 if b.sign_resolved else np.nan,sextic_coefficient=c.lambda_odd/c.tail_amplitude**6 if c.sign_resolved else np.nan,charge_shift=d.loc['quartic_charge'].lambda_odd-c.lambda_odd if 'quartic_charge' in d.index else np.nan,charge_shift_resolved=bool(abs(d.loc['quartic_charge'].lambda_odd-c.lambda_odd)>10*(d.loc['quartic_charge'].res_odd+c.res_odd)) if 'quartic_charge' in d.index else False,direct_prediction_error=t['shift']-pp.direct_tangent,field_prediction_error=f['shift']-pp.fixed_map_field))
    for (q,c,b),d in sh.groupby(['Q','case','branch']):
        d=d.sort_values('shell_length').drop_duplicates('amplitude_factor',keep='first');x=np.log(d.amplitude_factor)
        for obs in ['cubic_error','quartic_error','cubic_tangent_error','quartic_tangent_error']:
            y=d[obs];p=np.polyfit(x,np.log(y),1)[0] if np.all(y>0) else np.nan;sf.append(dict(Q=q,case=c,branch=b,observable=obs,exponent=float(p)))
    return dict(residual_scaling=pd.DataFrame(fits,columns=['Q','branch','observable','n_resolved','exponent','log_prefactor','log_rms','same_sign']),intervention_ratios=pd.DataFrame(rat),shell_scaling=pd.DataFrame(sf),adjacent_scaling=pd.DataFrame(local,columns=['Q','branch','observable','L0','L1','exponent']))

def partition_selftest():
    R=np.linspace(.2,6,12);z=(np.arange(20)+.5)*.2;b=v57.Grid(R,z,R[1]-R[0],.2,216);mu,V,_,_=v61.basis(b,.8,.53);g=make(b,mu,V,.8,3,1e-10)
    r=g.normalize((.03+np.exp(-((R[:,None]-3)**2+z[None,:]**2))).astype(ld));x=g.normalize((z[None,:]*r).astype(ld));p=partition(g,r,ld('.8'),x)
    assert p['adjoint_closure']<1e-10*max(abs(p['fixed_map_field']),1e-30)
    assert p['euler_closure']<1e-10*max(abs(p['direct_tangent']),1e-30)
    assert p['linear_response_residual']<1e-9*max(p['response_norm'],1e-30)
    print('V64 PARTITION AND ADJOINT TEST PASS',dict(adjoint_closure=p['adjoint_closure'],euler_closure=p['euler_closure'],linear_residual=p['linear_response_residual']),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for v in range(58,64):p.add_argument('--parent' if v==58 else f'--parent-v{v}',default=f'population_geometry_v{v}')
    p.add_argument('--out-dir',default='population_geometry_v64');p.add_argument('--q',type=int,nargs='+',choices=[216,1269],default=[216,1269]);p.add_argument('--cases',nargs='+',choices=CASES,default=CASES);p.add_argument('--tol',type=float,default=2e-16);p.add_argument('--max-newton',type=int,default=15);p.add_argument('--shell-length',type=float,default=25.);p.add_argument('--cut',type=float,default=1e-9);p.add_argument('--save-checkpoints',action='store_true');p.add_argument('--skip-charge',action='store_true');p.add_argument('--self-test',action='store_true');a=p.parse_args();selftest();partition_selftest()
    if a.self_test:return
    assert (ROOT/'csv_dictionary.json').is_file();assert np.finfo(ld).nmant>np.finfo(float).nmant;assert a.shell_length>=15 and 0<a.cut<=1e-7
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    parent=v59.Parent(a.parent);parent.authenticate();v60.authenticate59(a.parent_v59);v61.auth60(a.parent_v60);v62.auth61(a.parent_v61);v63.auth62(a.parent_v62);ref=auth63(a.parent_v63);table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')))
    data={name:[] for name in ['boundary_scan','relaxation','explicit_shell','homogeneous_partition','grid_defect']}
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
        d=stats['intervention_ratios'];d=d[(d.Q==q)&(d.case!='axial2')].merge(df[df.branch=='cubic_actual'][['Q','case','L']],on=['Q','case']).sort_values('L');ax[i,1].plot(d.L,d.ratio,'o-',label='Finite intervention');ax[i,1].axhline(4,ls='--',color='gray',label='Hypothesis 4:1');ax[i,1].set_xlabel('Axial half-domain face');ax[i,1].set_ylabel('Tangent / field shift');ax[i,1].legend();ax[i,1].grid(alpha=.25)
    fig.savefig(out/'boundary_intervention.png',dpi=150);plt.close(fig)
    limits=['Quartic Taylor approximation of discrete stable manifold, not exact nonlinear transparency. Finite shell, full radial basis; directional cutoff checked by finite differences.','Exterior charge branch iterates internal norm against nonlinear exterior norm; static odd operator uses interior metric, not global dynamical spectrum.','Tangent-only and field-only are deliberately inconsistent counterfactuals. Fixed-map infinitesimal response holds matching multiplier of exterior fixed, while interior multiplier enforces charge; compare but do not identify with fully rematched finite response. Euler decomposition is exact algebra at fixed trace, not a proof of 4:1.','Grid defect uses centered discrete translation proxies with outer cells masked; does not identify a lattice pinning eigenvalue. Axial refinement only, radial resolution unchanged.','Mixed precision; 10× Ritz residual is a resolution indicator, not continuum or equilibrium error certificate. Near-zero signs and shifts unresolved by this convention.','New close75 geometry cropped from v58 seed and re-equilibrated. Shell tangent scales both trace and direction; fifth-order error may hit roundoff at small amplitude.']
    rep=dict(classification=CLASS,arguments=vars(a),parent_v58=v59.PARENT,parent_v59=v60.MAN59,parent_v60=v61.MAN60,parent_v61=v62.MAN61,parent_v62=v63.MAN62,parent_v63=MAN63,rows=len(df),shell_rows=len(sh),max_cross_error=float(df.cross_error.max()),environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,longdouble_mantissa=int(np.finfo(ld).nmant)),limitations=limits)
    (out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n');(out/'scientific_summary.json').write_text(json.dumps(dict(rep,**{n:v60.records(d) for n,d in dfs.items() if n!='relaxation'}),indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# V64 results\n\n'+df[['Q','case','branch','lambda_odd','res_odd','shift','cross_quartic','cross_error']].to_string(index=False)+'\n\n'+ '\n\n'.join('## '+n+'\n'+d.to_string(index=False) for n,d in stats.items())+'\n\n## Homogeneous partition\n'+dfs['homogeneous_partition'].to_string(index=False)+'\n\n## Limitations\n'+'\n'.join('- '+s for s in limits)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V64 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
