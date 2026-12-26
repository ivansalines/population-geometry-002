#!/usr/bin/env python3
"""V57: independent axial boundary, mesh and stationary-branch discrimination.
Half-grid parity reduction; original radial flux, charge quadrature and potential.
All times are numerical relaxation times. No continuum or stability certificate.
"""
import argparse, hashlib, io, json, math, platform, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy import sparse
from scipy.sparse.linalg import eigsh, splu, LinearOperator
from scipy.interpolate import CubicSpline
from scipy.optimize import linear_sum_assignment
import inspect_population_geometry_v54 as v54
ROOT=Path(__file__).resolve().parents[1]
MAN56={216:'3337e7b06ee07307af0f1d09ea527554e4676837874dbe8032412a498b36bb42',1269:'4b56f5811aba7bc9ccac027e90bc82cdaa37596685697cd86d8732e98af1d6de'}
MAN55={216:'64d60d5c43b98578a631bc4ee9338eac3f3cba0ae2c0a694156667e209f2d915',1269:'748818c4a93aaad2f2e296b56d5d279412309b5b4048658b01ff4ec0f77a836c'}
CLASS='FINITE_DOMAIN_DISCRETE_SYMMETRY_AND_CONTROLLED_MODAL_PROBE_DIAGNOSTIC_ONLY'
CASES={'base':(0,1,'N',1),'extend10':(100,1,'N',1),'extend20':(200,1,'N',1),'axial2':(0,2,'N',1),'extend10_axial2':(100,2,'N',1),'dirichlet':(0,1,'D',1),'extend10_dirichlet':(100,1,'D',1),'radial2':(0,1,'N',2)}
DEFAULT=list(CASES)[:-1]

def sha(x):return hashlib.sha256(x).hexdigest()
def dump(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def load(q):
    with zipfile.ZipFile(ROOT/'inputs/parent_v56_sendback.zip') as z:
        b=f'population_geometry_v56/W4_Q{q}/'; n,h=v54.manifest(z,b+'output_sha256.txt');assert n==15 and h==MAN56[q]
        rep=json.loads(z.read(b+'run_report.json'));assert rep['classification']=='FINITE_HORIZON_MODAL_HANDOVER_AND_LOCAL_TRANSLATION_QUOTIENT_DIAGNOSTIC_ONLY' and not rep['diagnostics_only']
        with np.load(io.BytesIO(z.read(b+'terminal_fields.npz'))) as f:r=f['even_extended_h0.05'].copy()
    with zipfile.ZipFile(ROOT/'inputs/reference_v55_sendback.zip') as z:
        b=f'population_geometry_v55/W4_Q{q}/'; n,h=v54.manifest(z,b+'output_sha256.txt');assert n==15 and h==MAN55[q] and rep['parent_manifest_sha256']==h
        with np.load(io.BytesIO(z.read(b+'tangent_modes.npz'))) as f:
            U=f['weighted_vectors'][:,rep['pair']]; e=f['eigenvalues'][rep['pair']];w=f['weight']
    assert r.shape==(400,400) and np.isfinite(r).all() and np.max(abs(r-r[:,::-1]))<1e-15
    assert np.max(abs(U.T@U-np.eye(2)))<1e-8
    modes=U.reshape(400,400,2)/w[:,:,None]
    return r,modes,e,rep

class Grid:
    def __init__(self,R,z,dr,dz,q,bc='N'):
        self.R=np.asarray(R,float);self.z=np.asarray(z,float);self.dr=dr;self.dz=dz;self.q=q;self.bc=bc
        self.shape=(len(R),len(z));self.N=np.prod(self.shape);self.w=np.sqrt(4*np.pi*self.R[:,None]*dr*dz/q)*np.ones(self.shape)
        self.wl=np.sqrt(np.longdouble(4*np.pi)*self.R.astype(np.longdouble)[:,None]*np.longdouble(dr)*np.longdouble(dz)/q)*np.ones(self.shape,dtype=np.longdouble)
        self.pot=1+16/self.R[:,None]**2
        half=(self.R[1:]+self.R[:-1])/2; diag=np.zeros(len(R));diag[:-1]-=half/self.R[:-1]/dr**2;diag[1:]-=half/self.R[1:]/dr**2
        off=half/np.sqrt(self.R[:-1]*self.R[1:])/dr**2
        self.rad=sparse.diags([off,diag,off],[-1,0,1],format='csc')
        self.L={par:sparse.kronsum(self.axmat(par),self.rad,format='csc') for par in ('even','odd')}
    def axmat(self,par):
        n=len(self.z);d=np.full(n,-2/self.dz**2);d[0]=(-1 if par=='even' else -3)/self.dz**2;d[-1]=(-1 if self.bc=='N' else -3)/self.dz**2;o=np.full(n-1,1/self.dz**2)
        return sparse.diags([o,d,o],[-1,0,1],format='csc')
    def pack(self,r):return (r*self.w).ravel().astype(float)
    def unpack(self,x):return x.reshape(self.shape)/self.w
    def ip(self,a,b):return np.sum(a*b*self.wl**2,dtype=np.longdouble)
    def norm(self,r):return float(np.sqrt(max(self.ip(r,r),0)))
    def normalize(self,r):return r/np.sqrt(self.ip(r,r))
    def lap(self,r,par='even'):
        R=self.R.astype(np.longdouble);half=(R[1:]+R[:-1])/2;dr=np.longdouble(self.dr);dz=np.longdouble(self.dz)
        f=np.zeros((len(R)+1,len(self.z)),dtype=r.dtype);f[1:-1]=half[:,None]*(r[1:]-r[:-1])/dr
        a=np.zeros((len(R),len(self.z)+1),dtype=r.dtype);a[:,1:-1]=(r[:,1:]-r[:,:-1])/dz
        if par=='odd':a[:,0]=2*r[:,0]/dz
        if self.bc=='D':a[:,-1]=-2*r[:,-1]/dz
        return (f[1:]-f[:-1])/(R[:,None]*dr)+(a[:,1:]-a[:,:-1])/dz
    def force_raw(self,r):
        g=self.lap(r)-(1+16/self.R.astype(np.longdouble)[:,None]**2)*r+r*r-np.longdouble(.5)*r**3
        lam=-self.ip(r,g)/self.ip(r,r);return g+lam*r,lam
    def force(self,r):
        F,lam=self.force_raw(r);return F,float(lam)
    def matrix(self,r,lam,par):return (self.L[par]+sparse.diags(np.asarray(lam-self.pot+2*r-1.5*r*r,float).ravel(),format='csc')).tocsc()
    def axial_full(self,r):
        a=np.zeros((len(self.R),r.shape[1]+1),dtype=r.dtype);a[:,1:-1]=(r[:,1:]-r[:,:-1])/self.dz
        if self.bc=='D':a[:,0]=2*r[:,0]/self.dz;a[:,-1]=-2*r[:,-1]/self.dz
        return (a[:,1:]-a[:,:-1])/self.dz
    def full(self,r,par='even'):return np.concatenate(((1 if par=='even' else -1)*r[:,::-1],r),axis=1)
    def fullnorm(self,r):return float(np.sqrt(np.sum(r*r*(self.wl[:,:1]**2/2),dtype=np.longdouble)))
    def energy(self,r):
        # Discrete conservative energy, not historical centered-gradient diagnostic.
        lap=self.lap(r);return float(self.ip(r,-lap)/2+self.ip(r,self.pot*r)/2-self.ip(r,r*r)/3+self.ip(r,r**3)/8)

def grids(q,case):
    ext,ref,bc,rr=CASES[case];R0=np.linspace(.2,20,400);Z0=np.linspace(-20,20,400);dr=R0[1]-R0[0];dz=Z0[1]-Z0[0]
    # The historical equal-weight nodes are treated as flux cells. Preserve the faces, not endpoint centers, when refining.
    R=R0 if rr==1 else R0[0]-dr/2+(np.arange(400*rr)+.5)*dr/rr
    z=Z0[200:] if ext==0 and ref==1 else (np.arange((200+ext)*ref)+.5)*dz/ref
    return Grid(R,z,dr/rr,dz/ref,q,bc)

def transfer(r,g,mode=False):
    R0=np.linspace(.2,20,400);z0=np.linspace(-20,20,400)[200:];a=np.asarray(r[:,200:],float)
    if not mode and len(g.R)==400 and len(g.z)==200 and np.array_equal(g.z,z0):return g.normalize(r[:,200:].astype(np.longdouble).copy())
    if len(g.R)!=400:a=CubicSpline(R0,a,axis=0,bc_type='natural')(np.clip(g.R,R0[0],R0[-1]))
    # Even reflection at symmetry face; exponential tail is only an initial guess, never a boundary condition.
    zz=np.r_[-z0[::-1],z0];aa=np.c_[a[:,::-1],a];x=np.minimum(g.z,z0[-1]);b=CubicSpline(zz,aa,axis=1,bc_type='natural')(x)
    tail=g.z>z0[-1];b[:,tail]=a[:,-1,None]*np.exp(-.4*(g.z[tail]-z0[-1]))
    return b.astype(np.longdouble) if mode else g.normalize(np.maximum(b.astype(np.longdouble),np.longdouble(1e-18)))

def relax(g,r,tol,maxit):
    rows=[];r=g.normalize(r);status='MAX_ITER'
    for i in range(maxit+1):
        F,lam=g.force(r);f=g.norm(F);rows.append(dict(iteration=i,force=f,multiplier=lam,charge_error=float(abs(g.ip(r,r)-1)),energy_per_Q=g.energy(r),accepted_alpha=0.,min_rho=float(r.min()),floor_fraction=float(np.mean(r<=1.00001e-18))))
        if f<=tol:status='TARGET_REACHED';break
        if i==maxit:break
        u=g.pack(r);u/=np.linalg.norm(u);A=g.matrix(r,lam,'even');lu=splu(A);xy=lu.solve(np.column_stack((-g.pack(F),u)));del lu
        x,y=xy.T;den=u@y
        if abs(den)<1e-13:status='SINGULAR_SCHUR';break
        d=g.unpack(x-y*(u@x)/den).astype(np.longdouble)
        for k in range(18):
            alpha=2.**(-k);p=g.normalize(np.maximum(r+alpha*d,np.longdouble(1e-18)));fn=g.norm(g.force(p)[0])
            if fn<f*(1-1e-4*alpha):r=p;rows[-1]['accepted_alpha']=alpha;break
        else:status='LINE_SEARCH_STALLED';break
    return r,rows,status

def eigen(g,r,par,shifts,k):
    _,lam=g.force(r);A=g.matrix(r,lam,par);u=g.pack(r);u/=np.linalg.norm(u)
    def proj(x):return x-u*(u@x) if par=='even' else x
    def op(x):return proj(A@proj(x))
    # Odd sector exactly tangent by parity; even sector removes artificial normal zero.
    O=LinearOperator((g.N,g.N),matvec=op,dtype=float);basis=[];evs=[];rows=[];rng=np.random.default_rng(57)
    for sig in shifts:
        lu=splu(A-sig*sparse.eye(g.N,format='csc'))
        if par=='even':z=lu.solve(u);den=u@z;assert abs(den)>1e-14
        def inv(b):
            if par=='odd':return lu.solve(b)
            rad=u@b;y=lu.solve(b-u*rad);return y-z*(u@y)/den-u*rad/sig
        I=LinearOperator((g.N,g.N),matvec=inv,dtype=float);val,vec=eigsh(O,k=min(k,g.N-2),sigma=sig,which='LM',OPinv=I,v0=proj(rng.normal(size=g.N)),tol=1e-11)
        for e,x in zip(val,vec.T):
            normal=abs(u@x) if par=='even' else 0.;res=np.linalg.norm(op(x)-e*x)
            rows.append(dict(parity=par,shift=sig,eigenvalue=e,residual=res,normal_overlap=normal))
            if normal>1e-5 or res>1e-7:continue
            x=proj(x)
            for b in basis:x-=b*(b@x)
            if np.linalg.norm(x)<1e-5:continue
            x/=np.linalg.norm(x)
            if np.linalg.norm(op(x)-e*x)>1e-7:continue
            basis.append(x);evs.append(e)
        del I,lu
    return np.array(evs),np.column_stack(basis),rows

def translation(g,r):
    F,lam=g.force_raw(r);a=g.full(r);ff=g.full(F);D=lambda x:np.gradient(x,np.longdouble(g.dz),axis=1,edge_order=2)
    rows=[]; profiles=[]; zvec=None
    for method in ('one_sided','ghost_centered'):
        if method=='one_sided':der=D
        else:
            def der(x):
                ghost=x[:,:1] if g.bc=='N' else -x[:,:1];last=x[:,-1:] if g.bc=='N' else -x[:,-1:];pad=np.c_[ghost,x,last];return (pad[:,2:]-pad[:,:-2])/(2*g.dz)
        d=der(a);n=g.fullnorm(d);d/=n
        df=der(ff)/n;comm=(g.axial_full(der(a))-der(g.axial_full(a)))/n
        chain=(2*a*der(a)-der(a*a)-np.longdouble(.5)*(3*a*a*der(a)-der(a**3)))/n
        half=d[:,len(g.z):];J=g.lap(half,'odd')+(lam-1-16/g.R.astype(np.longdouble)[:,None]**2+2*r-1.5*r*r)*half;J=g.full(J,'odd')
        defect=J-df-comm-chain;ray=float(np.sum(J*d*g.wl[:,:1]**2/2,dtype=np.longdouble));jn=g.fullnorm(J)
        if method=='one_sided':zvec=g.pack(half);zvec/=np.linalg.norm(zvec)
        for edge in (1,2,4,8):
            mask=np.zeros(a.shape,bool);mask[:,:edge]=True;mask[:,-edge:]=True
            rows.append(dict(method=method,edge_cells=edge,edge_width=edge*g.dz,translation_norm=n,rayleigh=ray,J_norm=jn,J_minus_ray_norm=g.fullnorm(J-ray*d),DF_norm=g.fullnorm(df),commutator_norm=g.fullnorm(comm),chain_norm=g.fullnorm(chain),identity_residual=g.fullnorm(defect),edge_charge_fraction=g.fullnorm(a*mask)**2,edge_J_fraction=g.fullnorm(J*mask)**2/max(jn**2,1e-300),interior_J_norm=g.fullnorm(J*(~mask))))
        for i,z in enumerate(np.r_[-g.z[::-1],g.z]):
            profiles.append(dict(method=method,z=z,J_squared=float(np.sum((J[:,i]*g.wl[:,0])**2/2)),commutator_squared=float(np.sum((comm[:,i]*g.wl[:,0])**2/2)),chain_squared=float(np.sum((chain[:,i]*g.wl[:,0])**2/2)),DF_squared=float(np.sum((df[:,i]*g.wl[:,0])**2/2))))
    return rows,profiles,zvec

def match(g,r,modes,ev,U):
    u=g.pack(r);u/=np.linalg.norm(u);anchors=[]
    for j in range(2):
        x=g.pack(transfer(modes[:,:,j],g,True));x-=u*(u@x);x/=np.linalg.norm(x);anchors.append(x)
    O=np.column_stack(anchors).T@U;ii,jj=linear_sum_assignment(-abs(O)**2);assert list(ii)==[0,1]
    X=U[:,jj].copy();X*=np.sign(O[ii,jj]);return ev[jj],X,O[ii,jj]**2

def probe(g,r,ev,U,h,amp,T,ratio):
    # Controlled new perturbation, not a continuation of the tiny v56 force.
    a0=np.array([amp,amp*ratio]);p=g.normalize(np.maximum(r+g.unpack(U@(a0/ev)).astype(np.longdouble),np.longdouble(1e-18)))
    _,lam=g.force(r);A=g.matrix(r,lam,'even');lu=splu(sparse.eye(g.N,format='csc')-h*A);rows=[];path=0.;n=int(round(T/h)); assert abs(n*h-T)<1e-9
    for i in range(n+1):
        F,_=g.force(p);x=g.pack(F);u=g.pack(p);u/=np.linalg.norm(u);x-=u*(u@x);aa=U.T@x
        if i==0:actual=aa.copy()
        if i%max(1,round(.4/h))==0 or i==n:
            pred=actual*np.exp(-np.log1p(-h*ev)*i*h/h);rows.append(dict(dt=h,amplitude=amp,time=i*h,a1=aa[0],a2=aa[1],pred_a1=pred[0],pred_a2=pred[1],ratio=abs(aa[1])/max(abs(aa[0]),1e-300),pair_coverage=float(aa@aa/max(x@x,1e-300)),force=g.norm(F),path=path,charge_error=float(abs(g.ip(p,p)-1))))
        if i==n:break
        y,z=lu.solve(np.column_stack((x,u))).T;den=u@z;assert abs(den)>1e-14;d=g.unpack(y-z*(u@y)/den);pn=g.normalize(np.maximum(p+h*d,np.longdouble(1e-18)));path+=g.norm(pn-p);p=pn
    del lu
    return rows

def run(q,case,r0,modes,old,rep,args,out):
    out.mkdir(parents=True,exist_ok=True);g=grids(q,case);r=transfer(r0,g);before=g.norm(g.force(r)[0]);r,rr,status=relax(g,r,args.tol,args.max_newton);pd.DataFrame(rr).to_csv(out/'relaxation.csv',index=False)
    tr,prof,z=translation(g,r);pd.DataFrame(tr).to_csv(out/'translation_defect.csv',index=False);pd.DataFrame(prof).to_csv(out/'axial_profile.csv',index=False)
    np.savez_compressed(out/'equilibrated_field.npz',rho_even_half=r,R=g.R,z_positive=g.z)
    result=dict(Q=q,case=case,NR=len(g.R),NZ=2*len(g.z),dR=g.dr,dZ=g.dz,axial_face=float(g.z[-1]+g.dz/2),boundary=g.bc,transfer_force=before,final_force=rr[-1]['force'],relaxation_status=status,multiplier=rr[-1]['multiplier'],energy_per_Q=rr[-1]['energy_per_Q'],translation_J_norm=tr[0]['J_norm'],translation_rayleigh=tr[0]['rayleigh'],edge_J_fraction=tr[0]['edge_J_fraction'],translation_commutator=tr[0]['commutator_norm'],translation_chain=tr[0]['chain_norm'],translation_identity_residual=tr[0]['identity_residual'],min_rho=float(r.min()),floor_fraction=float(np.mean(r<=1.00001e-18)),transfer_to_equilibrium_distance=g.norm(r-transfer(r0,g)))
    if status=='TARGET_REACHED' and not args.diagnostics_only:
        eo,Uo,ro=eigen(g,r,'odd',[.02],6);j=int(np.argmax(abs(Uo.T@z)));et,Ue,re=eigen(g,r,'even',list(old+.013),6);e,X,over=match(g,r,modes,et,Ue)
        pd.DataFrame(ro+re).to_csv(out/'ritz_spectrum.csv',index=False);np.savez_compressed(out/'matched_modes.npz',odd_translation=Uo[:,j],even_pair=X,pair_eigenvalues=e,weight=g.w)
        result.update(neutral_eigenvalue=float(eo[j]),neutral_overlap=float((Uo[:,j]@z)**2),neutral_ritz_residual=float(np.linalg.norm(g.matrix(r,rr[-1]['multiplier'],'odd')@Uo[:,j]-eo[j]*Uo[:,j])),neutral_window_gap=float(np.min(abs(np.delete(eo,j)-eo[j]))) if len(eo)>1 else None,shape_eigenvalue_1=float(e[0]),shape_eigenvalue_2=float(e[1]),shape_overlap_1=float(over[0]),shape_overlap_2=float(over[1]),shape_gap=float(e[1]-e[0]))
        odd=g.unpack(Uo[:,j]).astype(np.longdouble);odd/=np.sqrt(g.ip(odd,odd));_,ldlam=g.force_raw(r);odd_J=g.lap(odd,'odd')+(ldlam-1-16/g.R.astype(np.longdouble)[:,None]**2+2*r-1.5*r*r)*odd
        odd_ray=g.ip(odd,odd_J);odd_res=g.norm(odd_J-odd_ray*odd);result.update(neutral_rayleigh_extended=float(odd_ray),neutral_ritz_residual_extended=odd_res,neutral_sign_resolved_by_residual=bool(abs(odd_ray)>odd_res))
        ratio=.37468577510983425 if q==1269 else .1
        result['conditional_crossing_from_probe_start']=float(np.log(1/ratio)/(e[1]-e[0])) if e[1]>e[0] else None
        if case in args.probe_cases and min(over)>.8 and max(e)<0:
            history=[];summ=[]
            for h in args.probe_dt:
                for amp in args.probe_amp:
                    print(f'Q{q} {case} controlled probe dt={h} amp={amp}',flush=True);rows=probe(g,r,e,X,h,amp,args.probe_T,ratio);history+=rows;df=pd.DataFrame(rows);cross=None
                    for a,b in zip(rows,rows[1:]):
                        if a['ratio']<1<=b['ratio'] and min(a['pair_coverage'],b['pair_coverage'])>.98:
                            cross=a['time']+(1-a['ratio'])*(b['time']-a['time'])/(b['ratio']-a['ratio']);break
                    rates=-np.log1p(-h*e)/h;ar=df.iloc[0];pred=float(np.log(abs(ar.a1/ar.a2))/(rates[1]-rates[0])) if rates[1]>rates[0] else None
                    summ.append(dict(dt=h,amplitude=amp,crossing_observed=cross,crossing_predicted=pred,initial_ratio=float(ar.ratio),final_ratio=float(df.iloc[-1].ratio),min_pair_coverage=float(df.pair_coverage.min()),final_force=float(df.iloc[-1].force),path=float(df.iloc[-1].path)))
            pd.DataFrame(history).to_csv(out/'controlled_probe_history.csv',index=False);pd.DataFrame(summ).to_csv(out/'controlled_probe_summary.csv',index=False)
    dump(out/'run_report.json',result);print(f'Q{q} {case}: {status}; F={result["final_force"]:.3e}; Jz={result["translation_J_norm"]:.3e}; neutral={result.get("neutral_eigenvalue")}',flush=True);return result

def selftest():
    g=Grid(np.linspace(.2,6,12),(np.arange(15)+.5)*.2,(6-.2)/11,.2,216,'N');r=g.normalize(np.exp(-((g.R[:,None]-3)**2+g.z**2)/2).astype(np.longdouble));rng=np.random.default_rng(57);x=rng.normal(size=g.shape).astype(np.longdouble);F,lam=g.force(r)
    for par in ('even','odd'):
        a=g.matrix(r,lam,par)@g.pack(x);b=g.pack(g.lap(x,par)+(lam-g.pot+2*r-1.5*r*r)*x);assert np.linalg.norm(a-b)/np.linalg.norm(b)<1e-13
    for bc in ('N','D'):
        g.bc=bc;rows,_,_=translation(g,r);assert max(x['identity_residual'] for x in rows)<1e-10
    g.bc='N';p,rows,status=relax(g,r,1e-10,2);assert rows[-1]['force']<rows[0]['force'];assert abs(g.ip(p,p)-1)<1e-14
    eo,Uo,_=eigen(g,p,'odd',[.02],3);ee,Ue,_=eigen(g,p,'even',[-.2],3);assert len(eo)>0 and len(ee)>0
    stable=np.flatnonzero(ee<-.01)
    if len(stable)>=2:
        ix=stable[:2];rows=probe(g,p,ee[ix],Ue[:,ix],.1,1e-5,.2,.3);assert len(rows)>=2 and rows[-1]['charge_error']<1e-12
    print('V57 SELF TEST PASS: weighted parity stencil, boundary commutator identity, Newton, local Ritz, charge',flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out-dir',default='population_geometry_v57');p.add_argument('--q',type=int,choices=[216,1269],action='append');p.add_argument('--cases',nargs='+',choices=list(CASES),default=DEFAULT);p.add_argument('--probe-cases',nargs='*',choices=list(CASES),default=['base','extend10_axial2']);p.add_argument('--probe-dt',type=float,nargs='+',default=[.2,.1]);p.add_argument('--probe-amp',type=float,nargs='+',default=[1e-5,1e-6]);p.add_argument('--probe-T',type=float,default=48);p.add_argument('--tol',type=float,default=2e-12);p.add_argument('--max-newton',type=int,default=12);p.add_argument('--self-test',action='store_true');p.add_argument('--diagnostics-only',action='store_true');a=p.parse_args();selftest()
    if a.self_test:return
    assert np.finfo(np.longdouble).nmant>np.finfo(float).nmant and a.tol>0 and a.max_newton>0 and all(h>0 and abs(round(a.probe_T/h)*h-a.probe_T)<1e-9 for h in a.probe_dt) and all(x>0 for x in a.probe_amp)
    out=Path(a.out_dir);out.mkdir(parents=True,exist_ok=True);allrows=[]
    for q in sorted(set(a.q or [216,1269]),reverse=True):
        r,m,e,rep=load(q)
        for c in a.cases:
            allrows.append(run(q,c,r,m,e,rep,a,out/f'W4_Q{q}'/c))
            pd.DataFrame(allrows).to_csv(out/'case_comparison.csv',index=False)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    df=pd.DataFrame(allrows);fig,ax=plt.subplots(2,2,figsize=(14,9),layout='constrained')
    for q,d in df.groupby('Q'):
        ax[0,0].semilogy(d.case,np.maximum(d.translation_J_norm,1e-30),'o-',label=str(q));ax[0,1].semilogy(d.case,np.maximum(d.translation_commutator,1e-30),'o-',label=str(q));ax[1,0].semilogy(d.case,np.maximum(d.translation_chain,1e-30),'o-',label=str(q));
        if 'neutral_eigenvalue' in d:ax[1,1].plot(d.case,d.neutral_eigenvalue,'o-',label=str(q))
    for x,t in zip(ax.ravel(),['Translation action norm','Boundary commutator','Nonlinear discrete chain-rule defect','Signed near-neutral Ritz eigenvalue']):x.set_title(t);x.tick_params(axis='x',rotation=25);x.grid(alpha=.3);x.legend() if x.get_legend_handles_labels()[0] else None
    fig.savefig(out/'boundary_discrimination.png',dpi=150);plt.close(fig)
    report=dict(classification=CLASS,cases=allrows,parent_manifest_v56=MAN56,parent_manifest_v55=MAN55,environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),limitations=['Discrete stationary branch, no continuum or global stability certificate.','Even half-grid equilibrium excludes odd drift; odd spectrum is independently evaluated.','Controlled modal probes are new perturbations, not the original v56 trajectory.','Axial refinement holds radial grid fixed; optional radial2 is a separate control.','Mixed precision: longdouble field/flux, float64 sparse solve and Ritz.','Artificial Dirichlet face condition is a counterfactual, not a physical assertion.','Only cases reaching the residual target enter the spectral and nonlinear probe stages.','The 1e-18 positivity floor differs from the original 1e-15 floor to permit small extended tails; floor occupancy is recorded.','Residual-based sign discrimination refers to the discrete symmetric odd operator, not the continuum; Ritz windows are local.'])
    dump(out/'run_report.json',report);dump(out/'scientific_summary.json',report);(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'SCIENTIFIC_REPORT.md').write_text('# V57 findings\n\n'+df.to_string(index=False)+'\n\n'+ '\n'.join('- '+x for x in report['limitations'])+'\n')
    (out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'))
    print('V57 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
