#!/usr/bin/env python3
"""V55: weighted constrained tangent spectral audit and post-stop numerical flow.
No physical-time dynamics or infinite-time certificate is claimed.
"""
import argparse, hashlib, io, json, math, platform, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.linalg import eigsh, splu, LinearOperator
import scipy
import inspect_population_geometry_v54 as v
s=v.s
ROOT=Path(__file__).resolve().parents[1]
QS=(216,1269)

def sha(b): return hashlib.sha256(b).hexdigest()
def dump(p,x): p.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def finite(x): return float(x) if np.isfinite(x) else None

def load(q):
    p=ROOT/'inputs/parent_v54_sendback.zip'; base=f'population_geometry_v54/W4_Q{q}/'
    with zipfile.ZipFile(p) as z:
        count,mhash=v.manifest(z,base+'output_sha256.txt')
        assert count==14 and mhash=={216:'142f30acf91d4e0471d6f2fcc5d9a8367eaef1ea4e37241003ee242d83b135f2',1269:'2112fe9a9844a90e43d1acf74d57bfb114df789ad1a1d094f52d44678c8bfdb2'}[q]
        report=json.loads(z.read(base+'run_report.json')); parity=json.loads(z.read(base+'replay_parity.json'))
        assert report['classification']=='AUTHENTICATED_CONSTRAINED_NUMERICAL_FLOW_FORKS_ONLY' and report['Winding']==4
        assert parity['initial_hash_match'] and all(parity[k]==0 for k in ('max_force_pre_abs_error','max_lambda_pre_abs_error','max_checked_energy_abs_error'))
        pr=report['reference_protocol']; assert pr['original_solver_sha256']==sha(Path(s.__file__).read_bytes())
        assert pr['grid']==[s.NR,s.NZ] and pr['domain']==[s.R_min,s.R_max,s.Z_max] and pr['potential']==[s.m2,s.g,s.h]
        with np.load(io.BytesIO(z.read(base+'reference_checkpoints.npz'))) as f: states={k:f[k] for k in f.files}
        end=f"state_{parity['accepted']}"; start=min(states,key=lambda k:int(k.split('_')[1]))
        assert sha(np.ascontiguousarray(states[end]).tobytes())==parity['terminal_field_sha256']
        with np.load(io.BytesIO(z.read(base+'fork_terminal_fields.npz'))) as f:
            assert np.array_equal(f[start+'_observed'],states[end]); refined=f[start+'_subdivide_8']
        for r in [*states.values(),refined]:
            assert r.shape==(s.NR,s.NZ) and np.isfinite(r).all() and abs(s.compute_Q(r)/q-1)<1e-12
    return states,end,refined,dict(parent_manifest_sha256=mhash,parent_manifest_entries=count,parent_terminal_sha256=parity['terminal_field_sha256'],refined_origin=start+'_subdivide_8')

class Tangent:
    """Euclidean coordinates x=sqrt(2*pi*R*dR*dZ/Q) * rho.
    A = -H + lambda I; intrinsic derivative on charge sphere is P A P.
    Weighted conservative stencil is symmetric, including zero-flux boundaries.
    """
    def __init__(self,r,q):
        self.q=q; self.shape=r.shape; self.w=np.sqrt(2*np.pi*s.RR*s.dR*s.dZ/q); self.N=r.size
        self.u=self.pack(r); self.u/=np.linalg.norm(self.u)
        F,f,lam,ge=v.field(r); self.f=f; self.lam=lam
        R=s.R; half=(R[1:]+R[:-1])/2; diag=np.zeros(s.NR); diag[:-1]-=half/R[:-1]/s.dR**2; diag[1:]-=half/R[1:]/s.dR**2
        off=half/np.sqrt(R[:-1]*R[1:])/s.dR**2
        radial=sparse.diags([off,diag,off],[-1,0,1],format='csc')
        dz=np.full(s.NZ,-2/s.dZ**2); dz[[0,-1]]=-1/s.dZ**2; oz=np.full(s.NZ-1,1/s.dZ**2)
        axial=sparse.diags([oz,dz,oz],[-1,0,1],format='csc')
        pot=lam-s.n**2/s.RR**2-s.m2+2*s.g*r-3*s.h*r*r
        self.A=(sparse.kronsum(axial,radial,format='csc')+sparse.diags(pot.ravel(),format='csc')).tocsc()
    def pack(self,r):return (r*self.w).ravel()
    def unpack(self,x):return x.reshape(self.shape)/self.w
    def proj(self,x,u=None):
        if u is None:u=self.u
        return x-u*np.dot(u,x)
    def op(self,x):return self.proj(self.A@self.proj(x))
    def verify(self,r):
        rng=np.random.default_rng(550); x=self.proj(rng.normal(size=self.N)); x/=np.linalg.norm(x)
        F,f,lam,ge=v.field(r); a=self.op(x); b=self.proj(self.pack(v.jvp(r,self.unpack(x),ge,lam)))
        err=np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-30); assert err<2e-11,err
        return float(err)
    def shift_inverse(self,sigma):
        lu=splu(self.A-sigma*sparse.eye(self.N,format='csc')); z=lu.solve(self.u); den=np.dot(self.u,z)
        if abs(den)<1e-14:raise RuntimeError('Ill-conditioned tangent Schur complement')
        def inv(b):
            radial=np.dot(self.u,b); y=lu.solve(b-self.u*radial); y-=z*(np.dot(self.u,y)/den)
            # Artificial normal eigenvalue zero in ambient P A P; exact inverse there.
            return y-self.u*radial/sigma
        return inv

def diag(r,q,label):
    F,f,lam,ge=v.field(r); J=v.jvp(r,F,ge,lam); J-=r*v.ip(r,J,q)/v.ip(r,r,q)
    # Remove tiny numerical normal component before directional analysis.
    Ft=F-r*v.ip(r,F,q)/v.ip(r,r,q); fn=v.norm(Ft,q); gamma=v.ip(Ft,J,q)/max(fn*fn,1e-300)
    return dict(Q=q,state=label,force=f,lambda_multiplier=float(lam),gamma=gamma,transverse_rate=v.norm(J-gamma*Ft,q)/max(fn,1e-300),odd_force_fraction=v.norm((Ft-Ft[:,::-1])/2,q)/max(fn,1e-300),min_rho=float(r.min()),charge_relative_error=abs(s.compute_Q(r)/q-1))

def spectrum(r,q,gamma,k,out):
    t=Tangent(r,q); err=t.verify(r); print(f'Q{q} tangent JVP parity {err:.3g}',flush=True)
    # Two local spectral windows; not a global largest-eigenvalue certificate.
    sigmas=[0.02, gamma+0.013] if abs(gamma+0.013)>1e-3 else [0.02,-0.017]
    allvec=[]; rows=[]; rng=np.random.default_rng(55)
    A=LinearOperator((t.N,t.N),matvec=t.op,dtype=np.float64)
    for i,shift in enumerate(sigmas):
        print(f'Q{q} spectrum shift {shift:.8g}',flush=True)
        inv=t.shift_inverse(shift); O=LinearOperator((t.N,t.N),matvec=inv,dtype=np.float64)
        vals,vec=eigsh(A,k=min(k,t.N-2),sigma=shift,which='LM',OPinv=O,v0=t.proj(rng.normal(size=t.N)),tol=1e-10)
        del O,inv
        for j,(ev,x) in enumerate(zip(vals,vec.T)):
            tangent_error=abs(np.dot(t.u,x)); residual=np.linalg.norm(t.op(x)-ev*x)
            # Discard artificial radial mode, but keep near-neutral tangent modes.
            valid=tangent_error<1e-5 and residual<1e-6
            modeid=f'w{i}_{j}'; odd=np.linalg.norm((x.reshape(t.shape)-x.reshape(t.shape)[:,::-1])/2)
            rows.append(dict(Q=q,mode_id=modeid,shift=shift,eigenvalue=float(ev),residual=float(residual),normal_overlap=float(tangent_error),odd_fraction=float(odd),valid=bool(valid)))
            if valid:allvec.append((modeid,float(ev),t.proj(x)/np.linalg.norm(t.proj(x))))
    if not allvec:raise RuntimeError('No valid tangent Ritz modes')
    # Merge repeated windows, preserving independent vectors in nearly degenerate eigenspaces.
    basis=[]; names=[]; evals=[]
    for name,e,x in sorted(allvec,key=lambda a:a[1]):
        for b in basis:x=x-b*np.dot(b,x)
        if np.linalg.norm(x)<1e-5:continue
        x=x/np.linalg.norm(x); residual=np.linalg.norm(t.op(x)-e*x)
        if residual>1e-6:continue
        basis.append(x); names.append(name); evals.append(e)
    U=np.column_stack(basis); np.savez_compressed(out/'tangent_modes.npz',weighted_vectors=U,eigenvalues=np.array(evals),mode_ids=np.array(names),weight=t.w)
    return t,U,np.array(evals),names,pd.DataFrame(rows),err

def overlaps(t,U,ev,names,r,q,label):
    F,f,lam,ge=v.field(r); x=t.pack(F); n=np.linalg.norm(x); c=U.T@x/max(n,1e-300)
    rows=[dict(Q=q,state=label,mode_id=name,eigenvalue=float(e),signed_overlap=float(a),force_fraction=float(a*a)) for name,e,a in zip(names,ev,c)]
    return rows,float(np.sum(c*c))

def advance(r,t,lu,h,q):
    # Frozen A preconditioner, CURRENT charge-sphere tangent constraint.
    F,f,lam,ge=v.field(r); u=t.pack(r);u/=np.linalg.norm(u); x=t.pack(F); x-=u*np.dot(u,x)
    yz=lu.solve(np.column_stack((x,u))); y,z=yz[:,0],yz[:,1]; den=np.dot(u,z)
    if abs(den)<1e-14:raise RuntimeError('Ill-conditioned continuation Schur complement')
    y-=z*(np.dot(u,y)/den); raw=r+h*t.unpack(y); clipped=s.tiny_floor(raw); p=s.normalize_to_Q(clipped,q)
    return p,v.norm(p-r,q),v.norm(clipped-raw,q),v.norm(p-clipped,q)

def continuation(r0,t,U,ev,q,label,horizon,h,record_every,noise_floor):
    # First-order linearly implicit method; same endpoint times for all refinements.
    n=int(round(horizon/h)); assert abs(n*h-horizon)<1e-10 and n>0
    every=max(1,int(round(record_every/h))); lu=splu(sparse.eye(t.N,format='csc')-h*t.A)
    r=r0.copy(); path=fl=ren=0.; prevf=v.field(r)[1]; F0=prevf; rows=[]; mode_hist=[]
    def record(i,force):
        d=diag(r,q,label); F=v.field(r)[0]; x=t.pack(F); c=U.T@x; frac=float(np.dot(c,c)/max(np.dot(x,x),1e-300)); nearest=int(np.argmax(abs(c))) if len(c) else -1
        rate=d['gamma']; rem=force/(-rate) if rate<0 and d['transverse_rate']<0.05*abs(rate) and force>noise_floor else np.nan
        rows.append(dict(**d,dt=h,step=i,elapsed=i*h,path=path,net_displacement=v.norm(r-r0,q),floor_path=fl,renorm_path=ren,force_ratio=force/F0,energy=float(s.compute_energy(r)),spectral_fraction=frac,dominant_mode_index=nearest,dominant_fraction=float(c[nearest]**2/max(np.dot(x,x),1e-300)) if nearest>=0 else np.nan,conditional_remaining_path=rem,above_noise_floor=bool(force>noise_floor)))
        mode_hist.extend(dict(Q=q,state=label,dt=h,elapsed=i*h,mode_index=j,eigenvalue=float(ev[j]),signed_force_amplitude=float(a)) for j,a in enumerate(c))
    record(0,prevf)
    for i in range(1,n+1):
        r,d,df,dr=advance(r,t,lu,h,q); path+=d;fl+=df;ren+=dr
        if not np.isfinite(r).all() or abs(s.compute_Q(r)/q-1)>1e-11:raise RuntimeError('Continuation invariant failure')
        if i%every==0 or i==n:record(i,v.field(r)[1])
    del lu
    return pd.DataFrame(rows),pd.DataFrame(mode_hist),r

def case(q,args,out):
    out.mkdir(parents=True,exist_ok=True); states,end,refined,auth=load(q); r=states[end]; states['terminal_dt8']=refined
    d=pd.DataFrame([diag(x,q,k) for k,x in states.items()]); d.to_csv(out/'checkpoint_alignment.csv',index=False)
    print(d.to_string(index=False),flush=True)
    if args.diagnostics_only:return
    gamma=float(d[d.state=='terminal_dt8'].gamma.iloc[0]); t,U,ev,names,sp,err=spectrum(refined,q,gamma,args.modes,out);sp.to_csv(out/'tangent_spectrum.csv',index=False)
    pd.DataFrame(dict(Q=q,mode_index=np.arange(len(ev)),mode_id=names,eigenvalue=ev)).to_csv(out/'mode_basis.csv',index=False)
    ov=[]; coverage={}
    for k,x in states.items():
        z,c=overlaps(t,U,ev,names,x,q,k);ov+=z;coverage[k]=c
    pd.DataFrame(ov).to_csv(out/'checkpoint_mode_overlap.csv',index=False)
    # Same frozen operator used for both initial states; quantify coefficient drift.
    initial_operator_drift=float(np.max(abs(3*s.h*(r*r-refined*refined)-2*s.g*(r-refined))))+abs(v.field(r)[2]-v.field(refined)[2])
    frames=[]; ms=[]; ends={}; summaries=[]; compare=[]
    for label,r0 in [('historical_terminal',r),('refined_terminal',refined)]:
        hs=args.dt if label=='historical_terminal' else [min(args.dt)]
        for h in hs:
            print(f'Q{q} {label} continuation h={h} T={args.horizon}',flush=True)
            f,m,rend=continuation(r0,t,U,ev,q,label,args.horizon,h,args.record_every,args.noise_floor);frames.append(f);ms.append(m);ends[f'{label}_h{h:g}']=rend
            a=f.iloc[-1]; half=f.iloc[np.argmin(abs(f.elapsed-args.horizon/2))]; summaries.append(dict(Q=q,state=label,dt=h,elapsed=float(a.elapsed),initial_force=float(f.iloc[0].force),final_force=float(a.force),path=float(a.path),net_displacement=float(a.net_displacement),last_half_path=float(a.path-half.path),half_sample_elapsed=float(half.elapsed),floor_path=float(a.floor_path),renorm_path=float(a.renorm_path),final_gamma=float(a.gamma),final_transverse_rate=float(a.transverse_rate),final_mode_fraction=float(a.dominant_fraction),conditional_remaining_path=finite(a.conditional_remaining_path)))
        for h1,h2 in zip(sorted(hs,reverse=True),sorted(hs,reverse=True)[1:]):
            a=ends[f'{label}_h{h1:g}'];b=ends[f'{label}_h{h2:g}']; compare.append(dict(Q=q,state=label,coarse=h1,fine=h2,endpoint_distance=v.norm(a-b,q),force_difference=abs(v.field(a)[1]-v.field(b)[1])))
    h=min(args.dt);compare.append(dict(Q=q,state='historical_vs_refined',coarse=h,fine=h,endpoint_distance=v.norm(ends[f'historical_terminal_h{h:g}']-ends[f'refined_terminal_h{h:g}'],q),force_difference=abs(v.field(ends[f'historical_terminal_h{h:g}'])[1]-v.field(ends[f'refined_terminal_h{h:g}'])[1])))
    df=pd.concat(frames,ignore_index=True);df.to_csv(out/'continuation_history.csv',index=False);pd.concat(ms,ignore_index=True).to_csv(out/'continuation_mode_amplitudes.csv',index=False);pd.DataFrame(summaries).to_csv(out/'continuation_summary.csv',index=False);pd.DataFrame(compare).to_csv(out/'continuation_convergence.csv',index=False);np.savez_compressed(out/'continuation_terminal_fields.npz',**ends)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    for (label,h),g in df.groupby(['state','dt']):
        n=f'{label} h={h:g}';ax[0,0].semilogy(g.elapsed,g.force,label=n);ax[0,1].plot(g.elapsed,g.path,label=n);ax[1,0].semilogy(g.elapsed,np.maximum(g.transverse_rate,1e-20),label=n);ax[1,1].plot(g.elapsed,g.dominant_fraction,label=n)
    for a,title in zip(ax.ravel(),['Force norm','Accumulated normalized path','Transverse rate','Dominant Ritz mode force fraction']):a.set(xlabel='Numerical relaxation time',title=title);a.grid(alpha=.25);a.legend(fontsize=7)
    fig.suptitle(f'W4 Q{q} — post-stop numerical flow');fig.savefig(out/'alignment_exhaustion.png',dpi=150);plt.close(fig)
    report=dict(Q=q,classification='FINITE_HORIZON_CONSTRAINED_NUMERICAL_FLOW_AND_LOCAL_RITZ_DIAGNOSTIC_ONLY',**auth,operator_JVP_relative_error=err,operator_diagonal_drift_bound_initial=initial_operator_drift,sampled_eigenvalues=ev.tolist(),checkpoint_spectral_coverage=coverage,continuation=summaries,endpoint_comparison=compare,noise_floor=args.noise_floor,environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),limitations=['Local Ritz windows do not certify global spectral stability or a slow manifold.','Finite horizon and step refinement do not certify infinite-time path exhaustion.','Numerical relaxation is not physical soliton time.','Frozen-operator linearly implicit integrator is first order; no adaptive solver feedback.','Conditional tail estimate assumes persistence of local exponential decay and direction; below noise floor it is withheld.','Projection coefficients use one frozen refined-terminal basis; drift at later times is not bounded.'])
    dump(out/'run_report.json',report)
    dump(out/'scientific_summary.json',report)
    (out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes())
    (out/'SCIENTIFIC_REPORT.md').write_text('# V55 finite-horizon findings\n\n'+f'Q={q}; weighted tangent parity error {err:.3g}; local Ritz eigenvalues {ev.tolist()}.\n\n'+pd.DataFrame(summaries).to_string(index=False)+'\n\nLimitations:\n'+'\n'.join('- '+x for x in report['limitations'])+'\n')
    (out/'output_sha256.txt').write_text(''.join(f'{sha(p.read_bytes())}  {p.name}\n' for p in sorted(out.iterdir()) if p.is_file() and p.name!='output_sha256.txt'))
    print(f'V55 COMPLETE Q{q} {report["classification"]}',flush=True)

def selftest():
    # Small grid exercises sparse stencil, shift inverse, eigensolve and continuation, not a population result.
    import tempfile
    keys=('NR','NZ','R','Z','dR','dZ','RR','ZZ','n'); old={k:getattr(s,k) for k in keys}
    try:
        s.NR=12;s.NZ=14;s.R=np.linspace(.2,20,12);s.Z=np.linspace(-20,20,14);s.dR=s.R[1]-s.R[0];s.dZ=s.Z[1]-s.Z[0];s.RR,s.ZZ=np.meshgrid(s.R,s.Z,indexing='ij');s.n=4
        q=216;r=s.normalize_to_Q(s.tiny_floor(s.gaussian_ring()),q);t=Tangent(r,q);assert t.verify(r)<2e-11
        rng=np.random.default_rng(55);b=rng.normal(size=t.N); inv=t.shift_inverse(.03);x=inv(b);assert np.linalg.norm(t.op(x)-.03*x-b)/np.linalg.norm(b)<1e-10
        with tempfile.TemporaryDirectory() as d:
            tt,U,ev,names,sp,e=spectrum(r,q,-.24,4,Path(d));assert len(ev)>0
            f,m,p=continuation(r,tt,U,ev,q,'test',.2,.05,.1,1e-12);assert len(f)==3 and f.iloc[-1].elapsed==.2 and abs(s.compute_Q(p)/q-1)<1e-12
            # Tiny step consistency against explicit normalized map.
            h=1e-6;lu=splu(sparse.eye(t.N,format='csc')-h*t.A);p,*_=advance(r,t,lu,h,q);pe=v.update(r,v.field(r)[0],h,q);assert v.norm(p-pe,q)<1e-10
    finally:
        for k,x in old.items():setattr(s,k,x)
    print('V55 SELF TEST PASS: weighted stencil/JVP, Schur inverse, local Ritz, equal-time continuation, charge, small-step consistency',flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out-dir',default='population_geometry_v55');p.add_argument('--q',type=int,choices=QS,action='append');p.add_argument('--horizon',type=float,default=32.);p.add_argument('--dt',type=float,nargs='+',default=[.2,.1,.05]);p.add_argument('--record-every',type=float,default=.4);p.add_argument('--noise-floor',type=float,default=1e-12);p.add_argument('--modes',type=int,default=8);p.add_argument('--self-test',action='store_true');p.add_argument('--diagnostics-only',action='store_true');a=p.parse_args();selftest()
    if a.self_test:return
    assert a.horizon>0 and a.record_every>0 and a.noise_floor>0 and a.modes>=2 and all(h>0 and abs(round(a.horizon/h)*h-a.horizon)<1e-10 for h in a.dt) and len(set(a.dt))==len(a.dt)
    s.n=4
    for q in sorted(set(a.q or QS),reverse=True):case(q,a,Path(a.out_dir)/f'W4_Q{q}')
if __name__=='__main__':main()
