#!/usr/bin/env python3
"""V56: finite-horizon modal handover, precision discrimination and local translation quotient."""
import argparse, io, json, math, platform, zipfile, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy import sparse
from scipy.sparse.linalg import splu
from scipy.interpolate import CubicSpline
import inspect_population_geometry_v55 as p
s=p.s; v=p.v
ROOT=Path(__file__).resolve().parents[1]
MAN={1269:'748818c4a93aaad2f2e296b56d5d279412309b5b4048658b01ff4ec0f77a836c',216:'64d60d5c43b98578a631bc4ee9338eac3f3cba0ae2c0a694156667e209f2d915'}
CLASS='FINITE_HORIZON_MODAL_HANDOVER_AND_LOCAL_TRANSLATION_QUOTIENT_DIAGNOSTIC_ONLY'

def sha(x):return hashlib.sha256(x).hexdigest()
def load(q):
    b=f'population_geometry_v55/W4_Q{q}/'
    with zipfile.ZipFile(ROOT/'inputs/parent_v55_sendback.zip') as z:
        count,mhash=v.manifest(z,b+'output_sha256.txt'); assert count==15 and mhash==MAN[q]
        rep=json.loads(z.read(b+'run_report.json'));assert rep['classification']=='FINITE_HORIZON_CONSTRAINED_NUMERICAL_FLOW_AND_LOCAL_RITZ_DIAGNOSTIC_ONLY'
        with np.load(io.BytesIO(z.read(b+'continuation_terminal_fields.npz'))) as f:r=f['refined_terminal_h0.05'];rh=f['historical_terminal_h0.05']
        with np.load(io.BytesIO(z.read(b+'tangent_modes.npz'))) as f:U=f['weighted_vectors'];ev=f['eigenvalues'];names=f['mode_ids'];w=f['weight']
        hist=pd.read_csv(io.BytesIO(z.read(b+'continuation_mode_amplitudes.csv')),float_precision='round_trip')
        hist=hist[(hist.state=='refined_terminal')&(hist.dt==.05)]
        A=hist.pivot(index='elapsed',columns='mode_index',values='signed_force_amplitude').sort_index(); assert A.index[0]==0 and A.index[-1]==32 and list(A.columns)==list(range(len(ev)))
        a0=A.iloc[0].to_numpy();a32=A.iloc[-1].to_numpy()
        assert r.shape==(s.NR,s.NZ) and U.shape==(r.size,len(ev)) and np.max(abs(U.T@U-np.eye(len(ev))))<1e-8
        assert np.allclose(w,np.sqrt(2*np.pi*s.RR*s.dR*s.dZ/q),rtol=1e-14,atol=0)
        assert abs(s.compute_Q(r)/q-1)<1e-12 and np.isfinite(r).all() and r.min()>0
        assert np.linalg.norm(U.T@(v.field(r)[0]*w).ravel()-a32)<1e-13
    return r,rh,U,ev,names,w,A,a0,a32,dict(parent_manifest_sha256=mhash,parent_entries=count,parent_field_sha256=sha(r.tobytes()),historical_field_distance=v.norm(r-rh,q))

def ip(x,y,q):return s.integrate_axisym(x*y)/q
def norm(x,q):return np.sqrt(max(ip(x,x,q),0))
def unit_z(r,q):
    # Positive translation means rho(z-delta). Use actual finite grid derivative; project onto charge sphere.
    z=-np.gradient(r,s.dZ,axis=1,edge_order=2);z-=r*ip(r,z,q)/ip(r,r,q);n=norm(z,q)
    if n==0:raise ValueError('Undefined translation direction')
    return z/n,n

def quotient(d,r,q):
    z,zn=unit_z(r,q);a=ip(d,z,q);return norm(d-a*z,q),a,a/zn

def centroid(r,q):return s.integrate_axisym(r*r*s.ZZ)/s.compute_Q(r)

def fdiag(r,q,U,w,ev,pair):
    F,_,lam,ge=v.field(r); F-=r*ip(r,F,q)/ip(r,r,q); fn=norm(F,q)
    J=v.jvp(r,F,ge,lam);J-=r*ip(r,J,q)/ip(r,r,q);g=ip(F,J,q)/max(fn*fn,1e-300);C=J-g*F
    # Precision probes: same rounded state in double and extended, then effect of state quantization.
    rd=np.asarray(r,dtype=np.float64); re=rd.astype(np.longdouble); Fd=v.field(rd)[0]; Fe=v.field(re)[0]
    Fd-=rd*ip(rd,Fd,q)/ip(rd,rd,q);Fe-=re*ip(re,Fe,q)/ip(re,re,q)
    # Direct discrepancy against extended arithmetic at identical rounded state; not a certified error bound.
    Jd=v.jvp(rd,Fd,v.field(rd)[3],v.field(rd)[2]);Jd-=rd*ip(rd,Jd,q)/ip(rd,rd,q)
    Je=v.jvp(re,Fe,v.field(re)[3],v.field(re)[2]);Je-=re*ip(re,Je,q)/ip(re,re,q)
    gD=ip(Fd,Jd,q)/max(ip(Fd,Fd,q),1e-300);gE=ip(Fe,Je,q)/max(ip(Fe,Fe,q),1e-300)
    Cnoise=norm((Jd-gD*Fd)-(Je-gE*Fe),q)
    x=(F*w).ravel(); a=np.asarray(U.T@np.asarray(x,dtype=np.longdouble),dtype=float)
    am=np.asarray(U.T@np.asarray(((Fd-Fe)*w).ravel(),dtype=np.longdouble),dtype=float)
    aq=np.asarray(U.T@np.asarray(((F-Fe)*w).ravel(),dtype=np.longdouble),dtype=float) if r.dtype==np.longdouble else np.zeros_like(am)
    ap=a[list(pair)];ep=ev[list(pair)];den=np.dot(ap,ap);gp=np.dot(ap*ap,ep)/max(den,1e-300);cp=np.linalg.norm((ep-gp)*ap)
    # The sampled basis may not capture tiny stiff components of F. Decompose the
    # absolute transverse action with a common gamma, not separate Rayleigh rates.
    sampled=(U@a).reshape(r.shape)/w;sampled=sampled.astype(r.dtype);sampled-=r*ip(r,sampled,q)/ip(r,r,q)
    rem=F-sampled; Jr=v.jvp(r,rem,ge,lam);Jr-=r*ip(r,Jr,q)/ip(r,r,q);Cr=Jr-g*rem
    z,zn=unit_z(r,q);az=ip(F,z,q);shape=norm(F-az*z,q)
    return dict(force=float(fn),gamma=float(g),transverse_abs=float(norm(C,q)),transverse_rate=float(norm(C,q)/max(fn,1e-300)),pair_transverse_abs=float(cp),unsampled_force=float(norm(rem,q)),transverse_unsampled_action=float(norm(Cr,q)),transverse_sampled_action=float(norm(C-Cr,q)),pair_gamma=float(gp),pair_coverage=float(den/max(fn*fn,1e-300)),sampled_coverage=float(np.dot(a,a)/max(fn*fn,1e-300)),force_arithmetic_probe=float(norm(Fd-Fe,q)),force_state_probe=float(norm(F-Fe,q)) if r.dtype==np.longdouble else None,transverse_arithmetic_probe=float(Cnoise),translation_force=float(az),shape_force=float(shape),odd_force=float(norm((F-F[:,::-1])/2,q)),centroid=float(centroid(r,q)),charge_relative_error=float(abs(s.compute_Q(r)/q-1)),min_rho=float(r.min())),a,am,aq

def pick_pair(a0,ev):
    stable=np.flatnonzero(ev< -1e-3);top=stable[np.argsort(abs(a0[stable]))[-2:]][::-1];return tuple(map(int,top))
def crossing(a,ev,pair,h=0.):
    i,j=pair;rates=ev if h==0 else -np.log1p(-h*ev)/h
    if a[i]==0 or a[j]==0 or rates[j]==rates[i]:return None
    t=np.log(abs(a[i]/a[j]))/(rates[j]-rates[i]);return float(t) if t>=0 else None

def modal_replay(q,A,ev,pair,out,horizon):
    a0=A.iloc[0].to_numpy();a32=A.iloc[-1].to_numpy(); rows=[];fits=[]
    for i,e in enumerate(ev):
        a=A.iloc[:,i].to_numpy();pred=a0[i]*np.exp(-np.log1p(-.05*e)*A.index.to_numpy()/.05)
        fits.append(dict(Q=q,mode_index=i,eigenvalue=e,a0=a0[i],a32=a32[i],max_abs_parent_prediction_error=float(np.max(abs(a-pred))),endpoint_relative_error=float(abs(a[-1]-pred[-1])/max(abs(a[-1]),1e-300))))
    for t in np.arange(0,32+horizon+0.001,.25):
        for anchor,aa,t0 in [('v55_t0',a0,0.),('v55_t32',a32,32.)]:
            if t<t0:continue
            for h in [0.,.2,.1,.05]:
                rate=ev if h==0 else -np.log1p(-h*ev)/h;ap=aa*np.exp(rate*(t-t0));den=np.dot(ap,ap)
                for i,x in enumerate(ap):rows.append(dict(Q=q,anchor=anchor,dt=h,elapsed=t,mode_index=i,eigenvalue=ev[i],signed_amplitude=x,fraction=x*x/max(den,1e-300)))
    pd.DataFrame(rows).to_csv(out/'modal_replay.csv',index=False);pd.DataFrame(fits).to_csv(out/'parent_modal_fit.csv',index=False)
    return {f'{anchor}_h{h:g}':None if (c:=crossing(a,ev,pair,h)) is None else c+t0 for anchor,a,t0 in [('t0',a0,0),('t32',a32,32)] for h in [0.,.2,.1,.05]}

def translation(r,q,U,ev,w,out):
    # Differential symmetry audit on original finite domain. No enlarged-domain or continuum certification.
    r=r.astype(np.longdouble); F,f,lam,ge=v.field(r); z,zn=unit_z(r,q); x=np.asarray((z*w).ravel(),float); J=v.jvp(r,z,ge,lam);J-=r*ip(r,J,q)/ip(r,r,q)
    rows=[]; neutral=int(np.argmin(abs(ev))); co=U.T@x
    # Actual translation interpolation on original domain; boundary derivative conditions are explicit.
    spl=CubicSpline(s.Z,np.asarray(r,float),axis=1,bc_type='natural',extrapolate=False)
    F0=v.field(r)[0];base_c=centroid(r,q)
    for eps in [.1,.03,.01,.003,.001,.0003]:
        for kind in ['tangent_retraction','cubic_shift_clamped']:
            fs=[];rr=[]
            for sign in [-1,1]:
                if kind=='tangent_retraction':a=r+sign*eps*z*zn
                else:a=spl(np.clip(s.Z-sign*eps,s.Z[0],s.Z[-1])).astype(np.longdouble)
                a=s.normalize_to_Q(s.tiny_floor(a),q);rr.append(a);fs.append(v.field(a)[0])
            d=(rr[1]-rr[0])/(2*eps);df=(fs[1]-fs[0])/(2*eps);d-=r*ip(r,d,q)/ip(r,r,q);df-=r*ip(r,df,q)/ip(r,r,q)
            n=norm(d,q);dx=np.asarray((d*w).ravel(),float); ray=ip(d,df,q)/max(n*n,1e-300); pure=ip(d,z,q)/max(n,1e-300)
            rows.append(dict(Q=q,method=kind,shift=eps,tangent_norm=float(n),tangent_translation_overlap=float(pure*pure),neutral_overlap=float((np.dot(U[:,neutral],dx)/max(n,1e-300))**2),response_rayleigh=float(ray),response_residual=float(norm(df-ray*d,q)/max(n,1e-300)),response_neutral_rate=float(np.dot(U[:,neutral],np.asarray((df*w).ravel(),float))/max(abs(np.dot(U[:,neutral],dx)),1e-300)*np.sign(np.dot(U[:,neutral],dx))),centroid_gain=float((centroid(rr[1],q)-centroid(rr[0],q))/(2*eps)),charge_error=float(max(abs(s.compute_Q(a)/q-1) for a in rr)),min_rho=float(min(a.min() for a in rr))))
    pd.DataFrame(rows).to_csv(out/'translation_perturbations.csv',index=False)
    b=[]
    for width in [1,2,4,8,16,32]:
        mask=np.zeros(r.shape,bool);mask[:,:width]=True;mask[:,-width:]=True
        b.append(dict(Q=q,edge_cells=width,edge_width=width*s.dZ,charge_fraction=float(ip(r*mask,r,q)),translation_norm_fraction=float(ip(z*mask,z,q)),J_translation_norm_fraction=float(ip(J*mask,J,q)/max(ip(J,J,q),1e-300))))
    pd.DataFrame(b).to_csv(out/'translation_boundary.csv',index=False)
    ray=ip(z,J,q);return dict(neutral_index=neutral,neutral_eigenvalue=float(ev[neutral]),translation_overlap_squared=float(co[neutral]**2),translation_rayleigh=float(ray),translation_residual=float(norm(J-ray*z,q)),translation_tangent_norm=float(zn),initial_centroid=float(base_c),translation_force=float(ip(F0,z,q)),neutral_odd_fraction=float(np.linalg.norm((U[:,neutral].reshape(r.shape)-U[:,neutral].reshape(r.shape)[:,::-1])/2)))

def evolve(r0,q,U,ev,w,pair,h,horizon,record,kind,out):
    dtype=np.float64 if kind=='double' else np.longdouble
    r=np.asarray(r0,dtype=dtype).copy()
    if kind=='even_extended':r=(r+r[:,::-1])/2
    r=s.normalize_to_Q(r,q);rstart=r.copy(); t=p.Tangent(np.asarray(r0,float),q)
    lu=splu(sparse.eye(t.N,format='csc')-h*t.A);n=int(round(horizon/h));every=max(1,int(round(record/h)))
    path=shape_path=trans_path=shift_path=shift_net=renorm_path=floor_path=0.;rows=[];amps=[];prev=r.copy()
    def rec(k):
        d,a,ar,st=fdiag(r,q,U,w,ev,pair);i,j=pair
        rows.append(dict(Q=q,branch=kind,dt=h,elapsed=32+k*h,extension_time=k*h,path=path,shape_path=shape_path,translation_path=trans_path,shift_path=shift_path,shift_net=shift_net,centroid_change=float(centroid(r,q)-centroid(rstart,q)),net_displacement=float(norm(r-rstart,q)),floor_path=floor_path,renorm_path=renorm_path,pair_ratio=float(abs(a[j])/max(abs(a[i]),1e-300)),**d))
        amps.extend(dict(Q=q,branch=kind,dt=h,elapsed=32+k*h,mode_index=l,eigenvalue=ev[l],signed_amplitude=x,arithmetic_probe=ar[l],state_probe=st[l],force_fraction=float(x*x/max(d['force']**2,1e-300))) for l,x in enumerate(a))
    rec(0)
    for k in range(1,n+1):
        F=v.field(r)[0]; u=np.asarray((r*w).ravel(),float);u/=np.linalg.norm(u); x=np.asarray((F*w).ravel(),float);x-=u*np.dot(u,x)
        yz=lu.solve(np.column_stack((x,u)));y,z=yz.T;den=np.dot(u,z)
        if abs(den)<1e-14:raise RuntimeError('Singular Schur complement')
        y-=z*np.dot(u,y)/den;raw=r+h*(y.reshape(r.shape)/w).astype(dtype);floored=s.tiny_floor(raw);pnew=s.normalize_to_Q(floored,q)
        if kind=='even_extended':pnew=s.normalize_to_Q((pnew+pnew[:,::-1])/2,q)
        d=pnew-r; mid=(pnew+r)/2;sp,az,shift=quotient(d,mid,q);path+=float(norm(d,q));shape_path+=float(sp);trans_path+=float(abs(az));shift_path+=float(abs(shift));shift_net+=float(shift);floor_path+=float(norm(floored-raw,q));renorm_path+=float(norm(pnew-floored,q));r=pnew
        if not np.isfinite(r).all() or abs(s.compute_Q(r)/q-1)>1e-11:raise RuntimeError('Charge or finite invariant failure')
        if k%every==0 or k==n:rec(k)
        if k%max(1,n//4)==0:print(f'Q{q} {kind} h={h:g}: {k}/{n}',flush=True)
    return pd.DataFrame(rows),pd.DataFrame(amps),r

def handover(df,am,pair):
    # Consecutive recorded points with margin above observed precision probes (not a rigorous uncertainty bound).
    i,j=pair; rows=[]
    for (branch,h),g in am.groupby(['branch','dt']):
        x=g.pivot(index='elapsed',columns='mode_index',values='signed_amplitude');ar=g.pivot(index='elapsed',columns='mode_index',values='arithmetic_probe');st=g.pivot(index='elapsed',columns='mode_index',values='state_probe');diff=abs(x[j])-abs(x[i]);noise=abs(ar[i])+abs(ar[j])+abs(st[i])+abs(st[j]);coverage=df[(df.branch==branch)&(df.dt==h)].set_index('elapsed').pair_coverage;ok=(diff>10*noise)&(diff>0)&(coverage>.95);valid=ok&ok.shift(-1,fill_value=False)&ok.shift(-2,fill_value=False);first=float(valid[valid].index[0]) if valid.any() else None
        # First crossing regardless of precision; interpolation only between adjacent samples.
        t=None
        for k in range(1,len(x)):
            if diff.iloc[k-1]<=0<diff.iloc[k]:t=float(x.index[k-1]+(x.index[k]-x.index[k-1])*(-diff.iloc[k-1])/(diff.iloc[k]-diff.iloc[k-1]));break
        rows.append(dict(branch=branch,dt=float(h),crossing_interpolated=t,first_three_probe_separated=first,initial_ratio=float(abs(x[j].iloc[0])/max(abs(x[i].iloc[0]),1e-300)),final_ratio=float(abs(x[j].iloc[-1])/max(abs(x[i].iloc[-1]),1e-300)),final_pair_amplitude=float(np.hypot(x[i].iloc[-1],x[j].iloc[-1]))))
    return rows

def case(q,args,out):
    out.mkdir(parents=True,exist_ok=True);r,rh,U,ev,names,w,A,a0,a32,auth=load(q);pair=pick_pair(a0,ev)
    print(f'Q{q} authenticated parent; pair={pair}, eigenvalues={ev[list(pair)]}',flush=True)
    predictions=modal_replay(q,A,ev,pair,out,args.horizon);tr=translation(r,q,U,ev,w,out)
    t=p.Tangent(r,q); drift=[float(np.linalg.norm(t.op(x)-e*x)) for x,e in zip(U.T,ev)];nx=U[:,tr['neutral_index']];nj=t.op(nx);nr=float(np.dot(nx,nj));tr.update(neutral_t32_rayleigh=nr,neutral_t32_ritz_residual=float(np.linalg.norm(nj-nr*nx)));print(f'Q{q} translation overlap={tr["translation_overlap_squared"]:.9g}; predictions={predictions}',flush=True)
    di,aa,ar,st=fdiag(r.astype(np.longdouble),q,U,w,ev,pair)
    report=dict(Q=q,classification=CLASS,diagnostics_only=args.diagnostics_only,horizon=args.horizon,dt=args.dt,record_every=args.record_every,**auth,pair=list(pair),pair_eigenvalues=ev[list(pair)].tolist(),mode_ids=names.tolist(),t32_ritz_residuals=drift,modal_crossing_predictions=predictions,translation=tr,initial_extended_diagnostics=di,environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,longdouble_mantissa_bits=int(np.finfo(np.longdouble).nmant+1)),limitations=['Frozen sampled v55 modes are local; no global stability certificate.','Modal extrapolation is conditional on frozen eigenvalues and does not constitute nonlinear observation.','Translation quotient is infinitesimal and path dependent, not exact global registration. Finite-domain symmetry breaking is not separated from discretization without new domains/grids.','Extended precision uses double sparse factors and solves; discrepancy probes are not certified error bounds.','Even branch suppresses every odd direction, not only translation.','Finite numerical relaxation time is not physical time or proof of infinite-time exhaustion.'])
    if not args.diagnostics_only:
        hist=[];amp=[];ends={}; configs=[('extended',h) for h in args.dt]+[('double',min(args.dt)),('even_extended',min(args.dt))]
        for kind,h in configs:
            g,a,end=evolve(r,q,U,ev,w,pair,h,args.horizon,args.record_every,kind,out);hist.append(g);amp.append(a);ends[f'{kind}_h{h:g}']=end
        df=pd.concat(hist,ignore_index=True);am=pd.concat(amp,ignore_index=True);df.to_csv(out/'field_history.csv',index=False);am.to_csv(out/'field_mode_amplitudes.csv',index=False);np.savez_compressed(out/'terminal_fields.npz',**ends)
        hc=handover(df,am,pair);pd.DataFrame(hc).to_csv(out/'handover_summary.csv',index=False);report['handover']=hc
        comparisons=[];keys=list(ends)
        for i,k in enumerate(keys):
            for j in range(i+1,len(keys)):
                l=keys[j];d=ends[k]-ends[l];sp,az,sh=quotient(d,(ends[k]+ends[l])/2,q);comparisons.append(dict(branch_a=k,branch_b=l,endpoint_distance=float(norm(d,q)),shape_distance=float(sp),translation_component=float(az),linearized_shift=float(sh)))
        pd.DataFrame(comparisons).to_csv(out/'endpoint_comparison.csv',index=False)
        summary=[]
        for (kind,h),g in df.groupby(['branch','dt']):
            a=g.iloc[-1];mid=g.iloc[np.argmin(abs(g.extension_time-args.horizon/2))];summary.append(dict(branch=kind,dt=float(h),initial_force=float(g.iloc[0].force),final_force=float(a.force),path=float(a.path),shape_path=float(a.shape_path),translation_path=float(a.translation_path),last_half_shape_path=float(a.shape_path-mid.shape_path),half_sample_elapsed=float(mid.elapsed),shift_net=float(a.shift_net),centroid_change=float(a.centroid_change),final_pair_ratio=float(a.pair_ratio),final_pair_coverage=float(a.pair_coverage),final_transverse_abs=float(a.transverse_abs),final_pair_transverse_abs=float(a.pair_transverse_abs),final_transverse_arithmetic_probe=float(a.transverse_arithmetic_probe),final_transverse_unsampled_action=float(a.transverse_unsampled_action),final_transverse_sampled_action=float(a.transverse_sampled_action),max_charge_relative_error=float(g.charge_relative_error.max())))
        pd.DataFrame(summary).to_csv(out/'continuation_summary.csv',index=False);report['continuation']=summary
        import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
        fig,ax=plt.subplots(2,2,figsize=(12,8),layout='constrained')
        for (kind,h),g in df.groupby(['branch','dt']):
            label=f'{kind} h={h:g}';ax[0,0].semilogy(g.elapsed,g.pair_ratio,label=label);ax[0,1].semilogy(g.elapsed,g.force,label=label);ax[1,0].semilogy(g.elapsed,np.maximum(g.transverse_abs,1e-30),label=label);ax[1,1].plot(g.elapsed,g.shape_path,label=label)
        ax[0,0].axhline(1,ls='--',color='gray');
        for a,title in zip(ax.ravel(),['Second/first modal amplitude','Force norm','Absolute transverse action','Accumulated local shape path']):a.set(xlabel='Numerical relaxation time from v55 start',title=title);a.grid(alpha=.2);a.legend(fontsize=7)
        fig.suptitle(f'W4 Q{q} — v56 discrimination');fig.savefig(out/'handover_shape.png',dpi=150);plt.close(fig)
    p.dump(out/'run_report.json',report);p.dump(out/'scientific_summary.json',report);(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes())
    (out/'SCIENTIFIC_REPORT.md').write_text('# V56 findings\n\n'+f'Q={q}; parent manifest {auth["parent_manifest_sha256"]}; pair {pair}, eigenvalues {ev[list(pair)].tolist()}.\n\nConditional crossings: {predictions}\n\nTranslation: {tr}\n\n'+(pd.DataFrame(report.get('handover',[])).to_string(index=False)+'\n\n'+pd.DataFrame(report.get('continuation',[])).to_string(index=False) if not args.diagnostics_only else 'Diagnostics only; nonlinear extension not executed.')+'\n\nLimitations:\n'+'\n'.join('- '+x for x in report['limitations'])+'\n')
    (out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.name}\n' for f in sorted(out.iterdir()) if f.is_file() and f.name!='output_sha256.txt'))
    print(f'V56 COMPLETE Q{q} {CLASS} diagnostics_only={args.diagnostics_only}',flush=True)

def selftest():
    import tempfile
    keys=('NR','NZ','R','Z','dR','dZ','RR','ZZ','n'); old={k:getattr(s,k) for k in keys}
    try:
        s.NR=12;s.NZ=14;s.R=np.linspace(.2,20,12);s.Z=np.linspace(-20,20,14);s.dR=s.R[1]-s.R[0];s.dZ=s.Z[1]-s.Z[0];s.RR,s.ZZ=np.meshgrid(s.R,s.Z,indexing='ij');s.n=4
        q=216;r=s.normalize_to_Q(s.tiny_floor(s.gaussian_ring()),q);z,zn=unit_z(r,q);sp,az,sh=quotient(z*1e-4,r,q);assert sp<1e-15 and abs(az-1e-4)<1e-15
        assert abs(crossing(np.array([2.,1.]),np.array([-.2,-.1]),(0,1))-np.log(2)/.1)<1e-12
        with tempfile.TemporaryDirectory() as d:
            t,U,ev,names,sp,e=p.spectrum(r,q,-.24,4,Path(d));pair=pick_pair(np.arange(len(ev))+1.,ev)
            for kind in ['extended','double','even_extended']:
                g,a,end=evolve(r,q,U,ev,t.w,pair,.05,.1,.05,kind,Path(d));assert len(g)==3 and abs(s.compute_Q(end)/q-1)<1e-12 and (g.shape_path<=g.path+1e-13).all()
            translation(r,q,U,ev,t.w,Path(d))
    finally:
        for k,x in old.items():setattr(s,k,x)
    print('V56 SELF TEST PASS: modal crossing, local quotient, precision branches, charge, translation perturbations',flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--out-dir',default='population_geometry_v56');ap.add_argument('--q',type=int,choices=[216,1269],action='append');ap.add_argument('--horizon',type=float,default=48.);ap.add_argument('--dt',type=float,nargs='+',default=[.2,.1,.05]);ap.add_argument('--record-every',type=float,default=.4);ap.add_argument('--diagnostics-only',action='store_true');ap.add_argument('--self-test',action='store_true');a=ap.parse_args()
    assert np.finfo(np.longdouble).nmant>np.finfo(np.float64).nmant,'Platform has no extended precision'
    assert a.horizon>0 and a.record_every>0 and len(a.dt)>0 and len(set(a.dt))==len(a.dt) and all(h>0 and abs(round(a.horizon/h)*h-a.horizon)<1e-10 for h in a.dt)
    selftest()
    if a.self_test:return
    s.n=4
    for q in sorted(set(a.q or [216,1269]),reverse=True):case(q,a,Path(a.out_dir)/f'W4_Q{q}')
if __name__=='__main__':main()
