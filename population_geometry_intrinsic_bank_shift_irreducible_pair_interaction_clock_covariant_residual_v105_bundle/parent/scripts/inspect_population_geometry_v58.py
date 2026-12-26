#!/usr/bin/env python3
"""V58: boundary-tail scaling, residual-aware translation neutrality and core spectral subspaces."""
import argparse, hashlib, io, json, math, platform, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.linalg import eigh_tridiagonal
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
from scipy.sparse import eye
from scipy.sparse.linalg import splu
import inspect_population_geometry_v57 as v57
ROOT=Path(__file__).resolve().parents[1]
PREFIX='population_geometry_v57/'
PARENT='389c66e3f41684bfba9e1ace74894d326171b71ef4b76ebbdd93b2707a3421bb'
CLASS='FINITE_DOMAIN_TAIL_SCALING_AND_CORE_SPECTRAL_SUBSPACE_DIAGNOSTIC_ONLY'
OLD=set(v57.DEFAULT)
for e in (25,50,75,150):
    for bc in ('N','D'):
        v57.CASES[f'add{e}_{bc}']=(e,1,bc,1)
v57.CASES['add50_axial2']=(50,2,'N',1)
DEFAULT=['base','dirichlet','add25_N','add25_D','add50_N','add50_D','add75_N','add75_D','extend10','extend10_dirichlet','add150_N','add150_D','extend20','axial2','add50_axial2','extend10_axial2']
SPECTRAL=['base','dirichlet','add50_N','extend10','extend10_dirichlet','add150_N','extend20','axial2','extend10_axial2']
WINDOWS={216:[('primary',-.105,-.06),('secondary',-.20,-.115),('secondary_wide',-.28,-.115)],1269:[('pair',-.26,-.19),('pair_wide',-.30,-.18)]}
CORES=(8.,12.,16.,19.)

def sha(x): return hashlib.sha256(x).hexdigest()
def authenticate(z):
    m=z.read(PREFIX+'output_sha256.txt');assert sha(m)==PARENT
    lines=m.decode().splitlines();assert len(lines)==110
    for l in lines:
        h,p=l.split('  ',1);assert sha(z.read(PREFIX+p))==h,p
    print('V58 PARENT AUTHENTICATED: 110 output files',flush=True)
def read_np(z,q,c,name):
    with np.load(io.BytesIO(z.read(PREFIX+f'W4_Q{q}/{c}/{name}')),allow_pickle=False) as a:return {k:a[k].copy() for k in a.files}
def read_report(z,q,c):return json.loads(z.read(PREFIX+f'W4_Q{q}/{c}/run_report.json'))
def state(z,q,c):
    g=v57.grids(q,c);a=read_np(z,q,c,'equilibrated_field.npz');assert np.allclose(a['R'],g.R,rtol=0,atol=1e-12) and np.allclose(a['z_positive'],g.z,rtol=0,atol=1e-12)
    r=a['rho_even_half'].astype(np.longdouble);assert r.shape==g.shape and abs(g.ip(r,r)-1)<1e-12
    return g,r

def vacuum(g,lam):
    # Eigenpairs of the radial vacuum mass operator in weighted coordinates.
    diag=-g.rad.diagonal()+1+16/g.R**2;off=-g.rad.diagonal(1)
    mu,V=eigh_tridiagonal(diag,off,select='i',select_range=(0,3));V[:,0]*=np.sign(np.sum(V[:,0]));k2=mu-float(lam);assert min(k2)>0
    k=np.arccosh(1+g.dz*g.dz*k2/2)/g.dz
    return mu,V,k

def tail(g,r,lam):
    mu,V,k=vacuum(g,lam);L=float(g.z[-1]+g.dz/2);d=L-g.z
    # Radial projection uses the same weighted half-grid measure without axial cell width.
    radial=np.sqrt(4*np.pi*g.R*g.dr/g.q);p=V.T@(radial[:,None]*np.asarray(r,float));s=1 if g.bc=='N' else -1
    rows=[];profile=[]
    for i,x in enumerate(g.z):
        profile.append(dict(z=x,face_distance=d[i],radial_slice_norm=float(np.linalg.norm(radial*np.asarray(r[:,i],float))),ground_projection=p[0,i],mode1_projection=p[1,i],mode2_projection=p[2,i],mode3_projection=p[3,i]))
    for lo,hi in ((.5,3.),(1.,5.),(2.,8.)):
        take=(d>=lo)&(d<=hi)&(p[0]>0);dd=d[take];y=p[0,take];assert len(y)>4
        # Incoming amplitude at the face, including reflected outgoing branch.
        def fit(kk):
            b=np.exp(kk*dd)+s*np.exp(-kk*dd);lv=np.log(y)-np.log(b);a=np.mean(lv);return float(np.mean((lv-a)**2)),float(np.exp(a))
        opt=minimize_scalar(lambda kk:fit(kk)[0],bounds=(.5*k[0],1.5*k[0]),method='bounded',options={'xatol':1e-12})
        err,A=fit(k[0]);ef,af=fit(opt.x)
        rows.append(dict(window_min=lo,window_max=hi,n_points=len(y),mu0=mu[0],mu1=mu[1],vacuum_edge=float(lam)-mu[0],kappa_continuous=np.sqrt(mu[0]-float(lam)),kappa_discrete=k[0],kappa_fitted=opt.x,incoming_face_amplitude=A,incoming_face_amplitude_free=af,log_rms_fixed=np.sqrt(err),log_rms_free=np.sqrt(ef),max_rho_in_window=float(np.max(r[:,take])),higher_channel_ratio=float(np.linalg.norm(p[1:,take])/np.linalg.norm(y))))
    return rows,profile

def odd_eval(g,r,x):
    _,lam=g.force_raw(r);x=x/np.sqrt(g.ip(x,x));J=g.lap(x,'odd')+(lam-1-16/g.R.astype(np.longdouble)[:,None]**2+2*r-1.5*r*r)*x;ray=g.ip(x,J);res=J-ray*x
    return x,ray,res,g.norm(res)

def odd_polish(g,r,x,steps=4):
    # Mixed precision defect correction with a safely shifted inverse, not a global eigenvalue proof.
    x,ray,res,n=odd_eval(g,r,x);rows=[dict(iteration=0,rayleigh=float(ray),residual=n,accepted=True)]
    _,lam=g.force(r);shift=float(ray)+.001;lu=splu(g.matrix(r,lam,'odd')-shift*eye(g.N,format='csc'))
    for i in range(1,steps+1):
        d=g.unpack(lu.solve(g.pack(res))).astype(np.longdouble);xx,rr,rs,nn=odd_eval(g,r,x-d);ok=nn<n
        rows.append(dict(iteration=i,rayleigh=float(rr),residual=nn,accepted=bool(ok)))
        if not ok:break
        x,ray,res,n=xx,rr,rs,nn
    del lu
    return x,float(ray),n,rows

def core_vectors(g,U,core):
    # Common physical radial grid and original positive axial nodes; same quadrature for both cases.
    z0=np.linspace(-20,20,400)[200:];zz=z0[z0<=core];assert len(g.R)==400
    a=U.reshape(*g.shape,-1)/g.w[:,:,None]
    if np.array_equal(g.z[:len(zz)],zz):v=a[:,:len(zz)]
    else:
        z=np.r_[-g.z[::-1],g.z];v=CubicSpline(z,np.concatenate((a[:,::-1],a),axis=1),axis=1)(zz)
    w=np.sqrt(4*np.pi*g.R[:,None]*g.dr*(z0[1]-z0[0])/g.q)
    return (v*w[:,:,None]).reshape(-1,U.shape[1])

def orth(A):
    U,s,_=np.linalg.svd(A,full_matrices=False);keep=s>max(s[0]*1e-8,1e-14) if len(s) else []
    return U[:,keep],s

def window_indices(ev,lo,hi):return np.flatnonzero((ev>=lo)&(ev<=hi))

def spectrum(g,r,q):
    wins=WINDOWS[q];lo=min(x[1] for x in wins);hi=max(x[2] for x in wins)
    # Multiple local shifts; expanded interval and an independent near-edge shift.
    shifts=[(lo+hi)/2,lo+.005,hi-.005];ev,U,raw=v57.eigen(g,r,'even',shifts,12)
    o=np.argsort(ev);ev=ev[o];U=U[:,o];u=g.pack(r);u/=np.linalg.norm(u);A=g.matrix(r,g.force(r)[1],'even')
    res=[]
    for e,x in zip(ev,U.T):
        y=A@x;y-=u*(u@y);res.append(np.linalg.norm(y-e*x))
    # Coverage is a local nearest-Ritz diagnostic only; not an inertia count.
    cov={}
    for name,l,h in wins:
        ds=[]
        for sig in shifts:
            vals=[abs(a['eigenvalue']-sig) for a in raw if a['shift']==sig and a['residual']<1e-7]
            if len(vals)==12:ds.append(max(vals)-max(abs(l-sig),abs(h-sig)))
        cov[name]=max(ds) if ds else None
    return ev,U,np.array(res),raw,cov

def compare(q,c,g,ev,U,ref,anchor):
    gr,er,Ur,_,_=ref;rows=[];details=[]
    for name,lo,hi in WINDOWS[q]:
        ix=window_indices(ev,lo,hi);ir=window_indices(er,lo,hi)
        for core in CORES:
            if not len(ix) or not len(ir):continue
            M=core_vectors(g,U[:,ix],core);B=core_vectors(gr,Ur[:,ir],core);Qm,sm=orth(M);Qb,sb=orth(B);S=np.linalg.svd(Qb.T@Qm,compute_uv=False);S=np.clip(S,0,1)
            anc=core_vectors(gr,anchor,core);anc/=np.linalg.norm(anc,axis=0);p=np.sum((Qm.T@anc)**2,axis=0)
            rows.append(dict(Q=q,case=c,window=name,lower=lo,upper=hi,core=core,base_count=len(ir),target_count=len(ix),base_rank=Qb.shape[1],target_rank=Qm.shape[1],min_cos2=float(min(S)**2),max_angle_deg=float(np.degrees(np.arccos(min(S)))),base_to_target=float(np.sum(S*S)/Qb.shape[1]),target_to_base=float(np.sum(S*S)/Qm.shape[1]),anchor1_core_capture=float(p[0]),anchor2_core_capture=float(p[1]),base_restriction_min_sv=float(min(sb)),target_restriction_min_sv=float(min(sm))))
            for i,j in enumerate(ix):details.append(dict(Q=q,case=c,window=name,core=core,eigenvalue=ev[j],core_norm_squared=float(np.sum(M[:,i]**2))))
    return rows,details

def scaling(df):
    rows=[];fits=[]
    for (q,bc,dz),d in df.groupby(['Q','boundary','dZ']):
        d=d.sort_values('axial_face');d=d[d.case!='radial2'];valid=d[d.sign_reliable & (d.incoming_face_amplitude>0)];
        for a,b in zip(d.to_dict('records'),d.to_dict('records')[1:]):
            dl=b['axial_face']-a['axial_face'];
            if dl<=0:continue
            use=bool(a['sign_reliable'] and b['sign_reliable']);s=lambda x,y:math.log(x/y)/dl
            rows.append(dict(Q=q,boundary=bc,dZ=dz,left=a['case'],right=b['case'],delta_L=dl,kappa_mean=(a['kappa_discrete']+b['kappa_discrete'])/2,tail_exponent=s(a['incoming_face_amplitude'],b['incoming_face_amplitude']),comm_exponent=s(a['commutator'],b['commutator']),lambda_exponent=s(abs(a['rayleigh']),abs(b['rayleigh'])) if use else np.nan,lambda_over_comm_exponent=s(abs(a['rayleigh']),abs(b['rayleigh']))/s(a['commutator'],b['commutator']) if use and a['commutator']!=b['commutator'] else np.nan,both_sign_reliable=use))
        for name,x,y in [('comm_vs_L',d.axial_face,d.commutator),('tail_vs_L',d.axial_face,d.incoming_face_amplitude),('lambda_vs_L',valid.axial_face,abs(valid.rayleigh)),('lambda_vs_comm',np.log(valid.commutator),abs(valid.rayleigh)),('lambda_vs_tail',np.log(valid.incoming_face_amplitude),abs(valid.rayleigh))]:
            if len(x)<2:continue
            x=np.asarray(x,float);y=np.log(np.asarray(y,float));sl,ic=np.polyfit(x,y,1);loo=[]
            if len(x)>2:
                for i in range(len(x)):loo.append(np.polyfit(np.delete(x,i),np.delete(y,i),1)[0])
            fits.append(dict(Q=q,boundary=bc,dZ=dz,fit=name,n=len(x),slope=sl,intercept=ic,log_rms=float(np.sqrt(np.mean((y-sl*x-ic)**2))),loo_min=min(loo) if loo else np.nan,loo_max=max(loo) if loo else np.nan))
    return rows,fits

def pair_boundary(df):
    rows=[]
    for (q,L,dz),a in df.groupby(['Q','axial_face','dZ']):
        if set(a.boundary)!={'N','D'}:continue
        n=a[a.boundary=='N'].iloc[0];d=a[a.boundary=='D'].iloc[0];s=(n.rayleigh-d.rayleigh)/2;mid=(n.rayleigh+d.rayleigh)/2;err=(n.residual+d.residual)/2
        rows.append(dict(Q=q,axial_face=L,dZ=dz,N=n.rayleigh,D=d.rayleigh,antisymmetric_split=s,common_shift=mid,split_residual_bound=err,split_resolved=abs(s)>10*err,split_over_mean_tail_squared=s/((n.incoming_face_amplitude**2+d.incoming_face_amplitude**2)/2)))
    return rows

def selftest():
    g=v57.Grid(np.linspace(.2,6,12),(np.arange(40)+.5)*.2,(6-.2)/11,.2,216,'N');mu,V,k=vacuum(g,.6);d=g.z[-1]+g.dz/2-g.z;A=1e-5;rad=np.sqrt(4*np.pi*g.R*g.dr/g.q);r=(V[:,0]/rad)[:,None]*(A*(np.exp(k[0]*d)+np.exp(-k[0]*d)))[None,:];t,_=tail(g,r,.6);assert abs(t[0]['incoming_face_amplitude']/A-1)<1e-10 and abs(t[0]['kappa_fitted']-k[0])<1e-6
    # exact spectrum of small symmetric odd operator, test defect correction against perturbed eigenvector
    r=g.normalize(np.exp(-((g.R[:,None]-3)**2+g.z**2)/2).astype(np.longdouble));ev,U,_=v57.eigen(g,r,'odd',[.02],3);rng=np.random.default_rng(58);x=g.unpack(U[:,0]+1e-9*rng.normal(size=g.N)).astype(np.longdouble);_,_,_,rr=odd_eval(g,r,x);_,_,n,rows=odd_polish(g,r,x);assert n<rr
    M=np.eye(5)[:,:2];Q,s=orth(M);assert np.allclose(np.linalg.svd(Q.T@Q,compute_uv=False),1)
    print('V58 SELF TEST PASS: reflected vacuum tail, mixed precision odd defect correction, subspace SVD',flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out-dir',default='population_geometry_v58');p.add_argument('--q',type=int,choices=[216,1269],action='append');p.add_argument('--cases',nargs='+',choices=DEFAULT,default=DEFAULT);p.add_argument('--spectral-cases',nargs='*',choices=DEFAULT,default=SPECTRAL);p.add_argument('--parent-only',action='store_true');p.add_argument('--no-polish',action='store_true');p.add_argument('--self-test',action='store_true');p.add_argument('--tol',type=float,default=2e-12);p.add_argument('--max-newton',type=int,default=12);a=p.parse_args();selftest()
    if a.self_test:return
    assert np.finfo(np.longdouble).nmant>np.finfo(float).nmant
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir()), 'Use a fresh output directory';out.mkdir(parents=True,exist_ok=True);summary=[];tailrows=[];sub=[];detail=[];spectral=[]
    with zipfile.ZipFile(ROOT/'inputs/parent_v57_outputs.zip') as z:
        authenticate(z)
        for q in sorted(set(a.q or [216,1269]),reverse=True):
            gb,rb=state(z,q,'base');anchor=read_np(z,q,'base','matched_modes.npz')['even_pair'];ref=None
            cases=[c for c in a.cases if not a.parent_only or c in OLD];spec=set(a.spectral_cases)&set(cases)
            if spec:
                eb,Ub,resb,rawb,covb=spectrum(gb,rb,q);ref=(gb,eb,Ub,resb,covb)
            for c in cases:
                d=out/f'W4_Q{q}'/c;d.mkdir(parents=True,exist_ok=True);g=v57.grids(q,c)
                if c in OLD:
                    g,r=state(z,q,c);rep=read_report(z,q,c);status=rep['relaxation_status'];comm=rep['translation_commutator'];chain=rep['translation_chain'];x=g.unpack(read_np(z,q,c,'matched_modes.npz')['odd_translation']).astype(np.longdouble);source='parent_v57'
                else:
                    r=v57.transfer(gb.full(rb),g);r,hist,status=v57.relax(g,r,a.tol,a.max_newton);pd.DataFrame(hist).to_csv(d/'relaxation.csv',index=False);source='new_stationary_solve'
                    if status!='TARGET_REACHED':raise RuntimeError(f'{q} {c}: {status}; no spectrum at failed equilibrium')
                    tr,prof,zv=v57.translation(g,r);comm=tr[0]['commutator_norm'];chain=tr[0]['chain_norm'];pd.DataFrame(tr).to_csv(d/'translation_defect.csv',index=False)
                    ev,U,raw=v57.eigen(g,r,'odd',[.02],6);j=np.argmax(abs(U.T@zv));x=g.unpack(U[:,j]).astype(np.longdouble)
                F,lam=g.force_raw(r);assert status=='TARGET_REACHED' and g.norm(F)<=a.tol;xx,ry,res,n=odd_eval(g,r,x)
                if not a.no_polish:xx,ray,n2,ph=odd_polish(g,r,x)
                else:ray,n2,ph=float(ry),n,[dict(iteration=0,rayleigh=float(ry),residual=n,accepted=True)]
                pd.DataFrame(ph).to_csv(d/'odd_polish.csv',index=False);tr,profile=tail(g,r,lam);pd.DataFrame(profile).to_csv(d/'tail_profile.csv',index=False);pd.DataFrame(tr).to_csv(d/'tail_windows.csv',index=False)
                np.savez_compressed(d/'field_and_translation.npz',rho_even_half=r,translation_odd_half=xx,R=g.R,z_positive=g.z)
                t=tr[1];L=float(g.z[-1]+g.dz/2);row=dict(Q=q,case=c,source=source,boundary=g.bc,axial_face=L,dZ=g.dz,NR=len(g.R),NZ=2*len(g.z),force=g.norm(F),charge_error=float(abs(g.ip(r,r)-1)),multiplier=float(lam),commutator=comm,chain=chain,rayleigh_initial=float(ry),residual_initial=n,rayleigh=ray,residual=n2,sign_reliable=bool(abs(ray)>10*n2),abs_lambda_upper=abs(ray)+n2,abs_lambda_lower=max(abs(ray)-n2,0),lambda_over_tail_squared=ray/t['incoming_face_amplitude']**2,**t);summary.append(row);tailrows.extend([dict(Q=q,case=c,**v) for v in tr]);
                if c in spec:
                    ev,U,res,raw,cov=(eb,Ub,resb,rawb,covb) if c=='base' else spectrum(g,r,q);pd.DataFrame(raw).to_csv(d/'local_ritz.csv',index=False);np.savez_compressed(d/'even_window_modes.npz',eigenvalues=ev,weighted_vectors=U,weight=g.w,R=g.R,z_positive=g.z,residuals=res)
                    ss,dd=compare(q,c,g,ev,U,ref,anchor);sub.extend(ss);detail.extend(dd)
                    for i,e in enumerate(ev):spectral.append(dict(Q=q,case=c,eigenvalue=e,residual=res[i],vacuum_edge=t['vacuum_edge'],distance_above_edge=e-t['vacuum_edge'],core12_mass=float(np.sum(U[:,i].reshape(g.shape)[:,g.z<=12]**2))))
                    for row2 in ss:row2['target_window_coverage_margin']=cov[row2['window']];row2['base_window_coverage_margin']=covb[row2['window']]
                print(f'Q{q} {c}: L={L:.5f} k={t["kappa_discrete"]:.8f} tail={t["incoming_face_amplitude"]:.3e} lambda={ray:.6e} res={n2:.3e} reliable={abs(ray)>10*n2}',flush=True)
                pd.DataFrame(summary).to_csv(out/'case_comparison.csv',index=False)
    df=pd.DataFrame(summary);rs,fs=scaling(df);pb=pair_boundary(df)
    for name,arr in [('tail_window_comparison',tailrows),('adjacent_scaling',rs),('scaling_fits',fs),('boundary_pair',pb),('subspace_comparison',sub),('window_core_mass',detail),('even_spectrum',spectral)]:
        if arr:pd.DataFrame(arr).to_csv(out/(name+'.csv'),index=False)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,2,figsize=(11,4.5),layout='constrained')
    for (q,bc),d in df.groupby(['Q','boundary']):
        d=d[np.isclose(d.dZ,40/399)].sort_values('axial_face');label=f'Q{q} {bc}';ok=d.sign_reliable
        ax[0].semilogy(d.axial_face,d.incoming_face_amplitude,'o-',label=label);ax[1].semilogy(d.axial_face[ok],abs(d.rayleigh[ok]),'o-',label=label);ax[1].semilogy(d.axial_face[~ok],d.abs_lambda_upper[~ok],'v',mfc='none',label=label+' unresolved' if (~ok).any() else None)
    for x,title in zip(ax,['Incoming vacuum ground-channel amplitude','Translation eigenvalue magnitude (open triangles: upper limits)']):x.set(xlabel='Axial boundary face L',title=title);x.grid(alpha=.3);x.legend(fontsize=7)
    fig.savefig(out/'tail_scaling.png',dpi=150);plt.close(fig)
    limitations=['Finite radial domain and axial cell discretization; vacuum edge is the axial infinite-domain threshold at fixed radial discretization, not a full continuum certificate.','Odd residual inclusion is local; sign-reliable threshold is ten times the residual, not an exact eigenvalue bound on a globally tracked branch.','Mixed precision defect correction, not arbitrary precision.','Core-restricted spectral comparison does not imply full-domain eigenvector equivalence; local Ritz coverage is diagnostic, not inertia certification.','Fixed spectral windows are chosen from v57; window-rank changes and small restriction singular values must be reported.','No physical-time dynamics or infinite-time exhaustion inference.']
    report=dict(classification=CLASS,parent_manifest=PARENT,cases=len(summary),subspace_rows=len(sub),scaling_fits=len(fs),limitations=limitations,environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),arguments=vars(a))
    v57.dump(out/'run_report.json',report);scientific=dict(report,case_results=json.loads(df.to_json(orient='records',double_precision=15)),fit_results=json.loads(pd.DataFrame(fs).to_json(orient='records',double_precision=15)),boundary_pairs=json.loads(pd.DataFrame(pb).to_json(orient='records',double_precision=15)),subspace_results=json.loads(pd.DataFrame(sub).to_json(orient='records',double_precision=15)));v57.dump(out/'scientific_summary.json',scientific);(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'SCIENTIFIC_REPORT.md').write_text('# V58 results\n\n'+df[['Q','case','axial_face','kappa_discrete','kappa_fitted','incoming_face_amplitude','rayleigh','residual','sign_reliable']].to_string(index=False)+'\n\n## Fits\n'+pd.DataFrame(fs).to_string(index=False)+'\n\n## Limitations\n'+'\n'.join('- '+x for x in limitations)+'\n')
    (out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V58 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
