#!/usr/bin/env python3
"""Constrained mobility frontiers on authenticated v82 finite-bank Gram matrices."""
import argparse, hashlib, json, platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.linalg import null_space
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parents[1]
MAN82='afeeeae220c26793afa516a591d151693391376ceeae7be95f75617ec501235f'
KEY='Q group experiment geometry target_delta source_center z separation observable'.split()
REGIONS=('slice','tail','whole'); LEVELS=(.01,.025,.05,.1,.125,.2,.3,.5,.75,.9,1.); CUTS=(1e-12,1e-10,1e-8,1e-6); EPS=np.finfo(float).eps

def sha(b):return hashlib.sha256(b).hexdigest()
def authenticate(p,synthetic=False):
    p=Path(p); mf=(p/'output_sha256.txt').read_bytes()
    if not synthetic:
        assert sha(mf)==MAN82, 'Unexpected v82 manifest'
        assert mf==(ROOT/'PARENT_V82_OUTPUT_SHA256.txt').read_bytes()
    for line in mf.decode().splitlines():
        h,n=line.split('  ',1); assert sha((p/n).read_bytes())==h,n
    print('V82 AUTHENTICATED',len(mf.decode().splitlines()),sha(mf),flush=True)
    return sha(mf)
def psd(M):
    w,V=np.linalg.eigh((M+M.T)/2); scale=max(float(w[-1]),1e-300)
    if w[0]<-1e-10*scale:raise ValueError(f'Indefinite Gram {w[0]/scale}')
    return np.sqrt(np.maximum(w,0))[:,None]*V.T,w,V,scale

def trsolve(A,b,r):
    """Global minimizer of v^T A v+2 b^T v on ||v||<=r; KKT multiplier."""
    if r==0:return np.zeros_like(b),0.
    w,V=np.linalg.eigh((A+A.T)/2); q=V.T@b
    scale=max(np.max(abs(w)),np.linalg.norm(q)/max(r,1e-300),1e-300)
    w=w/scale;q=q/scale; low=max(0.,-w[0]); d=w+low
    tol=32*EPS*max(1.,np.max(abs(w)),low); active=d>tol
    u=np.zeros_like(q);u[active]=-q[active]/d[active]
    if np.linalg.norm(q[~active])<=tol*max(1.,r) and np.linalg.norm(u)<=r:
        if low>0 and np.any(~active):u[np.flatnonzero(~active)[0]]=np.sqrt(max(0.,r*r-u@u))
        return V@u,low*scale
    def fun(t):
        with np.errstate(over='ignore'):return np.linalg.norm(q/np.maximum(d+t,1e-300))-r
    hi=max(1.,np.linalg.norm(q)/r)
    while fun(hi)>0:hi*=2
    t=brentq(fun,0.,hi,xtol=1e-30,rtol=8*EPS,maxiter=300)
    u=-q/np.maximum(d+t,1e-300)
    if np.linalg.norm(u)>r:u*=r/np.linalg.norm(u)
    return V@u,(low+t)*scale

def qmin(M,u,Z,r):
    A=Z.T@M@Z;b=Z.T@M@u;v,lam=trsolve(A,b,r);x=u+Z@v
    grad=A@v+b+lam*v; eigmin=np.linalg.eigvalsh(A)[0]+lam; val=float(x@M@x)
    lower=val-4*r*np.linalg.norm(grad)-max(0.,lam*(r*r-v@v))-4*r*r*max(0.,-eigmin)
    return x,val,lower,lam,float(np.linalg.norm(grad))

def frontier(Cf,Tf,u,Z,e):
    """Fractional quadratic trust-region iteration; feasible unit input returned."""
    cs=max(np.linalg.norm(Cf,2)**2,1e-300);ts=max(np.linalg.norm(Tf,2)**2,1e-300)
    F=Cf/np.sqrt(cs);G=Tf/np.sqrt(ts); C=F.T@F; T=G.T@G
    r=np.sqrt(max(0.,1/e**2-1));x=u.copy()
    def ratio(x):
        n=np.linalg.norm(F@x)**2;d=np.linalg.norm(G@x)**2
        return n/d if d>0 else np.inf
    best=ratio(x); it=0
    if e<1 and np.isfinite(best):
        for it in range(1,81):
            v,_,_,_,_=qmin(C-best*T,u,Z,r); q=ratio(v)
            if not np.isfinite(q) or q>=best*(1-2e-12):
                if q<best:x,best=v,q
                break
            x,best=v,q
    if e==1:lower=best;gap=0.;tmin=float(u@T@u);grad=0.
    else:
        _,_,lb,_,grad=qmin(C-best*T,u,Z,r); _,_,tmin,_,_=qmin(T,u,Z,r)
        pad=256*EPS*(1+r*r)*(1+abs(best))
        lower=max(0.,best+min(0.,lb-pad)/tmin) if tmin>pad else 0.
        lower=min(best,lower);gap=best-lower
    x=x/np.linalg.norm(x)
    return x,dict(iterations=it,ratio_lower_estimate=float(lower*cs/ts),ratio_gap_estimate=float(gap*cs/ts),target_floor_scaled=float(tmin),stationarity=float(grad),optimizer_status='numerically_resolved' if np.isfinite(best) and gap<=max(1e-7*best,1e-12) else 'bound_loose')

def unpack(rows):
    i=rows.row.to_numpy(int);j=rows.col.to_numpy(int);assert len(rows)==21 and len(set(zip(i,j)))==21
    mats={}
    for n in ('slice_complement','tail_complement','whole_complement','tail_target','whole_target'):
        M=np.zeros((6,6));M[i,j]=rows[n];M[j,i]=rows[n];mats[n]=M
    return mats

def metrics(c,A,F,T,j):
    y=A@c;g=abs(y[j]);a=np.linalg.norm(A[j]);
    def rat(x,z):return x/z if z>0 else np.nan
    vals=dict(target_gain=g,target_efficiency=rat(g,a),input_norm=np.linalg.norm(c),visible_leakage=rat(np.linalg.norm(np.delete(y,j)),g),**{f'c{i}':c[i] for i in range(6)},**{f'y{i}':y[i] for i in range(6)})
    for reg in REGIONS:
        cn=np.linalg.norm(F[reg]@c);tn=np.linalg.norm(T[reg]@c); vals.update({reg+'_leakage':rat(cn,tn),reg+'_target_norm':tn,reg+'_complement_norm':cn,reg+'_complement_scaled':rat(cn,np.linalg.norm(F[reg],2)),reg+'_target_scaled':rat(tn,np.linalg.norm(T[reg],2))})
    return vals

def analyze(p,levels,subset=False):
    bank=pd.read_csv(p/'bank_matrices.csv');gram=pd.read_csv(p/'gram_matrices.csv');sel=pd.read_csv(p/'selection.csv');co=pd.read_csv(p/'coefficients.csv')
    if subset:
        def pick(d):
            syn=bool((d.Q==0).all()); return d[(d.source_center==(6 if syn else 8))&(d.z==(10 if syn else 14))&(d.observable=='regular_orthogonal_odd')&d.target_delta.isin([.036,.024] if syn else [.036,.006])]
        bank,gram,sel,co=map(pick,(bank,gram,sel,co))
    bmap={k:g for k,g in bank.groupby(KEY,sort=False)}; cmap={k:g for k,g in co.groupby(KEY+['target_channel'],sort=False)}; smap={k:g for k,g in sel.groupby(KEY+['target_channel'],sort=False)}
    front=[];spectra=[];nulls=[];replay=[];free=[];matched=[];overlap=[]
    for idx,(key,rows) in enumerate(gram.groupby(KEY+['target_channel'],sort=False)):
        j=int(key[-1]);meta=dict(zip(KEY+['target_channel'],key));g=bmap[key[:-1]];A=np.zeros((6,6));A[g.output_channel.to_numpy(int),g.input_channel.to_numpy(int)]=g.coefficient;assert len(g)==36
        a=A[j];an=np.linalg.norm(a);assert an>0;u=a/an;Z=null_space(u[None,:]);m=unpack(rows);F={};T={};eig={}
        for reg in REGIONS:
            F[reg],w,V,scale=psd(m[reg+'_complement']);T[reg]=(a[None,:] if reg=='slice' else psd(m[reg+'_target'])[0]);eig[reg]=(w,V,scale)
        for reg in REGIONS:
            w,V,scale=eig[reg]
            for i in range(6):spectra.append(dict(**meta,region=reg,eigen_index=i,eigenvalue=w[i],relative_eigenvalue=w[i]/scale,target_alignment=abs(V[:,i]@u),**{f'v{k}':V[k,i] for k in range(6)}))
            for cut in CUTS:
                N=V[:,w<=cut*scale];cap=np.linalg.norm(N.T@u); c=N@(N.T@u)/cap if cap>1e-15 else None
                nulls.append(dict(**meta,region=reg,relative_eigen_cutoff=cut,dimension=N.shape[1],slice_capacity=cap,negative_eigenvalue_count=int(np.sum(w<0)),**(metrics(c,A,F,T,j) if c is not None else {})))
                S=F[reg].T@F[reg]+T[reg].T@T[reg];sw,sv=np.linalg.eigh(S);mask=sw>cut*max(sw[-1],1e-300);W=sv[:,mask]/np.sqrt(sw[mask]);G=T[reg]@W;ew,ev=np.linalg.eigh(G.T@G);c=W@ev[:,-1];c/=np.linalg.norm(c);c*=1 if a@c>=0 else -1
                free.append(dict(**meta,region=reg,total_relative_cutoff=cut,total_rank=int(mask.sum()),target_fraction=max(0.,min(1.,ew[-1])),**metrics(c,A,F,T,j)))
            for e in levels:
                c,diag=frontier(F[reg],T[reg],u,Z,e);mm=metrics(c,A,F,T,j);assert mm['target_efficiency']>=e-2e-8
                front.append(dict(**meta,region=reg,min_efficiency=e,**diag,**mm))
        for r1,r2 in [('slice','tail'),('tail','whole'),('slice','whole')]:
            w1,V1,s1=eig[r1];w2,V2,s2=eig[r2]
            for cut in CUTS:
                N1=V1[:,w1<=cut*s1];N2=V2[:,w2<=cut*s2];sv=np.linalg.svd(N1.T@N2,compute_uv=False)
                overlap.append(dict(**meta,region_a=r1,region_b=r2,relative_eigen_cutoff=cut,dimension_a=N1.shape[1],dimension_b=N2.shape[1],min_eigenvector_abs_cosine=abs(V1[:,0]@V2[:,0]),principal_cosine_max=float(sv[0]) if len(sv) else np.nan,principal_cosine_min=float(sv[-1]) if len(sv) else np.nan,subspace_overlap_squared=float(np.sum(sv**2))))
        for r in cmap[key].itertuples(index=False):
            c=np.array([getattr(r,f'c{i}') for i in range(6)]);vals=metrics(c,A,F,T,j);ref=smap[key];ref=ref[ref.method==r.method].iloc[0]
            replay.append(dict(**meta,method=r.method,**vals,reference_target_efficiency=ref.target_efficiency,reference_slice_leakage=ref.slice_leakage,reference_tail_leakage=ref.tail_leakage,reference_whole_leakage=ref.whole_leakage))
        # Compare with v82 at exactly the same slice efficiency; retain the feasible parent if numerics do not improve it.
        for reg in REGIONS:
            method='slice_ridge' if reg=='slice' else 'tail_ridge'
            base=cmap[key].query('method==@method').iloc[0];bc=base[[f'c{i}' for i in range(6)]].to_numpy(float);bm=metrics(bc,A,F,T,j);e=bm['target_efficiency']
            if not np.isfinite(e) or e<1e-6:continue
            c,diag=frontier(F[reg],T[reg],u,Z,min(e,1.));mm=metrics(c,A,F,T,j);col=reg+'_leakage';fallback=not np.isfinite(mm[col]) or mm[col]>bm[col]
            if fallback:mm=bm;diag['optimizer_status']='parent_fallback';diag['ratio_gap_estimate']=np.nan
            matched.append(dict(**meta,region=reg,method=method,min_efficiency=e,parent_objective_leakage=bm[col],improvement_factor=bm[col]/mm[col] if mm[col]>0 else np.nan,**diag,**mm))
        if idx%240==0:print('V83 BANK TARGET',idx+1,'/',len(gram)//21,flush=True)
    return {k:pd.DataFrame(v) for k,v in dict(frontier=front,spectra=spectra,nullspaces=nulls,unconstrained=free,parent_replay=replay,matched_parent=matched,nullspace_overlap=overlap).items()}

def test():
    rng=np.random.default_rng(83)
    v,l=trsolve(np.diag([-2.,1.]),np.array([0.,.3]),1.);assert abs(np.linalg.norm(v)-1)<1e-12 and abs(l-2)<1e-12 and abs(v[1]+.1)<1e-12
    u=np.array([1.,0.]);Z=np.array([[0.],[1.]]);F=np.array([[1.,-2.]]);T=u[None,:]
    c,d=frontier(F,T,u,Z,.8);assert np.linalg.norm(F@c)<1e-10 and abs(u@c)>=.8
    c,d=frontier(F,T,u,Z,.95);assert abs(u@c-.95)<1e-10
    for _ in range(20):
        F=rng.normal(size=(4,3));T=rng.normal(size=(3,3));u=np.array([1.,0.,0.]);Z=np.eye(3)[:,1:];e=.4;c,d=frontier(F,T,u,Z,e);rr=np.linalg.norm(F@c)**2/np.linalg.norm(T@c)**2
        theta=np.linspace(0,2*np.pi,1000);rad=np.linspace(0,np.sqrt(1/e**2-1),100);v=np.stack([np.ones((len(rad),len(theta))),rad[:,None]*np.cos(theta),rad[:,None]*np.sin(theta)],-1).reshape(-1,3);q=np.sum((v@F.T)**2,axis=1)/np.sum((v@T.T)**2,axis=1);assert rr<=q.min()+1e-9,(rr,q.min())
    print('V83 ANALYTIC AND DENSE GRID TEST PASS',flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parent-v82',default='population_geometry_v82');ap.add_argument('--out-dir',default='population_geometry_v83');ap.add_argument('--levels',type=float,nargs='+',default=LEVELS);ap.add_argument('--subset',action='store_true');ap.add_argument('--self-test',action='store_true');args=ap.parse_args();assert all(0<e<=1 for e in args.levels) and len(set(args.levels))==len(args.levels)
    test();p=ROOT/'tests/v82_synthetic' if args.self_test else Path(args.parent_v82);manifest=authenticate(p,args.self_test);out=Path(args.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    data=analyze(p,sorted(args.levels),args.subset)
    f=data['frontier'];keys=KEY.copy();keys.remove('geometry');keys+=['target_channel','region','min_efficiency'];cols=['target_efficiency','target_gain','slice_leakage','tail_leakage','whole_leakage']+[f'c{i}' for i in range(6)];m=f[f.geometry=='reference'][keys+cols].merge(f[f.geometry=='coarse'][keys+cols],on=keys,suffixes=('_ref','_coarse'),validate='one_to_one')
    if len(m):
        m['direction_cosine']=sum(m[f'c{i}_ref']*m[f'c{i}_coarse'] for i in range(6));m['target_gain_relative_error']=abs(m.target_gain_ref-m.target_gain_coarse)/m.target_gain_ref
        for reg in REGIONS:m[reg+'_leakage_difference']=m[reg+'_leakage_coarse']-m[reg+'_leakage_ref']
    data['mesh_comparison']=m
    f['objective_leakage']=np.select([f.region=='slice',f.region=='tail'],[f.slice_leakage,f.tail_leakage],default=f.whole_leakage)
    diff=f.sort_values('min_efficiency').groupby(KEY+['target_channel','region']).objective_leakage.diff()
    monotonic=dict(min_difference=float(diff.min()),violations_gt_1e_8=int((diff<-1e-8).sum()))
    for n,df in data.items():df.to_csv(out/(n+'.csv'),index=False)
    rep=dict(classification='FINITE_RADIAL_STATIC_RESTRICTED_BANK_MOBILITY_FRONTIER_DIAGNOSTIC_ONLY',arguments=vars(args),parent_v82_manifest=manifest,rows={k:len(v) for k,v in data.items()},optimizer_status_counts=f.optimizer_status.value_counts().to_dict(),monotonicity=monotonic,environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),limitations=['Six fixed source modes per axial center; no cross-center or nonlinear optimization.','Frontier uses normalized slice target efficiency, even for tail/whole objective.','Finite Gram eigendecomposition; tiny negative eigenvalues clipped; lower estimates are floating-point diagnostics, not interval certificates.','Unconstrained quotient restricted to resolved total Gram support at four cutoffs.','No new physical solves in this script; optional independent replay script. Matched parent comparison skips efficiencies below 1e-6; parent fallback is flagged.','Fixed radial resolution; static fixed trace and multiplier.'])
    (out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'SCIENTIFIC_REPORT.md').write_text('# v83 mobility frontier\n\n'+json.dumps(rep,indent=2)+'\n\n## Median objective leakage by region and threshold\n'+f.assign(objective_leakage=np.select([f.region=='slice',f.region=='tail'],[f.slice_leakage,f.tail_leakage],default=f.whole_leakage)).groupby(['Q','observable','region','min_efficiency']).objective_leakage.median().to_string()+'\n');(out/'output_sha256.txt').write_text(''.join(f'{sha(x.read_bytes())}  {x.name}\n' for x in sorted(out.iterdir()) if x.is_file() and x.name!='output_sha256.txt'));print('V83 COMPLETE',rep['rows'],rep['optimizer_status_counts'],flush=True)
if __name__=='__main__':main()
