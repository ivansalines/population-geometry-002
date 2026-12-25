#!/usr/bin/env python3
"""Perturbation-aware design on authenticated v84 joint Gram banks; v85 replay."""
import argparse,json,platform,itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize,brentq
import inspect_population_geometry_v85 as v85
ROOT=v85.ROOT; KEY=v85.KEY; CC=v85.CC; N=24; NORM=np.linalg.norm
ERRORS=(.0003,.001,.003,.01,.03); LEVELS=(.1,.5); MODELS=('block','ball'); SIGNS=v85.SIGNS
MAN85='b779989ccd0e1b84f4e1873462d504a6590df32fd9175f6642b681aa9b5195df'
def authenticate85(p):
    p=Path(p); b=(p/'output_sha256.txt').read_bytes(); assert v85.sha(b)==MAN85 and b==(ROOT/'PARENT_V85_OUTPUT_SHA256.txt').read_bytes()
    for h,n in (s.split('  ',1) for s in b.decode().splitlines()):assert v85.sha((p/n).read_bytes())==h,n
    print('V85 AUTHENTICATED',len(b.decode().splitlines()),flush=True)
def corners(e):return 1+e*np.repeat(SIGNS,6,axis=1)
def gain(c,u,e,model):return float(u@c-e) if model=='ball' else float(np.min(corners(e)@(u*c)))
def unit(c):return c/max(NORM(c),1e-300)
def repair(c,u,e,model,eta):
    c=unit(c);c=c if u@c>=0 else -c
    if gain(c,u,e,model)>=eta-1e-12:return c
    if gain(u,u,e,model)<eta:return None
    t=brentq(lambda t:gain(unit((1-t)*c+t*u),u,e,model)-eta,0,1,xtol=1e-14)
    return unit((1-t)*c+t*u)
def upper(c,F,T,u,e,model):
    t=T@c;tn=NORM(t);n=NORM(F@c);v=t/max(tn,1e-300)
    if model=='ball':num=n+e*NORM(F,2);den=tn-e*NORM(T,2)
    else:
        C=corners(e)*c;num=NORM(F@C.T,axis=0).max();den=np.min(v@T@C.T)
    return float(num/den) if den>0 else np.inf,float(den),gain(c,u,e,model)
def objective_design(c0,F,T,u,e,model,eta):
    """Feasible multistart bound minimization. Fixed projection epigraph, then update projection."""
    c0=repair(c0,u,e,model,eta)
    if c0 is None:return None,'infeasible_capacity',0
    # Common scaling preserves the ratio; scale numerator separately for optimizer conditioning.
    sf=max(NORM(F,2),1e-300);st=max(NORM(T,2),1e-300);F=F/sf;T=T/st
    C=corners(e) if model=='block' else np.ones((1,N));g=C*u if model=='block' else u[None,:];gmin=eta+(e if model=='ball' else 0)
    best=c0; bestv=upper(best,F,T,u,e,model)[0]; it=0; success=False
    # Retain repaired nominal, adjoint, and two projected convex-domain local updates.
    adj=repair(u,u,e,model,eta); av=upper(adj,F,T,u,e,model)[0]
    if av<bestv:best,bestv=adj,av
    for _ in range(3):
        c=best;v=unit(T@c); D=C*(v@T); off=e if model=='ball' else 0.
        mats=np.array([F*q for q in C]); H=np.einsum('kij,kil->kjl',mats,mats)
        def ns(x):return np.sqrt(np.maximum(np.einsum('i,kij,j->k',x,H,x),0))
        def fun(x):return x[-2]/max(x[-1],1e-15)
        def jac(x):return np.r_[np.zeros(N),1/max(x[-1],1e-15),-x[-2]/max(x[-1],1e-15)**2]
        def cons(x):
            c=x[:N];return np.r_[1-c@c,g@c-gmin,x[-2]-ns(c)-off,D@c-off-x[-1]]
        def cj(x):
            c=x[:N];m=len(C);z=np.zeros((1+len(g)+2*m,N+2));z[0,:N]=-2*c;z[1:1+len(g),:N]=g;k=1+len(g);z[k:k+m,:N]=-np.einsum('kij,j->ki',H,c)/np.maximum(ns(c),1e-15)[:,None];z[k:k+m,-2]=1;z[k+m:,:N]=D;z[k+m:,-1]=-1;return z
        start=np.r_[c,ns(c).max()+off,max(1e-12,(D@c).min()-off)]
        opt=minimize(fun,start,jac=jac,method='SLSQP',bounds=[(None,None)]*N+[(0,None),(1e-12,None)],constraints=[{'type':'ineq','fun':cons,'jac':cj}],options={'maxiter':160,'ftol':2e-11});it+=opt.nit
        if np.all(np.isfinite(opt.x)) and NORM(opt.x[:N])>0:
            y=repair(opt.x[:N],u,e,model,eta)
            if y is not None:
                val=upper(y,F,T,u,e,model)[0]
                if val<bestv-1e-12:best,bestv=y,val;success=success or opt.success
                else:break
        else:break
    return best,('slsqp_candidate' if success else 'retained_feasible_candidate'),it

def trust_max(H,c,e):
    """Numerical primal/dual bracket of max (c+d)^T H (c+d), ||d||<=e.
    Handles hard case; dual is upper estimate in exact arithmetic, not interval arithmetic.
    """
    w,V=np.linalg.eigh((H+H.T)*.5);b=w*(V.T@c);const=float(c@H@c);l0=max(0.,w[-1]);scale=max(abs(w).max(),NORM(b)/max(e,1e-300),1e-300);tol=scale*1e-13
    # Evaluate an interior dual point; a singular hard case can be recovered by completing top eigenspace.
    low=l0+tol
    def dn(l):return NORM(b/(l-w))
    if dn(low)>e:
        hi=low+scale
        while dn(hi)>e:hi=l0+2*(hi-l0)
        lam=brentq(lambda l:dn(l)-e,low,hi,xtol=max(scale*1e-14,1e-300),rtol=1e-14)
    else:lam=low
    x=b/(lam-w);xn=NORM(x)
    if xn<e and w[-1]>0 and lam-l0<=tol*1.01:
        # fill the remaining radius in the top eigenvector, sign chosen to increase linear term
        x[-1]=np.copysign(np.sqrt(max(0.,e*e-np.dot(x[:-1],x[:-1]))),b[-1] if b[-1]!=0 else 1.)
    if NORM(x)>e:x*=e/NORM(x)
    d=V@x;pr=float((c+d)@H@(c+d));du=float(const+lam*e*e+np.sum(b*b/(lam-w)))
    return pr,max(pr,du),d

def ball_bracket(c,F,T,e,up):
    """Bracket worst leakage with trust-region quadratic tests and explicit witness."""
    lo=NORM(F@c)/NORM(T@c); hi=up; witness=np.zeros(N);G=F.T@F;H=T.T@T
    if not np.isfinite(hi):return lo,hi,witness
    # dual <= 0 implies the ratio bound, provided target norm never vanishes.
    for _ in range(26):
        r=(lo+hi)/2;p,d,w=trust_max(G-r*r*H,c,e);val=v85.ratio(NORM(F@(c+w)),NORM(T@(c+w)))
        if val>lo:lo=val;witness=w
        if d<=0:hi=max(lo,r)
        elif p<=0 and val<=lo and hi-lo<1e-8:break
        if hi-lo<2e-8*max(1.,hi):break
    return float(lo),float(hi),witness

def evaluate(c,F,T,u,e,model):
    up,den,gn=upper(c,F,T,u,e,model)
    if model=='block':
        cs=corners(e)*c;rat=NORM(F@cs.T,axis=0)/np.maximum(NORM(T@cs.T,axis=0),1e-300);i=int(np.argmax(rat));lo=float(rat[i]);tight=up;w=cs[i]-c;label=''.join('+' if s>0 else '-' for s in SIGNS[i])
    else:lo,tight,w=ball_bracket(c,F,T,e,up);label='trust_region_witness'
    return dict(nominal_leakage=v85.ratio(NORM(F@c),NORM(T@c)),nominal_efficiency=float(u@c),guaranteed_efficiency=gn,upper_leakage=up,tight_upper_leakage=tight,witness_leakage=lo,target_lower_norm=den,witness_label=label,witness_norm=NORM(w),witness_efficiency=float(u@(c+w)),**dict(zip(CC,c)),**dict(zip([f'd{i}' for i in range(N)],w)))
def analyze(p,subset=False,channels=(0,1),errors=ERRORS):
    bank=pd.read_csv(p/'bank_matrices.csv');gram=pd.read_csv(p/'gram_matrices.csv');front=pd.read_csv(p/'frontier.csv');front=front[(front.region=='whole')&front.min_efficiency.isin(LEVELS)&front.target_channel.isin(channels)]
    if subset:
        syn=(front.Q==0).all();front=front[(front.target_channel==0)&(front.z==(10 if syn else 14))&(front.geometry=='reference')&front.target_delta.isin([.036] if syn else [.036,.006])]
        if not syn:front=front[front.group=='base']
    bmap={k:g for k,g in bank.groupby(KEY[:-1],sort=False)};gmap={k:g for k,g in gram.groupby(KEY+['region'],sort=False)};out=[];checks=[]
    for ix,(key,rows) in enumerate(front.groupby(KEY,sort=False)):
        md=dict(zip(KEY,key));b=bmap[key[:-1]];A=np.zeros((6,N));A[b.output_channel.to_numpy(int),((b.source_center.to_numpy(int)-2)//2)*6+b.input_channel.to_numpy(int)]=b.coefficient;u=unit(A[int(key[-1])]);G,H=v85.unpack(gmap[key+('whole',)]);F,neg,err=v85.factor(G);T,neg2,err2=v85.factor(H)
        for row in rows.itertuples(index=False):
            c=unit(np.array([getattr(row,n) for n in CC]));c=c if u@c>=0 else -c;eta=row.min_efficiency;nom=v85.ratio(NORM(F@c),NORM(T@c));checks.append(dict(**md,min_efficiency=eta,archived_nominal=row.whole_leakage,reconstructed_nominal=nom,absolute_error=abs(nom-row.whole_leakage),gram_error=max(err,err2),min_relative_eigenvalue=min(neg,neg2)))
            for model in MODELS:
                for e in errors:
                    meta=dict(**md,min_efficiency=eta,error=e,model=model,max_slice_gain=float(NORM(A[int(key[-1])])) )
                    base=repair(c,u,e,model,eta);assert base is not None
                    x,st,it=objective_design(c,F,T,u,e,model,eta);assert x is not None
                    for name,y,status in [('nominal',c,'archived'),('gain_repaired',base,'gain_repaired'),('robust',x,st)]:
                        ev=evaluate(y,F,T,u,e,model);out.append(dict(**meta,strategy=name,status=status,iterations=it if name=='robust' else 0,meets_gain=ev['guaranteed_efficiency']>=eta-2e-9,**ev))
        if ix%5==0:print('V86 BANK',ix+1,'/',front.groupby(KEY).ngroups,flush=True)
    return pd.DataFrame(out),pd.DataFrame(checks)
def test():
    rng=np.random.default_rng(86); F=rng.normal(size=(8,N));T=rng.normal(size=(5,N));u=unit(rng.normal(size=N));c=unit(u+rng.normal(size=N)*.1)
    for model in MODELS:
        e=.03;eta=.5;x,_,_=objective_design(c,F,T,u,e,model,eta);base=repair(c,u,e,model,eta);ev=evaluate(x,F,T,u,e,model);assert ev['guaranteed_efficiency']>=eta-2e-9 and ev['upper_leakage']<=upper(base,F,T,u,e,model)[0]+1e-8
        E=rng.uniform(-e,e,(2000,4));D=x[:,None]*np.repeat(E,6,axis=1).T if model=='block' else rng.normal(size=(N,2000));D=D if model=='block' else D/NORM(D,axis=0)*e*rng.uniform(0,1,2000)
        Y=x[:,None]+D;assert np.max(NORM(F@Y,axis=0)/NORM(T@Y,axis=0))<=ev['tight_upper_leakage']+1e-9
    # hard case and negative definite interior maxima
    for H,c,e,expected in [(np.diag([3.,1.]),np.zeros(2),.2,.12),(-np.eye(2),np.array([.1,0]),.2,0.)]:
        p,d,w=trust_max(H,c,e);assert p<=expected+1e-9 and d>=expected-1e-9 and abs(p-expected)<1e-9 and d-p<1e-8
    print('V86 ROBUST DESIGN AND TRUST REGION TEST PASS',flush=True)
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parent-v84',default='population_geometry_v84');ap.add_argument('--parent-v85',default='population_geometry_v85');ap.add_argument('--out-dir',default='population_geometry_v86');ap.add_argument('--subset',action='store_true');ap.add_argument('--self-test',action='store_true');ap.add_argument('--channels',type=int,nargs='+',default=[0,1]);ap.add_argument('--errors',type=float,nargs='+',default=list(ERRORS));args=ap.parse_args();test();p=ROOT/'tests/v84_preflight/synthetic' if args.self_test else Path(args.parent_v84);manifest=v85.authenticate(p,args.self_test)
    if not args.self_test:authenticate85(args.parent_v85)
    assert all(0<e<=.1 for e in args.errors) and all(0<=j<6 for j in args.channels)
    out=Path(args.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    d,ch=analyze(p,args.subset or args.self_test,tuple(args.channels),args.errors);r=d[d.strategy=='robust'];b=d[d.strategy=='gain_repaired'];assert r.meets_gain.all() and b.meets_gain.all() and np.all(r.upper_leakage.to_numpy()<=b.upper_leakage.to_numpy()+1e-8);assert (d.witness_leakage<=d.tight_upper_leakage+1e-8).all()
    d.to_csv(out/'robust_frontier.csv',index=False);ch.to_csv(out/'parent_replay.csv',index=False);rep=dict(classification='FINITE_RADIAL_STATIC_PERTURBATION_AWARE_FEASIBLE_DESIGN_DIAGNOSTIC_ONLY',arguments=vars(args),parent_v84_manifest=manifest,parent_v85_manifest=None if args.self_test else MAN85,rows={'robust_frontier':len(d),'parent_replay':len(ch)},robust_status_counts=r.status.value_counts().to_dict(),max_nominal_replay_error=float(ch.absolute_error.max()),max_gram_error=float(ch.gram_error.max()),max_ball_bracket_gap=float((d.loc[(d.model=='ball') & np.isfinite(d.tight_upper_leakage),'tight_upper_leakage']-d.loc[(d.model=='ball') & np.isfinite(d.tight_upper_leakage),'witness_leakage']).max()),unbounded_upper_rows=int((~np.isfinite(d.upper_leakage)).sum()),limitations=['Static projected odd regular response, fixed radial resolution and states.','Unit nominal source norm; disturbed sources not renormalized.','Whole-domain complement objective and robust signed slice gain constraint.','Feasible design minimizing conservative bound via local SLSQP, no global design certificate.','Block bound uses 16 vertices for numerator and a target projection for denominator; vertex ratio is lower witness only.','Ball trust-region primal/dual ratio bracket is a floating-point diagnostic, not interval certification; design minimizes triangle bound, not exact adversarial ratio.','Parent v85 authenticated for provenance; Gram and nominal coefficients from v84.'])
    (out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'SCIENTIFIC_REPORT.md').write_text('# v86 Perturbation-aware compensation\n\n'+json.dumps(rep,indent=2)+'\n\n## Median ratios by model and strategy\n'+d.groupby(['Q','target_channel','model','error','strategy']).upper_leakage.median().to_string()+'\n');v85.write_manifest(out);print('V86 COMPLETE',rep,flush=True)
if __name__=='__main__':main()
