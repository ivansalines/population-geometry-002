#!/usr/bin/env python3
"""Frozen ablation, restricted recovery, and perturbation bounds on v84 joint response banks."""
import argparse, hashlib, itertools, json, platform
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import null_space
import inspect_population_geometry_v83 as v83
ROOT=Path(__file__).resolve().parents[1]
KEY='Q group experiment geometry target_delta observable z target_channel'.split()
REGIONS=('slice','tail','whole'); CENTERS=(2,4,6,8); N=24
CC=[f'c{i}' for i in range(N)]; NORM=np.linalg.norm
MAN84='db0ab4df0f545de8bb9bcbd5393083ed8509eefd84ca94a8b6dc957e47312116'
MASKS=tuple(range(1,16)); SIGNS=np.array(list(itertools.product([-1.,1.],repeat=4)))
ERRORS=(.0001,.0003,.001,.003,.01,.03,.1); LIMITS=(.01,.05,.1)
def sha(b):return hashlib.sha256(b).hexdigest()
def authenticate(p,synthetic=False):
    p=Path(p); mf=(p/'output_sha256.txt').read_bytes()
    if not synthetic: assert sha(mf)==MAN84 and mf==(ROOT/'PARENT_V84_OUTPUT_SHA256.txt').read_bytes(),'Wrong v84 manifest'
    for line in mf.decode().splitlines():
        h,n=line.split('  ',1);assert sha((p/n).read_bytes())==h,n
    print('V84 AUTHENTICATED',len(mf.decode().splitlines()),sha(mf),flush=True);return sha(mf)
def ratio(a,b):return float(a/b) if b>0 else np.nan
def block_indices(mask):return np.array([i for i in range(N) if mask & (1<<(i//6))],int)
def factor(M):
    w,V=np.linalg.eigh((M+M.T)*.5);scale=max(w[-1],1e-300)
    if w[0]<-1e-10*scale:raise ValueError('Indefinite Gram')
    R=np.sqrt(np.maximum(w,0))[:,None]*V.T
    return R,float(w[0]/scale),float(NORM(R.T@R-M)/max(NORM(M),1e-300))
def unpack(rows):
    assert len(rows)==300 and len(set(zip(rows.row,rows.col)))==300
    i,j=rows.row.to_numpy(int),rows.col.to_numpy(int);M=[]
    for col in ('complement','target'):
        g=np.zeros((N,N));g[i,j]=rows[col];g[j,i]=rows[col];M.append(g)
    return M

def metric(c,a,F,T,baseline=None):
    out=dict(input_norm=NORM(c),target_gain=abs(a@c),target_efficiency=ratio(abs(a@c),NORM(a)),**dict(zip(CC,c)))
    for r in REGIONS:
        n=NORM(F[r]@c);t=NORM(T[r]@c)
        out.update({r+'_complement_norm':n,r+'_target_norm':t,r+'_leakage':ratio(n,t)})
        if baseline is not None:out[r+'_target_retention']=ratio(t,baseline[r+'_target_norm'])
    return out

def recover(mask,c,a,F,T,region,e):
    ids=block_indices(mask); aa=a[ids]; cap=ratio(NORM(aa),NORM(a))
    if cap<e-1e-13:return None,cap,'infeasible_capacity'
    u=aa/NORM(aa); Z=null_space(u[None,:]); b,d=v83.frontier(F[region][:,ids],T[region][:,ids],u,Z,min(1.,e/cap)); x=np.zeros(N);x[ids]=b
    # Retain a feasible masked-parent or pure adjoint if better. Never confuse deletion with redesign.
    candidates=[(x,d['optimizer_status'])];adj=np.zeros(N);adj[ids]=u;candidates.append((adj,'adjoint_fallback'))
    p=np.zeros(N);p[ids]=c[ids]
    if NORM(p)>0:
        p/=NORM(p)
        if abs(a@p)/NORM(a)>=e-2e-10:candidates.append((p,'masked_parent_fallback'))
    def obj(y):return ratio(NORM(F[region]@y[0]),NORM(T[region]@y[0]))
    x,stat=min((y for y in candidates if abs(a@y[0])/NORM(a)>=e-2e-8 and NORM(T[region]@y[0])>0),key=obj)
    if a@x<0:x=-x
    return x,cap,stat

def robustness(c,a,F,T,r):
    # Block multiplicative gain errors, no normalization; all 16 corners for a rigorous-in-exact-arithmetic numerator maximum.
    U=np.column_stack([F[r][:,6*i:6*i+6]@c[6*i:6*i+6] for i in range(4)])
    V=np.column_stack([T[r][:,6*i:6*i+6]@c[6*i:6*i+6] for i in range(4)])
    n=U.sum(1);t=V.sum(1);nn=NORM(n);tn=NORM(t)
    if tn==0:return [],[]
    # A projection on the nominal target gives a lower bound for all perturbations in the box.
    tv=t/tn; slope=float(np.sum(abs(tv@V))); a_parts=np.array([a[6*i:6*i+6]@c[6*i:6*i+6] for i in range(4)])
    cn=NORM(F[r],2);ct=NORM(T[r],2);s=NORM(c); a0=abs(a@c); out=[]; radii=[]
    for e in ERRORS:
        vv=1+e*SIGNS; ns=NORM(U@vv.T,axis=0);ts=NORM(V@vv.T,axis=0);rr=np.divide(ns,ts,out=np.full_like(ns,np.inf),where=ts>0);k=int(np.argmax(rr));lower=max(0.,tn-e*slope); ball_lower=max(0.,tn-e*s*ct)
        out.append(dict(error=e,nominal_leakage=nn/tn,vertex_max_leakage=float(rr[k]),vertex_min_target_retention=float(ts.min()/tn),box_upper_leakage=float(ns.max()/lower) if lower>0 else np.inf,box_target_lower_retention=lower/tn,box_slice_gain_lower_efficiency=max(0.,a0-e*sum(abs(a_parts)))/NORM(a),worst_vertex=''.join('+' if q>0 else '-' for q in SIGNS[k]),ball_upper_leakage=(nn+e*s*cn)/ball_lower if ball_lower>0 else np.inf,ball_target_lower_retention=ball_lower/tn))
    # Triangle bound for block box is more conservative than corner max, but yields an explicit safe radius.
    bs=sum(NORM(U[:,i]) for i in range(4))
    for L in LIMITS:
        margin=L*tn-nn
        radii.append(dict(leakage_limit=L,nominal_leakage=nn/tn,nominal_meets_limit=bool(margin>=0),box_safe_radius=max(0.,margin/(bs+L*slope)) if bs+L*slope>0 else np.nan,ball_safe_radius=max(0.,margin/(s*(cn+L*ct))) if s*(cn+L*ct)>0 else np.nan))
    return out,radii

def analyze(p,subset=False,levels=(.1,.5),all_regions=False):
    bank=pd.read_csv(p/'bank_matrices.csv');gram=pd.read_csv(p/'gram_matrices.csv');front=pd.read_csv(p/'frontier.csv');front=front[front.min_efficiency.isin(levels)]
    if subset:
        syn=(front.Q==0).all()
        front=front[(front.target_channel==0)&(front.z==(10 if syn else 14))&(front.geometry=='reference')&front.target_delta.isin([.036,.024] if syn else [.036,.006])]
    bmap={k:g for k,g in bank.groupby(KEY[:-1],sort=False)};gmap={k:g for k,g in gram.groupby(KEY+['region'],sort=False)}
    out={n:[] for n in ('replay','ablation','recovery','network','robustness','radii','factor_checks')}
    for idx,(key,rows) in enumerate(front.groupby(KEY,sort=False)):
        md=dict(zip(KEY,key));j=int(key[-1]);b=bmap[key[:-1]];A=np.zeros((6,N));A[b.output_channel.to_numpy(int),((b.source_center.to_numpy(int)-2)//2)*6+b.input_channel.to_numpy(int)]=b.coefficient;assert len(b)==144
        a=A[j];F={};T={}
        for r in REGIONS:
            G,H=unpack(gmap[key+(r,)]);F[r],neg,err=factor(G);T[r],neg2,err2=factor(H)
            if r=='slice':
                assert NORM(H-np.outer(a,a))/max(NORM(H),1e-300)<1e-10
                T[r]=a[None,:]
            out['factor_checks'].append(dict(**md,measurement_region=r,complement_min_relative_eigenvalue=neg,target_min_relative_eigenvalue=neg2,complement_reconstruction_error=err,target_reconstruction_error=err2))
        for row in rows.itertuples(index=False):
            c=np.array([getattr(row,n) for n in CC]);base=metric(c,a,F,T);meta=dict(**md,region=row.region,min_efficiency=row.min_efficiency,parent_optimizer_status=row.optimizer_status)
            assert abs(NORM(c)-1)<1e-9
            for r in REGIONS:
                for kind,R in [('complement',F[r]),('target',T[r])]:
                    v=base[r+'_'+kind+'_norm'];ref=getattr(row,r+'_'+kind+'_norm');scale=max(NORM(R,2),1e-300)
                    out['replay'].append(dict(**meta,measurement_region=r,component=kind,reconstructed_norm=v,archived_norm=ref,relative_error=ratio(abs(v-ref),ref),bank_scaled_error=abs(v-ref)/scale))
                    U=np.column_stack([R[:,6*i:6*i+6]@c[6*i:6*i+6] for i in range(4)]);G=U.T@U;diag=np.trace(G)
                    for i,k in itertools.combinations(range(4),2):out['network'].append(dict(**meta,measurement_region=r,component=kind,center_a=CENTERS[i],center_b=CENTERS[k],cross_squared=2*G[i,k],cross_over_diagonal=ratio(2*G[i,k],diag),pair_cosine=ratio(G[i,k],np.sqrt(max(0.,G[i,i]*G[k,k]))),diagonal_a=G[i,i],diagonal_b=G[k,k]))
                rob,rad=robustness(c,a,F,T,r)
                out['robustness'].extend(dict(**meta,measurement_region=r,**x) for x in rob);out['radii'].extend(dict(**meta,measurement_region=r,**x) for x in rad)
            for mask in MASKS:
                ids=block_indices(mask);x=np.zeros(N);x[ids]=c[ids];m=metric(x,a,F,T,base);cap=ratio(NORM(a[ids]),NORM(a));out['ablation'].append(dict(**meta,mask=mask,kept_count=mask.bit_count(),kept_centers=' '.join(str(CENTERS[i]) for i in range(4) if mask&(1<<i)),capacity=cap,normalized_efficiency=ratio(m['target_efficiency'],m['input_norm']),**m))
                if mask==15 or (row.region!='whole' and not all_regions):continue
                x,cap,stat=recover(mask,c,a,F,T,row.region,row.min_efficiency)
                rec=dict(**meta,mask=mask,kept_count=mask.bit_count(),capacity=cap,feasible=x is not None,recovery_status=stat)
                if x is not None:rec.update(metric(x,a,F,T,base))
                out['recovery'].append(rec)
        if idx%20==0:print('V85 BANK TARGET',idx+1,'/',front.groupby(KEY).ngroups,flush=True)
    return {k:pd.DataFrame(v) for k,v in out.items()}

def test():
    rng=np.random.default_rng(85);a=rng.normal(size=N);c=rng.normal(size=N);c/=NORM(c);F={r:rng.normal(size=(8,N)) for r in REGIONS};T={r:rng.normal(size=(4,N)) for r in REGIONS}
    for r in REGIONS:
        rows,rad=robustness(c,a,F,T,r)
        for rr in rows:
            e=rr['error'];q=rng.uniform(-e,e,(2000,4));X=c[:,None]*(1+np.repeat(q,6,axis=1).T);ratio_=NORM(F[r]@X,axis=0)/NORM(T[r]@X,axis=0)
            assert np.max(ratio_)<=rr['box_upper_leakage']+1e-12
            assert rr['vertex_max_leakage']<=rr['box_upper_leakage']+1e-12
        R,_,err=factor(F[r].T@F[r]);assert err<1e-12 and abs(NORM(R@c)-NORM(F[r]@c))<1e-12
    x,cap,status=recover(1,c,a,F,T,'whole',.1);assert x is not None and abs(a@x)/NORM(a)>=.1-1e-9 and NORM(x[6:])==0
    # Exact cancellation between two independent source blocks; target is preserved.
    f=np.zeros((1,N));t=f.copy();f[0,[0,6]]=1;t[0,[0,6]]=[1,-1];c=np.zeros(N);c[[0,6]]=[1,-1];c/=NORM(c)
    ro,ra=robustness(c,t[0],{'whole':f},{'whole':t},'whole');assert abs(ro[4]['vertex_max_leakage']-.01)<1e-12
    print('V85 FACTOR, ABLATION, RECOVERY AND ROBUSTNESS TEST PASS',flush=True)
def write_manifest(out):
    (out/'output_sha256.txt').write_text(''.join(f'{sha(x.read_bytes())}  {x.name}\n' for x in sorted(out.iterdir()) if x.is_file() and x.name!='output_sha256.txt'))
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parent-v84',default='population_geometry_v84');ap.add_argument('--out-dir',default='population_geometry_v85');ap.add_argument('--subset',action='store_true');ap.add_argument('--self-test',action='store_true');ap.add_argument('--all-regions-recovery',action='store_true');args=ap.parse_args();test();p=ROOT/'tests/v84_preflight/synthetic' if args.self_test else Path(args.parent_v84);manifest=authenticate(p,args.self_test);out=Path(args.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    d=analyze(p,args.subset or args.self_test,all_regions=args.all_regions_recovery)
    for k,v in d.items():v.to_csv(out/(k+'.csv'),index=False)
    mx=float(d['replay'].bank_scaled_error.max());assert mx<1e-7,mx
    rec=d['recovery'];assert (rec.loc[rec.feasible,'target_efficiency']>=rec.loc[rec.feasible,'min_efficiency']-2e-8).all()
    rep=dict(classification='FINITE_RADIAL_STATIC_COOPERATIVE_ABLATION_ROBUSTNESS_DIAGNOSTIC_ONLY',arguments=vars(args),parent_manifest=manifest,rows={k:len(v) for k,v in d.items()},max_bank_scaled_replay_error=mx,max_relative_replay_error=float(d['replay'].relative_error.max()),max_gram_reconstruction_error=float(d['factor_checks'][['complement_reconstruction_error','target_reconstruction_error']].max().max()),recovery_status_counts=rec.recovery_status.value_counts().to_dict(),environment=dict(python=platform.python_version(),numpy=np.__version__),limitations=['Static regular orthogonal odd response only; six modes at four fixed compact source centers; all 400 outputs in archived Grams for real data.','Gram factor reconstructed from CSV in float64; QR factors were not archived. Small eigenvalues and ratios near zero may be numerically unresolved.','Frozen ablation does not renormalize; recovery uses unit source norm and original joint absolute slice gain floor.','Box upper bound uses maximum numerator over 16 vertices and projection-based lower denominator; vertex ratio is only a sampled lower estimate of worst case. Ball bound uses operator norms. Bounds are mathematical inequalities evaluated in floating point, not interval certificates.','Recovery is a feasible candidate with optimizer diagnostic, not global certificate. Default recovery only for whole-optimized parent rows.','No nonlinear feedback or time dynamics. Independent solve is optional separate script.'])
    (out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'SCIENTIFIC_REPORT.md').write_text('# v85 Cooperative source ablation and robustness\n\n'+json.dumps(rep,indent=2)+'\n\n## Median frozen global leakage by retained source count\n'+d['ablation'].query('region=="whole"').groupby(['Q','target_channel','min_efficiency','kept_count']).whole_leakage.median().to_string()+'\n');write_manifest(out);print('V85 COMPLETE',rep,flush=True)
if __name__=='__main__':main()
