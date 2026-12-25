#!/usr/bin/env python3
"""Local adversarial exchange on authenticated v84/v86 banks."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
import inspect_population_geometry_v86 as v86
v85=v86.v85; ROOT=v86.ROOT; KEY=v86.KEY; CC=v86.CC; N=24; norm=np.linalg.norm
D=[f'd{i}' for i in range(N)]
def authenticate86(p,synthetic=False):
    b=(p/'output_sha256.txt').read_bytes()
    if not synthetic: assert b==(ROOT/'PARENT_V86_OUTPUT_SHA256.txt').read_bytes()
    for h,n in (s.split('  ',1) for s in b.decode().splitlines()):assert v85.sha((p/n).read_bytes())==h,n
    print('V86 AUTHENTICATED',len(b.decode().splitlines()),v85.sha(b),flush=True)
def oracle(c,F,T,u,e):
    up,den,gn=v86.upper(c,F,T,u,e,'ball')
    if not np.isfinite(up):
        _,du,_=v86.trust_max(-T.T@T,c,e)
        if du<0:den=np.sqrt(-du);up=(norm(F@c)+e*norm(F,2))/den
    if not np.isfinite(up):return None
    lo,hi,w=v86.ball_bracket(c,F,T,e,up)
    return dict(nominal_leakage=norm(F@c)/norm(T@c),nominal_efficiency=float(u@c),guaranteed_efficiency=gn,upper_leakage=up,tight_upper_leakage=hi,witness_leakage=lo,target_lower_norm=den,witness_norm=norm(w),witness_efficiency=float(u@(c+w)),witness_label='trust_region_witness',**dict(zip(CC,c)),**dict(zip(D,w)))
def epigraph(c,W,F,T,u,e,eta):
    F=F/max(norm(F,2),1e-300);T=T/max(norm(T,2),1e-300);G=F.T@F;H=T.T@T;W=np.asarray(W)
    def values(x):
        Y=x[:N]+W;return Y,np.einsum('ki,ij,kj->k',Y,G,Y),np.einsum('ki,ij,kj->k',Y,H,Y)
    def cons(x):
        Y,a,b=values(x);return np.r_[1-x[:N]@x[:N],u@x[:N]-eta-e,x[-1]*b-a]
    def jac(x):
        Y,a,b=values(x);return np.vstack([np.r_[-2*x[:N],0.],np.r_[u,0.],np.column_stack([2*Y@(x[-1]*H-G),b])])
    Y=c+W;start=np.r_[c,np.max(norm(F@Y.T,axis=0)**2/np.maximum(norm(T@Y.T,axis=0)**2,1e-300))*1.000001+1e-14]
    opt=minimize(lambda x:x[-1],start,jac=lambda x:np.r_[np.zeros(N),1.],method='SLSQP',bounds=[(None,None)]*N+[(0,None)],constraints=[{'type':'ineq','fun':cons,'jac':jac}],options={'maxiter':240,'ftol':1e-12})
    if not np.all(np.isfinite(opt.x)) or norm(opt.x[:N])<1e-14:return None,opt
    return v86.repair(opt.x[:N],u,e,'ball',eta),opt
def angle(a,b):
    return float(np.degrees(np.arccos(np.clip(a@b/(norm(a)*norm(b)),-1,1)))) if norm(a)*norm(b)>0 else np.nan
def design(seeds,F,T,u,e,eta,steps=12):
    candidates=[];W=[np.zeros(N)];history=[]
    for name,c in seeds:
        c=v86.repair(c,u,e,'ball',eta)
        if c is None:continue
        ev=oracle(c,F,T,u,e)
        if ev is not None and ev['guaranteed_efficiency']>=eta-2e-9:candidates.append((name,c,ev));W.append(np.array([ev[d] for d in D]))
    assert candidates,'No feasible finite seed'
    name,best,bev=min(candidates,key=lambda x:x[2]['tight_upper_leakage']); seed=name
    current=best.copy();prevw=np.array([bev[d] for d in D]); initial=bev['tight_upper_leakage']
    for k in range(steps):
        y,opt=epigraph(current,W,F,T,u,e,eta)
        if y is None:break
        ev=oracle(y,F,T,u,e)
        if ev is None or ev['guaranteed_efficiency']<eta-2e-9:break
        w=np.array([ev[d] for d in D]);Y=y+np.asarray(W);scenario=np.max(norm(F@Y.T,axis=0)/np.maximum(norm(T@Y.T,axis=0),1e-300));new=ev['tight_upper_leakage']<bev['tight_upper_leakage']-1e-12
        if new:best,bev=y.copy(),ev
        history.append(dict(iteration=k+1,scenarios=len(W),solver_success=bool(opt.success),solver_status=int(opt.status),solver_iterations=int(opt.nit),sampled_max=float(scenario),oracle_gap=float(ev['tight_upper_leakage']-scenario),candidate_upper=ev['tight_upper_leakage'],candidate_lower=ev['witness_leakage'],best_upper=bev['tight_upper_leakage'],candidate_gain=ev['guaranteed_efficiency'],source_step_angle=angle(current,y),witness_step_angle=angle(prevw,w),accepted=new,**dict(zip(CC,y)),**dict(zip(D,w))))
        novel=min(norm(w-z) for z in W)>max(1e-10,e*1e-6)
        if novel:W.append(w)
        current=y;prevw=w
        if not novel or ev['tight_upper_leakage']-scenario<2e-8*max(1.,ev['tight_upper_leakage']):break
    W=np.asarray(W);Y=best+W;rat=norm(F@Y.T,axis=0)/np.maximum(norm(T@Y.T,axis=0),1e-300)
    finalw=np.array([bev[d] for d in D]);active=rat>=bev['witness_leakage']*(1-1e-3);WA=W[active];sv=np.linalg.svd(WA/max(e,1e-300),compute_uv=False) if len(WA) else np.array([])
    geom=dict(seed=seed,iterations=len(history),retained_upper=initial,improvement=initial/max(bev['tight_upper_leakage'],1e-300),scenario_count=len(W),near_active_count=int(active.sum()),near_active_rank=int(np.sum(sv>1e-3)),max_near_active_angle=max([angle(w,finalw) for w in WA if norm(w)>0] or [0.]),status='exchange_improved' if bev['tight_upper_leakage']<initial-1e-12 else 'retained_seed')
    cuts=[dict(scenario=i,final_ratio=float(r),near_active=bool(a),angle_to_final_witness=angle(w,finalw),**dict(zip(D,w))) for i,(w,r,a) in enumerate(zip(W,rat,active))]
    return best,bev,geom,history,cuts
def analyze(p84,p86,subset=False,steps=12):
    bank=pd.read_csv(p84/'bank_matrices.csv');gram=pd.read_csv(p84/'gram_matrices.csv');parent=pd.read_csv(p86/'robust_frontier.csv');parent=parent[parent.model=='ball'];syn=(parent.Q==0).all()
    if subset and not syn:
        parent=parent[(parent.geometry=='reference')&(parent.group=='base')&(parent.z==14)&(parent.min_efficiency==.1)&(((parent.target_channel==0)&(parent.target_delta==.006)&parent.error.isin([.003,.01,.03]))|((parent.Q==1269)&(parent.target_channel==1)&(parent.target_delta==.009)&(parent.error==.03)))]
    if syn:parent=parent[(parent.min_efficiency==.1)&(parent.error==.01)]
    bmap={k:g for k,g in bank.groupby(KEY[:-1],sort=False)};gmap={k:g for k,g in gram.groupby(KEY+['region'],sort=False)};out=[];hist=[];cuts=[];checks=[]
    for ix,(key,rows) in enumerate(parent.groupby(KEY,sort=False)):
        md=dict(zip(KEY,key));b=bmap[key[:-1]];A=np.zeros((6,N));A[b.output_channel.to_numpy(int),((b.source_center.to_numpy(int)-2)//2)*6+b.input_channel.to_numpy(int)]=b.coefficient;u=v86.unit(A[int(key[-1])]);G,H=v85.unpack(gmap[key+('whole',)]);F,_,err=v85.factor(G);T,_,err2=v85.factor(H)
        for (eta,e),g in rows.groupby(['min_efficiency','error'],sort=True):
            meta=dict(**md,min_efficiency=eta,error=e,model='ball',max_slice_gain=float(norm(A[int(key[-1])])));assert set(g.strategy)=={'nominal','gain_repaired','robust'}
            seeds=[];old={}
            for name in ['gain_repaired','robust']:
                r=g[g.strategy==name].iloc[0];c=np.array(r[CC],float);ev=oracle(c,F,T,u,e);assert ev is not None
                seeds.append((name,c));old[name]=ev;checks.append(dict(**meta,strategy=name,archived_upper=r.tight_upper_leakage,recomputed_upper=ev['tight_upper_leakage'],absolute_error=abs(r.tight_upper_leakage-ev['tight_upper_leakage']),gram_error=max(err,err2)))
                out.append(dict(**meta,strategy=name,meets_gain=ev['guaranteed_efficiency']>=eta-2e-9,status='parent_replay',**ev))
            seeds.append(('adjoint',u));c,ev,geo,h,cs=design(seeds,F,T,u,e,eta,steps)
            assert ev['guaranteed_efficiency']>=eta-2e-9 and ev['tight_upper_leakage']<=min(x['tight_upper_leakage'] for x in old.values())+2e-7*max(1.,ev['tight_upper_leakage'])
            out.append(dict(**meta,strategy='minimax',meets_gain=True,**geo,**ev));hist.extend(dict(**meta,**r) for r in h);cuts.extend(dict(**meta,**r) for r in cs)
        print('V87 BANK',ix+1,'/',parent.groupby(KEY).ngroups,flush=True)
    return {k:pd.DataFrame(v) for k,v in [('robust_frontier',out),('exchange_history',hist),('adversarial_scenarios',cuts),('parent_replay',checks)]}
def test():
    I=np.eye(N);u=I[0];c=u.copy();e=.03;ev=oracle(c,2*I,I,u,e);assert abs(ev['witness_leakage']-2)<1e-10 and abs(ev['tight_upper_leakage']-2)<1e-6
    rng=np.random.default_rng(87);F=rng.normal(size=(12,N));T=rng.normal(size=(8,N));u=v86.unit(rng.normal(size=N));x,ev,geo,h,cs=design([('adjoint',u)],F,T,u,e,.5,4);assert ev['guaranteed_efficiency']>=.5-2e-9 and ev['tight_upper_leakage']<=oracle(u,F,T,u,e)['tight_upper_leakage']+1e-8
    d=rng.normal(size=(N,2000));d=d/norm(d,axis=0)*e*rng.uniform(0,1,2000);Y=x[:,None]+d;assert max(norm(F@Y,axis=0)/norm(T@Y,axis=0))<=ev['tight_upper_leakage']+1e-8
    print('V87 TRUST REGION EXCHANGE TEST PASS',flush=True)
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parent-v84',default='population_geometry_v84');ap.add_argument('--parent-v86',default='population_geometry_v86');ap.add_argument('--out-dir',default='population_geometry_v87');ap.add_argument('--subset',action='store_true');ap.add_argument('--self-test',action='store_true');ap.add_argument('--steps',type=int,default=12);a=ap.parse_args();assert 1<=a.steps<=100;test();p84=ROOT/'tests/v84_preflight/synthetic' if a.self_test else Path(a.parent_v84);p86=ROOT/'tests/v86_preflight/synthetic' if a.self_test else Path(a.parent_v86);m84=v85.authenticate(p84,a.self_test);authenticate86(p86,a.self_test);out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    tables=analyze(p84,p86,a.subset,a.steps);d=tables['robust_frontier'];r=d[d.strategy=='minimax'];assert len(r)>0 and r.meets_gain.all();assert (d.witness_leakage<=d.tight_upper_leakage+1e-8).all();assert (tables['parent_replay'].absolute_error<5e-6).all()
    for k,t in tables.items():t.to_csv(out/(k+'.csv'),index=False)
    rep=dict(classification='FINITE_RADIAL_STATIC_LOCAL_ADVERSARIAL_EXCHANGE_DIAGNOSTIC_ONLY',arguments=vars(a),parent_v84_manifest=m84,parent_v86_manifest=v85.sha((p86/'output_sha256.txt').read_bytes()),rows={k:len(t) for k,t in tables.items()},status_counts=r.status.value_counts().to_dict(),max_replay_error=float(tables['parent_replay'].absolute_error.max()),max_oracle_gap=float((d.tight_upper_leakage-d.witness_leakage).max()),min_gain_margin=float((r.guaranteed_efficiency-r.min_efficiency).min()),limitations=['Additive Euclidean ball only; block model deferred.','Fixed states, radial resolution, projected regular orthogonal odd field.','Nominal unit forcing, perturbed forcing not renormalized.','Nonconvex local epigraph exchange; no global minimax certificate.','Full-ball trust-region primal/dual estimates in float64, not interval certificates.','Near-active cuts are sampled historical witnesses, not proof of multiple exact maximizers.'])
    (out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'SCIENTIFIC_REPORT.md').write_text('# v87 Adversarial minimax mobility\n\n'+json.dumps(rep,indent=2)+'\n\n## Median refined ratios\n'+d.groupby(['Q','target_channel','error','strategy']).tight_upper_leakage.median().to_string()+'\n');v85.write_manifest(out);print('V87 COMPLETE',rep,flush=True)
if __name__=='__main__':main()
