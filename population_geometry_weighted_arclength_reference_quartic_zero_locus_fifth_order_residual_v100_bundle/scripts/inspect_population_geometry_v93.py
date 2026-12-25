#!/usr/bin/env python3
"""Dense v93 frontier, local hard boundary release and adaptive sign resolution."""
import argparse, json, platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
import inspect_population_geometry_v92 as v92
v91,v88,v86,v85=v92.v91,v92.v88,v92.v86,v92.v85
ROOT,KEY,CC=v92.ROOT,v92.KEY,v92.CC
norm=np.linalg.norm
RADII=sorted(set([.004,.01,.03,.035]+[i/10000 for i in range(400,1001,25)]+[.105,.11,.115,.12,.13,.14,.15,.16,.18,.20,.225,.25]))
FLOORS=[.05,.10,.15,.20,.25,.30,.35,.40,.45,.50,.55,.60,.65,.70,.80,.90]
SCALE_RADII=[.04,.05,.06,.07,.08,.10,.12,.15,.20,.25]
DISTANCES=[.00025,.0005,.001,.002,.004,.008,.016]
STAGES=[(2e-10,1),(2e-11,2),(4e-12,4)]
LIMITS=v92.LIMITS[:3]+[
    'Adaptive sign thresholds retain the v92 numerical bound cushions; no directed rounding or rigorous interval certificate.',
    'Unresolved or inconsistent cells stay explicit. Retained source multiplier is a numerical diagnostic, not exact global branch identity.',
    'Probe compatibility depends on a stated finite ratio offset, and differs from the local mixture criterion at a moving-sheet root.',
    'Turning points are sampled secant/interval comparisons, not continuous extrema certificates.',
    'Release exponent fits are descriptive and conditional on a resolved local crossing and numerical interior samples.',
    'Frozen transfer, four selected reference banks; extension past 10% is an additive-ball counterfactual, not a dynamic trajectory.'
]
def auth92(p,syn):
    m=p/'output_sha256.txt'
    if not syn: assert m.read_bytes()==(ROOT/'PARENT_V92_OUTPUT_SHA256.txt').read_bytes(),'Wrong v92 manifest'
    for l in m.read_text().splitlines():
        h,n=l.split('  ',1);assert v88.sha(p/n)==h,n
    print('V92 AUTHENTICATED',v88.sha(m),flush=True);return v88.sha(m)
def probe(G,H,u,e,eta,r,lowerT,qtol=4e-12):
    m,V,_=v92.spectral(G,H,r);g=V.T@u;L=max(0.,float(m[-1]));z=(m==L)&(m>0)
    cap=norm(g[~z])-e;bd=v92.boundary(m,g,eta+e,e)
    if lowerT<=0:cl='target_positivity_unresolved'
    elif L<=0:cl='positive_boundary_unresolved'
    elif bd is None:cl='boundary_excluded_gain_at_probe'
    elif bd['lower']>qtol:cl='boundary_excluded_q_at_probe'
    elif bd['upper']<-qtol and bd['room']>=0:cl='boundary_feasible_at_probe'
    else:cl='boundary_probe_unresolved'
    return cl,bd,cap
def category(cl):
    if cl.startswith('boundary_excluded'):return 'excluded'
    if cl=='boundary_feasible_at_probe':return 'feasible'
    return 'unresolved'
def cell(meta,A,F,T,G,H,u,e,eta,seeds,hint,rtol,nodes,scope,hard=None,archive=None):
    """Independent candidate oracle + monotone ratio bracket; no inherited lower promoted."""
    lowerT,miss=v92.target_bound(H,u,e,eta)
    best=None
    def oracle(c):
        return v88.oracle(c,F,T,u,e)
    for x in ([hard] if hard is not None else [])+seeds+[u]:
        if x is None:continue
        c=v86.repair(x,u,e,'ball',eta)
        if c is None:continue
        ev=oracle(c)
        if ev is not None and np.isfinite(ev['tight_upper_leakage']) and (best is None or ev['tight_upper_leakage']<best[1]['tight_upper_leakage']):best=(c,ev)
    if best is None:return None,[],None
    c,ev=best;hi=ev['tight_upper_leakage'];lo=0.;tol=rtol*max(1.,hi);trace=[];ntrial=0
    def trial(r,phase):
        nonlocal ntrial
        q=None
        for ist,(qtol,budget) in enumerate(STAGES):
            q=v92.global_q(G,H,u,e,eta,r,nodes*budget,qtol=qtol,stop_sign=True)
            ntrial+=1
            trace.append(dict(**meta,error=e,min_efficiency=eta,scope=scope,trial=ntrial,phase=phase,stage=ist,qtol=qtol,ratio=r,q_lower=q['lower'],q_upper=q['upper'],q_scale=q['norm_scale'],tau=q['tau'],tau_boundary=q['tau_boundary'],tau_excess=q['tau_excess'],tau_cap=q['cap'],tail_lower=q['tail'],nodes=q['nodes'],evals=q['evals'],search_status=q['reason'],sign=q['sign']))
            if q['sign']!='ambiguous' or q['reason']=='bound_inconsistency':break
        return q
    def apply(q,r):
        nonlocal c,hi,lo,ev
        if q['sign']=='infeasible':lo=max(lo,r)
        elif q['sign']=='feasible':
            y=q['c']/norm(q['c'])
            if u@y-e<eta-2e-9:return
            z=oracle(y)
            if z is not None and z['tight_upper_leakage']<hi:c,ev,hi=y,z,z['tight_upper_leakage']
    if lowerT>0:
        # A near-upper probe is far cheaper for the small-radius inherited ambiguities.
        r0=max(0.,min(hi,hint)-1.9*tol)
        if r0>0:apply(trial(r0,'near_upper'),r0)
        if archive is not None and hi-lo>2.1*tol:
            r0=float(archive.global_lower)
            if lo<r0<hi:apply(trial(r0,'archive_lower_recheck'),r0)
        for _ in range(36):
            if hi-lo<=2.1*tol:break
            oldlo,oldhi=lo,hi;r=(lo+hi)/2
            apply(trial(r,'bisect'),r)
            if hi-lo<=2.1*tol:break
            if lo<=oldlo+1e-14 and hi>=oldhi-1e-14:
                for frac in (.25,.75):
                    r=oldlo+frac*(oldhi-oldlo)
                    if lo<r<hi:apply(trial(r,'off_midpoint'),r)
                if lo<=oldlo+1e-14 and hi>=oldhi-1e-14:break
    status='resolved_numeric_bracket' if lowerT>0 and hi-lo<=2.1*tol and lo<=hi else ('target_positivity_unresolved' if lowerT<=0 else 'unresolved_global_gap')
    if lo>hi:status='inconsistent_global_bracket'
    r=ev['witness_leakage'];m,V,sc=v92.spectral(G,H,r);g=V.T@u
    L=max(0.,float(m[-1]));topgap=float(m[-1]-m[-2]);bd=v92.boundary(m,g,eta+e,e)
    tau,ex,room,top=v92.actual_multiplier(G,H,c,e,r)
    rclass='nonpositive_boundary' if L<=0 and ex<=1e-7 else ('boundary_near' if L>0 and ex<=1e-7*max(1.,tau) and top<=1e-6 else 'interior')
    probes={}
    for name,factor in [('base',1.),('tight',.25),('wide',4.)]:
        # Fixed final-upper-based probe convention, NOT the initial-upper tolerance of v92.
        rp=hi+factor*2e-6*max(1.,hi)
        cl,b,cap=probe(G,H,u,e,eta,rp,lowerT)
        if status!='resolved_numeric_bracket':cl='global_bracket_unresolved'
        probes.update({f'probe_{name}_class':cl,f'probe_{name}_ratio':rp,f'probe_{name}_q_lower':b['lower'] if b else np.nan,f'probe_{name}_q_upper':b['upper'] if b else np.nan,f'probe_{name}_room':b['room'] if b else np.nan,f'probe_{name}_gain_capacity':cap})
    # Legacy sign threshold at the same base probe isolates threshold sensitivity.
    legacy,_,_=probe(G,H,u,e,eta,probes['probe_base_ratio'],lowerT,qtol=2e-10)
    probes['probe_base_legacy_class']=legacy if status=='resolved_numeric_bracket' else 'global_bracket_unresolved'
    source_match=np.nan;top_slope=np.nan;top_pred=np.nan;top_rel=np.nan;mu=np.nan;beta=np.nan
    if ex>1e-10 and L>0 and topgap>1e-9:
        sm=v92.diag_min(v92.coeff(m,tau),g,eta+e)
        if sm:
            y=V.T@c;mu=sm['mu'];beta=sm['beta'];source_match=norm(y-sm['y'])
            top_slope=abs(y[-1])/ex;den=tau*L-mu*ex
            if den>0:
                top_pred=abs(beta*g[-1])/den
                top_rel=abs(top_slope-top_pred)/max(top_pred,1e-15)
    hard_ev=oracle(hard) if hard is not None and u@hard-e>=eta-2e-9 else None
    hw=hard_ev['witness_leakage'] if hard_ev else np.nan;hu=hard_ev['tight_upper_leakage'] if hard_ev else np.nan
    w=v88.get_w(ev)
    row=dict(**meta,error=e,min_efficiency=eta,scope=scope,branch='global_frontier',global_status=status,global_lower=lo,global_upper=hi,global_gap=hi-lo,ratio_tolerance=tol,target_norm_uniform_lower=lowerT,target_projection_unresolved_norm=miss,trial_count=ntrial,total_nodes=sum(x['nodes'] for x in trace),max_stage=max([x['stage'] for x in trace],default=-1),last_sign=trace[-1]['sign'] if trace else 'none',ratio_witness=r,actual_tau_scaled=tau,actual_tau_excess_scaled=ex,actual_room=room,actual_top_overlap=top,top_eigen_gap=topgap,multiplier_class=rclass,boundary_mix_abs=abs(bd['mix']) if bd else np.nan,boundary_right_derivative=bd['right_derivative'] if bd else np.nan,source_inner_distance=source_match,source_mu=mu,source_beta=beta,top_slope_actual=top_slope,top_slope_predicted=top_pred,top_slope_relative_error=top_rel,hard_candidate_lower=hw,hard_candidate_upper=hu,hard_candidate_relation='sheet_candidate_disjointly_beaten' if hard_ev and hw>hi+2e-8*max(1.,hi) else ('sheet_candidate_global_competitive' if hard_ev and hu-lo<=3.2*tol and status=='resolved_numeric_bracket' else ('sheet_candidate_unresolved' if hard_ev else 'not_available')),gain_margin=ev['guaranteed_efficiency']-eta,max_slice_gain=norm(A[int(meta['target_channel'])]),parent_offset=float(archive.parent_offset) if archive is not None else np.nan,**probes)
    row.update(ev);row.update({f'slice_raw_{i}':x for i,x in enumerate(A@c)});row.update({f'witness_slice_raw_{i}':x for i,x in enumerate(A@(c+w))})
    assert abs(norm(c)-1)<1e-8 and row['gain_margin']>=-2e-9
    return row,trace,c
def moving_sheet(G,H,u,e,guess):
    """Independent local hard-sheet root of v91; not a global condition."""
    r0=v91.free_ratio(G,H,e,guess)
    if r0 is None:return lambda eta:None
    try:base,c0,*_=v91.curvature(G,H,u,e,r0)
    except ValueError:return lambda eta:None
    capacity=base['spectral_capacity'];K=base['predicted_K']
    def f(eta):
        if eta<=capacity:r,c=r0,c0
        else:
            result,_=v91.solve_sheet(G,H,u,e,r0,eta,K,eta-capacity)
            if result is None:return None
            r,t=result;c=t[1]
        m,V,_=v92.spectral(G,H,r);g=V.T@u
        bd=v92.boundary(m,g,eta+e,e)
        if bd is None or not np.isfinite(bd['mix']) or bd['room']<=0:return None
        return dict(r=r,c=c,mix=abs(bd['mix']),derivative=bd['right_derivative'],room=bd['room'])
    return f
def classify_mix(z):
    if z is None:return 'unresolved'
    if z['mix']<1-1e-8:return 'admissible'
    if z['mix']>1+1e-8:return 'released'
    return 'unresolved'
def refine_pair(values,lo,hi,get,cl,n):
    """Never infer class of an ambiguous midpoint; probe quarters and retain actual endpoints."""
    a,b=cl(values[lo]),cl(values[hi]);used=0
    for _ in range(n):
        old=(lo,hi)
        for f in (.5,.25,.75):
            x=old[0]+f*(old[1]-old[0])
            if not lo<x<hi:continue
            if x not in values:values[x]=get(x)
            used+=1;s=cl(values[x])
            if s==a:lo=x;break
            if s==b:hi=x;break
        if (lo,hi)==old:break
    return lo,hi,used
def turning(events):
    # Only unique upward transitions at sampled radii; multiple or missing remain explicit.
    out=[];peaks=[]
    for key,g in events.groupby(KEY+['criterion'],sort=True):
        m=dict(zip(KEY+['criterion'],key));g=g.sort_values('error');counts=g.groupby('error').size()
        h=g[g.error.map(counts)==1]
        expected='admissible' if m['criterion']=='local_mix' else 'feasible'
        other='released' if m['criterion']=='local_mix' else 'excluded'
        h=h[(h.low_class==expected)&(h.high_class==other)]
        if h.empty:continue
        # Do not silently bridge unsampled or unresolved sectors; caller adds sector indices.
        for a,b in zip(h.itertuples(),h.iloc[1:].itertuples()):
            if b.radius_index!=a.radius_index+1:continue
            dx=b.error-a.error;dl=(b.floor_low-a.floor_high)/dx;du=(b.floor_high-a.floor_low)/dx
            out.append(dict(**m,error_low=a.error,error_high=b.error,slope_lower=dl,slope_upper=du,slope_class='rising' if dl>0 else ('falling' if du<0 else 'overlap')))
        maxlo=float(h.floor_low.max())
        for q in h[h.floor_high>=maxlo].itertuples():
            peaks.append(dict(**m,error=q.error,floor_low=q.floor_low,floor_high=q.floor_high,max_sample_lower=maxlo,eligible_samples=len(h),sampled_max_only=True))
    return pd.DataFrame(out),pd.DataFrame(peaks)
def tests():
    v92.tests()
    pairs={0:'feasible',1:'excluded'}
    a,b,_=refine_pair(pairs,0,1,lambda x:'unresolved' if .48<x<.52 else ('feasible' if x<.5 else 'excluded'),lambda x:x,7)
    assert a<.5<b and b-a<.25
    # Stage thresholds distinguish an analytic hard-case root without changing bound cushions.
    G=np.diag([.25,.36,.81,4.]);H=np.eye(4);u=np.array([.3,.5,.6,.4]);u/=norm(u);e=.1;r0=np.sqrt((1-e*e)*.25+e*e*4)
    q=v92.global_q(G,H,u,e,.01,r0-1e-10,160,qtol=4e-12)
    assert q['sign']=='infeasible',q
    coarse=v92.global_q(G,H,u,e,.01,r0-1e-10,160,qtol=2e-10)
    assert coarse['sign']=='ambiguous',coarse
    print('V93 ADAPTIVE SIGN / AMBIGUOUS MIDPOINT TEST PASS',flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent-v84',default='population_geometry_v84');p.add_argument('--parent-v92',default='population_geometry_v92');p.add_argument('--out-dir',default='population_geometry_v93');p.add_argument('--radii',type=float,nargs='+');p.add_argument('--floors',type=float,nargs='+',default=FLOORS);p.add_argument('--scale-radii',type=float,nargs='+');p.add_argument('--ratio-tol',type=float,default=2e-6);p.add_argument('--nodes',type=int,default=160);p.add_argument('--refine',type=int,default=7);p.add_argument('--mix-refine',type=int,default=14);p.add_argument('--self-test',action='store_true');p.add_argument('--skip-retry',action='store_true');a=p.parse_args()
    tests();assert 1e-8<=a.ratio_tol<=1e-3 and a.nodes>=8 and 0<=a.refine<=12 and 0<=a.mix_refine<=20
    # Self-test exercises a small set including extension >10%; real default is dense.
    radii=sorted(set(a.radii if a.radii is not None else ([.04,.06,.10,.12] if a.self_test else RADII)))
    sr=set(a.scale_radii if a.scale_radii is not None else ([.04,.12] if a.self_test else SCALE_RADII))
    assert radii and all(0<e<.5 for e in radii) and all(0<f<1 for f in a.floors)
    p84=ROOT/'tests/v84_preflight/synthetic' if a.self_test else Path(a.parent_v84);p92=ROOT/'parent_v92_preflight/synthetic' if a.self_test else Path(a.parent_v92)
    h84=v85.authenticate(p84,a.self_test);h92=auth92(p92,a.self_test)
    b=pd.read_csv(p84/'bank_matrices.csv');g=pd.read_csv(p84/'gram_matrices.csv');pa=pd.read_csv(p92/'global_frontier.csv')
    bmap={k:x for k,x in b.groupby(KEY[:-1],sort=False)};gmap={k:x for k,x in g.groupby(KEY+['region'],sort=False)}
    configs=list(pa.groupby(KEY,sort=True));assert len(configs)==(1 if a.self_test else 4)
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    allrows=[];traces=[];events=[];local=[];scales=[];fits=[];retries=[];fail=[];replay=[]
    for ib,(key,rows) in enumerate(configs):
        meta=dict(zip(KEY,key));bank=bmap[key[:-1]];A=np.zeros((6,24));A[bank.output_channel.to_numpy(int),((bank.source_center.to_numpy(int)-2)//2)*6+bank.input_channel.to_numpy(int)]=bank.coefficient
        G,H=v85.unpack(gmap[key+('whole',)]);F,_,ge=v85.factor(G);T,_,he=v85.factor(H);u=v86.unit(A[int(meta['target_channel'])]);assert max(ge,he)<1e-9;G=F.T@F;H=T.T@T
        print('V93 BANK',ib+1,'/',len(configs),meta,flush=True)
        def nearest(e,eta):
            d=(rows.error-e).abs()*5+(rows.min_efficiency-eta).abs()
            return rows.loc[d.idxmin()]
        def solve(e,eta,scope,hard=None,archive=None,seeds=None,hint=None):
            ar=archive if archive is not None else nearest(e,eta);c=v88.get_c(ar)
            rr,tt,x=cell(meta,A,F,T,G,H,u,e,eta,[c]+(seeds or []),float(hint if hint is not None else ar.global_upper),a.ratio_tol,a.nodes,scope,hard=hard,archive=archive)
            if rr is None:
                fail.append(dict(**meta,error=e,min_efficiency=eta,scope=scope,reason='no_finite_seed'))
                return None,None
            allrows.append(rr);traces.extend(tt);return rr,x
        # Replay every archived unresolved cell. Verify oracle independently, do not adopt archived lower.
        retryrows=rows[rows.global_status!='resolved_numeric_bracket']
        if a.self_test and retryrows.empty and not a.skip_retry:retryrows=rows.iloc[[0]] # exercise path, explicitly control
        if not a.skip_retry:
            for _,ar in retryrows.iterrows():
                e=float(ar.error);eta=float(ar.min_efficiency);c=v88.get_c(ar);ee=v88.oracle(c,F,T,u,e);assert ee is not None
                dr=abs(ee['tight_upper_leakage']-ar.global_upper);assert dr<5e-6,(dr,meta,e,eta)
                replay.append(dict(**meta,error=e,min_efficiency=eta,archive_scope=ar.scope,abs_error=dr,gram_error=max(ge,he)))
                rr,x=solve(e,eta,'retry',archive=ar,hint=float(ar.global_upper))
                retries.append(dict(**meta,error=e,min_efficiency=eta,archive_scope=ar.scope,old_status=ar.global_status,old_lower=ar.global_lower,old_upper=ar.global_upper,old_gap=ar.global_gap,new_status=rr['global_status'] if rr else 'no_finite_seed',new_lower=rr['global_lower'] if rr else np.nan,new_upper=rr['global_upper'] if rr else np.nan,new_gap=rr['global_gap'] if rr else np.nan,max_stage=rr['max_stage'] if rr else -1,brackets_disjoint=bool(rr and (rr['global_lower']>ar.global_upper+1e-8 or rr['global_upper']<ar.global_lower-1e-8))))
        for ir,e in enumerate(radii):
            fs=sorted(set(f for f in a.floors if f+e<1-1e-8))
            if len(fs)<2:continue
            sh=moving_sheet(G,H,u,e,float(nearest(e,.05).global_upper));sheet={};found={};vectors={}
            def get_sheet(eta):
                z=sh(eta)
                local.append(dict(**meta,error=e,min_efficiency=eta,status=classify_mix(z),sheet_ratio=z['r'] if z else np.nan,mix=z['mix'] if z else np.nan,right_derivative=z['derivative'] if z else np.nan,room=z['room'] if z else np.nan))
                return z
            def sht(eta):
                if eta not in sheet:sheet[eta]=get_sheet(eta)
                return sheet[eta]
            def get(eta,scope='dense_refine'):
                if eta in found:return found[eta]
                z=sht(eta);close=sorted(vectors,key=lambda x:abs(x-eta))[:2]
                seeds=[vectors[k] for k in close]
                rr,x=solve(e,eta,scope,hard=z['c'] if z else None,seeds=seeds,hint=z['r'] if z else None)
                if rr is not None:vectors[eta]=x
                found[eta]=rr;return rr
            for eta in fs:get(eta,'dense_base')
            for name in ['base','tight','wide']:
                def cl(row):return category(row[f'probe_{name}_class']) if row else 'unresolved'
                pairs=[(l,h) for l,h in zip(fs[:-1],fs[1:]) if {cl(found[l]),cl(found[h])}=={'feasible','excluded'}]
                # Base/tight/wide independently bracketed; shared source solutions are cached.
                for l,h in pairs:
                    l0,h0=l,h;l,h,steps=refine_pair(found,l,h,get,cl,a.refine)
                    events.append(dict(**meta,error=e,radius_index=ir,criterion='probe_'+name,initial_floor_low=l0,initial_floor_high=h0,floor_low=l,floor_high=h,index_width=h-l,low_class=cl(found[l]),high_class=cl(found[h]),refinement_trials=steps))
            # Where a valid local sheet meets an undefined endpoint, look for a
            # defined released state before the loss of admissibility. No extrapolation.
            for l,h in zip(fs[:-1],fs[1:]):
                if classify_mix(sheet[l])=='admissible' and classify_mix(sheet[h])=='unresolved':
                    for _ in range(min(8,a.mix_refine)):
                        mid=(l+h)/2;state=classify_mix(sht(mid))
                        if state=='released':break
                        if state=='admissible':l=mid
                        else:h=mid
            sk=sorted(sheet)
            mixpairs=[(l,h) for l,h in zip(sk[:-1],sk[1:]) if {classify_mix(sheet[l]),classify_mix(sheet[h])}=={'admissible','released'}]
            crossings=[]
            for l,h in mixpairs:
                l0,h0=l,h;l,h,steps=refine_pair(sheet,l,h,get_sheet,classify_mix,a.mix_refine)
                events.append(dict(**meta,error=e,radius_index=ir,criterion='local_mix',initial_floor_low=l0,initial_floor_high=h0,floor_low=l,floor_high=h,index_width=h-l,low_class=classify_mix(sheet[l]),high_class=classify_mix(sheet[h]),refinement_trials=steps))
                if classify_mix(sheet[l])=='admissible' and classify_mix(sheet[h])=='released':crossings.append((l,h))
            if any(abs(e-v)<1e-12 for v in sr) and len(crossings)==1:
                l,h=crossings[0];mid=(l+h)/2;sample=[]
                for dx in DISTANCES:
                    eta=h+dx
                    if eta+e>=1-1e-8:continue
                    rr=get(eta,'release_scale')
                    if rr is None:continue
                    y=rr['actual_tau_excess_scaled'];top=rr['actual_top_overlap']
                    use=rr['global_status']=='resolved_numeric_bracket' and rr['multiplier_class']=='interior' and y>1e-7 and top>1e-6 and h-l<dx/4 and rr['top_eigen_gap']>1e-9
                    sc=dict(**meta,error=e,min_efficiency=eta,local_floor_low=l,local_floor_high=h,distance_low=eta-h,distance_high=eta-l,distance_mid=eta-mid,tau_excess=y,top_overlap=top,global_gap=rr['global_gap'],multiplier_class=rr['multiplier_class'],eligible=use,top_slope_relative_error=rr['top_slope_relative_error'],source_inner_distance=rr['source_inner_distance'])
                    scales.append(sc)
                    if use:sample.append(sc)
                if len(sample)>=4:
                    xx=np.log([s['distance_mid'] for s in sample])
                    for name in ['tau_excess','top_overlap']:
                        yy=np.log([s[name] for s in sample]);slope,ic=np.polyfit(xx,yy,1);res=yy-(slope*xx+ic)
                        fits.append(dict(**meta,error=e,quantity=name,n_samples=len(sample),exponent=slope,prefactor=np.exp(ic),max_log_residual=np.max(abs(res)),distance_min=np.exp(xx.min()),distance_max=np.exp(xx.max()),local_floor_low=l,local_floor_high=h))
            print('V93 RADIUS',ir+1,'/',len(radii),e,'cells',len(allrows),'events',len(events),flush=True)
    f=pd.DataFrame(allrows);t=pd.DataFrame(traces);ev=pd.DataFrame(events,columns=KEY+'error radius_index criterion initial_floor_low initial_floor_high floor_low floor_high index_width low_class high_class refinement_trials'.split());sl,pk=turning(ev)
    # Explicit headers even on empty optional ledgers.
    def table(rows,fields):return pd.DataFrame(rows,columns=KEY+fields.split())
    rt=table(retries,'error min_efficiency archive_scope old_status old_lower old_upper old_gap new_status new_lower new_upper new_gap max_stage brackets_disjoint')
    loc=table(local,'error min_efficiency status sheet_ratio mix right_derivative room')
    fit=table(fits,'error quantity n_samples exponent prefactor max_log_residual distance_min distance_max local_floor_low local_floor_high')
    scale=table(scales,'error min_efficiency local_floor_low local_floor_high distance_low distance_high distance_mid tau_excess top_overlap global_gap multiplier_class eligible top_slope_relative_error source_inner_distance')
    if sl.empty:sl=table([],'criterion error_low error_high slope_lower slope_upper slope_class')
    if pk.empty:pk=table([],'criterion error floor_low floor_high max_sample_lower eligible_samples sampled_max_only')
    coverage=[]
    for key,_ in configs:
        md=dict(zip(KEY,key));mask=np.logical_and.reduce([f[k]==v for k,v in md.items()]);fm=f[mask & (f.scope=='dense_base')]
        lm=loc[np.logical_and.reduce([loc[k]==v for k,v in md.items()])]
        em=ev[np.logical_and.reduce([ev[k]==v for k,v in md.items()])]
        for e in radii:
            q=fm[fm.error==e];z=lm[lm.error==e];v=em[em.error==e]
            for crit in ['probe_base','probe_tight','probe_wide','local_mix']:
                ct=q[crit+'_class'].map(category) if crit!='local_mix' else z.status
                coverage.append(dict(**md,error=e,criterion=crit,computed=len(ct),unresolved=int((ct=='unresolved').sum()),feasible_or_admissible=int(ct.isin(['feasible','admissible']).sum()),excluded_or_released=int(ct.isin(['excluded','released']).sum()),transition_count=int((v.criterion==crit).sum())))
    cov=pd.DataFrame(coverage)
    archive_events=pd.read_csv(p92/'multiplier_transition.csv')
    tables=dict(coverage=cov,parent_transition=archive_events,global_frontier=f,dual_interval_trials=t,multiplier_transition=ev,local_sheet=loc,turning_secants=sl,sampled_peak_candidates=pk,release_scaling=scale,release_fits=fit,adaptive_retry=rt,parent_replay=table(replay,'error min_efficiency archive_scope abs_error gram_error'),failed_cells=table(fail,'error min_efficiency scope reason'))
    for name,x in tables.items():x.to_csv(out/(name+'.csv'),index=False)
    report=dict(classification='FINITE_STATIC_TURNING_FRONTIER_LOCAL_RELEASE_ADAPTIVE_NUMERICAL_DIAGNOSTIC',arguments=vars(a),effective_radii=radii,parent_v84_manifest=h84,parent_v92_manifest=h92,versions=dict(python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,pandas=pd.__version__),rows={k:len(t) for k,t in tables.items()},status_counts=f.global_status.value_counts().to_dict(),stage_counts=f.max_stage.value_counts().to_dict(),retry_status_counts=rt.new_status.value_counts().to_dict(),retry_real_ambiguous=int((rt.old_status!='resolved_numeric_bracket').sum()),retry_real_resolved=int(((rt.old_status!='resolved_numeric_bracket')&(rt.new_status=='resolved_numeric_bracket')).sum()),retry_disjoint_count=int(rt.brackets_disjoint.sum()),transition_counts=ev.criterion.value_counts().to_dict(),turning_counts=sl.slope_class.value_counts().to_dict(),max_global_gap=float(f.global_gap.max()),min_gain_margin=float(f.gain_margin.min()),limitations=LIMITS)
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# v93 Turning gain frontier and adaptive numerical sign resolution\n\n'+json.dumps(report,indent=2)+'\n')
    (out/'csv_dictionary.json').write_bytes((ROOT/'V93_CSV_DICTIONARY.json').read_bytes());v85.write_manifest(out);print('V93 COMPLETE',json.dumps(report),flush=True)
if __name__=='__main__':main()
