#!/usr/bin/env python3
"""Simple-eigenspace hard-case reconstruction and candidate gain-release envelope."""
import argparse,json,platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import brentq
import inspect_population_geometry_v89 as v89
v88=v89.v88;v87=v89.v87;v86=v89.v86;v85=v89.v85
ROOT=v89.ROOT;KEY=v89.KEY;CC=v89.CC;DD=v89.DD;N=24;norm=np.linalg.norm
PLUS=[f'dplus{i}' for i in range(N)];MINUS=[f'dminus{i}' for i in range(N)]
OFFSETS=[-.02,-.01,-.005,-.002,-.001,-.0005,0,.0005,.001,.002,.005,.01,.02,.05,.1]
LIMITS=[
'Frozen-state static radial transfer; no nonlinear dynamics or physical hysteresis.',
'Float64 simple top-eigenspace reconstruction, not proof of exact eigenvalue degeneracy or hard case.',
'The analytical pair is evaluated at identical source c; a balanced scalar root can equalize the mean quadratic value without eliminating top linear coupling.',
'No pair from this construction does not exclude other near-worst perturbations.',
'Ball oracle bounds are inherited float64 diagnostics; no interval-certified arithmetic.',
'Envelope uses local adversarial exchange at a 1% minimum floor, not globally unconstrained minimax.',
'Capacity is the feasible signed gain of the retained low-floor candidate, not a certified optimal release threshold.',
'Finite differences and fits are sampled diagnostics, not derivative certificates or universal power laws.',
'Four selected measured banks, not the whole population.']
def authenticate89(p,syn):
    m=p/'output_sha256.txt'
    if not syn:assert m.read_bytes()==(ROOT/'PARENT_V89_OUTPUT_SHA256.txt').read_bytes(),'Wrong v89 manifest'
    for l in m.read_text().splitlines():
        h,n=l.split('  ',1);assert v88.sha(p/n)==h,n
    print('V89 AUTHENTICATED',v88.sha(m),flush=True);return v88.sha(m)
def spectral(c,G,H,e,r):
    M=G-r*r*H;M=(M+M.T)*.5
    scale=max(norm(M,2),1e-300);M=M/scale
    vals,V=np.linalg.eigh(M);lam=vals[-1];gap=lam-vals[-2];v=V[:,-1].copy()
    v*=1 if v[np.argmax(abs(v))]>=0 else -1
    b=M@c;bt=float(v@b)
    s=dict(ratio_reference=r,top_scaled=float(lam),gap_scaled=float(gap),top_cluster_rank=int(np.sum(lam-vals<=1e-7)),top_coupling_abs=abs(bt),top_coupling_relative=abs(bt)/max(norm(b),1e-300),top_coupling_signed=bt,p_fraction=np.nan,room_fraction=np.nan,branch_fraction=np.nan)
    if e<=0:return dict(s,status='zero_radius')
    if lam<=1e-12 or gap<=1e-7:return dict(s,status='not_positive_simple')
    p=V[:,:-1]@((V[:,:-1].T@b)/(lam-vals[:-1]))
    room=1-(norm(p)/e)**2
    s.update(p_fraction=norm(p)/e,room_fraction=room)
    if room<=0:return dict(s,status='no_two_branch_room')
    a=e*np.sqrt(room);wp=p+a*v;wm=p-a*v
    qp=float((c+wp)@M@(c+wp));qm=float((c+wm)@M@(c+wm))
    s.update(status='two_branch_room',branch_fraction=a/e,qmean=(qp+qm)/2,qsplit=qp-qm,qsplit_identity_error=abs(qp-qm-4*a*bt),
             stationarity_residual=max(norm(M@(c+w)-lam*w) for w in (wp,wm))/max(norm(b),abs(lam)*e,1e-300),
             pair_angle=v87.angle(wp,wm),angle_identity_error=abs(v87.angle(wp,wm)-np.degrees(2*np.arccos(np.clip(norm(p)/e,0,1)))))
    return s,wp,wm
def hardcase(c,F,T,G,H,u,e,ev,A=None,balance=True):
    ref=ev['witness_leakage'];upper=ev['tight_upper_leakage'];z=spectral(c,G,H,e,ref)
    s=z[0] if isinstance(z,tuple) else z
    out=dict(**{'ref_'+k:v for k,v in s.items()},balanced_status='not_run',balanced_ratio=np.nan,balanced_qmean=np.nan,pair_valid=False,pair_near_1e3=False,pair_near_1e6=False,
        pair_angular_170=False,near_non_antipodal_1e3=False,near_non_antipodal_1e6=False)
    # Fixed output schema even when no pair is available.
    keys=['ratio_reference','top_scaled','gap_scaled','top_cluster_rank','top_coupling_abs','top_coupling_relative','top_coupling_signed','p_fraction','room_fraction','branch_fraction','qmean','qsplit','qsplit_identity_error','stationarity_residual','pair_angle','angle_identity_error']
    for k in keys:out.setdefault('ref_'+k,np.nan);out['pair_'+k]=np.nan
    out.update(plus_ratio=np.nan,minus_ratio=np.nan,pair_worst_gap_relative=np.nan,pair_ratio_split_relative=np.nan,plus_norm=np.nan,minus_norm=np.nan,plus_gain=np.nan,minus_gain=np.nan,plus_angle_to_oracle=np.nan,minus_angle_to_oracle=np.nan,selected_pair='none')
    out.update(dict(zip(PLUS+MINUS,np.full(2*N,np.nan))))
    if A is not None:out.update({f'{tag}_slice_raw_{i}':np.nan for tag in ('plus','minus') for i in range(6)})
    if not isinstance(z,tuple):return out
    chosen=z;name='oracle_ratio'
    if balance:
        out['balanced_status']='no_valid_bracket'
        def f(r):
            x=spectral(c,G,H,e,r)
            if not isinstance(x,tuple):raise ValueError('lost simple two-branch room')
            return x[0]['qmean']
        try:
            root=None
            if abs(s['qmean'])<=1e-15:root=ref
            else:
                for h in (1e-8,1e-7,1e-6,1e-5,1e-4,1e-3,1e-2):
                    l=max(0.,ref*(1-h));r=max(ref*(1+h),ref+1e-14)
                    try:
                        if f(l)*f(r)<=0:
                            root=brentq(f,l,r,xtol=1e-14,rtol=1e-13);break
                    except ValueError:continue
            if root is not None:
                zz=spectral(c,G,H,e,root)
                if isinstance(zz,tuple):
                    out['balanced_status']='root_found'
                    out['balanced_ratio']=root
                    out['balanced_qmean']=zz[0]['qmean']
                    if min(v89.rr(c,w,F,T) for w in zz[1:])>=min(v89.rr(c,w,F,T) for w in z[1:])-1e-12*max(upper,1e-300):
                        chosen=zz;name='balanced_mean_root'
        except (ValueError,FloatingPointError):out['balanced_status']='root_failed'
    out.setdefault('balanced_ratio',np.nan);out.setdefault('balanced_qmean',np.nan)
    ss,wp,wm=chosen;rp=v89.rr(c,wp,F,T);rm=v89.rr(c,wm,F,T)
    gap=(upper-min(rp,rm))/max(upper,1e-300)
    # Both ratios must individually respect inherited upper (within tolerance).
    valid=bool(np.isfinite(rp+rm) and max(rp,rm)<=upper+1e-6*max(upper,1e-300) and max(norm(wp),norm(wm))<=e+1e-10)
    near3=valid and gap<=1e-3;near6=valid and gap<=1e-6;ang=ss['pair_angle']>=170
    out.update(**{'pair_'+k:v for k,v in ss.items() if k!='status'},selected_pair=name,pair_valid=valid,pair_near_1e3=near3,pair_near_1e6=near6,pair_angular_170=bool(ang),near_non_antipodal_1e3=bool(near3 and not ang),near_non_antipodal_1e6=bool(near6 and not ang),plus_ratio=rp,minus_ratio=rm,pair_worst_gap_relative=gap,pair_ratio_split_relative=abs(rp-rm)/max(upper,1e-300),plus_norm=norm(wp),minus_norm=norm(wm),plus_gain=float(u@(c+wp)),minus_gain=float(u@(c+wm)),plus_angle_to_oracle=v87.angle(wp,v88.get_w(ev)),minus_angle_to_oracle=v87.angle(wm,v88.get_w(ev)),**dict(zip(PLUS,wp)),**dict(zip(MINUS,wm)))
    if A is not None:
        for tag,w in [('plus',wp),('minus',wm)]:out.update({f'{tag}_slice_raw_{i}':x for i,x in enumerate(A@(c+w))})
    assert ss['qsplit_identity_error']<1e-10 and ss['angle_identity_error']<1e-5
    return out
def one_case(meta,A,G,H,parent,nom,steps,offsets,low):
    F,_,ge=v85.factor(G);T,_,he=v85.factor(H);u=v86.unit(A[int(meta['target_channel'])]);assert max(ge,he)<1e-9 and norm(u)>.99
    # Match the actual PSD factors used by the oracle.
    G=F.T@F;H=T.T@T
    replay=[];pairs=[];envelope=[];summary=[];history=[];cuts=[];prev_radius=None
    for ie,(e,rows) in enumerate(parent.groupby('error',sort=True)):
        e=float(e);old=[]
        for _,ar in rows.sort_values('min_efficiency').iterrows():
            eta=float(ar.min_efficiency);c=v88.get_c(ar);ev=v88.oracle(c,F,T,u,e);assert ev is not None
            delta=abs(ev['tight_upper_leakage']-ar.tight_upper_leakage);assert delta<5e-6,(meta,e,eta,delta)
            assert ev['guaranteed_efficiency']>=eta-2e-9
            mm=dict(**meta,error=e,min_efficiency=eta,branch='retained',max_slice_gain=norm(A[int(meta['target_channel'])]))
            replay.append(dict(**mm,archived_upper=ar.tight_upper_leakage,recomputed_upper=ev['tight_upper_leakage'],absolute_error=delta,gram_error=max(ge,he)))
            pair=hardcase(c,F,T,G,H,u,e,ev,A)
            # Map of direct v89 vs reconstructed pair, without moving c.
            pairs.append(dict(**mm,**ev,**pair,v89_opposite_near_1e3=bool(ar.opposite_near_1e3),v89_opposite_near_1e6=bool(ar.opposite_near_1e6),v89_opposite_angle=ar.opposite_angle,gain_margin=ev['guaranteed_efficiency']-eta,**{f'slice_raw_{i}':x for i,x in enumerate(A@c)}))
            old.append((eta,c,ev))
        seeds=[('adjoint',u),('v89_lowest_upper',min(old,key=lambda z:z[2]['tight_upper_leakage'])[1])]
        for t in (.1,.3,.5):
            k=min(old,key=lambda z:abs(z[0]-t));seeds.append(('v89_eta_'+str(t),k[1]))
            ar=nom.iloc[int(np.argmin(abs(nom.min_efficiency.to_numpy()-t)))];seeds.append(('v84_eta_'+str(t),v88.get_c(ar)))
        if prev_radius is not None:seeds.append(('previous_radius_low',prev_radius))
        def solve(eta,more,branch):
            c,ev,geo,h,cs=v87.design(seeds+more,F,T,u,e,eta,steps)
            assert abs(norm(c)-1)<1e-8 and ev['guaranteed_efficiency']>=eta-2e-9
            m=dict(**meta,error=e,min_efficiency=eta,branch=branch)
            history.extend(dict(**m,**x) for x in h);cuts.extend(dict(**m,**x) for x in cs)
            return c,ev,geo
        c0,b0,g0=solve(low,[],'baseline_initial')
        c1,b1,g1=solve(low,[('low_restart',c0)],'baseline_restart')
        if b1['tight_upper_leakage']<b0['tight_upper_leakage']:c0,b0,g0=c1,b1,g1
        prev_radius=c0;cap=b0['guaranteed_efficiency'];max_floor=.5
        fs=sorted(set([low,.1,.3,.5]+[round(cap+o,12) for o in offsets if low<=cap+o<=max_floor]))
        sols=[(low,c0,b0,g0)];prev=c0
        for eta in fs[1:]:
            c,ev,geo=solve(eta,[('low_candidate',c0),('previous_floor',prev)],'envelope_up')
            # Explicitly retain the same source if feasible and superior, without repair.
            if cap>=eta-1e-12 and b0['tight_upper_leakage']<ev['tight_upper_leakage']:c,ev,geo=c0,b0,g0
            sols.append((eta,c,ev,geo));prev=c
        # A downward pass supplies an independent local continuation direction.
        down=sols[-1][1];both=[]
        for eta,c,ev,geo in reversed(sols[1:]):
            cd,ed,gd=solve(eta,[('low_candidate',c0),('up_candidate',c),('down_previous',down)],'envelope_down')
            down=cd
            both.append((eta,cd,ed,gd,v87.angle(c,cd),abs(ed['tight_upper_leakage']-ev['tight_upper_leakage'])))
        dmap={x[0]:x[1:] for x in both};local=[]
        for eta,c,ev,geo in sols:
            angle=np.nan;diff=np.nan
            if eta in dmap:
                cd,ed,gd,angle,diff=dmap[eta]
                if ed['tight_upper_leakage']<ev['tight_upper_leakage']:c,ev,geo=cd,ed,gd
            pair=hardcase(c,F,T,G,H,u,e,ev,balance=False)
            upper=ev['tight_upper_leakage'];lo=ev['witness_leakage'];base=b0['tight_upper_leakage'];baselo=b0['witness_leakage']
            # Disjoint brackets compare these retained sources only, not global optima.
            m=dict(**meta,error=e,min_efficiency=eta,branch='envelope_retained',capacity=cap,offset_from_capacity=eta-cap,baseline_upper=base,baseline_lower=baselo,baseline_feasible=cap>=eta-1e-12,baseline_censored=cap<=low+1e-8 or cap>max_floor,delta_upper=upper-base,delta_lower_bound=lo-base,delta_upper_bound=upper-baselo,source_angle_from_low=v87.angle(c,c0),gain_margin=ev['guaranteed_efficiency']-eta,floor_active=abs(ev['guaranteed_efficiency']-eta)<=1e-8,up_down_source_angle=angle,up_down_upper_difference=diff)
            r=dict(**m,**ev,**geo,**{k:pair[k] for k in ['ref_status','ref_room_fraction','ref_top_coupling_relative','pair_valid','pair_near_1e3','pair_near_1e6','near_non_antipodal_1e3','pair_pair_angle','pair_worst_gap_relative']},**{f'slice_raw_{i}':x for i,x in enumerate(A@c)})
            local.append(r)
        # Detect a newly discovered better feasible low-floor source rather than hiding the inconsistency.
        better=min(local,key=lambda rr:rr['tight_upper_leakage'])
        improvement=max(0.,b0['witness_leakage']-better['tight_upper_leakage'])
        for i,r in enumerate(local):
            r['baseline_disjoint_improvement']=improvement
            r['price_previous_eta']=(r['tight_upper_leakage']-local[i-1]['tight_upper_leakage'])/(r['min_efficiency']-local[i-1]['min_efficiency']) if i else np.nan
        envelope.extend(local)
        fit=[r for r in local if 0<r['offset_from_capacity']<=.02+1e-12 and r['delta_lower_bound']>max(1e-12,1e-8*base)]
        exponent=np.nan;fitr2=np.nan
        if len(fit)>=3 and improvement==0 and low+1e-8<cap<=max_floor:
            x=np.log([r['offset_from_capacity'] for r in fit]);y=np.log([r['delta_upper'] for r in fit]);coef=np.polyfit(x,y,1);exponent=coef[0];fitr2=1-norm(y-np.polyval(coef,x))**2/max(norm(y-y.mean())**2,1e-300)
        summary.append(dict(**meta,error=e,capacity=cap,baseline_censored=cap<=low+1e-8 or cap>max_floor,baseline_upper=b0['tight_upper_leakage'],baseline_lower=b0['witness_leakage'],floor_count=len(local),baseline_disjoint_improvement=improvement,active_count=sum(r['floor_active'] for r in local),near_pair_count=sum(r['pair_near_1e3'] for r in local),near_non_antipodal_count=sum(r['near_non_antipodal_1e3'] for r in local),local_positive_offset_exponent=exponent,fit_r2=fitr2,fit_points=len(fit)))
        if ie%5==0 or ie==parent.error.nunique()-1:print('V90 RADIUS',ie+1,'/',parent.error.nunique(),e,'capacity',cap,'floors',len(local),flush=True)
    return dict(hardcase_replay=pairs,parent_replay=replay,envelope=envelope,envelope_summary=summary,exchange_history=history,adversarial_scenarios=cuts)
def tests():
    c=np.eye(N)[0];u=c.copy();F=np.eye(N)[1:2];T=np.eye(N)[:1];e=.05;r=e/np.sqrt(1-e*e)
    ev=v88.oracle(c,F,T,u,e);s=hardcase(c,F,T,F.T@F,T.T@T,u,e,ev)
    assert s['pair_near_1e6'] and s['pair_angular_170'] and abs(s['pair_ratio_reference']-r)<1e-7
    F=np.array([c+np.eye(N)[1]]);ev=v88.oracle(c,F,T,u,e);s=hardcase(c,F,T,F.T@F,T.T@T,u,e,ev)
    assert not s['pair_near_1e3']
    # Exact hard case not antipodal: offset 0.5 of the radius gives 120 degrees.
    e=.5;F=np.eye(N)[1:2];ev=v88.oracle(c,F,T,u,e);s=hardcase(c,F,T,F.T@F,T.T@T,u,e,ev)
    assert s['near_non_antipodal_1e6'] and abs(s['pair_pair_angle']-120)<1e-4
    print('V90 exact hard case, non-antipodal exact pair and asymmetric discrimination PASS',flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent-v84',default='population_geometry_v84');p.add_argument('--parent-v89',default='population_geometry_v89');p.add_argument('--out-dir',default='population_geometry_v90');p.add_argument('--profile',choices=['focused','paired'],default='focused');p.add_argument('--steps',type=int,default=8);p.add_argument('--radii',type=float,nargs='+');p.add_argument('--offsets',type=float,nargs='+',default=OFFSETS);p.add_argument('--low-floor',type=float,default=.01);p.add_argument('--self-test',action='store_true');a=p.parse_args()
    tests();assert 1<=a.steps<=100 and 0<a.low_floor<=.1 and all(np.isfinite(a.offsets))
    p84=ROOT/'tests/v84_preflight/synthetic' if a.self_test else Path(a.parent_v84);p89=ROOT/'parent_v89_preflight/synthetic' if a.self_test else Path(a.parent_v89)
    h84=v85.authenticate(p84,a.self_test);h89=authenticate89(p89,a.self_test)
    b=pd.read_csv(p84/'bank_matrices.csv');g=pd.read_csv(p84/'gram_matrices.csv');n=pd.read_csv(p84/'frontier.csv');n=n[n.region=='whole'];pa=pd.read_csv(p89/'surface.csv');assert (pa.branch=='retained').all()
    if a.radii is not None:
        for e in a.radii:assert np.isclose(pa.error,e,atol=1e-12,rtol=0).any(),e
        pa=pa[np.any(np.isclose(pa.error.to_numpy()[:,None],a.radii,atol=1e-12,rtol=0),axis=1)]
    bmap={k:x for k,x in b.groupby(KEY[:-1],sort=False)};gmap={k:x for k,x in g.groupby(KEY+['region'],sort=False)};nmap={k:x for k,x in n.groupby(KEY,sort=False)}
    configs=[(k,x) for k,x in pa.groupby(KEY,sort=True) if v89.chosen(dict(zip(KEY,k)),a.profile,a.self_test)]
    assert len(configs)==(1 if a.self_test else {'paired':2,'focused':4}[a.profile])
    print('V90 PLAN',len(configs),'banks',sum(len(x) for k,x in configs),'fixed sources',sum(x.error.nunique() for k,x in configs),'radius sectors',flush=True)
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    counts={}
    for idx,(key,rows) in enumerate(configs):
        meta=dict(zip(KEY,key));bank=bmap[key[:-1]];A=np.zeros((6,N));A[bank.output_channel.to_numpy(int),((bank.source_center.to_numpy(int)-2)//2)*6+bank.input_channel.to_numpy(int)]=bank.coefficient;G,H=v85.unpack(gmap[key+('whole',)])
        print('V90 BANK',idx+1,'/',len(configs),meta,flush=True)
        for name,rrs in one_case(meta,A,G,H,rows,nmap[key],a.steps,a.offsets,a.low_floor).items():
            t=pd.DataFrame(rrs);path=out/(name+'.csv')
            if path.exists():
                cols=pd.read_csv(path,nrows=0).columns;assert set(t.columns)==set(cols),(name,set(t.columns)^set(cols));t=t.reindex(columns=cols)
            t.to_csv(path,mode='a',header=not path.exists(),index=False);counts[name]=counts.get(name,0)+len(t)
    h=pd.read_csv(out/'hardcase_replay.csv');s=pd.read_csv(out/'envelope_summary.csv');p=pd.read_csv(out/'parent_replay.csv');en=pd.read_csv(out/'envelope.csv')
    rep=dict(classification='FINITE_STATIC_SIMPLE_EIGENSPACE_HARD_CASE_AND_LOCAL_GAIN_RELEASE_DIAGNOSTIC_ONLY',arguments=vars(a),parent_v84_manifest=h84,parent_v89_manifest=h89,versions=dict(python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,pandas=pd.__version__),banks=len(configs),rows=counts,max_parent_replay_error=float(p.absolute_error.max()),positive_radius_cells=int((h.error>0).sum()),two_branch_room=int((h.ref_status=='two_branch_room').sum()),valid_analytic_pairs=int(h.pair_valid.sum()),near_pairs_1e3=int(h.pair_near_1e3.sum()),near_pairs_1e6=int(h.pair_near_1e6.sum()),near_non_antipodal_1e3=int(h.near_non_antipodal_1e3.sum()),near_non_antipodal_1e6=int(h.near_non_antipodal_1e6.sum()),balanced_roots=int((h.balanced_status=='root_found').sum()),v89_near_but_v90_not_near=int((h.v89_opposite_near_1e3&~h.pair_near_1e3).sum()),baseline_censored_sectors=int(s.baseline_censored.sum()),baseline_disjoint_improvement_sectors=int((s.baseline_disjoint_improvement>0).sum()),min_gain_margin=float(en.gain_margin.min()),finite_local_exponents=int(s.local_positive_offset_exponent.notna().sum()),negative_price_estimates_gt_1e_6=int((en.price_previous_eta<-1e-6).sum()),limitations=LIMITS)
    (out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# v90 Simple-eigenspace hard case and local gain-release envelope\n\n'+json.dumps(rep,indent=2)+'\n')
    (out/'csv_dictionary.json').write_bytes((ROOT/'V90_CSV_DICTIONARY.json').read_bytes());v85.write_manifest(out);print('V90 COMPLETE',json.dumps(rep),flush=True)
if __name__=='__main__':main()
