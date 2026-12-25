#!/usr/bin/env python3
"""Active floor, same-source antipodal witness, and compensation geometry discrimination."""
import argparse,json,platform,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import minimize
import inspect_population_geometry_v88 as v88
v87=v88.v87;v86=v88.v86;v85=v88.v85;ROOT=v88.ROOT;KEY=v88.KEY;CC=v88.CC;DD=v88.DD
N=24;norm=np.linalg.norm;OO=[f'o{i}' for i in range(N)]
FLOORS=[i/1000 for i in range(100,501,25)]
LIMITS=['Static frozen-state radial transfer; no physical hysteresis or nonlinear evolution.',
'Local two-direction efficiency-floor continuation with common reference seeds; finite candidate selection is not a global minimax certificate.',
'Active/slack labels are numerical primal slack, not proven KKT activity or multiplier; price differences are finite differences of retained estimates.',
'Opposite cap witnesses are evaluated at exactly the retained source; local feasible lower estimates, not an upper bound on the opposite cap or proof of its infeasibility.',
'Near-antipodal pairs within tolerance are numerical near-maximizers, not proof of exact degeneracy.',
'Quadratic eigenspace and trust KKT readouts at the retained witness ratio are float64 diagnostics; gauge of individual eigenvectors not physically meaningful.',
'Cross-source Gram terms describe signed norm contributions, not dynamical energy transfer.',
'All sign and active-state events are sampled brackets; no continuity or certified root inference.',
'Four selected reference banks by default; optional paired and v88 profiles.']
def radii():
    p=set(range(0,1501,50))|set(range(1500,3501,250))|set(range(3500,7001,250))|set(range(7000,10001,500))
    p.update([30,300,350,400,650,700,750,800,1150,1200,3000,4000,6000,6200,6400,8000,10000])
    return [i/100000 for i in sorted(p)]
def authenticate88(p,syn=False):
    m=p/'output_sha256.txt'
    if not syn:assert m.read_bytes()==(ROOT/'PARENT_V88_OUTPUT_SHA256.txt').read_bytes(),'Wrong v88 manifest'
    for l in m.read_text().splitlines():
        h,n=l.split('  ',1);assert v88.sha(p/n)==h,n
    print('V88 AUTHENTICATED',v88.sha(m),flush=True);return v88.sha(m)
def chosen(meta,profile,syn):
    if syn or profile=='v88':return True
    if meta['group']!='base' or meta['geometry']!='reference' or meta['target_channel']!=1:return False
    if meta['z']==14 and meta['target_delta']==.006:return True
    if profile=='paired':return False
    return (meta['Q']==216 and meta['z']==10 and meta['target_delta']==.006) or (meta['Q']==1269 and meta['z']==14 and meta['target_delta']==.009)
def rr(c,w,F,T):
    n=norm(T@(c+w));return float(norm(F@(c+w))/n) if n>0 else np.inf
def witness_geometry(c,w,F,T,e,upper,lower,cap_degrees=170,cap_steps=60,alternatives=()):
    # All candidates use exactly this c, never a nearby compensation design.
    base={'same_source_opposite_found':False,'opposite_method':'undefined_zero_radius','opposite_ratio':np.nan,'opposite_angle':np.nan,'opposite_gap_absolute':np.nan,'opposite_gap_relative':np.nan,'direct_negative_ratio':np.nan,'reflected_top_ratio':np.nan,'reflected_top_angle':np.nan,'opposite_near_1e3':False,'opposite_near_1e6':False,'cap_solver_success':False,'opposite_norm':np.nan,'quadratic_top_eigenvalue_scaled':np.nan,'quadratic_eigengap_scaled':np.nan,'top_cluster_rank':0,'top_linear_coupling_relative':np.nan,'witness_top_fraction':np.nan,'lambda_minus_top_scaled':np.nan,'trust_stationarity_relative':np.nan,'reflected_quadratic_delta_scaled':np.nan,'reflection_identity_residual':np.nan}
    if e==0 or norm(w)<1e-14:return dict(**base,**dict(zip(OO,np.full(N,np.nan))))
    M=F.T@F-lower**2*(T.T@T);M=(M+M.T)*.5
    scale=max(norm(M,2),1e-300);M=M/scale;val,V=np.linalg.eigh(M);top=val[-1];mask=top-val<=1e-7*max(1.,abs(top));P=V[:,mask]@V[:,mask].T;b=M@c
    wp=P@w;wr=w-2*wp;lam=float(w@M@(c+w)/max(w@w,1e-300))
    denom=max(norm(M@(c+w)),abs(lam)*norm(w),1e-300)
    neg=-w;rn=rr(c,neg,F,T);rp=rr(c,wr,F,T)
    base.update(dict(direct_negative_ratio=rn,reflected_top_ratio=rp,reflected_top_angle=v87.angle(w,wr),quadratic_top_eigenvalue_scaled=float(top),quadratic_eigengap_scaled=float(top-val[-2]),top_cluster_rank=int(mask.sum()),top_linear_coupling_relative=float(norm(P@b)/max(norm(b),1e-300)),witness_top_fraction=float(norm(wp)/norm(w)),lambda_minus_top_scaled=lam-top,trust_stationarity_relative=float(norm(M@(c+w)-lam*w)/denom),reflected_quadratic_delta_scaled=float((c+wr)@M@(c+wr)-(c+w)@M@(c+w))))
    base['reflection_identity_residual']=abs(base['reflected_quadratic_delta_scaled']+4*float(wp@b))
    # A convex linear cap in y=w/e: n.y <= cos(170 deg), ||y||<=1.
    # This is a sufficient opposite cone, not the entire angular cone.
    n=w/norm(w);lim=np.cos(np.deg2rad(cap_degrees));candidates=[('negative',neg)]
    def accepted(v):
        return np.all(np.isfinite(v)) and norm(v)<=e*(1+1e-9) and v87.angle(v,w)>=cap_degrees-1e-7 and np.isfinite(rr(c,v,F,T))
    if accepted(wr):candidates.append(('top_reflection',wr))
    for lab,v in alternatives:
        if accepted(v):candidates.append((lab,v))
    # Start on exact antipode, plus qualifying reflection if better. Optimize same-source ratio.
    if cap_steps>0:
        sf=max(norm(F,2),1e-300);st=max(norm(T,2),1e-300);G=(F/sf).T@(F/sf);H=(T/st).T@(T/st)
        def fun(y):
            x=c+e*y;a=x@G@x;b=x@H@x
            return -a/max(b,1e-300)
        def jac(y):
            x=c+e*y;a=x@G@x;b=max(x@H@x,1e-300)
            return -2*e*(G@x-a/b*(H@x))/b
        def cons(y):return np.array([1-y@y,lim-n@y])
        def cj(y):return np.vstack([-2*y,-n])
        y0=-n
        best0=max(candidates,key=lambda kv:rr(c,kv[1],F,T))[1]/e
        if cons(best0).min()>=-1e-10:y0=best0
        opt=minimize(fun,y0,jac=jac,method='SLSQP',constraints=[{'type':'ineq','fun':cons,'jac':cj}],options={'maxiter':cap_steps,'ftol':1e-12})
        if np.all(np.isfinite(opt.x)):
            y=opt.x/max(1.,norm(opt.x));v=e*y
            if cons(y).min()>=-1e-9 and accepted(v):candidates.append(('local_opposite_cap',v))
        base['cap_solver_success']=bool(opt.success and np.all(np.isfinite(opt.x)) and cons(opt.x).min()>=-1e-9)
    # Negative witness is always feasible for the angle criterion and norm radius.
    candidates=[(lab,x) for lab,x in candidates if accepted(x)]
    assert candidates
    name,o=max(candidates,key=lambda x:rr(c,x[1],F,T));r=rr(c,o,F,T);angle=v87.angle(w,o)
    # epsilon-scale norm and ratio bracket tolerances are numeric, flag discrepancies rather than hide them.
    gap=upper-r;rel=gap/max(upper,1e-300)
    base.update(dict(same_source_opposite_found=True,opposite_method=name,opposite_ratio=r,opposite_angle=angle,opposite_gap_absolute=gap,opposite_gap_relative=rel,opposite_near_1e3=bool(-1e-6<=rel<=1e-3),opposite_near_1e6=bool(-1e-6<=rel<=1e-6),opposite_norm=norm(o)))
    return dict(**base,**dict(zip(OO,o)))
def sign_events(rows,meta,axis='error',band=.005):
    out=[]
    rows=sorted(rows,key=lambda x:x[axis])
    for key in CC:
        prev=None;serial=0
        for r in rows:
            if abs(r[key])<=band:continue
            if prev is not None and np.sign(prev[key])!=np.sign(r[key]):
                serial+=1
                out.append(dict(**meta,axis=axis,quantity=key,deadband=band,event_number=serial,lower_coordinate=prev[axis],upper_coordinate=r[axis],lower_value=prev[key],upper_value=r[key],orientation='positive_to_negative' if r[key]<0 else 'negative_to_positive',reinversion=serial>=2))
            prev=r
    return out
def one_case(meta,A,G,H,parent,nom,errors,etas,steps,cap_steps):
    F,gn,ge=v85.factor(G);T,tn,te=v85.factor(H);u=v86.unit(A[int(meta['target_channel'])]);assert norm(u)>.99 and max(ge,te)<1e-9
    # Match exact v88 endpoint samples where available; replay all anchors actually used.
    seeds_map={};replay=[];updown=[];surf=[];hist=[];cuts=[]
    pp=parent[parent.branch=='independent'];exact={(float(r.error),float(r.min_efficiency)):float(r.tight_upper_leakage) for r in pp.itertuples(index=False)}
    for e in errors:
        seeds=[('adjoint',u)]
        for eta,g in pp.groupby('min_efficiency'):
            ar=g.iloc[int(np.argmin(abs(g.error.to_numpy()-e)))];c=v88.get_c(ar)
            ev=v88.oracle(c,F,T,u,float(ar.error));assert ev is not None
            delta=abs(ev['tight_upper_leakage']-ar.tight_upper_leakage);assert delta<5e-6,(meta,e,delta)
            replay.append(dict(**meta,error=e,anchor_error=float(ar.error),anchor_eta=float(eta),archived_upper=ar.tight_upper_leakage,recomputed_upper=ev['tight_upper_leakage'],absolute_error=delta,gram_error=max(ge,te)))
            seeds.append(('v88_eta_'+str(eta),c))
        # Fixed common v84 seed bank from the available floor anchors; no different bank by tested floor.
        for eta in (.1,.3,.5):
            nrow=nom.iloc[int(np.argmin(abs(nom.min_efficiency.to_numpy()-eta)))]
            seeds.append(('v84_eta_'+str(eta),v88.get_c(nrow)))
        seeds_map[e]=seeds
    for ie,e in enumerate(errors):
        solved={};prev=None
        for branch,ordered in [('eta_up',etas),('eta_down',list(reversed(etas)))]:
            if branch=='eta_down':prev=solved[('eta_up',etas[-1])][0]
            for eta in ordered:
                m=dict(**meta,error=e,min_efficiency=eta,branch=branch,model='ball',max_slice_gain=norm(A[int(meta['target_channel'])]))
                seedbank=seeds_map[e]+([('previous_floor',prev)] if prev is not None else [])
                c,ev,geo,h,cs=v87.design(seedbank,F,T,u,e,eta,steps);w=v88.get_w(ev)
                assert abs(norm(c)-1)<1e-8 and norm(w)<=e+1e-9 and ev['guaranteed_efficiency']>=eta-2e-9
                margin=ev['guaranteed_efficiency']-eta
                row=dict(**m,**ev,**geo,gain_margin=margin,floor_active=abs(margin)<=1e-8)
                solved[(branch,eta)]=(c,ev,row)
                updown.append(row)
                hist.extend(dict(**m,**r) for r in h);cuts.extend(dict(**m,**r) for r in cs)
                prev=c
        for eta in etas:
            c0,ev0,r0=solved[('eta_up',eta)];c1,ev1,r1=solved[('eta_down',eta)]
            a=v87.angle(c0,c1);wa=v87.angle(v88.get_w(ev0),v88.get_w(ev1))
            j=0 if ev0['tight_upper_leakage']<=ev1['tight_upper_leakage'] else 1
            c,ev,r=(c0,ev0,r0) if j==0 else (c1,ev1,r1);w=v88.get_w(ev)
            mm=dict(r);mm['branch']='retained';mm['retained_from']=r['branch']
            mm.update(v88.metrics(A,G,H,F,T,u,c,w,e))
            alt=v88.get_w(ev1 if j==0 else ev0)
            mm.update(witness_geometry(c,w,F,T,e,ev['tight_upper_leakage'],ev['witness_leakage'],cap_steps=cap_steps,alternatives=[('other_branch',alt)]))
            mm['full_ball_gap']=ev['tight_upper_leakage']-ev['witness_leakage'];mm['bracket_resolved']=mm['full_ball_gap']<=1e-6*max(1.,ev['tight_upper_leakage'])
            mm['v88_same_cell_upper']=exact.get((e,eta),np.nan);mm['v88_same_cell_relative_improvement']=1-ev['tight_upper_leakage']/mm['v88_same_cell_upper'] if np.isfinite(mm['v88_same_cell_upper']) else np.nan
            mm.update(dict(up_down_source_angle=a,up_down_witness_angle=wa,up_down_max_coefficient_difference=float(max(abs(c0-c1))),up_upper=ev0['tight_upper_leakage'],down_upper=ev1['tight_upper_leakage'],up_down_relative_upper_difference=abs(ev0['tight_upper_leakage']-ev1['tight_upper_leakage'])/max(ev['tight_upper_leakage'],1e-300),up_down_active_agreement=r0['floor_active']==r1['floor_active']))
            # Re-evaluate the *other branch* witness without changing c.
            alt=v88.get_w(ev1 if j==0 else ev0);mm['other_branch_fixed_source_ratio']=rr(c,alt,F,T)
            mm['other_branch_fixed_source_angle']=v87.angle(w,alt)
            o=np.array([mm[k] for k in OO]);mm['opposite_efficiency']=float(u@(c+o)) if np.all(np.isfinite(o)) else np.nan
            raw=A@(c+o) if np.all(np.isfinite(o)) else np.full(6,np.nan)
            mm.update({f'opposite_slice_raw_{i}':raw[i] for i in range(6)})
            if e>0 and mm['opposite_near_1e3']:assert np.isfinite(mm['opposite_angle']) and mm['opposite_angle']>=170-1e-7
            surf.append(mm)
        if ie%5==0 or ie==len(errors)-1:print('V89 RADIUS',ie+1,'/',len(errors),e,flush=True)
    by={(r['error'],r['min_efficiency']):r for r in surf};events=[];transitions=[];summ=[]
    for eta in etas:
        rows=[by[(e,eta)] for e in errors];events.extend(sign_events(rows,dict(**meta,min_efficiency=eta,fixed_error=np.nan),'error'))
        flags=[r['floor_active'] for r in rows];pairs=[(a,b) for a,b in zip(rows[:-1],rows[1:]) if a['floor_active']!=b['floor_active']]
        for l,h in pairs:transitions.append(dict(**meta,axis='error',min_efficiency=eta,fixed_error=np.nan,lower_coordinate=l['error'],upper_coordinate=h['error'],lower_active=l['floor_active'],upper_active=h['floor_active'],lower_margin=l['gain_margin'],upper_margin=h['gain_margin']))
        c0=np.array([rows[0][k] for k in CC]);ev=sign_events(rows,dict(**meta,min_efficiency=eta,fixed_error=np.nan),'error')
        for r in rows:r['source_angle_from_sector_zero']=v87.angle(c0,np.array([r[k] for k in CC]))
        summ.append(dict(**meta,min_efficiency=eta,active_count=sum(flags),released_count=len(flags)-sum(flags),gain_margin_max=max(r['gain_margin'] for r in rows),first_slack_error=next((r['error'] for r in rows if not r['floor_active']),np.nan),sign_events=len(ev),reinversions=sum(x['reinversion'] for x in ev),same_source_opposite_near_1e3=sum(r['opposite_near_1e3'] for r in rows),same_source_opposite_near_1e6=sum(r['opposite_near_1e6'] for r in rows),max_source_rotation=max(r['source_angle_from_sector_zero'] for r in rows)))
    for e in errors:
        rows=[by[(e,eta)] for eta in etas];events.extend(sign_events(rows,dict(**meta,min_efficiency=np.nan,fixed_error=e),'min_efficiency'))
        for i,r in enumerate(rows):
            r['price_previous_eta']=(r['tight_upper_leakage']-rows[i-1]['tight_upper_leakage'])/(r['min_efficiency']-rows[i-1]['min_efficiency']) if i else np.nan
            r['source_angle_from_lowest_floor']=v87.angle(np.array([rows[0][k] for k in CC]),np.array([r[k] for k in CC]))
            r['lowest_floor_candidate_capacity']=rows[0]['guaranteed_efficiency']
            r['lowest_floor_candidate_feasible']=rows[0]['guaranteed_efficiency']>=r['min_efficiency']-2e-9
            r['upper_minus_lowest_floor_upper']=r['tight_upper_leakage']-rows[0]['tight_upper_leakage']
        for l,h in zip(rows[:-1],rows[1:]):
            if l['floor_active']!=h['floor_active']:transitions.append(dict(**meta,axis='min_efficiency',min_efficiency=np.nan,fixed_error=e,lower_coordinate=l['min_efficiency'],upper_coordinate=h['min_efficiency'],lower_active=l['floor_active'],upper_active=h['floor_active'],lower_margin=l['gain_margin'],upper_margin=h['gain_margin']))
    return {'surface':surf,'floor_paths':updown,'sign_events':events,'active_transitions':transitions,'floor_summary':summ,'parent_replay':replay,'exchange_history':hist,'adversarial_scenarios':cuts}
def tests():
    # Exact hard case: c=e0, F only observes e1, T observes e0. +- e1 are not assumed exact; choose witness by oracle.
    c=np.zeros(N);c[0]=1;F=np.zeros((1,N));F[0,1]=1;T=np.zeros((1,N));T[0,0]=1;u=c.copy();e=.05
    ev=v88.oracle(c,F,T,u,e);w=v88.get_w(ev);s=witness_geometry(c,w,F,T,e,ev['tight_upper_leakage'],ev['witness_leakage'])
    assert s['opposite_near_1e3'] and s['opposite_angle']>=170
    # Non-antipodal asymmetric objective; cap cannot be presumed near-active.
    F=np.zeros((1,N));F[0,0]=1;F[0,1]=1;T=np.zeros((1,N));T[0,0]=1
    ev=v88.oracle(c,F,T,u,e);s=witness_geometry(c,v88.get_w(ev),F,T,e,ev['tight_upper_leakage'],ev['witness_leakage'])
    assert not s['opposite_near_1e3']
    assert len(radii())==len(set(radii())) and radii()[0]==0 and radii()[-1]==.1
    print('V89 OPPOSITE-CAP SYMMETRY/ASYMMETRY AND GRID TEST PASS',flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent-v84',default='population_geometry_v84');p.add_argument('--parent-v88',default='population_geometry_v88');p.add_argument('--out-dir',default='population_geometry_v89');p.add_argument('--profile',choices=['paired','focused','v88'],default='focused');p.add_argument('--steps',type=int,default=8);p.add_argument('--cap-steps',type=int,default=60);p.add_argument('--radii',type=float,nargs='+');p.add_argument('--floors',type=float,nargs='+');p.add_argument('--self-test',action='store_true');a=p.parse_args()
    tests();assert 1<=a.steps<=100 and 0<=a.cap_steps<=500
    errors=sorted(set(a.radii if a.radii is not None else ([0,.004,.012,.04,.062,.1] if a.self_test else radii())));etas=sorted(set(a.floors if a.floors is not None else ([.1,.3,.5] if a.self_test else FLOORS)))
    assert errors[0]==0 and 0<errors[-1]<=.1 and .001<=etas[0]<=etas[-1]<=1-errors[-1]
    p84=ROOT/'tests/v84_preflight/synthetic' if a.self_test else Path(a.parent_v84);p88=ROOT/'parent_v88_preflight/synthetic' if a.self_test else Path(a.parent_v88)
    h84=v85.authenticate(p84,a.self_test);h88=authenticate88(p88,a.self_test)
    b=pd.read_csv(p84/'bank_matrices.csv');g=pd.read_csv(p84/'gram_matrices.csv');n=pd.read_csv(p84/'frontier.csv');n=n[n.region=='whole'];pa=pd.read_csv(p88/'continuation.csv')
    bmap={k:x for k,x in b.groupby(KEY[:-1],sort=False)};gmap={k:x for k,x in g.groupby(KEY+['region'],sort=False)};nmap={k:x for k,x in n.groupby(KEY,sort=False)}
    configs=[(k,x) for k,x in pa.groupby(KEY,sort=True) if chosen(dict(zip(KEY,k)),a.profile,a.self_test)]
    assert len(configs)==(1 if a.self_test else {'paired':2,'focused':4,'v88':10}[a.profile]),len(configs)
    print('V89 PLAN',len(configs),'banks',len(errors),'radii',len(etas),'floors',2*len(configs)*len(errors)*len(etas),'local designs',flush=True)
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    counts={};summaries=[];surfsmall=[];rmax=0.;closures=[]
    empty={'sign_events':KEY+['min_efficiency','fixed_error','axis','quantity','deadband','event_number','lower_coordinate','upper_coordinate','lower_value','upper_value','orientation','reinversion'],'active_transitions':KEY+['axis','min_efficiency','fixed_error','lower_coordinate','upper_coordinate','lower_active','upper_active','lower_margin','upper_margin']}
    for idx,(key,rows) in enumerate(configs):
        meta=dict(zip(KEY,key));bank=bmap[key[:-1]];A=np.zeros((6,N));A[bank.output_channel.to_numpy(int),((bank.source_center.to_numpy(int)-2)//2)*6+bank.input_channel.to_numpy(int)]=bank.coefficient;G,H=v85.unpack(gmap[key+('whole',)])
        print('V89 BANK',idx+1,'/',len(configs),meta,flush=True)
        tables=one_case(meta,A,G,H,rows,nmap[key],errors,etas,a.steps,a.cap_steps)
        for name,rrs in tables.items():
            t=pd.DataFrame(rrs,columns=empty[name] if name in empty else None);path=out/(name+'.csv');t.to_csv(path,mode='a',header=not path.exists(),index=False);counts[name]=counts.get(name,0)+len(t)
            if name=='surface':
                surfsmall.append(t[['floor_active','gain_margin','full_ball_gap','bracket_resolved','opposite_near_1e3','opposite_near_1e6','opposite_gap_relative','up_down_source_angle','up_down_relative_upper_difference','price_previous_eta','error']])
                closures.append(max(t[c].abs().max() for c in t.columns if c.endswith('_closure_error')))
            elif name=='floor_summary':summaries.append(t)
            elif name=='parent_replay':rmax=max(rmax,float(t.absolute_error.max()))
        print('V89 BANK DONE',idx+1,'/',len(configs),counts['surface'],flush=True)
    s=pd.concat(surfsmall,ignore_index=True);ss=pd.concat(summaries,ignore_index=True);assert len(s)==len(configs)*len(errors)*len(etas) and max(closures)<1e-10
    rep=dict(classification='FINITE_RADIAL_STATIC_ACTIVE_SET_AND_SAME_SOURCE_OPPOSITE_WITNESS_DIAGNOSTIC_ONLY',arguments=vars(a),parent_v84_manifest=h84,parent_v88_manifest=h88,versions=dict(python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,pandas=pd.__version__),banks=len(configs),radii=errors,floors=etas,rows=counts,max_parent_replay_error=rmax,min_gain_margin=float(s.gain_margin.min()),maximum_network_closure_error=float(max(closures)),max_oracle_gap=float(s.full_ball_gap.max()),unresolved_brackets=int((~s.bracket_resolved).sum()),active_count=int(s.floor_active.sum()),same_source_opposite_near_1e3=int(s.opposite_near_1e3.sum()),same_source_opposite_near_1e6=int(s.opposite_near_1e6.sum()),opposite_ratio_exceeds_upper_tolerance=int((s.opposite_gap_relative<-1e-6).sum()),max_up_down_source_angle=float(s.up_down_source_angle.max()),max_up_down_relative_upper_difference=float(s.up_down_relative_upper_difference.max()),negative_price_estimates_gt_1e_6=int((s.price_previous_eta<-1e-6).sum()),limitations=LIMITS)
    (out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# v89 Active-set release and fixed-source antipodal audit\n\n'+json.dumps(rep,indent=2)+'\n\n'+ss.groupby('min_efficiency')[['active_count','reinversions','same_source_opposite_near_1e3','same_source_opposite_near_1e6']].sum().to_string()+'\n')
    (out/'csv_dictionary.json').write_bytes((ROOT/'V89_CSV_DICTIONARY.json').read_bytes());v85.write_manifest(out);print('V89 COMPLETE',json.dumps(rep),flush=True)
if __name__=='__main__':main()
