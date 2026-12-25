#!/usr/bin/env python3
"""Global numerical ratio frontier via trust-region multiplier intervals."""
import argparse,json,platform,heapq
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import brentq
import inspect_population_geometry_v91 as v91
v89=v91.v89;v88=v91.v88;v87=v91.v87;v86=v91.v86;v85=v91.v85
ROOT=v91.ROOT;KEY=v91.KEY;CC=v91.CC;N=24;norm=np.linalg.norm
FRAD=[.0003,.004,.01,.03,.04,.06,.1]
FLOORS=[.05,.1,.2,.3,.35,.4,.425,.45,.475,.5,.525,.55,.575,.6,.65,.7,.8,.9]
LIMITS=[
'Static frozen radial transfer only; no physical time evolution or dynamical stability claim.',
'Exact trust-region reduction and analytic interval inequalities in real arithmetic; implementation is float64 with conservative numerical cushions, NOT an interval-arithmetic certificate.',
'The global ratio bracket requires a strictly positive target-norm lower bound over the feasible gain set. Unresolved target positivity is reported separately.',
'Interval search may stop at a node budget or ratio sign ambiguity; these cells are explicitly not classified as globally resolved.',
'Boundary/interior multiplier labels are numerical primal/dual diagnostics and tolerances, not exact degeneracy or a topological assertion.',
'Four selected measured reference banks; extended high-floor frontier sampled at selected inherited radii.',
'Zero radius is outside this multiplier-boundary audit.'
]
def auth91(p,syn):
    m=p/'output_sha256.txt'
    if not syn:assert m.read_bytes()==(ROOT/'PARENT_V91_OUTPUT_SHA256.txt').read_bytes(),'Wrong v91 manifest'
    for l in m.read_text().splitlines():
        h,n=l.split('  ',1);assert v88.sha(p/n)==h,n
    print('V91 AUTHENTICATED',v88.sha(m),flush=True);return v88.sha(m)
def repair_diag(y,g,k):
    gn=norm(g);y=y/max(norm(y),1e-300)
    if g@y>=k-5e-14:return y
    if k>=gn-5e-14:return g/gn
    # Euclidean nearest unit vector with exact gain k.
    w=y-(g@y/gn**2)*g
    if norm(w)<1e-15:return g/gn
    return (k/gn)*(g/gn)+np.sqrt(max(0.,1-(k/gn)**2))*w/norm(w)
def diag_min(d,g,k):
    """Minimize diagonal quadratic on unit sphere and signed gain half-space.
    Return feasible upper and independent dual lower, not just local objective.
    Supports bottom degeneracy and zero bottom gain projection.
    """
    d=np.asarray(d,float);g=np.asarray(g,float);gn=norm(g);a=float(d.min());D=d-a
    if k>gn+2e-13:return None
    if gn==0:
        if k>0:return None
        y=np.zeros(len(d));y[np.argmin(d)]=1;return dict(y=y,upper=a,lower=a,mu=a,beta=0.)
    # Every returned lower uses either the trivial eigenvalue or the source dual.
    # Small scale cushion is numerical, not proof-grade rounding.
    def finish(y,lb,mu,beta):
        y=repair_diag(y,g,k);ub=float(d@(y*y))
        # cushion uses the value scale, not a huge uncoupled penalized top coefficient.
        pad=5e-13*max(1.,abs(lb),abs(ub),abs(mu))
        return dict(y=y,upper=ub+pad,lower=min(ub,max(a,lb))-pad,mu=mu,beta=beta)
    z=D==0;gb=norm(g[z])
    if k<=gb+1e-14:
        y=np.zeros(len(d))
        if gb>0:y[z]=g[z]/gb
        else:y[np.argmin(d)]=1
        return finish(y,a,a,0.)
    if k>=gn-2e-13:
        # Exact equality at k=||g||, or nearly saturated.
        y=g/gn;ub=float(d@(y*y));dd=max(abs(d).max(),1.)
        # For k close but not exactly equal, every feasible y is within this cap.
        lb=ub-2*dd*np.sqrt(max(0.,2*(1-k/gn))) 
        return finish(y,lb,a,0.)
    # Singular source multiplier if g is exactly orthogonal to the lowest eigenspace.
    if gb==0:
        zp=~z;w=g[zp]/D[zp];C=float(g[zp]@w)
        if C>0:
            beta=k/C;y=np.zeros(len(g));y[zp]=beta*w
            if norm(y)<=1:
                y[np.argmin(d)]=np.sqrt(max(0.,1-y@y))
                return finish(y,a+k*k/C,a,beta)
    pos=D[D>0];small=max(float(pos.min()) if len(pos) else 1.,1e-300);big=max(float(D.max()),small,1e-300)
    def yy(t):
        h=g/(D+t);return h/norm(h)
    lo=max(small*1e-16,1e-300);hi=max(big,1e-250)
    for _ in range(60):
        if float(g@yy(hi))>=k:break
        hi*=10
    else:return finish(g/gn,a,a,0.)
    if float(g@yy(lo))>=k:t=lo
    else:
        t=np.exp(brentq(lambda lt:float(g@yy(np.exp(lt)))-k,np.log(lo),np.log(hi),xtol=2e-13,rtol=2e-13))
    y=yy(t);den=float(np.sum(g*g/(D+t)));beta=k/den
    # Stable dual expression: a-t+k²/den, with the large-t cancellation removed.
    lb=a+(k*k-gn*gn+float(np.sum(g*g*D/(D+t))))/den
    return finish(y,lb,a-t,beta)
def spectral(G,H,r):
    M=G-r*r*H;m,V=np.linalg.eigh((M+M.T)*.5);scale=max(float(np.max(abs(m))),1e-300)
    return m/scale,V,scale
def coeff(m,t):return m+m*m/(t-m)
def boundary(m,g,k,e):
    L=max(0.,float(m[-1]));z=(m==L)&(m>0)
    # lambda=0, zero eigenvalues have no linear coupling, no excluded coordinates.
    keep=~z
    if not keep.any():return None
    d=np.zeros(np.sum(keep));v=m[keep];mask=(L-v)>0
    d[mask]=v[mask]+v[mask]**2/(L-v[mask])
    q=diag_min(d,g[keep],k)
    if q is None:return None
    y=np.zeros(len(m));y[keep]=q['y']
    p=np.zeros(len(m));pp=(L-m[keep])>0;p[keep]=np.divide(m[keep]*y[keep],L-m[keep],out=np.zeros(np.sum(keep)),where=pp)
    room=e*e-p@p;mix=np.nan;right=np.nan
    if L>0 and np.sum(z)==1:
        topgain=float(norm(g[z]));den=L*np.sqrt(max(room,0))
        mix=q['beta']*topgain/den if den>0 else np.inf
        right=room-(q['beta']*topgain/L)**2
    return dict(tau=L,y=y,upper=q['upper']+L*e*e,lower=q['lower']+L*e*e,beta=q['beta'],mu=q['mu'],room=room,mix=mix,right_derivative=right,sheet_gain_capacity=norm(g[keep]))
def global_q(G,H,u,e,eta,r,max_nodes=160,qtol=2e-10,stop_sign=True):
    """Global MIN_c MAX_d q_r by commuting the two infima.
    B_i(t) monotone decreasing and convex for t>max(0,m_max).
    On [a,b] the right tangent gives a diagonal lower problem at each endpoint;
    min of those two endpoints is a lower bound for the full interval.
    Also use monotone endpoint lower and explicit infinite-tail bound.
    """
    m,V,scale=spectral(G,H,r);g=V.T@u;k=eta+e;L=max(0.,float(m[-1]));cache={};best=None;bd=boundary(m,g,k,e)
    def update(x):
        nonlocal best
        if x is not None and (best is None or x['upper']<best['upper']):best=x
    def ev(t):
        t=float(t)
        if t in cache:return cache[t]
        if t<=L:return bd
        z=diag_min(coeff(m,t),g,k)
        if z is None:raise ValueError('infeasible gain')
        out=dict(tau=t,y=z['y'],upper=t*e*e+z['upper'],lower=t*e*e+z['lower'],mu=z['mu'],beta=z['beta'])
        cache[t]=out;update(out);return out
    update(bd)
    step=max(1e-9,1e-3*max(L,1e-3))
    # Robust initial sample scale; finite tail bound follows from B_i(t)>=m_i.
    seed=L+max(1.,1/max(e,1e-12))
    ev(seed)
    cap=max(L+step,(best['upper']-float(m[0]))/(e*e)+step)
    cap=max(cap,L+step)
    # Sampling helps find interior competitor without asserting its global optimality.
    for f in [1e-6,1e-4,.001,.01,.05,.2,.5,1.]:
        ev(L+f*(cap-L))
    # Tail (including samples outside cap) is bounded by the monotone affine expression.
    tail=cap*e*e+float(m[0])-5e-13
    def bound(a,b):
        rb=ev(b);d=coeff(m,b);dp=-(m/(b-m))**2
        # Both endpoints of the affine tangent lower envelope; minimum of a concave
        # infimum of affine functions on a compact scalar interval is at an endpoint.
        ta=diag_min(d+(a-b)*dp,g,k)
        # min over endpoints, using dual lower estimates at both.
        tangent=min(a*e*e+ta['lower'],rb['lower'])
        mono=a*e*e+rb['lower']-b*e*e
        val=max(tangent,mono)
        # Additional left tangent when it is numerically separated from the pole.
        if a>L+1e-11:
            ra=ev(a);d0=coeff(m,a);dp0=-(m/(a-m))**2
            tb=diag_min(d0+(b-a)*dp0,g,k)
            val=max(val,min(ra['lower'],b*e*e+tb['lower']))
        return val-5e-13
    knots=sorted(set([L,cap]+[x for x in cache if L<x<cap]))
    heap=[];seq=0;discard=np.inf
    for a,b in zip(knots[:-1],knots[1:]):
        z=bound(a,b);heapq.heappush(heap,(z,seq,a,b));seq+=1
    nodes=0
    def lb():return min(tail,discard,heap[0][0] if heap else np.inf)
    reason='node_budget'
    while heap and nodes<max_nodes:
        lower=lb()
        if stop_sign and best['upper']<-qtol:reason='feasible';break
        if stop_sign and lower>qtol:reason='infeasible';break
        if best['upper']-lower<=qtol:reason='q_gap_resolved';break
        z,_,a,b=heapq.heappop(heap)
        if z>=best['upper']-qtol:
            discard=min(discard,z);continue
        mid=a+(b-a)*.5
        if not a<mid<b:
            discard=min(discard,z);continue
        ev(mid);nodes+=1
        for l,h in [(a,mid),(mid,b)]:
            v=bound(l,h)
            if v>=best['upper']-qtol:discard=min(discard,v)
            else:heapq.heappush(heap,(v,seq,l,h));seq+=1
    lower=lb();upper=best['upper']
    # Numerical inconsistencies are visible instead of silently turning into a certificate.
    if lower>upper+1e-9:reason='bound_inconsistency'
    if upper<-qtol and reason!='bound_inconsistency':sign='feasible'
    elif lower>qtol and reason!='bound_inconsistency':sign='infeasible'
    else:sign='ambiguous'
    return dict(lower=lower,upper=upper,tau=best['tau'],tau_boundary=L,tau_excess=best['tau']-L,c=V@best['y'],norm_scale=scale,nodes=nodes,evals=len(cache),reason=reason,sign=sign,bd=bd,tail=tail,cap=cap,boundary_q=bd['upper'] if bd else np.nan)
def target_bound(H,u,e,eta):
    w,V=np.linalg.eigh((H+H.T)*.5);top=max(float(w[-1]),1e-300);keep=w>top*1e-12;z=V.T@u
    miss=norm(z[~keep]);dual=float(np.sum(z[keep]**2/w[keep])) if keep.any() else 0.
    num=eta-(1+e)*miss
    return num/np.sqrt(dual) if num>0 and dual>0 else 0.,miss
def actual_multiplier(G,H,c,e,r):
    m,V,_=spectral(G,H,r);L=max(0.,float(m[-1]));y=V.T@c;b=m*y;z=m==L;other=~z
    room=e*e-np.sum((b[other]/np.maximum(L-m[other],1e-300))**2)
    if L>0 and norm(b[z])<=1e-9*max(norm(b),1e-300) and room>=-1e-9*e*e:
        return L,0.,room,norm(y[z])
    def p(t):return norm(b/(t-m))
    a=L+1e-14;hi=L+max(1.,1/e)
    while p(hi)>e:hi=L+2*(hi-L)
    t=brentq(lambda t:p(t)-e,a,hi,xtol=1e-14,rtol=1e-13) if p(a)>e else a
    return t,t-L,room,norm(y[z])
def cell(meta,A,F,T,G,H,u,e,eta,seeds,hint,rtol,nodes,parent=None,scope='parent',hard_seed=None):
    lowerT,miss=target_bound(H,u,e,eta)
    best=None;hard_ev=None
    if hard_seed is not None and u@hard_seed-e>=eta-2e-9:
        hard_ev=v88.oracle(hard_seed,F,T,u,e)
        if hard_ev is not None:seeds=[hard_seed]+seeds
    for x in seeds+[u]:
        c=v86.repair(x,u,e,'ball',eta)
        if c is None:continue
        ev=v88.oracle(c,F,T,u,e)
        if ev is not None and (best is None or ev['tight_upper_leakage']<best[1]['tight_upper_leakage']):best=(c,ev)
    if best is None:raise ValueError('no_finite_seed')
    c,ev=best;hi=ev['tight_upper_leakage'];lo=0.;trace=[];ntrial=0;finalsign='none';tol=rtol*max(1.,hi)
    def trial(r,phase):
        nonlocal ntrial,finalsign
        q=global_q(G,H,u,e,eta,r,nodes,stop_sign=True);ntrial+=1;finalsign=q['sign']
        trace.append(dict(**meta,error=e,min_efficiency=eta,scope=scope,trial=ntrial,phase=phase,ratio=r,q_lower=q['lower'],q_upper=q['upper'],q_scale=q['norm_scale'],tau=q['tau'],tau_boundary=q['tau_boundary'],tau_excess=q['tau_excess'],tau_cap=q['cap'],tail_lower=q['tail'],nodes=q['nodes'],evals=q['evals'],search_status=q['reason'],sign=q['sign']))
        return q
    def accept(q,r):
        nonlocal c,hi,ev
        if lowerT<=0:return
        z=q['c'];z=z/norm(z)
        # Never repair a dual-feasible candidate silently: that would change the proof target.
        if u@z-e<eta-2e-9:return
        ee=v88.oracle(z,F,T,u,e)
        if ee is not None and ee['tight_upper_leakage']<hi:
            c,ev=z,ee;hi=ee['tight_upper_leakage']
    if lowerT>0:
        r0=max(0.,min(hi,hint)-tol)
        if r0>0:
            q=trial(r0,'hint_lower')
            if q['sign']=='infeasible':lo=r0
            elif q['sign']=='feasible':accept(q,r0)
        # If parent lower trial closes its bracket, there is no need for a full bisection.
        for _ in range(34):
            if hi-lo<=2.1*tol:break
            r=(lo+hi)/2;q=trial(r,'bisect')
            if q['sign']=='infeasible':lo=r
            elif q['sign']=='feasible':
                old=hi;accept(q,r)
                if hi>=old-1e-14:break
            else:
                # A nonresolved midpoint is never promoted to a bound. Try one quarter above/below.
                L=lo;U=hi
                ql=trial((L+r)/2,'ambiguous_left')
                if ql['sign']=='infeasible':lo=(L+r)/2
                elif ql['sign']=='feasible':accept(ql,(L+r)/2)
                if hi-lo<=2.1*tol:break
                if (r+U)/2<hi:
                    qu=trial((r+U)/2,'ambiguous_right')
                    if qu['sign']=='infeasible':lo=max(lo,(r+U)/2)
                    elif qu['sign']=='feasible':accept(qu,(r+U)/2)
                if lo<=L+1e-15 and hi>=U-1e-15:break
    # At the best feasible source, inspect the actual trust multiplier and the boundary inner solution.
    r=ev['witness_leakage'];m,V,sc=spectral(G,H,r);g=V.T@u;bd=boundary(m,g,eta+e,e);tau,ex,room,top=actual_multiplier(G,H,c,e,r)
    status='resolved_numeric_bracket' if lowerT>0 and hi-lo<=2.1*tol else ('target_positivity_unresolved' if lowerT<=0 else 'unresolved_global_gap')
    rclass='boundary_near' if ex<=1e-7*max(1.,tau) and top<=1e-6 else 'interior'
    if bd is None:bs='gain_outside_boundary_sheet'
    elif not np.isfinite(bd['mix']):bs='boundary_room_closed_or_undefined'
    else:bs='boundary_mix_admissible' if abs(bd['mix'])<=1 else 'boundary_mix_released'
    # At common ratio hi+tol, assess if the dual boundary can supply a feasible source.
    # This is not a continuous-in-r proof of the absence of all hard-case optima.
    probe_r=hi+tol;mp,Vp,_=spectral(G,H,probe_r);Lp=max(0.,float(mp[-1]));gp=Vp.T@u
    probe=boundary(mp,gp,eta+e,e);probe_cap=norm(gp[~((mp==Lp)&(mp>0))])-e
    if probe is None:
        compat='boundary_excluded_gain_at_probe'
    elif probe['lower']>2e-10:
        compat='boundary_excluded_q_at_probe'
    elif probe['upper']<=-2e-10 and probe['room']>=0:
        compat='boundary_feasible_at_probe'
    else:
        compat='boundary_probe_unresolved'
    if lowerT<=0:compat='target_positivity_unresolved'
    hard_relation='not_available'
    if hard_ev is not None:
        if hard_ev['witness_leakage']>hi+2e-8*max(1.,hi):hard_relation='sheet_candidate_disjointly_beaten'
        elif hard_ev['tight_upper_leakage']-lo<=3.2*tol:hard_relation='sheet_candidate_global_competitive'
        else:hard_relation='sheet_candidate_unresolved'
    w=v88.get_w(ev);data=dict(**meta,error=e,min_efficiency=eta,scope=scope,branch='global_frontier',global_lower=lo,global_upper=hi,global_gap=hi-lo,global_status=status,target_norm_uniform_lower=lowerT,target_projection_unresolved_norm=miss,ratio_tolerance=tol,trial_count=ntrial,total_nodes=sum(x['nodes'] for x in trace),last_sign=finalsign,ratio_witness=r,actual_tau_scaled=tau,actual_tau_excess_scaled=ex,actual_room=room,actual_top_overlap=top,multiplier_class=rclass,boundary_status=bs,boundary_q=bd['upper'] if bd else np.nan,boundary_mix_abs=abs(bd['mix']) if bd else np.nan,boundary_right_derivative=bd['right_derivative'] if bd else np.nan,boundary_gain_capacity=norm(g[~((m==max(0.,float(m[-1])))&(m>0))])-e,boundary_probe_ratio=probe_r,boundary_probe_q_lower=probe['lower'] if probe else np.nan,boundary_probe_q_upper=probe['upper'] if probe else np.nan,boundary_probe_room=probe['room'] if probe else np.nan,boundary_probe_gain_capacity=probe_cap,boundary_compatibility=compat,hard_candidate_relation=hard_relation,hard_candidate_upper=hard_ev['tight_upper_leakage'] if hard_ev is not None else np.nan,hard_candidate_lower=hard_ev['witness_leakage'] if hard_ev is not None else np.nan,eval_ratio=r,parent_ratio=parent.spectral_ratio if parent is not None else np.nan,parent_offset=parent.offset if parent is not None else np.nan,parent_upper=parent.tight_upper_leakage if parent is not None else np.nan,parent_lower=parent.witness_leakage if parent is not None else np.nan,relative_source_angle=v87.angle(c,v88.get_c(parent)) if parent is not None else np.nan,max_slice_gain=norm(A[int(meta['target_channel'])]),gain_margin=ev['guaranteed_efficiency']-eta)
    data.update(ev)
    data.update({f'slice_raw_{i}':x for i,x in enumerate(A@c)});data.update({f'witness_slice_raw_{i}':x for i,x in enumerate(A@(c+w))})
    assert lo<=hi+1e-9 and data['gain_margin']>=-2e-9 and abs(norm(c)-1)<1e-8
    return data,trace,c
def tests():
    # Diagonal source problem: verified against sampled feasible points.
    rng=np.random.default_rng(92);d=np.array([-2.,-.3,1.,9.]);g=np.array([.3,.5,.6,.4]);g/=norm(g);k=.7
    z=diag_min(d,g,k);assert z['upper']-z['lower']<1e-9 and g@z['y']>=k-1e-10
    a=rng.normal(size=(50000,4));a/=norm(a,axis=1)[:,None];a=a[a@g>=k]
    assert len(a)>0 and (a*a@d).min()>=z['lower']-1e-10
    # Known unconstrained spectral hard case at r0; sign below / above must separate.
    G=np.diag([.25,.36,.81,4.]);H=np.eye(4);e=.1;r0=np.sqrt((1-e*e)*.25+e*e*4)
    for r,sign in [(r0-1e-4,'infeasible'),(r0+1e-4,'feasible')]:
        q=global_q(G,H,g,e,.01,r,200);assert q['sign']==sign,(q,sign)
    # High-gain constraint excludes hard sheet. Verify interior exists and sign changes.
    q=global_q(G,H,g,e,.85,1.8,200);assert q['bd'] is None and q['tau_excess']>0 and q['sign']=='feasible',q
    # Check interval lower using direct trust-region maxima for independent feasible sample.
    r=1.2;q=global_q(G,H,g,e,.5,r,150,stop_sign=False)
    for c in a[:100]:
        if g@c-e<.5:continue
        p,_,_=v86.trust_max(G-r*r*H,c,e);assert p/q['norm_scale']>=q['lower']-1e-9
    print('V92 SOURCE DUAL / KNOWN HARD ROOT / INTERIOR AND INTERVAL BOUND TEST PASS',flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent-v84',default='population_geometry_v84');p.add_argument('--parent-v91',default='population_geometry_v91');p.add_argument('--out-dir',default='population_geometry_v92');p.add_argument('--profile',choices=['focused','paired'],default='focused');p.add_argument('--radii',type=float,nargs='+');p.add_argument('--frontier-radii',type=float,nargs='+',default=FRAD);p.add_argument('--floors',type=float,nargs='+',default=FLOORS);p.add_argument('--ratio-tol',type=float,default=2e-6);p.add_argument('--nodes',type=int,default=160);p.add_argument('--refine',type=int,default=4);p.add_argument('--self-test',action='store_true');a=p.parse_args()
    tests();assert 1e-9<=a.ratio_tol<=1e-3 and a.nodes>=8 and 0<=a.refine<=10 and all(0<x<1 for x in a.floors)
    p84=ROOT/'tests/v84_preflight/synthetic' if a.self_test else Path(a.parent_v84);p91=ROOT/'parent_v91_preflight/synthetic' if a.self_test else Path(a.parent_v91)
    h84=v85.authenticate(p84,a.self_test);h91=auth91(p91,a.self_test)
    b=pd.read_csv(p84/'bank_matrices.csv');g=pd.read_csv(p84/'gram_matrices.csv');pa=pd.read_csv(p91/'sheet_continuation.csv');assert (pa.branch=='spectral_sheet').all()
    if a.radii is not None:
        for e in a.radii:assert np.isclose(pa.error,e,atol=1e-12,rtol=0).any(),e
        pa=pa[np.any(np.isclose(pa.error.to_numpy()[:,None],a.radii,atol=1e-12,rtol=0),axis=1)]
    bmap={k:x for k,x in b.groupby(KEY[:-1],sort=False)};gmap={k:x for k,x in g.groupby(KEY+['region'],sort=False)}
    configs=[(k,x) for k,x in pa.groupby(KEY,sort=True) if v89.chosen(dict(zip(KEY,k)),a.profile,a.self_test)];assert len(configs)==(1 if a.self_test else {'focused':4,'paired':2}[a.profile])
    print('V92 PLAN',len(configs),'banks',sum(len(x) for k,x in configs),'parent sheet cells',flush=True)
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    allrows=[];traces=[];events=[];replay=[]
    for idx,(key,rows) in enumerate(configs):
        meta=dict(zip(KEY,key));bank=bmap[key[:-1]];A=np.zeros((6,N));A[bank.output_channel.to_numpy(int),((bank.source_center.to_numpy(int)-2)//2)*6+bank.input_channel.to_numpy(int)]=bank.coefficient;G,H=v85.unpack(gmap[key+('whole',)]);F,_,ge=v85.factor(G);T,_,he=v85.factor(H);u=v86.unit(A[int(meta['target_channel'])]);assert max(ge,he)<1e-9;G=F.T@F;H=T.T@T
        print('V92 BANK',idx+1,'/',len(configs),meta,flush=True)
        for ie,(e,gg) in enumerate(rows.groupby('error',sort=True)):
            e=float(e);e0=gg.loc[gg.offset.abs().idxmin()];free=v88.get_c(e0);free_r=float(e0.spectral_free_ratio)
            for _,ar in gg.iterrows():
                c=v88.get_c(ar);ee=v88.oracle(c,F,T,u,e);assert ee is not None
                dr=abs(ee['tight_upper_leakage']-ar.tight_upper_leakage);assert dr<5e-6
                replay.append(dict(**meta,error=e,min_efficiency=ar.min_efficiency,offset=ar.offset,archived_upper=ar.tight_upper_leakage,recomputed_upper=ee['tight_upper_leakage'],abs_error=dr,gram_error=max(ge,he)))
                row,tt,cc=cell(meta,A,F,T,G,H,u,e,float(ar.min_efficiency),[c],float(ar.spectral_ratio),a.ratio_tol,a.nodes,parent=ar,hard_seed=c)
                allrows.append(row);traces.extend(tt)
            if any(abs(e-f)<1e-12 for f in a.frontier_radii):
                fs=sorted(set(x for x in a.floors if x+e<=1-1e-8))
                found={};prev=free;prev_ratio=free_r
                def run(eta,scope='extended',extra=None):
                    nonlocal prev,prev_ratio
                    nearest=gg.iloc[int(np.argmin(abs(gg.min_efficiency.to_numpy()-eta)))]
                    seed=[free,prev,v88.get_c(nearest)]+([] if extra is None else extra)
                    hard=None
                    cap=float(e0.spectral_capacity);off=eta-cap
                    if off<=0:hard=free
                    else:
                        z,_=v91.solve_sheet(G,H,u,e,free_r,eta,float(e0.predicted_K),off)
                        if z is not None:hard=z[1][1]
                    row,tt,cc=cell(meta,A,F,T,G,H,u,e,eta,seed,max(free_r,prev_ratio),a.ratio_tol,a.nodes,scope=scope,hard_seed=hard)
                    allrows.append(row);traces.extend(tt);prev=cc;prev_ratio=row['ratio_witness'];found[eta]=(row,cc);return row
                for eta in fs:run(eta)
                # Refine the fixed-common-ratio boundary probe classification, not the
                # retained-source multiplier class. Unresolved cells are never forced into a transition.
                def cl(row):
                    a=row['boundary_compatibility']
                    return 'boundary_excluded_at_probe' if a.startswith('boundary_excluded') else a
                pairs=[(l,h) for l,h in zip(fs[:-1],fs[1:]) if {cl(found[l][0]),cl(found[h][0])}=={'boundary_feasible_at_probe','boundary_excluded_at_probe'}]
                for l,h in pairs:
                    L0=l;H0=h
                    for j in range(a.refine):
                        mid=(l+h)/2;row=run(mid,'extended_refine',[found[l][1],found[h][1]])
                        if cl(row)==cl(found[l][0]):l=mid
                        elif cl(row)==cl(found[h][0]):h=mid
                        else:break
                    events.append(dict(**meta,error=e,initial_floor_low=L0,initial_floor_high=H0,floor_low=l,floor_high=h,index_width=h-l,low_class=cl(found[l][0]),high_class=cl(found[h][0]),low_status=found[l][0]['global_status'],high_status=found[h][0]['global_status'],low_mix=found[l][0]['boundary_mix_abs'],high_mix=found[h][0]['boundary_mix_abs']))
            if ie%5==0 or ie==rows.error.nunique()-1:print('V92 RADIUS',ie+1,'/',rows.error.nunique(),e,'rows',len(allrows),flush=True)
    f=pd.DataFrame(allrows);t=pd.DataFrame(traces) if traces else pd.DataFrame(columns=KEY+['error','min_efficiency','scope','trial','phase','ratio','q_lower','q_upper','q_scale','tau','tau_boundary','tau_excess','tau_cap','tail_lower','nodes','evals','search_status','sign']);rr=pd.DataFrame(replay);ee=pd.DataFrame(events) if events else pd.DataFrame(columns=KEY+['error','initial_floor_low','initial_floor_high','floor_low','floor_high','index_width','low_class','high_class','low_status','high_status','low_mix','high_mix'])
    tables={'global_frontier':f,'dual_interval_trials':t,'parent_replay':rr,'multiplier_transition':ee};counts={}
    for name,x in tables.items():x.to_csv(out/(name+'.csv'),index=False);counts[name]=len(x)
    par=f[f.scope=='parent'];ext=f[f.scope!='parent'];resolved=f.global_status=='resolved_numeric_bracket'
    report=dict(classification='FINITE_STATIC_GLOBAL_DUAL_INTERVAL_NUMERICAL_BRACKET_DIAGNOSTIC',arguments=vars(a),parent_v84_manifest=h84,parent_v91_manifest=h91,versions=dict(python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,pandas=pd.__version__),rows=counts,status_counts=f.global_status.value_counts().to_dict(),parent_status_counts=par.global_status.value_counts().to_dict(),extended_status_counts=ext.global_status.value_counts().to_dict(),multiplier_counts=f.multiplier_class.value_counts().to_dict(),boundary_status_counts=f.boundary_status.value_counts().to_dict(),boundary_compatibility_counts=f.boundary_compatibility.value_counts().to_dict(),hard_candidate_relation_counts=f.hard_candidate_relation.value_counts().to_dict(),resolved_numeric_brackets=int(resolved.sum()),max_parent_replay_error=float(rr.abs_error.max()),max_resolved_global_gap=float(f.loc[resolved,'global_gap'].max()) if resolved.any() else None,median_global_gap=float(f.global_gap.median()),max_global_gap=float(f.global_gap.max()),min_uniform_target_norm=float(f.target_norm_uniform_lower.min()),min_gain_margin=float(f.gain_margin.min()),parent_candidate_improvement_count=int((par.global_upper<par.parent_upper-2e-7).sum()),parent_disjoint_improvement_count=int((par.global_upper<par.parent_lower-2e-8).sum()),parent_boundary_count=int((par.multiplier_class=='boundary_near').sum()),extended_interior_count=int((ext.multiplier_class=='interior').sum()),transition_count=len(ee),limitations=LIMITS)
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# v92 Dual multiplier boundary and global numerical gain frontier\n\n'+json.dumps(report,indent=2)+'\n')
    (out/'csv_dictionary.json').write_bytes((ROOT/'V92_CSV_DICTIONARY.json').read_bytes());v85.write_manifest(out);print('V92 COMPLETE',json.dumps(report),flush=True)
if __name__=='__main__':main()
