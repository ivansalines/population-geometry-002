#!/usr/bin/env python3
"""Weak-slope crossing conditioning and phase sensitivity. See README.md."""
from inspect_population_geometry_v106 import (I,ROOT,PAIRS,NAMES,X,Q,curves,crossing,rms,
    sha,need,parent,verify,fixtures,DELTA,read,ROUTES)
from pathlib import Path
from functools import lru_cache
from scipy.optimize import brentq
from scipy.stats import spearmanr
import argparse,platform,json,scipy
import numpy as np,pandas as pd
P=I/'population_geometry_v106'
def data():
    old,knots=verify()
    mf=P/'output_sha256.txt'
    need(sha(mf)=='289c0da9c257da405798e5d00132ff4f8f112b89eefb1ec9a573f284a919ab13','parent v106')
    for line in mf.read_text().splitlines():
        h,k=line.split(maxsplit=1);need(sha(P/k)==h,k)
    b,s=read('solver',P).set_index('bank'),read('fresh',P)
    need(len(s)==5958,'v106 size')
    for k in NAMES:
        g=s[s.bank==k]
        need(np.array_equal(g.h,np.arange(32,1025)/32000),'gain coverage')
        need(np.array_equal(g.iloc[::2].values,knots[knots.bank==k][g.columns].values),'v105 replay')
    return (old,knots),(b,s)
def generate(b,s,quick):
    from matrix_v104 import seed,release,finite,archived
    parent();init=seed();out=[];records=[]
    grid=np.array([.004015625,.012,.021015625]) if quick else np.arange(64,2049)/64000.
    for k in NAMES:
        if k in 'BEF':
            with np.load(I/'population_geometry_v104'/('bank_'+k+'.npz'),allow_pickle=False) as t:
                mats=tuple(t[j] for j in ('A','G','H'))
        else:mats=archived(DELTA[k])
        m,j,c2,c3=release(mats,init);base=m.rates(0.)
        need(abs(j['alpha']-b.loc[k,'alpha'])<1e-10 and abs(j['v']-b.loc[k,'v'])<1e-8,'release '+k)
        old=s[s.bank==k].set_index('h');err=alt=0.;n=0
        for ix,h in enumerate(grid):
            if ix%128==0:print('V107 BANK',k,ix+1,'/',len(grid),flush=True)
            a,t,aa,tt=finite(m,h,base,c2,c3)
            out.append((k,DELTA[k],h,a,t,aa,tt));alt=max(alt,abs(a-aa),abs(t-tt))
            if h in old.index:
                err=max(err,max(abs(old.loc[h,['alpha','t','alpha_alt','t_alt']].values-[a,t,aa,tt])))
                n+=1
        need(n==(1 if quick else 993) and max(err,alt)<1e-7,'endpoint replay '+k)
        records.append(dict(bank=k,delta=DELTA[k],alpha=j['alpha'],v=j['v'],shared=n,replay_max=err,route_max=alt,
                            min_gap=m.min_top_gap,min_excess=m.min_regular_excess,max_residual=m.max_residual))
    return pd.DataFrame(records).set_index('bank'),pd.DataFrame(out,columns='bank delta h alpha t alpha_alt t_alt'.split())
def times(route,ver):
    if ver==105:
        e=read('pair_zeros',I);e=e[e.route==route]
        return e.set_index('pair').loc[PAIRS,'zero'].to_numpy()
    e=read('events',P);e=e[(e.route==route)&(e.model=='linear')]
    return e.set_index('pair').loc[PAIRS,'observed'].to_numpy()
def evaluator(C):
    """Bracket the physical crossings. Check the inherited polynomial count separately."""
    fun,h,a,t=C
    @lru_cache(None)
    def Y(l):
        x=(1-l)*h+l*t
        need(np.all(np.diff(x,axis=1)>0),'clock order')
        g={k:fun(xx,y,extrapolate=False) for k,xx,y in zip(NAMES,x,a)}
        return np.array([brentq(lambda z:g[i](z)-g[j](z),.00101,.032,xtol=1e-16) for i,j in PAIRS])
    return Y
def comp(y,i):return float(Q[i]@y)
def slope(Y,i,z,d):
    return comp(Y(z+d)-Y(z-d),i)/(2*d)
def components(i,dy,s):
    terms=-Q[i]*dy/s
    near=np.array([len(set(PAIRS[i])&set(p))==1 for p in PAIRS])
    far=np.array([not set(PAIRS[i])&set(p) for p in PAIRS])
    return terms[i],terms[near].sum(),terms[far].sum()
def test():
    fixtures()
    need(np.allclose(Q@X,0) and np.allclose(Q@Q,Q),'projector')
    i=PAIRS.index('DE');w=np.zeros(15);w[i]=2.
    need(abs(sum(components(i,w,-3))-.4)<1e-12,'self impulse')
    for s in [1.,-.01,1e-5]:
        y=lambda l:Q[i]*(l-.2)*s/Q[i,i]
        need(abs(slope(y,i,.2,.0001)/s-1)<1e-9,'signed slope')
        dy=Q[i]*1e-9/Q[i,i]
        need(abs(comp(y(.2+sum(components(i,dy,s)))+dy,i))<1e-14,'linear transfer')
def freeze(source):
    rows=[]
    for route in ROUTES:
        z=times(route,106);last=times(route,105)
        y=evaluator(curves(*source,route))
        for i,k in enumerate(PAIRS):
            s=slope(y,i,z[i],.0001)
            need(abs(s)>1e-10,'singular reference')
            rows.append(dict(route=route,pair=k,old=z[i],slope=s,condition=1/abs(s),previous=z[i]-last[i],
              fourth_order=(z[i]-last[i])/16,stress=1e-10/abs(s)))
    return pd.DataFrame(rows)
def analyze(A,B,fr,quick):
    rows=[];stats=[];ledger=[];local=[]
    for route in ROUTES:
        print('V107 TRANSFER',route,flush=True)
        ca=curves(*A,route);cb=curves(*B,route);Y=evaluator(ca);V=evaluator(cb)
        time=times(route,105 if quick else 106)
        # Check sign changes over the observed v105/v106 handover range plus buffers.
        xs=np.linspace(.09,.32,13 if quick else 93)
        curve=np.array([Q@V(l) for l in xs])
        need(np.all(np.diff(curve,axis=0)*np.sign(curve[-1])>0),'sampled monotonicity')
        if not quick:
            for l in np.linspace(0,1,21):
                need(max(abs(crossing(cb,l)[0]-V(l)))<1e-9,'polynomial cross-check')
        base=fr[fr.route==route].set_index('pair')
        phase0=Q@(V(0.)-Y(0.))
        for i,k in enumerate(PAIRS):
            z=time[i];s=slope(Y,i,z,1e-4);s2=slope(Y,i,z,5e-5)
            need(abs(s)>1e-10 and s*s2>0,'slope guard')
            if not quick:
                need(abs(s/base.loc[k,'slope']-1)<1e-4,'frozen slope')
                s=base.loc[k,'slope']
            dy=V(z)-Y(z);dr=comp(dy,i)
            predicted=-dr/s
            own,adj,other=components(i,dy,s)
            need(abs(own+adj+other-predicted)<1e-14,'network closure')
            for j,p in enumerate(PAIRS):
                ledger.append(dict(route=route,pair=k,source=p,dx=dy[j],projector=Q[i,j],contribution=-Q[i,j]*dy[j]/s))
            # The target root is not used in the correction above.
            ids=np.flatnonzero(curve[:-1,i]*curve[1:,i]<0)
            need(len(ids)==1,'target bracket '+k)
            j=ids[0];zz=brentq(lambda l:comp(V(l),i),xs[j],xs[j+1],xtol=1e-12)
            if quick:need(abs(zz-times(route,106)[i])<2e-8,'v106 event replay')
            actual=zz-z;gap=comp(Y(z),i)
            need(abs(gap/s)<2e-8,'old zero replay')
            sf=slope(V,i,z,1e-4)
            need(sf*s>0,'orientation')
            correction=-comp(V(z),i)/sf
            row=dict(route=route,pair=k,old=z,new=zz,slope=s,fine_slope=sf,step_rel=abs(s2/s-1),condition=1/abs(s),
                forcing=dr,at_zero=-phase0[i]/s,shift=actual,predicted=predicted,error=predicted-actual,
                newton=correction,old_defect=-gap/s,own=own,adjacent=adj,disjoint=other,stress=1e-10/abs(s))
            rows.append(row)
            if route=='main':
                for dl in np.linspace(-.0001,.0001,21):
                    local.append(dict(pair=k,offset=dl,reference=comp(Y(z+dl),i),target=comp(V(z+dl),i),tangent=dr+s*dl))
        g=pd.DataFrame(rows[-15:]).set_index('pair')
        d=g['shift'];a=abs(d);c=g.condition;force=abs(g.forcing)
        stats.append(dict(route=route,weakest=c.idxmax(),largest_shift=a.idxmax(),largest_forcing=force.idxmax(),
            observed_rms=rms(d),local_rmse=rms(g.error),zero_rmse=rms(g.at_zero-d),newton_rmse=rms(g.newton-d),
            max_error=max(abs(g.error)),rho_condition=spearmanr(c,a).statistic,rho_forcing=spearmanr(force,a).statistic,
            order_changes=int(sum((g.old.rank()!=g.new.rank()))),max_slope_change=max(g.step_rel),
            max_replay=max(abs(g.old_defect)),de_share=d['DE']**2/(d@d)))
    return {k:pd.DataFrame(a) for k,a in [('transfer',rows),('scores',stats),('network',ledger),('local',local)]}

def forward(fr,df):
    a=fr.set_index(['route','pair'])
    z=df.set_index(['route','pair'])['shift'].reindex(a.index)
    out=[]
    for model,d in [('zero',a.previous*0),('repeat',a.previous),('fourth_order',a.fourth_order)]:
        for route in ROUTES:
            yy=z.loc[route];p=d.loc[route]
            out.append(dict(route=route,model=model,rmse=rms(yy-p),worst=max(abs(yy-p)),de_error=p['DE']-yy['DE']))
    return pd.DataFrame(out)
def main():
    arg=argparse.ArgumentParser(description=__doc__);arg.add_argument('--preflight',action='store_true');arg.add_argument('--out-dir',type=Path)
    a=arg.parse_args();q=a.preflight
    o=a.out_dir or Path('population_geometry_v107'+('_preflight' if q else ''))
    need(__debug__ and np.finfo(np.longdouble).eps<1e-17,'enable assertions and extended long double')
    o.mkdir(exist_ok=False,parents=True)
    test();old,ref=data()
    fixed=ROOT/'frozen_v106.csv';fr=read('frozen_v106',ROOT)
    pd.testing.assert_frame_equal(fr,freeze(ref),rtol=1e-4,atol=1e-12)
    (o/'forecast.csv').write_bytes(fixed.read_bytes());digest=sha(fixed)
    print('V107 FROZEN',digest,flush=True)
    rec,pts=generate(*ref,q)
    out=analyze(old,ref,fr,True) if q else analyze(ref,(rec,pts),fr,False)
    if not q:out['prospective']=forward(fr,out['transfer'])
    out.update(solver=rec.reset_index(),fresh=pts)
    for k,d in out.items():
        need(np.isfinite(d.select_dtypes('number').values).all(),k+' nonfinite')
        d.to_csv(o/(k+'.csv'),index=False)
    need(sha(o/'forecast.csv')==digest,'freeze changed')
    print(out['scores'].to_string(index=False,float_format=lambda x:f'{x:.8g}'))
    if not q:print(out['prospective'].to_string(index=False))
    from report107 import export
    export(o,out,dict(preflight=q,python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,
                 forecast_sha256=digest,parent_sha256=sha(P/'output_sha256.txt'),fresh=len(pts),transfer='105 to 106' if q else '106 to 107'))
    print('V107 COMPLETE',o,flush=True)
if __name__=='__main__':main()
