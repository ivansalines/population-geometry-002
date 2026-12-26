#!/usr/bin/env python3
"""Population Geometry v106. Forecast from gain alone, score against clock continuation."""
import sys,platform,json,argparse
from pathlib import Path
from functools import lru_cache
import numpy as np,pandas as pd,scipy
from scipy.optimize import brentq,minimize_scalar
from inspect_population_geometry_v105 import (I,ROOT,PAIRS,NAMES,X,Q,curves,crossing,rms,cos,
    sha,need,parent,controls,refresh,DELTA)
P=I/'population_geometry_v105'
ROUTES=['main','alt','coarse','shape']
def read(name,p=P):
    return pd.read_csv(p/(name+'.csv'),float_precision='round_trip')
def verify():
    need(sha(I/'MEASURED_SHA256.txt')=='5eccb986ec5dfa6275ee4f73dc7b1f7c14831b775b73cacb050c7f43d1492d30','measured manifest')
    need(sha(P/'output_sha256.txt')=='66a2db5981c1a682766c07be40378f163cfd9e7082fa8e689f5fe9e143776afc','v105 manifest')
    for line in (P/'output_sha256.txt').read_text().splitlines():
        h,k=line.split(maxsplit=1);need(sha(P/k)==h,k)
    for line in (I/'MEASURED_SHA256.txt').read_text().splitlines():
        h,k=line.split(maxsplit=1)
        if k in ['./transition.csv','./pair_zeros.csv']:need(sha(I/k)==h,k)
    b,s=read('solver').set_index('bank'),read('fresh')
    need(len(s)==2982 and not s.duplicated(['bank','h']).any(),'grid size')
    for k in NAMES:need(np.array_equal(s[s.bank==k].h.values,np.arange(16,513)/16000.),k)
    return b,s

def new_grid(b,s,quick):
    from matrix_v104 import seed,release,finite,archived
    parent()
    init=seed();out=[];records=[]
    # Fresh half-step grid in full mode. The shared knots are solved again as well.
    grid=np.array([.00403125,.012,.02103125]) if quick else np.arange(32,1025)/32000.
    for k in NAMES:
        if k in 'BEF':
            with np.load(I/'population_geometry_v104'/('bank_'+k+'.npz'),allow_pickle=False) as t:
                mats=tuple(t[j] for j in ('A','G','H'))
        else:mats=archived(DELTA[k])
        m,j,c2,c3=release(mats,init);base=m.rates(0.)
        need(abs(j['alpha']-b.loc[k,'alpha'])<1e-10 and abs(j['v']-b.loc[k,'v'])<1e-8,'release '+k)
        old=s[s.bank==k].set_index('h');err=alt=0.;n=0
        for ix,h in enumerate(grid):
            if ix%100==0:print('V106 BANK',k,ix+1,'/',len(grid),flush=True)
            a,t,aa,tt=finite(m,h,base,c2,c3)
            out.append((k,DELTA[k],h,a,t,aa,tt));alt=max(alt,abs(a-aa),abs(t-tt))
            if h in old.index:
                err=max(err,max(abs(old.loc[h,['alpha','t','alpha_alt','t_alt']].values-[a,t,aa,tt])))
                n+=1
        need(n==(1 if quick else 497) and max(err,alt)<1e-7,'endpoint replay '+k)
        records.append(dict(bank=k,delta=DELTA[k],alpha=j['alpha'],v=j['v'],shared=n,replay_max=err,route_max=alt,
                            min_gap=m.min_top_gap,min_excess=m.min_regular_excess,max_residual=m.max_residual))
    return pd.DataFrame(records).set_index('bank'),pd.DataFrame(out,columns='bank delta h alpha t alpha_alt t_alt'.split())

def jets(C):
    """Continuous-coordinate implicit derivatives of the crossing at zero blend."""
    f,h,a,t=C
    base={k:(f(h,y,extrapolate=False),f(h,x-h,extrapolate=False)) for k,y,x in zip(NAMES,a,t)}
    y,den=crossing(C,0)
    first=[];second=[]
    for (i,j),x,d in zip(PAIRS,y,den):
        A,D=base[i];B,E=base[j]
        w=(A(x,1)*D(x)-B(x,1)*E(x))/d
        def term(a,g):
            r=w-g(x)
            return 2*a(x,1)*g(x,1)*r-a(x,2)*r*r
        first.append(w);second.append((term(A,D)-term(B,E))/d)
    u=Q@y;v=Q@first;c=Q@second/2
    need(max(abs(X.T@u))<1e-13 and np.all(u*v<0),'initial orientation')
    return u,v,c
def real_roots(coef):
    return sorted(float(z.real) for z in np.polynomial.polynomial.polyroots(coef) if abs(z.imag)<1e-9 and 0<z.real<1)
def moments(u,v):
    z=-u/v;w=v*v/(v@v);m=w@z;var=w@((z-m)**2)
    need(m>0,'forward minimum')
    return z,w,m,var
def forecast(u,v,c):
    zero,w,m,var=moments(u,v)
    if np.any(c):
        def one(p):
            z=real_roots(p);need(len(z)==1,'ambiguous quadratic branch')
            return brentq(lambda x:np.polynomial.polynomial.polyval(x,p),0.,1.,xtol=1e-16)
        zero=np.array([one(p) for p in zip(u,v,c)])
        t=one([u@u,u@v,u@c]);m=one([u@v,v@v+2*u@c,3*v@c,2*c@c])
        need(v@v+2*u@c+6*(v@c)*m+6*(c@c)*m*m>0,'minimum curvature')
    else:
        t=m+var/m
        need(abs(t+u@u/(u@v))<1e-13 and abs(m+u@v/(v@v))<1e-13,'moment closure')
    F=lambda l:u+v*l+c*l*l
    need(np.all((zero>0)&(zero<1)) and 0<t<1 and 0<m<1,'prediction support')
    need(max(abs(F(zero)))<1e-13 and abs(u@F(t))<1e-13*(u@u),'event closure')
    return zero,m,t,F
def fixtures():
    controls()
    v=np.arange(1.,16);z=np.linspace(.13,.28,15);u=-z*v
    pred,m,t,F=forecast(u,v,np.zeros(15))
    need(t>m and abs(rms(F(t))/rms(u)-np.sqrt((t-m)/m))<1e-12,'asynchronous law')
    _,m,t,F=forecast(-.2*v,v,np.zeros(15))
    need(abs(t-m)<1e-14 and rms(F(m))<1e-13,'synchronous law')
    _,m,t,F=forecast(u,v,.01*v)
    need(abs(F(m)@(v+.02*v*m))<1e-11 and abs(F(t)@u)<1e-11,'quadratic check')
def freeze(b,s):
    rows=[]
    for route in ROUTES:
        u,v,c=jets(curves(b,s,route));z,w,m,var=moments(u,v)
        for label,C in [('linear',np.zeros(15)),('quadratic',c)]:
            roots,minimum,turn,F=forecast(u,v,C)
            for i,k in enumerate(PAIRS):
                rows.append(dict(route=route,model=label,pair=k,u=u[i],v=v[i],c=C[i],weight=w[i],zero=roots[i],minimum=minimum,turn=turn,
                    gap=turn-minimum,at_turn=F(turn)[i],min_rms=rms(F(minimum)),turn_rms=rms(F(turn)),variance=var))
    return pd.DataFrame(rows)
def target(C,route,quick):
    @lru_cache(None)
    def F(l):return Q@crossing(C,float(l))[0]
    # The preflight uses the published v105 refinements and main path.
    if quick:
        e=read('pair_zeros',I);e=e[e.route==route].set_index('pair').loc[PAIRS]
        a=read('transition',I).set_index('route').loc[route]
        z=e.zero.values;m=a.minimum;t=a.turn
        need(max(abs(F(t)-e.at_turn.values))<2e-12 and abs(rms(F(m))-a.min_rms)<1e-12,'preflight agreement')
        p=read('path').pivot(index='lam',columns='pair',values='raw')[PAIRS]
        if route=='main':x=p.index.values;path=p.values
        else:x=np.arange(0,1.001,.05);path=np.array([F(l) for l in x])
    else:
        x=np.unique(np.r_[np.arange(201)*.005,np.arange(120,291)*.001].round(9))
        path=np.array([F(l) for l in x])
        def bracket(y,fn):
            idx=np.flatnonzero(y[:-1]*y[1:]<0)
            need(len(idx)==1 and not np.any(y==0),'unresolved or multiple zero')
            i=idx[0]
            return brentq(fn,x[i],x[i+1],xtol=1e-12)
        z=np.array([bracket(path[:,i],lambda l:F(l)[i]) for i in range(15)])
        t=bracket(path@path[0],lambda l:F(l)@path[0])
        j=np.argmin((path**2).sum(axis=1));need(0<j<len(x)-1,'boundary minimum')
        lo,hi=x[j-1],x[j+1]
        r=minimize_scalar(lambda l:rms(F(l))*1e6,method='bounded',bounds=(lo,hi),options={'xatol':1e-11})
        need(r.success and lo<r.x<hi,'minimum search');m=r.x
    need(np.all(np.diff(path,axis=0)*np.sign(path[-1])>0),'sampled monotonicity')
    need(abs(cos(F(t),F(0)))<1e-6 and rms(F(t))>0,'collective event')
    return z,m,t,F,x,path

def stationary(F,m,step):
    def slope(l):
        g=(F(l+step)-F(l-step))/(2*step)
        return F(l)@g
    return brentq(slope,m-.00015,m+.00015,xtol=1e-12)

def analyze(b,s,fr,quick):
    events=[];scores=[];traj=[];checks=[]
    for route in ROUTES:
        print('V106 CONTINUATION',route,flush=True)
        C=curves(b,s,route)
        z,m,t,F,x,path=target(C,route,quick)
        U=F(0);R=F(t);M=F(m)
        u0,v0,c0=jets(C)
        st=.005;f1=F(st);f2=F(2*st)
        tangent=(4*f1-f2-3*U)/(2*st)
        diff=(f2-2*f1+U)/(2*st**2)
        m1=stationary(F,m,.0001);m2=stationary(F,m,.00005)
        checks.append(dict(route=route,minimum=m,stationary_100=m1,stationary_50=m2,turn=t,gap=t-m,min_rms=rms(M),turn_rms=rms(R),
            initial_rms=rms(U),relative=rms(R)/rms(U),before=int(sum(z<t)),slope_rel=rms(v0-tangent)/rms(tangent),
            curvature_rel=rms(c0-diff)/rms(diff),gap_proxy=m*(rms(R)/rms(U))**2,
            derivative_at_min=cos(M,F(m+1e-5)-F(m-1e-5)),cos_turn=cos(R,U)))
        for model in ['linear','quadratic']:
            d=fr[(fr.route==route)&(fr.model==model)].set_index('pair').loc[PAIRS]
            u,v,c=[d[k].values for k in ['u','v','c']]
            p=d.zero.values;pm,pt=d.minimum.iloc[0],d.turn.iloc[0]
            A=lambda l:u+v*l+c*l*l
            inv=sum((z[i]-z[j])*(p[i]-p[j])<0 for i in range(15) for j in range(i))
            order=np.argsort(np.argsort(z))+1;rank=np.argsort(np.argsort(p))+1
            r=A(pt);dev=(p-z)
            for i,k in enumerate(PAIRS):
                events.append(dict(route=route,model=model,pair=k,observed=z[i],predicted=p[i],error=dev[i],rank=order[i],
                         forecast_rank=rank[i],at_turn=R[i],forecast_turn_component=r[i],share=R[i]**2/(R@R),
                         forecast_share=r[i]**2/(r@r),before=bool(z[i]<t),forecast_before=bool(p[i]<pt)))
            scores.append(dict(route=route,model=model,correct_ranks=sum(order==rank),inversions=inv,rmse=rms(dev),
                  max_error=max(abs(dev)),min_spacing=min(np.diff(sorted(z))),turn_error=pt-t,minimum_error=pm-m,
                  gap_error=(pt-pm)-(t-m),gap_rel=((pt-pm)-(t-m))/(t-m),forecast_gap=pt-pm,forecast_turn=pt,forecast_minimum=pm,
                  turn_rms_rel=rms(r)/rms(R)-1,min_rms_rel=rms(A(pm))/rms(M)-1,transverse_cos=cos(R,r),
                  before=int(sum(p<pt)),max_share_error=max(abs(r*r/(r@r)-R*R/(R@R)))))
        if route=='main':
            for l in sorted(set([*x,*np.linspace(.193,.200,36),m,t])):
                y=F(l);alpha=(y@U)/(U@U)
                traj.append(dict(lam=l,raw=rms(y),linear=rms(u+l*v),quadratic=rms(u+l*v+l*l*c),parallel=alpha*rms(U),
                                 transverse=rms(y-alpha*U),switched=int(sum(z<l)),linear_error=rms(y-u-l*v),
                                 quadratic_error=rms(y-u-l*v-l*l*c)))
    return {k:pd.DataFrame(a) for k,a in [('events',events),('scores',scores),('profile',traj),('checks',checks)]}
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--preflight',action='store_true');parser.add_argument('--out-dir',type=Path)
    a=parser.parse_args();quick=a.preflight
    o=a.out_dir or Path('population_geometry_v106'+('_preflight' if quick else ''))
    need(__debug__ and np.finfo(np.longdouble).eps<1e-17,'extended precision and Python assertions required')
    o.mkdir(exist_ok=False,parents=True)
    b,s=verify();fixtures()
    fr=freeze(b,s);fp=o/'forecast.csv';fr.to_csv(fp,index=False)
    fixed=ROOT/'frozen_v105.csv'
    if fixed.exists():
        pd.testing.assert_frame_equal(fr,read('frozen_v105',ROOT),atol=2e-8,rtol=1e-7)
        fp.write_bytes(fixed.read_bytes())
    else:need(quick,'frozen forecast absent')
    fr=read('forecast',o);digest=sha(fp)
    print('V106 PREDICTIONS FIXED',digest,flush=True)
    rec,pts=new_grid(b,s,quick)
    if not quick:b,s=rec,pts
    out=analyze(b,s,fr,quick)
    need(sha(fp)==digest,'frozen table changed')
    out.update(solver=rec.reset_index(),fresh=pts,forecast=fr)
    for k,d in out.items():
        need(np.isfinite(d.select_dtypes('number').values).all(),k+' nonfinite')
        if k!='forecast':d.to_csv(o/(k+'.csv'),index=False)
    print(out['scores'].to_string(index=False,float_format=lambda x:f'{x:.8g}'))
    from report106 import export
    export(o,out,dict(preflight=quick,python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,
                      forecast_sha256=digest,source_v105=sha(P/'output_sha256.txt'),fresh=len(pts),used=len(s)))
    print('V106 COMPLETE',o,flush=True)
if __name__=='__main__':main()
