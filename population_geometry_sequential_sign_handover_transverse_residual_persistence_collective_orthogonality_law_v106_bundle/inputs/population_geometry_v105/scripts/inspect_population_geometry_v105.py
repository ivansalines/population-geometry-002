#!/usr/bin/env python3
"""Population Geometry v105. Use the complete bundle for the solver and data."""
from pathlib import Path
import argparse,sys,platform,scipy,json
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq
from design import ROOT,I,PAIRS,NAMES,DELTA,sha,need
from analysis104 import roots
P=I/'population_geometry_v104'
X=np.array([[float(k in p) for k in NAMES] for p in PAIRS])
W=np.linalg.pinv(X)
Q=np.eye(15)-X@W
d=np.array([DELTA[p[0]]*DELTA[p[1]] for p in PAIRS])
z=Q@d
Z=np.column_stack([X,d])
def rms(x):return float(np.sqrt(np.mean(np.square(x))))
def cos(x,y):return float(x@y/(np.linalg.norm(x)*np.linalg.norm(y)))
def read(n):return pd.read_csv(P/(n+'.csv'),float_precision='round_trip')
def parent():
    f=P/'output_sha256.txt'
    need(sha(f)=='78c71555ee9f997b39967aa808fa50ae5d69fc23d01ad99d30b17645ee22eba7','v104 checksum list')
    for line in f.read_text().splitlines():
        h,k=line.split(maxsplit=1);need(sha(P/k)==h,k)
    return read('banks').set_index('bank'),read('endpoints')
def refresh(banks,samples,quick):
    from matrix_v104 import archived,seed,release,finite
    initial=seed();rows=[];rec=[]
    grid=np.array([.001,.012,.032]) if quick else np.arange(16,513)/16000.
    for k in NAMES:
        if k in 'BEF':
            with np.load(P/('bank_'+k+'.npz'),allow_pickle=False) as dat:
                data=tuple(dat[j] for j in ('A','G','H'))
        else:data=archived(DELTA[k])
        m,b,c2,c3=release(data,initial)
        base=m.rates(0.)
        need(abs(b['alpha']-banks.loc[k,'alpha'])<1e-10 and abs(b['v']-banks.loc[k,'v'])<1e-8,'release replay '+k)
        ref=samples[samples.bank==k].set_index('h')
        err=0.;alt=0.
        for j,h in enumerate(grid):
            if j%64==0:print('V105',k,j+1,'/',len(grid),flush=True)
            a,t,aa,tt=finite(m,h,base,c2,c3)
            rows.append((k,DELTA[k],h,a,t,aa,tt))
            alt=max(alt,abs(a-aa),abs(t-tt))
            if quick or j%2==0:
                err=max(err,max(abs(ref.loc[h,['alpha','t','alpha_alt','t_alt']].values-[a,t,aa,tt])))
        need(err<1e-7 and alt<1e-7,'endpoint replay '+k)
        rec.append(dict(bank=k,delta=DELTA[k],alpha=b['alpha'],v=b['v'],replay_max=err,route_max=alt,
                        min_gap=m.min_top_gap,min_excess=m.min_regular_excess,max_residual=m.max_residual))
    return pd.DataFrame(rec).set_index('bank'),pd.DataFrame(rows,columns='bank delta h alpha t alpha_alt t_alt'.split())
def loo(M,y):
    a=[]
    for i in range(len(y)):
        keep=np.arange(len(y))!=i
        coef,_,rank,_=np.linalg.lstsq(M[keep],y[keep],rcond=None)
        need(rank==M.shape[1],'holdout rank')
        a.append(y[i]-M[i]@coef)
    return np.array(a)
def controls():
    need(np.linalg.matrix_rank(X)==6 and np.linalg.matrix_rank(Q,tol=1e-10)==9,'graph ranks')
    y=X@np.arange(1.,7)
    need(max(abs(Q@y))<1e-12 and max(abs(Q@(y+y**2)))>1,'nonlinear fixture')
    need(max(abs(Q@((np.sqrt(1+4*(y+y**2))-1)/2)))<1e-12,'inverse fixture')
    need(abs((Q@np.eye(15)[0])[0]-.6)<1e-12 and max(abs(loo(Z,y+d)))<1e-11,'edge fixtures')
    for v,n in [(lambda x:x-.25,1),(lambda x:(x-.5)**2,0),(lambda x:(x-.2)*(x-.7),2)]:
        x=np.linspace(0.,1.,25)
        need(len(roots(CubicSpline(x,v(x)),CubicSpline(x,0*x),0,1))==n,'root fixtures')
def curves(banks,samples,route):
    fun=PchipInterpolator if route=='shape' else CubicSpline
    a=[];t=[]
    for k in NAMES:
        g=samples[samples.bank==k].sort_values('h')
        if route=='coarse':g=g.iloc[::2]
        h=g.h.to_numpy()
        if a:need(np.array_equal(h,grid),'different supports')
        grid=h
        v,clock=(g.alpha_alt,g.t_alt) if route=='alt' else (g.alpha,g.t)
        a.append((v.to_numpy()-banks.loc[k,'alpha']-banks.loc[k,'v']*h)/h**2)
        t.append(clock.to_numpy())
    return fun,grid,np.array(a),np.array(t)
def crossing(C,l):
    fun,h,a,t=C
    x=(1-l)*h+l*t
    need(np.all(np.diff(x,axis=1)>0),'clock samples')
    fs={k:fun(xx,y,extrapolate=False) for k,xx,y in zip(NAMES,x,a)}
    vals=[];slopes=[]
    for i,j in PAIRS:
        f,g=fs[i],fs[j]
        rr=roots(f,g,.00101 if l else .001,.032)
        need(len(rr)==1,f'{l} {i+j} root count {len(rr)}')
        r=rr[0];vals.append(r);slopes.append(f(r,1)-g(r,1))
    need(min(abs(np.array(slopes)))>1e-6,'near tangent')
    return np.array(vals),np.array(slopes)
def reference(C,l,k=None):
    fun,h,a,t=C
    T=fun(h,(1-l)*h+l*(t.mean(axis=0) if k is None else t[k]),extrapolate=False)
    D=T.derivative()
    need(min(D(h))>0 and not len(D.roots(extrapolate=False)),'reference monotonicity')
    return T
def pull(T,y):
    g=np.array([brentq(lambda h:T(h)-v,T.x[0],T.x[-1],xtol=1e-16) for v in y])
    need(max(abs(T(g)-y))<1e-14,'pullback round trip')
    return g
def split(C,l,h,y):
    T=reference(C,l)
    g=pull(T,y);p=X@(W@h)
    terms=np.array([Q@T(p),Q@(T(h)-T(p)),Q@(y-T(h))])
    need(np.max(abs(terms.sum(axis=0)-Q@y))<1e-14 and max(abs(Q@g-Q@h-Q@(g-h)))<1e-14,'transport closure')
    return g,terms
def audit(banks,samples,quick):
    out={k:[] for k in ['edges','metrics','shifts','quartets','deletions','transport','sweep','path','references','sensitivity','replay']}
    ref=read('crossings').set_index(['route','view_id','pair'])
    all_y={}
    for route in ['main','alt','shape','coarse']:
        C=curves(banks,samples,route)
        h,dh=crossing(C,0);y,dy=crossing(C,1);g,terms=split(C,1,h,y)
        for tag,v,s in [('hh',h,dh),('th',y,dy)]:
            for p,r,dr in zip(PAIRS,v,s):
                change=r-ref.loc[(route,tag,p),'x']
                if quick:need(abs(change)<1e-11,'v104 crossings replay')
                out['replay'].append(dict(route=route,view=tag,pair=p,x=r,slope=dr,change=change))
        all_y[route]={'h':h,'t':y,'pull':g}
        if route=='main':
            for j,p in enumerate(PAIRS):
                out['transport'].append(dict(pair=p,warp=terms[0,j],carried=terms[1,j],alignment=terms[2,j],
                    raw=(Q@y)[j],gain=(Q@h)[j],pull=(Q@g)[j],q=(g-h)[j],q_residual=(Q@(g-h))[j]))
            for k,name in enumerate('ABCDEF*'):
                T=reference(C,1,None if name=='*' else k)
                r=Q@pull(T,y)
                out['references'].append(dict(reference='mean' if name=='*' else name,rms=rms(r),cos_h=cos(r,Q@h),cos_pull=cos(r,Q@g),
                    opposite_h=int(np.sum(r*(Q@h)<0)),max_change=max(abs(r-Q@g))))
        for l in np.linspace(0,1,41 if quick else 101):
            v,_=crossing(C,l)
            gp,parts=split(C,l,h,v)
            r=Q@v;u=Q@gp
            out['sweep'].append(dict(route=route,lam=l,raw_rms=rms(r),pull_rms=rms(u),cos_raw=cos(Q@h,r),cos_pull=cos(Q@h,u),
                                     warp_rms=rms(parts[0]),carried_rms=rms(parts[1]),alignment_rms=rms(parts[2])))
            if route=='main':
                for p,rv,uv in zip(PAIRS,r,u):out['path'].append(dict(lam=l,pair=p,raw=rv,pull=uv))
    for label,y in all_y['main'].items():
        b=W@y;r=Q@y;beta=z@r/(z@z)
        lp=loo(X,y);lm=loo(Z,y)
        need(max(abs(X.T@r))<1e-14 and max(abs(lp-r/.6))<1e-14,'orthogonality')
        for k,f in zip(NAMES,b):
            out['shifts'].append(dict(view=label,bank=k,delta=DELTA[k],half_shift=f,centered=f-b.mean()))
        for i,p in enumerate(PAIRS):
            spread=max(abs((Q@a[label])[i]-r[i]) for a in all_y.values())
            out['edges'].append(dict(view=label,pair=p,x=y[i],fit=(X@b)[i],residual=r[i],bilinear=beta*z[i],loo_add=lp[i],loo_product=lm[i],
                                     spread=spread,resolved=bool(abs(r[i])>spread)))
        for route,a in all_y.items():
            w=a[label]
            out['sensitivity'].append(dict(view=label,route=route,rms=rms(Q@w),max_change=max(abs(Q@(w-y))),cos_h=cos(Q@w,Q@a['h'])))
        out['metrics'].append(dict(view=label,rms=rms(r),peak=max(abs(r)),fraction=rms(r)/y.std(),cos_h=cos(r,Q@all_y['main']['h']),
                        opposite_h=int(sum(r*(Q@all_y['main']['h'])<0)),beta=beta,cos_product=cos(r,z),loo_add=rms(lp),loo_product=rms(lm)))
        for a,b1,c,e in combinations(NAMES,4):
            pair_sum=lambda i,j:y[PAIRS.index(i)]+y[PAIRS.index(j)]
            s=np.array([pair_sum(a+b1,c+e),pair_sum(a+c,b1+e),pair_sum(a+e,b1+c)])
            out['quartets'].append(dict(view=label,quartet=a+b1+c+e,sum1=s[0],sum2=s[1],sum3=s[2],spread=np.ptp(s)))
        for j,k in enumerate(NAMES):
            mask=X[:,j]==0;M=np.delete(X[mask],j,axis=1)
            u=np.linalg.lstsq(M,y[mask],rcond=None)[0];b0=np.delete(b,j)
            out['deletions'].append(dict(view=label,bank=k,rms=rms(y[mask]-M@u),centered_change=max(abs(u-u.mean()-b0+b0.mean())),
                                       order_stable=bool(np.all(u.argsort()==b0.argsort()))))
    return {k:pd.DataFrame(v) for k,v in out.items()}

def competition(out):
    """Fit the clock on training edges only. Invert it before scoring."""
    tests=[];preds=[]
    for label in ('h','t','pull'):
        y=out['edges'].loc[out['edges']['view']==label,'x'].values
        w=Q@(y*y);r=Q@y;k=-(r@w)/(w@w)
        m=1+2*k*.032
        need(min(1,m)>0,'nonmonotone clock')
        err=[];ks=[]
        for j,p in enumerate(PAIRS):
            mask=np.arange(15)!=j
            v=y[mask];M=X[mask];u=np.linalg.pinv(M)
            a=v-M@(u@v);c=v*v-M@(u@(v*v))
            kj=-(a@c)/(c@c);ks.append(kj)
            need(1+2*kj*.032>0,'nonmonotone held-out clock')
            t=X[j]@(u@(v+kj*v*v))
            pred=brentq(lambda x:x+kj*x*x-t,.001,.032,xtol=1e-16)
            err.append(y[j]-pred)
            preds.append(dict(view=label,pair=p,k_train=kj,predicted=pred,error=err[-1]))
        tests.append(dict(view=label,k=k,min_derivative=min(1.,m),cos_templates=cos(w,z),reclocked_rms=rms(r+k*w),
                          loo_clock=rms(err),k_min=min(ks),k_max=max(ks)))
    out['quadratic']=pd.DataFrame(tests);out['held_clock']=pd.DataFrame(preds)
def locate(out,banks,samples):
    events=[]
    for route,g in out['sweep'].groupby('route'):
        C=curves(banks,samples,route)
        h=crossing(C,0)[0];r=Q@h
        def value(l):return (Q@crossing(C,l)[0])@r/(r@r)
        for j in np.flatnonzero(np.diff(np.signbit(g.cos_raw.to_numpy()))):
            lo,hi=g.lam.iloc[j:j+2]
            l=brentq(value,lo,hi,xtol=1e-10)
            y=crossing(C,l)[0];gp,_=split(C,l,h,y)
            events.append(dict(route=route,left=lo,right=hi,lam=l,raw_rms=rms(Q@y),pull_rms=rms(Q@gp),cos_raw=cos(Q@y,r),cos_pull=cos(Q@gp,r)))
    out['turns']=pd.DataFrame(events,columns='route left right lam raw_rms pull_rms cos_raw cos_pull'.split())
def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--preflight',action='store_true')
    arg.add_argument('--out-dir',type=Path)
    a=arg.parse_args();quick=a.preflight
    o=a.out_dir or Path('population_geometry_v105'+('_preflight' if quick else ''))
    need(__debug__ and np.finfo(np.longdouble).eps<1e-17,'enable assertions and extended long double')
    o.mkdir(exist_ok=False,parents=True)
    controls();banks,samples=parent()
    print('V105 graph, root, clock and v104 hash checks PASS')
    rec,pts=refresh(banks,samples,quick)
    if not quick:banks,samples=rec,pts
    out=audit(banks,samples,quick);competition(out);locate(out,banks,samples)
    out.update(solver=rec.reset_index(),fresh=pts)
    from report105 import export
    export(o,out,quick,dict(python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,
                           parent_sha256=sha(P/'output_sha256.txt'),preflight=quick,n_used=len(samples),n_fresh=len(pts)))
    for k in ['metrics','quadratic','turns']:print(out[k].to_string(index=False,float_format=lambda x:f'{x:.9g}'))
    print('V105 complete',o)
if __name__=='__main__':main()
