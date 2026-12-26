"""Common-support spline audit. All polynomial pieces use an affine local coordinate."""
from pathlib import Path
import numpy as np,pandas as pd,scipy,sys,json,platform
from scipy.interpolate import CubicSpline, PchipInterpolator, PPoly
from numpy.polynomial import Polynomial as Poly
from itertools import combinations
from inspect_population_geometry_v103 import parent,D,PAIRS,must,auth
LABELS='ABCD'
def tag(i,j):return LABELS[i]+LABELS[j]
def unique(values,tol=1e-10):
    v=np.sort(values)
    return v[np.r_[True,np.diff(v)>tol]] if len(v) else v
def rank(y):return ''.join(LABELS[i] for i in np.argsort(y))
def inversions(y):return sum(int(y[i]>y[j]) for i,j in PAIRS)
def build(raw,banks,axis,den,route):
    alt=route=='alt'; interpolate=PchipInterpolator if route=='pchip' else CubicSpline
    curves=[]
    for b in banks.itertuples():
        g=raw[raw.delta==b.delta]
        a=g.alpha_alt if alt else g.alpha
        t=g.t_alt if alt else g.t
        u=g.h if den=='h' else t
        x=g.h if axis=='h' else t
        y=(a-b.alpha-b.v*u)/u**2 if den!='alpha' else a
        must(np.all(np.diff(x)>0),'clock not monotone')
        curves.append(interpolate(x,y,extrapolate=False))
    return curves
def audit(curves,left,right,info,logs,release=None):
    # Rebase each polynomial to a common knot vector. No extrapolation.
    x=unique([left,right]+[v for f in curves for v in f.x if left<v<right],1e-15)
    co=np.stack([np.stack([f(x[:-1],nu=j)/fac for j,fac in [(3,6),(2,2),(1,1),(0,1)]]) for f in curves],axis=-1)
    F=PPoly(co,x,extrapolate=False)
    def zeros(p):
        return unique([v for v in p.roots(extrapolate=False,discontinuity=False) if np.isfinite(v) and left<v<right])
    candidates=[left,right];events=[]
    def pair(i,j):return PPoly(co[:,:,j]-co[:,:,i],x,extrapolate=False)
    for i,j in PAIRS:
        f=pair(i,j);zs=unique(zeros(f),1e-8);crit=zeros(f.derivative())
        candidates.extend(crit);candidates.extend(zs)
        for k,r in enumerate(zs):
            eps=min(1e-6,(r-(zs[k-1] if k else left))/3,((zs[k+1] if k+1<len(zs) else right)-r)/3)
            change=bool(f(r-eps)*f(r+eps)<0 and min(abs(f(r-eps)),abs(f(r+eps)))>1e-13)
            events.append(dict(**info,pair=tag(i,j),x=r,slope=float(f(r,1)),cross=change,
                               before=rank(F(r-eps)),after=rank(F(r+eps))))
        test=np.r_[left,crit,right]
        logs['pairs'].append(dict(**info,pair=tag(i,j),start_gap=float(f(left)),end_gap=float(f(right)),
             roots=len(zs),min_abs=0 if len(zs) else min(abs(f(test)))))
    logs['events'].extend(sorted(events,key=lambda e:e['x']))
    # Minimize diameter over all switches and stationary points. Minimize variance
    # using the polynomial derivative on every contributing interval.
    xt=unique(candidates);wt=np.ptp(F(xt),axis=1);xm=xt[wt.argmin()]
    if info['route']=='main':
        # variance is degree six in each interval
        centered=co-co.mean(2,keepdims=True)
        vc=np.zeros((7,len(x)-1))
        for i in range(4):
            for j in range(4):vc[i+j]+=np.mean(centered[i]*centered[j],axis=1)
        V=PPoly(vc,x,extrapolate=False)
        xv=np.r_[left,zeros(V.derivative()),right];rms_x=xv[V(xv).argmin()]
        spread=np.std(F(rms_x))
        for omit in range(4):
            ys=np.delete(F(xt),omit,axis=1);w=np.ptp(ys,axis=1)
            logs['subsets'].append(dict(**info,omitted=LABELS[omit],x=xt[w.argmin()],width=min(w)))
        for v,y in zip(np.linspace(left,right,401),F(np.linspace(left,right,401))):
            logs['profiles'].append(dict(**info,x=v,**dict(zip(LABELS,y)),width=np.ptp(y),sigma=np.std(y),order=rank(y),inversions=inversions(y)))
    else:rms_x=spread=None
    vals=F(xm);start=np.ptp(F(left))
    logs['focus'].append(dict(**info,left=left,right=right,first=rank(F(left)),last=rank(F(right)),
        crossings=sum(e['cross'] for e in events),start_width=start,end_width=np.ptp(F(right)),
        x=xm,width=np.ptp(vals),ratio=np.ptp(vals)/start,rms_x=rms_x,sigma=spread,
        release_width=np.ptp(release) if release is not None else None,**dict(zip(LABELS,vals))))
    return F
def laws(logs,F,banks,left,right):
    # Three other banks determine the quadratic in delta at each x. No test bank
    # contributes to its reconstructed curve.
    measured={e['pair']:e['x'] for e in logs['events'] if e['view']=='hh' and e['route']=='main' and e['cross']}
    ref=parent('crossings').query('Q==1269 and root==2 and metric=="beff"')
    for i,j in PAIRS:
        key=tag(i,j);x=measured.get(key,np.nan)
        prior=ref[(ref.d1==D[i])&(ref.d2==D[j])].h.iloc[0]
        ai,aj=banks.iloc[i],banks.iloc[j]
        cubic=-(aj.bh-ai.bh)/(aj.ch-ai.ch)
        for test,other in [(i,j),(j,i)]:
            use=[k for k in range(4) if k!=test]
            weights=np.linalg.solve(np.vander(D[use]*100,3).T,np.vander([D[test]*100],3)[0])
            coef=F.c[:,:,use]@weights-F.c[:,:,other]
            pred=PPoly(coef,F.x,extrapolate=False)
            zs=pred.roots(extrapolate=False,discontinuity=False)
            z=zs[0] if len(zs)==1 else np.nan
            logs['laws'].append(dict(pair=key,held=LABELS[test],leverage=sum(abs(weights)),observed=x,v102=prior,
                         shift=x-prior,cubic=cubic,cubic_error=cubic-x,predicted=z,count=len(zs),error=z-x))
    # One common crossing vs a law affine in the pair sum. Score held-out
    # banks, each using only the three training edges excluding that bank.
    for test in range(4):
        train=[(i,j) for i,j in PAIRS if test not in (i,j)]
        xx=[D[i]+D[j] for i,j in train];yy=[measured[tag(i,j)] for i,j in train]
        a,b=np.polynomial.polynomial.polyfit(xx,yy,1)
        for i,j in PAIRS:
            if test not in (i,j):continue
            u=D[i]+D[j];x=measured[tag(i,j)]
            logs['sum_rule'].append(dict(pair=tag(i,j),held=LABELS[test],delta_sum=u,observed=x,common=np.mean(yy),
                intercept=a,slope=b,predicted=a+b*u,error=a+b*u-x,common_error=np.mean(yy)-x))
def analyze(o,full):
    auth()
    def read(n):return pd.read_csv(o/(n+'.csv'),float_precision='round_trip')
    raw,banks=read('endpoints'),read('banks')
    must(np.array_equal(banks.delta.values,D),'delta order')
    logs={n:[] for n in ['pairs','events','focus','profiles','subsets','laws','sum_rule']}
    for axis,den in [('h','h'),('t','h'),('h','t'),('t','t'),('h','alpha')]:
        view=axis+den
        for route in ['main','alt','pchip']:
            fs=build(raw,banks,axis,den,route)
            lo,hi=(.001,.032) if axis=='h' else (.00101,.032)
            must(all(f.x[0]<=lo and hi<=f.x[-1] for f in fs),'common interval')
            rel={'h':banks.bh,'t':banks.bt,'alpha':banks.alpha}[den].values
            f=audit(fs,lo,hi,dict(view=view,route=route),logs,rel)
            if view=='hh' and route=='main':laws(logs,f,banks,lo,hi)
    # Geometric controls use the full server grid even in quick mode.
    p=parent('paths').query('root==2 and h>=.0015 and h<=.030')
    for field in ['kappa','half_second']:
        for route,col in [('main',field),('wide',field+'_wide')]:
            fs=[CubicSpline(g.h,g[col],extrapolate=False) for d,g in p.groupby('delta',sort=True)]
            audit(fs,.0015,.030,dict(view=field,route=route),logs)
    tables={n:pd.DataFrame(rows) for n,rows in logs.items()}
    for n,t in tables.items():t.to_csv(o/(n+'.csv'),index=False)
    stats=dict(full=full,python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,
        rows={k:len(v) for k,v in dict(**tables,endpoints=raw,banks=banks).items()})
    (o/'run_report.json').write_text(json.dumps(stats,indent=2))
    print(tables['focus'].query('route=="main"')[['view','first','last','crossings','x','width','ratio']].to_string(index=False))
    print(tables['laws'][['pair','held','observed','shift','predicted','error']].to_string(index=False))
    from export_v103 import export
    export(o)
if __name__=='__main__':
    o=Path(sys.argv[1]);analyze(o,len(pd.read_csv(o/'endpoints.csv'))>128)
