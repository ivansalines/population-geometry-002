from design import *
from scipy.interpolate import CubicSpline,PchipInterpolator,PPoly
from itertools import combinations
def curve(g,b,view,route):
    u=g.iloc[np.unique(np.r_[np.arange(0,len(g),2),len(g)-1])] if route=='coarse' else g
    ax=u.h if view=='hh' else (u.t_alt if route=='alt' else u.t)
    a=u.alpha_alt if route=='alt' else u.alpha
    y=(a-b.alpha-b.v*u.h)/u.h**2
    need(np.all(np.diff(ax)>0),'clock not monotone')
    return (PchipInterpolator if route=='shape' else CubicSpline)(ax,y,extrapolate=False)
def roots(f,g,x0,x1):
    need(max(f.x[0],g.x[0])<=x0<x1<=min(g.x[-1],f.x[-1]),'support')
    x=np.unique(np.r_[f.x,g.x,x0,x1]);x=x[(x>=x0)&(x<=x1)]
    c=np.stack([(f(x[:-1],nu=j)-g(x[:-1],nu=j))/k for j,k in [(3,6),(2,2),(1,1),(0,1)]])
    p=PPoly(c,x,extrapolate=False)
    z=p.roots(discontinuity=False,extrapolate=False)
    z=sorted(float(v) for v in z if np.isfinite(v) and x0<v<x1)
    out=[]
    for j,r in enumerate(z):
        d=min(1e-6,(r-(z[j-1] if j else x0))/3,((z[j+1] if j+1<len(z) else x1)-r)/3)
        if p(r-d)*p(r+d)<0 and min(abs(p(r-d)),abs(p(r+d)))>1e-13:out.append(r)
    return out
def shifts(pairs,y,labels):
    def row(p):return [int(k in p) for k in labels]
    X=np.array([row(p) for p in pairs]);n=len(labels)
    fit=np.linalg.lstsq(X,y,rcond=None)[0];res=y-X@fit
    loo=[]
    for j in range(len(pairs)):
        mask=np.arange(len(y))!=j
        loo.append(y[j]-X[j]@np.linalg.lstsq(X[mask],y[mask],rcond=None)[0])
    return fit,res,loo
def test():
    t=np.linspace(0,1,25)
    for c,n in [(t-.333,1),((t-.5)**2,0),((t-.3)*(t-.7),2)]:
        need(len(roots(CubicSpline(t,c),CubicSpline(t,t*0),0,1))==n,'root fixtures')
    for case in [0.,1.]:
        u=np.array([sum(DELTA[k]**2 for k in p) for p in PAIRS])
        u[0]+=case
        _,r,loo=shifts(PAIRS,u,NAMES)
        need((max(abs(r))<1e-12)==(case==0),'closure fixture')
    print('V104 GEOMETRY CONTROLS PASS',flush=True)
def score(times,designs):
    s=[];r=[];clos=[];scores=[]
    for view in VIEWS:
        sel=times[(times.view_id==view)&(times.route=='main')].set_index('pair')
        pairs=list(sel.index)
        if len(pairs)!=15 or not np.isfinite(sel.x).all():continue
        y=sel.x.values;f,errors,loo=shifts(pairs,y,NAMES)
        params=designs['coefficients'].query('view==@view and model=="additive"').iloc[0]
        for name,val in zip(NAMES,f):
            u=DELTA[name]
            pred=params.intercept/2+params.linear*u+params.quadratic*u*u
            s.append(dict(view=view,bank=name,delta=u,half_shift=val,centered=val-f.mean(),frozen=pred,difference=val-pred))
        for p,a,b in zip(pairs,errors,loo):r.append(dict(view=view,pair=p,residual=a,leave_pair_out=b))
        for a,b,c,d in combinations(NAMES,4):
            x=[sel.loc[p,'x']+sel.loc[q,'x'] for p,q in [(a+b,c+d),(a+c,b+d),(a+d,b+c)]]
            clos.append(dict(view=view,quartet=a+b+c+d,sum1=x[0],sum2=x[1],sum3=x[2],spread=np.ptp(x)))
        for model in MODELS:
            tmp=designs['predictions'].query('view==@view and model==@model and train==False')
            err=tmp.predicted.values-sel.loc[tmp.pair,'x'].values
            scores.append(dict(view=view,model=model,count=len(err),rmse=np.mean(err**2)**.5,worst=max(abs(err))))
    return dict(shifts=s,residuals=r,closure=clos,scores=scores)
def audit(o,banks,points,designs,refine=None):
    labels=list(banks.bank)
    rows=[];obs=[];old=read('events')
    ps=[p for p in PAIRS if all(k in labels for k in p)]
    for view in VIEWS:
        lo=.001 if view=='hh' else .00101
        for route in ['main','coarse','alt','shape']:
            fs={b.bank:curve(points[points.bank==b.bank],b,view,route) for b in banks.itertuples()}
            for p in ps:
                f,g=[fs[k] for k in p]
                z=roots(f,g,lo,.032)
                x=z[0] if len(z)==1 else np.nan
                if route=='main' and p[0] in OLD and p[1] in OLD:
                    v=old.query('view==@view and route=="main" and pair==@p and cross==True').iloc[0].x
                    need(abs(x-v)<1e-6,'v103 crossing replay '+p)
                rows.append(dict(view_id=view,route=route,pair=p,count=len(z),x=x,slope=float(f(x,1)-g(x,1))))
            if route=='main':
                for x in np.linspace(lo,.032,481):obs.append(dict(view_id=view,x=x,**{k:float(v(x)) for k,v in fs.items()}))
    times=pd.DataFrame(rows)
    times.to_csv(o/'crossings.csv',index=False)
    pd.DataFrame(obs).to_csv(o/'curves.csv',index=False)
    if refine:
        d=refine(times)
        d.to_csv(o/'refined.csv',index=False)
    contrasts=[]
    for c in designs['targets'].query('model=="additive"').itertuples():
        t=times.query('view_id==@c.view').pivot(index='route',columns='pair',values='x')
        if c.first not in t or c.second not in t:continue
        diff=t[c.first]-t[c.second]
        if refine and c.view=='hh':
            direct=d.set_index('pair').x
            diff.loc['direct']=direct[c.first]-direct[c.second]
        x=diff.loc['main'];spread=max(abs(diff-x)) if np.isfinite(diff).all() else np.nan
        # Sensitivity screen, not statistical error bounds.
        tol=max(1e-9,5*spread) if np.isfinite(spread) else np.nan
        grade='review'
        if np.isfinite(tol):
            grade='unresolved' if abs(x)<=tol else ('additive_closer' if abs(x-c.predicted)+tol<abs(x) else 'equal_closer' if abs(x)+tol<abs(x-c.predicted) else 'indeterminate')
        contrasts.append(dict(view=c.view,first=c.first,second=c.second,primary=c.primary,observed=x,additive=c.predicted,additive_residual=x-c.predicted,variation=spread,tolerance=tol,status=grade))
    for k,t in score(times,designs).items():
        if t:pd.DataFrame(t).to_csv(o/(k+'.csv'),index=False)
    if contrasts:pd.DataFrame(contrasts).to_csv(o/'contrasts.csv',index=False)
    return contrasts
