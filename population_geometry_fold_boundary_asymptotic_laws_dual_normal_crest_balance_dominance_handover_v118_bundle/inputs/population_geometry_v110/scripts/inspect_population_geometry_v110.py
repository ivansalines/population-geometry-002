#!/usr/bin/env python3
"""Signed exponential support audit. Invoke with the companion bundle."""
import sys,json,hashlib,platform,argparse,itertools
from pathlib import Path
import numpy as np,pandas as pd,scipy
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parents[1]
P=ROOT/'inputs/population_geometry_v109'
CFG=ROOT/'design110.json'
D=json.loads(CFG.read_text())
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def need(x,reason):
    if not x:raise ValueError(reason)
def read(d,n):return pd.read_csv(d/(n+'.csv'),float_precision='round_trip')
def parent():
    mf=P/'output_sha256.txt'
    need(sha(mf)==D['parent_manifest'],'parent manifest')
    for line in mf.read_text().splitlines():
        h,k=line.split(maxsplit=1);need(sha(P/k)==h,k)
    t=read(P,'targets');s=read(P,'summary')
    need(len(t)==3600 and len(s)==240,'source size')
    key=['route','contrast','stride']
    need(sorted(s.loc[s.root_count==2,key].values.tolist())==sorted(D['cases']),'double cases')
    return t,s.set_index(key)
def isolate(q,c):
    """Ascending distinct exponents. Return interior simple zeros and a boundary/tangency flag."""
    if len(c)<2 or np.all(c>=0) or np.all(c<=0):return [],False
    q=q-q[0]; c=c/max(abs(c))
    inner,_=isolate(q[1:],q[1:]*c[1:])
    def f(x):return float(np.exp(q*x)@c)
    pts=[0.,*inner,1.]; vals=[f(p) for p in pts]
    near=any(abs(y)<1e-12*(np.exp(q*p)@abs(c)) for p,y in zip(pts,vals))
    roots=[brentq(f,l,r,xtol=2e-14) for l,r,a,b in zip(pts,pts[1:],vals,vals[1:]) if a*b<0]
    return roots,near
def zeros(q,c):
    i=q.argsort();return isolate(q[i],c[i])
def tests():
    q=np.arange(3,dtype=float)
    a,b=np.exp([.2,.7])
    for sign in (-1,1):
        z,near=zeros(q,sign*np.array([a*b,-a-b,1.]))
        need(not near and np.max(abs(np.array(z)-[.2,.7]))<1e-11,'two roots')
    need(zeros(q,np.array([a*a,-2*a,1.]))[1],'tangent')
    need(len(zeros(q[:2],np.array([-a,1.]))[0])==1,'one')
    need(not zeros(q,np.ones(3))[0],'none')
def vectors(g,model):
    s=g.slope_half.values if model=='half_slope' else g.slope.values
    u,v=g.fixed_D.values,g.fixed_rest.values
    if model=='back':u,v=-s*g.D_shift.values,-s*g.rest_shift.values
    q=2*np.log(np.median(abs(s))/abs(s))
    need(min(np.diff(sorted(q)))>1e-11 and np.all(u*v!=0),'degenerate term')
    return q,u,v
def moments(q,c,p):
    d=c*np.exp(p*q);w=abs(d);pos=d>0; neg=d<0
    a,b=w[pos].sum(),w[neg].sum()
    def side(mask):
        m=np.average(q[mask],weights=w[mask])
        return m,np.average((q[mask]-m)**2,weights=w[mask])
    x,xx=side(pos);y,yy=side(neg)
    return dict(positive=a,negative=b,log_ratio=np.log(a/b),mean_pos=x,mean_neg=y,velocity=x-y,curvature=xx-yy,
                balance=d.sum()/w.sum(),moment1=(d@q)/w.sum(),moment2=(d@(q*q))/w.sum())
def envelope(q,c,names):
    log=np.log(abs(c))
    knots={0.,1.}
    for i,j in itertools.combinations(range(len(c)),2):
        x=(log[i]-log[j])/(q[j]-q[i])
        if 0<x<1:knots.add(x)
    intervals=[]
    a=sorted(knots)
    for l,r in zip(a,a[1:]):
        k=np.argmax(log+q*((l+r)/2))
        if intervals and intervals[-1]['leader']==names[k]:intervals[-1]['end']=r
        else:intervals.append(dict(start=l,end=r,leader=names[k],sign=int(np.sign(c[k]))))
    return intervals
def audit(quick):
    tests();t,s=parent()
    sizes=D['preflight_sizes'] if quick else list(range(1,16))
    out={k:[] for k in ['terms','events','leaders','paths','supports']}
    for r,contrast,k in D['cases']:
        g=t.query("route==@r and contrast==@contrast and stride==@k").sort_values('pair')
        names=g.pair.to_numpy(); case=r+str(k)
        need(len(set(names))==len(g)==15,'targets')
        for model in D['models']:
            key=dict(case=case,model=model)
            q,u,v=vectors(g,model);c=u*v
            z,near=zeros(q,c)
            need(len(z)==2 and not near,'reference topology')
            if model=='reference':
                ref=s.loc[(r,contrast,k)]
                need(np.max(abs(np.array(z)-[ref.first_power,ref.last_power]))<1e-9,'replay')
            sign=int(np.sign(sum(c)))
            for i,n in enumerate(names):
                out['terms'].append(dict(**key,pair=n,q=q[i],u=u[i],v=v[i],product=c[i]))
            for a in envelope(q,c,names):out['leaders'].append(dict(**key,**a))
            for j,p in enumerate(z,1):
                m=moments(q,c,p)
                need(abs(m['balance'])<1e-11 and abs(m['velocity']-2*m['moment1'])<1e-9,'moment check')
                need(np.sign(m['velocity'])==sign*(-1)**j,'orientation')
                out['events'].append(dict(**key,event=j,p=p,**m))
            for p in np.linspace(0,1,501):
                w=np.exp(q*p/2);d=c*w*w
                out['paths'].append(dict(**key,p=p,cosine=d.sum()/(np.linalg.norm(w*u)*np.linalg.norm(w*v)),leader=names[np.argmax(abs(d))],**moments(q,c,p)))
            for n in sizes:
                print('V110 SUPPORT',case,model,n,flush=True)
                for ids in itertools.combinations(range(15),n):
                    i=list(ids);a=c[i];b=q[i]
                    roots,flag=zeros(b,a)
                    ok=len(roots)==2 and np.sign(a.sum())==sign and not flag
                    out['supports'].append(dict(**key,size=n,mask=sum(1<<j for j in i),members='+'.join(names[i]),count=len(roots),
                       initial=int(np.sign(a.sum())),near=int(flag),matches=int(ok),p1=roots[0] if roots else -1.,p_last=roots[-1] if roots else -1.,
                       error=max(abs(np.array(roots)-z)) if ok else -1.))
    return {k:pd.DataFrame(v) for k,v in out.items()}
def combine(data,quick):
    s=data['supports']
    agg=s.groupby(['case','size','mask','members'],sort=False).agg(passes=('matches','sum'),worst=('error','max'),flags=('near','sum')).reset_index()
    agg.loc[agg.passes!=3,'worst']=-1.
    terms=data['terms'].query("model=='reference'")
    rows=[];cut=[];delete=[];kept=[]
    for case,g in agg.groupby('case',sort=False):
        a=g[g.passes==3].sort_values(['size','worst','mask']).copy()
        t=terms[terms.case==case]
        names=list(t.pair)
        masks=set(a['mask']);reachable={32767}
        if not quick:
            for k in sorted(masks,reverse=True):
                if any((k|1<<j) in reachable for j in range(15) if not k&(1<<j)):reachable.add(k)
        a['nested']=-1 if quick else a['mask'].isin(reachable).astype(int)
        a['has_DE']=a.members.str.contains('DE').astype(int)
        a['mass0']=[sum(abs(t['product'].values[j]) for j in range(15) if k&(1<<j))/sum(abs(t['product'].values)) for k in a['mask']]
        kept.append(a)
        for n,b in g.groupby('size'):
            h=a[a['size']==n];best=h.iloc[0] if len(h) else None
            rows.append(dict(case=case,size=n,tested=len(b),stable=len(h),with_DE=int(h.has_DE.sum()),
              nested=-1 if quick else int(h.nested.sum()),best=best.members if len(h) else 'none',worst=best.worst if len(h) else -1.))
        for tol in [1.]+D['tolerances']:
            h=a[a.worst<=tol]
            best=h.iloc[0]
            cut.append(dict(case=case,tolerance=tol,size=best['size'],best=best.members,worst=best.worst,
                minimum_known=int(not quick or best['size']<=5),nested_size=-1 if quick else h[h.nested==1]['size'].min()))
        for j,name in enumerate(names):
            mask=32767^(1<<j)
            v=g[g['mask']==mask].iloc[0]
            u=s[(s.case==case)&(s['mask']==mask)&(s.model=='reference')].iloc[0]
            delete.append(dict(case=case,omitted=name,count=u['count'],passes=v.passes,worst=v.worst,p1=u.p1,p_last=u.p_last))
    data.update(stable=pd.concat(kept,ignore_index=True),frontier=pd.DataFrame(rows),criteria=pd.DataFrame(cut),omissions=pd.DataFrame(delete))
    n=2*3*(sum(__import__('math').comb(15,i) for i in D['preflight_sizes']) if quick else 32767)
    need(len(s)==n and len(data['events'])==12,'coverage')
    for k,g in data.items():need(not g.isna().any().any() and np.isfinite(g.select_dtypes('number')).all().all(),k)
    return data
def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--preflight',action='store_true')
    arg.add_argument('--out-dir',type=Path)
    opt=arg.parse_args();quick=opt.preflight
    o=opt.out_dir or Path('population_geometry_v110'+('_preflight' if quick else ''))
    need(not o.exists(),'choose an unused output path')
    digest=sha(CFG)
    data=combine(audit(quick),quick)
    need(sha(CFG)==digest,'design drift')
    o.mkdir(parents=True)
    for k,g in data.items():g.to_csv(o/(k+'.csv'),index=False)
    print(data['criteria'].to_string(index=False),flush=True)
    from report110 import export
    export(o,data,dict(preflight=quick,design_sha256=digest,parent_sha256=D['parent_manifest'],python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,rows={k:len(g) for k,g in data.items()}))
    print('V110 COMPLETE',o,flush=True)
if __name__=='__main__':main()
