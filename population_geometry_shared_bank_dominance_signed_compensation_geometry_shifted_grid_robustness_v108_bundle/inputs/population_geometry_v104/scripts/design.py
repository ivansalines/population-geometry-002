"""Frozen v103 predictions. This module reads no new field or matrix data."""
import hashlib,json
from pathlib import Path
from itertools import combinations
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
I=ROOT/'inputs';P=I/'population_geometry_v103'
DELTA={'A':.006,'B':.009,'C':.018,'D':.036,'E':.012,'F':.015}
OLD='ABCD';NAMES='ABCDEF'
PAIRS=[''.join(p) for p in combinations(NAMES,2)]
CONTRASTS=[('BC','EF'),('AC','BF'),('AF','BE')]
VIEWS=['hh','th']
MODELS=['sum','square_sum','additive']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def need(x,msg):
    if not x:raise ValueError(msg)
def read(n):return pd.read_csv(P/(n+'.csv'),float_precision='round_trip')
def features(name,p):
    x,y=[DELTA[k] for k in p]
    return np.array([1.,x+y]+([] if name=='sum' else [(x+y)**2 if name=='square_sum' else x*x+y*y]))
def design():
    mf=P/'output_sha256.txt'
    need(sha(mf)=='724d99dfcd4b14f93d41bec446a2f9e341bc447e4ed8f03da6230380b2b79574','parent hash')
    for line in mf.read_text().splitlines():
        h,f=line.split();need(sha(P/f)==h,f)
    out=[];fit=[];tests=[]
    for view in VIEWS:
        z=read('events').query('view==@view and route=="main" and cross==True').set_index('pair').x
        train=[''.join(i) for i in combinations(OLD,2)]
        need(sorted(z.index)==train,'six v103 training edges')
        for model in MODELS:
            X=np.stack([features(model,p) for p in train])
            w=np.linalg.lstsq(X,z.loc[train].values,rcond=None)[0]
            vals={p:features(model,p)@w for p in PAIRS}
            fit.append(dict(view=view,model=model,intercept=w[0],linear=w[1],quadratic=w[2] if len(w)>2 else 0))
            for p,pred in vals.items():
                out.append(dict(view=view,model=model,pair=p,train=p in train,predicted=pred))
            for i,(p,q) in enumerate(CONTRASTS):
                s=lambda a:sum(DELTA[k] for k in a)
                need(abs(s(p)-s(q))<1e-14,'not equal sums')
                diff=vals[p]-vals[q] if model=='additive' else 0.
                tests.append(dict(view=view,model=model,first=p,second=q,primary=i==0 and view=='hh',delta_sum=s(p),predicted=diff))
    return dict(predictions=pd.DataFrame(out),coefficients=pd.DataFrame(fit),targets=pd.DataFrame(tests))
def freeze():
    for k,t in design().items():t.to_csv(I/(k+'.csv'),index=False)
if __name__=='__main__':freeze()
