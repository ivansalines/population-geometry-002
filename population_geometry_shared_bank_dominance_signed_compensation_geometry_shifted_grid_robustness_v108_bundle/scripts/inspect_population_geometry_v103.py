"""Audit the order and focusing of four independent upper roots."""
import argparse,sys,platform,hashlib,json
from pathlib import Path
from itertools import combinations
import numpy as np,pandas as pd,scipy
from scipy.interpolate import CubicSpline,PchipInterpolator
from scipy.optimize import brentq
from inspect_population_geometry_v102 import jobs,Endpoints,coeff,Sample,isolate,must
BASE=Path(__file__).resolve().parents[1]
P=BASE/'inputs/population_geometry_v102'
D=np.array([.006,.009,.018,.036])
PAIRS=list(combinations(range(4),2))
def auth():
    mf=P/'output_sha256.txt'
    must(hashlib.sha256(mf.read_bytes()).hexdigest()=='0877050b2e697f3f9c547eb1d2f9395bbb4e5b7b8d86806a39be6f51147d74c0','v102 manifest')
    for line in mf.read_text().splitlines():
        h,f=line.split();must(hashlib.sha256((P/f).read_bytes()).hexdigest()==h,f)
    info=json.loads((P/'run_report.json').read_text())
    must(info['full'] and info['rows']['paths']==1174,'v102 full parent required')
def parent(n):
    return pd.read_csv(P/(n+'.csv'),float_precision='round_trip')
def finite(model,h,base,C2,c3):
    sm=Sample(model,float(h),base)
    both=[]
    for mode,n in [('chord',10),('direct',6)]:
        def fun(a):
            y,t,*_=sm.eval(a,C2,c3,n=n,mode=mode)
            return y/t**4
        xs=isolate(fun)
        must(len(xs)==2 and xs[0]<.5<xs[1] and xs[1]<1,'root identity')
        a=xs[-1];s=(fun(a+1e-6)-fun(a-1e-6))/2e-6
        must(s>1,'root orientation')
        both.extend([a,float(sm.eval(a,C2,c3,n=n,mode=mode)[1])])
    return both
def sample(full):
    jets=parent('jets').query('root==2').set_index('delta')
    paths=parent('paths').query('root==2')
    rows=[];banks=[]
    # Interleave the server grid with v102. The quick grid is deliberately coarser.
    hs=np.arange(8,257,1 if full else 8)/8000
    for (Q,z,d),state,e in jobs():
        if Q!=1269:continue
        print('V103 BANK',Q,z,d,'N',len(hs),flush=True)
        m=Endpoints(state,e);base=m.rates(0.)
        j,C2,c3=list(coeff(m))[1]
        ref=jets.loc[d]
        must(max(abs(ref[k]-j[k]) for k in ['alpha','v','bh','bt','ch','ct'])<1e-7,'v102 jet replay')
        old=paths[paths.delta==d].set_index('h')
        for h in hs:
            a,t,ac,tc=finite(m,h,base,C2,c3)
            u=old.index.get_indexer([h],method='nearest',tolerance=1e-12)[0]
            rows.append(dict(delta=d,h=h,alpha=a,t=t,alpha_alt=ac,t_alt=tc,route_error=abs(a-ac),
                replay_error=abs(a-old.position.iloc[u]) if u>=0 else np.nan))
        banks.append(dict(delta=d,radius=e,eta=float(m.eta),min_gap=m.min_top_gap,min_excess=m.min_regular_excess,
            max_residual=m.max_residual,**{k:float(j[k]) for k in ['alpha','v','bh','ch','bt','ct']}))
    raw=pd.DataFrame(rows)
    must(len(banks)==4 and raw.route_error.max()<1e-7 and raw.replay_error.max()<1e-7,'bank coverage')
    return raw,pd.DataFrame(banks)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--full',action='store_true');ap.add_argument('--out-dir',type=Path,default=Path('population_geometry_v103'))
    a=ap.parse_args();auth();o=a.out_dir;o.mkdir(exist_ok=False)
    must(__debug__,"Use Python without -O")
    raw,banks=sample(a.full)
    raw.to_csv(o/'endpoints.csv',index=False);banks.to_csv(o/'banks.csv',index=False)
    from check_v103 import test
    test()
    from analyze_v103 import analyze
    analyze(o,a.full)
