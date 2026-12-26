"""Refine sign changes from the server knots without rerunning the physical field."""
import sys,hashlib,platform,json
from pathlib import Path
import numpy as np,pandas as pd,scipy
from scipy.optimize import brentq,minimize_scalar
from functools import lru_cache
R=Path(__file__).resolve().parent
S=R/'population_geometry_v105'
B=next(R.glob('population_geometry_*_v105_bundle'))
sys.path.insert(0,str(B/'scripts'))
from inspect_population_geometry_v105 import curves,crossing,Q,PAIRS,split,X,rms,cos
def read(n,folder=S):return pd.read_csv(folder/(n+'.csv'),float_precision='round_trip')
def verify(d,name):
    for line in (d/name).read_text().splitlines():
        h,f=line.split(maxsplit=1)
        if hashlib.sha256((d/f).read_bytes()).hexdigest()!=h:raise RuntimeError(f)
def compute():
    verify(B,'SOURCE_SHA256.txt'); verify(S,'output_sha256.txt')
    assert (B/'SOURCE_SHA256.txt').read_bytes()==(S/'SOURCE_SHA256.txt').read_bytes()
    for f in (S/'scripts').iterdir():
        if f.is_file():assert f.read_bytes()==(B/'scripts'/f.name).read_bytes()
    b=read('solver').set_index('bank');s=read('fresh');path=read('path')
    assert len(s)==2982 and not s.duplicated(['bank','h']).any()
    assert all(np.array_equal(g.h.values,np.arange(16,513)/16000) for _,g in s.groupby('bank'))
    m=read('metrics').set_index('view');e=read('edges')
    for v,a in e.groupby('view'):
        y=a.set_index('pair').loc[PAIRS,'x'].values
        # K6 normal equations, X'X = 4 I + 11'
        b0=(X.T@y-y.sum()/5)/4
        res=y-X@b0
        assert np.max(abs(a.set_index('pair').loc[PAIRS,'residual'].values-res))<1e-14
        assert abs(rms(res)-m.loc[v,'rms'])<1e-14
    events=[];results=[];profiles=[]
    for route in ['main','coarse','alt','shape']:
        C=curves(b,s,route)
        @lru_cache(None)
        def Y(l):return crossing(C,l)[0]
        def F(l):return Q@Y(l)
        x=np.linspace(0,1,101);raw=np.stack([F(l) for l in x]);u=raw[0]
        assert np.all(np.diff(raw,axis=0)*np.sign(raw[-1])>0)
        if route=='main':
            for key,mat in [('raw',raw),('pull',np.array([Q@split(C,l,Y(0),Y(l))[0] for l in x]))]:
                assert np.max(abs(mat-path.pivot(index='lam',columns='pair',values=key)[PAIRS].values))<2e-13
            assert np.all(mat*u>0)
        lc=brentq(lambda l:F(l)@u/(u@u),.19,.20,xtol=1e-13)
        assert abs(lc-read('turns').set_index('route').loc[route,'lam'])<1e-8
        j=np.argmin((raw**2).sum(axis=1))
        lm=minimize_scalar(lambda l:rms(F(l))*1e6,bounds=(x[j-1],x[j+1]),method='bounded',options={'xatol':1e-11}).x
        roots=[]
        for i,k in enumerate(PAIRS):
            ix=np.flatnonzero(raw[:-1,i]*raw[1:,i]<0)
            assert len(ix)==1
            q=ix[0];rr=brentq(lambda l:F(l)[i],x[q],x[q+1],xtol=1e-13)
            roots.append(rr)
        roots=np.array(roots)
        # Exact weights at the collective crossing from individual secant slopes.
        w=-u*F(lc)/(lc-roots);w/=sum(w)
        assert np.all(w>0) and abs(w@roots-lc)<1e-9
        for i,k in enumerate(PAIRS):
            events.append(dict(route=route,pair=k,zero=roots[i],at_turn=F(lc)[i],before=bool(roots[i]<lc),weight=w[i],energy_share=(F(lc)[i]**2)/(F(lc)@F(lc)),initial=u[i],final=F(1)[i]))
        results.append(dict(route=route,turn=lc,minimum=lm,min_rms=rms(F(lm)),turn_rms=rms(F(lc)),first=min(roots),last=max(roots),before=int(sum(roots<lc)),pulled_cos=cos(Q@split(C,lc,Y(0),Y(lc))[0],u)))
        print(results[-1],flush=True)
        if route=='main':
            for l in sorted(set([lc,lm,*np.linspace(.12,.29,171),*np.linspace(.192,.201,91),*roots])):
                f=F(l);proj=(u@f)/(u@u)
                profiles.append(dict(lam=l,parallel=proj*rms(u),transverse=rms(f-proj*u),raw_rms=rms(f),switched=int(sum(roots<l))))
    ev=pd.DataFrame(events);stats=pd.DataFrame(results);profile=pd.DataFrame(profiles)
    for name,obj in [('pair_zeros',ev),('transition',stats),('local_profile',profile)]:obj.to_csv(R/(name+'.csv'),index=False)
    print(ev.query('route=="main"').sort_values('zero').to_string(index=False))
    print(ev.groupby('pair').zero.agg(['min','max']))
    print('preflight',read('turns',B/'preflight/run').set_index('route').loc['main','lam'])
    (R/'analysis_versions.json').write_text(json.dumps(dict(python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__),indent=2))
if __name__=='__main__':compute()
