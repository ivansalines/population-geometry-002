#!/usr/bin/env python3
"""v104 frozen out-of-sample test. Default mode is the physical run."""
from design import *
from field_v104 import physical,fixture,generate
from matrix_v104 import archived,seed,evaluate,release,finite
from analysis104 import audit,test
from scipy.optimize import brentq
import argparse,platform,scipy,sys
def main():
    need(__debug__,'Use assertions');need(np.finfo(np.longdouble).eps<1e-17,'extended precision required')
    arg=argparse.ArgumentParser(description=__doc__);arg.add_argument('--preflight',action='store_true')
    arg.add_argument('--out-dir',type=Path,default=Path('population_geometry_v104'))
    a=arg.parse_args();o=a.out_dir;o.mkdir(exist_ok=False)
    plans=design()
    for k,v in plans.items():
        fixed=pd.read_csv(I/(k+'.csv'),float_precision='round_trip')
        pd.testing.assert_frame_equal(v,fixed,rtol=1e-10,atol=1e-12)
        plans[k]=fixed;fixed.to_csv(o/(k+'.csv'),index=False)
    test()
    print('V104 PRIMARY BC minus EF; frozen sum 0; additive',plans['targets'].query('primary==True and model=="additive"').predicted.iloc[0],flush=True)
    physical_run=not a.preflight
    if physical_run:
        banks=dict(generate(physical(),'BEF',o))
    else:
        folder=o/'fixture';folder.mkdir()
        list(generate(fixture(),'EF',folder))
        banks={}
    labels=NAMES if physical_run else OLD
    for k in OLD:
        if k not in banks:banks[k]=archived(DELTA[k])
    init=seed();records=[];samples=[]
    grid=np.arange(8,257,1 if physical_run else 8)/8000
    for k in labels:
        b,t=evaluate(k,banks[k],grid,init)
        records.append(b);samples.append(t)
    meta=pd.DataFrame(records);points=pd.concat(samples,ignore_index=True)
    meta.to_csv(o/'banks.csv',index=False);points.to_csv(o/'endpoints.csv',index=False)
    def refine(times):
        models={};results=[]
        for k in labels:
            m,j,c2,c3=release(banks[k],init)
            models[k]=(m,j,c2,c3,m.rates(0.))
        def y(k,h):
            m,j,c2,c3,base=models[k]
            a=finite(m,h,base,c2,c3)[0]
            return (a-j['alpha']-j['v']*h)/h**2
        for p in sorted(set(k for u in CONTRASTS for k in u)):
            x=times.query('route=="main" and view_id=="hh" and pair==@p').iloc[0].x
            f=lambda h:y(p[0],h)-y(p[1],h)
            val=np.nan
            if np.isfinite(x) and .0011<x<.0319 and f(x-.0001)*f(x+.0001)<0:
                val=brentq(f,x-.0001,x+.0001,xtol=1e-11)
            results.append(dict(pair=p,x=val,shift=val-x))
            print('V104 DIRECT',p,val,flush=True)
        return pd.DataFrame(results)
    ct=audit(o,meta,points,plans,refine if physical_run else None)
    if physical_run:
        need(len(ct)==6,'incomplete contrasts')
        print('V104 PRIMARY RESULT',ct[0],flush=True)
    mode='field' if physical_run else 'preflight'
    report=dict(mode=mode,python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,observations=len(points),status='review' if any(r['status']=='review' for r in ct) else 'complete')
    (o/'run_report.json').write_text(json.dumps(report,indent=2))
    from export_v104 import export
    export(o)
    print('V104 FINISHED',mode,report['status'],len(points),'observations',flush=True)
if __name__=='__main__':main()
