"""Numerical controls for the order audit, independent of the empirical pattern."""
import numpy as np
from analyze_v103 import audit,rank,inversions
from scipy.interpolate import CubicSpline
def test():
    assert inversions([3,2,1,0])==6 and rank([3,2,1,0])=='DCBA'
    for mode in ['separated','concurrent','stationary','tangent']:
        xs=np.linspace(0,1,31)
        curves=[]
        for i in range(4):
            y={'separated':i+xs,'concurrent':(i-1.5)*(xs-.423),'stationary':i*(1+(xs-.341)**2),'tangent':i*(xs-.5)**2}[mode]
            curves.append(CubicSpline(xs,y))
        r={k:[] for k in ['pairs','events','focus','profiles','subsets']}
        audit(curves,0,1,{'route':'main','view':'test'},r)
        w=r['focus'][0]
        if mode=='concurrent':
            assert w['width']<1e-10 and abs(w['x']-.423)<1e-10 and w['crossings']==6
        if mode=='stationary':assert abs(w['x']-.341)<1e-9 and abs(w['width']-3)<1e-10
        if mode=='separated':assert abs(w['width']-3)<1e-10 and w['crossings']==0
        if mode=='tangent':assert w['width']<1e-10 and w['crossings']==0
    print('V103 CONTROLS PASS',flush=True)
if __name__=='__main__':test()
