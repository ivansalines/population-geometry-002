"""One-sided release fits with analytic intercept, tangent and quadratic term."""
import numpy as np
from numpy.polynomial import Polynomial as P
from scipy.optimize import brentq
def near(curves):
    out=[]
    for a,b in __import__('itertools').combinations(curves,2):
        if a[0]!=b[0] or a[-1]!=b[-1]:continue
        for route,end,deg in [('main',.008,5),('main',.006,4),('check',.008,5),('main',.009,6)]:
            def trajectory(key):
                data,d=curves[key];u=data[route];h=u['h']
                m=(h>=.0015)&(h<=end+1e-12);t=h[m]/end
                # Fit positions with higher-order coefficients, no imposed C7.
                f=np.linalg.lstsq(t[:,None]**np.arange(3,deg+3), (u['beff'][m]-d['bh'])*h[m]**2,rcond=None)[0]
                return P(np.r_[d['alpha'],d['v'],d['bh'],f/end**np.arange(3,deg+3)])
            l,r=map(trajectory,[a,b])
            def k(p,x):return p.deriv(2)(x)/(1+p.deriv()(x)**2)**1.5
            def diff(x):return k(r,x)-k(l,x)
            x=np.linspace(0,.004,161);y=diff(x)
            idx=np.flatnonzero(y[:-1]*y[1:]<0)
            for i in idx:
                h=brentq(diff,x[i],x[i+1],xtol=1.e-13)
                out.append(dict(Q=a[0],root=a[-1],z1=a[1],z2=b[1],d1=a[2],d2=b[2],route=route,end=end,degree=deg+2,h=h,kappa=k(l,h),alpha_gap=r(h)-l(h),initial_diff=y[0],final_diff=y[-1]))
    return out
