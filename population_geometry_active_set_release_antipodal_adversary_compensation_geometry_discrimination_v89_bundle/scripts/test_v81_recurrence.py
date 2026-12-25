#!/usr/bin/env python3
import numpy as np
from inspect_population_geometry_v81 import forward,propagate
rng=np.random.default_rng(814)
h=.13;t=np.exp(-h*np.array([.3,.6,1.1,2.]))
u=rng.normal(size=(4,31));right=np.c_[u[:,1:],t*u[:,-1]];left=np.c_[np.zeros(4),u[:,:-1]]
q=((t+1/t)[:,None]*u-left-right)/h**2
v=forward(q,t,h)
err=max(np.linalg.norm(t**(k-j)*u[:,j]+propagate(v,t,j,k)-u[:,k]) for j in range(0,30,3) for k in range(j+1,31))
assert err<1e-12,err
# Pure diagonal filtering can rotate the resulting vector while preserving signs.
a=np.array([.1,-.8,.4,-.2]);uv=t**15*a
assert np.all(np.sign(a)==np.sign(uv))
assert np.linalg.norm(forward(np.zeros_like(u),t,h))==0
print('MANUFACTURED MATCHED-BOUNDARY RECURRENCE PASS',err)
