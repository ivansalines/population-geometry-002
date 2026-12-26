"""Numerical isolation and sufficient common-bracket test for affine paths."""
from math import exp,fsum
def val(t,x):
    a=[c*exp(q*x) for q,c in t]
    return fsum(a),fsum(map(abs,a))
def isolate(t):
    if len(t)<2 or all(c>0 for q,c in t) or all(c<0 for q,c in t):return [],False
    q0=t[0][0];s=max(abs(c) for q,c in t)
    t=[(q-q0,c/s) for q,c in t]
    z,_=isolate([(q,q*c) for q,c in t[1:]])
    pts=[0.,*z,1.];vs=[val(t,x) for x in pts]
    near=any(abs(a)<=1e-12*b for a,b in vs)
    roots=[]
    for l,h,(a,_),(b,_) in zip(pts,pts[1:],vs,vs[1:]):
        if a*b>=0:continue
        for _ in range(48):
            m=(l+h)/2;v=val(t,m)[0]
            if v==0:l=h=m;break
            if (v>0)==(a>0):l=m
            else:h=m
        roots.append((l+h)/2)
    return roots,near
def evaluate(t,sign,ref):
    z,flag=isolate(t)
    ok=len(z)==2 and not flag and sign*val(t,0)[0]>0
    return (max(abs(a-b) for a,b in zip(z,ref)) if ok else -1),z,flag
def interval(t,l,r,sign):
    # Lower bound on signed sum, with a roundoff guard.
    a=[sign*c*exp(q*(l if sign*c*q>=0 else r)) for q,c in t]
    if fsum(a)>1e-11*fsum(map(abs,a)):return True
    if r-l<1e-5:return False
    m=(l+r)/2
    return interval(t,l,m,sign) and interval(t,m,r,sign)
def bracket(t,u,z,w,sign):
    a,b=min(z[0],w[0]),max(z[0],w[0])
    c,d=min(z[1],w[1]),max(z[1],w[1])
    if b>=c:return False
    for frac in (.1,.01,.001,.0001):
        gap=min(a,c-b,1-d)*frac
        l,r,h,k=a-gap,b+gap,c-gap,d+gap
        if gap<=1e-12:continue
        if all(interval(v,0,l,sign) and interval(v,r,h,-sign) and interval(v,k,1,sign)
          and interval([(q,q*x) for q,x in v],l,r,-sign)
          and interval([(q,q*x) for q,x in v],h,k,sign) for v in (t,u)):return True
    return False
def sweep(models,x,y,N):
    for name,(terms,sign,ref) in models.items():
        prev=None
        for j in range(N+1):
            t=j/N
            v=sorted((q,c*((1-t)*bool(x&i)+t*bool(y&i))) for i,(q,c) in terms.items()
                if (j<N and x&i) or (j>0 and y&i))
            e,z,f=evaluate(v,sign,ref)
            ok=prev is not None and e>=0 and prev[2]>=0 and bracket(prev[0],v,prev[1],z,sign)
            yield dict(model=name,step=j,t=t,roots=len(z),near=int(f),error=e,
                p1=z[0] if e>=0 else -1,p2=z[1] if e>=0 else -1,covered=int(ok))
            prev=v,z,e
