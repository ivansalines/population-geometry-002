"""Sixth-order implicit branch coefficients, short-geodesic gaps and weighted speed clocks.

Rows contain ordinary Taylor coefficients including inverse factorials.
All angular vectors are on the Euclidean unit sphere in the source coordinates.
"""
import numpy as np
from numpy.linalg import norm

def must(test,msg):
    if not test:raise ValueError(msg)

def conv(x,y,k):
    return sum(x[j]*y[k-j] for j in range(k+1))

def dot(x,y,k):
    return sum(x[j]@y[k-j] for j in range(k+1))

def solve_branch(model,hard):
    """Solve the regular KKT equations or the augmented hard system without a spectral inverse."""
    from endpoints_v100 import linsolve
    G,F,u,n,e=model.G,model.F,model.u,model.n,model.e
    y0=model.release if hard else model.release[:2*n+4]
    target=model.eta+e
    m=y0.size
    def coeff(y,k,forcing=True):
        c=y[:,:n];d=y[:,n:2*n]
        r,t,mu,beta=y[:,2*n:2*n+4].T
        r2=[conv(r,r,i) for i in range(k+1)]
        def times_N(x):
            return G@x[k]-F@sum(r2[i]*x[k-i] for i in range(k+1))
        td=conv(t,d,k)
        src=td-conv(mu,c,k)-beta[k]*u
        if hard:
            v=y[:,2*n+4:3*n+4];lam=y[:,-1]
            src=src-conv(lam,v,k)
        base=float(k==0)
        # c.d + e^2 = 0 follows from stationarity and the zero Rayleigh form.
        out=np.r_[times_N(c+d)-td,src,
                  .5*(dot(c,c,k)-base),.5*(dot(d,d,k)-base*e*e),
                  u@c[k]-base*target-float(k==1 and forcing),dot(c,d,k)+base*e*e]
        if hard:out=np.r_[out,times_N(v)-conv(t,v,k),.5*(dot(v,v,k)-base)]
        return out
    y=np.zeros((7,m),dtype=y0.dtype);y[0]=y0
    J=np.column_stack([coeff(np.stack((y0,v)),1,False) for v in np.eye(m)])
    # Cross-check the recurrence Jacobian against the finite solver's explicit Jacobian.
    must(abs(J-model.equations(y0,target,hard)[1]).max()<1.e-12,'Jacobian disagreement')
    # The same release Jacobian multiplies the highest unknown at each order.
    resid=[float(norm(coeff(y,0),np.inf))]
    for k in (1,2,3,4,5,6):
        rhs=-coeff(y,k);y[k]=linsolve(J,rhs)
        resid.append(float(norm(coeff(y,k),np.inf)/max(1.,norm(rhs,np.inf))))
    c=y[:,:n];d=y[:,n:2*n];r,t,mu,beta=y[:,2*n:2*n+4].T
    X=c+d
    checks=[]
    for k in range(7):
        # Check the undivided leakage equation, plus hard sheet orthogonality.
        val=sum(X[j]@G@X[k-j] for j in range(k+1))
        val-=sum(conv(r,r,i)*(X[j]@F@X[k-i-j]) for i in range(k+1) for j in range(k+1-i))
        checks.append(abs(val))
        if hard:checks.append(abs(dot(c,y[:,2*n+4:3*n+4],k)))
    ujet=d/e
    must(np.isfinite(y).all(),'nonfinite Taylor jet')
    return ujet,dict(cond=float(np.linalg.cond(np.asarray(J,float))),residual=max(resid),constraint=max(checks),
                     unit_error=max(abs(dot(ujet,ujet,k)-float(k==0)) for k in range(7)),
                     r0=r[0],r1=r[1],r2=r[2],r3=r[3],r4=r[4],r5=r[5],tau1=t[1])

from numpy.polynomial import Polynomial as Poly

def div(a,b):
    # Scalar series quotient. Input and output have the same truncation.
    must(abs(b[0])>1e-19,'denominator at release')
    z=[]
    for i,w in enumerate(a):
        z.append((w-sum(b[j]*z[i-j] for j in range(1,i+1)))/b[0])
    return np.array(z)

def sqrt_series(a):
    must(a[0]>1e-20,'singular square root')
    z=[np.sqrt(a[0])]
    for i in range(1,len(a)):
        z.append((a[i]-sum(z[j]*z[i-j] for j in range(1,i)))/(2*z[0]))
    return np.array(z)

def mul(x,y):
    return np.convolve(x,y)[:len(x)]
def inner(x,y):
    return np.array([dot(x,y,i) for i in range(len(x))])
def pt(x,y,v):
    # Transport along the shorter geodesic, through the common truncation.
    den=inner(x,y);den[0]+=1
    w=div(inner(v,y),den)
    return np.array([v[i]-conv(w,x+y,i) for i in range(len(x))])
def velocity(r):
    return np.arange(1,len(r))[:,None]*r[1:]

def area_route(r,q):
    """Expand tangent chords after dividing by h. Includes the moving projection."""
    r=np.asarray(r,np.longdouble);q=np.asarray(q,np.longdouble)
    must(norm(r[0]-q[0])<1e-10 and abs(r[0]@r[0]-1)<1e-10,'common unit release')
    order=len(r)-1
    must(order in (4,5,6),"coefficient length")
    p=np.zeros_like(r[:order]);p[0]=r[0]
    x,y=[z[1:]-(z[1:]@p[0])[:,None]*p[0] for z in (r,q)]
    u=pt(q[:order],p,velocity(q))
    a,b,c,d,e=inner(x,x),inner(y,y),inner(x,y),inner(x,u),inner(y,u)
    det=mul(a,b)-mul(c,c)
    must(det[0]>1e-12*a[0]*b[0],'singular tangent plane')
    den=inner(p,r[:order])+inner(r[:order],q[:order])+inner(q[:order],p);den[0]+=1
    area=div(2*sqrt_series(det),den)
    proj=div(mul(b,mul(d,d))+mul(a,mul(e,e))-2*mul(c,mul(d,e)),det)
    speed=sqrt_series(proj)
    # The first atan and sin corrections to D enter at order six.
    if order==6:area[5]-=area[0]**2*area[1]/4
    if order>=5:area[4]-=area[0]**3/12
    gap=mul(area,speed)
    if order==6:gap[5]-=(3*area[0]**2*area[1]*speed[0]+area[0]**3*speed[1])/24
    if order>=5:gap[4]-=area[0]**3*speed[0]/24
    return tuple(np.asarray(z,float) for z in (area,speed,gap))

def direct_route(r,q):
    """Expand both vector transports through the requested degree. No triangle-area computation."""
    def extend(x):
        x=np.asarray(x,np.longdouble)
        return np.vstack((x,-.5*x[0]*sum(x[j]@x[len(x)-j] for j in range(1,len(x)))))
    r=extend(r);q=extend(q);p=np.zeros_like(q);p[0]=q[0]
    v=np.zeros_like(q);v[:-1]=velocity(q);v[-1]=-q[0]*dot(q,v,len(q)-1)
    y=pt(q,r,v)-pt(p,r,pt(q,p,v))
    must(norm(y[:2])<1e-10,'transport constant or linear term')
    return np.asarray(sqrt_series(inner(y[2:],y[2:])),float)

def clock(r,q,C):
    # t'=sqrt(1+2G h+E h^2+F h^3+...), each rate normalized at release.
    p=[]
    for z in (r,q):
        v=velocity(z);u=inner(v,v);must(u[0]>1e-16,'zero initial speed')
        p.append(np.asarray(u/u[0],float))
    G,E,F=[Poly([a,b-a]) for a,b in zip(p[0][1:4],p[1][1:4])]
    G=G/2
    a=G/2;b=(E-G*G)/6;c=(F-G*E+G**3)/8
    k=-a;m=2*a*a-b;n=-5*a**3+5*a*b-c
    C2,C3,C4,C5=map(float,C[:4])
    d3=4*C2*k+C3
    d4=5*C2*(k*k+m)+5*C3*k+C4
    d5=C5+6*k*C4+(6*m+9*k*k)*C3+(6*n+12*k*m+2*k**3)*C2
    return dict(G=G,E=E,F=F,k=k,m=m,n=n,c3=d3,c4=d4,c5=d5)

def reparam(z,k,m,n):
    p,u,v,w,x=z
    return np.array([p,u,v+k*u,w+2*k*v+m*u,x+3*k*w+(k*k+2*m)*v+n*u])

def clock_jet(z,d,alpha):
    return reparam(z[:5],*[d[key](alpha) for key in ('k','m','n')])

def roots(poly):
    # Classify a vanishing polynomial separately. Do not assign a simple
    # crossing or an implicit drift to a repeated or boundary zero.
    coeff=poly.coef
    if np.max(abs(coeff))<1e-10:return 'identically_zero_at_tolerance',[]
    p=poly.trim(1e-13*np.max(abs(coeff)))
    vals=sorted(float(w.real) for w in p.roots() if abs(w.imag)<1e-7 and -1.e-10<=w.real<=1+1.e-10)
    out=[]
    for x in vals:
        x=min(1.,max(0.,x))
        if out and abs(x-out[-1][0])<2e-7:continue
        slope=p.deriv()(x)
        tag='boundary' if x in (0.,1.) else ('multiple' if abs(slope)<1e-7*np.max(abs(coeff)) else 'simple')
        out.append((x,tag))
    return 'isolated' if out else 'no_unit_root',out

def fixtures():
    p,i,j=np.eye(3)
    def circle(v):return np.array([p,v,-p/2,-v/6,p/24])
    r=circle(i);q=circle(j)
    for v in (1.,0.):
        x=reparam(r,0.,1/6,v)
        A,S,C=area_route(x,q)
        must(np.allclose(C,[.5,0.,1/6,.5*v],atol=1e-13),'geodesic expansion')
        must(norm(direct_route(x,q)-C)<1e-12,'geodesic PT')
        d=clock(x,q,C)
        root=roots(d['c4'])[1]
        must(len(root)==1 and abs(root[0][0]-.6)<1e-12 and abs(d['c5'](.6)+.7*v)<1e-11,'known zero or common zero')
        # A common unit-slope change of the original gain must cancel in every clock.
        y,w=[reparam(z,.4,-.17,.23) for z in (x,q)]
        dd=clock(y,w,area_route(y,w)[2])
        for a in (0.,.37,.6,1.):
            must(max(abs(dd[t](a)-d[t](a)) for t in ('c3','c4','c5'))<1.e-11,'clock invariance')
    must(roots(Poly([0.]))[0]=='identically_zero_at_tolerance','zero polynomial')
    must(roots(Poly([.25,-1.,1.]))[1][0][1]=='multiple','double root')
    must(roots(Poly([0.,1.]))[1][0][1]=='boundary','endpoint')
    try:area_route(r,r)
    except ValueError:pass
    else:raise ValueError('tangent-plane guard')
    print('V100 CONTROLS PASS  known C4 zero at 0.6, C5=-0.7 and C5=0, coordinate invariance, root guards',flush=True)

def weighted_jets(r,q,alpha):
    """Independent coefficient-by-coefficient inverse, also used for the C7 guard."""
    size=len(r)
    rr,qq=[inner(velocity(z),velocity(z)) for z in (r,q)]
    speed=sqrt_series((1-alpha)*rr/rr[0]+alpha*qq/qq[0])
    t=np.r_[0.,speed/np.arange(1,size)]
    def powers(h):
        P=np.eye(size,dtype=np.longdouble)
        for k in range(1,size):P[k]=mul(P[k-1],h)
        return P
    inv=np.zeros(size,dtype=np.longdouble);inv[1]=1.
    for j in range(2,size):
        inv[j]=-(t@powers(inv))[j]
    P=powers(inv)
    must(max(abs(t@P-np.eye(size)[1]))<1.e-8,'inverse clock')
    return P.T@r,P.T@q,inv

def guard_test():
    p,i,j=np.eye(3)
    def circle(v):return np.array([p,v,-p/2,-v/6,p/24,v/120])
    r=circle(i);q=circle(j)
    A,S,C=area_route(r,q)
    # Orthogonal unit great circles give tan(Omega/2) = tan(h/2)^2.
    # D = 2 tan(h/2)^2 / sqrt(1 + tan(h/2)^4).
    must(norm(C-np.array([.5,0,1/12,0,17/1440-1/64]))<1.e-12,'sixth-order control')
    must(norm(direct_route(r,q)-C)<1e-12,'sixth-order transport check')
    print('V100 SPHERICAL SIXTH-ORDER GUARD PASS',flush=True)
