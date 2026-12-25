"""Third-order implicit branch series and two routes to the quartic transport law.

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

def solve_branch(state,e,hard):
    """Solve the regular KKT equations or the augmented hard system without a spectral inverse."""
    sc=state['L']
    G=state['G']/sc;F=state['H']/sc;u=state['u'];n=u.size
    axis=state['v']*np.sign(state['gt'])
    room=e**2-state['p']@state['p']
    must(room>1e-18 and abs(state['gt'])>1e-10,'singular aligned endpoint')
    d0=state['p']+np.sqrt(room)*axis
    y0=np.r_[state['y'],d0,state['r'],1.,state['mu'],state['beta']]
    if hard:y0=np.r_[y0,axis,axis@(d0-state['mu']*state['y']-state['beta']*u)]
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
                  u@c[k]-base*state['k']-float(k==1 and forcing),dot(c,d,k)+base*e*e]
        if hard:out=np.r_[out,times_N(v)-conv(t,v,k),.5*(dot(v,v,k)-base)]
        return out
    y=np.zeros((4,m));y[0]=y0
    J=np.column_stack([coeff(np.stack((y0,v)),1,False) for v in np.eye(m)])
    # The same release Jacobian multiplies the highest unknown at each order.
    resid=[float(norm(coeff(y,0),np.inf))]
    for k in (1,2,3):
        rhs=-coeff(y,k);y[k]=np.linalg.solve(J,rhs)
        resid.append(float(norm(coeff(y,k),np.inf)/max(1.,norm(rhs,np.inf))))
    c=y[:,:n];d=y[:,n:2*n];r,t,mu,beta=y[:,2*n:2*n+4].T
    X=c+d
    checks=[]
    for k in range(4):
        # Check the undivided leakage equation, plus hard sheet orthogonality.
        val=sum(X[j]@G@X[k-j] for j in range(k+1))
        val-=sum(conv(r,r,i)*(X[j]@F@X[k-i-j]) for i in range(k+1) for j in range(k+1-i))
        checks.append(abs(val))
        if hard:checks.append(abs(dot(c,y[:,2*n+4:3*n+4],k)))
    ujet=d/e
    must(np.isfinite(y).all(),'nonfinite Taylor jet')
    return ujet,dict(cond=float(np.linalg.cond(J)),residual=max(resid),constraint=max(checks),
                     unit_error=max(abs(dot(ujet,ujet,k)-float(k==0)) for k in range(4)),
                     r0=r[0],r1=r[1],r2=r[2],r3=r[3],top1=t[1])

def wedge(v,w):
    i,j=np.triu_indices(len(v),1)
    return v[i]*w[j]-w[i]*v[j]

def ncoeff(z0,z1,z2):
    n0=norm(z0);must(n0>1e-13,'degenerate leading vector')
    n1=z0@z1/n0
    n2=(z0@z2+.5*(z1@z1-n1**2))/n0
    return n0,n1,n2

def quartic(r,q):
    """Area from tangent chords, speed from the full velocity and its normal loss."""
    p=r[0];must(norm(q[0]-p)<1e-9 and abs(norm(p)-1)<1e-9,'noncoincident release')
    def tangent(z):return z-p*(p@z)
    R,X,J=map(tangent,r[1:]);H,Y,K=map(tangent,q[1:])
    a,b,c=R@R,H@H,R@H
    must(min(a,b)>1e-16 and a*b-c*c>1e-12*a*b,'degenerate tangent plane')
    W0=wedge(R,H)
    W1=wedge(X,H)+wedge(R,Y)
    W2=wedge(J,H)+wedge(X,Y)+wedge(R,K)
    w0,w1,w2=ncoeff(W0,W1,W2)
    A2=w0/2;A3=w1/2
    A4_wedge=w2/2;A4_den=w0*(a+b-c)/8;A4=A4_wedge+A4_den
    # q' = H + 2 q2 h + 3 q3 h^2. The moving-plane loss involves half
    # the covariant hard acceleration orthogonal to the release plane.
    S0,S1,raw2=ncoeff(q[1],2*q[2],3*q[3])
    basis=np.linalg.qr(np.column_stack((R,H)))[0]
    out=Y-basis@(basis.T@Y)
    loss=out@out/(2*S0)
    S2=raw2-loss
    C2=A2*S0;C3=A3*S0+A2*S1
    area=A4*S0;mix=A3*S1;speed=A2*S2
    C4=area+mix+speed
    gamma_R=2*(R@X)/a;gamma_H=2*(H@Y)/b
    C4_gc=C2*((a+b)/12-c/4)
    C4_match=C4_gc+C2*(.75*gamma_R*gamma_H+.5*gamma_H**2)
    scale=abs(area)+abs(mix)+abs(speed)
    valid=abs(C4)>1e-12*max(1.,scale)
    return dict(A2=A2,A3=A3,A4=A4,A4_wedge=A4_wedge,A4_den=A4_den,S0=S0,S1=S1,
                full_speed_2=raw2,S2_loss=loss,S2=S2,speed_second=2*S2,
                C2=C2,C3=C3,C4=C4,area_term=area,mixed_term=mix,projected_speed_term=speed,
                area_pct=100*area/C4 if valid else np.nan,mixed_pct=100*mix/C4 if valid else np.nan,
                projected_speed_pct=100*speed/C4 if valid else np.nan,
                projection_loss=A2*loss,C4_unprojected=C4+A2*loss,
                constant_control=C4_gc,matched_control=C4_match,above_matched=C4-C4_match)

def direct(r,q):
    """Expand the actual parallel-transport vectors. No area or moving projector is used."""
    def extend(x):
        # The freely chosen tangential fourth coefficient cannot enter the
        # transport difference through degree four. Enforce unit norm radially.
        return np.vstack((x,-x[0]*(x[1]@x[3]+.5*x[2]@x[2])))
    r=extend(r);q=extend(q)
    p=np.zeros_like(q);p[0]=q[0]
    v=np.zeros_like(q)
    v[:4]=np.arange(1,5)[:,None]*q[1:]
    v[4]=-q[0]*dot(q,v,4)
    def pt(x,y,z):
        den=[dot(x,y,i)+float(i==0) for i in range(5)]
        num=[dot(z,y,i) for i in range(5)];t=[]
        for i in range(5):
            t.append((num[i]-sum(den[j]*t[i-j] for j in range(1,i+1)))/den[0])
        return np.array([z[i]-conv(t,x+y,i) for i in range(5)])
    delta=pt(q,r,v)-pt(p,r,pt(q,p,v))
    direct2,direct3,direct4=ncoeff(*delta[2:5])
    return dict(direct_C2=direct2,direct_C3=direct3,direct_C4=direct4,low_order_error=norm(delta[:2]))

def expjet(p,v,g=0.):
    # Exp_p((h+gamma*h^2/2)v), through third order.
    return np.array([p,v,(g*v-(v@v)*p)/2,-(v@v)*(g*p/2+v/6)])

def fixtures():
    p,i,j,k=np.eye(4)
    R=1.5*i;H=.4*i+1.3*j
    for g,t in [(0.,0.),(.4,.8),(-.7,.3)]:
        r,q=expjet(p,R,g),expjet(p,H,t)
        c=quartic(r,q)
        must(abs(c['C4']-c['matched_control'])<1e-11 and abs(c['projection_loss'])<1e-13,'great-circle control')
        must(abs(c['C4']-direct(r,q)['direct_C4'])<1e-11,'transport control')
    r,q=expjet(p,R),expjet(p,H);q[2]+=.7*k
    c=quartic(r,q)
    must(abs(c['projection_loss']-c['A2']*.49/(2*norm(H)))<1e-11,'plane loss control')
    must(abs(c['C4']-direct(r,q)['direct_C4'])<1e-11,'out of plane control')
    try:quartic(r,r)
    except ValueError:pass
    else:raise ValueError('degenerate plane guard')
    print('V99 CONSTANT, VARIABLE SPEED, OUT-OF-PLANE AND DEGENERACY TESTS PASS',flush=True)
