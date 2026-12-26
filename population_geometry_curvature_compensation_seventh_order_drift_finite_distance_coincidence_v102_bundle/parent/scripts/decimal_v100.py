"""Small-offset replay using Python Decimal and finite endpoint interpolation.

No analytic C2 through C6 are supplied to the reconstruction. A double-precision
Jacobian acts only as a preconditioner for the Decimal residual correction.
"""
from decimal import Decimal as D, localcontext
import numpy as np
from quintic_v100 import must

STEP=D('0.000025')
DIGITS=44

def dec(x):return D(str(x))
def arr(x):return np.array([dec(v) for v in x],dtype=object)
def norm(z):return (z@z).sqrt()

class Refiner:
    def __init__(self,model):
        self.model=model;self.u=arr(model.u);self.e=dec(model.e);self.n=model.n
        self.G=np.array([arr(v) for v in model.G])
        self.F=np.array([arr(v) for v in model.F])
        self.max_residual=D(0)
        self.release=self.fix(model.release,None,True)
        self.gain=self.u@self.release[:self.n]
        self.p=self.release[self.n:2*self.n]/self.e

    def residual(self,y,target,hard):
        n=self.n;N=2*n
        c=y[:n];d=y[n:N];rho,t,mu,beta=y[N:N+4]
        def mat(v):return self.G@v-(self.F@v)*(rho*rho)
        a=mat(c+d)-d*t;b=d*t-c*mu-self.u*beta
        u=y[-1] if target is None else self.u@c-target
        f=[(c@c-1)/2,(d@d-self.e**2)/2,u,c@d+self.e**2]
        if hard:
            v=y[N+4:-1];b=b-v*y[-1]
            return np.concatenate([a,b,f,mat(v)-v*t,[(v@v-1)/2]])
        return np.concatenate([a,b,f])

    def fix(self,x,target,hard):
        # The preconditioner is held fixed. All termination tests use actual residuals.
        J=self.model.equations(x,None if target is None else np.longdouble(str(target)),hard)[1]
        M=np.asarray(J,float)
        y=arr(x)
        for _ in range(8):
            f=self.residual(y,target,hard);err=max(abs(f))
            if err<D('1e-36'):
                self.max_residual=max(self.max_residual,err)
                return y
            y-=arr(np.linalg.solve(M,np.asarray(f,float)))
        raise ValueError('Decimal correction stalled at '+str(err))
    def nodes(self):
        r=[self.p];q=[self.p]
        for j in range(1,17):
            h=STEP*j
            for z,hard in ((r,False),(q,True)):
                seed=self.model.release if hard else self.model.release[:2*self.n+4]
                x,_=self.model.newton(seed,self.model.e+self.model.eta+np.longdouble(str(h)),hard)
                y=self.fix(x,self.gain+h,hard)
                z.append(y[self.n:2*self.n]/self.e)
        return r,q

def poly(x,y):
    # Newton divided differences followed by conversion to ascending powers.
    diff=list(y);diag=[diff[0]]
    for j in range(1,len(x)):
        diff=[(diff[i+1]-diff[i])/(x[i+j]-x[i]) for i in range(len(diff)-1)]
        diag.append(diff[0])
    c=[diag[-1]]
    for j in reversed(range(len(diag)-1)):
        c=[diag[j]-c[0]*x[j]]+[c[i-1]-x[j]*c[i] for i in range(1,len(c))]+[c[-1]]
    return c

def ev(c,x):
    val=c[-1]
    for v in c[-2::-1]:val=val*x+v
    return val
def pt(x,y,v):return v-(x+y)*((v@y)/(1+x@y))

def reconstruct(z,weight,degree):
    # Interpolate endpoints against the integer index. Compare degrees 12 and 16.
    a=dec(weight);grid=[D(j) for j in range(degree+1)];r,q=z
    def deriv(samples):
        c=poly(grid,samples[:degree+1]);v=[c[k]*D(k) for k in range(1,len(c))]
        return [ev(v,j)/STEP for j in grid]
    vr=deriv(r);vq=deriv(q)
    r0=vr[0]@vr[0];q0=vq[0]@vq[0]
    speed=[((1-a)*(x@x)/r0+a*(y@y)/q0).sqrt() for x,y in zip(vr,vq)]
    integral=[D(0)]+[v/D(i+1) for i,v in enumerate(poly(grid,speed))]
    t=[STEP*ev(integral,j) for j in grid[1:]]
    p=q[0];gap=[]
    for i in range(1,degree+1):
        v=vq[i]
        gap.append(norm(pt(q[i],r[i],v)-pt(p,r[i],pt(q[i],p,v)))/speed[i])
    cf=poly([x/STEP for x in t],[v/(x*x) for x,v in zip(t,gap)])
    coef=[v/STEP**j for j,v in enumerate(cf[:5])]
    R=[v-x*x*(coef[0]+x*coef[1]) for x,v in zip(t,gap)]
    return coef,t,R

def replay(model,targets):
    with localcontext() as ctx:
        ctx.prec=DIGITS
        solver=Refiner(model);z=solver.nodes()
        out=[]
        for cr in targets:
            a=cr['alpha']
            short,ts,rs=reconstruct(z,a,12)
            cf,t,res=reconstruct(z,a,16)
            points=[]
            for i,(x,y) in enumerate(zip(t[:12],res[:12])):
                # Conservative allowance for an absolute 1e-10 weight displacement.
                uncertainty=abs(dec(cr['slope4']))*D('1e-10')*x**4
                delta=abs(y-rs[i])
                floor=max(delta,D('1e-28'),uncertainty)
                points.append(dict(h=float(STEP*(i+1)),t=float(x),residual=float(y),C5_effective=float(y/x**5),
                        interpolant_delta=float(delta),alpha_allowance=float(uncertainty),floor=float(floor),signal=float(abs(y)/floor)))
            use=points[1:8]
            fit=np.polyfit(np.log([p['t'] for p in use]),np.log([abs(p['residual']) for p in use]),1)[0]
            stats={f'decimal_C{k}':float(cf[k-2]) for k in range(2,7)}
            stats.update(decimal_C5_short=float(short[3]),decimal_C5_error=float(abs(float(cf[3])-cr['C5'])/max(abs(cr['C5']),1.e-14)),
                decimal_C6_error=float(abs(float(cf[4])-cr['C6'])/max(abs(cr['C6']),1.e-14)),
                decimal_C4_scale=float(max(abs(short[2]),abs(cf[2]))),decimal_power=float(fit),
                decimal_min_signal=min(p['signal'] for p in use),decimal_equation_error=float(solver.max_residual))
            stats['decimal_pass']=bool(stats['decimal_C4_scale']<1e-6 and stats['decimal_C5_error']<.001 and
                abs(float(short[3])-cr['C5'])<.001*abs(cr['C5']) and stats['decimal_min_signal']>10 and abs(fit-5)<.15)
            out.append((stats,points))
        return out
