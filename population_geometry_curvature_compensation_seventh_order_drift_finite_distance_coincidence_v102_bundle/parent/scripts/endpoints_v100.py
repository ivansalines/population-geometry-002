"""Finite two-branch solves. Long-double residuals, double-precision linear corrections.

Only the release solution seeds the nonlinear solves. No high-order coefficient is
passed to this module's finite endpoint or quadrature computations.
"""
import numpy as np
from numpy.linalg import norm
from functools import lru_cache
from quintic_v100 import must
LD=np.longdouble
def linsolve(J,b):
    # Residual correction recovers extended precision if supported by the platform.
    M=np.asarray(J,float)
    y=np.linalg.solve(M,np.asarray(b,float)).astype(LD)
    return y+np.linalg.solve(M,np.asarray(b-J@y,float)).astype(LD)

class Endpoints:
    def __init__(self,state,e):
        self.e=LD(e);self.u=np.array(state['u'],LD);self.n=len(self.u)
        self.G=np.array(state['G'],LD)/LD(state['L'])
        self.F=np.array(state['H'],LD)/LD(state['L'])
        v=state['v']*np.sign(state['gt'])
        d=state['p']+np.sqrt(e**2-state['p']@state['p'])*v
        x=np.r_[state['y'],d,state['r'],1.,state['mu'],state['beta'],v,0.].astype(LD)
        self.max_residual=0.;self.max_correction=0.;self.min_regular_excess=np.inf;self.min_top_gap=np.inf
        self.max_iterations=0;self.count=0
        # The common endpoint has hard source slack lambda = 0. Gain is free here.
        self.release,self.release_J=self.newton(x,None,True)
        self.eta=self.u@self.release[:self.n]-self.e
        self.p=self.release[self.n:2*self.n]/self.e
        self._get=lru_cache(None)(self.solve_at)

    def equations(self,x,target,hard):
        n=self.n;N=2*n;M=N+4
        c=x[:n];d=x[n:N];rho,t,mu,beta=x[N:M];X=c+d
        A=self.G-rho**2*self.F;D=-2*rho*self.F
        F=np.empty_like(x);J=np.zeros((len(x),len(x)),dtype=LD)
        I=np.eye(n,dtype=LD)
        F[:n]=A@X-t*d;J[:n,:n]=A;J[:n,n:N]=A-t*I
        J[:n,N]=D@X;J[:n,N+1]=-d
        F[n:N]=t*d-mu*c-beta*self.u;J[n:N,:n]=-mu*I;J[n:N,n:N]=t*I
        J[n:N,N+1]=d;J[n:N,N+2]=-c;J[n:N,N+3]=-self.u
        F[N]=(c@c-1)/2;J[N,:n]=c
        F[N+1]=(d@d-self.e**2)/2;J[N+1,n:N]=d
        if target is None:
            must(hard,'free gain on hard release only')
            F[N+2]=x[-1];J[N+2,-1]=1
        else:
            F[N+2]=self.u@c-target;J[N+2,:n]=self.u
        F[N+3]=c@d+self.e**2;J[N+3,:n]=d;J[N+3,n:N]=c
        if hard:
            v=x[M:-1];lam=x[-1]
            F[n:N]-=lam*v;J[n:N,M:-1]=-lam*I;J[n:N,-1]=-v
            F[M:-1]=A@v-t*v;J[M:-1,M:-1]=A-t*I;J[M:-1,N]=D@v;J[M:-1,N+1]=-v
            F[-1]=(v@v-1)/2;J[-1,M:-1]=v
        return F,J

    def newton(self,x,target,hard):
        tol=64*np.finfo(LD).eps
        for it in range(13):
            f,J=self.equations(x,target,hard)
            delta=linsolve(J,-f)
            x=x+delta
            err=max(abs(delta))
            if err<tol:break
        f,J=self.equations(x,target,hard)
        res=float(max(abs(f)))
        must(res<2e-13 and err<1e-10,'branch residual or step')
        self.max_residual=max(self.max_residual,res)
        self.max_correction=max(self.max_correction,float(err))
        self.max_iterations=max(self.max_iterations,it+1)
        return x,J

    def solve_at(self,h):
        n=self.n;N=2*n;target=self.eta+self.e+LD(h)
        states=[]
        for hard in [False,True]:
            seed=self.release if hard else self.release[:N+4]
            x,J=self.newton(seed,target,hard)
            c=x[:n];d=x[n:N];rho,t=x[N:N+2]
            eig=np.linalg.eigvalsh(np.asarray(self.G-rho**2*self.F,float))
            sep=(eig[-1]-eig[-2])/eig[-1]
            self.min_top_gap=min(self.min_top_gap,float(sep))
            must(rho>0 and eig[-1]>0 and sep>1e-9 and x[N+2]<0,'local branch guard')
            if hard:
                must(x[N+4:-1]@self.u>1e-10 and abs(eig[-1]-t)<1e-10 and d@x[N+4:-1]>0,'hard orientation')
            elif h>0:
                excess=float(t/eig[-1]-1)
                self.min_regular_excess=min(self.min_regular_excess,excess)
                must(excess>5e-10,'regular excess too small')
            rhs=np.zeros_like(x);rhs[N+2]=1
            dx=linsolve(J,rhs)
            states.append((d/self.e,dx[n:N]/self.e,c.copy()))
        self.count+=1
        return tuple(states)
    def at(self,h):return self._get(float(h))
    def fd_velocity(self,h,step):
        samples=[self.at(h+i*step) for i in [-2,-1,1,2]]
        return [sum(c*(s[j][0]-self.p) for c,s in zip([1,-8,8,-1],samples))/(12*LD(step)) for j in (0,1)]

    def rates(self,h):
        return np.array([v@v for p,v,c in self.at(h)])

    def quadrature(self,h,order,base):
        x,w=gauss(order)
        return w,np.array([self.rates(h*t)/base for t in x])

@lru_cache(None)
def gauss(n):
    x,w=np.polynomial.legendre.leggauss(n);w=w.astype(LD)
    return (x+1)/2,w/sum(w)

def transport(x,y,v):
    return v-(v@y)/(1+x@y)*(x+y)

def geometry(p,r,q,v):
    # Direct route and the spherical triangle identity.
    vp=transport(q,p,v)
    gap=norm(transport(q,r,v)-transport(p,r,vp))
    x=r-p;y=q-p;x-=p*(p@x);y-=p*(p@y)
    i=x/norm(x);z=y-i*(i@y);j=z/norm(z)
    den=1+p@r+r@q+q@p
    must(den>0,'nonlocal triangle')
    angle=2*np.arctan2(norm(x)*norm(z),den)
    projected=np.hypot(i@vp,j@vp)
    return 2*np.sin(angle/2)*projected,gap,angle,projected
