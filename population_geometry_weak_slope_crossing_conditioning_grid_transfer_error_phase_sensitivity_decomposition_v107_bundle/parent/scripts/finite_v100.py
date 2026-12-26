"""Fresh finite endpoints, weighted lengths, moving zeros and holdout checks."""
import numpy as np
from endpoints_v100 import geometry,LD,norm
from quintic_v100 import must
from scipy.optimize import brentq

H=np.array([50,75,100,150,200,250,300,350,400,450,500,550,600,700,800,900,1000,1100,1200,1250,1300,1400,1500,1600,1750,1800,2000,2250,2500,2750,3000,3200,3500,3750,4000,4250,4500,4750,5000,5500,6000,6400,7000,7500,8000],float)/1.e6
BOUNDS=[(.0002,.0008),(.0004,.0016),(.0008,.0032),(.00125,.005),(.0016,.0064),(.002,.008)]
PROBES=(.00125,.0025,.00425,.006)
CHECKS=(.0003,.0015,.004)+PROBES
DEGREES=(6,10)
GRID=np.linspace(0,1,257)

def relative(x,y):
    return float(abs(x-y)/max(abs(y),1e-14))

class Sample:
    def __init__(self,model,h,base):
        self.h=float(h);self.base=base
        (r,vr,c),(q,vq,d)=model.at(h)
        gap,direct,area,proj=geometry(model.p,r,q,vq)
        self.D=gap;self.P=direct
        self.sq=model.rates(h)/base
        self.weights={}
        for n in DEGREES:self.weights[n]=model.quadrature(h,n,base)
        step=min(1.25e-5,h/8)
        dr,dq=model.fd_velocity(h,step)
        self.fd=geometry(model.p,r,q,dq)[0]
        self.fd_sq=np.array([dr@dr,dq@dq])/base
        self.info=dict(h=h,D=gap,D_vector=direct,D_fd=self.fd,area=area,projected_speed=proj,
            rate2_regular=self.sq[0],rate2_hard=self.sq[1],step=step,fd_velocity_error=max(norm(vr-dr),norm(vq-dq)),
            route_error=abs(direct-gap))
    def eval(self,alpha,C2,c3,n=10,mode='chord'):
        w,s=self.weights[n];a=np.asarray(alpha,dtype=LD)
        t=self.h*np.einsum('j,...j->...',w,np.sqrt(s[:,0]+a[...,None]*(s[:,1]-s[:,0])))
        sq=self.fd_sq if mode=='fd' else self.sq
        rate=np.sqrt(sq[0]+a*(sq[1]-sq[0]))
        D={'chord':self.D,'direct':self.P,'fd':self.fd}[mode]/rate
        R=D-t*t*(LD(C2)+t*(LD(c3.coef[0])+LD(c3.coef[1])*a))
        return R,t,rate,D
    def reduced(self,alpha,C2,c3):
        R,t,_,_=self.eval(alpha,C2,c3)
        return R/t**4
    def observations(self,a,C,d,cr):
        C2=C[0];c3=d['c3'];c5=cr['C5'];c6=cr['C6']
        R,t,rate,D=self.eval(a,C2,c3)
        alt=self.eval(a,C2,c3,mode='direct')[0]
        fd=self.eval(a,C2,c3,mode='fd')[0]
        coarse,t0,*_=self.eval(a,C2,c3,n=6)
        floor=max(LD('5e-15'),abs(R-alt),abs(R-coarse),abs(R-fd),100*np.finfo(LD).eps*abs(D))
        signal=abs(R)/floor
        return dict(h=self.h,t=t,rate=rate,D_weighted=D,residual=R,after_fifth=R-c5*t**5,
            after_sixth=R-t**5*(c5+c6*t),C5_effective=R/t**5,C5_vector=alt/t**5,
            C5_before_sixth=R/t**5-c6*t,control_ratio=abs(c6*t/c5) if c5!=0 else np.nan,
            quadrature_delta=abs(t-t0),quadrature_error=abs(R-coarse),vector_error=abs(R-alt),fd_error=abs(R-fd),
            floor=floor,signal=signal,resolved=bool(signal>10))

def brackets(f):
    y=f(GRID)
    return [(GRID[j],GRID[j+1]) for j in np.flatnonzero(y[:-1]*y[1:]<0)]

def isolate(f):
    # Include sampled zeros, then refine sign brackets with no analytic root seeds.
    y=np.asarray(f(GRID),float);must(np.isfinite(y).all(),'nonfinite weight scan')
    z=list(GRID[y==0])
    for j in np.flatnonzero(y[:-1]*y[1:]<0):
        z.append(brentq(lambda x:float(f(x)),GRID[j],GRID[j+1],xtol=2e-14,rtol=1.e-14))
    return sorted(z)

def regress(t,y,deg):
    # Solve columns together for a common series length, one clock per weight.
    t=np.asarray(t,float);y=np.asarray(y,float)
    x=t/t[-1]
    if x.ndim==1:return np.linalg.lstsq(np.vander(x,deg+1,increasing=True),y,rcond=None)[0]
    V=np.stack([x**i for i in range(deg+1)],axis=-1).transpose(1,0,2)
    return (np.linalg.pinv(V)@y.T[...,None])[:,:,0].T

def free_fit(pts,C,d,alpha,degree=3):
    R,t,_,_=[np.stack(col) for col in zip(*(p.eval(alpha,C[0],d['c3']) for p in pts))]
    fit=regress(t,R/t**4,degree)
    return fit[0],fit[1]/t[-1]

def sign_sweep(samples,C,d,theory):
    """Infer C4 and C5 zeros from finite samples with both coefficients free."""
    out=[]
    for lo,hi in BOUNDS:
        pts=[p for p in samples if lo<=p.h<=hi]
        must(len(pts)>=6,'insufficient window')
        for power in (4,5):
            zs=isolate(lambda x:free_fit(pts,C,d,x)[power-4])
            expected=theory[power]
            for j in range(max(len(zs),len(expected),1)):
                obs=zs[j] if j<len(zs) else np.nan
                pred=expected[j] if j<len(expected) else np.nan
                out.append(dict(h_min=lo,h_max=hi,count=len(pts),power=power,root_id=j+1,expected_count=len(expected),
                    observed_count=len(zs),alpha=pred,alpha_fit=obs,abs_shift=abs(pred-obs),counts_match=len(zs)==len(expected)))
    return out

def windows(data,cr):
    result=[]
    for lo,hi in BOUNDS:
        pts=[p for p in data if lo<=p['h']<=hi]
        def vec(k):return np.array([p[k] for p in pts],float)
        h=vec('h');t=vec('t');eff=vec('C5_effective');R=vec('residual')
        slope=float(np.polyfit(np.log(t),np.log(abs(R)),1)[0]) if np.all(R!=0) else np.nan
        fit=regress(t,eff,2);c5=fit[0];c6=fit[1]/t[-1]
        direct=regress(t,vec('C5_vector'),2)[0]
        both=regress(t,eff*t,3)
        c4free=both[0];c5free=both[1]/t[-1]
        drift=regress(h,vec('drift_effective'),2)[0] if np.isfinite(vec('drift_effective')).all() else np.nan
        ok=bool(min(vec('signal'))>10)
        err=relative(c5,cr['C5']);alt=relative(direct,cr['C5']);free=relative(c5free,cr['C5'])
        derr=relative(drift,cr['drift'])
        fifth=bool(ok and max(err,alt,free)<.02 and np.sign(c5)==np.sign(cr['C5']) and np.isfinite(err+alt+free))
        driftpass=bool(ok and np.isfinite(derr) and derr<.03)
        clean=bool(fifth and abs(slope-5)<.15 and max(vec('control_ratio'))<.25)
        result.append(dict(h_min=lo,h_max=hi,count=len(pts),min_signal=min(vec('signal')),resolved=ok,
            power_fit=slope,C5_fit=c5,C5_vector_fit=direct,C4_free=c4free,C5_free=c5free,C6_fit=c6,
            C5_error=err,vector_error_rel=alt,free_error=free,C6_error=relative(c6,cr['C6']),
            drift_fit=drift,drift_error=derr,max_control_ratio=max(vec('control_ratio')),
            fifth_pass=fifth,drift_pass=driftpass,dominant=clean))
    return result
