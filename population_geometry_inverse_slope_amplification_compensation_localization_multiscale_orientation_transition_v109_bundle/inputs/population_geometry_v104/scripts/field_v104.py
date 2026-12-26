"""Fresh reference-mesh banks from authenticated v58 field rows."""
from design import *
import sys,io
sys.path.insert(0,str(ROOT/'parent/scripts'))
import inspect_population_geometry_v84 as m
from scipy.optimize import brentq
from numpy.linalg import norm
V58=I/'v58_subset'
FILES=['case_comparison.csv','W4_Q1269/base/field_and_translation.npz']
def subset(path):
    par=m.v66.v65.v59.Parent(path);par.authenticate()
    for f in FILES+['output_sha256.txt']:
        p=V58/f;p.parent.mkdir(exist_ok=True,parents=True);p.write_bytes(par.read(f))
def physical():
    par=m.v66.v65.v59.Parent(V58)
    need(sha(V58/'output_sha256.txt')==m.v66.v65.v59.PARENT,'v58 manifest')
    manifest={f:h for h,f in (s.split('  ',1) for s in par.read('output_sha256.txt').decode().splitlines())}
    for f in FILES:need(sha(V58/f)==manifest[f],f)
    tab=pd.read_csv(io.BytesIO(par.read('case_comparison.csv')))
    mf=ROOT/'parent/PARENT_V71_OUTPUT_SHA256.txt';fold=ROOT/'parent/PARENT_V71_FROZEN_FOLDS.csv'
    need(sha(mf)==m.v72.MAN71 and sha(fold)+'  folds.csv' in mf.read_text(),'fold pin')
    ref=pd.read_csv(fold).query('Q==1269 and group=="base" and grid=="h"').iloc[0]
    row,b,r,x=m.v66.v65.v63.get_seed(par,tab,1269,'base');lam=float(row.multiplier)
    need(abs(lam-ref.multiplier)<1e-10,'multiplier')
    mu,V,_,_=m.v66.v65.v61.basis(b,lam,float(row.kappa_discrete))
    hh=b.dz/4
    return m.v71.make_problem(V,mu-lam,b.w[:,0]*np.sqrt(hh/b.dz),hh,float(ref.shell_length)-hh*1e-8,np.asarray(r[:,-1],float),float(ref.radius_scale),np.asarray(x[:,-1],float))
def fixture():
    gaps,V=np.linalg.eigh(np.diag([.10,.15,.25,.4,.6,.8])+np.diag([-0.025]*5,1)+np.diag([-0.025]*5,-1))
    trace=np.array([.1,.035,.02,.012,.008,.004])
    return m.v71.make_problem(V,gaps,np.sqrt(.1)*np.ones(6),.1,16.,trace,2.,trace)
def generate(P,labels,out):
    print('V104 FIELD',P.shape,'locating fold',flush=True)
    y,p,phi,md,_=m.v71.locate_free(P)
    jet=m.v70.jets(P,y,p,phi,md,order=4);h=P.h;z=(np.arange(P.shape[1])+1)*h
    V=P.sh.V.copy();V*=np.sign(V[np.argmax(abs(V),axis=0),np.arange(V.shape[1])])[None,:]
    U,orth=m.source_bank(V,z)
    need(z[-1]>=14-1e-10,'slice outside domain')
    log=[]
    for label in labels:
        d=DELTA[label]
        def state(t):return m.v70.local_state(P,jet,md['square_root_factor']*t)
        states=[];defects=[]
        for sign in (-1,1):
            t=sign*brentq(lambda r:p-state(sign*r)[1]-d,.6*np.sqrt(d),1.5*np.sqrt(d),xtol=2e-11,rtol=1e-12)
            yy,pp,meta,ph,ell,pr,err=state(t)
            defects.append(abs(p-pp-d))
            states.append((sign,yy,pp,meta['generalized_gap'],ph,ell,pr,err,P.deriv(yy)))
        residual=[]
        def response(u):
            fields,checks=m.v82.solve(P,states,phi,u)
            residual.extend(abs(c[-1]) for c in checks)
            return (V.T@fields[-1].reshape(P.shape)).T/np.sqrt(h)
        M=np.empty((len(z),V.shape[1],24))
        for i in range(24):
            if i%6==0:print('V104 SOURCE',label,d,i+1,'/ 24',flush=True)
            M[:,:,i]=response(U[:,i])
        A=m.v80.slice_at(M.transpose(1,2,0).reshape(-1,len(z)),z,14.).reshape(V.shape[1],24)
        F,T=m.factors(M,A,z>8.5+1e-10,h,1)
        G=F['whole'].T@F['whole'];H=T['whole'].T@T['whole']
        c=np.random.default_rng(104).normal(size=24);c/=norm(c)
        direct=response(U@c);rel=norm(direct-M@c)/norm(direct)
        need(max(rel,max(residual))<1e-7 and max(defects)<1e-8,'field replay failed')
        log.append(dict(bank=label,delta=d,h_mesh=h,fold_p=p,metric_error=orth,delta_error=max(defects),physical_error=max(residual),superposition=rel))
        np.savez_compressed(out/('bank_'+label+'.npz'),A=A[:6],G=G,H=H)
        pd.DataFrame(log).to_csv(out/'field_checks.csv',index=False)
        yield label,(A[:6],G,H)
if __name__=='__main__':subset(sys.argv[1])
