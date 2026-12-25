#!/usr/bin/env python3
"""V59: exact discrete cross-Green identity and residual-aware common-shift scaling."""
import argparse, csv, hashlib, io, json, math, platform, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.linalg import eigh_tridiagonal

ROOT=Path(__file__).resolve().parents[1]
PREFIX='population_geometry_v58/'
PARENT='cdd18e37820875d2cfb7751773f071bdc7fb53b6e0afe4b05dd26f941f4fb445'
CLASS='FINITE_DOMAIN_CROSS_GREEN_AND_HIGHER_ORDER_SCALING_DIAGNOSTIC_ONLY'
ld=np.longdouble

def sha(b):return hashlib.sha256(b).hexdigest()
class Parent:
    def __init__(self,path):
        self.path=Path(path);self.z=zipfile.ZipFile(path) if self.path.is_file() else None
    def read(self,name):return self.z.read(PREFIX+name) if self.z else (self.path/name).read_bytes()
    def authenticate(self):
        m=self.read('output_sha256.txt')
        if sha(m)!=PARENT:raise RuntimeError('Unexpected v58 output manifest')
        lines=m.decode().splitlines();assert len(lines)==213
        for l in lines:
            h,p=l.split('  ',1)
            if sha(self.read(p))!=h:raise RuntimeError('Parent hash mismatch: '+p)
        print('V59 PARENT AUTHENTICATED: 213 output files',flush=True)
    def state(self,row):
        with np.load(io.BytesIO(self.read(f'W4_Q{int(row.Q)}/{row.case}/field_and_translation.npz')),allow_pickle=False) as f:
            return [f[k].astype(ld) for k in ('rho_even_half','translation_odd_half','R','z_positive')]

class Grid:
    def __init__(self,R,z,h,q):
        self.R=R;self.z=z;self.h=ld(h);self.dr=R[1]-R[0];self.w=4*ld(np.pi)*R[:,None]*self.dr*self.h/q
    def ip(self,x,y):return np.sum(x*y*self.w,dtype=ld)
    def norm(self,x):return np.sqrt(max(self.ip(x,x),0))
    def lap(self,x,bc,odd):
        nr,nz=x.shape;mid=(self.R[1:]+self.R[:-1])/2;f=np.zeros((nr+1,nz),dtype=ld);f[1:-1]=mid[:,None]*(x[1:]-x[:-1])/self.dr
        a=np.zeros((nr,nz+1),dtype=ld);a[:,1:-1]=(x[:,1:]-x[:,:-1])/self.h
        if odd:a[:,0]=2*x[:,0]/self.h
        if bc=='D':a[:,-1]=-2*x[:,-1]/self.h
        return (f[1:]-f[:-1])/(self.R[:,None]*self.dr)+(a[:,1:]-a[:,:-1])/self.h
    def state(self,r,x,bc):
        v=1+16/self.R[:,None]**2;f=self.lap(r,bc,False)-v*r+r*r-ld(.5)*r**3;lam=-self.ip(r,f)/self.ip(r,r);F=f+lam*r;x=x/self.norm(x)
        V=lam-v+2*r-ld(1.5)*r*r;Jx=self.lap(x,bc,True)+V*x;e=self.ip(x,Jx);res=self.norm(Jx-e*x)
        return x,lam,V,Jx,e,res,self.norm(F)
    def vacuum(self):
        R=self.R;dr=self.dr;mid=(R[1:]+R[:-1])/2;d=np.zeros(len(R),dtype=ld);d[:-1]+=mid/R[:-1]/dr**2;d[1:]+=mid/R[1:]/dr**2;off=-mid/np.sqrt(R[:-1]*R[1:])/dr**2
        return eigh_tridiagonal(np.asarray(d+1+16/R**2,float),np.asarray(off,float))

def check_pair(g,rn,rd,xn,xd):
    xn,ln,Vn,Jn,en,errn,fn=g.state(rn,xn,'N');xd,lD,Vd,Jd,ed,errd,fd=g.state(rd,xd,'D')
    if g.ip(xn,xd)<0:xd=-xd;Jd=-Jd
    overlap=g.ip(xn,xd);assert overlap>.95,'Ambiguous odd eigenvector pairing'
    # Exact cross identity for odd self-adjoint half-grid operators.
    flux=np.sum(xn[:,-1]*xd[:,-1]*g.w[:,0],dtype=ld)/(g.h**2*overlap)
    mult=(ln-lD)/2
    pot=g.ip(xd,(rn-rd)*(2-ld(1.5)*(rn+rd))*xn)/(2*overlap)
    split=(en-ed)/2;common=(en+ed)/2;resbound=(errn+errd)/2
    cross_res=abs(split-flux-mult-pot);cross_bound=resbound/overlap
    assert cross_res<=cross_bound+ld(1e-18),('Cross Green mismatch',cross_res,cross_bound)
    # Exact midpoint decomposition of the sum of the two Rayleigh quotients.
    u=(xn+xd)/2;v=(xn-xd)/2
    def j0(a):return (g.lap(a,'N',True)+g.lap(a,'D',True)+(Vn+Vd)*a)/2
    dv=(ln-lD)+(rn-rd)*(2-ld(1.5)*(rn+rd));dJv=dv*v/2;dJv[:,-1]+=v[:,-1]/g.h**2
    m0=g.ip(u,j0(u));m1=g.ip(v,j0(v));m2=2*g.ip(u,dJv)
    assert abs(common-m0-m1-m2)<5e-16
    return dict(xn=xn,xd=xd,ln=ln,lD=lD,en=en,ed=ed,errn=errn,errd=errd,fn=fn,fd=fd,overlap=overlap,split=split,common=common,resbound=resbound,flux=flux,mult=mult,pot=pot,cross_res=cross_res,cross_bound=cross_bound,mid_u=m0,mid_v=m1,mid_coupling=m2)

def selftest():
    # Check stencil identity with arbitrary fields/eigenvectors not assumed exact.
    R=np.linspace(.2,6,12).astype(ld);z=(np.arange(20)+.5).astype(ld)*ld(.2);g=Grid(R,z,.2,216);rng=np.random.default_rng(59)
    rn=np.exp(-((R[:,None]-3)**2+z**2));rd=rn*(1+ld(.001)*rng.normal(size=rn.shape));rn/=g.norm(rn);rd/=g.norm(rd)
    x=z*rn; y=x*(1+ld(.001)*rng.normal(size=x.shape));r=check_pair(g,rn,rd,x,y)
    # Exact cross-action equality without assuming eigenvectors.
    assert abs((g.ip(r['xd'],g.lap(r['xn'],'N',True))-g.ip(g.lap(r['xd'],'D',True),r['xn']))/2-r['flux']*r['overlap'])<1e-14
    # Synthetic separation: unequal tail amplitudes can create an apparent cubic in raw M.
    A=np.geomspace(1e-2,1e-5,8);an=A*(1+.2*A);ad=A*(1-.2*A);n=7*an**2;d=-7*ad**2
    assert np.max(abs(n/an**2+d/ad**2))<1e-12
    print('V59 SELF TEST PASS: cross-Green stencil, midpoint Rayleigh identity, amplitude mismatch null',flush=True)

def fit_rows(df):
    rows=[]
    for (q,window),g in df.groupby(['Q','window']):
        g=g.sort_values('L');
        for obs,errcol in [('split','residual_bound'),('common_raw','residual_bound'),('common_matched','matched_residual_bound'),('common_amplitude_mismatch','mismatch_residual_bound')]:
            v=g[obs].to_numpy();e=g[errcol].to_numpy();a=g.A.to_numpy();use=(abs(v)>10*e)&(abs(v)>0)&np.isfinite(v)
            for cut in (0,1):
                ii=np.flatnonzero(use)[cut:]
                if len(ii)<3:continue
                x=np.log(a[ii]);y=np.log(abs(v[ii]));s,i=np.polyfit(x,y,1);loo=[np.polyfit(np.delete(x,j),np.delete(y,j),1)[0] for j in range(len(x))];p0=2 if obs=='split' else 3
                c=np.mean(y-p0*x);ferr=np.sqrt(np.mean((y-p0*x-c)**2));free=np.sqrt(np.mean((y-s*x-i)**2));rows.append(dict(Q=int(q),window=window,observable=obs,drop_first=cut,n=len(ii),slope=s,loo_min=min(loo),loo_max=max(loo),free_log_rms=free,fixed_power=p0,fixed_coefficient=np.exp(c),fixed_log_rms=ferr,min_signal_to_residual=float(np.min(abs(v[ii])/np.maximum(e[ii],1e-300))),same_sign=bool(np.all(np.sign(v[ii])==np.sign(v[ii][0])))))
    return pd.DataFrame(rows)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent',default='population_geometry_v58');p.add_argument('--out-dir',default='population_geometry_v59');p.add_argument('--self-test',action='store_true');a=p.parse_args();selftest()
    if a.self_test:return
    if np.finfo(ld).nmant<=np.finfo(float).nmant:raise RuntimeError('Extended precision required (Linux x86 longdouble recommended)')
    out=Path(a.out_dir);out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):raise RuntimeError('Use a fresh output directory')
    parent=Parent(a.parent);parent.authenticate();df=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')),float_precision='round_trip');results=[];windows=[];channels=[]
    for (q,L,h),d in df.groupby(['Q','axial_face','dZ']):
        if len(d)!=2 or set(d.boundary)!={'N','D'}:continue
        n=d[d.boundary=='N'].iloc[0];b=d[d.boundary=='D'].iloc[0];rn,xn,R,z=parent.state(n);rd,xd,Rd,zd=parent.state(b);assert np.array_equal(R,Rd) and np.allclose(z,zd,rtol=0,atol=1e-12)
        g=Grid(R,z,h,q);r=check_pair(g,rn,rd,xn,xd);xn=r['xn'];xd=r['xd'];A2=ld((n.incoming_face_amplitude**2+b.incoming_face_amplitude**2)/2);err=max(r['resbound'],ld((n.residual+b.residual)/2));
        assert abs(r['en']-n.rayleigh)<max(10*n.residual,1e-15) and abs(r['ed']-b.rayleigh)<max(10*b.residual,1e-15),'Parent Rayleigh mismatch'
        mu,V=g.vacuum();rad=np.sqrt(np.asarray(g.w[:,0]/g.h,float));pn=V.T@(rad*np.asarray(xn[:,-1],float));pd_=V.T@(rad*np.asarray(xd[:,-1],float));parts=pn*pd_/float(g.h*r['overlap']);assert abs(sum(parts)-r['flux'])<max(abs(r['flux'])*1e-10,1e-25)
        k=np.arccosh(1+h*h*(mu-float((r['ln']+r['lD'])/2))/2)/h;ke=np.sinh(k[0]*h)/h;der=np.gradient((rn+rd)/2,g.h,axis=1,edge_order=2);G=g.ip(der,der);Kpred=2*ke**3/G
        for j in range(8):channels.append(dict(Q=int(q),L=L,dZ=h,channel=j,mu=mu[j],kappa=k[j],flux=float(parts[j]),flux_fraction=float(parts[j]/r['flux']),flux_over_A2=float(parts[j]/A2)))
        channels.append(dict(Q=int(q),L=L,dZ=h,channel=-1,mu=np.nan,kappa=np.nan,flux=float(sum(parts[8:])),flux_fraction=float(sum(parts[8:])/r['flux']),flux_over_A2=float(sum(parts[8:])/A2)))
        row=dict(Q=int(q),L=L,dZ=h,N_case=n.case,D_case=b.case,lambda_N=float(r['en']),lambda_D=float(r['ed']),residual_N=float(r['errn']),residual_D=float(r['errd']),stationarity_N=float(r['fn']),stationarity_D=float(r['fd']),residual_bound=float(err),overlap=float(r['overlap']),split=float(r['split']),common=float(r['common']),split_resolved=bool(abs(r['split'])>10*err),common_resolved=bool(abs(r['common'])>10*err),flux=float(r['flux']),multiplier=float(r['mult']),potential=float(r['pot']),equilibrium_response=float(r['mult']+r['pot']),identity_error=float(r['cross_res']),identity_residual_bound=float(r['cross_bound']),A2=float(A2),K=float(r['split']/A2),K_flux=float(r['flux']/A2),K_equilibrium=float((r['mult']+r['pot'])/A2),flux_fraction=float(r['flux']/r['split']),equilibrium_to_flux=float((r['mult']+r['pot'])/r['flux']),K_ground_flux=float(parts[0]/A2),K_higher_flux=float(sum(parts[1:])/A2),kappa0=k[0],kappa1=k[1],derivative_norm_squared=float(G),K_flux_derivative_prediction=float(Kpred),K_double_flux_prediction=float(2*Kpred),midpoint_u=float(r['mid_u']),midpoint_v=float(r['mid_v']),midpoint_coupling=float(r['mid_coupling']))
        results.append(row)
        tn=pd.read_csv(io.BytesIO(parent.read(f'W4_Q{q}/{n.case}/tail_windows.csv')),float_precision='round_trip');td=pd.read_csv(io.BytesIO(parent.read(f'W4_Q{q}/{b.case}/tail_windows.csv')),float_precision='round_trip')
        for i in range(len(tn)):
            for amp in ('incoming_face_amplitude','incoming_face_amplitude_free'):
                an=ld(tn.iloc[i][amp]);ad=ld(td.iloc[i][amp]);a2=(an*an+ad*ad)/2;an2=an*an;ad2=ad*ad;A=np.sqrt(a2);common_matched=a2*(r['en']/an2+r['ed']/ad2)/2;matchederr=a2*(max(r['errn'],ld(n.residual))/an2+max(r['errd'],ld(b.residual))/ad2)/2
                # Algebraic decomposition: raw common = amplitude mismatch + equal-amplitude coefficient common.
                mismatch=r['split']*(an2-ad2)/(an2+ad2);corrected=r['common']-mismatch
                windows.append(dict(Q=int(q),L=L,dZ=h,window=f'{tn.iloc[i].window_min:g}-{tn.iloc[i].window_max:g}:{amp}',A_N=float(an),A_D=float(ad),A=float(A),split=float(r['split']),common_raw=float(r['common']),common_matched=float(common_matched),common_amplitude_mismatch=float(mismatch),common_minus_mismatch=float(corrected),residual_bound=float(err),matched_residual_bound=float(matchederr),mismatch_residual_bound=float(abs((an2-ad2)/(an2+ad2))*err),K=float(r['split']/a2),C_raw=float(r['common']/A**3),C_matched=float(common_matched/A**3),raw_resolved=bool(abs(r['common'])>10*err),matched_resolved=bool(abs(common_matched)>10*matchederr)))
        print(f'Q{q} L={L:.5f}: K={row["K"]:.9g} flux={row["K_flux"]:.9g} response={row["K_equilibrium"]:.9g} M={row["common"]:.4e} resolved={row["common_resolved"]}',flush=True)
    assert len(results)==12
    pair=pd.DataFrame(results);win=pd.DataFrame(windows);ch=pd.DataFrame(channels);fits=fit_rows(win)
    # Check higher-channel correction: its expected contraction is 2(k1-k0), not k0.
    high=[]
    for q,g in pair.groupby('Q'):
        x=g.L.to_numpy();v=g.K_higher_flux.to_numpy();s,i=np.polyfit(x,np.log(abs(v)),1);high.append(dict(Q=int(q),n=len(g),measured_decay=-s,predicted_decay=float(np.mean(2*(g.kappa1-g.kappa0))),cubic_relative_decay=float(np.mean(g.kappa0)),log_rms=float(np.sqrt(np.mean((np.log(abs(v))-s*x-i)**2)))))
    high=pd.DataFrame(high)
    for name,data in [('green_pairs',pair),('tail_window_common',win),('power_fits',fits),('radial_flux_channels',ch),('higher_channel_scaling',high)]:data.to_csv(out/(name+'.csv'),index=False)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,2,figsize=(11,4.4),layout='constrained')
    for q,g in pair.groupby('Q'):
        ax[0].plot(g.L,g.K_flux,'o-',label=f'Q{q} direct');ax[0].plot(g.L,g.K_equilibrium,'x--',label=f'Q{q} response')
        d=win[(win.Q==q)&(win.window=='1-5:incoming_face_amplitude')];ok=d.raw_resolved;ax[1].loglog(d.A[ok],abs(d.common_raw[ok]),'o-',label=f'Q{q} raw');ax[1].loglog(d.A[~ok],10*d.residual_bound[~ok],'v',mfc='none',label=f'Q{q} unresolved threshold' if (~ok).any() else None);ok=d.matched_resolved;ax[1].loglog(d.A[ok],abs(d.common_matched[ok]),'x--',label=f'Q{q} amplitude-matched')
    ax[0].set(xlabel='Axial face L',ylabel='Contribution / A²',title='Exact cross-Green attribution');ax[1].set(xlabel='Incoming ground-channel amplitude A',ylabel='Magnitude of common shift',title='Higher-order common shift');
    for x in ax:x.grid(alpha=.25);x.legend(fontsize=8)
    fig.savefig(out/'boundary_coupling.png',dpi=150);plt.close(fig)
    limits=['Existing v58 equilibria only; no new stationary solves, no new eigensolver, no continuum certification.','Residual-based inclusion assumes the tracked odd branch; not a global eigenvalue certificate. The 10x gate is a diagnostic, not a rigorous uncertainty bound on equilibrium or discretization.','Cross Green identity is exact for the discrete odd operators; contributions use approximate eigenvectors and measured equilibria.','Derivative-based prediction assumes an approximate translation generator and ground-channel dominance. Doubling the direct term is an empirical hypothesis, not a derivation.','Common shifts can be unresolved even if both individual eigenvalues are resolved. Amplitude-matched common shift depends on the fitted tail convention.','Higher radial channels at fixed radial discretization can induce noninteger corrections to the quadratic coefficient. Cubic fits are not proof of an asymptotic expansion.']
    report=dict(classification=CLASS,parent_manifest=PARENT,parent_files=213,pairs=len(pair),window_rows=len(win),fit_rows=len(fits),npz_generated=0,precision_bits=np.finfo(ld).nmant+1,environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),arguments=vars(a),limitations=limits)
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');records=lambda x:json.loads(x.to_json(orient='records',double_precision=15));(out/'scientific_summary.json').write_text(json.dumps(dict(report,pairs_data=records(pair),power_fits=records(fits),higher_channel_scaling=records(high)),indent=2)+'\n')
    (out/'SCIENTIFIC_REPORT.md').write_text('# V59 results\n\n'+pair[['Q','L','K','K_flux','K_equilibrium','identity_error','common','common_resolved']].to_string(index=False)+'\n\n## Primary-window power fits\n'+fits[(fits.window=='1-5:incoming_face_amplitude')&(fits.drop_first==0)].to_string(index=False)+'\n\n## Higher-channel contraction\n'+high.to_string(index=False)+'\n\n## Limitations\n'+'\n'.join('- '+s for s in limits)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes())
    (out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V59 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
