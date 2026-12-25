#!/usr/bin/env python3
"""Channel-selective discrete Robin counterfactuals, fixed boundary maps."""
import argparse, io, json, hashlib, platform, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy import sparse
from scipy.linalg import eigh_tridiagonal
import inspect_population_geometry_v57 as v57
import inspect_population_geometry_v59 as v59
import inspect_population_geometry_v60 as v60
ld=np.longdouble
ROOT=Path(__file__).resolve().parents[1]
MAN60='fcdeafb277efb76d62694cf31fcf9fcc4617224c471c5d0c55079cec3a97cc0e'
CLASS='FINITE_DOMAIN_CHANNEL_SELECTIVE_BOUNDARY_COUNTERFACTUAL_DIAGNOSTIC_ONLY'
CASES=v60.CASES
BRANCHES=['scalar','single1','single2','single3','cum2','cum3','cum4','cum8','all','all_plus0','all_minus0','all_plus1','all_minus1','scalar_actual','all_actual']

def sha(b):return hashlib.sha256(b).hexdigest()
def auth60(p):
    p=Path(p);z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v60/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==MAN60,'Unexpected v60 manifest'
        for l in m.decode().splitlines():
            h,n=l.split('  ',1);assert sha(read(n))==h,n
        print('V61 V60 AUTHENTICATED',len(m.splitlines()),flush=True)
        return pd.read_csv(io.BytesIO(read('robin_scan.csv')))
    finally:
        if z:z.close()

def basis(g,lam,k0):
    mu,V=eigh_tridiagonal(-g.rad.diagonal()+1+16/g.R**2,-g.rad.diagonal(1))
    V[:,0]*=np.sign(V[:,0].sum());assert mu[0]>lam
    # Stable expression for discrete decay, equivalent to acosh(1+h² gap/2).
    k=2*np.arcsinh(g.dz*np.sqrt(mu-lam)/2)/g.dz;k[0]=k0
    t=np.exp(-k.astype(ld)*ld(g.dz));return mu,V.astype(ld),k,t

def ghost(t,r):return (t+r)/(1+r*t)
def reflection(t,g):return (g-t)/(1-g*t)

def branch(name,t):
    n=len(t);g=np.full(n,t[0],dtype=ld)
    if name.startswith('single'):i=int(name[6:]);g[i]=t[i]
    elif name.startswith('cum'):i=int(name[3:]);g[:i]=t[:i]
    elif name.startswith('all'):
        g=t.copy()
        if name!='all':i=int(name[-1]);g[i]=ghost(t[i],ld('.1') if 'plus' in name else ld('-.1'))
    elif name!='scalar':raise ValueError(name)
    return g

class Multi(v57.Grid):
    def __init__(self,base,V,g,gscalar):
        super().__init__(base.R,base.z,base.dr,base.dz,base.q,'N')
        self.V=V;self.ghosts=g;self.gscalar=ld(gscalar);self.delta=g-self.gscalar
        use=np.flatnonzero(self.delta!=0);self.U=V[:,use];self.d=self.delta[use]
        # Weighted radial face map, symmetric by construction. Apply corrections only at outer face.
        corr=np.asarray((self.U*self.d)@self.U.T,float) if len(use) else np.zeros((len(self.R),len(self.R)))
        corr=(corr+corr.T)/2;idx=np.arange(len(self.R))*len(self.z)+len(self.z)-1
        face=sparse.coo_matrix((corr.ravel()/self.dz**2,(np.repeat(idx,len(idx)),np.tile(idx,len(idx)))),shape=(self.N,self.N)).tocsc();face.eliminate_zeros()
        diag=np.zeros(self.N);diag[idx]=float((self.gscalar-1)/ld(self.dz)**2)
        face=face+sparse.diags(diag,format='csc')
        self.L={p:(a+face).tocsc() for p,a in self.L.items()}
    def lap(self,r,par='even'):
        a=super().lap(r,par);w=self.wl[:,-1];x=r[:,-1]*w
        y=(self.gscalar-1)*x
        if len(self.d):y+=self.U@(self.d*(self.U.T@x))
        a[:,-1]+=y/(w*ld(self.dz)**2);return a

def split(g0,r0,l0,x0,e0,n0,g,r,l,x,e,n):
    if g.ip(x0,x)<0:x=-x
    ov=g.ip(x0,x);assert ov>.95
    a=g.V.T@(g.wl[:,-1]*x0[:,-1]);b=g.V.T@(g.wl[:,-1]*x[:,-1]);terms=(g.ghosts-g0.ghosts)*a*b/(ld(g.dz)**2*ov)
    direct=np.sum(terms,dtype=ld);mult=l-l0;pot=g.ip(x0,(r-r0)*(2-ld(1.5)*(r+r0))*x)/ov
    err=abs(e-e0-direct-mult-pot);bound=(ld(n)+ld(n0))/ov
    assert err<=bound+ld(2e-18),(err,bound)
    return dict(cross_direct=float(direct),cross_multiplier=float(mult),cross_potential=float(pot),cross_response=float(mult+pot),cross_error=float(err),cross_bound=float(bound),overlap=float(ov)),terms

def selftest():
    R=np.linspace(.2,6,12);z=(np.arange(20)+.5)*.2;b=v57.Grid(R,z,R[1]-R[0],.2,216);mu,V,k,t=basis(b,.8,.53)
    for r in [-1,-.1,0,.1,1]:assert np.max(abs(reflection(t,ghost(t,ld(r)))-r))<1e-14
    g=Multi(b,V,branch('all',t),t[0]);s=Multi(b,V,branch('scalar',t),t[0]);rng=np.random.default_rng(61);x=rng.normal(size=g.shape).astype(ld);y=rng.normal(size=g.shape).astype(ld)
    for p in ['even','odd']:
        assert np.linalg.norm(g.pack(g.lap(x,p))-g.L[p]@g.pack(x))<1e-10
        assert abs(g.ip(x,g.lap(y,p))-g.ip(g.lap(x,p),y))<1e-10
        for i in [0,1,5,11]:
            a=np.zeros(g.shape,dtype=ld);a[:,-1]=V[:,i]/g.wl[:,-1];diff=g.lap(a,p)-s.lap(a,p);expect=(t[i]-t[0])*a[:,-1]/ld(g.dz)**2;assert np.max(abs(diff[:,-1]-expect))<1e-10
    x=g.normalize(x);y=g.normalize(x+ld('.001')*y);rho=g.normalize(abs(x));l=ld('.8');e0=s.ip(x,v60.op(s,rho,l,x));e=g.ip(y,v60.op(g,rho,l,y));split(s,rho,l,x,e0,s.norm(v60.op(s,rho,l,x)-e0*x),g,rho,l,y,e,g.norm(v60.op(g,rho,l,y)-e*y))
    print('V61 SELF TEST PASS: channel reflection, weighted matrix/flux parity, self-adjointness, individual modes, cross-Green',flush=True)

def scan(parent,table,ref,q,case,names,tol,maxit,out,save):
    row=table[(table.Q==q)&(table.case==case)].iloc[0];rn,xn,R,z=parent.state(row);b=v57.grids(q,case);assert rn.shape==b.shape and np.allclose(R,b.R) and np.allclose(z,b.z)
    mu,V,k,t=basis(b,float(row.multiplier),float(row.kappa_discrete));g0=Multi(b,V,branch('scalar',t),t[0]);r0,h,status=v57.relax(g0,rn,tol,maxit);assert status=='TARGET_REACHED',(q,case,status)
    F0,l0=g0.force_raw(r0);x0,e0,n0=v60.odd(g0,r0,l0,xn)
    ref0=ref[(ref.Q==q)&(ref.case==case)&(ref.reflection_target==0)].iloc[0];err0=abs(float(e0)-ref0.lambda_equilibrated);assert err0<10*(n0+ref0.res_equilibrated)+1e-18,('v60 replay',q,case,err0)
    rows=[];hist=[dict(Q=q,case=case,branch='scalar',matching_iteration=0,**v) for v in h];channels=[]
    for name in names:
        actual=name.endswith('_actual'); maps=branch(name.replace('_actual',''),t);g=Multi(b,V,maps,t[0]);iterations=0
        if name=='scalar':r,F,l,x,e,n,xf,ef,nf=r0,F0,l0,x0,e0,n0,x0,e0,n0
        else:
            r,h,status=v57.relax(g,r0,tol,maxit);hist.extend(dict(Q=q,case=case,branch=name,matching_iteration=0,**v) for v in h);assert status=='TARGET_REACHED',(q,case,name,status)
            F,l=g.force_raw(r)
            if actual:
                for iterations in range(1,9):
                    ka=2*np.arcsinh(g.dz*np.sqrt(mu-float(l))/2)/g.dz;ta=np.exp(-ka.astype(ld)*ld(g.dz));new=branch(name.replace('_actual',''),ta)
                    if np.max(abs(new-g.ghosts))<ld('2e-15'):break
                    g=Multi(b,V,new,t[0]);r,h,status=v57.relax(g,r,tol,maxit);hist.extend(dict(Q=q,case=case,branch=name,matching_iteration=iterations,**v) for v in h);assert status=='TARGET_REACHED',(q,case,name,status);F,l=g.force_raw(r)
                else:raise RuntimeError(('matching not converged',q,case,name))
            x,e,n=v60.odd(g,r,l,x0);xf,ef,nf=v60.odd(g,r0,l0,x0)
        s,terms=split(g0,r0,l0,x0,e0,n0,g,r,l,x,e,n);d=float(e-e0);f=float(ef-e0);a=float(e-ef)
        ka=2*np.arcsinh(g.dz*np.sqrt(mu-float(l))/2)/g.dz;ta=np.exp(-ka.astype(ld)*ld(g.dz));ra=reflection(ta,g.ghosts);rr=reflection(t,g.ghosts)
        # Fit incoming face amplitudes using reference-consistent actual reflections, fixed window 1–5.
        radial=np.sqrt(4*ld(np.pi)*g.R.astype(ld)*ld(g.dr)/q);dist=g.z[-1]+g.dz/2-g.z;take=(dist>=1)&(dist<=5);p=V.T@(radial[:,None]*r[:,take]);
        for i in range(len(t)):
            # Avoid overflow in high channels and ill-conditioned tiny-amplitude fits; report first eight only.
            ai=np.nan
            if i<8:
                bb=np.exp(ka[i]*dist[take])+float(ra[i])*np.exp(-ka[i]*dist[take]);ai=float(np.dot(bb,p[i])/np.dot(bb,bb))
            channels.append(dict(Q=q,case=case,branch=name,channel=i,mu=float(mu[i]),kappa_reference=float(k[i]),kappa_actual=float(ka[i]),ghost=float(g.ghosts[i]),reflection_reference=float(rr[i]),reflection_actual=float(ra[i]),tail_amplitude=ai,cross_direct_channel=float(terms[i])))
        rows.append(dict(Q=q,case=case,branch=name,matching_iterations=iterations,L=float(g.z[-1]+g.dz/2),dz=g.dz,lambda_equilibrated=float(e),res_equilibrated=n,sign_resolved=abs(e)>10*n,lambda_frozen=float(ef),res_frozen=nf,lambda_scalar=float(e0),res_scalar=n0,v60_replay_error=err0,total_shift=d,frozen_shift=f,equilibrium_shift=a,shift_resolved=abs(d)>10*(n+n0),frozen_resolved=abs(f)>10*(nf+n0),response_resolved=abs(a)>10*(n+nf),response_over_frozen=a/f if abs(f)>10*(nf+n0) and abs(a)>10*(n+nf) else np.nan,force=g.norm(F),charge_error=float(abs(g.ip(r,r)-1)),field_distance=g.norm(r-r0),multiplier=float(l),reference_reflection_max=float(np.max(abs(rr))),actual_reflection_max=float(np.max(abs(ra))),**s))
        print(f'Q{q} {case} {name}: lambda={e:.8e} frozen={f:.5e} response={a:.5e} residual={n:.2e} F={g.norm(F):.2e}',flush=True)
        if save and name in ('scalar','all','all_actual'):
            pth=out/'checkpoints';pth.mkdir(exist_ok=True);np.savez_compressed(pth/f'Q{q}_{case}_{name}.npz',rho=r,odd_mode=x,R=g.R,z=g.z,ghosts=g.ghosts,radial_basis=V)
    return rows,hist,channels

def compare(df):
    rows=[]
    for (q,c),d in df.groupby(['Q','case']):
        d=d.set_index('branch');z=d.loc['scalar'];
        def add(kind,terms):
            if not all(n in d.index for n,w in terms):return
            row=dict(Q=q,case=c,comparison=kind)
            for col in ('lambda_equilibrated','lambda_frozen','equilibrium_shift','cross_direct','cross_response'):
                row[col]=sum(w*d.loc[n,col] for n,w in terms)
            row['spectral_residual_indicator']=sum(abs(w)*d.loc[n,'res_equilibrated'] for n,w in terms);row['resolved']=abs(row['lambda_equilibrated'])>10*row['spectral_residual_indicator'];rows.append(row)
        add('interaction_1_2_3',[('cum4',1),('single1',-1),('single2',-1),('single3',-1),('scalar',2)])
        for a,b in [('scalar','cum2'),('cum2','cum3'),('cum3','cum4'),('cum4','cum8'),('cum8','all'),('scalar','all')]:add(a+'_to_'+b,[(b,1),(a,-1)])
        for a,b in [('scalar','scalar_actual'),('all','all_actual'),('scalar_actual','all_actual')]:add(a+'_to_'+b,[(b,1),(a,-1)])
        for i in (0,1):
            add(f'all_channel{i}_odd',[(f'all_plus{i}',.5),(f'all_minus{i}',-.5)])
            add(f'all_channel{i}_even',[(f'all_plus{i}',.5),(f'all_minus{i}',.5),('all',-1)])
    return pd.DataFrame(rows)

def scaling(df,ch):
    a=ch[ch.channel==0][['Q','case','branch','tail_amplitude','kappa_actual']];c=ch[ch.channel==1][['Q','case','branch','kappa_actual']].rename(columns={'kappa_actual':'kappa1'});d=df.merge(a,on=['Q','case','branch']).merge(c,on=['Q','case','branch']);rows=[]
    for (q,name),v0 in d[d.case!='axial2'].groupby(['Q','branch']):
        for col,flag in [('lambda_equilibrated','sign_resolved'),('total_shift','shift_resolved')]:
            v=v0[v0[flag] & (v0.tail_amplitude>0)].sort_values('L');n=len(v)
            if n<2:continue
            x=np.log(v.tail_amplitude.to_numpy());y=np.log(abs(v[col].to_numpy()));p,c0=np.polyfit(x,y,1)
            rows.append(dict(Q=q,branch=name,observable=col,n_resolved=n,exponent=float(p),log_prefactor=float(c0),log_rms=float(np.sqrt(np.mean((y-p*x-c0)**2))),L_min=float(v.L.min()),L_max=float(v.L.max()),sign_constant=bool(len(set(np.sign(v[col])))==1),channel1_predicted_exponent=float(np.mean(2*v.kappa1/v.kappa_actual))))
    return pd.DataFrame(rows,columns=['Q','branch','observable','n_resolved','exponent','log_prefactor','log_rms','L_min','L_max','sign_constant','channel1_predicted_exponent'])

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent',default='population_geometry_v58');p.add_argument('--parent-v59',default='population_geometry_v59');p.add_argument('--parent-v60',default='population_geometry_v60');p.add_argument('--out-dir',default='population_geometry_v61');p.add_argument('--q',type=int,nargs='+',choices=[216,1269],default=[1269,216]);p.add_argument('--cases',nargs='+',choices=CASES,default=CASES);p.add_argument('--branches',nargs='+',choices=BRANCHES,default=BRANCHES);p.add_argument('--tol',type=float,default=2e-16);p.add_argument('--max-newton',type=int,default=15);p.add_argument('--save-checkpoints',action='store_true');p.add_argument('--self-test',action='store_true');a=p.parse_args();selftest()
    if a.self_test:return
    assert np.finfo(ld).nmant>np.finfo(float).nmant,'Extended precision unavailable';names=list(dict.fromkeys(['scalar']+a.branches));out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir()),'Use fresh output directory';out.mkdir(parents=True,exist_ok=True)
    parent=v59.Parent(a.parent);parent.authenticate();v60.authenticate59(a.parent_v59);ref=auth60(a.parent_v60);table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')));rows=[];hist=[];channels=[]
    for q in a.q:
        for case in a.cases:
            r,h,c=scan(parent,table,ref,q,case,names,a.tol,a.max_newton,out,a.save_checkpoints);rows+=r;hist+=h;channels+=c
            for name,data in [('channel_scan',rows),('relaxation',hist),('radial_channels',channels)]:pd.DataFrame(data).to_csv(out/(name+'.csv'),index=False)
    df=pd.DataFrame(rows);cmp=compare(df);cmp.to_csv(out/'branch_contrasts.csv',index=False);sc=scaling(df,pd.DataFrame(channels));sc.to_csv(out/'residual_scaling.csv',index=False)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    fig,ax=plt.subplots(len(a.q),1,figsize=(12,4*len(a.q)),squeeze=False,layout='constrained')
    for i,q in enumerate(a.q):
        for case,d in df[df.Q==q].groupby('case'):
            v=d.set_index('branch').reindex(names);ax[i,0].plot(names,v.lambda_equilibrated,'o-',label=case)
        ax[i,0].set_yscale('symlog',linthresh=1e-16);ax[i,0].set_ylabel('Odd Ritz value');ax[i,0].set_title(f'Q{q} channel cancellation');ax[i,0].legend();ax[i,0].tick_params(axis='x',rotation=35);ax[i,0].grid(alpha=.25)
    fig.savefig(out/'channel_cancellation.png',dpi=150);plt.close(fig)
    limits=['Fixed linear vacuum boundary map calibrated to v58 multiplier except *_actual branches, which iterate the multiplier to match. Frozen spectra hold the final map fixed; odd perturbations preserve charge multiplier to first order by parity. Neither map is an exact nonlinear transparent boundary.','All radial channels means all discrete eigenvectors on finite radial grid, not continuum. Odd mode is seeded local Ritz branch; residual indicators are not equilibrium-error bounds.','Frozen sequential shifts and cross-Green decomposition are distinct. Branch interaction measures nonadditivity, not unique causal attribution of nonlinear terms.','Mixed precision: longdouble field/flux, float64 radial eigenbasis and sparse solves. Very small shifts may be unresolved.','Optional checkpoints are server-only. No radial refinement or continuum certification.']
    rep=dict(classification=CLASS,arguments=vars(a),parent_v58=v59.PARENT,parent_v59=v60.MAN59,parent_v60=MAN60,rows=len(df),channel_rows=len(channels),contrast_rows=len(cmp),max_cross_error=float(df.cross_error.max()),max_force=float(df.force.max()),environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,longdouble_mantissa=int(np.finfo(ld).nmant)),limitations=limits)
    (out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n');(out/'scientific_summary.json').write_text(json.dumps(dict(rep,scan=v60.records(df),contrasts=v60.records(cmp),scaling=v60.records(sc)),indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# V61 results\n\n'+df[['Q','case','branch','lambda_equilibrated','res_equilibrated','frozen_shift','equilibrium_shift','cross_error']].to_string(index=False)+'\n\n## Contrasts\n'+cmp.to_string(index=False)+'\n\n## Residual scaling (two points are only a pairwise slope)\n'+sc.to_string(index=False)+'\n\n## Limitations\n'+'\n'.join('- '+s for s in limits)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V61 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
