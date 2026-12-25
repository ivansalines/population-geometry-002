#!/usr/bin/env python3
"""Frozen-trace axial refinement, common-source conditioning and optimized dark probes."""
import argparse, io, json, hashlib, platform, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
import inspect_population_geometry_v70 as v70
v68,v67,v66=v70.v68,v70.v67,v70.v66
norm=np.linalg.norm
ROOT=Path(__file__).resolve().parents[1]
MAN70='d4e3c1975df9cf9286471a9751360b09c9fe8159f9ac1cabc2e0a28ebe32de7c'
CLASS='FINITE_RADIAL_FROZEN_TRACE_AXIAL_TRANSPORT_CONDITIONING_DIAGNOSTIC_ONLY'
def sha(x):return hashlib.sha256(x).hexdigest()
def auth70(path):
    p=Path(path); z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v70/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt')
        if sha(m)!=MAN70:raise RuntimeError('v70 manifest mismatch')
        for l in m.decode().splitlines():
            h,n=l.split('  ',1)
            if sha(read(n))!=h:raise RuntimeError('v70 hash mismatch '+n)
        f=pd.read_csv(io.BytesIO(read('fold_jets.csv')))
        missing=set(['Q','case','shell_length','fold_p','radius_v66','dz','multiplier'])-set(f.columns)
        if missing:raise RuntimeError('v70 schema missing '+str(missing))
        print('V71 V70 AUTHENTICATED',len(m.splitlines()),flush=True)
        return f
    finally:
        if z:z.close()

# New fold locations are not forced to agree with archived folds.
def locate_free(P):
    z=np.r_[np.zeros(P.n),0.];t=np.r_[P.l,1.];t/=norm(t);ds=.055;bracket=None
    for k in range(120):
        zn,info=P.arc(z,t,ds)
        if info['status']!='CONVERGED':
            ds*=.5
            if ds<2e-5:raise RuntimeError('fold arc failed')
            continue
        tn=P.tangent(zn,t)
        if t[-1]>0>tn[-1]:bracket=(z,t,zn,tn);break
        z,t=zn,tn
        if info['newton_iterations']<=4:ds=min(.055,ds*1.25)
    if bracket is None:raise RuntimeError('no fold bracket')
    l,tl,r,tr=bracket
    for k in range(40):
        d=r-l;dist=norm(d)
        if dist<2e-10:break
        m,info=P.arc(l,d/dist,dist*.5)
        if info['status']!='CONVERGED':raise RuntimeError('fold refinement failed')
        tm=P.tangent(m,tl)
        if tm[-1]>0:l,tl=m,tm
        else:r,tr=m,tm
    z,t=(l,tl) if abs(tl[-1])<abs(tr[-1]) else (r,tr)
    md,phi=P.mode(z[:-1]);
    if phi is None or abs(md['generalized_gap'])>1e-7 or abs(t[-1])>1e-7:raise RuntimeError('unresolved simple fold')
    return z[:-1],float(z[-1]),phi,md,dict(fold_p=float(z[-1]),fold_residual=float(norm(P.F(z[:-1],z[-1]))),bracket_width=float(norm(r-l)),dp_darc=float(t[-1]),**md)

def prepare(P,R,meta,ref=None):
    y,p,phi,md,fold=locate_free(P)
    if ref is not None and abs(p-ref)>2e-8:raise RuntimeError('archived fold mismatch')
    j=v70.jets(P,y,p,phi,md); B,F=v70.bank(P,R);C=np.stack([e@B for e in j['ell']]); G=F.T@F
    # Keep only small Gram and B; F is no longer needed.
    return dict(P=P,jet=j,B=B,C=C,G=G,a=md['square_root_factor'],meta=meta,fold=dict(**fold,parent_fold_p=ref,fold_replay_error=abs(p-ref) if ref is not None else None,physical_trace_peak=float(np.max(abs(P.x/P.w[:,0]))),critical_trace_peak=float(p*P.R*np.max(abs(P.x/P.w[:,0]))),gap_z_slope=j['g'][1],jet_residual=max(r['eigen_jet_residual'] for r in j['rows'])))

def whiten(G,rtol=1e-12):
    # Physical weighted force norm on the reference grid: c^T G c.
    d,V=np.linalg.eigh(G);ix=d>rtol*d[-1]
    if not ix.any():raise RuntimeError('empty force bank')
    return V[:,ix]/np.sqrt(d[ix])[None,:],d

def rows_unit(C):
    return C/np.maximum(norm(C,axis=1)[:,None],1e-300)

def space(C,rtol):
    if not len(C):return np.eye(C.shape[1]),np.array([]),0
    _,s,V=np.linalg.svd(C,full_matrices=True);r=int(np.sum(s>rtol*s[0]));return V[r:].T,s,r

def choose(C,obj,rtol):
    N,s,r=space(C,rtol)
    if not N.shape[1]:return None,s,r,0.
    u=N@(N.T@obj);a=norm(u)
    if a<1e-13*max(norm(obj),1e-300):return None,s,r,float(a)
    return u/a,s,r,float(a)

def scan(items,deltas):
    out={n:[] for n in ('folds','conditioning','subspace_transport','source_design','source_coefficients','source_transport','responses','scaling_fits')}
    W,d=whiten(items[0]['G']); Cs=[it['C']@W for it in items]; U=[rows_unit(C) for C in Cs]
    # Only first two grids enter design. Third is exclusively held out.
    meta0=items[0]['meta'];n=W.shape[1];group={k:meta0[k] for k in ('Q','experiment','group')}
    for i,it in enumerate(items):
        out['folds'].append(dict(**it['meta'],**it['fold'],force_rank=n,reference_gram_condition=float(d[-1]/d[d>1e-12*d[-1]][0])))
    for k in range(1,5):
        for label,C in [('h',U[0][:k]),('h2',U[1][:k]),('train_joint',np.vstack([u[:k] for u in U[:2]])),('all_diagnostic',np.vstack([u[:k] for u in U]))]:
            for tol in (1e-5,1e-7,1e-9,1e-11):
                _,s,r=space(C,tol)
                for j,sv in enumerate(s):out['conditioning'].append(dict(**group,conditions=k,matrix=label,rtol=tol,index=j,singular_value=sv,relative_singular=sv/s[0],rank=r,nullity=n-r,retained_condition=s[0]/s[r-1] if r else None))
        for i,j in [(0,1),(1,2),(0,2)]:
            if j>=len(items):continue
            # Compare row spaces, invariant to individual row sign/scale; singular values of projector difference.
            N1,_,r1=space(U[i][:k],1e-9);N2,_,r2=space(U[j][:k],1e-9)
            A=np.eye(n)-N1@N1.T;B=np.eye(n)-N2@N2.T
            out['subspace_transport'].append(dict(**group,conditions=k,from_grid=items[i]['meta']['grid'],to_grid=items[j]['meta']['grid'],projector_distance=norm(A-B,2),projector_frobenius=norm(A-B),rank_from=r1,rank_to=r2))
    # Optimize leading numerator in reference physical forcing metric, not relative to the pole or using holdout.
    anchor=np.cos(np.arange(n)*1.13+.3)
    specs=[('reference_anchor_k4',4,U[0][:4],anchor,1e-9),('reference_opt_k4',4,U[0][:4],Cs[0][4],1e-9),('joint_opt_k3',3,np.vstack([u[:3] for u in U[:2]]),Cs[0][3],1e-9)]
    for tol in (1e-5,1e-7,1e-9,1e-11):specs.append((f'joint_opt_k4_tol{tol:.0e}',4,np.vstack([u[:4] for u in U[:2]]),Cs[0][4],tol))
    # Richardson candidate is an explicit hypothesis, not a guarantee of second-order convergence.
    if meta0['experiment']=='frozen_trace':
        U1=U[1].copy();U1*=np.where(np.sum(U[0]*U1,axis=1)>=0,1.,-1.)[:,None]
        specs.append(('richardson_opt_k4',4,rows_unit((4*U1[:4]-U[0][:4])/3),Cs[0][4],1e-9))
    sources={}
    for name,k,C,obj,tol in specs:
        a,s,r,att=choose(C,obj,tol)
        out['source_design'].append(dict(**group,source=name,conditions=k,rtol=tol,rank=r,nullity=n-r,objective_projected_norm=att,status='AVAILABLE' if a is not None else 'EXHAUSTED',constraint_residual=norm(C@a) if a is not None else None))
        if a is None:continue
        c=W@a;sources[name]=(k,c)
        for i,val in enumerate(c):out['source_coefficients'].append(dict(**group,source=name,index=i,coefficient=val))
    for it in items:
        P,j,B,C,G,meta=map(it.get,['P','jet','B','C','G','meta']);bs={}
        for name,(k,c) in sources.items():
            b=B@c;bn=norm(b);f=np.sqrt(max(0,c@G@c));cp=C@c
            if bn==0 or f==0:raise RuntimeError('zero transported force')
            bs[name]=(k,b,bn,f,cp)
            out['source_transport'].append(dict(**meta,source=name,conditions=k,force_norm=f,preconditioned_norm=bn,**{f'ell{i}_coupling':v for i,v in enumerate(cp)},cancelled_max=max(abs(cp[:k]),default=0.),leading_per_force=cp[k]/f,leading_per_unit_rhs=cp[k]/bn))
        for dt in deltas:
            for branch in (-1,1):
                z=branch*it['a']*np.sqrt(dt);y,p,md,phi,ell,proj,e=v70.local_state(P,j,z);g=md['generalized_gap'];delta=j['p'][0]-p
                if delta<=0 or abs(g)<1e-9:raise RuntimeError('invalid local fold state')
                J=P.J(y);A=lambda x:J(x)+(1-g)*proj(x)
                # Heuristic absolute coupling floor for unit preconditioned RHS, inherited from v70.
                floor=max(5e-12,10*norm(J(phi)-g*phi),10*abs(j['g'][0]))*max(norm(ell),1.)
                for name,(k,b,bn,f,cp) in bs.items():
                    coupling=float(ell@b);pole=coupling/g;resolved=abs(coupling)>floor*bn
                    reg=v70.solve(P,A,b-proj(b));reg-=proj(reg)
                    direct_error=None
                    if dt==min(deltas) and name in ('reference_opt_k4','joint_opt_k4_tol1e-09'):
                        direct=v70.solve(P,J,b);direct_error=norm(direct-(phi*pole+reg))/max(norm(direct),1e-300)
                    out['responses'].append(dict(**meta,source=name,conditions=k,branch=branch,delta_target=dt,delta_p=delta,z=z,gap=g,field_residual=e,coupling=coupling,coupling_floor=floor*bn,resolved=resolved,leading_resolved=bool(abs(cp[k]*z**k)>floor*bn),leading_dominates=bool(abs(cp[k]*z**k)>10*abs(v70.poly_eval(cp[:k],z))),pole_per_force=abs(pole)/f,pole_per_unit_rhs=abs(pole)/bn,signed_pole_per_force=pole/f,regular_per_force=norm(reg)/f,full_per_force=norm(phi*pole+reg)/f,leading_pole_per_force=cp[k]/j['g'][1]*z**(k-1)/f,lower_leakage_per_force=float(v70.poly_eval(cp[:k],z)/g/f),direct_reconstruction_error=direct_error))
    if out['responses']:
        df=pd.DataFrame(out['responses'])
        for keys,g in df.groupby(['grid','source','branch']):
            h=g[g.resolved & (g.pole_per_force>0)].sort_values('delta_p');m=len(h)
            out['scaling_fits'].append(dict(**group,grid=keys[0],source=keys[1],branch=keys[2],conditions=int(g.conditions.iloc[0]),resolved_points=m,measured_exponent=float(np.polyfit(np.log(h.delta_p),np.log(h.pole_per_force),1)[0]) if m>=3 else None,expected_exponent=(int(g.conditions.iloc[0])-1)/2,smallest_resolved_delta=float(h.delta_p.min()) if m else None))
    return out

def make_problem(V,gaps,w,h,length,trace,R,translation):
    t=np.exp(-2*np.arcsinh(h*np.sqrt(gaps)/2));sh=v66.Shell(V,t,w,h,length)
    return v67.Problem(sh,np.asarray(trace*w,float),R,np.asarray(translation*w,float))

def selftest():
    # Independent linear-algebra optimum and rank sensitivity check.
    G=np.diag(np.arange(1.,19.));W,_=whiten(G);C=np.eye(18)[:4];obj=np.arange(18.)
    a,s,r,att=choose(C,obj,1e-9);assert r==4 and norm(C@a)<1e-13 and abs(obj@a-att)<1e-12 and abs((W@a)@G@(W@a)-1)<1e-12
    # Six radial channels retain a nontrivial physical bank. Same physical trace at all h.
    R=np.linspace(1.,4.,6);gaps,V=np.linalg.eigh(np.diag([.10,.15,.25,.4,.6,.8])+np.diag([-0.025]*5,1)+np.diag([-0.025]*5,-1));trace=np.array([.1,.035,.02,.012,.008,.004]);items=[]
    for i,h in enumerate((.4,.2,.1)):
        w=np.sqrt(h)*np.ones(6);P=make_problem(V,gaps,w,h,12.,trace,2.,trace)
        items.append(prepare(P,R,dict(Q=0,experiment='frozen_trace',group='synthetic',grid=['h','h2','h4'][i],dz=h,shell_length=P.sh.length)))
    out=scan(items,[1e-2,1e-3,1e-4]);assert len(out['responses'])==144
    errs=[r['direct_reconstruction_error'] for r in out['responses'] if r['direct_reconstruction_error'] is not None]
    assert errs and max(errs)<1e-6
    print('V71 SELF TEST PASS',json.dumps(dict(folds=[it['fold']['fold_p'] for it in items],force_rank=out['folds'][0]['force_rank'],responses=len(out['responses']),max_direct_reconstruction=max(errs),max_jet_residual=max(it['fold']['jet_residual'] for it in items))),flush=True)
    return out

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--parent',default='population_geometry_v58');ap.add_argument('--parent-v70',default='population_geometry_v70');ap.add_argument('--out-dir',default='population_geometry_v71');ap.add_argument('--q',nargs='+',type=int,choices=[216,1269],default=[216,1269]);ap.add_argument('--cases',nargs='+',choices=v66.CASES,default=['close90','base']);ap.add_argument('--shell-length',type=float,default=40.);ap.add_argument('--deltas',nargs='+',type=float,default=[1e-2,3e-3,1e-3,3e-4,1e-4,3e-5,1e-5,1e-6]);ap.add_argument('--self-test',action='store_true');ap.add_argument('--synthetic-output');a=ap.parse_args()
    result=selftest()
    if a.synthetic_output:
        o=Path(a.synthetic_output);o.mkdir(parents=True,exist_ok=True)
        for n,r in result.items():pd.DataFrame(r).to_csv(o/(n+'.csv'),index=False)
    if a.self_test:return
    if len(set(a.cases))!=len(a.cases) or len(set(a.q))!=len(a.q):raise ValueError('duplicate cases or Q')
    if not all(1e-6<=d<=.01 for d in a.deltas):raise ValueError('deltas outside tested range')
    f70=auth70(a.parent_v70);parent=v66.v65.v59.Parent(a.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')))
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True);data={}
    def seed(q,case):
        row,b,r,x=v66.v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete))
        # Select exact realized length, following Shell rounding.
        actual=max(8,int(np.ceil(a.shell_length/b.dz)))*b.dz
        fr=f70[(f70.Q==q)&(f70.case==case)&np.isclose(f70.shell_length,actual,atol=1e-8,rtol=0)]
        if len(fr)!=1:raise RuntimeError('missing or ambiguous archived v70 fold for '+str((q,case,actual)))
        return b,np.asarray(r[:,-1],float),np.asarray(x[:,-1],float),np.asarray(V,float),np.asarray(mu-lam,float),lam,fr.iloc[0]
    def build(q,case,experiment,grid,h,seeddata,reference=None):
        b,tr,d,V,gaps,lam,fr=seeddata;w=b.w[:,0]*np.sqrt(h/b.dz);P=make_problem(V,gaps,w,h,float(fr.shell_length)-h*1e-8,tr,float(fr.radius_v66),d)
        return prepare(P,b.R,dict(Q=q,experiment=experiment,group=case,grid=grid,dz=h,shell_length=P.sh.length,L=float(b.z[-1]+b.dz/2),multiplier=lam,radius_scale=float(fr.radius_v66)),reference)
    def save(result):
        for n,r in result.items():data.setdefault(n,[]).extend(r);pd.DataFrame(data[n]).to_csv(out/(n+'.csv'),index=False)
    for q in a.q:
        for case in a.cases:
            sd=seed(q,case);h=sd[0].dz;items=[]
            for i,grid in enumerate(('h','h2','h4')):
                items.append(build(q,case,'frozen_trace',grid,h/2**i,sd,float(sd[-1].fold_p) if i==0 else None));print('V71 FOLD',q,case,grid,items[-1]['fold']['fold_p'],flush=True)
            save(scan(items,a.deltas));del items
            print('V71 GROUP COMPLETE',q,case,'frozen_trace',flush=True)
        if 'base' in a.cases:
            # Separate two-grid replay: independent archived trace + multiplier on axial2.
            # No holdout claim in this group; comparison with frozen h->h2 identifies combined changes.
            items=[]
            for case,grid in [('base','h'),('axial2','h2')]:
                sd=seed(q,case);items.append(build(q,'base','archived_equilibrium',grid,sd[0].dz,sd,float(sd[-1].fold_p)))
            save(scan(items,a.deltas));del items
    # Produce plots with unresolved points explicitly omitted.
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    df=pd.DataFrame(data['responses']); fig,axes=plt.subplots(len(a.q),2,figsize=(12,5*len(a.q)),squeeze=False,layout='constrained')
    for i,q in enumerate(a.q):
        for ax,grid in zip(axes[i],('h','h4')):
            h=df[(df.Q==q)&(df.experiment=='frozen_trace')&(df.group==a.cases[-1])&(df.grid==grid)&df.resolved]
            for name,g in h.groupby('source'):
                m=g.groupby('delta_target').pole_per_force.median();ax.loglog(m.index,m.values,'.-',label=name)
            ax.set(title=f'Q{q} {a.cases[-1]} {grid}',xlabel='Target distance from fold',ylabel='Resolved pole / weighted force norm');ax.grid(alpha=.2);ax.legend(fontsize=7)
    fig.savefig(out/'conditioning_transport.png',dpi=150);plt.close(fig)
    fits=pd.DataFrame(data['scaling_fits']);report=dict(classification=CLASS,arguments=vars(a),parent_v70=MAN70,rows={k:len(v) for k,v in data.items()},environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),limitations=['Only axial refinement, radial grid fixed. Frozen physical trace at last archived node; no interior recomputation.','h4 excluded from construction, but all_diagnostic SVD uses h4 only for reporting. Archived equilibrium experiment is two-grid only.','Force metric fixed on reference grid; actual force norms measured on each grid. No target reprojection.','Row-normalized constraints; numerical rank depends on tolerance and reference Gram whitening.','Resolution floor heuristic; no certification of fourth-order exponent or continuum limit.'])
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# V71 conditioning and transport\n\n'+json.dumps(report,indent=2)+'\n\n'+fits.groupby(['Q','experiment','grid','source']).measured_exponent.agg(['count','median','min','max']).to_string()+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes())
    (out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V71 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
