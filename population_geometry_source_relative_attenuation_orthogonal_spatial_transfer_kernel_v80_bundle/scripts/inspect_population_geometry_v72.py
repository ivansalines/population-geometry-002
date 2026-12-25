#!/usr/bin/env python3
"""Finite-shell axial discretization jets and signed critical-pole crossover."""
import argparse, io, json, hashlib, zipfile, platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
import inspect_population_geometry_v71 as v71
v70,v66=v71.v70,v71.v66
norm=np.linalg.norm
ROOT=Path(__file__).resolve().parents[1]
MAN71='8479d3eaa19c43e97526b1ec8e14d3e919efe4d0a0710aa098a219c3017348ef'
CLASS='FINITE_RADIAL_AXIAL_DISCRETIZATION_JET_SIGNED_CROSSOVER_DIAGNOSTIC_ONLY'
TARGETS=(.002,.0005,.000125,.00003125)
NAMES='folds whitener jet_entries jet_comparison block_spectrum holdout source_coefficients source_transport crossover_design crossover_response crossover_extrema crossover_fits'.split()
sha=lambda x:hashlib.sha256(x).hexdigest()

def auth71(path):
    p=Path(path); z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v71/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==MAN71,'v71 manifest mismatch'
        for l in m.decode().splitlines():
            h,n=l.split('  ',1);assert sha(read(n))==h,n
        f=pd.read_csv(io.BytesIO(read('folds.csv')));s=pd.read_csv(io.BytesIO(read('source_coefficients.csv')))
        assert set('Q experiment group grid dz shell_length fold_p radius_scale multiplier'.split())<=set(f)
        assert set('Q experiment group source index coefficient'.split())<=set(s)
        print('V72 V71 AUTHENTICATED',len(m.splitlines()),flush=True);return f,s
    finally:
        if z:z.close()

def small(it):return {k:it[k] for k in ('C','G','a','meta','fold')}
def project(C,tol=1e-9):
    N,_,_=v71.space(C,tol);return np.eye(C.shape[1])-N@N.T

def jets_in_h(E):
    return np.linalg.solve(np.vander([1.,.25,.0625],3,increasing=True),np.stack(E[:3]).reshape(3,-1)).reshape(3,*E[0].shape)

def matrices(items,W):
    raw=[]
    for it in items:
        C=(it['C']@W)*it['a']**np.arange(5)[:,None]
        # A reversal of the eigenvector also reverses its coordinate t.
        sign=1. if not raw or C[0]@raw[0][0]>=0 else -1.
        raw.append(C*sign**(np.arange(5)+1)[:,None])
    return raw

def matrix_audit(items,W,group,out):
    raw=matrices(items,W)
    for convention,Es in [('signed_t',raw),('unit_rows',[v71.rows_unit(C) for C in raw])]:
        E=[C[:4] for C in Es];J=jets_in_h(E)
        for i,j in enumerate(J):
            for k,row in enumerate(j):
                for col,val in enumerate(row):out['jet_entries'].append(dict(**group,convention=convention,h_order=2*i,dual_order=k,whitened_index=col,value=val))
        e2c=(E[0]-E[1])/.75;e2f=(E[1]-E[2])/.1875;e0c=(4*E[1]-E[0])/3;e0f=(4*E[2]-E[1])/3
        out['jet_comparison'].append(dict(**group,convention=convention,E0_norm=norm(J[0]),E2_norm=norm(J[1]),E4_norm=norm(J[2]),coarse_fine_E2_difference=norm(e2c-e2f),richardson_pair_difference=norm(e0c-e0f),projector_contraction=norm(project(E[0])-project(E[1]),2)/max(norm(project(E[1])-project(E[2]),2),1e-300),interpolation_residual=max(norm(sum(J[i]*x**i for i in range(3))-e) for x,e in zip([1.,.25,.0625],E))))
        for tol in (1e-5,1e-7,1e-9,1e-11):
            stack=np.empty((0,W.shape[1]));oldrank=0
            for i,M in enumerate(J):
                M=v71.rows_unit(M);P=project(stack,tol) if len(stack) else np.zeros((W.shape[1],W.shape[1]));s=np.linalg.svd(M@(np.eye(W.shape[1])-P),compute_uv=False);stack=np.vstack([stack,M]);_,ss,r=v71.space(stack,tol)
                for k,sv in enumerate(s):out['block_spectrum'].append(dict(**group,convention=convention,h_order=2*i,rtol=tol,index=k,singular_value=sv,stack_rank=r,rank_increment=r-oldrank,stack_condition=ss[0]/ss[r-1] if r else None))
                oldrank=r
        if len(E)==4:
            x=1/64.;truth=E[3]
            for name,pred in [('fine_constant',E[2]),('fine_linear',e0f+x*e2f),('three_grid_quadratic',sum(J[i]*x**i for i in range(3)))]:
                out['holdout'].append(dict(**group,convention=convention,method=name,relative_error=norm(pred-truth)/norm(truth),projector_error=norm(project(pred)-project(truth),2)))
    return raw

def design(items,W,raw,archived,group,out):
    U=[v71.rows_unit(C[:4]) for C in raw];J=jets_in_h(U);obj=raw[0][4];sources={}
    specs=[('reference',U[0]),('joint_two',np.vstack(U[:2])),('richardson_two',(4*U[1]-U[0])/3),('continuum_candidate_E0',J[0]),('jet_E0_E2',np.vstack([v71.rows_unit(x) for x in J[:2]])),('jet_E0_E2_E4',np.vstack([v71.rows_unit(x) for x in J]))]
    for name,C in specs:
        q,s,r,att=v71.choose(v71.rows_unit(C),obj,1e-9)
        if q is not None:sources[name]=W@q
    if archived is not None:sources['archived_joint']=archived
    return sources

def transport(it,sources,out):
    for name,c in sources.items():
        cp=it['C']@c;f=np.sqrt(c@it['G']@c)
        out['source_transport'].append(dict(**it['meta'],source=name,force_norm=f,**{f'ell{k}_coupling':v for k,v in enumerate(cp)},cancelled_max=max(abs(cp[:4])),leading_per_force=cp[4]/f))

def crossover(it,W,sources,group,out):
    P,j,B,C,G=map(it.get,['P','jet','B','C','G']);a=it['a'];g1=j['g'][1]*a
    D=C@W*a**np.arange(5)[:,None];U=v71.rows_unit(D)
    q,_,_,_=v71.choose(U[:4],D[4],1e-9);v,_,_,_=v71.choose(U[1:5],D[0],1e-9)
    if q is None or v is None:raise RuntimeError('local intervention exhausted')
    cbase=W@q;cb=W@v;db=D@v;b4=(D@q)[4]/g1
    if abs(db[0])<1e-14 or abs(b4)<1e-14:raise RuntimeError('degenerate injection')
    allsrc={name:(c,'transport',0.,None) for name,c in sources.items()};allsrc['local_k4']=(cbase,'local',0.,None)
    for i,dt in enumerate(TARGETS):
        for sign in (-1,1):
            A=sign*3*b4*dt**2;c=cbase+(A*g1/db[0])*cb
            allsrc[f'inject_{i}_{"same" if sign>0 else "opposite"}']=(c,'controlled',A,dt)
    ds=sorted(set([.01,.003,.001,.0003,.0001,.00003,.00001,.000001]+[round(d*f,13) for d in TARGETS for f in (.5,.75,1,1.25,1.5,1.7320508075688772,2,2.5)]),reverse=True)
    packed={}
    for name,(c,kind,requested,dt) in allsrc.items():
        b=B@c;f=np.sqrt(c@G@c);cp=C@c*a**np.arange(5);A=cp[0]/g1/f;B4=cp[4]/g1/f;same=A*B4>0;pred=np.sqrt(abs(A/B4)/(3 if same else 1)) if B4 and A else None
        packed[name]=(b,f,cp,A,B4,kind,dt,pred,same)
        out['crossover_design'].append(dict(**group,source=name,kind=kind,requested_A_unscaled=requested,requested_min_delta=dt,force_norm=f,A=A,B4=B4,same_sign=same,predicted_extremum_delta=pred,**{f't{k}_coupling':x/f for k,x in enumerate(cp)}))
        for k,x in enumerate(c):out['source_coefficients'].append(dict(**group,source=name,index=k,coefficient=x))
    rows=[]
    for dt in ds:
        for branch in (-1,1):
            t=branch*np.sqrt(dt);z=a*t;y,p,md,phi,ell,proj,e=v70.local_state(P,j,z);g=md['generalized_gap'];delta=j['p'][0]-p
            if delta<=0 or abs(g)<1e-9:raise RuntimeError('invalid crossover state')
            floor=max(5e-12,10*norm(P.J(y)(phi)-g*phi),10*abs(j['g'][0]))*max(norm(ell),1.)
            for name,(b,f,cp,A,B4,kind,_,pred,same) in packed.items():
                c=float(ell@b);v=c/g/f;floorv=floor*norm(b)/abs(g)/f
                rows.append(dict(**group,source=name,kind=kind,branch=branch,delta_target=dt,delta_p=delta,t=t,gap=g,field_residual=e,signed_pole=v,pole=abs(v),resolution_floor=floorv,resolved=abs(c)>floor*norm(b),two_term=A/t+B4*t**3,five_term=float(v70.poly_eval(cp,t)/g/f),lower_terms=float(v70.poly_eval(cp[:4],t)/g/f),quartic_term=float(cp[4]*t**4/g/f)))
    out['crossover_response'].extend(rows);ext=[]
    for (name,branch),d in pd.DataFrame(rows).groupby(['source','branch']):
        d=d.sort_values('delta_p');b,f,cp,A,B4,kind,dt,pred,same=packed[name];ix=int(np.argmin(d.pole.to_numpy()));row=d.iloc[ix];interior=0<ix<len(d)-1;root=None
        h=d[d.resolved];xs=h.delta_p.to_numpy();vs=h.signed_pole.to_numpy();roots=[]
        for k in range(len(xs)-1):
            if vs[k]*vs[k+1]<0:roots.append(np.exp(np.log(xs[k])-vs[k]*(np.log(xs[k+1])-np.log(xs[k]))/(vs[k+1]-vs[k])))
        if roots:root=min(roots,key=lambda x:abs(np.log(x/pred))) if pred else roots[0]
        ext.append(dict(**group,source=name,kind=kind,branch=branch,A=A,B4=B4,predicted_delta=pred,same_sign=same,sampled_min_delta=row.delta_p,sampled_min_pole=row.pole,min_resolved=bool(row.resolved),min_interior=interior,bracketed_root_delta=root,root_brackets=len(roots),min_ratio=row.delta_p/pred if pred else None,root_ratio=root/pred if root is not None and pred else None))
    out['crossover_extrema'].extend(ext);d=pd.DataFrame(ext)
    for branch in (-1,1):
        h=d[(d.branch==branch)&(d.kind=='controlled')&d.same_sign&d.min_resolved&d.min_interior];n=len(h)
        out['crossover_fits'].append(dict(**group,branch=branch,usable_minima=n,expected_exponent=.5,measured_exponent=float(np.polyfit(np.log(abs(h.A/h.B4)),np.log(h.sampled_min_delta),1)[0]) if n>=3 else None))

def run_group(build,group,out,archived=None,holdout=False):
    items=[]
    for i in range(3):
        it=build(i);items.append(small(it));out['folds'].append(dict(**it['meta'],**it['fold']));print('V72 FOLD',group,i,it['fold']['fold_p'],flush=True)
        if i<2:del it
    W,_=v71.whiten(items[0]['G']);out['whitener'].extend(dict(**group,physical_index=i,whitened_index=k,value=float(W[i,k])) for i in range(W.shape[0]) for k in range(W.shape[1]));raw=matrix_audit(items,W,group,out);sources=design(items,W,raw,archived,group,out)
    for item in items:transport(item,sources,out)
    crossover(it,W,sources,group,out);del it
    if holdout:
        it=build(3);items.append(small(it));out['folds'].append(dict(**it['meta'],**it['fold']));del it
        tmp={n:[] for n in NAMES};matrix_audit(items,W,group,tmp);out['holdout'].extend(tmp['holdout']);transport(items[3],sources,out)
    print('V72 GROUP COMPLETE',group,flush=True)

def selftest():
    rng=np.random.default_rng(42);J=rng.normal(size=(3,4,18));Es=[sum(J[i]*x**i for i in range(3)) for x in (1.,.25,.0625)];err=norm(jets_in_h(Es)-J);assert err<1e-12
    R=np.linspace(1.,4.,6);gaps,V=np.linalg.eigh(np.diag([.10,.15,.25,.4,.6,.8])+np.diag([-0.025]*5,1)+np.diag([-0.025]*5,-1));trace=np.array([.1,.035,.02,.012,.008,.004]);group=dict(Q=0,group='synthetic',experiment='frozen_trace')
    def build(i):
        h=.4/2**i;P=v71.make_problem(V,gaps,np.sqrt(h)*np.ones(6),h,12.,trace,2.,trace);return v71.prepare(P,R,dict(**group,grid=['h','h2','h4','h8'][i],dz=h,shell_length=P.sh.length))
    out={n:[] for n in NAMES};run_group(build,group,out,holdout=True)
    d=pd.DataFrame(out['crossover_design']);h=d[d.kind=='controlled'];err2=max(abs(h.A/h.B4-np.where(h.same_sign,1.,-1.)*3*h.requested_min_delta**2));assert err2<1e-9
    r=pd.DataFrame(out['crossover_response']);assert np.isfinite(r.pole).all() and len(out['holdout'])==6
    print('V72 SELF TEST PASS',json.dumps(dict(polynomial_recovery_error=err,controlled_ratio_error=err2,rows=len(r),holdout_rows=len(out['holdout']),fits=out['crossover_fits'])),flush=True);return out

def write(out,data):
    for n,r in data.items():
        if r:pd.DataFrame(r).to_csv(out/(n+'.csv'),index=False)

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parent',default='population_geometry_v58');ap.add_argument('--parent-v71',default='population_geometry_v71');ap.add_argument('--out-dir',default='population_geometry_v72');ap.add_argument('--q',nargs='+',type=int,choices=[216,1269],default=[216,1269]);ap.add_argument('--cases',nargs='+',choices=['close90','base'],default=['close90','base']);ap.add_argument('--holdout-h8',action='store_true');ap.add_argument('--self-test',action='store_true');ap.add_argument('--synthetic-output');a=ap.parse_args()
    if a.self_test:
        data=selftest()
        if a.synthetic_output:
            o=Path(a.synthetic_output);o.mkdir(parents=True,exist_ok=True);write(o,data)
        return
    if len(set(a.q))!=len(a.q) or len(set(a.cases))!=len(a.cases):raise ValueError('duplicate Q or case')
    f71,s71=auth71(a.parent_v71);parent=v66.v65.v59.Parent(a.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')));data={n:[] for n in NAMES}
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    for q in a.q:
        for case in a.cases:
            group=dict(Q=q,group=case,experiment='frozen_trace');fr=f71.query('Q==@q and group==@case and experiment=="frozen_trace"');assert len(fr)==3
            row,b,r,x=v66.v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));h=b.dz;tr=np.asarray(r[:,-1],float);d=np.asarray(x[:,-1],float);ref=fr[fr.grid=='h'].iloc[0];assert abs(lam-ref.multiplier)<1e-10
            sc=s71.query('Q==@q and group==@case and experiment=="frozen_trace" and source=="joint_opt_k4_tol1e-07"').sort_values('index');assert list(sc['index'])==list(range(18));archived=sc.coefficient.to_numpy()
            def build(i):
                hh=h/2**i;grid=['h','h2','h4','h8'][i];w=b.w[:,0]*np.sqrt(hh/h);P=v71.make_problem(V,mu-lam,w,hh,float(ref.shell_length)-hh*1e-8,tr,float(ref.radius_scale),d);refp=float(fr[fr.grid==grid].iloc[0].fold_p) if i<3 else None
                return v71.prepare(P,b.R,dict(**group,grid=grid,dz=hh,shell_length=P.sh.length),refp)
            run_group(build,group,data,archived,a.holdout_h8);write(out,data)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    df=pd.DataFrame(data['crossover_response']);fig,axes=plt.subplots(len(a.q),len(a.cases),figsize=(6*len(a.cases),4.5*len(a.q)),squeeze=False,layout='constrained')
    for i,q in enumerate(a.q):
        for k,case in enumerate(a.cases):
            ax=axes[i,k];d=df[(df.Q==q)&(df.group==case)&(df.branch==1)&df.resolved];d=d[(d.source.str.endswith('_same'))|(d.source=='archived_joint')]
            for name,gg in d.groupby('source'):
                gg=gg.sort_values('delta_p');ax.loglog(gg.delta_p,gg.pole,'.-',label=name)
            ax.set(title=f'Q{q} {case} h/4',xlabel='Actual distance from fold',ylabel='Critical pole / weighted force norm');ax.invert_xaxis();ax.grid(alpha=.2);ax.legend(fontsize=7)
    fig.savefig(out/'crossover.png',dpi=150);plt.close(fig)
    report=dict(classification=CLASS,arguments=vars(a),parent_v71=MAN71,rows={k:len(v) for k,v in data.items()},environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),limitations=['Three-grid quadratic interpolation is not independent validation; optional h8 holdout only measures matrix and source transport.','Finite radial operator, fixed trace/multiplier and exterior length.','Gauge aligned signed t and row-normalized jets are coordinate-dependent diagnostics.','Controlled contamination deliberately designed locally at h4, not a held-out transport test.','Pole only, no regular inverse or nonlinear finite-forcing response. Resolution floor heuristic.','Minima sampled, roots bracketed and log-linearly estimated, not certified.'])
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# V72 discretization jets and crossover\n\n'+json.dumps(report,indent=2)+'\n\n## Jet comparison\n'+pd.DataFrame(data['jet_comparison']).to_string(index=False)+'\n\n## Crossover fits\n'+pd.DataFrame(data['crossover_fits']).to_string(index=False)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V72 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
