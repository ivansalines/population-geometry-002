#!/usr/bin/env python3
"""Joint 24-source static bank: common-domain mobility and cross-position cancellation."""
import argparse, io, json, hashlib, platform
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import null_space
from scipy.optimize import brentq
import inspect_population_geometry_v82 as v82
import inspect_population_geometry_v83 as v83
v70,v71,v66,v72,v80=v82.v70,v82.v71,v82.v66,v82.v72,v82.v80
ROOT=Path(__file__).resolve().parents[1]
CENTERS=(2.,4.,6.,8.); N=24; REGIONS=v83.REGIONS; LEVELS=v83.LEVELS; CUTS=v83.CUTS
OBS='regular_orthogonal_odd'; MAN83='e38b01b0abfc41a894f3c7a1db221cf16f5211d7cfdcb949db5480494cc9e691'
NAMES='folds branch_checks source_metric parent_replay bank_matrices gram_matrices frontier single_frontier cancellation spectra nullspaces nullspace_overlap independent_checks mesh_comparison'.split()
norm=np.linalg.norm; sha=v83.sha

def authenticate(p):
    p=Path(p); mf=(p/'output_sha256.txt').read_bytes(); assert sha(mf)==MAN83 and mf==(ROOT/'PARENT_V83_OUTPUT_SHA256.txt').read_bytes()
    for line in mf.decode().splitlines():
        h,n=line.split('  ',1);assert sha((p/n).read_bytes())==h,n
    print('V83 AUTHENTICATED',len(mf.decode().splitlines()),sha(mf),flush=True)

def ratio(a,b):return float(a/b) if b>0 else np.nan

def source_bank(V,z):
    F=np.stack([(V[:,j,None]*np.maximum(1-((z-center)/.5)**2,0)[None,:]**2).ravel() for center in CENTERS for j in range(6)],axis=1)
    F/=norm(F,axis=0);err=norm(F.T@F-np.eye(N));assert err<1e-10,err
    return F,err

def qr_factor(M):
    # Stable tall-skinny QR, keeping only 24 rows between chunks.
    R=np.empty((0,M.shape[1]))
    for k in range(0,len(M),8192):R=np.linalg.qr(np.concatenate((R,M[k:k+8192])),mode='r')
    return R

def factors(M,A,tail,h,j):
    mask=np.arange(M.shape[1])!=j
    F={'slice':qr_factor(A[mask])};T={'slice':A[j:j+1]}
    for reg,ar in [('tail',M[tail]),('whole',M)]:
        F[reg]=np.sqrt(h)*qr_factor(ar[:,mask,:].reshape(-1,N));T[reg]=np.sqrt(h)*qr_factor(ar[:,j,:])
    return F,T

def metrics(c,A,F,T,j):
    y=A@c;g=abs(y[j]);ret=dict(target_gain=g,target_efficiency=ratio(g,norm(A[j])),input_norm=norm(c),**{f'c{i}':c[i] for i in range(N)},**{f'y{i}':y[i] for i in range(6)})
    for r in REGIONS:
        t=norm(T[r]@c);n=norm(F[r]@c);ret.update({r+'_target_norm':t,r+'_complement_norm':n,r+'_leakage':ratio(n,t)})
    for i,center in enumerate(CENTERS):ret[f'input_fraction_{int(center)}']=float(norm(c[i*6:i*6+6])**2)
    return ret

def optimize(F,T,a,e):
    u=a/norm(a);Z=null_space(u[None,:]);return v83.frontier(F,T,u,Z,e)

def cancellation(c,F,T,meta,out):
    for region in REGIONS:
        for kind,R in [('complement',F[region]),('target',T[region])]:
            v=[R[:,i*6:i*6+6]@c[i*6:i*6+6] for i in range(4)];diag=sum(x@x for x in v);cross=sum(2*v[i]@v[k] for i in range(4) for k in range(i+1,4));total=norm(sum(v))**2
            out.append(dict(**meta,measurement_region=region,component=kind,diagonal_squared=diag,cross_squared=cross,total_squared=total,cross_over_diagonal=ratio(cross,diag),residual_over_diagonal=ratio(total,diag),closure_scaled=ratio(abs(total-diag-cross),diag),**{f'cross_{int(CENTERS[i])}_{int(CENTERS[k])}':2*v[i]@v[k] for i in range(4) for k in range(i+1,4)}))

def scan(A,F,T,j,meta,out,levels):
    a=A[j];an=norm(a);assert an>0;u=a/an; C={r:F[r].T@F[r] for r in REGIONS};eig={r:np.linalg.eigh(C[r]) for r in REGIONS};whole_scale=max(eig['whole'][0][-1],1e-300);assert np.linalg.eigvalsh(C['whole']-C['tail'])[0]>=-1e-10*whole_scale
    for reg in REGIONS:
        w,V=eig[reg];scale=max(w[-1],1e-300)
        for i in range(N):out['spectra'].append(dict(**meta,region=reg,eigen_index=i,eigenvalue=w[i],relative_eigenvalue=w[i]/scale,target_alignment=abs(V[:,i]@u)))
        for cut in CUTS:
            for scale_type,sc in [('regional',scale),('common_tail_whole',whole_scale)] if reg!='slice' else [('regional',scale)]:
                U=V[:,w<=cut*sc];cap=norm(U.T@u);out['nullspaces'].append(dict(**meta,region=reg,scale_type=scale_type,relative_cutoff=cut,absolute_cutoff=cut*sc,dimension=U.shape[1],slice_capacity=cap))
        prev_joint=None;prev_single={}
        for e in sorted(levels,reverse=True):
            md=dict(**meta,region=reg,min_efficiency=e);c,diag=optimize(F[reg],T[reg],a,e);best=None;single=[]
            for i,center in enumerate(CENTERS):
                sl=slice(6*i,6*i+6);cap=norm(a[sl])/an;feasible=bool(cap>=e-1e-14);m=dict(**md,source_center=center,capacity=cap,feasible=feasible)
                if feasible:
                    b,bd=optimize(F[reg][:,sl],T[reg][:,sl],a[sl],min(1.,e/cap));bc=np.zeros(N);bc[sl]=b;bm=metrics(bc,A,F,T,j);raw=bm[reg+'_leakage']
                    if i in prev_single and prev_single[i][0]<raw:
                        _,bc,bm,_=prev_single[i];bd['optimizer_status']='higher_threshold_fallback';bd['ratio_gap_estimate']=np.nan;bd['ratio_lower_estimate']=np.nan;bd['stationarity']=np.nan
                    entry=(bm[reg+'_leakage'],bc,bm,center);prev_single[i]=entry;single.append(entry);m.update(bm);m.update(bd);m['raw_objective_leakage']=raw
                out['single_frontier'].append(m)
            if single:best=min(single,key=lambda x:x[0])
            mm=metrics(c,A,F,T,j);raw=mm[reg+'_leakage'];fallback=bool(best and best[0]<raw);
            if fallback:c=best[1];mm=best[2];diag['optimizer_status']='single_fallback';diag['ratio_gap_estimate']=np.nan;diag['ratio_lower_estimate']=np.nan;diag['stationarity']=np.nan
            if prev_joint is not None and prev_joint[0]<mm[reg+'_leakage']:
                _,c,mm=prev_joint;diag['optimizer_status']='higher_threshold_fallback';diag['ratio_gap_estimate']=np.nan;diag['ratio_lower_estimate']=np.nan;diag['stationarity']=np.nan
            prev_joint=(mm[reg+'_leakage'],c,mm)
            assert mm['target_efficiency']>=e-2e-8
            row=dict(**md,**diag,**mm,raw_objective_leakage=raw,objective_leakage=mm[reg+'_leakage'],best_single_center=best[3] if best else np.nan,best_single_leakage=best[0] if best else np.nan,cooperation_improvement=ratio(best[0],mm[reg+'_leakage']) if best else np.nan,feasible_single_count=len(single));out['frontier'].append(row)
            cancellation(c,F,T,md,out['cancellation'])
    for ra,rb in [('slice','tail'),('tail','whole'),('slice','whole')]:
        wa,Va=eig[ra];wb,Vb=eig[rb]
        for cut in CUTS:
            for typ in (['regional','common_tail_whole'] if ra=='tail' else ['regional']):
                sa=whole_scale if typ!='regional' else wa[-1];sb=whole_scale if typ!='regional' else wb[-1];U=Va[:,wa<=cut*sa];W=Vb[:,wb<=cut*sb];sv=np.linalg.svd(U.T@W,compute_uv=False)
                out['nullspace_overlap'].append(dict(**meta,region_a=ra,region_b=rb,scale_type=typ,relative_cutoff=cut,dimension_a=U.shape[1],dimension_b=W.shape[1],principal_cosine_max=float(sv[0]) if len(sv) else np.nan,principal_cosine_min=float(sv[-1]) if len(sv) else np.nan,overlap_squared=float(sum(sv**2))))

def run(P,group,geometry,deltas,out,old,levels,verify):
    y,p,phi,md,_=v71.locate_free(P);jets=v70.jets(P,y,p,phi,md,order=4);a=md['square_root_factor'];h=P.h;z=(np.arange(P.shape[1])+1)*h
    V=P.sh.V.copy();V*=np.sign(V[np.argmax(abs(V),axis=0),np.arange(V.shape[1])])[None,:]; Fsrc,err=source_bank(V,z);base=dict(**group,geometry=geometry)
    out['folds'].append(dict(**base,h=h,shell_length=P.sh.length,fold_p=p,radial_cells=P.shape[0],axial_cells=P.shape[1]));out['source_metric'].append(dict(**base,source_gram_error=err,source_count=N,tail_start=8.5))
    tail=z>8.5+1e-10;assert tail.any()
    for d in deltas:
        meta=dict(**base,target_delta=d,observable=OBS);states=[]
        def state(t):return v70.local_state(P,jets,a*t)
        for branch in (-1,1):
            t0=np.sqrt(d);r=branch*brentq(lambda r:p-state(branch*r)[1]-d,.6*t0,1.5*t0,xtol=2e-11,rtol=1e-12); yy,pp,mm,ph,ell,pr,e=state(r);states.append((branch,yy,pp,mm['generalized_gap'],ph,ell,pr,e,P.deriv(yy)))
        M=np.empty((len(z),V.shape[1],N))
        for i in range(N):
            fields,checks=v82.solve(P,states,phi,Fsrc[:,i]);M[:,:,i]=(V.T@fields[-1].reshape(P.shape)).T/np.sqrt(h)
            for branch,g,e,pe in checks:out['branch_checks'].append(dict(**meta,source_center=CENTERS[i//6],input_channel=i%6,branch=branch,gap=g,field_residual=e,physical_error=pe))
        for zz in (10.,14.):
            if zz>z[-1]+1e-10:continue
            A=v80.slice_at(M.transpose(1,2,0).reshape(-1,len(z)),z,zz).reshape(V.shape[1],N);pm=dict(**meta,z=zz)
            for i in range(N):
                for j in range(6):out['bank_matrices'].append(dict(**pm,source_center=CENTERS[i//6],input_channel=i%6,output_channel=j,coefficient=A[j,i]))
            prev=old[(old.Q==group['Q'])&(old.group==group['group'])&(old.geometry==geometry)&np.isclose(old.target_delta,d)&(old.observable==OBS)&np.isclose(old.z,zz)]
            for center,rr in prev.groupby('source_center'):
                i=CENTERS.index(float(center));rr=rr.sort_values(['output_channel','input_channel']);ref=rr.coefficient.to_numpy().reshape(6,6);val=A[:6,6*i:6*i+6];out['parent_replay'].append(dict(**pm,source_center=center,relative_error=ratio(norm(val-ref),norm(ref))))
            for j in range(6):
                F,T=factors(M,A,tail,h,j);jm=dict(**pm,target_channel=j);start=len(out['frontier'])
                for reg in REGIONS:
                    C=F[reg].T@F[reg];G=T[reg].T@T[reg]
                    for i in range(N):
                        for k in range(i,N):out['gram_matrices'].append(dict(**jm,region=reg,row=i,col=k,complement=C[i,k],target=G[i,k]))
                scan(A,F,T,j,jm,out,levels)
                # Independent combined-source solve; sampled both grids, all three regions.
                special=group['Q']==1269 and group['group']=='base' and d==.006 and zz==14 and j==0
                standard=d==max(deltas) and zz==10 and j in (0,2,5)
                if verify and (standard or special):
                    for row in out['frontier'][start:]:
                        if row['min_efficiency'] not in (.1,.5):continue
                        c=np.array([row[f'c{i}'] for i in range(N)]);fields,checks=v82.solve(P,states,phi,Fsrc@c);actual=(V.T@fields[-1].reshape(P.shape)).T/np.sqrt(h);av=v80.slice_at(actual.T,z,zz);pred=np.einsum('zri,i->zr',M,c);mask=np.arange(V.shape[1])!=j
                        rec=dict(**jm,region=row['region'],min_efficiency=row['min_efficiency'],field_relative_error=ratio(norm(actual-pred),norm(actual)),bank_scaled_error=ratio(norm(actual-pred),norm(M)),max_physical_error=max(x[3] for x in checks),source_norm=norm(Fsrc@c))
                        for reg,ar in [('slice',av[None,:]),('tail',actual[tail]*np.sqrt(h)),('whole',actual*np.sqrt(h))]:
                            t=norm(ar[:,j]);cc=norm(ar[:,mask]);rec.update({reg+'_actual_leakage':ratio(cc,t),reg+'_predicted_leakage':row[reg+'_leakage'],reg+'_actual_target_norm':t,reg+'_predicted_target_norm':row[reg+'_target_norm']})
                        out['independent_checks'].append(rec)
        print('V84 LEVEL COMPLETE',meta,flush=True)

def test():
    rng=np.random.default_rng(84);M=rng.normal(size=(12,9,N));A=M[8];tail=np.arange(12)>5;F,T=factors(M,A,tail,.2,2);c=rng.normal(size=N);c/=norm(c);mask=np.arange(9)!=2
    assert abs(norm(F['whole']@c)**2-.2*norm((M@c)[:,mask])**2)<1e-12
    assert abs(norm(T['tail']@c)**2-.2*norm((M@c)[tail,2])**2)<1e-12
    # Two positions with identical complement and opposing target, cooperative exact cancellation.
    C=np.array([[1.,1.]]);a=np.array([1.,-1.]);x,_=optimize(C,a[None,:],a,.5);assert norm(C@x)<1e-12 and abs(a@x)>1.
    print('V84 QR AND COOPERATIVE CANCELLATION TEST PASS',flush=True)

def save(out,data,args):
    dfs={k:pd.DataFrame(v) for k,v in data.items()}; f=dfs['frontier'];keys=['Q','group','experiment','target_delta','observable','z','target_channel','region','min_efficiency'];cols=['objective_leakage','target_gain']+[f'c{i}' for i in range(N)]; m=f[f.geometry=='reference'][keys+cols].merge(f[f.geometry=='coarse'][keys+cols],on=keys,suffixes=('_ref','_coarse'),validate='one_to_one');m['direction_cosine']=sum(m[f'c{i}_ref']*m[f'c{i}_coarse'] for i in range(N));m['leakage_difference']=m.objective_leakage_coarse-m.objective_leakage_ref;m['target_gain_relative_error']=abs(m.target_gain_coarse-m.target_gain_ref)/m.target_gain_ref;dfs['mesh_comparison']=m
    for k,df in dfs.items():df.to_csv(out/(k+'.csv'),index=False)
    diff=f.sort_values('min_efficiency').groupby(keys[:-1]+['geometry']).objective_leakage.diff();checks=dfs['independent_checks'];rep=dict(classification='FINITE_RADIAL_STATIC_JOINT_SOURCE_COOPERATION_DIAGNOSTIC_ONLY',arguments=vars(args),rows={k:len(v) for k,v in dfs.items()},optimizer_status_counts=f.optimizer_status.value_counts().to_dict(),monotonicity_violations_gt_1e_8=int((diff<-1e-8).sum()),max_physical_error=float(dfs['branch_checks'].physical_error.max()),max_parent_replay=float(dfs['parent_replay'].relative_error.max()),max_cancellation_closure=float(dfs['cancellation'].closure_scaled.max()),max_independent_bank_scaled_error=float(checks.bank_scaled_error.max()) if len(checks) else None,limitations=['Static fixed states, trace, multiplier; regular orthogonal odd only.','Four disjoint compact bumps with six radial modes each. Euclidean weighted forcing norm, checked orthonormal.','Common tail z>8.5 and common planes z=10,14; not the source-relative v83 tail except center 8.','QR factors evaluated from full radial fields, not reconstructed from separate Grams.','Joint and single compared at same absolute slice gain using joint maximum; no single is feasible above its capacity.','Optimizer lower estimates are floating-point diagnostics; sampled direct solves only. Feasible higher-threshold/single-source candidates retained when better; fallback status and raw objective archived.','Fixed radial resolution; reference/coarse axial checks.'])
    (out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'SCIENTIFIC_REPORT.md').write_text('# v84 joint source cooperation\n\n'+json.dumps(rep,indent=2)+'\n\n## Median objective leakage and improvement\n'+f.groupby(['Q','group','region','min_efficiency'])[['objective_leakage','cooperation_improvement']].median().to_string()+'\n');(out/'output_sha256.txt').write_text(''.join(f'{sha(x.read_bytes())}  {x.name}\n' for x in sorted(out.iterdir()) if x.is_file() and x.name!='output_sha256.txt'));print('V84 COMPLETE',rep,flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parent',default='population_geometry_v58');ap.add_argument('--parent-v82',default='population_geometry_v82');ap.add_argument('--parent-v83',default='population_geometry_v83');ap.add_argument('--out-dir',default='population_geometry_v84');ap.add_argument('--q',nargs='+',type=int,choices=[216,1269],default=[216,1269]);ap.add_argument('--cases',nargs='+',choices=['close90','base'],default=['close90','base']);ap.add_argument('--deltas',nargs='+',type=float,default=[.036,.018,.009,.006]);ap.add_argument('--levels',nargs='+',type=float,default=LEVELS);ap.add_argument('--verify',action='store_true');ap.add_argument('--self-test',action='store_true');args=ap.parse_args();assert all(0<e<=1 for e in args.levels) and len(set(args.levels))==len(args.levels);assert all(0<d<=.036 for d in args.deltas) and len(set(args.deltas))==len(args.deltas);out=Path(args.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True);data={n:[] for n in NAMES};test()
    if args.self_test:
        old=pd.read_csv(ROOT/'tests/v82_synthetic/bank_matrices.csv');gaps,V=np.linalg.eigh(np.diag([.10,.15,.25,.4,.6,.8])+np.diag([-0.025]*5,1)+np.diag([-0.025]*5,-1));trace=np.array([.1,.035,.02,.012,.008,.004]);group=dict(Q=0,group='synthetic',experiment='frozen_trace')
        for geo,h in [('reference',.1),('coarse',.2)]:
            P=v71.make_problem(V,gaps,np.sqrt(h)*np.ones(6),h,12.,trace,2.,trace);run(P,group,geo,[.036,.024] if geo=='reference' else [.036],data,old,sorted(args.levels),args.verify)
    else:
        authenticate(args.parent_v83);v83.authenticate(args.parent_v82);old=pd.read_csv(Path(args.parent_v82)/'bank_matrices.csv');parent=v66.v65.v59.Parent(args.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')));mf=(ROOT/'PARENT_V71_OUTPUT_SHA256.txt').read_bytes();assert sha(mf)==v72.MAN71;expected={n:h for h,n in (l.split('  ',1) for l in mf.decode().splitlines())};assert sha((ROOT/'PARENT_V71_FROZEN_FOLDS.csv').read_bytes())==expected['folds.csv'];seed=pd.read_csv(ROOT/'PARENT_V71_FROZEN_FOLDS.csv')
        for q in args.q:
            for case in args.cases:
                group=dict(Q=q,group=case,experiment='frozen_trace');ref=seed.query('Q==@q and group==@case and grid=="h"').iloc[0];row,b,r,x=v66.v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);assert abs(lam-ref.multiplier)<1e-10;mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));h=b.dz
                for geo,hh,ds in [('reference',h/4,args.deltas),('coarse',h/2,[max(args.deltas)])]:
                    w=b.w[:,0]*np.sqrt(hh/h);P=v71.make_problem(V,mu-lam,w,hh,float(ref.shell_length)-hh*1e-8,np.asarray(r[:,-1],float),float(ref.radius_scale),np.asarray(x[:,-1],float));run(P,group,geo,ds,data,old,sorted(args.levels),args.verify);del P
    assert max(r['physical_error'] for r in data['branch_checks'])<1e-7;assert data['parent_replay'] and max(r['relative_error'] for r in data['parent_replay'])<1e-6;assert max(r['closure_scaled'] for r in data['cancellation'])<1e-10
    if args.verify and any(e in (.1,.5) for e in args.levels):assert data['independent_checks'] and max(r['bank_scaled_error'] for r in data['independent_checks'])<1e-7 and max(r['max_physical_error'] for r in data['independent_checks'])<1e-7
    save(out,data,args)
if __name__=='__main__':main()
