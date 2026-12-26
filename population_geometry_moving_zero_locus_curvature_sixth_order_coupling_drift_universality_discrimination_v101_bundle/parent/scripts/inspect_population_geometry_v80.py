#!/usr/bin/env python3
"""Source-edge attenuation and sampled signed static transfer operator, v80."""
import argparse, io, json, platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import brentq
import inspect_population_geometry_v79 as v79
v75,v70,v71,v66,v72=v79.v75,v79.v70,v79.v71,v79.v66,v79.v72
ROOT=Path(__file__).resolve().parents[1]; norm=np.linalg.norm; sha=v79.sha
MAN79='6922f113ae58e3440df3e84889f09b126a7d74a6ce620d79763628e90c7fc519'
CLASS='FINITE_RADIAL_FROZEN_TRACE_SAMPLED_STATIC_TRANSFER_KERNEL_DIAGNOSTIC_ONLY'
NAMES='folds source_catalog branch_checks attenuation signed_kernel attenuation_fits shape_comparison superposition parent_replay mesh_comparison kernel_mesh_comparison'.split()
OBS=('full_odd','regular_odd','regular_orthogonal_odd')
XI=(0,.25,.5,1,2,3,4,6,8,10)
ZOBS=(1,2,3,4,5,6,7,8,9,10,12,16,20)

def div(a,b):return float(a/b) if b>0 else np.nan

def slice_at(A,z,x):
    if x<z[0]-1e-10 or x>z[-1]+1e-10:return None
    x=np.clip(x,z[0],z[-1]); i=min(max(np.searchsorted(z,x),1),len(z)-1);t=(x-z[i-1])/(z[i]-z[i-1]);return (1-t)*A[:,i-1]+t*A[:,i]

def sources(P,R,bl):
    z=(np.arange(P.shape[1])+1)*P.h; result={}
    for key,(lo,hi) in v79.SOURCES.items():
        f=v79.force(P,R,bl,lo,hi);result[key]=(f,lo,hi,'extended',-1,np.nan)
    # Compact raised polynomial bump, half width 0.5. Unit Euclidean norm in weighted variables.
    for center in (2.,4.,6.,8.):
        env=np.maximum(1-((z-center)/.5)**2,0)**2
        for ch in (0,1):
            v=P.sh.V[:,ch].copy();v*=np.sign(v[np.argmax(abs(v))]);f=(v[:,None]*env[None,:]).ravel();f/=norm(f)
            result[f'p{center:g}_c{ch}']=(f,center-.5,center+.5,'localized',ch,center)
    f=result['p2_c0'][0]-.7*result['p6_c1'][0];result['mix']=(f,1.5,6.5,'mixture',-1,np.nan)
    return result

def run(P,R,arch,group,geometry,deltas,out,old):
    _,bl,_,_=v75.family(arch); y,p,phi,md,_=v71.locate_free(P);j=v70.jets(P,y,p,phi,md,order=4);a=md['square_root_factor'];z=(np.arange(P.shape[1])+1)*P.h
    V=P.sh.V.copy();V*=np.sign(V[np.argmax(abs(V),axis=0),np.arange(V.shape[1])])[None,:]
    base=dict(**group,geometry=geometry);out['folds'].append(dict(**base,h=P.h,shell_length=P.sh.length,fold_p=p,radial_cells=P.shape[0],axial_cells=P.shape[1],field_scale=P.scale))
    ss=sources(P,R,bl);bs={k:P.K(v[0]) for k,v in ss.items()}
    for k,(f,lo,hi,kind,ch,c) in ss.items():
        out['source_catalog'].append(dict(**base,source=k,kind=kind,support_start=lo,support_end=hi,source_center=c,input_channel=ch,force_norm=norm(f),force_outside_support=norm(f.reshape(P.shape)[:,(z<lo-1e-10)|(z>hi+1e-10)])))
    def state(t):return v70.local_state(P,j,a*t)
    for d in deltas:
        meta=dict(**base,target_delta=d); states=[]
        for branch in (-1,1):
            t0=np.sqrt(d);t=branch*brentq(lambda r:p-state(branch*r)[1]-d,.6*t0,1.5*t0,xtol=2e-11,rtol=1e-12);yy,pp,mm,ph,ell,pr,e=state(t);states.append((branch,yy,pp,mm['generalized_gap'],ph,ell,pr,e))
        samples={}; mixbuf={}
        for key,(f,lo,hi,kind,ch,c) in ss.items():
            fn=norm(f);b=bs[key];records=[]
            for branch,yy,pp,g,ph,ell,pr,e in states:
                J=P.J(yy);assert abs(g)>1e-9
                pole=ph*(ell@b)/g;reg=v70.solve(P,lambda x:J(x)+(1-g)*pr(x),b-pr(b));reg-=pr(reg);full=reg+pole
                residual=P.H(full)-P.deriv(yy)*full-f
                direct=np.nan
                if key in ('original','mix'):
                    direct=div(norm(v70.solve(P,J,b)-full),norm(full))
                out['branch_checks'].append(dict(**meta,source=key,branch=branch,gap=g,target_error=abs(p-pp-d),field_residual=e,physical_equation_error=div(norm(residual),fn),far_equation_error=div(norm(residual.reshape(P.shape)[:,z>hi+1e-10]),fn),regular_equation_error=div(norm(J(reg)-(b-pr(b))),norm(b)),direct_replay_error=direct))
                records.append((full,reg))
            fo=(records[1][0]-records[0][0])/2;ro=(records[1][1]-records[0][1])/2;ort=ro-phi*(phi@ro)
            for obs,u in zip(OBS,(fo,ro,ort)):
                m=dict(**meta,source=key,kind=kind,observable=obs); cancellation_ratio=div(norm(u),(norm(records[0][0])+norm(records[1][0]))/2 if obs=='full_odd' else (norm(records[0][1])+norm(records[1][1]))/2);field=u.reshape(P.shape);modal=V.T@field; density=modal/np.sqrt(P.h)/fn
                if key in ('p2_c0','p6_c1','mix'):mixbuf[(key,obs)]=u.copy()
                if kind=='extended':
                    edge=slice_at(density,z,hi);assert edge is not None;en=norm(edge);samples[(key,obs)]={}
                    for xi in XI:
                        val=slice_at(density,z,hi+xi)
                        if val is None:continue
                        gnorm=norm(val);far=div(norm(field[:,z>hi+xi+1e-10]),fn);samples[(key,obs)][xi]=(val,en)
                        out['attenuation'].append(dict(**m,xi=xi,z=hi+xi,cancellation_ratio=cancellation_ratio,edge_gain=en,slice_gain=gnorm,edge_normalized_gain=div(gnorm,en),tail_gain=far,channel0_fraction=div(val[0]**2,gnorm**2),edge_direction_cosine=div(float(edge@val),en*gnorm)))
                    # Replay v79 common observation metric, same weighted norm and support.
                    rr=old[(old.Q==group['Q'])&(old.group==group['group'])&(old.geometry==geometry)&(old.source==key)&(np.isclose(old.target_delta,d))&(old.parity=='odd')&(old.observable==('full' if obs=='full_odd' else 'regular'))&(old.component==('orthogonal' if obs=='regular_orthogonal_odd' else 'total'))]
                    if len(rr)==1:
                        val=div(norm(field[:,z>10+1e-10]),fn);ref=float(rr.iloc[0].common_far_gain);out['parent_replay'].append(dict(**m,v79_gain=ref,v80_gain=val,relative_error=div(abs(val-ref),ref)))
                elif kind=='localized':
                    for zz in ZOBS:
                        val=slice_at(density,z,zz)
                        if val is None:continue
                        for output_ch in range(min(6,len(val))):
                            out['signed_kernel'].append(dict(**m,input_channel=ch,source_center=c,output_channel=output_ch,z=zz,separation=zz-c,cancellation_ratio=cancellation_ratio,coefficient=float(val[output_ch]),all_channel_gain=norm(val)))
        for obs in OBS:
            a1=mixbuf[('p2_c0',obs)]-.7*mixbuf[('p6_c1',obs)];a2=mixbuf[('mix',obs)];out['superposition'].append(dict(**meta,observable=obs,relative_error=div(norm(a1-a2),norm(a2))))
            ref=samples[('original',obs)]
            for key in v79.SOURCES:
                s=samples[(key,obs)]
                for xi,(val,en) in s.items():
                    if xi not in ref:continue
                    refval,refen=ref[xi];ng=norm(val);rg=norm(refval);out['shape_comparison'].append(dict(**meta,source=key,observable=obs,xi=xi,edge_gain_ratio=div(en,refen),normalized_gain_ratio=div(div(ng,en),div(rg,refen)),normalized_vector_difference=div(norm(val/en-refval/refen),norm(refval/refen)) if en>0 and refen>0 else np.nan,direction_cosine=div(float(val@refval),ng*rg)))
                for lo,hi in ((.5,2),(2,4),(4,8)):
                    pts=[(x,div(norm(v),e)) for x,(v,e) in s.items() if lo<=x<=hi and e>0 and norm(v)>0]
                    fit=np.polyfit([x for x,v in pts],np.log([v for x,v in pts]),1) if len(pts)>=3 else (np.nan,np.nan)
                    out['attenuation_fits'].append(dict(**meta,source=key,observable=obs,xi_low=lo,xi_high=hi,points=len(pts),effective_decay=-fit[0],vacuum_kappa0=-np.log(P.sh.t[0])/P.h))
        print('V80 LEVEL COMPLETE',meta,flush=True)

def compare_mesh(out):
    df=pd.DataFrame(out['attenuation']);a=df[df.geometry=='reference'];b=df[df.geometry=='coarse'];keys=['Q','group','experiment','target_delta','source','observable','xi'];
    for r in a.merge(b,on=keys,suffixes=('_ref','_coarse'),validate='one_to_one').itertuples():
        out['mesh_comparison'].append(dict(**{k:getattr(r,k) for k in keys},reference_gain=r.slice_gain_ref,coarse_gain=r.slice_gain_coarse,gain_relative_error=div(abs(r.slice_gain_ref-r.slice_gain_coarse),r.slice_gain_ref),reference_normalized=r.edge_normalized_gain_ref,coarse_normalized=r.edge_normalized_gain_coarse,normalized_relative_error=div(abs(r.edge_normalized_gain_ref-r.edge_normalized_gain_coarse),r.edge_normalized_gain_ref)))

    k=pd.DataFrame(out['signed_kernel']);keys=['Q','group','experiment','target_delta','source','observable','input_channel','source_center','output_channel','z'];a=k[k.geometry=='reference'];b=k[k.geometry=='coarse']
    joined=a.merge(b,on=keys,suffixes=('_ref','_coarse'),validate='one_to_one')
    for key,g in joined.groupby([x for x in keys if x!='output_channel']):
        x=g.coefficient_ref.to_numpy();y=g.coefficient_coarse.to_numpy();out['kernel_mesh_comparison'].append(dict(**dict(zip([x for x in keys if x!='output_channel'],key)),channels=len(x),signed_vector_relative_error=div(norm(y-x),norm(x)),signed_vector_cosine=div(float(x@y),norm(x)*norm(y)),all_channel_gain_relative_error=div(abs(g.all_channel_gain_ref.iloc[0]-g.all_channel_gain_coarse.iloc[0]),g.all_channel_gain_ref.iloc[0])))

def save(out,data,args):
    out.mkdir(parents=True,exist_ok=True);v79.v76.write(out,data);report=dict(classification=CLASS,arguments=vars(args),parent_v79=MAN79,rows={k:len(v) for k,v in data.items()},environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),limitations=['Static inverse, not retarded Green function; no time, flux or energy.','Finite sampled bump kernel (not delta impulse or complete operator); two input and up to six signed output channels.','Global pole removal and fold-mode projection are nonlocal; only full branch responses obey homogeneous physical equation beyond source.','Reference and coarser axial grid only; same radial grid, same trace/multiplier; no radial convergence.','Slice interpolation linear in signed modal coefficients, divided by sqrt(h) and force norm. Normalization at source edge may be ill-conditioned; raw gain retained.','Effective exponential fit is descriptive, not a spectral proof. No numerical resolution certificate for very small odd differences.'])
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());df=pd.DataFrame(data['attenuation_fits']);(out/'SCIENTIFIC_REPORT.md').write_text('# v80 static transfer audit\n\n'+json.dumps(report,indent=2)+'\n\n## Effective attenuation (descriptive)\n'+df.to_string(index=False)+'\n');(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'))

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parent',default='population_geometry_v58');ap.add_argument('--parent-v74',default='population_geometry_v74');ap.add_argument('--parent-v79',default='population_geometry_v79');ap.add_argument('--out-dir',default='population_geometry_v80');ap.add_argument('--q',nargs='+',type=int,choices=[216,1269],default=[216,1269]);ap.add_argument('--cases',nargs='+',choices=['close90','base'],default=['close90','base']);ap.add_argument('--deltas',nargs='+',type=float,default=[.036,.018,.009,.006]);ap.add_argument('--self-test',action='store_true');args=ap.parse_args();out=Path(args.out_dir);assert not out.exists() or not any(out.iterdir());data={n:[] for n in NAMES}
    if args.self_test:
        arch={n:pd.read_csv(ROOT/'tests/v74_synthetic'/(n+'.csv')) for n in v75.ARCH};old=pd.read_csv(ROOT/'tests/v79_synthetic/body_robustness.csv');R=np.linspace(1.,4.,6);gaps,V=np.linalg.eigh(np.diag([.10,.15,.25,.4,.6,.8])+np.diag([-0.025]*5,1)+np.diag([-0.025]*5,-1));trace=np.array([.1,.035,.02,.012,.008,.004]);group=dict(Q=0,group='synthetic',experiment='frozen_trace')
        for geo,h in [('reference',.1),('coarse',.2)]:
            P=v71.make_problem(V,gaps,np.sqrt(h)*np.ones(6),h,12.,trace,2.,trace);run(P,R,arch,group,geo,[.036,.024,.012] if geo=='reference' else [.036],data,old)
        compare_mesh(data);assert max(r['relative_error'] for r in data['superposition'])<1e-7;assert max(r['physical_equation_error'] for r in data['branch_checks'])<1e-7;assert max(r['relative_error'] for r in data['parent_replay'])<1e-7;assert max(r['direct_replay_error'] for r in data['branch_checks'] if np.isfinite(r['direct_replay_error']))<1e-7;save(out,data,args);print('V80 SELF TEST PASS',flush=True);return
    old=v79.auth(args.parent_v79,79,MAN79,['body_robustness'])['body_robustness'];prev74=v75.auth74(args.parent_v74);parent=v66.v65.v59.Parent(args.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')));mf=(ROOT/'PARENT_V71_OUTPUT_SHA256.txt').read_bytes();assert sha(mf)==v72.MAN71;expected={n:h for h,n in (l.split('  ',1) for l in mf.decode().splitlines())};assert sha((ROOT/'PARENT_V71_FROZEN_FOLDS.csv').read_bytes())==expected['folds.csv'];seed=pd.read_csv(ROOT/'PARENT_V71_FROZEN_FOLDS.csv')
    assert len(set(args.deltas))==len(args.deltas) and all(0<d<=.036 for d in args.deltas)
    for q in args.q:
        for case in args.cases:
            group=dict(Q=q,group=case,experiment='frozen_trace');arch=v75.subset(prev74,q,case);ref=seed.query('Q==@q and group==@case and grid=="h"').iloc[0];row,b,r,x=v66.v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);assert abs(lam-ref.multiplier)<1e-10;mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));h=b.dz
            for geo,hh,ds in [('reference',h/4,args.deltas),('coarse',h/2,[max(args.deltas)])]:
                w=b.w[:,0]*np.sqrt(hh/h);P=v71.make_problem(V,mu-lam,w,hh,float(ref.shell_length)-hh*1e-8,np.asarray(r[:,-1],float),float(ref.radius_scale),np.asarray(x[:,-1],float));run(P,b.R,arch,group,geo,ds,data,old);del P
            out.mkdir(parents=True,exist_ok=True);v79.v76.write(out,data)
    compare_mesh(data);save(out,data,args);print('V80 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
