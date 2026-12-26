#!/usr/bin/env python3
"""Finite bank static adjoint illumination and complement invariance audit."""
import argparse, io, json, platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import brentq
import inspect_population_geometry_v81 as v81
v80,v79,v75,v70,v71,v66,v72=v81.v80,v81.v79,v81.v75,v81.v70,v81.v71,v81.v66,v81.v72
ROOT=Path(__file__).resolve().parents[1]; norm=np.linalg.norm; sha=v79.sha
MAN81='761bdf444dfa584398ab2e00fdf53067018dd5dd1f70e676c7252d2c845efd22'
CLASS='FINITE_RADIAL_STATIC_RESTRICTED_BANK_ADJOINT_SELECTIVITY_DIAGNOSTIC_ONLY'
OBS=v81.OBS
NAMES='folds branch_checks parent_replay bank_matrices gram_matrices selection coefficients independent_checks mesh_comparison'.split()
METHODS=('direct','adjoint','null_visible','slice_ridge','tail_ridge')
FLOOR=1e-10

def div(a,b):return float(a/b) if b>0 else np.nan

def unit(x,a):
    n=norm(x)
    if n==0:return None
    x=x/n
    return x if a@x>=0 else -x

def ridge(G,a):
    # PSD complement Gram, scale-relative positive regularization.
    w,V=np.linalg.eigh((G+G.T)/2); scale=max(float(w[-1]),float(a@a)*1e-12,1e-300)
    return unit(V@((V.T@a)/(np.maximum(w,0)+1e-6*scale)),a)

def designs(A,Gtail,j):
    a=A[j]; C=A[np.arange(A.shape[0])!=j]; vis=A[:6][np.arange(6)!=j]; G=C.T@C
    _,s,Vh=np.linalg.svd(vis,full_matrices=True); rank=int(np.sum(s>FLOOR*s[0])) if len(s) and s[0]>0 else 0
    N=Vh[rank:].T; candidate=N@(N.T@a)
    null=unit(candidate,a) if norm(candidate)>FLOOR*norm(a) else None
    result=dict(direct=unit(np.eye(6)[j],a),adjoint=unit(a,a),null_visible=null,slice_ridge=ridge(G,a),tail_ridge=ridge(Gtail,a))
    return result,rank,div(norm(candidate),norm(a))

def solve(P,states,phi,f):
    b=P.K(f); rec=[]; errors=[]
    for branch,yy,pp,g,ph,ell,pr,e,D in states:
        J=P.J(yy); assert abs(g)>1e-9
        pole=ph*(ell@b)/g; reg=v70.solve(P,lambda x:J(x)+(1-g)*pr(x),b-pr(b));reg-=pr(reg); full=reg+pole
        errors.append((branch,g,e,div(norm(P.H(full)-D*full-f),norm(f))))
        rec.append((full,reg))
    fo=(rec[1][0]-rec[0][0])/2; ro=(rec[1][1]-rec[0][1])/2
    return (fo,ro,ro-phi*(phi@ro)),errors

def run(P,R,arch,group,geometry,deltas,out,old):
    y,p,phi,md,_=v71.locate_free(P); jets=v70.jets(P,y,p,phi,md,order=4); a=md['square_root_factor'];h=P.h; z=(np.arange(P.shape[1])+1)*h
    V=P.sh.V.copy();V*=np.sign(V[np.argmax(abs(V),axis=0),np.arange(V.shape[1])])[None,:]; assert V.shape[1]>=6
    base=dict(**group,geometry=geometry);out['folds'].append(dict(**base,h=h,shell_length=P.sh.length,fold_p=p,radial_cells=P.shape[0],axial_cells=P.shape[1]))
    def state(t):return v70.local_state(P,jets,a*t)
    for d in deltas:
        meta=dict(**base,target_delta=d);states=[]
        for branch in (-1,1):
            t0=np.sqrt(d);r=branch*brentq(lambda r:p-state(branch*r)[1]-d,.6*t0,1.5*t0,xtol=2e-11,rtol=1e-12); yy,pp,mm,ph,ell,pr,e=state(r);states.append((branch,yy,pp,mm['generalized_gap'],ph,ell,pr,e,P.deriv(yy)))
        for center in (2.,4.,6.,8.):
            env=np.maximum(1-((z-center)/.5)**2,0)**2; F=np.stack([(V[:,j,None]*env[None,:]).ravel() for j in range(6)],axis=1);F/=norm(F,axis=0);assert norm(F.T@F-np.eye(6))<1e-10
            bank=np.empty((3,len(z),V.shape[1],6))
            for i in range(6):
                fields,checks=solve(P,states,phi,F[:,i]);m=dict(**meta,source_center=center,input_channel=i)
                for branch,g,e,err in checks:out['branch_checks'].append(dict(**m,branch=branch,gap=g,field_residual=e,physical_error=err))
                for oi,(obs,u) in enumerate(zip(OBS,fields)):
                    bank[oi,:,:,i]=(V.T@u.reshape(P.shape)).T/np.sqrt(h)
                    if i<2:
                        prev=old[(old.Q==group['Q'])&(old.group==group['group'])&(old.geometry==geometry)&np.isclose(old.target_delta,d)&(old.source==f'p{center:g}_c{i}')&(old.observable==obs)]
                        j0=int(np.searchsorted(z,center+.5-1e-10))
                        for xi,rr in prev.groupby('xi'):
                            k=j0+int(round(xi/h));rr=rr.sort_values('channel'); val=bank[oi,k,rr.channel.to_numpy(dtype=int),i]; ref=rr.actual.to_numpy();out['parent_replay'].append(dict(**m,observable=obs,xi=xi,relative_error=div(norm(val-ref),norm(ref))))
            tail=z>center+.5+1e-10
            for oi,obs in enumerate(OBS):
                M=bank[oi]; # [z, radial, input]
                # Cache spatial Gram matrices, which are independent of observation plane.
                complements=[]
                for j in range(6):
                    mask=np.arange(V.shape[1])!=j; T=M[tail][:,mask,:].reshape(-1,6); W=M[:,mask,:].reshape(-1,6)
                    complements.append((h*(T.T@T),h*(W.T@W)))
                    del T,W
                Gper=[h*M[tail,j,:].T@M[tail,j,:] for j in range(6)]
                Wper=[h*M[:,j,:].T@M[:,j,:] for j in range(6)]
                for distance in (2.,4.,6.):
                    zz=center+distance
                    if zz>z[-1]+1e-10:continue
                    A=v80.slice_at(M.transpose(1,2,0).reshape(-1,len(z)),z,zz).reshape(V.shape[1],6)
                    m=dict(**meta,source_center=center,z=zz,separation=distance,observable=obs)
                    G=A.T@A
                    for j in range(6):
                        for i in range(6):out['bank_matrices'].append(dict(**m,output_channel=j,input_channel=i,coefficient=A[j,i]))
                    for j in range(6):
                        # Compute complement directly, avoiding Gram subtraction at near-null.
                        mask=np.arange(V.shape[1])!=j; Gt,Gw=complements[j]; Gs=A[mask].T@A[mask]
                        dm=dict(**m,target_channel=j); arow=A[j]; plans,rank,null_capacity=designs(A,Gt,j)
                        for r in range(6):
                            for c in range(r,6):out['gram_matrices'].append(dict(**dm,row=r,col=c,slice_complement=Gs[r,c],tail_complement=Gt[r,c],whole_complement=Gw[r,c],tail_target=Gper[j][r,c],whole_target=Wper[j][r,c]))
                        for method,c in plans.items():
                            if c is None:continue
                            val=A@c; target=abs(val[j]); others=norm(val[mask]); visible=norm(val[:6][np.arange(6)!=j]); hidden=norm(val[6:]); tail_target=norm(M[tail,j,:]@c)*np.sqrt(h);tail_other=np.sqrt(max(0,float(c@Gt@c)));whole_target=norm(M[:,j,:]@c)*np.sqrt(h);whole_other=np.sqrt(max(0,float(c@Gw@c)))
                            # For unit c, B_j c = a_j (a_j^T c), finite-bank Euclidean adjoint return.
                            back=arow*(arow@c); ret=abs(back[j]);rest=norm(np.delete(back,j)); row=dict(**dm,method=method,target_gain=target,all_gain=norm(val),visible_leakage=div(visible,target),hidden_leakage=div(hidden,target),slice_leakage=div(others,target),tail_leakage=div(tail_other,tail_target),whole_leakage=div(whole_other,whole_target),target_efficiency=div(target,norm(arow)),null_rank=rank,null_capacity=null_capacity,adjoint_return_leakage=div(rest,ret),target_resolved=bool(target>FLOOR*norm(A)),input_norm=norm(c))
                            out['selection'].append(row)
                            out['coefficients'].append(dict(**dm,method=method,**{f'c{i}':c[i] for i in range(6)},**{f'y{i}':val[i] for i in range(6)}))
                            # Independent physical solve of designed combination, not merely matrix product.
                            if obs==OBS[-1] and center==6 and distance==4 and j in (0,2,5) and method in ('adjoint','null_visible','slice_ridge','tail_ridge') and d==max(deltas):
                                actual,checks=solve(P,states,phi,F@c); u=actual[oi]; expected=np.einsum('zri,i->zr',M,c); measured=(V.T@u.reshape(P.shape)).T/np.sqrt(h); av=v80.slice_at(measured.T,z,zz)
                                out['independent_checks'].append(dict(**dm,method=method,field_relative_error=div(norm(measured-expected),norm(measured)),slice_relative_error=div(norm(av-val),norm(av)),target_relative_error=div(abs(av[j]-val[j]),abs(av[j])),bank_scaled_error=div(norm(measured-expected),norm(M)),actual_slice_leakage=div(norm(av[mask]),abs(av[j])),actual_tail_leakage=div(norm(measured[tail][:,mask]),norm(measured[tail,j])),actual_whole_leakage=div(norm(measured[:,mask]),norm(measured[:,j])),max_physical_error=max(x[3] for x in checks)))
            del bank
        print('V82 LEVEL COMPLETE',meta,flush=True)

def compare_mesh(out):
    df=pd.DataFrame(out['selection']);keys=['Q','group','experiment','target_delta','source_center','z','observable','target_channel','method']; a=df[df.geometry=='reference'];b=df[df.geometry=='coarse']
    for r in a.merge(b,on=keys,suffixes=('_ref','_coarse'),validate='one_to_one').itertuples():
        out['mesh_comparison'].append(dict(**{k:getattr(r,k) for k in keys},target_gain_relative_error=div(abs(r.target_gain_ref-r.target_gain_coarse),r.target_gain_ref),reference_slice_leakage=r.slice_leakage_ref,coarse_slice_leakage=r.slice_leakage_coarse,reference_tail_leakage=r.tail_leakage_ref,coarse_tail_leakage=r.tail_leakage_coarse))

def save(out,data,args):
    out.mkdir(parents=True,exist_ok=True);v79.v76.write(out,data);report=dict(classification=CLASS,arguments=vars(args),parent_v81=MAN81,rows={k:len(v) for k,v in data.items()},environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),limitations=['Static, fixed trace/multiplier and state, no physical feedback or time reversal.','Six orthonormal weighted source modes per compact axial bump; separate source centers, no cross-center optimization.','All radial modes in slice/whole/tail complement, visible null only modes 0..5.','Ridge scale 1e-6 of largest complement Gram eigenvalue (with small floor); not exact minimum leakage without regularization.','Tail norm outside source support over finite shell; whole includes support.','Independent combination solves sampled at center 6,z=10, targets 0,2,5, maximum delta, orthogonal regular odd.','Ratios near small denominators ill-conditioned; target_resolved is relative diagnostic not certificate. Gram quadratic forms near cancellation are not certified; directly solved combinations independently checked.','Fixed radial resolution; axial reference/coarse comparison only.'])
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());df=pd.DataFrame(data['selection']);(out/'SCIENTIFIC_REPORT.md').write_text('# v82 restricted-bank static illumination\n\n'+json.dumps(report,indent=2)+'\n\n## Descriptive selection medians\n'+df.groupby(['Q','group','geometry','observable','method'])[['target_efficiency','slice_leakage','tail_leakage','whole_leakage']].median().to_string()+'\n');(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'))

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parent',default='population_geometry_v58');ap.add_argument('--parent-v74',default='population_geometry_v74');ap.add_argument('--parent-v81',default='population_geometry_v81');ap.add_argument('--out-dir',default='population_geometry_v82');ap.add_argument('--q',nargs='+',type=int,choices=[216,1269],default=[216,1269]);ap.add_argument('--cases',nargs='+',choices=['close90','base'],default=['close90','base']);ap.add_argument('--deltas',nargs='+',type=float,default=[.036,.018,.009,.006]);ap.add_argument('--self-test',action='store_true');args=ap.parse_args();out=Path(args.out_dir);assert not out.exists() or not any(out.iterdir());data={n:[] for n in NAMES}
    if args.self_test:
        rng=np.random.default_rng(82); A=rng.normal(size=(9,6)); j=2; C=A[np.arange(9)!=j]; plans,rank,cap=designs(A,C.T@C,j); c=plans['null_visible']; assert norm((A@c)[:6][np.arange(6)!=j])<1e-12 and norm((A@c)[6:])>1e-3; assert abs(A[j]@plans['adjoint']-norm(A[j]))<1e-12; print('RECTANGULAR HIDDEN COMPLEMENT TEST PASS',flush=True)
        arch={n:pd.read_csv(ROOT/'tests/v74_synthetic'/(n+'.csv')) for n in v75.ARCH};old=pd.read_csv(ROOT/'tests/v81_synthetic/signed_channels.csv');R=np.linspace(1.,4.,6);gaps,V=np.linalg.eigh(np.diag([.10,.15,.25,.4,.6,.8])+np.diag([-0.025]*5,1)+np.diag([-0.025]*5,-1));trace=np.array([.1,.035,.02,.012,.008,.004]);group=dict(Q=0,group='synthetic',experiment='frozen_trace')
        for geo,h in [('reference',.1),('coarse',.2)]:
            P=v71.make_problem(V,gaps,np.sqrt(h)*np.ones(6),h,12.,trace,2.,trace);run(P,R,arch,group,geo,[.036,.024,.012] if geo=='reference' else [.036],data,old)
        compare_mesh(data);assert max(r['physical_error'] for r in data['branch_checks'])<1e-7;assert max(r['relative_error'] for r in data['parent_replay'])<1e-6;assert max(r['bank_scaled_error'] for r in data['independent_checks'])<1e-7;assert max(abs(r['input_norm']-1) for r in data['selection'])<1e-12;save(out,data,args);print('V82 SELF TEST PASS',flush=True);return
    old=v79.auth(args.parent_v81,81,MAN81,['signed_channels'])['signed_channels'];prev74=v75.auth74(args.parent_v74);parent=v66.v65.v59.Parent(args.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')));mf=(ROOT/'PARENT_V71_OUTPUT_SHA256.txt').read_bytes();assert sha(mf)==v72.MAN71;expected={n:h for h,n in (l.split('  ',1) for l in mf.decode().splitlines())};assert sha((ROOT/'PARENT_V71_FROZEN_FOLDS.csv').read_bytes())==expected['folds.csv'];seed=pd.read_csv(ROOT/'PARENT_V71_FROZEN_FOLDS.csv')
    assert len(set(args.deltas))==len(args.deltas) and all(0<d<=.036 for d in args.deltas)
    for q in args.q:
        for case in args.cases:
            group=dict(Q=q,group=case,experiment='frozen_trace');arch=v75.subset(prev74,q,case);ref=seed.query('Q==@q and group==@case and grid=="h"').iloc[0];row,b,r,x=v66.v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);assert abs(lam-ref.multiplier)<1e-10;mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));h=b.dz
            for geo,hh,ds in [('reference',h/4,args.deltas),('coarse',h/2,[max(args.deltas)])]:
                w=b.w[:,0]*np.sqrt(hh/h);P=v71.make_problem(V,mu-lam,w,hh,float(ref.shell_length)-hh*1e-8,np.asarray(r[:,-1],float),float(ref.radius_scale),np.asarray(x[:,-1],float));run(P,b.R,arch,group,geo,ds,data,old);del P
            out.mkdir(parents=True,exist_ok=True);v79.v76.write(out,data)
    compare_mesh(data);save(out,data,args);print('V82 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
