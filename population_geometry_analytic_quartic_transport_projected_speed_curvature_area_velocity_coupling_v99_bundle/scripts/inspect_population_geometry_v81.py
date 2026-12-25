#!/usr/bin/env python3
"""Exact matched-vacuum spatial recurrence and signed modal attribution."""
import argparse, io, json, platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import brentq
import inspect_population_geometry_v80 as v80
v79,v75,v70,v71,v66,v72=v80.v79,v80.v75,v80.v70,v80.v71,v80.v66,v80.v72
ROOT=Path(__file__).resolve().parents[1]; norm=np.linalg.norm; sha=v79.sha
MAN80='db9331aea33c2320d1a9b855d089f1f89d6200acc1b8ccf2216b3c16f49651cc'
CLASS='FINITE_RADIAL_FROZEN_TRACE_STATIC_MODAL_FILTERING_ATTRIBUTION_DIAGNOSTIC_ONLY'
NAMES='folds vacuum_modes branch_checks transfer attribution signed_channels orientation restart_windows parent_replay mesh_comparison'.split()
OBS=('full_odd','regular_odd','regular_orthogonal_odd')
TERMS=('diagonal_potential','offdiagonal_potential','contrast_diagonal','contrast_offdiagonal','pole_removal','fold_projection')
XI=(.25,.5,1,2,3,4,6,8,10)
def div(a,b):return float(a/b) if b>0 else np.nan
def cosine(a,b):return div(float(a@b),norm(a)*norm(b))
def angle(a,b):return float(np.degrees(np.arccos(np.clip(cosine(a,b),-1,1))))
def forward(q,t,h):
    """v_j=u_j-t*u_{j-1}; v_{M+1}=0, v_j=t*(v_{j+1}+h²*q_j)."""
    v=np.empty_like(q);tail=np.zeros(len(t))
    for j in range(q.shape[1]-1,-1,-1):
        tail=t*(tail+h*h*q[:,j]);v[:,j]=tail
    return v

def propagate(v,t,j,k):
    a=np.zeros(len(t))
    for i in range(j+1,k+1):a=t*a+v[:,i]
    return a

def run(P,R,arch,group,geometry,deltas,out,old):
    _,bl,_,_=v75.family(arch);y,p,phi,md,_=v71.locate_free(P);j=v70.jets(P,y,p,phi,md,order=4);a=md['square_root_factor'];h=P.h;z=(np.arange(P.shape[1])+1)*h;t=P.sh.t
    V=P.sh.V.copy();V*=np.sign(V[np.argmax(abs(V),axis=0),np.arange(V.shape[1])])[None,:];V2=V*V
    base=dict(**group,geometry=geometry);out['folds'].append(dict(**base,h=h,shell_length=P.sh.length,fold_p=p,radial_cells=P.shape[0],axial_cells=P.shape[1]))
    for ch,kappa in enumerate(-np.log(t)/h):out['vacuum_modes'].append(dict(**base,channel=ch,kappa=kappa,step_factor=t[ch]))
    ss=v80.sources(P,R,bl);ss.pop('mix');bs={k:P.K(v[0]) for k,v in ss.items()}
    def state(t):return v70.local_state(P,j,a*t)
    for d in deltas:
        meta=dict(**base,target_delta=d);states=[];anchors={}
        for branch in (-1,1):
            t0=np.sqrt(d);r=branch*brentq(lambda r:p-state(branch*r)[1]-d,.6*t0,1.5*t0,xtol=2e-11,rtol=1e-12);yy,pp,mm,ph,ell,pr,e=state(r);states.append((branch,yy,pp,mm['generalized_gap'],ph,ell,pr,e,P.deriv(yy)))
        De=(states[1][-1]+states[0][-1])/2;Do=(states[1][-1]-states[0][-1])/2;diag=V2.T@De.reshape(P.shape);diag_o=V2.T@Do.reshape(P.shape)
        for key,(f,lo,hi,kind,ch,c) in ss.items():
            fn=norm(f);b=bs[key];records=[]
            for branch,yy,pp,g,ph,ell,pr,e,D in states:
                J=P.J(yy);pole=ph*(ell@b)/g;reg=v70.solve(P,lambda x:J(x)+(1-g)*pr(x),b-pr(b));reg-=pr(reg);full=reg+pole
                residual=P.H(full)-D*full-f
                out['branch_checks'].append(dict(**meta,source=key,branch=branch,gap=g,field_residual=e,target_error=abs(p-pp-d),physical_error=div(norm(residual),fn)))
                records.append((full,reg,pole))
            fo=(records[1][0]-records[0][0])/2;fe=(records[1][0]+records[0][0])/2;ro=(records[1][1]-records[0][1])/2;po=(records[1][2]-records[0][2])/2;proj=phi*(phi@ro);ort=ro-proj
            # The full odd equation has zero direct force. Split its local potential exactly.
            q0=diag*(V.T@fo.reshape(P.shape));q1=V.T@(De*fo).reshape(P.shape)-q0;q2=diag_o*(V.T@fe.reshape(P.shape));qcross=V.T@(Do*fe).reshape(P.shape)-q2
            # Pole and projection terms are bookkeeping corrections, not local physical forcing.
            q3=V.T@P.H(-po).reshape(P.shape);q4=V.T@P.H(-proj).reshape(P.shape)
            fac=np.sqrt(h)*fn; qs=[q/fac for q in (q0,q1,q2,qcross,q3,q4)]; vs=[forward(q,t,h) for q in qs]
            j0=int(np.searchsorted(z,hi-1e-10));
            if j0>=len(z)-1:continue
            ks=sorted(set(min(len(z)-1,j0+max(1,int(round(x/h)))) for x in XI if z[j0]+x<=z[-1]+1e-10))
            # exact source-relative transport on nodes; no interpolation in recurrence
            for obs,u,nterm in zip(OBS,(fo,ro,ort),(4,5,6)):
                modal=V.T@u.reshape(P.shape)/fac;m=dict(**meta,source=key,kind=kind,observable=obs);anchor=modal[:,j0];anchors[(key,obs)]={}
                if kind=='localized':
                    prev=old[(old.Q==group['Q'])&(old.group==group['group'])&(old.geometry==geometry)&(np.isclose(old.target_delta,d))&(old.source==key)&(old.observable==obs)]
                    for zz,rr in prev.groupby('z'):
                        val=v80.slice_at(modal,z,zz)
                        if val is None:continue
                        rr=rr.sort_values('output_channel');ref=rr.coefficient.to_numpy();vv=val[rr.output_channel.to_numpy(dtype=int)];out['parent_replay'].append(dict(**m,z=zz,signed_relative_error=div(norm(vv-ref),norm(ref)),all_gain_relative_error=div(abs(norm(val)-rr.all_channel_gain.iloc[0]),rr.all_channel_gain.iloc[0])))
                # Restart at measured downstream slices: isolate local transfer from accumulated mismatch.
                for start in (0.,2.,4.,6.,8.):
                    jj=j0+int(round(start/h))
                    if jj>=len(z)-1:continue
                    for span in (1.,2.):
                        kk=jj+int(round(span/h))
                        if kk>=len(z):continue
                        aa=modal[:,jj];vv=t**(kk-jj)*aa;act=modal[:,kk];pieces=[propagate(v,t,jj,kk) if i<nterm else np.zeros(len(t)) for i,v in enumerate(vs)];dd=act-vv
                        out['restart_windows'].append(dict(**m,start_xi=(jj-j0)*h,end_xi=(kk-j0)*h,anchor_gain=norm(aa),actual_gain=norm(act),vacuum_relative_error=div(norm(dd),norm(act)),vacuum_angle_deg=angle(act,vv),closure_scaled_error=div(norm(dd-sum(pieces)),norm(vv)+sum(map(norm,pieces))+norm(act)),**{name+'_gain':norm(v) for name,v in zip(TERMS,pieces)}))
                for k in ks:
                    xi=(k-j0)*h;actual=modal[:,k];vac=t**(k-j0)*anchor;con=[propagate(v,t,j0,k) if i<nterm else np.zeros(len(t)) for i,v in enumerate(vs)];recon=vac+sum(con);diff=actual-vac;an=norm(actual);res=norm(actual-recon);den=max(an, norm(vac)+sum(map(norm,con)),1e-300)
                    # No ratio is reported as resolved merely because the recurrence closes.
                    row=dict(**m,xi=xi,z=z[k],anchor_z=z[j0],source_end=hi,actual_gain=an,anchor_gain=norm(anchor),vacuum_gain=norm(vac),vacuum_relative_error=div(norm(diff),an),vacuum_amplitude_error=div(abs(norm(vac)-an),an),vacuum_angle_deg=angle(actual,vac),closure_relative_error=div(res,an),closure_scaled_error=res/den,actual_channel0_fraction=div(actual[0]**2,an**2),vacuum_channel0_fraction=div(vac[0]**2,norm(vac)**2),actual_anchor_angle_deg=angle(actual,anchor),vacuum_anchor_angle_deg=angle(vac,anchor),sign_flip_channels=int(np.count_nonzero((actual*anchor<0)&(abs(actual)>1e-8*an)&(abs(anchor)>1e-8*norm(anchor)))),sign_test_relative_floor=1e-8)
                    out['transfer'].append(row);anchors[(key,obs)][round(xi,10)]=(actual,vac)
                    # signed projection onto the defect: additive, may be negative or >1.
                    for name,v in zip(TERMS,con):out['attribution'].append(dict(**m,xi=xi,term=name,term_gain=norm(v),relative_to_actual=div(norm(v),an),defect_signed_share=div(float(v@diff),norm(diff)**2)))
                    for cc in range(min(6,len(t))):out['signed_channels'].append(dict(**m,xi=xi,channel=cc,anchor=anchor[cc],actual=actual[cc],vacuum=vac[cc],reconstructed=recon[cc],**{name:v[cc] for name,v in zip(TERMS,con)}))
            del records
        for obs in OBS:
            ref=anchors[('original',obs)]
            for key in ('narrow','shifted','broad'):
                for xi,(act,vac) in anchors[(key,obs)].items():
                    if xi not in ref:continue
                    aa,vv=ref[xi];out['orientation'].append(dict(**meta,source=key,observable=obs,xi=xi,actual_cosine=cosine(act,aa),vacuum_cosine=cosine(vac,vv),actual_angle_deg=angle(act,aa),vacuum_angle_deg=angle(vac,vv)))
        print('V81 LEVEL COMPLETE',meta,flush=True)

def compare_mesh(out):
    df=pd.DataFrame(out['transfer']);a=df[df.geometry=='reference'];b=df[df.geometry=='coarse'];keys=['Q','group','experiment','target_delta','source','observable'];
    for key,g in a.groupby(keys):
        mask=np.ones(len(b),bool)
        for k,v in zip(keys,key):mask&=b[k].to_numpy()==v
        for r in b[mask].itertuples():
            rr=g.iloc[np.argmin(abs(g.xi-r.xi))];
            if abs(rr.xi-r.xi)>1e-8:continue
            out['mesh_comparison'].append(dict(**dict(zip(keys,key)),xi=r.xi,reference_vacuum_error=rr.vacuum_relative_error,coarse_vacuum_error=r.vacuum_relative_error,gain_relative_error=div(abs(r.actual_gain-rr.actual_gain),rr.actual_gain),angle_difference_deg=abs(r.vacuum_angle_deg-rr.vacuum_angle_deg)))

def save(out,data,args):
    out.mkdir(parents=True,exist_ok=True);v79.v76.write(out,data);report=dict(classification=CLASS,arguments=vars(args),parent_v80=MAN80,rows={k:len(v) for k,v in data.items()},environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),limitations=['Static matched-linear far closure; no time, energy or causal propagation.','Full odd equation is decomposed into sheet-mean and sheet-contrast potentials, each split into radial diagonal and off-diagonal contributions.','Pole removal and fold projection are nonlocal bookkeeping terms, not physical local interactions.','Anchor snapped to first grid node at or beyond support; compare equal node distances.','All vector norms use all radial channels; signed CSV retains first six. No interval resolution certificate; small defects can be ill-conditioned.','Fixed radial grid; reference and coarser axial grid only.'])
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());df=pd.DataFrame(data['transfer']);(out/'SCIENTIFIC_REPORT.md').write_text('# v81 static modal filtering audit\n\n'+json.dumps(report,indent=2)+'\n\n## Transfer summary (descriptive)\n'+df.groupby(['Q','group','geometry','observable'])[['vacuum_relative_error','vacuum_angle_deg','closure_scaled_error']].agg(['median','max']).to_string()+'\n');(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'))

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parent',default='population_geometry_v58');ap.add_argument('--parent-v74',default='population_geometry_v74');ap.add_argument('--parent-v80',default='population_geometry_v80');ap.add_argument('--out-dir',default='population_geometry_v81');ap.add_argument('--q',nargs='+',type=int,choices=[216,1269],default=[216,1269]);ap.add_argument('--cases',nargs='+',choices=['close90','base'],default=['close90','base']);ap.add_argument('--deltas',nargs='+',type=float,default=[.036,.018,.009,.006]);ap.add_argument('--self-test',action='store_true');args=ap.parse_args();out=Path(args.out_dir);assert not out.exists() or not any(out.iterdir());data={n:[] for n in NAMES}
    if args.self_test:
        arch={n:pd.read_csv(ROOT/'tests/v74_synthetic'/(n+'.csv')) for n in v75.ARCH};old=pd.read_csv(ROOT/'tests/v80_synthetic/signed_kernel.csv');R=np.linspace(1.,4.,6);gaps,V=np.linalg.eigh(np.diag([.10,.15,.25,.4,.6,.8])+np.diag([-0.025]*5,1)+np.diag([-0.025]*5,-1));trace=np.array([.1,.035,.02,.012,.008,.004]);group=dict(Q=0,group='synthetic',experiment='frozen_trace')
        for geo,h in [('reference',.1),('coarse',.2)]:
            P=v71.make_problem(V,gaps,np.sqrt(h)*np.ones(6),h,12.,trace,2.,trace);run(P,R,arch,group,geo,[.036,.024,.012] if geo=='reference' else [.036],data,old)
        compare_mesh(data);assert max(r['closure_scaled_error'] for r in data['transfer'])<1e-6;assert max(r['closure_scaled_error'] for r in data['restart_windows'])<1e-6;assert max(r['physical_error'] for r in data['branch_checks'])<1e-7;assert max(r['signed_relative_error'] for r in data['parent_replay'])<1e-6;save(out,data,args);print('V81 SELF TEST PASS',flush=True);return
    old=v79.auth(args.parent_v80,80,MAN80,['signed_kernel'])['signed_kernel'];prev74=v75.auth74(args.parent_v74);parent=v66.v65.v59.Parent(args.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')));mf=(ROOT/'PARENT_V71_OUTPUT_SHA256.txt').read_bytes();assert sha(mf)==v72.MAN71;expected={n:h for h,n in (l.split('  ',1) for l in mf.decode().splitlines())};assert sha((ROOT/'PARENT_V71_FROZEN_FOLDS.csv').read_bytes())==expected['folds.csv'];seed=pd.read_csv(ROOT/'PARENT_V71_FROZEN_FOLDS.csv')
    assert len(set(args.deltas))==len(args.deltas) and all(0<d<=.036 for d in args.deltas)
    for q in args.q:
        for case in args.cases:
            group=dict(Q=q,group=case,experiment='frozen_trace');arch=v75.subset(prev74,q,case);ref=seed.query('Q==@q and group==@case and grid=="h"').iloc[0];row,b,r,x=v66.v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);assert abs(lam-ref.multiplier)<1e-10;mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));h=b.dz
            for geo,hh,ds in [('reference',h/4,args.deltas),('coarse',h/2,[max(args.deltas)])]:
                w=b.w[:,0]*np.sqrt(hh/h);P=v71.make_problem(V,mu-lam,w,hh,float(ref.shell_length)-hh*1e-8,np.asarray(r[:,-1],float),float(ref.radius_scale),np.asarray(x[:,-1],float));run(P,b.R,arch,group,geo,ds,data,old);del P
            out.mkdir(parents=True,exist_ok=True);v79.v76.write(out,data)
    compare_mesh(data);save(out,data,args);print('V81 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
