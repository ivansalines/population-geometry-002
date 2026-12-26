#!/usr/bin/env python3
"""Taylor jets at a simple fold and deterministic common physical forcing transport."""
import argparse, hashlib, io, json, platform, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
import inspect_population_geometry_v69 as v69
v68=v69.v68; v67=v69.v67; v66=v69.v66
norm=np.linalg.norm
ROOT=Path(__file__).resolve().parents[1]
MAN69='c1e51c3c8759f57ef73f1951053f08b3cd3451e2f2989c9ab912ce341e44618e'
CLASS='FINITE_SHELL_HIGHER_DUAL_JET_COMMON_SOURCE_DIAGNOSTIC_ONLY'
sha=lambda x:hashlib.sha256(x).hexdigest()

def auth69(path):
    p=Path(path); z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v69/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==MAN69,'v69 manifest mismatch'
        for l in m.decode().splitlines():
            h,n=l.split('  ',1);assert sha(read(n))==h,n
        print('V70 V69 AUTHENTICATED',len(m.splitlines()),flush=True)
        return pd.read_csv(io.BytesIO(read('fold_derivatives.csv')))
    finally:
        if z:z.close()

def solve(P,A,b):
    scale=norm(b)
    if scale==0:return np.zeros_like(b)
    return scale*v69.solve(P,A,b/scale,tol=2e-11)
def poly_eval(cs,z):
    r=np.zeros_like(cs[0]);
    for c in cs[::-1]:r=r*z+c
    return r

def jets(P,y0,p0,phi0,md,order=4):
    """Ordinary Taylor coefficients, not raw derivatives. Coordinate z=phi0·(y-y0).
    Bordered field recursion; eigenvector fixed overlap gauge; convert to Euclidean unit gauge.
    """
    ell0,h,proj=v68.projector(P,phi0);g0=md['generalized_gap'];J=P.J(y0)
    A=lambda x:np.r_[J(x[:-1])-P.l*x[-1],phi0@x[:-1]]
    B=lambda x:J(x)-g0*x+proj(x)
    W=np.broadcast_to(P.scale/P.w,P.shape).ravel();C2=(1-1.5*P.rho(y0)).ravel()*W;C3=-.5*W**2
    ys=[y0];ps=[float(p0)];vs=[phi0];gs=[float(g0)];Ds=[P.deriv(y0)];rows=[]
    for n in range(1,order+1):
        q=sum((ys[i]*ys[n-i] for i in range(1,n)),start=np.zeros(P.n))
        c=sum((ys[i]*ys[j]*ys[n-i-j] for i in range(1,n) for j in range(1,n-i)),start=np.zeros(P.n))
        rhs=np.r_[P.K(C2*q+C3*c),float(n==1)]
        ans=solve(P,A,rhs);ys.append(ans[:-1]);ps.append(float(ans[-1]));Ds.append(2*C2*ys[n]+3*C3*q)
        e=P.K(sum((Ds[j]*vs[n-j] for j in range(1,n+1)),start=np.zeros(P.n)))+sum((gs[j]*vs[n-j] for j in range(1,n)),start=np.zeros(P.n))
        gn=-float(ell0@e);gs.append(gn);r=e+gn*phi0
        vn=solve(P,B,r);vn-=phi0*(phi0@vn);vs.append(vn)
        rows.append(dict(order=n,field_coefficient_norm=norm(ys[n]),parameter_coefficient=ps[n],gap_coefficient=gn,right_fixed_gauge_norm=norm(vn),field_jet_residual=norm(A(ans)-rhs),eigen_jet_residual=norm(J(vn)-g0*vn-r),right_gauge_error=abs(phi0@vn)))
    # ell(z)=||v(z)|| H v(z)/(v(z)^T H v(z)); normalized right phi=v/||v||.
    hs=[P.H(v) for v in vs];m=[sum(vs[i]@vs[n-i] for i in range(n+1)) for n in range(order+1)];d=[sum(vs[i]@hs[n-i] for i in range(n+1)) for n in range(order+1)]
    a=[np.sqrt(m[0])];es=[a[0]*hs[0]/d[0]];us=[vs[0]/a[0]]
    for n in range(1,order+1):
        a.append((m[n]-sum(a[i]*a[n-i] for i in range(1,n)))/(2*a[0]))
        es.append((sum((a[i]*hs[n-i] for i in range(n+1)),start=np.zeros(P.n))-sum((d[i]*es[n-i] for i in range(1,n+1)),start=np.zeros(P.n)))/d[0])
        us.append((vs[n]-sum((a[i]*us[n-i] for i in range(1,n+1)),start=np.zeros(P.n)))/a[0])
        rows[n-1].update(dual_coefficient_norm=norm(es[n]),unit_right_coefficient_norm=norm(us[n]),dual_pairing_coefficient_error=abs(sum(es[i]@us[n-i] for i in range(n+1))),unit_norm_coefficient_error=abs(sum(us[i]@us[n-i] for i in range(n+1))))
    return dict(y=ys,p=ps,g=gs,ell=es,phi=us,rows=rows)

def local_state(P,jet,z):
    y0=jet['y'][0];phi0=jet['phi'][0];p0=jet['p'][0]
    y=poly_eval(jet['y'],z);p=float(poly_eval(jet['p'],z));x=np.r_[y,p]
    def residual(x):return np.r_[P.F(x[:-1],x[-1]),phi0@(x[:-1]-y0)-z]
    for i in range(12):
        f=residual(x);e=norm(f)
        if e<3e-13:break
        J=P.J(x[:-1]);A=lambda v:np.r_[J(v[:-1])-P.l*v[-1],phi0@v[:-1]]
        step=solve(P,A,-f);x+=step
    else:raise RuntimeError('fixed coordinate Newton failed')
    md,phi=P.mode(x[:-1],phi0);assert phi is not None
    if phi@phi0<0:phi=-phi
    ell,_,proj=v68.projector(P,phi)
    return x[:-1],float(x[-1]),md,phi,ell,proj,e

def bank(P,R):
    # Identical analytic force profiles in physical radius and distance from trace plane.
    # Compact support in axial coordinate [0,8] from trace plane; no random arrays or grid-size-dependent basis.
    r=np.asarray(R)[:,None];z=(np.arange(P.shape[1])[None,:]+1)*P.h
    centers=np.linspace(float(R[0]),float(R[-1]),6);width=max((centers[-1]-centers[0])/5, .1)
    # Use common physical constants for actual grids (R extrema identical for axial refinement).
    env=np.maximum(1-z/8.,0)**4
    profiles=[];forces=[]
    for c in centers:
        radial=np.exp(-.5*((r-c)/width)**2)
        for j in range(3):
            f=(P.w*radial*env*(z/8.)**j).ravel();forces.append(f);profiles.append(P.K(f))
    return np.column_stack(profiles),np.column_stack(forces)

def select_coeff(rows,anchor,rtol=1e-9):
    C=np.asarray(rows,float).reshape(-1,len(anchor));length=np.linalg.norm(C,axis=1);keep=length>1e-25
    C=C[keep]/length[keep,None]
    if len(C):
        _,s,V=np.linalg.svd(C,full_matrices=False);rank=int(np.sum(s>rtol*s[0]));v=V[:rank];a=anchor-v.T@(v@anchor)
    else:s=np.array([]);rank=0;a=anchor.copy()
    if norm(a)<1e-8:raise RuntimeError('anchor exhausted by constraints')
    a/=norm(a)
    return a,rank,s,float(norm(C@a))

def prepare(P,ref,R,meta):
    y,p,phi,md,fold=v68.locate(P,ref);j=jets(P,y,p,phi,md)
    B,F=bank(P,R);C=np.stack([e@B for e in j['ell']]);a=md['square_root_factor']
    for k in range(1,5):
        E=np.stack(j['ell'][:k]);E=E/np.maximum(np.linalg.norm(E,axis=1)[:,None],1e-300);sv=np.linalg.svd(E,compute_uv=False);rank=int(np.sum(sv>1e-9*sv[0]));j['rows'][k-1].update(dual_jet_rank=rank,full_space_nullity=int(P.n-rank),dual_jet_min_singular=float(sv[-1]),dual_jet_max_singular=float(sv[0]))
    return dict(P=P,jet=j,B=B,F=F,C=C,a=a,meta=meta,fold=dict(**fold,coordinate_gap_slope=j['g'][1],v69_coordinate_gap_prediction=j['g'][1]*a,fold_p_linear_coefficient=j['p'][1],fold_p_quadratic_coefficient=j['p'][2],normal_form_coefficient_error=abs(j['p'][2]+1/a**2),bank_columns=B.shape[1]))

def scan_group(items,deltas):
    out={n:[] for n in ['fold_jets','jet_coefficients','source_constraints','source_coefficients','transport_response','jet_validation','scaling_fits']}
    ref=items[0];anchor=np.cos(np.arange(ref['B'].shape[1])*1.13+.3);anchor/=norm(anchor)
    specs=[]
    for k in range(5):
        for method in ('reference','joint') if k else ('reference',):
            used=items if method=='joint' else [ref]
            rows=[row for it in used for row in it['C'][:k]]
            c,rank,s,res=select_coeff(rows,anchor)
            name=f'{method}_k{k}';specs.append((name,k,method,c,rank,s,res))
            out['source_coefficients'].extend(dict(**ref['meta'],source=name,conditions=k,construction=method,coefficient_index=i,coefficient=float(x),constraint_rank=rank,bank_nullity=len(c)-rank,smallest_retained_singular=float(s[rank-1]) if rank else np.nan,largest_singular=float(s[0]) if len(s) else np.nan,normalized_constraint_residual=res) for i,x in enumerate(c))
    for it in items:
        P,j,B,F,C,meta=map(it.get,['P','jet','B','F','C','meta']);a=it['a'];out['fold_jets'].append(dict(**meta,**it['fold']));out['jet_coefficients'].extend(dict(**meta,**r) for r in j['rows'])
        sources={}
        for name,k,method,c,rank,s,res in specs:
            raw=B@c;b=raw/norm(raw);couplings=np.array([e@b for e in j['ell']]);sources[name]=(k,b,couplings)
            # Physical force L2 in quadrature; same analytic coefficients are never reprojected in target.
            out['source_constraints'].append(dict(**meta,source=name,conditions=k,construction=method,source_norm=norm(raw),physical_force_weighted_norm=norm(F@c),**{f'ell{i}_coupling':float(x) for i,x in enumerate(couplings)},cancelled_max=float(max(abs(couplings[:k]),default=0.)),leading_predicted_pole_coefficient=float(couplings[k]/j['g'][1])))
        # Independent local correction, not a transported source: use only to validate Taylor jets.
        for delta_target in deltas:
            for branch in (-1,1):
                z=branch*a*np.sqrt(delta_target);y,p,md,phi,ell,proj,e=local_state(P,j,z);g=md['generalized_gap'];delta=j['p'][0]-p
                assert delta>0 and abs(g)>1e-9
                J=P.J(y);A=lambda x:J(x)+(1-g)*proj(x)
                base=dict(**meta,branch=branch,z=z,delta_target=delta_target,delta_p=delta,gap=g,field_residual=e,mode_residual=md['mode_residual'])
                for order in range(1,5):
                    out['jet_validation'].append(dict(**base,order=order,field_error=norm(y-poly_eval(j['y'][:order+1],z)),parameter_error=abs(p-poly_eval(j['p'][:order+1],z)),dual_error=norm(ell-poly_eval(j['ell'][:order+1],z)),gap_error=abs(g-poly_eval(j['g'][:order+1],z))))
                for name,(k,b,c) in sources.items():
                    coupling=float(ell@b);pole=coupling/g;regular=solve(P,A,b-proj(b));regular-=proj(regular)
                    # Conservative numerical warning, NOT a certified bound: measured jet/mode residual scales.
                    floor=max(5e-12,10*norm(J(phi)-g*phi),10*abs(j['g'][0]))*max(norm(ell),1.)
                    direct_error=np.nan
                    if delta_target==min(deltas) and name in ('reference_k0','joint_k4'):
                        direct=solve(P,J,b);direct_error=norm(direct-(phi*pole+regular))/max(norm(direct),1e-300)
                    pred=float(poly_eval(c,z));lead=float(c[k]/j['g'][1]*z**(k-1));
                    out['transport_response'].append(dict(**base,source=name,conditions=k,coupling=coupling,signed_pole=pole,pole_gain=abs(pole),regular_gain=norm(regular),full_gain=norm(phi*pole+regular),regular_residual=norm(J(regular)-(b-proj(b))),direct_reconstruction_error=direct_error,jet_coupling_prediction=pred,leading_pole_prediction=lead,lower_order_leakage_prediction=float(poly_eval(c[:k],z)/g) if k else 0.,coupling_resolution_proxy=floor,resolved=bool(abs(coupling)>floor),leading_coefficient_resolved=bool(abs(c[k]*z**k)>floor)))
        df=pd.DataFrame([r for r in out['transport_response'] if all(r[x]==meta[x] for x in ('Q','case','shell_length'))]);
        for (name,branch),g in df.groupby(['source','branch']):
            h=g[g.resolved & (g.pole_gain>0)].sort_values('delta_p');n=len(h);slope=float(np.polyfit(np.log(h.delta_p),np.log(h.pole_gain),1)[0]) if n>=3 else np.nan
            out['scaling_fits'].append(dict(**meta,source=name,branch=int(branch),conditions=int(g.conditions.iloc[0]),resolved_points=n,expected_exponent=(int(g.conditions.iloc[0])-1)/2,measured_exponent=slope,smallest_resolved_delta=float(h.delta_p.min()) if n else np.nan))
    return out

def selftest():
    sh=v66.Shell(np.eye(2),np.array([.95,.85]),np.ones(2),.2,12.)
    P=v67.Problem(sh,np.array([.1,.03]),2.,np.array([.2,-.01]));y,p,phi,md,_=v68.locate(P,.5155308720853735);j=jets(P,y,p,phi,md)
    ell,ell1,_,g1,_=v69.derivatives(P,y,phi,md);a=md['square_root_factor'];assert norm(j['ell'][1]*a-ell1)/norm(ell1)<1e-7;assert abs(j['g'][1]*a-g1)<1e-7
    errs=[]
    for z in [.02,.01,.005]:
        _,_,_,_,el,_,_=local_state(P,j,z);errs.append([norm(el-poly_eval(j['ell'][:k+1],z)) for k in range(1,5)])
    assert max(r['eigen_jet_residual'] for r in j['rows'])<1e-8;assert errs[0][-1]<errs[0][0]*1e-3
    items=[prepare(P,.5155308720853735,np.array([1.,2.]),dict(Q=0,case='synthetic',shell_length=sh.length,group='synthetic'))]
    sh2=v66.Shell(np.eye(2),np.array([.95,.85]),np.ones(2),.2,12.2)
    P2=v67.Problem(sh2,np.array([.1,.03]),2.,np.array([.2,-.01]));items.append(prepare(P2,.5152404728786619,np.array([1.,2.]),dict(Q=0,case='synthetic',shell_length=sh2.length,group='synthetic')))
    result=scan_group(items,[1e-2,1e-3,1e-4]);assert len(result['transport_response'])==108
    assert max(r['direct_reconstruction_error'] for r in result['transport_response'] if np.isfinite(r['direct_reconstruction_error']))<1e-6
    print('V70 SELF TEST PASS',json.dumps(dict(dual_jet_errors=errs,first_dual_relative_error=norm(j['ell'][1]*a-ell1)/norm(ell1),first_gap_error=abs(j['g'][1]*a-g1),max_eigen_jet_residual=max(r['eigen_jet_residual'] for r in j['rows']),max_transported_reference_residual=max(r['cancelled_max'] for r in result['source_constraints'] if r['construction']=='reference'),max_joint_constraint_residual=max(r['cancelled_max'] for r in result['source_constraints'] if r['construction']=='joint'),max_direct_reconstruction=max(r['direct_reconstruction_error'] for r in result['transport_response'] if np.isfinite(r['direct_reconstruction_error'])))),flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for n in ('58','66','67','68','69'):ap.add_argument('--parent' if n=='58' else '--parent-v'+n,default='population_geometry_v'+n)
    ap.add_argument('--out-dir',default='population_geometry_v70');ap.add_argument('--q',nargs='+',type=int,choices=[216,1269],default=[216,1269]);ap.add_argument('--cases',nargs='+',choices=v66.CASES,default=v66.CASES);ap.add_argument('--shell-lengths',nargs='+',type=float,default=[40.,50.]);ap.add_argument('--deltas',nargs='+',type=float,default=[1e-2,3e-3,1e-3,3e-4,1e-4,3e-5,1e-5,1e-6]);ap.add_argument('--self-test',action='store_true');a=ap.parse_args();selftest()
    if a.self_test:return
    assert all(1e-6<=d<=.01 for d in a.deltas)
    parent69=auth69(a.parent_v69);v69.auth68(a.parent_v68);folds=v68.auth67(a.parent_v67);_,fit,_=v67.auth66(a.parent_v66);parent=v66.v65.v59.Parent(a.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')))
    for frame,required,label in ((folds,('Q','case','shell_length','p_real','p_imag'),'v67 folds.csv'),(parent69,('Q','case','shell_length','fold_p','gap_slope'),'v69 fold_derivatives.csv'),(fit,('Q','case','observable','window','radius_estimate'),'v66 radius_fits.csv')):
        missing=set(required)-set(frame.columns)
        if missing:raise RuntimeError(f'{label}: missing columns {sorted(missing)}')
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True);data={}
    groups=[[c] for c in a.cases if c not in ('base','axial2')];last=[c for c in ('base','axial2') if c in a.cases];groups+=([last] if last else [])
    for q in a.q:
        for cases in groups:
            items=[]
            for case in cases:
                row,b,r,x=v66.v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));t=np.exp(-2*np.arcsinh(b.dz*np.sqrt(mu-lam)/2));w=b.w[:,0];trace=np.asarray(r[:,-1]*w,float)
                R=float(fit.query('Q==@q and case==@case and observable=="field_face" and window==8').iloc[0].radius_estimate)
                for length in a.shell_lengths:
                    sh=v66.Shell(V,t,w,b.dz,length);P=v67.Problem(sh,trace,R,np.asarray(x[:,-1]*w,float));fr=folds[(folds.Q==q)&(folds.case==case)&np.isclose(folds.shell_length,sh.length)];pr=parent69[(parent69.Q==q)&(parent69.case==case)&np.isclose(parent69.shell_length,sh.length)];assert len(fr)==len(pr)==1
                    if abs(float(fr.iloc[0]['p_imag']))>1e-12 or not np.isclose(float(fr.iloc[0]['p_real']),float(pr.iloc[0]['fold_p']),rtol=0.,atol=2e-8):raise RuntimeError('v67/v69 real fold mismatch')
                    meta=dict(Q=q,case=case,L=float(b.z[-1]+b.dz/2),dz=b.dz,shell_length=sh.length,group='+'.join(cases),radius_v66=R,multiplier=lam)
                    it=prepare(P,float(fr.iloc[0]['p_real']),b.R,meta);it['fold']['v69_gap_slope']=float(pr.iloc[0].gap_slope);it['fold']['v69_gap_slope_error']=abs(it['fold']['v69_coordinate_gap_prediction']-float(pr.iloc[0].gap_slope));items.append(it)
                    print('V70 JETS',q,case,sh.length,'v69 gap error',it['fold']['v69_gap_slope_error'],flush=True)
            result=scan_group(items,a.deltas)
            for name,rows in result.items():data.setdefault(name,[]).extend(rows);pd.DataFrame(data[name]).to_csv(out/(name+'.csv'),index=False)
            print('V70 GROUP COMPLETE',q,cases,len(result['transport_response']),flush=True)
            del items,result
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    df=pd.DataFrame(data['transport_response']);fig,axes=plt.subplots(1,2,figsize=(12,5),layout='constrained')
    for q,ax in zip(a.q,axes):
        for name,g in df[(df.Q==q)&df.resolved].groupby('source'):
            m=g.groupby('delta_target').pole_gain.median();ax.loglog(m.index,m.values,'.-',label=name)
        ax.set(title=f'Q{q}',xlabel='Target distance from fold',ylabel='Resolved pole gain');ax.grid(alpha=.2);ax.legend(fontsize=7)
    fig.savefig(out/'higher_compensation.png',dpi=150);plt.close(fig)
    fits=pd.DataFrame(data['scaling_fits']);report=dict(classification=CLASS,arguments=vars(a),parent_v69=MAN69,rows={k:len(v) for k,v in data.items()},environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),limitations=['Finite shell, fixed multiplier; coordinate-local Taylor jets, not global nonlinear stability.','Common deterministic physical forcing is an analytic probe bank relative to the exterior face, not a uniquely prescribed experimental perturbation.','Source projection uses finite-dimensional bank; joint compensation is constructed, not spontaneous.','Resolution proxy is heuristic, not certified; unresolved points excluded from fits.','No claim that all coefficients of a dark source vanish or that a high-order bound persists away from fold.'])
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# V70 higher-order compensation\n\n'+json.dumps(report,indent=2)+'\n\n## Resolved fit summary\n\n'+fits.groupby(['Q','source'])[['resolved_points','measured_exponent']].agg(['min','median','max']).to_string()+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V70 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
