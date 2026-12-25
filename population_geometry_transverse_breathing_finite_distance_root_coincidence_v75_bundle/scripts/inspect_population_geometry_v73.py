#!/usr/bin/env python3
"""Replay v72 sources; exact scalar parity attribution and refined numerator roots."""
import argparse, io, json, hashlib, zipfile, platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import brentq
import inspect_population_geometry_v72 as v72
v71,v70,v66=v72.v71,v72.v70,v72.v66
norm=np.linalg.norm
ROOT=Path(__file__).resolve().parents[1]
MAN72='2c98d3dd5aac5c044afc971ab9f0b3809e90b46a48315e89283f71677f060eb4'
CLASS='FINITE_RADIAL_FROZEN_TRACE_TWO_SHEET_NUMERATOR_PARITY_DIAGNOSTIC_ONLY'
NAMES='folds jets replay parity roots separation separation_fits'.split()
sha=lambda x:hashlib.sha256(x).hexdigest()

def auth72(path):
    p=Path(path); z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v72/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==MAN72,'v72 manifest mismatch'
        for l in m.decode().splitlines():
            h,n=l.split('  ',1);assert sha(read(n))==h,n
        data={n:pd.read_csv(io.BytesIO(read(n+'.csv'))) for n in ('folds','source_coefficients','crossover_design','crossover_response')}
        validate(data);print('V73 V72 AUTHENTICATED',len(m.splitlines()),flush=True);return data
    finally:
        if z:z.close()

def validate(d):
    for k,fields in {'folds':'Q group experiment grid fold_p dz shell_length square_root_factor','source_coefficients':'Q group experiment source index coefficient','crossover_design':'Q group experiment source kind t0_coupling t4_coupling force_norm predicted_extremum_delta','crossover_response':'Q group experiment source branch delta_target delta_p t gap signed_pole resolved resolution_floor'}.items():
        assert set(fields.split())<=set(d[k]),k

def subset(data,q,case):
    return {k:d[(d.Q==q)&(d.group==case)&(d.experiment=='frozen_trace')].copy() for k,d in data.items()}

def run(P,R,arch,group,out):
    y,p,phi,md,fold=v71.locate_free(P);ref=arch['folds'].query('grid=="h4"').iloc[0];assert abs(p-ref.fold_p)<2e-8,'fold replay mismatch'
    B,F=v70.bank(P,R);G=F.T@F;del F
    design=arch['crossover_design'].query('kind=="controlled"').set_index('source');sources={}
    for name in design.index:
        sc=arch['source_coefficients'].query('source==@name').sort_values('index');assert list(sc['index'])==list(range(B.shape[1]));sources[name]=sc.coefficient.to_numpy()
    # Align fold eigenvector (and hence local coordinate) to the archived injection gauge.
    orient='inject_0_opposite';c=sources[orient];f=np.sqrt(c@G@c);ell0=v70.v68.projector(P,phi)[0];n0=float((ell0@B)@c/f);old=float(design.loc[orient,'t0_coupling']);assert abs(old)>1e-12
    if n0*old<0:phi=-phi
    j=v70.jets(P,y,p,phi,md,order=6);a=md['square_root_factor'];assert abs(a/ref.square_root_factor-1)<1e-6
    C=np.stack([e@B for e in j['ell']])*a**np.arange(7)[:,None];g=np.asarray(j['g'])*a**np.arange(7);pp=np.asarray(j['p'])*a**np.arange(7);d3=-pp[3]
    packed={}
    for name,c in sources.items():
        f=float(np.sqrt(c@G@c));n=C@c/f;old=design.loc[name];assert abs(f/old.force_norm-1)<1e-7,'force norm replay mismatch';assert abs(n[4]-old.t4_coupling)<max(1e-8,abs(old.t4_coupling)*1e-5),'quartic coefficient mismatch';assert abs(n[0]-old.t0_coupling)<1e-8,'injection mismatch'
        packed[name]=(c,f,n,norm(B@c)/f)
        for k in range(7):out['jets'].append(dict(**group,source=name,order=k,numerator=n[k],gap=g[k],parameter=pp[k],field_jet_residual=j['rows'][k-1]['field_jet_residual'] if k else None,eigen_jet_residual=j['rows'][k-1]['eigen_jet_residual'] if k else None))
    out['folds'].append(dict(**group,fold_p=p,archived_fold_p=float(ref.fold_p),square_root_factor=a,delta_cubic=d3,delta_quadratic=-pp[2],gap_fold=g[0],max_jet_residual=max(max(r['field_jet_residual'],r['eigen_jet_residual']) for r in j['rows'])))
    cache={}
    def state(t):
        t=float(t)
        if t not in cache:
            y1,p1,md1,ph,ell,_,e=v70.local_state(P,j,a*t);gap=md1['generalized_gap'];delta=p-p1
            if delta<=0 or abs(gap)<1e-9:raise RuntimeError('invalid local state')
            floor=max(5e-12,10*norm(P.J(y1)(ph)-gap*ph),10*abs(g[0]))*max(norm(ell),1.)
            cache[t]=(delta,gap,ell@B,floor,e)
        return cache[t]
    def response(name,t):
        delta,gap,ellB,floor,e=state(t);c,f,n,bnorm=packed[name];N=float(ellB@c/f);return delta,gap,N,floor*bnorm,e
    oldr=arch['crossover_response'];oldr=oldr[oldr.source.isin(packed)];nodes=sorted(set(abs(oldr.t)))
    for r in nodes:
        for name,(c,f,n,bnorm) in packed.items():
            dp,gp,np_,fp,ep=response(name,r);dm,gm,nm,fm,em=response(name,-r)
            Ne=(np_+nm)/2;No=(np_-nm)/2;Re=(1/gp+1/gm)/2;Ro=(1/gp-1/gm)/2;pe=(np_/gp+nm/gm)/2;po=(np_/gp-nm/gm)/2
            out['parity'].append(dict(**group,source=name,abs_t=r,delta_plus=dp,delta_minus=dm,N_even=Ne,N_odd=No,inv_gap_even=Re,inv_gap_odd=Ro,pole_even=pe,pole_odd=po,even_from_gap=Ne*Re,even_from_numerator=No*Ro,odd_from_even_numerator=Ne*Ro,odd_from_odd_numerator=No*Re,closure_error=max(abs(pe-Ne*Re-No*Ro),abs(po-Ne*Ro-No*Re)),numerator_even_jet=sum(n[k]*r**k for k in (0,2,4,6)),numerator_odd_jet=sum(n[k]*r**k for k in (1,3,5)),even_floor=(fp/abs(gp)+fm/abs(gm))/2,odd_numerator_floor=(fp+fm)/2))
            for b,d,gap,N,fl in [(1,dp,gp,np_,fp),(-1,dm,gm,nm,fm)]:
                orig=oldr[(oldr.source==name)&(oldr.branch==b)&np.isclose(abs(oldr.t),r,rtol=1e-12,atol=1e-15)];assert len(orig)==1
                out['replay'].append(dict(**group,source=name,branch=b,t=b*r,delta=d,gap=gap,numerator=N,numerator_floor=fl,pole=N/gap,archived_pole=float(orig.iloc[0].signed_pole),pole_difference=N/gap-float(orig.iloc[0].signed_pole),numerator_jet_error=N-float(v70.poly_eval(n,b*r)),resolved=abs(N)>fl))
    def model_root(n,b,r0,order):
        f=lambda r:float(v70.poly_eval(n[:order+1],b*r));lo=.5*r0;hi=1.5*r0
        return brentq(f,lo,hi,xtol=1e-13) if f(lo)*f(hi)<0 else None
    for name,(c,f,n,bnorm) in packed.items():
        if not name.endswith('_opposite'):continue
        r0=abs(n[0]/n[4])**.25;pair={}
        for b in (-1,1):
            rr=[]
            for r in nodes:
                d,gap,N,fl,_=response(name,b*r)
                if abs(N)>fl:rr.append((r,N))
            brackets=[(l[0],h[0]) for l,h in zip(rr,rr[1:]) if l[1]*h[1]<0]
            row=dict(**group,source=name,branch=b,symmetric_t=r0,symmetric_delta=r0*r0,brackets=len(brackets),status='NO_RESOLVED_BRACKET')
            if brackets:
                lo,hi=min(brackets,key=lambda x:abs(np.log(np.sqrt(x[0]*x[1])/r0)));func=lambda r:response(name,b*r)[2];r=brentq(func,lo,hi,xtol=1e-10,rtol=1e-12);d,gap,N,fl,e=response(name,b*r)
                h=min(r*.002,(hi-lo)*.05);slope=(func(r+h)-func(r-h))/(2*h);unc=fl/max(abs(slope),1e-300);dp=response(name,b*(r+h))[0];dm=response(name,b*(r-h))[0];du=abs(dp-dm)/(2*h)*unc
                row.update(status='BRACKETED_NUMERICAL_ROOT',abs_t=r,delta=d,numerator=N,numerator_floor=fl,gap=gap,bracket_lo=lo,bracket_hi=hi,slope=slope,t_uncertainty_proxy=unc,delta_uncertainty_proxy=du,field_residual=e,jet4_root=model_root(n,b,r0,4),jet5_root=model_root(n,b,r0,5),jet6_root=model_root(n,b,r0,6))
                pair[b]=row
            out['roots'].append(row)
        if len(pair)==2:
            m,q=pair[-1],pair[1];rm,rp=m['abs_t'],q['abs_t'];dm,dp=m['delta'],q['delta'];dpm=state(rm)[0];dmp=state(-rp)[0]
            shape=.5*((dp-dpm)+(dmp-dm));coord=.5*((dp-dmp)+(dpm-dm));mean=(dp+dm)/2;diff=dp-dm;u=m['delta_uncertainty_proxy']+q['delta_uncertainty_proxy'];prednum=-(n[5]/n[4])*r0;predcoord=2*d3*r0
            # General first-order odd-numerator perturbation around the symmetric quartic root.
            odd=sum(n[k]*r0**k for k in (1,3,5));predfull=-odd/(n[4]*r0**4)
            out['separation'].append(dict(**group,source=name,symmetric_delta=r0*r0,delta_mean=mean,delta_minus=dm,delta_plus=dp,signed_delta_split=diff,relative_split=diff/mean,relative_t2_split=(rp*rp-rm*rm)/((rp*rp+rm*rm)/2),shape_split=shape,coordinate_split=coord,closure_error=abs(diff-shape-coord),relative_shape=shape/mean,relative_coordinate=coord/mean,leading_n5_relative=prednum,leading_odd_jet_relative=predfull,leading_coordinate_relative=predcoord,leading_total_relative=predfull+predcoord,delta_uncertainty_proxy=u,split_resolved=abs(diff)>3*u))
    d=pd.DataFrame([x for x in out['separation'] if all(x[k]==v for k,v in group.items())]);
    if len(d):
        h=d[d.split_resolved];h=h[h.relative_split.abs()>0];slope=float(np.polyfit(np.log(h.delta_mean),np.log(abs(h.relative_split)),1)[0]) if len(h)>=3 else None
        out['separation_fits'].append(dict(**group,pairs=len(d),resolved_pairs=len(h),relative_split_exponent=slope,expected_exponent=.5))
    print('V73 GROUP COMPLETE',group,'states',len(cache),'pairs',len(d),flush=True)

def selftest():
    data={n:pd.read_csv(ROOT/'tests/v72_synthetic'/(n+'.csv')) for n in ('folds','source_coefficients','crossover_design','crossover_response')};validate(data)
    R=np.linspace(1.,4.,6);gaps,V=np.linalg.eigh(np.diag([.10,.15,.25,.4,.6,.8])+np.diag([-0.025]*5,1)+np.diag([-0.025]*5,-1));trace=np.array([.1,.035,.02,.012,.008,.004]);h=.1;P=v71.make_problem(V,gaps,np.sqrt(h)*np.ones(6),h,12.,trace,2.,trace);out={n:[] for n in NAMES};run(P,R,data,dict(Q=0,group='synthetic',experiment='frozen_trace'),out)
    assert out['separation'] and max(x['closure_error'] for x in out['separation'])<1e-12
    assert max(x['closure_error'] for x in out['parity'])<1e-10
    print('V73 SELF TEST PASS',json.dumps(dict(rows={k:len(v) for k,v in out.items()},max_parity_closure=max(x['closure_error'] for x in out['parity']),max_root_split_closure=max(x['closure_error'] for x in out['separation']),max_replay_difference=max(abs(x['pole_difference']) for x in out['replay']),fits=out['separation_fits'])),flush=True);return out

def write(out,data):
    for k,v in data.items():
        if v:pd.DataFrame(v).to_csv(out/(k+'.csv'),index=False)

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parent',default='population_geometry_v58');ap.add_argument('--parent-v72',default='population_geometry_v72');ap.add_argument('--out-dir',default='population_geometry_v73');ap.add_argument('--q',nargs='+',type=int,choices=[216,1269],default=[216,1269]);ap.add_argument('--cases',nargs='+',choices=['close90','base'],default=['close90','base']);ap.add_argument('--self-test',action='store_true');ap.add_argument('--synthetic-output');a=ap.parse_args()
    if a.self_test:
        data=selftest()
        if a.synthetic_output:
            o=Path(a.synthetic_output);o.mkdir(parents=True,exist_ok=True);write(o,data)
        return
    assert len(set(a.q))==len(a.q) and len(set(a.cases))==len(a.cases)
    parent72=auth72(a.parent_v72);parent=v66.v65.v59.Parent(a.parent);parent.authenticate();table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')));data={n:[] for n in NAMES};out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    # v72 archived fold table does not carry radius_scale; reconstruct from authenticated v58 seed and v66 radius convention? Use authenticated v71 fold input values, supplied in the bundle as a small exact extract.
    m=(ROOT/'PARENT_V71_OUTPUT_SHA256.txt').read_bytes();assert sha(m)==v72.MAN71
    expected=dict((n,h) for h,n in (l.split('  ',1) for l in m.decode().splitlines()))
    assert sha((ROOT/'PARENT_V71_FROZEN_FOLDS.csv').read_bytes())==expected['folds.csv']
    seed=pd.read_csv(ROOT/'PARENT_V71_FROZEN_FOLDS.csv')
    for q in a.q:
        for case in a.cases:
            group=dict(Q=q,group=case,experiment='frozen_trace');arch=subset(parent72,q,case);ref=seed.query('Q==@q and group==@case and grid=="h"').iloc[0];row,b,r,x=v66.v65.v63.get_seed(parent,table,q,case);lam=float(row.multiplier);assert abs(lam-ref.multiplier)<1e-10;mu,V,_,_=v66.v65.v61.basis(b,lam,float(row.kappa_discrete));h=b.dz;hh=h/4;w=b.w[:,0]*np.sqrt(hh/h);P=v71.make_problem(V,mu-lam,w,hh,float(ref.shell_length)-hh*1e-8,np.asarray(r[:,-1],float),float(ref.radius_scale),np.asarray(x[:,-1],float));run(P,b.R,arch,group,data);del P;write(out,data)
    report=dict(classification=CLASS,arguments=vars(a),parent_v72=MAN72,rows={k:len(v) for k,v in data.items()},environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),limitations=['Finite radial and axial h/4 shell, fixed trace/multiplier. No independent continuum test.','Signed scalar pole in aligned Euclidean eigenvector gauge; not vector parity or full inverse.','Roots use resolved sign brackets and numerical solver; uncertainty proxies are heuristic, not certified.','Gap affects pole parity but cannot move a numerator zero while nonzero.','Odd numerator and coordinate decomposition depend on chosen local coordinate; exact symmetric finite difference partition.'])
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# V73 Two-sheet parity and crossover separation\n\n'+json.dumps(report,indent=2)+'\n\n## Separation fits\n'+pd.DataFrame(data['separation_fits']).to_string(index=False)+'\n\n## Root separation\n'+pd.DataFrame(data['separation']).to_string(index=False)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V73 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
