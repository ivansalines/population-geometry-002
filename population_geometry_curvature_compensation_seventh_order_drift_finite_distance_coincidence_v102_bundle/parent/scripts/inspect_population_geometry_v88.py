#!/usr/bin/env python3
"""Dense signed continuation of the v87 static 24-input minimax design."""
import argparse, itertools, json, hashlib, platform, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
import inspect_population_geometry_v87 as v87
v86=v87.v86; v85=v87.v85; ROOT=v87.ROOT; KEY=v87.KEY; CC=v87.CC; DD=v87.D
K=KEY+['min_efficiency']; norm=np.linalg.norm
PAIRS=list(itertools.combinations(range(4),2)); CENTERS=(2,4,6,8)
ORIGINAL_ORACLE=v87.oracle
ANCHORS=(.0003,.001,.003,.01,.03)
LIMITATIONS=[
    'Fixed static projected regular orthogonal odd field; no dynamical or physical hysteresis claim.',
    'Nominal source unit norm; additive Euclidean perturbation, no post-perturbation renormalization.',
    'Branches are local warm-start optimizer continuations, not certified continuous solution branches or global minimax solutions.',
    'Independent reset uses the same fixed seed bank at every radius, selects best seed before exchange; not exhaustive multistart optimization.',
    'Trust-region primal/dual upper/lower estimates use float64; large gaps are explicitly flagged, not certificates.',
    'Oriented witness changes can reflect near-degenerate maximizers or oracle selection; no forced sign alignment.',
    'Crossing brackets are samples, not proof of roots, and deadband events may span multiple points.',
    'Fixed-source comparator uses a single archived positive-radius witness direction, not a fully reoptimized adversary; frozen source may violate gain floor.',
    'Signed pair terms are Gram cross terms of the static transfer, not physical pairwise dynamical interactions.',
    'Default focused profile chooses 12 trajectories (including v87 reversal cases and controls); all profile covers all 160.']
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def authenticate87(p,syn=False):
    mf=p/'output_sha256.txt'
    if not syn: assert mf.read_bytes()==(ROOT/'PARENT_V87_OUTPUT_SHA256.txt').read_bytes(),'Wrong v87 manifest'
    for l in mf.read_text().splitlines():
        h,n=l.split('  ',1); assert sha(p/n)==h,n
    print('V87 AUTHENTICATED',sha(mf),flush=True);return sha(mf)
def grid():
    # integers in 0.001 percentage-point units: 1 unit=1e-5 fractional radius
    p=set([0,30,100,300,1000,3000,400,4000,8000,10000])
    for start,stop,step in [(0,1200,50),(1200,2500,100),(2500,5000,50),(5000,8000,200),(8000,10000,250)]:
        p.update(range(start,stop+1,step));p.add(stop)
    # units are 0.001 percentage points (1000 means 1%)
    return [x/100000 for x in sorted(p)]
def select(meta,profile,syn):
    if syn or profile=='all':return True
    if meta['geometry']!='reference':return False
    q=meta['Q']; g=meta['group']; z=meta['z']; d=meta['target_delta']; j=meta['target_channel']; eta=meta['min_efficiency']
    if eta==.1 and z==14 and d==.006 and j in (0,1):return True # eight
    if eta==.1 and q==216 and g=='base' and d==.006 and z==10 and j==1:return True
    if eta==.1 and q==1269 and g=='base' and d==.009 and z==14 and j==1:return True
    if eta==.5 and g=='base' and d==.006 and z==14 and j==1:return True # two
    return False
def oracle(c,F,T,u,e):
    if e==0:
        tn=norm(T@c); r=norm(F@c)/tn if tn>0 else np.inf
        if not np.isfinite(r):return None
        return dict(nominal_leakage=r,nominal_efficiency=float(u@c),guaranteed_efficiency=float(u@c),upper_leakage=r,tight_upper_leakage=r,witness_leakage=r,target_lower_norm=tn,witness_norm=0.,witness_efficiency=float(u@c),witness_label='zero_radius',**dict(zip(CC,c)),**dict(zip(DD,np.zeros(24))))
    return ORIGINAL_ORACLE(c,F,T,u,e)
# Inherit the exact v87 design and exchange implementation, including its candidate retention.
v87.oracle=oracle
def get_c(row):return row[CC].to_numpy(dtype=float)
def get_w(ev):return np.array([ev[d] for d in DD],float)
def extrema(x,prefix):
    ip=int(np.argmax(x)); im=int(np.argmin(x)); ia=int(np.argmax(abs(x)))
    return {prefix+'_max':float(x[ip]),prefix+'_max_index':ip,prefix+'_min':float(x[im]),prefix+'_min_index':im,prefix+'_abs_crest':float(x[ia]),prefix+'_abs_crest_index':ia}
def metrics(A,G,H,F,T,u,c,w,e):
    x=c+w; a=A@c; b=A@x; scale=norm(A,axis=1); scale=np.where(scale>0,scale,1.)
    r=dict(source_norm=norm(c),effective_norm=norm(x),target_projection=float(u@c),perturbed_target_projection=float(u@x),**extrema(c,'source'),**extrema(x,'effective'),**extrema(a/scale,'slice'))
    r.update({f'slice_raw_{i}':a[i] for i in range(6)});r.update({f'slice_eff_{i}':a[i]/scale[i] for i in range(6)})
    r.update({f'witness_slice_raw_{i}':b[i] for i in range(6)});r.update({f'witness_slice_eff_{i}':b[i]/scale[i] for i in range(6)})
    r.update({f'x{i}':x[i] for i in range(24)});r.update({f'v{i}':w[i]/e if e>0 else np.nan for i in range(24)})
    for k in range(4):
        r.update({f'source_norm_z{CENTERS[k]}':norm(c[6*k:6*k+6]),f'effective_norm_z{CENTERS[k]}':norm(x[6*k:6*k+6])})
        r.update(extrema(c[6*k:6*k+6],f'crest_z{CENTERS[k]}'))
    for tag,M in [('complement',G),('target',H)]:
        for label,y in [('nominal',c),('witness',x)]:
            parts=np.array([y[6*i:6*i+6]@M[6*i:6*i+6,6*i:6*i+6]@y[6*i:6*i+6] for i in range(4)])
            denom=max(float(parts.sum()),1e-300)
            cross=[]
            for i,j in PAIRS:
                s=float(2*y[6*i:6*i+6]@M[6*i:6*i+6,6*j:6*j+6]@y[6*j:6*j+6]);cross.append(s)
                r[f'{tag}_{label}_pair_{CENTERS[i]}_{CENTERS[j]}']=s/denom
            total=float(y@M@y)
            r[f'{tag}_{label}_cross_sum']=sum(cross)/denom
            r[f'{tag}_{label}_closure_error']=abs(total-parts.sum()-sum(cross))/denom
            r[f'{tag}_{label}_norm']=np.sqrt(max(total,0.))
    return r
def log_crossings(rows,meta,fields,deadband):
    """Deadband-persistent signed brackets, ordered by radius, not assumed numerical roots."""
    rows=sorted(rows,key=lambda a:a['error']); out=[]
    for field in fields:
        prev=None; serial=0
        for r in rows:
            y=float(r[field])
            if not np.isfinite(y) or abs(y)<=deadband:continue
            if prev is not None and np.sign(prev[field])!=np.sign(y):
                serial+=1
                out.append(dict(**meta,branch=r['branch'],quantity=field,deadband=deadband,event_number=serial,lower_error=prev['error'],upper_error=r['error'],lower_value=prev[field],upper_value=y,orientation='positive_to_negative' if y<0 else 'negative_to_positive',reinversion=(serial>=2)))
            prev=r
    return out
def one_case(meta,A,G,H,nom,parent,errors,steps,rng_seed):
    F,gn,ge=v85.factor(G);T,tn,te=v85.factor(H);u=v86.unit(A[int(meta['target_channel'])]);eta=float(meta['min_efficiency'])
    assert norm(u)>.99 and max(ge,te)<1e-9
    # Archive all authenticated v87 minimax anchors; validate exact bank replay before new solves.
    replay=[];anchors=[];p=parent.sort_values('error')
    for row in p.itertuples(index=False):
        c=np.array([getattr(row,k) for k in CC]);ev=oracle(c,F,T,u,row.error)
        assert ev is not None
        gap=abs(ev['tight_upper_leakage']-row.tight_upper_leakage);assert gap<5e-6,(meta,row.error,gap)
        replay.append(dict(**meta,error=row.error,archived_upper=row.tight_upper_leakage,recomputed_upper=ev['tight_upper_leakage'],absolute_error=gap,gram_error=max(ge,te)))
        anchors.append(('v87_'+str(row.error),c))
    nominal=v86.unit(nom);nominal=nominal if u@nominal>=0 else -nominal
    rng=np.random.default_rng(rng_seed)
    # Fixed independent seed set on the same gauge. No nearest-radius seed switching.
    fixedseeds=[('v84_nominal',nominal),('adjoint',u)]+anchors+[('fixed_random',v86.unit(u+.35*rng.normal(size=24)))]
    result={}; histories=[];cuts=[]
    def solve(branch,e,seeds,prior):
        c,ev,geo,h,cs=v87.design(seeds,F,T,u,e,eta,steps)
        w=get_w(ev);assert abs(norm(c)-1)<1e-8 and norm(w)<=e+1e-9 and ev['guaranteed_efficiency']>=eta-2e-9
        assert ev['witness_leakage']<=ev['tight_upper_leakage']+1e-8
        m=dict(**meta,model='ball',branch=branch,error=e,max_slice_gain=norm(A[int(meta['target_channel'])]))
        # Avoid duplicate fields between metrics and oracle diagnostics.
        row=dict(**m,**ev,**geo,**metrics(A,G,H,F,T,u,c,w,e))
        row['full_ball_gap']=ev['tight_upper_leakage']-ev['witness_leakage']
        row['bracket_resolved']=row['full_ball_gap']<=1e-6*max(1.,ev['tight_upper_leakage'])
        row['gain_margin']=ev['guaranteed_efficiency']-eta
        row['previous_error']=prior['error'] if prior is not None else np.nan
        row['source_step_angle']=v87.angle(c,np.array([prior[k] for k in CC])) if prior is not None else np.nan
        row['witness_step_angle']=v87.angle(w,np.array([prior[k] for k in DD])) if prior is not None else np.nan
        prev_e=prior['error'] if prior is not None else np.nan
        for field in CC+[f'slice_eff_{i}' for i in range(6)]+['source_abs_crest','nominal_leakage','tight_upper_leakage']:
            row['slope_'+field]=(row[field]-prior[field])/(e-prev_e) if prior is not None and e!=prev_e else np.nan
        row['repaired_seed_angle']=v87.angle(c,v86.repair(seeds[0][1],u,e,'ball',eta))
        row['near_active_sample_rank']=geo['near_active_rank']
        result[(branch,e)]=row
        histories.extend(dict(**m,**r) for r in h)
        cuts.extend(dict(**m,**r) for r in cs)
        return c,row
    # Independent reset at each level, separate from path-dependent warm starts.
    prior=None
    for i,e in enumerate(errors):
        _,prior=solve('independent',e,fixedseeds,prior)
        if i%10==0 or i==len(errors)-1:print('V88 independent',i+1,'/',len(errors),'radius',e,flush=True)
    c=np.array([result[('independent',errors[0])][k] for k in CC]);prior=None
    for i,e in enumerate(errors):
        c,prior=solve('forward',e,[('previous_forward',c)],prior)
        if i%10==0 or i==len(errors)-1:print('V88 forward',i+1,'/',len(errors),'radius',e,flush=True)
    prior=None
    for i,e in enumerate(reversed(errors)):
        c,prior=solve('backward',e,[('previous_backward',c)],prior)
        if i%10==0 or i==len(errors)-1:print('V88 backward',i+1,'/',len(errors),'radius',e,flush=True)
    # Fixed zero-radius source and a fixed oriented archived witness at 1% (or nearest available).
    ref=result[('independent',errors[0])];c0=np.array([ref[k] for k in CC]);anchor=p.iloc[int(np.argmin(abs(p.error.to_numpy()-.01)))]
    w0=np.array([anchor[k] for k in DD]);wdir=v86.unit(w0)
    fixed=[]; comparisons=[];events=[]
    for row in result.values():
        c=np.array([row[k] for k in CC]);w=get_w(row)
        row['source_angle_from_zero']=v87.angle(c,c0)
        row['source_l2_change_from_zero']=float(norm(c-c0))
        row['source_max_abs_change_from_zero']=float(np.max(abs(c-c0)))
        row['witness_angle_to_fixed_direction']=v87.angle(w,wdir)
    for e in errors:
        f=oracle(c0,F,T,u,e)
        bounded=f is not None
        if not bounded:
            f=dict(nominal_leakage=norm(F@c0)/norm(T@c0),nominal_efficiency=float(u@c0),guaranteed_efficiency=float(u@c0-e),upper_leakage=np.inf,tight_upper_leakage=np.inf,witness_leakage=np.nan,witness_norm=np.nan,witness_efficiency=np.nan,witness_label='unresolved_frozen_denominator',**dict(zip(CC,c0)),**dict(zip(DD,np.zeros(24))))
        wd=get_w(f)
        row=dict(**meta,error=e,reference_error=errors[0],reference_witness_error=float(anchor.error),reference_witness_norm=float(norm(w0)),**f)
        row.update(metrics(A,G,H,F,T,u,c0,wd,e))
        row['meets_gain']=f['guaranteed_efficiency']>=eta-2e-9;row['bounded_oracle']=bounded
        if not bounded:
            # No certified finite adversarial ratio: do not present a zero placeholder as a maximizer.
            for field in DD+[f'x{i}' for i in range(24)]+[f'v{i}' for i in range(24)]+[k for k in row if 'witness' in k and k!='witness_label' and k!='reference_witness_error' and k!='reference_witness_norm']+[k for k in row if k.startswith('effective') or k=='perturbed_target_projection']:
                row[field]=np.nan
        for sign,label in [(1,'plus'),(-1,'minus')]:
            x=c0+sign*e*wdir;yy=A@x;ss=norm(A,axis=1);ss=np.where(ss>0,ss,1.)
            row[f'{label}_leakage']=norm(F@x)/norm(T@x);row[f'{label}_target_projection']=float(u@x)
            for i in range(6):row[f'{label}_slice_eff_{i}']=float(yy[i]/ss[i])
            for i in range(24):row[f'{label}_c{i}']=x[i]
        fixed.append(row)
        fwd=result[('forward',e)];bwd=result[('backward',e)];ind=result[('independent',e)]
        rr=dict(**meta,error=e,forward_backward_source_angle=v87.angle(np.array([fwd[k] for k in CC]),np.array([bwd[k] for k in CC])),forward_independent_source_angle=v87.angle(np.array([fwd[k] for k in CC]),np.array([ind[k] for k in CC])),backward_independent_source_angle=v87.angle(np.array([bwd[k] for k in CC]),np.array([ind[k] for k in CC])),forward_backward_witness_angle=v87.angle(get_w(fwd),get_w(bwd)),forward_backward_max_coeff_difference=max(abs(fwd[k]-bwd[k]) for k in CC))
        for branch in ('forward','backward','independent'):
            a=result[(branch,e)]
            rr[branch+'_upper']=a['tight_upper_leakage'];rr[branch+'_lower']=a['witness_leakage'];rr[branch+'_gain']=a['guaranteed_efficiency']
        rr['forward_backward_brackets_disjoint']=max(rr['forward_lower'],rr['backward_lower'])>min(rr['forward_upper'],rr['backward_upper'])+1e-8
        rr['best_retained_branch']=min(('forward','backward','independent'),key=lambda b:rr[b+'_upper'])
        comparisons.append(rr)
    fields=CC+[f'x{i}' for i in range(24)]+[f'slice_eff_{i}' for i in range(6)]+[f'witness_slice_eff_{i}' for i in range(6)]+[f'v{i}' for i in range(24)]+[f'{tag}_{label}_pair_{CENTERS[i]}_{CENTERS[j]}' for tag in ('complement','target') for label in ('nominal','witness') for i,j in PAIRS]
    for branch in ('forward','backward','independent'):
        r=[result[(branch,e)] for e in errors]
        for band in (1e-10,.005):events.extend(log_crossings(r,meta,fields,band))
    # Fixed-direction control is affine in radius: should not reinvert beyond deadband.
    for sign in ('plus','minus'):
        rr=[dict(r,branch='fixed_'+sign) for r in fixed]
        events.extend(log_crossings(rr,meta,[f'{sign}_slice_eff_{i}' for i in range(6)]+[f'{sign}_c{i}' for i in range(24)],.005))
    assert not any(e['reinversion'] and e['branch'].startswith('fixed_') for e in events)
    return dict(continuation=list(result.values()),branch_comparison=comparisons,fixed_source=fixed,sign_events=events,exchange_history=histories,adversarial_scenarios=cuts,parent_replay=replay)
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--parent-v84',default='population_geometry_v84');ap.add_argument('--parent-v87',default='population_geometry_v87');ap.add_argument('--out-dir',default='population_geometry_v88');ap.add_argument('--profile',choices=['focused','all'],default='focused');ap.add_argument('--steps',type=int,default=8);ap.add_argument('--self-test',action='store_true');ap.add_argument('--radii',nargs='+',type=float,help='Optional custom fractional radii, must include zero. Overrides dense default.');a=ap.parse_args()
    assert 1<=a.steps<=100
    errors=sorted(set(a.radii if a.radii is not None else ([0,.004,.01,.03,.04,.08,.10] if a.self_test else grid())))
    assert errors[0]==0 and 0<errors[-1]<=.1
    p84=ROOT/'tests/v84_preflight/synthetic' if a.self_test else Path(a.parent_v84)
    p87=ROOT/'parent_v87_preflight/synthetic' if a.self_test else Path(a.parent_v87)
    m84=v85.authenticate(p84,a.self_test);m87=authenticate87(p87,a.self_test)
    b=pd.read_csv(p84/'bank_matrices.csv');g=pd.read_csv(p84/'gram_matrices.csv');f=pd.read_csv(p84/'frontier.csv');f=f[f.region=='whole'];p=pd.read_csv(p87/'robust_frontier.csv');p=p[p.strategy=='minimax']
    bmap={k:x for k,x in b.groupby(KEY[:-1],sort=False)};gmap={k:x for k,x in g.groupby(KEY+['region'],sort=False)};fmap={k:x for k,x in f.groupby(K,sort=False)}
    configs=[(k,x) for k,x in p.groupby(K,sort=True) if select(dict(zip(K,k)),a.profile,a.self_test)]
    assert len(configs)==(1 if a.self_test else (160 if a.profile=='all' else 12)),len(configs)
    print('V88 PLAN',len(configs),'trajectories',len(errors),'radii',3*len(configs)*len(errors),'local designs',flush=True)
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    counts={name:0 for name in ('continuation','branch_comparison','fixed_source','sign_events','exchange_history','adversarial_scenarios','parent_replay')}
    empty_event=K+['branch','quantity','deadband','event_number','lower_error','upper_error','lower_value','upper_value','orientation','reinversion']
    summaries=[]; comparisons=[]; replay_max=0.; fixed_fail=0; events_summaries=[]; closures=[]
    for idx,(key,rows) in enumerate(configs):
        meta=dict(zip(K,key));bank=bmap[key[:len(KEY)-1]];A=np.zeros((6,24));A[bank.output_channel.to_numpy(int),((bank.source_center.to_numpy(int)-2)//2)*6+bank.input_channel.to_numpy(int)]=bank.coefficient
        G,H=v85.unpack(gmap[key[:len(KEY)]+('whole',)]);nom=fmap[key];assert len(nom)==1
        print('V88 TRAJECTORY',idx+1,'/',len(configs),meta,flush=True)
        tables=one_case(meta,A,G,H,get_c(nom.iloc[0]),rows,errors,a.steps,8800+idx)
        for name,rr in tables.items():
            t=pd.DataFrame(rr,columns=empty_event if name=='sign_events' else None);path=out/(name+'.csv')
            t.to_csv(path,mode='a',header=not path.exists(),index=False);counts[name]+=len(t)
            if name=='continuation':
                summaries.append(t[['branch','error','tight_upper_leakage','full_ball_gap','bracket_resolved','gain_margin']])
                closures.append(max(t[c].abs().max() for c in t.columns if c.endswith('_closure_error')))
            elif name=='branch_comparison':comparisons.append(t[['forward_backward_source_angle','forward_backward_brackets_disjoint']])
            elif name=='parent_replay':replay_max=max(replay_max,float(t.absolute_error.max()))
            elif name=='fixed_source':fixed_fail+=int((~t.meets_gain).sum())
            elif name=='sign_events' and len(t):events_summaries.append(t[(t.deadband==.005)&t.reinversion.eq(True)][['branch','quantity']])
        print('V88 DONE',idx+1,'/',len(configs),'events',len(tables['sign_events']),flush=True)
    d=pd.concat(summaries,ignore_index=True);bc=pd.concat(comparisons,ignore_index=True);assert len(d)==3*len(configs)*len(errors)
    closure=max(closures);assert closure<1e-10
    events=pd.concat(events_summaries,ignore_index=True) if events_summaries else pd.DataFrame(columns=['branch','quantity'])
    rep=dict(classification='FINITE_RADIAL_STATIC_LOCAL_OPTIMIZER_CONTINUATION_DIAGNOSTIC_ONLY',arguments=vars(a),parent_v84_manifest=m84,parent_v87_manifest=m87,versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,pandas=pd.__version__),trajectories=len(configs),radius_grid=errors,rows=counts,max_parent_replay_error=replay_max,max_oracle_gap=float(d.full_ball_gap.max()),unresolved_brackets=int((~d.bracket_resolved).sum()),min_gain_margin=float(d.gain_margin.min()),maximum_network_closure_error=float(closure),fixed_gain_failure_count=fixed_fail,deadband_reinversions_by_branch=events.branch.value_counts().to_dict(),deadband_source_reinversions_by_branch=events[events.quantity.str.fullmatch(r'c\d+')].branch.value_counts().to_dict() if len(events) else {},maximum_forward_backward_angle=float(bc.forward_backward_source_angle.max()),disjoint_forward_backward_brackets=int(bc.forward_backward_brackets_disjoint.sum()),limitations=LIMITATIONS)
    (out/'run_report.json').write_text(json.dumps(rep,indent=2)+'\n')
    (out/'SCIENTIFIC_REPORT.md').write_text('# v88 Dense perturbation continuation\n\n'+json.dumps(rep,indent=2)+'\n\n## Selected local estimates by branch and radius\n'+d.groupby(['branch','error']).tight_upper_leakage.median().to_string()+'\n')
    dictionary=json.loads((ROOT/'V88_CSV_DICTIONARY.json').read_text());(out/'csv_dictionary.json').write_text(json.dumps(dictionary,indent=2)+'\n')
    v85.write_manifest(out);print('V88 COMPLETE',json.dumps(rep),flush=True)
if __name__=='__main__':main()
