#!/usr/bin/env python3
"""Signed regularized multiplier continuation and set-valued hard-sheet handover."""
import argparse,json,platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import root
import inspect_population_geometry_v94 as v94
v93,v92,v88,v86,v85=v94.v93,v94.v92,v94.v88,v94.v86,v94.v85
ROOT,KEY,CC=v94.ROOT,v94.KEY,v94.CC
norm=np.linalg.norm
ANGLE=v92.v87.angle
OFFS=sorted(set([0.,-.01,.01,-.004,.004,-.002,.002,-.001,.001]+[i/100000 for i in range(-50,201,5)]+[-x for x in [1e-7,1e-6,1e-5,2e-5,1e-4,2e-4]]+[1e-7,1e-6,1e-5,2e-5]))
GLOBAL=[-.01,-.002,-.0005,-.0001,0.,.00002,.0001,.00025,.0005,.001,.002,.01]
BIAS=[-1e-4,-1e-6,-1e-8,0.,1e-8,1e-6,1e-4]
LIMITS=[
 'Static finite frozen radial transfer; not a time trajectory or physical switching certificate.',
 'Hard-sheet adversarial maximum is set-valued for a simple positive top eigenspace with nonzero radius room. A single oracle witness is a tie-break, not proof of branch selection.',
 'Signed continuation with negative multiplier excess is formal, not trust-region admissible. Positive excess and source second-order condition provide a local candidate, not global minimax certification.',
 'Numerically located sign brackets use floating-point arithmetic and sampled offsets; other crossings/tangencies cannot be excluded. Global minimax numerical bounds only at selected probes, not directed-rounded. Separation detection bracket depends on numerical precision; competitive is not proved equal.',
 'Bias experiment tests fixed hard witnesses for a normalized source displaced along the gain-oriented top axis; gain not held fixed and these are not newly optimized sources.',
 'Objective gap fits are local branch comparisons only, conditional on positive excess and resolvable separation. No universality assertion.']
def auth94(p,syn):
    m=p/'output_sha256.txt'
    if not syn:assert m.read_bytes()==(ROOT/'PARENT_V94_OUTPUT_SHA256.txt').read_bytes(),'Wrong v94 manifest'
    for l in m.read_text().splitlines():
        h,n=l.split('  ',1);assert v88.sha(p/n)==h,n
    print('V94 AUTHENTICATED',v88.sha(m),flush=True);return v88.sha(m)
def solve_checked(fun,seed):
    sol=root(fun,np.asarray(seed,float),method='hybr',options={'xtol':1e-10,'maxfev':180})
    f=fun(sol.x);err=norm(f,np.inf)
    if not np.isfinite(err) or err>2e-9:raise ValueError('root_residual:'+str(err))
    return sol.x,err
def hard(G,H,u,e,eta,seed):
    def f(x):
        s=v94.state(G,H,u,x);return np.array([(s['A']+e*e)/e**2,s['k']-e-eta])
    x,err=solve_checked(f,seed);s=v94.state(G,H,u,x)
    room=e*e-s['p']@s['p']
    if room<=0 or abs(s['gt'])<1e-12:raise ValueError('hard_room_or_orientation')
    v=np.copysign(1.,s['gt'])*s['v'];a=np.sqrt(room)
    return dict(x=x,r=s['r'],c=s['y'],p=s['p'],v=v,amp=a,plus=s['p']+a*v,minus=s['p']-a*v,mu=s['mu'],beta=s['beta'],mix=abs(s['a'])/a,right=room-s['a']**2,L=s['L'],M=s['M'],err=err)
def regular_state(G,H,u,x):
    """Eliminate pole analytically, including exactly s=0; m normalized by top."""
    r,s,mu=map(float,x)
    if r<=0 or not -.5<s<1 or mu>=0:raise ValueError('regular_coordinates')
    M=G-r*r*H;m,V=np.linalg.eigh((M+M.T)*.5);L=m[-1]
    if L<=1e-12*max(abs(m).max(),1e-300) or (L-m[-2])/L<=1e-9:raise ValueError('regular_spectrum')
    m=m/L;t=1+s;g=V.T@u
    # t-m, with the top coordinate computed as s to preserve near-zero signs.
    diff=t-m;diff[-1]=s
    den=t*m-mu*diff
    if np.min(den)<=0:raise ValueError('regular_source_dual_slack')
    w=diff*g/den;beta=1/norm(w);y=beta*w;d=beta*m*g/den
    c=V@y;dphys=V@d;axis=np.copysign(1.,g[-1])*V[:,-1]
    q=float(m@((y+d)**2));gain=float(g@y)
    # normalized dual stationarity, stable at the pole.
    station=norm(diff*d-m*y)
    # source KKT in nonsingular full coordinates (only evaluated for positive s)
    source=norm(t*m*(y/np.where(diff!=0,diff,1))-mu*y-beta*g) if s>1e-12 else np.nan
    return dict(x=np.asarray(x),r=r,s=s,mu=mu,beta=beta,c=c,d=dphys,axis=axis,L=L,M=M,q=q,k=gain,dnorm=norm(d),source_top=float(c@axis),adversary_top=float(dphys@axis),station=station,source_station=source,min_den=min(den))
def regular(G,H,u,e,eta,seed):
    def f(x):
        a=regular_state(G,H,u,x);return np.array([a['q']/e**2,(a['dnorm']**2-e**2)/e**2,a['k']-e-eta])
    x,err=solve_checked(f,seed);a=regular_state(G,H,u,x);a['err']=err
    return a
def vectorrow(meta,A,F,T,c,w,e,eta,off,name,admissible=True):
    return dict(**meta,error=e,min_efficiency=eta,gain_offset=off,branch=name,admissible=admissible,max_slice_gain=norm(A[int(meta['target_channel'])]),nominal_leakage=norm(F@c)/norm(T@c),witness_leakage=norm(F@(c+w))/norm(T@(c+w)),witness_norm=norm(w),source_gain=float(A[int(meta['target_channel'])]@c/norm(A[int(meta['target_channel'])])-e),**dict(zip(CC,c)),**{f'd{i}':z for i,z in enumerate(w)},**{f'slice_raw_{i}':z for i,z in enumerate(A@c)},**{f'witness_slice_raw_{i}':z for i,z in enumerate(A@(c+w))})
def evaluate(G,H,u,F,T,A,meta,e,eta0,off,hseed,iseed):
    eta=eta0+off
    h=hard(G,H,u,e,eta,hseed);z=regular(G,H,u,e,eta,iseed)
    hp,hm=h['plus'],h['minus'];c=h['c'];axis=h['v'];d=z['d']
    rp=norm(F@(c+hp))/norm(T@(c+hp));rm=norm(F@(c+hm))/norm(T@(c+hm))
    rz=norm(F@(z['c']+d))/norm(T@(z['c']+d))
    # hard trust upper is exact algebraically, via PSD tau I-M and equal sphere witnesses.
    # Pole-free interior root has a valid maximizing perturbation when excess is nonnegative.
    eps=5e-10
    cls='interior' if z['s']>eps else ('formal_negative' if z['s']<-eps else 'boundary_deadband')
    # Both hard endpoints remain maximizing for their own hard source even after its source optimum is released.
    qplus=float((c+hp)@h['M']@(c+hp)/h['L']);qminus=float((c+hm)@h['M']@(c+hm)/h['L'])
    row=dict(**meta,error=e,min_efficiency=eta,turn_eta=eta0,gain_offset=off,hard_ratio=h['r'],regular_ratio=z['r'],ratio_gap=h['r']-z['r'],hard_mix=h['mix'],hard_right=h['right'],signed_excess=z['s'],regular_class=cls,hard_mu=h['mu'],regular_mu=z['mu'],hard_root_residual=h['err'],regular_root_residual=z['err'],hard_pair_ratio_split=abs(rp-rm),hard_pair_ratio_error=max(abs(rp-h['r']),abs(rm-h['r'])),hard_pair_q_error=max(abs(qplus),abs(qminus)),hard_pair_angle=ANGLE(hp,hm),hard_source_top=float(c@axis),hard_amplitude=h['amp'],regular_source_top=z['source_top'],regular_adversary_top=z['adversary_top'],source_angle=ANGLE(c,z['c']),witness_angle_aligned=ANGLE(d,hp),witness_angle_antialigned=ANGLE(d,hm),witness_angle_to_axis=ANGLE(d,axis),top_axis_angle=ANGLE(axis,z['axis']),regular_norm_error=abs(norm(d)-e),regular_ratio_error=abs(rz-z['r']),regular_trust_stationarity=z['station'],regular_source_stationarity=z['source_station'],regular_min_den=z['min_den'],hard_gain_error=abs(u@c-e-eta),regular_gain_error=abs(u@z['c']-e-eta),**{f'hard_slice_{i}':v for i,v in enumerate(A@c)},**{f'regular_slice_{i}':v for i,v in enumerate(A@z['c'])},**{f'hard_plus_slice_{i}':v for i,v in enumerate(A@(c+hp))},**{f'hard_minus_slice_{i}':v for i,v in enumerate(A@(c+hm))},**{f'regular_witness_slice_{i}':v for i,v in enumerate(A@(z['c']+d))})
    vec=[vectorrow(meta,A,F,T,c,hp,e,eta,off,'hard_aligned'),vectorrow(meta,A,F,T,c,hm,e,eta,off,'hard_antialigned'),vectorrow(meta,A,F,T,z['c'],d,e,eta,off,'regular_signed',z['s']>=0)]
    return row,h,z,vec
def bias(meta,h,u,F,T,e,eta0):
    out=[]
    for b in BIAS:
        c=(h['c']+b*h['v'])/np.sqrt(1+b*b);hp,hm=h['plus'],h['minus']
        # q_+ - q_- = 4 a L c_top; the common particular component is orthogonal to v.
        qp=float((c+hp)@h['M']@(c+hp)/h['L']);qm=float((c+hm)@h['M']@(c+hm)/h['L'])
        pred=4*h['amp']*(c@h['v'])
        out.append(dict(**meta,error=e,bias=b,gain_offset=float(u@c-e-eta0),q_split=qp-qm,predicted_q_split=pred,split_error=abs(qp-qm-pred),ratio_plus=norm(F@(c+hp))/norm(T@(c+hp)),ratio_minus=norm(F@(c+hm))/norm(T@(c+hm)),source_top=float(c@h['v'])))
    return out
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent-v84',default='population_geometry_v84');p.add_argument('--parent-v94',default='population_geometry_v94');p.add_argument('--out-dir',default='population_geometry_v95');p.add_argument('--ratio-tol',type=float,default=5e-7);p.add_argument('--nodes',type=int,default=240);p.add_argument('--skip-global',action='store_true');p.add_argument('--self-test',action='store_true');a=p.parse_args()
    assert 1e-8<=a.ratio_tol<=1e-4 and a.nodes>=8
    v94.tests()
    p84=ROOT/'tests/v84_preflight/synthetic' if a.self_test else Path(a.parent_v84);p94=ROOT/'parent_v94_preflight/synthetic' if a.self_test else Path(a.parent_v94)
    h84=v85.authenticate(p84,a.self_test);h94=auth94(p94,a.self_test)
    b=pd.read_csv(p84/'bank_matrices.csv');g=pd.read_csv(p84/'gram_matrices.csv');t=pd.read_csv(p94/'turning_points.csv');t=t[t.turning_status=='numerically_localized'];assert len(t)==(1 if a.self_test else 4)
    pg=pd.read_csv(p94/'global_frontier.csv')
    bmap={k:x for k,x in b.groupby(KEY[:-1],sort=False)};gmap={k:x for k,x in g.groupby(KEY+['region'],sort=False)};pmap={k:x for k,x in pg.groupby(KEY,sort=False)}
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    records=[];vectors=[];biases=[];events=[];globalrows=[];trials=[];fails=[];fits=[];replay=[]
    for _,tr in t.iterrows():
        meta={k:tr[k] for k in KEY};key=tuple(meta.values());A=np.zeros((6,24));bank=bmap[key[:-1]];A[bank.output_channel.to_numpy(int),((bank.source_center.to_numpy(int)-2)//2)*6+bank.input_channel.to_numpy(int)]=bank.coefficient
        G,H=v85.unpack(gmap[key+('whole',)]);F,_,ge=v85.factor(G);T,_,he=v85.factor(H);u=v86.unit(A[int(meta['target_channel'])]);assert max(ge,he)<1e-9;G=F.T@F;H=T.T@T
        e=float(tr.error);eta0=float(tr.eta);hseed=np.array([tr.ratio,tr.log_shift]);iseed=np.array([tr.ratio,0.,tr.source_mu]);old=pmap[key]
        print('V95 BANK',meta,'radius',e,'eta',eta0,flush=True)
        cache={}
        def get(off):
            off=float(off)
            if off in cache:return cache[off]
            if not 0<eta0+off<1-e:raise ValueError('gain_out_of_range')
            seeds=cache[min(cache,key=lambda v:abs(v-off))] if cache else None
            try:r,h,z,vec=evaluate(G,H,u,F,T,A,meta,e,eta0,off,seeds[1]['x'] if seeds else hseed,seeds[2]['x'] if seeds else iseed)
            except (ValueError,np.linalg.LinAlgError,FloatingPointError):
                r,h,z,vec=evaluate(G,H,u,F,T,A,meta,e,eta0,off,hseed,iseed)
            cache[off]=(r,h,z);records.append(r);vectors.extend(vec)
            return cache[off]
        zero,h0,z0=get(0.)
        replay.append(dict(**meta,error=e,eta=eta0,hard_ratio_error=abs(h0['r']-tr.ratio),regular_ratio_error=abs(z0['r']-tr.ratio),zero_excess=z0['s'],source_error=norm(h0['c']-np.array(tr[CC],float)),gram_error=max(ge,he)))
        biases.extend(bias(meta,h0,u,F,T,e,eta0))
        offs=sorted(set(OFFS+GLOBAL))
        if a.self_test:offs=sorted(set([0.,-.002,-.0005,-.0001,-1e-6,1e-6,.0001,.0005,.001,.002]+[x for x in GLOBAL if abs(x)<=.002]))
        for off in sorted(offs,key=abs):
            try:get(off)
            except (ValueError,np.linalg.LinAlgError,FloatingPointError) as ex:fails.append(dict(**meta,error=e,gain_offset=off,phase='local',reason=str(ex)))
        # Retain actual signed endpoints, skipping the explicitly unresolved deadband.
        for field,db in [('signed_excess',5e-10),('hard_right',1e-11)]:
            vals=sorted((o,r[0][field]) for o,r in cache.items() if abs(r[0][field])>db)
            for (lo,fl),(hi,fh) in zip(vals[:-1],vals[1:]):
                if fl*fh>=0:continue
                l0,h0b=lo,hi
                for _ in range(24):
                    if hi-lo<2e-10:break
                    changed=False
                    for frac in [.5,.25,.75]:
                        m=lo+frac*(hi-lo)
                        try:fm=get(m)[0][field]
                        except (ValueError,np.linalg.LinAlgError,FloatingPointError):continue
                        if abs(fm)<=db:continue
                        if fm*fl>0:lo,fl=m,fm
                        else:hi,fh=m,fm
                        changed=True;break
                    if not changed:break
                events.append(dict(**meta,error=e,criterion=field,initial_low=l0,initial_high=h0b,offset_low=lo,offset_high=hi,sign_low=fl,sign_high=fh,width=hi-lo,deadband=db))
        # Conditional positive-side local gap fits, avoid precision-limited differences.
        valid=[x[0] for o,x in sorted(cache.items()) if 1e-5<=o<=.002 and x[0]['signed_excess']>5e-10 and x[0]['ratio_gap']>1e-12]
        for upper in [.0005,.001,.002]:
            rows=[r for r in valid if r['gain_offset']<=upper+1e-15]
            if len(rows)>=3:
                xx=np.log([r['gain_offset'] for r in rows]);yy=np.log([r['ratio_gap'] for r in rows]);cf=np.polyfit(xx,yy,1)
                fits.append(dict(**meta,error=e,window_high=upper,window_low=min(r['gain_offset'] for r in rows),count=len(rows),gap_exponent=cf[0],gap_prefactor=np.exp(cf[1]),log_rms=norm(yy-np.polyval(cf,xx))/np.sqrt(len(rows))))
        globcache={}
        def global_get(off):
            off=float(off)
            if off in globcache:return globcache[off]
            try:
                r,h,z=get(off);eta=eta0+off;ar=old.loc[(old.gain_offset-off).abs().idxmin()];seeds=[v88.get_c(ar),h['c']]
                if z['s']>=-5e-10:seeds.append(z['c'])
                hint=min(h['r'],z['r']) if z['s']>=0 else h['r']
                gr,tt,c=v93.cell(meta,A,F,T,G,H,u,e,eta,seeds,hint,a.ratio_tol,a.nodes,'handover_global',hard=h['c'])
                if gr is None:raise ValueError('no_global_candidate')
                w=v88.get_w(gr);gr.update(gain_offset=off,turn_eta=eta0,hard_ratio=h['r'],regular_ratio=z['r'],signed_excess=z['s'],witness_angle_aligned=ANGLE(w,h['plus']),witness_angle_antialigned=ANGLE(w,h['minus']),witness_top_oriented=float(w@h['v']),source_angle_hard=ANGLE(c,h['c']),source_angle_regular=ANGLE(c,z['c']),local_gap=h['r']-z['r'],hard_minus_global_upper=h['r']-gr['global_upper'])
                globalrows.append(gr);trials.extend(dict(**q,gain_offset=off) for q in tt);globcache[off]=gr
                print('V95 GLOBAL',off,gr['global_status'],gr['hard_candidate_relation'],flush=True)
                return gr
            except (ValueError,np.linalg.LinAlgError,FloatingPointError) as ex:
                fails.append(dict(**meta,error=e,gain_offset=off,phase='global',reason=str(ex)));globcache[off]=None;return None
        for off in ([] if a.skip_global else ([x for x in GLOBAL if abs(x)<=.002] if a.self_test else GLOBAL)):global_get(off)
        def detect(r):
            if r is None or r['global_status']!='resolved_numeric_bracket':return 'unresolved'
            rel=r['hard_candidate_relation']
            return 'separated' if rel=='sheet_candidate_disjointly_beaten' else ('competitive' if rel=='sheet_candidate_global_competitive' else 'unresolved')
        # Refine difference in numerical detectability, NOT the exact physical or optimal handover.
        gg=sorted((o,detect(v)) for o,v in globcache.items() if o>=0)
        for (lo,cl),(hi,ch) in zip(gg[:-1],gg[1:]):
            if cl!='competitive' or ch!='separated':continue
            l0,h0b=lo,hi
            for _ in range(5):
                changed=False
                for frac in [.5,.25,.75]:
                    m=lo+frac*(hi-lo);cm=detect(global_get(m))
                    if cm=='competitive':lo=m
                    elif cm=='separated':hi=m
                    else:continue
                    changed=True;break
                if not changed:break
            events.append(dict(**meta,error=e,criterion='global_separation_detection',initial_low=l0,initial_high=h0b,offset_low=lo,offset_high=hi,sign_low=np.nan,sign_high=np.nan,width=hi-lo,deadband=np.nan,low_class='competitive',high_class='separated'))
        print('V95 BANK COMPLETE',len(cache),'local points',flush=True)
    def table(r,cols):return pd.DataFrame(r) if r else pd.DataFrame(columns=KEY+cols.split())
    tabs=dict(handover=table(records,'error gain_offset signed_excess regular_class ratio_gap'),branch_vectors=table(vectors,'error gain_offset branch'),bias_split=table(biases,'error bias q_split'),release_brackets=table(events,'error criterion offset_low offset_high width'),global_frontier=table(globalrows,'error gain_offset global_status hard_candidate_relation'),dual_interval_trials=table(trials,'error gain_offset trial stage'),gap_scaling=table(fits,'error window_high gap_exponent'),parent_replay=table(replay,'error eta hard_ratio_error regular_ratio_error'),failed_points=table(fails,'error gain_offset phase reason'))
    for k,d in tabs.items():d.to_csv(out/(k+'.csv'),index=False)
    r=tabs['handover'];report=dict(classification='FINITE_STATIC_SET_VALUED_HARD_SHEET_HANDOVER_DIAGNOSTIC',arguments=vars(a),parent_v84_manifest=h84,parent_v94_manifest=h94,versions=dict(python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,pandas=pd.__version__),rows={k:len(d) for k,d in tabs.items()},local_classes=r.regular_class.value_counts().to_dict(),global_status_counts=tabs['global_frontier'].global_status.value_counts().to_dict(),max_hard_pair_split=float(r.hard_pair_ratio_split.max()),max_regular_residual=float(r.regular_root_residual.max()),max_bias_split_error=float(tabs['bias_split'].split_error.max()),limitations=LIMITS)
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# v95 Set-valued handover and signed regular continuation\n\n'+json.dumps(report,indent=2)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'V95_CSV_DICTIONARY.json').read_bytes());v85.write_manifest(out);print('V95 COMPLETE',json.dumps(report),flush=True)
if __name__=='__main__':main()
