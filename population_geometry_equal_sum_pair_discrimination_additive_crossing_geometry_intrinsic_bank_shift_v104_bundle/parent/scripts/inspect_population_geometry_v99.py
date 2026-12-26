#!/usr/bin/env python3
"""Analytic quartic transport for the positive, aligned one-sided gain continuation."""
import argparse, json, platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from inspect_population_geometry_v98 import (KEY, ROOT, groups, auth, require, rel,
    v85, v86, v94, v95, norm, unit, tangent, release_jets, OFFSETS)
from quartic_v99 import fixtures, solve_branch, quartic, direct

STEPS=(.00005,.0001,.00015,.0002,.0003,.0005)
PROBES=(.0003,.0015,.004)
SPLIT=('area_term','mixed_term','projected_speed_term')
CHECK=('A4','S2','C4')+SPLIT

def verify_files(path,pin=None):
    raw=(path/'output_sha256.txt').read_bytes()
    if pin:require(raw==(ROOT/pin).read_bytes(),'Unexpected manifest '+str(path))
    for line in raw.decode().splitlines():
        h,n=line.split('  ',1)
        require(v85.sha((path/n).read_bytes())==h,'Checksum error '+n)
    return v85.sha(raw)

def arguments():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--parent-v84',help='Full v84 output directory. Default uses the bundled matrix rows.')
    ap.add_argument('--parent-v98',help='Full v98 output directory. Default uses the bundled v98 run.')
    ap.add_argument('--out-dir',default='population_geometry_v99')
    ap.add_argument('--self-test',action='store_true')
    a=ap.parse_args()
    require(__debug__,'Optimized Python disables historical validation checks')
    require(not (a.self_test and (a.parent_v84 or a.parent_v98)),'Synthetic mode takes no measured parents')
    return a

def read_inputs(a):
    subset=None
    if a.self_test:
        p84=ROOT/'tests/v84_preflight/synthetic'
        p98=ROOT/'parent_v98_preflight/synthetic'
        p96=ROOT/'parent_v96_preflight/synthetic'
        m84=v85.authenticate(p84,True)
    else:
        p98=Path(a.parent_v98) if a.parent_v98 else ROOT/'v98_measured'
        p96=ROOT/'parent_v97_preflight/measured_v96'
        if a.parent_v84:
            p84=Path(a.parent_v84)
            m84=v85.authenticate(p84)
        else:
            p84=ROOT/'v84_subset'
            subset=verify_files(p84)
            m84=v85.sha((ROOT/'PARENT_V84_OUTPUT_SHA256.txt').read_bytes())
            require(m84==v85.MAN84,'Wrong v84 source manifest')
    m98=verify_files(p98,None if a.self_test else 'PARENT_V98_OUTPUT_SHA256.txt')
    m96=auth(p96,a.self_test)
    rep=json.loads((p98/'run_report.json').read_text())
    require(rep['parent_v84']==m84 and rep['parent_v96']==m96 and rep['arguments']['self_test']==a.self_test,'Parent mismatch')
    return p84,p96,p98,dict(parent_v84=m84,subset_manifest=subset,parent_v96=m96,parent_v98=m98)

def reparam(r,k,m=0.):
    return np.array([r[0],r[1],r[2]+k*r[1],r[3]+2*k*r[2]+m*r[1]])

def arc_check(r,q,c):
    # t = arclength(q) / initial hard speed. h = t + k*t^2 + m*t^3 + ...
    k=-c['S1']/(2*c['S0'])
    m=2*k*k-c['full_speed_2']/(3*c['S0'])
    a,b=reparam(r,k,m),reparam(q,k,m)
    cc=quartic(a,b)
    law=c['C4']+5*k*c['C3']+5*(k*k+m)*c['C2']
    check=max(rel(cc['C4'],law),rel(cc['C4'],direct(a,b)['direct_C4']),
        rel(cc['C3'],c['C3']+4*k*c['C2']),abs(cc['S1']),abs(cc['full_speed_2']),
        abs(cc['S2']+c['S2_loss']),abs(cc['mixed_term']))
    return dict(arc_k=k,arc_m=m,arc_C3=cc['C3'],arc_C4=cc['C4'],arc_area_term=cc['area_term'],
        arc_mixed_term=cc['mixed_term'],arc_speed_term=cc['projected_speed_term'],arc_error=check)

def arc_fit(h,whole,gap,floor,c):
    # Reconstruct the arclength coordinate from measured v98 rates alone,
    # anchored to S0. Only C2 and arc_C3 are subtracted from the data.
    v=whole/c['S0'];b=h/h.max()
    def estimate(degree):
        coeff=np.polynomial.polynomial.polyfit(b,(v-1)/b,degree)
        t=h.max()*np.polynomial.polynomial.polyval(b,np.polynomial.polynomial.polyint(np.r_[1.,coeff]))
        require(np.all(np.diff(t)>0) and t[0]>0,'Arc ordering')
        post=gap/v-c['C2']*t*t-c['arc_C3']*t**3
        f=np.polynomial.polynomial.polyfit(t/t.max(),post/t**4,2)[0]
        return t,post,f
    t,post,f=estimate(3)
    alt,_,g=estimate(2)
    drift=abs(t-alt)*abs(2*c['C2']*t+3*c['arc_C3']*t*t)
    ratio=float(np.min(abs(post)/np.maximum(floor/v,drift)))
    err=rel(f,c['arc_C4'])
    return dict(arc_fit=f,arc_alternate=g,arc_min_signal=ratio,arc_fit_error=err,arc_resolved=ratio>10,
        arc_passed=bool(ratio>10 and max(err,rel(g,c['arc_C4']))<.01 and f*c['arc_C4']>0))

def branch_check(r,q,c,at,d):
    # Seven one-sided nodes. V^T w_k = e_k returns ordinary Taylor coefficients.
    weights=np.linalg.solve(np.vander(np.arange(7,dtype=float),7,increasing=True).T,np.eye(7))
    points=[at(j*d) for j in range(1,7)]
    def fd(i):
        base=r[0]
        differences=np.stack([a[i]-base for a in points])
        return np.vstack([base]+[weights[1:,k]@differences/d**k for k in (1,2,3)])
    a,b=fd(0),fd(1)
    cf=quartic(a,b)
    errs=[max(norm(a[j]-r[j])/norm(r[j]),norm(b[j]-q[j])/norm(q[j])) for j in (1,2,3)]
    report=dict(step=d,first_error=errs[0],second_error=errs[1],third_error=errs[2])
    report.update({n+'_fd':cf[n] for n in CHECK})
    report.update({n+'_error':rel(cf[n],c[n]) for n in CHECK})
    report['passed']=bool(max(errs+[report[n+'_error'] for n in CHECK])<.005)
    return report

def compare_parent(series,c,parent,md,comparison):
    points=[];windows=[]
    require(np.array_equal(series.gain_offset.to_numpy(),OFFSETS),'Unexpected v98 grid')
    for x in series.itertuples():
        h=x.gain_offset
        floor=max(x.step_gap_error,x.chord_error,x.rotation_error,5e-15)
        r4=x.exact_gap-c['C2']*h*h-c['C3']*h**3
        r5=r4-c['C4']*h**4
        require(abs(r4-x.after_cubic)<1e-14,'Residual replay')
        require(abs(2*np.sin(x.area/2)*x.projected_speed-x.exact_gap)<1e-15,'Chord replay')
        signal=abs(x.after_cubic)/floor
        points.append(dict(**md,gain_offset=h,area=x.area,projected_speed=x.projected_speed,
            full_speed=np.hypot(x.projected_speed,x.offplane_speed),direct_gap=x.direct_gap,exact_gap=x.exact_gap,floor=floor,signal=signal,resolved=signal>10,
            after_cubic=r4,after_quartic=r5,C4_effective=r4/h**4,C4_archived=x.after_cubic/h**4,
            C4_direct_effective=(x.direct_gap-c['C2']*h*h-c['C3']*h**3)/h**4,
            A4_effective=(x.area-c['A2']*h*h-c['A3']*h**3)/h**4,
            S2_effective=(x.projected_speed-c['S0']-c['S1']*h)/h**2,
            loss_effective=x.projection_bias/h**4,quartic_gap=x.exact_gap-r5,
            constant_effective=(x.control_gap-c['C2']*h*h)/h**4,
            matched_effective=(x.pace_gap-c['C2']*h*h-parent.C3_pace*h**3)/h**4))
    for lo in (.000025,.00005,.0001,.0002):
        pts=[pt for pt in points if lo<=pt['gain_offset']<=10*lo]
        def vec(k):return np.array([p[k] for p in pts])
        h=vec('gain_offset')
        def fit(k):return float(np.linalg.lstsq(np.vander(h/h.max(),3,increasing=True),vec(k),rcond=None)[0][0])
        x,y,a,s=map(fit,('C4_effective','C4_direct_effective','A4_effective','S2_effective'))
        archived=fit('C4_archived')
        if comparison is not None:
            row=comparison[comparison.h_min==lo]
            require(len(row)==1 and rel(archived,row.iloc[0].C4_fit)<1e-10,'Frozen v98 fit mismatch')
        ratio=float(min(vec('signal')))
        errors=[rel(i,j) for i,j in zip([x,y,a,s],[c['C4'],c['C4'],c['A4'],c['S2']])]
        windows.append(dict(**md,h_min=lo,h_max=10*lo,count=len(pts),min_signal=ratio,resolved=ratio>10,
            C4_fit=x,C4_v98_fit=archived,C4_direct_fit=y,A4_fit=a,S2_fit=s,
            C4_error=errors[0],C4_direct_error=errors[1],A4_error=errors[2],S2_error=errors[3],
            loss_fit=fit('loss_effective'),constant_fit=fit('constant_effective'),matched_fit=fit('matched_effective'),
            **arc_fit(h,vec('full_speed'),vec('exact_gap'),vec('floor'),c),
            passed=bool(ratio>10 and max(errors)<.01)))
    return points,windows

def summary_report(led,rep):
    out=['# Population Geometry v99','', '## Analytic quartic transport, projected-speed curvature and area–velocity coupling','',
         'Synthetic fixture.' if rep['arguments']['self_test'] else 'Four frozen matrix cases from v84, compared with the archived v98 run.',
         '', 'The coefficients come from order-three implicit branch equations. All finite-offset estimates are checks. The rate is measured per gain fraction at fixed perturbation radius.',
         '', '| Q | z | δ | C4 | Area | Mixed | Speed | Area % | Mixed % | Speed % | FD / 6 | Windows / 4 | Status |',
         '|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|']
    for r in led['analytic']:
        out.append('| {Q} | {z:g} | {target_delta:g} | {C4:.7f} | {area_term:.5f} | {mixed_term:.5f} | {projected_speed_term:.5f} | {area_pct:.4f} | {mixed_pct:.4f} | {projected_speed_pct:.4f} | {stencil_pass} | {window_pass} | {status} |'.format(**r))
    a=led['analytic'];coords=led['parameter_control']
    out+=['','## Checks','',f"Maximum relative C4 discrepancy with the vector transport expansion is {max(x['direct_C4_error'] for x in a):.4g}. Both analytic evaluations share the branch coefficients.",
        '',f"The area share spans {min(x['area_pct'] for x in a):.4f}% to {max(x['area_pct'] for x in a):.4f}% in the original gain coordinate. Across the auxiliary parameter controls it spans {min(x['area_pct'] for x in coords):.4f}% to {max(x['area_pct'] for x in coords):.4f}%. These are sample ranges.",
        '', 'The overlapping windows retain weak signals in the CSV. Only rows with resolved=true enter the tolerance check. The residual after quartic subtraction has no assigned power law.']
    if not rep['arguments']['self_test']:
        x,y=[r for r in a if r['z']==14 and r['target_delta']==.006]
        out+=['','## Matched z and target','',f"Comparing Q={x['Q']} with Q={y['Q']}, the mixed term changes from {x['mixed_term']:.5f} to {y['mixed_term']:.5f}. Its share rises as C4 falls. The projected-speed term accounts arithmetically for {100*(x['projected_speed_term']-y['projected_speed_term'])/(x['C4']-y['C4']):.3f}% of the difference in C4. The two releases have different radii and gains. This comparison alone cannot isolate a causal Q effect."]
    out+=['','## Normalized hard arclength','',
          'The auxiliary coordinate is the arclength of the aligned hard endpoint divided by its initial speed. The path gap is a velocity norm, so its value is rescaled by the derivative of the inverse coordinate map. Only the fourth coefficient carries the reported sign. The leading gap remains positive.','',
          '| Q | z | δ | Arc C4 | Area | Mixed | Projected speed | Windows / 4 | Status |',
          '|---:|---:|---:|---:|---:|---:|---:|---:|:---|']
    for r in a:
        out.append('| {Q} | {z:g} | {target_delta:g} | {arc_C4:.6f} | {arc_area_term:.6f} | {arc_mixed_term:.3g} | {arc_speed_term:.6f} | {arc_window_pass} | {arc_status} |'.format(**r))
    out+=['','The arc screen is separate from the primary gain-coordinate screen. It tests a finite reconstruction using fitted speed integrals of two degrees. A single resolved window is a limited cross-check.']
    out+=['',f"After returning the five quadratic parameter controls to normalized arclength, the maximum relative C4 discrepancy is {max(x['arc_invariance_error'] for x in coords):.3g}. All controls preserve the initial gain scale."]
    out+=['','## Scope','']+['- '+v for v in rep['limitations']]+['','Independent field verification is recorded separately below when run.']
    return '\n'.join(out)+'\n'

def main():
    a=arguments()
    fixtures()
    p84,p96,p98,digests=read_inputs(a)
    out=Path(a.out_dir)
    require(not out.exists() or not any(out.iterdir()),'Output must be empty')
    out.mkdir(parents=True,exist_ok=True)
    bank=groups(p84,'bank_matrices',KEY[:-1],False)
    gram=groups(p84,'gram_matrices',KEY+['region'],False)
    summary=groups(p98,'release');st=groups(p96,'stiffness');prev=groups(p98,'holonomy')
    require(set(summary)==set(st)==set(prev) and len(st)==(1 if a.self_test else 4),'Parent bank mismatch')
    idx=['Q','z','target_delta','target_channel']
    prior=groups(ROOT,'v98_measured_comparison',idx) if not a.self_test else {}
    led={n:[] for n in 'analytic branch_checks jets parameter_control finite windows stencil_checks vectors'.split()}
    for key,rows in summary.items():
        z=rows.iloc[0];e=float(z.error);gain=float(z.eta0)
        meta=dict(zip(KEY,key));md=dict(**meta,error=e,eta0=gain)
        require(z.status=='consistent_local' and len(rows)==1,'Incomplete parent')
        print('V99 BANK',dict(zip(idx,[md[k] for k in idx])),flush=True)
        b=bank[key[:-1]];A=np.zeros((6,24))
        A[b.output_channel.to_numpy(int),((b.source_center.to_numpy(int)-2)//2)*6+b.input_channel.to_numpy(int)]=b.coefficient
        G,H=v85.unpack(gram[key+('whole',)]);F,_,ge=v85.factor(G);T,_,he=v85.factor(H)
        require(max(ge,he)<1e-9 and len(b)==144,'Gram or target reconstruction')
        G=F.T@F;H=T.T@T;u=v86.unit(A[int(z.target_channel)])
        seed=v94.legacy_seed(G,H,u,e,st[key].iloc[0].ratio,gain)
        s,_,_=v94.solve(G,H,u,e,seed)
        r,rr=solve_branch(s,e,False);q,qq=solve_branch(s,e,True)
        c=quartic(r,q);directs=direct(r,q)
        c.update(arc_check(r,q,c))
        c['direct_C4_error']=rel(directs['direct_C4'],c['C4'])
        derror=max(rel(directs['direct_'+k],c[k]) for k in ('C2','C3','C4'))
        p,R,L,AR,AL,jerr=release_jets(G,H,u,e,s)
        replay=max(norm(r[0]-p),norm(r[1]-R),norm(q[1]-L),norm(tangent(p,2*r[2])-AR),
            norm(tangent(p,2*q[2])-AL),abs(s['k']-gain-e),jerr,
            *[rel(c[k],z[k]) for k in ('A2','A3','C2','C3')])
        Q=np.linalg.qr(np.random.default_rng(99).normal(size=(24,24)))[0]
        rot=quartic(r@Q,q@Q)
        rot_error=max(abs(rot[k]-c[k])/max(1.,abs(c[k])) for k in CHECK)
        for tag,jet,info in [('regular',r,rr),('hard_aligned',q,qq)]:
            led['branch_checks'].append(dict(**md,branch=tag,**info))
            for order,vec in enumerate(jet):
                led['jets'].append(dict(**md,branch=tag,order=order,**{f'v{i}':v for i,v in enumerate(vec)}))
        param_error=0.
        for k in (-1.,-.5,0.,.5,1.):
            cc=quartic(reparam(r,k),reparam(q,k))
            law=c['C4']+5*k*c['C3']+5*k*k*c['C2']
            err=max(rel(cc['C4'],law),rel(cc['A4'],c['A4']+3*k*c['A3']+k*k*c['A2']))
            other=arc_check(reparam(r,k),reparam(q,k),cc)
            restore=rel(other['arc_C4'],c['arc_C4'])
            param_error=max(param_error,err,restore)
            led['parameter_control'].append(dict(**md,k=k,C4_law=law,law_error=err,restored_arc_C4=other['arc_C4'],arc_invariance_error=restore,**{n:cc[n] for n in ('C4',)+SPLIT+('area_pct','mixed_pct','projected_speed_pct')}))
        cache={}
        def at(x):
            if x not in cache:
                h=v95.hard(G,H,u,e,gain+x,s['x'])
                z1=v95.regular(G,H,u,e,gain+x,[s['r'],0.,s['mu']])
                require(z1['s']>5e-10,'Regular excess unresolved')
                cache[x]=(unit(z1['d']),unit(h['plus']),z1['c'],h['c'])
            return cache[x]
        for x in PROBES:
            w,v,cr,ch=at(x)
            for tag,cc,ww in [('hard_aligned',ch,v),('regular',cr,w)]:
                led['vectors'].append(v95.vectorrow(meta,A,F,T,cc,e*ww,e,gain+x,x,tag))
        fds=[dict(**md,**branch_check(r,q,c,at,d)) for d in STEPS]
        hist=None if a.self_test else prior[tuple(meta[k] for k in idx)]
        pts,wins=compare_parent(prev[key],c,z,md,hist)
        led['finite'].extend(pts);led['windows'].extend(wins);led['stencil_checks'].extend(fds)
        na=sum(w['arc_passed'] for w in wins);nw=sum(w['passed'] for w in wins);nf=sum(f['passed'] for f in fds)
        kkt=max(o[k] for o in [rr,qq] for k in ('constraint','unit_error','residual'))
        ok=(max(kkt,replay)<1e-7 and max(rr['cond'],qq['cond'])<1e10 and
            max(c['arc_error'],derror,directs['low_order_error'],rot_error,param_error)<1e-9 and nw>=2 and nf>=2)
        row=dict(**md,**c,**directs,direct_error=derror,rotation_error=rot_error,
            replay_error=replay,kkt_error=kkt,parameter_error=param_error,
            stencil_pass=nf,window_pass=nw,arc_window_pass=na,arc_status='resolved_local' if na>=1 and all(w['arc_passed'] for w in wins if w['arc_resolved']) else 'review_required',status='consistent_local' if ok else 'review_required')
        led['analytic'].append(row)
        print('V99 C4 {C4:.10f}  area {area_pct:.5f}%  mixed {mixed_pct:.5f}%  speed {projected_speed_pct:.5f}%  FD {stencil_pass}/6  windows {window_pass}/4  {status}  arc C4 {arc_C4:.8f}  arc windows {arc_window_pass}/4  {arc_status}'.format(**row),flush=True)
    for k,data in led.items():
        pd.DataFrame(data).to_csv(out/(k+'.csv'),index=False)
    report=dict(classification='LOCAL_POSITIVE_GAIN_QUARTIC_TRANSPORT',arguments=vars(a),**digests,
        versions=dict(python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,pandas=pd.__version__),
        rows={k:len(v) for k,v in led.items()},consistent=sum(x['status']=='consistent_local' for x in led['analytic']),
        limitations=['One-sided gain expansion on two smooth local branches at a simple release.',
        'Short geodesic sides and the projected hard velocity on a Euclidean unit sphere.',
        'No global continuation or dynamical stability claim. The shares depend on the gain coordinate.',
        'Matrix and field checks have distinct scopes. Field checks sample finite witnesses only.'])
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n')
    (out/'csv_dictionary.json').write_bytes((ROOT/'V99_CSV_DICTIONARY.json').read_bytes())
    (out/'SCIENTIFIC_REPORT.md').write_text(summary_report(led,report))
    v85.write_manifest(out)
    print('V99 REPORT',report['rows'],flush=True)
    if report['consistent']!=len(summary):raise SystemExit('V99 REVIEW REQUIRED')
    print('V99 MATRIX PASS',report['consistent'],flush=True)
if __name__=='__main__':main()
