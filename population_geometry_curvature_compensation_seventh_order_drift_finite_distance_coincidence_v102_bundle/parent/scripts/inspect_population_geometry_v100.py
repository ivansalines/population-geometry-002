#!/usr/bin/env python3
"""Population Geometry v100. Weighted arclength, quartic zero locus and the fifth-order residual."""
import argparse, json, platform
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
import scipy
from inspect_population_geometry_v99 import KEY,ROOT,read_inputs,groups,verify_files,v85,v86,v94,v95
from quintic_v100 import (fixtures,guard_test,solve_branch,clock,roots,area_route,
                          direct_route,weighted_jets,must,norm)
from endpoints_v100 import Endpoints
from finite_v100 import (H,PROBES,CHECKS,DEGREES,Sample,windows,sign_sweep,isolate)
from decimal_v100 import replay,DIGITS
from report_v100 import report_md

PIN='7f9e6e9616de400cf1bcd8440700cb9f8d9df73221918ce20721afc02b8b14eb'

def options():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--parent-v84',help='Optional original v84 results instead of included rows')
    p.add_argument('--parent-v99',help='Optional original v99 results instead of included snapshot')
    p.add_argument('--self-test',action='store_true')
    p.add_argument('--out-dir',default='population_geometry_v100')
    a=p.parse_args()
    must(__debug__,'Historical assertions must be enabled')
    must(not (a.self_test and (a.parent_v84 or a.parent_v99)),'Use synthetic or measured inputs separately')
    return a

def prepare(a):
    p84,p96,_,checks=read_inputs(SimpleNamespace(parent_v84=a.parent_v84,parent_v98=None,self_test=a.self_test))
    p99=ROOT/'parent_v99_preflight/synthetic' if a.self_test else (Path(a.parent_v99) if a.parent_v99 else ROOT/'v99_measured')
    checks['parent_v99']=verify_files(p99,None if a.self_test else 'PARENT_V99_OUTPUT_SHA256.txt')
    must(a.self_test or checks['parent_v99']==PIN,'Unexpected parent')
    prior=json.loads((p99/'run_report.json').read_text())
    must(all(prior[k]==checks[k] for k in ('parent_v84','parent_v96','parent_v98')),'Inconsistent parents')
    must(prior['independent_checks']['rows']==(12 if a.self_test else 48),'Unchecked v99')
    banks=groups(p84,'bank_matrices',KEY[:-1],False)
    grams=groups(p84,'gram_matrices',KEY+['region'],False)
    cases=groups(p99,'analytic')
    st=groups(p96,'stiffness');prev=groups(p99,'vectors')
    must(set(cases)==set(prev)==set(st) and len(cases)==(1 if a.self_test else 4),'Parent cases')
    comparison={} if a.self_test else groups(ROOT,'v99_measured_comparison',['Q','z','target_delta','target_channel'])
    def jobs():
        for key,rows in cases.items():
            z=rows.iloc[0];e=float(z.error);gain=float(z.eta0)
            meta=dict(zip(KEY,key));b=banks[key[:-1]]
            must(len(rows)==1 and z.status=='consistent_local' and len(b)==144,'Incomplete parent case')
            A=np.zeros((6,24))
            A[b.output_channel.to_numpy(int),((b.source_center.to_numpy(int)-2)//2)*6+b.input_channel.to_numpy(int)]=b.coefficient
            G,M=v85.unpack(grams[key+('whole',)]);F,_,ge=v85.factor(G);T,_,he=v85.factor(M)
            must(max(ge,he)<1e-9,'Gram factors')
            G=F.T@F;M=T.T@T;u=v86.unit(A[int(z.target_channel)])
            seed=v94.legacy_seed(G,M,u,e,st[key].iloc[0].ratio,gain)
            state,_,_=v94.solve(G,M,u,e,seed)
            ref=None if a.self_test else comparison[(z.Q,z.z,z.target_delta,z.target_channel)].iloc[0]
            yield meta,z,A,F,T,state,ref,prev[key]
    return checks,jobs()

def case(led,meta,z,A,F,T,state,ref,prev):
    e=float(z.error)
    model=Endpoints(state,e);eta=float(model.eta)
    md=dict(**meta,error=e,eta0=eta)
    def log(table,**row):led[table].append(dict(**md,**row))
    print('V100 BANK Q%d  z=%g  delta=%g'%(z.Q,z.z,z.target_delta),flush=True)
    r,ur=solve_branch(model,False);q,uq=solve_branch(model,True)
    for name,x,check in [('regular',r,ur),('hard_aligned',q,uq)]:
        log('branch_checks',branch=name,**check)
        for k,vec in enumerate(x):
            log('jets',branch=name,order=k,**{f'v{j}':v for j,v in enumerate(vec)})
    area,speed,C=area_route(r,q);C2,C3,C4,C5,C6=C
    direct=direct_route(r,q);d=clock(r,q,C)
    M=np.linalg.qr(np.random.default_rng(100).normal(size=(24,24)))[0]
    turned=area_route(r@M,q@M)[2]
    rotation_error=max(abs(turned-C)/np.maximum(1.,abs(C)))
    dual_error=max(abs(direct-C)/np.maximum(1.,abs(C)))
    replay_error=max(abs(eta-float(z.eta0)),*(abs(v-z[n])/max(1.,abs(z[n])) for n,v in zip(['C2','C3','C4','arc_C4'],[*C[:3],d['c4'](1.)])))
    kkt_error=max(float(c[n]) for c in (ur,uq) for n in ('constraint','unit_error','residual'))
    orders={};special={};qroots=[]
    for power in (4,5):
        poly=d['c'+str(power)]
        kind,zeros=roots(poly)
        special[power]=kind;orders[power]=[x for x,t in zeros]
        for j,(x,typ) in enumerate(zeros,1):
            log('coefficient_zeros',power=power,root_id=j,alpha=x,kind=typ,slope=poly.deriv()(x),
                C4=d['c4'](x),C5=d['c5'](x))
            if power==4:
                must(typ=='simple','Quartic root requires non-simple or endpoint analysis')
                qroots.append(x)
    must(qroots,'No isolated simple quartic root in the frozen case')
    root_replay=0.
    if ref is not None:
        must(len(qroots)==int(ref.ref_root_count),'v99 root count')
        root_replay=max(abs(x-ref[f'ref_alpha_{i}']) for i,x in enumerate(qroots,1))
    # Uniform scan is for display. Polynomial roots are not tied to it.
    for a in np.linspace(0,1,401):
        log('weights',alpha=a,C3=d['c3'](a),C4=d['c4'](a),C5=d['c5'](a),slope4=d['c4'].deriv()(a))
    targets=[]
    for j,x in enumerate(qroots,1):
        rw,qw,inv=weighted_jets(r,q,x)
        aw,sw,cw=area_route(rw,qw);dv=direct_route(rw,qw)
        poly5=d['c5'](x);slope4=d['c4'].deriv()(x)
        terms=aw[:4]*sw[3::-1]
        agreement=max(max(abs(cw-dv)/np.maximum(1.,abs(cw))),
            max(abs(cw[:4]-[C2,d['c3'](x),d['c4'](x),poly5])/np.maximum(1.,abs(cw[:4]))),
            max(abs(inv[2:5]-[d[k](x) for k in ('k','m','n')])/np.maximum(1.,abs(inv[2:5]))))
        near=min(orders[5],key=lambda y:abs(y-x),default=np.nan)
        scale=sum(abs(terms))
        targets.append(dict(root_id=j,alpha=x,C2=C2,C3=cw[1],C4=cw[2],C5=cw[3],C6=cw[4],
            C5_polynomial=poly5,C5_vector=dv[3],C6_vector=dv[4],series_error=agreement,
            slope4=slope4,drift=-poly5/slope4,alpha5_nearest=near,separation=abs(x-near),
            endpoint_distance=min(x,1.-x),A5_S0=terms[3],A4_S1=terms[2],A3_S2=terms[1],A2_S3=terms[0],
            retained_fraction=abs(cw[3])/scale if scale else np.nan,
            t_equal=abs(cw[3]/cw[4]) if abs(cw[4])>1e-14 else np.nan))
    prec=replay(model,targets)
    for cr,(stats,points) in zip(targets,prec):
        cr.update(stats)
        for pt in points:log('decimal_samples',root_id=cr['root_id'],alpha=cr['alpha'],**pt)
    # Samples at each increment are shared by all alpha values.
    base=model.rates(0.)
    samples=[];prior_error=0.;spectral_error=0.;replayed=0
    for h in H:
        sm=Sample(model,h,base);samples.append(sm)
        will_test=h in PROBES
        if h in CHECKS:
            # Separately re-solve reduced spectral equations at the probe offsets.
            hard=v95.hard(state['G'],state['H'],state['u'],e,eta+h,state['x'])
            reg=v95.regular(state['G'],state['H'],state['u'],e,eta+h,[state['r'],0.,state['mu']])
            for (endpoint,vel,source),name,cc,ww in zip(model.at(h),['regular','hard_aligned'],[reg['c'],hard['c']],[reg['d'],hard['plus']]):
                spectral_error=max(spectral_error,norm(cc-source),norm(ww/e-endpoint))
                if will_test:
                    led['vectors'].append(v95.vectorrow(meta,A,F,T,np.array(source,float),np.array(e*endpoint,float),e,eta+h,h,name))
                else:
                    old=prev[(prev.branch==name)&(prev.gain_offset==h)]
                    must(len(old)==1,'Historical vector key')
                    for key,v in [('c',source),('d',endpoint*e)]:
                        prior_error=max(prior_error,norm(old.iloc[0][[key+str(j) for j in range(24)]].to_numpy(float)-v))
                    replayed+=1
        for n in DEGREES:
            w,s=sm.weights[n]
            for j,(wt,ratio) in enumerate(zip(w,s)):
                log('quadrature',h=h,degree=n,node=j,weight=wt,rate2_regular=ratio[0],rate2_hard=ratio[1])
        rr=isolate(lambda x:sm.reduced(x,C2,d['c3']))
        sm.observed=rr
        for j,x in enumerate(rr,1):
            log('moving_zeros',h=h,root_id=j,alpha_finite=x,observed_count=len(rr),closure=float(sm.reduced(x,C2,d['c3'])))
        log('profiles',**sm.info,field_probe=bool(will_test),observed_count=len(rr))
    must(replayed==6,'Historical probe coverage')
    sweep=sign_sweep(samples,C,d,orders)
    for item in sweep:log('zero_fits',**item)
    for cr in targets:
        j=cr['root_id'];x=cr['alpha'];local=[]
        for sm in samples:
            obs=sm.observations(x,C,d,cr)
            u=sm.observed[j-1] if len(sm.observed)==len(qroots) else np.nan
            obs.update(alpha_finite=u,drift_effective=(u-x)/sm.h,alpha_linear=x+cr['drift']*sm.h,
                displacement=u-x)
            local.append(obs);log('finite',root_id=j,alpha=x,**obs)
        ww=windows(local,cr)
        for w in ww:log('windows',root_id=j,alpha=x,**w)
        nres,nfit,ndrift,ndom=[sum(x[k] for x in ww) for k in ['resolved','fifth_pass','drift_pass','dominant']]
        free_shifts={k:[a['abs_shift'] for a in sweep if a['power']==k and a['counts_match'] and np.isfinite(a['abs_shift'])] for k in (4,5)}
        shift4=max(free_shifts[4],default=np.nan);shift5=max(free_shifts[5],default=np.nan)
        sep_test=(all(r['counts_match'] for r in sweep) and cr['separation']>shift4+shift5) if orders[5] else False
        ok=bool(nfit>=2 and ndrift>=2 and cr['decimal_pass'] and cr['series_error']<1e-7 and
            abs(cr['C4'])<1e-7 and abs(cr['C5'])>1e-10*max(1.,sum(abs(cr[n]) for n in ('A5_S0','A4_S1','A3_S2','A2_S3'))))
        cr.update(resolved_windows=nres,fifth_windows=nfit,drift_windows=ndrift,dominant_windows=ndom,
            resolved_offsets=sum(xx['resolved'] for xx in local),max_shift4=shift4,max_shift5=shift5,separation_screen=bool(sep_test),
            status='fifth_resolved' if ok else 'review_required')
        log('roots',**cr)
        print('V100 ROOT {root_id}  alpha={alpha:.10f}  C5={C5:+.7g}  C6={C6:+.7g}  drift={drift:+.7f}  windows={fifth_windows}/6  dominant={dominant_windows}/6  small-h power={decimal_power:.5f}  {status}'.format(**cr),flush=True)
    bankok=bool(max(dual_error,rotation_error,replay_error,root_replay,kkt_error,prior_error,spectral_error)<1.e-7 and
        max(ur['cond'],uq['cond'])<1.e10 and all(cr['status']=='fifth_resolved' for cr in targets) and
        all(len(sm.observed)==len(qroots) for sm in samples) and all(ch['counts_match'] for ch in sweep))
    coeff={f'{name}_{i}':a for name in ['c3','c4','c5'] for i,a in enumerate(d[name].coef)}
    log('banks',**{f'gain_C{i}':v for i,v in enumerate(C,2)},**coeff,roots4=len(orders[4]),roots5=len(orders[5]),
        kind4=special[4],kind5=special[5],route_error_rel=dual_error,rotation_error=rotation_error,
        v99_error=replay_error,v99_root_error=root_replay,v99_vector_error=prior_error,spectral_error=spectral_error,kkt_error=kkt_error,
        max_equation_error=model.max_residual,max_correction=model.max_correction,max_iterations=model.max_iterations,
        min_regular_excess=model.min_regular_excess,min_top_gap=model.min_top_gap,pair_count=model.count,
        status='consistent_local' if bankok else 'review_required')

def main():
    a=options();fixtures();guard_test()
    checks,jobs=prepare(a)
    out=Path(a.out_dir);must(not out.exists() or not any(out.iterdir()),'Output must be empty')
    out.mkdir(parents=True,exist_ok=True)
    led={key:[] for key in 'banks branch_checks jets weights coefficient_zeros roots profiles quadrature moving_zeros finite windows decimal_samples zero_fits vectors'.split()}
    for job in jobs:case(led,*job)
    for n,rows in led.items():
        must(len(rows)>0,'Empty frozen table '+n)
        table=pd.DataFrame(rows)
        for col in table.select_dtypes(include=['floating']).columns:table[col]=table[col].astype(float)
        table.to_csv(out/(n+'.csv'),index=False)
    report=dict(classification='WEIGHTED_ARCLENGTH_QUARTIC_ZERO_LOCUS_V100',arguments=vars(a),**checks,
        versions=dict(python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,pandas=pd.__version__,
                      longdouble_epsilon=float(np.finfo(np.longdouble).eps),decimal_digits=DIGITS),
        rows={k:len(v) for k,v in led.items()},consistent=sum(x['status']=='consistent_local' for x in led['banks']),
        fifth_resolved=sum(x['status']=='fifth_resolved' for x in led['roots']),
        limitations=['Positive gain at fixed radius on the aligned and regular local branches.',
        'Alpha weights normalized squared speeds. A root cancels one coefficient in this coordinate.',
        'Small-offset replay uses decimal arithmetic on the same input matrices. Windows overlap.',
        'Field verification samples the two endpoint responses, separately from transport derivatives.'])
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n')
    (out/'csv_dictionary.json').write_bytes((ROOT/'V100_CSV_DICTIONARY.json').read_bytes())
    (out/'SCIENTIFIC_REPORT.md').write_text(report_md(led,report))
    v85.write_manifest(out)
    print('V100 REPORT',report['rows'],flush=True)
    if report['consistent']!=len(led['banks']):raise SystemExit('V100 REVIEW REQUIRED')
    print('V100 MATRIX PASS',report['consistent'],'banks',report['fifth_resolved'],'roots',flush=True)
if __name__=='__main__':main()
