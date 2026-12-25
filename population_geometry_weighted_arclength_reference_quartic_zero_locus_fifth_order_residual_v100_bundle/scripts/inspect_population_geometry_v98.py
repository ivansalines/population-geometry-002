#!/usr/bin/env python3
"""Geodesic holonomy, transverse release scaling and higher-order transport curvature."""
import argparse,json,platform,sys
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from inspect_population_geometry_v97 import v96,v95,v94,v85,v86,unit,logmap,pt,norm
from preview_v97_transport import KEY,ROOT,auth
from preview_v98_scaling import auth97
from geometry_v98 import test_geometry,release_jets,coefficients,triangle,control,tangent
OFFSETS=np.array([1,2,5,10,20,25,40,50,75,100,125,150,200,250,300,400,500,600,750,800,1000,1200,1500,2000,2500,3000,4000,5000,7500,10000])/1e6
PROBES=[.0002,.001,.005]
STEPS=[1e-5,2.5e-5,5e-5,.0001,.00025,.0005]
def groups(p,n,k=KEY,roundtrip=True):
    return {i:t for i,t in pd.read_csv(p/(n+'.csv'),float_precision='round_trip' if roundtrip else None).groupby(k,sort=True)}
def require(ok,msg):
    if not ok:raise ValueError(msg)
def rel(x,y):return abs(x-y)/max(abs(y),1e-14)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--parent-v84',default='population_geometry_v84')
    ap.add_argument('--parent-v97',default='population_geometry_v97')
    ap.add_argument('--out-dir',default='population_geometry_v98')
    ap.add_argument('--self-test',action='store_true');a=ap.parse_args()
    test_geometry()
    p84=ROOT/'tests/v84_preflight/synthetic' if a.self_test else Path(a.parent_v84)
    p97=ROOT/'parent_v97_preflight/synthetic' if a.self_test else Path(a.parent_v97)
    p96=ROOT/'parent_v96_preflight/synthetic' if a.self_test else ROOT/'parent_v97_preflight/measured_v96'
    m84=v85.authenticate(p84,a.self_test);m97=auth97(p97,a.self_test);m96=auth(p96,a.self_test)
    rep97=json.loads((p97/'run_report.json').read_text())
    require(rep97['parent_v84']==m84 and rep97['parent_v96']==m96,'incompatible v97 parents')
    out=Path(a.out_dir);require(not out.exists() or not any(out.iterdir()),'Output must be empty');out.mkdir(parents=True,exist_ok=True)
    bank=groups(p84,'bank_matrices',KEY[:-1],False);gram=groups(p84,'gram_matrices',KEY+['region'],False)
    summary=groups(p97,'transport');st=groups(p96,'stiffness');prev=groups(p97,'finite_transport')
    require(set(summary)==set(st)==set(prev) and len(st)==(1 if a.self_test else 4),'parent bank mismatch')
    led={n:[] for n in 'release holonomy windows stencil_checks jets vectors failed_points'.split()}
    for key,rows in summary.items():
        z=rows.iloc[0];e=float(z.error);gain=float(z.eta0);meta=dict(zip(KEY,key));md=dict(**meta,error=e,eta0=gain)
        require(z.status=='consistent_local' and len(rows)==1,'parent review needed')
        print('V98 BANK',meta,flush=True)
        b=bank[key[:-1]];A=np.zeros((6,24));A[b.output_channel.to_numpy(int),((b.source_center.to_numpy(int)-2)//2)*6+b.input_channel.to_numpy(int)]=b.coefficient
        G,H=v85.unpack(gram[key+('whole',)]);F,_,ge=v85.factor(G);T,_,he=v85.factor(H)
        require(max(ge,he)<1e-9,'Gram reconstruction')
        G=F.T@F;H=T.T@T;u=v86.unit(A[int(z.target_channel)])
        seed=v94.legacy_seed(G,H,u,e,st[key].iloc[0].ratio,gain);s,_,_=v94.solve(G,H,u,e,seed)
        p,R,L,AR,AL,jerr=release_jets(G,H,u,e,s)
        c=coefficients(R,L,AR,AL)
        for qty,v in zip(['release','regular_velocity','hard_velocity','regular_acceleration','hard_acceleration'],[p,R,L,AR,AL]):
            led['jets'].append(dict(**md,quantity=qty,**{f'v{i}':x for i,x in enumerate(v)}))
        replay=max(abs(R@R-z.regular_sq),abs(L@L-z.hard_sq),abs(-2*R@L-z.transport_cross),abs(s['k']-gain-e))
        Q=np.linalg.qr(np.random.default_rng(98).normal(size=(24,24)))[0]
        rot=coefficients(Q@R,Q@L,Q@AR,Q@AL)
        rot_err=max(abs(rot[k]-c[k])/max(1.,abs(c[k])) for k in c)
        cache={};local=[];fds=[];wins=[]
        def at(x):
            if x in cache:return cache[x]
            h=v95.hard(G,H,u,e,gain+x,s['x']);r=v95.regular(G,H,u,e,gain+x,[s['r'],0.,s['mu']])
            if r['s']<=5e-10:raise ValueError('regular excess unresolved')
            cache[x]=(unit(r['d']),unit(h['plus']),r['c'],h['c'],r['s'])
            return cache[x]
        def velocity(x,step):
            def diff(j,b):
                a0=sum(k*logmap(b,at(x+i*step)[j]) for i,k in [(-2,1),(-1,-8),(1,8),(2,-1)])/(12*step)
                return tangent(b,a0)
            return diff(0,at(x)[0]),diff(1,at(x)[1])
        for h in OFFSETS:
            try:
                r,q,cr,ch,ex=at(h)
                step=min(h/10,1.25e-5)
                vr,vq=velocity(h,step);wr,wq=velocity(h,2*step)
                geo=triangle(p,r,q,vq);coarse=triangle(p,r,q,wq)
                n=unit(logmap(r,q));Y=vr-pt(q,r,vq);op=-Y@n;tr=norm(tangent(n,Y))
                ctl=control(p,R,L,h);gap=geo['exact_gap'];res=gap-c['C2']*h*h
                paced=control(p,R,L,h,c['gamma_regular'],c['gamma_hard'])
                match=prev[key][np.isclose(prev[key].gain_offset,h,atol=1e-15,rtol=0)]
                parent_err=max(abs(match.iloc[0].via_release_difference-geo['direct_gap']),abs(match.iloc[0].transverse-tr),abs(match.iloc[0].opening-op)) if len(match) else np.nan
                alt=triangle(Q@p,Q@r,Q@q,Q@vq)
                row=dict(**md,gain_offset=h,step=step,excess=ex,**geo,opening=op,transverse=tr,
                    T_scaled=tr/h,A_scaled=geo['area']/h**2,C_scaled=gap/h**2,C3_scaled=res/h**3,
                    path_residual=res,after_cubic=res-c['C3']*h**3,control_gap=ctl,control_cubic=(ctl/h**2-c['C2'])/h,
                    path_minus_control=gap-ctl,pace_gap=paced,bending_scaled=(gap-paced)/h**3,pace_scaled=(paced-ctl)/h**3,step_gap_error=abs(gap-coarse['exact_gap']),
                    velocity_error=max(norm(vr-wr),norm(vq-wq)),parent_error=parent_err,
                    rotation_error=abs(alt['exact_gap']-gap))
                require(np.isfinite([v for k,v in row.items() if isinstance(v,(float,np.floating)) and k!='parent_error']).all(),'nonfinite sample')
                if h in PROBES:
                    for tag,cc,ww in [('hard_aligned',ch,q),('regular',cr,r)]:
                        led['vectors'].append(v95.vectorrow(meta,A,F,T,cc,e*ww,e,gain+h,h,tag))
                local.append(row);led['holonomy'].append(row)
            except (ValueError,np.linalg.LinAlgError,FloatingPointError) as err:
                led['failed_points'].append(dict(**md,phase='holonomy',gain_offset=h,reason=str(err)))
        for d in STEPS:
            try:
                pts=[at(i*d) for i in range(1,5)]
                def accel(j):
                    return tangent(p,sum(k*logmap(p,o[j]) for k,o in zip([-104,114,-56,11],pts))/(12*d*d))
                ar,al=accel(0),accel(1);cc=coefficients(R,L,ar,al)
                er=max(norm(ar-AR)/norm(AR),norm(al-AL)/norm(AL))
                et=rel(cc['T1'],c['T1']);ec=rel(cc['C3'],c['C3'])
                row=dict(**md,step=d,acceleration_error=er,T1_fd=cc['T1'],C3_fd=cc['C3'],T1_error=et,C3_error=ec,passed=bool(max(er,et,ec)<.001))
                fds.append(row);led['stencil_checks'].append(row)
            except (ValueError,np.linalg.LinAlgError,FloatingPointError) as err:
                led['failed_points'].append(dict(**md,phase='stencil',gain_offset=d,reason=str(err)))
        for lo in [.000025,.00005,.0001,.0002]:
            sub=[x for x in local if lo<=x['gain_offset']<=10*lo]
            if len(sub)<5:continue
            def col(k):return np.array([x[k] for x in sub])
            hh=col('gain_offset')
            def exponent(k):
                y=abs(col(k))
                return np.polyfit(np.log(hh),np.log(y),1)[0] if min(y)>0 else np.nan
            def intercept(k):return np.polynomial.polynomial.polyfit(hh/max(hh),col(k),2)[0]
            t1,c2,c3=map(intercept,['T_scaled','C_scaled','C3_scaled'])
            et,eq,ec=rel(t1,c['T1']),rel(c2,c['C2']),rel(c3,c['C3'])
            eb=abs(intercept('bending_scaled')-c['C3_bend'])/max(abs(c['C3']),1e-14)
            ep=abs(intercept('pace_scaled')-c['C3_pace'])/max(abs(c['C3']),1e-14)
            floor=np.maximum.reduce([col('step_gap_error'),col('chord_error'),col('rotation_error'),np.full(len(sub),5e-15)])
            resolved=min(abs(col('path_residual'))/floor)
            sb=min(abs(col('exact_gap')-col('pace_gap'))/floor)
            bend_rel=rel(intercept('bending_scaled'),c['C3_bend'])
            row=dict(**md,h_min=lo,h_max=10*lo,count=len(sub),transverse_power=exponent('transverse'),path_power=exponent('exact_gap'),
                residual_power=exponent('path_residual'),post_cubic_power=exponent('after_cubic'),control_power=exponent('control_cubic'),
                T1_fit=t1,C2_fit=c2,C3_fit=c3,T1_error=et,C2_error=eq,C3_error=ec,min_signal=resolved,pace_error=ep,bend_error=eb,bend_relative_error=bend_rel,min_bend_signal=sb,
                bend_resolved=bool(sb>10 and bend_rel<.02),
                passed=bool(max(et,eq,ec,ep,eb)<.005 and resolved>10))
            wins.append(row);led['windows'].append(row)
        def mx(k):return max((x[k] for x in local if np.isfinite(x[k])),default=np.inf)
        nf=sum(x['passed'] for x in fds);nw=sum(x['passed'] for x in wins)
        nb=sum(x['bend_resolved'] for x in wins)
        closed=max(mx(k) for k in ('area_error','reverse_error','roundtrip_error','chord_error','rotation_error'))
        nreplay=sum(int(np.isfinite(x['parent_error'])) for x in local)
        ok=bool(len(local)==len(OFFSETS) and nreplay==16 and len(fds)==6 and nf>=2 and len(wins)==4 and nw>=2 and
            max(jerr,replay,rot_err,mx('parent_error'))<1e-7 and closed<1e-10 and mx('velocity_error')<1e-4)
        row=dict(**md,**c,jet_error=jerr,release_replay_error=replay,rotation_error=rot_err,max_geometry_error=closed,
            max_parent_error=mx('parent_error'),max_velocity_error=mx('velocity_error'),parent_count=nreplay,
            finite_count=len(local),stencil_pass=nf,window_pass=nw,bend_windows=nb,status='consistent_local' if ok else 'review_required')
        led['release'].append(row)
        print('V98 RESULT',row,flush=True)
    dictionary=json.loads((ROOT/'V98_CSV_DICTIONARY.json').read_text())
    for k,data in led.items():
        if data:table=pd.DataFrame(data)
        elif k=='failed_points':table=pd.DataFrame(columns=KEY+['error','eta0','phase','gain_offset','reason'])
        else:table=pd.DataFrame(columns=list(dictionary['tables'][k+'.csv']['columns']))
        table.to_csv(out/(k+'.csv'),index=False)
    report=dict(classification='LOCAL_UNIT_SPHERE_GEODESIC_TRIANGLES',arguments=vars(a),parent_v84=m84,parent_v96=m96,parent_v97=m97,
        versions=dict(python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,pandas=pd.__version__),
        rows={k:len(v) for k,v in led.items()},consistent=sum(x['status']=='consistent_local' for x in led['release']),
        limitations=['Static derivatives per gain fraction at fixed radius. Local simple branches only.',
        'The loop follows shortest geodesic segments. Curved branch paths would define a different loop.',
        'Finite precision and overlapping windows. Post-cubic slopes are descriptive only.'])
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n')
    (out/'csv_dictionary.json').write_bytes((ROOT/'V98_CSV_DICTIONARY.json').read_bytes())
    summary=pd.DataFrame(led['release'])[['Q','z','target_delta','T1','C2','C3_regular','C3_hard','C3_speed','C3','C3_pace','C3_bend','stencil_pass','window_pass','bend_windows','status']]
    text='# v98 Geodesic holonomy and transverse release\n\n'+str(report['consistent'])+' of '+str(len(summary))+' banks passed local checks. The analytic coefficients predict transverse speed T1 h and the path difference C2 h² + C3 h³.\n\n~~~\n'+summary.to_string(index=False)+'\n~~~\n\n'
    text+='The bending contribution is separately resolved when at least two windows pass the stricter bend test. Check bend_windows even when status is consistent_local.\n\n'
    for row in led['holonomy']:
        if row['gain_offset']==.01:
            text+='Q{Q} z{z} delta {target_delta} at h=0.01 gives transverse speed {transverse:.7g}, path difference {exact_gap:.7g}, residual before cubic correction {path_residual:.5g} and after {after_cubic:.5g}.\n\n'.format(**row)
    (out/'SCIENTIFIC_REPORT.md').write_text(text+'\n'.join(report['limitations'])+'\n')
    v85.write_manifest(out);print('V98 COMPLETE',report,flush=True)
if __name__=='__main__':main()
