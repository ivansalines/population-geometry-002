"""Moving-reference transport of aligned witnesses at fixed radius."""
import argparse,json,platform,sys
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
import inspect_population_geometry_v96 as v96
from preview_v97_transport import KEY,ROOT,V,auth,split,tangents
v95,v94,v85,v86=v96.v95,v96.v94,v96.v85,v96.v86
norm=np.linalg.norm
def unit(x):
    if norm(x)<1e-14:raise ValueError('zero direction')
    return x/norm(x)
def logmap(p,q):
    # Unit sphere, the short great-circle arc.
    dot=float(p@q)
    if dot<=-1+1e-10:raise ValueError('ambiguous short arc')
    a=q-dot*p;n=norm(a)
    return a*(np.arctan2(n,dot)/n if n>1e-15 else 1.)
def pt(p,q,z):
    if 1+p@q<1e-10:raise ValueError('antipodal transport')
    return z-((z@q)/(1+p@q))*(p+q)
def check():
    a,b,c=np.eye(3)
    assert norm(pt(a,b,b)+a)<1e-14 and norm(pt(a,b,c)-c)<1e-14
    assert abs(norm(logmap(a,b))-np.pi/2)<1e-14
    try:pt(a,-a,c)
    except ValueError:pass
    else:raise AssertionError('short arc guard')
    assert split(a,2*a)['transport_cross']==-4 and split(a,-b)['transport_cross']==0
    print('V97 TRANSPORT AND SIGN TESTS PASS',flush=True)
def terms(C,W,N,mu,den):
    return np.array([-mu*(C@C),-(W@W),C@N@C,W@N@W,2*C@N@W])/den
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--parent-v84',default='population_geometry_v84');ap.add_argument('--parent-v96',default='population_geometry_v96')
    ap.add_argument('--self-test',action='store_true');ap.add_argument('--out-dir',default='population_geometry_v97');a=ap.parse_args()
    check()
    p84=ROOT/'tests/v84_preflight/synthetic' if a.self_test else Path(a.parent_v84)
    p96=ROOT/'parent_v96_preflight/synthetic' if a.self_test else Path(a.parent_v96)
    m84=v85.authenticate(p84,a.self_test);m96=auth(p96,a.self_test)
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    def groups(p,name,keys=KEY,rt=True):
        return {k:g for k,g in pd.read_csv(p/(name+'.csv'),float_precision='round_trip' if rt else None).groupby(keys,sort=True)}
    bank=groups(p84,'bank_matrices',KEY[:-1],False);gram=groups(p84,'gram_matrices',KEY+['region'],False)
    summary=groups(p96,'stiffness');tg=groups(p96,'tangents');co=groups(p96,'continuation')
    assert set(summary)==set(tg)==set(co) and len(summary)==(1 if a.self_test else 4)
    led={n:[] for n in 'transport curvature reference_scan finite_transport stencil_checks coordinates vectors failed_points'.split()}
    hs=[1e-5,2.5e-5,5e-5,1e-4,2.5e-4,5e-4]
    for key,rows in summary.items():
        assert len(rows)==1
        z=rows.iloc[0];e=float(z.error);gain=float(z.eta0);md=dict(**dict(zip(KEY,key)),error=e,eta0=gain)
        print('V97 BANK',md,flush=True)
        b=bank[key[:-1]];A=np.zeros((6,24));A[b.output_channel.to_numpy(int),((b.source_center.to_numpy(int)-2)//2)*6+b.input_channel.to_numpy(int)]=b.coefficient
        G,H=v85.unpack(gram[key+('whole',)]);F,_,ge=v85.factor(G);T,_,he=v85.factor(H)
        assert max(ge,he)<1e-9
        G=F.T@F;H=T.T@T;u=v86.unit(A[int(z.target_channel)])
        seed=v94.legacy_seed(G,H,u,e,z.ratio,gain);s,_,_=v94.solve(G,H,u,e,seed)
        q,t,d=v96.jets(G,H,u,e,s);p=unit(d);w=tangents(tg[key])
        replay=max(norm(w[k]-t[k]) for k in w);base=max(abs(s['r']-z.ratio),abs(s['k']-e-gain))
        R=w['regular_d']/e;L=w['hard_d']/e;Y=R-L;bal=split(R,L);D=bal['relative_sq']
        O=np.linalg.qr(np.random.default_rng(97).normal(size=(len(d),len(d))))[0]
        rot=split(O@R,O@L)
        rot_err=max(abs(rot[k]-bal[k])/max(1.,abs(bal[k])) for k in bal)
        C=w['hard_c']-w['regular_c'];W=w['hard_d']-w['regular_d'];X=s['y']+d;N=s['M']/s['L']
        den=2*s['r']*(X@H@X)/s['L'];B=float(z.gap_quadratic);pieces=terms(C,W,N,s['mu'],den)
        names=['source_constraint','witness_constraint','source_form','witness_form','source_witness_cross']
        for name,value in zip(names,pieces):
            led['curvature'].append(dict(**md,term=name,B_term=value,K_term=value/D,B_fraction=value/B if B else np.nan))
        for i in range(len(d)):
            led['coordinates'].append(dict(**md,coordinate=i,source_center=2+2*(i//6),input_channel=i%6,regular=R[i],hard=L[i],relative=Y[i],cross=-2*R[i]*L[i],relative_sq=Y[i]**2))
        for lam in np.linspace(0,1,41):
            vel=R-lam*L;Dlam=vel@vel
            led['reference_scan'].append(dict(**md,weight=lam,speed_sq=Dlam,speed=norm(vel),K=B/Dlam if Dlam>1e-20 else np.nan,derivative_sq=2*lam*bal['hard_sq']+bal['transport_cross']))
        sample={};fd=[];finite=[]
        def at(x):
            if x==0:return p,p,s['y'],s['y'],s['r'],s['r'],0.
            if x in sample:return sample[x]
            h=v95.hard(G,H,u,e,gain+x,s['x']);r=v95.regular(G,H,u,e,gain+x,[s['r'],0.,s['mu']])
            if r['s']<=5e-10:raise ValueError('positive excess unresolved')
            sample[x]=(unit(r['d']),unit(h['plus']),r['c'],h['c'],r['r'],h['r'],r['s'])
            return sample[x]
        def velocity(x,step):
            rr,hh,*_=at(x)
            def diff(j,base):
                return sum(k*logmap(base,at(x+i*step)[j]) for i,k in [(-2,1),(-1,-8),(1,8),(2,-1)])/(12*step)
            return diff(0,rr),diff(1,hh)
        def local(x,step):
            r,h,*_=at(x);vr,vh=velocity(x,step);vh_r=pt(h,r,vh)
            rel=vr-vh_r;normal=unit(logmap(r,h));opening=-rel@normal
            return vr,vh,vh_r,rel,opening,norm(rel+opening*normal)
        for x in sorted(set([1e-6,2e-6,5e-6,1e-5,2e-5,5e-5,1e-4,2e-4,5e-4,.001,.002,.003,.004,.005,.0075,.01])):
            try:
                r,h,cr,ch,rr,rh,ex=at(x);step=min(x/5,2.5e-5)
                coarse=local(x,step);vr,vh,vhr,rel,op,turn=local(x,step/2)
                diff=sum(k*v96.angle(*at(x+i*step/2)[:2]) for i,k in [(-2,1),(-1,-8),(1,8),(2,-1)])/(6*step)
                bv=split(vr,vhr);theta=v96.angle(r,h)
                # Compare direct PT to transport via the common release direction.
                via=pt(p,r,pt(h,p,vh))
                matches=co[key][np.isclose(co[key].gain_offset,x,rtol=0,atol=1e-15)]
                compare=abs(theta-matches.iloc[0].angle_rad) if len(matches) else np.nan
                row=dict(**md,gain_offset=x,step=step/2,excess=ex,angle_rad=theta,opening=op,transverse=turn,opening_fd=diff,opening_error=abs(diff-op),relative_speed=norm(rel),speed_change=abs(norm(rel)-norm(coarse[3])),velocity_change=max(norm(vr-coarse[0]),norm(vh-coarse[1])),transport_error=max(abs(norm(vhr)-norm(vh)),abs(vhr@r),norm(pt(r,h,vhr)-vh)),via_release_difference=norm(via-vhr),pythagorean_error=abs(op**2+turn**2-rel@rel),parent_angle_error=compare,ratio_gap=rh-rr,**bv)
                finite.append(row);led['finite_transport'].append(row)
                if x in [1e-4,5e-4,.002]:
                    for tag,cc,ww in [('hard_aligned',ch,h),('regular',cr,r)]:
                        led['vectors'].append(v95.vectorrow(md_without_e(md),A,F,T,cc,e*ww,e,gain+x,x,tag))
            except (ValueError,np.linalg.LinAlgError,FloatingPointError) as err:
                led['failed_points'].append(dict(**md,phase='finite',gain_offset=x,reason=str(err)))
        for delta in hs:
            try:
                pts=[at(i*delta) for i in range(1,5)]
                def first(j):return sum(k*logmap(p,o[j]) for k,o in zip([48,-36,16,-3],pts))/(12*delta)
                r=first(0);h=first(1);v=split(r,h)
                half=sum(k*(o[5]-o[4]) for k,o in zip([-104,114,-56,11],pts))/(24*delta**2)
                er=max(norm(r-R)/norm(R),norm(h-L)/norm(L))
                ec=abs(v['transport_cross']-bal['transport_cross'])/D
                eb=abs(half-B)/max(abs(B),1e-15)
                row=dict(**md,step=delta,tangent_rel_error=er,cross_scaled_error=ec,B_fd=half,B_rel_error=eb,passed=bool(er<1e-4 and ec<1e-4 and eb<1e-3),**v)
                fd.append(row);led['stencil_checks'].append(row)
            except (ValueError,np.linalg.LinAlgError,FloatingPointError) as err:
                led['failed_points'].append(dict(**md,phase='stencil',gain_offset=delta,reason=str(err)))
        errors=dict(tangent_replay_error=replay,base_replay_error=base,velocity_closure=norm(Y-w['relative_d']/e),rotation_error=rot_err,curvature_error=abs(pieces.sum()-B)/max(abs(B),1e-15),reference_error=max(abs(z.K_fixed-B/bal['regular_sq']),abs(z.K_theta-B/D)),speed_error=abs(norm(Y)-z.angular_slope))
        npass=sum(r['passed'] for r in fd)
        finite_ok=len(finite)==16 and all(max(r['transport_error'],r['opening_error'],r['velocity_change'])<1e-4
            and max(r['closure'],r['pythagorean_error']/max(1.,r['relative_sq']))<1e-8
            and (np.isnan(r['parent_angle_error']) or r['parent_angle_error']<1e-7) for r in finite)
        ok=z.status=='consistent_positive_local' and max(errors.values())<1e-7 and npass>=2 and finite_ok and len(fd)==len(hs)
        led['transport'].append(dict(**md,**bal,**errors,hard_second=z.hard_second,regular_second=z.regular_second,B=B,K_moving=B/D,K_fixed=B/bal['regular_sq'],K_zero_cross=B/(bal['regular_sq']+bal['hard_sq']),weight_min_sq=float(np.clip(-bal['transport_cross']/(2*bal['hard_sq']),0,1)),stencil_pass=npass,finite_count=len(finite),status='consistent_local' if ok else 'review_required'))
        print('V97 BALANCE',bal,'stencils',npass,'finite',len(finite),'consistent',ok,flush=True)
    for k,data in led.items():
        if data:table=pd.DataFrame(data)
        elif k=='failed_points':table=pd.DataFrame(columns=KEY+['error','eta0','phase','gain_offset','reason'])
        else:
            columns=list(json.loads((ROOT/'V97_CSV_DICTIONARY.json').read_text())['tables'][k+'.csv']['columns'])
            table=pd.DataFrame(columns=columns)
        table.to_csv(out/(k+'.csv'),index=False)
    report=dict(classification='STATIC_LOCAL_RELATIVE_ANGULAR_TRANSPORT',arguments=vars(a),parent_v84=m84,parent_v96=m96,versions=dict(python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,pandas=pd.__version__),rows={k:len(v) for k,v in led.items()},consistent=sum(x['status']=='consistent_local' for x in led['transport']),limitations=['Unit-sphere transport along the shortest great-circle arc. Velocity is per unit gain, with radius fixed.','Selected local branches, float64 and finite differences. Dynamics, uniqueness and global optimality remain open.','Coordinate shares depend on basis. The zero-cross value is a comparison at fixed speeds.'])
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n')
    (out/'csv_dictionary.json').write_bytes((ROOT/'V97_CSV_DICTIONARY.json').read_bytes())
    details=[]
    for bankrow in led['transport']:
        subset=[item for item in led['finite_transport'] if all(item[k]==bankrow[k] for k in KEY)]
        if subset:
            last=subset[-1]
            details.append('Q{} z{} delta {} at h={:.5g} gives opening {:.7g}, transverse {:.7g} and speed {:.7g} rad per gain. Maximum opening discrepancy {:.3g}.'.format(bankrow['Q'],bankrow['z'],bankrow['target_delta'],last['gain_offset'],last['opening'],last['transverse'],last['relative_speed'],max(item['opening_error'] for item in subset)))
    summary=pd.DataFrame(led['transport'])[['Q','z','target_delta','tangent_angle_deg','regular_share','hard_share','cross_share','K_fixed','K_moving','stencil_pass','status']]
    (out/'SCIENTIFIC_REPORT.md').write_text('# v97 Relative angular transport\n\n'+str(report['consistent'])+' of '+str(len(summary))+' banks passed the local criteria. Signed shares use squared relative speed as denominator. Angles compare witness tangents at release.\n\n~~~\n'+summary.to_string(index=False)+'\n~~~\n\n'+'\n\n'.join(details)+'\n\n'+'\n'.join(report['limitations'])+'\n')
    v85.write_manifest(out);print('V97 COMPLETE',report,flush=True)
def md_without_e(md):return {k:md[k] for k in KEY}
if __name__=='__main__':main()
