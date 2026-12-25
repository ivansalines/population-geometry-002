#!/usr/bin/env python3
"""Implicit hard-boundary release curve, analytic first/second derivatives, sampled turning localization."""
import argparse,json,platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
import inspect_population_geometry_v93 as v93
v92,v91,v88,v86,v85=v93.v92,v93.v91,v93.v88,v93.v86,v93.v85
ROOT,KEY,CC=v93.ROOT,v93.KEY,v93.CC
norm=np.linalg.norm
STEPS=[1e-3,5e-4,2.5e-4,1e-4,5e-5,2.5e-5]
OFFSETS=[-.01,-.002,-.0005,0.,.0005,.002,.01]
LIMITS=[
 'Static frozen radial additive Euclidean ball transfer for the four selected v93 banks.',
 'The implicit curve describes local simple-top hard-sheet release, not continuous global optimality or dynamic stability.',
 'Analytic derivatives of the finite matrix problem; eigensolutions, Newton solves and sign brackets are float64, not directed-rounded interval certificates.',
 'Top and bottom eigenvalues must be simple, the secular shift positive and the local sheet have positive radius room. Interior eigenvalue clusters are not individually differentiated.',
 'Turning roots are localized in observed adjacent derivative sign-change brackets; additional roots between tested coordinates are not excluded by a proof.',
 'Independent stencils and two adversarial endpoints validate the finite problem; global leakage oracle checks near the turning points are separately sampled.'
]
def auth93(p,syn):
    m=p/'output_sha256.txt'
    if not syn: assert m.read_bytes()==(ROOT/'PARENT_V93_OUTPUT_SHA256.txt').read_bytes(),'Wrong v93 manifest'
    for l in m.read_text().splitlines():
        h,n=l.split('  ',1);assert v88.sha(p/n)==h,n
    print('V93 AUTHENTICATED',v88.sha(m),flush=True);return v88.sha(m)
def sym(A):return (A+A.T)*.5
def state(G,H,u,x):
    """Normalized hard-sheet matrix B=M(lambda I-M)^+ on the complement, zero at top."""
    r,ell=map(float,x)
    if r<=0 or not -55<ell<35:raise ValueError('invalid_coordinates')
    M=sym(G-r*r*H);m,V=np.linalg.eigh(M);L=float(m[-1]);scale=max(abs(m).max(),1e-300)
    tg=(L-m[-2])/scale;bg=(m[1]-m[0])/scale
    if L<=1e-12*scale or tg<=1e-9 or bg<=1e-10:raise ValueError('spectral_regularity')
    v=V[:,-1];v0=V[:,0];g=u-v*(v@u);gt=float(v@u);I=np.eye(len(u))
    b=np.r_[m[:-1]/(L-m[:-1]),0.];B=sym((V*b)@V.T);S=sym((V*(1+b))@V.T)
    t=np.exp(ell);mu=b[0]-t
    if mu>=0:raise ValueError('nonnegative_source_multiplier')
    den=b-mu
    if min(den)<=0:raise ValueError('secular_pole')
    # Evaluate w in the eigenbasis to avoid a spurious top component from projector roundoff.
    gc=V.T@u;gc[-1]=0.;w=V@(gc/den);beta=1/norm(w);y=beta*w
    Cinv=sym((V*(1/den))@V.T);p=B@y;a=beta*gt
    A=float(y@p);D=float(p@p+a*a);eta=float(u@y)
    return dict(G=G,H=H,u=u,x=np.array(x,float),r=r,ell=ell,M=M,m=m,V=V,L=L,v=v,v0=v0,g=g,gt=gt,B=B,S=S,t=t,mu=mu,Cinv=Cinv,w=w,beta=beta,y=y,p=p,a=a,A=A,D=D,k=eta,top_gap=tg,bottom_gap=bg,secular_shift=t,source_condition=float(max(den)/min(den)),scale=scale)
def direction(s,z):
    """Exact first and second directional derivatives along x+h*z (constant direction)."""
    dr,dl=map(float,z);M=s['M'];H=s['H'];r=s['r'];m=s['m'];V=s['V'];L=s['L'];v=s['v'];v0=s['v0'];u=s['u']
    dM=-2*r*dr*H;ddM=-2*dr*dr*H
    dL=float(v@dM@v);dm0=float(v0@dM@v0)
    # Reduced resolvents only at the two simple extrema, never at interior gaps.
    Rtop=V[:,:-1]/(L-m[:-1]);dv=Rtop@(V[:,:-1].T@(dM@v))
    Rbot=V[:,1:]/(m[0]-m[1:]);dv0=Rbot@(V[:,1:].T@(dM@v0))
    ddL=float(v@ddM@v+2*dv@dM@v);ddm0=float(v0@ddM@v0+2*dv0@dM@v0)
    ddv=Rtop@(V[:,:-1].T@(ddM@v+2*(dM@dv-dL*dv)))-float(dv@dv)*v
    P1=-np.outer(dv,v)-np.outer(v,dv)
    P2=-np.outer(ddv,v)-2*np.outer(dv,dv)-np.outer(v,ddv)
    dg=P1@u;ddg=P2@u;dgt=float(dv@u);ddgt=float(ddv@u)
    K1=-dM/L+M*dL/L**2-P1
    K2=-ddM/L+2*dM*dL/L**2+M*ddL/L**2-2*M*dL*dL/L**3-P2
    S=s['S'];B=s['B'];dB=sym(-S@K1@S);ddB=sym(2*S@K1@S@K1@S-S@K2@S)
    a0=m[0]/L;da0=dm0/L-m[0]*dL/L**2
    dda0=ddm0/L-2*dm0*dL/L**2-m[0]*ddL/L**2+2*m[0]*dL*dL/L**3
    db0=da0/(1-a0)**2;ddb0=dda0/(1-a0)**2+2*da0**2/(1-a0)**3
    dmu=db0-s['t']*dl;ddmu=ddb0-s['t']*dl*dl
    I=np.eye(len(u));C1=dB-dmu*I;C2=ddB-ddmu*I
    w=s['w'];beta=s['beta'];Ci=s['Cinv']
    dw=Ci@(dg-C1@w);ddw=Ci@(ddg-C2@w-2*C1@dw)
    wd=float(w@dw);dbeta=-beta**3*wd;ddbeta=3*beta**5*wd**2-beta**3*(dw@dw+w@ddw)
    y=s['y'];dy=dbeta*w+beta*dw;ddy=ddbeta*w+2*dbeta*dw+beta*ddw
    p=s['p'];dp=dB@y+B@dy;ddp=ddB@y+2*dB@dy+B@ddy
    a=s['a'];da=dbeta*s['gt']+beta*dgt;dda=ddbeta*s['gt']+2*dbeta*dgt+beta*ddgt
    dA=float(2*dy@p+y@dB@y)
    ddA=float(2*ddy@p+2*dy@B@dy+4*dy@dB@y+y@ddB@y)
    dD=float(2*p@dp+2*a*da);ddD=float(2*dp@dp+2*p@ddp+2*da**2+2*a*dda)
    return dict(dF=np.array([dA,dD]),ddF=np.array([ddA,ddD]),dk=float(u@dy),ddk=float(u@ddy),dy=dy,ddy=ddy,dB=dB,ddB=ddB,dL=dL,ddL=ddL,dbeta=dbeta,ddbeta=ddbeta,dv=dv,ddv=ddv,dp=dp,ddp=ddp,da=da,dda=dda)
def residual(s,e):return np.array([s['A']+e*e,s['D']-e*e])
def analytic(s,e):
    d0=direction(s,[1,0]);d1=direction(s,[0,1]);J=np.column_stack([d0['dF'],d1['dF']]);grad=np.array([d0['dk'],d1['dk']])
    Fe=np.array([2*e,-2*e]);xp=np.linalg.solve(J,-Fe);q=direction(s,xp)
    F2=q['ddF']+np.array([2.,-2.]);xpp=np.linalg.solve(J,-F2)
    etap=float(grad@xp-1);etapp=float(q['ddk']+grad@xpp)
    return dict(J=J,grad=grad,xp=xp,xpp=xpp,etap=etap,etapp=etapp,ratio_contribution=float(grad[0]*xp[0]),secular_contribution=float(grad[1]*xp[1]),explicit_radius_contribution=-1.,curvature_directional=q['ddk'],curvature_ratio_contribution=float(grad[0]*xpp[0]),curvature_secular_contribution=float(grad[1]*xpp[1]),jac_condition=float(np.linalg.cond(J)),jac_det=float(np.linalg.det(J)),first_implicit_residual=norm(J@xp+Fe),second_implicit_residual=norm(J@xpp+F2),source_speed=norm(q['dy']),top_projector_speed=np.sqrt(2)*norm(q['dv']),particular_speed=norm(q['dp']),branch_amplitude_speed=float(np.sign(s['a'])*q['da']))
def solve(G,H,u,e,x0,maxiter=30):
    """Damped Newton on two equations; no fitted eta(e) is used."""
    x=np.asarray(x0,float).copy()
    for it in range(maxiter):
        s=state(G,H,u,x);f=residual(s,e);fn=norm(f,np.inf)
        d0=direction(s,[1,0]);d1=direction(s,[0,1]);J=np.column_stack([d0['dF'],d1['dF']])
        dx=np.linalg.solve(J,-f)
        if fn<=5e-15 and norm(dx,np.inf)<=1e-9:break
        accepted=False
        for k in range(20):
            z=x+dx*(.5**k)
            try:ss=state(G,H,u,z);ff=norm(residual(ss,e),np.inf)
            except (ValueError,np.linalg.LinAlgError,FloatingPointError):continue
            if ff<fn:x=z;accepted=True;break
        if not accepted:break
    s=state(G,H,u,x);f=residual(s,e)
    if norm(f,np.inf)>5e-13:raise ValueError('newton_residual')
    a=analytic(s,e);room=e*e-s['p']@s['p'];eta=s['k']-e
    if not(0<eta<1-e and room>0 and s['beta']>0 and s['mu']<0):raise ValueError('release_geometry_inadmissible')
    return s,a,it+1
def legacy_seed(G,H,u,e,r,eta):
    m,V,_=v92.spectral(G,H,r);g=V.T@u;bd=v92.boundary(m,g,eta+e,e);L=m[-1]
    if bd is None or L<=0:raise ValueError('legacy_seed_invalid')
    t=m[0]/(L-m[0])-bd['mu']/L
    if t<=0:raise ValueError('legacy_seed_slack')
    return np.array([r,np.log(t)])
def geometry(s,e,F,T):
    r=s['r'];y=s['y'];p=s['p'];v=s['v'];beta=s['beta'];L=s['L'];room=e*e-p@p
    a=np.sqrt(max(0,room));dp=p+a*v;dm=p-a*v;xp=y+dp;xm=y+dm
    rp=float(norm(F@xp)/norm(T@xp));rm=float(norm(F@xm)/norm(T@xm))
    # Signed mixture coordinate is gauge-dependent; absolute value/right derivative are invariant.
    mix=abs(s['a'])/a if a>0 else np.inf
    return dict(room=room,branch_amplitude=a,mix_abs=mix,local_right_derivative=room-s['a']**2,source_norm=norm(y),source_top_overlap=abs(v@y),particular_top_overlap=abs(v@p),branch_plus_norm=norm(dp),branch_minus_norm=norm(dm),branch_plus_ratio=rp,branch_minus_ratio=rm,branch_ratio_error=max(abs(rp-r),abs(rm-r)),branch_ratio_split=abs(rp-rm),branch_plus_q=float(xp@s['M']@xp/L),branch_minus_q=float(xm@s['M']@xm/L),source_stationarity_error=norm((s['B']-s['mu']*np.eye(len(y)))@y-beta*s['g']),gain_critical=s['k']-e,source_target_gain=s['k'],branch_plus_target_gain=float(s['u']@xp),branch_minus_target_gain=float(s['u']@xm),adversary_angle_deg=v92.v87.angle(dp,dm))
def row(meta,e,kind,s,a,it,F,T):
    geo=geometry(s,e,F,T)
    return dict(**meta,error=e,kind=kind,ratio=s['r'],log_shift=s['ell'],secular_shift=s['t'],source_mu=s['mu'],source_beta=s['beta'],eta=geo['gain_critical'],eta_prime=a['etap'],eta_second=a['etapp'],ratio_prime=a['xp'][0],log_shift_prime=a['xp'][1],ratio_second=a['xpp'][0],log_shift_second=a['xpp'][1],jac_00=a['J'][0,0],jac_01=a['J'][0,1],jac_10=a['J'][1,0],jac_11=a['J'][1,1],eta_r=a['grad'][0],eta_log_shift=a['grad'][1],top_gap=s['top_gap'],bottom_gap=s['bottom_gap'],source_condition=s['source_condition'],newton_iterations=it,root_residual=norm(residual(s,e),np.inf),**{k:v for k,v in a.items() if k not in ['J','grad','xp','xpp','etap','etapp']},**geo,**dict(zip(CC,s['y'])),**{f'particular_{i}':v for i,v in enumerate(s['p'])})
def fd_check(meta,e,kind,s,a,G,H,u,hs=STEPS):
    """Independent re-solved curve stencils, not differentiation of the fitted analytic tangent."""
    out=[];eta=s['k']-e
    for h in hs:
        if e-2*h<=0:continue
        try:
            values=[]
            for j in [-2,-1,1,2]:
                d=j*h;z,_,_=solve(G,H,u,e+d,s['x']+a['xp']*d)
                values.append(z['k']-(e+d))
            fm2,fm1,fp1,fp2=values
            p3=(fp1-fm1)/(2*h);p5=(fm2-8*fm1+8*fp1-fp2)/(12*h)
            c3=(fp1-2*eta+fm1)/h**2;c5=(-fm2+16*fm1-30*eta+16*fp1-fp2)/(12*h*h)
            out.append(dict(**meta,error=e,kind=kind,step=h,status='ok',eta_prime=a['etap'],eta_second=a['etapp'],stencil_first3=p3,stencil_first5=p5,stencil_second3=c3,stencil_second5=c5,first5_abs_error=abs(p5-a['etap']),second5_abs_error=abs(c5-a['etapp']),second5_rel_error=abs(c5-a['etapp'])/max(abs(a['etapp']),1e-12)))
        except (ValueError,np.linalg.LinAlgError,FloatingPointError) as ex:out.append(dict(**meta,error=e,kind=kind,step=h,status=str(ex)))
    return out
def partial_check(meta,e,kind,s,a,G,H,u):
    out=[]
    for d,tag in [(np.array([1.,0.]),'ratio'),(np.array([0.,1.]),'log_shift'),(a['xp'],'tangent')]:
        dd=direction(s,d)
        for h in [1e-4,3e-5,1e-5]:
            # Normalize displacement to avoid large tangent coordinate jumps.
            h=h/max(1.,norm(d))
            try:
                plus=state(G,H,u,s['x']+h*d);minus=state(G,H,u,s['x']-h*d)
                fp=np.array([plus['A'],plus['D'],plus['k']]);fm=np.array([minus['A'],minus['D'],minus['k']]);f0=np.array([s['A'],s['D'],s['k']])
                g1=(fp-fm)/(2*h);g2=(fp-2*f0+fm)/h**2
                d1=np.r_[dd['dF'],dd['dk']];d2=np.r_[dd['ddF'],dd['ddk']]
                out.append(dict(**meta,error=e,kind=kind,direction=tag,step=h,status='ok',first_scaled_error=norm(g1-d1)/max(1e-12,norm(d1)),second_scaled_error=norm(g2-d2)/max(1e-12,norm(d2)),first_abs_error=norm(g1-d1),second_abs_error=norm(g2-d2)))
            except (ValueError,np.linalg.LinAlgError) as ex:out.append(dict(**meta,error=e,kind=kind,direction=tag,step=h,status=str(ex)))
    return out
def locate(G,H,u,l,h,left,right,tol):
    # l,h are actual positive/negative derivative endpoints; use their states for seeds.
    a,b=left,right;fa=a[1]['etap'];fb=b[1]['etap']
    if fa*fb>=0:raise ValueError('turning_not_bracketed')
    l0,h0=l,h;n=0
    while h-l>tol and n<60:
        e=(l+h)/2;seed=(a[0]['x']+b[0]['x'])/2;q=solve(G,H,u,e,seed);f=q[1]['etap'];n+=1
        if f==0:
            # Keep genuine sign bracket; a vanishing midpoint is not a certified endpoint.
            break
        if f*fa>0:l,a,fa=e,q,f
        else:h,b,fb=e,q,f
    e=(l+h)/2;q=solve(G,H,u,e,(a[0]['x']+b[0]['x'])/2)
    return e,q,dict(initial_low=l0,initial_high=h0,error_low=l,error_high=h,signature_low=fa,signature_high=fb,turning_width=h-l,bisection_iterations=n)
def tests():
    # A noncommuting symmetric pencil, keeping the top and bottom extrema simple.
    rng=np.random.default_rng(94);N=6;A=rng.normal(size=(N,N));H=A.T@A+np.eye(N);G=np.diag([.01,.13,.22,.39,1.3,4.]);u=rng.normal(size=N);u/=norm(u)
    x=np.array([.14,-2.]);s=state(G,H,u,x);d=np.array([.31,-.42]);z=direction(s,d);h=1e-4
    p=state(G,H,u,x+h*d);m=state(G,H,u,x-h*d)
    f=lambda q:np.r_[q['A'],q['D'],q['k']]
    d1=(f(p)-f(m))/(2*h);d2=(f(p)-2*f(s)+f(m))/h**2
    assert norm(d1-np.r_[z['dF'],z['dk']])/max(1,norm(d1))<2e-6
    assert norm(d2-np.r_[z['ddF'],z['ddk']])/max(1,norm(d2))<2e-5
    # Gauge flips of spectral coordinates are absent from physical-space derivatives.
    Q,_=np.linalg.qr(rng.normal(size=(N,N)));s2=state(Q@G@Q.T,Q@H@Q.T,Q@u,x);z2=direction(s2,d)
    assert norm(f(s2)-f(s))<1e-10 and norm(z2['dF']-z['dF'])<1e-9 and norm(z2['ddF']-z['ddF'])<1e-8
    print('V94 ANALYTIC DIRECTION / SECOND DERIVATIVE / ORTHOGONAL GAUGE TEST PASS',flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent-v84',default='population_geometry_v84');p.add_argument('--parent-v93',default='population_geometry_v93');p.add_argument('--out-dir',default='population_geometry_v94');p.add_argument('--turn-tol',type=float,default=2e-9);p.add_argument('--skip-global',action='store_true');p.add_argument('--self-test',action='store_true');a=p.parse_args()
    tests();assert 1e-12<=a.turn_tol<=1e-4
    p84=ROOT/'tests/v84_preflight/synthetic' if a.self_test else Path(a.parent_v84);p93=ROOT/'parent_v93_preflight/synthetic' if a.self_test else Path(a.parent_v93)
    h84=v85.authenticate(p84,a.self_test);h93=auth93(p93,a.self_test)
    b=pd.read_csv(p84/'bank_matrices.csv');g=pd.read_csv(p84/'gram_matrices.csv');arch=pd.read_csv(p93/'multiplier_transition.csv');arch=arch[arch.criterion=='local_mix'];loc=pd.read_csv(p93/'local_sheet.csv');fr=pd.read_csv(p93/'global_frontier.csv')
    bmap={k:x for k,x in b.groupby(KEY[:-1],sort=False)};gmap={k:x for k,x in g.groupby(KEY+['region'],sort=False)};lmap={k:x for k,x in loc.groupby(KEY,sort=False)};fmap={k:x for k,x in fr.groupby(KEY,sort=False)}
    configs=list(arch.groupby(KEY,sort=True));assert len(configs)==(1 if a.self_test else 4)
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    records=[];turns=[];stencils=[];partials=[];replay=[];globalrows=[];trials=[];fails=[];path=[];witnesses=[]
    for ib,(key,rows) in enumerate(configs):
        meta=dict(zip(KEY,key));bank=bmap[key[:-1]];A=np.zeros((6,24));A[bank.output_channel.to_numpy(int),((bank.source_center.to_numpy(int)-2)//2)*6+bank.input_channel.to_numpy(int)]=bank.coefficient
        G,H=v85.unpack(gmap[key+('whole',)]);F,_,ge=v85.factor(G);T,_,he=v85.factor(H);u=v86.unit(A[int(meta['target_channel'])]);assert max(ge,he)<1e-9;G=F.T@F;H=T.T@T
        print('V94 BANK',ib+1,'/',len(configs),meta,flush=True)
        local=lmap[key];old=fmap[key];sol={};rows=rows.sort_values('error');radii=sorted(rows.error.unique())
        for e,rs in rows.groupby('error',sort=True):
            e=float(e)
            if len(rs)!=1 or rs.iloc[0].low_class!='admissible' or rs.iloc[0].high_class!='released':
                fails.append(dict(**meta,error=e,phase='replay',reason='multiple_or_nonupward_archive_transition'));continue
            ar=rs.iloc[0];eta=(ar.floor_low+ar.floor_high)/2;ll=local[np.isclose(local.error,e,rtol=0,atol=1e-12)&local.sheet_ratio.notna()];lr=ll.loc[(ll.min_efficiency-eta).abs().idxmin()]
            try:
                x=legacy_seed(G,H,u,e,float(lr.sheet_ratio),float(lr.min_efficiency));q=solve(G,H,u,e,x)
                s,d,it=q; rr=row(meta,e,'archive_radius',s,d,it,F,T);records.append(rr);sol[e]=q
                replay.append(dict(**meta,error=e,archive_floor_low=ar.floor_low,archive_floor_high=ar.floor_high,eta=rr['eta'],eta_displacement=rr['eta']-eta,interval_distance=max(ar.floor_low-rr['eta'],rr['eta']-ar.floor_high,0),gram_error=max(ge,he),legacy_seed_ratio=lr.sheet_ratio))
                if any(abs(e-v)<1e-12 for v in [.004,.04,.06,.075,.1,.12,.15,.25]):stencils.extend(fd_check(meta,e,'archive_radius',s,d,G,H,u,STEPS[1:4]))
            except (ValueError,np.linalg.LinAlgError,FloatingPointError,IndexError) as ex:fails.append(dict(**meta,error=e,phase='replay',reason=str(ex)))
        for l,h in zip(radii[:-1],radii[1:]):
            if l not in sol or h not in sol:continue
            q0,q1=sol[l],sol[h];d0=q0[1]['etap'];d1=q1[1]['etap']
            if d0*d1>=0:continue
            try:
                e,q,br=locate(G,H,u,l,h,q0,q1,a.turn_tol);s,d,it=q;rr=row(meta,e,'turning',s,d,it,F,T);records.append(rr)
                fd=fd_check(meta,e,'turning',s,d,G,H,u);stencils.extend(fd);partials.extend(partial_check(meta,e,'turning',s,d,G,H,u))
                kind='maximum' if d0>0 and d1<0 and d['etapp']<0 else ('minimum' if d0<0 and d1>0 and d['etapp']>0 else 'inconsistent')
                good=[z for z in fd if z['status']=='ok' and z['second5_rel_error']<1e-3 and z['stencil_second5']*d['etapp']>0]
                turns.append(dict(**rr,**br,turning_kind=kind,stencil_agreement_count=len(good),turning_status='numerically_localized' if kind!='inconsistent' and len(good)>=2 else 'derivative_check_unresolved'))
                # Orient the simple top axis by gain; invariant under eigensolver sign flips.
                axis=np.copysign(1.,s['gt'])*s['v'];amp=np.sqrt(rr['room']);aligned=s['p']+amp*axis;opposed=s['p']-amp*axis
                for name,w in [('local_release_gain_aligned',aligned),('local_release_gain_antialigned',opposed)]:
                    c=s['y'];xx=c+w
                    witnesses.append(dict(**meta,error=e,min_efficiency=rr['eta'],branch=name,turning_kind=kind,nominal_leakage=norm(F@c)/norm(T@c),witness_leakage=norm(F@xx)/norm(T@xx),max_slice_gain=norm(A[int(meta['target_channel'])]),witness_norm=norm(w),source_top_gain_oriented=float(c@axis),witness_top_gain_oriented=float(w@axis),**dict(zip(CC,c)),**{f'd{i}':v for i,v in enumerate(w)},**{f'slice_raw_{i}':v for i,v in enumerate(A@c)},**{f'witness_slice_raw_{i}':v for i,v in enumerate(A@xx)}))
                for dr in [-.002,-.001,-.0005,-.0002,-.0001,0.,.0001,.0002,.0005,.001,.002]:
                    ee=e+dr
                    if ee<=0:continue
                    try:
                        z,j,k=solve(G,H,u,ee,s['x']+dr*d['xp']);path.append(dict(**row(meta,ee,'turning_zoom',z,j,k,F,T),turn_error=e,turn_offset=dr))
                    except (ValueError,np.linalg.LinAlgError) as ex:fails.append(dict(**meta,error=ee,phase='turn_zoom',reason=str(ex)))
                if not a.skip_global:
                    # Re-evaluate the independent minimax oracle on both sides of the actual local root.
                    for off in OFFSETS:
                        eta=rr['eta']+off
                        if not 0<eta<1-e-1e-8:continue
                        try:
                            sh=v93.moving_sheet(G,H,u,e,s['r'])(eta);hard=sh['c'] if sh else None
                            nearest=old.loc[((old.error-e).abs()*5+(old.min_efficiency-eta).abs()).idxmin()]
                            z,tt,cc=v93.cell(meta,A,F,T,G,H,u,e,eta,[s['y'],v88.get_c(nearest)],sh['r'] if sh else s['r'],2e-6,160,'turning_global',hard=hard)
                            if z is None:raise ValueError('no_finite_global_seed')
                            w=v88.get_w(z)
                            globalrows.append(dict(**z,turn_error=e,turn_eta=rr['eta'],gain_offset=off,turning_kind=kind,local_sheet_ratio=sh['r'] if sh else np.nan,local_mix=sh['mix'] if sh else np.nan,source_angle_to_release=v92.v87.angle(cc,s['y']),witness_angle_gain_aligned=v92.v87.angle(w,aligned),witness_angle_gain_antialigned=v92.v87.angle(w,opposed),source_top_gain_oriented=float(cc@axis),witness_top_gain_oriented=float(w@axis)));trials.extend(dict(**t,turn_error=e,gain_offset=off) for t in tt)
                        except (ValueError,np.linalg.LinAlgError,FloatingPointError) as ex:fails.append(dict(**meta,error=e,phase='turning_global',reason=str(ex),gain_offset=off))
                print('V94 TURN',e,kind,rr['eta'],rr['eta_second'],br['turning_width'],flush=True)
            except (ValueError,np.linalg.LinAlgError,FloatingPointError) as ex:fails.append(dict(**meta,error=(l+h)/2,phase='turning',reason=str(ex)))
        print('V94 BANK COMPLETE',len(sol),'replays',len(turns),'total turns',flush=True)
    def table(rows,fields=None):
        d=pd.DataFrame(rows)
        return d if not d.empty or fields is None else pd.DataFrame(columns=KEY+fields.split())
    f=table(records);tr=table(turns,'error eta eta_prime eta_second turning_kind turning_status turning_width');st=table(stencils,'error kind step status');pc=table(partials,'error kind direction step status');rep=table(replay,'error archive_floor_low archive_floor_high eta eta_displacement interval_distance gram_error legacy_seed_ratio');gl=table(globalrows,'error min_efficiency scope branch global_status gain_offset turn_error turn_eta');tt=table(trials,'error min_efficiency scope trial stage ratio q_lower q_upper');fa=table(fails,'error phase reason');pa=table(path,'error eta eta_prime eta_second turn_error turn_offset')
    wits=table(witnesses,'error min_efficiency branch turning_kind nominal_leakage witness_leakage max_slice_gain witness_norm');tables=dict(turning_witnesses=wits,implicit_frontier=f,turning_points=tr,turning_zoom=pa,stencil_checks=st,partial_checks=pc,parent_replay=rep,global_frontier=gl,dual_interval_trials=tt,failed_points=fa)
    for k,t in tables.items():t.to_csv(out/(k+'.csv'),index=False)
    report=dict(classification='FINITE_STATIC_IMPLICIT_LOCAL_RELEASE_TURNING_DIAGNOSTIC',arguments=vars(a),parent_v84_manifest=h84,parent_v93_manifest=h93,versions=dict(python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,pandas=pd.__version__),rows={k:len(t) for k,t in tables.items()},turning_counts=tr.turning_kind.value_counts().to_dict(),turning_status_counts=tr.turning_status.value_counts().to_dict(),global_status_counts=gl.global_status.value_counts().to_dict(),max_archive_interval_distance=float(rep.interval_distance.max()) if len(rep) else None,max_root_residual=float(f.root_residual.max()) if len(f) else None,max_branch_ratio_error=float(f.branch_ratio_error.max()) if len(f) else None,max_source_stationarity_error=float(f.source_stationarity_error.max()) if len(f) else None,limitations=LIMITS)
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# v94 Implicit release frontier and turning point localization\n\n'+json.dumps(report,indent=2)+'\n')
    (out/'csv_dictionary.json').write_bytes((ROOT/'V94_CSV_DICTIONARY.json').read_bytes());v85.write_manifest(out);print('V94 COMPLETE',json.dumps(report),flush=True)
if __name__=='__main__':main()
