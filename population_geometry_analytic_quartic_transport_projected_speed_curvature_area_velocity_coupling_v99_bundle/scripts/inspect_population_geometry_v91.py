#!/usr/bin/env python3
"""Independent spectral free source, projected hard-sheet curvature and continuation."""
import argparse,json,platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import brentq
import inspect_population_geometry_v90 as v90
v89=v90.v89;v88=v90.v88;v87=v90.v87;v86=v90.v86;v85=v90.v85
ROOT=v90.ROOT;KEY=v90.KEY;CC=v90.CC;N=24;norm=np.linalg.norm
PLUS=v90.PLUS;MINUS=v90.MINUS
OFFSETS=[.000125,.00025,.0005,.001,.002,.005,.01,.02]
LIMITS=[
'Static frozen radial transfer only; no physical time evolution or dynamical stability claim.',
'The free spectral construction assumes positive radius, finite nonzero ratio and simple separated extreme eigenspaces; unresolved cases are reported, not forced.',
'The curvature is the local hard-sheet prediction (top coupling zero), not an ambient Hessian of a potentially nonsmooth maximum.',
'The constrained spectral continuation imposes the same top-orthogonality sheet and positive branch room; failure to construct it does not rule out other optima or branches.',
'Independent ball oracle reproduction is float64, not interval certification; compare feasible source estimates and brackets, not proven global constrained optima.',
'At e=0 the adversarial hard sheet is undefined; report empirical fits only.',
'The empirical v90 coefficient is a finite-offset through-origin quadratic fit, not a derivative. Parent capacity discrepancies are separately recorded.',
'Four selected measured reference banks; no population-wide assertion.'
]
def auth90(p,syn):
    m=p/'output_sha256.txt'
    if not syn:assert m.read_bytes()==(ROOT/'PARENT_V90_OUTPUT_SHA256.txt').read_bytes(),'Wrong v90 manifest'
    for l in m.read_text().splitlines():
        h,n=l.split('  ',1);assert v88.sha(p/n)==h,n
    print('V90 AUTHENTICATED',v88.sha(m),flush=True);return v88.sha(m)
def eig(G,H,r):
    M=G-r*r*H
    m,V=np.linalg.eigh((M+M.T)*.5)
    return m,V
def free_ratio(G,H,e,guess):
    def f(r):
        m,_=eig(G,H,r);return (1-e*e)*m[0]+e*e*m[-1]
    h=max(1e-8,guess*1.1);f0=f(0)
    if f0<=0:return None
    for _ in range(60):
        if f(h)<0:break
        h*=2
    else:return None
    return brentq(f,0,h,xtol=1e-14,rtol=1e-13)
def sheet(G,H,r):
    m,V=eig(G,H,r);l=m[-1];scale=max(abs(m[0]),abs(l),1e-300)
    if l<=1e-12*scale or (l-m[-2])<=1e-9*scale:raise ValueError('top_not_simple_positive')
    if m[1]-m[0]<=1e-10*scale:raise ValueError('bottom_not_simple')
    # s_i = lambda*m_i/(lambda-m_i), strictly increasing for i < top.
    s=l*m[:-1]/(l-m[:-1]);return m,V,s
def orient(V,u):
    V=V.copy()
    if u@V[:,0]<0:V[:,0]*=-1
    return V
def curvature(G,H,u,e,r):
    m,V,s=sheet(G,H,r);V=orient(V,u);c=V[:,0];v=V[:,-1];W=V[:,1:-1]
    # q_r at spectral free root, including radius-dependent extremal eigenvalue contributions.
    mprime=-2*r*(c@H@c);lprime=-2*r*(v@H@v)
    qr=(1-e*e)**2*mprime+e*e*(1-e*e)*lprime
    if not np.isfinite(qr) or qr>=-1e-16*max(norm(G,2),norm(H,2),1e-300):raise ValueError('degenerate_ratio_derivative')
    D=2*(s[1:]-s[0])/(-qr);g=W.T@u
    if min(D)<=0 or not np.all(np.isfinite(D)):raise ValueError('nonpositive_projected_curvature')
    C=float(np.sum(g*g/D))
    if C<=1e-14 or not np.isfinite(C):raise ValueError('no_linear_gain_direction')
    a=g/D/C;d=W@a
    # Deliberately omit the top cusp coordinate, not just the norm constraint.
    align=np.degrees(np.arccos(np.clip(g@a/max(norm(g)*norm(a),1e-300),-1,1)))
    data=dict(spectral_ratio=r,spectral_capacity=float(u@c-e),top_eig=float(m[-1]),bottom_eig=float(m[0]),top_gap=float(m[-1]-m[-2]),bottom_gap=float(m[1]-m[0]),extreme_balance_residual=abs((1-e*e)*m[0]+e*e*m[-1]),qr=float(qr),projected_dimension=len(D),hessian_min=float(D.min()),hessian_max=float(D.max()),hessian_condition=float(D.max()/D.min()),gain_projected_norm=float(norm(g)),gain_top_abs=float(abs(u@v)),compliance=C,predicted_K=1/(2*C),predicted_angle_slope_deg=float(np.degrees(norm(d))),gain_direction_angle_deg=float(align),unit_gain_residual=abs(u@d-1),tangent_residual=abs(c@d),top_sheet_tangent_residual=abs(v@d),gain_only_K=float(np.sum(D*(g/max(g@g,1e-300))**2)/2))
    assert abs(u@d-1)<1e-7 and abs(c@d)+abs(v@d)<1e-7*max(1.,norm(d))
    return data,c,d,V,D,g
def constrained_sheet(G,H,u,e,r,eta):
    """Minimize qmean on unit hard sheet at trial r, with a linear gain floor.
    Below the free capacity use bottom eigenvector. Otherwise c=(S-mu I)^-1 u/projection,
    mu<s0. This convex Lagrangian certificate is for this sheet at this r only.
    """
    m,V,s=sheet(G,H,r);V=orient(V,u);W=V[:,:-1];g=W.T@u;need=eta+e
    if need<=g[0]+1e-13:
        y=np.zeros(len(g));y[0]=1;state='sheet_slack'
    else:
        if need>=norm(g)-1e-12:raise ValueError('gain_outside_hard_sheet')
        if g[0]<=1e-12:raise ValueError('zero_free_gain_projection')
        D=s-s[0];scale=max(D[-1],1e-300);D=D/scale
        def yy(t):
            z=g/(D+t);return z/norm(z)
        lo=1e-16;hi=1.
        if g@yy(lo)>need+1e-10:raise ValueError('unresolved_secular_origin')
        for _ in range(60):
            if g@yy(hi)>=need:break
            hi*=2
        else:raise ValueError('secular_no_bracket')
        t=brentq(lambda logt:g@yy(np.exp(logt))-need,np.log(lo),np.log(hi),xtol=1e-13,rtol=1e-13)
        y=yy(np.exp(t));state='sheet_active'
    c=W@y
    p=W@((m[:-1]/(m[-1]-m[:-1]))*y)
    room=e*e-p@p
    q=float(np.dot(s,y*y)+m[-1]*e*e)
    return q,c,p,V[:,-1],room,state
def solve_sheet(G,H,u,e,r0,eta,predicted_K,offset):
    """Find a nearby root without using v90 finite-offset optimizers."""
    def f(r):return constrained_sheet(G,H,u,e,r,eta)[0]
    try:
        f0=f(r0)
        if f0<0 and abs(f0)>1e-11*max(norm(G,2),1e-300):return None,'negative_root_start'
        if abs(f0)<=1e-15*max(norm(G,2),1e-300):r=r0
        else:
            dx=max(1e-12,2*predicted_K*offset**2,1e-9*r0)
            for _ in range(35):
                hi=r0+dx
                if f(hi)<=0:break
                dx*=2
            else:return None,'ratio_no_bracket'
            if f0<0:return None,'negative_root_start'
            r=brentq(f,r0,hi,xtol=1e-14,rtol=1e-13)
        t=constrained_sheet(G,H,u,e,r,eta)
        if t[4]<=0:return None,'sheet_radius_closed'
        return (r,t),'root_found'
    except ValueError as ex:return None,str(ex)
def close_oracle(c,p,v,room,r,F,T,u,e,A):
    wp=p+np.sqrt(room)*v;wm=p-np.sqrt(room)*v
    ev=v88.oracle(c,F,T,u,e)
    if ev is None:raise ValueError('oracle_unresolved')
    rp=v89.rr(c,wp,F,T);rm=v89.rr(c,wm,F,T)
    upper=ev['tight_upper_leakage'];lower=ev['witness_leakage']
    valid=bool(np.all(np.isfinite([rp,rm,upper,lower])) and max(norm(wp),norm(wm))<=e+1e-10 and max(rp,rm)<=upper+1e-6*max(upper,1e-300))
    out=dict(**ev,pair_valid=valid,plus_ratio=rp,minus_ratio=rm,pair_angle=v87.angle(wp,wm),pair_gap_relative=(upper-min(rp,rm))/max(upper,1e-300),root_vs_oracle_lower=r-lower,root_vs_oracle_upper=r-upper,root_bracket_consistent=bool(lower-1e-8*max(1.,abs(r))<=r<=upper+1e-8*max(1.,abs(r))),pair_ratio_split=abs(rp-rm),top_orthogonality=abs(v@c),norm_error=abs(norm(c)-1),**dict(zip(PLUS,wp)),**dict(zip(MINUS,wm)))
    for tag,x in [('',''),('plus',wp),('minus',wm)]:
        raw=A@c if tag=='' else A@(c+x)
        out.update({f'{tag+"_" if tag else ""}slice_raw_{j}':a for j,a in enumerate(raw)})
    return out
def empirical(parent):
    cap=float(parent.capacity.iloc[0]);base=float(parent.baseline_upper.iloc[0]);low=float(parent.baseline_lower.iloc[0])
    rows=parent[(parent.offset_from_capacity>0)&(parent.offset_from_capacity<=.020000000001)&(parent.delta_lower_bound>max(1e-12,1e-8*base))]
    rc=dict(parent_capacity=cap,parent_baseline_upper=base,parent_baseline_lower=low,parent_censored=bool(parent.baseline_censored.iloc[0]),parent_disjoint_improvement=float(parent.baseline_disjoint_improvement.iloc[0]),empirical_points=len(rows),empirical_K=np.nan,empirical_linear_residual=np.nan,empirical_quadratic_residual=np.nan,empirical_angle_slope_deg=np.nan)
    if len(rows)>=3 and not rc['parent_censored'] and rc['parent_disjoint_improvement']==0:
        x=rows.offset_from_capacity.to_numpy();y=rows.delta_upper.to_numpy();k=(x*x@y)/(x**4).sum();a=(x@y)/(x*x).sum()
        rc.update(empirical_K=k,empirical_linear_residual=norm(y-a*x),empirical_quadratic_residual=norm(y-k*x*x),empirical_angle_slope_deg=float(x@rows.source_angle_from_low.to_numpy()/(x*x).sum()))
    return rc
def one_case(meta,A,G,H,parent,offsets):
    F,_,ge=v85.factor(G);T,_,he=v85.factor(H);u=v86.unit(A[int(meta['target_channel'])]);assert max(ge,he)<1e-9 and norm(u)>.99
    G=F.T@F;H=T.T@T
    # common fixed normalization preserves ratio and scaled derivatives
    scale=max(norm(G,2),norm(H,2),1e-300);Gn=G/scale;Hn=H/scale
    sectors=[];curves=[];modes=[];replay=[];fail=[];probes=[];parent_paths=[]
    for ie,(e,rows) in enumerate(parent.groupby('error',sort=True)):
        e=float(e);mm=dict(**meta,error=e);emp=empirical(rows);base=rows.loc[rows.min_efficiency.idxmin()];cp=v88.get_c(base)
        ev0=v88.oracle(cp,F,T,u,e);assert ev0 is not None
        replayerr=abs(ev0['tight_upper_leakage']-base.tight_upper_leakage);assert replayerr<5e-6
        replay.append(dict(**mm,archived_upper=base.tight_upper_leakage,recomputed_upper=ev0['tight_upper_leakage'],abs_error=replayerr,gram_error=max(ge,he)))
        record=dict(**mm,**emp,status='unresolved',spectral_ratio=np.nan,spectral_capacity=np.nan,top_eig=np.nan,bottom_eig=np.nan,top_gap=np.nan,bottom_gap=np.nan,extreme_balance_residual=np.nan,qr=np.nan,projected_dimension=0,hessian_min=np.nan,hessian_max=np.nan,hessian_condition=np.nan,gain_projected_norm=np.nan,gain_top_abs=np.nan,compliance=np.nan,predicted_K=np.nan,predicted_angle_slope_deg=np.nan,gain_direction_angle_deg=np.nan,unit_gain_residual=np.nan,tangent_residual=np.nan,top_sheet_tangent_residual=np.nan,gain_only_K=np.nan,parent_source_angle=np.nan,parent_capacity_error=np.nan,parent_ratio_gap=np.nan,free_oracle_upper=np.nan,free_oracle_lower=np.nan,free_pair_gap_relative=np.nan,free_pair_angle=np.nan,K_empirical_relative_error=np.nan,angle_slope_empirical_relative_error=np.nan,continuation_success=0,continuation_requested=0,**{f'free_c{i}':np.nan for i in range(N)},**{f'gain_tangent{i}':np.nan for i in range(N)})
        if e==0:record['status']='zero_radius_empirical_only';sectors.append(record);continue
        r=free_ratio(Gn,Hn,e,emp['parent_baseline_upper'])
        if r is None:record['status']='free_root_unresolved';sectors.append(record);continue
        try:
            geom,c,d,V,D,g=curvature(Gn,Hn,u,e,r);cap=geom['spectral_capacity'];K=geom['predicted_K']
            record.update(geom);record.update({f'free_c{i}':x for i,x in enumerate(c)});record.update({f'gain_tangent{i}':x for i,x in enumerate(d)})
            q,cc,p,v,room,state=constrained_sheet(Gn,Hn,u,e,r,cap)
            if room<=0:raise ValueError('free_radius_closed')
            oe=close_oracle(c,p,v,room,r,F,T,u,e,A)
            record.update(status='spectral_resolved',parent_source_angle=v87.angle(c,cp),parent_capacity_error=cap-emp['parent_capacity'],parent_ratio_gap=r-emp['parent_baseline_upper'],free_oracle_upper=oe['tight_upper_leakage'],free_oracle_lower=oe['witness_leakage'],free_pair_gap_relative=oe['pair_gap_relative'],free_pair_angle=oe['pair_angle'])
            if np.isfinite(emp['empirical_K']):record['K_empirical_relative_error']=(K-emp['empirical_K'])/emp['empirical_K']
            if np.isfinite(emp['empirical_angle_slope_deg']) and emp['empirical_angle_slope_deg']>0:record['angle_slope_empirical_relative_error']=(geom['predicted_angle_slope_deg']-emp['empirical_angle_slope_deg'])/emp['empirical_angle_slope_deg']
            for j,(h,gj,aj) in enumerate(zip(D,g,g/D/geom['compliance'])):
                modes.append(dict(**mm,mode=j+1,curvature=h,gain_projection=gj,gain_compliance_term=gj*gj/h,compliance_fraction=(gj*gj/h)/geom['compliance'],unit_gain_coordinate=aj))
            # Parent path audit: tangent direction in the common fixed spectral frame at r0;
            # top coupling itself measured at the archived ratio, not inferred from angles.
            for _,ar in rows.iterrows():
                offp=float(ar.offset_from_capacity);ca=v88.get_c(ar);dx=ca-cp
                mv,Vr=eig(Gn,Hn,float(ar.witness_leakage))
                parent_paths.append(dict(**mm,min_efficiency=float(ar.min_efficiency),parent_offset=offp,parent_delta_upper=float(ar.delta_upper),predicted_delta=K*max(offp,0)**2,
                    parent_source_rotation=float(ar.source_angle_from_low),predicted_angle_deg=geom['predicted_angle_slope_deg']*max(offp,0),
                    parent_displacement_top_at_free=float(abs(V[:,-1]@dx)),parent_displacement_gain=float(u@dx),archived_top_overlap=float(abs(Vr[:,-1]@ca)),
                    parent_tangent_direction_angle=v87.angle(dx,d) if offp>1e-10 else np.nan,parent_tangent_relative_error=norm(dx-offp*d)/max(offp*norm(d),1e-300) if offp>1e-10 else np.nan,
                    parent_top_gap=float(mv[-1]-mv[-2])))
            # Cusp discrimination: ambient motion toward +/- top eigenvector changes the winner.
            # At the spectral free point the two directional slopes follow from q=0.
            wp=p+np.sqrt(room)*v;wm=p-np.sqrt(room)*v
            for sign,ww in [(1,wp),(-1,wm)]:
                # physical G,H (unscaled) in the slope formula; use normalized H and lambda.
                slope=geom['top_eig']*np.sqrt(room)/(r*((c+ww)@Hn@(c+ww)))
                for tstep in (1e-5,5e-5,1e-4):
                    ctest=np.cos(tstep)*c+sign*np.sin(tstep)*v
                    evp=v88.oracle(ctest,F,T,u,e)
                    if evp is None:continue
                    dl=(evp['witness_leakage']-r)/tstep;du=(evp['tight_upper_leakage']-r)/tstep
                    probes.append(dict(**mm,direction='top_plus' if sign>0 else 'top_minus',rotation_rad=tstep,predicted_slope=slope,measured_slope_lower=dl,measured_slope_upper=du,lower_relative_error=(dl-slope)/slope,upper_relative_error=(du-slope)/slope))
            # Include exact free point then both signs of offsets (negative is a same-source diagnostic).
            for off in [0.]+[-x for x in offsets[:2]]+offsets:
                eta=cap+off
                if not 0<=eta<=.5:continue
                record['continuation_requested']+=1
                if off<=0:
                    rr,t=r,(q,c,p,v,room,'free' if off==0 else 'sheet_slack')
                    status='root_found'
                else:
                    z,status=solve_sheet(Gn,Hn,u,e,r,eta,K,off)
                    if z is None:
                        fail.append(dict(**mm,offset=off,min_efficiency=eta,status=status));continue
                    rr,t=z
                q1,c1,p1,v1,room1,state=t
                try:oo=close_oracle(c1,p1,v1,room1,rr,F,T,u,e,A)
                except ValueError as ex:fail.append(dict(**mm,offset=off,min_efficiency=eta,status=str(ex)));continue
                dp=rr-r;pred=K*max(off,0)**2
                # Compare exact same v90 floor only if actually present; nearest by offset separate.
                nearest=rows.iloc[int(np.argmin(abs(rows.offset_from_capacity.to_numpy()-off)))]
                # v90 references are offset-aligned, not necessarily equal gain if baseline capacities differ.
                pr=nearest.tight_upper_leakage
                tangent_step=d*max(off,0);d0=c1-c;alpha=v87.angle(c,c1)
                row=dict(**mm)
                row.update(min_efficiency=eta,branch='spectral_sheet',offset=off,spectral_capacity=cap,spectral_ratio=rr,spectral_free_ratio=r,predicted_K=K,predicted_delta_ratio=pred,actual_delta_ratio=dp,actual_K=dp/off**2 if off>0 else np.nan,relative_K_error=(dp-pred)/pred if pred>0 else np.nan,predicted_angle_deg=geom['predicted_angle_slope_deg']*max(off,0),actual_angle_deg=alpha,tangent_forecast_relative_error=norm(d0-tangent_step)/max(norm(tangent_step),1e-300) if off>0 else np.nan,source_angle_to_predicted_tangent=v87.angle(d0,tangent_step) if off>0 else np.nan,gain_margin=oo['guaranteed_efficiency']-eta,sheet_status=state,q_residual=q1,room_fraction=room1/e**2,max_slice_gain=norm(A[int(meta['target_channel'])]),parent_nearest_offset=nearest.offset_from_capacity,parent_nearest_floor=nearest.min_efficiency,parent_nearest_upper=pr,parent_nearest_delta=nearest.delta_upper,parent_floor_difference=eta-nearest.min_efficiency)
                row.update(oo);row.update(delta_oracle_lower=oo['witness_leakage']-oe['tight_upper_leakage'],delta_oracle_upper=oo['tight_upper_leakage']-oe['witness_leakage']);row['delta_oracle_resolved']=row['delta_oracle_lower']>0;curves.append(row);record['continuation_success']+=1
            if record['continuation_success']==0:record['status']='spectral_resolved_no_continuation'
        except ValueError as ex:record['status']=str(ex)
        sectors.append(record)
        if ie%5==0 or ie==parent.error.nunique()-1:print('V91 RADIUS',ie+1,'/',parent.error.nunique(),e,record['status'],'K',record['predicted_K'],flush=True)
    return sectors,curves,modes,replay,fail,probes,parent_paths
def tests():
    # Closed-form 4D diagonal case: G diag(a_i), T=I. At r^2=(1-e²)a_min+e² a_max.
    # Generic gain u with nonzero bottom, intermediate and top projections.
    G=np.diag([.25,.36,.81,4.]);H=np.eye(4);u=np.array([.3,.5,.6,.4]);u/=norm(u);e=.1
    r=free_ratio(G,H,e,.6);assert abs(r-np.sqrt((1-e*e)*.25+e*e*4))<1e-12
    geo,c,d,V,D,g=curvature(G,H,u,e,r)
    off=1e-5;z,status=solve_sheet(G,H,u,e,r,geo['spectral_capacity']+off,geo['predicted_K'],off);assert z is not None,status
    r1,t=z;assert abs((r1-r)/off**2/geo['predicted_K']-1)<2e-3
    assert norm((t[1]-c)/off-d)<1e-3
    # Fixed r sheet exactly enforces gain and zero coupling.
    assert abs(u@t[1]-e-geo['spectral_capacity']-off)<1e-9 and abs(t[1]@t[3])<1e-12
    # Independent simplex of spectrum: top multiplicity must be diagnosed, not arbitrarily split.
    try:curvature(np.diag([.25,.36,4.,4.]),H,u,e,r)
    except ValueError:pass
    else:raise AssertionError('top multiplicity not rejected')
    print('V91 CLOSED-FORM SPECTRAL ROOT / PROJECTED CURVATURE / SECULAR CONTINUATION PASS',flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent-v84',default='population_geometry_v84');p.add_argument('--parent-v90',default='population_geometry_v90');p.add_argument('--out-dir',default='population_geometry_v91');p.add_argument('--profile',choices=['focused','paired'],default='focused');p.add_argument('--radii',type=float,nargs='+');p.add_argument('--offsets',type=float,nargs='+',default=OFFSETS);p.add_argument('--self-test',action='store_true');a=p.parse_args()
    tests();assert len(a.offsets)>=2 and all(0<x<=.05 for x in a.offsets);a.offsets=sorted(set(a.offsets))
    p84=ROOT/'tests/v84_preflight/synthetic' if a.self_test else Path(a.parent_v84);p90=ROOT/'parent_v90_preflight/synthetic' if a.self_test else Path(a.parent_v90)
    h84=v85.authenticate(p84,a.self_test);h90=auth90(p90,a.self_test)
    b=pd.read_csv(p84/'bank_matrices.csv');g=pd.read_csv(p84/'gram_matrices.csv');pa=pd.read_csv(p90/'envelope.csv');assert (pa.branch=='envelope_retained').all()
    if a.radii is not None:
        for e in a.radii:assert np.isclose(pa.error,e,atol=1e-12,rtol=0).any(),e
        pa=pa[np.any(np.isclose(pa.error.to_numpy()[:,None],a.radii,atol=1e-12,rtol=0),axis=1)]
    bmap={k:x for k,x in b.groupby(KEY[:-1],sort=False)};gmap={k:x for k,x in g.groupby(KEY+['region'],sort=False)}
    configs=[(k,x) for k,x in pa.groupby(KEY,sort=True) if v89.chosen(dict(zip(KEY,k)),a.profile,a.self_test)];assert len(configs)==(1 if a.self_test else {'focused':4,'paired':2}[a.profile])
    print('V91 PLAN',len(configs),'banks',sum(x.error.nunique() for k,x in configs),'sectors',flush=True)
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    tables={k:[] for k in ['curvature_sectors','sheet_continuation','projected_modes','parent_replay','unresolved_continuation','ambient_cusp_probes','parent_path_geometry']}
    for idx,(key,rows) in enumerate(configs):
        meta=dict(zip(KEY,key));bank=bmap[key[:-1]];A=np.zeros((6,N));A[bank.output_channel.to_numpy(int),((bank.source_center.to_numpy(int)-2)//2)*6+bank.input_channel.to_numpy(int)]=bank.coefficient;G,H=v85.unpack(gmap[key+('whole',)])
        print('V91 BANK',idx+1,'/',len(configs),meta,flush=True)
        for k,r in zip(tables,one_case(meta,A,G,H,rows,a.offsets)):tables[k].extend(r)
    counts={}
    for k,rr in tables.items():
        t=pd.DataFrame(rr)
        if t.empty:
            empty={'unresolved_continuation':['offset','min_efficiency','status'],
                'ambient_cusp_probes':['direction','rotation_rad','predicted_slope','measured_slope_lower','measured_slope_upper','lower_relative_error','upper_relative_error'],
                'parent_path_geometry':['min_efficiency','parent_offset','parent_delta_upper','predicted_delta','parent_source_rotation','predicted_angle_deg','parent_displacement_top_at_free','parent_displacement_gain','archived_top_overlap','parent_tangent_direction_angle','parent_tangent_relative_error','parent_top_gap'],
                'projected_modes':['mode','curvature','gain_projection','gain_compliance_term','compliance_fraction','unit_gain_coordinate'],
                'sheet_continuation':['min_efficiency','branch','offset','spectral_capacity','spectral_ratio','spectral_free_ratio','predicted_K','predicted_delta_ratio','actual_delta_ratio','actual_K','relative_K_error','predicted_angle_deg','actual_angle_deg','gain_margin','pair_gap_relative','pair_angle','tight_upper_leakage','witness_leakage','root_vs_oracle_lower','root_vs_oracle_upper','pair_valid']}
            t=pd.DataFrame(columns=KEY+['error']+empty.get(k,[]))
        t.to_csv(out/(k+'.csv'),index=False);counts[k]=len(t)
    sec=pd.DataFrame(tables['curvature_sectors']);cur=pd.DataFrame(tables['sheet_continuation']);pr=pd.DataFrame(tables['parent_replay'])
    def med(x):return float(x.median()) if len(x.dropna()) else None
    def mx(x):return float(x.max()) if len(x.dropna()) else None
    ss=sec[sec.status=='spectral_resolved'];pos=cur[cur.offset>0] if not cur.empty else cur
    report=dict(classification='FINITE_STATIC_SPECTRAL_HARD_SHEET_PROJECTED_CURVATURE_DIAGNOSTIC_ONLY',arguments=vars(a),parent_v84_manifest=h84,parent_v90_manifest=h90,versions=dict(python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,pandas=pd.__version__),rows=counts,status_counts=sec.status.value_counts().to_dict(),max_parent_replay_error=float(pr.abs_error.max()),spectral_resolved=len(ss),median_abs_parent_capacity_error=med(ss.parent_capacity_error.abs()),max_abs_parent_capacity_error=mx(ss.parent_capacity_error.abs()),median_parent_source_angle=med(ss.parent_source_angle),median_abs_empirical_K_relative_error=med(ss.K_empirical_relative_error.abs()),median_abs_empirical_angle_slope_relative_error=med(ss.angle_slope_empirical_relative_error.abs()),median_abs_continuation_K_relative_error=med(pos.relative_K_error.abs()) if len(pos) else None,smallest_offset_median_abs_K_relative_error=med(pos.loc[np.isclose(pos.offset,min(a.offsets)),'relative_K_error'].abs()) if len(pos) else None,median_abs_cusp_slope_relative_error=med(pd.DataFrame(tables['ambient_cusp_probes']).lower_relative_error.abs()) if len(tables['ambient_cusp_probes']) else None,oracle_bracket_consistent_count=int(cur.root_bracket_consistent.sum()) if len(cur) else 0,valid_pair_count=int(cur.pair_valid.sum()) if len(cur) else 0,positive_delta_oracle_resolved_count=int(pos.delta_oracle_resolved.sum()) if len(pos) else 0,max_pair_ratio_split=mx(cur.pair_ratio_split) if len(cur) else None,max_abs_root_vs_oracle_lower=mx(cur.root_vs_oracle_lower.abs()) if len(cur) else None,max_abs_root_vs_oracle_upper=mx(cur.root_vs_oracle_upper.abs()) if len(cur) else None,min_gain_margin=float(cur.gain_margin.min()) if len(cur) else None,limitations=LIMITS)
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# v91 Projected hard-sheet curvature and compensation stiffness\n\n'+json.dumps(report,indent=2)+'\n')
    (out/'csv_dictionary.json').write_bytes((ROOT/'V91_CSV_DICTIONARY.json').read_bytes());v85.write_manifest(out);print('V91 COMPLETE',json.dumps(report),flush=True)
if __name__=='__main__':main()
