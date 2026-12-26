#!/usr/bin/env python3
"""Spatial response and root-motion pullback on the authenticated v76 shell.
All responses are quasistatic; no time evolution or wave velocity is inferred.
"""
import argparse, io, json, zipfile, platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import brentq
import inspect_population_geometry_v76 as v76
v75,v74,v70,v71,v66,v72=v76.v75,v76.v74,v76.v70,v76.v71,v76.v66,v76.v72
ROOT=Path(__file__).resolve().parents[1]; sha=v76.sha; norm=np.linalg.norm
MAN76='8d810545274d176b1d7de1357fda67e00e6771456679087fbfc73b2a2e8dd427'
CLASS='FINITE_RADIAL_FROZEN_TRACE_QUASISTATIC_SPATIAL_TRANSPORT_DIAGNOSTIC_ONLY'
NAMES='folds branch_checks parity_profiles axial_profiles radial_channels spatial_bands scaling_fits root_field_checks'.split()

def auth76(path):
    p=Path(path); z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v76/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==MAN76,'v76 manifest mismatch'
        for l in m.decode().splitlines():
            h,n=l.split('  ',1);assert sha(read(n))==h,n
        print('V78 V76 AUTHENTICATED',len(m.splitlines()),flush=True)
        return {n:pd.read_csv(io.BytesIO(read(n+'.csv'))) for n in ('folds','coincidence','sensitivity')}
    finally:
        if z:z.close()

def frac(a,b):return float(a/b) if b>0 else np.nan

def run(P,R,arch,prev,group,out,correction,deltas):
    bc,bl,bk,afferr=v75.family(arch);ref=arch['folds'].iloc[0];old=arch['design'].query('level==0 and variant=="balanced"').iloc[0]
    y,p,phi,md,fold=v71.locate_free(P);assert abs(p-ref.fold_p)<2e-8
    B,F=v70.bank(P,R);G=F.T@F;c0=bc+old.delta0**2*bk;f0=np.sqrt(c0@G@c0);assert abs(f0/old.force_norm-1)<1e-7
    if ((v70.v68.projector(P,phi)[0]@B)@c0)*old.m0<0:phi=-phi
    j=v70.jets(P,y,p,phi,md,order=8);a=md['square_root_factor'];assert abs(a/ref.square_root_factor-1)<1e-6
    C=np.stack([e@B for e in j['ell']])*a**np.arange(9)[:,None];pp=np.asarray(j['p'])*a**np.arange(9);ss,tt,chart=v74.physical_chart(pp);M=v74.compose(C,tt)
    err=max(abs(M[k]@c0/f0-old[f'm{k}']) for k in range(8));assert err<1e-7,err
    m4=float(M[4]@bc);aa=M@bl/m4;cm=-aa[6]/2;cw=-aa[5]/2;pf=prev['folds'].iloc[0];assert abs(p-pf.fold_p)<2e-8 and abs(cm-pf.center_prefactor)<1e-6 and abs(cw-pf.halfwidth_prefactor)<1e-6
    # Field Taylor coefficients in signed physical s, not the continuation coordinate z.
    Y1=j['y'][1]*a*tt[1];Y2=j['y'][1]*a*tt[2]+j['y'][2]*(a*tt[1])**2
    root_even_lead=Y1*cw/2;root_odd_lead=Y1*cm/2+Y2*cw
    force=F@bl;b=B@bl;bn=norm(b);assert bn>0;del F
    z=(np.arange(P.shape[1])+1)*P.h;far=z>8+1e-10;fshape=force.reshape(P.shape);assert norm(fshape[:,far])<1e-12*max(norm(force),1e-300)
    out['folds'].append(dict(**group,fold_p=p,radial_cells=P.shape[0],axial_cells=P.shape[1],h=P.h,shell_length=P.sh.length,source_norm=norm(force),preconditioned_source_norm=bn,source_support_end=8.,field_scale=P.scale,affine_replay_error=afferr,parent_jet_error=err,chart_inverse_error=chart,center_prefactor=cm,halfwidth_prefactor=cw,root_even_prefactor_norm=norm(root_even_lead),root_odd_prefactor_norm=norm(root_odd_lead)))
    def state(t):
        y1,p1,md1,ph,ell,proj,e=v70.local_state(P,j,a*t);return y1,p1,md1,ph,ell,proj,e
    def at_delta(d,branch):
        t0=abs(float(v70.poly_eval(tt,branch*np.sqrt(d))))
        t=branch*brentq(lambda r:p-state(branch*r)[1]-d,.8*t0,1.2*t0,xtol=2e-11,rtol=1e-12)
        return t,state(t)
    for cr in prev['coincidence'].sort_values('level').itertuples():
        if not any(abs(cr.target_delta-d)<1e-12 for d in deltas):continue
        d=float(cr.target_delta);level=int(cr.level);meta=dict(**group,level=level,target_delta=d)
        sr=prev['sensitivity'].query('level==@level').iloc[0];c=bc+float(cr.lambda_star)*bl+float(cr.injection_k)*bk;bs=B@c
        records=[]; tangents=[]; sensitivities=[]
        for branch in (-1,1):
            t,(y1,p1,md1,ph,ell,proj,e)=at_delta(d,branch);J=P.J(y1);g=md1['generalized_gap'];assert abs(g)>1e-9
            # Frozen parameter body-source response: J u=b. Separate critical residue and regular part.
            pole=ph*(ell@b)/g;reg=v70.solve(P,lambda x:J(x)+(1-g)*proj(x),b-proj(b));reg-=proj(reg)
            full=v70.solve(P,J,b);reco=reg+pole
            # Root-motion field pullback: not a response to an applied body force.
            A=lambda v:np.r_[J(v[:-1])-P.l*v[-1],j['phi'][0]@v[:-1]]
            rhs=np.r_[np.zeros(P.n),1.];ans=v70.solve(P,A,rhs);yz,pz=ans[:-1],ans[-1];yd=-yz/pz
            _,h,pr=v70.v68.projector(P,ph);d1=((2-3*P.rho(y1))*P.scale/P.w).ravel()*yz;eta1=float(ph@(d1*ph)/h);rhs2=P.K(d1*ph)-eta1*ph
            q=v70.solve(P,lambda v:J(v)-g*v+pr(v),rhs2);q-=ph*(ph@q);hp=P.H(q);ellz=hp/h-ell*(2*float(ph@hp)/h);D=float(ellz@bs/(-pz));L=float(ell@b);S=-L/D;root=yd*S; tangents.append(yd);sensitivities.append(S)
            # Check physical operator away from support. H-D is the weighted physical Hessian.
            residual=P.H(full)-P.deriv(y1)*full-force;rr=P.H(root)-P.deriv(y1)*root+P.H(P.l)*S
            parentS=float(sr.center_tangent+branch*sr.halfwidth_tangent)
            out['branch_checks'].append(dict(**meta,branch=branch,gap=g,root_sensitivity=S,parent_root_sensitivity=parentS,root_sensitivity_difference=S-parentS,center_resolved=bool(sr.center_resolved),halfwidth_resolved=bool(sr.halfwidth_resolved),coincidence_residual=abs(ell@bs)/max(norm(bs),1e-300),target_error=abs(p-p1-d),field_residual=e,full_equation_relative_residual=norm(J(full)-b)/bn,regular_equation_relative_residual=norm(J(reg)-(b-proj(b)))/bn,pole_reconstruction_relative_error=frac(norm(full-reco),norm(full)),physical_equation_relative_residual=frac(norm(residual),norm(force)),physical_far_residual_relative_force=frac(norm(residual.reshape(P.shape)[:,far]),norm(force)),root_equation_relative_residual=frac(norm(rr),norm(P.H(P.l)*S)),tangent_residual=norm(A(ans)-rhs),eigen_tangent_relative_residual=frac(norm(J(q)-g*q-rhs2),norm(rhs2))))
            records.append(dict(full=full,regular=reg,pole=pole,root_motion=root))
            # Independent finite-difference root motion on the archived coincidence, fixed injection.
            if level<3:
                for step in (.02,.01):
                    vals=[]
                    for sign in (-1,1):
                        cb=bs+sign*step*b
                        def fun(r):return state(branch*r)[4]@cb
                        lo=.8*abs(t);hi=1.2*abs(t)
                        if fun(lo)*fun(hi)>=0:break
                        r=brentq(fun,lo,hi,xtol=2e-11,rtol=1e-12);vals.append(state(branch*r)[0])
                    row=dict(**meta,branch=branch,lambda_step=step,available=len(vals)==2)
                    if len(vals)==2:
                        fd=(vals[1]-vals[0])/(2*step);row.update(fd_norm=norm(fd),tangent_norm=norm(root),relative_error=frac(norm(fd-root),norm(root)))
                    out['root_field_checks'].append(row)
        # Exact vector attribution in the Euclidean weighted-coordinate fold complement.
        Te=(tangents[1]+tangents[0])/2;To=(tangents[1]-tangents[0])/2
        M=(sensitivities[1]+sensitivities[0])/2;W=(sensitivities[1]-sensitivities[0])/2
        proj=lambda v:v-phi*(phi@v)
        for par,tc,tw in [('even',Te,To),('odd',To,Te)]:
            u=proj(tc*M+tw*W);c=proj(tc*M);w=proj(tw*W);s2=norm(u)**2;cross=2*float(c@w)
            pred=proj(root_odd_lead)*d**1.5 if par=='odd' else None
            lead=proj(tc*cm*d**2+tw*cw*d**1.5)
            dc=proj(tc*float(correction.C1)*d**3);dw=proj(tw*float(correction.T1)*d**2.5)
            mix=proj(tc*float(correction.center_mixed_correction)*d**3)
            corrected=lead+dc+dw
            fields=dict(root_orthogonal=u,center_term=c,width_term=w)
            for name,vv in fields.items():
                field=vv.reshape(P.shape);ax=np.sum(field**2,axis=0);modal=P.sh.V.T@field;rad=np.sum(modal**2,axis=1);total=float(ax.sum())
                for lo,hi in zip([0,2,4,8,10,12,20,40],[2,4,8,10,12,20,40,np.inf]):
                    mask=(z>lo+1e-10)&(z<=hi+1e-10);e2=float(ax[mask].sum());out['root_spatial'].append(dict(**meta,parity=par,component=name,z_low=lo,z_high=hi,physical_squared_norm=P.scale**2*e2,squared_fraction=frac(e2,total)))
                for i,en in enumerate(rad):out['root_radial'].append(dict(**meta,parity=par,component=name,channel=i,squared_fraction=frac(float(en),total),physical_squared_norm=P.scale**2*float(en)))
            ca=c.reshape(P.shape);wa=w.reshape(P.shape);cross_ax=2*np.sum(ca*wa,axis=0);cross_rad=2*np.sum((P.sh.V.T@ca)*(P.sh.V.T@wa),axis=1)
            for lo,hi in zip([0,2,4,8,10,12,20,40],[2,4,8,10,12,20,40,np.inf]):
                mask=(z>lo+1e-10)&(z<=hi+1e-10);e2=float(cross_ax[mask].sum());out['root_spatial'].append(dict(**meta,parity=par,component='signed_cross',z_low=lo,z_high=hi,physical_squared_norm=P.scale**2*e2,squared_fraction=frac(e2,s2)))
            for i,en in enumerate(cross_rad):out['root_radial'].append(dict(**meta,parity=par,component='signed_cross',channel=i,squared_fraction=frac(float(en),s2),physical_squared_norm=P.scale**2*float(en)))
            out['geometry_attribution'].append(dict(**meta,parity=par,center_resolved=bool(sr.center_resolved),halfwidth_resolved=bool(sr.halfwidth_resolved),orthogonal_norm=norm(u),center_fraction=frac(norm(c)**2,s2),width_fraction=frac(norm(w)**2,s2),signed_cross_fraction=frac(cross,s2),quadratic_closure=frac(abs(s2-norm(c)**2-norm(w)**2-cross),s2),leading_orthogonal_vector_relative_error=frac(norm(u-pred),norm(pred)) if pred is not None else np.nan,leading_error=norm(u-lead),corrected_error=norm(u-corrected),without_mixed_error=norm(u-corrected+mix),mixed_norm=norm(mix),mixed_relative_to_actual=frac(norm(mix),norm(u)),center_correction_norm=norm(dc),width_correction_norm=norm(dw)))
        for kind in records[0]:
            vm,vp=[r[kind] for r in records];ev=(vp+vm)/2;od=(vp-vm)/2
            closure=abs(norm(ev)**2+norm(od)**2-(norm(vm)**2+norm(vp)**2)/2)
            for parity,v in [('even',ev),('odd',od)]:
                field=v.reshape(P.shape);modal=P.sh.V.T@field;ax=np.sum(field**2,axis=0);rad=np.sum(modal**2,axis=1);total=float(ax.sum());nv=np.sqrt(total);far_energy=float(ax[far].sum());overlap=float(phi@v);perp=norm(v-phi*overlap)
                base=dict(**meta,observable=kind,parity=parity,center_resolved=bool(sr.center_resolved),halfwidth_resolved=bool(sr.halfwidth_resolved))
                pred=(root_even_lead*d if parity=='even' else root_odd_lead*d**1.5) if kind=='root_motion' else None
                out['parity_profiles'].append(dict(**base,weighted_norm=nv,physical_weighted_norm=nv*P.scale,far_norm=np.sqrt(far_energy),far_squared_norm_fraction=frac(far_energy,total),centroid_z=frac(float(ax@z),total),rms_z=np.sqrt(frac(float(ax@(z*z)),total)),fold_mode_projection=overlap,fold_orthogonal_norm=perp,fold_orthogonal_squared_fraction=frac(perp**2,total),sheet_parity_energy_closure=closure,modal_parseval_relative_error=frac(abs(float(rad.sum())-total),total),leading_norm=norm(pred) if pred is not None else np.nan,leading_vector_relative_error=frac(norm(v-pred),norm(pred)) if pred is not None else np.nan))
                for i,(zz,en) in enumerate(zip(z,ax)):
                    out['axial_profiles'].append(dict(**base,axial_index=i+1,z=zz,squared_norm=en,squared_norm_fraction=frac(en,total),physical_rho_max=float(np.max(abs(P.scale*field[:,i]/P.w[:,0])))))
                for i,en in enumerate(rad):
                    out['radial_channels'].append(dict(**base,channel=i,decay_kappa=-np.log(P.sh.t[i])/P.h,squared_norm=en,squared_norm_fraction=frac(en,total),far_squared_norm=float(np.sum(modal[i,far]**2))))
                edges=[0,2,4,8,12,20,40,np.inf]
                for lo,hi in zip(edges[:-1],edges[1:]):
                    mask=(z>lo+1e-10)&(z<=hi+1e-10);e2=float(ax[mask].sum());out['spatial_bands'].append(dict(**base,z_low=lo,z_high=hi,cell_count=int(mask.sum()),squared_norm=e2,squared_norm_fraction=frac(e2,total)))
        print('V78 LEVEL COMPLETE',group,'delta',d,'root M/W resolved',bool(sr.center_resolved),bool(sr.halfwidth_resolved),flush=True)
    rows=pd.DataFrame([r for r in out['parity_profiles'] if all(r[k]==v for k,v in group.items())])
    for (kind,par),df in rows.groupby(['observable','parity']):
        for cutoff in (.036,.018,.009):
            # Root motion uses only levels where both inherited sensitivities were resolved.
            sel=df[df.target_delta<=cutoff+1e-12];sel=sel[(sel.center_resolved)&(sel.halfwidth_resolved)] if kind=='root_motion' else sel
            for key in ('weighted_norm','far_norm'):
                h=sel[(sel[key]>0)&np.isfinite(sel[key])];n=len(h);exp=float(np.polyfit(np.log(h.target_delta),np.log(h[key]),1)[0]) if n>=3 else np.nan
                out['scaling_fits'].append(dict(**group,observable=kind,parity=par,measure=key,max_delta=cutoff,levels=n,exponent=exp,expected_exponent=(1. if par=='even' else 1.5) if kind=='root_motion' and key=='weighted_norm' else np.nan))
