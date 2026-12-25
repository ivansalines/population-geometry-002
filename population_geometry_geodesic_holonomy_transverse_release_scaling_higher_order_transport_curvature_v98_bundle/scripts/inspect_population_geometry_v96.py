"""One-sided angular stiffness at a fixed v94 radius, with v95 continuation."""
import argparse, json, platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
import inspect_population_geometry_v95 as v95
v94,v85,v86,v88=v95.v94,v95.v85,v95.v86,v95.v88
ROOT,KEY=v95.ROOT,v95.KEY
norm=np.linalg.norm
def angle(a,b):
    a=a/norm(a);b=b/norm(b)
    return 2*np.arctan2(norm(a-b),norm(a+b))
def auth(p,syn):
    m=p/'output_sha256.txt'
    if not syn:assert m.read_bytes()==(ROOT/'PARENT_V95_OUTPUT_SHA256.txt').read_bytes(),'v95 manifest differs'
    for l in m.read_text().splitlines():
        h,n=l.split('  ',1);assert v88.sha(p/n)==h,n
    return v88.sha(m)
def quad(N,H,r,L,c,d,mu,t,dc,dd):
    # Equal gain and equal norms eliminate all first-order differences.
    X=c+d;dx=dc+dd;den=2*r*(X@H@X)/L
    return np.array([-mu*(dc@dc),-t*(dd@dd),dx@N@dx])/den
def jets(G,H,u,e,s):
    r=s['r'];L=s['L'];N=s['M']/L;U=H/L;mu=s['mu'];beta=s['beta']
    c=s['y'];a=np.sqrt(e**2-s['p']@s['p']);sg=np.sign(s['gt'])
    if abs(s['gt'])<1e-10 or a<=1e-10:raise ValueError('axis or room unresolved')
    v=s['v']*sg;d=s['p']+a*v;X=c+d
    # Hard root F=(A+e^2,k-e-eta). v94 reduced-resolvent derivatives.
    def dh(w):
        z=v94.direction(s,w)
        return np.array([z['dF'][0],z['dk']]),np.array([z['ddF'][0],z['ddk']]),z
    J=np.column_stack([dh(w)[0] for w in np.eye(2)])
    h1=np.linalg.solve(J,[0.,1.]);_,f2,z=dh(h1);h2=np.linalg.solve(J,-f2)
    ch=z['dy'];wh=z['dp']-v*(s['p']@z['dp'])/a+a*sg*z['dv']
    # Regular physical-space equations scaled by CONSTANT L at the base point.
    # Unknowns c,d,r,tau/L,mu,beta. No inverse of tau I - M.
    n=len(c);D=-2*r*U;D2=-2*U
    def unpack(w):return w[:n],w[n:2*n],*w[2*n:]
    def lin(w):
        C,W,R,T,M,B=unpack(w);Y=C+W
        return np.r_[N@Y+R*(D@X)-W-T*d,W+T*d-M*c-mu*C-B*u,c@C,d@W,u@C,2*Y@N@X+R*(X@D@X)]
    K=np.column_stack([lin(w) for w in np.eye(2*n+4)])
    rhs=np.zeros(2*n+4);rhs[-2]=1.
    y1=np.linalg.solve(K,rhs);C,W,R,T,M,B=unpack(y1);Y=C+W
    f2=np.r_[2*R*(D@Y)+R**2*(D2@X)-2*T*W,2*T*W-2*M*C,C@C,W@W,0.,2*Y@N@Y+4*R*(Y@D@X)+R**2*(X@D2@X)]
    y2=np.linalg.solve(K,-f2)
    dw=W-wh;alpha=norm(dw)/e;fixed=norm(W)/e;half=(h2[0]-y2[-4])/2
    pieces=quad(N,H,r,L,c,d,mu,1.,ch-C,wh-W)
    if min(alpha,fixed)<1e-10:raise ValueError('unresolved angular tangent')
    k=half/alpha**2
    base=max(norm(N@X-d),norm(d-mu*c-beta*u),abs(X@N@X),abs(norm(d)-e))
    out=dict(ratio=r,hard_slope=h1[0],regular_slope=R,slope_mismatch=abs(h1[0]-R),hard_second=h2[0],regular_second=y2[-4],gap_quadratic=half,angular_slope=alpha,fixed_slope=fixed,hard_witness_speed=norm(wh)/e,excess_slope=T-R*(v@D@v),K_theta=k,K_fixed=half/fixed**2,K_quadratic=pieces.sum()/alpha**2,K_source=pieces[0]/alpha**2,K_witness=pieces[1]/alpha**2,K_cross_full=pieces[2]/alpha**2,identity_error=abs(pieces.sum()-half)/max(abs(half),1e-15),base_error=base,linear_error=norm(K@y1-rhs),second_error=norm(K@y2+f2),hard_condition=np.linalg.cond(J),regular_condition=np.linalg.cond(K),tangent_norm_error=max(abs(d@W),abs(d@wh),abs(c@ch),abs(c@C)))
    return out,dict(hard_c=ch,regular_c=C,hard_d=wh,regular_d=W,relative_d=dw),d
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent-v84',default='population_geometry_v84');p.add_argument('--parent-v95',default='population_geometry_v95');p.add_argument('--self-test',action='store_true');p.add_argument('--out-dir',default='population_geometry_v96');a=p.parse_args()
    p84=ROOT/'tests/v84_preflight/synthetic' if a.self_test else Path(a.parent_v84)
    p95=ROOT/'parent_v95_preflight/synthetic' if a.self_test else Path(a.parent_v95)
    m84=v85.authenticate(p84,a.self_test);m95=auth(p95,a.self_test)
    b=pd.read_csv(p84/'bank_matrices.csv');g=pd.read_csv(p84/'gram_matrices.csv')
    bmap=dict(list(b.groupby(KEY[:-1])));gmap=dict(list(g.groupby(KEY+['region'])))
    old=pd.read_csv(p95/'handover.csv',float_precision='round_trip');groups=list(old.groupby(KEY));assert len(groups)==(1 if a.self_test else 4)
    out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    tables={k:[] for k in ['stiffness','tangents','continuation','vectors','stencils','parent_replay','failed_points']}
    for key,arch in groups:
        meta=dict(zip(KEY,key));bank=bmap[key[:-1]];A=np.zeros((6,24));A[bank.output_channel.to_numpy(int),((bank.source_center.to_numpy(int)-2)//2)*6+bank.input_channel.to_numpy(int)]=bank.coefficient
        G,H=v85.unpack(gmap[key+('whole',)]);F,_,ge=v85.factor(G);T,_,he=v85.factor(H);u=v86.unit(A[int(meta['target_channel'])]);assert max(ge,he)<1e-9;G=F.T@F;H=T.T@T
        tr=arch[arch.gain_offset==0].iloc[0];e=tr.error;eta=tr.turn_eta
        print('V96 BANK',meta,flush=True)
        seed=v94.legacy_seed(G,H,u,e,tr.hard_ratio,eta);s,_,_=v94.solve(G,H,u,e,seed)
        eta0=s['k']-e;md=dict(**meta,error=e,eta0=eta0)
        q,t,d=jets(G,H,u,e,s)
        # Re-evaluate the independent formulas after an orthogonal coordinate change.
        O=np.linalg.qr(np.random.default_rng(96).normal(size=(24,24)))[0]
        rot=v94.state(O@G@O.T,O@H@O.T,O@u,s['x']);qr,_,_=jets(O@G@O.T,O@H@O.T,O@u,e,rot)
        q['rotation_error']=abs(qr['K_theta']-q['K_theta'])/max(abs(q['K_theta']),1e-15)
        q['parent_eta_error']=abs(eta0-eta);q['parent_ratio_error']=abs(s['r']-tr.hard_ratio)
        for tag,w in t.items():tables['tangents'].append(dict(**md,quantity=tag,**{f'v{i}':x for i,x in enumerate(w)}))
        cache={}
        def sample(h):
            Hs=v95.hard(G,H,u,e,eta0+h,s['x']);Z=v95.regular(G,H,u,e,eta0+h,[s['r'],0.,s['mu']])
            c,w=Z['c'],Z['d'];dc=Hs['c']-c;dd=Hs['plus']-w;X=Hs['c']+Hs['plus'];N=Z['M']/Z['L']
            th=angle(Hs['plus'],w);th0=angle(d,w);raw=Hs['r']-Z['r'];den=(Hs['r']+Z['r'])*(X@H@X)/Z['L']
            gap=(-Z['mu']*(dc@dc)-(1+Z['s'])*(dd@dd)+(dc+dd)@N@(dc+dd))/den
            valid=Z['s']>5e-10 and h>0 and th>1e-12
            val=gap/th**2 if valid else np.nan
            r=dict(**md,gain_offset=h,admissible_side=valid,excess=Z['s'],hard_ratio=Hs['r'],regular_ratio=Z['r'],angle_rad=th,fixed_angle_rad=th0,angle_per_gain=th/h,gap_raw=raw,gap_stable=gap,gap_per_gain2=gap/h**2,K_raw=raw/th**2 if valid else np.nan,K_stable=val,K_fixed=gap/th0**2 if valid and th0>1e-12 else np.nan,K_rel_error=abs(val/q['K_theta']-1) if valid and q['K_theta'] else np.nan,gap_difference=abs(raw-gap),hard_residual=Hs['err'],regular_residual=Z['err'],gain_difference=abs(dc@u),norm_difference=abs(norm(c)-norm(Hs['c'])),witness_norm_difference=abs(norm(w)-norm(Hs['plus'])))
            tables['continuation'].append(r)
            if valid and h in [1e-4,5e-4,.002]:
                for tag,cc,ww in [('hard_aligned',Hs['c'],Hs['plus']),('regular',c,w)]:
                    tables['vectors'].append(v95.vectorrow(meta,A,F,T,cc,ww,e,eta0+h,h,tag))
            ar=arch[np.isclose(arch.gain_offset,h,atol=1e-15,rtol=0)]
            if len(ar):
                o=ar.iloc[0];tables['parent_replay'].append(dict(**md,gain_offset=h,hard_error=abs(Hs['r']-o.hard_ratio),regular_error=abs(Z['r']-o.regular_ratio),angle_error_rad=abs(th-np.deg2rad(o.witness_angle_aligned))))
            cache[h]=(r,w-Hs['plus'])
        steps=[1e-5,2.5e-5,5e-5,1e-4,2.5e-4,5e-4]
        grid=sorted(set([1e-7,2e-7,5e-7,1e-6,2e-6,5e-6,1e-5,2e-5,5e-5,1e-4,2e-4,5e-4,.001,.002]+[j*h for h in steps for j in (1,2,3,4)]))
        for h in grid:
            try:sample(h)
            except (ValueError,np.linalg.LinAlgError,FloatingPointError) as ex:tables['failed_points'].append(dict(**md,gain_offset=h,reason=str(ex)))
        for h in steps:
            if not all(j*h in cache and cache[j*h][0]['admissible_side'] for j in range(1,5)):continue
            y=[cache[j*h] for j in range(1,5)]
            # At zero the two root values and witness vectors coincide analytically.
            alpha=norm(sum(a*b[1] for a,b in zip([48,-36,16,-3],y)))/(12*h*e)
            half=sum(a*b[0]['gap_raw'] for a,b in zip([-104,114,-56,11],y))/(24*h*h)
            k=half/alpha**2 if alpha>1e-12 else np.nan
            tables['stencils'].append(dict(**md,step=h,angular_slope_fd=alpha,gap_quadratic_fd=half,K_fd=k,K_rel_error=abs(k/q['K_theta']-1) if q['K_theta'] else np.nan))
        q['stencil_pass']=sum(z['K_rel_error']<1e-3 for z in tables['stencils'] if all(z[k]==meta[k] for k in KEY))
        q['near_pass']=sum(h in cache and cache[h][0]['K_rel_error']<1e-3 for h in [1e-6,1e-5,1e-4])
        ok=q['K_theta']>0 and q['excess_slope']>0 and q['stencil_pass']>=2 and q['near_pass']>=2 and max(q[k] for k in ['slope_mismatch','identity_error','rotation_error','base_error','parent_eta_error','parent_ratio_error','linear_error','second_error'])<1e-7
        q['status']='consistent_positive_local' if ok else 'review_required'
        tables['stiffness'].append(dict(**md,**q));print('V96 LIMIT',q,flush=True)
    for k,rows in tables.items():
        tab=pd.DataFrame(rows) if rows else pd.DataFrame(columns=KEY+['gain_offset','reason'])
        tab.to_csv(out/(k+'.csv'),index=False)
    report=dict(arguments=vars(a),classification='FINITE_STATIC_ONE_SIDED_ANGULAR_STIFFNESS',parent_v84=m84,parent_v95=m95,versions=dict(python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,pandas=pd.__version__),rows={k:len(v) for k,v in tables.items()},consistent=sum(z['status']=='consistent_positive_local' for z in tables['stiffness']),limitations=['Local stationary branches at fixed radius. Global uniqueness and dynamics remain open.','Float64, no interval certification. Stable gap assumes exact constraints.','K depends on angular reference and metric. Orthogonal invariance tested numerically.'])
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n')
    (out/'SCIENTIFIC_REPORT.md').write_text('# v96 Angular stiffness\n\n'+json.dumps(report,indent=2)+'\n\n'+pd.DataFrame(tables['stiffness'])[KEY+['K_theta','K_fixed','status']].to_string(index=False)+'\n')
    (out/'csv_dictionary.json').write_bytes((ROOT/'V96_CSV_DICTIONARY.json').read_bytes());v85.write_manifest(out);print('V96 COMPLETE',report,flush=True)
if __name__=='__main__':main()
