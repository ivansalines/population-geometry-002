"""Moving zero audit. Run from any directory with Python 3.10+."""
import sys,hashlib, argparse,json,platform
from pathlib import Path
from types import SimpleNamespace
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'parent/scripts'))
import numpy as np,pandas as pd,scipy
from inspect_population_geometry_v100 import prepare,Endpoints,solve_branch,clock,area_route,direct_route,weighted_jets,Sample,isolate,must
from quintic_v100 import guard_test
P=R/'inputs/population_geometry_v100'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(n):return pd.read_csv(P/(n+'.csv'),float_precision='round_trip')
def audit(out,full):
    for line in (P/'output_sha256.txt').read_text().splitlines():
        h,f=line.split();must(sha(P/f)==h,f)
    guard_test()
    roots,moves=load('roots'),load('moving_zeros')
    pairs=pd.read_csv(R/'inputs/channel_pairs.csv')
    must(len(roots)==6 and len(pairs)==336 and pairs.both_signs_match.all(),'input check')
    def select(data,z):
        return data[(data.Q==z.Q)&(data.z==z.z)&(data.target_delta==z.target_delta)]
    cross=[];summary=[];points=[];fits=[];ctrl=[]
    _,jobs=prepare(SimpleNamespace(self_test=False,parent_v84=None,parent_v99=None))
    for meta,z,A,F,T,state,ref,prev in jobs:
        print('V101 BANK',z.Q,z.z,z.target_delta,flush=True)
        model=Endpoints(state,float(z.error))
        r,q=[solve_branch(model,b)[0] for b in [False,True]]
        d=clock(r,q,area_route(r,q)[2])
        c4,c5=d['c4'],d['c5']
        rs=select(roots,z).sort_values('root_id')
        mv=select(moves,z)
        base=model.rates(0.)
        new=[]
        grid=(np.arange(2,33)-.5)*.00025 if full else [.000625,.001875,.003125,.006875]
        for h in grid:
            sm=Sample(model,h,base)
            # independent sign searches on two transport routes
            C2=rs.iloc[0].C2
            def scan(mode):
                def fun(a):
                    v,t,*_=sm.eval(a,C2,d['c3'],mode=mode)
                    return v/t**4
                return isolate(fun)
            u,v=scan('chord'),scan('direct')
            must(len(u)==len(v)==len(rs),'root count')
            for j,(aa,bb) in enumerate(zip(u,v),1):
                t=float(sm.eval(aa,C2,d['c3'])[1])
                new.append(dict(h=h,root_id=j,alpha_finite=aa,t=t,route_delta=abs(bb-aa)))
        for row in rs.itertuples():
            j=row.root_id;a=row.alpha
            key=dict(Q=int(z.Q),z=int(z.z),delta=z.target_delta,root_id=j)
            rr,qq,inv=weighted_jets(r,q,a)
            area,speed,C=area_route(rr,qq)
            pieces=area*speed[::-1];pieces[-1]-=area[0]**3*speed[0]/24
            err=max(abs(C[-1]-row.C6),abs(C[-1]-direct_route(rr,qq)[-1]),abs(sum(pieces)-C[-1]),abs(row.decimal_C6-C[-1]))
            must(err<.001 and abs(c4(a))<1e-8 and row.decimal_pass,'coefficient audit')
            s=c4.deriv()(a);v=-c5(a)/s
            b4=-.5*c4.deriv(2)(a)*v*v/s
            b5=-c5.deriv()(a)*v/s
            b6=-C[-1]/s
            bt=b4+b5+b6;bc=-inv[2]*v;bh=float(bt+bc)
            must(abs(v-row.drift)<1e-8,'v100 drift')
            rec=dict(**key,alpha=a,C4prime=s,C5=c5(a),C6=C[-1],drift=v,b4=b4,b5=b5,b6=b6,clock_term=float(bc),b_t=bt,b_h=bh,second_h=2*bh,curvature_h=2*bh/(1+v*v)**1.5,ratio=bh/v,scale=abs(v/bh),C6_check=err,
                     **{'A%d_S%d'%(k+2,4-k):w for k,w in enumerate(pieces)})
            summary.append(rec)
            old=mv[mv.root_id==j].sort_values('h')
            h=old.h.to_numpy();y=old.alpha_finite.to_numpy()
            for end in [.0008,.0016,.0032,.0064]:
                mask=(h>=end/4)&(h<=end)
                for deg in (3,4):
                    coef=np.polynomial.polynomial.polyfit(h[mask]/end,(y[mask]-a)/h[mask],deg)
                    fits.append(dict(**key,h_max=end,degree=deg,count=int(mask.sum()),v_fit=coef[0],b_fit=coef[1]/end,b_error=coef[1]/end-bh))
            for source,df in [('v100',old),('fresh',pd.DataFrame(new).query('root_id==@j'))]:
                for m in df.itertuples():
                    h=m.h;obs=m.alpha_finite;lin=a+v*h;quad=lin+bh*h*h
                    points.append(dict(**key,source=source,h=h,alpha_obs=obs,linear=lin,quadratic=quad,b_eff=(obs-lin)/h**2,linear_error=obs-lin,quad_error=obs-quad,without_C6_error=obs-quad+b6*h*h,t=getattr(m,'t',None),route_delta=getattr(m,'route_delta',None)))
            # Independent finite crossover. Compare the nonlinear displacement to the initial tangent.
            def balance(h,continuous=False):
                if continuous:
                    sm=Sample(model,h,base)
                    zz=isolate(lambda x:sm.reduced(x,row.C2,d['c3']))
                    must(len(zz)==len(rs),'crossover root count')
                    obs=zz[j-1]
                else:obs=old.loc[old.h==h,'alpha_finite'].iloc[0]
                return abs(obs-a-v*h)-abs(v*h)
            hs=old.h.to_numpy();hs=hs[hs>=.0005];val=np.array([balance(x) for x in hs])
            idx=np.where(val[1:]*val[:-1]<0)[0]
            from scipy.optimize import brentq
            for k in idx:
                actual=brentq(lambda x:balance(x,True),hs[k],hs[k+1],xtol=1e-11)
                cross.append(dict(**key,h_left=hs[k],h_right=hs[k+1],predicted=rec['scale'],observed=actual))
        for (ver,br),g in select(pairs,z).groupby(['version','branch']):
            ctrl.append(dict(Q=int(z.Q),z=int(z.z),delta=z.target_delta,version=ver,branch=br,n=len(g),reversals=g.reversal.sum(),sign_matches=g.both_signs_match.sum()))
    tables=dict(curvature=pd.DataFrame(summary),paths=pd.DataFrame(points),windows=pd.DataFrame(fits),channels=pd.DataFrame(ctrl))
    tables['crossings']=pd.DataFrame(cross)
    uni=[]
    s=tables['curvature'];p=tables['paths']
    for (Q,j),g in s.groupby(['Q','root_id']):
        must(len(g)==2,'pair size')
        for src,dst in [(g.iloc[0],g.iloc[1]),(g.iloc[1],g.iloc[0])]:
            u=p[(p.source=='fresh')&(p.Q==Q)&(p.z==dst.z)&(p.delta==dst.delta)&(p.root_id==j)&(p.h>=.0005)]
            def rms(y):return np.sqrt(np.mean(y*y))
            uni.append(dict(Q=Q,root_id=j,z_from=src.z,z_to=dst.z,delta_from=src.delta,delta_to=dst.delta,
                drift_pct=100*(dst.drift/src.drift-1),b_pct=100*(dst.b_h/src.b_h-1),bt_pct=100*(dst.b_t/src.b_t-1),
                n=len(u),own=rms(u.quad_error),shared_b=rms(u.linear_error-src.b_h*u.h**2),
                shared_v=rms(u.quad_error+(dst.drift-src.drift)*u.h),linear=rms(u.linear_error),no_C6=rms(u.without_C6_error)))
    tables['transfer']=pd.DataFrame(uni)
    must(len(s)==6 and len(p[p.source=='v100'])==270 and len(cross)==2,'frozen coverage')
    must(s.C6_check.max()<1e-3 and p.route_delta.max()<1e-7,'transport validation')
    must(tables['windows'].query('degree==4 and h_max==.0032').b_error.abs().max()<.002,'finite fit')
    must((tables['transfer'].own<tables['transfer'].linear).all(),'holdout')
    (out/'run_report.json').write_text(json.dumps(dict(python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,full=full,rows={k:len(t) for k,t in tables.items()},parent_manifest=sha(P/'output_sha256.txt')),indent=2))
    for name,data in tables.items():data.to_csv(out/(name+'.csv'),index=False)
    return tables
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--full',action='store_true');ap.add_argument('--out-dir',default='population_geometry_v101')
    args=ap.parse_args();out=Path(args.out_dir);out.mkdir(exist_ok=False)
    tables=audit(out,args.full)
    from board_v101 import export
    export(out,tables)
