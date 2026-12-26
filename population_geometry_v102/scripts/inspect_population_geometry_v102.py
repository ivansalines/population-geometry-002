from pathlib import Path
import sys,argparse,platform,json,hashlib
from types import SimpleNamespace
R=Path(__file__).resolve().parents[1]; I=R/'inputs'
sys.path.insert(0,str(R/'parent/scripts'))
import numpy as np,pandas as pd,scipy
from scipy.optimize import brentq
from inspect_population_geometry_v100 import prepare,v85,v86,v94,Endpoints,Sample,isolate
from seventh import solve_branch,clock,area_route,direct_route,weighted_jets,roots,must,guard_test
def extended(last):
    for delta in [.018,.036]:
        def data(n):
            x=pd.read_csv(I/(n+'_matrices.csv'))
            return x[x.target_delta==delta]
        b=data('bank');A=np.zeros((6,24))
        A[b.output_channel.to_numpy(int),((b.source_center.to_numpy(int)-2)//2)*6+b.input_channel.to_numpy(int)]=b.coefficient
        u=v86.unit(A[1])
        def mat(g):
            F,_,err=v85.factor(g);must(err<1e-9,'factor')
            return F.T@F
        G,H=map(mat,v85.unpack(data('gram')))
        seed,e=last
        for it in range(14):
            s,d,_=v94.solve(G,H,u,e,seed)
            if abs(d['etap'])<1e-10:break
            de=-d['etap']/d['etapp']
            seed=s['x']+de*d['xp'];e+=de
        must(abs(d['etap'])<1e-8 and e>0 and d["etapp"]< -1e-5,'turning point')
        print('EXTENDED',delta,e,d['etapp'])
        last=s['x'],e
        yield (1269,14,delta),s,e
def jobs():
    for _,z,_,_,_,s,_,_ in prepare(SimpleNamespace(self_test=False,parent_v84=None,parent_v99=None))[1]:
        if z.Q==1269 and z.target_delta==.009:last=s['x'],z.error
        yield (int(z.Q),int(z.z),float(z.target_delta)),s,float(z.error)
    yield from extended(last)
def coeff(model):
    r,q=[solve_branch(model,k)[0] for k in (False,True)]
    C=area_route(r,q)[2];d=clock(r,q,C)
    p,w=d['c4'],d['c5']
    def reparam(a):
        rr,qq,iv=weighted_jets(r,q,a)
        val=area_route(rr,qq)[2];alt=direct_route(rr,qq)
        err=max(abs(val-alt)/np.maximum(1,abs(val)))
        must(err<1e-7,'transport error')
        return val,iv,err
    xs=np.linspace(0,1,5)
    poly=np.polynomial.Polynomial.fit(xs,[reparam(x)[0][4] for x in xs],4)
    for j,(a,kind) in enumerate(roots(p)[1],1):
        must(kind=='simple','root classification')
        val,iv,err=reparam(a);C6,C7=val[4:];s=p.deriv()(a)
        must(abs(poly(a)-C6)<1e-6,'quartic C6 interpolation')
        v=-w(a)/s;b4=-p.deriv(2)(a)*v*v/(2*s);b5=-w.deriv()(a)*v/s;b6=-C6/s
        bt=b4+b5+b6
        k=-iv[2];l=2*k*k-iv[3];kp=d['G'].deriv()(a)/2
        bh=bt+k*v
        mix4=-p.deriv(2)(a)*v*bt/s
        mix5=-(w.deriv()(a)*bt+w.deriv(2)(a)*v*v/2)/s
        mix6=-poly.deriv()(a)*v/s;mix7=-C7/s
        ct=mix4+mix5+mix6+mix7
        corr=2*k*bt+v*(l+kp*v)
        yield dict(root=j,alpha=a,v=v,C6=C6,C7=C7,b4=b4,b5=b5,b6=b6,clock2=k*v,bt=bt,bh=bh,mix4=mix4,mix5=mix5,mix6=mix6,mix7=mix7,clock3=corr,ct=ct,ch=ct+corr,route_error=err),C[0],d['c3']

from scipy.interpolate import CubicSpline
from itertools import combinations
def run(out,full):
    guard_test()
    old=pd.read_csv(I/'population_geometry_v101/curvature.csv')
    step=.00025 if full else .0005
    jets=[];paths=[];banks=[];curves={};pairs=[];events=[]
    for (Q,z,delta),s,e in jobs():
        print('V102 BANK',Q,z,delta,flush=True)
        model=Endpoints(s,e);base=model.rates(0.)
        rows=list(coeff(model));n=len(rows)
        meta=dict(Q=Q,z=z,delta=delta)
        must(n==(1 if Q==216 else 2),'root count')
        end=.020 if Q==216 else .032
        grid=np.arange(1,round(end/step)+1)*step
        grid=grid[grid>=.0005]
        obs=[];control=[]
        for h in grid:
            sm=Sample(model,float(h),base)
            for arr,mode,order in [(obs,'chord',10),(control,'direct',6)]:
                def f(a):
                    y,t,*_=sm.eval(a,C2,c3,n=order,mode=mode)
                    return y/t**4
                C2,c3=rows[0][1:]
                xs=isolate(f)
                must(len(xs)==n and min(abs((f(x+1e-6)-f(x-1e-6))/2e-6) for x in xs)>1,'lost root')
                arr.append(xs)
        banks.append(dict(**meta,radius=e,eta=float(model.eta),min_gap=model.min_top_gap,min_excess=model.min_regular_excess,max_residual=model.max_residual,route_shift=float(np.max(np.abs(np.array(obs)-control)))))
        for j,(d,C2,c3) in enumerate(rows):
            d={k:float(v) for k,v in d.items()};d['root']=j+1
            key=dict(**meta,root=j+1)
            prev=old.query('Q==@Q and z==@z and delta==@delta and root_id==@j+1')
            if delta<=.009:
                must(len(prev)==1 and max(abs(prev.iloc[0][l]-d[k]) for l,k in [('alpha','alpha'),('drift','v'),('b_h','bh'),('C6','C6')])<1e-5,'v101 replay')
            a,v,b,c=[d[k] for k in ['alpha','v','bh','ch']]
            data={}
            for route,mat in [('main',obs),('check',control)]:
                y=np.array(mat)[:,j]
                be=(y-a-v*grid)/grid**2
                data[route]=dict(h=grid,position=y,beff=be)
                for stride in [1,2]:
                    # Five point central derivatives. Only report interior stencils.
                    k=stride;t=step*k
                    ss=slice(2*k,-2*k)
                    p,m=np.roll(y,-k),np.roll(y,k)
                    pp,mm=np.roll(y,-2*k),np.roll(y,2*k)
                    u=(-pp+8*p-8*m+mm)/(12*t)
                    w=(-pp+16*p-30*y+16*m-mm)/(12*t*t)
                    for name,values in [('half_second',w/2),('kappa',w/(1+u*u)**1.5)]:
                        dst=np.full_like(y,np.nan);dst[ss]=values[ss]
                        data[route][name+('_wide' if k==2 else '')]=dst
            arr=data['main'];mask=(grid>=.001)&(grid<=.006)
            fit=np.polynomial.polynomial.polyfit(grid[mask]/.006,arr['beff'][mask],4)
            cfit=fit[1]/.006
            err=arr['beff']-b-c*grid
            rm=lambda y:np.sqrt(np.mean((grid[mask]**2*y[mask])**2))
            jets.append(dict(**meta,**d,c_fit=cfit,c_diff=cfit-c,quadratic_rmse=rm(err+c*grid),cubic_rmse=rm(err),omit_C7_rmse=rm(err+d['mix7']*grid)))
            for i,h in enumerate(grid):
                paths.append(dict(**key,**{k:y[i] for k,y in arr.items()},alpha_check=data['check']['position'][i],beff_cubic=b+c*h))
            curves[(Q,z,delta,j+1)]=(data,d)
    for left,right in combinations(curves,2):
        Q,z,dl,j=left;qr,zr,dr,jr=right
        if Q!=qr or j!=jr:continue
        L,l=curves[left];H,r=curves[right]
        tag=dict(Q=Q,root=j,z1=z,z2=zr,d1=dl,d2=dr)
        h=L['main']['h']
        for field in ['position','beff','half_second','kappa']:
            def diff(route,ext=''):
                f=field+ext
                return H[route][f]-L[route][f]
            y=diff('main');alt=diff('check')
            wide=diff('main','_wide') if field in ('half_second','kappa') else alt
            keep=np.isfinite(wide)&(h>=.003 if field in ('half_second','kappa') else h>=.001)
            x=h[keep];y=y[keep];alt=alt[keep];wide=wide[keep]
            def zeros(y):
                f=CubicSpline(x,y)
                return [brentq(f,x[i],x[i+1],xtol=1e-13) for i in np.where(y[:-1]*y[1:]<0)[0]]
            zz= zeros(y);aux=zeros(alt);ww=zeros(wide)
            pred=-(r['bh']-l['bh'])/(r['ch']-l['ch']) if field=='beff' and r['ch']!=l['ch'] else None
            pairs.append(dict(**tag,metric=field,start=x[0],end=x[-1],left_diff=y[0],right_diff=y[-1],min_abs=min(abs(y)),brackets=len(zz),alt_count=len(aux),wide_count=len(ww),cubic_prediction=pred))
            for t in zz:
                i=x.searchsorted(t)
                gap=CubicSpline(h,H['main']['position']-L['main']['position'])(t)
                shifts=[min([abs(q-t) for q in a],default=np.nan) for a in (aux,ww)]
                events.append(dict(**tag,metric=field,lo=x[i-1],hi=x[i],h=t,alpha_gap=float(gap),route_shift=shifts[0],wide_shift=shifts[1],stable=bool(np.all(np.array(shifts)<step/2) and len(zz)==len(aux)==len(ww))))
    from near import near
    early=near(curves)
    tables=dict(early=early,jets=jets,paths=paths,banks=banks,comparisons=pairs,crossings=events)
    for name,records in tables.items():pd.DataFrame(records).to_csv(out/(name+'.csv'),index=False)
    must(len(jets)==10 and len(pairs)==52 and max(x['route_shift'] for x in banks)<1e-6,'coverage')
    (out/'run_report.json').write_text(json.dumps(dict(full=full,step=step,python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,rows={k:len(v) for k,v in tables.items()}),indent=2))
    print('V102 MATRIX PASS',len(jets),'roots',len(events),'candidate crossings',flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--full',action='store_true');ap.add_argument('--out-dir',type=Path,default=Path('population_geometry_v102'))
    a=ap.parse_args();a.out_dir.mkdir(exist_ok=False)
    run(a.out_dir,a.full)
    from board import export
    export(a.out_dir)
