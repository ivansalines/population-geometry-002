#!/usr/bin/env python3
"""Robin reflection, frozen odd operator and re-equilibrated response. Numerical diagnostic only."""
import argparse, hashlib, io, json, platform, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.sparse import eye
from scipy.sparse.linalg import splu
import inspect_population_geometry_v57 as v57
import inspect_population_geometry_v58 as v58
import inspect_population_geometry_v59 as v59
ld=np.longdouble
ROOT=Path(__file__).resolve().parents[1]
CLASS='FINITE_DOMAIN_CONTINUOUS_ROBIN_AND_EQUILIBRIUM_RESPONSE_DIAGNOSTIC_ONLY'
MAN59='f98750109178fc4ec90e699b5207d439bd0e2e4c0a6250b0032fd0f65f14b346'
CASES=['base','add50_N','extend10','axial2']
REFLECTIONS=[-1,-.75,-.5,-.25,-.1,-.025,-.001,-.0005,0,.0005,.001,.025,.1,.25,.5,.75,1]

def sha(x):return hashlib.sha256(x).hexdigest()
def authenticate59(path):
    p=Path(path);z=zipfile.ZipFile(p) if p.is_file() else None
    def read(n):return z.read('population_geometry_v59/'+n) if z else (p/n).read_bytes()
    try:
        m=read('output_sha256.txt');assert sha(m)==MAN59,'Unexpected v59 manifest'
        for l in m.decode().splitlines():
            h,n=l.split('  ',1);assert sha(read(n))==h,n
        print('V60 V59 AUTHENTICATED',len(m.decode().splitlines()),flush=True)
    finally:
        if z:z.close()

def ghost(k,h,r):
    u=ld(k)*ld(h)/2;r=ld(r)
    return (np.exp(-u)+r*np.exp(u))/(np.exp(u)+r*np.exp(-u))
def reflect(k,h,g):
    u=ld(k)*ld(h)/2;g=ld(g)
    return (g*np.exp(u)-np.exp(-u))/(np.exp(u)-g*np.exp(-u))

class Robin(v57.Grid):
    def __init__(self,R,z,dr,dz,q,g):
        self.ghost=ld(g);super().__init__(R,z,dr,dz,q,'N')
    def axmat(self,par):
        a=super().axmat(par);a[-1,-1]=float((self.ghost-2)/ld(self.dz)**2);return a
    def lap(self,r,par='even'):
        a=super().lap(r,par);a[:,-1]+=(self.ghost-1)*r[:,-1]/ld(self.dz)**2;return a

def make(g,c):return Robin(g.R,g.z,g.dr,g.dz,g.q,c)
def op(g,r,lam,x):return g.lap(x,'odd')+(lam-1-16/g.R.astype(ld)[:,None]**2+2*r-ld(1.5)*r*r)*x

def odd(g,r,lam,x):
    """Shifted mixed precision defect correction, seeded with authenticated odd mode."""
    def evaluate(x):
        x=g.normalize(x);j=op(g,r,lam,x);e=g.ip(x,j);res=j-e*x;return x,e,res,g.norm(res)
    x,e,res,n=evaluate(x);shift=float(e)+.001
    lu=splu(g.matrix(r,lam,'odd')-shift*eye(g.N,format='csc'))
    for _ in range(7):
        xx,ee,rr,nn=evaluate(x-g.unpack(lu.solve(g.pack(res))).astype(ld))
        if nn>=n:break
        x,e,res,n=xx,ee,rr,nn
    del lu
    return x,e,n

def split(g0,r0,l0,x0,e0,n0,g,r,l,x,e,n):
    if g.ip(x0,x)<0:x=-x
    ov=g.ip(x0,x);assert ov>.95,'Odd branch overlap below 0.95'
    b=(g.ghost-g0.ghost)*np.sum(x0[:,-1]*x[:,-1]*g.wl[:,-1]**2,dtype=ld)/(ld(g.dz)**2*ov)
    m=l-l0;p=g.ip(x0,(r-r0)*(2-ld(1.5)*(r+r0))*x)/ov
    d=e-e0;err=abs(d-b-m-p);bound=(ld(n)+ld(n0))/ov
    assert err<=bound+ld(2e-18),(err,bound)
    return dict(cross_direct=float(b),cross_multiplier=float(m),cross_potential=float(p),cross_response=float(m+p),cross_error=float(err),cross_bound=float(bound),overlap=float(ov))

def tail(g,r,lam):
    mu,V,k=v58.vacuum(g,lam);d=g.z[-1]+g.dz/2-g.z
    radial=np.sqrt(4*np.pi*g.R*g.dr/g.q);p=V.T@(radial[:,None]*np.asarray(r,float));rs=[float(reflect(kk,g.dz,g.ghost)) for kk in k]
    use=(d>=1)&(d<=5)&(p[0]>0);v=np.exp(k[0]*d[use])+rs[0]*np.exp(-k[0]*d[use]);lv=np.log(p[0,use]/v);A=np.exp(np.mean(lv))
    result=dict(kappa_actual=float(k[0]),reflection_actual=rs[0],reflection_channel1=rs[1],reflection_channel2=rs[2],reflection_channel3=rs[3],tail_amplitude=float(A),tail_log_rms=float(np.std(lv)))
    for i in range(1,4):
        basis=np.exp(k[i]*d[use])+rs[i]*np.exp(-k[i]*d[use]);ai=float(np.dot(basis,p[i,use])/np.dot(basis,basis))
        result[f'channel{i}_amplitude']=ai;result[f'channel{i}_kappa']=float(k[i]);result[f'channel{i}_reflected_square_proxy']=rs[i]*ai*ai
    return result

def selftest():
    h=.1;k=.53
    for s in REFLECTIONS:
        c=ghost(k,h,s);assert abs(reflect(k,h,c)-s)<1e-15
    assert abs(ghost(k,h,1)-1)<1e-15 and abs(ghost(k,h,-1)+1)<1e-15
    R=np.linspace(.2,6,12);z=(np.arange(20)+.5)*.2;g=Robin(R,z,R[1]-R[0],.2,216,ghost(k,.2,0));rng=np.random.default_rng(60);r=rng.normal(size=g.shape).astype(ld)
    for par in ['even','odd']:
        assert np.linalg.norm(g.pack(g.lap(r,par))-g.L[par]@g.pack(r))<1e-10
    g1=make(g,1);x=g.normalize(r);y=g.normalize(r+.001*rng.normal(size=r.shape));l=ld(.8);e=g.ip(x,op(g,r,l,x));e1=g.ip(y,op(g1,r,l,y));split(g,r,l,x,e,g.norm(op(g,r,l,x)-e*x),g1,r,l,y,e1,g.norm(op(g1,r,l,y)-e1*y))
    print('V60 SELF TEST PASS: Robin reflection inversion, weighted stencil, cross-Green',flush=True)

def scan(parent,table,q,case,targets,tol,maxit,out,save):
    row=table[(table.Q==q)&(table.case==case)].iloc[0];rn,xn,R,z=parent.state(row);base=v57.grids(q,case);assert rn.shape==base.shape and np.allclose(R,base.R) and np.allclose(z,base.z)
    k=float(row.kappa_discrete);g0=make(base,ghost(k,base.dz,0));r0,hist,status=v57.relax(g0,rn,tol,maxit)
    histrows=[dict(Q=q,case=case,reflection_target=0,**v) for v in hist];assert status=='TARGET_REACHED',(q,case,'matched',status)
    F0,l0=g0.force_raw(r0);x0,e0,n0=odd(g0,r0,l0,xn);t0=tail(g0,r0,l0);A0=t0['tail_amplitude'];rows=[]
    for target in targets:
        g=make(base,ghost(k,base.dz,target))
        if target==0:r,x,e,n,F,l,xf,ef,nf=r0,x0,e0,n0,F0,l0,x0,e0,n0
        else:
            r,hist,status=v57.relax(g,r0,tol,maxit);histrows.extend(dict(Q=q,case=case,reflection_target=target,**v) for v in hist)
            if status!='TARGET_REACHED':raise RuntimeError((q,case,target,status))
            F,l=g.force_raw(r);x,e,n=odd(g,r,l,x0);xf,ef,nf=odd(g,r0,l0,x0)
        tt=tail(g,r,l);s=split(g0,r0,l0,x0,e0,n0,g,r,l,x,e,n);d=float(e-e0);f=float(ef-e0);a=float(e-ef)
        zrow=dict(Q=q,case=case,L=float(g.z[-1]+g.dz/2),dz=g.dz,reflection_target=target,ghost=float(g.ghost),beta=float(2*(1-g.ghost)/(ld(g.dz)*(1+g.ghost))) if g.ghost>-1+ld(1e-16) else np.nan,kappa_reference=k,matched_amplitude=A0,matched_lambda=float(e0),matched_residual=n0,force=g.norm(F),charge_error=float(abs(g.ip(r,r)-1)),multiplier=float(l),lambda_equilibrated=float(e),res_equilibrated=n,lambda_frozen=float(ef),res_frozen=nf,total_shift=d,frozen_shift=f,equilibrium_shift=a,shift_residual_indicator=n+n0,frozen_residual_indicator=nf+n0,response_residual_indicator=n+nf,total_resolved=abs(d)>10*(n+n0),frozen_resolved=abs(f)>10*(nf+n0),response_resolved=abs(a)>10*(n+nf),field_distance=g.norm(r-r0),mode_overlap_frozen=float(abs(g.ip(x0,xf))),**tt,**s)
        rows.append(zrow);print(f'Q{q} {case} r={target:+.6f} lambda={e:.7e} frozen_shift={f:.4e} response={a:.4e} residual={n:.2e} F={g.norm(F):.2e}',flush=True)
        if save and target in [-1,0,1]:
            dpath=out/'checkpoints'/f'Q{q}_{case}_{target:+g}.npz';dpath.parent.mkdir(exist_ok=True);np.savez_compressed(dpath,rho=r,odd_mode=x,frozen_mode=xf,R=g.R,z=g.z,ghost=g.ghost)
    return rows,histrows

def pairs(df):
    rows=[]
    for (q,c),d in df.groupby(['Q','case']):
        zero=d[d.reflection_target==0].iloc[0]
        for s in sorted(d.reflection_target[d.reflection_target>0]):
            p=d[d.reflection_target==s].iloc[0];m=d[d.reflection_target==-s]
            if m.empty:continue
            m=m.iloc[0];A2=(p.tail_amplitude**2+m.tail_amplitude**2)/2;even=(p.lambda_equilibrated+m.lambda_equilibrated)/2-zero.lambda_equilibrated;bound=(p.res_equilibrated+m.res_equilibrated)/2+zero.res_equilibrated
            rows.append(dict(Q=q,case=c,L=p.L,reflection_abs=s,odd_total=(p.total_shift-m.total_shift)/2,odd_frozen=(p.frozen_shift-m.frozen_shift)/2,odd_response=(p.equilibrium_shift-m.equilibrium_shift)/2,even_total=even,even_residual_indicator=bound,even_resolved=abs(even)>10*bound,odd_normalized=(p.total_shift-m.total_shift)/(2*s*A2),matched_lambda=zero.lambda_equilibrated,matched_residual=zero.res_equilibrated))
    return pd.DataFrame(rows)

def roots(df):
    rows=[]
    for (q,c),d in df.groupby(['Q','case']):
        d=d.sort_values('reflection_target');z=d[d.reflection_target==0].iloc[0];ok=d[abs(d.lambda_equilibrated)>10*d.res_equilibrated];brackets=[]
        for (_,a),(_,b) in zip(list(ok.iterrows())[:-1],list(ok.iterrows())[1:]):
            if a.lambda_equilibrated*b.lambda_equilibrated<0:
                x=a.reflection_target-a.lambda_equilibrated*(b.reflection_target-a.reflection_target)/(b.lambda_equilibrated-a.lambda_equilibrated)
                brackets.append((a,b,x))
        if not brackets:
            rows.append(dict(Q=q,case=c,L=z.L,matched_lambda=z.lambda_equilibrated,matched_residual=z.res_equilibrated,matched_sign_resolved=abs(z.lambda_equilibrated)>10*z.res_equilibrated,matched_lambda_over_A2=z.lambda_equilibrated/z.tail_amplitude**2,bracket_count=0,bracket_left=np.nan,bracket_right=np.nan,lambda_left=np.nan,lambda_right=np.nan,root_linear_estimate=np.nan))
        else:
            for a,b,x in brackets:rows.append(dict(Q=q,case=c,L=z.L,matched_lambda=z.lambda_equilibrated,matched_residual=z.res_equilibrated,matched_sign_resolved=abs(z.lambda_equilibrated)>10*z.res_equilibrated,matched_lambda_over_A2=z.lambda_equilibrated/z.tail_amplitude**2,bracket_count=len(brackets),bracket_left=a.reflection_target,bracket_right=b.reflection_target,lambda_left=a.lambda_equilibrated,lambda_right=b.lambda_equilibrated,root_linear_estimate=x))
    return pd.DataFrame(rows)

def endpoints(df,table):
    rows=[];names={'base':'dirichlet','add50_N':'add50_D','extend10':'extend10_dirichlet'}
    for _,v in df[df.reflection_target.abs()==1].iterrows():
        c=v['case'] if v.reflection_target==1 else names.get(v['case']);d=table[(table.Q==v.Q)&(table.case==c)]
        if d.empty:continue
        a=d.iloc[0];rows.append(dict(Q=v.Q,case=v['case'],reflection_target=v.reflection_target,parent_case=c,parent_lambda=a.rayleigh,new_lambda=v.lambda_equilibrated,absolute_difference=abs(a.rayleigh-v.lambda_equilibrated),residual_sum=a.residual+v.res_equilibrated))
    return pd.DataFrame(rows)

def records(df):return df.astype(object).where(pd.notna(df),None).to_dict(orient='records')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent',default='population_geometry_v58');p.add_argument('--parent-v59',default='population_geometry_v59');p.add_argument('--out-dir',default='population_geometry_v60');p.add_argument('--q',type=int,nargs='+',choices=[216,1269],default=[1269,216]);p.add_argument('--cases',nargs='+',choices=CASES,default=CASES);p.add_argument('--reflection',type=float,nargs='+',default=REFLECTIONS);p.add_argument('--tol',type=float,default=2e-16);p.add_argument('--max-newton',type=int,default=15);p.add_argument('--save-checkpoints',action='store_true');p.add_argument('--self-test',action='store_true');a=p.parse_args();selftest()
    if a.self_test:return
    assert np.finfo(ld).nmant>np.finfo(float).nmant,'Extended precision unavailable';assert all(-1<=s<=1 for s in a.reflection);targets=sorted(set(a.reflection+[0.]));out=Path(a.out_dir);assert not out.exists() or not any(out.iterdir()),'Use fresh output directory';out.mkdir(parents=True,exist_ok=True)
    parent=v59.Parent(a.parent);parent.authenticate();authenticate59(a.parent_v59);table=pd.read_csv(io.BytesIO(parent.read('case_comparison.csv')));allrows=[];allhist=[]
    for q in a.q:
        for case in a.cases:
            rows,hist=scan(parent,table,q,case,targets,a.tol,a.max_newton,out,a.save_checkpoints);allrows.extend(rows);allhist.extend(hist);pd.DataFrame(allrows).to_csv(out/'robin_scan.csv',index=False);pd.DataFrame(allhist).to_csv(out/'relaxation.csv',index=False)
    df=pd.DataFrame(allrows);pair=pairs(df);pair.to_csv(out/'reflection_pairs.csv',index=False);root=roots(df);root.to_csv(out/'neutrality_brackets.csv',index=False);end=endpoints(df,table);end.to_csv(out/'endpoint_replay.csv',index=False)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    fig,axes=plt.subplots(len(a.q),2,figsize=(11,4*len(a.q)),squeeze=False,layout='constrained')
    for i,q in enumerate(a.q):
        for c,d in df[df.Q==q].groupby('case'):
            d=d.sort_values('reflection_target');A2=d.matched_amplitude**2
            axes[i,0].plot(d.reflection_target,d.total_shift/A2,'o-',label=c);axes[i,1].plot(d.reflection_target,d.frozen_shift/A2,'o-',label=c+' frozen');axes[i,1].plot(d.reflection_target,d.equilibrium_shift/A2,'x--',label=c+' response')
        for j in range(2):axes[i,j].set(xlabel='Target fundamental reflection',ylabel='Shift / matched tail amplitude squared',title=f'Q{q}: '+('total' if j==0 else 'frozen / equilibrium'));axes[i,j].grid(alpha=.3);axes[i,j].legend(fontsize=7)
    fig.savefig(out/'robin_response.png',dpi=150);plt.close(fig)
    limits=['Finite radial domain, finite axial grid, fixed Robin ghost coefficient per branch; actual reflection is recomputed using each equilibrium multiplier.','Frozen operator holds field and multiplier fixed; cross-Green components and sequential frozen shifts are different decompositions.','Seeded odd defect correction is local, not global spectral certification. Residual indicators do not bound equilibrium error or prove continuum neutrality.','Matched fundamental channel does not match higher radial channels.','Default run does not store new arrays; optional endpoint checkpoints remain on server.']
    report=dict(classification=CLASS,arguments=vars(a),parent_v58=v59.PARENT,parent_v59=MAN59,rows=len(df),pair_rows=len(pair),max_cross_error=float(df.cross_error.max()),max_force=float(df.force.max()),environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,longdouble_mantissa=int(np.finfo(ld).nmant)),limitations=limits)
    (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'scientific_summary.json').write_text(json.dumps(dict(report,scan=records(df),pairs=records(pair),neutrality_brackets=records(root),endpoint_replay=records(end)),indent=2)+'\n');(out/'SCIENTIFIC_REPORT.md').write_text('# V60 results\n\n'+df[['Q','case','reflection_target','reflection_actual','lambda_equilibrated','res_equilibrated','frozen_shift','equilibrium_shift','cross_error']].to_string(index=False)+'\n\n## Neutrality brackets (linear estimates, not certified roots)\n'+root.to_string(index=False)+'\n\n## Endpoint replay\n'+end.to_string(index=False)+'\n\n## Limitations\n'+'\n'.join('- '+x for x in limits)+'\n');(out/'csv_dictionary.json').write_bytes((ROOT/'csv_dictionary.json').read_bytes());(out/'output_sha256.txt').write_text(''.join(f'{sha(f.read_bytes())}  {f.relative_to(out)}\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='output_sha256.txt'));print('V60 COMPLETE',CLASS,flush=True)
if __name__=='__main__':main()
