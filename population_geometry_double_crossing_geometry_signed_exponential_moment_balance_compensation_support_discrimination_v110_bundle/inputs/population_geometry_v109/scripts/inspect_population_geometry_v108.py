#!/usr/bin/env python3
"""Shift the sampling origin at constant gain spacing. See README.md."""
from inspect_population_geometry_v107 import (I,ROOT,PAIRS,NAMES,X,Q,rms,sha,need,parent,data,test,DELTA,read)
import sys,platform,json,argparse
from pathlib import Path
from functools import lru_cache
from itertools import combinations
import numpy as np,pandas as pd,scipy
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline,PchipInterpolator
from analysis104 import roots
P=I/'population_geometry_v107'
CFG=ROOT/'design108.json'
D=json.loads(CFG.read_text(encoding='utf-8'))
PH=D['phases'];SRC=D['source'];K,J=map(PAIRS.index,SRC)
def load_parent():
    _,(_,s6)=data()
    mf=P/'output_sha256.txt'
    need(sha(mf)=='8c5852dbc8ef6fcc869cc53b5e58003d4f27f657ae8d7a2f7f15b88e4ce4e1c6','v107 hash')
    for line in mf.read_text().splitlines():
        h,k=line.split(maxsplit=1);need(sha(P/k)==h,k)
    b,s=read('solver',P).set_index('bank'),read('fresh',P)
    for k in NAMES:
        g=s[s.bank==k]
        need(np.array_equal(g.h,np.arange(64,2049)/64000.),'v107 grid')
        need(np.array_equal(g.iloc[::2].values,s6[s6.bank==k][g.columns].values),'v106 replay')
    return b,s

def generate(b,s,quick):
    from matrix_v104 import seed,release,finite,archived
    parent();init=seed();out=[];records=[]
    # Solve all four phases in one run to avoid a solver-version offset.
    ticks=np.arange(256,8192)
    grid=(np.array([1025,3072,4098,6147]) if quick else ticks)/256000.
    for k in NAMES:
        if k in 'BEF':
            with np.load(I/'population_geometry_v104'/('bank_'+k+'.npz'),allow_pickle=False) as t:
                mats=tuple(t[j] for j in ('A','G','H'))
        else:mats=archived(DELTA[k])
        m,j,c2,c3=release(mats,init);base=m.rates(0.)
        need(abs(j['alpha']-b.loc[k,'alpha'])<1e-10 and abs(j['v']-b.loc[k,'v'])<1e-8,'release '+k)
        old=s[s.bank==k].set_index('h');err=alt=0.;n=0
        for ix,h in enumerate(grid):
            if ix%200==0:print('V108 BANK',k,ix+1,'/',len(grid),flush=True)
            a,t,aa,tt=finite(m,h,base,c2,c3)
            out.append((k,DELTA[k],h,a,t,aa,tt));alt=max(alt,abs(a-aa),abs(t-tt))
            if h in old.index:
                err=max(err,max(abs(old.loc[h,['alpha','t','alpha_alt','t_alt']].values-[a,t,aa,tt])))
                n+=1
        need(n==(1 if quick else 1984) and max(err,alt)<1e-7,'endpoint replay '+k)
        records.append(dict(bank=k,delta=DELTA[k],alpha=j['alpha'],v=j['v'],shared=n,replay_max=err,route_max=alt,
                            min_gap=m.min_top_gap,min_excess=m.min_regular_excess,max_residual=m.max_residual))
    return pd.DataFrame(records).set_index('bank'),pd.DataFrame(out,columns='bank delta h alpha t alpha_alt t_alt'.split())
def sampling(b,s,rec,pts,quick):
    den=D['preflight_denominator' if quick else 'full_denominator']
    n=den*31//1000
    out=[]
    for p in PH:
        for k in NAMES:
            archived=quick
            src=s if archived else pts
            ref=b if archived else rec
            ticks=np.arange(den//1000,den//1000+n)*4+round(p*4)
            h=ticks/(den*4)
            g=src[src.bank==k].set_index('h').loc[h].reset_index()
            need(len(g)==n and np.allclose(np.diff(g.h),1/den,rtol=0,atol=1e-16),'unequal pitch')
            g['phase']=p
            for col in ['alpha','alpha_alt']:
                g['B' if col=='alpha' else 'B_alt']=(g[col]-ref.loc[k,'alpha']-ref.loc[k,'v']*g.h)/g.h**2
            out.append(g)
    return pd.concat(out,ignore_index=True)
def bank_curves(samples,route,p):
    angle=2*p if route=="coarse" else p
    group=samples[samples.phase==angle%1]
    out={}
    for k in NAMES:
        g=group[group.bank==k].sort_values('h')
        if route=='coarse':g=g.iloc[int(angle)::2]
        t,y=(g.t_alt,g.B_alt) if route=='alt' else (g.t,g.B)
        out[k]=(g.h.to_numpy(),t.to_numpy(),y.to_numpy())
    return out
def evaluator(banks,route):
    f=PchipInterpolator if route=='shape' else CubicSpline
    lo,hi=D['common_crossing_window']
    def build(l):
        g={}
        for k,(h,t,y) in banks.items():
            x=(1-l)*h+l*t
            need(x[0]<lo<hi<x[-1] and np.all(np.diff(x)>0),'clock support')
            g[k]=f(x,y,extrapolate=False)
        return g
    @lru_cache(None)
    def Y(l):
        g=build(l)
        return np.array([brentq(lambda z:g[i](z)-g[j](z),lo,hi,xtol=1e-16) for i,j in PAIRS])
    def check(l):
        g=build(l)
        for k,(i,j) in enumerate(PAIRS):
            r=roots(g[i],g[j],lo,hi)
            need(len(r)==1 and abs(r[0]-Y(l)[k])<1e-9 and abs(g[i](r[0],1)-g[j](r[0],1))>1e-6,'physical crossing')
    return Y,check
def solve(banks,route,quick,hybrid=False):
    Y,check=evaluator(banks,route)
    lo,hi=D['blend_window']
    x=np.linspace(lo,hi,9 if quick else (24 if hybrid else 93))
    y=np.array([Q@Y(l) for l in x])
    for l in np.linspace(lo,hi,1 if hybrid else (3 if quick else 9)):check(l)
    need(np.all(np.diff(y,axis=0)*np.sign(y[-1])>0),'sampled monotonicity')
    def one(i):
        j=np.flatnonzero(y[:-1,i]*y[1:,i]<0)
        need(len(j)==1,'blend root '+PAIRS[i])
        return brentq(lambda l:Q[i]@Y(l),x[j[0]],x[j[0]+1],xtol=1e-12)
    z=np.array([one(i) for i in range(15)])
    return Y,z
def slopes(Y,z,h=1e-4):
    return np.array([Q[i]@(Y(l+h)-Y(l-h))/(2*h) for i,l in enumerate(z)])
def sign_type(c,d):
    return 'reinforce' if c*d>0 else ('oppose' if c*d<0 else 'zero')
def read_reference(quick,route):
    if quick:
        table=read('pair_zeros',I)
        return table[table.route==route].set_index('pair').loc[PAIRS,'zero'].values
    table=read('transfer',P)
    return table[table.route==route].set_index('pair').loc[PAIRS,'new'].values
def analyse(samples,quick):
    out={k:[] for k in ['summary','ranking','banks','balance','network','hybrids','phase_roots']}
    for route in D['routes']:
        print('V108 ROUTE',route,flush=True)
        curves={p:bank_curves(samples,route,p) for p in PH}
        grids={p:solve(curves[p],route,quick) for p in PH}
        r=read_reference(quick,route)
        if not quick:
            replay=max(abs(grids[0][1]-r))
            print('V108 PHASE ZERO REPLAY',route,replay,flush=True)
            need(replay<1e-4,'v107 branch identity')
        for p,(Y,z) in grids.items():
            s=slopes(Y,z);need(np.min(abs(s))>1e-10,'slope')
            for i,k in enumerate(PAIRS):
                out['phase_roots'].append(dict(route=route,phase=p,pair=k,zero=z[i],slope=s[i],position=int(1+sum(z<z[i])),parent_offset=z[i]-r[i]))
        for p,q in combinations(PH,2):
            key=dict(route=route,start=p,end=q)
            Y,z=grids[p];V,w=grids[q];delta=w-z;norm=rms(delta)
            s=slopes(Y,z)
            need(norm>0,'unresolved contrast')
            dy=np.stack([V(l)-Y(l) for l in z])
            T=-Q*dy/s[:,None];total=T.sum(1)
            need(max(abs(total+np.einsum('ij,ij->i',Q,dy)/s))<1e-14,'ledger')
            ranking=sorted((rms(delta-T[:,i]-T[:,j])/norm,PAIRS[i],PAIRS[j]) for i,j in combinations(range(15),2))
            for pos,(loss,u,v) in enumerate(ranking,1):
                out['ranking'].append(dict(**key,first=u,second=v,position=pos,relative_rmse=loss))
                if [u,v]==SRC:rr=pos;rel=loss
            star=[]
            for k in NAMES:
                mask=np.array([k in edge for edge in PAIRS])
                pred=T[:,mask].sum(1)
                star.append((rms(delta-pred)/norm,k,rms(delta-total+pred)/norm,np.sum(dy[:,mask]**2)/np.sum(dy**2)))
            for pos,(loss,k,omit,raw) in enumerate(sorted(star),1):
                out['banks'].append(dict(**key,bank=k,position=pos,relative_rmse=loss,without_rmse=omit,raw_share=raw))
                if k=='D':dr=pos;dl=loss
            hits=0;types={}
            for i,k in enumerate(PAIRS):
                c,d=T[i,[K,J]];t=sign_type(c,d)
                if k in D['expected']:
                    hits+=int(t==D['expected'][k]);types[k]=t
                out['balance'].append(dict(**key,pair=k,shift=delta[i],CD=c,DF=d,remainder=total[i]-c-d,estimate=total[i],
                    relation=t,cancellation=(1-abs(c+d)/(abs(c)+abs(d))) if abs(c)+abs(d)>0 else 0.,
                    cd_dx=dy[i,K],df_dx=dy[i,J]))
                for j,u in enumerate(PAIRS):
                    out['network'].append(dict(**key,pair=k,source=u,dx=dy[i,j],contribution=T[i,j]))
            out['summary'].append(dict(**key,shift_rms=norm,full_rmse=rms(total-delta),relative_rmse=rel,cd_df_rank=rr,
                winner='+'.join(ranking[0][1:]),D_rank=dr,D_relative=dl,bank_winner=min(star)[1],sign_hits=hits,
                order_changes=int(sum(z.argsort().argsort()!=w.argsort().argsort())),**types))
            if [p,q]==D['main_contrast']:
                for k in NAMES:
                    print('V108 SELECTIVE',route,k,flush=True)
                    alone={j:(curves[q] if j==k else curves[p])[j] for j in NAMES}
                    rest={j:(curves[p] if j==k else curves[q])[j] for j in NAMES}
                    a=solve(alone,route,quick,True)[1]-z
                    b=solve(rest,route,quick,True)[1]-z
                    mix=delta-a-b
                    for i,u in enumerate(PAIRS):
                        out['hybrids'].append(dict(route=route,bank=k,pair=u,alone=a[i],rest=b[i],joint=delta[i],
                            interaction=mix[i],allocation=a[i]+mix[i]/2))
    df={k:pd.DataFrame(v) for k,v in out.items()}
    solo=[]
    for (r,k),g in df['hybrids'].groupby(['route','bank'],sort=False):
        a,b,j=g.alone.values,g.rest.values,g.joint.values
        solo.append(dict(route=r,bank=k,alone_rms=rms(a),rest_rms=rms(b),joint_rms=rms(j),interaction_rms=rms(j-a-b),
                         alignment=float(a@b/(np.linalg.norm(a)*np.linalg.norm(b))),relative_rmse=rms(j-a)/rms(j),allocation_rms=rms((a+j-b)/2)))
    df['selective']=pd.DataFrame(solo)
    return df

def checks(df):
    need(len(df['summary'])==24 and len(df['ranking'])==2520 and len(df['network'])==5400,'design size')
    for key,g in df['balance'].groupby(['route','start','end']):
        need(len(g)==15 and max(abs(g.CD+g.DF+g.remainder-g.estimate))<1e-14,'balance closure')
        for row in g.itertuples():
            if row.pair in ('AF','BF','DE'):
                # AF/BF project disjoint and adjacent terms, DE two adjacent terms.
                expected=sign_type(row.cd_dx*(-1 if row.pair!='DE' else 1),row.df_dx)
                need(row.relation==expected,'projector sign relation')
    for name,g in df.items():
        need(np.isfinite(g.select_dtypes('number').values).all(),name+' nonfinite')
def main():
    arg=argparse.ArgumentParser(description=__doc__);arg.add_argument('--preflight',action='store_true');arg.add_argument('--out-dir',type=Path)
    a=arg.parse_args();q=a.preflight
    o=a.out_dir or Path('population_geometry_v108'+('_preflight' if q else ''))
    need(__debug__ and np.finfo(np.longdouble).eps<1e-17,'enable assertions and extended long double')
    o.mkdir(exist_ok=False,parents=True)
    test();b,s=load_parent()
    digest=sha(CFG);print('V108 FIXED DESIGN',digest,flush=True)
    rec,pts=generate(b,s,q)
    g=sampling(b,s,rec,pts,q)
    out=analyse(g,q)
    need(sha(CFG)==digest,'design changed')
    out.update(solver=rec.reset_index(),fresh=pts)
    checks(out)
    for k,d in out.items():d.to_csv(o/(k+'.csv'),index=False)
    print(out['summary'].to_string(index=False,float_format=lambda x:f'{x:.7g}'))
    print(out['selective'].to_string(index=False,float_format=lambda x:f'{x:.7g}'))
    from report108 import export
    export(o,out,dict(preflight=q,python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,
                 design_sha256=digest,parent_sha256=sha(P/'output_sha256.txt'),fresh=len(pts),knots_per_phase=len(g)//24,
                 gain_step=1/D['preflight_denominator' if q else 'full_denominator']))
    print('V108 COMPLETE',o,flush=True)
if __name__=='__main__':main()
