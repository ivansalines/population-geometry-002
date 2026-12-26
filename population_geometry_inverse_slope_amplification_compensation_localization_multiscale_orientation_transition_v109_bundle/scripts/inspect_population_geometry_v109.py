#!/usr/bin/env python3
"""v109. Run via scripts/run_verified.sh. See README.md for the sampling design."""
import sys,json,platform,argparse,os
from pathlib import Path
import numpy as np,pandas as pd,scipy
import inspect_population_geometry_v108 as m
from inspect_population_geometry_v108 import ROOT,I,PAIRS,NAMES,Q,need,rms,sha,read,DELTA
P=I/'population_geometry_v108'
CFG=ROOT/'design109.json'
D=json.loads(CFG.read_text())
J=PAIRS.index(D['focus'])
def load():
    m.test()
    _,old=m.load_parent()
    mf=P/'output_sha256.txt'
    need(sha(mf)=='a2c4e8f3f00058cdc338916a0b2a88c5d75dbaa5b77efc2a6b8020a5e075b459','v108 identity')
    for line in mf.read_text().splitlines():
        h,f=line.split(maxsplit=1);need(sha(P/f)==h,f)
    b,s=read('solver',P).set_index('bank'),read('fresh',P)
    for k in NAMES:
        g=s[s.bank==k]
        need(np.array_equal(g.h,np.arange(256,8192)/256000.),'v108 sampling')
        need(np.array_equal(g.iloc[::4].values,old[(old.bank==k)&(old.h<.032)][g.columns].values),'v107 replay')
    need(D['common_clock_window']==m.D['common_crossing_window'] and D['blend_window']==m.D['blend_window'],'clock')
    return b,s

def generate(b,s,checkpoint,smoke=False):
    from matrix_v104 import seed,release,finite,archived
    m.parent()
    init=seed();frames=[];meta=[]
    den=D['denominator_full']
    grid=(np.array([1024,1025,8192,8193]) if smoke else np.arange(512,16384))/den
    checkpoint.mkdir(exist_ok=True,parents=True)
    tag=[sha(ROOT/'SOURCE_SHA256.txt') if (ROOT/'SOURCE_SHA256.txt').exists() else sha(CFG),sys.version,np.__version__,scipy.__version__,pd.__version__,smoke]
    for k in NAMES:
        if k in 'BEF':
            with np.load(I/'population_geometry_v104'/('bank_'+k+'.npz'),allow_pickle=False) as t:
                mats=tuple(t[j] for j in ('A','G','H'))
        else:mats=archived(DELTA[k])
        model,j,c2,c3=release(mats,init);base=model.rates(0.)
        need(abs(j['alpha']-b.loc[k,'alpha'])<1e-10 and abs(j['v']-b.loc[k,'v'])<1e-8,'release '+k)
        f=checkpoint/(k+'.csv');record=checkpoint/(k+'.json')
        if record.exists():
            info=json.loads(record.read_text())
            need(info['tag']==tag and info['sha']==sha(f),'checkpoint '+k)
            g=read(k,checkpoint);diag=info['diag']
            print('V109 RESUME',k,flush=True)
        else:
            rows=[]
            for n,h in enumerate(grid):
                if n%256==0:print('V109 BANK',k,n+1,'/',len(grid),flush=True)
                rows.append([k,DELTA[k],h,*finite(model,h,base,c2,c3)])
            g=pd.DataFrame(rows,columns=s.columns)
            diag=dict(min_gap=model.min_top_gap,min_excess=model.min_regular_excess,max_residual=model.max_residual)
        need(np.array_equal(g.h,grid) and (g.bank==k).all(),'grid')
        old=s.query('bank==@k').set_index('h').loc[grid[::2]]
        err=np.max(abs(g.iloc[::2,3:].values-old.loc[:,list(g.columns[3:])].values))
        alt=max(abs(g.alpha-g.alpha_alt).max(),abs(g.t-g.t_alt).max())
        need(max(err,alt)<1e-7,'endpoint replay')
        if not record.exists():
            g.to_csv(f,index=False)
            tmp=record.with_suffix('.tmp')
            tmp.write_text(json.dumps(dict(tag=tag,sha=sha(f),diag=diag)))
            os.replace(tmp,record)
        frames.append(g)
        meta.append(dict(bank=k,delta=DELTA[k],alpha=j['alpha'],v=j['v'],shared=len(old),replay_max=err,route_max=alt,**diag))
    return pd.DataFrame(meta).set_index('bank'),pd.concat(frames,ignore_index=True)

def cos(a,b):
    v=np.linalg.norm(a)*np.linalg.norm(b)
    need(v>0,'zero vector')
    return float(np.clip(a@b/v,-1.,1.))
def metric(a,b):
    p=abs(a*b);need(p.sum()>0,'empty product')
    w=p/p.sum()
    return cos(a,b),w,1/(w@w)
def omit(a,b,i):
    return cos(np.delete(a,i),np.delete(b,i))
def orientation(c):
    return int(np.sign(c)) if abs(c)>D['cos_deadband'] else 0
def prepare(b,s,route):
    out={}
    for k in NAMES:
        g=s[s.bank==k]
        h=g.h.to_numpy()
        a,t=(g.alpha_alt,g.t_alt) if route=='alt' else (g.alpha,g.t)
        out[k]=(h,t.to_numpy(),(a.to_numpy()-b.loc[k,'alpha']-b.loc[k,'v']*h)/h**2)
    return out
def sliced(data,step,offset):
    need(0<=offset<step,'offset')
    return {k:tuple(v[offset::step] for v in g) for k,g in data.items()}
def fixed(Y,z):
    return np.array([Q[i]@Y(l) for i,l in enumerate(z)])
def tests():
    a=np.arange(1.,16);b=a.copy();b[0]=-1
    s=np.ones(15);s[0]=.01
    need(cos(a,b)>0 and cos(a/s,b/s)<0,'slope inversion')
    need(abs(metric(a/s,b/s)[1][0]-10000/(10000+sum(a[1:]**2)))<1e-14,'squared weights')
    need(orientation(.00001)==0 and orientation(-.5)==-1,'sign')
    need(abs(omit(a,b,0)-1)<1e-13,'drop')
def score(out,key,z,s,s2,base,sol,n0,n1,reference):
    (A,x),(B,y),(C,w)=sol
    a=x-z;b=y-z;j=w-z
    u=fixed(A,z)-base;v=fixed(B,z)-base;t=fixed(C,z)-base
    ah=-u/s;bh=-v/s
    cr,wr,nr=metric(u,v);cp,wp,npred=metric(ah,bh);cz,wz,nz=metric(a,b)
    need(np.max(abs(wp-(wr/s**2)/np.sum(wr/s**2)))<1e-11,'inverse-square')
    path=[]
    for p in np.linspace(0,1,D['amplification_steps']):
        factor=(np.median(abs(s))/abs(s))**p
        co,weights,ne=metric(u*factor,v*factor)
        path.append(co)
        out['weight_path'].append(dict(**key,power=p,cosine=co,DE_share=weights[J],effective=ne,leader=PAIRS[np.argmax(weights)]))
    need(abs(path[0]-cr)<1e-12 and abs(path[-1]-cp)<1e-12,'path endpoints')
    replay=-1.
    if key['contrast']=='half' and key['stride'] in (4,8) and (key['stride']==4 or key['route']=='main'):
        label='coarse' if key['stride']==8 else key['route']
        ref=reference[reference.route==label].set_index('pair').loc[PAIRS]
        replay=float(np.max(abs(np.stack([a,b,j],1)-ref[['D_shift','rest_shift','joint']].values)))
        need(replay<2e-6,'v108 anchor')
    err=max(rms(a-ah)/rms(a),rms(b-bh)/rms(b))
    out['summary'].append(dict(**key,n0=n0,n1=n1,cos_fixed=cr,cos_linear=cp,cos_shift=cz,
        cos_fixed_no_DE=omit(u,v,J),cos_shift_no_DE=omit(a,b,J),slope_effect=cp-cr,nonlinear_gap=cz-cp,
        DE_fixed=wr[J],DE_pred=wp[J],DE_shift=wz[J],effective_fixed=nr,effective_shift=nz,
        leader_fixed=PAIRS[np.argmax(wr)],leader_shift=PAIRS[np.argmax(wz)],weakest=PAIRS[np.argmin(abs(s))],
        max_slope_change=np.max(abs(s2/s-1)),cos_step_check=cos(u/s2,v/s2),linear_error=err,share_TV=.5*sum(abs(wp-wz)),
        rms_D=rms(a),rms_rest=rms(b),rms_joint=rms(j),rms_mixed=rms(j-a-b),fixed_mixed=rms(t-u-v),
        order_changes=sum(z.argsort().argsort()!=w.argsort().argsort()),replay_max=replay,
        opposite_signs=int(orientation(cr)*orientation(cz)<0)))
    for i,k in enumerate(PAIRS):
        out['targets'].append(dict(**key,pair=k,zero=z[i],slope=s[i],slope_half=s2[i],inverse_slope=1/abs(s[i]),
            fixed_D=u[i],fixed_rest=v[i],fixed_joint=t[i],pred_D=ah[i],pred_rest=bh[i],D_shift=a[i],rest_shift=b[i],joint=j[i],
            fixed_share=wr[i],pred_share=wp[i],shift_share=wz[i],fixed_product=u[i]*v[i],shift_product=a[i]*b[i],
            cos_fixed_without=omit(u,v,i),cos_shift_without=omit(a,b,i)))
def analyse(b,s,quick,subset=None):
    out={n:[] for n in ('summary','targets','weight_path')}
    reference=read('target_terms',I).query("stage=='server'")
    den=D['denominator_preflight' if quick else 'denominator_full']
    for route in D['preflight_routes' if quick else 'routes']:
        data=prepare(b,s,route)
        for stride in D['preflight_strides' if quick else 'full_strides']:
            if subset and (route,stride) not in subset:continue
            print('V109 SCALE',route,stride,flush=True)
            step=stride*(den//D['tick'])
            g=sliced(data,step,0)
            Y,z=m.solve(g,route,quick)
            sl=m.slopes(Y,z);sl2=m.slopes(Y,z,5e-5)
            need(np.min(abs(sl))>1e-10 and np.min(abs(sl2))>1e-10,'slope')
            base=fixed(Y,z)
            plans=[('half',step//2)]
            if step%4==0:plans.append(('quarter',step//4))
            if not quick:plans.append(('fixed',1))
            cache={}
            for contrast,offset in plans:
                other=sliced(data,step,offset)
                if offset not in cache:
                    solo={k:(other if k==D['bank'] else g)[k] for k in NAMES}
                    rest={k:(g if k==D['bank'] else other)[k] for k in NAMES}
                    cache[offset]=[m.solve(curves,route,quick,hybrid=True) for curves in (solo,rest,other)]
                key=dict(route=route,contrast=contrast,stride=stride,pitch=step/den,offset=offset/den)
                score(out,key,z,sl,sl2,base,cache[offset],len(g['A'][0]),len(other['A'][0]),reference)
    tables={k:pd.DataFrame(v) for k,v in out.items()}
    adjacent=[]
    for (r,c),g in tables['summary'].groupby(['route','contrast'],sort=False):
        for left,right in zip(g.itertuples(),list(g.itertuples())[1:]):
            for metric_name in ['cos_fixed','cos_linear','cos_shift','cos_shift_no_DE']:
                a=getattr(left,metric_name);b_=getattr(right,metric_name)
                st=orientation(a)*orientation(b_)
                adjacent.append(dict(route=r,contrast=c,metric=metric_name,left=left.stride,right=right.stride,
                    cos_left=a,cos_right=b_,status={-1:'flip',0:'unresolved',1:'same'}[st]))
    tables['adjacent']=pd.DataFrame(adjacent)
    for k,g in tables.items():
        need(np.isfinite(g.select_dtypes('number').values).all(),k)
    return tables

def refine(out):
    # Diagnostic exponent, never a physical gain or an interpolated grid step.
    rows=[]
    for (r,c,k),g in out['targets'].groupby(['route','contrast','stride'],sort=False):
        a,b=g.fixed_D.values,g.fixed_rest.values
        s=abs(g.slope.values)
        def f(p):
            w=(np.median(s)/s)**p
            return cos(a*w,b*w)
        xs=np.linspace(0,1,D['amplification_steps'])
        ys=[f(p) for p in xs]
        roots=[]
        for l,h,y,t in zip(xs,xs[1:],ys,ys[1:]):
            if y*t<0:roots.append(scipy.optimize.brentq(f,l,h,xtol=1.e-12))
            if y==0:roots.append(l)
        if ys[-1]==0:roots.append(1.)
        rows.append(dict(route=r,contrast=c,stride=k,root_count=len(roots),first_power=roots[0] if roots else -1.,last_power=roots[-1] if roots else -1.))
    out['summary']=out['summary'].merge(pd.DataFrame(rows),on=['route','contrast','stride'],validate='one_to_one')
def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--preflight',action='store_true')
    arg.add_argument('--out-dir',type=Path)
    arg.add_argument('--checkpoint',type=Path,default=Path('v109_endpoint_cache'))
    a=arg.parse_args();q=a.preflight
    o=a.out_dir or Path('population_geometry_v109'+('_preflight' if q else ''))
    need(__debug__ and np.finfo(np.longdouble).eps<1e-17,'extended long double required')
    need(not o.exists(),'output exists')
    tests();b,s=load()
    digest=sha(CFG)
    print('V109 DESIGN',digest,flush=True)
    if not q:b,s=generate(b,s,a.checkpoint)
    out=analyse(b,s,q);refine(out)
    n=9 if q else 240
    need(len(out['summary'])==n and len(out['targets'])==15*n and len(out['weight_path'])==41*n,'counts')
    need(sha(CFG)==digest,'design drift')
    o.mkdir(parents=True,exist_ok=False)
    if not q:out.update(solver=b.reset_index(),fresh=s)
    for k,g in out.items():g.to_csv(o/(k+'.csv'),index=False)
    print(out['summary'].query("contrast=='half'")[['route','stride','cos_fixed','cos_linear','cos_shift','DE_fixed','DE_shift','cos_shift_no_DE','first_power']].to_string(index=False),flush=True)
    from report109 import export
    export(o,out,dict(preflight=q,python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,
      design_sha256=digest,parent_sha256=sha(P/'output_sha256.txt'),endpoints=len(s),rows={k:len(g) for k,g in out.items()}))
    from figure109 import plot
    plot(o)
    print('V109 COMPLETE',o,flush=True)
if __name__=='__main__':main()
