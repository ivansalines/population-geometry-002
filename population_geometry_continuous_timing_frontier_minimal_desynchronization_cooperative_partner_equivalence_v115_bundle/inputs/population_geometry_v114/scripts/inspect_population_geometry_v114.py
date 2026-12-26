#!/usr/bin/env python3
"""VM entry point. See README for the timing protocol."""
import argparse,csv,hashlib,heapq,itertools,json,math,platform
from collections import defaultdict,deque
from functools import reduce
from operator import and_
from pathlib import Path
R=Path(__file__).resolve().parents[1]
P=R/'inputs/population_geometry_v113'
CFG=R/'design114.json'
D=json.loads(CFG.read_text())
def need(ok,msg):
    if not ok: raise ValueError(msg)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def read(d,n):
    with (d/(n+'.csv')).open(encoding='utf8',newline='') as f:yield from csv.DictReader(f)
def verify(folder,digest):
    f=folder/'output_sha256.txt'
    need(sha(f)==digest,'manifest identity')
    for line in f.read_text().splitlines():
        h,k=line.split(maxsplit=1);need(sha(folder/k)==h,k)
from continuation import val,isolate,evaluate,bracket
from collections import Counter
V=R/'inputs/population_geometry_v110'
def load():
    verify(P,D['v113']);verify(V,D['v110'])
    need(json.loads((P/'run_report.json').read_text())['synthetic']==False,'parent')
    L=[''.join(p) for p in itertools.combinations('ABCDEF',2)]
    links={(int(r['x']),int(r['y'])):r['status'] for r in read(P,'links') if r['case']=='shape4'}
    need(Counter(links.values())==dict(covered=296,failed=22,unresolved=3),'population')
    key=tuple(D['control']);need(links[key]=='covered','control')
    selected={k:v for k,v in links.items() if v!='covered' or k==key}
    old=defaultdict(list)
    for r in read(P,'samples'):
        k=int(r['x']),int(r['y'])
        if k in selected:old[k,r['model']].append(r)
    models={}
    for m in D['models']:
        A={1<<L.index(r['pair']):(float(r['q']),float(r['product'])) for r in read(V,'terms') if (r['case'],r['model'])==('shape4',m)}
        ref=sorted(float(r['p']) for r in read(V,'events') if (r['case'],r['model'])==('shape4',m))
        need(len(A)==len(set(q for q,v in A.values()))==15 and len(ref)==2,'model')
        sign=1 if val(sorted(A.values()),0)[0]>0 else -1
        models[m]=(A,sign,ref)
    return L,models,selected,old
def toy():
    A={1:(0.,1.43),2:(1.,-2.4),4:(2.,1.),8:(.01,4.83),16:(1.01,-4.4),32:(2.01,1.)}
    ref=isolate(sorted(A[i] for i in [1,2,4]))[0]
    return list('ABCDEF'),{'toy':(A,1,ref)},{(7,56):'failed'},None
def curve(A,x,y,h,s,t):
    # Polar form evaluated at (l,l), (l,r), (r,r) gives all three Bernstein controls.
    out=[]
    for i,(q,c) in A.items():
        w=(s+t)/2+h.get(i,0)*(s*(1-t)+t*(1-s))/2
        a=(1-w)*bool(i&x)+w*bool(i&y)
        if a:out.append((q,c*a))
    return sorted(out)
def point(model,x,y,h,t):
    A,sign,ref=model;v=curve(A,x,y,h,t,t)
    e,z,f=evaluate(v,sign,ref)
    return v,z,e,f
def screen(model,x,y,h,N,archive=None):
    A,sign,ref=model;cache={}
    def at(t):
        if t not in cache:cache[t]=point(model,x,y,h,t)
        return cache[t]
    if h:
        for i in (64,32,96,16,112,48,80):
            if at(i/128)[2]<0:return 'failed',cache
    grid=[at(i/N) for i in range(N+1)]
    if archive is not None:
        need(len(archive)==N+1,'archive length')
        for i,(r,(_,z,e,f)) in enumerate(zip(archive,grid)):
            need(int(r['step'])==i and len(z)==int(r['roots']) and int(f)==int(r['near']) and abs(e-float(r['error']))<1e-8,'v113 replay')
    if any(v[2]<0 for v in grid):return 'failed',cache
    def check(l,r,d):
        v,z,e,_=at(l);u,w,k,_=at(r)
        if bracket(v,u,z,w,sign,curve(A,x,y,h,l,r)):return 1
        mid=(l+r)/2
        if at(mid)[2]<0:return -1
        if d==0:return 0
        return min(check(l,mid,d-1),check(mid,r,d-1))
    status=min(check(i/N,(i+1)/N,D['depth']) for i in range(N))
    return {-1:'failed',0:'unresolved',1:'covered'}[status],cache
def events(model,x,y,cache):
    # Refine every observed change of root count on the straight path.
    A,sign,ref=model
    for l,r in itertools.pairwise(sorted(cache)):
        n,m=len(cache[l][1]),len(cache[r][1])
        if n==m:continue
        for _ in range(38):
            t=(l+r)/2;v,z,e,f=point(model,x,y,{},t)
            if len(z)==n:l=t
            else:r=t
        t=(l+r)/2;v=curve(A,x,y,{},t,t)
        d=[(q,q*c) for q,c in v if q*c];z=isolate(d)[0]
        def norm(v,p):
            a,b=val(v,p);return a/b if b else 0.
        p=min([0.,1.,*z],key=lambda p:abs(norm(v,p)))
        a=norm(v,p);b=norm(d,p);c=norm([(q,q*k) for q,k in d],p)
        u=val(curve(A,x,y,{},0,0),p);w=val(curve(A,x,y,{},1,1),p)
        speed=(w[0]-u[0])/(w[1]+u[1])
        kind='uncertain'
        if abs(a)<1e-8 and abs(speed)>1e-9:
            if p in (0.,1.) and abs(b)>1e-8:kind='boundary'
            elif 1e-8<p<1-1e-8 and abs(b)<1e-8 and abs(c)>1e-8 and {n,m}=={0,2}:kind='fold_candidate'
        yield dict(left=l,right=r,t=t,before=n,after=m,p=p,residual=a,slope=b,curvature=c,transverse=speed,kind=kind)
def schedules(bits):
    yield {}
    for i in bits:
        for a in D['strengths']:
            for s in (-a,a):yield {i:s}
    for i,j in itertools.combinations(bits,2):
        for a in D['pair_strengths']:
            for s in (-a,a):
                for b in (-a,a):yield {i:s,j:b}
def audit(L,models,selected,old,out):
    N=D['intervals']
    for ix,((x,y),prior) in enumerate(selected.items(),1):
        print('V114 BRIDGE',ix,'/',len(selected),x,y,prior,flush=True)
        key=dict(x=x,y=y);bits=[1<<i for i in range(len(L)) if (x^y)&(1<<i)]
        trials=[];store={}
        for j,h in enumerate(schedules(bits)):
            status='covered';data={};peak=0;gap=1;reason='none'
            for name,model in models.items():
                a,c=screen(model,x,y,h,N,old[(x,y),name] if old is not None and not h else None)
                data[name]=c
                if not h:
                    for event in events(model,x,y,c):out['events'].append(dict(**key,model=name,**event))
                if a=='failed' or (a=='unresolved' and status=='covered'):status=a;reason=name
                if h and a=='failed':break
                for _,z,e,f in c.values():
                    if e>=0:peak=max(peak,e);gap=min(gap,z[1]-z[0])
            desc=' '.join(f'{L[i.bit_length()-1]}{s:+g}' for i,s in h.items()) or 'linear'
            row=dict(**key,trial=j,schedule=desc,changed=len(h),amplitude=sum(map(abs,h.values())),status=status,
               peak=peak if status!='failed' else -1,gap=gap if status!='failed' else -1,reason=reason)
            trials.append(row);out['trials'].append(row)
            if j==0:store[0]=data
        feasible=[a for a in trials if a['status']=='covered']
        best=min(feasible,key=lambda r:(r['changed'],r['amplitude'],r['peak'],r['trial']),default=None)
        win=best['trial'] if best else -1
        out['bridges'].append(dict(**key,prior=prior,linear=trials[0]['status'],tested=len(trials),covered=len(feasible),
          singles=sum(a['changed']==1 for a in feasible),doubles=sum(a['changed']==2 for a in feasible),winner=win,
          schedule=best['schedule'] if best else 'none',peak=best['peak'] if best else -1,gap=best['gap'] if best else -1))
        if win>0:
            h=list(schedules(bits))[win];store[win]={name:screen(m,x,y,h,N)[1] for name,m in models.items()}
        for idx,data in store.items():
            for name,c in data.items():
                for t,(_,z,e,f) in sorted(c.items()):
                    out['profiles'].append(dict(**key,model=name,trial=idx,t=t,roots=len(z),near=int(f),
                    p1=z[0] if e>=0 else -1,p2=z[1] if e>=0 else -1,error=e))
        print('V114',trials[0]['status'],len(feasible),'covered',win,flush=True)
def checks():
    # A single root crosses p=0, with positive derivative.
    # Equivalent family with a shared constant and changing exponential.
    M=({1:(0.,-1.),2:(1.,1.1),4:(1.1,.9)},1,[0,1])
    c={t:point(M,3,5,{},t) for t in (0.,1.)}
    e=list(events(M,3,5,c))
    need(len(e)==1 and e[0]['kind']=='boundary' and abs(e[0]['t']-.5)<1e-8,'boundary test')
    for s in (-1.,-.5,.25,1.):
        a,b=.125,.875;A={1:(1.,1.)}
        f=lambda u,v:dict(curve(A,0,1,{1:s},u,v))[1.]
        need(abs((f(a,a)+2*f(a,b)+f(b,b))/4-f(.5,.5))<1e-14,'Bernstein')
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--self-test',action='store_true');parser.add_argument('--out-dir',type=Path)
    opt=parser.parse_args();demo=opt.self_test
    o=opt.out_dir or Path('population_geometry_v114'+('_selftest' if demo else ''))
    need(not o.exists(),'choose an unused output path')
    checks();out=defaultdict(list)
    audit(*(toy() if demo else load()),out)
    if demo:
        need([a['kind'] for a in out['events']]==['fold_candidate']*2 and out['bridges'][0]['singles']>0,'toy recovery')
    o.mkdir(parents=True)
    for name in ('bridges','trials','events','profiles'):
        rows=out[name]
        with (o/(name+'.csv')).open('w',newline='',encoding='utf8') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    from report114 import export
    export(o,out,D,dict(synthetic=demo,python=platform.python_version(),design=sha(CFG),parent=None if demo else D['v113'],rows={k:len(v) for k,v in out.items()}))
    print('V114 COMPLETE',o)
if __name__=='__main__':main()
