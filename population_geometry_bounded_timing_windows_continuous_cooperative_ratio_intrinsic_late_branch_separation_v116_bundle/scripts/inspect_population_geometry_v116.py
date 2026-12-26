#!/usr/bin/env python3
"""VM entry point. See README for the timing protocol."""
import argparse,csv,hashlib,heapq,itertools,json,math,platform
from collections import defaultdict,deque
from functools import reduce
from operator import and_
from pathlib import Path
R=Path(__file__).resolve().parents[1]
P=R/'inputs/population_geometry_v115'
CFG=R/'design116.json'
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
def screen(model,x,y,h,N):
    A,sign,ref=model;cache={}
    def at(t):
        if t not in cache:cache[t]=point(model,x,y,h,t)
        return cache[t]
    if h:
        for i in (64,32,96,16,112,48,80):
            if at(i/128)[2]<0:return 'failed',cache
    grid=[at(i/N) for i in range(N+1)]
    if any(v[2]<0 for v in grid):return 'failed',cache
    def check(l,r,d):
        v,z,e,_=at(l);u,w,k,_=at(r)
        if bracket(v,u,z,w,sign,curve(A,x,y,h,l,r)):return 1
        mid=(l+r)/2
        if at(mid)[2]<0:return -1
        if d==0:return 0
        a=check(l,mid,d-1)
        return -1 if a<0 else min(a,check(mid,r,d-1))
    status=min(check(i/N,(i+1)/N,D['depth']) for i in range(N))
    return {-1:'failed',0:'unresolved',1:'covered'}[status],cache
from concurrent.futures import ProcessPoolExecutor
def load():
    verify(P,D['v115']);verify(V,D['v110'])
    need(not json.loads((P/'run_report.json').read_text())['synthetic'],'synthetic parent')
    L=[''.join(p) for p in itertools.combinations('ABCDEF',2)]
    models={}
    for m in D['models']:
        A={1<<L.index(r['pair']):(float(r['q']),float(r['product'])) for r in read(V,'terms') if (r['case'],r['model'])==('shape4',m)}
        ref=sorted(float(r['p']) for r in read(V,'events') if (r['case'],r['model'])==('shape4',m))
        need(len(A)==len(set(q for q,v in A.values()))==15 and len(ref)==2,'model')
        sign=1 if val(sorted(A.values()),0)[0]>0 else -1
        models[m]=(A,sign,ref)
    return L,models
def toy():
    A={1:(0.,1.43),2:(1.,-2.4),4:(2.,1.),8:(.01,4.83),16:(1.01,-4.4),32:(2.01,1.)}
    ref=isolate(sorted(A[i] for i in [1,2,4]))[0]
    L=['DE','AB','AC','CF','CD','EF']
    C={1:(.1,.002),2:(0.,2.8),4:(1.,-3.4),8:(.3,.005),16:(2.,1.),32:(.7,-.004)}
    return [(L,{'toy':(A,1,ref)},7,56,'failed',[],True),
            (L,{'toy':(C,1,isolate(sorted(C.values()))[0])},31,54,'covered',[],True)]
def windows():
    groups=defaultdict(list)
    for r in read(P,'scan'):groups[int(r['x']),int(r['y']),r['ray']].append((float(r['radius']),r['status']))
    out=[]
    for k,q in groups.items():
        q.sort();i=[j for j,(_,s) in enumerate(q) if s=='covered']
        if i and i[0]>0 and i[-1]<len(q)-1:
            need(i==list(range(i[0],i[-1]+1)) and q[i[0]-1][1]==q[i[-1]+1][1]=='failed','window identity')
            out.append((*k,[q[j][0] for j in (i[0]-1,i[0],i[-1],i[-1]+1)]))
    need(len(out)==74,'expected 74 bounded runs')
    return out
def judge(M,x,y,h,N):
    s='covered';why='none';gap=2;edge=2;where=-1;lim='none'
    for m,model in M.items():
        a,c=screen(model,x,y,h,N)
        if a=='failed':
            t=next(t for t,v in c.items() if v[2]<0)
            return dict(status=a,model=m,t=t,gap=-1,margin=-1)
        if a=='unresolved':s=a;why=m
        for t,(_,z,_,_) in c.items():
            edge=min(edge,z[0],1-z[1])
            if z[1]-z[0]<gap:gap=z[1]-z[0];where=t;lim=m
    return dict(status=s,model=why if why!='none' else lim,t=where,gap=gap,margin=edge)
def audit_window(job):
    L,M,x,y,ray,radii,demo=job
    h={1<<L.index(a[:2]):float(a[2:]) for a in ray.split()}
    need(all(i&(x^y) for i in h),'inactive clock')
    cache={}
    def test(r):
        if r not in cache:cache[r]=judge(M,x,y,{i:r*v for i,v in h.items()},16 if demo else 128)
        return cache[r]['status']
    lo,a,b,hi=radii;ident=dict(x=x,y=y,ray=ray)
    before=[test(v) for v in radii]
    verified=before==['failed','covered','covered','failed']
    if verified:
        for j in range(3 if demo else D['edge_steps']):
            u=(lo+a)/2;v=(hi+b)/2
            if test(u)=='covered':a=u
            elif test(u)=='failed':lo=u
            if test(v)=='covered':b=v
            elif test(v)=='failed':hi=v
    for j in range(1,8):test(a+(b-a)*j/8)
    clean=verified and all(q['status']=='covered' for t,q in cache.items() if a<=t<=b)
    row=dict(**ident,lower_out=lo,opening=a,closing=b,upper_out=hi,width=b-a,verified=int(verified),interior_ok=int(clean),
        open_gap=cache[a]['gap'],close_gap=cache[b]['gap'],open_margin=cache[a]['margin'],close_margin=cache[b]['margin'],
        uncertain=sum(q['status']=='unresolved' for q in cache.values()))
    return dict(windows=[row],edges=[dict(**ident,radius=t,**q) for t,q in sorted(cache.items())])
def ratio(job):
    L,M,x,y,partner,r,demo=job
    i,j=[1<<L.index(n) for n in ('DE',partner)]
    need(i&x and not i&y and (x^y)&j,'partner geometry')
    cache={};N=4 if demo else D['advance_grid']
    def test(a,dense=False):
        if a not in cache or (dense and not cache[a]['dense']):
            q=judge(M,x,y,{i:a,j:-a*r},(16 if demo else 128) if dense else (8 if demo else 32))
            cache[a]=dict(**q,dense=int(dense))
        return cache[a]['status']
    for k in range(N+1):test(k/N)
    def split(a,b,n):
        if n and test(a)!=test(b):
            m=(a+b)/2;test(m);split(a,m,n-1);split(m,b,n-1)
    for k in range(N):split(k/N,(k+1)/N,3 if demo else D['advance_steps'])
    first=-1;prev=-1;gap=-1
    for a in sorted(cache):
        if test(a)=='covered' and test(a,True)=='covered':
            first=a;gap=cache[a]['gap'];break
    if first>=0:
        for a in sorted(cache,reverse=True):
            if a<first and test(a)=='failed' and test(a,True)=='failed':prev=a;break
    tag=dict(x=x,y=y,partner=partner,ratio=r)
    return dict(ratios=[dict(**tag,advance=first,delay=first*r if first>=0 else -1,previous_fail=prev,
        spread=first*(1+r)/4 if first>=0 else -1,gap=gap,uncertain=sum(q['status']=='unresolved' for q in cache.values()))],
        grid=[dict(**tag,amplitude=a,**q) for a,q in sorted(cache.items())])
def align(z):
    n=len(z)-1;cum=[0.]
    for a,b in itertools.pairwise(z):cum.append(cum[-1]+math.dist(a,b))
    need(cum[-1]>0,'zero arclength')
    out=[z[0]];idx=1
    for j in range(1,n):
        q=cum[-1]*j/n
        while cum[idx]<q:idx+=1
        u=(q-cum[idx-1])/(cum[idx]-cum[idx-1])
        out.append(tuple(a+(b-a)*u for a,b in zip(z[idx-1],z[idx])))
    return out+[z[-1]],cum[-1]
def compare(job):
    L,M,x,y,demo=job
    out=defaultdict(list);grids=[16,32,64] if demo else D['arc_grids']
    for m,model in M.items():
        curves=[]
        for k in ('CF','EF'):
            h={1<<L.index('DE'):1,1<<L.index(k):-1}
            need(screen(model,x,y,h,128)[0]=='covered','full partner replay')
            z=[point(model,x,y,h,j/grids[-1]) for j in range(grids[-1]+1)]
            need(all(a[2]>=0 for a in z),'invalid dense profile')
            curves.append([a[1] for a in z])
        need(all(math.dist(curves[0][j],curves[1][j])<1e-10 for j in (0,-1)),'endpoints')
        for n in grids:
            a,b=[z[::grids[-1]//n] for z in curves]
            u,la=align(a);v,lb=align(b)
            for mode,c,d in [('time',a,b),('arc',u,v)]:
                tag=dict(x=x,y=y,model=m,mode=mode,n=n)
                diff=[(i-k,j-l) for (i,j),(k,l) in zip(c,d)]
                peak,idx,root=max((abs(val),-j,-k) for j,p in enumerate(diff) for k,val in enumerate(p,1))
                rms=math.sqrt(sum(i*i+j*j for i,j in diff)/(2*(n+1)))
                out['separation'].append(dict(**tag,length_CF=la,length_EF=lb,peak=peak,position=-idx/n,root=-root,rms=rms,
                    late=max(max(map(abs,p)) for p in diff[3*n//4:]),early=max(max(map(abs,p)) for p in diff[:3*n//4])))
                if n==grids[-1]:
                    for j,((i,k),(l,r)) in enumerate(zip(c,d)):
                        out['profiles'].append(dict(**tag,position=j/n,cf1=i,cf2=k,ef1=l,ef2=r,delta1=i-l,delta2=k-r))
    return dict(out)
def run(demo):
    z,_=align([(0.,0.),(.25,0.),(1.,0.)]);need(z[1]==(.5,0.),'arc test')
    if demo:
        (L0,M0,x0,y0,*_),(L,M,x,y,*_)=toy()
        W=[(L0,M0,x0,y0,'AB-1',[.25,.3125,.625,.6875],True)]
        targets=[(x,y)];focus=(x0,y0)
    else:
        L,M=load();W=[(L,M,*w,False) for w in windows()]
        targets=D['bridges'];focus=targets[1]
    result=defaultdict(list)
    with ProcessPoolExecutor(max_workers=1 if demo else D['workers']) as pool:
        def collect(fn,jobs):
            for j,part in enumerate(pool.map(fn,jobs),1):
                for name,rows in part.items():result[name].extend(rows)
                if j%10==0 or j==len(jobs):print('V116',fn.__name__,j,'/',len(jobs),flush=True)
        collect(audit_window,W)
        collect(compare,[(L,M,x,y,demo) for x,y in targets])
        N=4 if demo else D['ratio_grid']
        def batch(pairs):
            collect(ratio,[(L0 if demo else L,M0 if demo else M,*focus,k,r,demo) for k,r in sorted(pairs)])
        batch([(k,j/N) for k in ('CF','EF') for j in range(N+1)])
        for _ in range(2 if demo else D['ratio_steps']):
            jobs=set()
            for k in ('CF','EF'):
                rows=sorted((r for r in result['ratios'] if r['partner']==k),key=lambda r:r['ratio'])
                feasible=[i for i,r in enumerate(rows) if r['spread']>=0]
                if not feasible:continue
                best=min(feasible,key=lambda i:rows[i]['spread'])
                for i,(l,r) in enumerate(itertools.pairwise(rows)):
                    if i in (best-1,best) or (l['spread']<0)!=(r['spread']<0) or l['ratio']==.125 or r['ratio']==.125:
                        jobs.add((k,(l['ratio']+r['ratio'])/2))
            if jobs:batch(jobs)
    if demo:
        need(result['windows'][0]['interior_ok']==1,'synthetic window')
        need(result['separation'][-1]['peak']>1e-9,'arc distinction')
    else:
        old={(int(r['x']),r['model']):float(r['max_delta']) for r in read(P,'partners') if float(r['advance'])==float(r['delay'])==1}
        for r in result['separation']:
            if r['mode']=='time' and r['n']==256:need(abs(r['peak']-old[r['x'],r['model']])<1e-9,'v115 partner discrepancy')
    return result
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--self-test',action='store_true');parser.add_argument('--out-dir',type=Path)
    opt=parser.parse_args();demo=opt.self_test
    o=opt.out_dir or Path('population_geometry_v116'+('_selftest' if demo else ''))
    need(not o.exists(),'choose an unused output path')
    out=run(demo);o.mkdir(parents=True)
    for name,rows in out.items():
        with (o/(name+'.csv')).open('w',newline='',encoding='utf8') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    from report116 import export
    export(o,out,D,dict(synthetic=demo,python=platform.python_version(),design=sha(CFG),parent=None if demo else D['v115'],workers=1 if demo else D['workers'],rows={k:len(v) for k,v in out.items()}))
    print('V116 COMPLETE',o)
if __name__=='__main__':main()
