#!/usr/bin/env python3
"""VM entry point. See README for the timing protocol."""
import argparse,csv,hashlib,heapq,itertools,json,math,platform
from collections import defaultdict,deque
from functools import reduce
from operator import and_
from pathlib import Path
R=Path(__file__).resolve().parents[1]
P=R/'inputs/population_geometry_v114'
CFG=R/'design115.json'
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
    verify(P,D['v114']);verify(V,D['v110'])
    need(not json.loads((P/'run_report.json').read_text())['synthetic'],'synthetic parent')
    L=[''.join(p) for p in itertools.combinations('ABCDEF',2)]
    models={}
    for m in D['models']:
        A={1<<L.index(r['pair']):(float(r['q']),float(r['product'])) for r in read(V,'terms') if (r['case'],r['model'])==('shape4',m)}
        ref=sorted(float(r['p']) for r in read(V,'events') if (r['case'],r['model'])==('shape4',m))
        need(len(A)==len(set(q for q,v in A.values()))==15 and len(ref)==2,'model')
        sign=1 if val(sorted(A.values()),0)[0]>0 else -1
        models[m]=(A,sign,ref)
    b=list(read(P,'bridges'));tr=defaultdict(list)
    for r in read(P,'trials'):tr[int(r['x']),int(r['y'])].append(r)
    need(len(b)==26 and sum(map(len,tr.values()))==3106,'parent rows')
    return [(L,models,int(r['x']),int(r['y']),r['linear'],tr[int(r['x']),int(r['y'])],False) for r in b]
def toy():
    A={1:(0.,1.43),2:(1.,-2.4),4:(2.,1.),8:(.01,4.83),16:(1.01,-4.4),32:(2.01,1.)}
    ref=isolate(sorted(A[i] for i in [1,2,4]))[0]
    L=['DE','AB','AC','CF','CD','EF']
    C={1:(.1,.002),2:(0.,2.8),4:(1.,-3.4),8:(.3,.005),16:(2.,1.),32:(.7,-.004)}
    return [(L,{'toy':(A,1,ref)},7,56,'failed',[],True),
            (L,{'toy':(C,1,isolate(sorted(C.values()))[0])},31,54,'covered',[],True)]
def run(job):
    L,models,x,y,prior,old,demo=job
    print('V115 START',x,y,flush=True)
    label={1<<j:n for j,n in enumerate(L) if (x^y)&(1<<j)}
    index={v:k for k,v in label.items()}
    def key(h):return tuple(sorted((i,v) for i,v in h.items() if v))
    def desc(h):return ' '.join(f'{label[i]}{v:+.12g}' for i,v in key(h)) or 'linear'
    def spread(h):
        a=[h.get(i,0.) for i in label]
        return (max(a)-min(a))/4
    def parse(s):return {} if s=='linear' else {index[z[:2]]:float(z[2:]) for z in s.split()}
    special=demo or (x,y) in [(14977,16513),(14979,16515),(16001,17537)]
    unresolved=(x,y)==(31581,20765)
    N,K,J,Q=(4,1,3,8) if demo else (D['grid'],D['angles'],D['refine'],D['time'])
    out=defaultdict(list);cache={}
    def add(table,**row):out[table].append(dict(x=x,y=y,**row))
    def test(h,n=Q):
        k=key(h),n
        if k not in cache:
            status='covered';gap=1.;peak=0.;why='none'
            for m,model in models.items():
                a,c=screen(model,x,y,h,n)
                if a=='failed':status='failed';why=m;break
                if a=='unresolved':status=a;why=m
                gap=min(gap,min(v[1][1]-v[1][0] for v in c.values()))
                peak=max(peak,max(v[2] for v in c.values()))
            cache[k]=(status,gap if status!='failed' else -1,peak if status!='failed' else -1,why)
        return cache[k]
    # Compare every archived decision on the original temporal grid.
    for r in old:
        h=parse(r['schedule']);s,g,p,w=test(h,128)
        add('replay',trial=int(r['trial']),schedule=desc(h),previous=r['status'],status=s,model=w)
        need(r['status']!='covered' or s=='covered','lost v114 coverage')
        need(r['status']!='failed' or s!='covered','contradictory rejection')
    rays={}
    def ray(h):
        if h:
            a=max(map(abs,h.values()));v={i:s/a for i,s in h.items() if s}
            rays[key(v)]=v
    for i in label:
        for sign in (-1,1):ray({i:sign})
    for r in old:
        if r['status']=='covered' or unresolved:ray(parse(r['schedule']))
    if special:
        for partner in ('CF','EF'):
            for j in range(K+1):
                for a,b in [(1,j/K),(j/K,1)]:ray({index['DE']:a,index[partner]:-b})
    best=None
    for d in rays.values():
        path=desc(d);values={}
        def sample(r):
            if r not in values:
                h={i:r*s for i,s in d.items()}
                s,g,p,w=test(h)
                if s=='unresolved':s,g,p,w=test(h,128)
                values[r]=(s,g,p,w)
            return values[r][0]
        def split(l,r,n):
            if n and sample(l)!=sample(r):
                m=(l+r)/2;sample(m)
                split(l,m,n-1);split(m,r,n-1)
        for j in range(N+1):sample(j/N)
        for j in range(N):split(j/N,(j+1)/N,J)
        winners=sorted(r for r in values if sample(r)=='covered')
        first=-1;cost=-1;last=-1;g=p=-1
        for r in winners:
            h={i:r*s for i,s in d.items()}
            s,g,p,w=test(h,128)
            values[r]=(s,g,p,w)
            if s!='covered':continue
            first=r;cost=spread(h);last=max((q for q in values if q<r and sample(q)=='failed'),default=-1)
            score=(cost,len(key(h)),p,desc(h))
            if best is None or score<best[0]:best=(score,h,g,p)
            break
        for r,(s,gg,pp,w) in sorted(values.items()):
            add('scan',ray=path,radius=r,spread=r*spread(d),status=s,gap=gg,peak=pp,model=w)
        seq=[sample(r) for r in sorted(values)]
        add('frontier',ray=path,first=first,previous_fail=last,spread=cost,
            runs=sum(s=='covered' and (not j or seq[j-1]!='covered') for j,s in enumerate(seq)),uncertain=seq.count('unresolved'),tested=len(seq))
    def profiles(h,role):
        result={}
        for name,model in models.items():
            n=32 if demo else D['comparison']
            c=[]
            for j in range(n+1):
                t=j/n;v,z,e,f=point(model,x,y,h,t)
                a,b=z if e>=0 else (-1,-1)
                add('profiles',role=role,model=name,t=t,p1=a,p2=b,error=e)
                c.append((a,b))
            result[name]=c
        return result
    profiles({},'linear')
    if best:profiles(best[1],'best')
    linear=test({},128)[0]
    add('summary',prior=prior,linear=linear,rays=len(rays),schedule=desc(best[1]) if best else 'none',
        spread=best[0][0] if best else -1,gap=best[2] if best else -1,peak=best[3] if best else -1)
    if special:
        for a,b in [(1,1),(.875,1),(1,.875),(.875,.875),(.75,1),(1,.75)]:
            curves=[];states=[]
            for name in ('CF','EF'):
                h={index['DE']:a,index[name]:-b}
                s=test(h,128)[0];states.append(s)
                curves.append(profiles(h,name) if a==b==1 else None)
            for m in models:
                mx=rms=dg=where=-1;verdict='not_compared'
                if states==['covered','covered']:
                    def trace(k,name):
                        if curves[k]:return curves[k][m]
                        h={index['DE']:a,index[name]:-b}
                        return [point(models[m],x,y,h,j/D['comparison'])[1] for j in range(D['comparison']+1)]
                    u,v=trace(0,'CF'),trace(1,'EF')
                    need(all(len(z)==2 and z[0]>=0 for z in u+v),'trace')
                    diff=[max(abs(i-j) for i,j in zip(c,d)) for c,d in zip(u,v)]
                    need(max(diff[0],diff[-1])<1e-10,'endpoint identity')
                    mx=max(diff);where=diff.index(mx)/(len(diff)-1)
                    rms=math.sqrt(sum((i-j)**2 for c,d in zip(u,v) for i,j in zip(c,d))/(2*len(u)))
                    dg=max(abs((c[1]-c[0])-(d[1]-d[0])) for c,d in zip(u,v))
                    verdict='within_tolerance' if mx<=D['equivalence_tol'] else 'distinct'
                add('partners',advance=a,delay=b,model=m,CF=states[0],EF=states[1],max_delta=mx,rms=rms,gap_delta=dg,t_max=where,verdict=verdict)
    if demo:
        add('replay',trial=0,schedule='linear',previous=prior,status=linear,model='toy')
        if prior=='failed':need(linear=='failed' and best and best[0][0]>0,'synthetic recovery')
        else:need(best[0][0]==0 and out['partners'][0]['verdict']=='distinct','synthetic distinction')
    print('V115 DONE',x,y,out['summary'][0],flush=True)
    return dict(out)
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--self-test',action='store_true');parser.add_argument('--out-dir',type=Path)
    opt=parser.parse_args();demo=opt.self_test
    o=opt.out_dir or Path('population_geometry_v115'+('_selftest' if demo else ''))
    need(not o.exists(),'choose an unused output path')
    jobs=toy() if demo else load()
    out=defaultdict(list)
    workers=1 if demo else D['workers']
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for part in pool.map(run,jobs):
            for name,rows in part.items():out[name].extend(rows)
    o.mkdir(parents=True)
    for name,rows in out.items():
        with (o/(name+'.csv')).open('w',newline='',encoding='utf8') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    from report115 import export
    export(o,out,D,dict(synthetic=demo,python=platform.python_version(),design=sha(CFG),parent=None if demo else D['v114'],workers=workers,rows={k:len(v) for k,v in out.items()}))
    print('V115 COMPLETE',o)
if __name__=='__main__':main()
