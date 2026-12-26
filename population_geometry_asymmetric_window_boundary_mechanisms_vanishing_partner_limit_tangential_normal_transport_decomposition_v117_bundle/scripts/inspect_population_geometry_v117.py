#!/usr/bin/env python3
"""VM entry point. See README for the timing protocol."""
import argparse,csv,hashlib,heapq,itertools,json,math,platform
from collections import defaultdict,deque
from functools import reduce
from operator import and_
from pathlib import Path
R=Path(__file__).resolve().parents[1]
P=R/'inputs/population_geometry_v116'
CFG=R/'design117.json'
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
    verify(P,D['v116']);verify(V,D['v110'])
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
def edge(job):
    L,M,x,y,ray,side,inside,outside,demo=job
    tag=dict(x=x,y=y,ray=ray,side=side)
    d={1<<L.index(a[:2]):float(a[2:]) for a in ray.split()}
    results=[]
    for name,m in M.items():
        def probe(a):
            h={i:a*v for i,v in d.items()}
            return h,*screen(m,x,y,h,128)
        h,s,c=probe(inside);need(s=='covered','inside replay')
        h,s,c=probe(outside)
        if s!='failed':
            results.append(dict(**tag,model=name,kind='inactive' if s=='covered' else 'uncertain',t=-1,p=-1,count=-1,residual=-1,slope=-1,curvature=-1,transverse=-1))
            continue
        bad=[t for t,q in c.items() if q[2]<0]
        t=min(bad);anchor=0 if t<=.5 else 1
        # Find a valid sample adjacent to the failed region.
        valid=[v for v,q in c.items() if q[2]>=0]
        if valid:anchor=min(valid,key=lambda v:abs(v-t))
        left=anchor;right=t
        for _ in range(40):
            mid=(left+right)/2
            if point(m,x,y,h,mid)[2]>=0:left=mid
            else:right=mid
        u=(left+right)/2
        v=curve(m[0],x,y,h,u,u)
        deriv=[(q,q*k) for q,k in v if q*k]
        def norm(z,p):
            a,b=val(z,p);return a/b if b else 0
        p=min([0.,1.,*isolate(deriv)[0]],key=lambda z:abs(norm(v,z)))
        a=norm(v,p);b=norm(deriv,p);f=norm([(q,q*k) for q,k in deriv],p)
        den=val(v,p)[1]
        speed=math.fsum(k*math.exp(q*p)*(int(bool(y&i))-int(bool(x&i)))*(1+h.get(i,0)*(1-2*u)) for i,(q,k) in m[0].items())/den
        n=len(c[t][1]);kind='uncertain'
        if abs(a)<1e-8 and abs(speed)>1e-10:
            if p in (0.,1.) and abs(b)>1e-8 and n in (1,3):kind='p0' if p==0 else 'p1'
            elif 1e-8<p<1-1e-8 and abs(b)<1e-8 and abs(f)>1e-8 and n in (0,4):kind='interior_fold'
        results.append(dict(**tag,model=name,kind=kind,t=u,p=p,count=n,residual=a,slope=b,curvature=f,transverse=speed))
    active={r['kind'] for r in results}-{'inactive'}
    kind=next(iter(active)) if len(active)==1 else 'mixed' if active else 'unconfirmed'
    return dict(events=results,boundaries=[dict(**tag,inside=inside,outside=outside,kind=kind,active=sum(r['kind']!='inactive' for r in results))])
def partner(job):
    L,M,x,y,k,r,demo=job
    de=1<<L.index('DE');other=1<<L.index(k)
    tag=dict(x=x,y=y,partner=k,ratio=r)
    cache={}
    def test(a,dense=False):
        if a not in cache or (dense and not cache[a]['dense']):
            v=judge(M,x,y,{de:a,other:-a*r},128 if dense else (8 if demo else 32))
            cache[a]=dict(**v,dense=int(dense))
        return cache[a]['status']
    # At p=0,1 the signed sum equals (1-t)A+tB+a*t*(1-t)*C.
    # A,B>0 give a strict upper limit when C<0.
    cuts=[]
    for name,(terms,sign,ref) in M.items():
        for p in (0,1):
            A=sign*val(curve(terms,x,y,{},0,0),p)[0];B=sign*val(curve(terms,x,y,{},1,1),p)[0]
            C=sign*math.fsum(terms[i][1]*math.exp(terms[i][0]*p)*(int(bool(y&i))-int(bool(x&i)))*v for i,v in [(de,1),(other,-r)])
            need(min(A,B)>0,'endpoint signs')
            if C<0:cuts.append(((math.sqrt(A)+math.sqrt(B))**2/(-C),name,p))
    cap,model,boundary=min(cuts,default=(2,'none',-1))
    top=min(cap,1.);N=8 if demo else 128
    nodes={j*top/N for j in range(N+1)}
    nodes.update(top*(1-2**(-i)) for i in range(4,9 if demo else 24))
    if not demo:nodes.update(j/4096 for j in range(2048,2561) if j/4096<top)
    nodes=sorted(nodes)
    def refine(l,h,d):
        if d and test(l)!=test(h):
            m=(l+h)/2;test(m);refine(l,m,d-1);refine(m,h,d-1)
    for a,b in itertools.pairwise(nodes):refine(a,b,3 if demo else 10)
    hits=[]
    for seq in (sorted(cache),sorted(cache,reverse=True)):
        for a in seq:
            if test(a)=='covered' and test(a,True)=='covered':
                hits.append(a);break
    lo,hi=hits if hits else (-1,-1)
    need(not hits or hi<cap,'analytic boundary conflict')
    return dict(limit=[dict(**tag,cap=cap if cuts else -1,model=model,boundary=boundary,first=lo,last=hi,
      spread=lo*(1+r)/4 if hits else -1,uncertain=sum(q['status']=='unresolved' for q in cache.values()),tested=len(cache))],
      probes=[dict(**tag,advance=a,**v) for a,v in sorted(cache.items())])
def project(a,b,n,frame):
    center={'CF':a,'EF':b,'mid':[((i+k)/2,(j+l)/2) for (i,j),(k,l) in zip(a,b)]}[frame]
    rows=[]
    for j,((p,q),(u,v)) in enumerate(zip(a,b)):
        i=max(0,j-1);k=min(n,j+1)
        dx,dy=[center[k][z]-center[i][z] for z in range(2)]
        norm=math.hypot(dx,dy);x=p-u;y=q-v;dist=math.hypot(x,y)
        if norm<1e-13:rows.append((j/n,dist,None,None));continue
        t=(x*dx+y*dy)/norm;w=(y*dx-x*dy)/norm
        need(abs(math.hypot(t,w)-dist)<1e-12,'orthogonal projection')
        rows.append((j/n,dist,t,w))
    return rows
def transport(records,demo):
    groups=defaultdict(list)
    for r in records:groups[int(r['x']),int(r['y']),r['model'],r['mode']].append(r)
    out=defaultdict(list)
    for (x,y,m,mode),g in groups.items():
        g.sort(key=lambda r:float(r['position']))
        if mode!='time':continue
        for n in ([16,32,64] if demo else D['grids']):
            z=g[::(len(g)-1)//n];need(len(z)==n+1,'grid')
            c,d=[[(float(v[k+'1']),float(v[k+'2'])) for v in z] for k in ('cf','ef')]
            for axis,a,b in [('time',c,d),('arc',align(c)[0],align(d)[0])]:
                if not demo and n==1024:
                    parent=groups[x,y,m,axis]
                    need(len(parent)==n+1 and all(abs(row[i]-float(parent[j][k+str(i+1)]))<1e-10 for k,trace in [('cf',a),('ef',b)] for j,row in enumerate(trace) for i in (0,1)),'v116 profile')
                for frame in ('mid','CF','EF'):
                    tag=dict(x=x,y=y,model=m,mode=axis,n=n,frame=frame)
                    rows=project(a,b,n,frame);valid=[r for r in rows if r[2]!=None]
                    need(valid,'all frames singular')
                    energy=lambda i:math.fsum(r[i]**2*(.5 if r[0] in (0,1) else 1) for r in valid)
                    total=energy(1);pt=max(valid,key=lambda r:abs(r[2]));pn=max(valid,key=lambda r:abs(r[3]))
                    out['transport'].append(dict(**tag,normal_share=energy(3)/total if total else -1,t_peak=abs(pt[2]),t_at=pt[0],n_peak=abs(pn[3]),n_at=pn[0],skipped=len(rows)-len(valid)))
                    if n==(64 if demo else 1024):
                        out['profiles'].extend(dict(**tag,position=s,distance=h,tangent=t,normal=w) for s,h,t,w in rows)
    return out
def run(demo):
    if demo:
        (L,M,x,y,*_),(L2,M2,b,c,*_)=toy()
        jobs=[(L,M,x,y,'AB-1',side,i,o,True) for side,i,o in [('opening',.29,.28),('closing',.625,.635)]]
        records=[]
        for j in range(65):
            t=j/64
            cf,ef=[point(M2['toy'],b,c,{1:1,k:-1},t)[1] for k in (8,32)]
            records.append(dict(x=b,y=c,model='toy',mode='time',position=t,cf1=cf[0],cf2=cf[1],ef1=ef[0],ef2=ef[1]))
    else:
        L,M=load();x,y=D['target'];jobs=[]
        for r in read(P,'windows'):
            need(r['verified']==r['interior_ok']=='1','archived window')
            for side,k in [('opening','lower_out'),('closing','upper_out')]:
                jobs.append((L,M,int(r['x']),int(r['y']),r['ray'],side,float(r[side]),float(r[k]),False))
        need(len(jobs)==148,'coverage')
        records=list(read(P,'profiles'))
    out=transport(records,demo)
    if not demo:need(len(out['transport'])==162,'transport coverage')
    dirs=[(L,M,x,y,k,r,demo) for k in ('CF','EF') for r in ([0,.01,.125] if demo else D['ratios'])]
    with ProcessPoolExecutor(max_workers=1 if demo else D['workers']) as pool:
        for fn,z in [(edge,jobs),(partner,dirs)]:
            for j,d in enumerate(pool.map(fn,z),1):
                for name,rows in d.items():out[name].extend(rows)
                if j%5==0 or j==len(z):print('V117',fn.__name__,j,'/',len(z),flush=True)
    zero=[r for r in out['limit'] if r['ratio']==0]
    need(len(zero)==2 and all(zero[0][k]==zero[1][k] for k in ('first','last','spread','cap')),'DE only')
    if demo:need([r['kind'] for r in out['boundaries']]==['interior_fold','p1'],'toy edges')
    return out
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--self-test',action='store_true');parser.add_argument('--out-dir',type=Path)
    opt=parser.parse_args();demo=opt.self_test
    o=opt.out_dir or Path('population_geometry_v117'+('_selftest' if demo else ''))
    need(not o.exists(),'choose an unused output path')
    out=run(demo);o.mkdir(parents=True)
    for name,rows in out.items():
        with (o/(name+'.csv')).open('w',newline='',encoding='utf8') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    from report117 import export
    export(o,out,D,dict(synthetic=demo,python=platform.python_version(),design=sha(CFG),parent=None if demo else D['v116'],workers=1 if demo else D['workers'],rows={k:len(v) for k,v in out.items()}))
    print('V117 COMPLETE',o)
if __name__=='__main__':main()
