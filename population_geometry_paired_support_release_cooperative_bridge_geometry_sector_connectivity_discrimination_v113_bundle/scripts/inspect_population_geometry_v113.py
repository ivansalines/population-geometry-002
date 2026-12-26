#!/usr/bin/env python3
"""VM entry point. See README for the discrete move definitions."""
import argparse,csv,hashlib,heapq,itertools,json,math,platform
from collections import defaultdict,deque
from functools import reduce
from operator import and_
from pathlib import Path
R=Path(__file__).resolve().parents[1]
P=R/'inputs/population_geometry_v112'
CFG=R/'design113.json'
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
def label(k,L):return '+'.join(t for j,t in enumerate(L) if k&(1<<j)) or 'none'
def bits(x):
    while x:
        b=x&-x;yield b;x-=b
def graph(E,F,arm):
    add=arm in ('return','combined');swap=arm in ('swap','combined')
    G={}
    for k in E:
        inside=list(bits(k));outside=list(bits(F^k))
        a=[k^b for b in inside]
        if add:a.extend(k|b for b in outside)
        if swap:a.extend(k^i^j for i in inside for j in outside)
        G[k]=sorted(x for x in a if x in E)
    return G
def solve(E,G,F):
    B={F:0.};queue=[(0.,F)]
    while queue:
        v,x=heapq.heappop(queue)
        if v!=B[x]:continue
        for y in G[x]:
            u=max(v,E[y])
            if u<B.get(y,math.inf):
                B[y]=u;heapq.heappush(queue,(u,y))
    return B
from continuation import sweep,isolate,evaluate,val
V=R/'inputs/population_geometry_v110'
def load():
    verify(P,D['v112']);verify(V,D['v110'])
    need(json.loads((P/'run_report.json').read_text())['synthetic']==False,'parent')
    L=[''.join(p) for p in itertools.combinations('ABCDEF',2)]
    old={(r['case'],int(r['mask'])):float(r['worst']) for r in read(V,'stable')}
    terms=list(read(V,'terms'));events=list(read(V,'events'));data=list(read(P,'barriers'))
    for c in ('shape4','alt23'):
        E={};parent={};models={}
        for r in data:
            if r['case']!=c:continue
            k=int(r['mask']);E[k]=float(r['error']);parent[k]=float(r['combined'])
            need(E[k]==old.pop((c,k)) and label(k,L)==r['members'],'v110 replay')
        for m in D['models']:
            A={1<<L.index(r['pair']):(float(r['q']),float(r['product'])) for r in terms if (r['case'],r['model'])==(c,m)}
            ref=sorted(float(r['p']) for r in events if (r['case'],r['model'])==(c,m))
            need(len(A)==len(set(q for q,v in A.values()))==15 and len(ref)==2,'model')
            v=sorted(A.values());sign=1 if val(v,0)[0]>0 else -1
            need(0<=evaluate(v,sign,ref)[0]<1e-9,'root replay')
            models[m]=(A,sign,ref)
        yield c,L,E,parent,models
    need(not old,'coverage')
def fixture():
    L=['AB','AC','AD','CD','DF','EF']
    A={1:(0.,2.8),2:(1.,-3.4),4:(2.,1.),8:(.3,.005),16:(.7,-.004),32:(1.3,.002)}
    ref=isolate(sorted(A.values()))[0]
    E={k:evaluate(sorted(v for i,v in A.items() if k&i),1,ref)[0] for k in (63,31,39,7)}
    need(min(E.values())>=0,'fixture')
    yield 'demo',L,E,None,{'toy':(A,1,ref)}
    yield 'offset',L,{k:E[k] for k in (63,7)},None,{'toy':(A,1,ref)}
    yield 'one_sector',L,{k:E[k] for k in (63,31)},None,{'toy':(A,1,ref)}
def groups(G):
    ids={}
    for x in sorted(G):
        if x in ids:continue
        ids[x]=x;stack=[x]
        while stack:
            for y in G[stack.pop()]:
                if y not in ids:ids[y]=x;stack.append(y)
    return ids
def extend(G,edges):
    H={x:list(y) for x,y in G.items()}
    for x,y in edges:H[x].append(y);H[y].append(x)
    return H
def witness(G,E,F,target,p):
    prev={F:0};q=deque([F])
    while q:
        x=q.popleft()
        if x==target:break
        for y in sorted(G[x]):
            if y not in prev and E[y]<=p:prev[y]=x;q.append(y)
    path=[]
    while target:path.append(target);target=prev[target]
    need(max(E[x] for x in path)==p,'peak')
    return path[::-1]
def audit(c,L,E,parent,models,out):
    F=(1<<len(L))-1;G=graph(E,F,'combined');base=solve(E,G,F);ids=groups(G)
    if parent:need(all(base.get(x,-1)==parent[x] for x in E),'v112 barrier replay')
    key=sum(1<<L.index(t) for t in D['pair'])
    off={k for k in E if not k&key};on=set(E)-off
    need(all(k&key==key for k in on) and on==set(base),'sector split')
    print('V113',c,'states',len(E),'opposite',len(off),flush=True)
    controls={};pairs=list(itertools.combinations(bits(F),2))
    for j,(a,b) in enumerate(pairs):
        u=a|b;edges=[(x,x^u) for x in E if x&u==u and x^u in E]
        cross=[(x,y) for x,y in edges if ids[x]!=ids[y]]
        H=extend(G,edges);best=solve(E,H,F) if edges else base
        ncomp=len(set(groups(H).values())) if cross else len(set(ids.values()))
        row=dict(case=c,pair=label(u,L),both=sum(x&u==u for x in E),neither=sum(not x&u for x in E),
            mixed=sum((x&u) in (a,b) for x in E),edges=len(edges),cross=len(cross),
            blocked=sum(x^a not in E and x^b not in E for x,y in edges),components=ncomp,
            reached=len(best),opposite=len(off&best.keys()),minimum=min(x.bit_count() for x in best),
            improved=sum(best[x]<base[x] for x in base),peak=min((v for x,v in best.items() if x in off),default=-1))
        out['pairs'].append(row);controls[u]=edges
        if u!=key:need(not row['opposite'],'control crossing')
        if j%20==0:print('V113 PAIR',j+1,'/',len(pairs),flush=True)
    direct=controls[key]
    # Retain ALL nearest links per opposite component, even if exact paired release fails.
    nearest=defaultdict(list)
    for y in sorted(off):
        for x in sorted(on):
            d=(x^y).bit_count()-2;g=nearest[ids[y]]
            if not g or d<g[0][0]:g.clear();g.append((d,x,y))
            elif d==g[0][0]:g.append((d,x,y))
    links=[(x,y) for g in nearest.values() for d,x,y in g]
    need(set(direct)=={(x,y) for x,y in links if x^y==key},'direct coverage')
    covered=[]
    for j,(x,y) in enumerate(links):
        if j%10==0:print('V113 CONTINUATION',j+1,'/',len(links),flush=True)
        s=list(sweep(models,x,y,D['intervals']))
        for i,k in ((0,x),(D['intervals'],y)):
            z=[r['error'] for r in s if r['step']==i]
            need(min(z)>=0 and abs(max(z)-E[k])<1e-8,'endpoint replay')
        bad=[r for r in s if r['error']<0]
        status='failed' if bad else 'covered' if all(r['covered'] or not r['step'] for r in s) else 'unresolved'
        if status=='covered':covered.append((x,y))
        out['links'].append(dict(case=c,x=x,y=y,component=ids[y],extra=(x^y).bit_count()-2,
           removed=label(x&~y,L),added=label(y&~x,L),entry=max(base[x],E[y]),status=status,
           sampled_peak=-1 if bad else max(r['error'] for r in s),invalid=len(bad)))
        out['samples'].extend(dict(case=c,x=x,y=y,**r) for r in s)
    arms={'baseline':[],'paired':direct,'all_pairs':sum(controls.values(),[]),'nearest':links,
          'paired_checked':[e for e in covered if e in direct],'nearest_checked':covered}
    for arm,edges in arms.items():
        H=extend(G,edges);B=solve(E,H,F)
        need(all(B[k]<=p for k,p in base.items()),'inclusion')
        for t in D['bounds']:
            live={k for k,p in B.items() if p<=t}
            adj={k:[a for a in H[k] if E[a]<=t] for k in E if E[k]<=t}
            cg=groups(adj)
            need(live=={k for k in cg if cg[k]==cg[F]},'threshold')
            out['limits'].append(dict(case=c,arm=arm,bound=t,components=len(set(cg.values())),
              reached=len(live),opposite=len(off&live),minimum=min(k.bit_count() for k in live)))
        targets=set(D['anchors'])&E.keys()
        if off& B.keys():targets.add(min(off&B.keys(),key=lambda k:(B[k],k)))
        for x in sorted(E):
            out['states'].append(dict(case=c,arm=arm,mask=x,component=ids[x],members=label(x,L),
               sector=int(x in on),error=E[x],peak=B.get(x,-1)))
        for k in sorted(targets&B.keys()):
            for j,x in enumerate(witness(H,E,F,k,B[k])):
                out['paths'].append(dict(case=c,arm=arm,target=k,step=j,mask=x,members=label(x,L),error=E[x],peak=B[k]))
    if c=='demo':need(len(direct)==len(covered)==2,'toy pair')
    if c=='offset':need(not direct and len(links)==1,'toy extra')
    if c=='one_sector':need(not links,'toy null')
def negative_control():
    # Two quadratics in exp(p) with disjoint negative windows.
    A={1:(0.,1.1*1.3),2:(1.,-2.4),4:(2.,1.),8:(0.,2.1*2.3),16:(1.,-4.4),32:(2.,1.)}
    # Combine equal exponents explicitly for this independent control.
    errors=[]
    for t in (0.,.5,1.):
        v=[(float(i),A[1<<i][1]*(1-t)+A[8<<i][1]*t) for i in range(3)]
        errors.append(evaluate(v,1,[.1,.2])[0])
    need(errors[0]>=0 and errors[1]<0 and errors[2]>=0,'hidden loss')
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--self-test',action='store_true');parser.add_argument('--out-dir',type=Path)
    opt=parser.parse_args();demo=opt.self_test
    o=opt.out_dir or Path('population_geometry_v113'+('_selftest' if demo else ''))
    need(not o.exists(),'choose an unused output path')
    negative_control();out=defaultdict(list)
    for data in (fixture() if demo else load()):audit(*data,out)
    o.mkdir(parents=True)
    for name in ['pairs','limits','states','links','samples','paths']:
        rows=out[name]
        with (o/(name+'.csv')).open('w',newline='',encoding='utf8') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    from report113 import export
    export(o,out,D,dict(synthetic=demo,python=platform.python_version(),design=sha(CFG),parent=None if demo else D['v112'],rows={k:len(v) for k,v in out.items()}))
    print('V113 COMPLETE',o)
if __name__=='__main__':main()
