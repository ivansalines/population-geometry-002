#!/usr/bin/env python3
"""VM entry point. See README for the discrete move definitions."""
import argparse,csv,hashlib,heapq,itertools,json,math,platform
from collections import defaultdict,deque
from functools import reduce
from operator import and_
from pathlib import Path
R=Path(__file__).resolve().parents[1]
P=R/'inputs/population_geometry_v111'
CFG=R/'design112.json'
D=json.loads(CFG.read_text())
ARMS=D['arms']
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
def load():
    verify(P,D['parent'])
    prev=json.loads((P/'run_report.json').read_text())
    need(not prev['synthetic'],'synthetic parent')
    V=R/'inputs/population_geometry_v110'
    verify(V,prev['parent'])
    L=[''.join(t) for t in itertools.combinations('ABCDEF',2)]
    old={}
    for r in read(V,'stable'):
        key=(r['case'],int(r['mask']))
        need(key not in old and int(r['passes'])==3 and int(r['flags'])==0,'v110 eligibility')
        old[key]=float(r['worst'])
    bank={c:{} for c in D['cases']}
    for r in read(P,'nodes'):
        c,k=r['case'],int(r['mask'])
        need(k not in bank[c] and 0<k<=32767 and r['members']==label(k,L) and k.bit_count()==int(r['size']),'key')
        need(old.pop((c,k))==float(r['error']),'cost mismatch')
        bank[c][k]=r
    need(not old and sum(map(len,bank.values()))==prev['rows']['nodes'],'parent coverage')
    checks={(r['case'],float(r['tolerance'])):r for r in read(P,'criteria')}
    return L,bank,checks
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
def bfs(E,G,F,bound,strict=False):
    if (strict and E[F]>=bound) or E[F]>bound:return {},{},{}
    prev={F:0};dist={F:0};ways={F:1};q=deque([F])
    while q:
        x=q.popleft()
        for y in G[x]:
            if E[y]>bound or (strict and E[y]==bound):continue
            if y not in prev:
                prev[y]=x;dist[y]=dist[x]+1;ways[y]=0;q.append(y)
            if dist[y]==dist[x]+1:ways[y]+=ways[x]
    return prev,dist,ways
def components(G,allowed,arm):
    # With no insertion any strongly connected component stays on one size.
    remaining=set(allowed);out=[]
    for seed in sorted(allowed):
        if seed not in remaining:continue
        remaining.remove(seed);q=[seed]
        for x in q:
            for y in G[x]:
                if y in remaining and (arm in ('return','combined') or y.bit_count()==x.bit_count()):
                    q.append(y);remaining.remove(y)
        out.append(q)
    return out
def move(a,b):
    if a==0:return 'start'
    return 'exchange' if a&~b and b&~a else ('delete' if a&~b else 'insert')
def fixture():
    # Deliberately artificial. Mask 5 requires a temporary insertion or a swap.
    return {31:0.,30:.08,29:.40,28:.04,27:.015,26:.018,25:.02,24:.02,23:.21,22:.04,21:.006,20:.006,19:.032,18:.02,17:.009,15:.14,14:.12,13:.009,12:.005,10:.09,9:.016,7:.12,5:.002,4:.045,3:.025}
def test():
    # Independent all-pairs minimax on synthetic data.
    for E in [fixture(),{15:0.,14:.1,13:.3,12:.06,9:.04,3:.01},{7:0.,3:.2,5:.2,4:.0,1:.01},{15:0.,14:.2,12:.2,5:.1,1:.1}]:
        F=max(E)
        for arm in ARMS:
            G=graph(E,F,arm);B=solve(E,G,F);d={}
            for a,b in itertools.product(E,repeat=2):
                counts=((a&~b).bit_count(),(b&~a).bit_count())
                ok=counts==(1,0) or (counts==(0,1) and arm in ['return','combined']) or (counts==(1,1) and arm in ['swap','combined'])
                need(ok==(b in G[a]),'synthetic moves')
                d[a,b]=max(E[a],E[b]) if ok or a==b else math.inf
            for k in E:
                for a,b in itertools.product(E,repeat=2):d[a,b]=min(d[a,b],max(d[a,k],d[k,b]))
            for a in E:need(d[F,a]==B.get(a,math.inf),'synthetic minimax')
            for t in set(E.values()):
                live={x for x in E if E[x]<=t}
                for g in components(G,live,arm):
                    need(set(g)=={x for x in live if max(d[x,g[0]],d[g[0],x])<=t},'component')
def audit(c,L,E,anchors,out,old=None,checks=None):
    F=(1<<len(L))-1
    need(E[F]==0 and all(0<=e<=1 for e in E.values()),'costs')
    need(set(anchors)<=set(E),'anchors')
    graphs={a:graph(E,F,a) for a in ARMS}
    B={a:solve(E,graphs[a],F) for a in ARMS}
    base=B['delete']
    if old is not None:
        for x,r in old.items():
            need(base.get(x,-1)==float(r['peak']) and (x in base)==bool(int(r['reachable'])),'v111 minimax')
    for a,b in [('delete','return'),('delete','swap'),('return','combined'),('swap','combined')]:
        need(all(B[b].get(x,math.inf)<=e for x,e in B[a].items()),'move inclusion')
    selected=set(anchors)
    for x in E:
        out['barriers'].append(dict(case=c,mask=x,members=label(x,L),size=x.bit_count(),error=E[x],
          **{a:B[a].get(x,-1) for a in ARMS},
          gain=base[x]-B['combined'][x] if x in base else -1,
          exchange_gain=B['return'][x]-B['combined'][x] if x in B['return'] else -1))
    for arm in ARMS:
        G=graphs[arm];b=B[arm]
        for n in sorted({x.bit_count() for x in E},reverse=True):
            group=[x for x in E if x.bit_count()==n]
            x=min(group,key=lambda x:(E[x],x));selected.add(x)
            h=[y for y in group if y in b];target=min(h,key=lambda y:(b[y],E[y],y),default=0)
            if target:selected.add(target)
            out['frontier'].append(dict(case=c,arm=arm,size=n,stable=len(group),reachable=len(h),best_final=x,
                final_error=E[x],final_peak=b.get(x,-1),best_path=target,min_peak=b.get(target,-1),path_error=E.get(target,-1)))
        for t in D['bounds']:
            prev,dist,ways=bfs(E,G,F,t)
            live={x for x in E if E[x]<=t}
            need(set(prev)=={x for x in b if b[x]<=t},'threshold consistency')
            groups=components(G,live,arm)
            rootgroup=next(g for g in groups if F in g)
            if arm in ('return','combined'):need(set(rootgroup)==set(prev),'connectivity')
            for g in groups:
                out['components'].append(dict(case=c,arm=arm,bound=t,component=g[0],states=len(g),contains_full=int(F in g),
                  from_full=int(g[0] in prev),smallest=min(x.bit_count() for x in g),largest=max(x.bit_count() for x in g)))
            n=min(x.bit_count() for x in prev);ends=sorted(x for x in prev if x.bit_count()==n)
            w=min(ends,key=lambda x:(b[x],E[x],x));selected.add(w)
            core=label(reduce(and_,ends),L)
            if arm=='delete' and checks is not None:
                v=checks[c,t]
                need((n,len(ends),core,sum(ways[x] for x in ends))==(int(v['path_size']),int(v['endpoints']),v['core'],int(v['paths'])),'v111 bound')
            out['thresholds'].append(dict(case=c,arm=arm,bound=t,eligible=len(live),reachable=len(prev),components=len(groups),
              root_component=len(rootgroup),minimum=n,endpoints=len(ends),core=core,chosen=w,peak=b[w],error=E[w],
              first_moves=sum(E[y]<=t for y in G[F]),without_DE=int(any('DE' not in label(x,L).split('+') for x in prev)) if 'DE' in L else -1))
            for x in ends:out['endpoints'].append(dict(case=c,arm=arm,bound=t,mask=x,members=label(x,L),error=E[x],peak=b[x],moves=dist[x],shortest=str(ways[x])))
        for i,k in enumerate(L):
            y=min((x for x in b if not x&(1<<i)),key=lambda x:(b[x],E[x],x),default=0)
            if k=='DE' and y:selected.add(y)
            out['escape'].append(dict(case=c,arm=arm,term=k,mask=y,peak=b.get(y,-1)))
    # Exact shortest witness at each selected target's optimum peak.
    for arm in ARMS:
        G=graphs[arm];b=B[arm]
        for p in sorted({b[x] for x in selected if x in b}):
            prev,dist,ways=bfs(E,G,F,p);lower,_,_=bfs(E,G,F,p,True)
            for x in sorted(k for k in selected if b.get(k)==p):
                need(x in prev and x not in lower,'strict sublevel')
                path=[];y=x
                while y:path.append(y);y=prev[y]
                path.reverse();need(path[0]==F and max(E[y] for y in path)==p,'witness peak')
                inserts=exchanges=blocked=0
                for j,y in enumerate(path):
                    a=path[j-1] if j else 0
                    if j:need(y in G[a],'edge')
                    op=move(a,y);inserts+=op=='insert';exchanges+=op=='exchange'
                    lo=hi=-1;serial='none'
                    if op=='exchange':
                        lo=E.get(a&y,-1);hi=E.get(a|y,-1)
                        serial=('both' if 0<=lo<=p and 0<=hi<=p else 'delete_first' if 0<=lo<=p else 'insert_first' if 0<=hi<=p else 'blocked')
                        blocked+=serial=='blocked'
                    out['witness'].append(dict(case=c,arm=arm,target=x,step=j,op=op,removed=label(a&~y,L),added=label(y&~a,L) if j else 'none',
                        mask=y,members=label(y,L),size=y.bit_count(),error=E[y],at_peak=int(E[y]==p),intersection_error=lo,union_error=hi,serial=serial))
                if arm=='combined' and B['return'].get(x,math.inf)>p:need(blocked>0,'unexplained exchange gain')
                out['routes'].append(dict(case=c,arm=arm,target=x,members=label(x,L),size=x.bit_count(),anchor=int(x in anchors),
                  peak=p,error=E[x],moves=dist[x],shortest=str(ways[x]),insertions=inserts,exchanges=exchanges,blocked=blocked,below=len(lower)))
        print('V112',c,arm,len(b),'reachable',flush=True)
def main():
    arg=argparse.ArgumentParser(description=__doc__);arg.add_argument('--self-test',action='store_true');arg.add_argument('--out-dir',type=Path)
    opt=arg.parse_args();demo=opt.self_test
    o=opt.out_dir or Path('population_geometry_v112'+('_selftest' if demo else ''))
    need(not o.exists(),'choose an unused output path')
    test();out=defaultdict(list)
    if demo:audit('synthetic',list('ABCDE'),fixture(),[5,3,4,9],out)
    else:
        L,bank,checks=load()
        for c,g in bank.items():audit(c,L,{k:float(r['error']) for k,r in g.items()},D['anchors'][c],out,g,checks)
    o.mkdir(parents=True)
    for name,rows in out.items():
        with (o/(name+'.csv')).open('w',newline='',encoding='utf8') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    for r in out['thresholds']:print(json.dumps(r))
    from report112 import export
    export(o,out,dict(synthetic=demo,python=platform.python_version(),design=sha(CFG),parent=None if demo else D['parent'],rows={k:len(v) for k,v in out.items()}))
    print('V112 COMPLETE',o)
if __name__=='__main__':main()
