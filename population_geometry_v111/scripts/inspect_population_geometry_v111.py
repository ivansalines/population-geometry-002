#!/usr/bin/env python3
"""VM entry point for Population Geometry v111. Standard library only."""
import argparse, csv, hashlib, itertools, json, math, platform, sys
from pathlib import Path
from collections import defaultdict
from functools import reduce
from operator import and_
R=Path(__file__).resolve().parents[1]
P=R/'inputs/population_geometry_v110'
D=json.loads((R/'design111.json').read_text())
NAMES=[''.join(x) for x in itertools.combinations('ABCDEF',2)]
MODELS=D['models']
def need(ok,msg):
    if not ok: raise ValueError(msg)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def read(n):
    with (P/(n+'.csv')).open(encoding='utf8',newline='') as f: yield from csv.DictReader(f)
def names(mask,labels):
    return '+'.join(k for i,k in enumerate(labels) if mask&(1<<i)) or 'none'
def load():
    mf=P/'output_sha256.txt'
    need(sha(mf)==D['parent_manifest'],'v110 identity')
    for line in mf.read_text().splitlines():
        h,f=line.split(maxsplit=1);need(sha(P/f)==h,f)
    full=(1<<len(NAMES))-1
    stable={c:{} for c in D['cases']}
    for r in read('stable'):
        k=int(r['mask']);g=stable[r['case']]
        need(k not in g and r['members']==names(k,NAMES) and int(r['size'])==k.bit_count(),'stable key')
        need(int(r['passes'])==3 and int(r['flags'])==0,'qualification')
        g[k]=r
    p0={(r['case'],r['model'],int(r['event'])):float(r['p']) for r in read('events')}
    seen=set();count=defaultdict(int);detail=defaultdict(list)
    for r in read('supports'):
        c,m,k=r['case'],r['model'],int(r['mask'])
        need(c in stable and m in MODELS and 1<=k<=full and (c,m,k) not in seen,'support key')
        seen.add((c,m,k))
        if r['matches']=='1':
            count[c,k]+=1
            if k in stable[c]:
                p=[float(r['p1']),float(r['p_last'])]
                need(0<p[0]<p[1]<1 and r['near']=='0' and r['count']=='2','crossings')
                dev=[p[j-1]-p0[c,m,j] for j in (1,2)]
                need(abs(max(map(abs,dev))-float(r['error']))<1e-12,'root error')
                detail[c,k].extend((abs(d),m,i+1,d) for i,d in enumerate(dev))
    need(len(seen)==196602,'support coverage')
    for c,g in stable.items():
        need(set(g)=={k for k in range(1,full+1) if count[c,k]==3},'stable census')
        for k,r in g.items():
            need(abs(max(detail[c,k])[0]-float(r['worst']))<1e-12,'cost mismatch')
    return stable,detail
def parents(k,full):
    absent=full^k
    while absent:
        bit=absent&-absent
        yield k|bit
        absent-=bit
def children(k):
    bits=k
    while bits:
        bit=bits&-bits
        yield k^bit
        bits-=bit
def solve(cost,full):
    need(cost[full]==0 and all(0<=x<=1 for x in cost.values()),'costs')
    peak={full:0.};prev={full:0}
    for k in sorted(cost,reverse=True):
        if k==full:continue
        upstream=[p for p in parents(k,full) if p in peak]
        if upstream:
            p=min(upstream,key=lambda x:(peak[x],x))
            prev[k]=p;peak[k]=max(peak[p],cost[k])
    return peak,prev
def chain(k,prev):
    path=[]
    while k:
        path.append(k);k=prev[k]
    return path[::-1]
def counts(cost,full,tol):
    # Independent forward propagation from the undeleted set.
    n={full:1}
    for k in sorted(cost,reverse=True):
        if k in n:
            for j in children(k):
                if cost.get(j,math.inf)<=tol:n[j]=n.get(j,0)+n[k]
    return n
def fixture():
    # Five artificial labels with multiple deletion orders and nonmonotone costs.
    return {31:0.,15:.12,23:.04,7:.02,11:.08,19:.03,3:.006,24:.0005,12:.0001,9:.009,1:.008}
def test():
    # Enumerate every toy deletion order independently.
    for cost in [fixture(),{15:0.,7:.3,11:.2,3:.5,1:.1,8:.4},{7:0.,3:.5,5:.5,1:.5}]:
        full=max(cost);paths=defaultdict(list)
        def walk(k,v):
            paths[k].append(v)
            for i in range(full.bit_length()):
                if k>>i&1 and k-(1<<i) in cost:walk(k-(1<<i),max(v,cost[k-(1<<i)]))
        walk(full,0.)
        b,p=solve(cost,full)
        need(b=={k:min(x) for k,x in paths.items()},'toy minimax')
        for t in sorted(set(cost.values())|set(D['tolerances'])):
            need(counts(cost,full,t)=={k:sum(v<=t for v in x) for k,x in paths.items() if min(x)<=t},'toy counts')
        for k in b:need(max(cost[x] for x in chain(k,p))==b[k],'toy path')
def analysis(case,cost,labels,detail,out):
    full=(1<<len(labels))-1
    nm=lambda k:names(k,labels)
    peak,prev=solve(cost,full)
    targets=set()
    bysize=defaultdict(list)
    for k in sorted(cost,reverse=True):
        bysize[k.bit_count()].append(k)
        _,model,root,dev=max(detail[case,k])
        out['nodes'].append(dict(case=case,mask=k,members=nm(k),size=k.bit_count(),error=cost[k],reachable=int(k in peak),
            peak=peak.get(k,-1),excess=peak[k]-cost[k] if k in peak else -1,predecessor=prev.get(k,-1),
            model=model,root=root,signed_error=dev,terminal=int(k in peak and not any(h in cost for h in children(k)))))
    def finalkey(k):return cost[k],k
    def pathkey(k):return peak[k],cost[k],k
    for n,g in sorted(bysize.items(),reverse=True):
        candidates=[k for k in g if k in peak]
        a=min(g,key=finalkey)
        b=min(candidates,key=finalkey,default=0);h=min(candidates,key=pathkey,default=0)
        targets.update([b,h])
        out['frontier'].append(dict(case=case,size=n,stable=len(g),reachable=len(candidates),any_mask=a,any_error=cost[a],
            end_mask=b,end_error=cost.get(b,-1),end_peak=peak.get(b,-1),optimal_mask=h,min_peak=peak.get(h,-1),
            optimal_error=cost.get(h,-1),gap=peak[h]-cost[b] if h else -1))
    for tol in D['tolerances']:
        ways=counts(cost,full,tol)
        need(set(ways)=={k for k in peak if peak[k]<=tol},'threshold cross-check')
        a=min(k.bit_count() for k in cost if cost[k]<=tol)
        b=min(k.bit_count() for k in peak if cost[k]<=tol)
        n=min(k.bit_count() for k in ways)
        ends=sorted([k for k in ways if k.bit_count()==n],key=pathkey)
        core=reduce(and_,ends)
        best=ends[0];targets.add(best)
        total=sum(ways[k] for k in ends)
        # Backward suffix counts restrict the corridor to deepest destinations.
        tails={k:1 for k in ends}
        for k in sorted(ways):
            if k in tails:
                for p in parents(k,full):
                    if p in ways:tails[p]=tails.get(p,0)+tails[k]
        need(tails[full]==total,'forward/backward count')
        for size in range(n,len(labels)+1):
            level=[k for k in tails if k.bit_count()==size]
            need(sum(ways[k]*tails[k] for k in level)==total,'layer count')
            out['corridor'].append(dict(case=case,tolerance=tol,size=size,states=len(level),common=nm(reduce(and_,level)),
              mandatory_mask=level[0] if len(level)==1 else 0,paths=total))
        for k in ends:
            out['endpoints'].append(dict(case=case,tolerance=tol,mask=k,members=nm(k),size=n,paths=ways[k],error=cost[k],peak=peak[k]))
        for i,label in enumerate(labels):
            bit=1<<i
            free=[k for k in peak if not k&bit]
            first=min(free,key=pathkey,default=0)
            out['core'].append(dict(case=case,tolerance=tol,term=label,required=int(bool(core&bit)),
                endpoint_hits=sum(bool(k&bit) for k in ends),path_hits=sum(ways[k] for k in ends if k&bit),
                escape_peak=peak.get(first,-1),escape_mask=first))
        out['criteria'].append(dict(case=case,tolerance=tol,any_size=a,end_size=b,path_size=n,endpoints=len(ends),paths=total,
            core=nm(core),core_size=core.bit_count(),chosen=best,peak=peak[best],error=cost[best]))
    for target in sorted(targets-{0}):
        seq=chain(target,prev)
        need(seq[0]==full and max(cost[k] for k in seq)==peak[target],'witness')
        for j,k in enumerate(seq):
            if j:need(k in children(seq[j-1]),'deletion')
            out['witness'].append(dict(case=case,target=target,step=j,removed=nm(k^seq[j-1]) if j else 'start',
                size=k.bit_count(),mask=k,members=nm(k),error=cost[k],running_peak=peak[k],bottleneck=int(cost[k]==peak[target])))
    return peak
def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--self-test',action='store_true');arg.add_argument('--out-dir',type=Path)
    opt=arg.parse_args();demo=opt.self_test
    o=opt.out_dir or Path('population_geometry_v111'+('_selftest' if demo else ''))
    need(not o.exists(),'choose an unused output path')
    test();out=defaultdict(list)
    if demo:
        cost=fixture()
        analysis('synthetic',cost,list('ABCDE'),{('synthetic',k):[(v,'toy',1,v)] for k,v in cost.items()},out)
    else:
        stable,detail=load()
        for c,g in stable.items():
            print('V111 CASE',c,len(g),flush=True)
            peak=analysis(c,{k:float(r['worst']) for k,r in g.items()},NAMES,detail,out)
            need(set(peak)=={k for k,r in g.items() if r['nested']=='1'},'v110 reachability')
        old={(r['case'],float(r['tolerance'])):r for r in read('criteria')}
        for r in out['criteria']:
            a=old[r['case'],r['tolerance']]
            need((int(a['size']),int(a['nested_size']))==(r['any_size'],r['end_size']),'v110 comparison')
    o.mkdir(parents=True)
    for name,rows in out.items():
        with (o/(name+'.csv')).open('w',newline='',encoding='utf8') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    for r in out['criteria']:print(json.dumps(r))
    from report111 import export
    export(o,out,dict(synthetic=demo,python=platform.python_version(),design=sha(R/'design111.json'),
        parent=None if demo else D['parent_manifest'],rows={k:len(v) for k,v in out.items()}))
    print('V111 COMPLETE',o)
if __name__=='__main__':main()
