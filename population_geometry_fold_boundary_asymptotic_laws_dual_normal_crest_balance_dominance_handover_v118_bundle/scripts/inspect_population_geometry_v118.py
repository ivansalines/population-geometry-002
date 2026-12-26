#!/usr/bin/env python3
"""VM entry point. See README for the timing protocol."""
import argparse,csv,hashlib,heapq,itertools,json,math,platform
from collections import defaultdict,deque
from functools import reduce
from operator import and_
from pathlib import Path
R=Path(__file__).resolve().parents[1]
P=R/'inputs/population_geometry_v117'
CFG=R/'design118.json'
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
    verify(P,D['v117']);verify(V,D['v110'])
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
def solve3(a):
    for j in range(3):
        k=max(range(j,3),key=lambda i:abs(a[i][j]))
        a[j],a[k]=a[k],a[j];u=a[j][j]
        if abs(u)<1e-16:raise ArithmeticError()
        a[j]=[z/u for z in a[j]]
        for k in range(3):
            if k!=j:a[k]=[b-a[k][j]*c for b,c in zip(a[k],a[j])]
    return [r[3] for r in a]
def field(A,x,y,d,p,t,r):
    # F, Fp, Ft, Fr, Fpp, Fpt, Fpr, Ftt, Ftr
    rows=[]
    for i,(q,c) in A.items():
        a=int(bool(i&x));b=int(bool(i&y))-a
        h=d.get(i,0);k=c*math.exp(p*q)
        f=k*(a+b*(t+r*h*t*(1-t)));g=k*b*(1+r*h*(1-2*t));u=k*b*h*t*(1-t)
        rows.append((f,q*f,g,u,q*q*f,q*g,q*u,-2*k*b*r*h,k*b*h*(1-2*t)))
    mass=math.fsum(abs(row[0]) for row in rows)
    return [math.fsum(v)/mass for v in zip(*rows)]
def law(job):
    L,m,tag,t,p,inside,outside,demo=job
    x,y=tag['x'],tag['y'];d={1<<L.index(a[:2]):float(a[2:]) for a in tag['ray'].split()}
    boundary=0.;fold=tag['side']=='opening';power=.5 if fold else 1.
    r=(inside+outside)/2
    def issue(reason):
        return dict(laws=[dict(**tag,status=reason,radius=None,p=None,t=None,residual=None,expected=power,exponent=None,tail=None,prefactor=None,ratio=None,used=0)])
    try:
        for _ in range(25):
            f,b,g,u,h,j,k,l,v=field(m[0],x,y,d,p,t,r)
            err=max(abs(f),abs(b) if fold else abs(p-boundary),abs(g))
            if err<2e-13:break
            dp,dt,dr=solve3([[b,g,u,-f],[h,j,k,-b] if fold else [1.,0.,0.,boundary-p],[j,l,v,-g]])
            p+=dp;t+=dt;r+=dr
            if not (-.1<p<1.1 and -.1<t<1.1 and -.1<r<1.1):return issue('escaped')
        else:return issue('no_convergence')
        if not (0<t<1 and (0<p<1 if fold else abs(p-boundary)<1e-10)):return issue('domain')
        if not min(inside,outside)-1e-9<=r<=max(inside,outside)+1e-9:return issue('outside_bracket')
        if abs(u)<1e-10 or (fold and abs(h)<1e-10) or (not fold and abs(b)<1e-10):return issue('degenerate')
        coeff=2*math.sqrt(-2*u/h) if fold else (1-2*boundary)*u/b
        if coeff<=0:return issue('wrong_direction')
    except (ArithmeticError,ValueError):return issue('singular')
    samples=[];valid=[]
    for a in range(3,10):
        for factor in (1.,.5):
            delta=factor*10**(-a)
            radius=r+(delta if fold else -delta)
            if not 0<radius<1:continue
            _,z,e,flag=point(m,x,y,{i:radius*w for i,w in d.items()},t)
            obs=(z[1]-z[0] if fold else (1-z[1] if boundary else z[0])) if e>=0 else None
            if obs and obs>0:valid.append((delta,obs))
            samples.append(dict(**tag,delta=delta,observed=obs,predicted=coeff*delta**power,roots=len(z),near=int(flag)))
    def fit(vals):
        if len(vals)<3:return None
        a,b=zip(*[(math.log(i),math.log(j)) for i,j in vals]);ma=sum(a)/len(a);mb=sum(b)/len(b)
        return sum((i-ma)*(j-mb) for i,j in zip(a,b))/sum((i-ma)**2 for i in a)
    ratio=valid[-1][1]/(coeff*valid[-1][0]**power) if valid else None
    return dict(laws=[dict(**tag,status='fit' if len(valid)>=6 else 'sparse',radius=r,p=p,t=t,residual=err,expected=power,exponent=fit(valid),tail=fit(valid[-6:]),prefactor=coeff,ratio=ratio,used=len(valid))],scaling=samples)
def crest(z,n):
    def one(lo,hi):
        j=max(range(lo,hi+1),key=lambda i:abs(z[i]))
        if j in (lo,hi):return j/n,z[j],False
        a,b,c=map(abs,z[j-1:j+2]);den=a-2*b+c
        if den>=0:return j/n,z[j],False
        v=.5*(a-c)/den
        return (j+v)/n,math.copysign(b+.25*(c-a)*v,z[j]),True
    a,u,i=one(0,n//2);b,v,j=one(n//2,n)
    return dict(early=a,late=b,early_signed=u,late_signed=v,balance=(abs(v)-abs(u))/(abs(v)+abs(u)) if abs(u)+abs(v)>0 else 0,interior=int(i and j))
def compare(z,n,b,tag,out):
    def at(s):
        a=s*n;i=min(n-1,int(a));return z[i]+(a-i)*(z[i+1]-z[i])
    for width in D['halfwidths']:
        if not b['interior'] or min(b['early'],1-b['late'])<width or min(abs(b['early_signed']),abs(b['late_signed']))<1e-12:continue
        samples=[]
        for j in range(-50,51):
            ds=width*j/50
            a=at(b['early']+ds)/b['early_signed']
            v=at(b['late']+ds)/b['late_signed']
            w=at(b['late']-ds)/b['late_signed']
            samples.append((a,v,w))
            if tag['frame']=='mid' and n==D['grids'][-1]:out['shapes'].append(dict(**tag,width=width,offset=ds,first=a,direct=v,mirror=w))
        def rms(k):return math.sqrt(sum((r[0]-r[k])**2 for r in samples)/len(samples))
        scale=math.sqrt(sum((r[0]-1)**2 for r in samples)/len(samples))
        out['similarity'].append(dict(**tag,width=width,same_sign=int(b['early_signed']*b['late_signed']>0),direct_rms=rms(1),mirror_rms=rms(2),flat_rms=scale))
def traces(L,A,x,y,n):
    curves=[]
    for k in ('CF','EF'):
        h={1<<L.index('DE'):1,1<<L.index(k):-1}
        points=[point(A,x,y,h,j/n) for j in range(n+1)]
        if any(v[2]<0 for v in points):return None
        curves.append([a[1] for a in points])
    return curves
def normals(curves,n,mode,frame):
    a,b=[z[::(len(z)-1)//n] for z in curves]
    if mode=='arc':a,b=align(a)[0],align(b)[0]
    z=[r[3] for r in project(a,b,n,frame)]
    need(None not in z,'singular tangent')
    return z
def base(job):
    L,A,x,y,m,old,demo=job
    out=defaultdict(list);N=D['grids'][-1]
    if not demo:
        curves=traces(L,A,x,y,N);need(curves,'invalid parent')
    for n in D['grids']:
        for mode in ('time','arc'):
            for frame in ('mid','CF','EF'):
                tag=dict(x=x,y=y,model=m,mode=mode,n=n,frame=frame)
                z=synthetic(n,0) if demo else normals(curves,n,mode,frame)
                if n==1024 and not demo:
                    need(max(abs(i-j) for i,j in zip(z,old[mode,frame],strict=True))<1e-9,'v117 profile replay')
                b=crest(z,n);out['crests'].append(dict(**tag,**b))
                compare(z,n,b,tag,out)
                if n==N and frame=='mid':
                    out['profiles'].extend(dict(**tag,position=j/n,normal=v) for j,v in enumerate(z))
    return dict(out)
def synthetic(n,s):
    return [math.exp(-((j/n-.22)/.075)**2)-(1.01-.02*s)*math.exp(-((j/n-.82)/.075)**2) for j in range(n+1)]
def mix(job):
    L,M,x,y,s,demo=job
    if not demo:
        a=M['reference'][0];b=M['back'][0]
        A={i:tuple(u+s*(v-u) for u,v in zip(a[i],b[i])) for i in a}
        model=(A,M['reference'][1],M['reference'][2])
        curves=traces(L,model,x,y,D['grids'][-1])
        if not curves:return [dict(x=x,y=y,mix=s,n=n,frame=f,early=None,late=None,early_signed=None,late_signed=None,balance=None,interior=0) for n in D['grids'] for f in ('mid','CF','EF')]
    return [dict(x=x,y=y,mix=s,n=n,frame=f,**crest(synthetic(n,s) if demo else normals(curves,n,'arc',f),n)) for n in D['grids'] for f in ('mid','CF','EF')]
def run(demo):
    W=[];B=[];out=defaultdict(list);N=D['grids'][-1]
    if demo:
        L,T,x,y,*_=toy()[0]
        A,sg,z=T['toy'];M={'toy':({i:(-q,c*math.exp(q)) for i,(q,c) in A.items()},sg,[1-a for a in reversed(z)])}
        for side,t,p,a,b in [('opening',.157,.338,.29,.28),('closing',.7,1.,.625,.635)]:
            W.append((L,M['toy'],dict(x=x,y=y,ray='AB-1',side=side,model='toy'),t,1-p,a,b,True))
        B=[(L,M['toy'],x,y,'toy',{},True)]
    else:
        L,M=load()
        def key(r):return int(r['x']),int(r['y']),r['ray'],r['side']
        bounds={key(r):r for r in read(P,'boundaries')}
        for r in read(P,'events'):
            if r['kind']=='inactive':continue
            i,j,ray,side=key(r);a=bounds[key(r)]
            need(r['kind']==('interior_fold' if side=='opening' else 'p0'),'parent event')
            W.append((L,M[r['model']],dict(x=i,y=j,ray=ray,side=side,model=r['model']),float(r['t']),float(r['p']),float(a['inside']),float(a['outside']),False))
        need(len(W)==192 and len(bounds)==148,'parent population')
        old=defaultdict(lambda:defaultdict(list))
        for r in read(P,'profiles'):old[int(r['x']),int(r['y']),r['model']][r['mode'],r['frame']].append(float(r['normal']))
        B=[(L,M[m],a,b,m,dict(old[a,b,m]),False) for a,b in D['bridges'] for m in M]
        x,y=D['target']
    with ProcessPoolExecutor(max_workers=1 if demo else D['workers']) as pool:
        for fn,z in [(law,W),(base,B)]:
            for j,d in enumerate(pool.map(fn,z),1):
                for name,rows in d.items():out[name].extend(rows)
                if j%20==0 or j==len(z):print('V118',fn.__name__,j,'/',len(z),flush=True)
        samples={}
        def add(vals):
            new=sorted(set(vals)-samples.keys())
            for s,rows in zip(new,pool.map(mix,[(L,M,x,y,s,demo) for s in new])):
                samples[s]={(r['n'],r['frame']):r for r in rows}
            print('V118 MIX',len(samples),flush=True)
        K=4 if demo else D['mix_steps'];add([j/K for j in range(K+1)])
        def crossings():
            for n,f in samples[0]:
                for a,b in itertools.pairwise(sorted(samples)):
                    u,v=samples[a][n,f],samples[b][n,f]
                    if u['interior'] and v['interior'] and u['balance']*v['balance']<=0:yield n,f,a,b
        for _ in range(3 if demo else D['refine']):
            vals={(a+b)/2 for n,f,a,b in crossings() if samples[a][n,f]['balance']*samples[b][n,f]['balance']<0}
            if not vals:break
            add(vals)
        for s in sorted(samples):out['mix'].extend(samples[s].values())
        for n,f in samples[0]:
            brackets=[(a,b) for i,j,a,b in crossings() if (i,j)==(n,f)]
            exact={s for s in samples if samples[s][n,f]['interior'] and samples[s][n,f]['balance']==0}
            brackets=[(a,b) for a,b in brackets if a not in exact and b not in exact]+[(s,s) for s in sorted(exact)]
            for j,(a,b) in enumerate(brackets or [(None,None)]):
                out['handover'].append(dict(x=x,y=y,n=n,frame=f,index=j,found=int(a!=None),left=a,right=b,
                    left_balance=samples[a][n,f]['balance'] if a!=None else None,right_balance=samples[b][n,f]['balance'] if b!=None else None))
    if demo:
        need(all(r['status']=='fit' and abs(r['tail']-r['expected'])<.001 for r in out['laws']),'synthetic laws')
        need(all(r['found'] and r['left']<=.5<=r['right'] for r in out['handover']),'synthetic crossing')
    return out
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--self-test',action='store_true');parser.add_argument('--out-dir',type=Path)
    opt=parser.parse_args();demo=opt.self_test
    o=opt.out_dir or Path('population_geometry_v118'+('_selftest' if demo else ''))
    need(not o.exists(),'choose an unused output path')
    out=run(demo);o.mkdir(parents=True)
    for name,rows in out.items():
        with (o/(name+'.csv')).open('w',newline='',encoding='utf8') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    from report118 import export
    export(o,out,D,dict(synthetic=demo,python=platform.python_version(),design=sha(CFG),parent=None if demo else D['v117'],workers=1 if demo else D['workers'],rows={k:len(v) for k,v in out.items()}))
    print('V118 COMPLETE',o)
if __name__=='__main__':main()
