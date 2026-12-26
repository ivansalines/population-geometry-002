from design import *
from inspect_population_geometry_v102 import jobs,v94,v85,v86,Endpoints,coeff
from inspect_population_geometry_v103 import finite
def archived(d):
    def get(n):
        t=pd.read_csv(I/(n+'_matrices.csv'))
        return t[t.target_delta==d]
    b=get('bank');A=np.zeros((6,24))
    need(len(b)==144,'bank coverage')
    A[b.output_channel.to_numpy(int),((b.source_center.to_numpy(int)-2)//2)*6+b.input_channel.to_numpy(int)]=b.coefficient
    return (A,*v85.unpack(get('gram')))
def seed():
    for (_,_,d),s,e in jobs():
        if d==.009:return s['x'],e
    raise ValueError('release seed missing')
def release(bank,initial):
    A,g,t=bank
    def clean(mat):
        F,_,err=v85.factor(mat);need(err<1e-9,'Gram factor')
        return F.T@F
    G,H=clean(g),clean(t);u=v86.unit(A[1])
    y,e=initial
    for _ in range(14):
        s,d,_=v94.solve(G,H,u,e,y)
        if abs(d['etap'])<1e-10:break
        step=-d['etap']/d['etapp'];e+=step;y=s['x']+step*d['xp']
    need(abs(d['etap'])<1e-8 and e>0 and d['etapp']< -1e-5,'turning point')
    model=Endpoints(s,e)
    rows=list(coeff(model))
    need(len(rows)==2 and rows[-1][0]['alpha']>.5,'upper jet')
    j,c2,c3=rows[-1];rec={k:float(j[k]) for k in ['alpha','v','bh','ch','bt','ct']}
    rec.update(eta=float(model.eta),radius=float(e),eta_prime=d['etap'],eta_second=d['etapp'])
    return model,rec,c2,c3
def evaluate(name,data,grid,initial):
    model,rec,c2,c3=release(data,initial)
    rec.update(delta=DELTA[name],bank=name)
    base=model.rates(0.)
    rows=[]
    for i,h in enumerate(grid):
        if i%48==0:print('V104 MATRIX',name,i+1,'/',len(grid),flush=True)
        a,t,b,u=finite(model,h,base,c2,c3)
        rows.append(dict(bank=name,delta=DELTA[name],h=h,alpha=a,t=t,alpha_alt=b,t_alt=u))
    rec.update(min_gap=model.min_top_gap,min_excess=model.min_regular_excess,max_residual=model.max_residual)
    df=pd.DataFrame(rows)
    rec['route_error']=abs(df.alpha-df.alpha_alt).max()
    need(rec['route_error']<1e-7,'transport replay')
    if name in OLD:
        ref=read('endpoints');ref=ref[ref.delta==DELTA[name]].sort_values('h')
        rec['replay']=max(abs(df.alpha-np.interp(df.h,ref.h,ref.alpha)))
        need(rec['replay']<1e-7,'v103 alpha replay')
        for label,x,y in zip('AGH',data,archived(DELTA[name])):
            rec[label+'_error']=np.linalg.norm(x-y)/np.linalg.norm(y)
            need(rec[label+'_error']<1e-6,'historical matrix '+label)
    return rec,df
