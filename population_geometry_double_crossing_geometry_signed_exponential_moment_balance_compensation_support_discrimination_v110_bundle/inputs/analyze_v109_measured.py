"""Reproduce the v109 post-run review with archived inputs."""
import hashlib,sys,json,platform
from pathlib import Path
import numpy as np,pandas as pd,scipy
from scipy.optimize import brentq,minimize_scalar
R=Path(__file__).resolve().parent
P=R/'population_geometry_v109'
B=next(R.glob('*_v109_bundle'))
def verify(folder,manifest):
 for line in (folder/manifest).read_text().splitlines():
  h,p=line.split(maxsplit=1)
  assert hashlib.sha256((folder/p).read_bytes()).hexdigest()==h,p
verify(B,'SOURCE_SHA256.txt');verify(P,'output_sha256.txt')
assert (B/'SOURCE_SHA256.txt').read_bytes()==(P/'SOURCE_SHA256.txt').read_bytes()
for p in (P/'scripts').glob('*.*'):assert p.read_bytes()==(B/'scripts'/p.name).read_bytes()
def read(n,d=P):return pd.read_csv(d/(n+'.csv'),float_precision='round_trip')
for f,v in json.loads((P/'csv_dictionary.json').read_text()).items():
 t=read(Path(f).stem)
 assert list(t)==list(v['columns']) and not t.duplicated(v['primary_key']).any() and not t.isna().any().any()
fresh=read('fresh');old=read('fresh',B/'inputs/population_geometry_v108')
assert len(fresh)==95232 and len(old)==47616
for k in 'ABCDEF':
 g=fresh[fresh.bank==k]
 assert np.array_equal(g.h,np.arange(512,16384)/512000)
 assert np.array_equal(g.iloc[::2].values,old[old.bank==k].values)
S=read('summary');T=read('targets');assert len(S)==240 and len(T)==3600
K=['route','contrast','stride']
def cos(a,b):return float((a@b)/(np.linalg.norm(a)*np.linalg.norm(b)))
def sign(v):return int(np.sign(v)) if abs(v)>.001 else 0
def isolate(q,c):
 # Remove the lowest exponential, then partition by roots of the derivative.
 if len(q)<2 or np.all(c>=0) or np.all(c<=0):return []
 q=q-q[0];c=c/max(abs(c))
 inner=isolate(q[1:],q[1:]*c[1:])
 def f(x):return np.exp(q*x)@c
 z=[0.,*inner,1.]
 roots=[x for x in z if f(x)==0]
 for a,b in zip(z,z[1:]):
  if f(a)*f(b)<0:roots.append(brentq(f,a,b,xtol=1e-14))
 return sorted(roots)
def roots(a,b,s):
 q=-2*np.log(abs(s));i=q.argsort()
 assert min(np.diff(q[i]))>0
 return isolate(q[i],(a*b)[i])
def path(u,v,s,p):
 w=(np.median(abs(s))/abs(s))**p
 return cos(w*u,w*v)
def pair(z):return [z[0],z[-1]] if len(z) else [-1.,-1.]
rows=[];lines=[];ref=S.set_index(K)
for key,g in T.groupby(K,sort=False):
 r=ref.loc[key];a,b,u,v,s,h=[g[col].values for col in ['D_shift','rest_shift','fixed_D','fixed_rest','slope','slope_half']]
 mask=(g.pair!='DE').values
 assert g.pair.iloc[np.argmin(abs(s))]==r.weakest
 assert np.max(abs(np.array([cos(a,b),cos(u,v),cos(u/s,v/s),cos(a[mask],b[mask])])-np.array([r.cos_shift,r.cos_fixed,r.cos_linear,r.cos_shift_no_DE])))<1e-10
 assert np.array_equal(g.zero.values.argsort(),(g.zero+g.joint).values.argsort())
 z=roots(u,v,s);zh=roots(u,v,h);zm=roots(-a*s,-b*s,s);zd=roots(u[mask],v[mask],s[mask])
 assert len(z)==r.root_count and max(abs(np.array(pair(z))-[r.first_power,r.last_power]))<1e-9
 assert (sign(cos(a,b))*sign(cos(u,v))==-1)==r.opposite_signs
 rows.append(dict(zip(K,key),roots=len(z),p1=pair(z)[0],p_last=pair(z)[1],half_count=len(zh),half_first=pair(zh)[0],half_last=pair(zh)[1],back_count=len(zm),back_first=pair(zm)[0],back_last=pair(zm)[1],without_DE=len(zd),same_after_drop=int(sign(cos(u,v))==sign(cos(a[mask],b[mask]))),min_abs_cos=min(abs(cos(a,b)),abs(cos(u,v)))))
 if len(z)==2:
  ex=minimize_scalar(lambda x:-abs(path(u,v,s,x)),bounds=z,method='bounded').x
  print(key,'extremum',ex,path(u,v,s,ex),'exclude',zd)
  for p in np.linspace(0,1,1001):
   lines.append(dict(zip(K,key),power=p,cosine=path(u,v,s,p),omit=path(u[mask],v[mask],s[mask],p),back=path(-a*s,-b*s,s,p)))
A=pd.DataFrame(rows);A.to_csv(R/'root_check.csv',index=False)
L=pd.DataFrame(lines);L.to_csv(R/'return_paths.csv',index=False)
G=S.merge(A,on=K,validate='one_to_one')
for r in G.route.unique():
 for k,c in [(1,'half'),(2,'quarter')]:
  u=G.query('route==@r and stride==@k and contrast in [@c,"fixed"]')
  assert len(u)==2 and u.drop(columns='contrast').nunique().max()==1
U=G.drop_duplicates(['route','pitch','offset'])
print('roots',A.roots.value_counts().to_dict(), 'counts changed',sum(A.half_count!=A.roots),sum(A.back_count!=A.roots))
print(A[A.roots==2].to_string(index=False))
print('max drift',max(abs(A.half_first-A.p1)),max(abs(A.back_first-A.p1)))
print('unique',len(U),U.opposite_signs.sum())
print(U.query('opposite_signs==1').groupby('route').same_after_drop.agg(['sum','size']))
print('leaders',U.leader_shift.value_counts().to_dict(),'without DE',U.without_DE.value_counts().to_dict())
print(U.query('opposite_signs==1').leader_shift.value_counts())
print('sign by route',U.pivot(index=['stride','offset'],columns='route',values='opposite_signs').sum(axis=1).value_counts())
print('mismatch',max(abs(S.nonlinear_gap)), 'max slope sensitivity',max(abs(S.cos_step_check-S.cos_linear)))
print('DE weakest',sum(S.weakest=='DE'),'order changes',S.order_changes.sum())
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ink='#163650';teal='#007b75';orange='#c04e28';gray='#455d73'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':gray,'ytick.color':gray,'font.size':10})
fig=plt.figure(figsize=(12,6.2))
fig.text(.065,.93,'POPULATION GEOMETRY    /    109      •      SERVER RESULTS      /      FIXED GAIN OFFSET  1/512,000',color=teal,weight='bold')
fig.text(.065,.84,'Two sign changes hidden by the endpoints',size=25,fontfamily='DejaVu Serif')
fig.text(.065,.77,'The same residuals are reweighted continuously. The marks show where the weighted vectors are orthogonal.',size=12,color=gray)
for i,(r,k,name) in enumerate([('shape',4,'PCHIP'),('alt',23,'Direct transport')]):
 ax=fig.add_axes([.08+.49*i,.24,.384,.395])
 g=L[L.route==r];row=A.query('route==@r and stride==@k and contrast=="fixed"').iloc[0]
 ax.spines[:].set_visible(False);ax.grid(axis='y',color='#dbe5ed');ax.set_axisbelow(True);ax.tick_params(length=0)
 ax.axhline(0,color=gray,lw=.9)
 ax.axvspan(row.p1,row.p_last,color='#eff6fa',zorder=-3)
 ax.plot(g.power,g.cosine,color=teal if not i else orange,lw=3)
 ax.scatter([row.p1,row.p_last],[0,0],c=ink,edgecolor='white',s=62,zorder=4)
 for j,p in enumerate([row.p1,row.p_last]):
  ax.annotate(f'{p:.5f}',(p,0),xytext=(0,12 if i else -19),textcoords='offset points',ha='left' if not j else 'center',weight='bold')
 ax.set(xlim=(-.025,1.02),ylim=(-.18,.09),yticks=[-.15,-.10,-.05,0,.05],xlabel='Weight exponent p')
 if not i:ax.set_ylabel('Weighted cosine')
 ax.set_title(f'{name}    /    k = {k}',loc='left',size=14,pad=14,weight='bold')
 fig.text(.08+.49*i,.115,'Negative → positive → negative' if not i else 'Positive → negative → positive',weight='bold',color=teal if not i else orange,size=12)
fig.text(.067,.038,'p = 0 uses fixed residuals. p = 1 gives the inverse-slope prediction. The exponent is a diagnostic coordinate.',color=gray)
fig.savefig(R/'population_geometry_v109_double_crossing.png',dpi=180)
page=(P/'population_geometry_v109_orientation.html').read_text()
section="""<section style="margin-bottom:20px"><small>09　/　Server follow-up · fixed gain offset</small>
<h2>Two sign changes between the endpoints</h2>
<p>Choose a case to load its matching route and stride in all panels. This zoom has its own vertical scale. The dotted line omits DE from the cosine while keeping the same target solves.</p>
<button id="shape4">PCHIP · k = 4</button> <button id="alt23">Direct · k = 23</button>
<div id="double" class="chart"></div><div class="note" id="doubleInfo"></div>
<p>p changes only the metric. Both curves were checked by isolating roots of the exponential sum and halving the derivative interval. The fixed offset is 1/512,000. The chart below remains a separate case study when the controls above change.</p></section>"""
section=section.replace('The chart below','This chart')
page=page.replace('</main><script>',section+'</main><script>',1)
js="""const review=ROWS
function detail(r,k,link){
 const g=review.filter(d=>d.route===r),v=S.find(d=>d.route===r&&d.contrast==='fixed'&&d.stride===k)
 if(link){el('route').value=r;el('contrast').value='fixed';el('stride').value=String(k);update()}
 const line=tr('Without DE',g.map(d=>d.power),g.map(d=>d.omit),blue)
 line.line.dash='dot'
 draw('double',[tr('All targets',g.map(d=>d.power),g.map(d=>d.cosine),teal),line,tr('Zeros',[v.first_power,v.last_power],[0,0],coral,'dot')],'Cosine',{title:{text:'Weight exponent p'}})
 txt('doubleInfo',names[r]+' · k = '+k+'    |    p₁ = '+v.first_power.toFixed(6)+'   ·   p₂ = '+v.last_power.toFixed(6)+'    |    Zeros without DE · '+(r==='shape'?'none':'0.07913 and 0.50192'))
}
el('shape4').onclick=()=>detail('shape',4,true)
el('alt23').onclick=()=>detail('alt',23,true)
detail('shape',4,false)
""".replace('ROWS',L[['route','power','cosine','omit']].to_json(orient='records',double_precision=14))
page=page.replace("'first zero at p ≈ '+f.first_power.toFixed(5)","'p₁ ≈ '+f.first_power.toFixed(5)+(f.root_count>1?' · p₂ ≈ '+f.last_power.toFixed(5):'')")
page=page.replace('</script></html>',js+'</script></html>')
assert 'id="double"' in page and 'const review=' in page
(R/'population_geometry_v109_orientation_measured.html').write_text(page)
(R/'versions.json').write_text(json.dumps(dict(python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,pandas=pd.__version__,matplotlib=matplotlib.__version__),indent=2))
