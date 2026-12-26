#!/usr/bin/env python3
"""Offline v100 interactive atlas, root table and optional summary figure.

Use --input population_geometry_v100 or the v100 sendback ZIP.
The optional --synthetic fixture is kept separate. Verified tables only.
"""
import argparse, csv, hashlib, io, json, math, zipfile
from pathlib import Path
KEY='Q group experiment geometry target_delta observable z target_channel'.split()
def require(ok,msg):
    if not ok:raise ValueError(msg)
def cast(x):
    if not x:return None
    if x in ('True','False'):return x=='True'
    try:return int(x)
    except ValueError:pass
    try:return float(x)
    except ValueError:return x
def key(r):return tuple(r[n] for n in KEY)
def read(path):
    def checked(get):
        data={}
        for line in get('output_sha256.txt').decode().splitlines():
            h,n=line.split('  ',1)
            require(n==Path(n).name and n not in data,'Invalid manifest member')
            raw=get(n);require(hashlib.sha256(raw).hexdigest()==h,n+' changed')
            data[n]=raw
        return data
    if path.is_dir():raw=checked(lambda f:(path/f).read_bytes())
    else:
        with zipfile.ZipFile(path) as z:
            names=z.namelist();require(len(set(names))==len(names),'Duplicate names')
            matches=[p for p in names if len(Path(p).parts)==2 and p.endswith('/roots.csv')]
            require(len(matches)==1,'Expected one v100 output')
            prefix=matches[0][:-len('roots.csv')]
            raw=checked(lambda f:z.read(prefix+f))
    report=json.loads(raw['run_report.json'])
    require(report['classification']=='WEIGHTED_ARCLENGTH_QUARTIC_ZERO_LOCUS_V100','Wrong run')
    syn=report['arguments']['self_test'];tables={}
    for n,count in report['rows'].items():
        rr=[{k:cast(v) for k,v in x.items()} for x in csv.DictReader(io.StringIO(raw[n+'.csv'].decode()))]
        require(len(rr)==count,'Row count '+n)
        tables[n]=rr
    cases=[]
    for b in tables['banks']:
        def select(n):return [r for r in tables[n] if key(r)==key(b)]
        rr=[]
        for r in select('roots'):
            def part(n):return [x for x in select(n) if x['root_id']==r['root_id']]
            finite=part('finite');small=part('decimal_samples');win=part('windows')
            require(len(finite)==45 and len(small)==12 and len(win)==6,'Coverage error')
            for power in (4,5):
                val=sum(b['c%d_%d'%(power,i)]*r['alpha']**i for i in range(power-1))
                require(math.isclose(val,r['C'+str(power)],abs_tol=1.e-7,rel_tol=1.e-9),'Root polynomial identity')
            require(math.isclose(sum(r[k] for k in ['A5_S0','A4_S1','A3_S2','A2_S3']),r['C5'],rel_tol=1.e-10,abs_tol=1.e-8),'Split mismatch')
            require(math.isclose(-r['C5']/r['slope4'],r['drift'],rel_tol=1.e-10),'Drift mismatch')
            rr.append(dict(r=r,f=finite,s=small,w=win))
        name='Synthetic fixture' if syn else 'Q%d  ·  z%d  ·  δ %.3f'%(b['Q'],b['z'],b['target_delta'])
        cases.append(dict(b=b,roots=rr,label=name,zeros=select('coefficient_zeros')))
    require(len(cases)==(1 if syn else 4),'Incomplete bank set')
    checks=report.get('independent_checks',{})
    if checks:
        require(checks['rows']==len(tables['independent_checks'])==(16 if syn else 64),'Verification count')
    return dict(cases=cases,checks=checks,synthetic=syn),raw['roots.csv']

def runtime():
    try:
        from plotly.offline import get_plotlyjs
        return get_plotlyjs()
    except ImportError:
        f=Path('/usr/share/python3-plotly/plotly.js')
        if f.is_file():return f.read_text()
        raise SystemExit('Install Plotly or supply --plotly-js')

def figure(run,dest):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FormatStrFormatter
    navy='#142c40';grey='#526b7e';teal='#00796e';copper='#b75025';faint='#deeaec'
    rows=[v['r'] for b in run['cases'] for v in b['roots']]
    upper=[v for v in rows if v['root_id']==2];main=upper[0]
    fig=plt.figure(figsize=(14,9),facecolor='white')
    def text(x,y,s,c=navy,sz=11,b=False,align='left',**kw):
        fig.text(x,y,s,color=c,fontsize=sz,weight='bold' if b else 'normal',ha=align,**kw)
    context='Synthetic fixture' if run['synthetic'] else 'Four measured matrix cases'
    status=str(run['checks']['rows'])+' field checks' if run['checks'] else 'v100 field checks pending'
    text(.052,.95,'POPULATION GEOMETRY    /    100       •       WEIGHTED ARCLENGTH',teal,11,True)
    text(.948,.95,context+'    /    '+status,grey,10,True,'right')
    text(.052,.884,'The fifth term survives at every quartic zero',sz=26,b=True)
    text(.052,.841,'The reference weight α changes how progress is measured. Only the fourth coefficient vanishes at the selected weights.',grey,12.5)
    text(.052,.774,'The two zeros are distinct',sz=15,b=True)
    text(.052,.738,'Q = 1269   /   upper quartic roots' if not run['synthetic'] else 'Synthetic fixture   /   upper quartic root',grey)
    text(.535,.774,'What remains after cancellation?',sz=15,b=True)
    text(.535,.738,'Q = %d   /   δ = %.3f   /   α = %.6f'%(main['Q'],main['target_delta'],main['alpha']),grey)
    ax=fig.add_axes([.116,.466,.342,.226])
    vals=[r[k] for r in upper for k in ['alpha','alpha5_nearest']]
    margin=(max(vals)-min(vals))*.26;ax.set_xlim(min(vals)-margin,max(vals)+margin)
    ax.set_ylim(len(upper)-.5,-.51)
    for i,r in enumerate(upper):
        left,right=sorted([r['alpha5_nearest'],r['alpha']])
        ax.plot([left,right],[i,i],color='#9cb6bf',lw=2)
        for k,col,lab in [('alpha5_nearest',copper,'C₅'),('alpha',teal,'C₄')]:
            x=r[k];ax.scatter([x],[i],s=86,color=col,zorder=4)
            ax.text(x,i-.16,lab+' = 0',ha='center',va='bottom',color=col,fontsize=10,weight='bold')
            ax.text(x,i+.17,f'{x:.6f}',va='top',ha='center',fontsize=10,color=navy)
        ax.text((left+right)*.5,i-.055,'Δα %.6f'%r['separation'],color=grey,ha='center',fontsize=10)
    ax.set_yticks(range(len(upper)),['δ %.3f'%r['target_delta'] for r in upper]);ax.set_xticks([])
    ax.tick_params(length=0,pad=12,labelcolor=grey,labelsize=11);ax.spines[:].set_visible(False)
    ax.set_xlabel('Hard weight α increases to the right',fontsize=10,color=grey,labelpad=9)
    bx=fig.add_axes([.60,.459,.339,.24])
    xs=[main[n] for n in ('A5_S0','A4_S1','A3_S2','A2_S3','C5')]
    labels=['A₅ S₀','A₄ S₁','A₃ S₂','A₂ S₃','Sum  C₅']
    scale=max(abs(x) for x in xs)
    bx.set_xlim(min(xs+[0])-.36*scale,max(xs+[0])+.34*scale)
    bx.barh(range(5),xs,color=[teal if v>0 else copper for v in xs[:4]]+[navy],height=.53)
    bx.set_ylim(4.5,-.5);bx.set_yticks(range(5),labels);bx.set_xticks([]);bx.spines[:].set_visible(False)
    bx.tick_params(length=0,pad=6,labelcolor=navy,labelsize=11)
    bx.axvline(0,color='#9fb4c0',lw=.8)
    for i,v in enumerate(xs):
        bx.text(v+(.032 if v>=0 else -.032)*scale,i,f'{v:+,.2f}' if abs(v)<10000 else f'{v:+.3g}',ha='left' if v>=0 else 'right',va='center',color=navy,weight='bold' if i==4 else 'normal',fontsize=10.4)
    bx.set_xlabel('Signed sum retains %.2f%% of the total magnitude'%(main['retained_fraction']*100),fontsize=10,color=grey,labelpad=8)
    ypos=.345
    xpos=[.055,.277,.413,.531,.674,.813,.946]
    columns=['Q       z       δ','α at C₄ = 0','C₅','Retained','Zero drift','Small-h slope','Fit windows']
    fig.add_artist(Rectangle((.047,ypos-.012),.91,.042,transform=fig.transFigure,facecolor='#eaf2f4',edgecolor='none'))
    for i,l in enumerate(columns):text(xpos[i],ypos,l,navy,10.3,True,'right' if i else 'left')
    for j,r in enumerate(rows):
        y=ypos-.042-j*.035
        parts=[f"{r['Q']:<4}  {r['z']:2g}   {r['target_delta']:.3f}",f"{r['alpha']:.7f}",f"{r['C5']:+,.2f}",f"{r['retained_fraction']:.2%}",f"{r['drift']:+.5f}",f"{r['decimal_power']:.5f}",f"{r['fifth_windows']} / 6"]
        for i,v in enumerate(parts):
            text(xpos[i],y,v,navy if i!=2 else (copper if r['C5']<0 else teal),10.5,i==2,'right' if i else 'left',family='DejaVu Sans Mono')
        fig.add_artist(Line2D([.047,.957],[y-.01]*2,transform=fig.transFigure,color=faint,lw=.85))
    text(.052,.067,'Small-h slopes use seven points from 0.00005 to 0.00020 and 44-digit arithmetic on the same matrix inputs.',navy,11.3,True)
    text(.052,.031,'Fit windows count accepted extrapolations. Sixth-order effects can remain substantial. Zero drift measures the change in α per gain increment.',grey,10.1)
    fig.savefig(dest,dpi=150);plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=Path('population_geometry_v100'))
    p.add_argument('--synthetic',type=Path)
    p.add_argument('--output',type=Path,default=Path('population_geometry_v100_weighted_arclength.html'))
    p.add_argument('--plotly-js',type=Path);p.add_argument('--figure',type=Path);p.add_argument('--csv',type=Path)
    a=p.parse_args()
    run,csvdata=read(a.input);runs=[run]
    if a.synthetic:
        fixture,_=read(a.synthetic)
        require(not run['synthetic'] and fixture['synthetic'],'Input order')
        runs.append(fixture)
    if a.csv:a.csv.write_bytes(csvdata)
    if a.figure:figure(run,a.figure)
    payload=json.dumps(runs,allow_nan=False,separators=(',',':')).replace('<',r'\u003c')
    lib=a.plotly_js.read_text() if a.plotly_js else runtime()
    a.output.write_text(HTML.replace('@@DATA@@',payload).replace('@@PLOTLY@@',lib),encoding='utf-8')
    print(a.output,len(run['cases']),'banks',run['checks'].get('rows',0),'field checks')


HTML=r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Population Geometry v100 · Weighted Arclength Reference, Quartic Zero-Locus &amp; Fifth-Order Residual Audit</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f2f6f7;color:#152e43;font:15px/1.53 system-ui,sans-serif;font-variant-numeric:tabular-nums}
header{background:#102a40;color:#fff;padding:30px 0 34px;border-top:5px solid #40bfab}
.wrap{max-width:1220px;margin:auto;padding:0 24px}header p{max-width:800px;color:#c6dce7;margin:12px 0 0;font-size:16px}
.brand,.over{font-weight:750;letter-spacing:1.55px;font-size:12px;text-transform:uppercase;color:#007469}.brand{color:#7ee2ce}
h1,h2,h3,p{margin:0}h1{font-size:clamp(29px,4vw,48px);line-height:1.12;letter-spacing:-1.6px;margin-top:12px}
h2{font-size:24px;letter-spacing:-.7px;line-height:1.21;margin:6px 0 8px}h3{font-size:18px;line-height:1.28;margin-bottom:6px}
main{padding-bottom:32px!important}.selects,.ctrl,.metrics{display:flex;align-items:end;gap:14px;flex-wrap:wrap}
.selects{padding:21px 0}.selects label{flex:1;min-width:195px;color:#4f6473;font-size:13px;font-weight:650}
select,button{font:inherit;font-weight:600;cursor:pointer;background:white;color:#16344b;border:1px solid #b1c6cd;border-radius:7px;padding:9px 13px}
select{display:block;width:100%;margin-top:5px;font-size:15px}button:hover,select:hover{border-color:#008779}
.note{padding:9px 0;font-size:13px;color:#456174;flex:1;min-width:220px}
article,.row>section{border:1px solid #dce5e8;border-radius:12px;background:white;padding:22px;min-width:0}
.row{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:16px;margin:16px 0}.charts{padding:0;margin:6px 0 -8px}
p,.hint{color:#526a79}p{margin-top:6px}.hint{font-size:13px}.ctrl{margin-top:20px;align-items:center;font-size:13px}
.ctrl label{display:flex;align-items:center;gap:6px}input{accent-color:#00796e;cursor:pointer}input[type=range]{min-width:140px;flex:1}
.metrics{border-top:1px solid #dde7ea;margin-top:16px;padding-top:14px;display:grid;grid-template-columns:repeat(4,1fr)}
.metrics div{font-size:13px;color:#516c7c}.metrics b{display:block;font:600 clamp(17px,2.1vw,25px)/1.5 ui-monospace,monospace;color:#122d44;letter-spacing:-.5px}
.teal,.metrics b.teal{color:#00786c}.rust,.metrics b.rust{color:#ae4821}
.plot{height:305px;min-width:0}.charts .plot{height:250px}.fixed{margin:30px 0 14px;padding-left:4px}
.scroll{overflow:auto}table{border-collapse:collapse;white-space:nowrap;width:100%;font-size:14px;margin:18px 0 10px;text-align:right}
th,td{padding:9px 10px;border-bottom:1px solid #e1eaec}th{font-size:12px;background:#edf5f5}td:first-child,th:first-child{text-align:left}
.pass{color:#006e62;font-weight:700}.dim{color:#657786}summary{cursor:pointer;font-weight:700}details{margin-top:18px;padding:16px 20px}
footer{padding:0 0 26px;color:#546a79;font-size:12px}#lock{color:#00796e}.label{margin-top:9px;color:#28485a;font-weight:600}
@media(max-width:780px){.wrap{padding:0 13px}.row{grid-template-columns:1fr}.metrics{grid-template-columns:repeat(2,1fr)}article,.row>section{padding:16px}.ctrl input[type=range]{order:5;flex-basis:100%}.selects{gap:9px}h1{letter-spacing:-1px}}
</style><script>@@PLOTLY@@</script></head>
<body><header><div class="wrap"><div class="brand">Population geometry &nbsp; / &nbsp; v100 &nbsp; · &nbsp; Transport</div>
<h1>Where the fourth term vanishes</h1>
<p>Weighted Arclength Reference, Quartic Zero-Locus &amp; Fifth-Order Residual Audit</p></div></header>
<main class="wrap">
<div class="selects">
<label>Evidence<select id="run"></select></label>
<label>Case<select id="bank"></select></label>
<label>Quartic zero<select id="root"></select></label><div class="note" id="status"></div>
</div>
<article><div class="over">01 &nbsp; / &nbsp; Reference weight</div>
<h2>How close are the two zeros?</h2>
<p>Move α between the regular and hard references. It weights their normalized squared speeds while the two paths stay fixed. The two vertical scales differ.</p>
<div class="ctrl"><button id="to4" class="teal">Go to C₄ = 0</button><button id="to5" class="rust">Go to nearest C₅ = 0</button>
<input aria-label="Hard weight" id="a" type="range" min="0" max="10000" step="1" value="5000">
<label><input id="full" type="checkbox"> Full range [0, 1]</label></div>
<div class="metrics" aria-live="polite">
<div>Hard weight α<b id="alpha"></b></div><div>Fourth coefficient<b class="teal" id="four"></b></div>
<div>Fifth coefficient<b class="rust" id="five"></b></div><div>Selected zero spacing |Δα|<b id="sep"></b></div></div>
<div class="row charts"><div class="plot" id="quartic"></div><div class="plot" id="quintic"></div></div>
<p class="hint" id="zeros"></p></article>
<div class="fixed"><div class="over">02 &nbsp; / &nbsp; At the selected quartic zero</div><h2 id="lock"></h2>
<p>The following tests stay at the selected C₄ zero as you move the cursor above. Choose a different zero in the menu to change the tests.</p></div>
<div class="row">
<section><h3>Four terms make up C₅</h3><p id="retained"></p><div class="plot" id="split"></div>
<p class="hint">A is the unsigned spherical area and S is the projected hard speed. The indices give powers of weighted arclength t.</p></section>
<section><h3>When the sixth term matters</h3><p id="equality"></p><div class="plot" id="effective"></div>
<p class="hint">R = D − C₂t² − C₃t³. The filled points pass the ordinary signal threshold. The two-term line estimates R/t⁵ close to release.</p></section>
<section><h3>Small increments at 44 digits</h3><p id="power"></p><div class="plot" id="decimal"></div>
<p class="hint">The slope uses seven samples from h = 0.00005 to 0.00020. Extra arithmetic precision leaves the original matrix precision unchanged.</p></section>
<section><h3>How the zero moves with gain</h3><p id="driftText"></p><div class="plot" id="motion"></div>
<p class="hint">α(h) solves R = 0 at fixed positive gain increment h. Extrapolate its displacement per h to zero to test the predicted drift.</p></section>
</div>
<article><div class="over">03 &nbsp; / &nbsp; Ordinary precision</div>
<h2 id="scores"></h2><p>A fit can recover the fifth coefficient even when the sixth term visibly changes the slope. These windows overlap.</p>
<div class="scroll"><table><thead><tr><th>Gain interval h</th><th>Points</th><th>Min. signal</th><th>Slope</th><th>Fitted C₅</th><th>Max |C₆t/C₅|</th><th>C₅ fit</th><th>Drift</th><th>Dominance</th></tr></thead><tbody id="wins"></tbody></table></div>
<p class="hint">Low signal means at least one sample has |R| ≤ 10 times the numerical floor. A dash indicates a missed criterion.</p></article>
<details><summary>Reference, tests and scope</summary>
<p>The speed dt/dh is the square root of (1 − α) times the squared regular speed ratio plus α times the squared hard speed ratio. Each ratio uses that path’s own initial speed. Thus dt/dh = 1 at release.</p>
<p>The gap D compares parallel transport of the hard velocity along a short geodesic and via the release point. Its leading term stays positive. The signs in this audit describe corrections to that gap.</p>
<p>The fit test requires all samples above the floor threshold and three fifth-coefficient estimates within 2%. The drift test requires the same signal threshold and less than 3% relative error. Dominance additionally requires an accepted fifth-order fit, a slope within 0.15 of 5 and a sixth-to-fifth ratio below 0.25 throughout.</p>
<p>Results apply locally to the included paths at fixed perturbation radius. Field checks validate sampled responses separately. The synthetic fixture is a numerical control.</p>
</details></main><footer class="wrap">Population Geometry v100 &nbsp; / &nbsp; Local analysis · Embedded data and Plotly · No connection required</footer>
<script id="pg100">
const runs=@@DATA@@;
const el=id=>document.getElementById(id), teal='#00796e',rust='#ba4f22',navy='#18364c',gray='#7d96a4';
const fixed=(n,k=6)=>n.toFixed(k), fmt=(n,d=5)=>Math.abs(n)<1e-8?'0':(n>0?'+':'')+Number(n.toPrecision(d)).toString();
const opt=(id,ls,i)=>{const a=el(id);a.replaceChildren();ls.forEach((v,j)=>a.add(new Option(v,j)));a.value=i};
const line=(name,x,y,color,dash='solid')=>({type:'scatter',mode:'lines',name,x,y,line:{color,width:2,dash}});
const dots=(name,x,y,color,symbol='circle',size=7)=>({type:'scatter',mode:'markers',name,x,y,marker:{color,symbol,size}});
const axis=title=>({title:{text:title,standoff:7,font:{size:12}},automargin:true,gridcolor:'#e4edef',zerolinecolor:'#91aeba',tickfont:{size:11},nticks:5});
function plot(id,traces,xt,yt,extras={}){
 const layout={font:{family:'system-ui,sans-serif',color:navy,size:12},paper_bgcolor:'white',plot_bgcolor:'white',
  margin:{l:55,r:17,t:14,b:42},hovermode:'closest',showlegend:true,dragmode:false,
  legend:{orientation:'h',y:1.03,yanchor:'bottom',x:0,font:{size:11}},xaxis:axis(xt),yaxis:axis(yt),...extras};
 Plotly.react(id,traces,layout,{responsive:true,displayModeBar:false,scrollZoom:false,displaylogo:false});
}
let run,c,z,lo,hi,a;
function setRun(){
 run=runs[+el('run').value];opt('bank',run.cases.map(v=>v.label),run.synthetic?0:2);
 el('status').textContent=run.checks.rows?run.checks.rows+' field checks passed · '+run.checks.sign_agreement+'/'+run.checks.signed_channels+' signs matched':'Matrix preflight · 64 field checks pending';
 setBank();
}
function setBank(){
 c=run.cases[+el('bank').value];opt('root',c.roots.map(v=>'α = '+fixed(v.r.alpha,9)),c.roots.length-1);setRoot();
}
function setRoot(){
 z=c.roots[+el('root').value];a=z.r.alpha;range();diagnostics();
}
function range(){
 const u=z.r.alpha,v=z.r.alpha5_nearest,m=.38*Math.abs(u-v);
 lo=el('full').checked?0:Math.max(0,Math.min(u,v)-m);
 hi=el('full').checked?1:Math.min(1,Math.max(u,v)+m);
 move(Math.min(hi,Math.max(a,lo)));
}
function move(val){
 a=val;el('a').value=Math.round(10000*(a-lo)/(hi-lo));el('alpha').textContent=fixed(a,9);
 el('a').setAttribute('aria-valuetext',fixed(a,9));
 const r=z.r;el('sep').textContent=fixed(r.separation,8);
 const xs=Array.from({length:401},(_,j)=>lo+(hi-lo)*j/400);
 for(const [k,id,cap,title,col] of [[4,'quartic','four','C₄',teal],[5,'quintic','five','C₅',rust]]){
   const f=x=>{let y=0;for(let i=k-2;i>=0;i--)y=y*x+c.b['c'+k+'_'+i];return y};
   el(cap).textContent=fmt(f(a),7);
   const rz=c.zeros.filter(v=>v.power===k&&v.alpha>=lo&&v.alpha<=hi).map(v=>v.alpha);
   const curve=line(title+'(α)',xs,xs.map(f),col);
   const trace=dots('Zero',rz,rz.map(()=>0),col,'diamond-open',11);
   const point=dots('Cursor',[a],[f(a)],navy,'circle',8);point.showlegend=false;
   for(const t of [curve,trace,point])t.hovertemplate='α %{x:.9f}<br>'+title+' %{y:.7g}<extra></extra>';
   plot(id,[curve,trace,point],'Hard weight α',title,{xaxis:{...axis('Hard weight α'),range:[lo,hi],tickformat:hi-lo<.1?'.4f':'.2f'},shapes:[{type:'line',x0:a,x1:a,y0:0,y1:1,yref:'paper',line:{color:gray,width:1,dash:'dot'},layer:'below'}]});
 }
 el('zeros').textContent='All zeros in [0, 1]   ·   '+[4,5].map(k=>(k===4?'C₄ at ':'C₅ at ')+c.zeros.filter(v=>v.power===k).map(v=>fixed(v.alpha,8)).join(', ')).join('     /     ');
}
function diagnostics(){
 const {r,w,s,f}=z;
 el('lock').textContent=c.label+'    /    α = '+fixed(r.alpha,9);
 el('retained').textContent='The sum is '+fmt(r.C5,7)+'. Its magnitude is '+fixed(100*r.retained_fraction,2)+'% of the four absolute values combined.';
 const vals=[r.A5_S0,r.A4_S1,r.A3_S2,r.A2_S3,r.C5];
 const max=Math.max(...vals.map(Math.abs));
 plot('split',[{type:'bar',orientation:'h',x:vals,y:['A₅ S₀','A₄ S₁','A₃ S₂','A₂ S₃','Sum C₅'],
 marker:{color:vals.map((v,i)=>i===4?navy:v>0?teal:rust)},text:vals.map(x=>fmt(x,5)),
 textposition:'outside',cliponaxis:false,hovertemplate:'%{y}   %{x:.8g}<extra></extra>'}],
 'Signed contribution','',{showlegend:false,bargap:.43,yaxis:{autorange:'reversed',automargin:true},
 xaxis:{...axis('Signed contribution'),range:[Math.min(0,...vals)-.32*max,Math.max(0,...vals)+.32*max]},margin:{l:65,r:24,t:10,b:43}});
 const T=[0,f[f.length-1].t],H=[0,f[f.length-1].h], sel=(rows,key)=>rows.map(p=>p[key]);
 el('equality').textContent='The two terms have equal magnitude at t ≈ '+fixed(r.t_equal,7)+(r.t_equal>T[1]?', beyond the sampled range.':', within the sampled range.');
 const valid=f.filter(p=>p.resolved),low=f.filter(p=>!p.resolved);
 plot('effective',[line('C₅',T,[r.C5,r.C5],navy,'dash'),line('C₅ + C₆t',T,T.map(t=>r.C5+r.C6*t),rust),
 dots('Resolved',sel(valid,'t'),sel(valid,'C5_effective'),teal),dots('Low signal',sel(low,'t'),sel(low,'C5_effective'),gray,'circle-open')],
 'Weighted arclength t','R / t⁵');
 el('power').textContent='The log–log slope is '+fixed(r.decimal_power,5)+'. The fitted coefficient is '+fmt(r.decimal_C5,7)+'.';
 const ts=sel(s,'t'),central=s.filter(p=>p.h>=.00005&&p.h<=.0002);
 plot('decimal',[line('|C₅| t⁵',ts,ts.map(t=>Math.abs(r.C5)*t**5),rust,'dash'),
 dots('All samples',ts,s.map(p=>Math.abs(p.residual)),gray,'circle-open',9),
 dots('Slope fit',sel(central,'t'),central.map(p=>Math.abs(p.residual)),teal,'circle',6)],
 'Weighted arclength t','|R|',{xaxis:{...axis('Weighted arclength t'),type:'log',tickformat:'.1e'},yaxis:{...axis('|R|'),type:'log',tickformat:'.0e'}});
 el('driftText').textContent='The initial drift is −C₅/C₄′ = '+fmt(r.drift,6)+' per unit gain. The quartic slope is '+fmt(r.slope4,6)+'.';
 plot('motion',[line('Prediction at release',H,[r.drift,r.drift],navy,'dash'),
 dots('Finite zeros',sel(valid,'h'),sel(valid,'drift_effective'),teal),dots('Low signal',sel(low,'h'),sel(low,'drift_effective'),gray,'circle-open')],
 'Gain increment h','[α(h) − α(0)] / h');
 el('scores').textContent=r.fifth_windows+' of 6 windows recover C₅. '+r.dominant_windows+' of 6 show fifth-order dominance.';
 const cell=(yes,ok)=>yes?'<td class="pass">Pass</td>':'<td class="dim">'+(ok?'—':'Low signal')+'</td>';
 el('wins').innerHTML=w.map(p=>'<tr><td>'+fixed(p.h_min,5)+' – '+fixed(p.h_max,5)+'</td><td>'+p.count+'</td><td>'+p.min_signal.toPrecision(3)+'</td><td>'+fixed(p.power_fit,4)+'</td><td>'+fmt(p.C5_fit,6)+'</td><td>'+fixed(p.max_control_ratio,3)+'</td>'+cell(p.fifth_pass,p.resolved)+cell(p.drift_pass,p.resolved)+cell(p.dominant,p.resolved)+'</tr>').join('');
}
opt('run',runs.map(v=>v.synthetic?'Synthetic control':v.checks.rows?'Measured + field checks':'Measured matrices'),0);
el('run').onchange=setRun;el('bank').onchange=setBank;el('root').onchange=setRoot;
el('full').onchange=range;el('a').oninput=()=>move(lo+(hi-lo)*Number(el('a').value)/10000);
el('to4').onclick=()=>move(z.r.alpha);el('to5').onclick=()=>move(z.r.alpha5_nearest);
setRun();
</script></body></html>"""

if __name__=='__main__':main()
