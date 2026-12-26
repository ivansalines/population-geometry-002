#!/usr/bin/env python3
"""Offline v99 chart and optional PNG from a checked output folder or sendback ZIP."""
import argparse, csv, hashlib, io, json, math, zipfile
from pathlib import Path

KEY='Q group experiment geometry target_delta observable z target_channel'.split()
COLORS=['#167c78','#d07b24','#4656ac']

def require(ok,msg):
    if not ok: raise ValueError(msg)

def cast(x):
    if x=='':return None
    if x in ('True','False'):return x=='True'
    try:return float(x)
    except ValueError:return x

def load(path):
    def checked(read):
        raw={}
        for line in read('output_sha256.txt').decode().splitlines():
            h,n=line.split('  ',1)
            require(n==Path(n).name and n not in raw,'Unexpected manifest entry')
            raw[n]=read(n)
            require(hashlib.sha256(raw[n]).hexdigest()==h,n+' checksum failed')
        return raw
    if path.is_dir():raw=checked(lambda n:(path/n).read_bytes())
    else:
        with zipfile.ZipFile(path) as z:
            require(len(z.namelist())==len(set(z.namelist())),'Duplicate ZIP entries')
            matches=[p for p in z.namelist() if len(Path(p).parts)==2 and p.endswith('/analytic.csv')]
            require(len(matches)==1,'Expected a v99 sendback with one run')
            prefix=matches[0][:-len('analytic.csv')]
            raw=checked(lambda n:z.read(prefix+n))
    rep=json.loads(raw['run_report.json'])
    require(rep['classification']=='LOCAL_POSITIVE_GAIN_QUARTIC_TRANSPORT','Unexpected run')
    t={}
    for name in ['analytic','windows','stencil_checks','finite','parameter_control']:
        t[name]=[{k:cast(v) for k,v in row.items()} for row in csv.DictReader(io.StringIO(raw[name+'.csv'].decode()))]
        require(len(t[name])==rep['rows'][name],'Row count '+name)
    syn=rep['arguments']['self_test'];checks=rep.get('independent_checks',{}).get('rows',0)
    require(len(t['analytic'])==(1 if syn else 4),'Unexpected bank count')
    banks=[]
    for a in t['analytic']:
        def select(n,count):
            rr=[v for v in t[n] if all(v[k]==a[k] for k in KEY)]
            require(len(rr)==count,n+' incomplete')
            return rr
        for pre in ('','arc_'):
            total=sum(a[pre+term] for term in (['area_term','mixed_term','speed_term'] if pre else ['area_term','mixed_term','projected_speed_term']))
            require(math.isclose(a[pre+'C4'],total,rel_tol=1e-10,abs_tol=1e-10),'Split mismatch')
        label='Fixture' if syn else "Q%d · z%d · %.3f"%(a['Q'],a['z'],a['target_delta'])
        banks.append(dict(a=a,label=label,f=select('finite',30),w=select('windows',4),s=select('stencil_checks',6),p=select('parameter_control',5)))
    return dict(banks=banks,synthetic=syn,checks=checks),raw['analytic.csv']

def plotly_js():
    try:
        from plotly.offline import get_plotlyjs
        return get_plotlyjs()
    except ImportError:
        f=Path('/usr/share/python3-plotly/plotly.js')
        if not f.is_file():raise SystemExit('Install Plotly or supply --plotly-js')
        return f.read_text()

def figure(dataset,path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from matplotlib.ticker import StrMethodFormatter
    rows=[b['a'] for b in dataset['banks']]
    labels=[b['label'].replace(' · ','    ') for b in dataset['banks']]
    navy='#162b43';gray='#526880'
    fig=plt.figure(figsize=(13.2,7.35),facecolor='white')
    fig.text(.045,.94,'POPULATION GEOMETRY    /    99                                         TRANSPORT    •    LOCAL RELEASE',fontsize=10,color=COLORS[0],weight='bold')
    fig.text(.045,.866,'The fourth coefficient depends on how the path is measured',fontsize=22,weight='bold',color=navy)
    origin='Synthetic fixture' if dataset['synthetic'] else 'Frozen v84 matrices   /   finite v98 checks'
    status=str(dataset['checks'])+' field checks' if dataset['checks'] else 'v99 field checks pending'
    fig.text(.045,.815,origin+'   /   '+status+'      •      Rows identify Q, z and target δ.',color=gray,fontsize=11)
    fig.legend(handles=[Patch(color=c,label=t) for c,t in zip(COLORS,['Area  A₄ S₀','Coupling  A₃ S₁','Projected speed  A₂ S₂'])],loc='upper left',bbox_to_anchor=(.038,.785),frameon=False,ncol=3,fontsize=11,labelcolor=navy)
    axes=[fig.add_axes(v) for v in [(.195,.242,.265,.402),(.492,.242,.196,.402),(.744,.242,.216,.402)]]
    for i,ax in enumerate(axes):
        ax.set_yticks(range(len(labels)),labels if i==0 else ['']*len(labels))
        ax.set_ylim(len(labels)-.5,-.5)
        ax.set_title(['Gain  /  C₄','Gain  /  share','Hard arclength  /  C₄'][i],loc='left',pad=18,fontsize=13,color=navy,weight='bold')
        ax.set_axisbelow(True);ax.grid(axis='x',color='#e4ebf0',lw=.8)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0,pad=8,colors=gray,labelsize=10)
        if i<2:
            x=[0.]*len(rows)
            names=['area_term','mixed_term','projected_speed_term'] if not i else ['area_pct','mixed_pct','projected_speed_pct']
            for j,n in enumerate(names):
                w=[r[n] for r in rows]
                ax.barh(range(len(rows)),w,left=x,color=COLORS[j],height=.56)
                if i:
                    for m,(v,o) in enumerate(zip(w,x)):
                        if v>15:ax.text(o+v/2,m,f'{v:.1f}',ha='center',va='center',fontsize=9,color='white',weight='bold')
                x=[u+v for u,v in zip(x,w)]
            if i:ax.set_xticks([0,50,100],['0','50','100%'])
            else:
                ax.set_xlim(0,max(x)*1.25)
                for m,v in enumerate(x):ax.text(v+max(x)*.025,m,f'{v:,.1f}',fontsize=10,va='center',color=navy)
        else:
            x=[r['arc_C4'] for r in rows];span=max(abs(v) for v in x)
            ax.barh(range(len(rows)),x,height=.50,color=navy)
            ax.axvline(0,color=gray,lw=1)
            ax.set_xlim(min(0,min(x))-.48*span,max(0,max(x))+.48*span)
            for m,v in enumerate(x):
                ax.text(v+(.035 if v>=0 else -.035)*span,m,f'{v:+,.1f}',fontsize=10,va='center',ha='left' if v>=0 else 'right',color=navy)
    fig.text(.045,.122,'Arclength is divided by the initial hard speed. The two endpoint paths stay fixed.',fontsize=12,weight='bold',color=navy)
    note='   •   '.join([f"Gain windows passing per row  {min(int(r['window_pass']) for r in rows)}–{max(int(r['window_pass']) for r in rows)} of 4" if len(set(r['window_pass'] for r in rows))>1 else f"Gain windows passing per row  {int(rows[0]['window_pass'])} of 4",f"Arc windows passing per row  {int(rows[0]['arc_window_pass'])} of 4" if len(set(r['arc_window_pass'] for r in rows))==1 else 'See CSV for arc windows'])
    fig.text(.045,.070,note+'   •   The leading gap stays positive.',fontsize=10.4,color=gray)
    fig.savefig(path,dpi=150);plt.close(fig)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,default=Path('population_geometry_v99'))
    ap.add_argument('--synthetic',type=Path,help='Optional additional synthetic output directory')
    ap.add_argument('--output',type=Path,default=Path('population_geometry_v99_quartic.html'))
    ap.add_argument('--csv',type=Path);ap.add_argument('--figure',type=Path)
    ap.add_argument('--plotly-js',type=Path,help='Local Plotly JavaScript runtime')
    args=ap.parse_args()
    mainset,tab=load(args.input);runs=[mainset]
    if args.synthetic:
        second,_=load(args.synthetic)
        require(not mainset['synthetic'] and second['synthetic'],'Use measured cases followed by a synthetic fixture')
        runs.append(second)
    if args.csv:args.csv.write_bytes(tab)
    if args.figure:figure(mainset,args.figure)
    runtime=args.plotly_js.read_text() if args.plotly_js else plotly_js()
    payload=json.dumps(runs,allow_nan=False,separators=(',',':')).replace('<',r'\u003c')
    args.output.write_text(PAGE.replace('@@DATA@@',payload).replace('@@PLOTLY@@',runtime),encoding='utf-8')
    print(args.output,len(mainset['banks']),'banks',mainset['checks'],'field checks')

PAGE=r'''<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Population Geometry v99 · Quartic transport</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f3f6f9;color:#162b43;font:15px/1.5 system-ui,sans-serif}
main{width:min(1360px,96%);margin:24px auto 60px}header{background:#10273f;color:#f8fbff;padding:32px 36px;border-radius:20px}
h1,h2,h3,p{margin:0}h1{font-size:clamp(28px,4.2vw,48px);letter-spacing:-.04em;line-height:1.12;margin:10px 0}
h2{font-size:23px;letter-spacing:-.02em}h3{font-size:17px}p{color:#536a81;margin:5px 0 10px}header p{color:#c3d6e8}
.eyebrow{font-size:12px;letter-spacing:.15em;font-weight:700;color:#7bdfcb}.tools,.legend,.metrics{display:flex;flex-wrap:wrap;gap:14px;align-items:center}
.tools{margin:22px 0 6px}label,select,button{font:inherit}label{font-weight:600}select{border:1px solid #96afc5;border-radius:8px;padding:8px;background:#fff;color:#152f49;max-width:100%}
.grid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:16px;margin-top:16px}.box{padding:21px 22px 14px;background:white;border-radius:14px;border:1px solid #dae3eb;min-width:0}.wide{grid-column:1/-1}
.metrics{margin:16px 0 0;align-items:stretch}.metrics>div{flex:1;min-width:142px;border-radius:12px;background:white;padding:13px 18px;border:1px solid #dae3eb}
b.num{display:block;font:600 24px/1.55 ui-monospace,monospace;letter-spacing:-.03em}
small,.small{color:#62768b;font-size:13px}.plot{height:291px}.legend{margin-top:12px;font-weight:600;font-size:14px}.dot{display:inline-block;width:10px;height:10px;border-radius:3px;margin-right:6px}
input[type=range]{width:100%;accent-color:#147d78}table{width:100%;white-space:nowrap;border-collapse:collapse;font-variant-numeric:tabular-nums;font-size:14px}
th,td{text-align:right;padding:9px 10px;border-bottom:1px solid #e6ecf1}th{color:#526a80;font-size:12px}th:first-child,td:first-child{text-align:left}
.scroll{overflow:auto}.ok{color:#0a7068;font-weight:650}.weak{color:#89612d}.call{font-size:16px;color:#234661;background:#edf5fa;padding:14px;border-radius:10px;margin-bottom:12px}#state{color:#c5e1f3;font-size:14px;margin-top:16px}
#cursor{font-variant-numeric:tabular-nums}summary{cursor:pointer;font-weight:600}footer{margin:18px 4px;color:#67788c;font-size:13px}
@media(max-width:850px){.grid{grid-template-columns:100%}header{padding:25px 20px}.box{padding:15px 11px}.tools{align-items:flex-start;flex-direction:column;gap:7px}.plot{height:285px}.metrics{gap:7px}}
</style><script>@@PLOTLY@@</script></head><body><main>
<header><div class="eyebrow">POPULATION GEOMETRY &nbsp; / &nbsp; V99</div>
<h1>Analytic quartic transport</h1><p>Projected-speed curvature &amp; area–velocity coupling audit</p>
<div class="tools"><label for="run">Input</label><select id="run"></select><label for="bank">Selected case</label><select id="bank"></select></div>
<div id="state"></div></header>
<div id="tiles" class="metrics"></div>
<div class="grid">
<section class="box wide"><h2>01 &nbsp; What makes up the fourth coefficient?</h2>
<p>C₄ = A₄ S₀ + A₃ S₁ + A₂ S₂ &nbsp; · &nbsp; Every row uses the same gain convention. Labels give Q, z and δ.</p>
<div class="legend"><span><i class="dot" style="background:#167c78"></i>Area</span><span><i class="dot" style="background:#d07b24"></i>Area × velocity</span><span><i class="dot" style="background:#4656ac"></i>Projected speed</span></div>
<div class="grid"><div><h3>Signed contributions</h3><div id="amounts" class="plot"></div></div><div><h3>Shares of C₄</h3><div id="shares" class="plot"></div></div></div>
<div id="pair" class="call"></div></section>
<section class="box"><h2>02 &nbsp; Same paths, different rate</h2><p>Replace gain by hard arclength divided by the initial hard speed. Bars give the analytic C₄ in this coordinate.</p><div id="arc" class="plot"></div><p id="arcText"></p></section>
<section class="box"><h2>03 &nbsp; How stable is the area share?</h2><p>The auxiliary coordinate h = t + k t² leaves the initial gain scale unchanged. The horizontal axis varies k.</p><div id="coord" class="plot"></div><p id="restore"></p></section>
<section class="box wide"><h2>04 &nbsp; Finite transport at the selected release</h2><p id="desc"></p>
<label for="offset" id="cursor"></label><input id="offset" type="range" min="0" max="29" value="16" step="1">
<div class="grid"><div><h3>Quartic coefficient from finite gaps</h3><p class="small">Only offsets above the gain resolution threshold are drawn.</p><div id="finite" class="plot"></div></div><div><h3>What remains after subtraction?</h3><p class="small">All offsets, including those near the numerical floor.</p><div id="remainder" class="plot"></div></div></div>
<p class="call" id="readout"></p></section>
<section class="box"><h2>05 &nbsp; Projected-speed curvature</h2><p>S₂ is half the second derivative of the speed in the moving triangle plane.</p><div class="scroll"><table><tbody id="terms"></tbody></table></div></section>
<section class="box"><h2>06 &nbsp; Endpoint derivative check</h2><p>Seven one-sided nodes per spacing. Each line shows a relative error.</p><div id="stencils" class="plot"></div></section>
<section class="box wide"><h2>07 &nbsp; Resolution by window</h2><p>The gain and arc tests have different signal floors. These windows overlap. A weak window is kept for inspection.</p>
<div class="scroll"><table><thead><tr><th>Gain range</th><th>n</th><th>v98 C₄ fit</th><th>Direct fit</th><th>Signal</th><th>Gain test</th><th>Arc fit</th><th>Arc signal</th><th>Arc test</th></tr></thead><tbody id="wins"></tbody></table></div>
<details style="margin-top:14px"><summary>Scope and conventions</summary>
<p>Positive gain increment h at a fixed perturbation radius. Both source endpoints lie on the unit sphere after normalizing the perturbation. The shortest geodesics through the release and the two endpoints form the triangle. The gap compares direct and two-step parallel transport of the hard velocity.</p>
<p>The two analytic routes share third-order branch derivatives. Finite gap estimates use stored v98 observations. Charts show ordinary coefficients with factorials included. A negative arc C₄ is compatible with a positive velocity gap. The leading term is quadratic.</p>
<p>The gain screen requires signal above ten and four extrapolation errors below 1%. The arc screen requires signal above ten and two speed-integral reconstructions within 1%. See the README for the full definitions.</p></details></section>
</div><footer>Population Geometry · v99 &nbsp; / &nbsp; Local one-sided analysis · All data and chart code are embedded.</footer></main>
<script id="pg99">
const runs=@@DATA@@;
const el=x=>document.getElementById(x), colors=['#167c78','#d07b24','#4656ac','#253950','#8a9eb2'];
const fmt=(x,n=3)=>x===null?'—':(Math.abs(x)>0&&Math.abs(x)<.001?x.toExponential(2):x.toLocaleString('en-US',{maximumFractionDigits:n}));
const sci=x=>x.toExponential(2), get=(array,k)=>array.map(x=>typeof k==='function'?k(x):x[k]);
let run,bank;
function draw(id,traces,options={}){
 const axis={gridcolor:'#e4ebf1',zerolinecolor:'#97aabf',automargin:true,tickfont:{size:11},nticks:6};
 let {x={},y={},legend=false,shapes=[],...rest}=options;
 const config={displaylogo:false,responsive:true,displayModeBar:false,scrollZoom:false};
 const layout={paper_bgcolor:'#fff',plot_bgcolor:'#fff',margin:{l:50,r:15,t:13,b:45},font:{family:'system-ui, sans-serif',color:'#385069',size:12},xaxis:{...axis,...x},yaxis:{...axis,...y},shapes,showlegend:legend,legend:{orientation:'h',x:0,y:1.04,yanchor:'bottom',font:{size:11}},...rest};
 Plotly.react(id,traces,layout,config);
}
function line(rows,x,y,name,color,dash='solid'){
 return {x:get(rows,x),y:get(rows,y),type:'scatter',mode:dash==='solid'?'lines+markers':'lines',name,line:{color:colors[color],width:2,dash},marker:{size:5},hovertemplate:'%{x:.4g} · %{y:.7g}<extra>'+name+'</extra>'};
}
function overview(){
 const labels=get(run.banks,'label'),aa=get(run.banks,'a'),y={autorange:'reversed',type:'category',showgrid:false};
 for(let share of [false,true]){
  const names=share?['area_pct','mixed_pct','projected_speed_pct']:['area_term','mixed_term','projected_speed_term'];
  let tr=names.map((k,i)=>({x:get(aa,k),y:labels,name:['Area','Mixed','Speed'][i],type:'bar',orientation:'h',marker:{color:colors[i]},
   text:share?get(aa,r=>r[k]>12?fmt(r[k],1)+'%':''):undefined,textposition:share?'inside':'none',insidetextanchor:'middle',textfont:{color:'#fff'},
   hovertemplate:'%{y}<br>%{x:.5f}'+(share?'%':'')+'<extra>'+['Area','Mixed','Speed'][i]+'</extra>'}));
  draw(share?'shares':'amounts',tr,{barmode:'relative',bargap:.35,y,x:{ticksuffix:share?'%':'',title:share?'Share of C₄':'Fourth coefficient'}});
 }
 draw('arc',[{type:'bar',orientation:'h',x:get(aa,'arc_C4'),y:labels,marker:{color:colors[3]},text:get(aa,r=>fmt(r.arc_C4,2)),textposition:'inside',textfont:{color:'white'},hovertemplate:'%{y}<br>%{x:.6f}<extra>Arc C₄</extra>'}],{y,x:{title:'Fourth coefficient per normalized hard arclength'},bargap:.35});
 draw('coord',run.banks.map((v,i)=>line(v.p,'k','area_pct',v.label,i)),{x:{title:'Quadratic coefficient k',dtick:.5},y:{ticksuffix:'%'},legend:true});
 let pair=aa.filter(r=>r.z===14&&r.target_delta===.006);
 el('pair').textContent=pair.length===2?'At z = 14 and δ = 0.006, the mixed term goes from '+fmt(pair[0].mixed_term,2)+' to '+fmt(pair[1].mixed_term,2)+' while its share rises from '+fmt(pair[0].mixed_pct,2)+'% to '+fmt(pair[1].mixed_pct,2)+'%. Release radii differ.':'The synthetic fixture exercises the equations and the field reconstruction. It is separate from the four measured cases.';
}
function offset(){
 let a=bank.a,all=bank.f,pts=all.filter(x=>x.resolved),p=all[+el('offset').value],h=p.gain_offset;
 let shapes=[{type:'line',xref:'x',x0:h,x1:h,yref:'paper',y0:0,y1:1,line:{dash:'dot',color:colors[3],width:1.3}}];
 el('cursor').textContent='Gain increment h = '+fmt(h,7)+'   ·   '+(p.resolved?'Above threshold':'Weak quartic signal')+'   ·   Signal ratio '+fmt(p.signal,2);
 const x={type:'log',title:'Gain increment h',exponentformat:'e'};
 draw('finite',[line(pts,'gain_offset','C4_effective','Chord',0),line(pts,'gain_offset','C4_direct_effective','Direct',1),line(pts,'gain_offset',()=>a.C4,'Analytic',2,'dash')],{x,y:{title:'Scaled residual'},legend:true,shapes:p.resolved?shapes:[]});
 const ab=k=>v=>Math.abs(v[k])||null;
 draw('remainder',[line(all,'gain_offset',ab('after_cubic'),'After C₃',2),line(all,'gain_offset',ab('after_quartic'),'After C₄',0),line(all,'gain_offset','floor','Floor',1,'dot')],{x,y:{type:'log',title:'Absolute rate',exponentformat:'e'},shapes,legend:true});
 el('readout').textContent='Finite gap '+sci(p.exact_gap)+'   ·   Quartic prediction '+sci(p.quartic_gap)+'   ·   Residual '+sci(p.after_quartic)+'   ·   Scaled quartic '+fmt(p.C4_effective,5)+(p.resolved?'':' (below threshold)');
}
function choose(){
 bank=run.banks[+el('bank').value];let a=bank.a;
 el('state').textContent=(run.synthetic?'Synthetic test':'Measured matrices')+'   /   '+(run.checks?run.checks+' field checks in this run':'v99 field checks pending')+'   /   '+a.status.replace(/_/g,' ')+'   /   '+a.stencil_pass+' of 6 stencils pass';
 el('tiles').innerHTML=[['Selected C₄',fmt(a.C4,4)],['Area share',fmt(a.area_pct,3)+'%'],['Mixed share',fmt(a.mixed_pct,3)+'%'],['Speed share',fmt(a.projected_speed_pct,3)+'%'],['Arc C₄',fmt(a.arc_C4,4)]].map(([n,v])=>'<div><small>'+n+'</small><b class="num">'+v+'</b></div>').join('');
 el('arcText').textContent=bank.label+'   ·   Area '+fmt(a.arc_area_term,4)+'   ·   Mixed '+sci(a.arc_mixed_term)+'   ·   Speed '+fmt(a.arc_speed_term,4)+'. The sign refers to the fourth coefficient only.';
 el('restore').textContent='Returning each curve to normalized hard arclength recovers the selected arc C₄. Maximum relative discrepancy '+sci(Math.max(...get(bank.p,'arc_invariance_error')))+'.';
 el('desc').textContent=bank.label+'   ·   Fixed radius '+fmt(a.error,8)+'   ·   Release gain '+fmt(a.eta0,8)+'   ·   C₂ = '+fmt(a.C2,6)+'   ·   C₃ = '+fmt(a.C3,6);
 el('terms').innerHTML=[['Initial speed S₀',a.S0],['Slope S₁',a.S1],['Full speed, degree two',a.full_speed_2],['Projection loss',a.S2_loss],['Projected S₂',a.S2],['Second derivative 2S₂',a.speed_second],['C₄ without projection',a.C4_unprojected],['Analytic C₄',a.C4],['Transport series C₄',a.direct_C4],['Relative difference',a.direct_C4_error]].map(([n,v])=>'<tr><td>'+n+'</td><td>'+fmt(v,7)+'</td></tr>').join('');
 let s=bank.s;
 draw('stencils',[line(s,'step','third_error','Endpoint order 3',1),line(s,'step','C4_error','C₄',2),line(s,'step','S2_error','S₂',0),line(s,'step',()=>.005,'Tolerance',3,'dot')],{x:{type:'log',title:'Stencil spacing',exponentformat:'e'},y:{type:'log',title:'Relative error',exponentformat:'e'},legend:true});
 function status(res,pass){return '<td class="'+(pass?'ok':'weak')+'">'+(pass?'Pass':res?'Review':'Weak')+'</td>'}
 el('wins').innerHTML=bank.w.map(w=>'<tr><td>'+fmt(w.h_min,7)+' – '+fmt(w.h_max,7)+'</td><td>'+w.count+'</td><td>'+fmt(w.C4_v98_fit,5)+'</td><td>'+fmt(w.C4_direct_fit,5)+'</td><td>'+fmt(w.min_signal,2)+'</td>'+status(w.resolved,w.passed)+'<td>'+fmt(w.arc_fit,5)+'</td><td>'+fmt(w.arc_min_signal,2)+'</td>'+status(w.arc_resolved,w.arc_passed)+'</tr>').join('');
 offset();
}
function selectRun(){
 run=runs[+el('run').value];el('bank').replaceChildren();run.banks.forEach((v,i)=>el('bank').add(new Option(v.label,i)));
 el('bank').value=run.synthetic?'0':'1';overview();choose();
}
runs.forEach((r,i)=>el('run').add(new Option(r.synthetic?'Synthetic fixture':'Measured matrix cases',i)));
el('run').value='0';el('run').onchange=selectRun;el('bank').onchange=choose;el('offset').oninput=offset;selectRun();
</script></body></html>'''
if __name__=='__main__':main()
