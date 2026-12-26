#!/usr/bin/env python3
"""Build a self-contained English transport board from a v97 output directory."""
import csv,json,argparse,hashlib
from pathlib import Path
def num(s):
    if s=='':return None
    try:return float(s)
    except ValueError:return s
def rows(f):
    with f.open(newline='',encoding='utf-8') as fp:
        return [{k:num(v) for k,v in x.items()} for x in csv.DictReader(fp)]
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=Path('population_geometry_v97'))
    p.add_argument('--output',type=Path,default=Path('population_geometry_v97_transport_measured.html'))
    p.add_argument('--preview',type=Path,help='Optional v96 tangent preview CSV for the synthetic board')
    a=p.parse_args()
    for line in (a.input/'output_sha256.txt').read_text().splitlines():
        h,n=line.split('  ',1)
        if hashlib.sha256((a.input/n).read_bytes()).hexdigest()!=h:raise ValueError(n)
    report=json.loads((a.input/'run_report.json').read_text())
    synthetic=report['arguments']['self_test']
    if a.preview and not synthetic:raise ValueError('Preview only with synthetic test')
    data={n:rows(a.input/(n+'.csv')) for n in ('transport','curvature','coordinates','reference_scan','stencil_checks','finite_transport')}
    data.update(synthetic=synthetic,checks=report.get('independent_checks',{}).get('rows',0),preview=rows(a.preview) if a.preview else [])
    try:
        from plotly.offline import get_plotlyjs
        js=get_plotlyjs()
    except ImportError:
        js=Path('/usr/share/python3-plotly/plotly.js').read_text()
    raw=json.dumps(data,allow_nan=False).replace('<',r'\u003c')
    a.output.write_text(PAGE.replace('@@DATA@@',raw).replace('@@JS@@',js),encoding='utf-8')
    print(a.output)
PAGE="""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Population Geometry v97 | Moving-reference transport</title>
<style>
*{box-sizing:border-box}body{margin:0;color:#142e40;background:#f2f5f6;font:15px/1.5 system-ui,sans-serif}
main{width:min(1360px,95vw);margin:auto;padding:24px 0 42px}header{background:#102f40;border-radius:20px;padding:26px 30px;color:white}
h1{font-size:clamp(26px,3.8vw,46px);margin:8px 0;letter-spacing:-.04em;line-height:1.15}p{margin:5px 0 10px;color:#516779}header p{color:#c6dce4}
small,label{font-size:12px;letter-spacing:.09em;font-weight:650;text-transform:uppercase}header small{color:#7fe4cf}
.controls,.cards,.grid{display:grid;gap:14px;margin:14px 0}.controls,.grid{grid-template-columns:repeat(2,minmax(0,1fr))}.cards{grid-template-columns:repeat(4,1fr)}
section,article,.controls{background:white;border-radius:14px;border:1px solid #dfe7ea;padding:17px;min-width:0}
article b{display:block;font:600 clamp(21px,2.4vw,32px)/1.45 system-ui;font-variant-numeric:tabular-nums;letter-spacing:-.03em;color:#08776e}
h2{font-size:18px;margin:0}select,input{font:inherit;width:100%;margin-top:7px;accent-color:#078376}select{border:1px solid #b6cbd3;padding:7px;border-radius:7px;background:white;color:inherit}
.chart{height:305px}#state{font-size:14px;color:#a6f1dc}#readout{float:right}footer{margin-top:16px;color:#516779}#more[hidden]{display:none}
@media(max-width:820px){.grid,.controls{grid-template-columns:1fr}.cards{grid-template-columns:repeat(2,1fr)}section,article{padding:12px}header{padding:20px}.chart{height:290px}}
</style>
<script>@@JS@@</script>
<main><header><small>Ivan Salines &nbsp; / &nbsp; Population Geometry &nbsp; / &nbsp; v97</small>
<h1>Moving-reference transport</h1><p>Relative angular velocity &amp; compensation curvature decomposition audit</p><div id="state"></div></header>
<div class="controls"><div><label for="bank">Bank &amp; data source</label><select id="bank"></select></div>
<div><label for="weight">Reference weight λ</label><b id="readout"></b><input type="range" min="0" max="40" step="1" value="40" id="weight"><div style="display:flex;justify-content:space-between"><span>0 · fixed</span><span>1 · moving hard</span></div></div></div>
<div class="cards"><article><small>Speed at λ · rad/gain</small><b id="speed"></b></article><article><small>K at λ · ratio/rad²</small><b id="stiff"></b></article><article><small>Tangent angle</small><b id="theta"></b></article><article><small>K fixed / K moving</small><b id="factor"></b></article></div>
<div class="grid"><section><h2>01 &nbsp; What drives the separation?</h2><p id="shares"></p><div id="parts" class="chart"></div></section>
<section><h2>02 &nbsp; Reference sweep at release</h2><p id="law"></p><div id="curve" class="chart"></div></section></div>
<div id="more" class="grid">
<section><h2>03 &nbsp; Five terms of the leakage gap</h2><p>Signed contributions to B. The last bar couples source and perturbation in the quadratic form.</p><div class="chart" id="terms"></div></section>
<section><h2>04 &nbsp; Where the velocities differ</h2><p>Release tangents by source coordinate. Each block contains six channels in the original basis.</p><div class="chart" id="coords"></div></section>
<section><h2>05 &nbsp; Opening and relative speed</h2><p>The projection onto the separation arc gives the signed opening rate. The scalar angle provides a separate check.</p><div class="chart" id="rates"></div></section>
<section><h2>06 &nbsp; Transverse motion and path choice</h2><p>Compare the transverse component with the velocity change when transport passes through the release direction.</p><div class="chart" id="paths"></div></section>
<section><h2>07 &nbsp; Tangent orientation</h2><p>Both velocities lie in the regular tangent plane after transport. An obtuse angle adds to squared speed.</p><div class="chart" id="angles"></div></section>
<section><h2>08 &nbsp; One-sided checks</h2><p>Five-point differences at six step sizes. Values on logarithmic axes omit exact zeros.</p><div class="chart" id="checks"></div></section></div>
<footer>Velocities are per unit of normalized gain at fixed perturbation radius. The weight changes the subtracted tangent at release. All finite-offset panels use full transport along the shortest arc. These local stationary branches establish neither time evolution nor global optimality.</footer></main>
<script id="app">
const data=@@DATA@@, el=id=>document.getElementById(id), banks=data.transport.concat(data.preview), colors=['#1967a2','#078376','#cc5a32','#7554a4'], fmt=x=>x==null?'—':Number(x.toPrecision(6)).toString();
const keys=['Q','target_delta','z','target_channel','geometry','observable','group','experiment'];
let current,scan;
const rows=n=>data[n].filter(x=>keys.every(k=>x[k]===current[k]));
function draw(id,traces,xt,yt,xlog=false,ylog=false,extra={}){
 let ax={gridcolor:'#e4ebef',automargin:true,zerolinecolor:'#9ab3bf'};
 let layout={margin:{l:65,t:10,r:20,b:55},font:{family:'system-ui',size:12,color:'#304f61'},xaxis:{...ax,title:{text:xt},...(xlog?{type:'log'}:{})},yaxis:{...ax,title:{text:yt},type:ylog?'log':'linear'},hovermode:'closest',legend:{orientation:'h',y:1.03,yanchor:'bottom',font:{size:11}},...extra};
 Plotly.react(id,traces,layout,{responsive:true,displaylogo:false,displayModeBar:false});
}
function line(a,x,y,name,i){return {x:a.map(v=>v[x]),y:a.map(v=>v[y]),mode:'lines+markers',name,line:{color:colors[i],width:2},marker:{size:5}}}
function update(){
 let r=current,l=+el('weight').value/40,point=scan[+el('weight').value];
 el('readout').textContent=l.toFixed(3);
 el('speed').textContent=fmt(point.speed);el('stiff').textContent=fmt(point.K);
 let vals=[r.regular_sq,l*l*r.hard_sq,l*r.transport_cross],pct=vals.map(v=>point.speed_sq>1e-20?(100*v/point.speed_sq).toFixed(2)+'%':'—');
 el('shares').textContent='Signed shares at λ = '+l.toFixed(3)+'  ·  '+pct.join('  /  ');
 el('law').textContent='K(λ) = B / ‖R − λH‖²   ·   B = '+fmt(r.B)+' remains fixed.';
 draw('parts',[{type:'bar',x:['Regular','Hard × λ²','Cross × λ'],y:vals,marker:{color:colors},text:pct,textposition:'outside',cliponaxis:false}], '', 'Squared speed · rad²/gain²',false,false,{yaxis:{title:{text:'Squared speed · rad²/gain²'},range:[Math.min(0,...vals)-.12*Math.max(...vals),1.25*Math.max(...vals)],gridcolor:'#e4ebef'}});
 draw('curve',[line(scan,'weight','K','Stiffness',0),{x:[l],y:[point.K],mode:'markers',name:'Selected',marker:{size:12,color:colors[2]}}],'Reference weight λ','K · ratio/rad²',false,true);
}
function choose(){
 let i=+el('bank').value,r=current=banks[i],pre=i>=data.transport.length;
 el('more').hidden=pre;
 el('state').textContent=(pre?'Measured v96 tangents · release preview only':(data.synthetic?'Synthetic v97 test':'Measured v97 run')+' · '+r.status.replaceAll('_',' ')+' · '+r.stencil_pass+'/6 stencils · '+r.finite_count+'/16 offsets · '+data.checks+' field checks across this run')+' · e = '+fmt(r.error)+' · η₀ = '+fmt(r.eta0);
 el('theta').textContent=r.tangent_angle_deg.toFixed(3)+'°';el('factor').textContent=fmt(r.fixed_over_moving)+'×';
 scan=pre?Array.from({length:41},(_,j)=>{let weight=j/40,speed_sq=r.regular_sq+weight*weight*r.hard_sq+weight*r.transport_cross;return {weight,speed_sq,speed:Math.sqrt(speed_sq),K:r.B/speed_sq}}):rows('reference_scan');
 update();if(pre)return;
 let t=rows('curvature'),c=rows('coordinates'),f=rows('finite_transport'),s=rows('stencil_checks');
 draw('terms',[{type:'bar',orientation:'h',x:t.map(o=>o.B_term),y:['Source constraint','Witness constraint','Source form','Witness form','Source × witness'],marker:{color:t.map(o=>colors[o.B_term<0?2:1])}}],'B contribution · ratio/gain²','');
 draw('coords',['regular','hard','relative'].map((k,j)=>line(c,'coordinate',k,['Regular','Hard','Difference'][j],j)),'Source coordinate','rad/gain');
 draw('rates',[line(f,'gain_offset','relative_speed','Speed',0),{...line(f,'gain_offset','opening','Opening',1),mode:'lines',line:{dash:'dash',color:colors[1]}},{...line(f,'gain_offset','opening_fd','Angle derivative',2),mode:'markers',marker:{size:8,symbol:'circle-open',color:colors[2]}}],'Gain offset h','rad/gain',true);
 draw('paths',[line(f,'gain_offset','transverse','Transverse',1),line(f,'gain_offset','via_release_difference','Path difference',3),line(f,'gain_offset','velocity_change','Step change',2)],'Gain offset h','rad/gain',true,true);
 draw('angles',[line(f,'gain_offset','tangent_angle_deg','Tangent angle',0),{x:f.map(o=>o.gain_offset),y:f.map(o=>90),mode:'lines',name:'Orthogonal',line:{dash:'dot',color:colors[2]}}],'Gain offset h','Degrees',true);
 draw('checks',['tangent_rel_error','cross_scaled_error','B_rel_error'].map((k,j)=>line(s,'step',k,['Tangent','Cross / D','Curvature'][j],j)),'Step in normalized gain','Scaled error',true,true);
}
banks.forEach((v,i)=>el('bank').add(new Option((i>=data.transport.length?'v96 preview':data.synthetic?'v97 synthetic':'v97 measured')+'  ·  Q'+v.Q+'  /  z '+v.z+'  /  δ '+v.target_delta,i)));
el('bank').onchange=choose;el('weight').oninput=update;choose();
</script></html>"""
if __name__=='__main__':main()
