#!/usr/bin/env python3
"""Offline v98 board. Use --input for the v98 output folder and --preview for the optional v97 estimates."""
import csv,json,argparse,hashlib
from pathlib import Path
def num(s):
    if s=='':return None
    if s in ('True','False'):return s=='True'
    try:return float(s)
    except ValueError:return s
def rows(f):
    with f.open(newline='',encoding='utf-8') as fp:
        return [{k:num(v) for k,v in x.items()} for x in csv.DictReader(fp)]
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=Path('population_geometry_v98'))
    p.add_argument('--output',type=Path,default=Path('population_geometry_v98_holonomy_measured.html'))
    p.add_argument('--preview',type=Path,help='Optional v97_window_preview.csv')
    a=p.parse_args()
    for line in (a.input/'output_sha256.txt').read_text().splitlines():
        h,n=line.split('  ',1)
        if hashlib.sha256((a.input/n).read_bytes()).hexdigest()!=h:raise ValueError(n)
    report=json.loads((a.input/'run_report.json').read_text())
    data={n:rows(a.input/(n+'.csv')) for n in ('release','holonomy','windows','stencil_checks')}
    data.update(synthetic=report['arguments']['self_test'],checks=report.get('independent_checks',{}).get('rows',0),preview=rows(a.preview) if a.preview else [])
    try:
        from plotly.offline import get_plotlyjs
        js=get_plotlyjs()
    except ImportError:
        js=Path('/usr/share/python3-plotly/plotly.js').read_text()
    raw=json.dumps(data,allow_nan=False).replace('<',r'\u003c')
    a.output.write_text(PAGE.replace('@@DATA@@',raw).replace('@@JS@@',js),encoding='utf-8')
    print(a.output)
PAGE="""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Population Geometry v98 | Geodesic holonomy</title>
<style>
*{box-sizing:border-box}body{margin:0;color:#122f43;background:#eff4f5;font:15px/1.48 system-ui,sans-serif}
main{width:min(1360px,95vw);margin:auto;padding:22px 0 42px}header{background:#102f40;border-radius:20px;padding:24px 30px;color:white}
h1{font-size:clamp(28px,4vw,48px);margin:8px 0;letter-spacing:-.04em;line-height:1.15}p{margin:5px 0 10px;color:#516779}header p{color:#c6dce4}
small,label{font-size:12px;letter-spacing:.08em;font-weight:650;text-transform:uppercase}header small,#state{color:#8ce4d2}
.controls,.cards,.grid{display:grid;gap:14px;margin:14px 0}.controls,.grid{grid-template-columns:repeat(2,minmax(0,1fr))}.cards{grid-template-columns:repeat(4,1fr)}
section,article,.controls{background:white;border-radius:14px;border:1px solid #dfe7ea;padding:17px;min-width:0}
article b{display:block;font:600 clamp(21px,2.4vw,32px)/1.45 system-ui;font-variant-numeric:tabular-nums;letter-spacing:-.03em;color:#08776e}
h2{font-size:18px;margin:0}select,input{font:inherit;width:100%;margin-top:7px;accent-color:#078376}select{border:1px solid #b6cbd3;padding:7px;border-radius:7px;background:white;color:inherit}
.chart{height:310px}#state{font-size:14px}#readout{float:right}footer{margin-top:14px;color:#516779}
.scroll{overflow:auto}table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;white-space:nowrap}td,th{padding:9px;text-align:right;border-bottom:1px solid #dfebef}td:first-child,th:first-child{text-align:left}th{font-size:12px;color:#456174}hr{border:none;border-top:1px solid #dfebef}
#preview{border-top:4px solid #b97731;margin:16px 0}#preview select{width:auto;margin:0 6px}#windowTable{margin-top:10px}.note{color:#096d65}.review{color:#ad4425;font-weight:bold}
@media(max-width:820px){.grid,.controls{grid-template-columns:1fr}.cards{grid-template-columns:repeat(2,1fr)}section,article{padding:12px}header{padding:20px}.chart{height:285px}}
</style>
<script>@@JS@@</script>
<main><header><small>Ivan Salines &nbsp; / &nbsp; Population Geometry &nbsp; / &nbsp; v98</small>
<h1>Geodesic holonomy</h1><p>Transverse release scaling &amp; higher-order transport curvature audit</p><div id="state"></div></header>
<section id="preview" hidden><h2>Measured v97 · preliminary estimates</h2><p>Four samples per bank and window. The split uses changes in speed and tangent angle. The total cubic estimate uses a separate fit to the path difference.</p>
<label for="window">Gain window</label><select id="window"><option value="0.0001">0.0001 – 0.001</option><option value="0.0002">0.0002 – 0.002</option></select>
<div class="scroll"><table><thead><tr><th>Bank · z · δ</th><th>T₁</th><th>C₂</th><th>C₃ fit</th><th>Speed term</th><th>Turning term</th><th>Turning / split</th><th>Residual power</th></tr></thead><tbody id="previous"></tbody></table></div></section>
<div class="controls"><div><label for="bank">v98 bank</label><select id="bank"></select></div>
<div><label for="offset">Gain offset h</label><b id="readout"></b><input type="range" min="0" max="29" step="1" value="15" id="offset"><div style="display:flex;justify-content:space-between"><span>Near release</span><span>Largest sampled gain</span></div></div></div>
<div class="cards"><article><small>Transverse / h</small><b id="tr"></b><span id="tr0"></span></article><article><small>Path gap / h²</small><b id="gap"></b><span id="gap0"></span></article><article><small>Residual / h³</small><b id="cub"></b><span id="cub0"></span></article><article><small>Turning estimate</small><b id="bend"></b><span id="bend0"></span></article></div>
<section><h2 id="summary"></h2><p id="split"></p><div class="scroll"><table id="windowTable"><thead><tr><th>Window</th><th>Transverse power</th><th>Gap power</th><th>Residual power</th><th>After cubic</th><th>Main test</th><th>Turning test</th></tr></thead><tbody id="windows"></tbody></table></div></section>
<div class="grid">
<section><h2>01 &nbsp; Rotation around the triangle</h2><p>The release, regular and hard directions define a short geodesic loop. Reversing the loop reverses the signed angle.</p><div id="area" class="chart"></div></section>
<section><h2>02 &nbsp; Transverse release</h2><p>Divide the transverse rate by h to expose its leading coefficient. The dashed line comes from the two covariant accelerations.</p><div id="trans" class="chart"></div></section>
<section><h2>03 &nbsp; Quadratic path difference</h2><p>Compare the branch result with great circles at constant speed and with the initial speeds and their derivatives matched.</p><div id="quadratic" class="chart"></div></section>
<section><h2>04 &nbsp; Cubic residual</h2><p>Subtract C₂ h² and divide by h³. Constant-speed great circles supply the zero-limit control.</p><div id="cubic" class="chart"></div></section>
<section><h2>05 &nbsp; Changes in direction</h2><p>Subtract the speed-matched geodesic result and divide by h³. Only the limit isolates the directional contribution.</p><div id="turn" class="chart"></div></section>
<section><h2>06 &nbsp; What remains after subtraction?</h2><p>Absolute residuals before and after the cubic correction. Very small values can be dominated by rounding.</p><div id="remainders" class="chart"></div></section>
<section><h2>07 &nbsp; Geometric closure</h2><p>Absolute discrepancies for the signed area, reversal, and the chord of the projected hard velocity. Log axes omit exact zeros.</p><div id="errors" class="chart"></div></section>
<section><h2>08 &nbsp; Independent acceleration checks</h2><p>Six one-sided differences test the implicit derivatives. The horizontal axis here is the differentiation step.</p><div id="stencils" class="chart"></div></section></div>
<footer>Static unit-sphere geometry at fixed perturbation radius. Velocity means radians per unit of normalized gain. The loop connects the three directions by shortest arcs. The two branches determine the vertices. Fits use overlapping windows. A successful local test does not imply global optimality or a physical time law.</footer></main>
<script id="app">
const data=@@DATA@@, el=id=>document.getElementById(id), colors=['#1967a2','#078376','#cc5a32','#7554a4'], fmt=x=>x==null?'—':Number(x.toPrecision(6)).toString();
const keys=['Q','target_delta','z','target_channel','geometry','observable','group','experiment'];
let current,f,w,s;
const rows=n=>data[n].filter(x=>keys.every(k=>x[k]===current[k])),label=r=>'Q'+r.Q+' · z'+r.z+' · '+r.target_delta;
function previous(){
 el('preview').hidden=!data.preview.length;
 el('previous').innerHTML=data.preview.filter(r=>r.h_min===+el('window').value).map(r=>'<tr><td>'+label(r)+'</td>'+[r.T1_fit,r.C2,r.C3_fit,r.C3_pace_fit,r.C3_bend_fit].map(x=>'<td>'+fmt(x)+'</td>').join('')+'<td>'+(100*r.C3_bend_fit/(r.C3_bend_fit+r.C3_pace_fit)).toFixed(2)+'%</td><td>'+fmt(r.residual_power)+'</td></tr>').join('');
}
function draw(id,traces,yt,yl=false,fd=false){
 let ax={gridcolor:'#e4ebef',automargin:true,zerolinecolor:'#9ab3bf'};
 let layout={margin:{l:65,t:10,r:20,b:55},font:{family:'system-ui',size:12,color:'#304f61'},xaxis:{...ax,title:{text:fd?'Step':'Gain offset h'},type:'log'},yaxis:{...ax,title:{text:yt},type:yl?'log':'linear'},hovermode:'closest',legend:{orientation:'h',y:1.03,yanchor:'bottom',font:{size:11}}};
 if(!fd){let h=f[+el('offset').value].gain_offset;layout.shapes=[{type:'line',x0:h,x1:h,y0:0,y1:1,yref:'paper',line:{color:'#56747e',dash:'dot',width:1}}]}
 Plotly.react(id,traces,layout,{responsive:true,displaylogo:false,displayModeBar:false});
}
function line(y,name,i,style='',a=f){return {x:a.map(v=>a===s?v.step:v.gain_offset),y:a.map(v=>typeof y==='function'?y(v):v[y]),mode:style==='limit'?'lines':'lines+markers',name,line:{color:colors[i],width:2,dash:style?'dash':'solid'},marker:{size:5}}}
function update(){
 if(!f.length)return;
 let v=f[+el('offset').value],r=current;
 el('readout').textContent=fmt(v.gain_offset);
 for(let [k,key,goal] of [['tr','T_scaled','T1'],['gap','C_scaled','C2'],['cub','C3_scaled','C3'],['bend','bending_scaled','C3_bend']]){
  el(k).textContent=fmt(v[key]);el(k+'0').textContent='Limit  '+fmt(r[goal]);
 }
 draw('area',[line('area','Area',0),line('loop_angle','Forward',1,'dash'),line('reverse_angle','Reverse',2)],'Rotation · rad');
 draw('trans',[line('T_scaled','Transverse / h',0),line(()=>r.T1,'T₁',2,'limit')],'rad / gain²');
 draw('quadratic',[line('C_scaled','Branches',0),line(x=>x.control_gap/x.gain_offset**2,'Constant',3),line(x=>x.pace_gap/x.gain_offset**2,'Speed matched',1,'dash')],'Gap / h²');
 draw('cubic',[line('C3_scaled','Scaled residual',0),line('control_cubic','Constant',3),line(()=>r.C3,'C₃',2,'limit')],'Residual / h³');
 draw('turn',[line('bending_scaled','Turning estimate',1),line(()=>r.C3_bend,'Turning limit',2,'limit')],'Signed gap difference / h³');
 draw('remainders',[line(x=>Math.abs(x.path_residual),'After C₂',0),line(x=>Math.abs(x.after_cubic),'After C₃',1),line('step_gap_error','Step change',3)],'Absolute rate',true);
 draw('errors',[line('area_error','Area',0),line('reverse_error','Reversal',1),line('chord_error','Chord',2)],'Absolute discrepancy',true);
}
function choose(){
 let r=current=data.release[+el('bank').value];f=rows('holonomy');s=rows('stencil_checks');w=rows('windows');
 el('state').textContent=(data.synthetic?'Synthetic v98 test':'Measured v98 run')+' · '+r.status.replaceAll('_',' ')+' · '+r.stencil_pass+'/6 stencils · '+r.finite_count+'/30 offsets · '+data.checks+' field checks across this run';
 el('summary').textContent='Speed and direction at release · '+r.bend_windows+'/4 windows resolve turning';
 el('split').textContent='C₃ = '+fmt(r.C3)+'   ·   Speed contribution '+fmt(r.C3_pace)+'   ·   Direction contribution '+fmt(r.C3_bend)+'   ·   Radius '+fmt(r.error);
 const pass=b=>b?'<td class="note">Pass</td>':'<td class="review">Review</td>';
 el('windows').innerHTML=w.map(x=>'<tr><td>'+fmt(x.h_min)+' – '+fmt(x.h_max)+'</td>'+[x.transverse_power,x.path_power,x.residual_power,x.post_cubic_power].map(v=>'<td>'+fmt(v)+'</td>').join('')+pass(x.passed)+pass(x.bend_resolved)+'</tr>').join('');
 el('offset').max=Math.max(f.length-1,0);el('offset').value=Math.min(+el('offset').value,+el('offset').max);
 if(!f.length){document.querySelector('.grid').hidden=true;el('readout').textContent='No resolved offsets';return}
 document.querySelector('.grid').hidden=false;update();
 draw('stencils',['acceleration_error','T1_error','C3_error'].map((k,i)=>line(k,['Acceleration','T₁','C₃'][i],i,'',s)),'Relative error',true,true);
}
data.release.forEach((v,i)=>el('bank').add(new Option((data.synthetic?'Synthetic · ':'Measured · ')+label(v),i)));
el('bank').onchange=choose;el('offset').oninput=update;el('window').onchange=previous;previous();choose();
</script></html>"""
if __name__=='__main__':main()
