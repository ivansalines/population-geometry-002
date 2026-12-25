#!/usr/bin/env python3
"""Standalone Plotly dashboard of v83 outputs, with configuration and threshold selection."""
import argparse,json,zipfile,io
from pathlib import Path
import pandas as pd
import numpy as np
from plotly.offline import get_plotlyjs
KEY='Q group experiment geometry target_delta source_center z separation observable target_channel'.split()
REG=['slice','tail','whole']
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True);p.add_argument('--out',required=True);p.add_argument('--prefix',default='population_geometry_v83');a=p.parse_args();src=Path(a.input)
    if src.is_dir():read=lambda n:pd.read_csv(src/(n+'.csv'),float_precision='round_trip')
    else:
        z=zipfile.ZipFile(src);read=lambda n:pd.read_csv(io.BytesIO(z.read(a.prefix+'/'+n+'.csv')),float_precision='round_trip')
    f,s,n,m=(read(x) for x in ('frontier','spectra','nullspaces','matched_parent'))
    maps=[{k:g for k,g in x.groupby(KEY,sort=False)} for x in (s,n,m)];data={}
    for key,g in f.groupby(KEY,sort=False):
        Q,group,exp,geo,d,center,z,sep,obs,j=key
        label=f'Q{Q} | {group} | {geo} | δ={d:g} | source={center:g} → z={z:g} | {obs} | ch {j}'
        rows={}
        for r in REG:
            h=g[g.region==r].sort_values('min_efficiency');ss=maps[0][key].query('region==@r').sort_values('eigen_index');nn=maps[1][key].query('region==@r').sort_values('relative_eigen_cutoff');mm=maps[2].get(key,pd.DataFrame());mm=mm[mm.region==r] if len(mm) else mm
            rows[r]={'e':h.min_efficiency.tolist(),'a':h.target_efficiency.tolist(),'l':h[[x+'_leakage' for x in REG]].to_numpy().tolist(),'c':h[[f'c{i}' for i in range(6)]].to_numpy().tolist(),'status':h.optimizer_status.tolist(),'spec':ss.relative_eigenvalue.tolist(),'nullcut':nn.relative_eigen_cutoff.tolist(),'cap':nn.slice_capacity.tolist(),'dim':nn.dimension.tolist(),'parent':mm[['min_efficiency','parent_objective_leakage','improvement_factor']].to_numpy().tolist() if len(mm) else []}
        data[label]=rows
    # JSON null for undefined ratios. No network resources.
    def clean(x):
        if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
        if isinstance(x,list):return [clean(v) for v in x]
        if isinstance(x,(float,np.floating)) and not np.isfinite(x):return None
        return x
    blob=json.dumps(clean(data),separators=(',',':'),allow_nan=False).replace('</','<\\/')
    html='''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Population Geometry v83 — Mobility Frontier</title><style>body{font-family:system-ui,sans-serif;margin:20px;color:#17233b;background:#f7f9fc}h1{font-size:23px;margin-bottom:4px}p{font-size:13px;color:#53617a}.controls{display:flex;flex-wrap:wrap;gap:12px;padding:12px;background:white;border:1px solid #dfe5ee;border-radius:8px}.controls label{font-size:12px;display:flex;flex-direction:column;gap:5px}.controls select{max-width:95vw;padding:7px;border:1px solid #bfc9d8;background:white;border-radius:4px}.controls label:first-child{flex:1;min-width:260px}.controls label:first-child select{width:100%}.grid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:12px;margin-top:12px}.panel{height:365px;background:white;border:1px solid #e1e6ee;border-radius:8px;min-width:0}.summary{padding:10px 0;font-size:13px} @media(max-width:850px){.grid{grid-template-columns:1fr}}</style></head><body><h1>Population Geometry v83 — Selective Mobility Frontier</h1><p>Finite static six-input bank; minimum slice efficiency constrains all three regional objectives. Points are Gram-based optimization results, not dynamic feedback. Negative Gram eigenvalues are omitted from logarithmic spectra.</p><div class="controls"><label>Configuration<select id="cfg"></select></label><label>Optimized region<select id="reg"><option>slice</option><option selected>tail</option><option>whole</option></select></label><label>Minimum efficiency<select id="eff"></select></label></div><div class="summary" id="summary"></div><div class="grid"><div class="panel" id="p1"></div><div class="panel" id="p2"></div><div class="panel" id="p3"></div><div class="panel" id="p4"></div><div class="panel" id="p5"></div><div class="panel" id="p6"></div></div><script>'''+get_plotlyjs()+'''</script><script>const DATA='''+blob+''';
const cfg=document.getElementById('cfg'), reg=document.getElementById('reg'), eff=document.getElementById('eff');const R=['slice','tail','whole'],C=['#087e8b','#7755c4','#d97706'];Object.keys(DATA).forEach(k=>cfg.add(new Option(k,k)));const preferred=Object.keys(DATA).find(k=>k.includes('Q1269 | base | reference | δ=0.006 | source=8 → z=14 | regular_orthogonal_odd | ch 0'));if(preferred)cfg.value=preferred;
const pos=v=>v>0?v:null;const pct=v=>v===null?null:v*100;const opt={responsive:true,displaylogo:false};function plot(id,tr,title,x,y,extra={}){Plotly.react(id,tr,{title:{text:title,font:{size:15}},margin:{l:65,r:24,t:48,b:62},paper_bgcolor:'#fff',plot_bgcolor:'#fff',font:{size:11},xaxis:{title:x,automargin:true},yaxis:{title:y,automargin:true},legend:{orientation:'h',y:-.25},...extra},opt)}
function reset(){let h=DATA[cfg.value][reg.value], old=eff.value;eff.innerHTML='';h.e.forEach((v,i)=>eff.add(new Option((v*100).toFixed(2)+'%',String(i))));eff.value=old&&Number(old)<h.e.length?old:String(Math.max(0,h.e.findIndex(v=>v>=.1)));draw()}
function draw(){const d=DATA[cfg.value],r=reg.value,h=d[r],i=Number(eff.value),j=R.indexOf(r);const e=h.e[i];document.getElementById('summary').textContent=`Achieved efficiency ${(100*h.a[i]).toFixed(4)}% · objective leakage ${(100*h.l[i][j]).toPrecision(5)}% · ${h.status[i]} (floating-point diagnostic)`;
let t=[];R.forEach((v,k)=>{let b=d[v];t.push({x:b.e.map(pct),y:b.l.map(q=>pos(pct(q[k]))),name:v,mode:'lines+markers',line:{color:C[k]}});if(b.parent.length)t.push({x:b.parent.map(q=>pct(q[0])),y:b.parent.map(q=>pos(pct(q[1]))),name:'v82 '+v,mode:'markers',marker:{symbol:'x',size:10,color:C[k]},showlegend:false})});plot('p1',t,'Regional Pareto frontiers','Minimum slice efficiency (%)','Complement / target (%)',{yaxis:{type:'log',title:'Complement / target (%)',automargin:true}});
plot('p2',R.map((v,k)=>({x:h.e.map(pct),y:h.l.map(q=>pos(pct(q[k]))),name:v,mode:'lines+markers',line:{color:C[k]}})),'Cross-region leakage — '+r+' optimized','Minimum efficiency (%)','Complement / target (%)',{yaxis:{type:'log',title:'Complement / target (%)',automargin:true}});
plot('p3',[{x:h.e.map(pct),y:h.a.map(pct),mode:'lines+markers',name:'achieved',line:{color:C[j]}},{x:h.e.map(pct),y:h.e.map(pct),mode:'lines',name:'minimum',line:{dash:'dash',color:'#64748b'}}],'Retained illumination','Minimum efficiency (%)','Achieved efficiency (%)');
plot('p4',[{x:[0,1,2,3,4,5],y:h.c[i],type:'bar',marker:{color:h.c[i].map(v=>v>=0?'#087e8b':'#d97706')}}],'Unit source direction at selected threshold','Source mode','Signed coefficient');
plot('p5',R.map((v,k)=>({x:[0,1,2,3,4,5],y:d[v].spec.map(pos),mode:'lines+markers',name:v,line:{color:C[k]}})),'Complement Gram spectrum','Eigenvalue index','λ / λmax',{yaxis:{type:'log',title:'Relative eigenvalue',automargin:true}});
plot('p6',R.map((v,k)=>({x:d[v].nullcut,y:d[v].cap.map(pct),text:d[v].dim.map(n=>'dimension '+n),mode:'lines+markers',name:v,line:{color:C[k]},hovertemplate:'cutoff %{x}<br>capacity %{y:.4g}%<br>%{text}<extra></extra>'})),'Near-null target capacity','Relative eigenvalue cutoff','Slice capacity (%)',{xaxis:{type:'log',title:'Relative eigenvalue cutoff',automargin:true}})}
cfg.onchange=reset;reg.onchange=reset;eff.onchange=draw;reset();</script></body></html>'''
    Path(a.out).write_text(html,encoding='utf-8');print('BOARD',len(data),'configurations',Path(a.out).stat().st_size,'bytes')
if __name__=='__main__':main()
