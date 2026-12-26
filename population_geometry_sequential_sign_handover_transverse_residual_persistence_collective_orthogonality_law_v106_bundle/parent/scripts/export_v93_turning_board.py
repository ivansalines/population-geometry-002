#!/usr/bin/env python3
"""Offline v93 dense turning, local mixture release and adaptive sign board."""
import argparse,html,json
from pathlib import Path
import pandas as pd
def get_plotlyjs():
    try:
        from plotly.offline import get_plotlyjs as load
        return load()
    except ImportError:return Path('/usr/share/python3-plotly/plotly.js').read_text()
K='Q group experiment geometry target_delta observable z target_channel'.split()
COLS={
 'global_frontier':'error min_efficiency scope global_status global_lower global_upper global_gap ratio_tolerance multiplier_class actual_tau_excess_scaled actual_top_overlap top_slope_actual top_slope_predicted top_slope_relative_error source_inner_distance boundary_mix_abs hard_candidate_upper hard_candidate_lower probe_base_class probe_tight_class probe_wide_class probe_base_legacy_class probe_base_q_lower probe_base_q_upper probe_tight_q_lower probe_tight_q_upper max_stage gain_margin'.split()+[f'c{i}' for i in range(24)]+[f'slice_raw_{i}' for i in range(6)],
 'dual_interval_trials':'error min_efficiency scope trial stage qtol ratio q_lower q_upper tau_excess nodes sign'.split(),
 'multiplier_transition':'error criterion floor_low floor_high low_class high_class index_width'.split(),
 'local_sheet':'error min_efficiency status mix right_derivative room'.split(),
 'turning_secants':'criterion error_low error_high slope_lower slope_upper slope_class'.split(),
 'sampled_peak_candidates':'criterion error floor_low floor_high max_sample_lower'.split(),
 'release_scaling':'error min_efficiency distance_mid distance_low distance_high tau_excess top_overlap eligible source_inner_distance top_slope_relative_error'.split(),
 'release_fits':'error quantity n_samples exponent prefactor max_log_residual'.split(),
 'adaptive_retry':'error min_efficiency old_status new_status old_gap new_gap max_stage brackets_disjoint'.split(),
 'coverage':'error criterion computed unresolved feasible_or_admissible excluded_or_released transition_count'.split(),
 'parent_transition':'error floor_low floor_high low_class high_class'.split()
}
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();root=Path(a.input)
    tables={k:pd.read_csv(root/(k+'.csv')) for k in COLS};rep=json.loads((root/'run_report.json').read_text())
    groups={k:{i:g for i,g in t.groupby(K,sort=True)} for k,t in tables.items()}
    banks=[]
    for key in groups['global_frontier']:
        b={'name':' | '.join(str(v) for v in key)}
        for k,fields in COLS.items():
            t=groups[k].get(key,pd.DataFrame());b[k]=json.loads(t.reindex(columns=fields).to_json(orient='records',double_precision=15))
        banks.append(b)
    data=json.dumps(banks,separators=(',',':'),allow_nan=False).replace('</','<\\/')
    opts=''.join(f'<option value="{i}">{html.escape(b["name"])}</option>' for i,b in enumerate(banks))
    page='''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Population Geometry v93</title><style>body{font:15px system-ui;margin:24px;color:#17233b;background:#f4f6fa}h1{font-size:25px}select{max-width:100%;padding:8px}main{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:12px}.plot{height:405px;background:white;border-radius:8px}@media(max-width:850px){main{grid-template-columns:1fr}}</style><script>'''+get_plotlyjs()+'''</script></head><body><h1>Population Geometry v93 — Turning gain frontier &amp; local multiplier release</h1><p>'''+('SYNTHETIC PREFLIGHT ONLY. ' if rep['arguments']['self_test'] else 'Authenticated frozen measured banks. ')+'''All bounds evaluated in float64. Probe compatibility at finite ratio offsets is distinct from the moving-sheet local mixture criterion. Sampled peaks and descriptive scaling fits are not continuous extrema or dynamical certificates.</p><label>Bank <select id="bank">'''+opts+'''</select></label> <label>Radius <select id="radius"></select></label> <label>Cell <select id="cell"></select></label><p id="status"></p><main>'''+''.join(f'<div class="plot" id="p{i}"></div>' for i in range(16))+'''</main><script>const banks='''+data+''';const bank=document.getElementById('bank'),radius=document.getElementById('radius'),cell=document.getElementById('cell');let rows=[];const C=['probe_base','probe_tight','probe_wide','local_mix'];const pc=['#2049ad','#169b82','#dd8e22','#c73573'];function plot(i,tr,title,x,y,extra={}){Plotly.react('p'+i,tr,{title:{text:title,font:{size:15}},margin:{l:65,r:18,t:55,b:65},xaxis:{title:x},yaxis:{title:y},legend:{orientation:'h',y:-.25},paper_bgcolor:'#fff',plot_bgcolor:'#fff',font:{size:11},...extra},{responsive:true})}
function reset(){const b=banks[+bank.value],xs=[...new Set(b.global_frontier.map(t=>t.error))].sort((a,b)=>a-b);radius.innerHTML=xs.map(x=>'<option value="'+x+'">'+(100*x).toFixed(3)+'%</option>').join('');radius.value=xs.reduce((a,b)=>Math.abs(a-.06)<Math.abs(b-.06)?a:b);resetCell()}
function resetCell(){const b=banks[+bank.value],r=+radius.value;rows=b.global_frontier.filter(t=>t.error===r).sort((a,b)=>a.min_efficiency-b.min_efficiency);cell.innerHTML=rows.map((t,i)=>'<option value="'+i+'">'+(100*t.min_efficiency).toFixed(5)+'% | '+t.scope+' | '+t.multiplier_class+'</option>').join('');cell.value=Math.max(0,rows.findIndex(t=>t.scope!=='retry'&&t.multiplier_class==='interior'));render()}
const trace=(rs,x,y,n,sx=1,sy=1,mode='lines+markers')=>({x:rs.map(t=>t[x]==null?null:sx*t[x]),y:rs.map(t=>t[y]==null?null:sy*t[y]),type:'scatter',mode,name:n});const sort=(r,k)=>r.slice().sort((a,b)=>a[k]-b[k]);const eq=(a,b)=>Math.abs(a-b)<1e-12;const cls=(t)=>t==='boundary_feasible_at_probe'?1:t&&t.startsWith('boundary_excluded')?-1:0;
function intervalTrace(rs,criterion,color){return {name:criterion,x:rs.map(t=>100*t.error),y:rs.map(t=>50*(t.floor_low+t.floor_high)),error_y:{type:'data',array:rs.map(t=>50*(t.floor_high-t.floor_low)),visible:true},type:'scatter',mode:'lines+markers',line:{color},marker:{size:5,color},text:rs.map(t=>t.low_class+' → '+t.high_class)}}
function render(){const b=banks[+bank.value],r=+radius.value,q=rows[+cell.value],rr=rows.filter(t=>t.scope!=='retry'),ls=sort(b.local_sheet.filter(t=>t.error===r),'min_efficiency'),ts=b.dual_interval_trials.filter(t=>eq(t.error,r)&&eq(t.min_efficiency,q.min_efficiency)&&t.scope===q.scope),ss=sort(b.release_scaling.filter(t=>t.error===r),'distance_mid'),ev=b.multiplier_transition;
const uniqueUp=(arr,crit)=>{const a=arr.filter(t=>t.criterion===crit),counts={};a.forEach(t=>counts[t.error]=(counts[t.error]||0)+1);return sort(a.filter(t=>counts[t.error]===1&&['feasible','admissible'].includes(t.low_class)&&['excluded','released'].includes(t.high_class)),'error')};
const alltr=C.map((c,i)=>intervalTrace(uniqueUp(ev,c),c,pc[i]));const p=b.parent_transition;alltr.push({...intervalTrace(sort(p,'error'),'v92 probe (different tolerance)','#888888'),mode:'markers',marker:{symbol:'x',color:'#888888'}});
plot(0,alltr,'Sampled gain frontier — interval midpoints and half-widths','Perturbation (%)','Gain floor (%)');
plot(1,C.flatMap((c,i)=>{const v=sort(b.turning_secants.filter(t=>t.criterion===c),'error_low');return [{...trace(v,'error_high','slope_lower',c+' lower',100),line:{color:pc[i],dash:'dot'}},{...trace(v,'error_high','slope_upper',c+' upper',100),line:{color:pc[i]}}]}),'Adjacent sampled secant bounds','Right radius (%)','Gain / radius');
plot(2,C.map((c,i)=>({...intervalTrace(b.sampled_peak_candidates.filter(t=>t.criterion===c),c,pc[i]),mode:'markers',marker:{color:pc[i],size:9}})),'Eligible sampled maximum intervals','Perturbation (%)','Gain floor (%)');
plot(3,C.flatMap((c,i)=>{const v=b.coverage.filter(t=>t.criterion===c);return [{...trace(v,'error','transition_count',c+' transitions',100),line:{color:pc[i]}},{...trace(v,'error','unresolved',c+' unresolved',100),line:{color:pc[i],dash:'dot'}}]}),'Coverage — transitions and unresolved classes','Perturbation (%)','Count');
const v=rr.length?rr:rows, xv='min_efficiency';
plot(4,[trace(v,xv,'global_lower','Global lower',100),trace(v,xv,'global_upper','Feasible upper',100),trace(v,xv,'hard_candidate_upper','Moving hard candidate',100)],'Global ratio bracket versus sheet','Gain floor (%)','Worst leakage ratio');
plot(5,[trace(v,xv,'global_gap','Bracket width',100),trace(v,xv,'ratio_tolerance','Requested tolerance',100)],'Global bracket resolution','Gain floor (%)','Ratio gap',{yaxis:{type:'log',title:'Ratio gap'}});
plot(6,[trace(v,xv,'actual_tau_excess_scaled','Excess multiplier',100),trace(v,xv,'actual_top_overlap','Source top overlap',100)],'Retained source departure','Gain floor (%)','Scaled excess / overlap');
plot(7,[trace(ls,xv,'mix','Moving-sheet |mix|',100),trace(v,xv,'boundary_mix_abs','At actual witness ratio',100)],'Local release criterion — not global probe','Gain floor (%)','|mix|',{shapes:[{type:'line',xref:'paper',x0:0,x1:1,y0:1,y1:1,line:{dash:'dash',color:'#b91c1c'}}]});
plot(8,[trace(ls,xv,'right_derivative','Right derivative',100),trace(ls,xv,'room','Radius room',100)],'Local boundary derivative and room','Gain floor (%)','Dimensionless');
plot(9,['base','tight','wide','base_legacy'].map(n=>({name:n,type:'scatter',mode:'markers',x:v.map(t=>100*t.min_efficiency),y:v.map(t=>cls(t['probe_'+n+'_class']))})),'Probe sensitivity and legacy threshold','Gain floor (%)','Compatibility',{yaxis:{tickvals:[-1,0,1],ticktext:['Excluded','Unresolved','Feasible']}});
plot(10,[trace(v,xv,'top_slope_actual','Actual top / excess',100),trace(v,xv,'top_slope_predicted','Stationary expression',100),trace(v,xv,'source_inner_distance','Inner-source distance',100)],'Source stationarity diagnostic','Gain floor (%)','Dimensionless');
const fit=b.release_fits.filter(t=>t.error===r);const st=[trace(ss.filter(t=>t.eligible),'distance_mid','tau_excess','Eligible multiplier',100),trace(ss.filter(t=>t.eligible),'distance_mid','top_overlap','Eligible overlap',100),trace(ss.filter(t=>!t.eligible),'distance_mid','tau_excess','Excluded fit samples',100,1,'markers')];fit.forEach(x=>st.push({name:x.quantity+' slope '+x.exponent.toFixed(3),x:ss.map(t=>100*t.distance_mid),y:ss.map(t=>x.prefactor*t.distance_mid**x.exponent),type:'scatter',mode:'lines',line:{dash:'dot'}}));plot(11,st,'Release scaling above local mixture crossing','Gain excess (percentage points)','Excess / overlap',{xaxis:{type:'log',title:'Gain excess (percentage points)'},yaxis:{type:'log',title:'Excess / overlap'}});
plot(12,[trace(b.adaptive_retry,'error','old_gap','v92 gap',100,1,'markers'),trace(b.adaptive_retry,'error','new_gap','v93 gap',100,1,'markers')],'Archived ambiguity retry','Perturbation (%)','Ratio gap',{yaxis:{type:'log',title:'Ratio gap'}});
plot(13,[trace(ts,'trial','q_lower','q lower'),trace(ts,'trial','q_upper','q upper'),trace(ts,'trial','qtol','Sign threshold')],'Selected cell adaptive trial ledger','Trial / stage sequence','Normalized quadratic');
plot(14,Array.from({length:24},(_,i)=>trace(v,xv,'c'+i,'c'+i,100)),'Signed source coefficients','Gain floor (%)','Coefficient');
plot(15,Array.from({length:6},(_,i)=>trace(v,xv,'slice_raw_'+i,'channel '+i,100)),'Six signed slice channels','Gain floor (%)','Raw amplitude');
document.getElementById('status').textContent=q.global_status+' | '+q.multiplier_class+' | '+q.probe_base_class+' | maximum adaptive tier '+q.max_stage+' | bracket gap '+q.global_gap.toPrecision(5);}
bank.onchange=reset;radius.onchange=resetCell;cell.onchange=render;reset();</script></body></html>'''
    Path(a.output).write_text(page);print(a.output,len(banks),'banks',sum(len(b['global_frontier']) for b in banks),'cells')
if __name__=='__main__':main()
