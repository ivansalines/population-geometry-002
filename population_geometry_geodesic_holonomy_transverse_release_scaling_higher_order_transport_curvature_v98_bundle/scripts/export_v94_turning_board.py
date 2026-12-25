#!/usr/bin/env python3
"""Offline v94 implicit frontier derivative, root localization and branch geometry board."""
import argparse,html,json
from pathlib import Path
import pandas as pd
def plotly_js():
    try:
        from plotly.offline import get_plotlyjs
        return get_plotlyjs()
    except ImportError:return Path('/usr/share/python3-plotly/plotly.js').read_text()
K='Q group experiment geometry target_delta observable z target_channel'.split()
BASE='error kind eta ratio log_shift secular_shift eta_prime eta_second ratio_prime log_shift_prime ratio_second log_shift_second ratio_contribution secular_contribution explicit_radius_contribution curvature_directional curvature_ratio_contribution curvature_secular_contribution jac_condition root_residual first_implicit_residual second_implicit_residual source_condition top_gap bottom_gap source_speed top_projector_speed particular_speed branch_amplitude_speed room branch_amplitude mix_abs local_right_derivative source_top_overlap branch_ratio_error branch_ratio_split adversary_angle_deg source_stationarity_error'.split()
COLS={
 'implicit_frontier':BASE+[f'c{i}' for i in range(24)],
 'turning_points':BASE+'initial_low initial_high error_low error_high signature_low signature_high turning_width turning_kind stencil_agreement_count turning_status'.split(),
 'turning_zoom':BASE+'turn_error turn_offset'.split(),
 'stencil_checks':'error kind step status eta_prime eta_second stencil_first3 stencil_first5 stencil_second3 stencil_second5 first5_abs_error second5_rel_error'.split(),
 'partial_checks':'error kind direction step status first_scaled_error second_scaled_error'.split(),
 'parent_replay':'error archive_floor_low archive_floor_high eta eta_displacement interval_distance'.split(),
 'global_frontier':'error min_efficiency gain_offset turn_error turn_eta global_status global_lower global_upper global_gap hard_candidate_lower hard_candidate_upper hard_candidate_relation multiplier_class actual_tau_excess_scaled actual_top_overlap local_sheet_ratio local_mix source_angle_to_release witness_angle_gain_aligned witness_angle_gain_antialigned source_top_gain_oriented witness_top_gain_oriented'.split()+[f'slice_raw_{i}' for i in range(6)],
 'dual_interval_trials':'error gain_offset trial stage qtol q_lower q_upper ratio sign'.split(),
 'turning_witnesses':'error min_efficiency branch witness_leakage witness_norm source_top_gain_oriented witness_top_gain_oriented'.split()+[f'witness_slice_raw_{i}' for i in range(6)],
}
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();root=Path(a.input)
    tables={k:pd.read_csv(root/(k+'.csv')) for k in COLS};rep=json.loads((root/'run_report.json').read_text())
    groups={k:{i:g for i,g in t.groupby(K,sort=True)} for k,t in tables.items()}
    banks=[]
    for key in groups['implicit_frontier']:
        b={'name':' | '.join(str(v) for v in key)}
        for k,fields in COLS.items():
            t=groups[k].get(key,pd.DataFrame());b[k]=json.loads(t.reindex(columns=fields).to_json(orient='records',double_precision=15))
        banks.append(b)
    data=json.dumps(banks,separators=(',',':'),allow_nan=False).replace('</','<\\/')
    opts=''.join(f'<option value="{i}">{html.escape(b["name"])}</option>' for i,b in enumerate(banks))
    page='''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Population Geometry v94</title><style>body{font:15px system-ui;margin:24px;color:#17233b;background:#f4f6fa}h1{font-size:25px}select{max-width:100%;padding:8px}main{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:12px}.plot{height:405px;background:white;border-radius:8px}@media(max-width:850px){main{grid-template-columns:1fr}}</style><script>'''+plotly_js()+'''</script></head><body><h1>Population Geometry v94 — Implicit frontier turning and release geometry</h1><p>'''+('SYNTHETIC PREFLIGHT ONLY. ' if rep['arguments']['self_test'] else 'Authenticated frozen measured banks. ')+'''Analytic first/second derivatives of a finite static hard-boundary release curve, evaluated numerically in float64. Turning brackets are not directed-rounded interval certificates. Global oracle probes are separate sampled diagnostics.</p><label>Bank <select id="bank">'''+opts+'''</select></label> <label>Turning point <select id="turn"></select></label> <label>Gain offset <select id="offset"></select></label><p id="status"></p><main>'''+''.join(f'<div class="plot" id="p{i}"></div>' for i in range(16))+'''</main><script>const banks='''+data+''';const bank=document.getElementById('bank'),turn=document.getElementById('turn'),offset=document.getElementById('offset');let ts=[],gs=[];
const sort=(r,k)=>r.slice().sort((a,b)=>a[k]-b[k]);const eq=(a,b)=>Math.abs(a-b)<1e-10;
const tr=(rs,x,y,n,sx=1,sy=1,mode='lines+markers')=>({x:rs.map(t=>t[x]==null?null:sx*t[x]),y:rs.map(t=>t[y]==null?null:sy*t[y]),type:'scatter',mode,name:n});
function plot(i,tr,title,x,y,extra={}){Plotly.react('p'+i,tr,{title:{text:title,font:{size:15}},margin:{l:65,r:18,t:55,b:65},xaxis:{title:x},yaxis:{title:y},legend:{orientation:'h',y:-.25},paper_bgcolor:'#fff',plot_bgcolor:'#fff',font:{size:11},...extra},{responsive:true})}
function reset(){const b=banks[+bank.value];ts=b.turning_points;turn.innerHTML=ts.length?ts.map((t,i)=>'<option value="'+i+'">'+(100*t.error).toFixed(8)+'% | '+t.turning_kind+'</option>').join(''):'<option value="-1">No localized turn</option>';turn.value=ts.length?0:-1;resetOffset()}
function resetOffset(){const b=banks[+bank.value],q=ts[+turn.value];gs=q?sort(b.global_frontier.filter(t=>eq(t.turn_error,q.error)),'gain_offset'):[];offset.innerHTML=gs.length?gs.map((t,i)=>'<option value="'+i+'">'+(100*t.gain_offset).toFixed(4)+' pp</option>').join(''):'<option value="-1">No global sample</option>';offset.value=gs.length?Math.max(0,gs.findIndex(t=>t.gain_offset>0)):-1;render()}
function render(){const b=banks[+bank.value],q=ts[+turn.value],v=sort(b.implicit_frontier.filter(t=>t.kind==='archive_radius'),'error'),z=q?sort(b.turning_zoom.filter(t=>eq(t.turn_error,q.error)),'error'):[],st=q?sort(b.stencil_checks.filter(t=>t.kind==='turning'&&eq(t.error,q.error)),'step'):[],g=gs[+offset.value],tt=g?b.dual_interval_trials.filter(t=>eq(t.error,g.error)&&eq(t.gain_offset,g.gain_offset)):[],e='error';
const gtr=(field,n,scale=1)=>tr(gs,'gain_offset',field,n,100,scale),vtr=(field,n,scale=1)=>tr(v,e,field,n,100,scale),ztr=(field,n,scale=1)=>tr(z,e,field,n,100,scale);
plot(0,[vtr('eta','Implicit local root',100),tr(b.parent_replay,e,'archive_floor_low','v93 lower',100,100,'markers'),tr(b.parent_replay,e,'archive_floor_high','v93 upper',100,100,'markers'),tr(ts,e,'eta','Localized turn',100,100,'markers')],'Implicit frontier versus archived intervals','Perturbation (%)','Gain (%)');
plot(1,[vtr('eta_prime','Implicit derivative'),tr(ts,e,'eta_prime','Turning derivative',100,1,'markers')],'Analytic frontier derivative','Perturbation (%)','dη/de',{shapes:[{type:'line',xref:'paper',x0:0,x1:1,y0:0,y1:0,line:{dash:'dash',color:'#b91c1c'}}]});
plot(2,[vtr('eta_second','Analytic curvature')],'Analytic second derivative','Perturbation (%)','d²η/de²');
plot(3,[ztr('eta','Resolved local curve',100),tr(ts,e,'eta','Turning root',100,100,'markers')],'Turning-point zoom','Perturbation (%)','Gain (%)');
plot(4,[ztr('eta_prime','Derivative'),ztr('ratio_contribution','Ratio contribution'),ztr('secular_contribution','Secular contribution'),ztr('explicit_radius_contribution','Explicit radius')],'Turning balance decomposition','Perturbation (%)','Derivative contribution');
plot(5,[ztr('eta_second','Curvature'),ztr('curvature_directional','Directional second'),ztr('curvature_ratio_contribution','Ratio curvature'),ztr('curvature_secular_contribution','Secular curvature')],'Second derivative decomposition','Perturbation (%)','Curvature contribution');
plot(6,[tr(st,'step','eta_prime','Analytic first'),tr(st,'step','stencil_first3','3-point first'),tr(st,'step','stencil_first5','5-point first')],'Independent first derivative stencils','Step','Derivative',{xaxis:{type:'log',title:'Step'}});
plot(7,[tr(st,'step','eta_second','Analytic second'),tr(st,'step','stencil_second3','3-point second'),tr(st,'step','stencil_second5','5-point second')],'Independent curvature stencils','Step','Curvature',{xaxis:{type:'log',title:'Step'}});
plot(8,[vtr('jac_condition','Implicit Jacobian'),vtr('source_condition','Secular inverse')],'Conditioning across the frontier','Perturbation (%)','Condition number',{yaxis:{type:'log',title:'Condition number'}});
plot(9,[vtr('source_speed','Source speed'),vtr('top_projector_speed','Top projector speed'),vtr('particular_speed','Particular speed'),vtr('branch_amplitude_speed','Branch amplitude speed')],'Geometric motion along implicit curve','Perturbation (%)','Derivative norms / signed amplitude');
plot(10,[vtr('branch_amplitude','Antipodal amplitude'),vtr('adversary_angle_deg','Adversary angle')],'Two hard adversarial branches','Perturbation (%)','Amplitude / angle (deg)');
plot(11,[gtr('global_lower','Global lower'),gtr('global_upper','Feasible upper'),gtr('hard_candidate_lower','Hard witness lower'),gtr('hard_candidate_upper','Hard oracle upper')],'Global ratio brackets at local turn','Gain excess (percentage points)','Worst leakage ratio');
plot(12,[gtr('actual_tau_excess_scaled','Excess multiplier'),gtr('actual_top_overlap','Source top overlap'),gtr('source_top_gain_oriented','Oriented source top'),gtr('witness_top_gain_oriented','Oriented witness top')],'Release and signed top response','Gain excess (percentage points)','Normalized coordinate');
plot(13,[gtr('witness_angle_gain_aligned','Angle to gain-aligned'),gtr('witness_angle_gain_antialigned','Angle to gain-antialigned'),gtr('source_angle_to_release','Source angle')],'Branch selection near release','Gain excess (percentage points)','Angle (deg)');
plot(14,[tr(tt,'trial','q_lower','q lower'),tr(tt,'trial','q_upper','q upper'),tr(tt,'trial','qtol','Sign threshold')],'Selected sample adaptive global trials','Trial sequence','Normalized quadratic');
plot(15,Array.from({length:6},(_,i)=>gtr('slice_raw_'+i,'channel '+i)),'Six signed slice channels at turning gain','Gain excess (percentage points)','Raw amplitude');
document.getElementById('status').textContent=q?q.turning_kind+' | '+q.turning_status+' | radius bracket '+q.turning_width.toExponential(3)+' | eta second '+q.eta_second.toPrecision(6)+(g?' | global sample: '+g.global_status+' / '+g.hard_candidate_relation:''):'No localized turning point; archive and derivative plots remain available.';}
bank.onchange=reset;turn.onchange=resetOffset;offset.onchange=render;reset();</script></body></html>'''
    Path(a.output).write_text(page);print(a.output,len(banks),'banks',sum(len(b['turning_points']) for b in banks),'turning points')
if __name__=='__main__':main()
