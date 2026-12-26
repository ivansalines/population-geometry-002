#!/usr/bin/env python3
"""Offline v95 branch-set, signed continuation and global numerical detection board."""
import argparse,json,html
from pathlib import Path
import pandas as pd
def plotly_js():
    try:
        from plotly.offline import get_plotlyjs
        return get_plotlyjs()
    except ImportError:return Path('/usr/share/python3-plotly/plotly.js').read_text()
K='Q group experiment geometry target_delta observable z target_channel'.split()
COLS={
'handover':('gain_offset hard_ratio regular_ratio ratio_gap hard_mix hard_right signed_excess regular_class hard_pair_ratio_split hard_pair_angle hard_source_top hard_amplitude regular_source_top regular_adversary_top source_angle witness_angle_aligned witness_angle_antialigned top_axis_angle hard_root_residual regular_root_residual regular_trust_stationarity regular_source_stationarity'.split()+[f'{k}{i}' for k in ['hard_slice_','regular_slice_','hard_plus_slice_','hard_minus_slice_','regular_witness_slice_'] for i in range(6)]),
'global_frontier':'gain_offset global_status hard_candidate_relation multiplier_class global_lower global_upper global_gap signed_excess hard_ratio regular_ratio hard_minus_global_upper witness_angle_aligned witness_angle_antialigned witness_top_oriented source_angle_hard source_angle_regular'.split(),
'bias_split':'bias gain_offset q_split predicted_q_split split_error ratio_plus ratio_minus source_top'.split(),
'release_brackets':'criterion offset_low offset_high width low_class high_class sign_low sign_high'.split(),
'gap_scaling':'window_high window_low count gap_exponent gap_prefactor log_rms'.split(),
'branch_vectors':'gain_offset branch admissible nominal_leakage witness_leakage witness_norm'.split()+[f'{k}{i}' for k in ['c','d'] for i in range(24)],
'dual_interval_trials':'gain_offset trial stage qtol q_lower q_upper ratio sign'.split()
}
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();d=Path(a.input)
    tables={k:pd.read_csv(d/(k+'.csv')) for k in COLS};groups={k:{i:g for i,g in t.groupby(K,sort=True)} for k,t in tables.items()};report=json.loads((d/'run_report.json').read_text())
    banks=[]
    for key in groups['handover']:
        b={'name':' | '.join(str(v) for v in key)}
        for k,fields in COLS.items():b[k]=json.loads(groups[k].get(key,pd.DataFrame()).reindex(columns=fields).to_json(orient='records',double_precision=15))
        banks.append(b)
    data=json.dumps(banks,separators=(',',':'),allow_nan=False).replace('</','<\\/')
    opts=''.join(f'<option value="{i}">{html.escape(b["name"])}</option>' for i,b in enumerate(banks))
    page='''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Population Geometry v95</title><style>body{font:15px system-ui;margin:24px;color:#17233b;background:#f4f6fa}h1{font-size:25px}select{max-width:100%;padding:8px}main{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:12px}.plot{height:400px;background:white;border-radius:8px}@media(max-width:850px){main{grid-template-columns:1fr}}</style><script>'''+plotly_js()+'''</script></head><body><h1>Population Geometry v95 — Antipodal branch handover</h1><p>'''+('SYNTHETIC PREFLIGHT ONLY. ' if report['arguments']['self_test'] else 'Authenticated frozen measured banks. ')+'''Hard-sheet maximizers are a set of two witnesses. Formal negative excess is NOT trust-region admissible. Global separation detection is precision-dependent, not a physical switching certificate. Gain offsets are absolute percentage points.</p><label>Bank <select id="bank">'''+opts+'''</select></label> <label>Gain offset <select id="offset"></select></label><p id="status"></p><main>'''+''.join(f'<div class="plot" id="p{i}"></div>' for i in range(14))+'''</main><script>const banks='''+data+''';const bank=document.getElementById('bank'),offset=document.getElementById('offset');let local=[];
const sort=(r,k)=>r.slice().sort((a,b)=>a[k]-b[k]);const eq=(a,b)=>Math.abs(a-b)<1e-14;
const tr=(rs,x,y,n,sx=1,sy=1,mode='lines+markers')=>({x:rs.map(t=>t[x]==null?null:sx*t[x]),y:rs.map(t=>t[y]==null?null:sy*t[y]),type:'scatter',mode,name:n});
function plot(i,tr,title,x,y,extra={}){Plotly.react('p'+i,tr,{title:{text:title,font:{size:15}},margin:{l:65,r:18,t:55,b:70},xaxis:{title:x},yaxis:{title:y},legend:{orientation:'h',y:-.25},paper_bgcolor:'#fff',plot_bgcolor:'#fff',font:{size:11},...extra},{responsive:true})}
function reset(){local=sort(banks[+bank.value].handover,'gain_offset');offset.innerHTML=local.map((t,i)=>'<option value="'+i+'">'+(100*t.gain_offset).toPrecision(8)+' pp | '+t.regular_class+'</option>').join('');offset.value=Math.max(0,local.findIndex(t=>t.gain_offset>=.0005));render()}
function render(){const b=banks[+bank.value],q=local[+offset.value],g=sort(b.global_frontier,'gain_offset'),p=local.filter(t=>t.regular_class==='interior'),n=local.filter(t=>t.regular_class!=='interior'),x='gain_offset',lab='Gain offset (pp)',l=(y,name,rows=local)=>tr(rows,x,y,name,100),gr=(y,name)=>tr(g,x,y,name,100,1,'lines+markers'),m=b.bias_split,br=b.release_brackets,sc=b.gap_scaling;
plot(0,[l('hard_ratio','Hard sheet'),l('regular_ratio','Regular admissible',p),l('regular_ratio','Formal / deadband',n)],'Local leakage branches',lab,'Leakage ratio');
plot(1,[l('signed_excess','Signed τ/L − 1')],'Pole-free multiplier continuation',lab,'Signed excess');
plot(2,[l('hard_right','Hard right derivative')],'Local release condition',lab,'Room − required amplitude²');
plot(3,[l('ratio_gap','Admissible regular gap',p),l('ratio_gap','Formal / deadband',n)],'Local hard minus regular ratio',lab,'Ratio difference');
const logp=p.filter(t=>t.gain_offset>0&&t.ratio_gap>1e-12);
plot(4,[tr(logp,x,'ratio_gap','Positive-side gap',100,1,'markers')],'Conditional gap scaling (positive side)',lab,'Ratio gap',{xaxis:{title:lab,type:'log'},yaxis:{title:'Ratio gap',type:'log'}});
plot(5,[l('hard_pair_angle','Hard pair separation'),l('witness_angle_aligned','Regular to aligned',p),l('witness_angle_antialigned','Regular to anti-aligned',p)],'Hard set and admissible regular approach',lab,'Angle (degrees)');
plot(6,[l('regular_source_top','Regular oriented source',p),l('regular_source_top','Formal source',n),l('hard_source_top','Hard source')],'Signed top source component',lab,'Projection');
plot(7,[l('regular_adversary_top','Regular aligned component',p),l('hard_amplitude','Hard + amplitude'),{...l('hard_amplitude','Hard − amplitude'),y:local.map(t=>-t.hard_amplitude)}],'Gain-oriented top adversary',lab,'Projection');
plot(8,[gr('global_lower','Global numerical lower'),gr('global_upper','Global numerical upper'),gr('hard_ratio','Hard root'),gr('regular_ratio','Regular root (formal below zero)')],'Independent global sampled probes',lab,'Leakage ratio');
plot(9,[gr('witness_angle_aligned','Oracle to aligned'),gr('witness_angle_antialigned','Oracle to anti-aligned')],'Oracle witness choice (hard ties allowed)',lab,'Angle (degrees)');
plot(10,[tr(m,'bias','q_split','Measured split'),tr(m,'bias','predicted_q_split','4 a c_top')],'Fixed hard-pair source bias (not fixed gain)','Source bias','Normalized quadratic split');
const curves=['hard_slice_','regular_slice_','hard_plus_slice_','hard_minus_slice_','regular_witness_slice_'].map((k,i)=>({x:[0,1,2,3,4,5],y:[0,1,2,3,4,5].map(j=>q?.[k+j]??null),type:'scatter',mode:'lines+markers',name:['Hard nominal','Regular nominal','Hard aligned','Hard anti-aligned','Regular signed witness'][i]}));
plot(11,curves,'Six signed slice channels at selected offset','Channel','Signed coefficient');
const v=b.branch_vectors.filter(t=>q&&eq(t.gain_offset,q.gain_offset));plot(12,v.map(t=>({x:Array.from({length:24},(_,i)=>i),y:Array.from({length:24},(_,i)=>t['d'+i]),type:'scatter',mode:'lines+markers',name:t.branch+(t.admissible?'':' (formal)')})),'Physical witness coefficients','Source bank coordinate','d');
plot(13,[tr(sc,'window_high','gap_exponent','Local gap exponent',100)],'Descriptive fit window sensitivity','Upper offset (pp)','Exponent');
document.getElementById('status').textContent=q?('Selected '+(100*q.gain_offset).toPrecision(7)+' pp | '+q.regular_class+' | '+br.map(t=>t.criterion+': ['+(100*t.offset_low).toPrecision(4)+', '+(100*t.offset_high).toPrecision(4)+'] pp').join(' | ')):'No local samples';
}
bank.onchange=reset;offset.onchange=render;reset();</script></body></html>'''
    Path(a.output).write_text(page);print(a.output,len(banks),'banks')
if __name__=='__main__':main()
