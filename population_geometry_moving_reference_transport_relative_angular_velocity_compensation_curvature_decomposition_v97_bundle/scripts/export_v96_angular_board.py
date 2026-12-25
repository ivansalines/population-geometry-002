"""Offline angular stiffness board. Run with --input DIR --output FILE.html."""
import argparse,json
from pathlib import Path
import pandas as pd
def runtime():
    try:
        from plotly.offline import get_plotlyjs
        return get_plotlyjs()
    except ImportError:return Path('/usr/share/python3-plotly/plotly.js').read_text()
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True,type=Path);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
r=json.loads((a.input/'run_report.json').read_text());data={}
for name in ['stiffness','tangents','continuation','stencils','parent_replay']:
    t=pd.read_csv(a.input/(name+'.csv'),float_precision='round_trip')
    data[name]=t.astype(object).where(t.notna(),None).to_dict(orient='records')
page="""<!doctype html><html lang="it"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Population Geometry v96</title>
<style>body{margin:0 auto;padding:24px;max-width:1460px;font:16px system-ui;color:#162f43;background:#eff4f6}h1{font-size:clamp(22px,3vw,34px);margin:8px 0}header{color:#08665d;font-weight:650}select{font:inherit;padding:8px;border:1px solid #aac2c6;border-radius:6px}main{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,505px),1fr));gap:14px}main div{min-width:0}section{display:flex;flex-wrap:wrap;gap:24px;margin:20px 0}strong{font-size:22px;display:block}small{color:#476272}.chart{height:375px;border-radius:10px;overflow:hidden}p{line-height:1.55}</style><script>JS_RUNTIME</script>
<header>POPULATION GEOMETRY v96 · DATA_KIND</header><h1>Rilascio angolare e rigidità di compensazione</h1>
<p>Raggio fisso. Gli angoli sono in radianti. Il riferimento mobile segue il testimone hard allineato allo stesso guadagno. Il riferimento fisso conserva la direzione alla soglia.</p>
<label>Banco <select id="bank"></select></label> <label>Riferimento <select id="ref"><option value="moving">Mobile</option><option value="fixed">Fisso</option></select></label>
<section id="summary"></section><main></main><p>Il divario stabile usa i vincoli esatti delle branche. Le differenze dirette possono perdere cifre vicino allo zero. Le verifiche riguardano il modello statico locale.</p>
<script>const D=PAYLOAD;
const bank=document.getElementById('bank'),ref=document.getElementById('ref'),main=document.querySelector('main');
D.stiffness.forEach((s,i)=>bank.add(new Option('Q '+s.Q+' · z '+s.z+' · δ '+s.target_delta,i)));
for(let i=0;i<8;i++){let x=document.createElement('div');x.id='p'+i;x.className='chart';main.append(x)}
function show(){
let s=D.stiffness[+bank.value],same=t=>['Q','z','target_delta','target_channel','geometry','observable'].every(k=>t[k]===s[k]),c=D.continuation.filter(same).filter(t=>t.admissible_side),f=D.stencils.filter(same),t=D.tangents.filter(same),mov=ref.value==='moving',k=mov?s.K_theta:s.K_fixed,th=mov?'angle_rad':'fixed_angle_rad',coef=mov?'K_stable':'K_fixed',a=mov?s.angular_slope:s.fixed_slope;
document.getElementById('summary').innerHTML=[['K / rad²',k.toPrecision(8)],['Pendenza angolare',a.toPrecision(7)],['Coefficiente quadratico',s.gap_quadratic.toPrecision(7)],['Controlli mobili',s.stencil_pass+' / '+f.length],['Esito mobile',s.status]].map(v=>'<div><small>'+v[0]+'</small><strong>'+v[1]+'</strong></div>').join('');
const line=(name,fn,rows=c,xf=r=>100*r.gain_offset)=>({name,x:rows.map(xf),y:rows.map(fn),mode:'lines+markers',type:'scatter'});
const lab='Incremento di guadagno (punti percentuali)';
function plot(i,title,tr,y,x=lab,xt='log',yt='linear'){Plotly.react('p'+i,tr,{title:{text:title,font:{size:16}},margin:{t:52,b:75,l:80,r:24},xaxis:{title:x,type:xt},yaxis:{title:y,type:yt},legend:{orientation:'h',y:-.26},colorway:['#00786e','#d65d32','#426bc3','#8e5792'],font:{family:'system-ui',size:11}},{responsive:true,displaylogo:false})}
plot(0,'Convergenza della rigidità',[line('Stabile',r=>r[coef]),line('Limite',r=>k)],'K / rad²');
plot(1,'Pendenza angolare',[line('Angolo / incremento',r=>r[th]/r.gain_offset),line('Limite',r=>a)],'rad / guadagno');
plot(2,'Divario di leakage e previsione locale',[line('Stabile',r=>r.gap_stable,c,r=>r[th]),line('K θ²',r=>k*r[th]**2,c,r=>r[th])],'Divario','Angolo (rad)','log','log');
plot(3,'Effetto della sottrazione diretta',[line('Diretto',r=>r.gap_raw/r[th]**2),line('Stabile',r=>r[coef])],'K / rad²');
plot(4,'Confronto fra i riferimenti',[line('Mobile',r=>r.angle_rad),line('Fisso',r=>r.fixed_angle_rad)],'Angolo (rad)',lab,'log','log');
plot(5,'Controllo a cinque punti · mobile',[line('Errore relativo',r=>r.K_rel_error,f,r=>r.step)],'Errore relativo','Passo frazionario','log','log');
plot(6,'Tangenti dei testimoni',[...t.filter(r=>r.quantity.endsWith('_d')).map(r=>({name:r.quantity,x:Array.from({length:24},(_,i)=>i),y:Array.from({length:24},(_,i)=>r['v'+i]),mode:'lines+markers'}))],'Derivata','Coordinata','linear');
plot(7,'Bilancio quadratico · mobile',[{type:'bar',x:['Sorgente','Testimone','Forma totale','Somma'],y:[s.K_source,s.K_witness,s.K_cross_full,s.K_quadratic]}],'Contributo a K','','category');}
bank.onchange=ref.onchange=show;show()</script></html>"""
page=page.replace('DATA_KIND','PREFLIGHT SINTETICO' if r['arguments']['self_test'] else 'BANCHI MISURATI').replace('PAYLOAD',json.dumps(data,allow_nan=False).replace('</','<\\/')).replace('JS_RUNTIME',runtime())
a.output.write_text(page,encoding='utf-8')
