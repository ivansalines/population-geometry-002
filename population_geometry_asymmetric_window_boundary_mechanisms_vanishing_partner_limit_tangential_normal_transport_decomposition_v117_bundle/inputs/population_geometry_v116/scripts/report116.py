from pathlib import Path
import json
R=Path(__file__).resolve().parents[1]
def export(o,out,D,run):
    mode='SYNTHETIC ONLY · Artificial coefficients' if run['synthetic'] else 'VM measurements · PCHIP shape4'
    w=out['windows'];q=out['ratios'];s=out['separation']
    t=['# '+D['title'],'',mode,'','## Window replay','',
       f"Of {len(w)} archived bounded runs, {sum(r['verified'] for r in w)} reproduced both failed exteriors and covered interiors at the four edge samples. {sum(r['interior_ok'] for r in w)} also passed all interior probes. Inspect edges.csv before interpreting a failed replay.",'',
       '## Ratio search','',f"Bridge {q[0]['x']} to {q[0]['y']}. Smallest confirmed spreads found in the tested region.",'',
       '|Partner|Delay / advance|DE advance|Delay|Spread|Spread at 1/8|','|---|---:|---:|---:|---:|---:|']
    for k in ('CF','EF'):
        a=[r for r in q if r['partner']==k and r['spread']>=0]
        if a:
            b=min(a,key=lambda r:r['spread']);ref=next((r['spread'] for r in a if r['ratio']==.125),-1)
            t+=[f"|{k}|{b['ratio']:.9g}|{b['advance']:.9g}|{b['delay']:.9g}|{b['spread']:.9g}|{ref:.9g}|"]
        else:t+=[f'|{k}|No covered point|—|—|—|—|']
    t+=['','## Full-strength alignment','', '|Bridge|Model|Grid|Time peak|Arc peak|Arc position|Root|Arc RMS|','|---|---|---:|---:|---:|---:|---|---:|']
    for a,b in zip(s[::2],s[1::2]):
        t+=[f"|{a['x']} → {a['y']}|{a['model']}|{a['n']}|{a['peak']:.8g}|{b['peak']:.8g}|{b['position']:.7g}|p{b['root']}|{b['rms']:.8g}|"]
    t+=['','## Interpretation','','Each curve uses its own normalized Euclidean length in ordered root space. Arc residuals depend on this metric. Only the time comparison uses the original progress parameter. Sampling can miss isolated windows. Negative one denotes missing results. See README for the numerical controls.']
    (o/'SCIENTIFIC_REPORT.md').write_text('\n'.join(t)+'\n',encoding='utf8')
    (o/'run_report.json').write_text(json.dumps(run,indent=2))
    data={k:v for k,v in out.items() if k!='grid'}
    page=(R/'scripts/template.html').read_text().replace('__MODE__',mode).replace('__DATA__',json.dumps(data,allow_nan=False)).replace('__PLOT__',(R/'inputs/plotly.min.js').read_text())
    (o/'population_geometry_v116_windows.html').write_text(page,encoding='utf8')
