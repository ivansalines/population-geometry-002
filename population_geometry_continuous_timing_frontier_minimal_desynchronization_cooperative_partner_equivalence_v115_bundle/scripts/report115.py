from pathlib import Path
import json
from collections import Counter
R=Path(__file__).resolve().parents[1]
def export(o,out,D,run):
    mode='SYNTHETIC ONLY · Artificial coefficients' if run['synthetic'] else 'VM measurements · PCHIP shape4'
    t=['# '+D['title'],'',mode,'','## Smallest confirmed clock spread found','',
       'Search restricted to the sampled directions. Every winner passes the dense replay. A missing winner leaves other paths open. The peak and gap are sampled in p.','',
       '|Bridge|Straight|Directions|Selected coefficients|Spread|Gap|Peak|','|---|---|---:|---|---:|---:|---:|']
    for r in out['summary']:t+=[f"|{r['x']} → {r['y']}|{r['linear']}|{r['rays']}|{r['schedule']}|{r['spread']:.9g}|{r['gap']:.8g}|{r['peak']:.8g}|"]
    t+=['','## Partner contrast at full strength','','|Bridge|Model|CF|EF|Max root difference|RMS|Max gap difference|Progress at max|Verdict|','|---|---|---|---|---:|---:|---:|---:|---|']
    for r in out['partners']:
        if r['advance']==r['delay']==1:t+=['|'+'|'.join(str(r[k]) for k in ('x','model','CF','EF','max_delta','rms','gap_delta','t_max','verdict'))+'|']
    t+=['','## Checks','',f"Archived decisions replayed · {len(out['replay'])}. Changed decisions · {sum(r['previous']!=r['status'] for r in out['replay'])}.",
        f"Rays with multiple observed passing runs · {sum(r['runs']>1 for r in out['frontier'])}.",
        'A sampled discrepancy above 1e-8 distinguishes the root traces at matched progress. Agreement below tolerance is limited to the tested grid. No physical time scale is assumed.']
    (o/'SCIENTIFIC_REPORT.md').write_text('\n'.join(t)+'\n',encoding='utf8')
    (o/'run_report.json').write_text(json.dumps(run,indent=2))
    data={k:v for k,v in out.items() if k!='replay'}
    page=(R/'scripts/template.html').read_text().replace('__MODE__',mode).replace('__DATA__',json.dumps(data,allow_nan=False)).replace('__PLOT__',(R/'inputs/plotly.min.js').read_text())
    (o/'population_geometry_v115_frontier.html').write_text(page,encoding='utf8')
