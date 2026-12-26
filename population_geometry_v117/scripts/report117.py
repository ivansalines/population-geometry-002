from pathlib import Path
import json
from collections import Counter
R=Path(__file__).resolve().parents[1]
def export(o,out,D,run):
    mode='SYNTHETIC ONLY · Artificial coefficients' if run['synthetic'] else 'VM measurements · PCHIP shape4'
    t=['# '+D['title'],'',mode,'','## Exterior event candidates','']
    for side in ('opening','closing'):
        c=Counter(r['kind'] for r in out['boundaries'] if r['side']==side)
        t+=[side+' · '+str(dict(c)),'']
    t+=['## Vanishing delay','','|Partner|Ratio|First passing advance|Last passing advance|Endpoint cap|Spread|Unresolved|','|---|---:|---:|---:|---:|---:|---:|']
    for r in out['limit']:t+=[f"|{r['partner']}|{r['ratio']:.9g}|{r['first']:.8g}|{r['last']:.8g}|{r['cap']:.8g}|{r['spread']:.8g}|{r['uncertain']}|"]
    t+=['','## Midpoint tangent at finest resolution','','|Bridge|Model|Alignment|Normal share|Tangential peak|Normal peak|Normal peak position|','|---|---|---|---:|---:|---:|---:|']
    n=max(r['n'] for r in out['transport'])
    for r in out['transport']:
        if r['frame']=='mid' and r['n']==n:t+=[f"|{r['x']} → {r['y']}|{r['model']}|{r['mode']}|{r['normal_share']:.8g}|{r['t_peak']:.8g}|{r['n_peak']:.8g}|{r['n_at']:.8g}|"]
    t+=['','Numerical candidates describe the sampled exterior. A missing passing point cannot rule out a narrow interval. The endpoint cap alone is insufficient to guarantee two roots. Frame and resolution sensitivity are in transport.csv. See README for sentinel values and conventions.']
    (o/'SCIENTIFIC_REPORT.md').write_text('\n'.join(t)+'\n',encoding='utf8')
    (o/'run_report.json').write_text(json.dumps(run,indent=2))
    data={k:v for k,v in out.items() if k!='probes'}
    page=(R/'scripts/template.html').read_text().replace('__MODE__',mode).replace('__DATA__',json.dumps(data,allow_nan=False)).replace('__PLOT__',(R/'inputs/plotly.min.js').read_text())
    (o/'population_geometry_v117_transport.html').write_text(page,encoding='utf8')
