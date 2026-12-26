from pathlib import Path
import json
from collections import Counter
R=Path(__file__).resolve().parents[1]
def export(o,out,D,run):
    mode='SYNTHETIC ONLY · Artificial coefficients' if run['synthetic'] else 'VM measurements · PCHIP shape4'
    t=['# '+D['title'],'',mode,'','## Straight replay and timing recovery','']
    for prior in ('failed','unresolved','covered'):
        a=[r for r in out['bridges'] if r['prior']==prior]
        if a:t+=[f"Of {len(a)} originally {prior} links, {sum(r['winner']==0 for r in a)} pass straight refinement, {sum(r['winner']>0 and r['singles']>0 for r in a)} pass with one changed clock, {sum(r['winner']>0 and not r['singles'] for r in a)} require two within this search and {sum(r['winner']==-1 for r in a)} have no covered schedule.",'']
    t+=['Observed straight count transitions by model-event · '+str(dict(Counter(r['kind'] for r in out['events']))),'',
    '|Link|Prior|Straight|Passing singles|Passing pairs|Selected clock|Sampled peak|Sampled minimum gap|','|---|---|---|---:|---:|---|---:|---:|']
    for r in out['bridges']:
        t+=[f"|{r['x']} → {r['y']}|{r['prior']}|{r['linear']}|{r['singles']}|{r['doubles']}|{r['schedule']}|{r['peak']:.8g}|{r['gap']:.8g}|"]
    t+=['','## Limits','','Positive coefficients in a timing schedule advance progress. Negative ones delay it. Coverage applies only to the new bridge, using floating-point sufficient inequalities. Peak and gap are sample statistics. A missing winner leaves other paths open. Fold labels are numerical candidates. See README for the tests.']
    (o/'SCIENTIFIC_REPORT.md').write_text('\n'.join(t)+'\n',encoding='utf8')
    (o/'run_report.json').write_text(json.dumps(run,indent=2))
    page=(R/'scripts/template.html').read_text().replace('__MODE__',mode).replace('__DATA__',json.dumps(out,allow_nan=False)).replace('__PLOT__',(R/'inputs/plotly.min.js').read_text())
    (o/'population_geometry_v114_timing.html').write_text(page,encoding='utf8')
