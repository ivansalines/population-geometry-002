from pathlib import Path
import json,statistics
from collections import Counter
R=Path(__file__).resolve().parents[1]
def export(o,out,D,run):
    mode='SYNTHETIC ONLY · Artificial coefficients and crests' if run['synthetic'] else 'VM measurements · PCHIP shape4'
    t=['# '+D['title'],'',mode,'','## Critical laws by active model-event','']
    for side in ['opening','closing']:
        a=[r for r in out['laws'] if r['side']==side]
        z=[r['tail'] for r in a if r['status']=='fit']
        t+=[f"{side} · {dict(Counter(r['status'] for r in a))}. Median last-six slope = {statistics.median(z) if z else 'unavailable'}.",'']
    t+=['## Signed arc crests at finest resolution, midpoint frame','','|Bridge|Model|Early|Late|Balance|Two interior peaks|','|---|---|---:|---:|---:|---:|']
    for r in out['crests']:
        if r['mode']=='arc' and r['frame']=='mid' and r['n']==D['grids'][-1]:
            t+=[f"|{r['x']} → {r['y']}|{r['model']}|{r['early_signed']:.8g}|{r['late_signed']:.8g}|{r['balance']:.8g}|{r['interior']}|"]
    t+=['','## Local profile comparison','','|Source|Model|Half-width|Same sign|Direct RMS|Mirror RMS|Flat RMS|','|---|---|---:|---|---:|---:|---:|']
    for r in out['similarity']:
        if r['mode']=='arc' and r['frame']=='mid' and r['n']==D['grids'][-1]:
            t+=[f"|{r['x']}|{r['model']}|{r['width']}|{r['same_sign']}|{r['direct_rms']:.7g}|{r['mirror_rms']:.7g}|{r['flat_rms']:.7g}|"]
    t+=['','## Additional coefficient interpolation experiment','','|N|Frame|Left|Right|','|---|---|---:|---:|']
    for r in out['handover']:t+=[f"|{r['n']}|{r['frame']}|{r['left']}|{r['right']}|"]
    t+=['','The mix coordinate interpolates archived reference and back coefficients. A sign bracket is conditional on sampled peak identity and may include a change of local maximum. Compare resolutions and frames. Profile similarity is descriptive. Read README for normalization and numerical safeguards.']
    (o/'SCIENTIFIC_REPORT.md').write_text('\n'.join(t)+'\n',encoding='utf8')
    (o/'run_report.json').write_text(json.dumps(run,indent=2))
    page=(R/'scripts/template.html').read_text().replace('__MODE__',mode).replace('__DATA__',json.dumps(out,allow_nan=False)).replace('__PLOT__',(R/'inputs/plotly.min.js').read_text())
    (o/'population_geometry_v118_crests.html').write_text(page,encoding='utf8')
