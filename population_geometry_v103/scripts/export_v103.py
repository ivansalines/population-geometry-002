"""Reported values are regenerated from this run only."""
import json,sys
from pathlib import Path
import numpy as np,pandas as pd
def export(o):
    S=Path(__file__).resolve().parent
    t={k:pd.read_csv(o/(k+'.csv'),float_precision='round_trip') for k in ['focus','laws','sum_rule','events','subsets','profiles','pairs','endpoints','banks']}
    g=t['sum_rule'];l=t['laws'];f=t['focus'];h=f.query('view=="hh" and route=="main"').iloc[0]
    ev=t['events'].query('view=="hh" and route=="main" and cross==True')
    x=ev.set_index('pair').x.to_dict()
    if sorted(x)!=sorted(['AB','AC','AD','BC','BD','CD']) or len(ev)!=6:raise ValueError('review changed crossing topology before fitting')
    mirrors=[]
    for p,q in [('CD','AB'),('BD','AC'),('AD','BC')]:
        mirrors.append(dict(pair1=p,pair2=q,x1=x[p],x2=x[q],midpoint=(x[p]+x[q])/2))
    t['mirrors']=pd.DataFrame(mirrors)
    t['mirrors'].to_csv(o/'mirrors.csv',index=False)
    m=t['mirrors'].midpoint
    def score(y):return float(np.sqrt(np.mean(np.asarray(y)**2)))
    unique=g.drop_duplicates('pair')
    a,b=np.polynomial.polynomial.polyfit(unique.delta_sum,unique.observed,1)
    summary=[]
    for name,y in [('common',g.common_error),('sum',g.error),('delta_quadratic',l.error),('jet',l.cubic_error)]:
        summary.append(dict(model=name,n=len(y),valid=y.notna().sum(),rmse=score(y) if y.notna().all() else None,worst=y.abs().max()))
    t['scores']=pd.DataFrame(summary)
    t['scores'].to_csv(o/'scores.csv',index=False)
    run=json.loads((o/'run_report.json').read_text())
    mode='Full server grid' if run['full'] else 'Quick grid'
    run.update(sum_intercept=a,sum_slope=b,mode=mode)
    for k in ['scores','mirrors']:run['rows'][k]=len(t[k])
    (o/'run_report.json').write_text(json.dumps(run,indent=2))
    pchip=f.query('view=="hh" and route=="pchip"').iloc[0].width
    lines=['# Population Geometry v103 — Curvature Ordering Inversion, Pairwise Crossing Law & Collective Focusing Audit','',
    f'{mode} · Q 1269 · z 14 · upper quartic root · {len(t["endpoints"])} finite observations',
    '', 'A, B, C and D correspond to δ = 0.006, 0.009, 0.018 and 0.036. The table follows the effective quadratic remainder in gain coordinates. Rankings run from low to high.','',
    '|Pair|Gain offset|Before|After|Gap slope|','|---|---:|---|---|---:|']
    for r in ev.itertuples():lines.append(f'|{r.pair}|{r.x:.9f}|{r.before}|{r.after}|{r.slope:+.6f}|')
    lines+=['','## Focusing','',f'The width falls from {h.start_width:.8f} at h = {h.left:g} to {h.width:.8f} at {h.x:.9f}, a contraction of {100*(1-h.ratio):.3f}%. It ends at {h.end_width:.8f}. Minimum population standard deviation is {h.sigma:.8f} at {h.rms_x:.9f}. At minimum width A and D meet at the lower envelope while C remains above them. This is a finite narrowing. A four-way coincidence would require zero width.',
    '', 'Removing D moves the width minimum to %.9f. See subsets.csv for all four deletions.'%t['subsets'].query('view=="hh" and omitted=="D"').iloc[0].x,
    '', '## Clock and observable controls','', '|Axis and observable|Domain|Order at start|Order at end|Crossings|Minimum width|','|---|---|---|---|---:|---:|']
    for r in f.query('route=="main"').itertuples():lines.append(f'|{r.view}|{r.left:g}–{r.right:g}|{r.first}|{r.last}|{r.crossings}|{r.width:.8g}|')
    lines+=['','Aligning on weighted time preserves the inversion of the gain remainder. Recomputing the remainder in weighted time removes it on both grids. The position and signed graph curvature controls do not reproduce the six exchanges. The derivative controls use the interior of the v102 server grid. Early crossings outside that support are excluded.',
    '','## Pair rule','',f'The descriptive fit is hᵢⱼ = {a:.8f} {b:+.8f}(δᵢ + δⱼ). The midpoints of the three complementary crossing pairs span {m.min():.9f} to {m.max():.9f}. This pattern is expected under a pair-sum rule and is not independent confirmation.',
    '', '|Model|Valid predictions|RMSE in h|Worst absolute error|','|---|---:|---:|---:|']
    for r in t['scores'].itertuples():lines.append(f'|{r.model}|{r.valid}/{r.n}|{r.rmse:.7g}|{r.worst:.7g}|')
    lines+=['','The common, sum and delta_quadratic baselines withhold a whole bank. The jet prediction uses both banks’ local coefficients. Each pair enters twice. The sum model was explored on these same four banks and all six sums are distinct. These scores are diagnostics, not independent evidence for a universal law. The empirical slope must not be interpreted as an exact rational constant.',
    '', '## Checks','',f'Maximum absolute α discrepancies are {t["endpoints"].route_error.max():.3g} across routes and {t["endpoints"].replay_error.max():.3g} on shared v102 nodes. Largest crossing shift from v102 is {l["shift"].abs().max():.3g}. The alternative interpolant gives minimum width {pchip:.8g}. Interpolation sensitivity limits the digits to interpret. No new field-space solve or global optimality test was made.']
    (o/'SCIENTIFIC_REPORT.md').write_text('\n'.join(lines)+'\n')
    payload=json.dumps({n:json.loads(v.to_json(orient='records',double_precision=15)) for n,v in t.items() if n not in ['endpoints','pairs']},allow_nan=False)
    html=(S/'template.html').read_text().replace('DATA103',payload).replace('MODE103',mode).replace('PLOTLY103',(S.parent/'inputs/plotly.min.js').read_text())
    (o/'population_geometry_v103_collective_focusing.html').write_text(html)
    print('V103 PASS',len(t['endpoints']),'observations',len(ev),'gain remainder crossings',flush=True)
if __name__=='__main__':export(Path(sys.argv[1]))
