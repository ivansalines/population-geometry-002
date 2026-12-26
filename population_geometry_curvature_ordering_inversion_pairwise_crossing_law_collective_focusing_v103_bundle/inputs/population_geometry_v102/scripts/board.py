from pathlib import Path
import pandas as pd,json,sys
def export(out):
    S=Path(__file__).resolve().parent
    t={n:pd.read_csv(out/(n+'.csv')) for n in ('jets','comparisons','crossings','early','paths')}
    p=t['jets'];events=t['crossings'];early=t['early']
    report=['# Population Geometry v102 — Curvature Compensation, Seventh-Order Drift & Finite-Distance Coincidence Audit','',
    'The table follows the upper Q 1269 zero. The seventh-order contribution to the cubic drift is −C₇/C₄′. The remaining terms include interactions and the change of clock.','',
    '|δ|bₕ|C₇|−C₇/C₄′|clock correction|cₕ|','|---:|---:|---:|---:|---:|---:|']
    for r in p.query('root==2').itertuples():report.append(f'|{r.delta}|{r.bh:.7f}|{r.C7:.4f}|{r.mix7:.6f}|{r.clock3:.6f}|{r.ch:.7f}|')
    report+=['','## Upper pair at δ = 0.006 and 0.009','']
    ef=early.query('d1==.006 and d2==.009 and root==2')
    if len(ef)==4:report.append(f'The four constrained fits place the graph-curvature crossing in [{ef.h.min():.9f}, {ef.h.max():.9f}]. This spread measures sensitivity to the fit, not statistical uncertainty.\n')
    else:report.append('Early curvature result needs review.')
    for r in events.query('d1==.006 and d2==.009 and root==2').itertuples():report.append(f'* {r.metric} crosses at h ≈ {r.h:.8f} with signed position difference {r.alpha_gap:+.8f}. Stability screen = {r.stable}.')
    report+=['',f'Across the {len(p)} roots, the local cubic reduces position RMSE in {sum(p.cubic_rmse<p.quadratic_rmse)} cases versus the quadratic and {sum(p.cubic_rmse<p.omit_C7_rmse)} versus omission of the direct seventh-order term. The scoring interval is [0.001, 0.006].',
    '',f'The scan records {sum(events.metric=="position")} sign changes in position difference. The upper branches show {sum((events.metric=="beff")&(events.root==2))} effective-coefficient crossings across six pairs. Coincidence of one derivative or one residual coefficient does not imply equality of positions. See comparisons.csv for the tested domains, including zero counts. Early fits are separate from the interior stencil scan. No new field-space validation or global optimality test was performed.']
    (out/'SCIENTIFIC_REPORT.md').write_text('\n'.join(report)+'\n')
    payload=json.dumps({n:json.loads(v.to_json(orient='records',double_precision=15)) for n,v in t.items()},allow_nan=False)
    s=(S/'template.html').read_text().replace('DATA102',payload).replace('PLOTLY102',(S.parent/'inputs/plotly.min.js').read_text())
    (out/'population_geometry_v102_coincidence.html').write_text(s)
    print('V102 EXPORT PASS')
if __name__=='__main__':export(Path(sys.argv[1]))
