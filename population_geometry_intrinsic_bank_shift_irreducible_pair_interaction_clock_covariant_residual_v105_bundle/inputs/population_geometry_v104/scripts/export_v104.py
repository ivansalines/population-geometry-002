from design import *
import sys
def export(o):
    report=json.loads((o/'run_report.json').read_text())
    full=report['mode']=='field'
    data={n:pd.read_csv(o/(n+'.csv')) for n in ('curves','crossings','coefficients','predictions','targets','contrasts','scores','shifts','closure') if (o/(n+'.csv')).exists()}
    mode='Field results' if full else 'Preflight · E and F pending'
    lines=['# Population Geometry v104 — Equal-Sum Pair Discrimination, Additive Crossing Geometry & Intrinsic Bank Shift Audit','',mode,'',
           'Training uses only A–D from v103. The response is the upper-root gain remainder Bₕ. hh compares it at equal gain h and th at equal weighted length t. The signed contrast is the first crossing minus the second.','',
           '|Axis|Pair contrast|Sum|Sum-only prediction|Frozen additive prediction|Observed|Sensitivity screen|','|---|---|---:|---:|---:|---:|---|']
    for r in data['targets'].query('model=="additive"').itertuples():
        obs='pending';status='pending'
        if full:
            c=data['contrasts'];item=c[(c.view==r.view)&(c['first']==r.first)].iloc[0]
            obs=f'{item.observed:+.9g}';status=item.status
        lines.append(f'|{r.view}|{r.first} − {r.second}|{r.delta_sum:.3f}|0|{r.predicted:+.9g}|{obs}|{status}|')
    lines+=['','## Interpretation','',
        'The primary contrast is BC − EF on h. A sign-resolved difference challenges a sum-only law in these finite banks. A closer additive prediction is evidence about this contrast only. The sensitivity screen covers routing, sampling, interpolation and direct refinement where available. It cannot resolve shared field discretization bias.']
    if not full:
        lines+=['','The four inherited banks were replayed on the quick grid. The E and F field code was tested only on a small synthetic fixture, excluded from every scientific comparison. The field run is required for all three observed contrasts.']
    if 'scores' in data:
        lines+=['','## Nine held-out crossings per coordinate','','|View|Model|RMSE|Largest absolute error|','|---|---|---:|---:|']
        for r in data['scores'].itertuples():lines.append(f'|{r.view}|{r.model}|{r.rmse:.7g}|{r.worst:.7g}|')
    if 'closure' in data:
        for v,g in data['closure'].groupby('view'):
            lines.append(f'\nFor {v}, maximum disagreement of the three complementary sums is {g.spread.max():.7g} over {len(g)} quartets. The post-fit bank contributions are descriptive and share crossing data.')
    (o/'SCIENTIFIC_REPORT.md').write_text('\n'.join(lines)+'\n')
    payload=json.dumps({n:json.loads(t.to_json(orient='records',double_precision=15)) for n,t in data.items()},allow_nan=False)
    s=(ROOT/'scripts/template.html').read_text().replace('MODE104',mode).replace('DATA104',payload).replace('PLOTLY104',(I/'plotly.min.js').read_text())
    (o/'population_geometry_v104_equal_sum.html').write_text(s)
if __name__=='__main__':export(Path(sys.argv[1]))
