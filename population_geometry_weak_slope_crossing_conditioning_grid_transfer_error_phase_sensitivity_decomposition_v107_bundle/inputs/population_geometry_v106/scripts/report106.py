from pathlib import Path
import json
from design import ROOT,I
TITLE='Population Geometry v106 — Sequential Sign Handover, Transverse Residual Persistence & Collective Orthogonality Law Audit'
def export(o,data,run):
    quick=run['preflight']
    mode='Preflight · v105 replay' if quick else 'v106 · half-step validation'
    desc=('This is a retrospective test on the 497-knot v105 bank grid. Eighteen fresh solves check the solver only.' if quick else
          'The 497-knot forecasts were fixed before testing all 993 gains per bank. Each target is re-located on the refined grid.')
    payload={k:json.loads(data[k].to_json(orient='records',double_precision=15)) for k in ['events','scores','checks','profile','forecast']}
    page=(ROOT/'scripts/template.html').read_text()
    for k,v in dict(MODE=mode,DESC=desc,DATA=json.dumps(payload,allow_nan=False),PLOT=(I/'plotly.min.js').read_text()).items():
        page=page.replace('__'+k+'__',v)
    (o/'population_geometry_v106_handover.html').write_text(page,encoding='utf-8')
    run.update(rows={k:len(v) for k,v in data.items()},scores=payload['scores'],checks=payload['checks'])
    (o/'run_report.json').write_text(json.dumps(run,indent=2,allow_nan=False))
    a=data['checks'].iloc[0];b,q=data['scores'].iloc[:2].itertuples(index=False)
    e=data['events'].iloc[:15].sort_values('rank')
    order=' → '.join(e.pair)
    L=[f'# {TITLE}','',mode,'',desc,'','## Primary result','',
       f'The initial tangent places {b.correct_ranks} of 15 crossings at the correct ranks with {b.inversions} discordant comparisons out of 105. The largest absolute event error is {b.max_error:.8g} against a minimum observed separation of {b.min_spacing:.8g}. The quadratic forecast has RMS timing error {q.rmse:.8g} versus {b.rmse:.8g} for the linear forecast.',
       '',order,'','|Main route|Minimum|Orthogonal|Gap|RMS at turn / initial RMS|','|---|---:|---:|---:|---:|',
       f'|Continuation|{a.minimum:.10f}|{a.turn:.10f}|{a.gap:.10g}|{a.relative:.8%}|']
    for p in (b,q):
        r=data['forecast'].query("route=='main' and model==@p.model").iloc[0]
        u=data['forecast'].query("route=='main' and model==@p.model").u
        L.append(f'|{p.model}|{p.forecast_minimum:.10f}|{p.forecast_turn:.10f}|{p.forecast_gap:.10g}|{r.turn_rms/(u.pow(2).mean()**.5):.8%}|')
    L+=['','## What carries the transverse residual','',
        f'The observed split is {int(a.before)} before and {15-int(a.before)} after the collective turn. The two largest contributions to the squared norm there are {" and ".join(e.nlargest(2,"share").pair)}, totaling {e.nlargest(2,"share").share.sum():.4%}. The maximum difference from a tangent-predicted share is {b.max_share_error:.6g} in fractional units.',
        '',f'The tangent predicts a signed gap error of {b.gap_rel:.6%}. Substituting measured amplitudes into the affine gap formula gives {a.gap_proxy:.10g}. This substitution is a separate consistency check. It uses the measured turn.',
        '','## Sensitivity','',
        '|Route|Model|Correct ranks|Timing RMSE|Relative gap error|Turn RMS error, relative|','|---|---|---:|---:|---:|---:|']
    for x in data['scores'].itertuples():
        L.append(f'|{x.route}|{x.model}|{x.correct_ranks}|{x.rmse:.7g}|{x.gap_rel:.6%}|{x.turn_rms_rel:.6%}|')
    L+=['',f'Main-route stationary points from symmetric differences at steps 0.0001 and 0.00005 are {a.stationary_100:.10f} and {a.stationary_50:.10f}. Their displacement from the bounded norm minimum is a numerical sensitivity diagnostic.', '', 'The weighted moment identities are exact for the affine surrogate. Agreement with the continued residual is the empirical question. The quadratic forecast is a separate local expansion. The endpoints and priors use the same six banks and field discretization. Numerical routes, including subsampling, are correlated. No new population, physical clock or universal law is inferred. See README.md for formulas and checks.']
    (o/'SCIENTIFIC_REPORT.md').write_text('\n'.join(L)+'\n',encoding='utf-8')
