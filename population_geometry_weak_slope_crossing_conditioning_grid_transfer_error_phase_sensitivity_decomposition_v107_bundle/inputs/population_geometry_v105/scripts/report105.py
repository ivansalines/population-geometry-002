from pathlib import Path
import json
from design import ROOT,I,PAIRS
import numpy as np
TITLE='Population Geometry v105 — Intrinsic Bank Shift, Irreducible Pair Interaction & Clock-Covariant Residual Audit'
def export(o,data,quick,run):
    for k,v in data.items():
        if not np.isfinite(v.select_dtypes('number').values).all():raise ValueError(k)
        v.to_csv(o/(k+'.csv'),index=False)
    mode='Preflight · v104 samples' if quick else 'v105 · refined gain grid'
    explain=('The curves use the authenticated v104 sample grid. The 18 fresh endpoint checks are separate.' if quick else 'All 2,982 samples were recomputed on the archived matrices. Physical mesh and bank identities are unchanged.')
    payload={k:json.loads(data[k].to_json(orient='records',double_precision=15)) for k in 'metrics sweep path transport turns shifts quadratic deletions'.split()}
    html=(ROOT/'scripts/template.html').read_text()
    for k,v in dict(MODE=mode,EXPLAIN=explain,LAST=str(len(data['sweep'])//4-1),PAIRS=''.join('<option>'+p+'</option>' for p in PAIRS),
                     DATA=json.dumps(payload,allow_nan=False),PLOTLY=(I/'plotly.min.js').read_text()).items():
        html=html.replace('__'+k+'__',v)
    (o/'population_geometry_v105_clock_residual.html').write_text(html,encoding='utf-8')
    run.update(rows={k:len(v) for k,v in data.items()},metrics=payload['metrics'],turns=payload['turns'],quadratic=payload['quadratic'])
    (o/'run_report.json').write_text(json.dumps(run,indent=2,allow_nan=False))
    m=data['metrics'];h,t,g=list(m.itertuples())
    r=data['references'];q=data['quadratic'];w=data['transport'];s=data['sensitivity']
    T=data['turns'];a=T[T.route=='main']
    def norm(x):return np.mean(x*x)**.5
    lines=[f'# {TITLE}',mode,explain,
    '## Signed projections and prediction',
    '|View|RMS residual|Peak magnitude|RMS / SD|Cosine vs gain|Opposite signs|LOO additive|LOO product|LOO clock|',
    '|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    for v,b in zip(m.itertuples(),q.itertuples()):
        lines.append(f'|{v.view}|{v.rms:.8g}|{v.peak:.8g}|{v.fraction:.6g}|{v.cos_h:.9f}|{v.opposite_h}/15|{v.loo_add:.8g}|{v.loo_product:.8g}|{b.loo_clock:.8g}|')
    lines+=['','Each LOO column gives the root mean square of 15 held-out errors after refitting. Compare them within rows. Absolute errors use the original coordinate of that row.',
    '## What changes with the clock',
    f'The raw weighted clock reverses {t.opposite_h} signs relative to gain. After the common inverse map, {g.opposite_h} signs differ. The six individual clocks used separately as shared references give cosines with gain from {r.cos_h.iloc[:6].min():.9f} to {r.cos_h.iloc[:6].max():.9f}.',
    f'The raw t decomposition gives RMS {norm(w.warp):.8g} for common curvature acting on the additive fit, {norm(w.carried):.8g} for the carried gain residual and {norm(w.alignment):.8g} for bank realignment. These are signed vectors. Their norms do not add. In gain units the RMS of the projected realignment is {norm(w.q_residual):.8g}.']
    for v in a.itertuples():
        lines.append(f'At λ = {v.lam:.10f} the raw residual is orthogonal to its initial direction. Raw RMS is {v.raw_rms:.8g} and pulled RMS is {v.pull_rms:.8g}. Across all detected brackets the refined locations span {T.lam.min():.9f} to {T.lam.max():.9f}. This parameter describes a clock blend, not a physical threshold.')
    lines+=['## Identifiability',
      f'On gain, the projected product and projected squared crossing vector have cosine {q.cos_templates.iloc[0]:.9f}. A monotone map h + k h² with k = {q.k.iloc[0]:.8f} leaves RMS {q.reclocked_rms.iloc[0]:.8g} in transformed units. This fitted counterexample and the independently defined mean clock answer different questions. A nonzero residual excludes exact additivity in the specified coordinate within our numerical screen. It does not by itself identify a physical pair coupling.',
      f'Bank order survives {int(data["deletions"].order_stable.sum())}/18 deletion checks. Largest residual change across alternate routes and views is {s.max_change.max():.7g} in the corresponding coordinate. Largest absolute crossing difference from matching v104 routes is {data["replay"].change.abs().max():.7g}.',
      'The parent field mesh is shared. Deterministic interpolation and route comparisons do not bound field bias. The 15 edges share vertices and the exploratory alternatives were examined on this bank set. New bank spacings and a clock specified independently of these outcomes would test discrimination.']
    (o/'SCIENTIFIC_REPORT.md').write_text('\n'.join(x if x.startswith('|') else '\n'+x+'\n' for x in lines).strip()+'\n')
