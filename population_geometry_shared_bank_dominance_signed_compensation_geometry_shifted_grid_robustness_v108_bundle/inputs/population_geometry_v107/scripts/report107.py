from design import ROOT,I
import json
TITLE='Population Geometry v107 — Weak-Slope Crossing Conditioning, Grid-Transfer Error & Phase-Sensitivity Decomposition Audit'
def export(o,out,run):
    q=run['preflight']
    mode='Preflight · v105 → v106' if q else 'Measured · v106 → v107'
    desc=('Retrospective replay of the archived grids. The 18 solver checks are separate.' if q else 'Full replay with 1,985 gains per bank on the same spatial discretization.')
    payload={k:json.loads(d.to_json(orient='records',double_precision=15)) for k,d in out.items() if k not in ['fresh','solver']}
    page=(ROOT/'scripts/template.html').read_text()
    for k,v in dict(MODE=mode,DESC=desc,DATA=json.dumps(payload,allow_nan=False),PLOT=(I/'plotly.min.js').read_text()).items():
        page=page.replace('__'+k+'__',v)
    (o/'population_geometry_v107_conditioning.html').write_text(page,encoding='utf-8')
    run.update(rows={k:len(v) for k,v in out.items()},scores=payload['scores'],prospective=payload.get('prospective',[]))
    (o/'run_report.json').write_text(json.dumps(run,indent=2,allow_nan=False))
    m=out['scores'].iloc[0];g=out['transfer'].query("route=='main'").set_index('pair')
    d=g.loc['DE'];c=g.loc['CD']
    n=out['network'].query("route=='main' and pair=='DE'")
    j=n.loc[n.contribution.abs().idxmax()]
    L=[f'# {TITLE}','',mode,'',desc,'','## Transfer on the main route','',
       f'The smallest absolute local slope belongs to {m.weakest}. The largest projected change at the reference zero belongs to {m.largest_forcing}. The largest absolute phase shift belongs to {m.largest_shift}. DE amplifies a common residual offset {d.condition/c.condition:.5g} times as much as CD. Its observed shift magnitude is {abs(d["shift"]/c["shift"]):.5g} times that of CD.',
       '','|Pair|Local slope|Inverse magnitude|Residual change|Shift|First order|Error|',
       '|---|---:|---:|---:|---:|---:|---:|']
    for k,r in g.sort_values('condition',ascending=False).iterrows():
        L.append(f'|{k}|{r.slope:.7g}|{r.condition:.7g}|{r.forcing:.7g}|{r["shift"]:.7g}|{r.predicted:.7g}|{r.error:.7g}|')
    L+=['','## Accounting for DE','',f'At the old DE zero, DE itself contributes {d.own:.8g} to the linearized phase shift. Pairs sharing exactly one bank contribute {d.adjacent:.8g} and disjoint pairs contribute {d.disjoint:.8g}. The largest absolute summand comes from {j.source} at {j.contribution:.8g}. These signed terms follow from the additive projection. They are algebraic contributions, with no causal interpretation.',
        '',f'DE accounts for {m.de_share:.4%} of the squared observed zero shifts on this route. This denominator differs from the v106 frozen quadratic timing error.',
        '','## Sensitivity','',
        '|Route|Weakest|Largest shift|RMS shift|Local RMSE|At zero RMSE|Newton RMSE|Max old root replay in λ|',
        '|---|---|---|---:|---:|---:|---:|---:|']
    for x in out['scores'].itertuples():
        L.append(f'|{x.route}|{x.weakest}|{x.largest_shift}|{x.observed_rms:.7g}|{x.local_rmse:.7g}|{x.zero_rmse:.7g}|{x.newton_rmse:.7g}|{x.max_replay:.7g}|')
    L+=['','The local estimate uses the new residual at the old zero. The Newton check also uses the new slope. The zero-blend estimate uses both grids at λ = 0. None of these predicts the unknown grid discrepancy from the old grid alone. Differences near the root replay scale cannot establish higher-order accuracy. Clock phase is the dimensionless blend parameter. Bank geometry and spatial resolution are shared.']
    if not q:
        L+=['','## Frozen predictions using earlier grids only','','|Route|Baseline|Timing RMSE|Largest absolute error|Signed DE error|','|---|---|---:|---:|---:|']
        for x in out['prospective'].itertuples():L.append(f'|{x.route}|{x.model}|{x.rmse:.7g}|{x.worst:.7g}|{x.de_error:.7g}|')
    (o/'SCIENTIFIC_REPORT.md').write_text('\n'.join(L)+'\n',encoding='utf-8')
