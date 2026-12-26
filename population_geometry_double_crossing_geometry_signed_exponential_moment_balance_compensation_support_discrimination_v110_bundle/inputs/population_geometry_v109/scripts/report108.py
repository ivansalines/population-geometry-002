"""Generate an English, offline Plotly dashboard and scientific report."""
from design import ROOT,I
import json
def export(o,data,run):
    cfg=json.loads((ROOT/'design108.json').read_text())
    q=run['preflight']
    mode='Preflight · v107 interleaved samples' if q else 'Measured · fixed gain spacing'
    desc=('The four grids use archived v107 knots. The 24 fresh endpoint checks are separate.' if q else
          'All four phase grids use fresh solutions on the archived matrices.')
    n=run['knots_per_phase']
    desc+=f' Each bank has {n:,} samples per phase at gain step {run["gain_step"]:.8g}. The coarse route doubles the step.'
    payload={k:json.loads(d.to_json(orient='records',double_precision=15)) for k,d in data.items() if k in ['summary','balance','banks','selective','hybrids','phase_roots','network']}
    page=(ROOT/'scripts/template.html').read_text()
    for k,v in dict(MODE=mode,DESC=desc,DATA=json.dumps(payload,allow_nan=False),PLOT=(I/'plotly.min.js').read_text()).items():
        page=page.replace('__'+k+'__',v)
    (o/'population_geometry_v108_shifted_grid.html').write_text(page,encoding='utf-8')
    run.update(rows={k:len(v) for k,v in data.items()},summary=payload['summary'],selective=payload['selective'])
    (o/'run_report.json').write_text(json.dumps(run,indent=2,allow_nan=False))
    s=data['summary'];m=s[s.route=='main'];p=m.query('start==0 and end==0.5').iloc[0]
    a=data['selective'].query("route=='main'").set_index('bank')
    d=a.loc['D'];b=a.loc[a.alone_rms.idxmax()]
    L=['# '+cfg['title'],'',mode,'',desc,'','## Primary contrast · main cubic route, 0 to half a gain step','',
       f'The fixed two-term reconstruction CD + DF ranks {p.cd_df_rank} of 105 with relative RMS error {p.relative_rmse:.5%}. The best combination is {p.winner}. The five terms incident on D rank {p.D_rank} of six equal-size bank sets, with relative RMS error {p.D_relative:.5%}.',
       '',f'CD and DF {p.AF} on AF, {p.BF} on BF and {p.DE} on DE. The measured RMS displacement is {p.shift_rms:.7g} in λ, with {p.order_changes} positions changed. The full 15-term linearized reconstruction has RMS error {p.full_rmse:.6g}.',
       '',f'Moving only D gives RMS {d.alone_rms:.7g}. Moving its complement gives {d.rest_rms:.7g}. The cosine between these shift vectors is {d.alignment:.7f}. Moving both gives {d.joint_rms:.7g}. The RMS deviation from superposition is {d.interaction_rms:.6g}. The largest isolated response is {b.name}. The closest single-bank match to the joint shift is {a.relative_rmse.idxmin()}.',
       '','## Stability across offsets','','|Route|CD + DF first|D set first|AF, BF, DE sign pattern|Any reordered positions|','|---|---:|---:|---:|---:|']
    for k,g in s.groupby('route',sort=False):
        L.append(f'|{k}|{sum(g.cd_df_rank==1)}/6|{sum(g.D_rank==1)}/6|{sum(g.sign_hits==3)}/6|{sum(g.order_changes>0)}/6|')
    L+=['','Each route uses the six forward contrasts from four origins. They share samples and are dependent. Coarse uses the same fractions of its own step.',
        '','## Signed compensation','',
        'For a fixed target, the contribution of raw crossing j is −Q[e,j] Δyⱼ / sₑ. CD and DF are respectively disjoint and adjacent for AF and BF. Both are adjacent for DE. Their relative signs therefore depend on the projector pattern and the raw crossing changes at that target zero. The three sign labels are correlated. A common sign relation is not evidence for three independent mechanisms.',
        '','## All main-route contrasts','','|From|To|CD + DF rank|Relative RMS error|Best pair|Best bank set|AF|BF|DE|','|---:|---:|---:|---:|---|---|---|---|---|']
    for r in m.itertuples():
        L.append(f'|{r.start}|{r.end}|{r.cd_df_rank}|{r.relative_rmse:.4%}|{r.winner}|{r.bank_winner}|{r.AF}|{r.BF}|{r.DE}|')
    L+=['','## Limits','',
        'The ranking evaluates signed reconstructions using both grids. It is not a prediction of the unknown offsets. A bank set retains five terms in an algebraic projection. A selective shift instead resamples one bank and recomputes all 15 residual zeros. Both tests retain the same physical matrices and field discretization. Near-zero differences and cancellation should be compared with the full reconstruction error and route sensitivity.']
    (o/'SCIENTIFIC_REPORT.md').write_text('\n'.join(L)+'\n',encoding='utf-8')
