from design import ROOT,I
import json
def export(o,out,info):
    quick=info['preflight']
    mode='Preflight · archived v108 endpoints' if quick else 'Server · recomputed endpoint grid'
    title=json.loads((ROOT/'design109.json').read_text())['title']
    payload={k:json.loads(out[k].to_json(orient='records',double_precision=15)) for k in ['summary','targets','weight_path']}
    body=(ROOT/'scripts/template109.html').read_text()
    for k,v in [('MODE',mode),('DATA',json.dumps(payload,allow_nan=False)),('PLOT',(I/'plotly.min.js').read_text())]:
        body=body.replace('__'+k+'__',v)
    (o/'population_geometry_v109_orientation.html').write_text(body,encoding='utf-8')
    (o/'run_report.json').write_text(json.dumps(info,indent=2))
    t=out['summary']
    s=t.query("route=='main' and contrast=='half'").sort_values('stride')
    p=s.query("stride==6").iloc[0]
    L=['# '+title,'',mode,'',f"{info['endpoints']:,} endpoint rows. {len(t)} comparisons. All 15 targets enter each vector.",
       '','## Cubic interpolation · half-step intervention','',
       '|Stride|Residual cosine|Linear cosine|Measured cosine|Without DE|DE residual share|DE shift share|First exponent|',
       '|---:|---:|---:|---:|---:|---:|---:|---:|']
    for a in s.itertuples():
        root='—' if a.first_power<0 else f'{a.first_power:.6f}'
        L.append(f'|{a.stride}|{a.cos_fixed:+.5f}|{a.cos_linear:+.5f}|{a.cos_shift:+.5f}|{a.cos_shift_no_DE:+.5f}|{a.DE_fixed:.2%}|{a.DE_shift:.2%}|{root}|')
    L+=['','## Stride 6 · selected during preflight','',
        f'The measured cosine is {p.cos_shift:+.7f}. The signed difference from the inverse-slope prediction is {p.nonlinear_gap:+.3g}. The cosine after halving the derivative interval is {p.cos_step_check:+.7f}. The most concentrated term by absolute product changes from {p.leader_fixed} in the residuals to {p.leader_shift} in the observed shifts.' if p.leader_fixed!=p.leader_shift else f'The leading target is {p.leader_shift} in both metrics. Measured cosine {p.cos_shift:+.7f}.',
        '','## Across sampled scales','',
        '|Route|Offset|Cases|Resolved residual vs shift reversals|Adjacent shift flips|Unresolved intervals|Reordered cases|','|---|---|---:|---:|---:|---:|---:|']
    for (r,c),g in t.groupby(['route','contrast'],sort=False):
        a=out['adjacent'].query("route==@r and contrast==@c and metric=='cos_shift'")
        L.append(f"|{r}|{c}|{len(g)}|{g.opposite_signs.sum()}|{sum(a.status=='flip')}|{sum(a.status=='unresolved')}|{sum(g.order_changes>0)}|")
    L+=['','## Diagnostics','',f'Largest absolute difference between predicted and observed cosines {abs(t.nonlinear_gap).max():.4g}. Largest change in predicted cosine on halving the derivative step {abs(t.cos_linear-t.cos_step_check).max():.4g}. Largest relative RMS error of either individual linear shift {t.linear_error.max():.4g}.',
       '', 'p varies the weighting of already measured residuals. Its roots are diagnostic. Adjacent grid sign flips are discrete comparisons. Neither identifies a physical critical point. The reference clocks differ by target. The two interventions share curves and do not provide independent replicates. Inspect weak signals and route disagreements before drawing conclusions.']
    (o/'SCIENTIFIC_REPORT.md').write_text('\n'.join(L)+'\n',encoding='utf-8')
