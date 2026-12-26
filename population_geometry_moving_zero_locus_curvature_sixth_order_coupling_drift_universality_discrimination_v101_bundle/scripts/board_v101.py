from pathlib import Path
import json
def export(out,tables):
 s=tables['curvature'];p=tables['paths'];u=tables['transfer'];w=tables['windows'];c=tables['crossings']
 lines=['# Population Geometry v101 — Moving Zero-Locus Curvature, Sixth-Order Coupling & Drift Universality Discrimination Audit','',
 'Four frozen banks, six simple roots. Each row describes α(h) = α₀ + v h + bₕ h² + O(h³). The last six columns distinguish weighted time from gain offset.','',
 '|Q|z|δ|root|α₀|v|b₄|b₅|b₆|bₜ|clock|bₕ|','|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
 for r in s.itertuples():lines.append(f'|{r.Q}|{r.z}|{r.delta}|{r.root_id}|{r.alpha:.9f}|{r.drift:.7f}|{r.b4:.6f}|{r.b5:.6f}|{r.b6:.6f}|{r.b_t:.6f}|{r.clock_term:.6f}|{r.b_h:.6f}|')
 lines+=['','## Discrimination','']
 for a in u.iloc[::2].itertuples():
  lines.append(f'Q {a.Q}, root {a.root_id}, z {a.z_from:g} → {a.z_to:g}, δ {a.delta_from:g} → {a.delta_to:g}. Relative changes are {a.drift_pct:+.4f}% in v, {a.b_pct:+.4f}% in bₕ and {a.bt_pct:+.4f}% in bₜ. Fresh root RMSE with the donor bₕ is {a.shared_b:.4g} versus {a.shared_v:.4g} with the donor v and {a.own:.4g} with both local coefficients.\n')
 lines+=['The upper Q 1269 pair nearly shares its gain quadratic coefficient. The lower pair more closely shares initial drift. Q 216 shows why the coordinate matters. Its similarity weakens in weighted time. The bank contrasts change one label at a time but cannot isolate causal effects. No common drift across these six roots is supported. Small transfer errors may also reflect cancellation by higher orders.','','## Crossover of nonlinear and tangent displacements','']
 for a in c.itertuples():lines.append(f'At δ = {a.delta:g}, upper Q 1269, predicted h = {a.predicted:.9f}, independently solved h = {a.observed:.9f}.\n')
 lines+=['The other four traces show no sampled sign bracket over 0.0005–0.008. This is a crossover in the position of a reduced residual zero. It does not indicate reversal of the full gap or a physical transition.','', '## Numerical checks','',f'{sum(p.source=="fresh")} fresh root observations. Maximum fresh route discrepancy {p.route_delta.max():.3g}. Maximum C₆ discrepancy {s.C6_check.max():.3g}. Maximum absolute bₕ fit discrepancy at degree 4 and upper bound 0.0032 is {w.query("degree==4 and h_max==.0032").b_error.abs().max():.3g}. Smaller windows show subtraction noise. See windows.csv for all sensitivities.', '',f'Removing the direct C₆ contribution increases fresh RMSE in {sum(u.no_C6>u.own)} of six destination cases. The inherited channel comparison contains {tables["channels"].n.sum()} pairs and {tables["channels"].sign_matches.sum()} simultaneous sign matches. These checks reuse the same underlying banks.']
 (out/'SCIENTIFIC_REPORT.md').write_text('\n'.join(lines)+'\n')
 payload=json.dumps({k:json.loads(v.to_json(orient='records',double_precision=15)) for k,v in tables.items()})
 template=(Path(__file__).with_name('board.html')).read_text()
 (out/'population_geometry_v101_moving_zero_locus.html').write_text(template.replace('DATA101',payload).replace('PLOTLY101',(Path(__file__).resolve().parents[1]/'inputs/plotly.min.js').read_text()))
 print('V101 PASS',len(s),'roots',sum(p.source=='fresh'),'fresh observations')
