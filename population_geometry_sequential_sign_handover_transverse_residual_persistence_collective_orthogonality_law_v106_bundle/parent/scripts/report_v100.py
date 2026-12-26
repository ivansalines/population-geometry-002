"""Generate the run-specific scientific results in English."""
def report_md(led,report):
    syn=report['arguments']['self_test'];roots=led['roots'];banks=led['banks']
    text=['# Population Geometry v100 — Weighted Arclength Reference, Quartic Zero-Locus & Fifth-Order Residual Audit','',
        'Synthetic fixture only.' if syn else 'The four cases use the measured v84 matrices and the frozen v99 release. Independent v100 field comparisons are appended only by the verifier.',
        '', '## Observations at quartic zeros','',
        f"The audit found {len(roots)} simple quartic zeros in the unit interval. The local fifth-order criteria pass at {report['fifth_resolved']} of these. C₄ is a coefficient of a nonnegative transport gap whose leading term remains C₂t².",
        '', '| Q | z | δ | α where C₄ vanishes | C₅ | C₆ | Initial drift | Small-h slope | C₅ fits / 6 | Dominant / 6 |',
        '|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    for r in roots:
        text.append('| {Q} | {z:g} | {target_delta:.3f} | {alpha:.9f} | {C5:+.6g} | {C6:+.6g} | {drift:+.7g} | {decimal_power:.5f} | {fifth_windows} | {dominant_windows} |'.format(**r))
    text+=['','## Separation and cancellation','',
        'The retained fraction is the magnitude of the signed sum divided by the sum of magnitudes of its four terms. The equality scale is |C₅/C₆| in weighted arclength units. It is an estimate based on two terms. Values beyond the sampled range are extrapolations.','',
        '| Q | z | δ | Quartic α | Nearest quintic α | Distance | Retained | Equality scale |',
        '|---:|---:|---:|---:|---:|---:|---:|---:|']
    for r in roots:
        text.append('| {Q} | {z:g} | {target_delta:.3f} | {alpha:.8f} | {alpha5_nearest:.8f} | {separation:.8f} | {retained_fraction:.3%} | {t_equal:.7g} |'.format(**r))
    text+=['',f"At {sum(r['separation_screen'] for r in roots)} of {len(roots)} quartic zeros the distance to the nearest quintic zero exceeds the sum of the two maximum finite-fit shifts within that case. These are sensitivity screens on overlapping windows, without an interval guarantee."]
    if not syn:
        for r in roots:
            if r['Q']==1269 and r['root_id']==2:
                text+=['', 'At Q = 1269, δ = {target_delta:.3f}, the upper quartic root leaves {C5:+.6f} from the signed contributions {A5_S0:+.6f}, {A4_S1:+.6f}, {A3_S2:+.6f} and {A2_S3:+.6f}. The ordinary extrapolations passed in {fifth_windows} windows. The stricter dominance screen passed in {dominant_windows} windows. The separate small-offset replay gives a slope of {decimal_power:.5f}.'.format(**r)]
    text+=['','## Numerical checks','',
        f"Maximum discrepancy from the v99 reference root weights is {max(b['v99_root_error'] for b in banks):.3g}." if not syn else 'Known synthetic controls include a common quartic and quintic zero.',
        '',f"The largest relative discrepancy between the analytic fifth coefficient and the decimal replay is {max(r['decimal_C5_error'] for r in roots):.4g}. The replay differentiates interpolated positions, transports the hard velocity and estimates the lower orders from finite gaps. It uses 44-digit arithmetic on the same matrix inputs, whose original precision is unchanged.",
        '',f"The largest spectral endpoint cross-check discrepancy is {max(b['spectral_error'] for b in banks):.3g}. The moving-root drift agrees with the analytic prediction in at least {min(r['drift_windows'] for r in roots)} of the six windows per root.",
        '', '## Scope','']+['- '+v for v in report['limitations']]
    return '\n'.join(text)+'\n'
