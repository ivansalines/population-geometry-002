import json
from pathlib import Path
from collections import Counter
R=Path(__file__).resolve().parents[1]
def export(o,out,D,run):
    mode='SYNTHETIC ONLY · Six artificial terms' if run['synthetic'] else 'VM measurements · Archived v110 and v112'
    t=['# '+D['title'],'',mode,'','All reported path barriers use discrete endpoints. The checked arms screen only the newly added edges for two-root continuity.']
    cases=list(dict.fromkeys(r['case'] for r in out['pairs']))
    for c in cases:
        def rows(n):return [r for r in out[n] if r['case']==c]
        p=next(r for r in rows('pairs') if r['pair']=='CD+DF')
        counts=Counter(r['status'] for r in rows('links'))
        t+=['','## '+c,'',f"The bank contains {p['both']} states with both terms, {p['neither']} with neither and {p['mixed']} mixed states. Exact CD+DF links number {p['edges']}. Other single-pair policies reaching the opposite sector number {sum(r['opposite']>0 and r['pair']!='CD+DF' for r in rows('pairs'))}."]
        if not p['neither']:t+=['','No opposite states exist. This case cannot test a transition.']
        else:
            t+=['',f"Among the nearest links per opposite component, {counts['covered']} meet the numerical interval test, {counts['failed']} fail sampling and {counts['unresolved']} remain unresolved.",'',
             '|Opposite component|Extra changes|Links|Covered|Lowest entry peak|','|---|---:|---:|---:|---:|']
            for g in sorted(set(r['component'] for r in rows('links'))):
                a=[r for r in rows('links') if r['component']==g]
                t+=[f"|{g}|{a[0]['extra']}|{len(a)}|{sum(r['status']=='covered' for r in a)}|{min(r['entry'] for r in a):.9g}|"]
        t+=['','|Policy|Limit|Reached|Opposite|Smallest|Components|','|---|---:|---:|---:|---:|---:|']
        for r in rows('limits'):t+=['|'+'|'.join(str(r[k]) for k in ('arm','bound','reached','opposite','minimum','components'))+'|']
        for k in D['anchors']:
            a=[r for r in rows('states') if r['mask']==k]
            if a:t+=['',f'Anchor {k} · '+', '.join(r['arm']+' '+(format(r['peak'],'.8g') if r['peak']>=0 else 'unreachable') for r in a)]
    t+=['','## Scope','','Nearest permits extra changes and explicitly links each opposite component by construction. Baseline exchanges are discrete. Covered uses floating-point sufficient inequalities for straight coefficient interpolation. Failure on one line does not exclude other paths. See README for the full protocol.']
    (o/'SCIENTIFIC_REPORT.md').write_text('\n'.join(t)+'\n',encoding='utf8')
    (o/'run_report.json').write_text(json.dumps(run,indent=2))
    data={k:out[k] for k in ('limits','links','samples','pairs')}
    page=(R/'scripts/template.html').read_text().replace('__MODE__',mode).replace('__DATA__',json.dumps(data,allow_nan=False)).replace('__PLOT__',(R/'inputs/plotly.min.js').read_text())
    (o/'population_geometry_v113_bridge.html').write_text(page,encoding='utf8')
