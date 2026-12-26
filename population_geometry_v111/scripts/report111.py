from pathlib import Path
import json
R=Path(__file__).resolve().parents[1]
def export(o,data,run):
    demo=run['synthetic']
    mode='SYNTHETIC TEST ONLY · Five artificial labels' if demo else 'VM results · v110 frozen supports'
    title=json.loads((R/'design111.json').read_text())['title']
    page=(R/'scripts/template.html').read_text()
    for k,v in [('MODE',mode),('DATA',json.dumps(data,allow_nan=False)),('PLOT',(R/'inputs/plotly.min.js').read_text())]:
        page=page.replace('__'+k+'__',v)
    (o/'population_geometry_v111_paths.html').write_text(page,encoding='utf8')
    (o/'run_report.json').write_text(json.dumps(run,indent=2))
    text=['# '+title,'','**'+mode+'**','']
    if demo:text+=['Artificial graph for software validation. No measurements from v110 enter this preview.','']
    text+=['## Minimum retained terms','','|Case|Tolerance|Any|Final only|All steps|Endpoints|Orders|Shared terms|','|---|---:|---:|---:|---:|---:|---:|---|']
    for r in data['criteria']:
        t='Signs' if r['tolerance']==1 else str(r['tolerance'])
        text.append('|'+ '|'.join(str(x) for x in [r['case'],t,r['any_size'],r['end_size'],r['path_size'],r['endpoints'],r['paths'],r['core']])+'|')
    text+=['','Any allows an isolated stable subset. Final only requires a sign-preserving path and measures precision at its endpoint. All steps bounds the worst error along the entire path. Shared terms are the intersection of all smallest reachable endpoints at the given bound. This intersection can itself fail the crossing test.','',
        '## Witness paths','']
    for r in data['criteria']:
        g=[a for a in data['witness'] if a['case']==r['case'] and a['target']==r['chosen']]
        t='signs only' if r['tolerance']==1 else str(r['tolerance'])
        text+=['### '+r['case']+' · '+t,'',f"Retain {g[-1]['members']}. Peak error {r['peak']:.8g}. Final error {r['error']:.8g}.",
        '', ' → '.join(a['removed'] for a in g),'',
        'The maximum occurs with '+', '.join(str(a['size']) for a in g if a['bottleneck'])+' terms retained.','']
    text+=['## Where does the precision cost occur?','']
    for c in sorted({r['case'] for r in data['frontier']}):
        a=max((r for r in data['frontier'] if r['case']==c and r['reachable']),key=lambda r:r['gap'])
        text+=[f"{c} · Largest difference between the optimal path peak and best reachable endpoint error is {a['gap']:.8g} at size {a['size']}. The two optima may use different subsets. See nodes.csv for the excess at a fixed destination.",'']
    text+=['## Scope','','These minima are conditional on frozen coefficients and single deletions. The three v110 checks share data. Counts are exact for the stored graph and are not probabilities. This analysis does not measure continuous paths, physical irreversibility or a universal support core.']
    (o/'SCIENTIFIC_REPORT.md').write_text('\n'.join(text)+'\n',encoding='utf8')
