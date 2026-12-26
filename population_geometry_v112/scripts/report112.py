from pathlib import Path
import json
R=Path(__file__).resolve().parents[1]
def export(o,out,run):
    mode='SYNTHETIC TEST ONLY · Five artificial labels' if run['synthetic'] else 'VM results · Archived v111 graph'
    title=json.loads((R/'design112.json').read_text())['title']
    page=(R/'scripts/template.html').read_text()
    d={k:v for k,v in out.items() if k not in ('endpoints','components')}
    for k,v in [('MODE',mode),('DATA',json.dumps(d,allow_nan=False)),('PLOT',(R/'inputs/plotly.min.js').read_text())]:
        page=page.replace('__'+k+'__',v)
    (o/'population_geometry_v112_exchange.html').write_text(page,encoding='utf8')
    (o/'run_report.json').write_text(json.dumps(run,indent=2))
    t=['# '+title,'','**'+mode+'**','']
    if run['synthetic']:t+=['Artificial graph for software validation. No VM measurements enter this preview.','']
    t+=['Each policy starts at the complete set. Delete allows single removals. Return adds single insertions. Swap adds one-for-one exchanges to deletions. Combined permits all three moves. Every visited state must satisfy the original sign checks.','']
    for case in dict.fromkeys(r['case'] for r in out['thresholds']):
        def rows(k):return [r for r in out[k] if r['case']==case]
        t+=['## '+case,'','|Policy|Limit|Reachable|Strong components|Smallest size|Endpoints|Common terms|','|---|---:|---:|---:|---:|---:|---|']
        for r in rows('thresholds'):
            t.append('|'+ '|'.join(str(r[k]) for k in ('arm','bound','reachable','components','minimum','endpoints','core'))+'|')
        anchors={r['target'] for r in rows('routes') if r['anchor']}
        t+=['','### Minimum peaks for identical destinations','','|Mask|Destination|Delete|Return|Swap|Combined|','|---:|---|---:|---:|---:|---:|']
        for r in rows('barriers'):
            if r['mask'] in anchors:
                t.append('|'+str(r['mask'])+'|'+r['members']+'|'+'|'.join(f"{r[k]:.7g}" if r[k]>=0 else 'unreachable' for k in ['delete','return','swap','combined'])+'|')
        for baseline in ['delete','return','swap']:
            g=rows('barriers')
            new=sum(r[baseline]<0<=r['combined'] for r in g)
            improved=sum(0<=r['combined']<r[baseline] for r in g)
            t+=['',f'Compared with {baseline}, the combined policy reaches {new} additional destinations and strictly lowers {improved} finite barriers.']
        t+=['','### First move','', 'At the full set no absent term can enter. Every policy must start with a deletion, so the first admissible peak is shared. Check first_moves in thresholds.csv.']
    t+=['','## Limits','','One is the sign-only bound. Strong components count mutually accessible states, including isolated vertices. The atomic exchange checks both endpoints. A blocked exchange lacks a two-step realization at that peak through either intersection or union. Longer alternatives are assessed by comparing optimal policies. No continuous exchange or physical reversibility is inferred. Counts refer to shortest paths at the stated bound.']
    (o/'SCIENTIFIC_REPORT.md').write_text('\n'.join(t)+'\n',encoding='utf8')
