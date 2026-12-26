import csv,json
from pathlib import Path
R=Path(__file__).resolve().parents[1]
fields={}
def add(u,**kw):
    for k,v in kw.items():fields[k]=dict(unit=u,meaning=v)
add('label',case='shape4 PCHIP k4, alt23 direct k23 or synthetic',arm='move policy per README',members='mask terms in bit order',removed='outgoing terms',added='incoming terms or none',status='covered, failed or unresolved across all models',pair='two terms toggled jointly',model='v110 reconstruction or toy')
add('bitmask',x='source in full sector',y='endpoint in opposite sector',mask='retained terms',component='least mask in original v112 component of state or y',target='witness endpoint')
add('count',reached='states accessible from full',opposite='accessible states lacking CD and DF',minimum='smallest accessible cardinality',components='connected components of eligible graph',extra='Hamming distance minus two',invalid='rejected model-sample combinations',both='states with both tested terms',neither='states with neither tested term',mixed='states with exactly one tested term',edges='distinct paired deletions',cross='edges joining separate baseline components',blocked='edges with both single intermediates absent',improved='strictly lowered finite baseline barriers',step='zero-based index',roots='simple interior crossings detected')
add('binary',sector='1 if both CD and DF present',near='near-boundary or critical ambiguity',covered='preceding interval passes sufficient test, zero at start')
add('fraction',t='linear progress from x to y')
add('diagnostic p',bound='inclusive discrete limit, 1 means signs only',entry='max of baseline barrier to x and cost of y',sampled_peak='worst sampled error across models if all samples pass',peak='minimum discrete peak to mask, target or any opposite state in pairs',error='maximum absolute root shift, model-specific in samples and worst across models elsewhere',p1='earlier root',p2='later root')
tables={}
for n,(pk,f) in dict(limits=('arm bound','all policies and bounds'),links=('x y','nearest per opposite component including ties'),samples=('x y model step','all nearest links and models'),states=('arm mask','all stable states'),paths=('arm target step','one shortest minimax witness per reachable anchor and best opposite target'),pairs=('pair','every unordered term pair, signs only')).items():
    with (R/'preview/synthetic'/(n+'.csv')).open() as h:cols=next(csv.reader(h))
    tables[n+'.csv']=dict(primary_key=['case']+pk.split(),columns={k:fields[k] for k in cols},filter=f,source='v112 barriers and v110 stable, terms and events or synthetic fixture',generator='scripts/inspect_population_geometry_v113.py',sign='absolute errors, nonnegative valid fields',missing='-1 unreachable, rejected or not applicable. none means empty set.')
(R/'csv_dictionary.json').write_text(json.dumps(tables,indent=2))
