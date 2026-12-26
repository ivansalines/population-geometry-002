from pathlib import Path
import csv,json
R=Path(__file__).resolve().parents[1]
fields={}
def add(unit,**kw):
    for k,v in kw.items():fields[k]=dict(unit=unit,meaning=v)
add('mask',x='source support',y='destination support')
add('label',model='reconstruction or limiting model for screen',ray='v115 signed direction',status='covered, unresolved or failed',mode='time or normalized arc',partner='CF or EF delayed')
add('count',n='intervals per profile',root='ordered root at largest difference',uncertain='unresolved points on this scan')
add('binary',verified='four edge samples replayed',interior_ok='edge replay plus all tested interior samples passed',dense='dense timing replay')
add('diagnostic p',gap='smallest sampled separation, on selected schedule for ratios',margin='smallest sampled distance to either boundary',open_gap='gap at opening',close_gap='gap at closing',open_margin='boundary margin at opening',close_margin='boundary margin at closing',peak='maximum absolute root difference',rms='RMS over both roots and all positions',late='peak from 0.75 inclusive',early='peak before 0.75',cf1='first CF root',cf2='second CF root',ef1='first EF root',ef2='second EF root',delta1='first root CF minus EF',delta2='second root CF minus EF',length_CF='CF polyline length',length_EF='EF polyline length')
add('fraction',t='progress of sampled minimum gap or first encountered failure',position='progress or arc fraction, peak location for separation',spread='max pairwise clock difference at t=0.5')
add('dimensionless',lower_out='lower exterior radius',upper_out='upper exterior radius',opening='lower interior radius',closing='upper interior radius',width='closing minus opening',radius='scale multiplying direction',ratio='delay magnitude divided by positive advance, limiting direction at zero',advance='first confirmed DE strength',delay='corresponding delay magnitude',previous_fail='last densely failed strength below advance',amplitude='tested DE strength')
tables={}
for n,(pk,f) in dict(windows=('ray','all archived bounded runs'),edges=('ray radius','all edge probes'),separation=('model mode n','three cooperative bridges at full strength'),profiles=('model mode position','finest grid only'),ratios=('partner ratio','adaptive direction search'),grid=('partner ratio amplitude','tested amplitudes')).items():
    with (R/'preview/synthetic'/(n+'.csv')).open() as h:cols=next(csv.reader(h))
    tables[n+'.csv']=dict(primary_key=['x','y']+pk.split(),columns={k:fields[k] for k in cols},filter=f,source='v115 scan and partners with v110 terms and events or synthetic fixture',generator='scripts/inspect_population_geometry_v116.py',missing='-1 marks unavailable nonnegative metrics. Delta fields are signed. Ignore edge estimates when verified is zero.')
(R/'csv_dictionary.json').write_text(json.dumps(tables,indent=2))
