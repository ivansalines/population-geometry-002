from pathlib import Path
import csv,json
R=Path(__file__).resolve().parents[1]
fields={}
def add(unit,**kw):
    for k,v in kw.items():fields[k]=dict(unit=unit,meaning=v)
add('mask',x='source support',y='destination support')
add('label',prior='v114 linear status',previous='v114 trial decision',linear='dense straight decision',schedule='signed clock strengths, positive earlier, negative later',model='reconstruction or first failing or unresolved model in scan and replay, none if passing',role='linear, best or full-strength CF or EF profile',ray='signed direction normalized to max absolute coefficient one',status='covered, unresolved or failed',CF='CF decision',EF='EF decision',verdict='matched progress root comparison using design tolerance')
add('count',trial='parent trial ID',rays='directions tested',tested='radii evaluated',runs='disjoint observed passing runs',uncertain='radii unresolved')
add('diagnostic p',peak='largest sampled absolute root shift',gap='smallest sampled separation',p1='earlier root',p2='later root',error='maximum absolute root shift relative to full reference for this model',max_delta='largest absolute matched root difference',rms='RMS over both roots and all common progress samples',gap_delta='largest absolute difference between root separations')
add('fraction',t='progress coordinate',t_max='first progress at largest difference',spread='max pairwise clock difference at t=0.5')
add('dimensionless',first='lowest confirmed radius on this direction',previous_fail='last observed failure below first',radius='scale multiplying direction',advance='DE positive strength',delay='magnitude of negative partner strength')
tables={}
for n,(pk,f) in dict(summary=('','all selected bridges'),replay=('trial','all archived v114 trials or synthetic control'),frontier=('ray','all directions per bridge'),scan=('ray radius','all sampled radii after refinement'),profiles=('model role t','straight and selected plus full partner profiles where applicable'),partners=('model advance delay','three cooperative bridges or synthetic fixtures')).items():
    with (R/'preview/synthetic'/(n+'.csv')).open() as h:cols=next(csv.reader(h))
    tables[n+'.csv']=dict(primary_key=['x','y']+pk.split(),columns={k:fields[k] for k in cols},filter=f,source='v114 trials and bridges with v110 terms and events or synthetic fixture',generator='scripts/inspect_population_geometry_v115.py',missing='-1 marks invalid, unavailable or absent numeric results. Signed timing in strings may legitimately be negative. none marks missing label.')
(R/'csv_dictionary.json').write_text(json.dumps(tables,indent=2))
