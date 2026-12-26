from pathlib import Path
import csv,json
R=Path(__file__).resolve().parents[1]
fields={}
def add(unit,**kw):
    for k,v in kw.items():fields[k]=dict(unit=unit,meaning=v)
add('mask',x='source support',y='destination support')
add('label',model='reconstruction or limiting model',ray='v116 signed direction',side='opening or closing',kind='event candidate or classification per README',status='covered, unresolved or failed',mode='time or normalized arc',partner='CF or EF delayed',frame='tangent to midpoint, CF or EF')
add('count',n='intervals per profile',active='models without exterior coverage',count='roots at the failed sample',uncertain='unresolved points on this scan',tested='unique advances tested',skipped='undefined tangent samples')
add('binary',dense='dense timing replay',boundary='cap boundary p=0 or p=1')
add('diagnostic p',gap='smallest sampled separation',margin='smallest sampled distance to either boundary',p='candidate event location',distance='Euclidean separation',tangent='signed tangent projection',normal='signed left-normal projection',t_peak='maximum absolute tangent projection',n_peak='maximum absolute normal projection')
add('fraction',t='progress of event, smallest gap or encountered failure',position='progress or arc fraction',spread='max pairwise clock difference at first confirmed advance',normal_share='integrated squared normal component over integrated squared distance',t_at='position of tangent peak',n_at='position of normal peak')
add('dimensionless',inside='passing archived radius',outside='failed archived radius',ratio='delay magnitude divided by advance',advance='DE advance strength',first='first confirmed DE strength',last='last confirmed DE strength',cap='strict analytic endpoint upper bound before clipping',residual='normalized signed sum',slope='normalized first p derivative',curvature='normalized second p derivative',transverse='progress derivative divided by absolute term sum')
tables={}
for n,(pk,f) in dict(boundaries=('ray side','all archived window edges'),events=('ray side model','every edge and reconstruction'),transport=('model mode n frame','three cooperative bridges at full strength'),profiles=('model mode frame position','finest grid only'),limit=('partner ratio','specified ratios including zero'),probes=('partner ratio advance','all tested advances')).items():
    with (R/'preview/synthetic'/(n+'.csv')).open() as h:cols=next(csv.reader(h))
    tables[n+'.csv']=dict(primary_key=['x','y']+pk.split(),columns={k:fields[k] for k in cols},filter=f,source='v116 windows and profiles with v110 terms and events or synthetic fixture',generator='scripts/inspect_population_geometry_v117.py',missing='-1 marks unavailable nonnegative metrics, no finite cap, or no event when count=-1. Signed values can legitimately be negative. Blank projections indicate undefined tangents.')
(R/'csv_dictionary.json').write_text(json.dumps(tables,indent=2))
