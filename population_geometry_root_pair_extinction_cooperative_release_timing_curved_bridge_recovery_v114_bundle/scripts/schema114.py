from pathlib import Path
import csv,json
R=Path(__file__).resolve().parents[1]
fields={}
def add(unit,**kw):
    for k,v in kw.items():fields[k]=dict(unit=unit,meaning=v)
add('mask',x='source support',y='destination support')
add('label',prior='v113 status',linear='refined straight status',schedule='signed clock strengths, positive earlier, negative later',model='v110 reconstruction or synthetic',kind='fold_candidate, boundary or uncertain',status='covered, unresolved or failed',reason='first decisive failing or unresolved model or none')
add('count',tested='schedules including straight',covered='all covered schedules',singles='passing schedules changing one clock',doubles='passing schedules changing two clocks',winner='selected trial ID or -1',trial='zero-based trial, 0 straight',before='root count before transition',after='root count after transition',changed='number of altered clocks',roots='detected simple interior roots')
add('diagnostic p',peak='largest sampled absolute root shift across reconstructions',gap='smallest sampled separation across reconstructions',p='candidate event location',p1='earlier valid root',p2='later valid root',error='maximum absolute root shift relative to full reference for this model')
add('fraction',t='progress coordinate or transition midpoint',left='lower transition bracket',right='upper transition bracket')
add('dimensionless',amplitude='sum of absolute clock strengths',near='1 for ambiguity, else 0',residual='signed sum divided by absolute term sum',slope='normalized first p derivative',curvature='normalized second p derivative',transverse='signed endpoint difference divided by total absolute endpoint term mass')
tables={}
for n,(pk,f) in dict(bridges=('','22 rejected, 3 unresolved and one covered control or synthetic'),trials=('trial','all prespecified schedules'),events=('model left','observed straight count changes'),profiles=('model trial t','straight and selected paths with refinement samples')).items():
    with (R/'preview/synthetic'/(n+'.csv')).open() as h:cols=next(csv.reader(h))
    tables[n+'.csv']=dict(primary_key=['x','y']+pk.split(),columns={k:fields[k] for k in cols},filter=f,source='v113 links and samples with v110 terms and events or synthetic fixture',generator='scripts/inspect_population_geometry_v114.py',missing='-1 marks invalid root fields, failed metrics or no winner. Signed diagnostics may legitimately be negative.')
(R/'csv_dictionary.json').write_text(json.dumps(tables,indent=2))
