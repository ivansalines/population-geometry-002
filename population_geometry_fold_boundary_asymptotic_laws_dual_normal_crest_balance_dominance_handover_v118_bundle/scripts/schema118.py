from pathlib import Path
import csv,json
R=Path(__file__).resolve().parents[1]
fields={}
def add(unit,**kw):
    for k,v in kw.items():fields[k]=dict(unit=unit,meaning=v)
add('mask',x='source support',y='destination support')
add('label',model='archived reconstruction or toy',ray='v117 signed direction',side='opening or closing',status='critical solver and fit status',mode='time or normalized arc',frame='midpoint, CF or EF tangent')
add('count',n='intervals per profile',used='valid scaling samples',roots='interior simple roots',index='bracket number per frame and grid')
add('binary',near='ambiguity flag',interior='both maxima internal to their halves',same_sign='signed peaks agree in orientation',found='bracket observed')
add('diagnostic p',p='critical root',observed='measured root gap or lower root',predicted='local law prediction',normal='signed normal displacement',early_signed='first signed peak',late_signed='second signed peak',prefactor='predicted local amplitude coefficient')
add('fraction',t='critical progress',position='progress or arc fraction',early='first peak position',late='second peak position',width='neighborhood half-width',offset='signed displacement from local peak',mix='coefficient interpolation parameter',left='lower mix value',right='upper mix value')
add('dimensionless',radius='critical direction amplitude',delta='inward displacement in amplitude',residual='maximum scaled equation residual',expected='predicted exponent',exponent='all valid log slope',tail='last up to six valid log slope',ratio='measured over predicted at smallest valid displacement',balance='late minus early magnitude divided by sum',first='first signed normalized trace',direct='second signed normalized trace',mirror='reversed second normalized trace',direct_rms='RMS of direct mismatch',mirror_rms='RMS of reflected mismatch',flat_rms='first profile RMS versus constant one',left_balance='balance at lower mix value',right_balance='balance at upper mix value')
tables={}
for n,(pk,f) in dict(laws=('ray side model','all active v117 events'),scaling=('ray side model delta','localized critical points'),crests=('model mode n frame','original models and resolutions'),similarity=('model mode n frame width','two interior peaks with space for both neighborhoods'),shapes=('model mode n frame width offset','finest midpoint comparison'),profiles=('model mode n frame position','finest midpoint projection'),mix=('mix n frame','supplemental arc experiment'),handover=('n frame index','detected brackets or missing row')).items():
    with (R/'preview/synthetic'/(n+'.csv')).open() as h:cols=next(csv.reader(h))
    tables[n+'.csv']=dict(primary_key=['x','y']+pk.split(),columns={k:fields[k] for k in cols},filter=f,source='v117 events, boundaries and profiles with v110 terms and events or synthetic fixture',generator='scripts/inspect_population_geometry_v118.py',missing='Blank for unavailable measurements. See status, found and interior flags. Signed quantities may be negative.')
(R/'csv_dictionary.json').write_text(json.dumps(tables,indent=2))
