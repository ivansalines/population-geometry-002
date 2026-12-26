"""Generate output metadata from the verified preflight headers."""
from pathlib import Path
import csv,json
root=Path(__file__).resolve().parents[1]
keys=dict(fresh='bank h',solver='bank',summary='',balance='pair',network='pair source',ranking='first second',banks='bank',hybrids='route bank pair',selective='route bank',phase_roots='route phase pair')
meta={}
def add(unit,**kw):
    for k,v in kw.items():meta[k]=dict(unit=unit,meaning=v)
add('label',route='main cubic, alt direct, shape PCHIP, coarse double step',pair='target edge',source='source edge',bank='A to F',first='first source edge',second='second source edge',winner='best two sources',bank_winner='best incident set',relation='CD and DF reinforce for positive product, oppose for negative, zero otherwise',**{k:'CD/DF sign relation at '+k for k in ['AF','BF','DE']})
add('step fraction',phase='sampling origin',start='reference origin',end='shifted origin')
add('count',position='one-based ascending zero or error rank',D_rank='rank of D among six sets',cd_df_rank='rank among 105 pairs of terms',sign_hits='matches with AF BF reinforcing and DE opposing',order_changes='targets with a different ordinal position',shared='gains also sampled in v107')
add('gain',h='gain above release')
add('scaled length',t='weighted length',t_alt='direct-route length')
add('aligned clock',dx='source crossing change at reference target zero',cd_dx='dx for CD',df_dx='dx for DF')
add('aligned clock per λ',slope='centered derivative of projected residual')
add('per gain',v='release weight derivative')
add('dimensionless',alpha='endpoint weight in fresh, release weight in solver',alpha_alt='direct-transport endpoint weight',delta='bank parameter',min_gap='minimum relative top spectral gap',min_excess='minimum regular multiplier excess ratio',alignment='cosine of alone and rest',raw_share='share of squared dx from incident sources, summed over targets',cancellation='one minus absolute net over sum of absolute CD and DF, zero if both vanish',relative_rmse='RMS error divided by joint RMS, CD + DF in summary, row subset in ranking and banks, isolated bank in selective',D_relative='relative RMS error of five D terms',without_rmse='relative RMS error of ten nonincident terms')
add('solver scale',replay_max='maximum absolute common endpoint discrepancy over both weights and lengths',route_max='maximum absolute route difference over weights and lengths',max_residual='largest absolute Newton residual')
add('λ',zero='blend zero',parent_offset='zero minus same-route v105 preflight or v107 full reference',shift='new zero minus reference zero',CD='signed CD contribution',DF='signed DF contribution',contribution='signed source contribution',estimate='all 15 contributions summed',remainder='remaining 13 contributions',full_rmse='RMS error using all 15 contributions',shift_rms='measured RMS displacement',alone='shift bank alone',rest='shift other five banks',joint='shift all banks',interaction='joint minus alone minus rest',allocation='alone plus half interaction')
for k in 'alone rest joint interaction allocation'.split():add('λ',**{k+'_rms':'RMS over all targets of hybrids.'+k})
tables={}
for stem,key in keys.items():
    with (root/'preflight/run'/(stem+'.csv')).open() as f: fields=next(csv.reader(f))
    tables[stem+'.csv']=dict(primary_key=(('route start end ' if 'start' in fields else '')+key).split(),columns={k:meta[k] for k in fields},
        generator='scripts/inspect_population_geometry_v108.py',source='v104 matrices and inherited solver' if stem in ['solver','fresh'] else 'v107 fresh.csv (preflight) or v108 fresh.csv (full)',
        filter='0 to half step only' if stem in ['hybrids','selective'] else 'all rows of the selected run mode',missing='none allowed',sign='end minus start, positive toward increasing coordinate, RMS unsigned')
(root/'csv_dictionary.json').write_text(json.dumps(tables,indent=2,ensure_ascii=False)+'\n')
