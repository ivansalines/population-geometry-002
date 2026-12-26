"""Generate compact metadata for every v109 CSV."""
from pathlib import Path
import csv,json
R=Path(__file__).resolve().parents[1]
fields={}
def add(unit,**kw):
    for k,v in kw.items():fields[k]=dict(unit=unit,meaning=v)
add('label',route='main cubic, shape PCHIP, alt direct transport plus cubic',contrast='half step, quarter step, fixed 1/512000',pair='target edge',weakest='smallest absolute slope',leader_fixed='largest absolute product before weighting',leader_shift='largest measured absolute product share',metric='cosine series',status='flip for opposite resolved signs, unresolved in deadband, same otherwise',leader='target with largest weighted share')
add('count',stride='spacing in 1/256000 ticks',left='smaller sampled stride',right='larger sampled stride',n0='reference knots per bank',n1='shifted knots per bank',order_changes='joint ranks differing from reference',root_count='sampled sign brackets or exact zeros in power')
add('gain',pitch='grid spacing',offset='positive displacement of origin')
add('aligned clock per λ',slope='centered derivative with step 1e-4',slope_half='centered derivative with step 5e-5')
add('λ per aligned clock',inverse_slope='reciprocal absolute slope')
add('aligned clock',fixed_D='D residual increment',fixed_rest='other five increment',fixed_joint='all banks increment',fixed_mixed='RMS of joint minus both increments')
add('λ',zero='original blend zero',pred_D='linear D shift',pred_rest='linear other five shift',D_shift='measured D shift',rest_shift='measured other five shift',joint='measured all-bank shift',rms_D='RMS D displacement',rms_rest='RMS other five displacement',rms_joint='RMS joint displacement',rms_mixed='RMS joint minus isolated displacements',replay_max='largest absolute displacement deviation from v108 at anchors, −1 elsewhere')
add('aligned clock squared',fixed_product='signed product of fixed D and rest')
add('λ squared',shift_product='signed product of measured D and rest shifts')
add('dimensionless',**{'cos_'+k:v for k,v in dict(fixed='fixed residual alignment',linear='predicted alignment',shift='measured alignment',fixed_no_DE='fixed alignment ignoring DE',shift_no_DE='shift alignment ignoring DE',fixed_without='fixed alignment ignoring row target',shift_without='shift alignment ignoring row target',step_check='linear cosine using half derivative step',left='cosine at smaller stride',right='cosine at larger stride').items()})
add('dimensionless',slope_effect='linear minus fixed cosine',nonlinear_gap='measured minus linear cosine including numerical error',DE_fixed='DE fixed share',DE_pred='DE predicted share',DE_shift='DE observed share',effective_fixed='inverse sum of squared fixed shares',effective_shift='inverse sum of squared shift shares',max_slope_change='maximum relative slope change at half step',linear_error='worst of D and rest RMS errors divided by own measurement RMS',share_TV='half L1 difference of predicted and measured shares',opposite_signs='1 if resolved fixed and measured signs oppose, else 0',first_power='first bracketed or sampled zero, −1 absent',last_power='last bracketed or sampled zero, −1 absent',fixed_share='absolute residual product share',pred_share='absolute linear product share',shift_share='absolute measured product share',power='weight exponent',cosine='weighted cosine',DE_share='DE weighted share',effective='inverse squared share sum')
meta={}
for n,k in dict(summary='stride',targets='stride pair',weight_path='stride power',adjacent='metric left right').items():
    with (R/'preflight/run'/(n+'.csv')).open() as f:header=next(csv.reader(f))
    meta[n+'.csv']=dict(primary_key=('route contrast '+k).split(),columns={c:fields[c] for c in header},sign='shifted minus original, absolute product shares normalized within comparison',filter='all designed samples, adjacent uses successive available strides',missing='none, −1 sentinel only for unavailable replay_max and power roots',source='v108 fresh.csv in preflight, v109 fresh.csv on server',generator='scripts/inspect_population_geometry_v109.py')
v=json.loads((R/'inputs/population_geometry_v108/csv_dictionary.json').read_text())
for f in ['fresh.csv','solver.csv']:
    meta[f]=dict(v[f],filter='server only',generator='scripts/inspect_population_geometry_v109.py',source='archived matrices and inherited endpoint solver, v108 replay')
meta['solver.csv']['columns']['shared']['meaning']='gains shared with v108'
(R/'csv_dictionary.json').write_text(json.dumps(meta,indent=2,ensure_ascii=False)+'\n')
