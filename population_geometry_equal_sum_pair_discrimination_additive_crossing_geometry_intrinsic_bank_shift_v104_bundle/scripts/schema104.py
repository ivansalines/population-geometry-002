from design import *
keys={'targets':'view model first second','predictions':'view model pair','coefficients':'view model','field_checks':'bank','banks':'bank','endpoints':'bank h','crossings':'view_id route pair','curves':'view_id x','refined':'pair','contrasts':'view first second','shifts':'view bank','residuals':'view pair','closure':'view quartet','scores':'view model'}
extra={'banks':'A_error G_error H_error','refined':'pair x shift','contrasts':'view first second primary observed additive additive_residual variation tolerance status','shifts':'view bank delta half_shift centered frozen difference','residuals':'view pair residual leave_pair_out','closure':'view quartet sum1 sum2 sum3 spread','scores':'view model count rmse worst','curves':'E F'}
spec={}
def setdef(s,v):
    for k in s.split():spec[k]=v
setdef('bank pair first second quartet','Bank labels per README. First minus second for contrasts')
setdef('delta delta_sum','Target deficit and pair sum respectively')
setdef('view view_id','hh gain or th weighted length, same gain remainder')
setdef('model','Frozen basis in README')
setdef('primary train','Primary contrast flag or training-edge flag')
setdef('predicted','Predicted crossing or signed contrast')
setdef('intercept linear quadratic','OLS coefficients in model order')
setdef('h_mesh fold_p','Axial spacing and free fold parameter')
setdef('metric_error','Source orthonormality defect')
setdef('delta_error','Worst absolute deficit mismatch')
setdef('physical_error superposition','Maximum physical residual and relative combined-source mismatch')
setdef('alpha','Upper release weight in banks, finite upper weight in endpoints')
setdef('v','Initial gain drift')
setdef('bh bt ch ct','Quadratic b and cubic c coefficients in h or t')
setdef('eta radius eta_prime eta_second','Release gain, radius, first and second gain derivatives in radius')
setdef('min_gap min_excess max_residual','Minimum relative spectral gap, regular excess and maximum endpoint residual')
setdef('route_error replay','Maximum absolute alpha change across routes or versus v103')
setdef('A_error G_error H_error','Relative Frobenius discrepancies from v84 slice, complement Gram and target Gram')
setdef('h t','Gain offset and weighted length')
setdef('alpha_alt t_alt','Alternate transport route results')
setdef('route','main spline, alt direct, shape PCHIP, coarse doubled spacing')
setdef('count','Number of sign exchanges or scored edges')
setdef('x','Coordinate on stated axis, gain for refined')
setdef('slope','First letter minus second gap derivative')
setdef('A B C D E F','Bank gain remainder at plotting coordinate')
setdef('shift','Refined minus spline location')
setdef('observed additive additive_residual','Observed contrast, frozen additive prediction, observed minus predicted')
setdef('variation tolerance status','Largest shift over checks, decision tolerance and sensitivity classification in README')
setdef('half_shift centered frozen difference','Fitted u, u minus mean, frozen additive contribution, u minus frozen')
setdef('residual leave_pair_out','Observed minus fitted and observed minus held-pair prediction')
setdef('sum1 sum2 sum3 spread','AB+CD, AC+BD, AD+BC using quartet order and range over sums')
setdef('rmse worst','Root mean square and largest absolute error on new edges')
result={}
for n,k in keys.items():
    path=ROOT/'preflight/run'/(n+'.csv')
    if n=='field_checks':path=path.parent/'fixture'/path.name
    cols=list(dict.fromkeys((list(pd.read_csv(path).columns) if path.exists() else [])+extra.get(n,'').split()))
    result[n+'.csv']=dict(key=k.split(),columns={c:spec[c] for c in cols},units='Normalized dimensionless quantities or counts',filters='Upper Q1269 z14 channel 1 except isolated synthetic fixture. See README.',missing='Not applicable, no unique crossing or failed refinement. Field-only tables absent in preflight.',generator='scripts/inspect_population_geometry_v104.py and imported modules',sources='v58 reference subset, archived v84 matrices and v103 full return')
(ROOT/'csv_dictionary.json').write_text(json.dumps(result,indent=2))
