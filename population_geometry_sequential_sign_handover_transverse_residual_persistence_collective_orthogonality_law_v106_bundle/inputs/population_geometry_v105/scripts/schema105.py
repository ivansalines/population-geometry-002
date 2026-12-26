"""Generate the v105 CSV catalogue from preflight headers."""
from pathlib import Path
import csv,json
ROOT=Path(__file__).resolve().parents[1]
spec={
'deletions':('view bank','Delete one bank and refit the ten remaining edges.'),
'edges':('view pair','Main crossings and raw-coordinate predictions.'),
'fresh':('bank h','Upper-root solves from archived matrices. Used for checks only in preflight.'),
'held_clock':('view pair','Quadratic clock refitted after excluding this pair.'),
'metrics':('view','Main graph summary across 15 pairs.'),
'path':('lam pair','Main signed residuals over the blend.'),
'quadratic':('view','Unconstrained least-squares clock followed by a monotonicity check.'),
'quartets':('view quartet','Complementary sums in lexicographic bank order.'),
'references':('reference','At blend one, use the same reference for every pair.'),
'replay':('route view pair','Current crossings vs v104 for matching route.'),
'sensitivity':('view route','Graph residual sensitivity to numerical route.'),
'shifts':('view bank','Fit on the entire K6 edge set.'),
'solver':('bank','Fresh release and endpoint diagnostics.'),
'sweep':('route lam','Four alignment routes over the blend.'),
'transport':('pair','Signed decomposition at blend one, main route.'),
'turns':('route lam','Sign-changing cosine brackets, possibly empty.')}
defs="""view|h or hh gain, t or th weighted length, pull inverse mean clock
route|main cubic, alt independent endpoint evaluation, shape PCHIP, coarse half grid density
bank|A through F, removed bank for deletion tests
pair|sorted unordered pair
quartet|four sorted bank names a b c d
reference|shared bank clock or arithmetic mean
delta|target p deficit
h|gain distance
alpha|upper root weight at release in solver or at h in fresh
t|weighted length
alpha_alt|direct route weight
t_alt|direct route length
v|weight derivative at release
replay_max|max absolute discrepancy in weight or length on shared v104 knots
route_max|max absolute discrepancy between endpoint routes
min_gap|minimum top spectral gap
min_excess|minimum regular branch excess
max_residual|largest branch solve residual
lam|clock interpolation fraction
left|lower lambda bracket
right|upper lambda bracket
x|crossing coordinate
fit|sum of two fitted half-shifts
residual|observed minus additive fit
bilinear|product contribution after removal of additive component
loo_add|held-out additive error
loo_product|held-out additive plus product error
loo_clock|RMS held-out inverse clock error
spread|max absolute change in residual across routes for edges, range of matching sums for quartets
resolved|absolute residual greater than its numerical spread
rms|root mean squared residual
centered_change|largest absolute recentered shift change on retained banks
order_stable|retained rank order unchanged
k_train|quadratic coefficient excluding the target pair
predicted|crossing obtained by inverting training clock
error|observed minus predicted
peak|max absolute residual
fraction|residual RMS divided by population standard deviation of crossings
cos_h|residual cosine with corresponding gain residual
opposite_h|count of opposite signs relative to gain
beta|coefficient of projected delta product
cos_product|cosine with projected delta product
raw|raw clock residual
pull|residual after inverse reference
k|quadratic coefficient on all pairs
min_derivative|minimum clock derivative on zero to .032
cos_templates|cosine between projected squared crossings and projected delta products
reclocked_rms|RMS residual after quadratic clock
k_min|minimum training coefficient
k_max|maximum training coefficient
sum1|ab plus cd
sum2|ac plus bd
sum3|ad plus bc
cos_pull|cosine with mean pullback in references, or with gain for pulled residual in sweep and turns
max_change|max absolute residual difference from mean reference or main route
slope|derivative of first bank remainder minus second at crossing
change|current crossing minus v104
half_shift|least squares bank contribution with intercept absorbed
centered|half shift minus mean over six banks
raw_rms|RMS raw projected residual
pull_rms|RMS pulled projected residual
cos_raw|raw residual cosine with gain
warp_rms|RMS common warp
carried_rms|RMS carried term
alignment_rms|RMS realignment term
warp|projected common clock applied to additive gain
carried|projected clock increment due to gain residual
alignment|projected raw crossing minus projected clock of gain crossing
gain|gain residual
q|pulled crossing minus gain crossing
q_residual|projected q"""
D=dict(x.split('|') for x in defs.splitlines())
catalog={}
for name,(keys,desc) in spec.items():
    cols=next(csv.reader((ROOT/'preflight/run'/f'{name}.csv').open()))
    fields={}
    for col in cols:
        units='dimensionless'
        if col in 'view bank route pair quartet reference'.split():units='label'
        if col in 'rms centered_change x fit residual bilinear loo_add loo_product spread predicted error peak loo_clock sum1 sum2 sum3 max_change change half_shift centered'.split():units='view coordinate, gain for references'
        if col in 'raw raw_rms warp carried alignment warp_rms carried_rms alignment_rms'.split():units='blended coordinate, t for transport'
        if col in 'pull gain q q_residual pull_rms h'.split():units='gain'
        if col in 't t_alt'.split():units='weighted length'
        if col in 'k_train k_min k_max k'.split():units='inverse view coordinate'
        if col=='slope':units='gain remainder per view unit'
        if col=='v':units='weight per gain'
        if col=='beta':units='view unit per squared deficit'
        if col=='reclocked_rms':units='quadratically transformed coordinate'
        note=D[col]
        if name=='metrics' and col in ('loo_add','loo_product'):note='RMS '+note
        fields[col]=dict(definition=note,units=units)
    catalog[name+'.csv']=dict(primary_key=keys.split(),meaning=desc,columns=fields,source='v104 endpoints or fresh matrix replay as specified in run_report.json',generator='scripts/inspect_population_geometry_v105.py',missing='No missing values. Failed guards abort.',filters='All cases within the table scope. '+desc,sign='Signed as defined per column. RMS and absolute maxima are nonnegative.')
(ROOT/'csv_dictionary.json').write_text(json.dumps(catalog,indent=2)+'\n')
