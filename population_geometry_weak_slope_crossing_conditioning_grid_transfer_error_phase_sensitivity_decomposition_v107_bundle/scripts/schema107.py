"""Generate the v107 machine-readable column catalogue."""
from pathlib import Path
import csv,json
R=Path(__file__).resolve().parents[1]
spec={'transfer':('route pair','First order and Newton checks for each edge'),'scores':('route','All 15 edges per route'),'forecast':('route pair','Frozen v106 quantities for the next grid, identical in both modes'),'fresh':('bank h','New upper-root evaluations on archived matrices'),'solver':('bank','Release, matrix and endpoint diagnostics'),'network':('route pair source','All 15 raw crossing changes at each old target zero'),'local':('pair offset','Main route near each reference zero'),'prospective':('route model','Full run only, earlier-grid controls scored after continuation')}
D=dict(s.split('|') for s in """route|main cubic, alt direct endpoint, coarse alternate knots, shape PCHIP
model|zero displacement, repeat previous shift, or previous shift divided by 16
pair|alphabetical unordered target edge
source|raw crossing index
old|reference zero
new|target zero
slope|reference residual derivative at old zero
fine_slope|target derivative at old zero
step_rel|absolute relative change in slope upon halving the difference step
condition|reciprocal absolute slope
forcing|signed projected residual difference at old zero
at_zero|phase estimate using grid difference at blend zero
shift|new zero minus old zero
predicted|negative forcing over reference slope
error|predicted minus observed shift
newton|negative target residual divided by target derivative at old zero
old_defect|negative reference residual at old zero divided by reference slope
own|self contribution to linearized shift
adjacent|net contribution from edges sharing one bank
disjoint|net contribution from edges sharing no banks
stress|absolute response to 1e-10 residual change
previous|v106 minus v105 zero
fourth_order|previous divided by 16
dx|target minus reference unprojected crossing at old target zero
projector|entry of residual projector
contribution|negative projector times dx over reference slope
offset|blend displacement from old zero
reference|old signed projected residual
target|new signed projected residual
tangent|forcing plus reference slope times offset, ignoring old replay defect
weakest|edge with smallest absolute reference slope
largest_shift|edge with largest absolute phase shift
largest_forcing|edge with largest absolute forcing
observed_rms|RMS measured phase shift
local_rmse|RMS error of local estimate
zero_rmse|RMS error using grid change at blend zero
newton_rmse|RMS error of updated derivative estimate
max_error|largest absolute local error
rho_condition|Spearman correlation of inverse slope magnitude with absolute shift
rho_forcing|Spearman correlation of absolute forcing with absolute shift
order_changes|count of changed ranks
max_slope_change|maximum step_rel
max_replay|maximum absolute old_defect
de_share|DE share of the sum of squared grid shifts
rmse|RMS forecast error
worst|maximum absolute forecast error
de_error|forecast minus observed DE shift
bank|bank A through F
delta|target p deficit
h|gain
alpha|upper root weight at gain, release value in solver
t|weighted length
alpha_alt|alternate upper weight
t_alt|alternate length
v|weight derivative at release
shared|replayed v106 nodes
replay_max|max absolute endpoint difference across shared knots
route_max|max absolute difference between endpoint routes
min_gap|minimum top spectral gap
min_excess|minimum regular branch excess
max_residual|largest branch solve residual""".splitlines())
C={}
for n,(pk,note) in spec.items():
 fields={}
 cols=next(csv.reader((R/'preflight/run'/f'{n}.csv').open())) if n!='prospective' else 'route model rmse worst de_error'.split()
 for k in cols:
  units='dimensionless'
  if k in 'bank pair route model source weakest largest_shift largest_forcing'.split():units='label'
  if k in 't t_alt'.split():units='weighted length'
  if k=='h':units='gain'
  if k=='v':units='weight per gain'
  if k in 'forcing reference target tangent dx'.split():units='blended coordinate'
  if k in ['fine_slope','slope']:units='blended coordinate per lambda'
  if k=='condition':units='lambda per blended coordinate'
  if k in 'old new at_zero shift predicted error newton old_defect own adjacent disjoint stress previous fourth_order contribution offset observed_rms local_rmse zero_rmse newton_rmse max_error max_replay rmse worst de_error'.split():units='lambda'
  fields[k]=dict(definition=D[k],units=units)
 C[n+'.csv']=dict(primary_key=pk.split(),meaning=note,columns=fields,missing='No missing values. Prospective table omitted in preflight.',filters='All cases in stated scope',sign='Changes target minus reference. Errors estimate minus measured. Component sign follows crossing minus additive fit.',source='Archived matrix and v105/v106 knots, plus fresh target in full mode. See run_report.json.',generator='scripts/inspect_population_geometry_v107.py')
(R/'csv_dictionary.json').write_text(json.dumps(C,indent=2)+'\n')
