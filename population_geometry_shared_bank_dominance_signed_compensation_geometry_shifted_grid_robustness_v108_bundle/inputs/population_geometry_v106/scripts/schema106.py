"""Rebuild v106 column metadata from packaged headers."""
import json,csv
from pathlib import Path
R=Path(__file__).resolve().parents[1]
spec={'checks':('route','Numerical checks at measured collective events'),'events':('route model pair','Individual measured versus forecast zeros'),'forecast':('route model pair','Fixed predictions from v105 including repeated collective quantities'),'fresh':('bank h','New endpoint evaluations on archived matrices'),'solver':('bank','Release, matrix and endpoint diagnostics'),'scores':('route model','Model comparison across all 15 pairs'),'profile':('lam','Main route blend profile with local refinement')}
D=dict(s.split('|') for s in """route|main cubic, alt direct endpoint, coarse alternate knots, shape PCHIP
model|linear tangent or quadratic local forecast
pair|alphabetical unordered edge
minimum|blend minimizing the RMS
stationary_100|stationary point with symmetric difference step 0.0001
stationary_50|stationary point with symmetric difference step 0.00005
turn|blend orthogonal to the initial vector
gap|turn minus minimum
min_rms|RMS at minimum
turn_rms|RMS at orthogonality
initial_rms|RMS at zero blend
relative|turn RMS divided by initial RMS
before|measured count before turn in checks, measured indicator in events, forecast count in scores
slope_rel|relative RMS difference of implicit slopes from forward stencil
curvature_rel|relative RMS difference of quadratic coefficients from forward stencil
gap_proxy|measured minimum times measured squared amplitude ratio
derivative_at_min|cosine of vector with centered finite difference at norm minimum
cos_turn|cosine with initial vector at collective orthogonality
observed|measured zero blend
predicted|forecast zero blend
error|predicted minus observed
rank|measured position starting at 1
forecast_rank|forecast position starting at 1
at_turn|component at own turn, measured in events, predicted in forecast
forecast_turn_component|predicted component at predicted turn
share|component squared divided by squared norm at measured turn
forecast_share|predicted squared fraction at predicted turn
forecast_before|forecast zero precedes forecast turn
u|initial projected crossing component
v|initial projected velocity, release weight derivative for solver
c|coefficient of squared blend including factor one half, zero for linear
weight|squared slope fraction, affine law only
zero|predicted blend of sign change
variance|weighted variance of linear zeros, repeated for both models
bank|bank A through F
delta|target p deficit
h|gain
alpha|upper root weight at gain, release value in solver
t|weighted length
alpha_alt|alternate upper weight
t_alt|alternate length
lam|clock blend
raw|measured RMS
linear|tangent model RMS
quadratic|second order model RMS
parallel|signed projection on initial unit direction divided by square root of 15
transverse|RMS perpendicular to initial vector
switched|number of measured zeros earlier than the current sample
linear_error|RMS vector error of tangent
quadratic_error|RMS vector error of quadratic model
correct_ranks|exact positions recovered out of 15
inversions|discordant pair comparisons out of 105
rmse|root mean squared timing error
max_error|largest absolute timing error
min_spacing|smallest adjacent observed spacing
turn_error|predicted minus measured turn
minimum_error|predicted minus measured minimum
gap_error|predicted minus measured gap
gap_rel|gap error divided by measured gap
forecast_gap|predicted turn minus predicted minimum
forecast_turn|predicted collective orthogonality
forecast_minimum|predicted minimum location
turn_rms_rel|predicted turn RMS divided by measured turn RMS minus one
min_rms_rel|predicted minimum RMS divided by measured minimum RMS minus one
transverse_cos|cosine of predicted and measured vectors at respective turns
max_share_error|largest absolute difference of squared component fractions
shared|replayed v105 nodes
replay_max|max absolute endpoint difference across shared knots
route_max|max absolute difference between endpoint routes
min_gap|minimum top spectral gap
min_excess|minimum regular branch excess
max_residual|largest branch solve residual""".splitlines())
C={}
for n,(pk,note) in spec.items():
 fields={}
 for k in next(csv.reader((R/'preflight/run'/f'{n}.csv').open())):
  units='dimensionless'
  if k in 'bank pair route model'.split():units='label'
  if k in 't t_alt'.split():units='weighted length'
  if k in 'u h initial_rms'.split():units='gain'
  if k in 'c v'.split():units='blend coordinate coefficient' if n!='solver' else 'weight per gain'
  if k in 'min_rms turn_rms at_turn forecast_turn_component raw linear quadratic parallel transverse linear_error quadratic_error'.split():units='blend coordinate'
  fields[k]=dict(definition=D[k],units=units)
 C[n+'.csv']=dict(primary_key=pk.split(),meaning=note,columns=fields,missing='No missing values permitted',filters='All cases in stated scope',sign='Errors forecast minus observed unless absolute or RMS. Component sign follows crossing minus additive fit.',source='Archived matrices and v105 knots. Preflight uses v105 event references. See run_report.json for mode.',generator='scripts/inspect_population_geometry_v106.py')
(R/'csv_dictionary.json').write_text(json.dumps(C,indent=2)+'\n')
