# Population Geometry v89 — Active-Set Release, Antipodal Adversary & Compensation Geometry Discrimination Audit

## Motivation

v88 compared 112 perturbation radii to 10% along three optimization paths in 12 trajectories. Its measured sendback contains 289 persistent source sign events and 99 reinversions with identical sampled brackets, direction and occurrence number in all three paths (amplitude deadband .005). Across 1,332 positive-radius comparisons, 504 forward/backward witness angles exceeded 170 degrees even while the maximum source angle over all 1,344 comparisons was only .012474 degrees. In the two matched eta=.5 controls the floor was active at every radius, with no source reinversion and no >170 degree same-radius witness differences; eta=.1 had large source rotation. v89 locates and discriminates these phenomena across the efficiency floor, at a single common source when comparing opposing witnesses.

## Scope and model

Same authenticated v84 whole-domain regular orthogonal odd transfer bank (fixed radial and axial discretization, frozen trace/multiplier and states). 24 real signed source coefficients, six radial channels at each z'=2,4,6,8. Weighted source bank orthonormal: ||c||=1, additive Euclidean perturbation ||d||<=epsilon without renormalization. A is the signed six-channel slice map, u=A_j/||A_j|| is the selected target row. Require u^T c-epsilon >= eta. Objective is worst-ball whole-domain norm ratio ||F(c+d)||/||T(c+d)||, G_C=F^T F, G_T=T^T T. Norm ratios are not energy fractions. No nonlinear/state dynamical extension, no physical hysteresis claim.

## Grid and profiles

Default 62 radius samples: 0–1.5% by 0.05 percentage points (extra 0.03%), 1.5–7% by 0.25 pp, 7–10% by 0.5 pp, plus targeted samples 6.2%, 6.4% and all v87 radii. Includes v88 c11 crossing brackets 0.35–0.40%, 1.15–1.20%, 6.0–6.2%. 17 floors eta=0.10,0.125,...,0.50 (2.5 pp), radii and floors stored as fractions.

Default focused: 4 fixed reference base banks, Q216/delta=.006/z=10/target1 (c11 triple reversal); Q216 and Q1269/delta=.006/z=14/target1 (paired .1–.5 v88 controls); Q1269/delta=.009/z=14/target1 (v87 exceptional). 4 x 62 x 17 = 4,216 retained cells, each two local floor passes = 8,432 local designs, plus direct cap searches. --profile paired restricts to the two matched controls (4,216 local designs). --profile v88 covers all ten unique v88 bank geometries (21,080 local designs). All real selections checked against measured v88 ledger. Default steps=8; --steps 12 increases exchange cap. --cap-steps 60 controls local opposite-cap solve; 0 skips cap optimization and retains analytic/archived feasible candidates. Custom grids via --radii 0 .004 .012 .04 .062 .1 --floors .1 .3 .5; include .04 and verification floors if using --verify.

## Active floor vs freedom

Authenticate v88 exact complete output manifest and v84 bank manifest. On each e, build identical floor-independent seed bank from nearest e samples of v88 independent path at available endpoint floors, adjoint, v84 nominal floor anchors .1/.3/.5. Replay v88 anchors before using. Solve eta increasing and decreasing, both with common seeds plus previous solution when available; downward seeded at the highest upward floor. Select lower full-ball upper estimate at each cell. The nearest-radius seeds are explicitly recorded; this is not pure predictor-corrector continuation or exhaustive independent multistart. At e=0 use exact nominal oracle. All candidate comparisons use feasible repaired sources and full-ball estimates, not the finite-cut proxy. Numerical bound gap archived.

Track signed gain slack, floor-active if |u^T c-e-eta|<=1e-8, active/slack changes along both axes, preceding-floor finite-difference price (not dual multiplier), source-angle from same-floor radius-zero, and from lowest floor at same radius. Lowest-floor source capacity and feasibility at larger floors give a fixed-source control. Compare exact matching v88 endpoint cells where present. Floor activity is primal slack only, not a proven KKT multiplier or certified active set. Retained objective should be nondecreasing in floor for a global minimax, so negative finite difference flags local/numerical inadequacy rather than physical benefit.

## Same-source opposite witness

For each retained source c, full-ball oracle produces feasible d and numerical lower/upper ratio estimates. Test:

- exact -d;
- reflection d-2 P_top d in the top spectral cluster of the scaled quadratic M=(G_C-r_w^2 G_T)/||G_C-r_w^2 G_T||_2, r_w the original witness ratio;
- other floor-pass witness, evaluated at this same c (not its original source);
- optional SLSQP maximization of the ratio at fixed c over y=o/e, ||y||<=1, (d/||d||)^T y<=cos(170 degrees). This linear cap implies angular separation >=170 degrees and is a sufficient subset of the full angular cone. Start at exact antipode or best feasible seed and retain only evaluated feasible candidates. Negative d is a feasible fallback. Undefined at zero radius or vanishing original witness.

Best feasible opposite candidate o has numerical gap (upper-r_o)/upper. Near-worst flags at relative tolerances 1e-3 and 1e-6 (negative discrepancy below -1e-6 is flagged). These are empirical lower witnesses, not a cap upper bound, not a demonstrated absence when not found, and not proof of exactly multiple maximizers. Original and opposite perturbations use one identical compensation vector. Archive direct negative and reflected ratios separately; angles with zero vectors undefined. Evaluate actual signed slices A(c+o) and signed target efficiency. Compare both pathways' source and witness angles as separate diagnostics.

Top spectral cluster: relative eigengap, cluster rank, ||P_top M c||/||M c||, fraction of witness in top eigenspace; estimate trust multiplier lambda_hat=d^T M(c+d)/||d||^2, distance to top eigenvalue, relative stationarity residual. Reflection identity checked numerically: q(c+d-2P_top d)-q(c+d)=-4(P_top d)^T M c. Spectral projector commutes with M, eigenbasis individual signs not interpreted. Hard-case proximity and nearly opposite directions are diagnostics at a witness ratio, not a certified exact trust-region hard case. Float64 ratio brackets remain non-interval.

## Geometry

Archive all signed c (24 sources), original and opposite d/o, effective source c+d, six signed modal slice outputs for nominal/original/opposite, cross-source terms and closures inherited from v88, crest extrema, angular deformation. Sign brackets at amplitude deadband .005 along both radius and floor axes, second or later event labeled reinversion, not continuous roots. Plot 2D floor/radius maps of primal activity, opposite gap, top coupling, objective price, signed coefficients and source rotation. All figures explicitly distinguish measured vs synthetic.

## Execution

Run from the existing server directory containing population_geometry_v84, population_geometry_v88, and v58 (optional independent solve). Python 3.13 recommended; NumPy, SciPy, pandas. Plotly optional. Shell wrapper validates full source manifest. Results append after each complete bank; incomplete run has no final manifest, use fresh out directory for restart. Large real banks remain on server, not duplicated in bundle.

    B=population_geometry_active_set_release_antipodal_adversary_compensation_geometry_discrimination_v89_bundle
    set -o pipefail
    PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --parent-v84 population_geometry_v84 --parent-v88 population_geometry_v88 --parent population_geometry_v58 --verify --out-dir population_geometry_v89 2>&1 | tee population_geometry_v89.log
    PYTHON_BIN=python3.13 bash "$B/scripts/make_sendback.sh" population_geometry_v89 population_geometry_v89.log
    python3.13 "$B/scripts/export_v89_geometry_board.py" --input population_geometry_v89 --output population_geometry_v89_measured.html

Optional verify: independently reconstruct the real fixed states from authenticated v58 traces for the two paired base banks at 4% radius and eta=.1/.3/.5. Check nominal, original witness and opposite witness (18 fields if all cells present). Compare all six signed slice outputs and whole-domain leakage; not independent exhaustive verification of the full ball. Custom grid verification samples only present cells, and requires at least one requested cell. Synthetic check uses .1/.5 floors at 4%.

## Outputs

- surface.csv: retained grid, primal slack and full-ball brackets, original and opposite witnesses, spectral diagnostics, signed coefficients and deformation, same-source and cross-path comparisons.
- floor_paths.csv: both feasible local candidates at each e,eta.
- sign_events.csv: persistent signed brackets along each axis.
- active_transitions.csv: adjacent sampled changes of numeric floor activity.
- floor_summary.csv: per bank and eta, active/slack counts, first slack radius, reinversions, near-opposite counts and maximum source rotation.
- parent_replay.csv: anchor replay error.
- exchange_history.csv, adversarial_scenarios.csv: local solver and cut genealogy.
- independent_checks.csv: optional independent direct fields.
- SCIENTIFIC_REPORT.md, run_report.json, csv_dictionary.json, output_sha256.txt and all Python scripts; V89_CSV_DICTIONARY.json extends v88 definitions. Parent v88 real completion summaries and synthetic preflight are archived, source manifest covers all included files.

## Local validation

Synthetic symmetry/asymmetry opposite-cap unit tests passed. Short synthetic matrix: six radii, three floors, 36 local designs (18 retained cells) with cap optimization; six direct physical fields at 4% incl. opposite witness. Actual v89 real solve is not run locally; only real case selection and authenticated parent metadata tested. Interactive synthetic board generated and JavaScript/data validated, not browser-rendered.

Additional synthetic test: all 17 floor levels at four radii (68 retained cells, 136 local designs); full log and report in preflight. The short matrix's opposite candidates satisfy source normalization, perturbation norm and angle constraints, with maximum scaled spectral reflection identity residual below 6.5e-17.
