# Population Geometry v93 — Turning Gain Frontier, Multiplier Release Scaling & Adaptive Sign Resolution Audit

Ivan Salines — Population Geometry series

## Measured v92 motivation

Authenticated v92: 3,288 cells, 3,142 resolved numerical brackets; 146 ambiguous. All 2,684 inherited continuation candidates retained a boundary-near multiplier, with no disjointly beaten parent candidates. The extended frontier included 392 interior multipliers and 108 independently evaluated hard-sheet candidates disjointly beaten. The finite-probe upward transition midpoint at Q216/z10 rose to about 53.20% gain at 6% perturbation and fell to 51.48% at 10%; analogous but smaller falls occurred in other banks. Two Q1269 endpoint intervals touch, so a strictly negative secant there was not yet separated by the old sampling.

The 146 ambiguities concentrate at radii 0.0003–0.0015. The archived ambiguous trials for these cells had positive normalized quadratic lower estimates ranging approximately 7.53e-12–2.00e-10, below the v92 fixed sign threshold 2e-10. This is a numerical resolution issue, not evidence that the underlying geometry fails. v93 rechecks, not simply relabels, the cells.

## 1. Adaptive, independently replayed sign resolution

Use the exact real-arithmetic reduction from v92:

    Q(r) = min_{||c||=1, u^T c>=eta+e} max_{||d||<=e} (c+d)^T (G-r²H)(c+d).

Its scalar multiplier interval bounds, source diagonal dual bounds, endpoint tangents, finite tail bound and numerical cushions are unchanged. Uniform positive target norm is required before interpreting the quadratic sign as a ratio bound. The v93 solver uses three progressively stricter normalized sign/gap tolerances and larger node budgets:

| stage | qtol | max nodes (default) |
|---|---:|---:|
| 0 | 2e-10 | 160 |
| 1 | 2e-11 | 320 |
| 2 | 4e-12 | 640 |

Each ambiguous trial can be evaluated at the next tier; no forced sign is assigned. Try a near-upper ratio of retained feasible source first. A v92 lower ratio is only re-used as a trial coordinate, never adopted as a bound without a fresh sign. Independently reconstruct the previous upper with the inherited full-ball oracle. Save every tier's lower, upper, spectral scale, reason, and sign. Accepted feasible sources require signed gain and independent oracle evaluation. A global ratio bracket is numerically resolved when width <=2.1 ratio_tol*max(1,initial feasible upper). Preserve unresolved and inconsistent brackets; report disagreements with archived brackets. The 146 real retries are selected by original global_status; in the synthetic fixture with no ambiguous cells, one clearly marked resolved control exercises replay. The analytic regression uses an actual ambiguous coarse-sign case that separates at the fine threshold.

The algorithm retains the numerical cushions in v92, but float64 eigensolvers, secular roots and bounds are not interval arithmetic. Smaller qtol is not evidence of arbitrary precision. Do not equate numerically resolved with formal proof.

## 2. Turning interface and probe discrimination

The complete default grid has 41 radii per bank: 0.4%, 1%, 3%, 3.5%, every 0.25 percentage point from 4% to 10% inclusive, then 10.5%, 11%, 11.5%, 12%, 13%, 14%, 15%, 16%, 18%, 20%, 22.5%, 25%. Four banks give 164 sectors, 2,560 base cells over 16 gain levels 5% to 90% (only gain+radius<1-1e-8), plus 146 real retries, adaptively refined probe transitions and scaling samples. This is a static Euclidean ball extrapolation, not a time trajectory.

For each resolved global cell evaluate boundary compatibility at three explicitly fixed ratio offsets:

    r_probe = r_upper + factor*2e-6*max(1,r_upper)
    factor = .25 (tight), 1 (base), 4 (wide).

These margins use final retained upper (not the initial upper used for the v92 tolerance). At the same base ratio also record the legacy threshold 2e-10 versus 4e-12 to isolate sign threshold sensitivity. Boundary feasible requires a negative boundary quadratic upper with positive/nonnegative room; exclusion requires a positive boundary lower or gain beyond boundary capacity. No global branch identity inferred from a fixed-ratio exclusion. Positive singular boundary required. Unresolved global bracket or target positivity is not given a feasible/excluded class.

At each radius independently scan all base gain levels for adjacent opposing compatibility labels. Refine each observed transition for up to seven iterations; probe quarter coordinates when a midpoint is ambiguous. A missing transition remains missing, and multiple observed switches remain multiple. Refinement is a sampled bracket only, not a proof of uniqueness or monotonicity between samples.

Along radius, only compare adjoining sampled sectors with single upward transitions, keeping separate criteria. If the floor transition lies within [l_i,h_i], [l_j,h_j], the secant range is

    [(l_j-h_i)/(e_j-e_i), (h_j-l_i)/(e_j-e_i)].

Positive lower denotes resolved sampled rise, negative upper denotes resolved sampled fall, otherwise overlap. Do not bridge missing or multiple transitions. For eligible radii every interval whose upper >= max lower is a sampled peak candidate. This is not a continuous maximum certificate. Coverage ledger includes counts of unresolved base cells, local states and observed transitions, including sectors with no crossing. Compare authenticated parent transition intervals descriptively; their probe conventions differ.

## 3. Independent moving-sheet release and scaling

Independently solve the inherited v91 hard-sheet secular root at each requested signed gain, when it exists with positive room and a simple positive top eigenspace. At this moving-sheet root evaluate the mixture coordinate

    zeta = beta * (v_top^T u)/(lambda * a),
    a² = e² - ||p||².

The right derivative at its multiplier boundary is a²-(beta*g_top/lambda)² in the scaled spectral model. Delimit |zeta|=1 using the local mixture labels; reject undefined/ambiguous points, and refine actual opposing endpoints up to 14 iterations. When an admissible sheet becomes undefined, look for a defined released sample before the loss of admissibility; do not extrapolate. Local mixture at a moving-sheet root is independent of the finite global-probe offset and does not by itself establish global optimality.

At selected radii (4%,5%,6%,7%,8%,10%,12%,15%,20%,25%) with one local upward crossing, sample seven excess gain offsets 0.00025..0.016 above its upper endpoint. Measure actual tau-lambda (spectrally normalized) and |c_top| at the oracle witness ratio. Record the distance interval from the local crossing. Eligible log-linear fits require resolved global ratio bracket, numerical interior multiplier, simple top gap and crossing width <1/4 of offset, with at least four eligible samples. Log residual and sample count are reported; a poor fit is not a law. These fits are descriptive and not asymptotic certificates. The local release point is not asserted to be the exact global active-set switch.

In the regular interior diagonal-source stationarity relation, (B_i-mu)y_i=beta*g_i. For the top simple positive eigenvalue,

    |y_top|/(tau-lambda) = |beta*g_top|/(tau*lambda-mu*(tau-lambda)).

Measure actual and predicted quotient and source distance from the inner diagonal optimum. If the retained global candidate is not the stationary source for its actual multiplier, equivalence is not assumed. No forced exponent or linearity; finite ratio precision can limit scaling near release.

## Run on server

Extract alongside the exact real v84, v92 and v58 output directories. v91 intermediate outputs are not required for this pass; all inherited algorithms are included. Parent v84 and v92 manifests authenticated. Independent physical reconstruction at 4% and 12%, floors .5/.8 for the two matched Q banks, nominal and adversarial witness with all six signed slices (16 fields when available). Custom radius selections fall back to available base samples.

    B=population_geometry_turning_gain_frontier_multiplier_release_scaling_adaptive_sign_resolution_v93_bundle
    unzip "${B}.zip"
    set -o pipefail
    OPENBLAS_NUM_THREADS=1 PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --parent-v84 population_geometry_v84 --parent-v92 population_geometry_v92 --parent population_geometry_v58 --verify --out-dir population_geometry_v93 2>&1 | tee population_geometry_v93.log

Options: --radii custom positive radii (<.5), --floors custom levels, --scale-radii select release scaling, --nodes initial node budget, --ratio-tol desired ratio interval, --refine and --mix-refine iteration counts, --skip-retry only for targeted exploratory sweeps. Every output directory must be new or empty. The default may take longer than v92 because several probe offsets are refined; the measured run belongs on the server.

Measured board (standalone, offline):

    python3.13 "$B/scripts/export_v93_turning_board.py" --input population_geometry_v93 --output population_geometry_v93_turning_measured.html

Clean sendback:

    PYTHON_BIN=python3.13 bash "$B/scripts/make_sendback.sh" population_geometry_v93 population_geometry_v93.log

Synthetic repeat:

    OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --self-test --verify --out-dir /tmp/population_geometry_v93_test

The packaged synthetic preflight covers four radii 4%,6%,10%,12%; separate extension smoke exercises 25%. Synthetic numbers must never be reported as measured population results. See V93_CSV_DICTIONARY.json for ledger meanings. SOURCE_SHA256.txt authenticates all bundle files except itself. The exact measured parent output manifest is PARENT_V92_OUTPUT_SHA256.txt.
