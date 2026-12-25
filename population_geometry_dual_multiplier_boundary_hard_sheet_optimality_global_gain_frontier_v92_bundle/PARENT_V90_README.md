# Population Geometry v90 — Simple-Eigenspace Hard-Case Continuation & Gain-Release Envelope Audit

Ivan Salines — Population Geometry series

## Motivation and scope

v89 measured 4 reference banks, 62 radii from zero to 10%, and 17 signed efficiency floors (4,216 retained cells from 8,432 local designs). It found 2,053 same-source opposite near-worst candidates (angle >=170 degrees, relative gap <=1e-3) and 1,468 at tolerance 1e-6. All 578 released positive-radius cells had a near-opposite candidate at 1e-3; some active cells did too. The top quadratic eigenspace was simple in every positive-radius v89 cell. These statements describe the authenticated v89 output, not v90 results.

v90 separates:
1. simple top eigenspace and suppressed top linear coupling;
2. available trust-region radius for two hard-case candidates;
3. equality/near equality of the two ratios, independently of their angle;
4. release and subsequent finite gain price at fixed perturbation radius.

## Fixed source analytic pair

For a unit source c, perturbation d with norm <= e, complement factor F and target factor T, consider the nonnegative ratio R(c+d)=||F(c+d)||/||T(c+d)||. At a trial ratio r, use the symmetric matrix M=F^T F-r^2 T^T T, scaled by its spectral norm. Let lambda be the simple positive top eigenvalue, v its unit eigenvector, b=M c. Let V_perp contain the other eigenvectors with eigenvalues lambda_i. Then

    p = sum_i (v_i^T b)/(lambda-lambda_i) v_i
    a = sqrt(e^2-||p||^2)
    d_+ = p+a v
    d_- = p-a v

This construction requires a simple positive top eigenvalue and strictly positive radius room. With zero top coupling, the two satisfy the same boundary stationarity equation. For nonzero coupling the constructions remain feasible but need not be stationary or optimal. The exact quadratic split is

    q(d_+) - q(d_-) = 4 a v^T b
    angle(d_+,d_-) = 2 arccos(||p||/e).

Consequently loss of the 170-degree cap is not loss of the two-branch geometry. Both ratios must individually lie near the inherited ball upper before being counted as near-worst. The selected pair is constructed at the replayed witness ratio or, if valid and at least as good in weaker branch ratio, a scalar root of the mean quadratic value in a small neighborhood. Balancing the mean does not force the split to vanish. The eigenvector sign is fixed for reproducibility only; swapping it swaps the labels of the candidates, not the physical geometry.

The analysis checks the split and angle identities, paired norm feasibility, signed gain, stationarity residual, top gap and coupling, independent raw signed slice channels, and relation to the original v89 oracle and antipodal witness flag. Replays use the same source c, not a compensation source from another branch. No candidate is not proof no pair exists.

## Candidate gain-release envelope

For each measured bank/radius, obtain a local minimax design at signed floor eta_min=0.01 (two exchange runs), starting from common v84 and authenticated v89 seeds and the previous radius candidate. Its feasible capacity is eta_star=u^T c_low-e. It is not necessarily the unconstrained optimum; if the candidate is still active at the low floor or if eta_star lies above the tested 50% range, report censoring.

Test absolute floors 1%, 10%, 30%, 50%, plus the following offsets from eta_star (in units of signed efficiency):

    -0.02 -0.01 -0.005 -0.002 -0.001 -0.0005 0
    +0.0005 +0.001 +0.002 +0.005 +0.01 +0.02 +0.05 +0.10

Keep only offsets inside [0.01,0.5]; deduplicate. The nearest increments are 0.05 percentage points. Retain the same unmodified low source if feasible and superior. Run local up/down floor continuations with common seeds, and keep the lower oracle upper for each sampled floor. Record source rotation, coefficient crest movement (all 24 coefficients and six raw slice channels), floor margin, finite price, candidate ratio bracket difference, near-pair geometry and up/down disagreement.

If a later candidate's upper is below the low candidate's lower, the baseline has been disjointly beaten: mark the sector provisional, do NOT infer a resolved plateau. The relative loss of the selected low candidate at larger floor is not the global minimax loss. The reported log-log exponent uses only positive offsets <=0.02 with disjoint positive ratio differences and at least three data points, only when the baseline is neither censored nor disjointly beaten. No scaling exponent is assumed.

## Run on server

Extract this bundle alongside the real v84, v89 and v58 output directories. Requires the original full v84 output (including any large arrays retained on server) and exact v89 output used to prepare this bundle. Parent manifests and every listed parent byte are verified. No synthetic data are used in a real run.

    B=population_geometry_simple_eigenspace_hard_case_continuation_gain_release_envelope_v90_bundle
    unzip "${B}.zip"
    set -o pipefail
    OPENBLAS_NUM_THREADS=1 PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --parent-v84 population_geometry_v84 --parent-v89 population_geometry_v89 --parent population_geometry_v58 --verify --out-dir population_geometry_v90 2>&1 | tee population_geometry_v90.log

Default scope: four authenticated banks, all 62 v89 radii, all 17 v89 floor cells (4,216 fixed-source replays; 4,148 at positive radii), plus up to 19 adaptive floor samples in each of 248 radius sectors, with a second continuation direction (up to 9,424 local designs including baseline restarts). Actual count varies with capacity and clipped offsets. This is intentionally a substantial server audit. Use --profile paired for two matched Q banks, --radii 0 .004 .01 .03 .04 .06 .1 for a reduced radius run, --steps for exchange steps. Verification requires a selected 4% radius at the matched banks.

The optional physical verification constructs the frozen physical state independently from the authenticated v58/v71 lineage, evaluates nominal and both analytic perturbations when available, and compares all six signed slices and the radial leakage ratio. At 4% it selects the two Q banks at floors 10%,30%,50% (up to 18 fields; nominal alone if no analytic pair). No whole-ball or nonlinear physics certificate follows from these checks.

To export a measured offline HTML board:

    python3.13 "$B/scripts/export_v90_hardcase_board.py" --input population_geometry_v90 --output population_geometry_v90_hardcase_measured.html

To return the clean sendback:

    PYTHON_BIN=python3.13 bash "$B/scripts/make_sendback.sh" population_geometry_v90 population_geometry_v90.log

To reproduce local synthetic preflight, use a fresh path:

    OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --self-test --verify --out-dir /tmp/population_geometry_v90_smoke

The shipped preflight contains the synthetic outputs and offline board, not measured v90 results. All calculations performed on server are documented in the returned CSV and JSON manifests. Python scripts and inherited synthetic fixtures remain in the full bundle for genealogy; the sendback retains source and small outputs but excludes large NPZ/ZIP arrays with a hash ledger.

## Files

- scripts/inspect_population_geometry_v90.py — core measurement and replay
- scripts/verify_population_geometry_v90.py — independent physical verification
- scripts/export_v90_hardcase_board.py — offline dashboard generator
- scripts/run_on_server.sh, scripts/make_sendback.sh — verified entry points
- V90_CSV_DICTIONARY.json — result field interpretation
- PARENT_V89_OUTPUT_SHA256.txt — exact measured parent manifest
- parent_v89_preflight/ — previous synthetic fixtures and measured report
- preflight/ — v90 synthetic validation, report and dashboard
- SOURCE_SHA256.txt — complete source/fixture manifest

The audit is numerical and static, with finite float64 oracle brackets and local design optimization; no global minimax, exact hard-case, dynamical, or physical stability certificate is claimed.
