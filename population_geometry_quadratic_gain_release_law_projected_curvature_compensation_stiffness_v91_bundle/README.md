# Population Geometry v91 — Quadratic Gain-Release Law, Projected Curvature & Compensation Stiffness Audit

Ivan Salines — Population Geometry series

## Measured v90 starting point

The authenticated v90 sendback: 4 banks, 62 radii, 4,216 fixed-source cells, 4,685 adaptive gain cells. At positive radii 3,519 analytic pairs had radius room; 2,884 were within relative 1e-6 of the ball upper, of which 1,425 were below 170 degrees. In 246 uncensored sectors the median local log-log exponent was 2.00829 and median R² 0.99999346. 1,915 strictly below-capacity cells were slack and 2,522 strictly above-capacity cells active. These are v90 empirical diagnostics. A quadratic fit does not derive its coefficient and the maximum over adversaries need not be differentiable in all source directions.

## Independent spectral construction

Let c be unit source, e the ball radius, G=F^T F, H=T^T T, signed worst gain u^T c-e. Put M(r)=G-r²H, m=its bottom eigenvalue and L=its top eigenvalue. For simple positive L and simple bottom m, construct r0 independently of the v90 gain fit as the root

    (1-e²) m(r0) + e² L(r0) = 0.

The corresponding free candidate c0 is an oriented bottom eigenvector; orient its sign by u. The simple two-branch construction at r0 has p=-e² c0 and a=e sqrt(1-e²); witnesses d±=p±a v_top. Provided the target norms are positive, both ratios equal r0 (in exact arithmetic, under the stated assumptions). Inherited independent ball oracle checks bracket the numerical candidate. The signed capacity is eta_star=u^T c0-e. Compare against the actual v90 lowest floor candidate rather than assuming equality. At e=0 this hard-sheet construction is undefined; report empirical fits only.

## Hard-sheet projected curvature

At arbitrary r let lambda_i be non-top eigenvalues. On the sheet c orthogonal to v_top, the two-branch mean quadratic is

    Q(c,r)=c^T S(r)c + L(r)e²
    S_i=L lambda_i/(L-lambda_i).

This represents the exact mean quadratic only on the sheet with positive two-branch radius room. At spectral r0, c0 is the bottom eigenvector, and at tangent directions orthogonal to c0 and v_top the first derivative vanishes. The moving top eigenspace affects the second-order normalization, but its contribution contracted with S c0 vanishes at this spectral stationary point. The derivative of the balanced root is

    Q_r = (1-e²)^2 m' + e²(1-e²) L',
    m' = -2 r0 c0^T H c0,
    L' = -2 r0 v_top^T H v_top.

In the 22 intermediate orthonormal eigen-directions the projected curvature is diagonal:

    D_i = 2(S_i-S_min)/(-Q_r).

Let g_i be the signed-gain gradient u projected onto these directions. The minimum second-order cost for unit gain on the sheet is obtained by minimizing (1/2) a^T D a with g^T a=1:

    C = sum_i g_i²/D_i
    K = 1/(2 C)
    a_i = (g_i/D_i)/C.

The predicted positive-offset ratio cost is K max(eta-eta_star,0)^2, and the source rotation slope is ||a|| in radians per unit efficiency. The free spectral source, tangent vector, intermediate stiffness spectrum, compliance fractions and gain-only direction comparison are exported. No finite-offset data determine K. The implementation uses one common normalization of G and H (cancels from ratios and curvature).

This is a constrained hard-sheet curvature, NOT the ambient Hessian of a max of different adversarial branches. The top eigenvalue and bottom eigenvalue must be numerically separated, Q_r negative, and the projected gain direction nonzero. Any failure is recorded. Numerical simple eigenvalue thresholds use scaled gaps of 1e-9 (top), 1e-10 (bottom).

## Independent finite continuation on the moving hard sheet

For each positive gain offset, at trial ratio r minimize qmean on ||c||=1, c orthogonal to the current v_top(r), u^T c>=eta+e. In the non-top eigenbasis S is diagonal. If the bottom eigenvector meets gain it is retained; otherwise solve the secular equation by a scalar root for t>0:

    y_i proportional to u_i/(S_i-S_min+t),
    ||y||=1,
    u^T y=eta+e.

Since the corresponding norm multiplier S_min-t is below the spectrum, this is a minimum on that sheet at the trial ratio. A second scalar root solves qmean=0, maintaining the moving sheet. Positive branch room is checked; the two analytic perturbations are reconstructed and separately evaluated by the physical Gram ratio and inherited full-ball oracle. Negative offsets retain the same free source. Infeasible gain, closed room or failed scalar roots are logged rather than substituted by another model.

Compare predicted infinitesimal K with independent finite ratio roots and the archived v90 finite-offset fit. Compare the slopes of source rotation as well. Difference of full-ball oracle brackets is exported to distinguish tiny root changes from unresolved oracle bracket widths. The archived path is measured separately in the fixed free frame and at its own ratio; nearest offsets need not be identical absolute gain if capacities differ. The projected K is not a proof of globally minimized constrained cost; finite branch competition or off-sheet postures can matter.

## Ambient cusp discrimination

At the spectral free point the two analytic perturbations yield distinct one-sided derivatives for motion toward opposite top eigenvector directions. The predicted slope toward sign ± of the top vector is

    slope_± = L a / (r0 ||T(c0+d_±)||²).

This follows by differentiating the active fixed-witness quadratic at the free point (the witness stationarity removes the first-order derivative of the optimizer along its sphere). The script compares both predicted slopes with independent oracle brackets for rotations 1e-5, 5e-5 and 1e-4 radians in each direction, without imposing a gain floor on these controlled probes. It is not justified to fit a smooth ambient Hessian across a cusp.

## Scope / run

Extract alongside exact full real v84, v90 and v58 output directories. All files listed in the parent manifests are checked. Synthetic fixtures are only used by --self-test.

    B=population_geometry_quadratic_gain_release_law_projected_curvature_compensation_stiffness_v91_bundle
    unzip "${B}.zip"
    set -o pipefail
    OPENBLAS_NUM_THREADS=1 PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --parent-v84 population_geometry_v84 --parent-v90 population_geometry_v90 --parent population_geometry_v58 --verify --out-dir population_geometry_v91 2>&1 | tee population_geometry_v91.log

Default scope: 4 banks, 62 v90 radii, 248 sectors, including 244 positive-radius sectors. Eight positive offsets (0.000125, 0.00025, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02 in signed efficiency) plus zero and two negative offsets when feasible. Up to 2,684 independent continuation cells, 5,368 intermediate mode rows, 1,464 off-sheet cusp probes. Actual counts depend on root feasibility and censoring. No heavy real run is included. --profile paired selects two matched banks. --radii may select values already present in v90. --offsets permits custom positive offsets up to 0.05. Physical verification requires 4% radius, selects offsets 0, 0.001 and 0.02 from the resolved matched Q216/Q1269 banks; if all fail it reports lack of sample checks.

Export board:

    python3.13 "$B/scripts/export_v91_curvature_board.py" --input population_geometry_v91 --output population_geometry_v91_curvature_measured.html

Return clean sendback:

    PYTHON_BIN=python3.13 bash "$B/scripts/make_sendback.sh" population_geometry_v91 population_geometry_v91.log

Synthetic regression:

    OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --self-test --verify --out-dir /tmp/population_geometry_v91_selftest

## Shipped preflight

Exact closed-form 4D diagonal root, independent small-offset curvature ratio and tangent forecast, and repeated-top rejection test. Full inherited synthetic bank of six radii, five positive-radius sectors, 55 continuation points, 110 projected modes, 30 top cusp probes, 95 archived path samples. Nine selected synthetic physical reconstructions check all six signed slice channels and radial ratio. Finite parent v90 synthetic fit differs substantially from infinitesimal K; this is deliberately exposed, not treated as failure or forced into agreement.

The audit is static, float64 and finite; no interval-certified arithmetic, no universal law or nonlinear stability conclusion. All scripts and executable genealogy are preserved.

## Outputs

See V91_CSV_DICTIONARY.json for column meanings. ROOT manifest SOURCE_SHA256.txt authenticates scripts, reports and synthetic fixtures. Parent exact measured manifest is PARENT_V90_OUTPUT_SHA256.txt.
