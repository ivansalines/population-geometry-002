# Population Geometry v96 — Angular Release Law, Quadratic Leakage Geometry & Intrinsic Compensation Stiffness Audit

Ivan Salines · Population Geometry

## Server

Run from the directory with the extracted v84 and v95 outputs and the v58 physical parent. Use a fresh output directory. The supplied scripts authenticate the two input manifests. The verifier uses the frozen v58 fields. Python 3.13 is recommended. Dependencies are in requirements.txt.

    B=population_geometry_angular_release_law_quadratic_leakage_geometry_intrinsic_compensation_stiffness_v96_bundle
    set -o pipefail
    OPENBLAS_NUM_THREADS=1 PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --parent-v84 population_geometry_v84 --parent-v95 population_geometry_v95 --parent population_geometry_v58 --verify --out-dir population_geometry_v96 2>&1 | tee population_geometry_v96.log
    PYTHON_BIN=python3.13 bash "$B/scripts/make_sendback.sh" population_geometry_v96 population_geometry_v96.log
    python3.13 "$B/scripts/export_v96_angular_board.py" --input population_geometry_v96 --output population_geometry_v96_angular_measured.html

Use --self-test --verify --out-dir scratch96 with the runner to reproduce the included synthetic test without external parents. Run scripts/preview_v95_angles.py population_geometry_v95 preview.csv to reproduce preflight/v95_finite_samples.csv from measured parent data. The preview uses v95 angles in degrees converted to radians. It contains finite offsets only. The v96 board in preflight is synthetic.

## Definition and independent checks

Keep each v94 turning radius e fixed and re-solve the release point from v95. Let h be the positive increment in the normalized gain floor. Let c and d denote the unit source and radius-e perturbation in the Euclidean source coordinates. H denotes the target Gram matrix. M(r)=G-r²H, L is its largest eigenvalue at release, N=M/L with L held constant when differentiating. The subscripts H and R on branch quantities denote the aligned hard endpoint and regular continuation.

At equal gain use θ=2 atan2(||u_R-u_H||,||u_R+u_H||), with u_i=d_i/||d_i||. The second angle replaces u_H(h) by u_H(0). For coincident endpoints and differentiable branches, α=||d_R'-d_H'||/e is the right angular speed. The fixed reference gives ||d_R'||/e. When slopes of the two ratios coincide and α>0, the moving-reference limit is

    K_theta = (r_H'' - r_R'') / (2 α²).

The hard branch uses the reduced resolvent derivatives in v94 for the active gain and hard equality. The regular branch uses a 52 by 52 implicit system in the original coordinates. With X=c+d, normalized perturbation multiplier t and normalized source multipliers mu and beta, solve the first and second differentiated equations at the common endpoint t=1.

    N X = t d
    t d = mu c + beta u
    ||c||² = 1,  ||d||² = e²,  u·c = eta0 + e + h,  Xᵀ N X = 0

The first right-hand side is one in the gain row. The second uses minus the directional second derivative of the residual. No inversion of the singular trust-region matrix is needed. The derivative of the excess relative to the moving top eigenvalue includes the derivative of that eigenvalue.

A second calculation uses only tangent differences C=c_H'-c_R', W=d_H'-d_R'. The quadratic coefficient B=K_theta α² is

    B = L [-mu ||C||² - ||W||² + (C+W)ᵀ N (C+W)] / [2 r Xᵀ H X].

For finite offsets evaluate N and L at the regular root, replace C and W by the actual differences, use -t||W||², and replace the denominator by (r_H+r_R) X_Hᵀ H X_H. The resulting expression gives r_H-r_R for exact equal-gain and equal-norm solutions. This follows by expanding the hard quadratic around X_R and substituting the two stationarity equations. Keep both raw and constrained gap values because numerical constraint errors can affect tiny differences.

The server checks six one-sided five-point stencils, using the common value at zero and four independent positive offsets, and recomputes K after a seeded orthogonal basis change. The two references measure different quantities. Orthogonal invariance applies to a specified metric and reference. No universal stiffness, dynamical transition or global minimax continuation is inferred.

## Interpretation

consistent_positive_local requires positive K and excess slope, absolute slope mismatch, system residuals and parent errors below 1e-7 as specified in the code, relative identity and rotation errors below 1e-7, and relative K agreement below 1e-3 for at least two stencils and two of three near offsets. Inspect the CSV residuals, conditioning and failed points as well. Thresholds are numerical diagnostics in float64. The physical checks at +0.01, +0.05 and +0.20 percentage points independently reconstruct both nominal and perturbed fields for both branches. They check leakage and six signed slices. Tiny differences below field accuracy require separate scrutiny.

The synthetic preflight gives K_theta about 0.01435046 and K_fixed about 6.69240. Six stencils passed and 12 physical reconstructions passed. Measured v96 limits require the external server parents. See V96_CSV_DICTIONARY.json for column conventions.
