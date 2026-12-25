# Population Geometry v77 — Center–Width Decoupling & Higher-Order Shape Correction Audit

## Purpose and scope
Test the first finite-distance corrections to the v76 center and signed half-width sensitivity laws on the same frozen-trace, fixed-multiplier exterior discretization (radial grid unchanged, axial h/4). Q=216 and 1269, close90 and base. This audit is independent of v78; do not share output directories. It does not model time propagation, memory, or a full nonlinear physical perturbation of the trace.

## Derivation (ordinary Taylor coefficients)
Let s=±sqrt(delta), delta=p_fold-p; write the normalized projected numerator N(s)=b(s)+lambda*a(s)+k*i(s), with b4=1, b0..3=b5=0, a0..4=0, i0=-1, i1..5=0 in the ideal constrained series. The real coefficients retain small constraint leakage. At each target distance solve N(-sqrt(delta))=N(+sqrt(delta))=0 for lambda and k. Then take the partial derivative at fixed k and fixed source coefficients except lambda: S±=-a(s±)/[N_s(s±)/(2s±)]. This is not a total derivative along the coincidence curve. Put M'=(S+ + S-)/2 and W'=(S+ - S-)/2.

The coincidence curve has lambda=-(b7/a5)delta+O(delta²), k=delta²+O(delta³). Write L=a(s) and D=N_s/(2s), with e/o denoting the half-sum/positive-minus-negative half-difference. Then D_e=2delta+3b6 delta²+O(delta³), D_o=b7 delta^(5/2)+O(delta^(7/2)). The exact parity quotient is M'=(-L_e D_e+L_o D_o)/(D_e²-D_o²), W'=(-L_o D_e+L_e D_o)/(D_e²-D_o²). Expanding gives:

* M'=delta²(C0+C1 delta+O(delta²)), C0=-a6/2, C1=-a8/2+3 b6 a6/4+a5 b7/4.
* W'=delta^(3/2)(T0+T1 delta+O(delta²)), T0=-a5/2, T1=-a7/2+3 b6 a5/4.

These are ideal constraint asymptotics, not a claim at arbitrarily small delta for floating point coefficients. The mixed parity term enters C1 but not T1; the width mixed term enters a higher order. The exact nine-power polynomial replay retains leakage and solves a separate coincidence before differentiation. `test_v77_formal_series.py` independently verifies the two slopes with 70-digit decimal arithmetic on an ideal polynomial, not on the real field.

## Numerical method
Rebuild the authenticated v74 affine source family and replay archived v75/v76 coefficients. Recompute the same field and dual-vector jets with order 10 in the local overlap coordinate, then invert the physical chart to order 9. Use 13 physical distances .036,.030,.024,.018,.015,.012,.009,.0075,.006,.0045,.003,.0015,.00075. At each, nonlinear continuation to both equal-distance states, affine coincidence, three centered stencils (.04,.02,.01 relative steps) with Richardson extrapolation, independent bordered field/eigenvector derivative, and fixed-k root replay at the first three levels and two perturbation steps. The first correction is not fitted to the measurements. Polynomial orders 7,8,9 are compared at their own candidate coincidence. No additional real-grid run was executed locally.

Resolution: inherit v76 heuristic uncertainty proxy u, require positive k, resolved denominator and |measurement|>3u for sensitivity; require additionally |measurement-leading|>3u for first correction. This is a more demanding criterion; many slopes can remain unresolved even if the primary law is well resolved. Fits are restricted to correction-resolved rows. Fixed-intercept least squares estimates slope with leading prefactor fixed; free-intercept fit requires >=3 points; holdout uses farthest half for training and nearest half for evaluation, only with >=4 points. No errors are interval-certified. Compare errors with the uncertainty proxies; a smaller raw residual alone does not establish a resolved correction. Blank numeric values mean unavailable, not zero. All quantities use inherited model units, not SI units.

## Execution
Use Python 3.13 on the server (dependencies requirements.txt). From working directory with parent outputs:

```bash
B=population_geometry_center_width_decoupling_higher_order_shape_correction_v77_bundle
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --parent population_geometry_v58 --parent-v74 population_geometry_v74 --parent-v75 population_geometry_v75 --parent-v76 population_geometry_v76 --out-dir population_geometry_v77 2>&1 | tee population_geometry_v77.log
bash "$B/scripts/make_sendback.sh" population_geometry_v77 population_geometry_v77.log
```
Parents can also be sendback ZIP paths. No parent files are modified. A nonempty output directory is refused. `--q` and `--cases` allow disjoint subsets with separate output dirs; default all four. `--self-test --synthetic-output <dir>` runs the small six-channel test. `python scripts/test_v77_formal_series.py` runs the independent polynomial test. `python scripts/replay_v76_width_correction.py <v76 path> <output.csv>` reproduces the local archival comparison.

## Output interpretation
* folds, coefficients: reconstructed fold, Taylor coefficients (orders 0–9 in physical chart); C0/T0 and leading-law parameters.
* coincidence: affine source coefficients and condition/resolution of the two-sheet construction.
* derivative_stencil, tangent_checks, sensitivity: direct derivative, uncertainty, parity decomposition and leading/legacy jet predictions; root_checks: fixed-source independent root comparisons.
* correction_coefficients: analytic C1/T1 and separate direct, even denominator and mixed terms; constraint leakage included.
* shape_corrections: raw and normalized measurements, error/uncertainty, leading versus corrected and jet7/8/9 predictions. The polynomial coincidence and real coincidence need not agree exactly.
* correction_fits: resolved-only fits for nested maximum-distance windows, fixed/free intercept and held-out RMSE.
* v76_replay, parent_comparison: matched parent numerical measures; scaling_fits: original leading exponent check (not the correction fit).
* SCIENTIFIC_REPORT.md, run_report.json, csv_dictionary.json, output_sha256.txt: summary, provenance, schemas and integrity.
* preflight/synthetic: actual six-channel results; preflight/formal_series.log: ideal polynomial test; preflight/v76_width_correction_replay.csv: real v76 archival reanalysis (not new continuation); tests: archived synthetic fixtures. Scripts v53–v76 retained for executable genealogy. The existing v75 plotting generator is historical, not a new v77 board.

## Local preflight findings
Six-channel continuation: 821 cached states, 1 resolved center and 2 resolved half-width sensitivity values, no first correction passes the stricter criterion. At delta=.036, leading versus first-corrected absolute error for M' is 9.8647e-5 versus 7.6761e-6; W' 3.4672e-4 versus 2.7883e-5. These improvements are below the numerical uncertainty and are diagnostic only. Independent ideal polynomial test passes. All 12 v76, 10 v75, 11 v74 and 213 v58 output hashes authenticated. Real v77 not executed locally.
