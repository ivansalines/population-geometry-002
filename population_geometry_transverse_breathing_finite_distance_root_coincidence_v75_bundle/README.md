# Population Geometry v75 — Transverse Breathing & Finite-Distance Root Coincidence Audit

## Scientific aim
Separate center translation, signed opening, and relative opening, and test finite-distance coincidence of the two scalar numerator roots. This is a fixed-trace, fixed-multiplier finite radial/axial shell diagnostic, not a dynamical hysteresis or continuum certificate.

## Method
Authenticate v58 (213 outputs) and v74 (11 outputs) using their original manifests. Reconstruct the archived balanced affine source family in its original 18-profile coefficient bank: c(lambda,k)=c_c+lambda*c_lambda+k*c_k. Here lambda is the dimensionless v74 sensitivity intervention and k is the square of the nominal injection distance used by v74. Recover c_lambda from sensitivity_plus/minus, and c_k from two balanced levels; verify every archived member of this family. No new optimization or random source is introduced. Recreate the h/4 shell from the v58 seed and authenticated v71 fold geometry, and recompute the fold and eighth-order jets. Align the right/dual gauge to v74 using its injected numerator. Compare the reconstructed physical-chart coefficients with the v74 design.

At each prescribed positive distance delta, use separate nonlinear fixed-coordinate continuation solves and bracketed inversion of delta(t)=p_fold-p(t) to obtain the negative and positive sheet states. For their measured dual couplings L_-, L_+ in the source bank, solve the two linear equations L_b(c_c+lambda*c_lambda+k*c_k)=0. Scale k by delta^2, then equilibrate the matrix columns before solving. Report both lambda and k, the normalized-column condition number, the source norm, and an uncertainty proxy obtained by propagating the dual residual floor through the inverse 2x2 matrix. This construction tunes **two** source coefficients, not just lambda at fixed nominal injection. At the constructed (lambda,k), independently bracket the numerator zero on each sheet with the source fixed. These are separate root searches using the same numerical continuation model (not independent grid or arithmetic). Keep k fixed and repeat with lambda +/- max(0.02,0.25*abs(lambda_star)); also test lambda=0. Archive unresolved brackets rather than treating them as zeros.

Define center M=(delta_plus+delta_minus)/2, signed full width 2W=delta_plus-delta_minus, relative width 2W/M. The local sensitivities are obtained from the implicit derivative using central local-coordinate differences, and compared to finite source perturbations. Root uncertainty is estimated using the parent heuristic numerator floor and the local slope. Reversal requires both perturbed widths to exceed three times their uncertainty proxies and have opposite signs. Coincidence within proxy is **not** a proof of exact equality. No dynamical memory is included; coincident scalar zeros do not imply coincident field states. Regression requires >=3 resolved lambda levels of common sign, positive injection and successful fixed-source root checks. Leading prediction: lambda_star = -(m7/m4)/(d(m5/m4)/d lambda) * delta. Finite-distance corrections, residual lower jets, and numerical precision can change the observed scaling. The seven default target distances span 0.036 to 0.00075; the smallest may be unresolved.

## Run
From the server directory containing population_geometry_v58 and population_geometry_v74:
```
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash population_geometry_transverse_breathing_finite_distance_root_coincidence_v75_bundle/scripts/run_on_server.sh --parent population_geometry_v58 --parent-v74 population_geometry_v74 --out-dir population_geometry_v75
```
The output directory must be absent or empty. --q and --cases permit focused runs with separate output directories. --self-test --synthetic-output PATH runs the archived six-channel problem and writes synthetic CSVs. The default real run can be expensive; only the synthetic continuation and parent authentication/seed schema were run locally.

## Output interpretation
- folds.csv: authenticated parent replay, chart reconstruction, leading lambda slope and jet residuals.
- coincidence.csv: one row per target and geometry, constructed coefficients, uncertainty, independent fixed-source root checks and reversal flags. Missing numeric results are unresolved/unavailable, not zero.
- roots.csv: one row per target, variant and branch; NO_RESOLVED_BRACKET marks failed resolution, not absence of a mathematical root.
- breathing.csv: only complete root pairs, with center, signed/absolute/relative full width, center and half-width sensitivity.
- scaling_fits.csv: one per group; exponent blank when insufficient resolved levels.
- source_coefficients.csv: the 18 original bank coefficients for each candidate coincidence; the other variants are reconstructed from the authenticated v74 affine family and recorded lambda,k.
- parent_breathing.csv: unchanged native/balanced/visible root-pair geometry from v74; not a new simulation.
- run_report.json, SCIENTIFIC_REPORT.md, csv_dictionary.json, output_sha256.txt: machine-readable provenance, diagnostic report, field definitions, integrity.

## Preflight
Actual synthetic continuation CSVs and logs in preflight; archived synthetic v74 inputs in tests/v74_synthetic. All four synthetic candidate coincidences reproduced within numerical uncertainty; only two lambda values resolved, so no exponent claimed. Real parent authentication and seed shapes checked; no real h/4 continuation performed locally.
