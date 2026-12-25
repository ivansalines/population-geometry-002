# Population Geometry v62 — Nonlinear Transparent Boundary & Cubic Residual Cancellation Audit

## Scientific purpose
V61 canceled all discrete linear radial reflections, yet Q216 retained an odd Ritz value with exponent approximately three in the fundamental tail amplitude. V62 tests whether the leading nonlinear exterior correction accounts for that value. No cancellation is assumed in the classification. W=4, Q=216 and 1269; radial mesh unchanged. Four geometries (`base`, `add50_N`, `extend10`, `axial2`) are inherited from V60/V61. The full default run returns 40 spectral rows, 64 explicit shell rows, and scaling fits. Each geometry is independently reconstructed from V58, not from unstored V61 checkpoints.

## Discrete derivation and conventions
The axial positive half-grid uses flux cells with even equilibrium and odd translation-like perturbation at the symmetry face. The exterior recurrence in weighted radial coordinates x=w*rho uses the same discrete radial vacuum operator as V61. The weight is w=sqrt(4*pi*R*dr*dz/Q). For fixed multiplier Lambda, eigenvectors V of the vacuum matrix give T=V diag(t_i) V^T, t_i=exp(-2 asinh(dz sqrt(mu_i-Lambda)/2)). The nonlinear source in weighted coordinates is N(x)=x^2/w - x^3/(2w^2). At exterior cell n, x[n+1]+x[n-1]-(T+T^-1)x[n]=-dz^2 N(x[n]). The decaying stable-tail graph x[n+1]=G(x[n]) has leading terms G(x)=Tx+B(x,x). Matching quadratic terms gives (t_j*t_k-1/t_i) B_ijk=-dz^2*t_j*t_k*C_ijk, where C_ijk=sum_a V_ai V_aj V_ak / w_a. Thus B_ijk=dz^2 C_ijk t_i t_j t_k/(1-t_i t_j t_k). The tensor is fully symmetric. The equivalent convergent series is B(x,x)=dz^2 sum_{m>=1} T^m[(T^m x)^2/w]. The series stops when the slowest cubic factor is below 1e-17; individual modal factors below 1e-17 are omitted. No chosen physical channel cutoff. The odd tangent uses DG(x)=T+2B(x,.), not G(v). The same derivative is used for the even constrained Newton solve with map fixed; an outer matching iteration updates Lambda. The boundary energy contribution of B is -x^T B(x,x)/(3 dz^2). The odd perturbation preserves Lambda to first order by parity. Interior charge is normalized as in V61; omitted exterior charge is measured but not added to the constraint.

## Branches
- `linear_actual`: all-channel linear map, matched to actual multiplier, reconstructed and checked against V61 all_actual.
- `tangent_only`: add quadratic tangent to the linear equilibrium without changing the field. Deliberately inconsistent diagnostic; not a new equilibrium spectrum.
- `field_only`: solve quadratic equilibrium with linear map calibrated to the baseline multiplier, omit quadratic tangent. Deliberately inconsistent diagnostic.
- `quadratic_fixed`: solve equilibrium and differentiate quadratic map with fixed baseline multiplier.
- `quadratic_actual`: solve and differentiate quadratic map, iterate the map to actual multiplier with max absolute ghost-factor mismatch <2e-15. All comparisons use the same local odd Ritz branch seeded from V58. This is not a global eigenvalue search.

Cross-Green: for normalized odd modes x0,x and their overlap, the shift is split into linear map change, nonlinear tangent, multiplier, and potential response. The residual bound is (n+n0)/overlap. The spectral resolution flag uses |lambda|>10*n (or |shift|>10*(n+n0)), an indicator rather than an equilibrium-error bound. Exponents fit only resolved values on the original axial resolution; two points are only pairwise slopes. Signs and log residuals are reported.

## Independent explicit exterior
At fixed last interior trace and multiplier, solve the full discrete exterior nonlinear recurrence by a fixed-point iteration using independent separable tridiagonal solves in the radial basis. Far face uses the linear stable map. Solve its exact directional linearization separately; compare nonlinear corrections (not subtraction of the much larger linear ghost) against B and DG-T. Repeat at trace and direction factors 1, 1/2, 1/4, and at the full amplitude with shell length increased by 5. An error exponent near three for joint scaling tests the omitted next term. The explicit shell is not a global coupled exterior equilibrium and cannot certify a zero eigenvalue. Shell charge fraction uses the same Q-normalized weights. If far closure or roundoff dominates the smallest error, its fit must be treated cautiously.

## Run and archive
Python >=3.10, NumPy/SciPy/pandas/matplotlib as requirements.txt. Extended longdouble mantissa required; sparse factorizations and radial basis are float64, field and spectral flux use mixed precision. The B map and explicit exterior use float64. Run from the directory containing the parent output directories:

```
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash <bundle>/scripts/run_on_server.sh --parent population_geometry_v58 --parent-v59 population_geometry_v59 --parent-v60 population_geometry_v60 --parent-v61 population_geometry_v61 --out-dir population_geometry_v62 2>&1 | tee population_geometry_v62.log
bash <bundle>/scripts/make_sendback.sh population_geometry_v62 population_geometry_v62.log
```

Parent arguments also accept their complete sendback ZIPs. All four parent output manifests and their entries are authenticated before work. Fresh output directory required. `--q`, `--cases`, `--shell-length`, `--tol`, `--max-newton` permit controlled subsets; `--self-test` runs only synthetic tests. `--save-checkpoints` stores fields and odd modes on server; the light sendback excludes NPZs but includes their hashes in omitted_server_arrays.txt. Keep parent directories and optional checkpoints for reproducibility. No array duplication in bundle. The default run is heavier than a scalar Robin replay but only eight geometries; repeated dense radial contractions and sparse LU factorizations are expected. Source SHA256 manifest includes all scripts and local test logs. Output manifest covers results; sendback manifest covers transmitted files.

## Result files
- boundary_scan.csv: five interventions per geometry, signed eigenvalues, residuals, force/charge, replay and cross-Green diagnostics.
- relaxation.csv: constrained Newton histories for the three consistent equilibria, including matching iteration.
- explicit_shell.csv: independent exterior corrections, errors, recurrence residuals, shell charge and length tests.
- residual_scaling.csv: resolved signed spectral scaling fits.
- shell_scaling.csv: three-amplitude explicit exterior error fits; use length checks to assess truncation.
- boundary_intervention.png: signed symlog plot.
- run_report.json: provenance, arguments, counts and limitations.
- scientific_summary.json and SCIENTIFIC_REPORT.md: machine/human summaries; csv_dictionary.json: columns and conventions; output_sha256.txt: file integrity.

## Interpretation limits
Finite axial/radial grid, finite shell, fixed interior normalization. This is a quadratic Taylor graph, not exact nonlinear transparent boundary. No continuum translation certificate or proof of the residual's origin. Distinguish cancellation of the measured cubic coefficient from cancellation of every boundary contribution. A smaller Ritz value under the threshold is unresolved, not zero. Mixed precision and residual bounds do not certify the true continuum equilibrium. The explicit shell validates the local map and tangent, not the global spectrum. V61 parent code is retained for executable genealogy. Classification: FINITE_DOMAIN_QUADRATIC_STABLE_TAIL_AND_TANGENT_DIAGNOSTIC_ONLY.
