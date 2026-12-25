# Population Geometry v58 — Boundary-Tail Scaling & Intrinsic Spectral Subspace Persistence Audit

## Question and scope

V57 changed the sign of the near-neutral translation eigenvalue with the axial boundary closure, and found a nearly quadratic relation between its magnitude and the boundary commutator. V58 measures the actual far-field tail rather than assuming the commutator is a proxy for it. It also examines whether the loss of individual mode matching in Q216 is a change in a core spectral subspace, a change in its rank, or mixing with finite-box axial channel states. This remains a discrete numerical relaxation audit, not a physical-time or continuum stability proof.

## Authenticated lineage

`inputs/parent_v57_outputs.zip` is a compact repack of the 110 authenticated output files listed in the v57 manifest, plus that exact manifest. Its SHA-256 is `389c66e3f41684bfba9e1ace74894d326171b71ef4b76ebbdd93b2707a3421bb` **for the internal output manifest**, not the ZIP. Each file is verified before use. The v57 script, its earlier dependencies, original solver, and v57 methods/data dictionary are preserved. No historical time integration is needed. Seven geometries per Q reuse equilibrated parent fields; other geometries use v57 transfer plus constrained Newton correction. The stationary target defaults to 2e-12; failure aborts rather than producing a misleading spectrum. The floor is inherited (1e-18). Fields/fluxes use longdouble; sparse factorization and Ritz vectors use float64. A longdouble mantissa wider than float64 is required.

## Tail derivation and independent controls

On the even positive-z half mesh, the vacuum radial operator is `-L_R + 1 + 16/R^2`, with the same conservative radial flux and boundary closure as v57. Its lowest eigenvalue mu0 and normalized radial eigenvector are calculated independently by a symmetric tridiagonal solver. The far-field axial recurrence is `u[j+1]-2u[j]+u[j-1] = dz^2 (mu0-Lambda) u[j]`. Thus the discrete exponent is `acosh(1+dz^2*(mu0-Lambda)/2)/dz`; the axial continuous exponent at fixed radial discretization is `sqrt(mu0-Lambda)`. The code projects the field on the first four vacuum radial channels using the radial charge weight without dz. The first channel is fitted in three physical distance-from-face windows [0.5,3], [1,5], [2,8], with both a predicted and freely fitted exponent. For d=L-z the reflected model is `A_L*(exp(k*d)+s*exp(-k*d))` where s=+1 for Neumann and -1 for Dirichlet. A_L is the incoming coefficient at the face, not the observed field at the last node. The principal fit is [1,5]. Log-fit errors, higher-channel ratio and maximum field amplitude quantify violations of the linear-tail hypothesis. A positive ground projection is required.

For fixed Q, spacing and BC, adjacent log slopes and least-squares slopes test `A_L ~ exp(-kL)`, `C_B ~ exp(-kL)`, and `abs(lambda) ~ A_L^2` / `C_B^2`. Report leave-one-out slope ranges where at least three points exist. Fit only eigenvalues whose absolute Rayleigh quotient exceeds ten residual norms; unresolved points are excluded from regression rather than replaced by the numerical floor. A two-point fit has no independent goodness-of-fit test. Neumann/Dirichlet pair split `(N-D)/2` and common shift `(N+D)/2` separate sign-antisymmetric and sign-common contributions; the split is compared to the mean squared incoming amplitudes. The residual is a local self-adjoint inclusion bound, not a proof of global branch identification or of systematic discretization error.

The odd eigenvector is inherited from v57 or selected by axial derivative overlap in a local Ritz window on new cases. Mixed-precision shifted inverse defect correction uses a shift at Rayleigh+0.001, converts the residual to float64 weighted coordinates for sparse solves, corrects the longdouble vector, renormalizes, and accepts only decreased independent longdouble residual. Up to four corrections are allowed. The shift is a numerical choice, not a physical parameter. The resulting Rayleigh quotient and residual are both independently evaluated on the original flux stencil. Near-zero signs are withheld if unresolved.

## Geometry matrix

All cases use 400 radial nodes, original radial faces; original axial dz=40/399, L=200*dz. Additions are cells on each positive/negative half, so ext=25,50,75,100,150,200 corresponds to added physical distances 2.5063,5.0125,7.5188,10.0251,15.0376,20.0501. Full axial count = 2*(200+ext)*ref.

| Cases | ext | axial refinement | BC |
|---|---:|---:|---|
| base, dirichlet | 0 | 1 | N,D |
| add25_N, add25_D | 25 | 1 | N,D |
| add50_N, add50_D | 50 | 1 | N,D |
| add75_N, add75_D | 75 | 1 | N,D |
| extend10, extend10_dirichlet | 100 | 1 | N,D |
| add150_N, add150_D | 150 | 1 | N,D |
| extend20 | 200 | 1 | N |
| axial2 | 0 | 2 | N |
| add50_axial2 | 50 | 2 | N |
| extend10_axial2 | 100 | 2 | N |

32 stationary geometries (16 per Q); 14 reuse authenticated fields, 18 are new. No radial refinement is included in this audit. Default even spectral comparison is 9 cases per Q (base, dirichlet, add50_N, extend10, extend10_dirichlet, add150_N, extend20, axial2, extend10_axial2); additional cases can be selected explicitly. The largest half-grid is 240,000 unknowns. Sparse LU and multiple local shift-invert solves are delegated to the server.

## Intrinsic spectral subspaces

At fixed radial discretization, the axial infinite-domain vacuum band reaches `Lambda-mu0` from below. A Ritz value above this threshold is a candidate localized mode; below it, box modes may mix with a core response. This is a threshold of the asymptotic vacuum operator, not a proof of spectral type. Q216 windows: primary [-0.105,-0.06], secondary [-0.20,-0.115], broad secondary [-0.28,-0.115]. Q1269 pair [-0.26,-0.19], broad pair [-0.30,-0.18]. These fixed windows are selected from v57, not optimized on the new output. Three shifts, 12 nearest candidates each, projected even tangent operator; duplicate directions removed by orthogonalization. The maximum nearest-Ritz radius less the farthest window distance gives a local coverage margin (positive is encouraging, not an inertia proof). The full sampled spectrum and mode core mass are saved.

For each window restrict the full-domain normalized modes to common original radial and positive axial nodes within |z|<=8,12,16,19, using even cubic interpolation only when meshes differ and the same quadrature for both. Orthonormalize restricted vectors via SVD with relative tolerance 1e-8. Principal cosines are singular values of the overlap of the two restricted orthonormal bases; directed capture is sum of squared cosines divided by the rank of the source. It is essential to report both directed captures when ranks differ. Also project the individually restricted v57 base matched modes onto each restricted target subspace. This latter capture describes the shape on the selected core, not the full-domain norm of that mode. Report restriction conditioning and individual core mass to avoid treating a tiny tail of a delocalized vector as a global match. No new dynamical handover simulation is claimed: the question here is persistence of local spectral geometry.

## Local preflight actually executed

- Synthetic reflected tail, mixed precision odd correction and subspace SVD self-test passed.
- Authenticated Q216 base/extend10/extend20: original Rayleigh values, no polishing. log(lambda) vs log(A_L) slope 2.00069833 (three points), log(lambda) vs log(C_B) slope 2.00156092. Ratios lambda/A_L^2 = 7.331073, 7.295398, 7.294305. Discrete predicted k near 0.359146; tail contraction fit 0.35907506.
- Q1269 base/extend10: odd correction lowered residual to 2.72e-17 and 2.73e-17; quotients 2.6421700e-8 and 3.3937922e-13, both resolved by the ten-residual rule. Two-point tail exponent ratio 2.00109097, not a full scaling test. Base even local Ritz computation and self-comparison completed.
- Q216 base/add50_N/extend10: actual new stationary solve at L=25.06266 returned quotient 4.875527e-7, residual 2.503e-17, lambda/A_L^2=7.300692. Full even local windows computed for base and extend10. Secondary window rank 2 -> 3; on |z|<=12 the base-to-target directed capture 0.999948, reverse 0.666632, second anchor core capture 0.999931. Individual full-domain core mass of the base second mode is 0.240390. These are restricted-subspace results, not global mode persistence. The default complete scan, other BC pairs and refinements remain unexecuted locally.

## Run on server

```bash
B=population_geometry_boundary_tail_scaling_intrinsic_spectral_subspace_persistence_v58_bundle
unzip -q "$B.zip"
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --out-dir population_geometry_v58 2>&1 | tee population_geometry_v58.log
```

Useful explicit controls: `--self-test`; `--q 216` or `--q 1269`; `--cases base add50_N extend10`; `--spectral-cases base extend10`; `--spectral-cases` with no following names skips even windows; `--parent-only` avoids new solves; `--no-polish` retains original Ritz accuracy; `--tol`, `--max-newton`. Use a fresh out-dir. If a stationary solve fails, the run stops and previously written case comparison remains partial; the absence of the final output manifest means incomplete execution. Do not mix partial directories with completed output.

```bash
zip -qr "${B%_bundle}_sendback.zip" population_geometry_v58 population_geometry_v58.log "$B" -x "$B/inputs/*" "$B/preflight/*" "$B/scripts/__pycache__/*"
```

## Output catalog

`case_comparison.csv` is the primary geometry/force/tail/odd Rayleigh table. `tail_window_comparison.csv` repeats all three fitting windows. `adjacent_scaling.csv`, `scaling_fits.csv` and `boundary_pair.csv` quantify exponents, coefficients and sign splitting. `subspace_comparison.csv` contains paired angles and directed core capture, `window_core_mass.csv` the core norm per window eigenvector, `even_spectrum.csv` the sampled eigenvalues and threshold distances. Some CSVs are absent when their optional computation is not selected. `tail_profile.csv`, `tail_windows.csv`, `odd_polish.csv`, `local_ritz.csv`, new-case `relaxation.csv` and `translation_defect.csv` provide detailed lineage. `field_and_translation.npz` saves longdouble even field and odd translation vector on the positive half-grid (even/odd reflection respectively). `even_window_modes.npz` saves weighted Euclidean eigenvectors, residuals, mesh and weight; divide by weight for field values. `tail_scaling.png` is generated by the script; open triangles mark unresolved magnitude upper limits. `run_report.json`, `scientific_summary.json`, `SCIENTIFIC_REPORT.md`, `csv_dictionary.json`, `output_sha256.txt` provide machine-readable results, human-readable findings, column semantics and authentication. Preflight reports are actual completed runs from the preceding source revision; the final source adds a fresh-output guard and more detailed structured summary but changes no calculation.

Classification: `FINITE_DOMAIN_TAIL_SCALING_AND_CORE_SPECTRAL_SUBSPACE_DIAGNOSTIC_ONLY`. No continuum neutrality, globally complete spectral decomposition, physical-time dynamics, or infinite-time exhaustion certificate.
