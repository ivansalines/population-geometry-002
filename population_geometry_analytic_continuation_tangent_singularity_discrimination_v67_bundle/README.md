# Population Geometry v67 — Analytic Continuation & Tangent Singularity Discrimination Audit

## Purpose and provenance
Determine whether the Picard breakdown near the v66 Domb–Sykes estimate is associated with a simple fold of the discrete exterior response. Inputs are authenticated v58 field/translation traces and the v66 output manifest; no new global equilibrium is constructed. The v66 source is retained verbatim together with its Python dependencies. The parent v58 archive or output directory and v66 archive or output directory must be available. Exact v66 parent manifest is included. This is a finite radial, fixed multiplier, matched-linear far-shell diagnostic, not a continuum or infinite-dimensional bifurcation certificate.

## Equations and normalization
Let H denote the positive discrete vacuum operator (including the matched linear far closure), K=H^-1, x the weighted trace, and R the v66 radius estimate (field face, last-eight ratio fit). Set p=s/R, C=||linear(R x)||_2, y=u/C, l=linear(R x)/C. The residual is F=y-p l-K[(rho-rho²/2)y], rho=C y/w. The Jacobian is I-K D, D=diag(2rho-1.5rho²). The physical weighted Jacobian is H-D, with H in inverse squared grid-length units. GMRES is used with the Green operator implicitly built into the residual. Newton has a residual-decreasing line search. The real path uses bordered pseudo-arclength correction, then solves a bordered tangent equation; arc step failures reduce the step. The first positive-to-negative dp/darc crossing is refined by chord hyperplanes. No crossing or solver failure is inconclusive. The positive real fold need not be the nearest complex singularity.

At selected real points solve D phi=eta H phi, using the symmetric generalized eigenproblem with H SPD. eta_max=1 implies a zero physical Jacobian mode; eta_second distinguishes a separated mode. The reported gap 1-eta_max is dimensionless, **not** a physical singular value. The physical sigma upper indicator is ||(H-D)phi|| for a normalized trial vector; a positive gap times a vacuum lower bound estimates an SPD lower bound, but the numerics are not interval certified. For a simple fold evaluate b=-<phi,H l> and c=-<phi, (2-3rho)(C/w)phi²>. Both should be nonzero; the normal-form factor is sqrt(|2b/c|) in y coordinates per sqrt(delta p). A candidate additionally requires |gap| and |dp/darc| below 1e-5. The thresholds are diagnostic, not rigorous existence bounds. The local real probe seeds both branches at p_fold-delta with this factor, then solves independently; measures displacement, amplitude derivative, and translation-direction derivative separately. Nonconvergent points are kept, not counted as evidence. Amplitude tangent solves J dy/dp=l; the translation probe solves J v=p linear(R d)/C for the original weighted translation trace d.

Complex Newton probes continue from zero along four rays. If the real fold is resolved, two circuits of radius 0.002 in p around it are attempted with 40 steps per circuit. Distances to two independently converged real branch states are normalized by their separation. Swap on one circuit and return on two would support local square-root monodromy; branch jumping remains possible and step/radius refinement is a future control. No global exclusion of nearer complex singularities. The signed projected coefficient series (through order 40, optional up to 48) is computed at p=.1 to avoid underflow; ratio fits of degree 1 and 2 in 1/n estimate R/R_v66 and alpha, for c_n~C R^-n n^-alpha. Radial amplitude tangent has exact n weighting, unlike the independent translation direction. Dlog-Pade poles of the projected derivative are candidate locations only; report residue, nearby zeros and conditioning warnings. Spurious poles and finite-order bias must be checked, not averaged into a certificate.

## Execution
Use Python 3.13, OPENBLAS_NUM_THREADS=1, dependencies in requirements.txt. Run from the server directory containing population_geometry_v58 and population_geometry_v66:

```bash
B=population_geometry_analytic_continuation_tangent_singularity_discrimination_v67_bundle
unzip -q "$B.zip"
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --parent population_geometry_v58 --parent-v66 population_geometry_v66 --out-dir population_geometry_v67 2>&1 | tee population_geometry_v67.log
bash "$B/scripts/make_sendback.sh" population_geometry_v67 population_geometry_v67.log
```

Defaults: 16 traces (Q216/Q1269, 8 cases), 2 exterior lengths (40 and 50), 40 homogeneous orders, four complex rays with six points each, up to 100 real arclength steps per trace/length, up to 18 local real branch probes, and 81 loop nodes when resolved. This is intentionally a server run. For a first lighter run use `--cases close90 --shell-lengths 40 --order 24` and a DIFFERENT output directory. `--skip-complex` disables rays and loops; `--skip-series` skips coefficients. `--self-test` does not need parents. Nonempty output directory is rejected. Intermediate CSVs are updated after each complete shell; output manifest is written only on completion. `make_sendback.sh` checks the manifest and includes source and log. It does not duplicate large NPZ inputs.

## Outputs
- `case_summary.csv`: per-shell outcome and fold location; no-bracket is not absence of a fold.
- `arc.csv`: ordered real continuation path, normalized amplitude, field and tangent posture, residual, sampled mode diagnostics.
- `folds.csv`: refined crossing and nondegeneracy diagnostics, including physical trial-vector singular-value indicator.
- `fixed_newton.csv`: fixed positive real amplitude Newton tests, continued from previous successful solution.
- `local_scaling.csv`: both real sheets at specified distances below a resolved fold, with amplitude and translation sensitivities.
- `complex_probes.csv`: Newton rays, converged tangent responses, failures retained.
- `complex_loops.csv`: branch swap/return candidates from two circles around resolved fold.
- `coefficients.csv`, `radius_fits.csv`, `pade_candidates.csv`: signed series and finite-order estimates.
- `continuation.png`: real path, tangent, generalized gap and ratio plots.
- `run_report.json`, `SCIENTIFIC_REPORT.md`, `csv_dictionary.json`, `output_sha256.txt`: execution metadata, interpretation, schema, integrity. Blank CSV cells indicate not measured, unavailable, or non-finite, never a physical zero. An unpopulated table may contain only an empty line. Read with the dictionary.

## Local preflight
`preflight/self_test.log`: inverse check, finite difference derivative, analytic scalar fold and two-loop return. `preflight/real_trace_v1/` and log: authentic Q216 close90, shell length 40, 24 terms, real continuation only, from the initial implementation (same core equations and fold algorithm as current; predates local branch scaling and loops). The script for this initial replay is functionally reproduced by the current script with complex disabled; extra local scaling is now included. Real fold p=1.00379684844205, s=13.34417653423693; physical sigma upper ~2.36e-11; second eta ~0.42164. The real fold evidence is numerical. `preflight/extended_trace_attempt.log` records the later attempt at the extended authentic trace run; see STATUS for its completion status. No Q1269 or shell-length comparison is claimed locally. All results, plots and scientific commentary use finite-shell weighted coordinates and are not physical quantum levels.
