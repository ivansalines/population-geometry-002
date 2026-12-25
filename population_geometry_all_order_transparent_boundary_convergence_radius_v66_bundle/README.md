# Population Geometry v66 — All-Order Transparent Boundary & Convergence Radius Audit

## Purpose and provenance

V58–v65 successively removed linear reflection, higher-channel reflection and nonlinear boundary terms through degree five. V65 provides finite-order evidence for a fifth-to-first response partition and for an approaching seventh-order odd Ritz residual. This audit asks a different question: does the homogeneous exterior series itself converge to the nonlinear exterior map, and over what amplitude interval? It does **not** extend the spectral cancellation sequence by assumption.

The executable authenticates every file of the pinned v58 and v65 output manifests (213 and 15 entries respectively). V65's authenticated report retains the earlier ancestry; the historical Python modules are included for executable genealogy. No parent arrays are duplicated. The default experiment uses the authenticated v58 field and odd translation traces, cropped for the `closeNN` geometries exactly as v63–v65 seeded their solves. These are **not** the re-equilibrated v65 configurations. The separate `parent_v65_coefficients.csv` preserves the actual v65 quintic series values at scale one. `--replay-equilibrium` is an optional expensive reconstruction of the quintic field, followed by its odd Ritz replay against v65; it is not a new all-order equilibrium solve. Use a distinct output directory for this option.

## Discrete equations and analytic lower bound

The fixed radial grid is the parent W4, 400-channel weighted flux discretization. The radial vacuum matrix has diagonal potential `1 + 16/R^2 - Lambda`, radial Neumann faces, and weighted eigenbasis V. With axial spacing h=dz, `t_j=exp(-2 asinh(h sqrt(mu_j-Lambda)/2))`. The linear decaying exterior is `u_1(m)=V diag(t_j^m) V^T x` at exterior cell m, with x the weighted last interior cell. In physical coordinates `rho=u/w` (w is the inherited positive cell weight). H has diagonal modal blocks `t+1/t`, nearest-cell blocks -I, fixed near trace and matched linear far closure. At orders n>1 the near trace is zero. Products are pointwise in physical radial coordinates.

`H u_n = h^2[(sum_{i+j=n}u_i u_j)/w - (sum_{i+j+k=n}u_i u_j u_k)/(2w^2)]`.

The implementation caches the quadratic convolution; cubic products are recovered from that convolution. This is quadratic rather than cubic in the number of orders. The directional derivative uses the differentiated convolution, not numerical differentiation. For the complex amplitude parameter s, both x and d are scaled by s, so `DG_n(sx)[sd]=s^n DG_n(x)[d]`. All 400 radial channels are retained.

Let m0 be the positive minimum of `1+16/R^2-Lambda`, and a the physical max norm of the last interior trace. The radial and axial flux stencils have nonnegative off-diagonal entries in the Laplacian. In physical coordinates the negative linear operator with homogeneous boundary values is a positive M-matrix on finite Dirichlet truncations. The discrete maximum principle yields `||L^-1||_infinity <= 1/m0` and `||linear extension||_infinity <= a`. Passing to the decaying semi-infinite exterior, or eliminating the linear exterior beyond a finite shell (the matched far closure), preserves these bounds. This argument uses the exact discrete operator, not the measured Ritz residual. It requires m0>0, the stated potential, and the fixed multiplier.

The nonlinear fixed-point map on the complex ball of radius b maps the ball into itself whenever `|s| a + (b^2 + b^3/2)/m0 <= b`. Its Lipschitz bound is `(2b+1.5b^2)/m0`. Choose `b=0.99*m0/(1+sqrt(1+1.5*m0))` to make the bound strictly smaller than one. The sufficient radius is `R_lower=(b-(b^2+b^3/2)/m0)/a`. Uniform contraction on every compact subdisk gives a holomorphic fixed-point branch from the origin, hence convergence of its homogeneous series there. The tangent also exists there by invertibility of the linearized fixed-point map. This bound is a mathematical lower bound for the exact discrete problem under these assumptions. Floating-point evaluation is not interval arithmetic. It is not the true radius, nor a multivariable ball in the original trace space, nor a bound for an equilibrium whose multiplier changes with amplitude.

## Numerical radius diagnostics

Compute terms up to order 24 (configurable 8–48). The reference scale is half the analytic lower radius, preventing underflow in very remote traces. Norms and ratios are transformed back to the original amplitude parameter s; log norms remain useful if the original-scale norm underflows. Root indicators are `||G_n||^(-1/n)`. For Domb–Sykes diagnostics, regress the successive norm ratio against `1/n` in the last 4, 8 and 12 valid ratios, and report the reciprocal positive intercept. These are estimates only, not rigorous upper or lower bounds. We compare face norms, full exterior shell norms, tangent norms, and absolute projections along the first face coefficient. A finite sequence may obscure competing singularities, cancellations or pre-asymptotic effects. The tangent series scales the direction with the trace and has its own finite-order indicators.

Two finite shells, default 40 and 50 axial length units, share the matched linear far closure; the longer is used for partial-sum comparisons. They are not independent models of the radial continuum. Cut sensitivity is measured for each coefficient. The nonlinear reference solves the exterior field equation by Picard iteration directly, independently of the coefficient recurrence, and then the implicit directional tangent. The same linear inverse is used by both methods. We compare corrections alone, excluding the dominant linear term, to reduce cancellation. Complex amplitudes use ordinary complex arithmetic, not conjugation in the polynomial. Direct residuals and fixed-point defects are recorded. The numerical indicator combines the shell difference, fixed-point defects and `1e-13` times the longer-shell correction norm; a partial-sum error must exceed ten times that indicator to count as resolved. This is a conservative cancellation indicator, not a certified forward error bound.

Default real amplitudes are 0.25, 0.5, 1, 2, 4, 8, plus 0.5 and 0.9 of the analytic radius. Complex probes sample phases pi/2 and pi/4 at 0.8 of the bound, capped by the amplitude guard. Near-radius probes sample 0.5, 0.8, 0.95 and 1.05 of the field-face 8-point estimate on the positive real axis, plus phases pi/2 and pi at 0.8 of that estimate. These latter probes can lie outside the guaranteed disk; they are empirical, not a boundary search. The default guard limits s to 1e5 and physical trace maximum to 1.0; use `--max-scale` and `--max-physical-trace` to change it. Failed Picard iterations are recorded and are NOT evidence of a singularity, an upper bound on the radius, or absence of another nonlinear branch. The solver does not perform analytic continuation around singularities.

## Run on server

Run from the directory containing the parent output directories or pass absolute paths to their complete sendback ZIPs. Python 3.13 recommended; NumPy, SciPy, pandas, matplotlib required. Keep OPENBLAS_NUM_THREADS=1 to limit memory/CPU oversubscription. Default: 2 Q values x 8 geometries, full radial basis, order 24, two shell lengths. No new interior equilibrium or eigenvalue calculations in the default path. High-order shell arrays are temporary; only CSV/JSON/PNG/report and manifests are saved. The optional reconstruction may be expensive, especially on refined grids.

```bash
B=population_geometry_all_order_transparent_boundary_convergence_radius_v66_bundle
unzip -q "$B.zip"
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 \
bash "$B/scripts/run_on_server.sh" \
  --parent population_geometry_v58 --parent-v65 population_geometry_v65 \
  --out-dir population_geometry_v66 2>&1 | tee population_geometry_v66.log
bash "$B/scripts/make_sendback.sh" population_geometry_v66 population_geometry_v66.log
```

Optional: append `--q 216 --cases close90 close75 --replay-equilibrium --order 24` to a separate run with a fresh output directory and log. This uses v65's own quintic equilibrium algorithm and checks the resulting Ritz value against the parent. It does not impose a new all-order spectral result. The sendback helper uses a fixed bundle-derived filename: rename an existing sendback before running it for another output directory.

## Output interpretation

- `bounds.csv`: sufficient analytic disk for each trace and fixed multiplier; includes coefficient reference scale and both shell lengths.
- `coefficients.csv`: each order's face, tangent and shell norms, log norms, signed face projection, ratio/root indicators and two-shell sensitivity. The linear term is n=1.
- `radius_fits.csv`: finite-order Domb–Sykes diagnostics; window and observable identify independent fits of the same sequence.
- `direct_probes.csv`: explicit finite-shell solve status, phase, amplitude, residuals, numerical indicators and length differences. Failed probes have missing reference values.
- `partial_sums.csv`: truncation errors for successful paired probes, relative to the nonlinear correction and action alone. Missing rows mean no valid paired reference; no extrapolated values inserted.
- `parent_v65_coefficients.csv`: authenticated parent sequence from re-equilibrated quintic branch, scale 1, separate from the new traces.
- `replays.csv`: optional quintic equilibrium/Ritz comparison, only present with `--replay-equilibrium`.
- `convergence.png`: coefficient sequence, Domb–Sykes plot and unit-amplitude partial-sum errors.
- `run_report.json`, `scientific_summary.json`, `SCIENTIFIC_REPORT.md`, `csv_dictionary.json`, `output_sha256.txt`: machine-readable provenance, interpretation and hashes. All model units are the dimensionless inherited units; s and ratios are dimensionless. NaN/missing means undefined or unavailable, never zero.

## Classification and stopping criterion

`FINITE_RADIAL_DISCRETE_EXTERIOR_ANALYTIC_MAJORANT_AND_SERIES_DIAGNOSTIC_ONLY`.

Even if all terms converge to the finite-shell exterior map, this does not certify continuum translation neutrality, global nonlinear equilibrium, or a full dynamical spectrum. Exterior charge and metric remain separate issues from this fixed-trace audit. Do not equate the contraction bound with an actual singularity radius; do not infer an exact radius from norm extrapolations. The next step, only if justified, is nonlinear continuation in complex amplitude and examination of invertibility of the exterior tangent, or an all-order coupled equilibrium with explicit exterior charge and norm.
