# Population Geometry v70 — Higher-Order Dual Compensation & Common-Source Transport Audit

## Purpose and provenance
Follow v69's fixed-source compensation and distinguish a higher-order critical-dual nullspace from the effects of changing a random probe between shell discretizations. The authenticated v58 states and v66 radius estimates define exactly the same fixed-multiplier exterior as v67–v69. v67 fold positions are replay targets; v69 first gap derivatives are independent historical comparators. No new interior equilibrium or global nonlinear stability is asserted.

## Method
Use the regular coordinate z = phi0^T(y-y0) in the normalized exterior field y (v67 normalization). The sign of phi0 is chosen by the parent mode convention. Solve the bordered Taylor recurrence for (y(z),p(z)) through fourth order, with phi0^T y1=1 and phi0^T yj=0 for j>1. The nonlinear polynomial has quadratic and cubic coefficients C2=(1-1.5 rho0)*scale/w and C3=-0.5*(scale/w)^2. In each order n, the known nonlinear convolution is passed through K=H^-1; the same bordered operator [J,-l;phi0^T,0] solves for y_n and p_n. Eigenvector coefficients use fixed overlap phi0^T v=1, then are converted to unit Euclidean norm; the dual is H phi/(phi^T H phi). All jet coefficients are ordinary Taylor coefficients (derivatives divided by factorial). The gap coefficients refer to 1-eta. At a simple fold p=p0-O(z²); the predicted v69 oriented gap slope is g1 times the parent square-root factor. The fold is numerical, not exact. The small nonzero linear parameter and gap coefficients are retained as diagnostics.

The full-space nested nullspaces use normalized rows ell_0,...,ell_(k-1), with numerical rank tolerance 1e-9 relative to the largest singular value. These ranks are distinct from the rank restricted to the probe bank. For a fixed b with k cancelled Taylor coefficients, the leading signed pole coefficient is ell_k^T b/g1 and its expected order is z^(k-1), or delta^((k-1)/2) in magnitude, provided the first surviving coefficient is nonzero. A vanishing pole does not mean the regular response vanishes.

## Common forcing transport
Use 18 deterministic smooth physical bulk-force profiles: six Gaussian radial centers evenly spaced over the original radius grid, times three axial factors (xi/8)^j max(1-xi/8,0)^4, j=0,1,2. The axial coordinate xi is measured from the prescribed trace plane, not from a global origin. The radial grid is unchanged in the selected axial refinements. The physical forcing is packed with the parent's quadrature weight w; the preconditioned forcing b=K f is used in the response equation. The same coefficient vector defines the physical forcing on every grid of a group. Gains normalize each resulting b to Euclidean unit norm; the original norms are saved. No target-dependent re-projection of reference sources takes place.

Groups: each close case has two shell lengths; base and axial2 are grouped together (four grids when both selected). Reference sources are projected against the first domain only. Joint sources are projected against the stacked normalized bank-constraint rows from all domains in that group. The deterministic cosine anchor is shared, so the two constructions are comparable but are not generally identical sources. k=0 is the unprojected anchor, k=1..4 cancel successive jets. Numerical SVD rank and residuals are recorded. Joint success is constructed, not an emergent physical invariant; a reference-only failure is a transport leakage measurement. This is a relative-coordinate probe family and not a claim that the historical translation source is identical across domains.

## Validation and resolution
At signed coordinate z=+/-a sqrt(delta_target), use bordered Newton with independent residual and mode solve, then compare against successive Taylor truncations. Report actual delta=p_fold-p, not merely target delta. Deflate the critical direction to solve the regular complement, and at the smallest target distance check two sources independently with the full Jacobian. The resolution proxy is max(5e-12, 10*right mode residual, 10*abs(fold gap))*max(norm(dual),1). It is deliberately heuristic and conservative, not a certified error bound. Unresolved pole samples are excluded from fits; even resolved measured poles can be leakage dominated if the leading coefficient is unresolved. Inspect lower_order_leakage_prediction before attributing a slope to a high-order cancellation. A fit with fewer than three resolved points is missing. In the reference target domain the nominal exponent is a hypothesis, not a fitted constraint. Check conditioning and variation with fit window before scientific interpretation.

## Execution
Python 3.13 recommended; dependencies in requirements.txt. Run from the server directory containing parent outputs. The runner checks source hashes and always runs the synthetic test. Example:

```bash
B=population_geometry_higher_order_dual_compensation_common_source_transport_v70_bundle
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --parent population_geometry_v58 --parent-v66 population_geometry_v66 --parent-v67 population_geometry_v67 --parent-v68 population_geometry_v68 --parent-v69 population_geometry_v69 --out-dir population_geometry_v70 2>&1 | tee population_geometry_v70.log
bash "$B/scripts/make_sendback.sh" population_geometry_v70 population_geometry_v70.log
```

For a small first server replay use `--q 216 --cases close90 --deltas 0.01 0.001 0.0001 0.00001 0.000001 --out-dir population_geometry_v70_smoke`. Do not reuse a nonempty output directory. Default 32 geometries, 512 branch states, 4,608 source responses, 2,048 validation rows. Parent data remain on the server. Memory is larger than v69 because multiple domains and probe banks are retained together for a common projection; the base/axial2 group is the largest. No heavy real-grid scan was executed locally.

## Output interpretation
- `fold_jets.csv`: fold replay, parent comparison and coordinate conversion.
- `jet_coefficients.csv`: field/eigen/dual jet norms, equation residuals, numerical ranks and nullity.
- `source_coefficients.csv`: shared bank coefficients and construction conditioning, one set per group/source.
- `source_constraints.csv`: local coupling of the shared forcing to each jet, including leakage and leading coefficient.
- `transport_response.csv`: actual branch coordinate, pole/regular/full responses, Taylor predictions, resolution diagnostics and selected independent checks.
- `jet_validation.csv`: independent state versus Taylor predictions, separately for each truncation order.
- `scaling_fits.csv`: separate fits by grid, branch, and source, based only on resolved points; expected exponent is nominal.
- `higher_compensation.png`: median resolved pole gains across sampled geometries by source, not a substitute for individual fits.
- `run_report.json`, `SCIENTIFIC_REPORT.md`, `csv_dictionary.json`, `output_sha256.txt`: provenance, summary, field meanings, output integrity. The scripts and source manifest are retained in the lightweight sendback.

## Local preflight
The synthetic benchmark tests two shells with different lengths. The first is inherited from v69; the second fold is independently located by the same continuation procedure. It checks jets, common coefficient transport, and full-response reconstruction. The new actual 400-channel replay remains untested locally. The inherited parent manifests and their listed outputs were checked locally. See `preflight/` for exact numeric results.

## Schema hotfix (v70)
The v67 `folds.csv` stores the real normalized fold parameter as `p_real`, not `fold_p` (the latter belongs to v68/v69). The main driver now reads `p_real`, checks required parent columns, and cross-checks the real fold against v69. The mathematical audit is unchanged.
