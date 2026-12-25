# Population Geometry v72 — Discretization Jet Separation & Compensation Crossover Law Audit

## Purpose and scope
This audit follows authenticated v71 and v58 outputs. It separates axial mesh-dependent constraint geometry from the signed critical-pole crossover. It is a finite radial, finite matched-linear exterior diagnostic at fixed physical boundary trace and multiplier, not a certificate of a continuum bifurcation or a nonlinear response. The default experiment uses Q216 and Q1269, close90 and base, with h, h/2, h/4. The optional fourth h/8 grid is a genuinely held-out matrix/transport test, not a crossover replay. It can require more than a million unknowns; start with `--q 216 --cases base` and a separate output directory if memory is limited.

## Method
For each grid, replay the v71 fold and its fourth-order local field and dual Taylor jets (except h/8, which is independently continued). The eighteen deterministic physical profiles from v70 are unchanged. Whiten coefficients with the reference force Gram matrix using v71's threshold. The physical coefficient vector is W times the whitened vector; W is archived in whitener.csv. Convert the dual couplings from local z to t=z/a, where a is the fold square-root factor, so delta_target=t^2. The actual delta is obtained from the independently corrected state. Align the sign of the zeroth coupling row to the reference, and transform order j by sign^(j+1) to account for the reversed local coordinate. The signed_t convention uses these couplings; unit_rows normalizes each row separately. These are coordinate-dependent diagnostics, not invariant derivatives of a projector. Interpolate the first four rows at x=(h/h_ref)^2=1,1/4,1/16 to estimate E0,E2,E4. Exact reconstruction of three input matrices is algebraic, not evidence for the expansion. Compare sequential block spectra after projecting away prior normalized rows, at four relative SVD thresholds. Rank increments use the stacked SVD, not a threshold on the residual spectrum alone. h/8, when requested, validates constant, two-fine-grid linear and three-grid quadratic predictions; the latter's construction uses no h/8 information.

## Source transport
Construct reference, two-grid joint, two-grid Richardson, E0, E0+E2, E0+E2+E4 sources, maximizing the reference fourth dual coefficient in the reference physical-force metric. Row-normalized constraints use relative SVD tolerance 1e-9; an exhausted objective is omitted, not replaced with a different source. Also replay the authenticated v71 joint_opt_k4_tol1e-07 coefficients verbatim (archived_joint). All transported coefficients remain fixed across grids; report actual physical force norm separately. The three-grid designs are in-sample on h/4 and only independent on optional h/8. No claim of exact continuum compensation.

## Controlled signed crossover
On h/4 independently optimize a local quadruple-dark source, then add a source direction in the nullspace of coupling rows 1..4, chosen to change row 0. This local intervention is not a transported source. Choose four target minima (0.002,0.0005,0.000125,0.00003125) and both relative signs. With unscaled B4=C4*a^4/(g1*a), choose A=±3 B4 target^2; the actual per-force A and B4 are recomputed from the resulting coefficients. The approximation is A/t+B4*t^3; opposite signs predict a root at sqrt(abs(A/B4)), same signs a minimum at sqrt(abs(A/(3 B4))). Independently solve the bordered nonlinear field equation and generalized critical eigenmode at common signed t nodes, compare exact scalar pole with the two-term and five-term numerator models. The five-term model uses the measured gap rather than a truncated gap; it is a diagnostic attribution, not an independent prediction. Report per weighted force norm, using the true force norm for each source. No full inverse/regular response is solved here. Same-sign minima are sampled (not optimized continuously), fit only if interior and resolved; opposite-sign root estimates are log-linear interpolants between resolved opposite signs, not certified roots. The coupling resolution proxy is inherited from v71, not a certified error bound. An unresolved sampled minimum is retained as a flag but not used in the regression. Default scan has 35 unique distances and both sheets; actual counts depend on available sources.

## Execution
From the directory containing the parent outputs (directories or matching sendback ZIPs):

```bash
B=population_geometry_discretization_jet_separation_compensation_crossover_law_v72_bundle
unzip -q "$B.zip"
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --parent population_geometry_v58 --parent-v71 population_geometry_v71 --out-dir population_geometry_v72 2>&1 | tee population_geometry_v72.log
bash "$B/scripts/make_sendback.sh" population_geometry_v72 population_geometry_v72.log
```

Optional independent check: same invocation with `--holdout-h8 --q 216 --cases base --out-dir population_geometry_v72_h8`, using a different log and moving the default-named sendback aside before packaging. The program refuses nonempty output directories. `--self-test --synthetic-output PATH` runs four small six-channel grids and a known polynomial recovery check. No real-grid v72 computation was performed in local preflight. Preflight parent_schema.log verifies hashes, exact v71 source schema and all four real seeds. Synthetic CSVs are explicitly Q=0 and not real Q216/Q1269 measurements.

## Output interpretation
- folds.csv: per-grid fold, eigenmode, trace and jet diagnostics inherited from v71.
- whitener.csv: reference force metric transformation, physical coefficient index by whitened index.
- jet_entries.csv: E0/E2/E4 entries for each convention and dual order.
- jet_comparison.csv: coefficient norms, finite difference and projector comparisons; interpolation residual is algebraic.
- block_spectrum.csv: residual block singular values and cumulative stacked rank/condition.
- holdout.csv: only if h/8 requested; independent matrix prediction errors.
- source_coefficients.csv: exact fixed bank coefficients for transported and locally injected sources (not whitened coordinates).
- source_transport.csv: raw z-jet couplings and force norms at each grid; no local intervention here.
- crossover_design.csv: signed t coefficients, injection amplitudes and asymptotic predictions at h/4.
- crossover_response.csv: measured signed scalar pole, magnitude, numerical floor and models per force norm for both sheets.
- crossover_extrema.csv: sampled minima and bracketed roots; flags must be honored.
- crossover_fits.csv: branch-specific slopes of minimum delta versus |A/B4|, only resolved interior minima.
- crossover.png: resolved same-sign curves and archived v71 source; SCIENTIFIC_REPORT.md and run_report.json summarize the run. output_sha256.txt authenticates every output. The sendback includes code, metadata and log.

See csv_dictionary.json for per-column definitions, conventions, keys, and missing values. Numerical rank, tiny high-order coefficients, gauge alignment, finite shell, finite radial grid and finite source bank remain limitations. No interior recomputation, no radial refinement, no nonlinear finite-forcing response. No proof of a universal compensation law.
