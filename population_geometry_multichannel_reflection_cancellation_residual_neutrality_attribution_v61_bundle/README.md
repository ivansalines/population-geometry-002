# Population Geometry v61 — Multichannel Reflection Cancellation & Residual Neutrality Attribution Audit

## Purpose and scientific question
V60 matched the fundamental vacuum tail but used a scalar ghost coefficient at every radial node. Higher radial channels still reflected, and the odd near-translational Ritz value did not vanish. V61 makes the face map channel selective and tests whether removing higher reflections changes the odd Ritz value, whether the frozen and re-equilibrated contributions remain approximately equal, and whether the remaining resolved residual scales cubically or differently. This is a finite-grid numerical counterfactual, not a proof of continuum neutrality or intrinsic physical dynamics.

## Discrete model and protocol
Use the V57 positive axial half-grid, its conservative radial flux operator, the charge normalization and the V60 potential and Newton/odd-defect-correction routines. Let U diagonalize the weighted radial vacuum mass operator (negative radial Laplacian plus 1+16/R²), with eigenvalues mu_j. For axial step h and multiplier Lambda, kappa_j = 2 asinh(h sqrt(mu_j-Lambda)/2)/h. With t_j=exp(-h kappa_j), a requested reflection r_j gives ghost coefficient g_j=(t_j+r_j)/(1+t_j r_j). The boundary map in weighted radial coordinates is U diag(g_j) U^T. It enters the outermost axial cell as (G-I)/h² relative to Neumann. The field is represented in extended precision; radial eigendecomposition and sparse linear solves use float64. The boundary operator is symmetric in the charge-weighted inner product. The frozen operator holds rho and Lambda fixed while replacing the face map; the equilibrated operator uses a normalized stationary field on that same map. Both use the same odd Ritz branch seeded from V58. This local branch is not a global eigenvalue search.

The reference kappa_0 is inherited from V58 (to replay V60 exactly); higher kappa_j use the V58 multiplier. For *_actual, iterate the map and stationary multiplier until max ghost change <2e-15, then freeze the resulting map when computing both spectra. An odd perturbation about an even field does not change the multiplier to first order. The map is a linear vacuum approximation and is not an exact nonlinear exterior boundary, even when all reference reflections vanish. Actual reflection uses the new multiplier and the discrete dispersion relation. No time evolution or radial-grid limit is inferred.

### Branches (zero-based channels)
- scalar: only channel 0 matched, scalar ghost t_0 for all other channels; reproduces V60 r=0.
- single1, single2, single3: match just the named higher channel in addition to channel 0.
- cum2, cum3, cum4, cum8: match the first 2, 3, 4, or 8 channels inclusive of channel 0.
- all: all 400 discrete channels matched at reference multiplier.
- all_plus0, all_minus0, all_plus1, all_minus1: start from all matched and inject +/-0.1 reflection in the named channel.
- scalar_actual, all_actual: self-consistent matching at the new stationary multiplier.

Default: 2 Q values x 4 geometries (base, add50_N, extend10, axial2) x 15 branches = 120 configurations, always seeded from authenticated V58 state, not continuation in branch order. The face correction is dense only in the radial block at the outermost axial cell; full matching increases sparse LU cost and memory. Use --q, --cases, --branches to run reduced independent subsets in fresh output directories. Default does not write field arrays; --save-checkpoints retains scalar/all/all_actual on the server. No arrays are included in the bundle or analysis sendback.

## Attribution and uncertainty
The sequential frozen shift is ef-e0, the response is e-ef. Cross-Green independently gives e-e0 = sum_j b_j + (Lambda-Lambda0) + potential term plus eigenpair residual; b_j=(g_j-g0_j)<u_j,w*x0_face><u_j,w*x_face>/(h² overlap). The two decompositions are not interchangeable. Signs refer to the relaxation generator (positive = growth). Branch contrasts measure nonadditivity relative to scalar, not a unique causal decomposition of the nonlinear equilibrium. Reject signs or differences at or below ten times the relevant Ritz residual sum; this is a heuristic resolution threshold, not an enclosure of equilibrium or continuum error. For scaling, only resolved observations on the same axial resolution enter the fit; two points give only a pairwise slope. No fit across sign reversals should be interpreted as a single signed asymptotic law. Compare scalar->single1 shift to 2*kappa1/kappa0 and all/all_actual residual to 3; do not assume either law. Near-zero direct/response ratios are missing rather than extrapolated. The positivity floor and finite radial grid are inherited from V57. Higher-channel tail amplitudes use linear fits in distance 1–5 from the face and are diagnostics, not exact asymptotic coefficients.

## Run (from server directory containing parent outputs)
```bash
B=population_geometry_multichannel_reflection_cancellation_residual_neutrality_attribution_v61_bundle
unzip -q "$B.zip"
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --parent population_geometry_v58 --parent-v59 population_geometry_v59 --parent-v60 population_geometry_v60 --out-dir population_geometry_v61 2>&1 | tee population_geometry_v61.log
bash "$B/scripts/make_sendback.sh" population_geometry_v61 population_geometry_v61.log
```
Parents can also be their original sendback ZIPs (V58 must be full, with all 213 authenticated outputs). Parent manifest hashes are pinned by the scripts: V58 via V59, V59 via V60, V60 via V61. Scripts include the original imported genealogy v53–v60. Heavy full scan is not run in local preflight. Use an x86 longdouble platform with more mantissa bits than float64. The shell checks the source manifest before execution. Fresh output folder required; failed partial outputs should not be interpreted as complete.

## Outputs
- channel_scan.csv: stationary and frozen spectra, residual tests, shifts, cross-Green terms, actual/reference reflection maxima, charge and force.
- radial_channels.csv: all discrete channels per branch; ghost and reflection, kappa, exact direct cross contribution; tail fits only for first eight (missing otherwise).
- relaxation.csv: constrained Newton iterations; matching_iteration distinguishes outer map iteration.
- branch_contrasts.csv: finite branch contrasts (interaction, cumulative steps, symmetric +/- probes and self-consistency); residual indicator applies to equilibrated eigenvalue contrast only.
- residual_scaling.csv: resolved signed-magnitude fits versus fundamental tail amplitude; same original axial resolution only, includes predicted higher-channel exponent for comparison.
- channel_cancellation.png, SCIENTIFIC_REPORT.md, run_report.json, scientific_summary.json, csv_dictionary.json, output_sha256.txt.
- Optional checkpoints/*.npz: full state and boundary map, kept on server. make_sendback.sh hashes outputs, omits NPZ/ZIP arrays, lists them in omitted_server_arrays.txt, and includes the code and docs.

## Local preflight
preflight contains the actual light full-grid runs of selected branches on Q216/Q1269 at base and add50_N, including self-consistent base controls. The early runs preceded the addition of the self-consistent branches and the final scaling CSV. Their original logs and selected CSVs are archived, not represented as a complete V61 scan. See PREFLIGHT.md for numbers and limitations. The final script's self-test checks ghost/reflection inversion, weighted sparse-vs-flux stencil, self-adjointness, individual channel action and cross-Green. Full default 120-branch scan is pending server execution.
