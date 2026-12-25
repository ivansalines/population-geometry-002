# Population Geometry v80 — Source-Relative Attenuation & Orthogonal Spatial Transfer Kernel Audit

## Purpose and scientific question

v79 measured nonzero static regular odd orthogonal response beyond a common absolute plane. Changing the support of the same radial source family changed the gain there, but also changed the distance from the source edge. v80 separates excitation amplitude at the source edge from subsequent spatial attenuation, and samples the signed static transfer operator with compact axial sources. A universal attenuation shape is a hypothesis, not an assumption. Equal distance from a source edge does not imply the same local field environment or radial composition.

## Model and methods

Use authenticated v58 cropped equilibrium data, the frozen trace and multiplier, the v71 reference fold design, v74 source family, and v79 response tables. Recompute the folds and nonlinear sheet states with the inherited bordered solver at matched positive distance delta = p_fold - p. Reference axial spacing h/4; coarser h/2 at the largest requested delta only. Radial grid unchanged. Default: Q=216,1269, close90/base; delta=.036,.018,.009,.006 on reference; .036 on coarse. All calculations are static. The two sheets use the fold mode sign aligned with P.l; the vacuum radial basis has its largest magnitude component positive for each column.

The full weighted equation is (H-D)u=f. With J=I-H^{-1}D, b=H^{-1}f, eigenvalue gap g and critical projector Pi=phi ell^T, solve the regular problem (J+(1-g)Pi)u_reg=(I-Pi)b and remove any remaining Pi component. Reconstruct u_full=u_reg+phi(ell^T b)/g. Independently solve the full equation for the original and mixture sources. Odd response is (u_plus-u_minus)/2. The fold-orthogonal regular odd response subtracts the Euclidean projection onto the fold eigenvector (not the branch eigenvector). Both projection operations are global and nonlocal: only the full branch response necessarily obeys the homogeneous physical equation beyond source support. The projected profile is not a free propagating solution.

Extended sources reproduce the v79 envelopes and the archived 18 coefficients of the lambda direction without retuning. Their supports are original [0,8], narrow [0,4], shifted [2,10], broad [0,10]. At each source edge and each xi in [0,.25,.5,1,2,3,4,6,8,10], linearly interpolate the **signed modal vector**, not its norm; omit samples outside the mesh. The slice gain is its Euclidean norm divided by sqrt(h) and the actual weighted forcing norm. The sqrt(h) factor removes the axial quadrature scaling at a slice. Retain the raw gain, edge-normalized gain, tail norm, radial composition and signed direction cosine. Compare source profiles at equal xi using both scalar normalized gain and the signed radial vector. Fit descriptive effective negative log slopes over [.5,2], [2,4], [4,8] with >=3 points; do not identify these slopes with exact modal decay rates. Compare with vacuum fundamental discrete kappa only as a reference.

The sampled kernel uses compact raised-polynomial bumps max(1-((z-z0)/.5)^2,0)^2, centers 2,4,6,8, radial inputs 0 and 1, each normalized in the weighted physical forcing norm. The signed transfer coefficients are sampled at z=1,2,3,4,5,6,7,8,9,10,12,16,20, where available. Six output channels and the all-channel norm are retained. The kernel is a finite-width, finite-input probe, not the complete Green operator or an impulse limit. Independently solve f_mix=f_p2_c0-0.7*f_p6_c1 and compare all three odd vector responses with the linear combination; this tests linearity but does not reconstruct arbitrary sources from the sampled bank. Compare reference/coarse signed six-channel vectors at the largest delta; report norm differences and cosines. Cancellation ratios warn when subtraction or projection leaves a small residual relative to the underlying branch responses; they are not certified error bounds. Tiny coefficients and edge denominators can make relative discrepancies ill-conditioned.

## Execution

```
B=population_geometry_source_relative_attenuation_orthogonal_spatial_transfer_kernel_v80_bundle
unzip -q "$B.zip"
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --parent population_geometry_v58 --parent-v74 population_geometry_v74 --parent-v79 population_geometry_v79 --out-dir population_geometry_v80 2>&1 | tee population_geometry_v80.log
bash "$B/scripts/make_sendback.sh" population_geometry_v80 population_geometry_v80.log
```
Parent paths may also be authenticated sendback ZIPs if all files listed in their output manifest are present. v58 may need the full server outputs. Use a fresh output directory. The source manifest is checked before execution. Default real run: 8 grid configurations, 20 matched grid/distance combinations, 13 sources per combination (4 extended, 8 localized, 1 mixture), 520 branch checks, up to 2,400 attenuation rows and 37,440 signed kernel samples. No v77/v78 runtime directories required (v79 includes their authenticated genealogy). Actual row counts are in run_report.json. Heavy real runs are reserved for the server.

## Outputs and interpretation

- folds.csv: reconstructed folds and grids.
- source_catalog.csv: support, mode and normalization; off-support norm check.
- branch_checks.csv: equation residual, target matching, regular residual and selected independent full solves.
- attenuation.csv: raw and edge-normalized slice gains, tail gains and radial shape diagnostics.
- signed_kernel.csv: signed finite bump transfer samples; six output modes and all-mode gain.
- attenuation_fits.csv: descriptive slopes and vacuum reference, no extrapolated fits.
- shape_comparison.csv: equal-xi scalar and signed-vector comparison to original source.
- superposition.csv: independently solved mixture vs summed responses.
- parent_replay.csv: v79 common-plane far gain replay where the parent has an exact matching row.
- mesh_comparison.csv: source-relative raw and normalized gain differences at matched reference/coarse samples.
- kernel_mesh_comparison.csv: signed output vector and all-channel gain differences at matched samples.
- run_report.json, SCIENTIFIC_REPORT.md, csv_dictionary.json, output_sha256.txt: scope, summaries, schema and integrity. NaN means unavailable/undefined, not zero. See dictionary for exact keys and conventions.

`python scripts/export_v80_kernel_board.py population_geometry_v80 board.html` generates an offline Plotly board from outputs; it shows the first two signed output modes while the CSV retains six. Lines connect sampled positions, and heatmap colors represent signed coefficients with a shared symmetric scale within each selection.

## Preflight and limits

The six-channel synthetic model uses the v79 reference length 12 and h=.1/.2; it tests three reference deltas and one coarse delta, with a shorter available observation range than the real run. `preflight/synthetic` contains actual test outputs. The self-test asserts residual, replay and superposition checks. No real continuation has been performed locally. At xi=2, synthetic regular orthogonal odd normalized gains differ across sources; two profiles reach the last node there, so finite-domain effects cannot be excluded. No temporal dynamics, propagation velocity, physical energy, flux, radial refinement or continuum certification is claimed. A common normalized profile, if found, is conditional on the tested source/state/metric; differing modal composition can prevent collapse even in a linear static operator.
