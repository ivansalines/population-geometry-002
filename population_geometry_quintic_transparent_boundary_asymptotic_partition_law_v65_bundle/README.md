# Population Geometry v65 — Quintic Transparent Boundary & Asymptotic Partition Law Audit

## Scientific purpose

Continue the authenticated v58–v64 finite-domain static odd-mode investigation at winding 4, Q=216 and Q=1269. Test (not assume) whether the fifth-degree boundary correction cancels the sixth-degree spectral residual, leaving a seventh-degree residual, and whether the tangent/field partition approaches 5:1. The v64 measured ratios near four motivate these tests but are not evidence for five. Also inspect the homogeneous coefficient series through degree 8, without claiming a convergence radius from a finite sequence.

## Model and implementation

Weighted radial trace x is at the last interior cell. T is the self-adjoint modal decay map, with t_j=exp(-2 asinh(dz sqrt(mu_j-lambda)/2)). The exterior tridiagonal operator H has diagonal t_j+1/t_j and off-diagonal -1, with homogeneous inner perturbation boundary and matched linear far closure. Let u1=T^m x. For positive indices, recursively solve

    H u_n = dz^2 [ sum_(i+j=n) u_i u_j / w
                  - (1/2) sum_(i+j+k=n) u_i u_j u_k / w^2 ].

Products are in physical weighted radial coordinates, w is the inherited radial/axial metric square root. The degree-n ghost term G_n is u_n at exterior cell 1. In particular the fifth-degree forcing contains 2u1u4+2u2u3 and -1.5(u1^2 u3+u1 u2^2). The derivative recurrence differentiates each product (ordered sums give factors 2 and 3), and its dense degree-5 Jacobian is computed in input-direction chunks of 24. Every radial direction is retained; no deliberate low-rank truncation. Symmetry is checked before symmetrization. For degrees 2–4, the authenticated v64 formulas remain in the equilibrium map; the general recurrence is cross-checked against them. The diagnostic series uses the same finite-shell recurrence for every degree. The far closure neglects nonlinear terms beyond the shell, so cutoff sensitivity is measured. The independent exterior nonlinear solve and its differentiated recurrence are inherited from v62 and are not the perturbation expansion.

The implemented field map is Tx+G2+G3+G4+G5. The tangent uses its analytic derivative, and energy correction uses the degree-5 homogeneous potential normalization. The default shell cutoff is 1e-9; value/action sensitivity is compared with 100 times tighter cutoff. Scale field and direction together in shell tests: the expected remainder for both is order six. Shell regressions use a heuristic cancellation indicator (error >1e-12 times the full nonlinear correction norm); it is not a rigorous error bound. Review the unfiltered CSV and shell-length sensitivity before interpreting slopes.

## Intervention and asymptotic partition

Five branches: quartic_actual (v64 replay where available); tangent_only (add G5 derivative without re-equilibrating); field_only (quintic equilibrium but omit G5 derivative in the odd operator); quintic_actual (both field and tangent corrected, self-consistent matching multiplier); quintic_charge (also include independently computed exterior charge in iterative equilibrium constraint). The two isolated branches are intentional counterfactuals, not fully consistent dynamical systems. Cross-Green separates the changes in linear through quintic derivatives, bulk potential and multiplier, checking residual/overlap bounds. The odd spectrum uses the internal weighted metric and static constraint, not a global kinetic or time-dependent spectrum.

At fixed matching multiplier, the direct shift is <d,DG5(y)d>/dz². For d=a y+d_perp, split it into 5a<d,G5(y)>/dz² and <d,DG5(y)d_perp>/dz². The even constrained response solves J_even dr+dl rho+F5=0, <rho,dr>=0; F5 is supported on the boundary. Its field shift includes multiplier, bulk potential and the change of lower-degree tangent terms (2–4), computed by centered differences of analytic directional actions. The inherited discrete adjoint identity uses a normalized second-axial-difference proxy p:

    field shift = <p,F5> + dl(1+<p,rho>)
                + <J_even p+(2-3rho)x^2,dr> - <p,R>
                + lower-order tangent variation,

where R is the linear solve residual and x here is the normalized odd mode. Compare direct/field and direct/adjoint-boundary ratios with finite interventions. Euler's identity gives a factor five only for the parallel direction; the other terms are measured, not suppressed or assumed negligible. Fixed-map and fully rematched finite interventions need not coincide. No general n:1 theorem is claimed. Grid defects are masked centered difference proxies, not actual lattice-pinning eigenvalues.

## Scan and numerical discipline

Q=216,1269; close90, close75, close60, close50, close40, close25, base, axial2. New close90/60/40 geometries crop the v58 base half-grid by the specified number of cells before re-equilibration. Close90 is an exploratory nearer boundary, not guaranteed to be in the asymptotic regime. Default 80 spectral configurations, 128 explicit shell tests, 16 homogeneous partition rows, 64 grid proxy rows and 768 coefficient series rows. Optional charge exclusion reduces the spectral count. The sequence reports orders 1–8 for each of two actual branches at three amplitudes; decreasing norms at these orders do not establish convergence of the infinite series. Regression uses only eigenvalues >10 times the Ritz residual in magnitude and shifts >10 times the sum of residuals; exclude axial2 from distance fits. These are resolution indicators, not absolute field or continuum accuracy certificates. Keep unresolved signs and values as diagnostics. Radial discretization unchanged. New cases may be too close for the asymptotic approximation or the nonlinear solver; fail explicitly if matching or Newton fails.

## Execution

Use a fresh output directory and keep all parent outputs on the server. All parent manifests (v58–v64) are authenticated. The default scan is computationally heavy: quartic dense block solve is inherited, quintic derivative is chunked to bound temporary memory, but multiple sparse LU solves and many radial matrix multiplications are required. Run a subset first if desired; per-case memory does not decrease with fewer cases. --self-test checks synthetic algebra; --skip-charge disables the exterior charge branch; --save-checkpoints optionally retains fields on server. A failed scan leaves partial CSVs, not a complete manifest. Do not mix subset outputs with a full run.

```bash
B=population_geometry_quintic_transparent_boundary_asymptotic_partition_law_v65_bundle
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" \
  --parent population_geometry_v58 --parent-v59 population_geometry_v59 \
  --parent-v60 population_geometry_v60 --parent-v61 population_geometry_v61 \
  --parent-v62 population_geometry_v62 --parent-v63 population_geometry_v63 \
  --parent-v64 population_geometry_v64 --out-dir population_geometry_v65 \
  2>&1 | tee population_geometry_v65.log
bash "$B/scripts/make_sendback.sh" population_geometry_v65 population_geometry_v65.log
```

Subset example: add `--q 216 --cases close75 --out-dir population_geometry_v65_trial` instead of the full output argument. Parent paths also accept complete ZIP archives when the parent readers support them. Sendback includes all code, reports and CSVs, no default NPZ; optional checkpoint hashes are retained in omitted_server_arrays.txt. A sendback with omitted arrays is not an autonomous future parent: preserve server originals.

## Output interpretation

- boundary_scan.csv: signed Ritz, resolution and replay, matching, charge, cross-Green terms. `force_equilibrium` describes underlying solved field, not deliberately inconsistent tangent branch.
- relaxation.csv: constrained Newton histories, not physical time.
- explicit_shell.csv and shell_scaling.csv: independent exterior errors, shell lengths and charge, descriptive log slopes above the heuristic cancellation indicator.
- homogeneous_partition.csv: parallel Euler term and remainder, direct and fixed-map response, adjoint identity and defect terms; ratios descriptive even if finite interventions unresolved.
- intervention_ratios.csv: resolved finite ratio, nonadditivity, sextic/septic coefficients, charge shifts, differences from infinitesimal predictions.
- coefficient_series.csv: weighted ghost and shell norms through order 8 and successive ratios, including directional actions. Inspect scale and geometry dependence; no radius inferred.
- residual_scaling.csv and adjacent_scaling.csv: resolved global and local exponents; no imposed slope.
- grid_defect.csv: masked translation-proxy diagnostics, not spectral attribution.
- boundary_intervention.png: resolved Ritz magnitudes and finite ratios; unresolved plotted at threshold. run_report.json, scientific_summary.json, SCIENTIFIC_REPORT.md, csv_dictionary.json, output_sha256.txt: provenance, results, definitions, hashes.

## Local preflight

The synthetic tests passed: analytic degree-5 derivative, Euler homogeneity, agreement with degrees 2–4, sixth-order shell remainder and sparse/flux parity; independent adjoint algebra tested on a non-equilibrium field. Full 400-channel trace-only checks on authenticated v58 seeds cropped by 90 cells passed (see preflight). No new full-grid equilibrium or eigenvalue calculation was executed locally, so neither 5:1 nor seventh-order spectral scaling is yet measured. The generic degree-5 dense derivative has been tested on the small synthetic grid, not the entire 400-channel Jacobian. Classification: FINITE_DOMAIN_QUINTIC_STABLE_TAIL_AND_ASYMPTOTIC_PARTITION_DIAGNOSTIC_ONLY.
