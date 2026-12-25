# Population Geometry v57 — Boundary-Induced Symmetry Breaking & Translational Neutrality Recovery Audit

## Scientific purpose and lineage

V56 found a robust slow-mode handover in W4 Q1269 but a very large fraction of the action of the tangent operator on the axial derivative was localized in the extreme axial cells. V57 asks whether that defect arises from finite axial extent, the axial boundary closure, the derivative stencil, or the nonlinear discrete chain rule. It also checks whether the two intrinsic shape modes remain identifiable when the domain or axial spacing changes. The model is the original constrained **numerical relaxation** of an axisymmetric real amplitude, not physical-time soliton dynamics.

The input is the even extended h=0.05 terminal field at t=80 from the authenticated v56 output; the two reference shape eigenvectors and eigenvalues come from the authenticated v55 output. Both complete compact sendbacks are included in `inputs/`, and the two manifests for each Q are checked against the embedded known SHA-256 digests before loading. Earlier scripts are retained for executable lineage; v57 uses the v54 manifest function and implements its own parity-reduced finite-volume operator. The original source solver is also retained. No historical 291,292-step replay is necessary.

## Model and geometry

The charge is Q=2π sum(R rho² dR dZ) and the norm is the charge-normalized weighted L2 norm. The potential is U=rho²/2−rho³/3+rho⁴/8, winding n=4. The radial conservative flux and zero-flux radial boundaries are unchanged (except optional radial2 resolution). The historical equal-weight grid nodes are regarded as centers of flux cells; their effective axial boundary faces are at ±20.0501253133, not at ±20 (the last node centers). Refinement splits these cells while preserving their boundary faces, and extension adds a whole number of original cells at both ends. This makes spacing and domain independently controllable. Dirichlet counterfactual uses a zero-value face, i.e. odd ghost reflection at the outer boundary; original Neumann uses even ghost reflection. The central symmetry face is even for equilibria and shape modes and odd for translation modes. The parity-reduced charge uses twice the original half-domain weight.

| Case | Radial × full axial count | Axial face | Axial spacing | Axial outer boundary |
|---|---:|---:|---:|---|
| base | 400×400 | 20.0501253 | 0.1002506 | Neumann |
| extend10 | 400×600 | 30.0751880 | 0.1002506 | Neumann |
| extend20 | 400×800 | 40.1002506 | 0.1002506 | Neumann |
| axial2 | 400×800 | 20.0501253 | 0.0501253 | Neumann |
| extend10_axial2 | 400×1200 | 30.0751880 | 0.0501253 | Neumann |
| dirichlet | 400×400 | 20.0501253 | 0.1002506 | Dirichlet |
| extend10_dirichlet | 400×600 | 30.0751880 | 0.1002506 | Dirichlet |
| radial2 (optional) | 800×400 | 20.0501253 | 0.1002506 | Neumann |

## Methods and interpretation

1. Transfer the even field via axial cubic interpolation and exponential continuation only as an initial guess. For the unchanged grid use the original longdouble values. In the optional radial refinement, interpolate radially as well. Normalize the field to target Q. Never compare spectra of merely interpolated fields as equilibria. Solve the stationary equation on the even half-grid with a constrained Newton Schur step, charge retraction and force-norm backtracking. The default force target is 2e-12; failure states are explicit and prohibit the spectral/probe stage for that case. The positivity floor is 1e-18 rather than the historical 1e-15, to permit smaller extended tails; floor fraction and minimum amplitude are recorded. The charge-normalized conservative discrete energy is computed from the actual stencil, and is not the historical centered-gradient energy diagnostic.
2. Define D as either the centered derivative with second-order one-sided endpoints or a centered derivative with ghost closure. For an even field d=D rho is odd and tangent to the charge sphere. With F=L rho+(lambda−m²−n²/R²)rho+g rho²−h rho³, lambda fixed in the spatial derivative, the exact discrete identity is

   J d = D F + [L_z,D]rho + g(2 rho D rho−D(rho²))−h(3 rho² D rho−D(rho³)).

   All terms are divided by ||D rho||_Q in the CSV. Radial terms commute with D. The chain-rule term may also have boundary contributions, so inspect `axial_profile.csv` and `interior_J_norm`; the commutator and chain norms are NOT additive scalars. The residual of this vector identity is the numerical consistency check. Compare equal *physical* edge width (not equal cell counts) across refinements using `edge_width`. One-sided and ghost derivative choices are alternative diagnostics, not two different physical boundary conditions.
3. Solve local Ritz windows of the odd operator near 0.02 and the even charge-tangent operator near each reference eigenvalue plus 0.013. The odd sector has no radial normal mode by parity. The even projector removes the charge normal mode. Select the odd mode by maximum squared overlap with the normalized axial derivative. Independently evaluate its Rayleigh quotient and residual via longdouble fluxes. For a self-adjoint discrete operator, |Rayleigh| greater than its residual excludes zero from the corresponding residual inclusion interval; this is not a global eigenvalue labeling or continuum sign certificate. When the residual exceeds |Rayleigh|, withhold the sign. Select and sign-align the even pair by one-to-one maximum overlap with the transferred v55 basis; the overlap is measured on the new weighted tangent space. Mode matching is conditional on the reference shape remaining identifiable. The local windows do not certify global spectral stability or a translation family.
4. Check whether the spectral gap and conditional handover time remain coherent. The controlled probe is a **new** two-mode perturbation of each equilibrated field, not a continuation of the tiny v56 force. Construct delta rho from target force coefficients a_i/lambda_i, normalize charge, and measure the actual force amplitudes after retraction. The target ratio |a2/a1| is 0.3746857751 for Q1269 (the v56 t=32 measured reference) and a controlled 0.1 for Q216 (chosen for comparison, not its historical amplitude ratio). Default amplitudes 1e-5 and 1e-6, steps 0.2 and 0.1, duration 48; default probe cases base and extend10_axial2. The linearly implicit step uses frozen A at the new equilibrium and the current charge tangent projection. Predictions use a_i(t)=a_i(0)(1-h lambda_i)^(-t/h), anchored to measured initial amplitudes. An upward crossing is reported only when adjacent recorded samples both have pair coverage >0.98; a blank means no qualifying observed crossing. No claim is made for infinite-time exhaustion. Compare both amplitudes and both steps; a low modal overlap or insufficient stationarity withholds the probe. Fields/fluxes use longdouble, sparse solve and eigensolver use float64. This is mixed precision, not an arbitrary-precision eigenvalue computation.

## Running

Use Python 3.13 or a compatible environment with NumPy longdouble wider than float64, SciPy, pandas, matplotlib, and enough RAM for sparse factorization. The largest default parity-reduced grid has 240,000 unknowns (400×600); the full grid is twice that size. The full sweep is intentionally delegated to the server. `run_on_server.sh` checks every source manifest entry before starting and defaults BLAS/OpenMP threads to one.

```bash
B=population_geometry_boundary_induced_symmetry_breaking_translational_neutrality_recovery_v57_bundle
unzip -q "$B.zip"
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --out-dir population_geometry_v57 2>&1 | tee population_geometry_v57.log
```

Useful explicit options: `--self-test`, `--q 1269`, `--q 216`, `--cases base extend10 axial2`, `--cases radial2`, `--diagnostics-only` (still equilibrates and computes derivative decomposition; no eigensolve or probe), `--probe-cases` with no following names to disable controlled nonlinear probes, `--probe-cases base extend10 extend10_axial2` to include additional cases. Use a fresh out-dir for each invocation to avoid mixing outputs. `--tol`, `--max-newton`, `--probe-dt`, `--probe-amp`, `--probe-T` are explicit numerical controls. A failed sparse factorization or invariant assertion aborts; per-case comparison is written as cases complete.

```bash
zip -qr "${B%_bundle}_sendback.zip" population_geometry_v57 population_geometry_v57.log "$B" -x "$B/inputs/*" "$B/scripts/__pycache__/*"
```

## Output catalog

- `case_comparison.csv`: one row per Q and case, contains stationarity, geometry, decomposition, Ritz and matched-mode indicators. Missing Ritz/probe columns mean not evaluated, never zero.
- `W4_Q*/<case>/relaxation.csv`: constrained stationary solve, transfer residual, accepted damping, charge, conservative energy and floor fraction.
- `translation_defect.csv`: derivative-wise residual identity and localization at four edge widths. Compare absolute norms as well as fractions.
- `axial_profile.csv`: spatial slice contributions to squared action, commutator, chain and derivative-of-force norms. Sum over z to recover squared norms.
- `ritz_spectrum.csv`: local candidate eigenvalues, shift, residual and charge-normal overlap. The chosen values are in `case_comparison.csv` and per-case `run_report.json`.
- `equilibrated_field.npz`: even half-field (longdouble), radial coordinate and positive axial coordinates. Reconstruct full field by concatenating its reversed axial half with itself.
- `matched_modes.npz`: selected odd and matched even vectors in Euclidean weighted half-grid coordinates, pair eigenvalues and weight. Divide by weight to reconstruct field vectors; use odd/even reflection respectively.
- `controlled_probe_history.csv`, `controlled_probe_summary.csv`: signed amplitudes, predictions, pair coverage, force/path and qualifying crossing. Only present for selected and valid cases.
- `boundary_discrimination.png`: summary plot, generated by the v57 script.
- `run_report.json`, `scientific_summary.json`, `SCIENTIFIC_REPORT.md`, `csv_dictionary.json`, `output_sha256.txt`: structured run record, limitations, data dictionary and output manifest. `SOURCE_SHA256.txt` authenticates the bundle inputs and scripts.

## Actual local preflight (not the full server sweep)

The preflight directories contain outputs of the executed code: Q1269 base, extend10, axial2 with full local Ritz windows, plus a short controlled base probe (h=0.1, T=0.4, amplitude 1e-5); Q216 base and Dirichlet stationary/decomposition controls without spectra. The Q1269 three stationarity residuals were 7.68e-16, 3.81e-17 and 5.91e-17. The one-sided derivative commutator norms were 3.85726e-4, 1.38183e-6 and 5.44410e-4; chain norms 1.20191e-4, 1.20191e-4 and 3.00503e-5. Selected near-neutral Ritz values were +2.64217e-8, +3.52673e-13, +2.64034e-8, respectively. In extend10, the independent extended Rayleigh residual 4.46846e-13 exceeds the extended quotient 3.39379e-13, so its sign is unresolved. The matched even eigenvalues are near (-0.23984,-0.20881); the conditional continuous crossing relative to the controlled probe start is 31.6418, 31.6615, 31.6587, respectively. This is a prediction, not a measured crossing in v57. Full 48-unit probes and the remainder of the geometry matrix have not been executed locally. The Q216 Dirichlet test reached the force target, but does not establish a spectral result.

Classification: `FINITE_DOMAIN_DISCRETE_SYMMETRY_AND_CONTROLLED_MODAL_PROBE_DIAGNOSTIC_ONLY`. No continuum neutrality, physical-time dynamics, infinite-time exhaustion, or global stability claim.
