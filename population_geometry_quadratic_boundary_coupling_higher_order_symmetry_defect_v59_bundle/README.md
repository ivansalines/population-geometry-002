# Population Geometry v59 — Quadratic Boundary Coupling & Higher-Order Symmetry Defect Audit

## Scope and reproducibility
This audit reuses the authenticated v58 stationary fields and polished odd translation eigenvectors. It does not solve new equilibria or compute new Ritz eigenpairs. The parent is external by design: retain `population_geometry_v58/` (including all NPZs) or the full v58 sendback ZIP on the server. The SHA-256 of its 213-entry output manifest is `cdd18e37820875d2cfb7751773f071bdc7fb53b6e0afe4b05dd26f941f4fb445`. Every listed output is checked, not just the input fields. `PARENT_V58_OUTPUT_SHA256.txt` preserves the parent manifest. The v59 source independently reconstructs the v57/v58 weighted conservative half-grid stencil, with original radial boundary, odd central face, and N/D outer axial face. It checks all paired Rayleigh quotients against v58. The parent remains essential for executable reproduction; no arrays or nested ZIPs are copied into v59.

## Run (from the directory containing the extracted bundle and parent)
```bash
B=population_geometry_quadratic_boundary_coupling_higher_order_symmetry_defect_v59_bundle
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --parent population_geometry_v58 --out-dir population_geometry_v59 2>&1 | tee population_geometry_v59.log
bash "$B/scripts/make_sendback.sh" population_geometry_v59 population_geometry_v59.log
```
Alternatively pass `--parent population_geometry_boundary_tail_scaling_intrinsic_spectral_subspace_persistence_v58_sendback.zip`. The parent directory must be the unmodified v58 output directory, not the bundle directory. The run refuses a nonempty output directory. NumPy `longdouble` must have more mantissa bits than float64 (Linux x86 extended precision recommended). No arbitrary precision. No new large arrays are emitted. The sendback contains the complete v59 outputs, actual scripts, source documentation and original source manifest; the heavy v58 parent is referenced, not duplicated. The preflight is shipped in the bundle, but excluded from the sendback. Python dependencies are listed in requirements.txt.

## Mathematical construction
The real field r is stored on the positive axial half-grid; even reflection gives the equilibrium, odd reflection gives the translation candidate. The metric is 4*pi*R*dR*dz/Q on that half-grid. The stationary multiplier is Lambda = -<r,Lap(r)-V0*r+r²-r³/2>/<r,r>, with V0=1+16/R². The odd tangent operator is J=Lap_odd+Lambda-V0+2r-1.5r². Odd vectors are automatically charge-tangent. All fields are fixed to v58; normalize each x_N,x_D and align their signs so O=<x_D,x_N>>0.

Let S=(e_N-e_D)/2 and M=(e_N+e_D)/2, with e the recomputed Rayleigh quotient. For this self-adjoint flux discretization the cross-Green identity is

S = B + U + P + residual,
B = sum_R(w_R,last*x_N,last*x_D,last)/(dz²*O),
U = (Lambda_N-Lambda_D)/2,
P = <x_D,(r_N-r_D)[2-1.5(r_N+r_D)]x_N>/(2O).

The axial face changes the final diagonal of J by +2/dz² from D to N. This is the exact discrete boundary term. The response U+P comes from separately re-equilibrated backgrounds, not a frozen-field experiment. The absolute cross-identity error is bounded by the sum of approximate eigenvector residual norms divided by 2O (up to arithmetic). The midpoint identity M=<u,J0u>+<v,J0v>+2<u,dJv>, with u=(xN+xD)/2, v=(xN-xD)/2, J0=(JN+JD)/2, dJ=(JN-JD)/2, is also recorded; it involves severe cancellation and does not by itself identify a cubic mechanism.

Use A²=(A_N²+A_D²)/2 for the incoming ground-channel tail amplitudes from v58. The default window is 1–5 distance units from the face, fixed discrete vacuum exponent. K=S/A². The boundary contribution is further decomposed in the complete weighted radial vacuum eigenbasis. The ground term is compared with the independent approximate derivative predictor B/A²≈2[sinh(kappa*h)/h]^3/G, G=||central axial derivative of (rN+rD)/2||². This follows from the reflected odd eigenmode's vacuum tail B_mode≈[sinh(kappa*h)/h]A/sqrt(G); the face product supplies the remaining factor 2*sinh(kappa*h)/h. Doubling this predictor to approximate K is an empirical test of equipartition, not an analytical derivation of the response. Higher-channel decay of the normalized flux is compared with 2(kappa_1-kappa_0), not assumed cubic.

## Common shift and amplitude convention
Unequal A_N and A_D can generate a cubic-looking M even if the two individual eigenvalues obey opposite pure quadratic laws. Let delta=(A_N²-A_D²)/(A_N²+A_D²). The exact amplitude-matched diagnostic is M_match=A²(e_N/A_N²+e_D/A_D²)/2=(M-S*delta)/(1-delta²). The mismatch term is S*delta. Compare raw M, M_match and mismatch separately, using all three v58 tail windows with fixed/free exponent. Fit log magnitudes on points exceeding 10 times the relevant average eigenvector residual, with at least three points; report sign consistency, leave-one-out slopes and a sensitivity run dropping the nearest boundary. Fixed powers are 2 for S and 3 for M diagnostics. This is a conservative signal gate conditional on branch tracking, not a global eigenvalue/uncertainty certificate. The mismatch gate does not include uncertainty of tail fits; compare windows rather than interpreting residuals as total uncertainty. Q1269's common shift is resolved only on the first three paired distances. Do not fit unresolved values or interpret their sign.

## Outputs
- `green_pairs.csv`: 12 paired N/D backgrounds, independent Rayleigh and residual checks, exact Green attribution and midpoint identity, normalized coefficients and derivative predictor.
- `tail_window_common.csv`: 72 paired-window amplitude diagnostics, common shifts and reliability flags.
- `power_fits.csv`: slopes, fixed-power coefficients, sensitivity and residual gates by Q/window/observable.
- `radial_flux_channels.csv`: first eight vacuum channels and summed remainder, signed contributions to exact boundary flux.
- `higher_channel_scaling.csv`: measured vs predicted contraction of all higher channels in the normalized direct flux.
- `boundary_coupling.png`: directly generated plot of coupling and common-shift scaling.
- `scientific_summary.json`, `run_report.json`, `SCIENTIFIC_REPORT.md`, `csv_dictionary.json`, `output_sha256.txt`: results, methods, limitations, environment, arguments, column semantics and output integrity.

## Interpretation limits
Finite radial and axial discretization; no new continuum or global stability certificate. Odd residual inclusion is local. The pairing uses the actual N and D equilibria, not a one-parameter continuation in a boundary parameter. The common shift depends on amplitude convention. The asymptotic cubic expansion is a hypothesis; finite-domain power fits do not prove it. Translation is a numerical relaxation mode, not physical-time motion. The primary numerical result is the near equal direct and equilibrium-response contributions at large L. No physical law of universal equipartition is asserted. The retained v58 arrays are indispensable for re-running the computation.
