# Population Geometry v76 — Transverse Dominance & Center–Width Scaling Audit

## Purpose and scope
Test the v75 empirical center and half-width sensitivity scaling without fitting the leading exponents to the underlying model. The exterior has fixed radial discretization, axial h/4, fixed trace and multiplier. No dynamic hysteresis is modeled. Two scalar roots on different sheets may coincide in delta without their states coinciding. This is a finite-shell numerical diagnostic, not a continuum or interval certificate.

## Derivation
Use the signed physical chart s = sign(t) sqrt(delta). The source is c = bc + lambda bl + k bk, inherited from authenticated v74. The unnormalized numerator divided by m4 has coefficients b_j + lambda a_j + k i_j. By design b0..b3 and b5 vanish, b4=1; a0..a4 vanish, i1..i5 vanish, i0=-1. At coincidence lambda = O(delta), k = O(delta^2). At fixed k the branch root derivative is -N_lambda/N_delta; N_lambda/m4 = a5 s^5 + a6 s^6 + ..., N_delta/m4 = 2 delta + O(delta^2). Hence W' ~ -a5 delta^(3/2)/2, M' ~ -a6 delta^2/2 (provided respective coefficients nonzero); |W'/M'| ~ |a5/a6| delta^(-1/2). The odd slope term enters at higher order since the balanced fifth term vanishes. No fitting of these prefactors. Finite coefficient leakage and truncation can limit this asymptotic window.

For exact numerical branch couplings L± = N_lambda, D± = N_delta define e=(plus+minus)/2, o=(plus-minus)/2. M'=(-Le De+Lo Do)/(De²-Do²), W'=(-Lo De+Le Do)/(De²-Do²). These algebraic terms are diagnostics, not independent causal mechanisms. Each candidate coincidence is constructed anew from a two-column affine solve at common delta. Hold k fixed for derivative and root checks. Derive D independently by bordered equilibrium tangent and differentiated generalized eigenvector with Euclidean unit gauge; compare to three centered physical-delta stencils (relative steps .04,.02,.01), Richardson extrapolation, and a seventh-order numerator jet. Root checks use ±.02 and ±.01 in lambda for first three distances. The primary fit uses the stencil result and a conservative uncertainty proxy (3 times summed propagated floor plus stencil change); exclude nonpositive injection, unresolved slope or observable. Proxies are not rigorous bounds and may be conservative. Root check uncertainties use the slope at the coincidence, not the perturbed root. Missing/NaN is not zero. Fits require >=3 resolved levels, use unweighted log-log regression and three upper-distance windows. No exponent imposed. The jet-based estimate is not a separate nonlinear simulation.

## Execution
Run from the directory containing population_geometry_v58, population_geometry_v74, population_geometry_v75. `bash scripts/run_on_server.sh --parent ... --parent-v74 ... --parent-v75 ... --out-dir population_geometry_v76`. Use OPENBLAS_NUM_THREADS=1 and Python 3.13 as in prior audits. Source/output hashes checked; parent directory or ZIP accepted by parent readers. Full default four cases, nine distances each; heavy real replay on server only. `--self-test --synthetic-output PATH` runs a six-channel test. `--q` and `--cases` select subsets; output directory must be empty. `make_sendback.sh OUTPUT LOG` creates matching sendback with source genealogy. `scripts/export_v75_transverse_dominance.py` separately creates an offline Plotly board from the v75 sendback (requires plotly, optional; not required for audit).

## Outputs
- folds: derived prefactors, parent consistency and jet residuals.
- coefficients: physical-chart source family numerator coefficients divided by m4; order is ordinary Taylor power, not derivative.
- coincidence: solved lambda, injection, uncertainty proxy and scaled condition at target delta; not an independently verified root pair by itself.
- derivative_stencil: independent centered differences and raw branch sensitivities for each step.
- tangent_checks: analytic tangent/eigenvector derivative vs extrapolated stencil, with residuals.
- sensitivity: M', W', exact parity terms, leading and jet predictions, scaled values, resolution flags. Width=2W; sign positive sheet minus negative sheet. `center_tangent` and `halfwidth_tangent` use direct differentiated equations.
- root_checks: fixed-k independent root searches, centered lambda finite differences, diagnostic uncertainty and flags.
- scaling_fits: actual unforced exponent estimates and sample counts by observable/window.
- parent_comparison: same-distance v75 comparisons; finite differences may differ due to finite offsets.
- run_report.json, SCIENTIFIC_REPORT.md: provenance and results; csv_dictionary.json defines columns; output_sha256.txt authenticates output.

## Preflight
Parent manifests authenticated locally; source-family reconstruction and radial shapes checked. `preflight/parent_prefactors.csv` independently reconstructs a6 from archived v74 sensitivity source coefficients and compares with v75 resolved reversals. `preflight/synthetic/` is the actual synthetic test output. No real 400-channel v76 continuation has been performed locally. The synthetic test does not resolve enough center points for a fit; this is reported, not hidden. Source export is optional and its HTML model is not an audit result.
