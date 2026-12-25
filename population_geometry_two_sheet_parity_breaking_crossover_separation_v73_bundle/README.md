# Population Geometry v73 — Two-Sheet Parity Breaking & Crossover Separation Audit

## Purpose and scope
Replay the exact locally designed v72 injections on h/4 for Q216 and Q1269, close90 and base. The goal is to attribute signed scalar critical-pole parity and the separation of numerator zeros. This is a fixed physical trace and multiplier, finite radial and axial shell diagnostic, not a continuum certificate, vector-pole parity claim, or nonlinear finite-forcing response. The regular inverse is not measured. No additional h/8 grid is included.

## Method
Authenticate the 15 v72 output files and 213 v58 output files. The exact v71 folds.csv used by v72 to reconstruct the exterior is included with its original manifest, whose SHA-256 and folds.csv entry are verified. No approximate reconstruction of its radius scale is used. Retain the 18 physical profiles and exact v72 source coefficients for the eight controlled injections in each group (four amplitudes, two signs). Recompute the fold by the same continuation, align its eigenvector sign using the archived inject_0_opposite coupling, and extend the analytic bordered field and eigenvector recursions of v70 to degree six. Check fold, force norm and coupling agreement with archived quantities. Coefficients are ordinary Taylor coefficients in t=z/a, not raw derivatives; a is the square-root factor, z=phi_fold^T(y-y_fold). All scalar numerators and poles are divided by the physical weighted force norm. The Euclidean unit eigenvector gauge is aligned to the archived sign; scalar parity depends on this gauge.

At exactly matched |t| nodes from v72, independently correct the nonlinear equilibrium and recompute the critical eigenmode. Store both actual distances delta=p_fold-p and the measured gap. For N=ell^T b/force_norm and R=1/gap, even and odd quantities are half sums and half differences, positive sheet minus negative sheet. Exact identities: V_even=N_even R_even + N_odd R_odd; V_odd=N_even R_odd + N_odd R_even. Record each contribution independently and its algebraic closure, and compare numerator with degree-six jets. Gap may affect pole parity but cannot change a numerator zero if it is nonzero there. This is scalar, not vector, attribution.

## Root refinement and separation
Use only resolved opposite-sign endpoints of the measured numerator (not gap or pole) to bracket roots on each sheet for the opposite-sign injections. Select the bracket nearest the symmetric leading-order root r0=|n0/n4|^(1/4) if multiple crossings are present. Refine in r=|t| using Brent's method on independently corrected states. Report the bracket count, root numerator, nonzero gap, and a local finite-difference slope. The uncertainty proxy is numerator resolution floor divided by slope, propagated through delta(r). The inherited floor is heuristic, not a rigorous error bound; a tiny numerical root residual is not a certificate. No resolved bracket means no reported root. A pair is marked resolved for regression only if |delta_plus-delta_minus| exceeds three times the sum of the two delta uncertainty proxies. Polynomial roots at orders 4,5,6 are separate predictions, not fitted to roots.

For paired roots r+ and r-, define D+(r)=delta(+r), D-(r)=delta(-r). The signed separation is exactly shape + coordinate, where shape=0.5*[D+(r+)-D+(r-)+D-(r+)-D-(r-)] and coordinate=0.5*[D+(r+)-D-(r+)+D+(r-)-D-(r-)]. Evaluate all four distances independently, rather than infer the coordinate term from a truncated expansion. This partition is coordinate-dependent, symmetric under interchange of the evaluation paths, and not a causal decomposition independent of the coordinate convention. Record the signed t^2 split separately. For dominant n0,n4,n5, with delta=t^2+d3*t^3+..., the leading relative split is (-n5/n4+2*d3)*r0. More generally the first-order odd-numerator contribution is -(n1*r0+n3*r0^3+n5*r0^5)/(n4*r0^4). It assumes the even numerator is dominated by n0 and n4; n2,n6 and higher terms can shift the symmetric reference. Fit log(abs(relative split)) against log(delta mean) only with >=3 resolved pairs. Do not equate interpolation or algebraic closure with physical validation.

## Execution
From the directory containing the parent output directories (or pass the exact sendback ZIP paths):

```bash
B=population_geometry_two_sheet_parity_breaking_crossover_separation_v73_bundle
unzip -q "$B.zip"
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --parent population_geometry_v58 --parent-v72 population_geometry_v72 --out-dir population_geometry_v73 2>&1 | tee population_geometry_v73.log
bash "$B/scripts/make_sendback.sh" population_geometry_v73 population_geometry_v73.log
```

Optional subset: `--q 216 --cases base` and a distinct output directory/log. The script refuses nonempty output directories. Each group is processed separately, with small scalar/projected state cache, not cached full fields. Degree-six recursion adds memory and root refinement adds nonlinear solves beyond v72. Synthetic check: `--self-test --synthetic-output PATH`. The synthetic fixture is the original v72 Q=0 six-channel data and is included. Only synthetic tests and authenticated real-parent schema/seed checks were performed locally; no real h/4 v73 replay. 

## Output interpretation
- folds.csv: fold replay, square-root coordinate coefficients and maximum jet residual.
- jets.csv: normalized source numerator coefficients, gap and parameter Taylor coefficients through order six, recurrence residuals. Gap and parameter repeated per source intentionally.
- replay.csv: actual v72 nodes, independently recomputed numerator and pole, archived scalar pole and differences; resolution proxy and flag.
- parity.csv: matched-|t| even/odd components, exact four product attribution terms, jet approximation to numerator parity, floors and closure.
- roots.csv: every opposite-sign injection and sheet, root status, bracket count, refined numerical root and uncertainty proxies if available, polynomial root predictions.
- separation.csv: paired roots only; signed separation, exact shape/coordinate partition, leading odd-jet and coordinate predictions, resolution flag.
- separation_fits.csv: per group fit using resolved pairs only; missing exponent means insufficient pairs.
- SCIENTIFIC_REPORT.md, run_report.json, csv_dictionary.json, output_sha256.txt: scientific summary, environment, counts, definitions and output integrity.

All coordinates and norms are in the inherited nondimensional model. `branch=+1` refers to positive aligned t, not an absolute physical orientation. Missing fields mean unavailable/not applicable, never zero. No certified root error bounds, no real-grid new results in this bundle.
