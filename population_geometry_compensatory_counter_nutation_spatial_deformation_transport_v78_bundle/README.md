# Population Geometry v78 — Compensatory Counter-Nutation & Spatial Deformation Transport Audit

## Research question and genealogy
The v76 center/half-width sensitivity split motivates a spatial test: does the opposite motion of scalar crossover roots translate into opposite field deformations, or does the opposite orientation of the equilibrium tangents turn part of it into a common field response? This audit branches directly from v76; v77 is not a prerequisite and its higher-order shape correction is not claimed complete. It authenticates v74 and v76 outputs and the v58 seed archive, reconstructs the original affine source plane and the v71 h/4 frozen-trace shell, reproduces the fold and physical coordinate jets, and uses the exact archived v76 coincidence coefficients. No source is optimized again. Root motion holds injection k fixed and varies lambda.

## Experiments and conventions
The shell equation is F(y,p)=y-p*l-K(nonlin(y))=0, J=I-K D, H=K^-1; y is the weighted, normalized field, and rho=scale*y/w. The source bank has 18 deterministic physical profiles, compact in axial distance z<=8. F_bank is the weighted forcing bank, B=K F_bank. For b=B b_lambda, the first experiment solves J u=b at fixed p separately on each sheet. The pole is phi*(ell^T b)/gap, ell=H phi/(phi^T H phi); the regular term is solved with a rank-one shifted J and projected to remove leakage. Direct solution checks their sum. The second experiment is the field pullback along a moving scalar crossover root, U=(dy/delta)*(-N_lambda/N_delta), where N=ell^T B c, c=bc+lambda*bl+k*bk, delta=p_fold-p. The bordered field derivative and the differentiated generalized eigenvector give dy/delta and N_delta. This is not a body-force response: the root moves along the equilibrium manifold and changes the trace amplitude p. The trace shape and multiplier are fixed in both experiments. Selected root pullbacks are checked with fresh root brackets at offsets ±0.02 and ±0.01, at fixed k. Parent resolution flags remain necessary; availability of a bracket alone does not establish a resolved result.

For any vector X, E=(X_plus+X_minus)/2, O=(X_plus-X_minus)/2. The parity label refers to sheets at matched delta, not reflection in physical space. With s=±sqrt(delta), y=Y0+Y1*s+Y2*s²+..., M'=C0 delta², W'=T0 delta^(3/2), the leading root-motion vectors are E=(Y1*T0/2)*delta and O=(Y1*C0/2+Y2*T0)*delta^(3/2). Leading vectors are constructed from v74 jets, not fitted to responses. A vanishing prefactor would require separate treatment. The physical s chart is reconstructed as in v76. The static body-source response is analyzed separately (full, regular, pole), without imposed scaling exponents.

Weighted squared norms add across axial cells and the orthonormal vacuum radial eigenbasis. The physical weighted norm equals scale times norm(y). The fractions are squared-norm fractions, NOT physical energy, flux, momentum or causal transport. All axial distances are from the trace plane in model units; all radial channels are indexed from 0, with discrete vacuum decay kappa=-log(t)/h. z>8 is source-free for the applied body-force probe. The root-motion source is instead the trace-amplitude variation at the boundary. The physical operator residual is evaluated globally and outside the force support. Nonzero tail response means static spatial redistribution on this finite shell; it does not demonstrate a traveling wave, delay, velocity, dynamic memory or physical nutation. No independent grid/shell refinement or interval certificate is performed. Full/regular/pole exponent regressions use positive finite norms without a dedicated per-component precision floor and are exploratory, especially for tiny odd/pole/far components. Root-motion regressions require both inherited center and width flags. Unresolved root levels remain in the data for diagnosis and should not be treated as evidence. Comparisons are in the same model, not independent physical experiments.

## Run (from the directory containing historical outputs)
```
B=population_geometry_compensatory_counter_nutation_spatial_deformation_transport_v78_bundle
unzip -q "$B.zip"
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --parent population_geometry_v58 --parent-v74 population_geometry_v74 --parent-v76 population_geometry_v76 --out-dir population_geometry_v78 2>&1 | tee population_geometry_v78.log
bash "$B/scripts/make_sendback.sh" population_geometry_v78 population_geometry_v78.log
```
Parent paths may also be the original sendback ZIPs where supported by the inherited loaders. Output directory must be empty. `--q` and `--cases` allow a subset in a separate output directory. Default: 4 groups, 9 matched distances per group, 72 branch measurements, 288 parity profiles, 48 finite-difference root-field checks (two offsets, two sheets, first three levels). Full real-grid scan belongs on the server. `--self-test` runs the small 6-channel synthetic fixture; optional `--synthetic-output DIR` exports its CSVs. The archived original Python lineage and test fixtures are included; heavy v58 arrays are not duplicated.

## Files and interpretation
- folds.csv: seed/gauge reconstruction, source norms, grid, leading root-motion vector norms.
- branch_checks.csv: each sheet's sensitivity and comparison with v76 direct derivative, coincidence and operator residuals, pole reconstruction.
- parity_profiles.csv: global response, tail fraction, axial moments, fold projection and residual, leading root-motion vector error.
- axial_profiles.csv: every exterior cell, local squared norm and physical maximum |rho derivative|; use this for spatial profiles.
- radial_channels.csv: every vacuum radial mode, its decay constant, integrated and far squared norms. Modal contributions are projections, not measured inter-channel flux.
- spatial_bands.csv: integrated norms on fixed axial distance bands; empty bands have zero norm.
- scaling_fits.csv: unconstrained log-log slopes over nested distance ranges, number of usable levels; NaN if fewer than 3.
- root_field_checks.csv: finite difference vs tangent field vector, bracket availability; interpret together with parent flags in branch_checks.csv.
- run_report.json, SCIENTIFIC_REPORT.md, csv_dictionary.json, output_sha256.txt: provenance, summary, field definitions, integrity.
- preflight/synthetic: actual local numerical test outputs; preflight/STATUS.md: what was and was not executed.

## Plotly
`python scripts/export_v78_spatial_transport.py --input population_geometry_v78 --output population_geometry_v78_spatial_transport.html` creates a standalone interactive board with axial norm and cumulative tail profiles and a configuration/distance selector. Requires Plotly (optional for audit). Hover shows global norm and tail fraction; normalized curves should not be read as absolute amplitudes. Root resolution is indicated in title. Synthetic board generated from the small fixture only.
