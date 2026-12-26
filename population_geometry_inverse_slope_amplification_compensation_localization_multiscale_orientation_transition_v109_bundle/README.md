# Population Geometry v109 — Inverse-Slope Amplification, Compensation Localization & Multiscale Orientation Transition Audit

Ivan Salines · Population Geometry

Open preflight/run/population_geometry_v109_orientation.html offline. The default is cubic, half step, stride 6, target DE. Use the slider to vary the exponent, select a scale in panel 01 or a target in panel 04. Read preflight/run/SCIENTIFIC_REPORT.md and preflight/ROUTE_CHECK.md together. The original v108 results and archived endpoint inputs are included.

## Reproduce on the server

Use a fresh Linux working directory with Bash, sha256sum, zip, unzip, extended long double and Python 3.13 or compatible Python with requirements.txt installed. Keep the extracted directory name and the companion modules. No network access is needed for a run after dependency installation.

    B=population_geometry_inverse_slope_amplification_compensation_localization_multiscale_orientation_transition_v109_bundle
    unzip "$B.zip"
    PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"

Return population_geometry_v109.log and the ZIP ending in _v109_sendback.zip. Append --preflight to the last command for the reduced replay under separate output names. The launcher checks source hashes, limits threads and refuses to replace output. Each fully computed bank is cached under v109_endpoint_cache in the working directory. After an interruption move aside the partial log, any incomplete output folder and any incomplete sendback, keeping the cache. Invoke the same launcher from the same directory. It verifies source and runtime tags, cache hashes and sample coverage. The unfinished bank restarts. A cache from another environment requires a new working directory. The cache is excluded from the sendback. Retain the source ZIP for reproduction.

## Design

The v108 half-step test yielded different D-versus-complement orientations at two resolutions. Measure the orientation before and after mapping residual increments into zero displacements. Test whether changes in the dominant term agree with local slopes. W4, Q 1269, z 14, channel 1, base, banks A–F, δ = 0.006, 0.009, 0.018, 0.036, 0.012, 0.015. All matrices and the field discretization remain fixed.

1. Preflight uses the 47,616 archived v108 bank-gain solutions at integer ticks [256,8192) divided by 256000. It re-solves the projected zeros for cubic interpolation at strides 4, 6, 8, 16, 32 with half-step offsets. Quarter steps are also tested where available, giving nine comparisons. Stride 6 was selected for the figure and detailed discussion after inspecting the preflight.
2. The full run evaluates integer ticks [512,16384) divided by 512000 for each bank. This gives 95,232 bank-gain endpoints with both transports, including 47,616 replays and 47,616 new locations. All knots used together are generated in the same run. The gain interval is [0.001,0.032). The step Δh = k/256000 is indexed by stride k = 1 through 32. The reference starts at 0.001. The new origin adds Δh/2, Δh/4 for even k, or a fixed 1/512000 for every k. Each grid keeps every knot below 0.032, so counts can differ by one. No extrapolation is allowed.
3. Main uses cubic splines of the chord endpoint route. Shape uses PCHIP on those same endpoints. Alt uses cubic splines on the direct transport route. The three routes give 240 labelled comparisons. Half at k=1 and quarter at k=2 coincide with their corresponding fixed offsets. These controls reuse the identical solutions. The grids overlap heavily. Counts are descriptive.
4. v108 main and coarse half-step references correspond to k=4 and 8 for cubic. Additional v108 references at k=4 use PCHIP and direct. The absolute anchor guard of 2e−6 in λ is for branch identity only. Inspect replay_max against actual shifts. The full run verifies the release weight and drift to 1e−10 and 1e−8 and absolute endpoint discrepancies below 1e−7. Small differences can be noise-sensitive.

## Observable

Bᵢ(h) = (αᵢ(h) − αᵢ(0) − vᵢh)/h² uses the upper moving root and release slope. The aligned coordinate is (1−λ)h + λtᵢ(h), with weighted length tᵢ. Pairwise crossings y are bracketed on [0.0012,0.0318]. Project with Qᵣ = I − XX⁺, using unsigned K6 incidence X. A target zero zₑ solves (Qᵣy)ₑ = 0 for clock blend λ in [0.09,0.32]. Each target has its own reference zₑ.

Recompute all 15 zeros for three interventions beyond the reference. Shift only D, shift its five-bank complement, then shift all six. Call the first two displacement vectors a and b. Also evaluate the corresponding changes u and v in the projected residual at the original zeros. Positive cosines indicate vector reinforcement and negative cosines indicate opposition in that metric. Scale transitions compare adjacent sampled strides within one route and contrast. Cosines of magnitude ≤0.001 are flagged unresolved for that comparison. This descriptive deadband is not a statistical confidence bound. A flip across strides does not locate a continuous zero.

Estimate the reference derivative sₑ by central differences with increments 1e−4 and 5e−5. Compare a and b to −u/s and −v/s, component by component. With positive weights wₑ(p) = (median |s| / |sₑ|)ᵖ, take the cosine of w u and w v. At p=0 this is the residual cosine. At p=1 the common component signs cancel and the cosine equals the linear displacement prediction. The contribution at each target receives a factor proportional to |sₑ|⁻²ᵖ. The share |aₑ bₑ| / Σ|aⱼ bⱼ| measures absolute weight, independent of sign. The effective count 1 / Σ share² ranges from one to 15. Coordinate omission affects only the cosine. Solves and projections still use all pairs.

The exponent is a diagnostic device. Scan 41 exponents between 0 and 1 and refine sign brackets with Brent's method. A sampled zero counts once. Narrow crossings or tangencies may be missed. Interpret the difference from the linear prediction together with derivative sensitivity, routing differences, small perturbation sizes and solver precision. The audit makes no continuum or physical universality claim.

Reference scans require strict sampled monotonicity and a unique sign bracket for every component before Brent refinement. Preflight uses 9 blend nodes and the full reference uses 93. Intervention scans use 9 and 24 respectively. Piecewise polynomial checks probe three blend nodes in the reduced reference, nine in the full one and one for each intervention. They cannot exclude unsampled branches. Failed guards stop the run.

## Files and verification

- summary.csv contains orientations, error checks, root counts, DE localization and ranks of the joint zeros through the order_changes count. targets.csv records all measured and predicted terms. weight_path.csv holds the diagnostic exponent path. adjacent.csv lists every adjacent comparison with sign status. Full output also includes solver.csv and fresh.csv.
- csv_dictionary.json specifies keys, signs, units, filters and sentinels. scripts/schema109.py regenerates it from bundled headers. The CSV files are authoritative for small quantities. The dashboard rounds values for display.
- run_report.json records runtime, hashes and row counts. SCIENTIFIC_REPORT.md, the HTML and PNG are generated by scripts/report109.py, scripts/template109.html and scripts/figure109.py. inputs/plotly.min.js is bundled for offline use.
- Run node "$B/scripts/check_board109.js" population_geometry_v109/*.html for the optional callback test. It uses a Plotly stub. Run OPENBLAS_NUM_THREADS=1 python3 "$B/scripts/test_review109.py" to repeat the auxiliary three-route check. The inherited modules support this pipeline. Use the v109 launcher for the new audit.
