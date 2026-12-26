# Population Geometry v107 — Weak-Slope Crossing Conditioning, Grid-Transfer Error & Phase-Sensitivity Decomposition Audit

Ivan Salines · Population Geometry

Open preflight/run/population_geometry_v107_conditioning.html offline. The preflight compares server samples from v105 and v106. Read preflight/run/SCIENTIFIC_REPORT.md for results. The first chart applies the same chosen signed offset to each scalar residual separately. Its slider illustrates conditioning. The other charts display numerical transfers. The full run adds a seventh panel with the prospective controls.

## Server execution

Run outside the extracted folder in a fresh Linux directory with Bash, sha256sum, zip, unzip, extended long double and Python 3.13 or compatible Python with requirements.txt installed. Keep the ZIP folder name. The entry script needs the other modules and data in the bundle.

    B=population_geometry_weak_slope_crossing_conditioning_grid_transfer_error_phase_sensitivity_decomposition_v107_bundle
    unzip "$B.zip"
    PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"

Return population_geometry_v107.log and the ZIP ending in _v107_sendback.zip. Append --preflight for the quick replay in a separate output directory. Execution checks hashes, refuses existing output, and limits BLAS threads. To exercise the dashboard callbacks run node "$B/scripts/check_board.js" population_geometry_v107/*.html. Optional python3 "$B/scripts/test_pipeline.py" uses Node and replays grids in reverse to test the full scoring path. The temporary test report is discarded. Retain the source ZIP for reproduction.

## Design

The same six banks use W4, Q 1269, z 14, channel 1, base, with a shared field discretization. The v105 grid has 497 gains per bank and v106 has 993. Both use [0.001, 0.032]. Preflight verifies the loaded manifests and all shared samples. It recomputes 18 additional solver checks that are excluded from the phase comparison. The full v107 run solves 1,985 gains per bank at h spacing 1/64000. Each of the 11,910 solves uses both transport routes. There are 5,958 shared and 5,952 new gain locations across the six banks. The release weight and drift must replay within 1e-10 and 1e-8. Endpoint and alternate checks must be below 1e-7 absolute. A,C,D use archived tables, B,E,F use pinned v104 matrices. All inherited analysis scripts and data required to run are included.

We retain the gain remainder Bᵢ(h) = (αᵢ(h) − αᵢ(0) − vᵢ h)/h². At blend λ place bank i on (1−λ)h + λtᵢ(h). For each pair solve for the aligned crossing yᵢⱼ of Bᵢ and Bⱼ. Define X as the unsigned edge-to-bank incidence of K6 and Qᵣ = I − XX⁺. The 15-component residual r = Qᵣ y is the part left after fitting a sum of bank shifts. Phase denotes λ, a dimensionless parameter of this comparison. Each event z is the zero of one residual component.

Four routes use cubic interpolation, direct endpoint transport, every other knot, and PCHIP. The old zeros are authenticated v105 or v106 events. New crossings use a bracketing solve over [.00101,.032]. The full run checks the inherited polynomial count at 21 blend nodes. A 93-node phase scan over [.09,.32] requires monotonic sampled components and one sign bracket per target before Brent refinement. Preflight uses 13 nodes and checks the published v106 zeros. This tests the documented transition window. It does not exclude narrow excursions or other branches elsewhere. A failed guard stops the run. The old root replay error in phase units must be below 2e-8.

## Three different questions

1. **Conditioning.** At the old zero zₑ compute sₑ = r′old,e(zₑ) by centered differences at steps 1e-4 and 5e-5. A simple zero responds to an additive residual perturbation ε by −ε/sₑ at first order. Report 1/|sₑ| and the response magnitude for 1e-10. This comparison fixes perturbation size across pairs. It is not a forecast of the actual perturbation.
2. **Transfer diagnosis.** Evaluate δrₑ = rnew,e(zₑ) − rold,e(zₑ). The estimate −δrₑ/sₑ uses the new grid before solving for the new zero. Compare to the measured shift znew − zold. Also evaluate a correction using the grid discrepancy at λ = 0 and a Newton step using the new derivative at zₑ. The old root defect quantifies numerical replay sensitivity. Small errors comparable to that scale do not establish another order of accuracy. Descriptive rank correlations use 15 dependent edges.
3. **Prospective controls.** Before the next solve, frozen_v106.csv fixes the v106 zeros, slopes, historical shifts and a one-sixteenth shift hypothesis. The code checks its regeneration, copies the canonical file and checks the hash again. Score zero shift, repeat the previous signed shift, and divide that shift by 16. The last control would hold asymptotically for a stable fourth-order leading error when halving the step. It is an assumption to test. These controls use earlier grids only. Coarse compares decimated grids on both sides. Preflight reports no prospective score.

## Signed projection accounts

At each reference zero zₑ, define Δyⱼ as the change of raw crossing j on the new grid at that same λ. The signed contribution is −Qᵣ[e,j] Δyⱼ / sₑ. For K6 the projector entries are 0.6 on the diagonal, −0.15 for the eight edges sharing one bank, and 0.10 for the six disjoint edges. The sum must close to the local estimate within 1e-14. This is bookkeeping under a joint fit. Coefficients do not identify a causal coupling. Ratios of signed contributions may exceed unity under cancellation. A squared zero-shift share uses a different denominator from the v106 forecast error share.

## Tables and reproducibility

forecast.csv is the frozen v106 table for the next run. transfer.csv and scores.csv contain measured shifts, corrections, sensitivities and diagnostics. network.csv gives all 900 signed contributions. local.csv samples a neighborhood of each main zero. solver.csv and fresh.csv contain the current solver checks or full solves. prospective.csv is present only after a full run. See csv_dictionary.json for column definitions and keys, run_report.json for versions and hashes. scripts/schema107.py rebuilds the catalogue. scripts/report107.py and template.html produce the report and board with bundled Plotly.js. The root manifest covers the package except itself. The wrapper returns scripts, forecast, output hashes, and the log. It omits inherited inputs to keep the sendback small.
