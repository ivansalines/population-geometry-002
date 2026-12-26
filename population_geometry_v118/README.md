# Population Geometry v118 — Fold–Boundary Asymptotic Laws, Dual Normal Crest Balance & Dominance Handover Audit

## Run on a Linux VM

Use Python 3.10+ and GNU utilities with zip and unzip. Python uses the standard library only. Keep the extracted directory name and run from a fresh directory.

```bash
B=population_geometry_fold_boundary_asymptotic_laws_dual_normal_crest_balance_dominance_handover_v118_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Append --self-test for synthetic data only. Existing output paths are protected. Return the resulting *_v118_sendback.zip and population_geometry_v118.log. Four processes handle independent jobs. Open population_geometry_v118/population_geometry_v118_crests.html offline and read SCIENTIFIC_REPORT.md. The sendback includes code, design, dictionary, log and hashes. Retain the source archive for the verified inputs and Plotly asset. The standalone driver requires the bundle hierarchy.

## Critical laws

Verify v117 and v110 manifests. The PCHIP shape4 support masks use alphabetical AB through EF, least significant bit first. Interpolate binary memberships with w_i(t) = t + r d_i t(1-t), using each v110 product times exp(q p) over 0 <= p <= 1. Here d is a frozen v117 direction and r its amplitude. Only active reconstructions enter the critical analysis. The 192 model-events for 148 edges are correlated observations.

Use archived time and root guesses and the bracket midpoint in radius. Solve F=Fp=Ft=0 at opening or F=p=Ft=0 at closing by Newton iteration with analytic derivatives. Scale field rows and derivatives by the local absolute term mass. Require residual below 2e-13, admissible coordinates and radius in the archived bracket within 1e-9. Preserve failures and sparse fits. For each accepted candidate hold its critical t fixed. At inward distance delta use r=r*+delta for opening and r=r*-delta for closing. The local Taylor predictions are

- Opening gap p2-p1 approximately 2 sqrt(-2 Fr/Fpp) sqrt(delta).
- Closing lower root p1 approximately (Fr/Fp) delta.

These are local fixed-progress slices. They do not measure the minimum over a moving progress coordinate. Evaluate 14 distances from 1e-3 to 5e-10, dropping invalid samples. The v117 exponential root solver uses derivative isolation and a relative ambiguity guard of 1e-12. Compare unweighted log-log slopes over all and the last six valid samples, and the amplitude ratio at the last valid point. Fit status requires six valid samples. Near-threshold roundoff, solver branch choice and finite probe scales can bias results. This is a numerical test of two hypotheses, not a proof of universal scaling.

## Crest geometry and local resemblance

Use the three v117 bridges and the three original models at full DE advance with CF or EF delay. Recompute the signed CF-minus-EF displacement projected onto the left normal to the midpoint, CF and EF curves. Compare equal progress and equal normalized Euclidean arc in ordered root space at 512, 1024 and 2048 intervals. Verify every 1024-point-interval profile against v117 to 1e-9. The grids subsample the same finest trace.

Locate the largest absolute normal displacement in each half, using a local three-point quadratic vertex and retaining its sign. Flag a half-domain endpoint or flat top. Balance is (late magnitude minus early magnitude) / sum. Positive favors late. Only compare two interior crests with sufficient space. Divide each signed trace by its own signed crest. At 101 matching offsets compare direct and reflected late profiles using RMS mismatch. Retain the original orientation flag, direct and mirrored errors, and a flat unit-level control. Half-widths are 0.05 and 0.10. No horizontal stretching or optimized warping is used. Small mismatch alone can result from a nearly flat neighborhood. Inspect both widths and the flat control. Similarity does not identify a shared mechanism.

## Supplementary handover experiment

For 14979 to 16515 interpolate both q and the signed product linearly from reference to back. This is an artificial coefficient path, separate from the archived models. Recompute the two root curves on uniform progress samples and compare signed arc peaks. Require valid root counts, initial sign and ambiguity checks at sampled positions. An invalid profile breaks the bracket. No continuous coverage claim is made for interpolated models. Start with 17 mix levels and refine all observed sign changes over 10 levels across three frames and resolutions. The finest bracket spacing is 1/16384. Check interior flags and crest positions for switches of local maxima. Narrow crossings may be missed. No bracket means no observed crossing.

## Reproduction

csv_dictionary.json describes eight tables. scripts/schema118.py rebuilds it from preview headers. The artificial fixtures use a reflected exponential family for the two laws and analytic signed Gaussian crests with exchange near 0.5. The toy experiment uses a coarser mix grid. Use node scripts/check_board.js preview/synthetic/population_geometry_v118_crests.html for optional callback tests with mocked plotting. Source and VM output manifests are separate.
