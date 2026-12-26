# Population Geometry v116 — Bounded Timing Windows, Continuous Cooperative Ratio & Intrinsic Late-Branch Separation Audit

## Run on a Linux VM

Use Python 3.10+ and GNU utilities with zip and unzip. Python uses the standard library only. Keep the extracted directory name and run from a fresh directory.

```bash
B=population_geometry_bounded_timing_windows_continuous_cooperative_ratio_intrinsic_late_branch_separation_v116_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Append --self-test for synthetic data only. The wrapper protects existing outputs. Return the resulting *_v116_sendback.zip and population_geometry_v116.log. Four worker processes handle independent jobs. Open population_geometry_v116/population_geometry_v116_windows.html offline and read SCIENTIFIC_REPORT.md. The sendback includes code, design, dictionary, log and hashes. Retain the source archive for the verified inputs and Plotly asset. The standalone driver requires the bundle hierarchy.

## Calibration

The program verifies the v115 and v110 manifests. The PCHIP shape4 support masks use alphabetical AB through EF, least significant bit first. Interpolate binary memberships with w_i(t) = t + h_i t(1-t), using each v110 product times exp(q p) over 0 <= p <= 1. Positive advances progress even for entering terms. Negative delays it. Time denotes a diagnostic progress coordinate.

Every covered point must keep two simple ordered roots and the full initial sign in reference, half_slope and back. The v115 solver isolates roots by recursive exponential differentiation and bisection. It checks three quadratic Bernstein controls per progress interval using shared root brackets and signed derivative and exterior bounds. The p screen uses termwise and midpoint Taylor bounds with relative guard 1e-11, minimum subdivision width 1e-10 and timing depth 10. Ambiguity at relative 1e-12 rejects a sample. Unresolved cells are kept distinct. Floating-point screening does not give a rigorous enclosure.

## Bounded runs

Reconstruct the 74 single passing runs with failed exterior samples directly from v115 scan.csv. Replay both inside and outside samples with 128 time cells. If all four reproduce, perform up to six additional bisections on each side. An unresolved midpoint freezes that side. Check seven additional interior points. The opening and closing values are sampled inner radii. Exterior values bracket the transitions. Only interpret estimates when verified is one. An interior flag of zero calls for review. The minimum root gap and boundary distance are sampled diagnostics. Neither proves a collision mechanism. Unobserved holes remain possible.

## Cooperative direction

For 14979 to 16515 set h_DE = a and h_partner = -r a for CF or EF. Use the original zero clocks elsewhere. Scan the unit square of a and r, including r=0 and r=1/8. This restricts delay to at most the advance. Score spread = a(1+r)/4. Start with 33 directions per partner and 33 amplitudes per direction, then bisect detected amplitude status changes ten levels. Recheck the first passing candidate at 128 time cells and seek a confirmed lower failure. Other grid points use 32 cells. Refine both sides of the best observed direction, availability changes and the 1/8 reference for seven rounds. This gives local ratio spacing down to 1/4096. Compare the observed optimum with the reference and the amplitude brackets. Missing schedules and narrow islands cannot be ruled out. No global optimum is asserted.

## Timing versus geometry

For the three v115 partner bridges use full DE advance and full CF or EF delay. Confirm both paths and reproduce all nine v115 time peaks to 1e-9. Compare grids of 256, 512 and 1024 intervals. Treat ordered (p1,p2) as a Euclidean plane. Independently accumulate each polyline length, normalize by its own total length, then interpolate linearly at matching fractions. Save both lengths. Report peak component difference, peak position and root, RMS over both coordinates, and maxima before and from 0.75. Profiles use CF minus EF. A peak that moves or changes branch must be read in its own coordinate. Compare resolutions before interpreting a small residual. Arc comparison removes speed along each curve subject to sampling and this metric. It does not imply invariance under arbitrary coordinate changes.

## Reproducibility

csv_dictionary.json describes six tables and their primary keys. scripts/schema116.py rebuilds it from preview headers. The artificial fixtures use one window and a smaller ratio sweep, plus distinct full-strength curves on grids of 16, 32 and 64 intervals. An independent straight segment with uneven sampling checks arc interpolation. Use node scripts/check_board.js preview/synthetic/population_geometry_v116_windows.html for optional callback tests with mocked plotting. Source and VM output manifests are separate.
