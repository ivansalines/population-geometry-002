# Population Geometry v114 — Root-Pair Extinction, Cooperative Release Timing & Curved Bridge Recovery Audit

## VM run

From a clean Linux directory use Python 3.10+ and GNU utilities with zip and unzip. Python requires only the standard library. The HTML embeds the frozen Plotly asset.

```bash
B=population_geometry_root_pair_extinction_cooperative_release_timing_curved_bridge_recovery_v114_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Append --self-test for synthetic data only. Keep the directory name. Existing outputs are protected. Return the *_v114_sendback.zip and population_geometry_v114.log. Read population_geometry_v114/SCIENTIFIC_REPORT.md and open population_geometry_v114_timing.html. The sendback includes code, design, log and hashes. Retain the source archive for the verified inputs and Plotly asset. The standalone driver depends on the bundle hierarchy.

## Fixed sample and controls

The archived v113 PCHIP shape4 bank contributes all 22 failed links, three unresolved links and the covered control 29388 to 16516. This selected population cannot estimate recovery prevalence across the full bank. The driver checks both input manifests and replays all 129 archived samples per link and model. Root counts, near flags and errors (absolute tolerance 1e-8) must agree. Reference, half_slope and back share one timing schedule. Model-specific full roots come from v110. Masks encode AB through EF alphabetically, least significant bit first.

## Extinction and return

The signed exponential sum uses the v110 product coefficients times exp(q p) over 0 <= p <= 1. Each changing term interpolates between its binary endpoint weights. Recursive derivative isolation factors out the least exponential and bisects simple zeros on monotone pieces. Reject counts other than two, incorrect initial sign or relative critical/boundary ambiguity at 1e-12. For straight paths refine observed count changes by 38 bisections. At the resulting time choose the boundary or stationary point with smallest normalized residual. A fold candidate requires a 2 to 0 or 0 to 2 transition, interior distance above 1e-8, normalized residual and slope below 1e-8, absolute normalized curvature above 1e-8 and transverse derivative above 1e-9 in magnitude. Boundary candidates require a boundary point, small residual, nonzero slope and transverse test. Other events remain uncertain. Derivatives use the sum of absolute derivative terms for normalization, with endpoint absolute masses for the timing derivative. These brackets reflect floating-point decisions. Multiple events within a rejected grid cell may be missed.

## Timing experiment

For term i use progress w_i(t) = t + h_i t(1-t), and weight (1-w_i)x_i + w_i y_i. The sign of h describes progress toward the destination for removals and insertions alike. Positive advances and negative delays. The largest displacement is |h|/4 at halfway. The clocks are monotone with fixed endpoints. This is diagnostic timing, without a physical time calibration.

Trial zero uses straight release. Sweep each changing term separately with signed magnitudes 0.25, 0.5, 0.75 and 1. For each unordered pair use equal magnitudes 0.5 and 1 with all four sign choices. Other terms retain linear progress. Failed nonzero trials stop at the first rejection. No inference about untested schedules is intended. Among passing schedules prefer fewer changed clocks, then smaller total absolute strength, smaller sampled peak and lower trial index. The sampled peak and minimum gap use all grid and adaptive samples, so resolution can differ between trials. They are descriptive and do not bound continuous extrema.

## Continuous screening

Each grid cell uses the three quadratic Bernstein controls obtained from the polar form of progress at (left,left), (left,right) and (right,right). Seek two disjoint brackets containing the endpoint roots. Require the correct alternating signs on the three outside intervals and strict derivative signs inside the brackets for every control. Convexity of Bernstein weights then extends those inequalities to intermediate progress. Bound the exponential terms separately with a relative 1e-11 guard, recursively subdividing p down to width 1e-5. Unsuccessful cells are bisected in progress up to depth 8, including a final midpoint check. A rejected point fails the path. Remaining unverified cells give unresolved status. Covered requires all cells in all reconstructions. The test is sufficient in exact arithmetic and implemented without directed rounding. Coverage concerns only this bridge. It does not certify the full graph path or physical reversibility.

## Reproducibility

bridges.csv summarizes selection, trials.csv retains every decision, events.csv records straight transitions and profiles.csv preserves straight and selected traces. See csv_dictionary.json for keys and units. scripts/schema114.py regenerates it from preview headers. The artificial six-term example loses and regains two roots and admits a delayed recovery. Independent checks exercise a boundary crossing and Bernstein identity. Optional node scripts/check_board.js preview/synthetic/population_geometry_v114_timing.html tests data callbacks with a mocked renderer. SHA-256 manifests cover source and VM outputs separately.
