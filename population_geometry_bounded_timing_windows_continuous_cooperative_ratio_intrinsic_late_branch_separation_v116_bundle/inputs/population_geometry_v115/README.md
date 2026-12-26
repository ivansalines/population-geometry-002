# Population Geometry v115 — Continuous Timing Frontier, Minimal Desynchronization & Cooperative Partner Equivalence Audit

## Run on a Linux VM

Use Python 3.10+ and GNU utilities with zip and unzip. Python uses its standard library only. Keep the extracted directory name and run from a fresh directory.

```bash
B=population_geometry_continuous_timing_frontier_minimal_desynchronization_cooperative_partner_equivalence_v115_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Append --self-test for synthetic data only. The wrapper refuses to replace output paths. Return the resulting *_v115_sendback.zip and population_geometry_v115.log. Four processes handle independent bridges, one for self-test. A bridge may take a while between START and DONE. Open population_geometry_v115/population_geometry_v115_frontier.html offline and read SCIENTIFIC_REPORT.md. The sendback includes code, design, dictionary, log and hashes. Retain the source archive for the verified inputs and Plotly asset. The standalone driver requires the bundle hierarchy.

## Scope and normalization

Replay 3106 decisions on the 26 v114 shape4 bridges. Root targets and exponential coefficients come from the verified v110 archive. AB through EF occupy bits 0 through 14 in alphabetical order. Membership interpolates from x to y using w_i(t) = t + h_i t(1-t), with all strengths between -1 and 1. Positive advances progress even for an entering term. Negative delays it. All three models use the same schedule. Timing is dimensionless path progress.

For every changing term include its h, zero if unmodified. Maximum separation over t and over all changing term pairs is (max h - min h)/4, attained at t=1/2. This removes a common shift from the score. It does not imply that schedules with equal scores trace identical paths. Fixed terms have no moving clock.

## Frontier protocol

Search both signs of every single clock plus normalized passing v114 directions. For 31581 to 20765 retain every archived direction. For 14977 to 16513, 14979 to 16515 and 16001 to 17537 also scan DE advance versus CF or EF delay with ratios j/8 on both sides of the diagonal. Radius multiplies the direction, whose largest absolute coordinate is one. Test 17 uniform radii including both endpoints. Bisect each interval with differing decisions up to ten levels, giving a finest radius step of 1/16384. Equal-endpoint intervals can hide narrow islands. Multiple observed runs are recorded. The result is a sampled upper estimate of the required separation, conditional on numerical coverage. No global optimum or monotone frontier is assumed.

Start with 32 progress cells, replay uncertain points and confirm each direction's smallest passing candidate with 128 cells. If confirmation fails proceed to the next candidate. Other passing points on the scan can remain coarse. The previous observed failure is descriptive. Select by spread, changed clock count, sampled peak and schedule text. Recheck all v114 trials at 128 cells. Stop on lost coverage or direct failed-to-covered contradiction. Unresolved status remains distinct. Replay changes are in replay.csv.

## Root and interval checks

Require the v110 initial sign, two ordered simple interior roots and no ambiguity for reference, half_slope and back. Recursive derivative isolation of exponential sums uses the v114 relative 1e-12 guard. Test common root brackets with strict derivative signs and the three intervening sign regions for every quadratic Bernstein control. Convexity extends the inequalities in progress. Improve the p interval lower bound with a midpoint Taylor estimate using a uniform absolute second derivative bound. Recursively split p down to width 1e-10 and timing cells up to depth 10. Guard relative signs at 1e-11. A rejected point fails the bridge. An inconclusive interval yields unresolved. These floating-point screens lack directed rounding. Coverage applies only to the tested bridge.

## Partner comparison

At six matched pairs of strengths compare the two partner choices separately in every reconstruction. Both must pass the dense check. Use 257 common progress values and ordered roots. Report maximum absolute discrepancy, RMS, maximum gap difference and progress of the first largest deviation. Within tolerance means agreement at 1e-8 in p on this grid only. The HTML plots full-strength signed differences. Selected peak and gap in summary.csv use adaptive samples and can differ slightly from fixed profiles. Missing numeric results use -1.

## Outputs and tests

csv_dictionary.json lists all six tables, keys, units and conventions. scripts/schema115.py rebuilds it from preview headers. The two artificial fixtures check recovery and distinct interior traces with shared endpoints. The demo uses four radius intervals, one ratio interval, three bisection levels, eight initial timing cells and 33 progress points for displayed traces. Run node scripts/check_board.js preview/synthetic/population_geometry_v115_frontier.html for optional callback tests with mocked plotting. Source and VM output manifests are separate.
