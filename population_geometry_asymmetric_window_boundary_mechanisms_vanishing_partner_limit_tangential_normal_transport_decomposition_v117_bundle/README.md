# Population Geometry v117 — Asymmetric Window Boundary Mechanisms, Vanishing Partner Limit & Tangential–Normal Transport Decomposition Audit

## Run on a Linux VM

Use Python 3.10+ and GNU utilities with zip and unzip. Python uses its standard library only. Keep the extracted directory name and run from a fresh directory.

```bash
B=population_geometry_asymmetric_window_boundary_mechanisms_vanishing_partner_limit_tangential_normal_transport_decomposition_v117_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Append --self-test for synthetic data only. Existing output paths are protected. Return the resulting *_v117_sendback.zip and population_geometry_v117.log. Four processes handle independent jobs. Partner batches can take substantially longer than edge checks. Open population_geometry_v117/population_geometry_v117_transport.html offline and read SCIENTIFIC_REPORT.md. The sendback includes code, design, dictionary, log and hashes. Retain the source archive for the verified inputs and Plotly asset. The standalone driver requires the bundle hierarchy.

## Calibration

The program verifies v116 and v110 manifests. The PCHIP shape4 support masks use alphabetical AB through EF, least significant bit first. Interpolate binary memberships with w_i(t) = t + h_i t(1-t), using each v110 product times exp(q p) over 0 <= p <= 1. Positive advances progress even for entering terms. Negative delays it. Time denotes a diagnostic progress coordinate.

Every covered point must keep two simple ordered roots and the full initial sign in reference, half_slope and back. The inherited solver isolates roots by recursive exponential differentiation and bisection. It checks three quadratic Bernstein controls per progress interval using shared root brackets and signed derivative and exterior bounds. The p screen uses termwise and midpoint Taylor bounds with relative guard 1e-11, minimum subdivision width 1e-10 and timing depth 10. Ambiguity at relative 1e-12 rejects a sample. Unresolved cells are kept distinct. Floating-point screening does not give a rigorous enclosure.

## Window mechanisms

Replay the inside and outside radii of both edges of all 74 windows on 128 progress cells. For each reconstruction losing coverage, locate one transition per failed exterior by bisecting 40 times between an observed rejection and a valid progress sample. Select the least relative residual among the two boundaries and all detected stationary points. Record the signed residual and first two p derivatives, each normalized by its own absolute term sum. The transverse derivative is the analytic progress derivative divided by absolute field term mass. The outside sample root count is taken at the original rejection.

Require absolute residual below 1e-8 and absolute transverse derivative above 1e-10. An interior fold candidate has root count 0 or 4, boundary clearance above 1e-8, absolute slope below 1e-8 and absolute curvature above 1e-8. A p0 or p1 candidate has count 1 or 3 and absolute slope above 1e-8. Inactive denotes a covered exterior in that reconstruction. Uncertain includes unresolved or ambiguous tests. Mixed denotes differing active labels. Unconfirmed means no active reconstruction. This diagnoses the nearby exterior. Multiple events may coexist and the exact critical radius can have a different degeneracy.

## Vanishing delay

For 14979 to 16515 set h_DE = a, h_partner = -r a for CF or EF. Use the original zero clocks elsewhere. At r=0 both labels represent the identical DE-only control and must agree. Fifteen ratio levels include both best v116 directions, the 1/8 reference and positive ratios down to 1/16384. Score spread = a(1+r)/4.

At either boundary multiply the field by the full initial sign. Its exact expression is (1-t)A + t B + a C t(1-t), with A,B positive. For C negative the sign imposes a strict upper bound a < (sqrt(A)+sqrt(B))^2 / (-C), obtained by minimizing A/t+B/(1-t). Take the smallest bound across both endpoints and all models. This necessary condition alone cannot detect an interior fold.

Search up to the smaller of one and the cap. Use 128 equal amplitude cells, extra spacing 1/4096 on [0.5,0.625] and relative distances 2^-4 through 2^-23 below the top. Refine differing adjacent statuses by ten bisections. Confirm the first and last observed passing schedules on 128 progress cells. Other probes use 32 cells. Passing extrema do not imply continuous coverage between them. A missing hit cannot exclude a narrower interval. A DE-only hit establishes a feasible zero partner amplitude in this numerical model.

## Signed transport

Rebuild the v116 time and normalized arc alignments from time profiles, verifying finest-grid agreement within 1e-10. Use ordered roots as plane coordinates and the Euclidean metric. Compare 256, 512 and 1024 intervals. At each position estimate a forward-oriented unit tangent T from a centered secant with one-sided ends. Use the average of matched positions as the primary reference curve, plus CF and EF separately. The left normal is (-Ty,Tx). Project CF minus EF onto both axes. Skip secant norms below 1e-13, count them and verify the norm identity to 1e-12. Normal share divides the trapezoidal sum of squared normal projections by that of squared distances over valid points. Compare frame and resolution sensitivity. This local split depends on the metric, alignment and frame. Tangential displacement is not automatically explained by speed alone.

## Reproduction

csv_dictionary.json describes six output tables. scripts/schema117.py rebuilds it from preview headers. The synthetic window exercises a fold and p=1 loss. Small fixtures replay zero delay and exercise signed projections on grids of 16, 32 and 64 intervals. Use node scripts/check_board.js preview/synthetic/population_geometry_v117_transport.html for optional callback tests with mocked plotting. Source and VM output manifests are separate.
