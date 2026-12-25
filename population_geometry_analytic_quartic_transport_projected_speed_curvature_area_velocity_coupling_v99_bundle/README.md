# Population Geometry v99 — Analytic Quartic Transport, Projected-Speed Curvature & Area–Velocity Coupling Audit

Ivan Salines · Population Geometry

## Result and scope

The four archived v84 matrix cases give an area share of **18.8403% to 19.1708%** when the independent variable is the normalized gain increment. The values come from implicit differentiation of the regular and aligned hard endpoints. The v98 finite-run estimates enter only as cross-checks. The included matrix run uses all four selected cases. The separate synthetic fixture checks the implementation, including its field verifier.

| Q | z | δ | C₄ in gain | Area % | Mixed % | Projected speed % | C₄ in normalized hard arclength |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 216 | 10 | .006 | 2634.99363 | 18.8403 | 21.7986 | 59.3612 | −276.35983 |
| 216 | 14 | .006 | 2185.61463 | 19.0545 | 21.7119 | 59.2335 | −278.49337 |
| 1269 | 14 | .006 | 1054.47043 | 19.1708 | 41.3012 | 39.5280 | +130.44966 |
| 1269 | 14 | .009 | 1041.08922 | 19.1194 | 41.2867 | 39.5939 | +127.83112 |

At matched z = 14 and δ = .006 the mixed term goes from 474.53904 to 435.50936 even as its percentage almost doubles. The projected-speed contribution falls from 1294.61681 to 416.81087 and accounts for 77.603% of the total decrease. The release radii and baseline gains also change. The comparison cannot isolate a causal charge effect.

The hard-arclength calculation is an auxiliary control introduced in v99. At constant full hard speed, the mixed term vanishes and the projected-speed term is the negative projection loss. The two Q = 216 cases have negative fourth coefficients in this coordinate. The two Q = 1269 cases have positive ones. The sign refers to a local correction. The leading quadratic gap stays positive. The arc signal clears its threshold in only one of four overlapping windows per bank, at h from .0002 to .002. This evidence does not establish a transition between charges or a universal percentage.

## Short server command

After extracting the ZIP, run `PYTHON_BIN=python3.13 bash population_geometry_analytic_quartic_transport_projected_speed_curvature_area_velocity_coupling_v99_bundle/scripts/run_verified.sh` from the directory containing population_geometry_v58. This wrapper uses population_geometry_v84 and population_geometry_v98 when present, otherwise the bundled inputs. Set V58_PARENT to select another physical parent path. It writes the output, log and compact sendback. Choose either this command or the separate commands below. The synthetic version of this wrapper is intended for a separate temporary directory.

## Server run and return archive

Use Bash from the parent directory. The supplied runner requires an empty or new output directory outside this bundle. Python 3.13 matches the v98 server. The matrix preflight also ran under Python 3.12. Keep assertions enabled. Use requirements.txt in the selected environment if needed. Plotly is optional for numerical runs. The runner checks source and input digests.

    B=population_geometry_analytic_quartic_transport_projected_speed_curvature_area_velocity_coupling_v99_bundle
    unzip "${B}.zip"
    set -o pipefail
    OPENBLAS_NUM_THREADS=1 PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --parent-v84 population_geometry_v84 --parent-v98 population_geometry_v98 --parent population_geometry_v58 --verify --out-dir population_geometry_v99 2>&1 | tee population_geometry_v99.log
    PYTHON_BIN=python3.13 bash "$B/scripts/make_sendback.sh" population_geometry_v99 population_geometry_v99.log

Expect V99 MATRIX PASS 4 followed by V99 INDEPENDENT PASS with 48 checks. The inherited field solver may print V93 INDEPENDENT along the way. The returned archive ends in _v99_sendback.zip and includes the log, output tables, scripts, reference inputs and manifests. The compact return excludes the HTML and unused historic preflights. It includes a reduced source manifest, the original source manifest and all scripts and input snapshots required to rerun v99. The large v58 physical parent remains on the server. If only v58 is available, omit both --parent-v84 and --parent-v98 to use the exact bundled matrix rows and frozen v98 snapshot. Never mix a new parent run with this fixed comparison.

The optional verifier solves for the nominal field and its perturbed counterpart at h = .0003, .0015 and .004 for both branches and each bank. This gives 4 × 3 × 2 × 2 = 48 field checks. It tests the whole-field leakage and six signed slices. The v98 field checks used other offsets. See independent_checks.csv and run_report.json after --verify. Finite field checks do not differentiate the physical solver through third order.

## Portable runs and figure regeneration

With B set as above, the following commands need no external parent directories.

    OPENBLAS_NUM_THREADS=1 PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --out-dir scratch99_matrix
    OPENBLAS_NUM_THREADS=1 PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --self-test --verify --out-dir scratch99_synthetic
    python3.13 "$B/scripts/export_v99_quartic_board.py" --input "$B/preflight/matrix" --synthetic "$B/preflight/synthetic" --output population_geometry_v99_quartic_preflight.html --csv population_geometry_v99_quartic_analytic.csv --figure population_geometry_v99_quartic_summary.png

To build the measured board after the server run, pass --input population_geometry_v99 or the v99 return ZIP. Omit --synthetic to show only that run. The separate download population_geometry_v99_quartic_generator.py is a copy of scripts/export_v99_quartic_board.py. The chart uses a local Plotly runtime, either from the Python installation, the Debian JS distribution or --plotly-js. The generated HTML works offline. The optional PNG uses Matplotlib. The JS callback test uses Node with a trace validator in place of the chart renderer.

    python3.13 "$B/scripts/export_v99_quartic_board.py" --input population_geometry_v99 --output population_geometry_v99_quartic_measured.html
    node "$B/tests/check_v99_board.js" population_geometry_v99_quartic_measured.html

## Quantity being measured

Hold the v94 Euclidean radius e fixed and set h = η − η₀ > 0. In 24 source coordinates let p be the common unit perturbation at release. Let r(h) denote the regular unit perturbation and q(h) the aligned hard endpoint. Their common sphere has unit radius. Each triangle has shortest geodesic sides between p, r and q. These sides are generally different from the curved branch traces. Transport acts on the hard velocity q′(h).

    D = ‖PT(q → r) q′ − PT(p → r) PT(q → p) q′‖
      = 2 sin(Ω/2) S

Ω is the unsigned area of this triangle. S is the norm of the component of PT(q → p) q′ in the two-dimensional plane of the tangent chords at p. The rotation fixes all directions orthogonal to that plane. Derivatives here are rates per gain fraction. No physical time variable is used.

## Implicit Taylor coefficients

The unperturbed source is c and the physical perturbation is d. Thus the endpoints are d/e. G is the whole complement Gram matrix, F the whole target Gram matrix, u the normalized target slice row and ρ the leakage ratio. The v94 solver locates the release using the v96 ratio as a seed. Use fixed scale L₀ equal to the largest eigenvalue of G − ρ₀²F at release. Put N = (G − ρ²F)/L₀. All Taylor arrays store ordinary coefficients with the inverse factorial included.

    N(c+d) = τd
    τd = μc + βu                         regular
    τd = μc + βu + λv                    aligned hard
    c·c = 1,  d·d = e²,  c·d = −e²,  u·c = η₀ + e + h
    Nv = τv,  v·v = 1                    aligned hard only

The constraint c·d = −e² enforces the zero quadratic form because τ is nonzero. Its original undivided form is checked separately. For the hard branch, eigenvector projection implies c·v = 0. The sign of v is fixed at release by v·u > 0. A simple isolated top mode and positive remaining hard radius are necessary. The branch is continued locally. The calculation does not certify global minimax optimality.

At order j = 1, 2, 3, set the unknown coefficient temporarily to zero, evaluate the coefficient of the system, then solve the release Jacobian against its negative. Each branch has one Jacobian of size 52 or 77. There is no inversion of a singular shifted spectral matrix. scripts/quartic_v99.py implements both systems. The first and second derivatives are checked against the v98 implementation, which uses a reduced hard system. An orthogonal rotation of all 24 coordinates checks frame dependence.

## Area, speed and the fourth coefficient

Write r = p + Rh + r₂h² + r₃h³ + … and q = p + Hh + q₂h² + q₃h³ + … . Project r₂,r₃,q₂,q₃ to the tangent space at p and call the results X,J,Y,K respectively. Write a = R·R, b = H·H and c₀ = R·H. The tangent chords divided by h start at R and H. Their wedge has coefficients

    W₀ = R ∧ H
    W₁ = X ∧ H + R ∧ Y
    W₂ = J ∧ H + X ∧ Y + R ∧ K

For any vector series Z₀ + Z₁h + Z₂h² with nonzero Z₀, its norm coefficients are

    n₀ = ‖Z₀‖
    n₁ = (Z₀·Z₁)/n₀
    n₂ = [Z₀·Z₂ + (‖Z₁‖² − n₁²)/2]/n₀

Apply this rule to W to obtain w₀,w₁,w₂. The spherical area equals twice the arctangent of the tangent wedge magnitude divided by 1 + p·r + r·q + q·p. The denominator is 4 − (a+b−c₀)h² + O(h³). The first nonlinear arctangent and sine corrections enter at order six.

    Ω = A₂h² + A₃h³ + A₄h⁴ + O(h⁵)
    A₂ = w₀/2,  A₃ = w₁/2,  A₄ = w₂/2 + w₀(a+b−c₀)/8

Apply the norm rule to H, 2q₂, 3q₃ in ambient coordinates to obtain the full hard speed coefficients S₀,S₁,B₂. Let Π project to span(R,H). The tangent chord of q has rate H + hY to first order. Its transported velocity starts as H + 2hY. The difference leaves h(I−Π)Y outside the moving plane. Subtract the squared missing component before taking the norm.

    S = S₀ + S₁h + S₂h² + O(h³)
    S₂ = B₂ − ‖(I−Π)Y‖²/(2S₀),   S″(0) = 2 S₂
    D = C₂h² + C₃h³ + C₄h⁴ + O(h⁵)
    C₂ = A₂S₀
    C₃ = A₃S₀ + A₂S₁
    C₄ = A₄S₀ + A₃S₁ + A₂S₂

The second analytic route expands PT(x → y)z = z − (z·y)(x+y)/(1+x·y) in series and norms the difference of the two vector routes. It shares the endpoint derivatives. The arbitrary tangential fourth-order endpoint terms cannot influence the result through degree four. Endpoint variation enters the loop first as a bilinear wedge. A change of order four in one endpoint meets a chord of order one. A change of order three in velocity multiplies a rotation difference of order two. Radial terms are fixed by unit norm. The maximum relative difference in C₄ is below 10⁻¹⁴ for these four cases.

Constant-speed tangent great circles predict C₄ = C₂[(a+b)/12 − c₀/4]. Giving these same two circles quadratic clocks h + γ h²/2 with γ equal to each initial logarithmic speed derivative adds C₂(3γᵣγₕ/4 + γₕ²/2). The excess over this second control can also include higher speed derivatives.

## Changing the coordinate

If h = t + k t² + m t³ + … then the velocity gap in t is (dh/dt)D(h(t)). A scalar composition alone would miss the rate factor.

    C₂* = C₂
    C₃* = C₃ + 4kC₂
    C₄* = C₄ + 5kC₃ + 5(k²+m)C₂

For k = −1, −.5, 0, .5, 1 and m = 0, both endpoints follow their original paths. The original 19% observation becomes a range of 12.9078% to 20.7151% over these controls. This range describes five selected maps only.

A second control uses t(h) = integral from 0 to h of ‖q′(x)‖ dx / S₀. It holds the full hard speed constant and preserves the initial gain scale. The inverse map has k = −S₁/(2S₀) and m = 2k² − B₂/(3S₀). Then S₁* = B₂* = 0 while S₂* retains the negative plane loss. Restoring this normalized arc coordinate after the five unit-slope maps recovers its fourth coefficient to within 9 × 10⁻¹⁵ in relative error on the bundled matrix run. A different reference branch or a different scale can change this coefficient.

## Numerical checks and acceptance

- New positive regular and aligned hard solves on seven one-sided nodes with spacing d from .00005 to .0005 check endpoint Taylor coefficients one to three, A₄, S₂, C₄ and its three terms. A step passes when every relative discrepancy is below .005. At least two of six steps must pass. Narrow steps amplify subtraction noise. All steps are retained.
- For each of 30 stored offsets, the v98 chord, direct transport and projected speed provide a finite check. The resolution scale is the maximum of 5 × 10⁻¹⁵, step-change error, chord mismatch and rotation discrepancy. A gain window must have |D − C₂h² − C₃h³| above ten times this scale at every point using the archived residual. Four overlapping windows use lower bounds .000025, .00005, .0001 and .0002 and a tenfold upper bound. Fit a quadratic in h/hmax to each scaled residual and compare its intercept with the analytic coefficient. The relative discrepancies of C₄ from chord and direct transport, A₄ and S₂ must each be below .01. Two windows must pass. The weakest windows are recorded. The windows are correlated, and this screen is empirical.
- The gain classification also requires the maximum constraint and replay diagnostics below 10⁻⁷, both Jacobian condition numbers below 10¹⁰, and the analytic transport, coordinate, rotation and arc identity errors below 10⁻⁹. Synthetic tests include constant speed, changing speed, out-of-plane motion and a degenerate plane guard. No slope is assigned to the post-quartic remainder.
- For the separate arc check, use v = hypot(projected speed, off-plane speed)/S₀ from v98. Fit (v−1)/b with b = h/hmax using degrees three and two. Integrate each reconstructed v from zero to get t. Extrapolate (D/v − C₂t² − C₃* t³)/t⁴ quadratically in t/tmax. No analytic C₄ enters this fit. The arc floor is the larger of the gain scale divided by v and the change in t times |2C₂t + 3C₃* t²|. Require minimum signal above ten and both estimates within 1% of the analytic value. Arc status requires at least one resolved window and agreement in every resolved window. This auxiliary comparison has its own flag and does not determine the main gain status.
- The optional field check limits are 10⁻⁷ for physical residual, 10⁻³ for absolute leakage error and 10⁻⁶ for scaled six-channel error. All 12 synthetic comparisons passed during preparation. The 48 measured v99 checks require the external v58 field parent.

## Files and provenance

- scripts/inspect_population_geometry_v99.py runs the audit. scripts/quartic_v99.py implements the polynomial coefficient operations. scripts/verify_population_geometry_v99.py reconstructs the physical checks. The shell scripts run and package the results.
- v84_subset contains the original lines of 576 bank rows and 1,200 whole-region Gram rows. To reproduce them use `python3.13 "$B/scripts/prepare_v99_subset.py" population_geometry_v84 extracted99`. The script accepts the original v84 sendback ZIP too. The full input hashes are pinned. The matrix preflight was compared with the full v84 and v98 inputs.
- v98_measured is the frozen v98 output with its 48 parent checks. v98_measured_comparison.csv stores the earlier fits generated by scripts/export_v98_measured_board.py. The analytic coefficients do not use fitted C₄. parent_v97_preflight/measured_v96 provides the seed. Historic scripts, manifests, documentation and fixtures preserve the executable lineage. The root csv_dictionary.json belongs to the inherited v87 workflow. Use V99_CSV_DICTIONARY.json for this version.
- preflight/matrix and preflight/synthetic include run_report.json, SCIENTIFIC_REPORT.md, output_sha256.txt, csv_dictionary.json and the tables listed below. V99_CSV_DICTIONARY.json gives columns, units, signs, keys, selection, missing values and generator paths. SOURCE_SHA256.txt covers the bundle except itself.

| Table | Contents |
|---|---|
| analytic.csv | Release coefficients, split, controls, errors and both decisions |
| branch_checks.csv | Jacobian condition, constraint checks, leakage and multiplier coefficients |
| jets.csv | Ambient endpoint coefficients from order zero to three |
| parameter_control.csv | Quadratic parameter maps and recovery of normalized hard arclength |
| finite.csv | All offsets, numerical scale and residuals through order four |
| windows.csv | Extrapolations with separate gain and arc flags |
| stencil_checks.csv | Independent endpoint solves and differenced coefficient estimates |
| vectors.csv | Two candidates at three gains per bank with signed responses |
| independent_checks.csv | Nominal and perturbed physical reconstructions after verification |
