# Population Geometry v97 — Moving-Reference Transport, Relative Angular Velocity & Compensation Curvature Decomposition Audit

Ivan Salines · Population Geometry

## Scientific question

How much of the change in angular stiffness comes from the speed of the aligned hard endpoint, and how much comes from the orientation of the two velocities? At positive offsets, does the relative motion mostly open the angle, or does part of it run across the line of separation?

## Server run

Use an empty output directory outside this bundle. Run from the directory containing the extracted v84 and v96 results with their original manifests and the v58 physical parent. The v96 result must include its independent checks. The verified v96 snapshot under preflight/measured_v96 can replace the external v96 directory. Use Python 3.13 with requirements.txt and keep Python assertions enabled. Plotly is used only to export the interactive HTML.

    B=population_geometry_moving_reference_transport_relative_angular_velocity_compensation_curvature_decomposition_v97_bundle
    set -o pipefail
    OPENBLAS_NUM_THREADS=1 PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --parent-v84 population_geometry_v84 --parent-v96 population_geometry_v96 --parent population_geometry_v58 --verify --out-dir population_geometry_v97 2>&1 | tee population_geometry_v97.log
    PYTHON_BIN=python3.13 bash "$B/scripts/make_sendback.sh" population_geometry_v97 population_geometry_v97.log
    python3.13 "$B/scripts/export_v97_transport_board.py" --input population_geometry_v97 --output population_geometry_v97_transport_measured.html

Check the log for V97 INDEPENDENT PASS. The reused field solver prints V93 INDEPENDENT during reconstruction. The sendback includes the log, output tables, source and checksums. The source HTML stays in the original bundle to reduce duplication. Generate the measured HTML outside the output directory. To reproduce the portable tests without external files, use

    OPENBLAS_NUM_THREADS=1 PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --self-test --verify --out-dir scratch97
    python3.13 "$B/scripts/preview_v97_transport.py" "$B/preflight/measured_v96" preview97.csv
    python3.13 "$B/scripts/export_v97_transport_board.py" --input scratch97 --preview preview97.csv --output synthetic97.html

## Two independent decompositions

Hold radius e fixed at the v94 turn and use the gain increment h = eta − eta0. Each branch has unit source c, perturbation d of norm e and leakage ratio r. The reference is the aligned endpoint of the hard pair. At release, the regular and hard unit directions coincide. Their tangent velocities per unit gain are R = d_regular'/e and H = d_hard'/e. Derivatives are with respect to gain, with no physical clock. The v96 derivatives are replayed from authenticated v84 matrices.

    D = ‖R − H‖² = ‖R‖² + ‖H‖² − 2 R·H
    B = (r_hard'' − r_regular'') / 2
    K(λ) = B / ‖R − λH‖²
    K(0) / K(1) = 1 + ‖H‖²/‖R‖² − 2 R·H/‖R‖²

The scan uses 41 λ values from 0 to 1 with unchanged B. It changes the subtracted tangent at release. The endpoints recover v96 fixed and moving references. The angular cross term is positive for obtuse tangents. Its signed share is divided by D. The derivative of the denominator is 2λ‖H‖² − 2R·H. The zero-cross comparison keeps the two speeds fixed. The orthogonal change of coordinates uses a seeded QR matrix. Individual coordinate contributions depend on this basis.

For a separate decomposition of B, let F be the target Gram matrix and G the complement Gram matrix. At release M = G − r²F, L = largest eigenvalue of M, N = M/L, X = c+d, Z = 2r XᵀFX/L. Use the scaled source multiplier mu of v96. With C = c_hard' − c_regular' and W = d_hard' − d_regular', equal gain and equal norms remove the linear terms in the constrained ratio difference. Expanding (C+W)ᵀN(C+W) gives

    B = [−mu‖C‖² − ‖W‖² + CᵀNC + WᵀNW + 2 CᵀNW] / Z.

Divide each term by D to recover the corresponding contribution to K(1). The source–witness term 2 CᵀNW/Z enters B. The velocity coupling −2R·H enters D. The two signs can vary independently. Signed fractions can be negative or exceed one.

## Beyond release

Six right-sided five-point stencils use the exact common value at h=0. The regular branch must have normalized multiplier excess above 5e−10. For 16 positive offsets from 1e−6 to 0.01, both branches are solved again at the sample and neighboring gains. For each unit vector p the velocity uses a centered five-point difference of log_p(q), with spacing min(h/5, 2.5e−5) and half that spacing. The smaller spacing is reported. The log points along the shortest arc and has magnitude equal to the angle, in radians.

To compare velocities in the regular tangent space, transport the hard velocity v from the unit direction p to q along their shortest arc.

    PT(p,q,v) = v − (v·q)(p+q)/(1+p·q)
    Y = v_regular − PT(p,q,v_hard)
    n = log_q(p)/‖log_q(p)‖
    opening = −Y·n
    transverse = ‖Y + opening n‖

A positive opening means increasing angular separation. The independently differenced scalar angle checks the sign and magnitude. The transverse term measures motion perpendicular to the separation arc after transport. The route through the common release point provides a path sensitivity diagnostic. Compare that discrepancy with step and transport errors. Antipodal transport and unresolved directions are rejected. Tiny raw ratio differences can lose precision.

## Checks and outputs

The status consistent_local requires the accepted positive v96 case, replay and identity errors below 1e−7, all six resolved stencils and at least two passes. Stencil limits are 1e−4 relative for the two velocities, 1e−4 for the cross discrepancy scaled by D and 1e−3 relative for B. All 16 finite points must resolve. Transport residuals, opening discrepancies and step-halving velocity changes must be below 1e−4. Balance and scaled Pythagorean errors must be below 1e−8 and overlapping v96 angles must agree within 1e−7 rad. Inspect review_required rows and failed_points.csv. Authentication, singular release data or incomplete independent verification can stop the run.

The optional verifier checks nominal and perturbed sources on both branches at h = 0.0001, 0.0005 and 0.002. It recomputes physical fields and six signed slices. Acceptance requires physical residual below 1e−7, absolute leakage error below 1e−3 and scaled signed-slice error below 1e−6. Four measured banks imply 48 field checks. These checks cover selected field predictions. They do not independently establish the derivative law.

Use transport.csv for release balances, reference_scan.csv for λ, curvature.csv for the signed numerator and coordinates.csv for individual modes. finite_transport.csv, stencil_checks.csv, vectors.csv and independent_checks.csv contain continuation and validation data. V97_CSV_DICTIONARY.json defines keys, units, signs and missing values. Output copies include csv_dictionary.json, run_report.json, SCIENTIFIC_REPORT.md and output_sha256.txt. The bundle preserves the earlier scripts, frozen parent manifests and numerical fixtures. The external field inputs are required for measured reconstruction.

## Preflight results

The measured v96 tangent preview gives the following release percentages of D. The last column uses the regular squared speed as denominator.

| Q | z | δ | Tangent angle | Regular | Hard | Cross | K(0)/K(1) |
|---|---|---|---|---|---|---|---|
| 216 | 10 | .006 | 101.948° | 52.929% | 30.448% | 16.622% | 1.88932 |
| 216 | 14 | .006 | 103.005° | 43.158% | 38.497% | 18.345% | 2.31708 |
| 1269 | 14 | .006 | 96.680° | 19.194% | 72.148% | 8.658% | 5.20988 |
| 1269 | 14 | .009 | 96.580° | 19.303% | 72.144% | 8.553% | 5.18052 |

The v97 synthetic case has a negative cross share of about −0.1263%. Six stencils, 16 finite offsets and 12 independent field checks passed. The largest opening discrepancy was 2.17e−10 rad per unit gain. At h = 0.01 the opening and transverse speeds were 27.33088 and 0.52092. The four measured v96 rows only support the release preview. Full measured v97 continuation requires a server run. All results are local float64 diagnostics under the chosen metric and selected branches. Global optimality, uniqueness and dynamics remain open.
