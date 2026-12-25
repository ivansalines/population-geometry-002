# Population Geometry v98 — Geodesic Holonomy, Transverse Release Scaling & Higher-Order Transport Curvature Audit

Ivan Salines · Population Geometry

## Question

How much of a transport difference follows from the spherical triangle itself? How much of the first correction comes from changing speed along the two branches, and how much from their change of direction? The predicted orders are one for transverse velocity, two for the path difference and three for the residual after subtracting the quadratic term. A coefficient can vanish for special curves. The audit checks the predictions against resolved samples.

## Server

Run from the directory containing the extracted v84 and v97 results and the v58 physical parent. Keep the output directory empty and outside this bundle. Python 3.13 is recommended. Install requirements.txt in the selected Python environment as needed. Plotly is used only for the HTML. Keep assertions enabled.

    B=population_geometry_geodesic_holonomy_transverse_release_scaling_higher_order_transport_curvature_v98_bundle
    set -o pipefail
    OPENBLAS_NUM_THREADS=1 PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --parent-v84 population_geometry_v84 --parent-v97 population_geometry_v97 --parent population_geometry_v58 --verify --out-dir population_geometry_v98 2>&1 | tee population_geometry_v98.log
    PYTHON_BIN=python3.13 bash "$B/scripts/make_sendback.sh" population_geometry_v98 population_geometry_v98.log
    python3.13 "$B/scripts/export_v98_holonomy_board.py" --input population_geometry_v98 --preview "$B/preflight/v97_window_preview.csv" --output population_geometry_v98_holonomy_measured.html

The v97 input is the frozen run with 48 checks. Its copy in preflight/measured_v97 can replace the external v97 directory. The v96 seed and v97 fixtures are included. The full v84 and v58 parents remain external. The runner verifies source checksums and parent manifests. V93 INDEPENDENT appears during field solves because the verifier reuses this routine. Check for V98 INDEPENDENT PASS. The sendback includes the log, results, manifests and scripts. Source HTML files are excluded from that return archive.

Reproduce the portable preflight without external data using

    OPENBLAS_NUM_THREADS=1 PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --self-test --verify --out-dir scratch98
    python3.13 "$B/scripts/preview_v98_scaling.py" "$B/preflight/measured_v97" preview98.csv
    python3.13 "$B/scripts/export_v98_holonomy_board.py" --input scratch98 --preview preview98.csv --output synthetic98.html

## Geometry at release

Use the unit sphere of 24 Euclidean perturbation coordinates, with the frozen v94 radius e. The independent variable h is the positive increment in the normalized gain floor. Let p be the common release direction, r(h) the regular direction and q(h) the aligned hard endpoint. Both branches are re-solved locally at each gain. Write R, H for their velocities at h=0 and U, V for their covariant accelerations there. The code differentiates the v94 hard system and the v96 regular implicit system twice. For the hard endpoint it includes the second derivatives of the particular solution, amplitude, oriented eigenvector and implicit root. Project each ordinary second derivative onto the tangent plane at p.

For a short arc from a to b the unit-sphere transport of v tangent to a is

    P(a,b)v = v − (v·b)(a+b)/(1+a·b).

Set Y = r' − P(q,r)q'. Project Y perpendicular to the separation arc in the tangent space at r. Its norm T is the transverse rate. The transported relative velocity expands as R−H + h(U−V) to first order in the common release frame. The direction of separation instead comes from R−H + h(U−V)/2. Thus for n = (R−H)/‖R−H‖,

    T(h) = T₁ h + O(h²)
    T₁ = ‖(I−nnᵀ)(U−V)‖ / 2.

## Exact geodesic loop

The loop p → r → q → p uses shortest geodesic arcs. The two branch curves determine its vertices. Its orientation uses the ordered tangent basis from the projected regular direction followed by the orthogonalized hard direction. With x and y the projections of r and q onto the tangent plane at p, the local unsigned spherical excess is

    Ω = 2 atan2(‖x ∧ y‖, 1 + p·r + r·q + q·p).

The implementation forms the wedge norm by orthogonalization for small triangles. It also transports a unit basis vector around the loop in both directions. The spherical triangle lies in a three-dimensional linear span. Transport around the loop rotates its tangent plane by Ω and fixes the orthogonal complement. Let v be the hard velocity transported from q to p and Π the tangent-plane projector onto span(x,y). The exact norm of the difference between direct transport q → r and transport q → p → r is

    D = 2 sin(Ω/2) ‖Πv‖.

The direct numerical subtraction and the projected chord are both archived. The latter is used for the scaling tests to reduce cancellation. Using the full speed would introduce the recorded projection bias. The octant fixture exercises the sign, the unchanged orthogonal direction and the projected chord. A second fixture checks a curved path with known derivatives.

## Quadratic and cubic terms

Set a = R·R, b = H·H, c = R·H and W = √(ab−c²). For smooth nondegenerate release, expand x = hR + h²U/2 + O(h³) and y = hH + h²V/2 + O(h³). The denominator in the area formula is 4 + O(h²). Hence

    Ω = A₂ h² + A₃ h³ + O(h⁴)
    A₂ = W/2
    A₃ = [b R·U + a H·V − c(H·U + R·V)] / (4W).

The projected hard speed equals √b + h(H·V)/√b + O(h²), since H lies in the limiting triangle plane. The chord and the angle have the same expansion through cubic order. This gives

    D = C₂ h² + C₃ h³ + O(h⁴)
    C₂ = A₂ √b
    C₃ = A₃ √b + A₂ (H·V)/√b.

Two additive partitions of C₃ are recorded. The first uses the regular and hard contributions to A₃ and the derivative of hard speed. For the second, define γR = R·U/a and γH = H·V/b. These are logarithmic speed derivatives. Let φ be the angle between transported velocities. Its derivative at release is determined by the two covariant accelerations.

    C₃ pace = C₂ (γR + 3γH)/2
    C₃ bend = C₃ − C₃ pace = C₂ cot(φ) φ'/2.

This signed bending term measures the effect of changing the angle between tangents. It can vanish even when each branch bends. The individual geodesic curvatures are also recorded. The split depends on the gain coordinate. The loop is embedded in a unit sphere whose curvature is fixed.

Two controls start from the same p, R and H. The first follows great circles at constant speeds. Its cubic term vanishes. The second follows the same great circles with parameters h + γ h²/2 separately on each branch. The speed derivatives now match at release. The limit of (D − D_matched)/h³ isolates the bending term. At finite offsets, higher orders also contribute.

## Numerical checks and interpretation

The finite grid has 30 positive offsets from 1e−6 to 0.01, including the 16 v97 offsets. Centered five-point logarithmic-map velocities use spacing min(h/10, 1.25e−5) and twice this spacing. Six independent right-sided five-point stencils estimate accelerations from the log maps at p. The regular branch requires positive multiplier excess above 5e−10. Degeneracies at release stop the audit. Missing finite solves enter failed_points.csv. The optional field check requires all three verification offsets, 0.0002, 0.001 and 0.005, on both branches. The 48 measured checks cover nominal and perturbed sources with all six signed slice outputs. The physical, absolute leakage and scaled slice tolerances are 1e−7, 1e−3 and 1e−6.

Four overlapping windows span a decade each starting at 0.000025, 0.00005, 0.0001 and 0.0002. Quadratic least squares in rescaled h extrapolates T/h, D/h², (D−C₂h²)/h³ and the two control differences divided by h³. The log-log slopes of absolute quantities describe finite ranges. The after-cubic slope can be sensitive to roundoff. No formal error bars or asymptotic proof follow from these fits.

The acceptance rule consistent_local requires all offsets, 16 replay matches, all six stencils with at least two passes, and four windows with at least two passes. Jet, replay and rotation errors must stay below 1e−7, geometric closure below 1e−10 and velocity sensitivity below 1e−4. A stencil requires relative errors below 0.001 for accelerations, T₁ and C₃. A window requires errors below 0.005 for the three leading coefficients and both split contributions, scaling the latter by |C₃|. The residual must exceed ten times a heuristic numerical scale at all points. The scale is the maximum of 5e−15, the chord discrepancy, rotation discrepancy and step-halving chord change.

Read bend_windows separately. The directional contribution is considered resolved if at least two windows pass a second test with error below 2% of its own magnitude and matched-control difference above ten times the numerical scale. This is a local float64 diagnostic. Branch switches, global optimality and physical time evolution remain outside its scope.

## Output guide

- release.csv contains analytic coefficients, split terms, curvature, counts and acceptance. jets.csv records five 24-component vectors per bank.
- holonomy.csv compares areas, projected and direct chords, controls, residuals and numerical sensitivities. windows.csv and stencil_checks.csv provide the detailed checks.
- vectors.csv and independent_checks.csv archive physical verification cases. The latter is generated with --verify.
- V98_CSV_DICTIONARY.json defines every column, units, keys, filters, source and missing conventions. Each run also writes a copy, SCIENTIFIC_REPORT.md, run_report.json and output_sha256.txt.
- preflight/synthetic contains one fully verified synthetic v98 case. Its 30 offsets, six stencils, four main windows and 12 field checks passed. Three windows resolved bending. The widest window had 3.36% relative bending error. Signed C₃ was about 7395.6433, split into +7401.7175 from speed and −6.0742 from turning.
- preflight/v97_window_preview.csv uses only archived v97 measurements. Each of two overlapping windows has four observations per bank. A quadratic fit of D/h² − C₂ gives the linear coefficient C₃. A separate quadratic extrapolation of first difference quotients estimates the two logarithmic speed derivatives and the tangent angle derivative. The split can differ from the directly fitted C₃. These are exploratory estimates. The full v98 derivatives require the server inputs.

## Preliminary v97 comparison

For h from 0.0001 to 0.001 the fitted exponents of the transverse rate, path gap and quadratic-subtracted residual are approximately 1.003–1.008, 2.005–2.009 and 3.003–3.010. The signed directional fractions below divide the turning estimate by the sum of the two estimated contributions.

| Q | z | δ | C₃ fit | Speed term | Direction term | Direction fraction |
|---|---|---|---|---|---|---|
| 216 | 10 | .006 | 105.807 | 101.436 | 4.417 | 4.17% |
| 216 | 14 | .006 | 94.917 | 89.622 | 5.331 | 5.61% |
| 1269 | 14 | .006 | 133.852 | 131.993 | 1.864 | 1.39% |
| 1269 | 14 | .009 | 132.339 | 130.515 | 1.829 | 1.38% |
