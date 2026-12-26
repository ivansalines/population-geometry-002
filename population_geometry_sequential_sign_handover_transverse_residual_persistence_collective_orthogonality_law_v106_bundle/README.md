# Population Geometry v106 — Sequential Sign Handover, Transverse Residual Persistence & Collective Orthogonality Law Audit

Ivan Salines · Population Geometry

Open preflight/run/population_geometry_v106_handover.html offline. The preflight uses measured v105 crossings and endpoint knots. See preflight/run/SCIENTIFIC_REPORT.md for results. The seven panels compare prediction and continuation. Panel 05 is an affine control, with an adjustable spread. The angle is undefined at complete synchronization because the vector vanishes.

## Execution

Run on Linux in a fresh directory with Bash, sha256sum, zip, unzip, extended long double, Python 3.13 or compatible Python, and the packages in requirements.txt. Keep the extracted folder name. The entry script relies on the modules, inputs and frozen table inside the ZIP.

    B=population_geometry_sequential_sign_handover_transverse_residual_persistence_collective_orthogonality_law_v106_bundle
    unzip "$B.zip"
    PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"

Return population_geometry_v106.log and the ZIP ending in _v106_sendback.zip. Append --preflight to the wrapper to rerun the light analysis in a separate output directory. Execution checks hashes, refuses existing output, and limits BLAS threads. To test board callbacks optionally run node "$B/scripts/check_board.js" population_geometry_v106/*.html. The output pack contains the forecasts, new scripts, results and manifest. Retain the source ZIP for its inherited inputs and Plotly library.

## Fixed predictions and validation design

Freeze the 15 zero locations, collective events and transverse contributions for each of four routes on v105's 497 knots per bank. The supplied frozen_v105.csv is regenerated and checked before any target run. The scoring stage uses the supplied table byte for byte. Its hash appears in run_report.json. Only gain-coordinate bank profiles and clock displacements enter the forecasts. Event locations measured in v105 were known during method design. The preflight is a retrospective check. Full validation changes the grid on the same six banks. Neither mode is a blind test on independent physical populations.

The preflight reuses the measured event tables, evaluates the continued vector at those events, and separately solves 18 endpoints for code checks. The full run independently solves 993 upper-root knots per bank (h from .001 to .032 at step .00003125). Each bank has 497 repeated and 496 new locations. All shared endpoints and direct versus chord transport must agree to 1e-7 absolute. A,C,D come from archived matrix tables and B,E,F from pinned v104 matrices. W4, Q 1269, z 14, channel 1, base and the field discretization remain fixed.

For each route the server recomputes 15 simple sign-changing crossings of the same gain remainder at 337 clock blends, with extra samples over [.12,.29]. Roots use the v104 polynomial interval test, including the sign and slope guards inherited by v105. The implementation checks strict sampled monotonicity of the residual components, one sign bracket per component and one for the collective dot product. It stops on unresolved events. A sampled check cannot exclude hidden narrow excursions. Brent refinement re-evaluates the underlying intersections. Bounded RMS minimization around the lowest sample is checked by stationary solves using symmetric derivatives at two step sizes. The last digits of the gap are sensitive to numerical minimization. A mismatch in forecast order is reported as a result.

## Implicit crossing derivatives

Use the v105 definitions. Bᵢ(h) = (αᵢ(h) − αᵢ(0) − vᵢʳ h)/h² with release drift vᵢʳ. Write Dᵢ(h) = tᵢ(h) − h. At a gain intersection y of banks i, j, the implicit continuous model satisfies

    x = hᵢ + λ Dᵢ(hᵢ) = hⱼ + λ Dⱼ(hⱼ)
    Bᵢ(hᵢ) = Bⱼ(hⱼ).

All quantities below are evaluated at y. Differentiating gives

    d = Bᵢ′ − Bⱼ′
    x′ = (Bᵢ′ Dᵢ − Bⱼ′ Dⱼ) / d
    aᵢ = x′ − Dᵢ
    Lᵢ = 2 Bᵢ′ Dᵢ′ aᵢ − Bᵢ″ aᵢ²
    x″ = (Lᵢ − Lⱼ) / d.

Project edge vectors with Qᵣ = I − XX⁺ for the unsigned incidence X of K6. Define u = Qᵣ y, v = Qᵣ x′, c = Qᵣ x″/2. Compare u + λv and u + λv + λ²c. Main uses cubic splines, alt direct endpoint transport, shape PCHIP, coarse every second gain knot. Each forecast uses derivatives of gain interpolants, while the actual continuation refits bank splines on blended knots. The two operations need not commute. Forward finite differences with step .005 on the target grid test these derivative approximations separately. In the full run the coarse target has v105 density and the coarse forecast has half that density.

## Orthogonality and the gap

For the linear model each component is vₑ(λ − zₑ) with zₑ = −uₑ/vₑ. Set wₑ = vₑ²/Σ vⱼ². Let μ and σ² be the weighted mean and variance of the predicted zeros. Direct expansion yields

    ‖r(λ)‖² / ‖v‖² = (λ − μ)² + σ²
    u · r(λ) / ‖v‖² = μ² + σ² − λμ.

For μ > 0 and nonzero dispersion the minimum is at μ, the collective turn is at μ + σ²/μ, and the turn RMS divided by the initial RMS equals σ/μ. These are exact identities of the affine model. Predictive content comes from using the initial derivatives to forecast a separately continued curve. With zero dispersion all zeros coincide and the vector passes through zero. The dashboard control rescales the centered zeros with v fixed. This preserves the projected subspace. The gap scales with squared spread and the relative turn amplitude scales with spread.

For the quadratic model solve the component polynomials, u · r(λ) = 0 and r(λ) · r′(λ) = 0. Require unique simple interior forecast roots and a positive second derivative of the squared norm at its minimum. The primary metrics are order inversions among 105 comparisons, timing RMS, gap error and transverse share error. No arbitrary pass threshold or confidence level is imposed. The routes share data.

## Files

forecast.csv contains the frozen table. events.csv and scores.csv compare forecasts with continuation. checks.csv tests geometric and numerical consistency. profile.csv records the main path, including a zoom near the minimum. fresh.csv and solver.csv report new solves only. csv_dictionary.json specifies keys, signs, units, filters, sources and missing-value handling. scripts/schema106.py rebuilds it. The generator scripts/report106.py uses scripts/template.html and Plotly.js 2.30.0. Inputs preserve v105 results and v104 matrix provenance, with their original scripts, reports and manifests. The root source hash list covers the complete bundle except itself. The v105 measured manifest authenticates the selected transition tables and is a provenance reference for its original larger archive.
