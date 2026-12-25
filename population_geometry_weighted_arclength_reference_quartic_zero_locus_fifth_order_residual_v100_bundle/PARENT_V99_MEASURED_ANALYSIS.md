# Population Geometry v99 — Analytic Quartic Transport, Projected-Speed Curvature & Area–Velocity Coupling Audit

Ivan Salines · Measured return and supplementary reference analysis

## What the server checked

The physical run covers four fixed-radius cases. Per case it reconstructs the nominal and perturbed fields for both endpoints at three gain increments, h = 0.0003, 0.0015 and 0.004. This gives 48 field checks. Each of the 288 signed slice predictions has the same sign as its reconstructed value. The three diagnostics use different units and limits.

| Diagnostic | Maximum | Limit |
|---|---:|---:|
| Physical equation residual | 1.119 × 10⁻¹⁰ | 10⁻⁷ |
| Absolute leakage discrepancy | 7.912 × 10⁻¹¹ | 10⁻³ |
| Scaled six-channel discrepancy | 1.982 × 10⁻⁹ | 10⁻⁶ |

The measured log matches the copy in the return ZIP byte for byte. All 341 members listed in the return manifest passed verification. The supplied source subset agrees with the original v99 source hashes. The generator verifies the pinned archive manifest, checks the source, run and selected parent manifests and matches each field input to its source vector. It recomputes the signed comparison and leakage differences from the stored values. The physical solver itself ran on the server.

The maximum relative preflight-to-server change in the gain quartic is 3.11 × 10⁻¹⁴. The maximum difference between the two analytic routes on the server is 1.75 × 10⁻¹⁴ relative, rounded upward. Both use the same endpoint derivatives. For Q = 216 at z = 10, one forward difference test at step 0.00015 changed from fail to pass. This case now has five accepted steps out of six. The other three have three each. All meet the original threshold of two. Two of four overlapping windows pass the gain test and one passes the hard-arclength test per case. The latter is h from 0.0002 through 0.002. This supports a local interpretation.

## Measured v99 result

The nonnegative rate gap D compares parallel transport of the hard velocity along the direct geodesic between the two endpoints with the route via their common release. On the unit perturbation sphere D = 2 sin(Ω/2) S, where Ω is the unsigned area of the short geodesic triangle and S the norm of the hard velocity component in the transported plane. Coefficients include inverse factorials. When the normalized gain increment is h, the leading term C₂ h² is positive. The fourth term has coefficient C₄ = A₄ S₀ + A₃ S₁ + A₂ S₂.

In gain, the area share runs from 18.8403% to 19.1708% across these cases. At z = 14 and δ = 0.006 the mixed term goes from 474.539 to 435.509 between charges, while its share rises from 21.71% to 41.30%. The projected-speed term accounts arithmetically for 77.60% of the decline in C₄.

Under normalized hard arclength the full hard speed is constant. The mixed term vanishes by construction. The remaining projection loss is negative in every case. At z = 14 and δ = 0.006 the area term changes from −274.1235 to +132.8856, while the speed term changes from −4.3699 to −2.4359. This local sign difference belongs to a fourth-order correction to a positive gap. Release gains and radii vary with case.

## Supplementary reference test

This analysis was added after the server run. It holds the two paths and the choice of transported velocity fixed. It changes the parameter that measures progress along both paths. R and H denote the regular and hard endpoint derivatives per unit gain. Normalize each speed separately by its release value. For a dimensionless weight α in [0,1] use the positive square root in

    (dt/dh)² = (1−α) ‖R(h)‖² / ‖R(0)‖² + α ‖H(h)‖² / ‖H(0)‖².

At α = 0 the parameter follows the regular endpoint. At α = 1 it follows the aligned hard endpoint. At α = ½ it gives equal weight to the two normalized squared speeds. The gain h is a distinct baseline. The weight does not change the perturbation radius or interpolate between charges.

For a unit endpoint p + u₁ h + u₂ h² + u₃ h³ + … the squared speed divided by its value at release has coefficients

    1 + 2g h + l h² + …
    g = 2(u₁·u₂)/‖u₁‖²
    l = (4‖u₂‖² + 6u₁·u₃)/‖u₁‖².

Write G and E for the weighted means of g and l. They are affine in α. The inverse coordinate h = t + k t² + m t³ + … has k = −G/2 and m = (4G² − E)/6. Both paths use this same inverse. D is the norm of a velocity difference, so the rate changes by dh/dt. Expanding Dₜ = (dh/dt) Dₕ(h(t)) gives

    C₂(α) = C₂
    C₃(α) = C₃ − 2G C₂
    C₄(α) = C₄ − (5/2) G C₃ + 5 C₂ [(11/12) G² − E/6].

The quadratic dependence on α follows from the coordinate choice. The number of roots in [0,1] and their locations use the measured endpoint coefficients. At a root the fourth coefficient vanishes and the lower orders generally remain. The generator also recomputes this polynomial by changing the area and projected-speed expansions separately.

| Q | z | δ | C₄ in gain | Regular | Equal | Hard | α at zero |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 216 | 10 | .006 | 2634.99 | 2514.20 | 328.35 | −276.36 | .63982 |
| 216 | 14 | .006 | 2185.61 | 2005.81 | 275.79 | −278.49 | .64128 |
| 1269 | 14 | .006 | 1054.47 | 450.98 | −196.46 | 130.45 | .25425 and .91024 |
| 1269 | 14 | .009 | 1041.09 | 446.22 | −193.63 | 127.83 | .25483 and .91077 |

## Finite-offset comparison and limits

The v97 finite table in the return archive provides both speeds and the transport gap. For b = h/hmax use a cubic fit of (dt/dh − 1)/b. Integrate the fitted rate from zero, rescale the observed gap, subtract the transformed analytic quadratic and cubic terms, divide by t⁴ and extrapolate with a quadratic intercept. The fit receives neither C₄ nor the analytic zero locations. A 0.01 grid in α locates sign brackets, then bisection refines them. The four gain ranges are 0.0002–0.002, 0.0002–0.003, 0.0002–0.004 and 0.0005–0.004. They include four to six points each. All recover the same root counts. The largest absolute shift from an analytic zero is 0.001617. The largest relative discrepancy at weights 0, ½ and 1 is 0.954% or less.

These are correlated numerical checks using common release information. The ranges measure sensitivity to the fitting window. They provide no confidence intervals. Close to a root the fourth-order signal becomes small and relative errors lose meaning. The roots have no interpretation as a physical reversal threshold. A denser test near each zero with independent branch solves would assess finite precision and the next nonzero order.

## Reproduce the deliverables

The included sendback and log are the original inputs. Its internal bundle contains the numerical scripts, data snapshots and manifests. The outer generator reads the CSVs directly from the ZIP without executing archived code. For a rerun of the original physical verification see the original README inside the return archive and use the external v58 field parent.

Run from this directory with Python 3, NumPy, Plotly and Matplotlib installed. A local plotly.js distribution can replace the Plotly package through --plotly-js. The PNG is optional with --no-figure.

    python3 population_geometry_v99_quartic_measured_generator.py --log population_geometry_v99.log
    node check_board.js population_geometry_v99_quartic_measured.html

The Node test checks the callbacks and chart traces using a stub renderer. The delivered HTML embeds Plotly and opens offline. The PNG summarizes the reference test. The measured server used Python 3.13.18, NumPy 2.4.1, SciPy 1.17.1 and pandas 3.0.3. See versions.json for the reporting environment.

The CSV has four rows, one per bank. See csv_dictionary.json for units, keys, signs and sources. Verify the untouched outer bundle using sha256sum -c SHA256SUMS.txt before regenerating outputs. Matplotlib and Plotly versions may change rendering bytes.
