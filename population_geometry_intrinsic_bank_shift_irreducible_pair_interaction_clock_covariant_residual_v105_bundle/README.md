# Population Geometry v105 — Intrinsic Bank Shift, Irreducible Pair Interaction & Clock-Covariant Residual Audit

Ivan Salines · Population Geometry

Open preflight/run/population_geometry_v105_clock_residual.html offline. The slider replays measured v104 knots, aligned again along the indicated clock. Read preflight/run/SCIENTIFIC_REPORT.md for numerical results. The packaged HTML contains Plotly.js 2.30.0 and requires no network connection.

## Reproduce

Use a fresh Linux directory with Bash, Python 3.13 or compatible Python, extended long double, the packages in requirements.txt, sha256sum, zip and unzip. Keep the directory name. Run from outside the bundle.

    B=population_geometry_intrinsic_bank_shift_irreducible_pair_interaction_clock_covariant_residual_v105_bundle
    unzip "$B.zip"
    PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"

Return population_geometry_v105.log and the ZIP ending in _v105_sendback.zip. Append --preflight to the wrapper to rerun the light checks in a separate output directory. It verifies source hashes, limits BLAS threads and refuses to replace output. The Python entry point requires the other modules and data from this bundle. Run node "$B/scripts/check_board.js" population_geometry_v105/*.html to exercise the plotting callbacks without rendering. The source manifest covers the bundle except itself. The return archive omits inherited inputs. Keep the original ZIP with the return archive for reproduction.

## Data and scope

The v104 sendback in inputs/population_geometry_v104 is verified against its pinned output manifest. Its scripts and report document the upstream field calculation. The runnable lineage uses scripts/ and parent/ with A,C,D from the archived bank and Gram tables and B,E,F from v104 NPZ matrices. We retain W4, Q 1269, z 14, target channel 1, base, and the original spatial discretization. Deficits A,B,C,D,E,F are .006,.009,.018,.036,.012,.015 respectively.

The quick analysis uses 249 authenticated samples per bank and separately solves h = .001, .012 and .032 in each bank. The server repeats all 497 upper-root solves per bank at spacing .0000625, including all 249 parent knots and 248 new midpoints. It refits the release weight and drift. Both modes check endpoint route and v104 replay discrepancies below 1e-7. The full run uses 101 blend points instead of 41. It refines gain sampling only. The physical matrices and field mesh are shared.

## Geometry

1. Keep Bᵢ(h) = (αᵢ(h) − αᵢ(0) − vᵢ h)/h². The weighted length tᵢ(h) holds the endpoint weight fixed during integration. Align each bank on xᵢ = (1−λ)h + λtᵢ(h) and recompute each intersection. The blend uses the numerical normalization inherited from v104. It is an interpolation convention. At λ = 0 search [.001,.032], otherwise [.00101,.032]. The v104 piecewise polynomial root test requires one interior sign-changing root per pair with slope magnitude above 1e-6. Tangencies are excluded. Compare cubic, direct transport, PCHIP and every second knot. The latter is the v104 node density in the full run.
2. Let X have one row per unordered pair with a one for each incident bank. Fit b = X⁺y without a separate intercept. P = XX⁺ has rank six and Qᵣ = I − P has rank nine. Report b, b minus its mean, and r = Qᵣy. All incident residuals sum to zero at each bank. A common offset changes each b by half the offset. Compare the three perfect-matching sums per quartet. Refit after deleting each bank and recenter on the remaining banks. Intrinsic here means stable to the listed tests. Irreducibility is relative to the additive subspace on a specified scale.
3. For each blend, construct T from the arithmetic mean of the six xᵢ at each common gain knot. Interpolate monotonically on the tested interval and check its derivative. Let H denote the 15 gain crossings, y the new crossings and G = T⁻¹(y) componentwise. Use the same T for all edges. The raw decomposition is

       Qᵣ y = Qᵣ T(PH) + Qᵣ [T(H) − T(PH)] + Qᵣ [y − T(H)].

   These terms measure common warp on a purely additive graph, transport of the gain residual, and differential realignment. In gain units QᵣG = QᵣH + Qᵣ(G − H). Both identities are checked at 1e-14 absolute tolerance. The inverse precedes projection. Also substitute each bank clock as a shared reference at λ = 1. Covariance is conditional on the specified transport. It does not imply invariance under arbitrary nonlinear reparameterizations.
4. Scan the signed cosine against QᵣH. Refine each sampled sign bracket by Brent's method on the raw dot product. This detects a direction change. It need not give a vanishing norm. Very narrow unsampled pairs of zeros could escape the scan. The slider snaps to sampled points. The report gives the refined location.
5. Compare ordinary additivity to a seventh regressor δᵢδⱼ and a competing common clock f(y) = y + ky². Choose k by minimizing the squared norm of Qᵣ f(y), check monotonicity on [0,.032], and repeat all fits without each held-out edge. Invert the training clock before scoring its prediction on the original scale. The mean clock in step 3 is defined from bank data independently of this exploratory fit. A quadratic coordinate can manufacture a product through (bᵢ + bⱼ)². Similar projected directions limit discrimination. Held-out edges share banks with the training data.

## Files and interpretation

csv_dictionary.json describes all 16 generated tables, keys, units and conventions. scripts/schema105.py rebuilds it using the packaged headers. run_report.json includes versions and counts. fresh and solver describe new computations. replay and sensitivity compare crossing and residual routes. edges, shifts, metrics, quartets and deletions describe the projection. sweep, path, turns, transport and references describe the clock experiment. quadratic and held_clock document model competition. The returned report and HTML are generated by scripts/report105.py and template.html. The internal v104 directory has its own catalogue.

The resolved flag compares magnitude to the largest deviation from the main route across the three alternative routes. This is a deterministic sensitivity screen. It gives no confidence interval, no field error bound and no extrapolation to unsampled banks. Crossings here refer to the upper-root gain remainder only.
