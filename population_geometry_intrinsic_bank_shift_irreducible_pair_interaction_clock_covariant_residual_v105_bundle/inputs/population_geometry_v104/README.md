# Population Geometry v104 — Equal-Sum Pair Discrimination, Additive Crossing Geometry & Intrinsic Bank Shift Audit

Ivan Salines · Population Geometry

Open preflight/run/population_geometry_v104_equal_sum.html. The upper-root field measurements for E and F are deliberately absent until the physical run. The bundled quick output replays A–D and exercises a small synthetic field fixture in a separate directory. No synthetic measurements enter scientific contrasts.

## Server execution

From a clean directory containing the ZIP, use Linux with extended precision long double, Python 3.13 or a compatible environment with requirements.txt, assertions enabled, Bash, sha256sum, zip and unzip. The parent data are included. Keep the extracted directory name.

    B=population_geometry_equal_sum_pair_discrimination_additive_crossing_geometry_intrinsic_bank_shift_v104_bundle
    unzip "$B.zip"
    PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"

Return population_geometry_v104.log and the ZIP ending in _v104_sendback.zip. Expect V104 SOURCE messages during each of three 24-source field banks and V104 MATRIX for six banks. The full run produces 1494 finite observations. Read V104 PRIMARY RESULT and the final status. A review result needs inspection even when packaging succeeds. Append --preflight for the quick 128-observation run, which uses separate paths. Preserve the source ZIP alongside the compact sendback. Existing paths are protected from overwrites.

From the same directory, regenerate only the plots and report with python "$B/scripts/export_v104.py" population_geometry_v104. Run python "$B/scripts/test_pipeline.py" for the small six-label software fixture. Optional node "$B/scripts/check_board.js" population_geometry_v104/population_geometry_v104_equal_sum.html checks callback logic with a Plotly stub. The board embeds Plotly.js 2.30.0 and requires no network.

## Frozen predictions

A through D have δ = .006, .009, .018, .036 respectively. E and F have δ = .012 and .015. Only the six old crossings from the checked v103 full sendback enter the fits. design.py reproduces the three frozen CSVs before field generation. The original matrix observations enter from the authenticated v103 archive. Embedded manifests from earlier releases refer to their own archives. SOURCE_SHA256.txt covers this release.

For s = δᵢ+δⱼ and q = δᵢ²+δⱼ² the models use (1,s), (1,s,s²) and (1,s,q). Compare signed offsets of the first pair minus the second. Equal s implies an exact zero prediction for any function of s alone. The additive quadratic predicts the fitted q coefficient times the difference in q. For each fixed sum this is equivalent to half the coefficient times the difference in squared separations. The primary contrast is BC − EF on h. AC − BF and AF − BE plus weighted-clock alignment are secondary. All three share bank data. These are deterministic numerical predictions, without sampling p-values. The target contrasts use the fitted predictions of both edges. An absolute prediction for EF alone tests a different question.

## Field and matrix provenance

The v58 archive was authenticated over 213 entries. The included case table and W4_Q1269/base/field_and_translation.npz are checked again against the frozen manifest. To rebuild the subset from a complete archive use python "$B/scripts/field_v104.py" /path/to/v58_sendback.zip. The v71 frozen fold reference and v84 matrices fix the geometry. The physical run builds the reference problem for Q 1269, base, frozen_trace, regular_orthogonal_odd at dz/4. It obtains a free fold, solves both branches for each prescribed p deficit and projects 24 normalized sources onto the full basis. The six channel slice is taken at z 14. Whole-region complement and target Gram matrices use channel 1, zero-based. Check physical residuals and combined-source superposition below 1e-7. The bank B replay compares all three matrices to v84 at relative tolerance 1e-6. A,C,D use archived matrices. E and F require fresh solves. The field fixture tests only the source path and has no physical interpretation.

Each bank starts with the v103 B seed for local Newton correction of the release maximum. The regular and aligned hard branches, jet and clock code come from v102 and v103. Reference weights require two simple ordered roots on the unit interval and the upper root above .5. Check finite routes and old-bank position replay at absolute 1e-7. The v103 archived radius can differ slightly from a new turning solve. This is screened by the replay. No independent continuum, global branch or finer physical-mesh claim follows from these controls.

## Pair diagnostics and decision rules

At gain h solve for the upper weight α. Use Bₕ=(α−a−vh)/h² with each bank's release weight a and drift v. The view hh aligns these values on gain h from .001 to .032. The view th aligns the same Bₕ on weighted length t from .00101 to .032. For t, the weight at the solved endpoint is held fixed along the integral. The full gain step is .000125. The quick step is .001. The curves CSV is for plotting only.

Isolate roots of pairwise cubic spline differences on the union of knots. Require a sign change between two probes up to 1e-6 away with gaps above 1e-13. Compare to doubled spacing, a direct vector route with lower quadrature order, and PCHIP. Recheck all six named gain crossings by Brent refinement inside ±.0001 using fresh endpoint solves, xtol 1e-11. The contrast tolerance is max(1e-9, five times the largest absolute deviation from the main contrast among these controls). Multiple or missing roots need review. A resolved difference must exceed this tolerance. Among resolved cases the smaller absolute prediction error must win by more than the tolerance, otherwise the comparison is indeterminate. This sensitivity diagnostic does not bound shared physical discretization errors. A tangent without reversal is outside the event definition.

The three frozen models are scored on nine unseen edges, including eight mixed and one new-new edge. Separately fit one contribution uᵢ per bank on all 15 crossings using xᵢⱼ ≈ uᵢ+uⱼ. This fixes the intercept by splitting it equally. Compare centered contributions, leave-one-pair residuals and the discrepancy among the three complementary sums for each of 15 quartets. A small discrepancy supports approximate additivity on this sample. The fitted uᵢ depend on observable, scale and graph selection. They do not prove an intrinsic physical quantity. Equal-sum discrimination alone cannot establish additivity. Numerical scores are suppressed for a view lacking a unique crossing for every edge.
