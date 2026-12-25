# Population Geometry v100 — Weighted Arclength Reference, Quartic Zero-Locus & Fifth-Order Residual Audit

Ivan Salines · Population Geometry

## What survives at a quartic zero?

The four frozen matrix cases reproduce the six reference weights from v99 to within 2.1 × 10⁻¹³. At each weight the fourth coefficient of a velocity transport gap vanishes and a signed fifth-order correction remains after subtracting the quadratic and cubic terms. The transport gap itself still has a positive quadratic leading term. A change of reference alters how fast the same two paths are traversed.

| Q | z | δ | α at C₄ = 0 | C₅ | Initial drift | Small-h slope | Accepted fits | Dominance |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 216 | 10 | .006 | .639817405 | −5850.172 | −3.06890 | 5.00189 | 5/6 | 5/6 |
| 216 | 14 | .006 | .641280811 | −4231.764 | −2.61240 | 5.00234 | 4/6 | 4/6 |
| 1269 | 14 | .006 | .254246034 | +1339.625 | +1.04795 | 5.00026 | 4/6 | 4/6 |
| 1269 | 14 | .006 | .910235926 | −20.770 | +.01625 | 5.02620 | 3/6 | 0/6 |
| 1269 | 14 | .009 | .254827544 | +1325.061 | +1.05070 | 5.00025 | 4/6 | 4/6 |
| 1269 | 14 | .009 | .910774273 | −28.953 | +.02296 | 5.01830 | 3/6 | 0/6 |

At Q = 1269 and δ = .006 the upper quartic zero lies only .00157715 above the nearest quintic zero. The four signed contributions at the quartic zero are −876.05656, +41.98808, +141.72664 and +671.57145. The magnitude retained by their sum is 1.200% of the sum of magnitudes. At δ = .009 the separation is .00223590 and the retained fraction is 1.702%. The separation exceeds the combined finite-fit shifts in both cases. No simultaneous zero is resolved in this set.

The sixth term explains why the upper roots require a second measurement. Its magnitude equals that of the fifth at estimated weighted lengths .003969 and .005733. Ordinary extrapolations can recover C₅, while the slope across an entire ordinary window can already be too steep for fifth-order dominance. The small-h slopes above come from a separate 44-digit replay. At the two roots of each Q = 1269 case, C₅ and the slope of C₄ both reverse sign. As a result, both moving zeros initially drift toward larger α.

The included matrix run uses all four selected cases. The synthetic run also includes field checks. A new reconstruction of 64 physical fields from v58 is the server stage. Those fields sample the branch responses, while the transport derivatives and local power laws are tested in the matrix calculation. The results are local to the fixed radii and branches in these data. They do not establish global optimality, a universal weight or an extra physical mode.

## Server run

Work from the directory containing the physical parent folder population_geometry_v58. Keep the extracted folder name. The selected Python installation must supply NumPy, SciPy, pandas and Matplotlib. See requirements.txt. Plotly is used only for exporting interactive figures. Keep Python assertions enabled. Use Bash, unzip and GNU sha256sum.

    B=population_geometry_weighted_arclength_reference_quartic_zero_locus_fifth_order_residual_v100_bundle
    unzip "${B}.zip" && PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"

The wrapper uses OPENBLAS_NUM_THREADS=1, checks the source manifest, writes population_geometry_v100 and population_geometry_v100.log, then builds the compact return ZIP. Set V58_PARENT to specify a different v58 location. If present, population_geometry_v84 and population_geometry_v99 are authenticated against the frozen references. The supplied snapshots cover the matrix run when those folders are absent. Existing results are preserved. For a rerun choose a fresh working directory with the original parent path.

Look for V100 MATRIX PASS 4 banks 6 roots and V100 INDEPENDENT PASS with 64 rows. V93 INDEPENDENT lines come from the reused field solver. Return the log and the archive ending in _v100_sendback.zip. The archive includes the run, log, generators, inputs and manifests. The large v58 field parent stays on the server. The prebuilt board and figure can be regenerated. The return archive records both the original and the reduced source manifest.

### Separate commands

The commands below are alternatives to the wrapper. The first uses only the bundled matrix inputs. The second runs the complete synthetic calculation including 16 field checks and creates a distinctly named synthetic return ZIP. Neither requires v58.

    export PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1
    bash "$B/scripts/run_on_server.sh" --out-dir matrix_v100
    bash "$B/scripts/run_verified.sh" --self-test

For manual control of a full run, supply the parent paths directly. The v84 and v99 options can be omitted to use the included snapshots.

    set -o pipefail
    bash "$B/scripts/run_on_server.sh" --parent-v84 population_geometry_v84 --parent-v99 population_geometry_v99 --parent population_geometry_v58 --verify --out-dir population_geometry_v100 2>&1 | tee population_geometry_v100.log
    bash "$B/scripts/make_sendback.sh" population_geometry_v100 population_geometry_v100.log

If only the field stage needs to be resumed, use the completed matrix output with its original manifest and no independent_checks.csv, then run the packaging command above.

    "$PYTHON_BIN" "$B/scripts/verify_population_geometry_v100.py" --parent population_geometry_v58 --out-dir population_geometry_v100 2>&1 | tee -a population_geometry_v100.log

### Interactive board

Open the preflight HTML in a browser. The default case is Q = 1269, z = 14, δ = .006 at the upper zero. The slider follows both polynomials. The lower plots stay at the selected quartic root, where the residual is fifth order. Switch to the full interval to see the other zeros. The evidence menu keeps synthetic results separate.

The standalone generator is identical to scripts/export_v100_weighted_arclength.py. It validates the run manifest, row counts, polynomial coefficients, four-term split and drift identity. It reads a v100 output folder or the return ZIP. An installed Plotly runtime, a system plotly.js or --plotly-js PATH provides the offline library. The included HTML embeds Plotly.js 2.30.0. PNG export uses Matplotlib 3.10.8 in this preflight. The optional Node check tests the callbacks and numerical arrays using a replacement renderer.

    python3.13 "$B/scripts/export_v100_weighted_arclength.py" --input "$B/preflight/matrix" --synthetic "$B/preflight/synthetic" --output board.html --figure summary.png --csv roots.csv
    node "$B/tests/check_v100_board.js" board.html
    python3.13 "$B/scripts/export_v100_weighted_arclength.py" --input population_geometry_v100 --output population_geometry_v100_weighted_arclength_measured.html

## Quantity, branch equations and conventions

Write h = η − η₀ for a positive increment of normalized gain at fixed Euclidean perturbation radius e. The bank uses 24 source coordinates. The target slice gives a normalized row u. The whole complement and target Gram matrices are G and F. With leakage ratio ρ and a fixed spectral scale L₀ at release, set N = (G − ρ²F)/L₀. Write c for the source, d for the perturbation, v for the oriented hard eigenvector. The systems are

    N(c+d) = τd
    τd = μc + βu                         regular
    τd = μc + βu + λv                    aligned hard
    c·c = 1,   d·d = e²,   c·d = −e²,   u·c = η₀ + e + h
    Nv = τv,   v·v = 1                    aligned hard

The common release solves the hard system with λ = 0 and free gain. The sign convention is v·u > 0 and d·v > 0. Continuation requires a separated top eigenvalue and positive regular multiplier excess for positive h. Solving each system as a power series gives ordinary Taylor coefficients including inverse factorials. At orders 1 through 5, set the new coefficient to zero, collect the residual of that degree, then solve with the release Jacobian against its negative. Each Jacobian has size 52 or 77. The calculation separately checks its explicit form, the undivided leakage equation, unit length and hard orthogonality.

Let r(h) and q(h) be the regular and aligned hard endpoints d/e on the unit sphere. Their release point is p. For the hard velocity q′(h) compare parallel transport along the short geodesic q → r with transport along q → p → r. The gap per unit gain is

    Dₕ = ‖PT(q → r)q′ − PT(p → r)PT(q → p)q′‖ = 2 sin(Ω/2) S
    PT(x → y)w = w − [(w·y)/(1+x·y)](x+y).

Ω is the unsigned area of the spherical triangle. S is the length of the projection of PT(q → p)q′ onto the plane of the two tangent chords at p. The audit expands this expression using a two-vector Gram determinant and independently expands the transported vector difference. These routes share the branch coefficients. A common orthogonal rotation tests frame invariance.

## Weighted arclength

Choose α in [0,1] as the weight on the hard branch in the product metric. Normalize each speed by its own value at release. The resulting progress variable t satisfies

    t(0) = 0
    (dt/dh)² = (1−α) ‖r′(h)‖² / ‖r′(0)‖² + α ‖q′(h)‖² / ‖q′(0)‖²
             = 1 + 2g h + E h² + F₃ h³ + O(h⁴).

The endpoints α = 0 and α = 1 use regular and hard normalized arclength respectively. The initial slope is one, with no physical time conversion. The transported vector is always the hard velocity in the chosen coordinate, so Dₜ(t) = (dh/dt) Dₕ(h(t)). Write Bⱼ for the coefficients of Dₕ and Cⱼ for those of Dₜ. The inverse expansion and coefficient laws are

    t = h + a h² + b h³ + c h⁴ + …
    a = g/2,   b = (E−g²)/6,   c = (F₃−gE+g³)/8
    h = t + k t² + m t³ + n t⁴ + …
    k = −a,   m = 2a²−b,   n = −5a³+5ab−c
    C₂ = B₂
    C₃ = B₃ + 4k B₂
    C₄ = B₄ + 5k B₃ + 5(k²+m) B₂
    C₅ = B₅ + 6k B₄ + (6m+9k²) B₃ + (6n+12km+2k³) B₂.

Here a, b and c denote scalar clock coefficients. Since g, E and F₃ are affine in α, C₄ has degree at most two and C₅ at most three. Polynomial roots in the unit interval are computed directly. The display grid of 401 weights has no role in selecting them. The solver tags multiple, boundary and numerically zero polynomials. The drift test requires simple interior quartic roots.

The audit also inverts the speed series degree by degree and recomputes both paths in t. Denote the area and projected-speed coefficients in this coordinate by Aⱼ and Sⱼ. Then

    C₅ = A₅S₀ + A₄S₁ + A₃S₂ + A₂S₃.

At sixth order, area includes −A₂³/12 from the arctangent. The gap includes a further −A₂³S₀/24 from the sine. This control estimates the local equality length |C₅/C₆|. Higher orders can change a finite-length comparison.

## Residual and moving zero

Define R(t,α) = Dₜ − C₂t² − C₃(α)t³. Then R/t⁴ = C₄(α) + C₅(α)t + O(t²). For a simple quartic root α* the nearby finite zero α(h) of R has

    dα/dh at h = 0   =   −C₅(α*) / C₄′(α*).

The derivative of C₄ is with respect to α. In this expression dt/dh equals one at the origin for every weight. Each positive h is held fixed while scanning α, including the α dependence of t. The solver brackets signs at 257 weights and refines roots with Brent's method. It compares root counts and pairs sorted roots locally. A finite sign scan can miss a tangency or two unresolved crossings.

## Finite comparisons and decision criteria

Each case uses 45 gain offsets from .00005 to .008. The finite solves start from the common release and use the explicit Jacobian. The high-order Taylor coefficients never seed the finite solves. Gauss–Legendre quadrature uses orders 6 and 10. A centered five-point difference tests velocities. Alternative spectral solves test both endpoints at seven offsets, including the three v99 probes. Each bank uses 940 pairs of cached solves in this preflight.

The six overlapping gain windows have lower edges .00020, .00040, .00080, .00125, .00160 and .00200. Upper edges are four times the lower edges. Fits use scaled coordinates. The thresholds below are numerical screening choices for these cases.

- The ordinary residual floor is the largest of 5 × 10⁻¹⁵, the direct versus area residual difference, the 6 versus 10 node difference, the finite-difference velocity effect and 100 machine epsilons times |Dₜ|. A window is resolved when |R| exceeds ten times its floor at every point.
- Two quadratic fits of R/t⁵ against t extrapolate C₅ from the two transport routes. A cubic fit of R/t⁴ frees its intercept and estimates C₅ as its slope at zero. The fifth-order fit requires resolution and all three relative errors below 2%.
- A quadratic fit of [α(h) − α*]/h against h estimates the limiting drift. Its relative error must be below 3% in a resolved window.
- Fifth-order dominance additionally requires the log–log slope of |R| against t to lie within .15 of five and max |C₆t/C₅| below .25.
- A separate sign scan of the free intercept and slope locates both sets of zeros in each window. The separation screen compares the analytic spacing with the sum of the largest shifts observed for the two orders across that case. These overlapping fits provide a sensitivity check without statistical confidence bounds.
- The small-h control uses 44 decimal digits on the same input matrices. Fixed double-precision Jacobians precondition corrections until the decimal equation residual is below 10⁻³⁶. Interpolation uses 13 and 17 nodes including release with spacing .000025. The calculation differentiates endpoint interpolants, integrates the speed interpolant, transports the hard velocity and fits Dₜ/t² on the positive nodes. The lower coefficients are inferred from those samples. The test weight still comes from the analytic root.
- At each common positive node the decimal floor takes the largest of 10⁻²⁸, the change in R between interpolants and |C₄′| × 10⁻¹⁰ t⁴. The seven nodes from .00005 through .00020 must all exceed ten times this floor with slope within .15 of five. Both C₅ estimates must agree within .1% and both absolute C₄ estimates must be below 10⁻⁶. This extra precision reduces arithmetic cancellation. It cannot restore information absent from the source matrices.
- A root is classified as fifth_resolved when at least two ordinary windows pass each of the fit and drift tests, the decimal control passes, the series discrepancy and absolute C₄ are below 10⁻⁷ and |C₅| exceeds 10⁻¹⁰ times the greater of one and the sum of absolute contributions. Dominance and zero separation are reported separately. A consistent bank also requires all root counts to agree, Jacobian condition numbers below 10¹⁰ and the implementation and parent cross-checks below 10⁻⁷.

The analytic controls include two great circles with a known quartic zero at .6 and either C₅ = −.7 or a simultaneous zero. Other controls cover common reparameterization, a repeated root, an endpoint root, degenerate tangent directions and the analytic sixth-order coefficient of an orthogonal pair of unit great circles.

## Field verification and provenance

The physical verifier uses the v58 fields, the archived v71 folds and the v93 response solver. For each of four cases, four gain offsets (.00125, .0025, .00425 and .006) and two branches, it reconstructs the nominal and perturbed fields. This gives 64 comparisons and 384 channel signs. Acceptance thresholds are 10⁻⁷ for the physical residual, 10⁻³ for the absolute leakage difference and 10⁻⁶ for the scaled six-channel error. Exact sign agreement is reported separately, including zeros. The synthetic version gives 16 comparisons and 96 signs.

The measured inputs are the selected v84 transfer and Gram matrices, the v96 release seeds, the v98 snapshot and the verified v99 output with its 48 earlier field checks. The measured v99 root comparison file supplies a reference check only. The v99 output manifest has SHA-256 7f9e6e9616de400cf1bcd8440700cb9f8d9df73221918ce20721afc02b8b14eb. Historical scripts and documentation retain their original version numbers. The included matrix run used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and pandas 2.2.3. Per-run versions and the platform long-double epsilon are recorded in run_report.json. Small differences across BLAS or floating-point implementations are possible.

## File guide

| File or directory | Purpose |
|---|---|
| scripts/inspect_population_geometry_v100.py | Validates parents, runs both branches, cross-checks v99 and assembles the outputs |
| scripts/endpoints_v100.py | Release, explicit Jacobians, finite solutions, quadrature and geodesic transport |
| scripts/quintic_v100.py | Taylor systems, area, projection, vector route, inverse clock, root classification and exact controls |
| scripts/finite_v100.py and scripts/decimal_v100.py | Finite-window tests, moving zeros and small-offset replay |
| scripts/verify_population_geometry_v100.py | Independent field reconstruction using the selected parent |
| scripts/report_v100.py and scripts/export_v100_weighted_arclength.py | Run-specific scientific report, offline board, CSV and PNG export |
| preflight/matrix and preflight/synthetic | Separate run reports, tables, dictionaries and output digests |
| V100_CSV_DICTIONARY.json | Machine-readable schema, generator, source, keys, units, sign, missing values and filters for every v100 CSV. The root csv_dictionary.json is historical. Each v100 run carries a current copy. |
| banks, branch_checks and jets | Bank polynomials and diagnostics, branch constraints and 24 endpoint coefficients at each order |
| weights, coefficient_zeros and roots | Display grid, all polynomial zeros and per-quartic-root tests |
| profiles, quadrature and moving_zeros | Finite response, quadrature weights and squared speed ratios, finite crossings |
| finite, windows, decimal_samples and zero_fits | Root-specific residuals, fit decisions, small-offset evidence and free coefficient zero locations |
| vectors and independent_checks | Source and perturbation witnesses and optional field results |
| SOURCE_SHA256.txt and output_sha256.txt | Relative-path source and run checksums. Verify from the corresponding directory with sha256sum -c. |
