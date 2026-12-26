# Population Geometry v101 — Moving Zero-Locus Curvature, Sixth-Order Coupling & Drift Universality Discrimination Audit

Ivan Salines · Population Geometry

Open the offline HTML in preflight/run. The default is the upper Q 1269 zero at δ = 0.006. See SCIENTIFIC_REPORT.md there for the results and transfer.csv for both transfer directions. All inputs are local.

## Reproduce

Extract the ZIP and from the directory **containing** the extracted folder run

    B=population_geometry_moving_zero_locus_curvature_sixth_order_coupling_drift_universality_discrimination_v101_bundle
    PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"

Use a fresh directory, Linux x86-64 with extended precision long double, Bash, sha256sum, zip and the packages in requirements.txt. The wrapper checks hashes and builds a compact sendback with the log, results, code and input manifest. Retain the source archive with it. For a quick four-offset check use the same command with --quick. Full mode is already included in preflight/run. Run node scripts/check_board.js with the full HTML path to verify callbacks. The optional visual HTML test takes the HTML path and requires Playwright and /usr/bin/chromium. Plotly.js 2.30.0 is bundled from the v100 board. No field parent is needed.

## Question and coordinates

Can the initial drift or the bending of a moving zero transfer between banks? Let h be positive gain offset from the frozen release. For regular r and aligned hard q let t(0)=0 with dt/dh the square root of the weighted mean of their squared speeds, each normalized by its own initial squared speed. The weight on q is α. Divide the gain velocity transport gap by dt/dh to obtain D. The tracked residual is

    F = (D − C₂ t² − C₃(α) t³) / t⁴ = C₄(α) + t C₅(α) + t² C₆(α) + O(t³).

At an interior simple root a of C₄, write α(t)=a+v t+bₜ t²+O(t³). Primes below differentiate α. Implicit differentiation gives

    v = −C₅ / C₄′
    bₜ = −(C₄″ v²/2 + C₅′ v + C₆) / C₄′
    bₕ = bₜ + v [h²]t(h,a).

The leading clock rate is one for every α so the moving weight first changes the clock at cubic order. The second derivative is 2bₕ. Signed Euclidean graph curvature uses 2bₕ/(1+v²)^(3/2) with the stated axes. These are coordinate-dependent quantities. C₆ comes from the order-six area and projected-speed convolution. A2_S4 includes the sine correction −A₂³ S₀/24. A6_S0 includes the arctangent correction within A₆. Neither correction should be added twice.

## Evidence and limits

The v100 sendback supplies 270 finite positions, six Decimal comparisons and the inherited field checks. The attached 336 channel pairs are counted separately by version and branch. The parent directory carries the executable matrix ancestry and frozen inputs. The audit reconstructs both branches, checks the direct vector and area routes, then isolates finite roots by a 257-point sign scan and Brent refinement in [0,1] without analytic root seeds. Match by ascending rank with fixed root count. Tangencies without sign changes could escape the scan. These are new offset solves on the same banks, not independent field observations.

Full mode evaluates 31 offsets per root from 0.000375 to 0.007875 in steps of 0.00025. The first is a small-offset diagnostic. Transfer scores use h ≥ 0.0005. Fit (α−a)/h against h divided by the window maximum on [maximum/4, maximum] at degrees 3 and 4. The degree-4 check at 0.0032 requires absolute coefficient error below 0.002. Other windows expose truncation and cancellation. The crossover scan brackets |α−a−vh|−|vh| on the inherited grid above or at 0.0005 and refines using fresh solves. The Taylor scale is a diagnostic only.

Exchange either v or bₕ between matched root ranks while retaining the recipient's other coefficient and intercept. Compare RMSE in α against local quadratic, local tangent and omitted b₆. Model differences are deterministic. Two paired settings per contrast do not define a population distribution. The v100 field comparisons are inherited, with no new v58 field solve. Inputs use dimensionless normalized coordinates. See csv_dictionary.json and inputs/population_geometry_v100/csv_dictionary.json for schemas.
