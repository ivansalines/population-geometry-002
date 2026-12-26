# Population Geometry v102 — Curvature Compensation, Seventh-Order Drift & Finite-Distance Coincidence Audit

Ivan Salines · Population Geometry

Open preflight/run/population_geometry_v102_coincidence.html offline. The default compares the upper Q 1269 zeros at δ = .006 and .009. See preflight/run/SCIENTIFIC_REPORT.md for numerical results. This is a local matrix preflight. Run the denser grid on the server.

## Server

From a fresh working directory containing this archive, use a Python environment with requirements.txt installed, assertions on, Linux x86-64 extended long double, Bash, sha256sum, unzip and zip.

    B=population_geometry_curvature_compensation_seventh_order_drift_finite_distance_coincidence_v102_bundle
    unzip "$B.zip"
    PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"

Return population_geometry_v102.log and the ZIP ending in _v102_sendback.zip. Append --quick for the preflight grid in another working directory. No external parents required. The source manifest covers the inputs. Retain the source archive with the return ZIP. The signed differences are always second bank minus first. No remote calls.

## Inputs and selection

The bundled v101 server output supplies the six original roots. Its input manifest is historical. The parent directory carries the executable ancestors and frozen snapshots for the matrix stage. scripts/select_inputs.py takes the full v84 output directory, authenticates the two CSVs against their frozen hashes, and selects four base reference banks for Q 1269, z 14, channel 1, whole-region Grams. The two additional measured settings are .018 and .036. Each new bank uses the preceding turning solution only as a seed. Newton correction solves η′(e)=0 with negative η″ and the v94 release equations. These are local maxima, with no global guarantee. No interpolation in δ and no fresh field simulation. Q 216 compares z 10 and 14 at δ .006. Ranks follow increasing quartic roots. The reference mixing weight α belongs to [0,1].

## Local expansion

Let h be the positive gain offset from each release. The normalized weighted arclength clock t integrates the square root of the mixture of squared speeds, each divided by its own initial squared speed. α weights the hard path. D is the velocity transport gap divided by dt/dh. Track zeros of

    (D − C₂ t² − C₃ t³)/t⁴ = P(α) + W(α)t + U(α)t² + V(α)t³ + O(t⁴).

P=C₄ is quadratic, W=C₅ cubic, U=C₆ quartic, V=C₇. With primes in α evaluated at the simple root a, write α(t)=a+vt+bₜt²+cₜt³+O(t⁴).

    v = −W/P′
    bₜ = −(P″v²/2 + W′v + U)/P′
    cₜ = −(P″ v bₜ + W′ bₜ + W″v²/2 + U′v + V)/P′
    t = h + k(α) h² + l(α) h³ + O(h⁴)
    bₕ = bₜ + kv
    cₕ = cₜ + 2kbₜ + v(l+k′v).

scripts/seventh.py extends the parent recurrence to branch order six. Both the spherical-area and the direct parallel-transport routes compute the seventh coefficient. The area route retains the degree-seven arctangent and sine corrections. Recover U′ from five exact-order jet evaluations and check U at the root. Estimate cₕ separately from a degree-four fit of b_eff on [.001,.006]. Report RMSE in α on the same interval for the analytic models. The cubic is local. For the default pair its estimate −Δbₕ/Δcₕ ≈ .02020 differs appreciably from the finite crossing near .01664.

## Finite checks

Compute fresh endpoints with branch and spectral checks. Isolate roots on a 257-point weight grid using sign changes and Brent refinement. Require the expected simple root count. Compare chord geometry with order-10 quadrature against direct vectors with order 6. The h grid starts at .0005 with step .0005 in preflight and .00025 in full mode, ending at .020 for Q 216 and .032 for Q 1269.

Compare α, b_eff=(α−a−vh)/h², α″/2 and signed graph curvature κ=α″/(1+α′²)^(3/2). Curvature depends on the specified coordinates. Derivatives use five-point central stencils with two spacings. Search sign brackets from .001 for positions and effective coefficients, and .003 for interior derivatives where both stencils exist. Refine by cubic spline within each bracket. Stable requires matching counts and a nearest event within half a grid step across routes and, for derivatives, spacings. Tangencies and unresolved close pairs may escape this screen.

Near release, the interior derivative screen misses early events. scripts/near.py supplements it over [0,.004] with polynomial fits constrained by a,v,bₕ, leaving cₕ free. Fit positions from .0015 to .006, .008 or .009 with degree 6, 7 or 8, including an alternate route at degree 7. Events below .0015 extrapolate from the constrained release and require extra caution. The methods overlap and events should not be summed. Fit spreads are sensitivity diagnostics. Check sign changes and positions separately. Thresholds for inherited agreement and route agreement are in the driver. V102 MATRIX PASS refers to numerical coverage, not confirmation of any hypothesis.

Regenerate the HTML and report with python scripts/board.py OUTPUT_DIRECTORY. Optional Node check with node scripts/check_board.js OUTPUT_HTML tests callbacks using a Plotly stub. Plotly.js 2.30.0 is embedded with its original license. The server run has no Node dependency.
