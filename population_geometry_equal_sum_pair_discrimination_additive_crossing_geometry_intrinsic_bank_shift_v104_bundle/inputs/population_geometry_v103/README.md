# Population Geometry v103 — Curvature Ordering Inversion, Pairwise Crossing Law & Collective Focusing Audit

Ivan Salines · Population Geometry

Open preflight/run/population_geometry_v103_collective_focusing.html for the offline board and preflight/run/SCIENTIFIC_REPORT.md for the quick numerical results. The seven views distinguish the observable from the coordinate on the horizontal axis. The first four are a two-by-two comparison. Centering in the board subtracts the mean at each offset from each displayed curve. The pair-sum panel always refers to the original gain remainder. Controls use the same underlying data and do not supply independent field measurements.

## Run on the server

Use a fresh working directory containing the ZIP, a Linux x86-64 Python environment with extended long double, the packages in requirements.txt, Bash, sha256sum, zip and unzip. Keep assertions enabled.

    B=population_geometry_curvature_ordering_inversion_pairwise_crossing_law_collective_focusing_v103_bundle
    unzip "$B.zip"
    PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"

Return population_geometry_v103.log and the ZIP ending in _v103_sendback.zip. Append --quick to the bash command for the smaller run. The two modes have separate names. Existing output paths block an overwrite. The wrapper checks the source hashes, pins numerical threads, verifies the full v102 return manifest and produces a compact return archive with code and results. Retain the source archive alongside that return. The runner needs no external data, Network or Node. A full pass should print V103 CONTROLS PASS, V103 PASS 996 observations and V103 VERIFIED.

To regenerate just the board and report, run python "$B/scripts/export_v103.py" population_geometry_v103. To recompute analysis from saved endpoints.csv and banks.csv, run python "$B/scripts/analyze_v103.py" population_geometry_v103 from the same directory. To check the seven menu callbacks with a Plotly stub, use node "$B/scripts/check_board.js" population_geometry_v103/population_geometry_v103_collective_focusing.html. Plotly.js 2.30.0 is bundled with its license.

## Scope and reproducibility

The input archive tree in inputs/population_geometry_v102 is the verified full server return. The v102 archive's SOURCE_SHA256.txt is a historical record. The current top-level manifest authenticates the v103 tree. The v102 driver and seventh.py in scripts are imported for branch reconstruction and jet evaluation. The frozen v84 matrix rows, v99 replay data and earlier routines in parent allow fresh finite endpoint solves. The two additional v84 matrices are re-solved at their own local release maxima by continuation in bank order. The physical independent checks belong to earlier versions. No new v58 field solves, physical optimality claims or interpolation of physical inputs are involved.

Only the four upper roots at Q 1269, z 14, target channel 1 enter the primary comparison. A, B, C and D correspond to δ = .006, .009, .018 and .036. Each h starts at the bank's own release. The common gain interval is [.001,.032]. The quick grid takes 32 offsets per bank at .001 spacing. The full grid takes 249 at .000125 spacing, interleaving 124 new offsets per bank with the 125 matching v102 samples. Counts refer to fresh solves, including repeated gain values. The inherited jet tolerance is 1e-7 absolute on a, v, b and c in both clocks. The root solvers use a 257-point sign scan and Brent refinement. Require two ordered roots straddling .5 and a positive reduced slope above 1 on the upper branch. Chord gap with Gauss order 10 and direct transport with order 6 must agree on α to 1e-7, as must the v102 replay. Grid scans can miss tangencies or branch changes.

## Which quantity reverses?

At each finite gain solve the v102 moving zero α(h). Write a = α(0) and v = α′(0). For each solved weight evaluate t(h,α(h)) by integrating the weighted normalized speed from release to h while holding this endpoint weight fixed. This definition differs from integrating a continually updated weight. The rate at release is one, so v is common to the two coordinates of that bank. For u = h or t, define Bᵤ = (α − a − vu)/u².

The first letter of hh, th, ht, tt gives the common axis and the second gives u. Thus th uses the original gain remainder, interpolated at equal t, while ht uses the weighted remainder at equal h. Support for t is [.00101,.032], contained in every bank's observed interval. No extrapolation. halpha tracks α directly. kappa uses α″/(1+α′²)^(3/2), and half_second uses α″/2, in the gain chart. Both derivative controls are taken from the v102 full server five-point stencils on [.0015,.030] with normal and doubled spacing. Earlier events outside this interval are excluded. The seventh-order clock corrections are inherited from v102. No individual warping or independent rescaling is used to align the curves.

## Pair roots and focusing

Interpolate each bank by a cubic spline on its own grid. Rebase polynomial pieces on the union of knots. Solve every pair difference on every piece. Merge same-pair root candidates closer than 1e-8. Require opposite signs on either side at a distance up to 1e-6 and absolute gaps above 1e-13 on both sides. A contact alone is excluded. Test controls cover parallel separation, simultaneous crossing, a smooth interior minimum and tangency. The main gain-law fit expects a single resolved exchange per pair. Alternative direct-route and PCHIP results screen sensitivity. The 401 plotting points are display samples and do not localize events.

The width W(x) is max minus min across the four values. Its minimum on the interpolants is sought over all pair switches, stationary pair gaps and endpoints. This also covers any three-bank subset. An independent focus definition minimizes population variance by solving its piecewise polynomial derivative. The width ratio divides by the left-boundary width. A ratio below one indicates narrowing. Exact common focus would require W = 0. No statistical confidence is assigned to these deterministic diagnostics. A change in the width-minimizing envelope need not minimize the standard deviation.

## Candidate crossing laws

Each held-bank fold trains on the three edges among the other three banks. Test the mean crossing and an affine crossing rule in the pair sum δᵢ+δⱼ on the three incident edges. The quadratic baseline reconstructs the missing curve from the other three by Lagrange interpolation in δ at fixed h and solves for its crossing against each retained curve. Extrapolation can amplify errors, reported as leverage. The jet prediction −Δbₕ/Δcₕ uses both banks' release coefficients and requires no finite crossings. A prediction outside support is an extrapolation. Errors are predicted minus finite h. All four models use the same directed pairs. Each of six events appears twice. A missing or ambiguous prediction suppresses aggregate RMSE. The descriptive six-point line is fitted separately. All six sums are distinct, so these data alone cannot distinguish every competing dependence on the two bank parameters.

If the pair-sum relation were exact, complementary pairs would have a common midpoint since their sums add to the same constant. This concerns the distribution of crossing offsets. Its midpoint need not coincide with a minimum of W. New banks with repeated pair sums would supply a stronger discrimination.

See csv_dictionary.json for field definitions and keys, run_report.json for environment and table counts, and the per-run report for numerical results.
