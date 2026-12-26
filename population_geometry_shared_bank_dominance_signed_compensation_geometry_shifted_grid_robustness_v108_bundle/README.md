# Population Geometry v108 — Shared-Bank Dominance, Signed Compensation Geometry & Shifted-Grid Robustness Audit

Ivan Salines · Population Geometry

Open preflight/run/population_geometry_v108_shifted_grid.html offline. See preflight/run/SCIENTIFIC_REPORT.md for the reduced experiment. Use the first six panels to inspect any contrast. The last two always use the half-step experiment. The route and target are shared by both sections. The data are numerical shifts of residual zeros on a fixed field discretization.

## Server execution

Extract in a fresh Linux directory. Use Bash, zip, unzip, sha256sum, Python 3.13 or compatible Python, the packages in requirements.txt and extended long double. The Python entry point imports the companion scripts and reads the bundled inputs. Keep the extracted directory name.

    B=population_geometry_shared_bank_dominance_signed_compensation_geometry_shifted_grid_robustness_v108_bundle
    unzip "$B.zip"
    PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"

Return population_geometry_v108.log and the ZIP ending in _v108_sendback.zip. Append --preflight for the reduced calculation with separate names. The wrapper verifies hashes, limits BLAS threads, refuses to overwrite output and creates the sendback after successful completion. The sendback includes scripts, results and output hashes. Retain the source archive with the inputs. For an optional callback test run node "$B/scripts/check_board.js" population_geometry_v108/*.html after a full run. Run inside a fresh working directory on retry.

## Rationale and fixed design

v107 changed the gain step. CD and DF together were its leading two-source reconstruction. v108 shifts the origin at constant step, with CD, DF, D, AF, BF, DE and the primary contrast fixed in design108.json. W4, Q 1269, z 14, channel 1, base, with δ = 0.006, 0.009, 0.018, 0.036, 0.012, 0.015 for A through F. The v104 matrices for B, E, F and archived matrix tables for A, C, D remain fixed. The executable inheritance is in scripts, parent and inputs.

Sample h = 0.001 + (j + p) Δh below 0.032 at p = 0, ¼, ½ and ¾. Each offset uses the same number of knots and the same step. The right endpoint is excluded for all origins. All six lower-to-higher contrasts share grids. Comparisons among routes also share inputs.

- Preflight interleaves archived v107 endpoint solutions into four grids of 496 knots per bank with Δh = 1/16000. An additional 24 solves check the solver separately. The zero-origin reference for parent_offset is v105.
- Full mode uses Δh = 1/64000, 1,984 knots per bank per origin and 47,616 recomputed bank-gain endpoints. Of these, 11,904 coincide with v107 and 35,712 are new. One solver run over integer ticks 256 through 8191 divided by 256000 produces all four grids. The reference is v107.
- Main uses cubic splines. Alt uses the direct transport estimates. Shape substitutes PCHIP. Coarse uses cubic splines and double spacing with the same four fractions of its own step. The fine and coarse grids share some samples.

## Observable and controls

For each bank compute Bᵢ(h) = (αᵢ(h) − αᵢ(0) − vᵢ h)/h², with release slope vᵢ and the inherited weighted arclength tᵢ. Interpolate Bᵢ at aligned clock coordinates (1−λ)h + λtᵢ. The sampling origin p and clock blend λ are distinct. At each λ find the 15 pair crossings y on [0.0012, 0.0318] using Brent bracketing. The unsigned edge incidence X has one column per bank. Project away additive bank effects with Qᵣ = I − XX⁺. Each zₑ is a zero of component e of Qᵣ y over λ in [0.09, 0.32].

At every reference zero evaluate all 15 raw crossing changes Δyⱼ and the reference slope sₑ by centered differences at ±0.0001. The signed linearized term is Tₑⱼ = −Qᵣ[e,j] Δyⱼ(zₑ)/sₑ. Compare sums of terms to independently solved shifts Δzₑ. Rank by RMS error over 15 targets divided by RMS(Δz), using unit coefficients and lexical tie breaking. Score all 105 combinations of two terms, then six equal-size sets of five incident terms. For each bank also drop its five terms from the full sum. Incident sets overlap. Raw squared shares sum to two across banks. A high rank need not imply a small error.

For each target CD and DF reinforce when the product of their projected contributions is positive. Opposite signs give partial or complete cancellation. The cancellation fraction is 1 − |CD + DF|/(|CD| + |DF|), set to zero for two zeros. Entries of Qᵣ are 0.6 on the diagonal, −0.15 for adjacent edges and 0.1 for disjoint edges. Different targets evaluate the same source functions at different zeros. Interpret linked signs with the raw differences in balance.csv. Treat very small differences cautiously.

For the primary 0 to ½ contrast also resample just one bank, then just its complement. Solve all zeros for each hybrid. Let a and b denote their respective shift vectors, j the joint shift and m = j − a − b. Report cos(a,b), all RMS sizes, the distance from a to j and a symmetric allocation a + m/2 for that binary split. The six allocations come from different splits. An incident set uses both banks of every included crossing. This explains why its error can differ from an isolated shift of the named bank.

## Verification and limits

Parent manifests and shared v105–v107 samples are checked. Release weight and slope tolerances are 1e−10 and 1e−8. Absolute endpoint replay and transport-route discrepancies must be below 1e−7. The full phase-zero branch guard uses 1e−4 in λ. These guards check identity and consistency. They do not certify every small difference. Compare full_rmse, parent_offset and route sensitivity. Every blend scan checks sampled strict monotonicity and a unique sign bracket before refinement. The preflight uses 9 nodes, the full run 93 nodes or 24 for hybrids. Piecewise polynomial crossing checks use 3 or 9 blend probes respectively and one for hybrids. These checks do not exclude unsampled excursions. The tests diagnose sampling dependence within this model. They cannot establish continuum convergence or physical universality.

## Reading the files

- summary.csv records all 24 contrasts. phase_roots.csv records ordinates, slopes and order. ranking.csv and banks.csv retain every candidate.
- network.csv contains the 15 by 15 signed term matrix for each contrast. balance.csv separates CD and DF from the rest.
- hybrids.csv and selective.csv hold the bank interventions and their summaries. fresh.csv and solver.csv contain newly solved endpoints and solver checks.
- csv_dictionary.json maps all output columns, units, signs, keys and filters. scripts/schema108.py regenerates it from bundled headers.
- run_report.json records versions, hashes, sample counts and results. scripts/report108.py generates the report and offline board using scripts/template.html and inputs/plotly.min.js. CSV files are authoritative for small differences. The dashboard rounds them for display.
