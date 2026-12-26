# Population Geometry v110 — Double-Crossing Geometry, Signed Exponential Moment Balance & Compensation Support Discrimination Audit

Ivan Salines · Population Geometry

Open preflight/run/population_geometry_v110_support.html offline. Switch between PCHIP at stride 4 and direct transport at stride 23. Compare the best triple and the smallest tested match within 0.01. The first and second zero buttons evaluate the full signed terms at the refined reference events of the selected model. The first chart compares unrefitted subsets. The third highlights retained terms. Read preflight/run/SCIENTIFIC_REPORT.md alongside the chart.

## Server execution

Extract into a fresh Linux directory. Use Python 3.13 or compatible Python with requirements.txt installed, Bash, sha256sum, zip and unzip. Keep the directory name. No network or new endpoint solves are required.

    B=population_geometry_double_crossing_geometry_signed_exponential_moment_balance_compensation_support_discrimination_v110_bundle
    unzip "$B.zip"
    PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"

Return population_geometry_v110.log and the ZIP ending in _v110_sendback.zip. Append --preflight to the last command to replay the smaller experiment. Output names are distinct. The wrapper verifies hashes, sets thread limits and refuses existing output. Keep the source archive with the inputs. The entry script imports report110 and requires design110.json and inputs. Optional Node check after a full run follows.

    node "$B/scripts/check_board.js" population_geometry_v110/*.html

## Question and scope

Two configurations selected after v109 have exactly two observed interior sign changes of the weighted cosine. They use W4, Q 1269, z 14, channel 1, a fixed origin offset 1/512000 and spacings k/256000. shape4 uses PCHIP interpolation, alt23 uses direct endpoint transport with cubic interpolation. The original D-only and other-five interventions, all 15 target residuals and the projector remain frozen. Selecting a subset means keeping target coordinates in the scalar product. It never removes banks or refits the crossing model. These cases are exploratory and do not estimate a population frequency.

## Signed moment geometry

For each target i let uᵢ and vᵢ be its two residual increments at the original zero and sᵢ the local residual slope. Put cᵢ = uᵢvᵢ and qᵢ = 2 log(median|s| / |sᵢ|), using the full-set median. For retained targets S the cosine numerator is F(p) = Σ cᵢ exp(qᵢ p). The denominator is the product of the norms obtained by weighting u and v by exp(qᵢ p/2). It is positive. The diagnostic coordinate p runs from zero to one. It changes the weighting only.

Let P and N denote the magnitudes of the positive and negative sums. The log ratio L = log(P/N) is zero at each interior crossing. Its first derivative equals the difference of the two weighted means of q. Its second derivative equals the difference of the two weighted variances. At an event, L′ = 2 F′/(P+N). The code checks this identity and the sign of each crossing. The displayed signed moments divide the sums of cᵢ exp(qᵢ p) qᵢʲ by P+N. The leader intervals use the upper envelope of log|cᵢ| + p qᵢ. Pair intersections provide the interval boundaries, then consecutive intervals with the same leader are joined. A change of leader need not coincide with a zero.

## Search and scoring

The preflight exhausts sizes 1–5, 14 and 15, with 4,959 subsets per case and 29,754 subset evaluations over two cases and three checks. The full audit enumerates all 32,767 nonempty subsets per case for 196,602 evaluations. No sampling or parameter fitting is involved.

- reference uses archived residual increments and slopes. Its two full roots must reproduce the v109 summary to 1e−9.
- half_slope uses residual increments and the archived derivative estimate at half the original difference interval.
- back uses −s times observed zero shifts for both increments. It reconstructs the measured cosine at p = 1. The checks share inputs and are not independent replications.

A match needs two simple interior zeros, the same sign at zero as its own full model, and no numerical ambiguity flag. Thus the original sequence is recovered. A stable subset passes all three checks. Position error is the largest absolute displacement of the ordered roots, over both events and all checks, each compared with its own full reference. Thresholds 0.05, 0.01 and 0.001 are diagnostic choices in p units. The fourth threshold 1 accepts any stable subset. First minimize cardinality, then position error, then the integer mask. Size 15 is a zero-error identity. In preflight a winner above size five is only an upper bound because sizes 6 through 13 are skipped.

Full mode additionally marks a stable subset reachable if there is a path from the full set deleting one target at a time while every intermediate set stays stable. Integer masks are traversed in descending order so each immediate superset was visited first. The position threshold is required only at the destination. A reduced set can reproduce the sign sequence even if an intermediate deletion destroys it.

## Numerical safeguards

Distinct exponents are sorted. Divide out the lowest exponential, differentiate the resulting sum and recursively find its stationary points. Each derivative removes one term. Use sign brackets between successive stationary points and Brent refinement with absolute p tolerance 2e−14. The solver flags near-zero endpoint or stationary values within 1e−12 of the absolute sum. A sign-preserving tangent does not count as a crossing. Synthetic tests include two known roots in both orientations, a tangent, a single root and a constant sign. This is floating-point evidence, not an interval certificate. Paths sampled at 501 points are for plotting only. Check CSV event values for near coincidences. Small offsets between a zero and a change of leader do not establish equality.

## Output map

- terms.csv contains the 15 coefficients for each reconstruction. paths.csv contains the full diagnostic curves. events.csv and leaders.csv describe full roots and exact line-envelope intervals up to rounding.
- supports.csv records every tested subset and model. stable.csv intersects passing masks across all three. frontier.csv gives the best stable set at each tested size. criteria.csv reports minima or provisional upper bounds. omissions.csv removes each target separately.
- csv_dictionary.json specifies keys, signs, units, provenance, filters and sentinels. scripts/schema110.py regenerates it from bundled headers. run_report.json records versions, counts and hashes.
- scripts/report110.py generates the English report, PNG and offline Plotly page using scripts/template.html and inputs/plotly.min.js. The browser rescales residuals by 1e10 to retain small products. Cosines and shares are unaffected. The Node test exercises control logic with a Plotly stub.
- inputs/population_geometry_v109 preserves the server output including its scripts, results and hashes. The v109 review script and root table are archival context. All inputs required for v110 are bundled.
