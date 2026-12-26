# Population Geometry v116 — Bounded Timing Windows, Continuous Cooperative Ratio & Intrinsic Late-Branch Separation Audit

SYNTHETIC ONLY · Artificial coefficients

## Window replay

Of 1 archived bounded runs, 1 reproduced both failed exteriors and covered interiors at the four edge samples. 1 also passed all interior probes. Inspect edges.csv before interpreting a failed replay.

## Ratio search

Bridge 7 to 56. Smallest confirmed spreads found in the tested region.

|Partner|Delay / advance|DE advance|Delay|Spread|Spread at 1/8|
|---|---:|---:|---:|---:|---:|
|CF|1|0.15625|0.15625|0.078125|-1|
|EF|0.875|0.3125|0.2734375|0.146484375|-1|

## Full-strength alignment

|Bridge|Model|Grid|Time peak|Arc peak|Arc position|Root|Arc RMS|
|---|---|---:|---:|---:|---:|---|---:|
|31 → 54|toy|16|0.00013934598|0.00011102567|0.4375|p2|7.1742056e-05|
|31 → 54|toy|32|0.00013934598|0.00011111634|0.4375|p2|7.2991112e-05|
|31 → 54|toy|64|0.00013934598|0.00011116084|0.4375|p2|7.3602047e-05|

## Interpretation

Each curve uses its own normalized Euclidean length in ordered root space. Arc residuals depend on this metric. Only the time comparison uses the original progress parameter. Sampling can miss isolated windows. Negative one denotes missing results. See README for the numerical controls.
