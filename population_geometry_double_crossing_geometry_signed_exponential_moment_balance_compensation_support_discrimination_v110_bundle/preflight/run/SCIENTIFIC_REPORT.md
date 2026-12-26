# Population Geometry v110 — Double-Crossing Geometry, Signed Exponential Moment Balance & Compensation Support Discrimination Audit

Preflight · sizes 1–5, 14 and 15

Post-processing two selected v109 cases. All coefficients are frozen. A match requires two simple interior roots and the original initial sign in all three reconstructions. Error is the maximum absolute displacement over both roots and all reconstructions, each compared with its own full curve.

## Support size by accuracy

|Case|Tolerance in p|Smallest tested match|Minimum established within design|Best support at this size|Worst error|Nested size|
|---|---:|---:|---|---|---:|---:|
|shape4|signs only|3|yes|AE+BE+EF|0.2316083|pending|
|shape4|0.05|14|no|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CF+DE+DF+EF|0.0025540|pending|
|shape4|0.01|14|no|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CF+DE+DF+EF|0.0025540|pending|
|shape4|0.001|15|no|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF|0.0000000|pending|
|alt23|signs only|3|yes|AF+CD+DF|0.2487440|pending|
|alt23|0.05|5|yes|AD+AF+CD+CF+DF|0.0058876|pending|
|alt23|0.01|5|yes|AD+AF+CD+CF+DF|0.0058876|pending|
|alt23|0.001|15|no|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF|0.0000000|pending|

A nested size requires a deletion path from the full set with the sign sequence preserved after every deletion. The accuracy constraint applies at the final set. In preflight, sizes 6 through 13 are untested. A winner above size 5 is only an upper bound until the full scan.

## Signed moment balance

|Case|Event|p|Log-ratio derivative|Log-ratio curvature|
|---|---:|---:|---:|---:|
|shape4|1|0.01445830|+0.940152|-1.932993|
|shape4|2|0.62304022|-0.974275|-1.918337|
|alt23|1|0.05063584|-0.840535|+1.584343|
|alt23|2|0.81193162|+0.491356|-1.030607|

## shape4

Largest absolute terms in order · DF → DE.

Stable triples · AE+BE+EF, AB+BE+EF, AD+BE+EF.

Best triple retains 6.64% of the original absolute product mass at p = 0. This ratio does not measure fidelity of the two zero positions.

## alt23

Largest absolute terms in order · CD → DF → BF → DE.

Stable triples · AF+CD+DF.

Best triple retains 70.95% of the original absolute product mass at p = 0. This ratio does not measure fidelity of the two zero positions.

## Limits

0 subset evaluations flagged for possible boundary or tangent ambiguity. Such rows cannot qualify. Subsets preserve original coefficients. Removing an edge from a sum does not rerun the model. The two cases were selected for their double crossings. The three checks share the same source data. The diagnostic exponent does not represent time.
