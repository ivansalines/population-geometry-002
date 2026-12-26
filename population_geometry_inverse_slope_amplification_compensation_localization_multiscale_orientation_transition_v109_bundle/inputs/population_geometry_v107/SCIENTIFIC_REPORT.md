# Population Geometry v107 — Weak-Slope Crossing Conditioning, Grid-Transfer Error & Phase-Sensitivity Decomposition Audit

Measured · v106 → v107

Full replay with 1,985 gains per bank on the same spatial discretization.

## Transfer on the main route

The smallest absolute local slope belongs to DE. The largest projected change at the reference zero belongs to CD. The largest absolute phase shift belongs to AF. DE amplifies a common residual offset 22.821 times as much as CD. Its observed shift magnitude is 3.2964 times that of CD.

|Pair|Local slope|Inverse magnitude|Residual change|Shift|First order|Error|
|---|---:|---:|---:|---:|---:|---:|
|DE|-4.447416e-06|224849.7|-4.73085e-11|-1.06369e-05|-1.06373e-05|-3.946605e-10|
|AF|6.424177e-06|155662|7.608777e-11|-1.184375e-05|-1.184397e-05|-2.197585e-10|
|BF|-7.571554e-06|132073.3|7.685896e-11|1.015094e-05|1.015101e-05|7.508841e-11|
|BE|1.460531e-05|68468.26|3.394689e-11|-2.324102e-06|-2.324284e-06|-1.828745e-10|
|EF|-1.791499e-05|55819.17|7.287185e-11|4.067639e-06|4.067646e-06|6.455104e-12|
|AC|-1.977761e-05|50562.22|-9.498859e-11|-4.802823e-06|-4.802834e-06|-1.035378e-11|
|BC|-2.601917e-05|38433.21|-9.17329e-11|-3.525551e-06|-3.52559e-06|-3.891011e-11|
|CF|-2.71724e-05|36802.04|-4.802715e-11|-1.767475e-06|-1.767497e-06|-2.193303e-11|
|CE|-2.852306e-05|35059.35|-9.267555e-11|-3.249114e-06|-3.249145e-06|-3.079392e-11|
|AE|3.628018e-05|27563.26|3.317535e-11|-9.144251e-07|-9.144207e-07|4.355362e-12|
|DF|4.623494e-05|21628.67|-1.778082e-10|3.845752e-06|3.845755e-06|3.374595e-12|
|BD|-5.06838e-05|19730.17|-5.374123e-11|-1.060316e-06|-1.060324e-06|-8.015398e-12|
|AB|6.966922e-05|14353.54|3.454772e-11|-4.959091e-07|-4.958821e-07|2.703793e-11|
|AD|-9.259608e-05|10799.59|-4.857216e-11|-5.245627e-07|-5.245596e-07|3.131507e-12|
|CD|0.0001014924|9852.951|3.275008e-10|-3.226848e-06|-3.226849e-06|-1.079561e-12|

## Accounting for DE

At the old DE zero, DE itself contributes 1.0370905e-07 to the linearized phase shift. Pairs sharing exactly one bank contribute -1.078868e-05 and disjoint pairs contribute 4.7671257e-08. The largest absolute summand comes from CD at -1.6974155e-05. These signed terms follow from the additive projection. They are algebraic contributions, with no causal interpretation.

DE accounts for 24.8521% of the squared observed zero shifts on this route. This denominator differs from the v106 frozen quadratic timing error.

## Sensitivity

|Route|Weakest|Largest shift|RMS shift|Local RMSE|At zero RMSE|Newton RMSE|Max old root replay in λ|
|---|---|---|---:|---:|---:|---:|---:|
|main|DE|AF|5.509193e-06|1.283383e-10|3.971419e-08|7.21096e-11|3.164297e-10|
|alt|DE|AF|1.325456e-05|7.90285e-11|1.98984e-07|6.08006e-11|1.285217e-10|
|coarse|DE|DE|1.771515e-06|1.293541e-10|1.249592e-08|9.145031e-11|1.643811e-10|
|shape|DE|BF|6.040461e-06|8.376028e-11|2.5949e-07|5.194978e-11|2.188592e-10|

The local estimate uses the new residual at the old zero. The Newton check also uses the new slope. The zero-blend estimate uses both grids at λ = 0. None of these predicts the unknown grid discrepancy from the old grid alone. Differences near the root replay scale cannot establish higher-order accuracy. Clock phase is the dimensionless blend parameter. Bank geometry and spatial resolution are shared.

## Frozen predictions using earlier grids only

|Route|Baseline|Timing RMSE|Largest absolute error|Signed DE error|
|---|---|---:|---:|---:|
|main|zero|5.509193e-06|1.184375e-05|1.06369e-05|
|alt|zero|1.325456e-05|2.970372e-05|2.429484e-05|
|coarse|zero|1.771515e-06|6.020885e-06|-6.020885e-06|
|shape|zero|6.040461e-06|1.534109e-05|8.659272e-06|
|main|repeat|7.016676e-06|1.66576e-05|1.66576e-05|
|alt|repeat|2.067367e-05|7.580858e-05|7.580858e-05|
|coarse|repeat|2.887409e-06|1.016186e-05|-1.016186e-05|
|shape|repeat|1.52496e-05|3.69605e-05|3.69605e-05|
|main|fourth_order|5.598883e-06|1.193389e-05|1.10132e-05|
|alt|fourth_order|1.311774e-05|2.791811e-05|2.751445e-05|
|coarse|fourth_order|1.840453e-06|6.279696e-06|-6.279696e-06|
|shape|fourth_order|5.299949e-06|1.236393e-05|1.04281e-05|
