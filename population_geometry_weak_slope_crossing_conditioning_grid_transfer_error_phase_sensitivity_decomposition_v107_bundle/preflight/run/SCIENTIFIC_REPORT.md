# Population Geometry v107 — Weak-Slope Crossing Conditioning, Grid-Transfer Error & Phase-Sensitivity Decomposition Audit

Preflight · v105 → v106

Retrospective replay of the archived grids. The 18 solver checks are separate.

## Transfer on the main route

The smallest absolute local slope belongs to DE. The largest projected change at the reference zero belongs to CD. The largest absolute phase shift belongs to DE. DE amplifies a common residual offset 22.821 times as much as CD. Its observed shift magnitude is 7.527 times that of CD.

|Pair|Local slope|Inverse magnitude|Residual change|Shift|First order|Error|
|---|---:|---:|---:|---:|---:|---:|
|DE|-4.447423e-06|224849.3|2.677629e-11|6.020825e-06|6.02063e-06|-1.946766e-10|
|AF|6.424174e-06|155662|-9.266723e-12|1.442096e-06|1.442477e-06|3.805755e-10|
|BF|-7.571565e-06|132073.1|-1.222466e-11|-1.614439e-06|-1.614549e-06|-1.100092e-10|
|BE|1.460531e-05|68468.24|-1.965042e-11|1.345378e-06|1.345429e-06|5.123289e-11|
|EF|-1.791499e-05|55819.18|-8.529331e-12|-4.761659e-07|-4.761002e-07|6.570857e-11|
|AC|-1.977762e-05|50562.21|2.134395e-11|1.079175e-06|1.079197e-06|2.24345e-11|
|BC|-2.601915e-05|38433.22|1.767554e-11|6.793413e-07|6.793281e-07|-1.322941e-11|
|CF|-2.717241e-05|36802.04|2.419741e-11|8.905187e-07|8.90514e-07|-4.735717e-12|
|CE|-2.852305e-05|35059.36|1.798512e-11|6.305066e-07|6.305469e-07|4.024996e-11|
|AE|3.628018e-05|27563.26|-1.657761e-11|4.569171e-07|4.56933e-07|1.595643e-11|
|DF|4.623494e-05|21628.67|5.833343e-12|-1.261748e-07|-1.261674e-07|7.334157e-12|
|BD|-5.06838e-05|19730.17|2.908514e-11|5.738574e-07|5.738549e-07|-2.55904e-12|
|AB|6.966922e-05|14353.54|-1.489509e-11|2.137903e-07|2.137972e-07|6.948905e-12|
|AD|-9.259609e-05|10799.59|1.946501e-11|2.102065e-07|2.102141e-07|7.6504e-12|
|CD|0.0001014924|9852.951|-8.118273e-11|7.998926e-07|7.998895e-07|-3.124876e-12|

## Accounting for DE

At the old DE zero, DE itself contributes 1.4379323e-08 to the linearized phase shift. Pairs sharing exactly one bank contribute 6.0034942e-06 and disjoint pairs contribute 2.7568442e-09. The largest absolute summand comes from CD at 4.8812761e-06. These signed terms follow from the additive projection. They are algebraic contributions, with no causal interpretation.

DE accounts for 77.0078% of the squared observed zero shifts on this route. This denominator differs from the v106 frozen quadratic timing error.

## Sensitivity

|Route|Weakest|Largest shift|RMS shift|Local RMSE|At zero RMSE|Newton RMSE|Max old root replay in λ|
|---|---|---|---:|---:|---:|---:|---:|
|main|DE|DE|1.771507e-06|1.167714e-10|1.250232e-08|5.227665e-11|2.934293e-10|
|alt|DE|DE|1.816813e-05|1.010642e-10|1.172959e-07|5.319478e-11|1.517834e-10|
|coarse|DE|DE|1.138359e-06|1.163174e-10|1.282941e-08|8.907616e-11|1.909791e-10|
|shape|DE|BF|1.877376e-05|2.024497e-10|1.966957e-06|4.476651e-11|1.590814e-10|

The local estimate uses the new residual at the old zero. The Newton check also uses the new slope. The zero-blend estimate uses both grids at λ = 0. None of these predicts the unknown grid discrepancy from the old grid alone. Differences near the root replay scale cannot establish higher-order accuracy. Clock phase is the dimensionless blend parameter. Bank geometry and spatial resolution are shared.
