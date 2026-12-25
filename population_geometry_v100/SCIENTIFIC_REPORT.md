# Population Geometry v100 — Weighted Arclength Reference, Quartic Zero-Locus & Fifth-Order Residual Audit

The four cases use the measured v84 matrices and the frozen v99 release. Independent v100 field comparisons are appended only by the verifier.

## Observations at quartic zeros

The audit found 6 simple quartic zeros in the unit interval. The local fifth-order criteria pass at 6 of these. C₄ is a coefficient of a nonnegative transport gap whose leading term remains C₂t².

| Q | z | δ | α where C₄ vanishes | C₅ | C₆ | Initial drift | Small-h slope | C₅ fits / 6 | Dominant / 6 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 216 | 10 | 0.006 | 0.639817405 | -5850.17 | -102909 | -3.068904 | 5.00189 | 5 | 5 |
| 216 | 14 | 0.006 | 0.641280811 | -4231.76 | -92284 | -2.612405 | 5.00234 | 4 | 4 |
| 1269 | 14 | 0.006 | 0.254246034 | +1339.63 | +3294.62 | +1.047952 | 5.00026 | 4 | 4 |
| 1269 | 14 | 0.006 | 0.910235926 | -20.7704 | -5233.23 | +0.01624811 | 5.02620 | 3 | 0 |
| 1269 | 14 | 0.009 | 0.254827544 | +1325.06 | +3129.9 | +1.050698 | 5.00025 | 4 | 4 |
| 1269 | 14 | 0.009 | 0.910774273 | -28.9531 | -5050.62 | +0.02295817 | 5.01830 | 3 | 0 |

## Separation and cancellation

The retained fraction is the magnitude of the signed sum divided by the sum of magnitudes of its four terms. The equality scale is |C₅/C₆| in weighted arclength units. It is an estimate based on two terms. Values beyond the sampled range are extrapolations.

| Q | z | δ | Quartic α | Nearest quintic α | Distance | Retained | Equality scale |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 216 | 10 | 0.006 | 0.63981741 | 0.43641018 | 0.20340723 | 100.000% | 0.05684803 |
| 216 | 14 | 0.006 | 0.64128081 | 0.45811130 | 0.18316951 | 100.000% | 0.04585589 |
| 1269 | 14 | 0.006 | 0.25424603 | 0.90865878 | 0.65441275 | 67.465% | 0.4066104 |
| 1269 | 14 | 0.006 | 0.91023593 | 0.90865878 | 0.00157715 | 1.200% | 0.003968946 |
| 1269 | 14 | 0.009 | 0.25482754 | 0.90853837 | 0.65371083 | 67.542% | 0.4233554 |
| 1269 | 14 | 0.009 | 0.91077427 | 0.90853837 | 0.00223590 | 1.702% | 0.005732585 |

At 6 of 6 quartic zeros the distance to the nearest quintic zero exceeds the sum of the two maximum finite-fit shifts within that case. These are sensitivity screens on overlapping windows, without an interval guarantee.

At Q = 1269, δ = 0.006, the upper quartic root leaves -20.770397 from the signed contributions -876.056564, +41.988076, +141.726641 and +671.571449. The ordinary extrapolations passed in 3 windows. The stricter dominance screen passed in 0 windows. The separate small-offset replay gives a slope of 5.02620.

At Q = 1269, δ = 0.009, the upper quartic root leaves -28.953135 from the signed contributions -865.033671, +40.829408, +138.831280 and +656.419848. The ordinary extrapolations passed in 3 windows. The stricter dominance screen passed in 0 windows. The separate small-offset replay gives a slope of 5.01830.

## Numerical checks

Maximum discrepancy from the v99 reference root weights is 1.99e-13.

The largest relative discrepancy between the analytic fifth coefficient and the decimal replay is 2.463e-14. The replay differentiates interpolated positions, transports the hard velocity and estimates the lower orders from finite gaps. It uses 44-digit arithmetic on the same matrix inputs, whose original precision is unchanged.

The largest spectral endpoint cross-check discrepancy is 6.1e-12. The moving-root drift agrees with the analytic prediction in at least 3 of the six windows per root.

## Scope

- Positive gain at fixed radius on the aligned and regular local branches.
- Alpha weights normalized squared speeds. A root cancels one coefficient in this coordinate.
- Small-offset replay uses decimal arithmetic on the same input matrices. Windows overlap.
- Field verification samples the two endpoint responses, separately from transport derivatives.

## Independent checks

All 64 sampled fields passed. Signed agreement was 384 of 384 comparisons including exact zeros. The largest physical residual was 1.1189e-10, the largest absolute leakage discrepancy was 8.0249e-11 and the largest scaled six-channel discrepancy was 1.9903e-09.
