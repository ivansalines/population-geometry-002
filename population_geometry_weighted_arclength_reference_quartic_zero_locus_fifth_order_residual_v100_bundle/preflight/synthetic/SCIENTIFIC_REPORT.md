# Population Geometry v100 — Weighted Arclength Reference, Quartic Zero-Locus & Fifth-Order Residual Audit

Synthetic fixture only.

## Observations at quartic zeros

The audit found 2 simple quartic zeros in the unit interval. The local fifth-order criteria pass at 2 of these. C₄ is a coefficient of a nonnegative transport gap whose leading term remains C₂t².

| Q | z | δ | α where C₄ vanishes | C₅ | C₆ | Initial drift | Small-h slope | C₅ fits / 6 | Dominant / 6 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 10 | 0.036 | 0.153630300 | +7.19952e+06 | +1.38646e+08 | +25.03762 | 5.00206 | 6 | 6 |
| 0 | 10 | 0.036 | 0.841930212 | +676318 | -7.51241e+07 | -2.352017 | 4.98802 | 4 | 2 |

## Separation and cancellation

The retained fraction is the magnitude of the signed sum divided by the sum of magnitudes of its four terms. The equality scale is |C₅/C₆| in weighted arclength units. It is an estimate based on two terms. Values beyond the sampled range are extrapolations.

| Q | z | δ | Quartic α | Nearest quintic α | Distance | Retained | Equality scale |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 10 | 0.036 | 0.15363030 | 0.87776892 | 0.72413862 | 94.940% | 0.05192715 |
| 0 | 10 | 0.036 | 0.84193021 | 0.87776892 | 0.03583871 | 18.937% | 0.009002669 |

At 2 of 2 quartic zeros the distance to the nearest quintic zero exceeds the sum of the two maximum finite-fit shifts within that case. These are sensitivity screens on overlapping windows, without an interval guarantee.

## Numerical checks

Known synthetic controls include a common quartic and quintic zero.

The largest relative discrepancy between the analytic fifth coefficient and the decimal replay is 5.164e-16. The replay differentiates interpolated positions, transports the hard velocity and estimates the lower orders from finite gaps. It uses 44-digit arithmetic on the same matrix inputs, whose original precision is unchanged.

The largest spectral endpoint cross-check discrepancy is 7.12e-13. The moving-root drift agrees with the analytic prediction in at least 6 of the six windows per root.

## Scope

- Positive gain at fixed radius on the aligned and regular local branches.
- Alpha weights normalized squared speeds. A root cancels one coefficient in this coordinate.
- Small-offset replay uses decimal arithmetic on the same input matrices. Windows overlap.
- Field verification samples the two endpoint responses, separately from transport derivatives.

## Independent checks

All 16 sampled fields passed. Signed agreement was 96 of 96 comparisons including exact zeros. The largest physical residual was 2.0823e-10, the largest absolute leakage discrepancy was 1.0308e-11 and the largest scaled six-channel discrepancy was 1.3991e-11.
