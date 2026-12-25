# Population Geometry v99

## Analytic quartic transport, projected-speed curvature and area–velocity coupling

Synthetic fixture.

The coefficients come from order-three implicit branch equations. All finite-offset estimates are checks. The rate is measured per gain fraction at fixed perturbation radius.

| Q | z | δ | C4 | Area | Mixed | Speed | Area % | Mixed % | Speed % | FD / 6 | Windows / 4 | Status |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| 0 | 10 | 0.036 | 59922.8130462 | 10944.63025 | 47645.24514 | 1332.93765 | 18.2645 | 79.5110 | 2.2244 | 2 | 3 | consistent_local |

## Checks

Maximum relative C4 discrepancy with the vector transport expansion is 2.428e-15. Both analytic evaluations share the branch coefficients.

The area share spans 18.2645% to 18.2645% in the original gain coordinate. Across the auxiliary parameter controls it spans 15.4417% to 19.0064%. These are sample ranges.

The overlapping windows retain weak signals in the CSV. Only rows with resolved=true enter the tolerance check. The residual after quartic subtraction has no assigned power law.

## Normalized hard arclength

The auxiliary coordinate is the arclength of the aligned hard endpoint divided by its initial speed. The path gap is a velocity norm, so its value is rescaled by the derivative of the inverse coordinate map. Only the fourth coefficient carries the reported sign. The leading gap remains positive.

| Q | z | δ | Arc C4 | Area | Mixed | Projected speed | Windows / 4 | Status |
|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| 0 | 10 | 0.036 | 55890.953654 | 56052.390450 | 3.66e-12 | -161.436795 | 3 | resolved_local |

The arc screen is separate from the primary gain-coordinate screen. It tests a finite reconstruction using fitted speed integrals of two degrees. A single resolved window is a limited cross-check.

After returning the five quadratic parameter controls to normalized arclength, the maximum relative C4 discrepancy is 1.56e-15. All controls preserve the initial gain scale.

## Scope

- One-sided gain expansion on two smooth local branches at a simple release.
- Short geodesic sides and the projected hard velocity on a Euclidean unit sphere.
- No global continuation or dynamical stability claim. The shares depend on the gain coordinate.
- Matrix and field checks have distinct scopes. Field checks sample finite witnesses only.

Independent field verification is recorded separately below when run.

## Independent checks

All 12 sampled fields passed. The largest physical residual was 2.0791e-10, the largest absolute leakage discrepancy was 1.014e-11 and the largest scaled six-channel discrepancy was 1.4094e-11.
