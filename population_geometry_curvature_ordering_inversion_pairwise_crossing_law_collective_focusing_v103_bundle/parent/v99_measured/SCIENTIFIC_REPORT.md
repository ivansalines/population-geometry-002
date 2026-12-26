# Population Geometry v99

## Analytic quartic transport, projected-speed curvature and area–velocity coupling

Four frozen matrix cases from v84, compared with the archived v98 run.

The coefficients come from order-three implicit branch equations. All finite-offset estimates are checks. The rate is measured per gain fraction at fixed perturbation radius.

| Q | z | δ | C4 | Area | Mixed | Speed | Area % | Mixed % | Speed % | FD / 6 | Windows / 4 | Status |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| 216 | 10 | 0.006 | 2634.9936272 | 496.44057 | 574.39048 | 1564.16259 | 18.8403 | 21.7986 | 59.3612 | 5 | 2 | consistent_local |
| 216 | 14 | 0.006 | 2185.6146304 | 416.45878 | 474.53904 | 1294.61681 | 19.0545 | 21.7119 | 59.2335 | 3 | 2 | consistent_local |
| 1269 | 14 | 0.006 | 1054.4704275 | 202.15020 | 435.50936 | 416.81087 | 19.1708 | 41.3012 | 39.5280 | 3 | 2 | consistent_local |
| 1269 | 14 | 0.009 | 1041.0892209 | 199.04954 | 429.83154 | 412.20814 | 19.1194 | 41.2867 | 39.5939 | 3 | 2 | consistent_local |

## Checks

Maximum relative C4 discrepancy with the vector transport expansion is 1.743e-14. Both analytic evaluations share the branch coefficients.

The area share spans 18.8403% to 19.1708% in the original gain coordinate. Across the auxiliary parameter controls it spans 12.9078% to 20.7151%. These are sample ranges.

The overlapping windows retain weak signals in the CSV. Only rows with resolved=true enter the tolerance check. The residual after quartic subtraction has no assigned power law.

## Matched z and target

Comparing Q=216 with Q=1269, the mixed term changes from 474.53904 to 435.50936. Its share rises as C4 falls. The projected-speed term accounts arithmetically for 77.603% of the difference in C4. The two releases have different radii and gains. This comparison alone cannot isolate a causal Q effect.

## Normalized hard arclength

The auxiliary coordinate is the arclength of the aligned hard endpoint divided by its initial speed. The path gap is a velocity norm, so its value is rescaled by the derivative of the inverse coordinate map. Only the fourth coefficient carries the reported sign. The leading gap remains positive.

| Q | z | δ | Arc C4 | Area | Mixed | Projected speed | Windows / 4 | Status |
|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| 216 | 10 | 0.006 | -276.359829 | -274.041523 | 3.01e-14 | -2.318306 | 1 | resolved_local |
| 216 | 14 | 0.006 | -278.493374 | -274.123488 | -1.83e-14 | -4.369886 | 1 | resolved_local |
| 1269 | 14 | 0.006 | 130.449662 | 132.885558 | -3.81e-14 | -2.435896 | 1 | resolved_local |
| 1269 | 14 | 0.009 | 127.831120 | 130.240398 | 6.11e-14 | -2.409278 | 1 | resolved_local |

The arc screen is separate from the primary gain-coordinate screen. It tests a finite reconstruction using fitted speed integrals of two degrees. A single resolved window is a limited cross-check.

After returning the five quadratic parameter controls to normalized arclength, the maximum relative C4 discrepancy is 8.5e-15. All controls preserve the initial gain scale.

## Scope

- One-sided gain expansion on two smooth local branches at a simple release.
- Short geodesic sides and the projected hard velocity on a Euclidean unit sphere.
- No global continuation or dynamical stability claim. The shares depend on the gain coordinate.
- Matrix and field checks have distinct scopes. Field checks sample finite witnesses only.

Independent field verification is recorded separately below when run.

## Independent checks

All 48 sampled fields passed. The largest physical residual was 1.1188e-10, the largest absolute leakage discrepancy was 7.9122e-11 and the largest scaled six-channel discrepancy was 1.9824e-09.
