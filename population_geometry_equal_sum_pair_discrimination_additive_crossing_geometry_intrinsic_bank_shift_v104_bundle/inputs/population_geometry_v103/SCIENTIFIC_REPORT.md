# Population Geometry v103 — Curvature Ordering Inversion, Pairwise Crossing Law & Collective Focusing Audit

Full server grid · Q 1269 · z 14 · upper quartic root · 996 finite observations

A, B, C and D correspond to δ = 0.006, 0.009, 0.018 and 0.036. The table follows the effective quadratic remainder in gain coordinates. Rankings run from low to high.

|Pair|Gain offset|Before|After|Gap slope|
|---|---:|---|---|---:|
|CD|0.003886861|ABCD|ABDC|-2.477468|
|BD|0.006746253|ABDC|ADBC|-3.726290|
|AD|0.007659281|ADBC|DABC|-4.141158|
|BC|0.012922103|DABC|DACB|-1.254582|
|AC|0.013825824|DACB|DCAB|-1.672076|
|AB|0.016638322|DCAB|DCBA|-0.417851|

## Focusing

The width falls from 0.02578648 at h = 0.001 to 0.00970069 at 0.007659281, a contraction of 62.381%. It ends at 0.12480125. Minimum population standard deviation is 0.00391110 at 0.007270776. At minimum width A and D meet at the lower envelope while C remains above them. This is a finite narrowing. A four-way coincidence would require zero width.

Removing D moves the width minimum to 0.013825824. See subsets.csv for all four deletions.

## Clock and observable controls

|Axis and observable|Domain|Order at start|Order at end|Crossings|Minimum width|
|---|---|---|---|---:|---:|
|hh|0.001–0.032|ABCD|DCBA|6|0.009700695|
|th|0.00101–0.032|ABCD|DCBA|6|0.0097026095|
|ht|0.001–0.032|DCBA|DCBA|0|0.24005081|
|tt|0.00101–0.032|DCBA|DCBA|0|0.24006639|
|halpha|0.001–0.032|ABCD|ABCD|0|0.005819669|
|kappa|0.0015–0.03|DCAB|DCBA|1|0.09140687|
|half_second|0.0015–0.03|ABDC|DCBA|5|0.0097220314|

Aligning on weighted time preserves the inversion of the gain remainder. Recomputing the remainder in weighted time removes it on both grids. The position and signed graph curvature controls do not reproduce the six exchanges. The derivative controls use the interior of the v102 server grid. Early crossings outside that support are excluded.

## Pair rule

The descriptive fit is hᵢⱼ = 0.02171542 -0.33146790(δᵢ + δⱼ). The midpoints of the three complementary crossing pairs span 0.010262592 to 0.010290692. This pattern is expected under a pair-sum rule and is not independent confirmation.

|Model|Valid predictions|RMSE in h|Worst absolute error|
|---|---:|---:|---:|
|common|12/12|0.006330064|0.01057522|
|sum|12/12|0.0003397458|0.0006445173|
|delta_quadratic|12/12|0.0007069371|0.00160554|
|jet|12/12|0.001956411|0.003558707|

The common, sum and delta_quadratic baselines withhold a whole bank. The jet prediction uses both banks’ local coefficients. Each pair enters twice. The sum model was explored on these same four banks and all six sums are distinct. These scores are diagnostics, not independent evidence for a universal law. The empirical slope must not be interpreted as an exact rational constant.

## Checks

Maximum absolute α discrepancies are 4.35e-11 across routes and 5.74e-14 on shared v102 nodes. Largest crossing shift from v102 is 2.54e-10. The alternative interpolant gives minimum width 0.0097006679. Interpolation sensitivity limits the digits to interpret. No new field-space solve or global optimality test was made.
