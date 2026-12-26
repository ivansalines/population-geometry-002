# Population Geometry v102 — Curvature Compensation, Seventh-Order Drift & Finite-Distance Coincidence Audit

The table follows the upper Q 1269 zero. The seventh-order contribution to the cubic drift is −C₇/C₄′. The remaining terms include interactions and the change of clock.

|δ|bₕ|C₇|−C₇/C₄′|clock correction|cₕ|
|---:|---:|---:|---:|---:|---:|
|0.006|4.3250975|93668.5279|-73.274306|33.558366|2.3379270|
|0.009|4.3309712|91238.5416|-72.346922|33.453419|2.0471085|
|0.018|4.3451946|84263.2213|-69.563475|33.117403|1.0952818|
|0.036|4.3544539|71616.1722|-63.978318|32.325092|-1.1926870|

## Upper pair at δ = 0.006 and 0.009

The four constrained fits place the graph-curvature crossing in [0.002469461, 0.002469482]. This spread measures sensitivity to the fit, not statistical uncertainty.

* beff crosses at h ≈ 0.01663832 with signed position difference +0.00064999. Stability screen = True.
* half_second crosses at h ≈ 0.00586557 with signed position difference +0.00057784. Stability screen = True.

Across the 10 roots, the local cubic reduces position RMSE in 9 cases versus the quadratic and 10 versus omission of the direct seventh-order term. The scoring interval is [0.001, 0.006].

The scan records 0 sign changes in position difference. The upper branches show 6 effective-coefficient crossings across six pairs. Coincidence of one derivative or one residual coefficient does not imply equality of positions. See comparisons.csv for the tested domains, including zero counts. Early fits are separate from the interior stencil scan. No new field-space validation or global optimality test was performed.
