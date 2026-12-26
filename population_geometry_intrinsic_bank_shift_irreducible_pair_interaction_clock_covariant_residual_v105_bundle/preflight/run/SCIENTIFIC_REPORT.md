# Population Geometry v105 — Intrinsic Bank Shift, Irreducible Pair Interaction & Clock-Covariant Residual Audit


Preflight · v104 samples


The curves use the authenticated v104 sample grid. The 18 fresh endpoint checks are separate.


## Signed projections and prediction

|View|RMS residual|Peak magnitude|RMS / SD|Cosine vs gain|Opposite signs|LOO additive|LOO product|LOO clock|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|h|9.2234768e-06|2.0470442e-05|0.00225127|1.000000000|0/15|1.5372461e-05|1.1509927e-06|7.1574496e-07|
|t|3.7713474e-05|8.1025197e-05|0.00849387|-0.998114171|15/15|6.285579e-05|1.4907966e-07|1.8170893e-07|
|pull|9.5453156e-06|2.1158046e-05|0.00233114|0.999995144|0/15|1.5908859e-05|1.1315917e-06|6.7828962e-07|




Each LOO column gives the root mean square of 15 held-out errors after refitting. Compare them within rows. Absolute errors use the original coordinate of that row.


## What changes with the clock


The raw weighted clock reverses 15 signs relative to gain. After the common inverse map, 0 signs differ. The six individual clocks used separately as shared references give cosines with gain from 0.999995014 to 0.999995260.


The raw t decomposition gives RMS 4.7959747e-05 for common curvature acting on the additive fit, 9.8479728e-06 for the carried gain residual and 4.0654134e-07 for bank realignment. These are signed vectors. Their norms do not add. In gain units the RMS of the projected realignment is 3.2316439e-07.


At λ = 0.1968159358 the raw residual is orthogonal to its initial direction. Raw RMS is 4.5547517e-07 and pulled RMS is 9.2998365e-06. Across all detected brackets the refined locations span 0.196802934 to 0.196817574. This parameter describes a clock blend, not a physical threshold.


## Identifiability


On gain, the projected product and projected squared crossing vector have cosine 0.999764424. A monotone map h + k h² with k = 0.85584150 leaves RMS 3.4864311e-07 in transformed units. This fitted counterexample and the independently defined mean clock answer different questions. A nonzero residual excludes exact additivity in the specified coordinate within our numerical screen. It does not by itself identify a physical pair coupling.


Bank order survives 18/18 deletion checks. Largest residual change across alternate routes and views is 7.495645e-09 in the corresponding coordinate. Largest absolute crossing difference from matching v104 routes is 0.


The parent field mesh is shared. Deterministic interpolation and route comparisons do not bound field bias. The 15 edges share vertices and the exploratory alternatives were examined on this bank set. New bank spacings and a clock specified independently of these outcomes would test discrimination.
