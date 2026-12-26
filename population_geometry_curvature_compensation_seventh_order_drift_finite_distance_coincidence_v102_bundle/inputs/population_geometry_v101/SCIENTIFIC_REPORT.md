# Population Geometry v101 — Moving Zero-Locus Curvature, Sixth-Order Coupling & Drift Universality Discrimination Audit

Four frozen banks, six simple roots. Each row describes α(h) = α₀ + v h + bₕ h² + O(h³). The last six columns distinguish weighted time from gain offset.

|Q|z|δ|root|α₀|v|b₄|b₅|b₆|bₜ|clock|bₕ|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|216|10|0.006|1|0.639817405|-3.0689041|15.623602|6.477201|-53.984357|-31.883554|-14.746522|-46.630076|
|216|14|0.006|1|0.641280811|-2.6124053|9.906948|11.490758|-56.969898|-35.572191|-11.323102|-46.895294|
|1269|14|0.006|1|0.254246034|1.0479519|1.674116|-3.693806|2.577287|0.557598|1.829402|2.387000|
|1269|14|0.006|2|0.910235926|0.0162481|-0.000402|0.168147|4.093809|4.261554|0.063544|4.325098|
|1269|14|0.009|1|0.254827544|1.0506976|1.683011|-3.727691|2.481833|0.437153|1.833774|2.270927|
|1269|14|0.009|2|0.910774273|0.0229582|-0.000804|0.237242|4.004855|4.241293|0.089678|4.330971|

## Discrimination

Q 216, root 1, z 10 → 14, δ 0.006 → 0.006. Relative changes are -14.8750% in v, +0.5688% in bₕ and +11.5691% in bₜ. Fresh root RMSE with the donor bₕ is 0.0001287 versus 0.002067 with the donor v and 0.0001209 with both local coefficients.

Q 1269, root 1, z 14 → 14, δ 0.006 → 0.009. Relative changes are +0.2620% in v, -4.8627% in bₕ and -21.6006% in bₜ. Fresh root RMSE with the donor bₕ is 2.571e-05 versus 1.16e-05 with the donor v and 2.233e-05 with both local coefficients.

Q 1269, root 2, z 14 → 14, δ 0.006 → 0.009. Relative changes are +41.2975% in v, +0.1358% in bₕ and -0.4754% in bₜ. Fresh root RMSE with the donor bₕ is 3.616e-07 versus 3.218e-05 with the donor v and 1.881e-07 with both local coefficients.

The upper Q 1269 pair nearly shares its gain quadratic coefficient. The lower pair more closely shares initial drift. Q 216 shows why the coordinate matters. Its similarity weakens in weighted time. The bank contrasts change one label at a time but cannot isolate causal effects. No common drift across these six roots is supported. Small transfer errors may also reflect cancellation by higher orders.

## Crossover of nonlinear and tangent displacements

At δ = 0.006, upper Q 1269, predicted h = 0.003756704, independently solved h = 0.003750944.

At δ = 0.009, upper Q 1269, predicted h = 0.005300929, independently solved h = 0.005293063.

The other four traces show no sampled sign bracket over 0.0005–0.008. This is a crossover in the position of a reduced residual zero. It does not indicate reversal of the full gap or a physical transition.

## Numerical checks

186 fresh root observations. Maximum fresh route discrepancy 2.06e-09. Maximum C₆ discrepancy 1.46e-11. Maximum absolute bₕ fit discrepancy at degree 4 and upper bound 0.0032 is 0.000341. Smaller windows show subtraction noise. See windows.csv for all sensitivities.

Removing the direct C₆ contribution increases fresh RMSE in 6 of six destination cases. The inherited channel comparison contains 336 pairs and 336 simultaneous sign matches. These checks reuse the same underlying banks.
