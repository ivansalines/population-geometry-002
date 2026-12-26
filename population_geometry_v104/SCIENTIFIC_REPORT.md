# Population Geometry v104 — Equal-Sum Pair Discrimination, Additive Crossing Geometry & Intrinsic Bank Shift Audit

Field results

Training uses only A–D from v103. The response is the upper-root gain remainder Bₕ. hh compares it at equal gain h and th at equal weighted length t. The signed contrast is the first crossing minus the second.

|Axis|Pair contrast|Sum|Sum-only prediction|Frozen additive prediction|Observed|Sensitivity screen|
|---|---|---:|---:|---:|---:|---|
|hh|BC − EF|0.027|0|-3.69812152e-05|-3.63859903e-05|additive_closer|
|hh|AC − BF|0.024|0|-5.54718227e-05|-5.43313097e-05|additive_closer|
|hh|AF − BE|0.021|0|-3.69812152e-05|-3.6051014e-05|additive_closer|
|th|BC − EF|0.027|0|-3.98817159e-05|-4.02995234e-05|additive_closer|
|th|AC − BF|0.024|0|-5.98225738e-05|-6.06219454e-05|additive_closer|
|th|AF − BE|0.021|0|-3.98817159e-05|-4.05365515e-05|additive_closer|

## Interpretation

The primary contrast is BC − EF on h. A sign-resolved difference challenges a sum-only law in these finite banks. A closer additive prediction is evidence about this contrast only. The sensitivity screen covers routing, sampling, interpolation and direct refinement where available. It cannot resolve shared field discretization bias.

## Nine held-out crossings per coordinate

|View|Model|RMSE|Largest absolute error|
|---|---|---:|---:|
|hh|sum|0.0001452546|0.0002796693|
|hh|square_sum|0.0001374726|0.0002640517|
|hh|additive|9.388051e-06|1.760486e-05|
|th|sum|0.0001178602|0.0002181529|
|th|square_sum|0.0001482983|0.0002830454|
|th|additive|3.698158e-05|6.446564e-05|

For hh, maximum disagreement of the three complementary sums is 5.614551e-05 over 15 quartets. The post-fit bank contributions are descriptive and share crossing data.

For th, maximum disagreement of the three complementary sums is 0.0002336432 over 15 quartets. The post-fit bank contributions are descriptive and share crossing data.
