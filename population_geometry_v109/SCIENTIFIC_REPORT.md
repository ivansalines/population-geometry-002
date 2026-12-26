# Population Geometry v109 — Inverse-Slope Amplification, Compensation Localization & Multiscale Orientation Transition Audit

Server · recomputed endpoint grid

95,232 endpoint rows. 240 comparisons. All 15 targets enter each vector.

## Cubic interpolation · half-step intervention

|Stride|Residual cosine|Linear cosine|Measured cosine|Without DE|DE residual share|DE shift share|First exponent|
|---:|---:|---:|---:|---:|---:|---:|---:|
|1|-0.13166|-0.38449|-0.38451|+0.48695|6.54%|70.18%|—|
|2|+0.79160|+0.02732|+0.02732|+0.89695|3.32%|47.13%|—|
|3|-0.30634|-0.10382|-0.10384|+0.34069|2.90%|49.29%|—|
|4|-0.44612|-0.60651|-0.60652|-0.05436|6.54%|82.11%|—|
|5|+0.57206|+0.64913|+0.64911|+0.64456|2.06%|48.27%|—|
|6|+0.79485|-0.26849|-0.26850|+0.84842|4.84%|67.06%|0.698982|
|7|-0.51454|-0.82363|-0.82364|-0.83879|0.34%|6.89%|—|
|8|+0.80276|+0.44710|+0.44705|+0.89218|1.21%|24.12%|—|
|9|-0.84592|-0.79629|-0.79629|-0.50779|7.13%|86.71%|—|
|10|-0.75328|-0.50291|-0.50289|-0.84574|0.55%|13.02%|—|
|11|-0.93837|-0.97762|-0.97763|-0.93561|8.45%|80.99%|—|
|12|+0.94287|+0.95998|+0.95998|+0.85885|9.33%|87.29%|—|
|13|+0.90982|+0.50765|+0.50766|+0.95606|0.96%|21.26%|—|
|14|+0.98228|+0.95411|+0.95412|+0.94154|4.49%|68.86%|—|
|15|+0.96952|+0.90822|+0.90823|+0.97776|3.59%|59.13%|—|
|16|-0.79577|-0.85010|-0.85010|-0.85722|3.32%|53.91%|—|
|17|+0.68574|-0.07579|-0.07588|+0.52009|1.43%|53.41%|0.898722|
|18|+0.58946|+0.97156|+0.97156|+0.73772|35.00%|93.12%|—|
|19|+0.21869|+0.09230|+0.09228|+0.75494|3.23%|37.39%|—|
|20|+0.70255|+0.71578|+0.71577|+0.86618|2.07%|39.58%|—|
|21|-0.56151|-0.37182|-0.37182|+0.01756|4.20%|70.86%|—|
|22|+0.99730|+0.98443|+0.98443|+0.99784|2.85%|49.34%|—|
|23|-0.73462|-0.95846|-0.95847|-0.28061|44.12%|95.91%|—|
|24|-0.36104|-0.49285|-0.49285|-0.51251|0.80%|25.05%|—|
|25|-0.93398|-0.98647|-0.98647|-0.90016|10.62%|87.85%|—|
|26|-0.66254|-0.45151|-0.45151|-0.41480|3.53%|72.40%|—|
|27|-0.64648|-0.65447|-0.65447|-0.26696|3.74%|78.92%|—|
|28|+0.80118|+0.73955|+0.73956|+0.64731|2.85%|64.96%|—|
|29|+0.50758|+0.41115|+0.41114|+0.67828|0.79%|20.84%|—|
|30|+0.34488|+0.21171|+0.21170|+0.65863|1.19%|22.70%|—|
|31|+0.36951|+0.53598|+0.53597|-0.29483|10.55%|78.27%|—|
|32|+0.87533|+0.65623|+0.65625|+0.94423|0.33%|8.34%|—|

## Stride 6 · selected during preflight

The measured cosine is -0.2684996. The signed difference from the inverse-slope prediction is -8.64e-06. The cosine after halving the derivative interval is -0.2684895. The most concentrated term by absolute product changes from CD in the residuals to DE in the observed shifts.

## Across sampled scales

|Route|Offset|Cases|Resolved residual vs shift reversals|Adjacent shift flips|Unresolved intervals|Reordered cases|
|---|---|---:|---:|---:|---:|---:|
|main|half|32|2|13|0|0|
|main|fixed|32|8|15|0|0|
|main|quarter|16|3|5|0|0|
|shape|half|32|5|4|0|0|
|shape|fixed|32|9|18|0|0|
|shape|quarter|16|2|3|0|0|
|alt|half|32|0|17|0|0|
|alt|fixed|32|3|17|0|0|
|alt|quarter|16|1|7|0|0|

## Diagnostics

Largest absolute difference between predicted and observed cosines 0.0001061. Largest change in predicted cosine on halving the derivative step 3.126e-06. Largest relative RMS error of either individual linear shift 0.0002406.

p varies the weighting of already measured residuals. Its roots are diagnostic. Adjacent grid sign flips are discrete comparisons. Neither identifies a physical critical point. The reference clocks differ by target. The two interventions share curves and do not provide independent replicates. Inspect weak signals and route disagreements before drawing conclusions.
