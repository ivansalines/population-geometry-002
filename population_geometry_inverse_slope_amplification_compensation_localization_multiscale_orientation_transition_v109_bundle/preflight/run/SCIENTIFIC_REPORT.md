# Population Geometry v109 — Inverse-Slope Amplification, Compensation Localization & Multiscale Orientation Transition Audit

Preflight · archived v108 endpoints

47,616 endpoint rows. 9 comparisons. All 15 targets enter each vector.

## Cubic interpolation · half-step intervention

|Stride|Residual cosine|Linear cosine|Measured cosine|Without DE|DE residual share|DE shift share|First exponent|
|---:|---:|---:|---:|---:|---:|---:|---:|
|4|-0.44612|-0.60652|-0.60652|-0.05438|6.54%|82.11%|—|
|6|+0.79485|-0.26849|-0.26850|+0.84844|4.84%|67.06%|0.698979|
|8|+0.80277|+0.44711|+0.44703|+0.89217|1.21%|24.12%|—|
|16|-0.79577|-0.85009|-0.85010|-0.85722|3.32%|53.91%|—|
|32|+0.87533|+0.65624|+0.65625|+0.94423|0.33%|8.34%|—|

## Stride 6 · selected during preflight

The measured cosine is -0.2685009. The signed difference from the inverse-slope prediction is -9.59e-06. The cosine after halving the derivative interval is -0.2684905. The most concentrated term by absolute product changes from CD in the residuals to DE in the observed shifts.

## Across sampled scales

|Route|Offset|Cases|Resolved residual vs shift reversals|Adjacent shift flips|Unresolved intervals|Reordered cases|
|---|---|---:|---:|---:|---:|---:|
|main|half|5|1|3|0|0|
|main|quarter|4|0|2|0|0|

## Diagnostics

Largest absolute difference between predicted and observed cosines 8.453e-05. Largest change in predicted cosine on halving the derivative step 7.868e-07. Largest relative RMS error of either individual linear shift 0.0001359.

p varies the weighting of already measured residuals. Its roots are diagnostic. Adjacent grid sign flips are discrete comparisons. Neither identifies a physical critical point. The reference clocks differ by target. The two interventions share curves and do not provide independent replicates. Inspect weak signals and route disagreements before drawing conclusions.
