# Population Geometry v106 — Sequential Sign Handover, Transverse Residual Persistence & Collective Orthogonality Law Audit

Preflight · v105 replay

This is a retrospective test on the 497-knot v105 bank grid. Eighteen fresh solves check the solver only.

## Primary result

The initial tangent places 15 of 15 crossings at the correct ranks with 0 discordant comparisons out of 105. The largest absolute event error is 5.8102011e-06 against a minimum observed separation of 0.00028886241. The quadratic forecast has RMS timing error 1.6313539e-07 versus 3.2421438e-06 for the linear forecast.

BF → AC → AB → EF → BC → DF → AD → AE → BD → CD → CE → BE → CF → AF → DE

|Main route|Minimum|Orthogonal|Gap|RMS at turn / initial RMS|
|---|---:|---:|---:|---:|
|Continuation|0.1963369845|0.1968158213|0.0004788367827|4.93815747%|
|linear|0.1963399992|0.1968186941|0.0004786948397|4.93770319%|
|quadratic|0.1963369018|0.1968157198|0.0004788179392|4.93817843%|

## What carries the transverse residual

The observed split is 8 before and 7 after the collective turn. The two largest contributions to the squared norm there are AB and CF, totaling 55.8178%. The maximum difference from a tangent-predicted share is 5.45832e-06 in fractional units.

The tangent predicts a signed gap error of -0.029643%. Substituting measured amplitudes into the affine gap formula gives 0.0004787755738. This substitution is a separate consistency check. It uses the measured turn.

## Sensitivity

|Route|Model|Correct ranks|Timing RMSE|Relative gap error|Turn RMS error, relative|
|---|---|---:|---:|---:|---:|
|main|linear|15|3.242144e-06|-0.029643%|-0.009199%|
|main|quadratic|15|1.631354e-07|-0.003935%|0.000424%|
|alt|linear|15|3.241706e-06|-0.039487%|-0.009201%|
|alt|quadratic|15|1.637195e-07|-0.013772%|0.000426%|
|coarse|linear|15|3.242193e-06|-0.003776%|-0.009199%|
|coarse|quadratic|15|1.630336e-07|0.021938%|0.000424%|
|shape|linear|15|3.306275e-06|-0.032935%|-0.009094%|
|shape|quadratic|15|1.766065e-07|-0.007349%|0.000494%|

Main-route stationary points from symmetric differences at steps 0.0001 and 0.00005 are 0.1963370104 and 0.1963370101. Their displacement from the bounded norm minimum is a numerical sensitivity diagnostic.

The weighted moment identities are exact for the affine surrogate. Agreement with the continued residual is the empirical question. The quadratic forecast is a separate local expansion. The endpoints and priors use the same six banks and field discretization. Numerical routes, including subsampling, are correlated. No new population, physical clock or universal law is inferred. See README.md for formulas and checks.
