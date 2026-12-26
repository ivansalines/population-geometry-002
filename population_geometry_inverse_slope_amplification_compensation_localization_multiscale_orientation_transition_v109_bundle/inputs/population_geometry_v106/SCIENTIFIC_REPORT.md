# Population Geometry v106 — Sequential Sign Handover, Transverse Residual Persistence & Collective Orthogonality Law Audit

v106 · half-step validation

The 497-knot forecasts were fixed before testing all 993 gains per bank. Each target is re-located on the refined grid.

## Primary result

The initial tangent places 15 of 15 crossings at the correct ranks with 0 discordant comparisons out of 105. The largest absolute event error is 9.4120638e-06 against a minimum observed separation of 0.00028817244. The quadratic forecast has RMS timing error 1.7014204e-06 versus 4.0779369e-06 for the linear forecast.

BF → AC → AB → EF → BC → DF → AD → AE → BD → CD → CE → BE → CF → AF → DE

|Main route|Minimum|Orthogonal|Gap|RMS at turn / initial RMS|
|---|---:|---:|---:|---:|
|Continuation|0.1963373479|0.1968163030|0.0004789550668|4.93826792%|
|linear|0.1963399992|0.1968186941|0.0004786948397|4.93770319%|
|quadratic|0.1963369018|0.1968157198|0.0004788179392|4.93817843%|

## What carries the transverse residual

The observed split is 8 before and 7 after the collective turn. The two largest contributions to the squared norm there are AB and CF, totaling 55.8168%. The maximum difference from a tangent-predicted share is 7.32938e-06 in fractional units.

The tangent predicts a signed gap error of -0.054332%. Substituting measured amplitudes into the affine gap formula gives 0.0004787978789. This substitution is a separate consistency check. It uses the measured turn.

## Sensitivity

|Route|Model|Correct ranks|Timing RMSE|Relative gap error|Turn RMS error, relative|
|---|---|---:|---:|---:|---:|
|main|linear|15|4.077937e-06|-0.054332%|-0.011675%|
|main|quadratic|15|1.70142e-06|-0.028631%|-0.002052%|
|alt|linear|15|1.954227e-05|-0.080030%|-0.038656%|
|alt|quadratic|15|1.807606e-05|-0.054324%|-0.029032%|
|coarse|linear|15|3.058018e-06|-0.027599%|-0.007967%|
|coarse|quadratic|15|1.226291e-06|-0.001891%|0.001657%|
|shape|linear|15|1.825389e-05|-0.000228%|0.019567%|
|shape|quadratic|15|1.88483e-05|0.025366%|0.029158%|

Main-route stationary points from symmetric differences at steps 0.0001 and 0.00005 are 0.1963374697 and 0.1963374699. Their displacement from the bounded norm minimum is a numerical sensitivity diagnostic.

The weighted moment identities are exact for the affine surrogate. Agreement with the continued residual is the empirical question. The quadratic forecast is a separate local expansion. The endpoints and priors use the same six banks and field discretization. Numerical routes, including subsampling, are correlated. No new population, physical clock or universal law is inferred. See README.md for formulas and checks.
