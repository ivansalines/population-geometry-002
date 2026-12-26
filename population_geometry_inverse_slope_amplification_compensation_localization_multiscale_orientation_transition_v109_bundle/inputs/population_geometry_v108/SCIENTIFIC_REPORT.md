# Population Geometry v108 — Shared-Bank Dominance, Signed Compensation Geometry & Shifted-Grid Robustness Audit

Measured · fixed gain spacing

All four phase grids use fresh solutions on the archived matrices. Each bank has 1,984 samples per phase at gain step 1.5625e-05. The coarse route doubles the step.

## Primary contrast · main cubic route, 0 to half a gain step

The fixed two-term reconstruction CD + DF ranks 1 of 105 with relative RMS error 11.48940%. The best combination is CD+DF. The five terms incident on D rank 1 of six equal-size bank sets, with relative RMS error 8.45869%.

CD and DF reinforce on AF, reinforce on BF and oppose on DE. The measured RMS displacement is 2.454849e-06 in λ, with 0 positions changed. The full 15-term linearized reconstruction has RMS error 4.50106e-11.

Moving only D gives RMS 3.082212e-06. Moving its complement gives 1.725091e-06. The cosine between these shift vectors is -0.6065170. Moving both gives 2.454849e-06. The RMS deviation from superposition is 4.29439e-11. The largest isolated response is D. The closest single-bank match to the joint shift is D.

## Stability across offsets

|Route|CD + DF first|D set first|AF, BF, DE sign pattern|Any reordered positions|
|---|---:|---:|---:|---:|
|main|2/6|6/6|2/6|0/6|
|alt|0/6|6/6|3/6|0/6|
|shape|2/6|6/6|2/6|0/6|
|coarse|6/6|6/6|5/6|0/6|

Each route uses the six forward contrasts from four origins. They share samples and are dependent. Coarse uses the same fractions of its own step.

## Signed compensation

For a fixed target, the contribution of raw crossing j is −Q[e,j] Δyⱼ / sₑ. CD and DF are respectively disjoint and adjacent for AF and BF. Both are adjacent for DE. Their relative signs therefore depend on the projector pattern and the raw crossing changes at that target zero. The three sign labels are correlated. A common sign relation is not evidence for three independent mechanisms.

## All main-route contrasts

|From|To|CD + DF rank|Relative RMS error|Best pair|Best bank set|AF|BF|DE|
|---:|---:|---:|---:|---|---|---|---|---|
|0.0|0.25|1|51.3743%|CD+DF|D|oppose|oppose|reinforce|
|0.0|0.5|1|11.4894%|CD+DF|D|reinforce|reinforce|oppose|
|0.0|0.75|14|72.5456%|DE+DF|D|reinforce|reinforce|oppose|
|0.25|0.5|14|42.1924%|CD+CE|D|oppose|oppose|reinforce|
|0.25|0.75|2|14.2576%|CD+DE|D|oppose|oppose|reinforce|
|0.5|0.75|105|159.7967%|DE+DF|D|oppose|oppose|reinforce|

## Limits

The ranking evaluates signed reconstructions using both grids. It is not a prediction of the unknown offsets. A bank set retains five terms in an algebraic projection. A selective shift instead resamples one bank and recomputes all 15 residual zeros. Both tests retain the same physical matrices and field discretization. Near-zero differences and cancellation should be compared with the full reconstruction error and route sensitivity.
