# Population Geometry v108 — Shared-Bank Dominance, Signed Compensation Geometry & Shifted-Grid Robustness Audit

Preflight · v107 interleaved samples

The four grids use archived v107 knots. The 24 fresh endpoint checks are separate. Each bank has 496 samples per phase at gain step 6.25e-05. The coarse route doubles the step.

## Primary contrast · main cubic route, 0 to half a gain step

The fixed two-term reconstruction CD + DF ranks 7 of 105 with relative RMS error 72.32522%. The best combination is DE+DF. The five terms incident on D rank 1 of six equal-size bank sets, with relative RMS error 16.15223%.

CD and DF reinforce on AF, reinforce on BF and oppose on DE. The measured RMS displacement is 1.214554e-06 in λ, with 0 positions changed. The full 15-term linearized reconstruction has RMS error 6.56709e-11.

Moving only D gives RMS 2.304118e-06. Moving its complement gives 2.011047e-06. The cosine between these shift vectors is -0.8501023. Moving both gives 1.214554e-06. The RMS deviation from superposition is 7.59361e-11. The largest isolated response is D. The closest single-bank match to the joint shift is F.

## Stability across offsets

|Route|CD + DF first|D set first|AF, BF, DE sign pattern|Any reordered positions|
|---|---:|---:|---:|---:|
|main|4/6|6/6|1/6|0/6|
|alt|2/6|6/6|2/6|0/6|
|shape|1/6|6/6|4/6|0/6|
|coarse|2/6|6/6|4/6|0/6|

Each route uses the six forward contrasts from four origins. They share samples and are dependent. Coarse uses the same fractions of its own step.

## Signed compensation

For a fixed target, the contribution of raw crossing j is −Q[e,j] Δyⱼ / sₑ. CD and DF are respectively disjoint and adjacent for AF and BF. Both are adjacent for DE. Their relative signs therefore depend on the projector pattern and the raw crossing changes at that target zero. The three sign labels are correlated. A common sign relation is not evidence for three independent mechanisms.

## All main-route contrasts

|From|To|CD + DF rank|Relative RMS error|Best pair|Best bank set|AF|BF|DE|
|---:|---:|---:|---:|---|---|---|---|---|
|0.0|0.25|3|7.0137%|CD+CF|D|oppose|oppose|reinforce|
|0.0|0.5|7|72.3252%|DE+DF|D|reinforce|reinforce|oppose|
|0.0|0.75|1|33.1559%|CD+DF|D|oppose|oppose|reinforce|
|0.25|0.5|1|25.0992%|CD+DF|D|oppose|oppose|reinforce|
|0.25|0.75|1|18.6615%|CD+DF|D|oppose|oppose|reinforce|
|0.5|0.75|1|11.4667%|CD+DF|D|oppose|oppose|reinforce|

## Limits

The ranking evaluates signed reconstructions using both grids. It is not a prediction of the unknown offsets. A bank set retains five terms in an algebraic projection. A selective shift instead resamples one bank and recomputes all 15 residual zeros. Both tests retain the same physical matrices and field discretization. Near-zero differences and cancellation should be compared with the full reconstruction error and route sensitivity.
