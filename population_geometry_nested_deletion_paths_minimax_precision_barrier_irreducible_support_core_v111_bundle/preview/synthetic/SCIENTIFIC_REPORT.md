# Population Geometry v111 — Nested Deletion Paths, Minimax Precision Barrier & Irreducible Support Core Audit

**SYNTHETIC TEST ONLY · Five artificial labels**

Artificial graph for software validation. No measurements from v110 enter this preview.

## Minimum retained terms

|Case|Tolerance|Any|Final only|All steps|Endpoints|Orders|Shared terms|
|---|---:|---:|---:|---:|---:|---:|---|
|synthetic|Signs|1|1|1|1|5|A|
|synthetic|0.05|1|1|1|1|2|A|
|synthetic|0.01|1|1|5|1|1|A+B+C+D+E|
|synthetic|0.001|2|5|5|1|1|A+B+C+D+E|

Any allows an isolated stable subset. Final only requires a sign-preserving path and measures precision at its endpoint. All steps bounds the worst error along the entire path. Shared terms are the intersection of all smallest reachable endpoints at the given bound. This intersection can itself fail the crossing test.

## Witness paths

### synthetic · signs only

Retain A. Peak error 0.04. Final error 0.008.

start → D → E → C → B

The maximum occurs with 4 terms retained.

### synthetic · 0.05

Retain A. Peak error 0.04. Final error 0.008.

start → D → E → C → B

The maximum occurs with 4 terms retained.

### synthetic · 0.01

Retain A+B+C+D+E. Peak error 0. Final error 0.

start

The maximum occurs with 5 terms retained.

### synthetic · 0.001

Retain A+B+C+D+E. Peak error 0. Final error 0.

start

The maximum occurs with 5 terms retained.

## Where does the precision cost occur?

synthetic · Largest difference between the optimal path peak and best reachable endpoint error is 0.034 at size 2. The two optima may use different subsets. See nodes.csv for the excess at a fixed destination.

## Scope

These minima are conditional on frozen coefficients and single deletions. The three v110 checks share data. Counts are exact for the stored graph and are not probabilities. This analysis does not measure continuous paths, physical irreversibility or a universal support core.
