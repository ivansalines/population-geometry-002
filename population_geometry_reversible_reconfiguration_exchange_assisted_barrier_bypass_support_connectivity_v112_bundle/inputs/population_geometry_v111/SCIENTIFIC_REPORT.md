# Population Geometry v111 — Nested Deletion Paths, Minimax Precision Barrier & Irreducible Support Core Audit

**VM results · v110 frozen supports**

## Minimum retained terms

|Case|Tolerance|Any|Final only|All steps|Endpoints|Orders|Shared terms|
|---|---:|---:|---:|---:|---:|---:|---|
|shape4|Signs|3|7|7|6|20412|BD+CD+CF+DE+DF|
|shape4|0.05|8|8|11|3|36|AF+BD+BE+BF+CD+CF+DE+DF+EF|
|shape4|0.01|10|10|13|1|2|AB+AD+AE+AF+BC+BD+BE+BF+CD+CF+DE+DF+EF|
|shape4|0.001|15|15|15|1|1|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF|
|alt23|Signs|3|3|3|1|9722084|AF+CD+DF|
|alt23|0.05|5|5|13|2|2|AC+AD+AF+BD+BE+BF+CD+CE+CF+DE+DF+EF|
|alt23|0.01|5|5|15|1|1|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF|
|alt23|0.001|10|10|15|1|1|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF|

Any allows an isolated stable subset. Final only requires a sign-preserving path and measures precision at its endpoint. All steps bounds the worst error along the entire path. Shared terms are the intersection of all smallest reachable endpoints at the given bound. This intersection can itself fail the crossing test.

## Witness paths

### shape4 · signs only

Retain AD+AF+BD+CD+CF+DE+DF. Peak error 0.13340532. Final error 0.13340532.

start → CE → AC → BC → BE → EF → AE → AB → BF

The maximum occurs with 7 terms retained.

### shape4 · 0.05

Retain AB+AD+AF+BD+BE+BF+CD+CF+DE+DF+EF. Peak error 0.033876263. Final error 0.011971288.

start → CE → AC → BC → AE

The maximum occurs with 12 terms retained.

### shape4 · 0.01

Retain AB+AD+AE+AF+BC+BD+BE+BF+CD+CF+DE+DF+EF. Peak error 0.0052358125. Final error 0.0052358125.

start → CE → AC

The maximum occurs with 13 terms retained.

### shape4 · 0.001

Retain AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF. Peak error 0. Final error 0.

start

The maximum occurs with 15 terms retained.

### alt23 · signs only

Retain AF+CD+DF. Peak error 0.24874396. Final error 0.24874396.

start → AE → BD → AC → BE → CE → DE → BC → AB → BF → EF → CF → AD

The maximum occurs with 3 terms retained.

### alt23 · 0.05

Retain AB+AC+AD+AF+BD+BE+BF+CD+CE+CF+DE+DF+EF. Peak error 0.039546867. Final error 0.012538398.

start → AE → BC

The maximum occurs with 14 terms retained.

### alt23 · 0.01

Retain AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF. Peak error 0. Final error 0.

start

The maximum occurs with 15 terms retained.

### alt23 · 0.001

Retain AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF. Peak error 0. Final error 0.

start

The maximum occurs with 15 terms retained.

## Where does the precision cost occur?

alt23 · Largest difference between the optimal path peak and best reachable endpoint error is 0.20457268 at size 5. The two optima may use different subsets. See nodes.csv for the excess at a fixed destination.

shape4 · Largest difference between the optimal path peak and best reachable endpoint error is 0.046467833 at size 8. The two optima may use different subsets. See nodes.csv for the excess at a fixed destination.

## Scope

These minima are conditional on frozen coefficients and single deletions. The three v110 checks share data. Counts are exact for the stored graph and are not probabilities. This analysis does not measure continuous paths, physical irreversibility or a universal support core.
