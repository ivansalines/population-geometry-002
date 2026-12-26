# Population Geometry v113 — Paired Support Release, Cooperative Bridge Geometry & Sector Connectivity Discrimination Audit

SYNTHETIC ONLY · Six artificial terms

All reported path barriers use discrete endpoints. The checked arms screen only the newly added edges for two-root continuity.

## demo

The bank contains 2 states with both terms, 2 with neither and 0 mixed states. Exact CD+DF links number 2. Other single-pair policies reaching the opposite sector number 0.

Among the nearest links per opposite component, 2 meet the numerical interval test, 0 fail sampling and 0 remain unresolved.

|Opposite component|Extra changes|Links|Covered|Lowest entry peak|
|---|---:|---:|---:|---:|
|7|0|2|2|0.000559358173|

|Policy|Limit|Reached|Opposite|Smallest|Components|
|---|---:|---:|---:|---:|---:|
|baseline|1|2|0|5|2|
|baseline|0.05|2|0|5|2|
|baseline|0.01|2|0|5|2|
|baseline|0.001|1|0|6|2|
|paired|1|4|2|3|1|
|paired|0.05|4|2|3|1|
|paired|0.01|4|2|3|1|
|paired|0.001|2|1|4|1|
|all_pairs|1|4|2|3|1|
|all_pairs|0.05|4|2|3|1|
|all_pairs|0.01|4|2|3|1|
|all_pairs|0.001|2|1|4|1|
|nearest|1|4|2|3|1|
|nearest|0.05|4|2|3|1|
|nearest|0.01|4|2|3|1|
|nearest|0.001|2|1|4|1|
|paired_checked|1|4|2|3|1|
|paired_checked|0.05|4|2|3|1|
|paired_checked|0.01|4|2|3|1|
|paired_checked|0.001|2|1|4|1|
|nearest_checked|1|4|2|3|1|
|nearest_checked|0.05|4|2|3|1|
|nearest_checked|0.01|4|2|3|1|
|nearest_checked|0.001|2|1|4|1|

## offset

The bank contains 1 states with both terms, 1 with neither and 0 mixed states. Exact CD+DF links number 0. Other single-pair policies reaching the opposite sector number 0.

Among the nearest links per opposite component, 1 meet the numerical interval test, 0 fail sampling and 0 remain unresolved.

|Opposite component|Extra changes|Links|Covered|Lowest entry peak|
|---|---:|---:|---:|---:|
|7|1|1|1|0.00429029243|

|Policy|Limit|Reached|Opposite|Smallest|Components|
|---|---:|---:|---:|---:|---:|
|baseline|1|1|0|6|2|
|baseline|0.05|1|0|6|2|
|baseline|0.01|1|0|6|2|
|baseline|0.001|1|0|6|1|
|paired|1|1|0|6|2|
|paired|0.05|1|0|6|2|
|paired|0.01|1|0|6|2|
|paired|0.001|1|0|6|1|
|all_pairs|1|1|0|6|2|
|all_pairs|0.05|1|0|6|2|
|all_pairs|0.01|1|0|6|2|
|all_pairs|0.001|1|0|6|1|
|nearest|1|2|1|3|1|
|nearest|0.05|2|1|3|1|
|nearest|0.01|2|1|3|1|
|nearest|0.001|1|0|6|1|
|paired_checked|1|1|0|6|2|
|paired_checked|0.05|1|0|6|2|
|paired_checked|0.01|1|0|6|2|
|paired_checked|0.001|1|0|6|1|
|nearest_checked|1|2|1|3|1|
|nearest_checked|0.05|2|1|3|1|
|nearest_checked|0.01|2|1|3|1|
|nearest_checked|0.001|1|0|6|1|

## one_sector

The bank contains 2 states with both terms, 0 with neither and 0 mixed states. Exact CD+DF links number 0. Other single-pair policies reaching the opposite sector number 0.

No opposite states exist. This case cannot test a transition.

|Policy|Limit|Reached|Opposite|Smallest|Components|
|---|---:|---:|---:|---:|---:|
|baseline|1|2|0|5|1|
|baseline|0.05|2|0|5|1|
|baseline|0.01|2|0|5|1|
|baseline|0.001|1|0|6|1|
|paired|1|2|0|5|1|
|paired|0.05|2|0|5|1|
|paired|0.01|2|0|5|1|
|paired|0.001|1|0|6|1|
|all_pairs|1|2|0|5|1|
|all_pairs|0.05|2|0|5|1|
|all_pairs|0.01|2|0|5|1|
|all_pairs|0.001|1|0|6|1|
|nearest|1|2|0|5|1|
|nearest|0.05|2|0|5|1|
|nearest|0.01|2|0|5|1|
|nearest|0.001|1|0|6|1|
|paired_checked|1|2|0|5|1|
|paired_checked|0.05|2|0|5|1|
|paired_checked|0.01|2|0|5|1|
|paired_checked|0.001|1|0|6|1|
|nearest_checked|1|2|0|5|1|
|nearest_checked|0.05|2|0|5|1|
|nearest_checked|0.01|2|0|5|1|
|nearest_checked|0.001|1|0|6|1|

## Scope

Nearest permits extra changes and explicitly links each opposite component by construction. Baseline exchanges are discrete. Covered uses floating-point sufficient inequalities for straight coefficient interpolation. Failure on one line does not exclude other paths. See README for the full protocol.
