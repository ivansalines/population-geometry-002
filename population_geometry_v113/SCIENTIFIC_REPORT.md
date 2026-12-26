# Population Geometry v113 — Paired Support Release, Cooperative Bridge Geometry & Sector Connectivity Discrimination Audit

VM measurements · Archived v110 and v112

All reported path barriers use discrete endpoints. The checked arms screen only the newly added edges for two-root continuity.

## shape4

The bank contains 659 states with both terms, 58 with neither and 0 mixed states. Exact CD+DF links number 0. Other single-pair policies reaching the opposite sector number 0.

Among the nearest links per opposite component, 296 meet the numerical interval test, 22 fail sampling and 3 remain unresolved.

|Opposite component|Extra changes|Links|Covered|Lowest entry peak|
|---|---:|---:|---:|---:|
|4409|3|16|16|0.388200825|
|16513|3|31|10|0.340885135|
|20505|3|48|48|0.394641984|
|20541|2|4|3|0.162296595|
|20848|3|150|147|0.217633715|
|20886|3|22|22|0.322438554|
|20917|3|29|29|0.228035694|
|22802|3|21|21|0.370065346|

|Policy|Limit|Reached|Opposite|Smallest|Components|
|---|---:|---:|---:|---:|---:|
|baseline|1|659|0|5|9|
|baseline|0.05|20|0|11|2|
|baseline|0.01|4|0|13|2|
|baseline|0.001|1|0|15|1|
|paired|1|659|0|5|9|
|paired|0.05|20|0|11|2|
|paired|0.01|4|0|13|2|
|paired|0.001|1|0|15|1|
|all_pairs|1|659|0|5|6|
|all_pairs|0.05|51|0|8|1|
|all_pairs|0.01|4|0|13|2|
|all_pairs|0.001|1|0|15|1|
|nearest|1|717|58|3|1|
|nearest|0.05|20|0|11|2|
|nearest|0.01|4|0|13|2|
|nearest|0.001|1|0|15|1|
|paired_checked|1|659|0|5|9|
|paired_checked|0.05|20|0|11|2|
|paired_checked|0.01|4|0|13|2|
|paired_checked|0.001|1|0|15|1|
|nearest_checked|1|717|58|3|1|
|nearest_checked|0.05|20|0|11|2|
|nearest_checked|0.01|4|0|13|2|
|nearest_checked|0.001|1|0|15|1|

Anchor 16520 · baseline unreachable, paired unreachable, all_pairs unreachable, nearest 0.34088514, paired_checked unreachable, nearest_checked 0.34088514

Anchor 16513 · baseline unreachable, paired unreachable, all_pairs unreachable, nearest 0.34088514, paired_checked unreachable, nearest_checked 0.34088514

Anchor 16516 · baseline unreachable, paired unreachable, all_pairs unreachable, nearest 0.34088514, paired_checked unreachable, nearest_checked 0.34088514

## alt23

The bank contains 2562 states with both terms, 0 with neither and 0 mixed states. Exact CD+DF links number 0. Other single-pair policies reaching the opposite sector number 0.

No opposite states exist. This case cannot test a transition.

|Policy|Limit|Reached|Opposite|Smallest|Components|
|---|---:|---:|---:|---:|---:|
|baseline|1|2562|0|3|1|
|baseline|0.05|6|0|13|5|
|baseline|0.01|1|0|15|20|
|baseline|0.001|1|0|15|2|
|paired|1|2562|0|3|1|
|paired|0.05|6|0|13|5|
|paired|0.01|1|0|15|20|
|paired|0.001|1|0|15|2|
|all_pairs|1|2562|0|3|1|
|all_pairs|0.05|287|0|5|1|
|all_pairs|0.01|1|0|15|13|
|all_pairs|0.001|1|0|15|2|
|nearest|1|2562|0|3|1|
|nearest|0.05|6|0|13|5|
|nearest|0.01|1|0|15|20|
|nearest|0.001|1|0|15|2|
|paired_checked|1|2562|0|3|1|
|paired_checked|0.05|6|0|13|5|
|paired_checked|0.01|1|0|15|20|
|paired_checked|0.001|1|0|15|2|
|nearest_checked|1|2562|0|3|1|
|nearest_checked|0.05|6|0|13|5|
|nearest_checked|0.01|1|0|15|20|
|nearest_checked|0.001|1|0|15|2|

## Scope

Nearest permits extra changes and explicitly links each opposite component by construction. Baseline exchanges are discrete. Covered uses floating-point sufficient inequalities for straight coefficient interpolation. Failure on one line does not exclude other paths. See README for the full protocol.
