# Population Geometry v112 — Reversible Reconfiguration, Exchange-Assisted Barrier Bypass & Support Connectivity Audit

**SYNTHETIC TEST ONLY · Five artificial labels**

Artificial graph for software validation. No VM measurements enter this preview.

Each policy starts at the complete set. Delete allows single removals. Return adds single insertions. Swap adds one-for-one exchanges to deletions. Combined permits all three moves. Every visited state must satisfy the original sign checks.

## synthetic

|Policy|Limit|Reachable|Strong components|Smallest size|Endpoints|Common terms|
|---|---:|---:|---:|---:|---:|---|
|delete|1|25|25|1|1|C|
|delete|0.05|10|18|2|5|none|
|delete|0.01|1|7|5|1|A+B+C+D+E|
|delete|0.001|1|1|5|1|A+B+C+D+E|
|return|1|25|1|1|1|C|
|return|0.05|18|1|1|1|C|
|return|0.01|1|2|5|1|A+B+C+D+E|
|return|0.001|1|1|5|1|A+B+C+D+E|
|swap|1|25|5|1|1|C|
|swap|0.05|18|5|1|1|C|
|swap|0.01|1|3|5|1|A+B+C+D+E|
|swap|0.001|1|1|5|1|A+B+C+D+E|
|combined|1|25|1|1|1|C|
|combined|0.05|18|1|1|1|C|
|combined|0.01|1|2|5|1|A+B+C+D+E|
|combined|0.001|1|1|5|1|A+B+C+D+E|

### Minimum peaks for identical destinations

|Mask|Destination|Delete|Return|Swap|Combined|
|---:|---|---:|---:|---:|---:|
|9|A+D|0.02|0.02|0.02|0.02|
|5|A+C|0.14|0.02|0.02|0.02|
|4|C|0.08|0.045|0.045|0.045|
|3|A+B|0.032|0.032|0.025|0.025|

Compared with delete, the combined policy reaches 0 additional destinations and strictly lowers 10 finite barriers.

Compared with return, the combined policy reaches 0 additional destinations and strictly lowers 1 finite barriers.

Compared with swap, the combined policy reaches 0 additional destinations and strictly lowers 0 finite barriers.

### First move

At the full set no absent term can enter. Every policy must start with a deletion, so the first admissible peak is shared. Check first_moves in thresholds.csv.

## Limits

One is the sign-only bound. Strong components count mutually accessible states, including isolated vertices. The atomic exchange checks both endpoints. A blocked exchange lacks a two-step realization at that peak through either intersection or union. Longer alternatives are assessed by comparing optimal policies. No continuous exchange or physical reversibility is inferred. Counts refer to shortest paths at the stated bound.
