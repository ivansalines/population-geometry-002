# Population Geometry v112 — Reversible Reconfiguration, Exchange-Assisted Barrier Bypass & Support Connectivity Audit

**VM results · Archived v111 graph**

Each policy starts at the complete set. Delete allows single removals. Return adds single insertions. Swap adds one-for-one exchanges to deletions. Combined permits all three moves. Every visited state must satisfy the original sign checks.

## shape4

|Policy|Limit|Reachable|Strong components|Smallest size|Endpoints|Common terms|
|---|---:|---:|---:|---:|---:|---|
|delete|1|301|717|7|6|BD+CD+CF+DE+DF|
|delete|0.05|20|51|11|3|AF+BD+BE+BF+CD+CF+DE+DF+EF|
|delete|0.01|4|8|13|1|AB+AD+AE+AF+BC+BD+BE+BF+CD+CF+DE+DF+EF|
|delete|0.001|1|1|15|1|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF|
|return|1|389|37|7|6|BD+CD+CF+DE+DF|
|return|0.05|20|4|11|3|AF+BD+BE+BF+CD+CF+DE+DF+EF|
|return|0.01|4|2|13|1|AB+AD+AE+AF+BC+BD+BE+BF+CD+CF+DE+DF+EF|
|return|0.001|1|1|15|1|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF|
|swap|1|657|36|5|4|BD+CD+DF|
|swap|0.05|20|11|11|3|AF+BD+BE+BF+CD+CF+DE+DF+EF|
|swap|0.01|4|6|13|1|AB+AD+AE+AF+BC+BD+BE+BF+CD+CF+DE+DF+EF|
|swap|0.001|1|1|15|1|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF|
|combined|1|659|9|5|4|BD+CD+DF|
|combined|0.05|20|2|11|3|AF+BD+BE+BF+CD+CF+DE+DF+EF|
|combined|0.01|4|2|13|1|AB+AD+AE+AF+BC+BD+BE+BF+CD+CF+DE+DF+EF|
|combined|0.001|1|1|15|1|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF|

### Minimum peaks for identical destinations

|Mask|Destination|Delete|Return|Swap|Combined|
|---:|---|---:|---:|---:|---:|
|15221|AB+AD+AF+BC+BD+BF+CD+CF+DE+DF|0.1175126|0.06326405|0.05101912|0.05101912|
|14932|AD+AF+BD+CD+CF+DE+DF|0.1334053|0.1334053|0.1334053|0.1334053|

Compared with delete, the combined policy reaches 358 additional destinations and strictly lowers 150 finite barriers.

Compared with return, the combined policy reaches 270 additional destinations and strictly lowers 165 finite barriers.

Compared with swap, the combined policy reaches 2 additional destinations and strictly lowers 68 finite barriers.

### First move

At the full set no absent term can enter. Every policy must start with a deletion, so the first admissible peak is shared. Check first_moves in thresholds.csv.
## alt23

|Policy|Limit|Reachable|Strong components|Smallest size|Endpoints|Common terms|
|---|---:|---:|---:|---:|---:|---|
|delete|1|2546|2562|3|1|AF+CD+DF|
|delete|0.05|5|287|13|2|AC+AD+AF+BD+BE+BF+CD+CE+CF+DE+DF+EF|
|delete|0.01|1|22|15|1|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF|
|delete|0.001|1|2|15|1|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF|
|return|1|2546|2|3|1|AF+CD+DF|
|return|0.05|5|47|13|2|AC+AD+AF+BD+BE+BF+CD+CE+CF+DE+DF+EF|
|return|0.01|1|22|15|1|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF|
|return|0.001|1|2|15|1|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF|
|swap|1|2562|15|3|1|AF+CD+DF|
|swap|0.05|6|30|13|3|AC+AD+AF+BE+BF+CD+CE+CF+DE+DF+EF|
|swap|0.01|1|20|15|1|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF|
|swap|0.001|1|2|15|1|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF|
|combined|1|2562|1|3|1|AF+CD+DF|
|combined|0.05|6|5|13|3|AC+AD+AF+BE+BF+CD+CE+CF+DE+DF+EF|
|combined|0.01|1|20|15|1|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF|
|combined|0.001|1|2|15|1|AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF|

### Minimum peaks for identical destinations

|Mask|Destination|Delete|Return|Swap|Combined|
|---:|---|---:|---:|---:|---:|
|32596|AD+AF+BD+BF+CD+CE+CF+DE+DF+EF|0.08708681|0.08708681|0.07613291|0.07613291|
|25342|AC+AD+AE+AF+BC+BD+BE+CD+DF+EF|0.2907485|0.2104603|0.1441058|0.1441058|
|10772|AD+AF+CD+CF+DF|0.2104603|0.2104603|0.1441058|0.1441058|
|8720|AF+CD+DF|0.248744|0.248744|0.248744|0.248744|

Compared with delete, the combined policy reaches 16 additional destinations and strictly lowers 1613 finite barriers.

Compared with return, the combined policy reaches 16 additional destinations and strictly lowers 1376 finite barriers.

Compared with swap, the combined policy reaches 0 additional destinations and strictly lowers 16 finite barriers.

### First move

At the full set no absent term can enter. Every policy must start with a deletion, so the first admissible peak is shared. Check first_moves in thresholds.csv.

## Limits

One is the sign-only bound. Strong components count mutually accessible states, including isolated vertices. The atomic exchange checks both endpoints. A blocked exchange lacks a two-step realization at that peak through either intersection or union. Longer alternatives are assessed by comparing optimal policies. No continuous exchange or physical reversibility is inferred. Counts refer to shortest paths at the stated bound.
