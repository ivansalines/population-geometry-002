# Population Geometry v114 — Root-Pair Extinction, Cooperative Release Timing & Curved Bridge Recovery Audit

VM measurements · PCHIP shape4

## Straight replay and timing recovery

Of 22 originally failed links, 0 pass straight refinement, 19 pass with one changed clock, 3 require two within this search and 0 have no covered schedule.

Of 3 originally unresolved links, 2 pass straight refinement, 0 pass with one changed clock, 0 require two within this search and 1 have no covered schedule.

Of 1 originally covered links, 1 pass straight refinement, 0 pass with one changed clock, 0 require two within this search and 0 have no covered schedule.

Observed straight count transitions by model-event · {'fold_candidate': 132}

|Link|Prior|Straight|Passing singles|Passing pairs|Selected clock|Sampled peak|Sampled minimum gap|
|---|---|---|---:|---:|---|---:|---:|
|14977 → 16513|failed|failed|0|2|CF-1 DE+1|0.44505796|0.16723952|
|29381 → 16513|failed|failed|9|6|BD+0.25|0.34221914|0.13724493|
|29385 → 16513|failed|failed|6|5|BD+0.25|0.34298613|0.13258411|
|14979 → 16515|failed|failed|0|2|CF-1 DE+1|0.453825|0.15079092|
|29383 → 16515|failed|failed|3|5|DE+0.5|0.3972686|0.22047579|
|29387 → 16515|failed|failed|2|5|DE+0.5|0.3972686|0.23649398|
|14980 → 16516|failed|failed|3|4|DE+0.25|0.44581429|0.064186801|
|29388 → 16516|covered|covered|10|5|linear|0.34088514|0.098466591|
|14982 → 16518|failed|failed|2|2|DE+0.5|0.45519928|0.13677134|
|29383 → 16518|failed|failed|6|7|DE+0.25|0.3482727|0.16604018|
|29390 → 16518|failed|failed|5|6|DE+0.25|0.34651193|0.16302356|
|29385 → 16520|unresolved|covered|5|3|linear|0.34298613|0.13468529|
|29388 → 16520|unresolved|covered|6|3|linear|0.34088514|0.13750537|
|16001 → 17537|failed|failed|0|2|CF-1 DE+1|0.45283782|0.15179177|
|30405 → 17537|failed|failed|4|5|DE+0.25|0.36195954|0.057500029|
|30409 → 17537|failed|failed|2|5|DE+0.5|0.36195954|0.24903608|
|16004 → 17540|failed|failed|2|2|DE+0.5|0.45414692|0.13792485|
|30405 → 17540|failed|failed|6|8|DE+0.25|0.34719216|0.20274309|
|30412 → 17540|failed|failed|5|7|DE+0.25|0.34550609|0.20111885|
|16006 → 17542|failed|failed|1|3|DE+0.75|0.46478154|0.11772493|
|30407 → 17542|failed|failed|3|7|DE+0.5|0.40998486|0.20985944|
|30414 → 17542|failed|failed|3|5|DE+0.5|0.40998486|0.21325519|
|31581 → 20765|unresolved|unresolved|0|0|none|-1|-1|
|16227 → 21875|failed|failed|13|11|AF+0.25|0.36049164|0.080625363|
|16230 → 21878|failed|failed|14|11|AF+0.25|0.35769884|0.11862186|
|16234 → 21882|failed|failed|13|9|AF+0.25|0.35708955|0.064645847|

## Limits

Positive coefficients in a timing schedule advance progress. Negative ones delay it. Coverage applies only to the new bridge, using floating-point sufficient inequalities. Peak and gap are sample statistics. A missing winner leaves other paths open. Fold labels are numerical candidates. See README for the tests.
