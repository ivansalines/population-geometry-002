# Population Geometry v112 — Reversible Reconfiguration, Exchange-Assisted Barrier Bypass & Support Connectivity Audit

## Run from a fresh Linux directory

Keep the extracted directory name. Use Python 3.10+ and standard GNU utilities with zip and unzip. No network or Python packages required. From the directory containing the extracted bundle run

```bash
B=population_geometry_reversible_reconfiguration_exchange_assisted_barrier_bypass_support_connectivity_v112_bundle
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Append --self-test for synthetic data only. The wrapper refuses to replace results. Return the resulting *_sendback.zip and population_geometry_v112.log. Read population_geometry_v112/SCIENTIFIC_REPORT.md and open population_geometry_v112_exchange.html offline. The sendback includes code and design. Keep the original bundle for the verified inputs and Plotly asset. The standalone driver requires its sibling files and bundle hierarchy.

## Question and frozen population

Can reversible edits reduce the maximum error needed to reach the *same* retained subset? The supplied VM tables fix the experiment at the v110/v111 calibration. Each of the 15 pair terms AB, AC, ... EF in alphabetical order occupies one bit from 0 to 14. Full mask 32767 starts at cost zero. Keep every v110 stable mask including those inaccessible in v111. The driver checks hashes, keys, membership and costs against the parent archives. The two cases are shape4 (PCHIP k=4, 717 masks) and alt23 (direct k=23, 2562 masks). The gain offset is 1/512000. The diagnostic exponent p ranges from 0 to 1 and weights pair products by inverse absolute slope raised to 2p.

Eligibility inherits the full initial sign and two simple interior roots in each of the three v110 reconstructions, with ambiguity flags clear. E is the largest absolute shift in p over the two ordered roots and three reconstructions, each compared to its own full set. No roots are refitted here. Comparisons use the archived floating point values exactly. Tiny improvements therefore require a separate precision check before interpretation.

## Graph experiment

All policies allow removing one term. Return also permits inserting one missing term. Swap adds an atomic exchange of one present and one absent term to deletion. Combined allows all three moves. Every visited state must be eligible. The first move is necessarily a deletion for all policies.

For each destination use minimax Dijkstra with candidate max(current peak, arrival E). Compare identical masks in barriers.csv. Newly accessible masks have no finite prior peak. A strictly smaller combined peak than return shows an exchange benefit after allowing arbitrary single edits. A smaller peak than swap shows a benefit from single insertions with exchanges available. Compare the minimum endpoint error and minimum peak separately in frontier.csv since their destinations can differ.

At inclusive bounds 1 (sign eligibility alone), 0.05, 0.01 and 0.001, breadth-first search checks reachability. Components are strongly connected. With irreversible deletion, mutual paths must remain at a fixed size. Return and combined are undirected. Inspect thresholds.csv and components.csv, then endpoints.csv for every smallest reachable support. The core is their intersection and need not be eligible. escape.csv tests whether each individual term can be omitted at any size.

For anchors in design112.json, size optima, bound winners and DE escape witnesses, routes.csv and witness.csv give shortest paths at the optimum peak when accessible. Ties follow ascending neighbor masks. A strict sublevel search must miss the destination. Counts refer to shortest paths only. For each exchange S to T, test S intersection T and S union T as possible reversible intermediate states at the same peak. A locally blocked exchange can still have a longer alternative. Atomic moves do not certify continuous or physical reversibility.

## Controls and files

The deletion baseline must recover v111 peaks, reachability, smallest sizes, endpoint counts, path counts and cores. Four synthetic graphs compare the solver with independent all-pairs minimax closure. preview/synthetic contains only the five-label demonstration. Optional Node check with mocked chart calls runs via node scripts/check_board.js preview/synthetic/population_geometry_v112_exchange.html. It checks callbacks and data, without rendering a browser. scripts/schema112.py rebuilds csv_dictionary.json from the preview headers. run_report.json records provenance and row counts. SOURCE_SHA256.txt covers the distributed files except itself. The wrapper generates output_sha256.txt for the return folder.
