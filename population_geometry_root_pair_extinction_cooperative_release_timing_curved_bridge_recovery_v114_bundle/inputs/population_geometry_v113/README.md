# Population Geometry v113 — Paired Support Release, Cooperative Bridge Geometry & Sector Connectivity Audit

## Run on the VM

Use Linux with Python 3.10+, GNU coreutils, zip and unzip. Python uses only its standard library. The offline board embeds the archived Plotly asset. From a clean working directory with the archive run

```bash
B=population_geometry_paired_support_release_cooperative_bridge_geometry_sector_connectivity_discrimination_v113_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Append --self-test to the wrapper command for synthetic controls. Do not rename the extracted folder. Existing output paths are protected. Return the *_v113_sendback.zip and population_geometry_v113.log. Read population_geometry_v113/SCIENTIFIC_REPORT.md and open population_geometry_v113_bridge.html. The verified wrapper includes scripts, dictionary, design, log and hashes in the return. Retain the original bundle for the inputs. The individual driver requires this hierarchy.

## Frozen experiment

The v112 combined graph starts at mask 32767 with all 15 pair products in lexicographic AB through EF order, least significant bit first. Single deletion, insertion and one-for-one exchange are reversible. The v110 stable bank fixes the initial sign and two simple interior roots of each of reference, half_slope and back. E is the worst absolute displacement of either root relative to the corresponding full model. The driver validates parent manifests, stable costs, full roots, all v112 combined barriers and the CD/DF split before interpreting each case. The archived shape4 bank has 659 states with both terms and 58 with neither. All 2562 alt23 states have both. The latter is a negative control for availability of an opposite sector.

## Discrete controls

pairs.csv evaluates each of 105 unordered term pairs independently. Add all admissible simultaneous deletions of those two terms and the reverse insertions, leaving everything else fixed. Each edge is counted once. A blocked edge has neither single-step intermediate in the bank. Cross counts baseline component joins. Compare all-pair connectivity, within-sector barrier reductions and endpoints. In the absence of mixed CD/DF states only the CD+DF pair can cross by pure double deletion. This necessity is combinatorial and does not guarantee a single such edge exists.

Six policies in states.csv and limits.csv share the baseline. Paired adds CD+DF alone. All_pairs adds all 105 policies together. Nearest adds every tied minimum-Hamming link from the full component into each other baseline component separately. This permits simultaneous changes beyond CD+DF. The extra count measures the minimum such changes per component. Nearest connectivity at bound 1 is guaranteed by construction. Paired_checked and nearest_checked retain only new links passing the numerical interval screen. Baseline edges remain discrete. Link entry uses a baseline approach followed by one jump. Global barriers allow repeated moves.

Minimax Dijkstra minimizes the largest visited vertex cost. All bounds refer to vertices, including in checked policies. The bound 1 applies only sign eligibility. Connected components at each inclusive threshold independently verify the reachable sets. paths.csv gives shortest routes at optimal peak to accessible historical triples 16520, 16513, 16516 and the least-barrier opposite state per policy. Break ties by ascending mask. A missing path is explained by states.csv. Empty opposite sectors cannot test a bridge.

## Straight coefficient continuation

For each nearest link, including every exact pair link, evaluate the exponential sum over terms i of product_i times exp(q_i p) times [(1-t) x_i + t y_i]. Here x_i and y_i are binary membership indicators. The 129 equally spaced release fractions include both endpoints. All three reconstructions use their own v110 coefficients and full roots. Recursively factor out the lowest exponential, isolate derivative roots and bisect sign changes on p in [0,1]. Reject incorrect initial sign, root count or near-zero boundary or critical values at relative tolerance 1e-12. Require endpoint agreement within 1e-8. Invalid samples suppress the sampled peak. Sampling alone cannot prove continuity.

For each adjacent pair of samples seek two shared disjoint root brackets. On the remaining three regions require the expected alternating signs. Inside each bracket require the proper strict derivative sign. Bound signed exponential terms by their minimum at the two p endpoints and sum with a relative 1e-11 guard. Subdivide uncertain regions down to width 1e-5. The same inequalities at both t endpoints extend by affinity to every intermediate t. Covered requires success for all intervals in all models. Failed indicates a rejected sample. Unresolved means no rejection but insufficient interval evidence. These are floating-point diagnostics without outward rounding. They neither certify a physical trajectory nor exclude a curved alternative. The sampled peak is not used as a continuous error bound.

## Reproduction checks

preview/synthetic contains artificial examples with exact release, one extra change and no opposite sector. A separate control checks loss of both roots halfway between two valid quadratics. Run node scripts/check_board.js preview/synthetic/population_geometry_v113_bridge.html for optional callback checks with mocked plotting. Rebuild csv_dictionary.json with python3 scripts/schema113.py using the supplied preview headers. SHA-256 manifests cover the source and VM outputs separately.
