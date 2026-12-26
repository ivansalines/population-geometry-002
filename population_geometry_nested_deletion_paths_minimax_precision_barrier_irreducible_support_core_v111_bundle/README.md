# Population Geometry v111 — Nested Deletion Paths, Minimax Precision Barrier & Irreducible Support Core Audit

Ivan Salines · Population Geometry

The v110 VM distinguished subsets that preserve both sign changes in isolation from those obtainable by single deletions. Its precision bound applied only to the destination. This audit asks what precision must be sacrificed on the way and which terms remain unavoidable at each bound.

## Run on the VM

Use a fresh Linux directory, Python 3.10 or later, Bash, sha256sum, zip and unzip. No third-party Python packages, network access or fresh endpoint solves are needed. Keep the directory name.

    B=population_geometry_nested_deletion_paths_minimax_precision_barrier_irreducible_support_core_v111_bundle
    unzip "$B.zip"
    PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"

Return population_geometry_v111.log and the ZIP ending in _v111_sendback.zip. The launcher checks source files and refuses existing output. Keep this archive for reproduction. The sendback includes the scripts, metadata, report and board. Use the VM run without flags for the research results.

## Preview and tests

preview/synthetic/population_geometry_v111_paths.html shows a five-label software example. Its numbers are artificial. The optional --self-test flag produces only a synthetic run with separate output names. The solver checks toy graphs by enumerating every order, including ties and inaccessible subsets. To exercise dashboard callbacks with Node after a real run use

    node "$B/scripts/check_board.js" population_geometry_v111/population_geometry_v111_paths.html

The Node test uses a Plotly stub. The board contains Plotly for offline viewing. The default bound is 0.01. Click a frontier size to inspect the minimax path. The destination menu includes every structurally reachable endpoint at that size, even if it exceeds the bound. The common terms and corridor always refer to the selected precision bound. The ledger displays which reconstruction and which root produce the local maximum. Tied limiting checks use a deterministic choice.

## Frozen inputs and checks

inputs/population_geometry_v110 preserves the complete server sendback with its scripts, tables, design and hashes. The VM verifies the parent manifest, all 196,602 mask-model rows, the stored eligibility intersection, root errors and the original v110 reachable sets and minimum sizes. The v110 stable table is the graph. Every vertex retains two interior crossings and the complete curve's starting sign in all three checks, excluding numerical ambiguity flags. Cases are shape4 (PCHIP, k=4) and alt23 (direct, k=23), both at fixed gain displacement 1/512000. Checks are reference, half_slope and back. The two ordered exponent roots of each subset are compared with those of the corresponding complete model. The scalar cost E is the largest absolute displacement across the two roots and three checks. Stored v110 costs control comparisons, with an absolute 1e-12 consistency check on reconstruction.

Each vertex represents retained coordinates of a fixed signed exponential sum. The target order is AB, AC, AD, AE, AF, BC, BD, BE, BF, CD, CE, CF, DE, DF, EF. Bit zero denotes AB. A directed edge deletes one term, keeping a stable subset. Terms cannot be added back. No coefficient or underlying crossing is refitted.

## Three different minima

For tolerance t, compare the smallest sizes among stable endpoints satisfying E ≤ t, reachable endpoints satisfying E ≤ t and endpoints with a path satisfying E ≤ t at every step. The inclusive bounds are 0.05, 0.01 and 0.001 in p units. The additional value 1 admits every structurally stable vertex since both roots lie inside [0,1].

Initialize B(full) = 0. For every other stable S in descending mask order use

    B(S) = max(E(S), min B(T) over reachable immediate supersets T of S).

With no reachable parent, S is unreachable. Every path to S enters through one of these parents. Extending the best parent path gives the minimum possible peak. Ties use lower parent mask. For a fixed size, the best barrier endpoint minimizes peak, then final error, then mask. A separate endpoint minimizes final error then mask. The two endpoints can differ. The excess B(S) − E(S) measures recovery after an unavoidable higher cost on the way to this exact set. The size-level gap compares the two optimized values at equal size.

## Core and path counts

At each threshold an independent forward pass counts all deletion orders in the induced graph of admissible states, using exact Python integers. Its reachable set must match the minimax sublevel set. A backward pass counts suffixes leading to the minimum size. Products of prefix and suffix counts sum to the same order total at every layer. The full set by itself constitutes one empty order if no deletion is allowed.

The core is the intersection of all minimum-size admissible endpoints for one case and bound. Since paths only delete, these terms remain at every step on every path reaching that size. The intersection need not itself be stable. A term outside it can survive some paths. endpoint_hits and path_hits separate distinct endpoints from the number of orders ending there. escape_peak is the lowest barrier to omit a term at any size. A core term can therefore be removable on a path that stops early. A terminal vertex has no stable child. An endpoint can be terminal under one tolerance yet have children at a looser bound. No universal or dynamical irreversibility follows.

## Output map

- criteria.csv compares the three minima, shared terms and exact order counts at each tolerance. endpoints.csv lists the deepest admissible sets.
- nodes.csv contains all stable subsets, individual precision barriers, predecessors, limiting checks and structural terminal flags. frontier.csv gives the two reachable optima and unrestricted best cost by size.
- witness.csv records one verified optimal deletion sequence for each selected endpoint and size optimum. For every other reachable destination follow predecessor links in nodes.csv or select the destination on the board.
- core.csv and corridor.csv separate unavoidable terms and states from optional ones.
- SCIENTIFIC_REPORT.md summarizes the VM measurements. run_report.json stores runtime, hashes and counts. csv_dictionary.json specifies keys, signs, units and missing values. scripts/schema111.py regenerates it from preview headers. scripts/report111.py creates the report and HTML from the solver output.
