# Preflight
- Authenticated all 17 v84 real output files against pinned manifest db0ab4df0f545de8bb9bcbd5393083ed8509eefd84ca94a8b6dc957e47312116.
- Synthetic factorization, constrained recovery and random interior box-bound tests passed.
- 10 independent synthetic physical replays passed; maximum equation error 6.24249e-11, maximum absolute leakage discrepancy 9.68155e-8.
- Real Gram subset: 48 intact parent directions, 720 frozen subsets, 224 recovery candidates, 1008 perturbation bounds. Max bank-scaled norm replay 3.27738e-11. No new real physical solve.
- Board exported from real subset; JavaScript syntax checked with Node. No browser rendering test.
- Full real scan and direct physical samples pending user server run.
