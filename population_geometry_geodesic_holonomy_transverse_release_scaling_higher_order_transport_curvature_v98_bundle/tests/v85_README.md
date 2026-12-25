# Population Geometry v85 — Cooperative Source Ablation & Compensation Network Robustness Audit

## Scientific purpose

The v84 joint bank combines six radial source directions at each of four disjoint axial centers (2, 4, 6, 8). Its global complement can be very small even when the four individual responses are large. This audit asks which source blocks sustain the cancellation, whether surviving blocks can recover it, and how sensitive the intact solution is to source amplitude errors. It uses actual v84 archived cross-position Grams, not a reconstruction from four separate source norms.

## Run

From the directory containing the authenticated `population_geometry_v84` and, for direct checks, `population_geometry_v58`:

```bash
B=population_geometry_cooperative_source_ablation_compensation_network_robustness_v85_bundle
unzip -q "$B.zip"
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" \
  --parent-v84 population_geometry_v84 --parent population_geometry_v58 \
  --verify --out-dir population_geometry_v85 2>&1 | tee population_geometry_v85.log
bash "$B/scripts/make_sendback.sh" population_geometry_v85 population_geometry_v85.log
```

Without `--verify`, only archived Grams are used. `--subset` selects the local preflight-style subset (channel 0, reference grid, observer 14, delta 0.036 and 0.006 for real data); do not combine this option with real `--verify`, whose sample includes observer 10. `--all-regions-recovery` extends recovery to all three optimization regions, not just whole-domain parents. Output directories must be new or empty. The standalone board is optional:

```bash
python3.13 "$B/scripts/export_v85_network_board.py" --data-dir population_geometry_v85 --out population_geometry_v85_network.html
```

The board presents whole-optimized parent directions, with the measurement region selectable. Network and perturbation plots refer to the intact parent, not the selected ablated subset. The source subset selector changes the coefficient comparison. It is an offline Plotly view of CSV outputs, not a live nonlinear solver.

## Model, metric, and fixed experimental scope

The physical model, trace, multiplier, regular-pole subtraction, fold-orthogonal projection, opposed-sheet response, radial basis and source normalization are inherited from v84. The source bank has four disjoint compact bumps of half-width 0.5 and six radial modes at each center. Its Euclidean coefficient norm equals the weighted physical forcing norm to v84's checked orthonormality tolerance. The output norm uses the full radial space (400 modes in the real model), with axial integration in the tail and whole domain. The common tail is z > 8.5; observation planes are z = 10 and 14. The archived Gram matrices have full cross-position blocks. Their QR factors are not archived, so v85 reconstructs factors via symmetric eigendecomposition, clipping tiny negative eigenvalues and rejecting relative negative eigenvalues below -1e-10. Replay of archived norms and Gram reconstruction are recorded. Small ratios are sensitive to cancellation; numerical agreement does not establish exact nullity.

Let a be the signed slice target row and F_R,T_R factors satisfying F_R^T F_R=G_C,R and T_R^T T_R=G_T,R for measurement region R. Norms are ||F_R c||, ||T_R c|| and leakage L_R(c)=||F_R c||/||T_R c||. The slice efficiency is |a^T c|/||a|| for an arbitrary (possibly subunit) input; on unit inputs it equals the v84 efficiency. Default parent rows cover the two minimum efficiencies 0.1 and 0.5, all three optimized regions, both axial grids and all six target modes.

### Frozen ablation and recovery

For each of 15 nonempty subsets of the four source centers, freeze the parent coefficients and zero the deleted blocks, without renormalizing. Record input norm, absolute slice gain and the normalized efficiency that would result from rescaling the surviving direction. For recovery, restrict the same Gram factors and row a to the retained columns. Use the v83 fractional quadratic trust-region optimizer with unit forcing norm and the original absolute joint-bank gain floor e ||a||. A subset is infeasible if its maximum slice capacity ||a_subset||/||a|| falls below e. Retain the best feasible candidate among the optimizer, restricted adjoint and renormalized masked parent. The full-bank parent is the reference, not reoptimized. Feasibility and numerical status are archived. Recovery is a redesigned static forcing, not autonomous evolution of the field.

### Signed network

For a fixed parent c, define v_b = F_R[:,b] c_b (or T_R[:,b] c_b). Every pair contributes 2 v_b^T v_d to the quadratic norm. The edge sign denotes reinforcement/cancellation of the measured squared norm, not direction of physical information flow. Normalization uses the sum of all four diagonal squared norms of the same region and component. Pair cosine uses the two individual norms. Node importance from frozen deletion is not equivalent to importance after recovery.

### Robustness inequalities

For independent block amplitude errors |epsilon_b| <= e, let U and V have columns F_R[:,b]c_b and T_R[:,b]c_b. The perturbed response is U(1+epsilon), V(1+epsilon), without renormalization. The maximum numerator norm over the box is attained at a vertex by convexity. A lower bound for the denominator is max(0, ||V1|| - e sum_b |q^T V_b|), q=V1/||V1||. Their ratio bounds the worst leakage throughout the box when the denominator bound is positive. The maximum of the 16 vertex *ratios* is a sampled lower estimate of the worst ratio; the maximizing ratio need not occur at a vertex. The target slice lower efficiency uses the same triangle bound for the signed row a. For arbitrary coefficient perturbations ||dc|| <= e||c||, the operator-norm bound is (||Fc||+e||c||||F||_2)/(||Tc||-e||c||||T||_2), when the denominator is positive.

For an allowed leakage L, sufficient radii follow by solving the corresponding triangle inequalities: r_box = (L||Tc||-||Fc||)/(sum_b ||U_b||+L sum_b |q^T V_b|), and r_ball=(L||Tc||-||Fc||)/(||c|| (||F||_2+L||T||_2)). Negative margins are reported as zero radius and `nominal_meets_limit=false`; a zero radius is not a guarantee when the nominal state already violates the limit. These bounds protect the *ratio*, not the original minimum slice gain, for which a separate bound is reported. The arithmetic is float64, not validated interval arithmetic. The block box and coefficient ball are different perturbation models; their numerical radii are not directly interchangeable.

## Verification

The synthetic self-test tests Gram factorization, feasible restricted recovery, exact two-block cancellation, and random interior perturbations against the box upper bound. The local synthetic direct replay resolves ten combinations independently: nominal, four frozen single-node deletions, four recovered three-node combinations when feasible, and one worst sampled 1% block-error vertex. Real `--verify` repeats this for five selected channel-0 configurations: the four Q/group combinations at delta 0.036 and z=10 and Q1269 base at delta 0.006 and z=14, reference grid only (up to 50 direct solves). It reconstructs the physical states using the authenticated v58 parent and v71 frozen folds, not the Gram factors. It compares all three regional leakage ratios and target norms for deletion/recovery and the global leakage for the perturbation vertex. These checks are sampled, not a proof of all optimized directions.

## Outputs

- `replay.csv`: reconstructed versus archived regional norms for the intact parent.
- `factor_checks.csv`: eigenvalue and matrix reconstruction diagnostics.
- `ablation.csv`: every retained subset, frozen coefficients and metrics.
- `recovery.csv`: every proper subset for whole-optimized directions by default, capacity, feasibility, new coefficients and regional metrics.
- `network.csv`: six signed pair contributions per region and component.
- `robustness.csv`: seven error amplitudes, corner sampling, box upper bounds and arbitrary coefficient ball bounds.
- `radii.csv`: sufficient error radii for 1%, 5%, 10% leakage limits.
- `independent_checks.csv`: optional direct physical replay; target norms and predicted versus measured ratios.
- `csv_dictionary.json`, `run_report.json`, `SCIENTIFIC_REPORT.md`, `output_sha256.txt`: schema, execution scope, numerical results and exact output authentication.

## Local preflight and limitations

`preflight/synthetic` contains actual synthetic-bank results and ten independent physical solves. `preflight/real_subset` contains actual authenticated v84 Gram analysis for eight configuration-target combinations and two gain floors; it has no new real physical solve. The full scan and real direct verification remain server tasks. Static, restricted bank, one observable only; fixed radial resolution. No causal feedback, temporal memory, nonlinear invariance, automatic recovery, or exact global optimality is established. The parent v84 optimizer has both resolved and loose-bound cases; recovery likewise retains diagnostic statuses. Board JavaScript syntax checked; no browser rendering test.
