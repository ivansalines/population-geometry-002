# Population Geometry v92 — Dual-Multiplier Boundary, Hard-Sheet Optimality & Global Gain Frontier Audit

Ivan Salines — Population Geometry series

## Measured v91 starting point

The authenticated v91 run resolved all 244 positive-radius sectors, 2,684 independent hard-sheet continuation cells, 5,368 intermediate modes, 1,464 off-sheet cusp probes and 18 physical checks. The median relative error of predicted stiffness at the smallest positive offset was 0.000258895; the median absolute difference between the spectral and archived v90 candidate capacity was 4.175e-7. The hard-sheet law is a local constrained construction; it does not yet exclude a more economical posture outside that sheet.

v92 tests the full feasible source sphere, not just the hard sheet.

## Exact reduction in real arithmetic

For unit source c, perturbation ball ||d||<=e, signed gain floor u^T c-e>=eta, define M(r)=G-r²H and

    Q(r) = min_{||c||=1, u^T c>=eta+e} max_{||d||<=e} (c+d)^T M(r) (c+d).

Let m_i be the eigenvalues of M, g the gain vector in its orthonormal eigenbasis, and lambda=max(0,max m_i). The quadratic trust-region maximum has the exact dual infimum over tau>=lambda:

    max_d q_r(c,d) = inf_tau [tau e² + sum_i B_i(tau) y_i²],
    B_i(tau) = tau m_i/(tau-m_i) = m_i + m_i²/(tau-m_i),
    y = V^T c.

At the positive singular boundary tau=lambda, a finite dual value requires y_i=0 in the top eigenspace; use the remaining coordinates with the pseudoinverse expression. At lambda=0 the zero eigenspace needs no exclusion since its linear coupling is zero. Two infima commute, so

    Q(r) = inf_{tau>=lambda} [tau e² + min_{||y||=1, g^T y>=eta+e} sum_i B_i(tau) y_i²].

No restriction to the v91 sheet remains. The inner problem is solved via a source secular multiplier below the minimum diagonal coefficient, with a bottom-degenerate or gain-slack path when applicable. Independent lower bounds come from the source quadratic Lagrange dual: for diagonal values D_i and any mu<=min D_i and beta>=0 with finite inverse,

    min_y sum D_i y_i² >= mu + 2 beta k - beta² sum_i g_i²/(D_i-mu),
    k=eta+e.

A feasible unit vector provides an upper bound. The code uses a stable expression of this lower estimate near large secular multipliers and small numerical cushions. Source and adversarial multipliers are distinct.

## Full scalar interval lower bound

For tau>lambda each B_i is decreasing and convex:

    B_i'(tau) = -m_i²/(tau-m_i)^2
    B_i''(tau) = 2m_i²/(tau-m_i)^3 >= 0.

On every interval [a,b] a tangent at b gives a componentwise lower bound. After minimizing the resulting affine-in-tau tangent over source vectors, the infimum of this concave function over [a,b] is attained at one of its endpoints. Evaluate the diagonal source-dual lower bound at both endpoints. Also apply the monotone endpoint lower and the left tangent when it is separated from the pole. Take the strongest of these valid analytical lower inequalities.

The infinite tail is covered by B_i(tau)>=m_i:

    Q_tau >= tau e² + min_i m_i.

The algorithm constructs a finite cap from a known feasible upper and this inequality, covers the entire interval from lambda to that cap, and splits the interval with the lowest bound. It can stop when the global sign or requested tolerance is resolved, or at a finite node budget. No interval is dropped without retaining its lower bound. All trace bounds are normalized by the trial spectral norm. This is a global *numerical* bracket, not interval-certified arithmetic: eigendecomposition, scalar roots and bounds are evaluated in float64.

## Ratio sign and denominator positivity

For every feasible c and d the signed gain gives u^T(c+d)>=eta. Decompose u in a numerically resolved positive eigenspace of H and its complement. By Cauchy-Schwarz, when the numerator is positive,

    ||T(c+d)|| >= [eta-(1+e)||u_complement||] / sqrt(sum_i u_i²/h_i),

with positive h_i in the resolved subspace. This explicit uniform denominator bound is required before using a quadratic sign test as a ratio bound. If unresolved, report this status, not a global ratio claim.

A positive global lower for Q(r) proves ratio r is insufficient in the real-arithmetic model; a negative feasible dual upper supplies a feasible source. In the numerical implementation use signed tolerances and independently evaluate a full-ball oracle for candidate sources. The resulting global interval is [numeric lower, feasible upper]; if its gap is <=2.1 ratio_tol*max(1,initial upper), label resolved_numeric_bracket. The default ratio_tol=2e-6; this is a tolerance, NOT proof-grade error control. Ambiguous signs, node limits and denominator failures stay unresolved. The local oracle witness supplies the final independent upper bracket and source coefficients. Compare a parent improvement both by upper estimates and by disjoint lower/upper brackets; never equate the former with a proven improvement.

## Boundary mixture / separation

At tau=lambda>0, the non-top source minimum has stationarity (S-mu I)c=beta u_perp. In the simple top hard case the common p leaves radius room a²=e²-||p||², and a convex mixture of the two adversarial branches requires

    zeta = beta (v_top^T u)/(lambda a),
    |zeta| <= 1.

The right derivative of the minimized dual at a regular boundary is

    dQ_tau/dtau|+ = a² - (beta |v_top^T u|/lambda)^2.

A negative derivative indicates local release from the boundary under the stated simple/regular assumptions. A nonnegative derivative alone does not establish a global minimum for tau.

Distinguish three independent readouts:

1. Retained feasible source's actual adversarial multiplier, computed from its trust-region norm equation at its oracle witness ratio. "boundary_near" and "interior" are numerical labels, not exact global branch identity.
2. Independent v91-style hard-sheet source at the same requested gain if constructible from its free spectral state. Report whether its oracle upper is competitive with the global lower, or its oracle lower is disjointly beaten by the feasible upper.
3. At common probe ratio r_probe=global_upper+ratio_tol, evaluate the full singular-boundary inner problem. If the gain is inadmissible or its quadratic lower is positive, the boundary is excluded at THAT ratio. If the upper is strictly negative and radius room nonnegative, the boundary supplies a feasible source at that ratio. Otherwise report unresolved. This fixed-ratio comparison does not certify the absence of all moving-sheet optima at all smaller ratios.

For the extended frontier refine observed switches between these common-ratio boundary classifications. An unresolved midpoint stops refinement instead of being assigned a class. A slightly interior retained source alone is not evidence that the hard sheet has failed.

## Run on server

Extract alongside the exact full real v84, v91 and v58 output directories. Every byte listed in the parent manifests is authenticated. Zero-radius cells are excluded from this positive-radius dual-boundary audit.

    B=population_geometry_dual_multiplier_boundary_hard_sheet_optimality_global_gain_frontier_v92_bundle
    unzip "${B}.zip"
    set -o pipefail
    OPENBLAS_NUM_THREADS=1 PYTHON_BIN=python3.13 bash "$B/scripts/run_on_server.sh" --parent-v84 population_geometry_v84 --parent-v91 population_geometry_v91 --parent population_geometry_v58 --verify --out-dir population_geometry_v92 2>&1 | tee population_geometry_v92.log

Default scope: 4 banks ×61 positive radii, all 2,684 v91 parent continuation cells (including free and negative offsets); 7 representative inherited radii per bank (0.03%, 0.4%, 1%, 3%, 4%, 6%, 10%) with 18 gain floors from 5% to 90%, except exact or nearly saturated floor+radius=1. Up to 504 extra base cells, plus four bisections for each sampled boundary-class switch. Parent and extended cells are tagged separately. --profile paired selects two matched banks. --radii restricts inherited radii; --frontier-radii sets where extended gain scans run; --floors customizes gain axis. --nodes sets scalar interval refinement budget per trial, --ratio-tol changes numerical bracket target, --refine controls transition iterations. The heavy measured run remains on the server.

Physical verification at 4% checks nominal and actual ball-oracle witness, with six signed slices independently reconstructed from frozen physical fields, for parent offsets 0/.02 and extended floors .5/.8 when present in the two matched Q banks. Physical checks sample the sources, not all mathematical bounds.

Export measured offline board:

    python3.13 "$B/scripts/export_v92_frontier_board.py" --input population_geometry_v92 --output population_geometry_v92_frontier_measured.html

Return clean sendback:

    PYTHON_BIN=python3.13 bash "$B/scripts/make_sendback.sh" population_geometry_v92 population_geometry_v92.log

Run synthetic regression in a fresh directory:

    OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --self-test --verify --out-dir /tmp/population_geometry_v92_test

See V92_CSV_DICTIONARY.json for column meanings. ROOT manifest SOURCE_SHA256.txt authenticates scripts, reports and synthetic fixtures. Exact measured parent manifest is PARENT_V91_OUTPUT_SHA256.txt. All source genealogy retained. This audit is static and numerical, not a claim of nonlinear dynamics, universal optimality, or formally rounded global certificates.
