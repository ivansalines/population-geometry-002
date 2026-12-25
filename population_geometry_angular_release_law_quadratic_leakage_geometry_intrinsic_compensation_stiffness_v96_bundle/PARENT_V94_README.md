# Population Geometry v94 — Turning-Point Localization, Implicit Frontier Derivative & Release Geometry Audit

Ivan Salines — Population Geometry numerical audit genealogy.

## Purpose and parent observations

v93 resolved 4,298 sampled global numerical brackets, 146 formerly ambiguous sign samples, and 164 local mixture transitions (four measured banks, 41 radii per bank). It found sampled turning gain frontiers, but neither a continuous proof nor their exact peak locations. v94 replays the archived local mix release brackets and localizes observed changes in the sign of the analytic implicit derivative. A maximum is not imposed: minima and unresolved signs are also reported.

## Implicit release system

Use the same frozen static model and Euclidean disturbance ball as the parent. Let (G,H) denote the positive semidefinite Gram matrices, (u) the normalized target row, (r) a candidate leakage ratio, and (e) the perturbation radius as a fraction. Set (M=G-r^2H), (L=\lambda_{\max}(M)>0), (v) the simple top unit eigenvector and (P=I-vv^T). The smooth physical-space matrix is

```text
B = (I - M/L + vv^T)^(-1) - I
b0 = lambda_min(B)
s = exp(ell) > 0
mu = b0 - s < 0
g = Pu
w = (B - mu I)^(-1)g
beta = 1/||w||
c = beta w
p = Bc
a = beta v^T u
A = c^T Bc
D = ||p||² + a²
k = u^T c

F(x,e) = (A + e², D - e²) = 0, x = (r,ell)
eta_c = k - e
```

The two equations impose hard-boundary equality and local mixture saturation. The top mode is projected out of B; interior spectral clusters need not be individually differentiated. The method requires simple extrema, positive secular shift, positive room, and a nonsingular implicit Jacobian. Root solves are independently seeded from the v93 local-sheet rows. Analytic first and second directional derivatives use symmetric eigenspace reduced resolvents, inverse derivatives and the normalization of c.

```text
J = D_x F
x' = -J^(-1) (2e,-2e)^T
eta_c' = k_r r' + k_ell ell' - 1
x'' = -J^(-1) (D_x² A[x',x'] + 2, D_x² D[x',x'] - 2)^T
eta_c'' = D_x² k[x',x'] + k_r r'' + k_ell ell''
```

Derivative units are per fractional radius, not percentage points. The explicit -1 is not a fitted term. The decomposition and conditioning are retained. The source and adversaries are in the same fixed coordinates. The two antipodal endpoints are (p\pm\sqrt{e^2-\|p\|^2}v), using the top axis oriented by positive overlap with u. At release the gain-aligned endpoint saturates local stationarity; this is a frozen finite optimization statement, not an evolution in time.

## Audit scope

- Replay the 164 archived local mix brackets using direct two-coordinate Newton solves; record distance to the archived interval, residuals, Gram errors and conditioning.
- Detect adjacent opposite signs of the analytic derivative and bisect to radius width 2e-9 by default (or report a failure/unresolved status). The curvature sign is independently checked with several re-solved central 3-/5-point stencils, not fitted to the analytic curve. Fixed-coordinate directional differences and orthogonal gauge checks provide additional independent tests.
- Sample 11 local radius offsets around each turning root. Retain the source direction, top projector speed, endpoint amplitude and separation, all six signed slices and both physical 24-coordinate witnesses.
- Re-run the v93 global minimax numerical bracket at seven gain offsets (-.01, -.002, -.0005, 0, .0005, .002, .01) when admissible, separate from the local implicit root. Record global trial ledger, actual multipliers, hard-sheet candidate relation and geometric orientations.
- With --verify, perform independent physical re-evaluation at the localized roots on the frozen v58 fields: nominal and both local endpoints, plus independent global oracle witnesses at offsets +/- .002 when present. Refer to the verifier report for the actual count and errors.

## Server execution

From the directory containing the extracted parent outputs and this bundle:

```bash
B=population_geometry_turning_point_localization_implicit_frontier_derivative_release_geometry_v94_bundle
set -o pipefail
OPENBLAS_NUM_THREADS=1 PYTHON_BIN=python3.13 \
bash "$B/scripts/run_on_server.sh" \
  --parent-v84 population_geometry_v84 \
  --parent-v93 population_geometry_v93 \
  --parent population_geometry_v58 \
  --verify --out-dir population_geometry_v94 \
  2>&1 | tee population_geometry_v94.log
PYTHON_BIN=python3.13 bash "$B/scripts/make_sendback.sh" population_geometry_v94 population_geometry_v94.log
```

The output directory must be empty or absent. Parent v84 and v93 are authenticated against the included frozen manifests. The physical verifier needs the v58 parent path. The v93 solver and inherited scripts are included; no separate v91 or v92 output directories are required. Optional --turn-tol selects the fractional radius tolerance in [1e-12,1e-4]; --skip-global omits the independent global probe. The supplied synthetic test can be rerun into a fresh output directory with --self-test --verify (no external parent directories). Dependencies are listed in requirements.txt; Python 3.13 is the intended server interpreter.

Standalone Plotly export (data from CSV; embeds Plotly JS; no remote connection required):

```bash
python3.13 "$B/scripts/export_v94_turning_board.py" \
  --input population_geometry_v94 \
  --output population_geometry_v94_turning_measured.html
```

The board includes bank, turning-root and gain-offset selectors, frontier and derivative decomposition, turning zoom, stencils, global numerical brackets, orientation and signed channels. The CSV dictionary identifies the ledgers.

## Synthetic preflight (local only; not a measured population result)

The included synthetic bank gave a localized **minimum** at approximately e=0.09469053209 and eta=0.13024066652, with curvature +7.87220256. The default width was 1.19209e-9; all 4 archived intervals were replayed with zero distance from their brackets. Max root residual 4.68e-15, 6/6 turning curvature stencils agreed within 1e-3, 7/7 global numerical brackets resolved, two hard-boundary witnesses, and 8 independent physical checks. See preflight/synthetic/run_report.json and CSVs for the detailed numbers; these are synthetic observations, not the four measured-bank results.

## Interpretation and limitations

Classification: FINITE_STATIC_IMPLICIT_LOCAL_RELEASE_TURNING_DIAGNOSTIC.

Float64 calculations, not directed-rounded interval certificates. Local implicit stationarity is distinct from global minimax optimality. The independent minimax brackets are numerical, only at the tested offsets. A recovered root bracket localizes an observed adjacent derivative sign change; undetected roots between tested radii, tangencies without a sign change, or a loss of regularity are not excluded. Simple top/bottom extrema and local hard-sheet validity are required. The audit makes no dynamical or physical-law claim, no global continuous conclusion, and no presumption that every bank has exactly one maximum. The full measured run is intentionally left to the user's server.
