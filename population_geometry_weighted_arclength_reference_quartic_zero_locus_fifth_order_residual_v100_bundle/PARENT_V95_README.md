# Population Geometry v95 — Antipodal Branch Handover, Release-Layer Localization & Orientation Transition Audit

Ivan Salines — Population Geometry numerical audit genealogy.

## Parent evidence and objective

v94 localized four maxima of the static hard-sheet release frontier (Q216 z10, Q216 z14, Q1269 z14 delta .006 and .009). At fixed radius, its sampled independent global oracle returned a witness near the gain-antialigned hard branch at and below +.0005 gain offset, and a witness near the gain-aligned branch at +.002 and +.01. This is not sufficient to conclude a discontinuous rotation or hysteresis: at the hard source two perturbations maximize the same fractional objective. v95 distinguishes the maximizing set, formal signed continuation, local source release, and numerically detectable global separation.

## Pole-free signed continuation

Use the same frozen matrices G, H and unit target u, fixed radius e, and the localized v94 gain eta0. For every gain eta = eta0 + offset define M = G - r^2 H. Diagonalize M and normalize its eigenvalues by its simple positive largest eigenvalue L, so the top eigenvalue m_top = 1. In that eigenbasis g = V^T u, t = tau/L = 1+s, and mu is the normalized source multiplier. In the regular trust-region/source KKT system,

```text
D_i = t m_i - mu (t-m_i)
w_i = (t-m_i) g_i / D_i
beta = 1 / ||w||
y_i = beta w_i
d_i = beta m_i g_i / D_i
c = V y,  witness = V d
```

This form does not divide by t-m_top at s=0; the top numerator is evaluated as s. Solve three coupled scalar equations for (r,s,mu), with gain k=eta+e:

```text
sum_i m_i (y_i+d_i)^2 = 0
||d||^2 = e^2
g dot y = k
```

The norm of y is built in. Positive denominators and positive s imply positive source dual shifted coefficients; the trust-region Hessian bound is then satisfied. At s=0 the regular root continues to the gain-aligned hard endpoint. For s<0 this is a formal algebraic branch, not an admissible trust-region maximum. All evaluations are float64; roots with nonregular spectral conditions, negative denominators or large residuals are flagged. The regular root is a local branch candidate and does not by itself prove global minimax. The signed deadband is 5e-10.

Independently solve the hard continuation at the same gain with v94 coordinates (r,ell): A+e^2=0, k-e-eta=0. Orient v by positive overlap with u. Then p=Bc, a=sqrt(e^2-||p||^2), d_+=p+a v and d_-=p-a v. For the hard source both maximize the same quadratic when L>0 and the top eigenvalue is simple, the room is positive, and the root is accurate. Their ratio equality and quadratic residuals are explicitly checked. They need not be maximizing for the distinct regular source. Record hard right derivative, room, mixture, top projections, 24 coordinates and six signed slices. Compare regular and hard ratios, and angles to each hard witness at the same offset.

At zero offset, also use c_b=(c+b v)/sqrt(1+b^2), retaining the two fixed witnesses. The normalized quadratic contrast is q_+(c_b)-q_-(c_b)=4 a (c_b dot v) in exact arithmetic. The bias experiment changes nominal gain; it is NOT an optimized fixed-gain branch or a dynamical disturbance.

## Resolution and independent checks

- Freeze the four authenticated v94 radii. Sample fractional gain offsets from -0.01 to +0.01, with 5e-5 spacing in the central -0.0005 to +0.002 region, additional very small offsets +/-1e-7, 1e-6, 1e-5 and explicit parent-style probes. Multiply offset by 100 for absolute percentage points.
- Refine opposite-sign brackets separately for regular signed excess and hard right derivative, preserving actual non-deadband endpoints. Default width target 2e-10, not guaranteed if deadbands exhaust resolution. No continuous root-completeness proof.
- Twelve independent v93 global sample offsets per measured bank, ratio tolerance 5e-7 and node budget 240 by default. Up to five adaptive refinements (with fallback quarter points) between adjacent competitive and disjointly beaten numerical samples. This is a precision-dependent detection bracket, NOT the exact release threshold. A competitive bracket does not establish equality. Separate classification and retention of all global ratio trials.
- Local gap scaling uses only positive-side, positive-excess, ratio differences above 1e-12; finite windows up to 0.0005, 0.001 and 0.002. No universal exponent asserted.
- Independent physical solve on frozen v58 fields when --verify: both hard endpoints at zero, positive-excess regular roots at +0.0001 and +0.002 when present, and global oracle candidates at -0.0005 and +0.002. All six signed slices. No formal negative root physically verified.
- Keep failed roots and probes explicit. Do not equate oracle winner selection in the hard tie with a physical flip.

## Server execution

From the directory containing the extracted parent outputs and this bundle:

```bash
B=population_geometry_antipodal_branch_handover_release_layer_localization_orientation_transition_v95_bundle
set -o pipefail
OPENBLAS_NUM_THREADS=1 PYTHON_BIN=python3.13 \
bash "$B/scripts/run_on_server.sh" \
  --parent-v84 population_geometry_v84 \
  --parent-v94 population_geometry_v94 \
  --parent population_geometry_v58 \
  --verify --out-dir population_geometry_v95 \
  2>&1 | tee population_geometry_v95.log
PYTHON_BIN=python3.13 bash "$B/scripts/make_sendback.sh" population_geometry_v95 population_geometry_v95.log
```

The output directory must be empty or absent. Parent v84 and v94 are authenticated by the included measured manifests; v58 only needed with --verify. All inherited executable scripts are included. Optional --ratio-tol (default 5e-7) and --nodes (default 240) control sampled global oracle; --skip-global omits it. --self-test --verify uses the small synthetic frozen parent and requires no external parents. Python 3.13 recommended, requirements.txt lists dependencies.

Standalone offline board:

```bash
python3.13 "$B/scripts/export_v95_handover_board.py" \
  --input population_geometry_v95 \
  --output population_geometry_v95_handover_measured.html
```

## Synthetic preflight (not measured population evidence)

36 local points, 108 vector rows including formal signed candidates, 7 bias rows, 3 release/detection brackets, 15/15 sampled global numerical brackets, 12 independent physical checks. No failed points. Max hard pair leakage split 6.91e-15, max scaled regular residual 9.20e-13, max bias split error 4.71e-17. Signed excess bracket width 2.7466e-10 fractional gain; hard right derivative width 4.5776e-11. The global separation detection bracket is [6.75e-5, 7.0e-5] fractional gain, much wider offset than the local branch release and tolerance dependent. Conditional local gap exponents approximately 1.989–1.996. Both hard witnesses coexist at zero, separated by 133.572 degrees; admissible regular witness approaches the aligned endpoint. See preflight/synthetic/run_report.json and CSVs. The measured four-bank run is intentionally left to the user's server.

Classification: FINITE_STATIC_SET_VALUED_HARD_SHEET_HANDOVER_DIAGNOSTIC. Static finite model; no directed rounding or continuous global certificate, no dynamical transition, and no implication of a unique selected hard witness. 
