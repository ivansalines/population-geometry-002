# Population Geometry v64 — Quartic Transparent Boundary & Homogeneous Response Partition Audit

## Scientific purpose and status

V63 measured Q216 cubic-transparent-boundary residuals consistent with a fifth-order law over four resolved domains and an approximately 3:1 ratio between independently imposed tangent and field corrections. V64 tests, without imposing, a 4:1 partition for a fourth-degree correction and a sixth-order spectral remainder. It also introduces a fixed-exterior-map linear response and a discrete adjoint decomposition to separate the mechanism of the ratio from a numerical coincidence. This is a finite-domain diagnostic, not a certificate of exact translation invariance, a global dynamical spectrum, or a proof of an all-order partition law.

## Genealogy and inputs

Requires the full v58 output (including NPZ arrays) and authenticated v59–v63 numerical output directories, or their sendback ZIPs. The exact manifest digests are embedded in the code and the manifest contents are checked before calculation. V58 is the field seed; v63 supplies independent cubic replay values. The inherited Python sources v53–v63 and original solver are retained, but no parent arrays are duplicated. The expected v63 manifest SHA-256 is `565b85c18dda26b9c1a0ed8b87399b25e9bd8be03efbcbca03778c60e4594184`. See `requirements.txt` for package versions; platform must expose extended `numpy.longdouble` precision. The actual environment is recorded in run_report.json.

## Method

Weighted radial trace x = w rho at the last interior cell. The radial vacuum operator determines the orthonormal eigenbasis V and decaying discrete transfer factors t_j. H denotes the positive exterior recurrence operator with zero perturbation at the fixed trace and matched far closure; P_m=V diag(t_j^m) V^T. With the inherited dimensionless nonlinearity N(u)=u²/w-u³/(2w²), the order-by-order exterior solution is u1=P_m x, H u2=h² u1²/w, H u3=h²(2u1u2/w-u1³/(2w²)), H u4=h²[(2u1u3+u2²)/w-3u1²u2/(2w²)]. The new quartic map is the first-cell trace of u4. The first row of H^-1 equals the transfer powers in the matched modal representation. B and C retain the inherited quadratic and cubic maps.

The full derivative of the quartic map is obtained by adjoint elimination, not finite differences. Let D2=H^-1 h² diag(2u1/w) P (P denotes the sequence of transfer matrices). For D=diag(2u3/w-3u1u2/w²), E=diag(2u2/w-1.5u1²/w²), A=diag(2u1/w), the derivative is h² sum_m [P_m^T D_m P_m + P_m^T E_m D2_m + D2_m^T E_m P_m + D2_m^T A_m D2_m]. An independent analytic directional recurrence and a finite-difference test check this derivative. No radial mode is deliberately omitted in the quartic map. Finite shell cut (default 1e-9) is checked with a 100 times stricter cut for the value and a scaled directional finite difference. The explicit nonlinear exterior and its differentiated recurrence are independently solved at three scales and two lengths (second length for scale 1). The field and tangent direction are scaled together, so fifth-order remainder is the target for both measurements. Small errors may hit floating-point cancellation; no claim of fifth-order scaling is made from such points alone.

Five branches: `cubic_actual` reconstructs the cubic equilibrium and checks the v63 reference where available; `tangent_only` adds only the quartic derivative at the unchanged cubic equilibrium; `field_only` re-equilibrates with the quartic map but suppresses its derivative in the odd operator; `quartic_actual` includes both and rematches the exterior multiplier; `quartic_charge` includes the explicit exterior norm in the iterative charge constraint, with at least 60 axial units of shell. Counterfactual branches intentionally do not correspond to a single self-consistent field/tangent system. The odd static Ritz problem is always measured in the internal weighted metric, not a global kinetic metric. Cross-Green resolves changes in linear, quadratic, cubic, quartic boundary derivatives, multiplier and bulk potential; error bound uses the two Ritz residual norms divided by overlap.

### Homogeneous partition and adjoint test

Let d be the weighted odd-mode trace, y the equilibrium trace, d=a y+d_perp. The direct tangent shift at fixed trace decomposes exactly as 4 a <d,G4(y)>/h² + <d,DG4(y)d_perp>/h². This tests the contribution of the Euler identity without assuming d is parallel to y. Compute the constrained first variation dr, dl of the even equilibrium at fixed exterior matching multiplier from J_even dr+dl rho+F4=0, <rho,dr>=0; F4 has support on the boundary cell. The fixed-map field shift is dl+<x,(2-3rho)dr x>+the lower-order boundary derivative variation. The latter is evaluated by scaled centered differences in the direction dr, retaining both lower nonlinear terms. Compare these first derivatives to finite counterfactual shifts; rematching the exterior multiplier is included in finite shifts but not fixed-map derivatives.

For p a normalized second-axial-difference proxy of the equilibrium, with the actual cubic ghost, define defect q=J_even p+(2-3rho)x² and linear solve residual R=J_even dr+dl rho+F4. Self-adjointness yields the discrete identity

field shift = <p,F4> + dl(1+<p,rho>) + <q,dr> - <p,R> + lower-order tangent variation.

This is an algebraic decomposition; q need not vanish. If the boundary trace of the second derivative proxy agrees with the squared translation factor and the other terms are negligible, the Euler factor four supplies a possible mechanism for the 4:1 limit. No such dominance is imposed. The synthetic adjoint test explicitly uses a non-equilibrium test field; it validates algebra only, not a ratio of four.

### Geometry and resolution

Default Q=216,1269; close75, close50, close25 (crop the base half-grid by 75, 50, 25 axial cells and then re-equilibrate), base, add25_N, axial2. The new close75 case has no v63 reference. All are 400 radial channels. There are 60 spectral configurations, 96 explicit-shell checks, 12 partition records and 48 masked grid-proxy records in the default successful run. `grid_defect.csv` measures J applied to second- and fourth-order centered translation proxies, with outer cells masked, and the projection on the normalized odd mode. These are proxy defects, not certified lattice pinning eigenvalues. The radial grid is unchanged; axial2 alone cannot establish continuum convergence. The closer geometry is an experimental choice to keep tiny residues measurable, not a guarantee of asymptotic scaling. Fit only signs or shifts exceeding 10 times the relevant Ritz residual bound, excluding axial2 from distance fits; record adjacent local slopes as well. This numerical rule does not bound field equilibrium error or prove continuum accuracy. No assumed power or ratio is fitted as a constraint.

## Execution

Use a fresh output directory and keep the original v58–v63 results on the server. `--self-test` runs the two synthetic tests without parent data. The default run is computationally heavy: the dense radial Jacobian and its shell block sequence can occupy roughly 1–1.6 GB for 400 radial channels and refined axial cells, apart from sparse LU and other arrays. Run one case first if resources are limited. `--skip-charge` disables only the exterior-charge branch, reducing the scan; `--save-checkpoints` stores fields and modes on the server (not transferred by make_sendback). `--q` and `--cases` select subsets. Use separate output folders for subset runs. Do not mix partial directories with full runs. If a case fails, the current script stops, with earlier completed cases preserved in CSVs; do not treat an incomplete directory as a completed audit. For a memory-limited server use subsets; per-case peak memory does not shrink with fewer cases. Do not loosen the cutoff merely to gain speed without checking cutoff sensitivity.

```bash
B=population_geometry_quartic_transparent_boundary_homogeneous_response_partition_v64_bundle
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" \
  --parent population_geometry_v58 --parent-v59 population_geometry_v59 \
  --parent-v60 population_geometry_v60 --parent-v61 population_geometry_v61 \
  --parent-v62 population_geometry_v62 --parent-v63 population_geometry_v63 \
  --out-dir population_geometry_v64 2>&1 | tee population_geometry_v64.log
bash "$B/scripts/make_sendback.sh" population_geometry_v64 population_geometry_v64.log
```

The sendback authenticates all output files before packaging; large optional arrays are retained locally and listed in omitted_server_arrays.txt. The full output manifest includes optional arrays, so an analysis-only sendback with omitted arrays cannot authenticate as a standalone complete future parent without the originals. No array is created by default. `scripts/check_v64_parent_traces.py` is the lightweight, independent trace-only diagnostic used locally; use `--parent` and `--output` (omit `--already-authenticated` unless the same archive has already been checked).

## Output interpretation

- `boundary_scan.csv`: signed odd Ritz eigenvalues, resolution indicators, cross-Green contributions, replay and matching metrics, tail amplitude fitted over 1–5 axial units from face, internal/external charge fractions.
- `relaxation.csv`: constrained Newton histories and matching iterations (not physical time evolution).
- `explicit_shell.csv`: independent exterior error/charge/residual versus scale and length. `shell_scaling.csv`: descriptive slopes, examine raw magnitudes for numerical floors.
- `homogeneous_partition.csv`: Euler directional split, fixed-map response, adjoint identity and defect terms; these are independent of finite branch ratios.
- `intervention_ratios.csv`: finite tangent/field ratio (only resolved shifts), nonadditivity, quintic/sextic normalized coefficient, charge change, difference between linear predictions and finite interventions.
- `residual_scaling.csv`, `adjacent_scaling.csv`: resolved log slopes across faces, no imposed exponent.
- `grid_defect.csv`: masked centered-difference proxies; compare axial2 and base, not a decomposition of a physical spectrum.
- `boundary_intervention.png`: resolved magnitudes (unresolved plotted as threshold markers) and finite ratios. `run_report.json`, `scientific_summary.json`, `SCIENTIFIC_REPORT.md`, `csv_dictionary.json`, `output_sha256.txt`: provenance, results, definitions and checksums.

## Local preflight and limitations

See `preflight/STATUS.md`. The synthetic tests and full radial trace-only checks passed, but the full-size spectral attempt reached the local execution limit before completing one case. There is NO new v64 eigenvalue, sixth-order fit or 4:1 measurement in the local preflight. The final implementation includes the cheaper independent analytic directional action, tested against the dense derivative. The full server calculation is needed. The exterior norm branch remains a static constraint correction, not the full dynamic exterior elimination. This research remains `FINITE_DOMAIN_QUARTIC_STABLE_TAIL_AND_HOMOGENEOUS_PARTITION_DIAGNOSTIC_ONLY`.
