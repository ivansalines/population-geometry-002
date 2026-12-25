# Population Geometry v69 — Critical Dual Drift & Fixed-Source Compensation Transport Audit

## Scientific purpose
The authenticated v68 fixed-source observations suggest that a source dark at the fold remains bounded on both sheets even though it develops a nonzero critical projection. This audit tests the mechanism, common oriented limit, higher-order dark directions, and sensitivity to imperfect compensation. It does not impose a target exponent on the data.

## Model and derivation
Use the exact v67/v68 finite exterior, fixed multiplier, weighted field and normalization, and reconstruct the v68 fold. Write t = branch sqrt(p_fold-p), y'(0)=a phi, a from the measured normal form, phi Euclidean unit with a common sign relative to the fold. H is fixed SPD, D is the diagonal nonlinear derivative, J=I-H^-1 D, D phi=eta H phi, gap=1-eta, ell=H phi/(phi^T H phi). D'=(2-3 rho) (scale/w) a phi pointwise. Then eta'=phi^T D' phi/(phi^T H phi). Solve (J-gap I+phi ell^T) q=H^-1 D' phi-eta' phi and subtract phi(phi^T q) for the unit Euclidean gauge. Differentiate the normalization to obtain ell'=H q/h-ell (2 phi^T H q)/h; gap'=-eta'. Verify residuals and compare one-sided and centered differences across sheets. No dense exterior Jacobian is formed.

For fixed b with ell_fold^T b=0, pole=phi (ell^T b)/gap tends to phi_fold (ell'^T b)/gap'. The complement is solved with critical deflation; its fold limit plus the pole limit predicts the full response. Fold-dark uses the v68 radial construction, with deterministic random fallback if its derivative coupling is negligible. Paired-fixed combines amplitude and archived translation at the fold and freezes the vector thereafter. Translation is oriented by opposing its critical coupling to amplitude at the fold; this is a convention, not a physical orientation measurement. Double-dark is a deterministic bulk probe projected onto the common Euclidean nullspace of ell_fold and ell'; it need not be the same radial probe. Moving-dark changes with each state. Bright controls are unit amplitude and fixed oriented translation.

Leakage b=b0+e phi_fold with e=epsilon, epsilon sqrt(delta), or epsilon delta. Exact linear superposition uses separately solved bright and dark responses, with independent direct checks for the extreme signed fixed epsilon. Predicted extra pole scales as e/(gap' t); the unit-pole tolerance is abs(gap/(ell^T phi_fold)). This is a linear response tolerance, not a finite nonlinear perturbation radius. Fold reconstruction error and numerical resolution bound the smallest reliable delta.

## Reproduction
From server working directory, unzip the archive and run:
```
B=population_geometry_critical_dual_drift_fixed_source_compensation_transport_v69_bundle
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --parent population_geometry_v58 --parent-v66 population_geometry_v66 --parent-v67 population_geometry_v67 --parent-v68 population_geometry_v68 --out-dir population_geometry_v69 2>&1 | tee population_geometry_v69.log
bash "$B/scripts/make_sendback.sh" population_geometry_v69 population_geometry_v69.log
```
Use `set -o pipefail` before piping. Parent paths also accept original sendback ZIPs. v58 arrays are not duplicated. Source manifest is checked by the runner, and parent manifest identities and all entries are checked before the scan. Use `--self-test` for the nonlinear synthetic test only, or `--q 216 --cases close90 --shell-lengths 40 --deltas .001 .00001` for a reduced authentic run with a separate empty output directory. Default: 2 Q x 8 crops/refinements x 2 shell lengths, 5 distances and 2 branches; 320 states, up to 1920 source responses, 6720 leakage rows, 160 paired-sheet comparisons. Output files are updated after every completed geometry. An interrupted scan has no final manifest and must not be interpreted as complete.

## Output interpretation
- `fold_derivatives.csv`: reconstructed fold, eigenpair diagnostics, analytic slopes, orientation and nullspace checks.
- `dual_drift.csv`: one-sided derivative errors, gap slope and state residual. Expected errors usually O(sqrt(delta)); central errors O(delta) above numerical floor.
- `fixed_responses.csv`: signed scalar coupling and pole, full and regular gains, direct/deflated reconstruction, analytic fixed-source limit errors and boundary observation. Double-dark pole expected O(sqrt(delta)); not a claim that full response vanishes.
- `leakage.csv`: signed errors, distance-scaled leakage, direct and superposed response validation, unit-pole tolerance. Compare leakage-only norm with delta; do not fit full gain as if its regular baseline were zero.
- `sheet_symmetry.csv`: two-sheet comparison in common gauge, centered derivatives and dark pole mismatch.
- `dual_drift.png`: diagnostic plots; `run_report.json`, `SCIENTIFIC_REPORT.md`, `csv_dictionary.json`, `output_sha256.txt`: provenance, summary, full column definitions and hashes.
- `preflight/parent_v68_transport.csv`: independent scalar quadratic fits to actual v68 data at delta <= 1e-4; not a new field replay. Regenerate with `python scripts/check_v69_parent_transport.py PATH_TO_V68_SENDBACK --out-dir NEW_DIR`.

## Limitations
Finite radial discretization, finite exterior with matched far closure, fixed multiplier; not full constrained dynamics. The critical eigenpair is simple in the sampled parent problem, not an interval-certified continuum result. Constructed cancellations follow from projection; measured derivative and response convergence test numerical transport and conditioning. Linear leakage is not a proof of nonlinear robustness. No new full-grid eigenmode replay performed locally; server scan remains to be executed. See preflight logs and status.
