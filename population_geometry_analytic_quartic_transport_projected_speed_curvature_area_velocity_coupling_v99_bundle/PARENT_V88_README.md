# Population Geometry v88 — Dense Perturbation Continuation, Crest Deformation & Sign Reversal Audit

## Scientific question

Do the signed crests of the compensated source and the signed modal transfer deform smoothly under perturbation, and can their orientations reverse and re-reverse? v87 independently optimized at 0.03%, 0.1%, 0.3%, 1%, 3%. In the measured sendback, 53 coefficient double inversions across 28 / 160 trajectories had |c| > .005 at 0.3%, 1% and 3%. One example: Q216/base/reference/delta=.006/z=10/target channel 1/floor=.1, c11 = +.033516, -.032984, +.084263. Another: Q1269/base/reference/delta=.006/z=14/channel 1/floor=.1, c5 = +.027323, -.091554, +.109457. The observations motivate a dense continuation, but are not evidence of continuous roots or physical hysteresis.

## Model

Authenticate the v84 full radial static transfer bank (cross-center Gram matrices and signed slice map A), and exact complete v87 sendback manifest. Replay each selected v87 minimax anchor on the v84 matrices. Same fixed-state regular orthogonal odd field, frozen trace and multiplier; 24 input coefficients, six radial modes at each z'=2,4,6,8. Weighted source norm ||c||=1. Additive Euclidean perturbation ||d||<=epsilon without renormalization. Match v87's positive signed slice projection u=A_j/||A_j||, guaranteed u^T c-epsilon >= eta; target/complement objective is whole-domain norm ratio ||F(c+d)||/||T(c+d)||. F and T are PSD Gram factors. No dynamic evolution, no nonlinear feedback, no claim of global minimax. Epsilon=0 handled exactly by direct nominal evaluation rather than a zero-radius trust-region solve.

## Dense scan

112 unique radii, including zero and all five v87 anchors. The radius is expressed as a fraction in every CSV (0.01 = 1%). Piecewise percentage-point spacing:

- 0–1.2%: 0.05 pp, plus 0.03%.
- 1.2–2.5%: 0.1 pp.
- 2.5–5%: 0.05 pp.
- 5–8%: 0.20 pp.
- 8–10%: 0.25 pp.

Includes exactly 0.4%, 1%, 3%, 4%, 8%, 10%. No interpolation is claimed to be an actual solve.

## Default focused profile

12 trajectories: reference meshes, both Q values, base/close90 groups at delta=.006, z=14, target channels 0 and 1, efficiency floor .1 (8); the Q216/base/delta=.006/z=10/channel 1/floor .1 v87 double inversion (1); Q1269/base/delta=.009/z=14/channel 1/floor .1 exceptional minimax improvement (1); and both Q/base/delta=.006/z=14/channel 1/floor .5 controls (2). All 12 are present in the authenticated measured v87 ledger. 12 x 112 x 3 = 4,032 local designs, not including frozen-source oracle or physical verification. The optional all profile evaluates all 160 v87 trajectories = 53,760 local designs and may be much longer. CSVs append after each completed trajectory; no completion manifest is emitted before the full selected scan completes. Interrupted output is partial and must not be interpreted as a complete audit. Start another output directory for restart. Default exchange cap eight iterations per design, set --steps 12 or higher for extra local iterations.

## Three optimizer paths and fixed reference

1. **Independent reset:** at every radius, identical nominal, adjoint, v87 anchor source vectors and seeded random vector form a fixed seed bank. Repair each to meet the gain requirement at that radius, choose the lowest full-ball upper estimate, then use inherited local adversarial exchange. No nearest-radius seed selection or warm transfer in this path. This is not exhaustive multistart optimization.
2. **Forward:** initialize from the zero-radius independent result, then use only the previous retained source (gain repaired) as the seed at each next radius. 
3. **Backward:** initialize from the forward endpoint at 10%, reoptimize there, then use only the previous descending result as the seed.
4. **Frozen source control:** hold the common independent zero-radius source fixed, without repair or renormalization; evaluate the worst-ball estimate and also both signs of one fixed unit perturbation direction, the archived witness nearest 1%. It may violate the gain condition. Frozen-direction affine response is a sanity check: no double inversion of a genuinely affine component outside a deadband. A changing optimizer solution is a different object.

The v87 trust-region numerical primal/dual ratio bracket and retained candidate exchange are inherited. At each local iteration, solve a finite-scenario epigraph, normalize/repair and re-evaluate the whole ball. A candidate is retained only if its full-ball upper estimate improves. No exact global minimax lower bound is supplied by the finite-scenario optimizer. Brackets are in float64, not rigorous interval certificates; gap and unresolved cases are archived. Different directions of nearly maximizing witnesses can be selected near degeneracies: do not infer a dynamical flip from a witness sign alone. Forward/backward differences at the same radius are **optimizer path dependence**; they are not physical hysteresis.

## Readouts

All 24 signed source coefficients c, disturbance d, effective coefficients c+d, radius-normalized witness d/epsilon, all six signed slice outputs (both raw and row-normalized, nominal and adversarial), positive/negative/dominant crest and index for each source and full bank; finite-difference slopes, step angles, angle and max norm deviation from common zero reference. Six source-pair signed cross terms from each complement/target Gram for nominal and witness. Pair terms normalized by sum of positive self terms; algebraic closure checked; not directed physical network dynamics. Signed crossing brackets at deadbands 1e-10 and .005; count reinversions for each quantity separately, not counts of unique physical phenomena. Fixed affine controls are not reoptimized and do not produce a double sign change. Archived comparisons include objective and gain, oriented source/witness separation, and whether approximate full-ball brackets are disjoint.

## Run on server

From the directory containing the existing v58/v84/v87 outputs. Python 3.13 recommended; NumPy, SciPy, pandas (requirements.txt). Plotly optional for board. The source and parent manifests are verified.

```bash
B=population_geometry_dense_perturbation_continuation_crest_deformation_sign_reversal_v88_bundle
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --parent-v84 population_geometry_v84 --parent-v87 population_geometry_v87 --parent population_geometry_v58 --verify --out-dir population_geometry_v88 2>&1 | tee population_geometry_v88.log
PYTHON_BIN=python3.13 bash "$B/scripts/make_sendback.sh" population_geometry_v88 population_geometry_v88.log
```

Optional `--profile all` for all 160 parent trajectories; `--steps 12` for more exchange iterations; `--radii 0 .004 .01 .03 .04 .08 .10` for a short real scout instead of the dense grid (verification uses only present selected radii). `--self-test --verify` exercises archived synthetic banks and the independent physical solver; use an empty output directory.

```bash
python3.13 "$B/scripts/export_v88_continuation_board.py" --input population_geometry_v88 --output population_geometry_v88_measured.html
```

Optional verification reconstructs states independently from authenticated v58 traces, verifies the Q216/base c11 and Q1269/base exceptional configurations at epsilon=.004,.04,.10 for the independent-reset branch (12 direct fields, nominal and adversarial witness), compares whole-domain ratio and all six signed slice outputs. The direct real physical solves are not run locally, and an independent physical witness sample is not a full-ball check.

## Files

- continuation.csv: 3 paths, nominal and adversarial geometry, gain, brackets, crests and cross terms.
- branch_comparison.csv: same-radius angles, max difference, gain and ratio comparison.
- fixed_source.csv: unretuned reference and frozen plus/minus response; gain and bounded-oracle flags.
- sign_events.csv: signed brackets and reinversions by branch, quantity, deadband (do not assume continuous roots).
- exchange_history.csv and adversarial_scenarios.csv: inherited optimizer trials, cuts and witnesses.
- parent_replay.csv: authenticated v87 anchor upper and recomputed ratio.
- independent_checks.csv (optional): actual signed slice and whole-domain witness reconstruction.
- SCIENTIFIC_REPORT.md, run_report.json, csv_dictionary.json, output_sha256.txt.
- V88_CSV_DICTIONARY.json defines columns including source pair terms and sign conventions.
- All inherited executable v87 and earlier genealogy, parent manifests, synthetic fixtures and new test results are included. Parent v87 archived preflight and real completion summaries are in parent_v87_preflight. Large real-bank inputs remain in the authenticated server outputs.

## Local validation

Synthetic short scan, 7 radii to 10%, 21 local candidate designs, 75 trial iterations, 135 archived cuts. Replay error 4.951e-14; max full-ball bracket gap 1.961e-8; gain margin >= -3.559e-14; normalized Gram cross-term closure <= 1.380e-15. Four independent physical solves at .4% and 10%: max physical error 1.966e-10, max absolute leakage discrepancy 6.993e-11, max signed slice scaled error 1.090e-11. These are synthetic measurements only. The actual real selection was checked against all 160 trajectories in the v87 sendback. No expensive real v88 solve executed locally. Board has been generated from synthetic test and its data/JavaScript syntax checked, not browser-rendered. 

A second synthetic preflight exercised all 112 dense radii, 336 local designs, with four exchange iterations per design. See preflight/dense_synthetic.log and dense_synthetic_run_report.json. Real default cap remains eight iterations.
