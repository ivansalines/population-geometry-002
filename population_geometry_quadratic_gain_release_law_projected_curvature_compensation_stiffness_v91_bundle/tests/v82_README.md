# Population Geometry v82 — Selective Modal Mobility, Adjoint Illumination & Complement Invariance Audit

## Scientific objective
v81 distinguished vacuum filtering from signed potential contributions. v82 tests whether selective changes are supported by the actual static response operator rather than by a display selector. No time evolution or physical feedback is introduced. The restricted source bank contains six independently solved, orthonormal weighted radial vacuum modes, each multiplied by the same compact quartic axial envelope, half-width 0.5. Source centers are 2, 4, 6, 8, observed at center +2, +4, +6 (where inside the shell). Source phase and observation phase use the largest-magnitude radial component positive, as in v80/v81.

## Operator and designs
For each state, center and observation plane, solve both signed sheets with `(H-D)u=f` and the inherited pole separation, then construct the full odd, regular odd and fold-orthogonal regular odd responses. The finite bank `A` has all radial modes as rows and six independent source columns; output is divided by sqrt(h) for weighted slice density. Input norm is Euclidean because the source vectors are orthonormal in weighted coordinates. `a=A[j,:]`, `C=A[all rows except j,:]`.

- Direct: unit source j; choose overall sign for positive target.
- Adjoint: `a/||a||`, maximizes target amplitude at unit source norm (Cauchy–Schwarz). The diagnostic return is `B_j c=a(a^T c)`; not physical feedback. Its direction is fixed by the row for this single observation.
- Visible null: project a into numerical nullspace of the other five visible rows using full SVD; relative rank threshold 1e-10. Normalize only if projected amplitude >1e-10 times row norm. This does not null modes >=6 or the rest of space.
- Slice ridge: normalize `(C^T C + alpha I)^-1 a`, where alpha=1e-6 times the largest complement Gram eigenvalue, with small positive floor. Equivalent direction to a regularized minimum complement objective at fixed target amplitude, then unit normalization. Not an unregularized optimum.
- Tail ridge: same construction using complement Gram accumulated over all nodes beyond support. This optimizes tail complement against the target at the chosen slice, not the tail-to-tail ratio directly.

Compare target efficiency `|a c|/||a||`, visible and hidden leakage, total slice leakage `||C c||/|a c|`, tail leakage `||u_other||_tail/||u_j||_tail`, and whole shell leakage. Integrals use h times squared modal density; no energy claim. Zero denominator gives NaN. A relative threshold 1e-10 times slice-bank Frobenius norm is a diagnostic only, not a resolution certificate. Near-null Gram quadratic forms may lose precision. Independent recombination solves use the original physical operator (not bank multiplication), center 6, z=10, targets 0,2,5, at largest scanned delta, regular orthogonal odd, all designs except direct. The synthetic rectangular test includes hidden output modes not present in the six-mode synthetic physical grid.

## Reproduction
From server working directory with v58, v74 and v81 output folders (or parent formats supported by the inherited drivers):
```
B=population_geometry_selective_modal_mobility_adjoint_illumination_complement_invariance_v82_bundle
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --parent population_geometry_v58 --parent-v74 population_geometry_v74 --parent-v81 population_geometry_v81 --out-dir population_geometry_v82 2>&1 | tee population_geometry_v82.log
bash "$B/scripts/make_sendback.sh" population_geometry_v82 population_geometry_v82.log
```
Source manifest checked by wrapper; v81 exact manifest and all its outputs checked before real run. Replay of v81 signed channels for inputs 0 and 1 is measured. The local synthetic test uses inherited six-mode geometry, three reference distances and one coarse distance, and a rectangular algebra test. `--self-test --out-dir <new empty directory>` runs without physical parents. Real default four cases, four reference deltas and maximum delta on coarse grid. All radial channels included in full norms; no radial refinement. The finite bank cannot establish universal mobility, physical complement invariance or nonlinear stability. No optimization between axial source centers. Full-scale compute remains on server.

## Output catalog
`folds`: grid/fold information. `branch_checks`: physical residuals. `parent_replay`: matching signed v81 samples. `bank_matrices`: first six signed output rows of actual response bank. `gram_matrices`: symmetric upper triangles for full complement at slice, tail, whole and target-only spatial Grams, for each target; reconstruct using symmetric completion. `selection`: target efficiency, leakage and numerical diagnostics for each design. `coefficients`: input combinations and signed visible output. `independent_checks`: solver re-evaluation of held-out designed mixtures. `mesh_comparison`: matched reference/coarse comparison, each design re-optimized independently on its own grid (not transport of a fixed design). `run_report.json`, `SCIENTIFIC_REPORT.md`, `csv_dictionary.json`, `output_sha256.txt`: provenance, summary, full column definitions and hashes. The six-mode synthetic grid cannot measure hidden physical leakage; the rectangular test only checks algebra. The board supports live source coefficient changes using the stored finite bank and Grams, not fresh solves.

```
python scripts/export_v82_illumination_board.py population_geometry_v82 population_geometry_v82_illumination.html
```
Requires optional Plotly. Board is standalone and works offline.
