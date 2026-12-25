# Population Geometry v81 — Modal Filtering & Signed Transfer Orientation Audit

## Scientific purpose

v80 showed a changing signed orientation of the static radial response and an approach to vacuum fundamental attenuation in some cases. A change of direction is not by itself evidence of coupling: differential decay of already-present modes can rotate the resulting vector while preserving each nonzero channel sign. v81 measures the vacuum-only forecast, attributes its defect to the local field operator and the nonlocal projection operations, and restarts the comparison downstream to distinguish cumulative mismatch from local mismatch. No temporal propagation, energy transport, or causal Green function is claimed.

## Model and exact discrete transport identity

Recompute v80's frozen trace and multiplier folds and two nonlinear sheet states at matching delta=p_fold-p. In weighted coordinates the physical response satisfies (H-D_b)u_b=f on each branch b, with D_b the pointwise derivative of the nonlinearity. Use the same regular solve and pole subtraction as v80. Define u_o=(u_+-u_-)/2, u_e=(u_++u_-)/2 and D_e,D_o analogously. Because the force is the same on both sheets, H u_o=D_e u_o+D_o u_e exactly. The regular odd response subtracts the odd branch pole; the regular orthogonal odd response also subtracts its global Euclidean projection onto the fold eigenvector. The corresponding terms H(-pole_odd) and H(-projection) are accounting corrections only, not physical local forces.

The radial vacuum eigenbasis V is orthonormal in weighted coordinates, with each column's largest-magnitude entry positive (same gauge as v80). The discrete axial attenuation factor t_j=exp(-kappa_j h) is taken from the matched linear shell, not fitted. In that basis the vacuum operator is diagonal, with scalar recurrence (t+t^-1)u_i-u_(i-1)-u_(i+1)=h^2 q_i. The matched right boundary is u_(M+1)=t u_M. Define v_i=u_i-t u_(i-1). Then v_i=t(v_(i+1)+h^2 q_i), with v_(M+1)=0. Thus one may compute v by backward recurrence and transport from a measured anchor m using u_n=t^(n-m)u_m+sum_(i=m+1)^n t^(n-i)v_i. The first term is the exact discrete vacuum-only forecast. This identity is exact in the finite matched-boundary model, subject to numerical solve error; the forcing beyond an observation can contribute to the static result, so it is not causal forward propagation.

Separate q into six contributions: diagonal and off-diagonal parts of V^T D_e V acting on u_o, diagonal and off-diagonal parts of V^T D_o V acting on u_e, and the two subtraction corrections described above. The diagonal is evaluated as (V**2)^T D at each axial node; the off-diagonal is obtained by subtraction from the full transformed product. Sum recurrence contributions to recover the actual vector. The signed defect share is <term,actual-vacuum>/||actual-vacuum||^2; shares can be negative or greater than unity due to cancellations and are ill-conditioned for very small defects. The decomposition is a diagnostic identity at fixed states and solved response, not an intervention that turns off a physical interaction. The local diagonal/off-diagonal split depends on the specified vacuum modal basis.

## Experimental design

Use authenticated v58, v74 and v80 data; no v79 runtime directory is necessary. Reference axial h/4 for delta .036,.018,.009,.006; coarse h/2 at .036 only. Same radial grid. Four extended v80 sources and eight localized bumps (two input modes, four locations), excluding the mixture already tested in v80. Default real run: eight grids, twenty grid/delta combinations, 480 branch solves, up to 6480 transfer rows, 38880 signed channel rows and 38880 attribution rows, 7200 restart windows, 6240 parent replay rows. Actual counts in run_report.json. All norms/angles use all radial modes; signed channel table retains first six. For each source anchor use the first mesh node at or beyond its nominal support end; observe on nodes nearest the specified relative offsets, deduplicating and skipping unavailable samples. Compare to v80 at its archived absolute planes by linear interpolation of signed modal vectors. Compare reference/coarse only at exactly matched relative distances (absolute anchor locations can differ). Restart at downstream offsets 0,2,4,6,8 with spans 1,2 where available. In a restart, the forecast is reanchored to the actual measured vector. Signs are screened by a heuristic endpoint magnitude floor (1e-8 times respective all-mode norm); not an interval certificate. Missing values are undefined/unavailable, not zero. Gain units are weighted slice coefficients divided by sqrt(h) and physical force norm. Angles in degrees, lengths in model units.

## Execution

```
B=population_geometry_modal_filtering_signed_transfer_orientation_v81_bundle
unzip -q "$B.zip"
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --parent population_geometry_v58 --parent-v74 population_geometry_v74 --parent-v80 population_geometry_v80 --out-dir population_geometry_v81 2>&1 | tee population_geometry_v81.log
B=population_geometry_modal_filtering_signed_transfer_orientation_v81_bundle
bash "$B/scripts/make_sendback.sh" population_geometry_v81 population_geometry_v81.log
```
Use fresh output directory. Parent arguments may refer to authenticated ZIPs when all manifest entries are present. Heavy real calculations are reserved for the server. `--self-test --out-dir fresh_synthetic` runs the six-mode synthetic replay. `python scripts/test_v81_recurrence.py` runs the independent manufactured recurrence check. Optional board: `python scripts/export_v81_modal_board.py population_geometry_v81 board.html` (offline HTML, Plotly dependency).

## Outputs

- folds.csv: reconstructed fold and grid parameters.
- vacuum_modes.csv: all radial discrete decay factors.
- branch_checks.csv: physical equation, field residual and target errors.
- transfer.csv: measured versus vacuum-only all-channel norms, angles, signed endpoint flips, reconstruction errors.
- attribution.csv: accumulated contribution norms and signed defect shares; six rows per transfer sample (inapplicable projection terms zero by definition).
- signed_channels.csv: anchor, actual, vacuum, reconstructed and signed additive contribution values for first six modes.
- orientation.csv: actual and vacuum-predicted relative orientations across extended sources, versus original at equal anchor-relative distance.
- restart_windows.csv: local forecast errors and contribution norms after reanchoring downstream.
- parent_replay.csv: authenticated v80 coefficient and all-mode gain replay at parent observation planes.
- mesh_comparison.csv: coarse/ref comparisons at matching relative node distances.
- run_report.json, SCIENTIFIC_REPORT.md, csv_dictionary.json, output_sha256.txt: scope, descriptive summaries, precise schema/keys/sign conventions and integrity.

## Preflight and limitations

The synthetic six-mode model uses h=.1/.2, length 12, three reference distances and one coarse distance, with fewer available downstream positions than the real shell. The manufactured four-mode signed recurrence recovers the field to 8.69e-15 absolute norm error. The synthetic replay verifies physical residuals, reconstruction closure and signed replay of v80. At delta=.036, original regular orthogonal odd response, xi=2, vacuum vector error is about 29.15%, angle error 15.70 degrees. The sheet-contrast diagonal and off-diagonal contributions have opposite signed shares (about +4.82 and -3.85); neither is a positive fraction. At the same sample the pole removal share is tiny. These are synthetic data only. No real continuation has been performed locally; no radial refinement, independent temporal model, continuum certification, or rigorous error bounds. Static recurrence at a fixed solved state cannot identify causality or prove an exchange of energy. Near-zero odd responses/defects require particular care. Test output hashes are recorded and the original v80 synthetic data retained for replay.
