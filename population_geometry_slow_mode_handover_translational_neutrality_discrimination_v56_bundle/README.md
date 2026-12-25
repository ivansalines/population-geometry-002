# Population Geometry v56 — Slow-Mode Handover & Translational Neutrality Discrimination Audit

## Research question and ancestry

The W4/Q216 and W4/Q1269 cases are the two historical terminal configurations used in v54 and v55. V54 separated adaptive clock reopenings from actual displacement of the normalized field. V55 recovered sampled constrained tangent Ritz modes and continued the historical/refined terminal states for 32 units of **numerical relaxation time**. V56 asks (1) whether the two measured slow force components of Q1269 actually exchange dominance, (2) whether the apparent transverse floor is an arithmetic artifact, an unresolved stiff component of the stored field, or genuine slow-mode geometry, and (3) how much residual displacement is locally attributable to axial translation rather than shape change.

The only required input is the included `inputs/parent_v55_sendback.zip`, exactly the server return. The script authenticates the 15 output entries for each Q against pinned SHA-256 manifest digests, verifies the mode basis, grid weights, finite positive field and charge, and checks projection agreement with the v55 terminal row. The parent contains its own source genealogy. The v55/v54/v53 Python modules and original solver are retained as executable dependencies; no historical 291,292-step replay or new eigensolve on the full grid is required. New work uses the v55 *refined_terminal_h0.05* field at time 32, not the original historical stop field. The latter is retained in the parent and its distance is recorded as provenance. The v55 basis is frozen at its original construction point; Ritz residuals at the new starting field are explicitly checked. Q=216 and Q=1269 are separate cases, not a population-wide statistical sample.

## Model and conventions

Original solver: Winding=4, R in [0.2,20], z in [-20,20], 400 x 400 grid, zero-flux boundaries, potential U(rho)=m2*rho^2/2-g*rho^3/3+h*rho^4/4 with m2=1, g=1, h=0.5. All spatial and time quantities are in solver units; no conversion to physical time is implied. The charge-normalized inner product is <a,b>_Q=(2*pi/Q)*sum(R*a*b)*dR*dZ; norm is its square root. F=-gradE+lambda*rho is the existing constrained numerical vector field. The actual tangent derivative is P J P on the charge sphere. The weighted basis in the NPZ is Euclidean orthonormal in coordinates sqrt(2*pi*R*dR*dZ/Q)*rho. Signs of stored eigenvectors are arbitrary but inherited unchanged. A positive axial shift means rho(z-delta). Positive eigenvalue means local growth in numerical relaxation, not physical soliton instability.

## A. Independent modal replay

Choose the two stable sampled modes with greatest absolute force amplitude at v55 t=0 (eigenvalue less than -0.001), maintaining their order as primary/secondary. In Q1269 indices 5,6 correspond to -0.2398354059638075 and -0.2088110986034322. In Q216 indices 5,3 correspond to -0.08862552494166039 and -0.1473633892642856. No near-neutral mode is silently discarded from the full modal replay: all archived modes are projected and exported; the selected pair is only the handover diagnostic.

For frozen eigenvalue lambda_i, a_i(t)=a_i(anchor)*exp(lambda_i*(t-anchor)) in the continuous linear limit, or a_i(anchor)*(1-h*lambda_i)^(-(t-anchor)/h) for the frozen linearly implicit scalar recurrence. Compute signed amplitudes on a 0.25-time grid independently from the v55 t=0 and t=32 anchors, with h=0 (continuous), 0.2, 0.1, 0.05. Compare measured parent amplitudes with its h=0.05 law. An equality prediction uses absolute amplitude; no future nonnegative crossing is represented by null. For Q1269, preflight predicts t=63.28702 (continuous t0), t=63.64189 (continuous t32), t=63.99678 (h=.05 t32), t=64.35167 (h=.1 t32), t=65.06140 (h=.2 t32). Q216 has no forward pair crossing predicted because the secondary already decays faster. Predictions are conditional, not nonlinear observations.

## B. Continuation and precision discrimination

Default extension is 48 units beyond t=32, ending at total t=80. Each branch has equal extension duration and starts from the same archived field, except the explicitly declared even control. Five branches per Q: extended state/force/charge arithmetic at h=.2, .1, .05; double arithmetic at h=.05; reflection-even extended arithmetic at h=.05. The latter first replaces rho by its z-even part and renormalizes, and enforces evenness after each update. It suppresses ALL odd directions, not only the translation mode. No adaptive clock or historical convergence stop is used. Sparse LU factors and Schur-constrained solves use float64 in every branch, including extended ones. The force, state storage, update, and normalization use longdouble in extended branches; the code fails if the platform offers no wider mantissa than float64. Geometry and solver coefficients retain original double values. This is a mixed-precision experiment, not arbitrary precision. No new physical model is introduced.

Freeze the v55 weighted tangent stencil at the t=32 start, use current normalized sphere normal at every step, solve (I-h*A)y=F with the scalar Schur correction for tangency, then retract via the original tiny-floor and charge normalization. Steps use the current actual field/force, not the modal extrapolation. Record at approximately 0.4 intervals (rounded to a whole number of steps), and always include the last step. Default values divide exactly. At every update test finite state and relative charge error <=1e-11. The method is first order and local; compare equal-time endpoints and mode fractions across h values rather than treating one step size as exact.

Define gamma=<F,PJF>/||F||^2; C=PJF-gamma*F. Compute total absolute transverse norm, its normalized rate, and the two-mode frozen prediction C_pair. Project the force onto the archived sampled basis (then onto the current charge tangent), and compute the contribution of the complementary force R=F-F_sampled using the **same** gamma: C_R=PJR-gamma*R. The sampled contribution is C-C_R. Their norms need not add, because they are vectors. This separates sampled slow geometry from amplification of the unsampled force. The basis is not a full spectral decomposition, so the latter must not automatically be called a particular high-frequency eigenmode or physical excitation.

Precision probes: evaluate the same double-rounded field using float64 and longdouble and compare force and transverse vectors; compare the actual extended field with its double-rounded version both evaluated in extended arithmetic. Modal probes export signed coefficient differences; the state probe is zero by convention for the double branch (no separate state-rounding operation) and the vector norm field is blank. These are sensitivity tests, NOT rigorous roundoff bounds. A handover candidate is the first linearly interpolated sign crossing of |a_secondary|-|a_primary|; separately report the first of three consecutive samples where this difference is positive, exceeds ten times the sum of absolute two-mode arithmetic/state probe differences, and pair coverage exceeds 95%. This is a declared diagnostic criterion, not a certification; inspect refinement and branch agreement and absolute amplitude before attribution. Missing crossing is null/blank, not a zero time.

## C. Translational neutrality and local shape quotient

The axial direction is zhat = normalized P(-d rho/dz), using a second-order grid derivative. Compare its squared overlap with the archived closest-to-zero Ritz vector, Rayleigh rate and residual. Re-evaluate the archived neutral vector at t32 with the current tangent operator, rather than assuming the small original eigenvalue retains its sign. Export boundary-localized fractions of charge, translation norm and tangent action for 1,2,4,8,16,32 edge cells on each axial side. This is a finite-box localization check, not a box-size convergence study.

Probe centered +/- shifts at 0.1,0.03,0.01,0.003,0.001,0.0003 spatial units using two independent constructions: (a) tangent retraction rho +/- delta*P(-rho_z), (b) cubic spline interpolation of rho(z-delta) with natural spline conditions, clipped to original z range (constant extension outside the interval). Both use the solver floor and charge normalization. Compute centered field and force differences, their tangent Rayleigh rate, residual, projection response onto the archived neutral vector, centroid gain, and charge error. The finite shift and interpolation can introduce boundary/discrete errors; extrapolation toward zero and method agreement are diagnostics only. A positive nearly-neutral Ritz value aligned with translation is not evidence by itself of intrinsic shape instability. Establishing restoration of continuum neutrality needs a future domain/grid refinement with actual equilibria on those grids.

At each continuation step, decompose d=rho_next-rho using the normalized axial translation tangent at the midpoint. Signed translation component a=<d,zhat>; local shape displacement d_shape=d-a*zhat. Sum ||d||, ||d_shape|| and |a| separately (not additive scalar quantities); convert a to signed linearized coordinate shift by dividing by ||P(-rho_z)||. Compare with charge centroid sum(z*rho^2)/sum(rho^2). The shape path is a **local infinitesimal quotient**, not an exact globally registered distance or proof of a quotient manifold. Endpoint comparisons use the same midpoint rule. Even control tests the effect of removing all odd content; its path excludes the initial symmetrization itself.

## D. Preflight results (actual local checks, not the full audit)

- Both parent manifests pass, the original grid and basis pass, and the synthetic pipeline checks modal crossing, local quotient, sparse continuation, charge, and centered translation perturbations.
- Q216 and Q1269 unsampled force norms at t32 are about 5.4712e-14 and 5.5290e-14. Their transverse actions are 8.5332e-11 and 8.6602e-11, whereas frozen two-mode transverse norms are 1.1812e-14 and 2.6188e-13. Same-rounded-state arithmetic probes are about 4.92e-13 and 6.35e-13. Thus the original floor resides mostly in the unsampled component of the stored state, not just arithmetic evaluation of the same state. Its origin is not yet certified.
- Axial overlap squared Q216=0.99992887605, Q1269=0.99999990344. At t32 the archived neutral vector has Rayleigh rate about +1.78888e-5 and +2.64359e-8, respectively, and residual norms 7.23e-8 and 3.95e-8. Q1269 residual is comparable with its rate, so its sign is not robustly resolved by this Ritz check.
- A short actual full-grid Q1269 test (extension .2, h=.1 and .05, double and even control at .05) completes. At h=.05 the extended transverse norm drops from 8.66e-11 to 2.54e-13, while the double control ends at 8.42e-11. The measured extended and double paths over that interval agree closely (about 4.99e-12). The full 48-unit continuation has NOT been executed locally. Short results are archived separately, without duplicating temporary terminal fields.

## Execution

```
B=population_geometry_slow_mode_handover_translational_neutrality_discrimination_v56_bundle
unzip -q "$B.zip"
set -o pipefail
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 \
  bash "$B/scripts/run_on_server.sh" --out-dir population_geometry_v56 \
  2>&1 | tee population_geometry_v56.log
```

Optional: `--diagnostics-only` repeats the parent, modal, translation and full-grid differential checks without the long continuation. `--self-test` runs only small-grid tests. `--q 1269` restricts the run; use separate output directories for different protocols. Options: `--horizon 48 --dt .2 .1 .05 --record-every .4`. The shortest supplied h is used for double/even control. Output is written to W4_Q1269 then W4_Q216 subdirectories. Use an empty target directory to avoid mixing old and new artifacts. No external files or internet are needed. Check `V56 COMPLETE` for both Q with `diagnostics_only=False`.

Compact return, preserving sources but excluding the embedded parent input:

```
zip -qr "${B%_bundle}_sendback.zip" population_geometry_v56 population_geometry_v56.log "$B" -x "$B/inputs/*" "$B/scripts/__pycache__/*"
```

## Output interpretation

- `parent_modal_fit.csv`: sampled eigenmode, signed parent endpoint amplitudes and fit discrepancy for the frozen scalar recurrence.
- `modal_replay.csv`: conditional analytic amplitudes, both anchors and four step laws; fractions relative to **sampled** basis, not total nonlinear force.
- `translation_perturbations.csv`: centered perturbation response, local axial alignment, neutral response and centroid shift; both perturbation constructions.
- `translation_boundary.csv`: localization of normalized charge and tangent/action near axial edges.
- `field_history.csv`: actual continuation records, force, absolute/relative transverse norms, precision probes, projected shape path, translation, centroid, charge and floor/retraction diagnostics.
- `field_mode_amplitudes.csv`: actual signed sampled amplitudes and precision probe differences by mode, branch and time; fractions relative to **actual** force.
- `handover_summary.csv`: pair crossing estimate and probe-separated three-sample criterion; inspect actual amplitude and refinement, not only crossing time.
- `continuation_summary.csv`: path totals, late shape path, mode ratio and terminal transverse decomposition.
- `endpoint_comparison.csv`: all pairs of branch end states, local shape/axial components; same reference time.
- `terminal_fields.npz`: branch-keyed full terminal rho arrays (`extended_h0.05`, etc.); extended arrays are platform-dependent longdouble. Keep original NPZ bytes and use a compatible NumPy platform. No pickle/object data.
- `handover_shape.png`: generated four-panel diagnostic plot (ratio, force, absolute transverse action, shape path).
- `run_report.json`, `scientific_summary.json`, `SCIENTIFIC_REPORT.md`: classification, parent and operator checks, crossing predictions, measured summaries, limitations and numerical environment.
- `csv_dictionary.json`: machine-readable per-table primary keys, column semantics, units and missing-value rules. `output_sha256.txt`: output manifest per Q.

Classification: `FINITE_HORIZON_MODAL_HANDOVER_AND_LOCAL_TRANSLATION_QUOTIENT_DIAGNOSTIC_ONLY`. This audit does not certify a slow manifold, global spectrum, infinite-time exhaustion, continuum translation symmetry, or physical-time evolution. A persistent local shape path or observed handover remains a property of the constrained numerical relaxation. Even after an apparent plateau, check the precision probes and actual absolute displacement before interpreting it as exhaustion.
