# Population Geometry v55 — Slow-Manifold Alignment & Asymptotic Motion Exhaustion Audit

## Scientific purpose and lineage

V54 authenticated the W4 Q216 and Q1269 numerical relaxation histories and distinguished adaptive-clock surrogate openings from actual normalized field displacement. V55 starts directly from its saved arrays; it does not rerun the 291,292 accepted steps. The complete v54 sendback is embedded and its two output manifests are checked against pinned digests (14 entries each), its terminal field bytes checked against v54 parity, and the original solver hash checked against the protocol. Original v53/v54 helpers and the original solver are retained. The v54 archive's own historical inputs were intentionally omitted by the original compact sendback; they are not required here. This is a new post-stop continuation, not a reconstruction of a nonexistent historical tail.

## Questions and observables

1. Is residual force close to an eigendirection of the actual charge-constrained tangent operator? A nearly constant Rayleigh quotient alone is not sufficient. Compare transverse residual, Ritz residuals, force fractions, parity, and total sampled spectral coverage. A low transverse rate with one dominant force fraction supports local alignment; several modes or low coverage require caution.
2. Do slow or nearly neutral modes (including axial-odd modes) have appreciable force projection? The full grid is used, not a reflection-restricted subspace. Axial-odd fraction is the norm of the odd part divided by total norm; it is not an eigenmode identification by itself.
3. What happens after the historical stop? Compare actual normalized path, net displacement, force, transverse rate, modal amplitudes, late-window path, and conditional tail estimate at equal times under step refinement. Compare historical terminal with the dt/8 fork originating at the beginning of the same residence. These fields are not identical; their differences are measured. No finite-horizon test proves infinite-time exhaustion.

## Operator

For Q = 2*pi*sum(R*rho^2)*dR*dZ, use weighted Euclidean coordinates x = sqrt(2*pi*R*dR*dZ/Q)*rho. In these coordinates the conservative zero-flux stencil is symmetric. Set u=x/||x|| and P=I-u*u^T. For the constrained vector field F=-g+lambda*rho, H=Dg, the intrinsic (covariantly projected) Jacobian on the sphere is P(-H+lambda I)P. The derivative of the multiplier contributes a normal term removed by P. This is the numerical relaxation generator, not the physical dynamical Hessian or an inertial stability operator. Signs: negative generator eigenvalue denotes local decay, positive local growth; near-zero requires caution. The sparse matrix A=-H+lambda I is built with original stencil including boundary fluxes. On each refined terminal, compare its projected action against the original v54 analytic JVP on a deterministic random tangent vector. Store transverse rate ||P J F-gamma F_tan||_Q/||F_tan||_Q, where gamma is the weighted Rayleigh quotient; numerical normal force is removed. Units are inverse numerical time. For Ritz modes, solve two shift-invert windows near zero and the refined terminal's measured gamma (offset to avoid singular shifts). A sparse LU plus Schur complement implements the tangent resolvent; the artificial normal zero of ambient PAP is filtered using normal overlap. Retain only modes with absolute residual <1e-6 and normal overlap <1e-5. Deduplicate using Gram-Schmidt and residual checks. This is local spectral sampling, NOT a global spectral bound; near degeneracy may require increasing --modes or changing shifts in a future audit. Vectors are evaluated on a single frozen refined-terminal basis; a small initial operator drift is reported for the historical terminal, not a uniform future bound.

## Continuation method and default choices

Starting from historical and refined terminal states, advance the actual constrained field using a first-order linearly implicit (frozen A) update. Solve (I-h*A)y = F + c*u with c chosen so y is tangent to the CURRENT state; apply the original tiny floor and charge renormalization to rho+h*y. The fixed A is evaluated at the refined terminal, independent of h. This is consistent as h -> 0 but intentionally not the historical adaptive Euler policy. It avoids explicit stiffness restrictions at tiny residual force. The default horizon 32 numerical time units, with h=0.2,0.1,0.05 (historical) and h=0.05 (refined), is an exploratory choice. For Q1269 gamma=-0.23924, it corresponds to ~7.66 nominal e-folds if the mode persists. Report every 0.4 time units. Refine or extend with CLI flags; horizon must be divisible by all h. Comparisons are endpoint matched. The default path is a sum over all actual post-normalization substeps, not samples. Record floor and renormalization corrections separately. The centered-gradient energy is only the original diagnostic, not exact energy associated with the conservative stencil. An observed decline of late-window path and convergence of path under discretization support exhaustion on sampled horizon, not a proof of integrability on [0,infinity). The conditional remaining path f/(-gamma) is reported only when gamma<0, transverse rate <5% |gamma|, and force exceeds a configurable diagnostic floor 1e-12. This floor is a chosen reporting guard, not a calibrated floating-point error bound; cancellation, near-neutral components and finite precision may invalidate extrapolation earlier. Never classify a plateau as physical dynamics. The implicit scheme may damp fast components differently from explicit stepping; compare refinement before interpretation. No claim that debt stays closed under this new implicit integrator: the explicit-Euler surrogate is not applicable.

## Run

    PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash scripts/run_on_server.sh --out-dir population_geometry_v55

Optional --self-test, --diagnostics-only, --q 1269, --horizon 64 --dt 0.2 0.1 0.05 0.025, --modes 12. The script runs Q1269 then Q216. Sparse LU factorization of the 160,000-component matrix is the memory-intensive part; full eigensolves and continuation are server work. Use a current SciPy build for the selected Python. Existing NumPy 2.4.1 is preferred for historical numerical environment; no Gaussian hash recreation needed because actual authenticated fields are loaded. Exact source SHA verification occurs in runner. Output path is relative to caller. Use a fresh output directory for each full run; partial files can remain after a failure.

## Outputs (one directory per W4_Q*)

- checkpoint_alignment.csv: historical states and matched refined terminal direct local derivatives, before expensive solves.
- tangent_spectrum.csv: raw Ritz pairs from each shift, residual and normal filter, axial parity.
- mode_basis.csv: deduplicated basis index, maps to tangent_modes.npz and continuation_mode_amplitudes.csv.
- tangent_modes.npz: weighted_vectors (160000 x number of retained vectors, C-order grid flattening), eigenvalues, mode_ids, weight (400 x 400). Physical array = weighted vector reshaped / weight.
- checkpoint_mode_overlap.csv: signed normalized force overlaps and squared fractions on frozen basis.
- continuation_history.csv: matched reporting samples, numerical force, path, net displacement, conditional tail and corrections.
- continuation_mode_amplitudes.csv: signed absolute normalized-force amplitudes in frozen basis.
- continuation_summary.csv: endpoint and late-half path by branch and h.
- continuation_convergence.csv: successive-h and historical/refined endpoint distances and force differences.
- continuation_terminal_fields.npz: actual normalized arrays at horizon, keys state_h{h:g}.
- alignment_exhaustion.png: force/path/transverse/dominant fraction.
- run_report.json and scientific_summary.json: provenance, local spectrum, selected findings, limits, numerical environment.
- SCIENTIFIC_REPORT.md: human-readable findings and restrictions.
- csv_dictionary.json: machine-readable schema, signs, units, keys and missingness.
- output_sha256.txt: all generated files except manifest itself.

## Preflight scope

Actual v54 checkpoints and manifest verified; small-grid test covers weighted stencil/JVP, tangent Schur inverse, local eigensolver, normalized continuation, equal-time and small-step consistency. Full-size stencil/JVP parity checked locally without full factorization. The full spectral and continuation results have NOT been generated locally. See preflight logs and direct checkpoint tables. Q216 dt/8 gamma ~-0.1021 but transverse rate ~5.21, so it is not yet a clean slow-mode candidate. Q1269 dt/8 gamma ~-0.239236 and transverse rate ~0.00497. These are local diagnostics only. The original stop reintroduces high transverse rate in both cases. Do not equate residence, force threshold, eigenalignment, finite path saturation, or physical equilibrium.
