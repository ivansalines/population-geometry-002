# V56 findings

Q=1269; parent manifest 748818c4a93aaad2f2e296b56d5d279412309b5b4048658b01ff4ec0f77a836c; pair (5, 6), eigenvalues [-0.2398354059638075, -0.2088110986034322].

Conditional crossings: {'t0_h0': 63.28701996063313, 't0_h0.2': 66.12617566019013, 't0_h0.1': 64.7066453269496, 't0_h0.05': 63.99684491816928, 't32_h0': 63.64189020786402, 't32_h0.2': 65.0613953920913, 't32_h0.1': 64.35166655703051, 't32_h0.05': 63.99678451932207}

Translation: {'neutral_index': 7, 'neutral_eigenvalue': 3.8919745298099384e-08, 'translation_overlap_squared': 0.9999999034353967, 'translation_rayleigh': -2.3434050724906254e-08, 'translation_residual': 0.00040401799797367695, 'translation_tangent_norm': 0.22189557842948032, 'initial_centroid': -3.035798986849722e-08, 'translation_force': -1.7803198124369921e-16, 'neutral_odd_fraction': 1.0, 'neutral_t32_rayleigh': 2.643591367102499e-08, 'neutral_t32_ritz_residual': 3.9474053894435294e-08}

Diagnostics only; nonlinear extension not executed.

Limitations:
- Frozen sampled v55 modes are local; no global stability certificate.
- Modal extrapolation is conditional on frozen eigenvalues and does not constitute nonlinear observation.
- Translation quotient is infinitesimal and path dependent, not exact global registration. Finite-domain symmetry breaking is not separated from discretization without new domains/grids.
- Extended precision uses double sparse factors and solves; discrepancy probes are not certified error bounds.
- Even branch suppresses every odd direction, not only translation.
- Finite numerical relaxation time is not physical time or proof of infinite-time exhaustion.
