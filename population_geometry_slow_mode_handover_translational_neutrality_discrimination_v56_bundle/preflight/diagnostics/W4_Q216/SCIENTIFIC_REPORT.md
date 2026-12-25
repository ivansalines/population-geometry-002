# V56 findings

Q=216; parent manifest 64d60d5c43b98578a631bc4ee9338eac3f3cba0ae2c0a694156667e209f2d915; pair (5, 3), eigenvalues [-0.08862552494166039, -0.1473633892642856].

Conditional crossings: {'t0_h0': None, 't0_h0.2': None, 't0_h0.1': None, 't0_h0.05': None, 't32_h0': None, 't32_h0.2': None, 't32_h0.1': None, 't32_h0.05': None}

Translation: {'neutral_index': 6, 'neutral_eigenvalue': 1.7955852439549558e-05, 'translation_overlap_squared': 0.99992887605462, 'translation_rayleigh': 3.170220738292437e-07, 'translation_residual': 0.007967337527095495, 'translation_tangent_norm': 0.15932722777208502, 'initial_centroid': 6.441282013176353e-09, 'translation_force': 1.8352481123977834e-14, 'neutral_odd_fraction': 1.0000000000000002, 'neutral_t32_rayleigh': 1.788882869684406e-05, 'neutral_t32_ritz_residual': 7.233243599945294e-08}

Diagnostics only; nonlinear extension not executed.

Limitations:
- Frozen sampled v55 modes are local; no global stability certificate.
- Modal extrapolation is conditional on frozen eigenvalues and does not constitute nonlinear observation.
- Translation quotient is infinitesimal and path dependent, not exact global registration. Finite-domain symmetry breaking is not separated from discretization without new domains/grids.
- Extended precision uses double sparse factors and solves; discrepancy probes are not certified error bounds.
- Even branch suppresses every odd direction, not only translation.
- Finite numerical relaxation time is not physical time or proof of infinite-time exhaustion.
