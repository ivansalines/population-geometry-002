# V56 findings

Q=1269; parent manifest 748818c4a93aaad2f2e296b56d5d279412309b5b4048658b01ff4ec0f77a836c; pair (5, 6), eigenvalues [-0.2398354059638075, -0.2088110986034322].

Conditional crossings: {'t0_h0': 63.28701996063313, 't0_h0.2': 66.12617566019013, 't0_h0.1': 64.7066453269496, 't0_h0.05': 63.99684491816928, 't32_h0': 63.64189020786402, 't32_h0.2': 65.0613953920913, 't32_h0.1': 64.35166655703051, 't32_h0.05': 63.99678451932207}

Translation: {'neutral_index': 7, 'neutral_eigenvalue': 3.8919745298099384e-08, 'translation_overlap_squared': 0.9999999034353967, 'translation_rayleigh': -2.3434050724906254e-08, 'translation_residual': 0.00040401799797367695, 'translation_tangent_norm': 0.22189557842948032, 'initial_centroid': -3.035798986849722e-08, 'translation_force': -1.7803198124369921e-16, 'neutral_odd_fraction': 1.0, 'neutral_t32_rayleigh': 2.643591367102499e-08, 'neutral_t32_ritz_residual': 3.9474053894435294e-08}

       branch   dt crossing_interpolated first_three_probe_separated  initial_ratio  final_ratio  final_pair_amplitude
       double 0.05                  None                        None       0.374686     0.376992          2.451362e-11
even_extended 0.05                  None                        None       0.374686     0.376992          2.451363e-11
     extended 0.05                  None                        None       0.374686     0.376992          2.451362e-11
     extended 0.10                  None                        None       0.374686     0.376967          2.452030e-11

       branch   dt  initial_force  final_force         path   shape_path  translation_path  last_half_shape_path  half_sample_elapsed     shift_net  centroid_change  final_pair_ratio  final_pair_coverage  final_transverse_abs  final_pair_transverse_abs  final_transverse_arithmetic_probe  final_transverse_unsampled_action  final_transverse_sampled_action  max_charge_relative_error
       double 0.05   2.569133e-11 2.451368e-11 4.990186e-12 4.990186e-12      3.677351e-17          2.465825e-12                 32.1 -1.657244e-16    -1.808466e-16          0.376992             0.999995          8.419464e-11               2.510318e-13                       6.501940e-13                       8.419408e-11                     3.080635e-13               2.220446e-16
even_extended 0.05   2.569131e-11 2.451363e-11 4.990182e-12 4.990182e-12      4.348577e-33          2.465824e-12                 32.1  1.774548e-33    -6.560492e-22          0.376992             1.000000          2.542241e-13               2.510320e-13                       6.372876e-13                       4.015554e-14                     2.510327e-13               1.084202e-19
     extended 0.05   2.569133e-11 2.451362e-11 4.990182e-12 4.990182e-12      3.560550e-17          2.465824e-12                 32.1 -1.604606e-16    -1.604268e-16          0.376992             1.000000          2.543839e-13               2.510318e-13                       6.516354e-13                       4.115634e-14                     2.510325e-13               2.710505e-19
     extended 0.10   2.569133e-11 2.452030e-11 4.961924e-12 4.961924e-12      3.560608e-17          2.452030e-12                 32.1 -1.604632e-16    -1.604288e-16          0.376967             1.000000          2.545767e-13               2.510876e-13                       6.472114e-13                       4.200003e-14                     2.510883e-13               2.710505e-19

Limitations:
- Frozen sampled v55 modes are local; no global stability certificate.
- Modal extrapolation is conditional on frozen eigenvalues and does not constitute nonlinear observation.
- Translation quotient is infinitesimal and path dependent, not exact global registration. Finite-domain symmetry breaking is not separated from discretization without new domains/grids.
- Extended precision uses double sparse factors and solves; discrepancy probes are not certified error bounds.
- Even branch suppresses every odd direction, not only translation.
- Finite numerical relaxation time is not physical time or proof of infinite-time exhaustion.
