# V56 findings

Q=216; parent manifest 64d60d5c43b98578a631bc4ee9338eac3f3cba0ae2c0a694156667e209f2d915; pair (5, 3), eigenvalues [-0.08862552494166039, -0.1473633892642856].

Conditional crossings: {'t0_h0': None, 't0_h0.2': None, 't0_h0.1': None, 't0_h0.05': None, 't32_h0': None, 't32_h0.2': None, 't32_h0.1': None, 't32_h0.05': None}

Translation: {'neutral_index': 6, 'neutral_eigenvalue': 1.7955852439549558e-05, 'translation_overlap_squared': 0.99992887605462, 'translation_rayleigh': 3.170220738292437e-07, 'translation_residual': 0.007967337527095495, 'translation_tangent_norm': 0.15932722777208502, 'initial_centroid': 6.441282013176353e-09, 'translation_force': 1.8352481123977834e-14, 'neutral_odd_fraction': 1.0, 'neutral_t32_rayleigh': 1.7888828696832525e-05, 'neutral_t32_ritz_residual': 7.233243596998655e-08}

       branch   dt crossing_interpolated first_three_probe_separated  initial_ratio  final_ratio  final_pair_amplitude
       double 0.05                  None                        None       0.000068     0.000004          4.224861e-11
even_extended 0.05                  None                        None       0.000068     0.000004          4.224862e-11
     extended 0.05                  None                        None       0.000068     0.000004          4.224862e-11
     extended 0.10                  None                        None       0.000068     0.000004          4.264517e-11
     extended 0.20                  None                        None       0.000068     0.000004          4.344240e-11

       branch   dt  initial_force  final_force         path   shape_path  translation_path  last_half_shape_path  half_sample_elapsed     shift_net  centroid_change  final_pair_ratio  final_pair_coverage  final_transverse_abs  final_pair_transverse_abs  final_transverse_arithmetic_probe  final_transverse_unsampled_action  final_transverse_sampled_action  max_charge_relative_error
       double 0.05   2.946005e-09 4.224865e-11 3.276429e-08 3.276429e-08      8.813007e-13          3.504029e-09                 56.0  5.531387e-12     5.531982e-12          0.000004             0.999998          8.524964e-11               1.021879e-17                       4.891794e-13                       8.524958e-11                     1.064718e-13               2.220446e-16
even_extended 0.05   2.946005e-09 4.224862e-11 3.276429e-08 3.276429e-08      3.699160e-29          3.504029e-09                 56.0 -2.653296e-29    -2.004768e-20          0.000004             1.000000          4.226587e-14               1.024829e-17                       4.847112e-13                       4.226587e-14                     1.057839e-17               2.710505e-19
     extended 0.05   2.946005e-09 4.224862e-11 3.276429e-08 3.276429e-08      8.812966e-13          3.504029e-09                 56.0  5.531362e-12     5.531969e-12          0.000004             1.000000          4.177312e-14               1.024827e-17                       4.920392e-13                       4.174137e-14                     1.628316e-15               1.084202e-19
     extended 0.10   2.946005e-09 4.264518e-11 3.275981e-08 3.275981e-08      8.812970e-13          3.518193e-09                 56.0  5.531365e-12     5.531972e-12          0.000004             1.000000          4.105189e-14               1.051539e-17                       4.854442e-13                       4.101959e-14                     1.628317e-15               1.084202e-19
     extended 0.20   2.946005e-09 4.344240e-11 3.275082e-08 3.275082e-08      8.812978e-13          3.546407e-09                 56.0  5.531370e-12     5.531977e-12          0.000004             1.000000          4.210804e-14               1.106252e-17                       4.938865e-13                       4.207654e-14                     1.628321e-15               2.710505e-19

Limitations:
- Frozen sampled v55 modes are local; no global stability certificate.
- Modal extrapolation is conditional on frozen eigenvalues and does not constitute nonlinear observation.
- Translation quotient is infinitesimal and path dependent, not exact global registration. Finite-domain symmetry breaking is not separated from discretization without new domains/grids.
- Extended precision uses double sparse factors and solves; discrepancy probes are not certified error bounds.
- Even branch suppresses every odd direction, not only translation.
- Finite numerical relaxation time is not physical time or proof of infinite-time exhaustion.
