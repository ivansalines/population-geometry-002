# V56 findings

Q=1269; parent manifest 748818c4a93aaad2f2e296b56d5d279412309b5b4048658b01ff4ec0f77a836c; pair (5, 6), eigenvalues [-0.2398354059638075, -0.2088110986034322].

Conditional crossings: {'t0_h0': 63.28701996063313, 't0_h0.2': 66.12617566019013, 't0_h0.1': 64.7066453269496, 't0_h0.05': 63.99684491816928, 't32_h0': 63.64189020786402, 't32_h0.2': 65.0613953920913, 't32_h0.1': 64.35166655703051, 't32_h0.05': 63.99678451932207}

Translation: {'neutral_index': 7, 'neutral_eigenvalue': 3.8919745298099384e-08, 'translation_overlap_squared': 0.9999999034353967, 'translation_rayleigh': -2.3434050724906254e-08, 'translation_residual': 0.00040401799797367695, 'translation_tangent_norm': 0.22189557842948032, 'initial_centroid': -3.035798986849722e-08, 'translation_force': -1.7803198124369921e-16, 'neutral_odd_fraction': 1.0000000000000002, 'neutral_t32_rayleigh': 2.6435913660115118e-08, 'neutral_t32_ritz_residual': 3.947405389492549e-08}

       branch   dt  crossing_interpolated  first_three_probe_separated  initial_ratio  final_ratio  final_pair_amplitude
       double 0.05              63.995935                          NaN       0.374686     1.609961          5.080397e-16
even_extended 0.05              63.996946                         64.4       0.374686     1.633931          4.939325e-16
     extended 0.05              63.996968                         64.4       0.374686     1.633933          4.939329e-16
     extended 0.10              64.355220                         64.4       0.374686     1.607748          5.222293e-16
     extended 0.20              65.069138                         65.2       0.374686     1.558252          5.825757e-16

       branch   dt  initial_force  final_force         path   shape_path  translation_path  last_half_shape_path  half_sample_elapsed     shift_net  centroid_change  final_pair_ratio  final_pair_coverage  final_transverse_abs  final_pair_transverse_abs  final_transverse_arithmetic_probe  final_transverse_unsampled_action  final_transverse_sampled_action  max_charge_relative_error
       double 0.05   2.569133e-11 5.291768e-14 1.093586e-10 1.093585e-10      8.485142e-15          4.469972e-13                 56.0 -3.823935e-14    -3.826823e-14          1.609961             0.000092          2.015603e-11               7.064508e-18                       2.199234e-13                       2.013961e-11                     8.133180e-13               4.440892e-16
even_extended 0.05   2.569131e-11 4.946654e-16 1.093516e-10 1.093516e-10      8.272025e-32          4.402576e-13                 56.0  4.207787e-32    -4.549002e-21          1.633931             0.997039          4.210412e-14               6.822903e-18                       2.199596e-13                       4.204518e-14                     2.227130e-15               2.710505e-19
     extended 0.05   2.569133e-11 5.256978e-16 1.093517e-10 1.093516e-10      8.545550e-15          4.402575e-13                 56.0 -3.851158e-14    -3.850104e-14          1.633933             0.882802          4.149677e-14               6.822904e-18                       2.221044e-13                       4.144777e-14                     2.015928e-15               2.710505e-19
     extended 0.10   2.569133e-11 5.523869e-16 1.093499e-10 1.093498e-10      8.545557e-15          4.536435e-13                 56.0 -3.851162e-14    -3.850107e-14          1.607748             0.893791          4.180061e-14               7.266244e-18                       2.213523e-13                       4.175459e-14                     1.960943e-15               2.710505e-19
     extended 0.20   2.569133e-11 6.097398e-16 1.093464e-10 1.093462e-10      8.545554e-15          4.810533e-13                 56.0 -3.851160e-14    -3.850106e-14          1.558252             0.912884          4.134967e-14               8.215470e-18                       2.212559e-13                       4.131344e-14                     1.730611e-15               2.710505e-19

Limitations:
- Frozen sampled v55 modes are local; no global stability certificate.
- Modal extrapolation is conditional on frozen eigenvalues and does not constitute nonlinear observation.
- Translation quotient is infinitesimal and path dependent, not exact global registration. Finite-domain symmetry breaking is not separated from discretization without new domains/grids.
- Extended precision uses double sparse factors and solves; discrepancy probes are not certified error bounds.
- Even branch suppresses every odd direction, not only translation.
- Finite numerical relaxation time is not physical time or proof of infinite-time exhaustion.
