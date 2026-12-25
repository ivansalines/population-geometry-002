# v82 restricted-bank static illumination

{
  "classification": "FINITE_RADIAL_STATIC_RESTRICTED_BANK_ADJOINT_SELECTIVITY_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v74": "population_geometry_v74",
    "parent_v81": "population_geometry_v81",
    "out_dir": "population_geometry_selective_modal_mobility_adjoint_illumination_complement_invariance_v82_bundle/preflight/synthetic",
    "q": [
      216,
      1269
    ],
    "cases": [
      "close90",
      "base"
    ],
    "deltas": [
      0.036,
      0.018,
      0.009,
      0.006
    ],
    "self_test": true
  },
  "parent_v81": "761bdf444dfa584398ab2e00fdf53067018dd5dd1f70e676c7252d2c845efd22",
  "rows": {
    "folds": 2,
    "branch_checks": 192,
    "parent_replay": 624,
    "bank_matrices": 4752,
    "gram_matrices": 16632,
    "selection": 3960,
    "coefficients": 3960,
    "independent_checks": 24,
    "mesh_comparison": 990
  },
  "environment": {
    "python": "3.13.5",
    "numpy": "2.3.5",
    "scipy": "1.17.0"
  },
  "limitations": [
    "Static, fixed trace/multiplier and state, no physical feedback or time reversal.",
    "Six orthonormal weighted source modes per compact axial bump; separate source centers, no cross-center optimization.",
    "All radial modes in slice/whole/tail complement, visible null only modes 0..5.",
    "Ridge scale 1e-6 of largest complement Gram eigenvalue (with small floor); not exact minimum leakage without regularization.",
    "Tail norm outside source support over finite shell; whole includes support.",
    "Independent combination solves sampled at center 6,z=10, targets 0,2,5, maximum delta, orthogonal regular odd.",
    "Ratios near small denominators ill-conditioned; target_resolved is relative diagnostic not certificate. Gram quadratic forms near cancellation are not certified; directly solved combinations independently checked.",
    "Fixed radial resolution; axial reference/coarse comparison only."
  ]
}

## Descriptive selection medians
                                                           target_efficiency  slice_leakage  tail_leakage  whole_leakage
Q group     geometry  observable             method                                                                     
0 synthetic coarse    full_odd               adjoint                1.000000   1.601378e+03   1817.346385    1382.436661
                                             direct                 0.062967   2.338581e+01     15.850376      18.177972
                                             null_visible           0.001380   3.733894e-14      0.450675       0.595261
                                             slice_ridge            0.065851   7.013751e+00      6.861984       7.271733
                                             tail_ridge             0.060684   6.618816e+00      6.183920       6.559138
                      regular_odd            adjoint                1.000000   8.506263e+01     87.503071      85.872829
                                             direct                 0.126162   8.403902e+00      5.524384       5.738031
                                             null_visible           0.008689   5.029906e-15      0.439494       0.573710
                                             slice_ridge            0.185431   3.835771e-01      1.025978       1.189146
                                             tail_ridge             0.170909   7.612558e-01      0.586702       0.755941
                      regular_orthogonal_odd adjoint                1.000000   8.375139e+01     87.304507      84.796100
                                             direct                 0.126392   8.836091e+00      5.605478       5.671373
                                             null_visible           0.008524   4.343546e-15      0.498416       0.566271
                                             slice_ridge            0.181321   1.815140e-01      0.628530       0.754296
                                             tail_ridge             0.136451   6.052585e-01      0.362044       0.413129
            reference full_odd               adjoint                1.000000   1.605795e+03   1831.948328    1383.087598
                                             direct                 0.051837   3.104557e+01     22.559560      23.836801
                                             null_visible           0.000850   6.039975e-14      0.444015       0.591089
                                             slice_ridge            0.048633   7.886669e+00      7.710955       8.149518
                                             tail_ridge             0.045674   8.124211e+00      7.345475       7.730973
                      regular_odd            adjoint                1.000000   8.498256e+01     87.514852      85.716135
                                             direct                 0.127777   8.402541e+00      5.514182       5.719527
                                             null_visible           0.008735   5.381871e-15      0.429847       0.573083
                                             slice_ridge            0.186676   3.312989e-01      0.964873       1.127203
                                             tail_ridge             0.173250   7.216790e-01      0.531282       0.706292
                      regular_orthogonal_odd adjoint                1.000000   8.368615e+01     87.345604      84.729772
                                             direct                 0.128470   8.695596e+00      5.594151       5.657223
                                             null_visible           0.008575   5.702985e-15      0.511210       0.592631
                                             slice_ridge            0.181545   1.813209e-01      0.685942       0.804556
                                             tail_ridge             0.140244   7.084815e-01      0.360788       0.429251
