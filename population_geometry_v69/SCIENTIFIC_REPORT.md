# V69 dual drift and compensation

{
  "classification": "FINITE_SHELL_DUAL_DRIFT_AND_FIXED_COMPENSATION_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v66": "population_geometry_v66",
    "parent_v67": "population_geometry_v67",
    "parent_v68": "population_geometry_v68",
    "out_dir": "population_geometry_v69",
    "q": [
      216,
      1269
    ],
    "cases": [
      "close90",
      "close75",
      "close60",
      "close50",
      "close40",
      "close25",
      "base",
      "axial2"
    ],
    "shell_lengths": [
      40.0,
      50.0
    ],
    "deltas": [
      0.01,
      0.001,
      0.0001,
      1e-05,
      1e-06
    ],
    "epsilons": [
      -0.01,
      -0.001,
      -0.0001,
      0.0,
      0.0001,
      0.001,
      0.01
    ],
    "self_test": false
  },
  "parent_v68": "a0a0b7bb8baa109926bf96b4c2c85a3c1a41677761e21a8b3be9b2c7a1750f66",
  "parent_v67": "1d174f41da83b66f992c47e22fe3030b454eaa98441bce2930c9fdfd618a75ac",
  "parent_v66": "0341b7baf0492428aa75ecb068f635113ec4245a93cd9ba3b96b0fb42dc5f746",
  "parent_v58": "cdd18e37820875d2cfb7751773f071bdc7fb53b6e0afe4b05dd26f941f4fb445",
  "environment": {
    "python": "3.13.18",
    "numpy": "2.4.1",
    "scipy": "1.17.1"
  },
  "rows": {
    "fold_derivatives": 32,
    "dual_drift": 320,
    "fixed_responses": 1920,
    "leakage": 6720,
    "sheet_symmetry": 160
  },
  "max_reconstruction": 2.69022101794936e-08,
  "max_superposition_residual": 1.9950769321919887e-11,
  "limitations": [
    "Fixed multiplier, finite weighted exterior; no global equilibrium stability claim.",
    "Double-dark constructed from computed dual and its derivative; finite precision and fold location limit asymptotic tests.",
    "Leakage response uses exact linear superposition, with independent direct solves for signed extreme fixed errors; not finite nonlinear perturbation robustness.",
    "Translation sign convention is relative to amplitude at the fold, not independent proof of a physical orientation."
  ]
}

## Minimum sampled distance by source

                           pole_gain               regular_gain             full_gain             pole_limit_error           full_limit_error          
                                 min           max          min       max         min         max              min       max              min       max
Q    source                                                                                                                                            
216  amplitude          7.283196e+02  7.458313e+02     1.123529  1.126670  728.565368  745.575066              NaN       NaN              NaN       NaN
     double_dark        8.840296e-08  1.312964e-06     1.000047  1.000082    1.000047    1.000082     8.840296e-08  0.000001         0.000002  0.000004
     fold_dark          1.233619e-01  1.394636e-01     1.217764  1.237669    1.200872    1.222796     3.986218e-05  0.000045         0.000333  0.000337
     moving_dark        1.951680e-15  1.521358e-13     1.217744  1.237686    1.217744    1.237686              NaN       NaN              NaN       NaN
     paired_fixed       1.723333e-02  2.933381e-02     1.224873  1.233813    1.223115    1.230763     5.168665e-06  0.000009         0.000266  0.000277
     translation_fixed  7.300985e+02  7.512526e+02     1.124023  1.129370  730.346115  750.989772              NaN       NaN              NaN       NaN
1269 amplitude          8.236236e+02  8.615131e+02     1.206561  1.221487  823.746885  861.392157              NaN       NaN              NaN       NaN
     double_dark        7.177995e-09  5.873961e-06     1.000069  1.000121    1.000069    1.000121     7.177995e-09  0.000006         0.000003  0.000007
     fold_dark          2.554621e-01  2.929008e-01     1.236418  1.301561    1.237747    1.299209     1.311224e-04  0.000156         0.000341  0.000364
     moving_dark        6.777232e-16  9.740447e-14     1.236399  1.301578    1.236399    1.301578              NaN       NaN              NaN       NaN
     paired_fixed       6.691766e-02  1.094811e-01     1.339119  1.349402    1.336385    1.346599     5.011651e-05  0.000079         0.000369  0.000379
     translation_fixed  8.264154e+02  8.677980e+02     1.205378  1.220479  826.539630  867.672237              NaN       NaN              NaN       NaN

## Central derivative and sheet agreement

     central_dual_derivative_error               central_gap_derivative_error               fold_dark_pole_sheet_difference          
                               min           max                          min           max                             min       max
Q                                                                                                                                    
216                   5.554442e-07  1.011821e-06                 2.311106e-07  8.043356e-07                        0.000080  0.000089
1269                  8.061373e-07  9.004991e-07                 2.811961e-07  7.148014e-07                        0.000262  0.000311
