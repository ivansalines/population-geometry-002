# V75 Transverse breathing and coincidence

{
  "classification": "FINITE_RADIAL_FROZEN_TRACE_AFFINE_SOURCE_COINCIDENCE_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v74": "population_geometry_v74",
    "out_dir": "population_geometry_v75",
    "q": [
      216,
      1269
    ],
    "cases": [
      "close90",
      "base"
    ],
    "self_test": false,
    "synthetic_output": null
  },
  "parent_v74": "85e7024ea6f9817d0a070ce4617aab1dac68e4ebf9d45a165d1ba201999bbc04",
  "rows": {
    "folds": 4,
    "coincidence": 28,
    "roots": 224,
    "breathing": 108,
    "scaling_fits": 4,
    "source_coefficients": 504,
    "parent_breathing": 61
  },
  "environment": {
    "python": "3.13.18",
    "numpy": "2.4.1",
    "scipy": "1.17.1"
  },
  "limitations": [
    "Finite radial and axial h/4 shell; fixed trace/multiplier.",
    "Coincidence uses two adjustable source coefficients, not fixed injection.",
    "Root searches use the same numerical continuation model; not an independent discretization.",
    "Uncertainty proxies are not interval certificates.",
    "Coincident scalar zeros do not imply coincident states or hysteresis."
  ]
}

## Scaling
   Q   group   experiment  resolved_levels  lambda_exponent  expected_exponent  lambda_slope_prediction
 216 close90 frozen_trace                2              NaN                1.0                 3.826689
 216    base frozen_trace                2              NaN                1.0                 2.527311
1269 close90 frozen_trace                3         1.012842                1.0                -0.519897
1269    base frozen_trace                3         1.010137                1.0                -0.746643

## Coincidence
   Q   group   experiment  level  target_delta  lambda_star  injection_k  injection_ratio  lambda_prediction  lambda_uncertainty_proxy  injection_ratio_uncertainty_proxy  condition_scaled  force_norm  construction_residual  target_match_error  lambda_resolved  positive_injection  root_pair_available  verified_within_proxy  reversal_resolved  verified_width  verified_center_error  width_uncertainty_proxy     fd_center  fd_halfwidth
 216 close90 frozen_trace      0       0.03600     0.134297 1.242179e-03         0.958471           0.137761                  0.001303                           0.000133          1.376333    1.059018           2.040599e-14        1.297573e-15             True                True                 True                   True               True    8.116711e-09          -8.832866e-10             5.110679e-06 -6.514394e-04     -0.001967
 216 close90 frozen_trace      1       0.02400     0.090273 5.598874e-04         0.972027           0.091841                  0.003727                           0.000304          1.303292    1.065805           1.000009e-14        4.649059e-16             True                True                 True                   True               True    1.260513e-08          -4.423122e-09             7.597280e-06 -2.770379e-04     -0.001020
 216 close90 frozen_trace      2       0.01200     0.045518 1.419644e-04         0.985864           0.045920                  0.021895                           0.001230          1.209648    1.073046           2.460979e-14        1.210837e-15            False                True                 True                   True              False   -3.021877e-08          -1.569718e-08             1.507569e-05 -6.644641e-05     -0.000344
 216 close90 frozen_trace      3       0.00600     0.023126 3.574454e-05         0.992904           0.022960                  0.126247                           0.004952          1.145471    1.076797           2.332982e-15        8.933826e-16            False                True                 True                   True              False   -4.853870e-08          -2.829958e-10             2.998779e-05 -1.589509e-05     -0.000119
 216 close90 frozen_trace      4       0.00300     0.008604 8.967847e-06         0.996427           0.011480                  0.720937                           0.019888          1.100677    1.079274           4.655254e-15        3.304648e-16            False                True                 True                   True              False    1.165734e-07          -2.462366e-09             6.009912e-05 -4.007242e-06     -0.000043
 216 close90 frozen_trace      5       0.00150    -0.003876 2.246098e-06         0.998266           0.005740                  4.104197                           0.079844          1.071253    1.081431           3.086162e-14        5.009014e-16            False                True                 True                   True              False    8.432472e-08          -7.416882e-08             1.140879e-04 -4.515052e-06     -0.000017
 216 close90 frozen_trace      6       0.00075     0.065395 5.620935e-07         0.999277           0.002870                 23.505152                           0.312617          1.044674    1.069788           6.641905e-15        2.840610e-17            False                True                 True                   True              False   -7.668638e-07           1.142691e-07             2.116138e-04 -2.738897e-06     -0.000006
 216    base frozen_trace      0       0.03600     0.087187 1.223399e-03         0.943981           0.090983                  0.003189                           0.000700          1.412009    2.799416           4.575773e-15        7.008283e-16             True                True                 True                   True               True    7.837739e-10          -1.018469e-09             2.745376e-05 -1.558250e-03     -0.004321
 216    base frozen_trace      1       0.02400     0.058932 5.541689e-04         0.962099           0.060655                  0.009151                           0.001592          1.332395    2.835514           1.252934e-15        6.453171e-16             True                True                 True                   True              False    1.000814e-08          -1.410179e-09             4.043812e-05 -6.545115e-04     -0.002213
 216    base frozen_trace      2       0.01200     0.029847 1.412298e-04         0.980763           0.030328                  0.053932                           0.006440          1.229817    2.872744           1.019806e-14        1.120631e-15            False                True                 True                   True              False   -2.052779e-08           4.891500e-09             7.950108e-05 -1.550310e-04     -0.000737
 216    base frozen_trace      3       0.00600     0.014630 3.565071e-05         0.990298           0.015164                  0.311534                           0.025910          1.159229    2.892251           1.012928e-14        6.713380e-16            False                True                 True                   True              False    1.031014e-07           7.704460e-09             1.577857e-04 -3.754355e-05     -0.000253
 216    base frozen_trace      4       0.00300     0.006825 8.956025e-06         0.995114           0.007582                  1.780953                           0.103947          1.110567    2.902265           9.792942e-15        3.304648e-16            False                True                 True                   True              False   -3.676492e-08          -6.416846e-09             3.149541e-04 -8.666819e-06     -0.000088
 216    base frozen_trace      5       0.00150     0.002855 2.244468e-06         0.997542           0.003791                 10.126823                           0.416419          1.076107    2.907360           4.405885e-15        8.313662e-16            False                True                 True                   True              False   -6.830213e-08           4.681648e-08             6.229137e-04 -3.333819e-08     -0.000029
 216    base frozen_trace      6       0.00075    -0.007589 5.615521e-07         0.998315           0.001895                 57.842900                           1.672990          1.052316    2.920769           1.153943e-14        4.156831e-16            False                True                False                  False              False             NaN                    NaN                      NaN           NaN           NaN
1269 close90 frozen_trace      0       0.03600    -0.019114 1.267704e-03         0.978167          -0.018716                  0.000079                           0.000015          1.271934    6.377453           1.064289e-14        6.314393e-16             True                True                 True                   True               True    4.495794e-10          -4.008757e-10             5.557071e-07 -8.444848e-04     -0.003503
1269 close90 frozen_trace      1       0.02400    -0.012652 5.675458e-04         0.985323          -0.012478                  0.000219                           0.000034          1.219364    6.357702           8.548068e-15        3.538836e-16             True                True                 True                   True               True    5.258737e-10          -2.436530e-12             8.220275e-07 -3.734627e-04     -0.001880
1269 close90 frozen_trace      2       0.01200    -0.006280 1.429344e-04         0.992600          -0.006239                  0.001238                           0.000134          1.152164    6.338171           6.165793e-15        1.210837e-15             True                True                 True                   True               True   -1.578325e-09           3.033531e-10             1.620995e-06 -9.288262e-05     -0.000655
1269 close90 frozen_trace      3       0.00600    -0.003116 3.586628e-05         0.996285          -0.003119                  0.007003                           0.000534          1.105897    6.328449           4.526052e-15        5.499073e-16            False                True                 True                   True              False   -3.850990e-09           1.648222e-09             3.219456e-06 -2.315766e-05     -0.000230
1269 close90 frozen_trace      4       0.00300    -0.001519 8.983201e-06         0.998133          -0.001560                  0.039621                           0.002133          1.074016    6.323536           8.780465e-15        8.907805e-16            False                True                 True                   True              False   -1.198300e-08          -2.091562e-09             6.411892e-06 -5.833226e-06     -0.000081
1269 close90 frozen_trace      5       0.00150    -0.001327 2.247872e-06         0.999054          -0.000780                  0.224277                           0.008529          1.052037    6.322946           4.607729e-15        1.275455e-15            False                True                 True                   True              False    1.128390e-08          -6.451504e-09             1.278651e-05 -1.449140e-06     -0.000028
1269 close90 frozen_trace      6       0.00075    -0.001374 5.621765e-07         0.999425          -0.000390                  1.269212                           0.034112          1.038140    6.323089           2.809318e-15        1.936385e-16            False                True                 True                   True              False    8.963948e-09          -8.133022e-09             2.581822e-05  2.534857e-07     -0.000010
1269    base frozen_trace      0       0.03600    -0.027324 1.283239e-03         0.990154          -0.026879                  0.000120                           0.000022          1.234434   10.631083           1.494506e-14        1.033895e-15             True                True                 True                   True               True    3.718004e-11           5.868164e-10             8.189037e-07 -7.145310e-04     -0.003408
1269    base frozen_trace      1       0.02400    -0.018112 5.721907e-04         0.993387          -0.017919                  0.000330                           0.000050          1.189363   10.583384           7.506209e-15        6.453171e-16             True                True                 True                   True               True    1.887915e-09           7.263023e-10             1.217077e-06 -3.186905e-04     -0.001843
1269    base frozen_trace      2       0.01200    -0.009005 1.435203e-04         0.996669          -0.008960                  0.001863                           0.000200          1.131647   10.536163           1.324956e-14        3.434752e-16             True                True                 True                   True               True    1.787042e-09           1.062460e-09             2.411417e-06 -7.997007e-05     -0.000647
1269    base frozen_trace      3       0.00600    -0.004507 3.593949e-05         0.998319          -0.004480                  0.010529                           0.000798          1.091847   10.512813           1.960060e-14        7.823603e-16            False                True                 True                   True              False    1.142008e-10          -1.036887e-08             4.798033e-06 -1.996830e-05     -0.000228
1269    base frozen_trace      4       0.00300    -0.002256 8.992271e-06         0.999141          -0.002240                  0.059527                           0.003189          1.064306   10.501122           1.017206e-14        6.687359e-16            False                True                 True                   True              False    7.726243e-09          -5.895294e-09             9.598948e-06 -5.156517e-06     -0.000081
1269    base frozen_trace      5       0.00150    -0.001274 2.248877e-06         0.999501          -0.001120                  0.336696                           0.012747          1.045458   10.496019           2.497438e-14        5.681219e-17            False                True                 True                   True              False    1.723874e-08           2.285469e-08             1.921786e-05 -9.097125e-07     -0.000030
1269    base frozen_trace      6       0.00075    -0.005154 5.622465e-07         0.999549          -0.000560                  1.912385                           0.051076          1.032533   10.516188           4.872294e-15        6.945399e-16            False                True                 True                   True              False    6.155932e-08           1.051545e-07             3.826642e-05 -1.918103e-06     -0.000012
