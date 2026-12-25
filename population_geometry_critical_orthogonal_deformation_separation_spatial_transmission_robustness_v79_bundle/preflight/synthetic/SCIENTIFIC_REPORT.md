# V79 static deformation robustness

{
  "classification": "FINITE_RADIAL_FROZEN_TRACE_STATIC_ORTHOGONAL_TRANSMISSION_DIAGNOSTIC_ONLY",
  "synthetic": true,
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v74": "population_geometry_v74",
    "parent_v76": "population_geometry_v76",
    "parent_v77": "population_geometry_v77",
    "parent_v78": "population_geometry_v78",
    "out_dir": "population_geometry_v79",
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
    "self_test": true,
    "synthetic_output": "preflight/synthetic"
  },
  "synthetic_design": {
    "deltas": [
      0.036,
      0.024,
      0.012
    ],
    "geometries": {
      "reference": [
        0.1,
        12.0
      ],
      "coarse": [
        0.2,
        12.0
      ],
      "longer": [
        0.1,
        16.0
      ]
    }
  },
  "parent_v77": "07e5e512560cc9101884796da36bab039c1f8a9f9af9ade699d151493154ec92",
  "parent_v78": "4c88ac287c1ba300afcc8f163fc9cf2c6cb63f5a4a625a07728857c14cbe522a",
  "rows": {
    "folds": 1,
    "branch_checks": 6,
    "parity_profiles": 24,
    "axial_profiles": 2880,
    "radial_channels": 144,
    "spatial_bands": 168,
    "scaling_fits": 48,
    "root_field_checks": 12,
    "geometry_attribution": 6,
    "root_spatial": 192,
    "root_radial": 144,
    "robustness_folds": 3,
    "body_checks": 36,
    "body_robustness": 216,
    "body_spatial": 1728,
    "body_radial": 1296,
    "parent_replay": 42,
    "robustness_ratios": 216
  },
  "environment": {
    "python": "3.13.5",
    "numpy": "2.3.5",
    "scipy": "1.17.0"
  },
  "limitations": [
    "Static, not causal propagation. Root attribution is reference grid only.",
    "Fixed tangent v77 counterfactual is algebraic, not a new physical solution.",
    "Body source support is varied on reference grid; h/2 coarsening and +10 length use original support only. No radial refinement.",
    "Original source coefficients are fixed and not re-darkened on altered domains.",
    "Common observation plane z>10; squared norm is not energy. Inherited root resolution flags are proxies."
  ]
}

## Attribution
 Q     group   experiment  level  target_delta parity  center_resolved  halfwidth_resolved  orthogonal_norm  center_fraction  width_fraction  signed_cross_fraction  quadratic_closure  leading_orthogonal_vector_relative_error  leading_error  corrected_error  without_mixed_error   mixed_norm  mixed_relative_to_actual  center_correction_norm  width_correction_norm
 0 synthetic frozen_trace      0         0.036   even             True                True         0.001591         0.488738        0.126253               0.385009       8.362115e-17                                       NaN       0.000179     1.410996e-05         3.148973e-05 1.762062e-05                  0.011073            1.117926e-04               0.000063
 0 synthetic frozen_trace      0         0.036    odd             True                True         0.003675         0.002344        0.925466               0.072190       1.254336e-16                                  0.204406       0.000441     3.546120e-05         3.773156e-05 2.818159e-06                  0.000767            1.787958e-05               0.000392
 0 synthetic frozen_trace      1         0.024   even            False                True         0.000676         0.490855        0.125471               0.383674       1.158272e-16                                       NaN       0.000051     2.717061e-06         7.862750e-06 5.200433e-06                  0.007692            3.299372e-05               0.000018
 0 synthetic frozen_trace      1         0.024    odd            False                True         0.001884         0.001076        0.949503               0.049420       3.729875e-17                                  0.131788       0.000153     8.239886e-06         8.782227e-06 6.784757e-07                  0.000360            4.304534e-06               0.000142
 0 synthetic frozen_trace      2         0.012   even            False               False         0.000162         0.493105        0.124623               0.382272       3.797265e-16                                       NaN       0.000006     2.018633e-07         8.460607e-07 6.474990e-07                  0.004005            4.108005e-06               0.000002
 0 synthetic frozen_trace      2         0.012    odd            False               False         0.000627         0.000278        0.974339               0.025382       1.260674e-16                                  0.063794       0.000026     7.185364e-07         7.659142e-07 5.967120e-08                  0.000095            3.785791e-07               0.000025

## Robustness
 Q     group   experiment  target_delta observable parity  component  geometry   source   gain_ratio  common_far_gain_ratio  far_fraction_difference  common_far_fraction_difference
 0 synthetic frozen_trace         0.036       full   even      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.036       full   even orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.036       full    odd      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.036       full    odd orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.036    regular   even      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.036    regular   even orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.036    regular    odd      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.036    regular    odd orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.036       pole   even      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.036       pole   even orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.036       pole    odd      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.036       pole    odd orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.036       full   even      total reference   narrow 5.902889e-01           2.323400e-01                 0.079169                       -0.001241
 0 synthetic frozen_trace         0.036       full   even orthogonal reference   narrow 5.903015e-01           2.314049e-01                 0.079162                       -0.001239
 0 synthetic frozen_trace         0.036       full    odd      total reference   narrow 2.092056e+00           5.265051e+00                 0.661586                        0.041960
 0 synthetic frozen_trace         0.036       full    odd orthogonal reference   narrow 4.877262e-01           8.674462e-01                 0.350126                        0.017878
 0 synthetic frozen_trace         0.036    regular   even      total reference   narrow 5.902906e-01           2.324539e-01                 0.079174                       -0.001241
 0 synthetic frozen_trace         0.036    regular   even orthogonal reference   narrow 5.903011e-01           2.313110e-01                 0.079162                       -0.001240
 0 synthetic frozen_trace         0.036    regular    odd      total reference   narrow 4.937630e-01           7.110643e-01                 0.316288                        0.008448
 0 synthetic frozen_trace         0.036    regular    odd orthogonal reference   narrow 4.887680e-01           8.505953e-01                 0.347953                        0.016765
 0 synthetic frozen_trace         0.036       pole   even      total reference   narrow 8.911266e+03           1.647082e+03                 0.211236                       -0.039223
 0 synthetic frozen_trace         0.036       pole   even orthogonal reference   narrow 1.520541e+05           1.321808e+05                 0.109260                       -0.036501
 0 synthetic frozen_trace         0.036       pole    odd      total reference   narrow 2.045695e+05           1.539008e+05                 0.445400                       -0.028543
 0 synthetic frozen_trace         0.036       pole    odd orthogonal reference   narrow 3.518820e+03           2.274857e+03                 0.037832                       -0.069192
 0 synthetic frozen_trace         0.036       full   even      total reference  shifted 1.084851e+00           2.683898e+00                -0.002911                        0.007518
 0 synthetic frozen_trace         0.036       full   even orthogonal reference  shifted 1.084568e+00           2.680723e+00                -0.002941                        0.007483
 0 synthetic frozen_trace         0.036       full    odd      total reference  shifted 2.831371e+00           5.132862e+00                -0.027020                        0.017987
 0 synthetic frozen_trace         0.036       full    odd orthogonal reference  shifted 2.794759e+00           5.857394e+00                -0.017282                        0.028038
 0 synthetic frozen_trace         0.036    regular   even      total reference  shifted 1.084894e+00           2.684599e+00                -0.002907                        0.007522
 0 synthetic frozen_trace         0.036    regular   even orthogonal reference  shifted 1.084569e+00           2.680729e+00                -0.002941                        0.007483
 0 synthetic frozen_trace         0.036    regular    odd      total reference  shifted 2.813368e+00           6.325700e+00                -0.013103                        0.031904
 0 synthetic frozen_trace         0.036    regular    odd orthogonal reference  shifted 2.818596e+00           6.040788e+00                -0.015623                        0.029697
 0 synthetic frozen_trace         0.036       pole   even      total reference  shifted 2.796568e+04           2.880955e+04                -0.105053                        0.002488
 0 synthetic frozen_trace         0.036       pole   even orthogonal reference  shifted 4.890339e+04           4.639604e+04                -0.265187                       -0.014927
 0 synthetic frozen_trace         0.036       pole    odd      total reference  shifted 5.563473e+04           4.924949e+04                -0.174880                       -0.014229
 0 synthetic frozen_trace         0.036       pole    odd orthogonal reference  shifted 2.883212e+04           2.931242e+04                -0.210639                        0.003994
 0 synthetic frozen_trace         0.036       full   even      total reference    broad 1.124521e+00           1.916760e+00                -0.007631                        0.002798
 0 synthetic frozen_trace         0.036       full   even orthogonal reference    broad 1.124498e+00           1.918535e+00                -0.007625                        0.002799
 0 synthetic frozen_trace         0.036       full    odd      total reference    broad 4.073431e+00           9.517660e+00                -0.009926                        0.035081
 0 synthetic frozen_trace         0.036       full    odd orthogonal reference    broad 1.187268e+00           1.873022e+00                -0.033016                        0.012304
 0 synthetic frozen_trace         0.036    regular   even      total reference    broad 1.124514e+00           1.916747e+00                -0.007631                        0.002798
 0 synthetic frozen_trace         0.036    regular   even orthogonal reference    broad 1.124496e+00           1.918477e+00                -0.007625                        0.002798
 0 synthetic frozen_trace         0.036    regular    odd      total reference    broad 1.182765e+00           1.910041e+00                -0.032358                        0.012649
 0 synthetic frozen_trace         0.036    regular    odd orthogonal reference    broad 1.184940e+00           1.834100e+00                -0.033784                        0.011536
 0 synthetic frozen_trace         0.036       pole   even      total reference    broad 9.955107e+03           4.608987e+03                -0.139446                       -0.031906
 0 synthetic frozen_trace         0.036       pole   even orthogonal reference    broad 2.800220e+05           2.444328e+05                -0.285823                       -0.035563
 0 synthetic frozen_trace         0.036       pole    odd      total reference    broad 3.741553e+05           2.833970e+05                -0.188685                       -0.028035
 0 synthetic frozen_trace         0.036       pole    odd orthogonal reference    broad 7.500305e+03           1.137255e+04                -0.060203                        0.154429
 0 synthetic frozen_trace         0.024       full   even      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.024       full   even orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.024       full    odd      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.024       full    odd orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.024    regular   even      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.024    regular   even orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.024    regular    odd      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.024    regular    odd orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.024       pole   even      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.024       pole   even orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.024       pole    odd      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.024       pole    odd orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.024       full   even      total reference   narrow 5.903740e-01           2.324379e-01                 0.079222                       -0.001241
 0 synthetic frozen_trace         0.024       full   even orthogonal reference   narrow 5.903867e-01           2.315105e-01                 0.079215                       -0.001239
 0 synthetic frozen_trace         0.024       full    odd      total reference   narrow 3.129146e+00           7.558296e+00                 0.651734                        0.037796
 0 synthetic frozen_trace         0.024       full    odd orthogonal reference   narrow 4.890249e-01           8.543212e-01                 0.348211                        0.016846
 0 synthetic frozen_trace         0.024    regular   even      total reference   narrow 5.903757e-01           2.325495e-01                 0.079227                       -0.001240
 0 synthetic frozen_trace         0.024    regular   even orthogonal reference   narrow 5.903862e-01           2.314188e-01                 0.079215                       -0.001239
 0 synthetic frozen_trace         0.024    regular    odd      total reference   narrow 4.948004e-01           6.996430e-01                 0.315399                        0.007813
 0 synthetic frozen_trace         0.024    regular    odd orthogonal reference   narrow 4.900263e-01           8.371009e-01                 0.346072                        0.015748
 0 synthetic frozen_trace         0.024       pole   even      total reference   narrow 2.039032e+04           3.734054e+03                 0.212709                       -0.038042
 0 synthetic frozen_trace         0.024       pole   even orthogonal reference   narrow 5.247161e+05           4.574366e+05                 0.111627                       -0.035490
 0 synthetic frozen_trace         0.024       pole    odd      total reference   narrow 7.010228e+05           5.311147e+05                 0.449099                       -0.027555
 0 synthetic frozen_trace         0.024       pole    odd orthogonal reference   narrow 8.149236e+03           5.486433e+03                 0.049840                       -0.063631
 0 synthetic frozen_trace         0.024       full   even      total reference  shifted 1.084692e+00           2.683053e+00                -0.002913                        0.007515
 0 synthetic frozen_trace         0.024       full   even orthogonal reference  shifted 1.084405e+00           2.679888e+00                -0.002943                        0.007480
 0 synthetic frozen_trace         0.024       full    odd      total reference  shifted 2.873605e+00           4.858191e+00                -0.030271                        0.014528
 0 synthetic frozen_trace         0.024       full    odd orthogonal reference  shifted 2.807167e+00           5.828498e+00                -0.017927                        0.027183
 0 synthetic frozen_trace         0.024    regular   even      total reference  shifted 1.084734e+00           2.683739e+00                -0.002909                        0.007519
 0 synthetic frozen_trace         0.024    regular   even orthogonal reference  shifted 1.084405e+00           2.679892e+00                -0.002943                        0.007480
 0 synthetic frozen_trace         0.024    regular    odd      total reference  shifted 2.825420e+00           6.319510e+00                -0.013506                        0.031293
 0 synthetic frozen_trace         0.024    regular    odd orthogonal reference  shifted 2.830128e+00           6.005241e+00                -0.016355                        0.028755
 0 synthetic frozen_trace         0.024       pole   even      total reference  shifted 6.360686e+04           6.568808e+04                -0.102323                        0.002618
 0 synthetic frozen_trace         0.024       pole   even orthogonal reference  shifted 1.398535e+05           1.306679e+05                -0.267639                       -0.018787
 0 synthetic frozen_trace         0.024       pole    odd      total reference  shifted 1.642504e+05           1.410465e+05                -0.175698                       -0.016985
 0 synthetic frozen_trace         0.024       pole    odd orthogonal reference  shifted 6.574177e+04           6.695504e+04                -0.207455                        0.004335
 0 synthetic frozen_trace         0.024       full   even      total reference    broad 1.124408e+00           1.916335e+00                -0.007632                        0.002796
 0 synthetic frozen_trace         0.024       full   even orthogonal reference    broad 1.124386e+00           1.918100e+00                -0.007625                        0.002797
 0 synthetic frozen_trace         0.024       full    odd      total reference    broad 5.941062e+00           1.365617e+01                -0.011310                        0.033489
 0 synthetic frozen_trace         0.024       full    odd orthogonal reference    broad 1.184572e+00           1.859064e+00                -0.033098                        0.012011
 0 synthetic frozen_trace         0.024    regular   even      total reference    broad 1.124402e+00           1.916322e+00                -0.007632                        0.002796
 0 synthetic frozen_trace         0.024    regular   even orthogonal reference    broad 1.124384e+00           1.918043e+00                -0.007626                        0.002797
 0 synthetic frozen_trace         0.024    regular    odd      total reference    broad 1.180164e+00           1.896714e+00                -0.032423                        0.012376
 0 synthetic frozen_trace         0.024    regular    odd orthogonal reference    broad 1.182295e+00           1.821021e+00                -0.033843                        0.011267
 0 synthetic frozen_trace         0.024       pole   even      total reference    broad 2.274259e+04           1.082723e+04                -0.135382                       -0.030441
 0 synthetic frozen_trace         0.024       pole   even orthogonal reference    broad 9.631461e+05           8.419462e+05                -0.283727                       -0.034874
 0 synthetic frozen_trace         0.024       pole    odd      total reference    broad 1.280949e+06           9.748249e+05                -0.185935                       -0.027222
 0 synthetic frozen_trace         0.024       pole    odd orthogonal reference    broad 1.753798e+04           2.681206e+04                -0.056160                        0.155630
 0 synthetic frozen_trace         0.012       full   even      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.012       full   even orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.012       full    odd      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.012       full    odd orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.012    regular   even      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.012    regular   even orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.012    regular    odd      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.012    regular    odd orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.012       pole   even      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.012       pole   even orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.012       pole    odd      total reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.012       pole    odd orthogonal reference original 1.000000e+00           1.000000e+00                 0.000000                        0.000000
 0 synthetic frozen_trace         0.012       full   even      total reference   narrow 5.904591e-01           2.325368e-01                 0.079275                       -0.001240
 0 synthetic frozen_trace         0.012       full   even orthogonal reference   narrow 5.904718e-01           2.316171e-01                 0.079267                       -0.001239
 0 synthetic frozen_trace         0.012       full    odd      total reference   narrow 6.275858e+00           1.446489e+01                 0.638275                        0.033508
 0 synthetic frozen_trace         0.012       full    odd orthogonal reference   narrow 4.903611e-01           8.414623e-01                 0.346364                        0.015862
 0 synthetic frozen_trace         0.012    regular   even      total reference   narrow 5.904609e-01           2.326460e-01                 0.079279                       -0.001240
 0 synthetic frozen_trace         0.012    regular   even orthogonal reference   narrow 5.904714e-01           2.315275e-01                 0.079268                       -0.001239
 0 synthetic frozen_trace         0.012    regular    odd      total reference   narrow 4.958922e-01           6.884167e-01                 0.314542                        0.007205
 0 synthetic frozen_trace         0.012    regular    odd orthogonal reference   narrow 4.913243e-01           8.238927e-01                 0.344261                        0.014779
 0 synthetic frozen_trace         0.012       pole   even      total reference   narrow 8.295197e+04           1.505684e+04                 0.214170                       -0.036880
 0 synthetic frozen_trace         0.012       pole   even orthogonal reference   narrow 4.290589e+06           3.751055e+06                 0.113968                       -0.034494
 0 synthetic frozen_trace         0.012       pole    odd      total reference   narrow 5.692505e+06           4.343010e+06                 0.452728                       -0.026589
 0 synthetic frozen_trace         0.012       pole    odd orthogonal reference   narrow 3.357117e+04           2.350126e+04                 0.061950                       -0.058068
 0 synthetic frozen_trace         0.012       full   even      total reference  shifted 1.084532e+00           2.682204e+00                -0.002916                        0.007512
 0 synthetic frozen_trace         0.012       full   even orthogonal reference  shifted 1.084242e+00           2.679051e+00                -0.002946                        0.007477
 0 synthetic frozen_trace         0.012       full    odd      total reference  shifted 3.033162e+00           4.118708e+00                -0.038037                        0.006557
 0 synthetic frozen_trace         0.012       full    odd orthogonal reference  shifted 2.819554e+00           5.799043e+00                -0.018556                        0.026347
 0 synthetic frozen_trace         0.012    regular   even      total reference  shifted 1.084575e+00           2.682874e+00                -0.002912                        0.007516
 0 synthetic frozen_trace         0.012    regular   even orthogonal reference  shifted 1.084242e+00           2.679053e+00                -0.002946                        0.007477
 0 synthetic frozen_trace         0.012    regular    odd      total reference  shifted 2.837561e+00           6.312369e+00                -0.013911                        0.030683
 0 synthetic frozen_trace         0.012    regular    odd orthogonal reference  shifted 2.841660e+00           5.969269e+00                -0.017067                        0.027836
 0 synthetic frozen_trace         0.012       pole   even      total reference  shifted 2.571831e+05           2.662881e+05                -0.099618                        0.002748
 0 synthetic frozen_trace         0.012       pole   even orthogonal reference  shifted 9.138360e+05           8.340295e+05                -0.271887                       -0.024447
 0 synthetic frozen_trace         0.012       pole    odd      total reference  shifted 1.123083e+06           9.232486e+05                -0.177418                       -0.020627
 0 synthetic frozen_trace         0.012       pole    odd orthogonal reference  shifted 2.665132e+05           2.719535e+05                -0.204188                        0.004696
 0 synthetic frozen_trace         0.012       full   even      total reference    broad 1.124296e+00           1.915909e+00                -0.007632                        0.002795
 0 synthetic frozen_trace         0.012       full   even orthogonal reference    broad 1.124274e+00           1.917664e+00                -0.007626                        0.002796
 0 synthetic frozen_trace         0.012       full    odd      total reference    broad 1.165457e+01           2.620484e+01                -0.013081                        0.031513
 0 synthetic frozen_trace         0.012       full    odd orthogonal reference    broad 1.181972e+00           1.845585e+00                -0.033172                        0.011730
 0 synthetic frozen_trace         0.012    regular   even      total reference    broad 1.124290e+00           1.915897e+00                -0.007632                        0.002795
 0 synthetic frozen_trace         0.012    regular   even orthogonal reference    broad 1.124271e+00           1.917607e+00                -0.007626                        0.002796
 0 synthetic frozen_trace         0.012    regular    odd      total reference    broad 1.177658e+00           1.883732e+00                -0.032483                        0.012111
 0 synthetic frozen_trace         0.012    regular    odd orthogonal reference    broad 1.179745e+00           1.808424e+00                -0.033893                        0.011010
 0 synthetic frozen_trace         0.012       pole   even      total reference    broad 9.237469e+04           4.520658e+04                -0.131369                       -0.029003
 0 synthetic frozen_trace         0.012       pole   even orthogonal reference    broad 7.850087e+06           6.872232e+06                -0.281631                       -0.034191
 0 synthetic frozen_trace         0.012       pole    odd      total reference    broad 1.039171e+07           7.945700e+06                -0.183217                       -0.026426
 0 synthetic frozen_trace         0.012       pole    odd orthogonal reference    broad 7.290929e+04           1.124141e+05                -0.052053                        0.156832
 0 synthetic frozen_trace         0.036       full   even      total    coarse original 1.006631e+00           9.818060e-01                -0.000589                       -0.000072
 0 synthetic frozen_trace         0.036       full   even orthogonal    coarse original 1.006631e+00           9.817780e-01                -0.000589                       -0.000071
 0 synthetic frozen_trace         0.036       full    odd      total    coarse original 1.014921e+00           9.837888e-01                -0.002069                       -0.000475
 0 synthetic frozen_trace         0.036       full    odd orthogonal    coarse original 1.007864e+00           9.806687e-01                -0.002418                       -0.000440
 0 synthetic frozen_trace         0.036    regular   even      total    coarse original 1.006631e+00           9.818042e-01                -0.000589                       -0.000072
 0 synthetic frozen_trace         0.036    regular   even orthogonal    coarse original 1.006631e+00           9.817777e-01                -0.000589                       -0.000071
 0 synthetic frozen_trace         0.036    regular    odd      total    coarse original 1.007743e+00           9.829085e-01                -0.002264                       -0.000383
 0 synthetic frozen_trace         0.036    regular    odd orthogonal    coarse original 1.007851e+00           9.808429e-01                -0.002412                       -0.000437
 0 synthetic frozen_trace         0.036       pole   even      total    coarse original 2.825423e+02           3.607229e+01                -0.140504                       -0.039949
 0 synthetic frozen_trace         0.036       pole   even orthogonal    coarse original 5.147039e+03           4.432683e+03                -0.083405                       -0.038593
 0 synthetic frozen_trace         0.036       pole    odd      total    coarse original 6.900194e+03           5.129896e+03                -0.092044                       -0.029416
 0 synthetic frozen_trace         0.036       pole    odd orthogonal    coarse original 1.125077e+02           9.703535e+01                -0.182906                       -0.030448
 0 synthetic frozen_trace         0.024       full   even      total    coarse original 1.006631e+00           9.818061e-01                -0.000589                       -0.000072
 0 synthetic frozen_trace         0.024       full   even orthogonal    coarse original 1.006631e+00           9.817779e-01                -0.000589                       -0.000071
 0 synthetic frozen_trace         0.024       full    odd      total    coarse original 1.020323e+00           9.935311e-01                -0.001651                       -0.000405
 0 synthetic frozen_trace         0.024       full    odd orthogonal    coarse original 1.007870e+00           9.807119e-01                -0.002406                       -0.000436
 0 synthetic frozen_trace         0.024    regular   even      total    coarse original 1.006631e+00           9.818043e-01                -0.000589                       -0.000072
 0 synthetic frozen_trace         0.024    regular   even orthogonal    coarse original 1.006631e+00           9.817776e-01                -0.000589                       -0.000071
 0 synthetic frozen_trace         0.024    regular    odd      total    coarse original 1.007753e+00           9.829220e-01                -0.002255                       -0.000381
 0 synthetic frozen_trace         0.024    regular    odd orthogonal    coarse original 1.007857e+00           9.808861e-01                -0.002400                       -0.000434
 0 synthetic frozen_trace         0.024       pole   even      total    coarse original 6.483844e+02           8.383989e+01                -0.136725                       -0.038704
 0 synthetic frozen_trace         0.024       pole   even orthogonal    coarse original 1.772505e+04           1.530412e+04                -0.081574                       -0.037635
 0 synthetic frozen_trace         0.024       pole    odd      total    coarse original 2.360682e+04           1.766673e+04                -0.089300                       -0.028457
 0 synthetic frozen_trace         0.024       pole    odd orthogonal    coarse original 2.615696e+02           2.286705e+02                -0.175952                       -0.027435
 0 synthetic frozen_trace         0.012       full   even      total    coarse original 1.006631e+00           9.818063e-01                -0.000589                       -0.000072
 0 synthetic frozen_trace         0.012       full   even orthogonal    coarse original 1.006631e+00           9.817779e-01                -0.000589                       -0.000071
 0 synthetic frozen_trace         0.012       full    odd      total    coarse original 1.043575e+00           1.055858e+00                 0.000662                        0.000184
 0 synthetic frozen_trace         0.012       full    odd orthogonal    coarse original 1.007875e+00           9.807548e-01                -0.002395                       -0.000433
 0 synthetic frozen_trace         0.012    regular   even      total    coarse original 1.006631e+00           9.818045e-01                -0.000589                       -0.000072
 0 synthetic frozen_trace         0.012    regular   even orthogonal    coarse original 1.006631e+00           9.817777e-01                -0.000589                       -0.000071
 0 synthetic frozen_trace         0.012    regular    odd      total    coarse original 1.007763e+00           9.829344e-01                -0.002246                       -0.000378
 0 synthetic frozen_trace         0.012    regular    odd orthogonal    coarse original 1.007862e+00           9.809290e-01                -0.002389                       -0.000430
 0 synthetic frozen_trace         0.012       pole   even      total    coarse original 2.643353e+03           3.445226e+02                -0.133031                       -0.037488
 0 synthetic frozen_trace         0.012       pole   even orthogonal    coarse original 1.446640e+05           1.252287e+05                -0.079743                       -0.036684
 0 synthetic frozen_trace         0.012       pole    odd      total    coarse original 1.914008e+05           1.441903e+05                -0.086589                       -0.027515
 0 synthetic frozen_trace         0.012       pole    odd orthogonal    coarse original 1.080923e+03           9.608564e+02                -0.167867                       -0.023892
 0 synthetic frozen_trace         0.036       full   even      total    longer original 1.000072e+00           1.080236e+00                 0.000244                        0.000245
 0 synthetic frozen_trace         0.036       full   even orthogonal    longer original 1.000071e+00           1.079554e+00                 0.000241                        0.000242
 0 synthetic frozen_trace         0.036       full    odd      total    longer original 1.001028e+00           1.146632e+00                 0.002382                        0.002455
 0 synthetic frozen_trace         0.036       full    odd orthogonal    longer original 9.980915e-01           1.214836e+00                 0.004259                        0.003979
 0 synthetic frozen_trace         0.036    regular   even      total    longer original 1.000072e+00           1.080248e+00                 0.000244                        0.000245
 0 synthetic frozen_trace         0.036    regular   even orthogonal    longer original 1.000071e+00           1.079554e+00                 0.000241                        0.000242
 0 synthetic frozen_trace         0.036    regular    odd      total    longer original 9.978667e-01           1.178901e+00                 0.003160                        0.003113
 0 synthetic frozen_trace         0.036    regular    odd orthogonal    longer original 9.981481e-01           1.217581e+00                 0.004334                        0.004033
 0 synthetic frozen_trace         0.036       pole   even      total    longer original 3.589368e+02           5.864939e+02                 0.122970                        0.067815
 0 synthetic frozen_trace         0.036       pole   even orthogonal    longer original 3.186910e+03           3.696996e+03                -0.007339                        0.051653
 0 synthetic frozen_trace         0.036       pole    odd      total    longer original 3.786997e+03           3.717025e+03                -0.054770                       -0.002408
 0 synthetic frozen_trace         0.036       pole    odd orthogonal    longer original 5.179305e+02           7.615721e+02                 0.138228                        0.138146
 0 synthetic frozen_trace         0.024       full   even      total    longer original 1.000073e+00           1.080220e+00                 0.000244                        0.000245
 0 synthetic frozen_trace         0.024       full   even orthogonal    longer original 1.000071e+00           1.079542e+00                 0.000241                        0.000242
 0 synthetic frozen_trace         0.024       full    odd      total    longer original 1.003067e+00           1.132868e+00                 0.002083                        0.002154
 0 synthetic frozen_trace         0.024       full    odd orthogonal    longer original 9.982125e-01           1.209773e+00                 0.004104                        0.003849
 0 synthetic frozen_trace         0.024    regular   even      total    longer original 1.000073e+00           1.080231e+00                 0.000244                        0.000245
 0 synthetic frozen_trace         0.024    regular   even orthogonal    longer original 1.000071e+00           1.079542e+00                 0.000241                        0.000242
 0 synthetic frozen_trace         0.024    regular    odd      total    longer original 9.979819e-01           1.174453e+00                 0.003043                        0.003009
 0 synthetic frozen_trace         0.024    regular    odd orthogonal    longer original 9.982661e-01           1.212361e+00                 0.004174                        0.003899
 0 synthetic frozen_trace         0.024       pole   even      total    longer original 7.987592e+02           1.314623e+03                 0.123480                        0.067260
 0 synthetic frozen_trace         0.024       pole   even orthogonal    longer original 1.042431e+04           1.200073e+04                -0.011485                        0.048106
 0 synthetic frozen_trace         0.024       pole    odd      total    longer original 1.252268e+04           1.216668e+04                -0.056756                       -0.003625
 0 synthetic frozen_trace         0.024       pole    odd orthogonal    longer original 1.161135e+03           1.715685e+03                 0.140062                        0.137713
 0 synthetic frozen_trace         0.012       full   even      total    longer original 1.000073e+00           1.080205e+00                 0.000244                        0.000245
 0 synthetic frozen_trace         0.012       full   even orthogonal    longer original 1.000071e+00           1.079530e+00                 0.000241                        0.000242
 0 synthetic frozen_trace         0.012       full    odd      total    longer original 1.010771e+00           1.111935e+00                 0.001794                        0.001633
 0 synthetic frozen_trace         0.012       full    odd orthogonal    longer original 9.983220e-01           1.205058e+00                 0.003960                        0.003728
 0 synthetic frozen_trace         0.012    regular   even      total    longer original 1.000073e+00           1.080215e+00                 0.000244                        0.000245
 0 synthetic frozen_trace         0.012    regular   even orthogonal    longer original 1.000071e+00           1.079530e+00                 0.000241                        0.000242
 0 synthetic frozen_trace         0.012    regular    odd      total    longer original 9.980866e-01           1.170340e+00                 0.002935                        0.002914
 0 synthetic frozen_trace         0.012    regular    odd orthogonal    longer original 9.983729e-01           1.207502e+00                 0.004026                        0.003775
 0 synthetic frozen_trace         0.012       pole   even      total    longer original 3.163981e+03           5.246441e+03                 0.123985                        0.066721
 0 synthetic frozen_trace         0.012       pole   even orthogonal    longer original 8.087651e+04           9.237900e+04                -0.015651                        0.044591
 0 synthetic frozen_trace         0.012       pole    odd      total    longer original 9.821189e+04           9.445683e+04                -0.058624                       -0.004772
 0 synthetic frozen_trace         0.012       pole    odd orthogonal    longer original 4.634638e+03           6.883923e+03                 0.142011                        0.137351
