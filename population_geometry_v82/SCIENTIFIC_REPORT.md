# v82 restricted-bank static illumination

{
  "classification": "FINITE_RADIAL_STATIC_RESTRICTED_BANK_ADJOINT_SELECTIVITY_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v74": "population_geometry_v74",
    "parent_v81": "population_geometry_v81",
    "out_dir": "population_geometry_v82",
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
    "self_test": false
  },
  "parent_v81": "761bdf444dfa584398ab2e00fdf53067018dd5dd1f70e676c7252d2c845efd22",
  "rows": {
    "folds": 8,
    "branch_checks": 960,
    "parent_replay": 4320,
    "bank_matrices": 25920,
    "gram_matrices": 90720,
    "selection": 21600,
    "coefficients": 21600,
    "independent_checks": 96,
    "mesh_comparison": 4320
  },
  "environment": {
    "python": "3.13.18",
    "numpy": "2.4.1",
    "scipy": "1.17.1"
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
Q    group   geometry  observable             method                                                                     
216  base    coarse    full_odd               adjoint                1.000000      53.151262     33.933620      28.370313
                                              direct                 0.199390       9.826063      4.823141       5.397805
                                              null_visible           0.005977       0.106341      0.737582       0.869559
                                              slice_ridge            0.087352       1.001784      1.028236       1.052677
                                              tail_ridge             0.077993       0.949470      0.877472       0.894090
                       regular_odd            adjoint                1.000000       6.333757      4.136677       3.917657
                                              direct                 0.504979       2.141011      1.708802       1.604381
                                              null_visible           0.025810       0.106339      0.819570       1.016421
                                              slice_ridge            0.106220       0.269758      0.590448       0.684467
                                              tail_ridge             0.052321       0.465214      0.343661       0.486436
                       regular_orthogonal_odd adjoint                1.000000       5.979673      4.035392       3.824197
                                              direct                 0.508555       2.028247      1.589810       1.553524
                                              null_visible           0.025114       0.106341      0.721975       0.859663
                                              slice_ridge            0.107401       0.237273      0.585666       0.645475
                                              tail_ridge             0.053469       0.426440      0.294182       0.393323
             reference full_odd               adjoint                1.000000      65.802077     40.097178      28.454019
                                              direct                 0.152330      14.918086      7.164399       5.964942
                                              null_visible           0.002617       0.106149      0.729150       0.869226
                                              slice_ridge            0.051226       1.253367      1.201479       1.218747
                                              tail_ridge             0.042691       1.240202      1.134734       1.137152
                       regular_odd            adjoint                1.000000       6.315582      4.051038       3.828713
                                              direct                 0.508306       2.139243      1.701081       1.593827
                                              null_visible           0.026337       0.106147      0.812504       1.015966
                                              slice_ridge            0.107387       0.265870      0.588796       0.689709
                                              tail_ridge             0.051571       0.461284      0.340179       0.491627
                       regular_orthogonal_odd adjoint                1.000000       5.979543      3.923351       3.741924
                                              direct                 0.512189       2.010253      1.584617       1.545487
                                              null_visible           0.025713       0.106148      0.719363       0.851834
                                              slice_ridge            0.107389       0.235297      0.581852       0.645742
                                              tail_ridge             0.052316       0.429161      0.291121       0.390647
     close90 coarse    full_odd               adjoint                1.000000      54.668847     34.859745      26.469138
                                              direct                 0.208071      10.078447      5.146789       5.278166
                                              null_visible           0.005660       0.108059      0.751956       0.891837
                                              slice_ridge            0.081020       1.015907      1.033551       1.059507
                                              tail_ridge             0.073455       0.989026      0.903813       0.922002
                       regular_odd            adjoint                1.000000       6.185760      4.178744       3.854094
                                              direct                 0.502198       2.171521      1.726466       1.634605
                                              null_visible           0.024220       0.108057      0.835787       1.040273
                                              slice_ridge            0.103083       0.274051      0.598342       0.702392
                                              tail_ridge             0.053918       0.468722      0.341313       0.486073
                       regular_orthogonal_odd adjoint                1.000000       5.882223      4.018601       3.765813
                                              direct                 0.506146       2.070799      1.622706       1.605949
                                              null_visible           0.023918       0.108059      0.734127       0.882590
                                              slice_ridge            0.106210       0.239383      0.591859       0.664915
                                              tail_ridge             0.053127       0.437174      0.299723       0.403498
             reference full_odd               adjoint                1.000000      62.862304     40.248397      26.480229
                                              direct                 0.139384      16.754727      8.111556       7.183417
                                              null_visible           0.002382       0.107908      0.743924       0.895124
                                              slice_ridge            0.047364       1.273498      1.215072       1.229127
                                              tail_ridge             0.039134       1.247561      1.139550       1.144695
                       regular_odd            adjoint                1.000000       6.175241      4.129179       3.755961
                                              direct                 0.505437       2.169697      1.721381       1.618695
                                              null_visible           0.024686       0.107906      0.828925       1.032803
                                              slice_ridge            0.104193       0.269204      0.596717       0.706141
                                              tail_ridge             0.053170       0.466716      0.339719       0.491214
                       regular_orthogonal_odd adjoint                1.000000       5.868825      3.922681       3.675345
                                              direct                 0.509433       2.068884      1.618338       1.585674
                                              null_visible           0.024339       0.107908      0.739712       0.882683
                                              slice_ridge            0.107150       0.239107      0.588020       0.664986
                                              tail_ridge             0.052574       0.441215      0.296703       0.400650
1269 base    coarse    full_odd               adjoint                1.000000      10.618855      7.026153      12.928098
                                              direct                 0.353025       4.167093      2.543621       3.574275
                                              null_visible           0.005274       0.193703      1.070082       1.617145
                                              slice_ridge            0.062109       0.810922      0.841765       1.115548
                                              tail_ridge             0.046168       0.811052      0.747777       0.981737
                       regular_odd            adjoint                1.000000       4.465337      2.941067       3.244659
                                              direct                 0.516228       2.153298      1.667193       1.728431
                                              null_visible           0.012212       0.193702      1.127208       1.401722
                                              slice_ridge            0.052787       0.408756      0.737501       0.800750
                                              tail_ridge             0.029367       0.446439      0.381652       0.520699
                       regular_orthogonal_odd adjoint                1.000000       4.542210      3.246815       2.889939
                                              direct                 0.522151       2.098278      1.640704       1.583439
                                              null_visible           0.012693       0.193702      1.085036       1.389783
                                              slice_ridge            0.053930       0.427005      0.727558       0.810292
                                              tail_ridge             0.030649       0.394461      0.386288       0.489602
             reference full_odd               adjoint                1.000000      18.326635      9.800609       9.043704
                                              direct                 0.260488       7.043137      3.583200       4.425185
                                              null_visible           0.002285       0.192099      1.057176       1.459571
                                              slice_ridge            0.047646       0.989367      1.081167       1.195467
                                              tail_ridge             0.036681       1.007737      0.945139       1.050395
                       regular_odd            adjoint                1.000000       4.424977      2.938614       3.224837
                                              direct                 0.521521       2.136175      1.649797       1.719207
                                              null_visible           0.012571       0.192101      1.113687       1.387210
                                              slice_ridge            0.053605       0.401526      0.732754       0.798206
                                              tail_ridge             0.030246       0.427470      0.377986       0.519276
                       regular_orthogonal_odd adjoint                1.000000       4.542008      3.174490       2.884994
                                              direct                 0.525918       2.096093      1.629773       1.572928
                                              null_visible           0.013129       0.192101      1.072489       1.375160
                                              slice_ridge            0.054083       0.414537      0.707941       0.806143
                                              tail_ridge             0.031153       0.394069      0.377151       0.487189
     close90 coarse    full_odd               adjoint                1.000000      10.070884      6.677535      11.809761
                                              direct                 0.329162       4.384774      2.902368       3.319325
                                              null_visible           0.004387       0.204934      1.123135       1.630410
                                              slice_ridge            0.057920       0.853173      0.868100       1.105151
                                              tail_ridge             0.038640       0.861621      0.784093       0.972460
                       regular_odd            adjoint                1.000000       4.259637      3.182243       3.410468
                                              direct                 0.505507       2.210827      1.700893       1.732161
                                              null_visible           0.011117       0.204932      1.233280       1.484842
                                              slice_ridge            0.053505       0.439547      0.780145       0.848020
                                              tail_ridge             0.028275       0.459567      0.401812       0.507188
                       regular_orthogonal_odd adjoint                1.000000       4.402533      3.563722       2.926930
                                              direct                 0.509332       2.201977      1.679481       1.681750
                                              null_visible           0.011550       0.204932      1.209874       1.472482
                                              slice_ridge            0.054265       0.459123      0.744940       0.865661
                                              tail_ridge             0.029457       0.401601      0.407941       0.520679
             reference full_odd               adjoint                1.000000      17.412194      9.404082       8.072355
                                              direct                 0.261190       8.288161      3.990631       5.564799
                                              null_visible           0.001796       0.203564      1.111451       1.488313
                                              slice_ridge            0.041911       1.019705      1.103374       1.200123
                                              tail_ridge             0.032957       1.049291      0.960335       1.067513
                       regular_odd            adjoint                1.000000       4.259603      3.137489       3.396533
                                              direct                 0.508314       2.203637      1.686145       1.732170
                                              null_visible           0.011369       0.203562      1.227454       1.481026
                                              slice_ridge            0.053420       0.433231      0.767259       0.840224
                                              tail_ridge             0.028855       0.453860      0.400498       0.505682
                       regular_orthogonal_odd adjoint                1.000000       4.343836      3.565479       2.930581
                                              direct                 0.515333       2.201679      1.669431       1.669084
                                              null_visible           0.011909       0.203562      1.186293       1.451140
                                              slice_ridge            0.054965       0.453604      0.742569       0.854791
                                              tail_ridge             0.030438       0.399465      0.402820       0.519594
