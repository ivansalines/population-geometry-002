# v86 Perturbation-aware compensation

{
  "classification": "FINITE_RADIAL_STATIC_PERTURBATION_AWARE_FEASIBLE_DESIGN_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v85": "population_geometry_v85",
    "out_dir": "population_geometry_v86",
    "subset": false,
    "self_test": false,
    "channels": [
      0,
      1
    ],
    "errors": [
      0.0003,
      0.001,
      0.003,
      0.01,
      0.03
    ]
  },
  "parent_v84_manifest": "db0ab4df0f545de8bb9bcbd5393083ed8509eefd84ca94a8b6dc957e47312116",
  "parent_v85_manifest": "b779989ccd0e1b84f4e1873462d504a6590df32fd9175f6642b681aa9b5195df",
  "rows": {
    "robust_frontier": 4800,
    "parent_replay": 160
  },
  "robust_status_counts": {
    "slsqp_candidate": 1582,
    "retained_feasible_candidate": 18
  },
  "max_nominal_replay_error": 6.906860500199841e-11,
  "max_gram_error": 2.3802876485906586e-14,
  "max_ball_bracket_gap": 1.7976360089377863e-07,
  "unbounded_upper_rows": 0,
  "limitations": [
    "Static projected odd regular response, fixed radial resolution and states.",
    "Unit nominal source norm; disturbed sources not renormalized.",
    "Whole-domain complement objective and robust signed slice gain constraint.",
    "Feasible design minimizing conservative bound via local SLSQP, no global design certificate.",
    "Block bound uses 16 vertices for numerator and a target projection for denominator; vertex ratio is lower witness only.",
    "Ball trust-region primal/dual ratio bracket is a floating-point diagnostic, not interval certification; design minimizes triangle bound, not exact adversarial ratio.",
    "Parent v85 authenticated for provenance; Gram and nominal coefficients from v84."
  ]
}

## Median ratios by model and strategy
Q     target_channel  model  error   strategy     
216   0               ball   0.0003  gain_repaired    0.057814
                                     nominal          0.057719
                                     robust           0.057776
                             0.0010  gain_repaired    0.060569
                                     nominal          0.060012
                                     robust           0.060173
                             0.0030  gain_repaired    0.070194
                                     nominal          0.067023
                                     robust           0.066794
                             0.0100  gain_repaired    0.107126
                                     nominal          0.094916
                                     robust           0.087218
                             0.0300  gain_repaired    0.213483
                                     nominal          0.201473
                                     robust           0.137740
                      block  0.0003  gain_repaired    0.056827
                                     nominal          0.056797
                                     robust           0.056823
                             0.0010  gain_repaired    0.057094
                                     nominal          0.056976
                                     robust           0.057058
                             0.0030  gain_repaired    0.058338
                                     nominal          0.057869
                                     robust           0.057987
                             0.0100  gain_repaired    0.065251
                                     nominal          0.063446
                                     robust           0.061987
                             0.0300  gain_repaired    0.088727
                                     nominal          0.083640
                                     robust           0.075639
      1               ball   0.0003  gain_repaired    0.331992
                                     nominal          0.331348
                                     robust           0.331656
                             0.0010  gain_repaired    0.355212
                                     nominal          0.351123
                                     robust           0.351558
                             0.0030  gain_repaired    0.434768
                                     nominal          0.410028
                                     robust           0.405014
                             0.0100  gain_repaired    0.807534
                                     nominal          0.698705
                                     robust           0.503112
                             0.0300  gain_repaired    1.870798
                                     nominal          1.898792
                                     robust           0.690282
                      block  0.0003  gain_repaired    0.323401
                                     nominal          0.323268
                                     robust           0.323392
                             0.0010  gain_repaired    0.324399
                                     nominal          0.323894
                                     robust           0.324306
                             0.0030  gain_repaired    0.327730
                                     nominal          0.325706
                                     robust           0.326911
                             0.0100  gain_repaired    0.344958
                                     nominal          0.332311
                                     robust           0.335998
                             0.0300  gain_repaired    0.422120
                                     nominal          0.353381
                                     robust           0.362790
1269  0               ball   0.0003  gain_repaired    0.075764
                                     nominal          0.075578
                                     robust           0.075636
                             0.0010  gain_repaired    0.082687
                                     nominal          0.081150
                                     robust           0.081103
                             0.0030  gain_repaired    0.108625
                                     nominal          0.101017
                                     robust           0.095714
                             0.0100  gain_repaired    0.197297
                                     nominal          0.181525
                                     robust           0.135716
                             0.0300  gain_repaired    0.446539
                                     nominal          0.584416
                                     robust           0.217858
                      block  0.0003  gain_repaired    0.073324
                                     nominal          0.073287
                                     robust           0.073318
                             0.0010  gain_repaired    0.073587
                                     nominal          0.073437
                                     robust           0.073534
                             0.0030  gain_repaired    0.074652
                                     nominal          0.073993
                                     robust           0.074274
                             0.0100  gain_repaired    0.080605
                                     nominal          0.077138
                                     robust           0.077982
                             0.0300  gain_repaired    0.103697
                                     nominal          0.091735
                                     robust           0.091869
      1               ball   0.0003  gain_repaired    0.561009
                                     nominal          0.560234
                                     robust           0.560736
                             0.0010  gain_repaired    0.588231
                                     nominal          0.584524
                                     robust           0.585209
                             0.0030  gain_repaired    0.685629
                                     nominal          0.660993
                                     robust           0.650288
                             0.0100  gain_repaired    1.113582
                                     nominal          1.034609
                                     robust           0.809852
                             0.0300  gain_repaired    2.412744
                                     nominal          3.485066
                                     robust           1.142724
                      block  0.0003  gain_repaired    0.550683
                                     nominal          0.550485
                                     robust           0.550678
                             0.0010  gain_repaired    0.552230
                                     nominal          0.551543
                                     robust           0.552180
                             0.0030  gain_repaired    0.556900
                                     nominal          0.554592
                                     robust           0.556449
                             0.0100  gain_repaired    0.575910
                                     nominal          0.565561
                                     robust           0.571160
                             0.0300  gain_repaired    0.648011
                                     nominal          0.599471
                                     robust           0.613798

## Independent physical checks
{
  "rows": 24,
  "max_physical_error": 6.929588083516797e-11,
  "max_absolute_leakage_error": 9.66989474604496e-11,
  "max_slice_gain_scaled_error": 6.858105952160047e-11,
  "scope": "sampled target 0, 1 percent disturbance, nominal and adversarial witnesses only"
}
