# v86 Perturbation-aware compensation

{
  "classification": "FINITE_RADIAL_STATIC_PERTURBATION_AWARE_FEASIBLE_DESIGN_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v84": "/mnt/data/v86_work/population_geometry_v84",
    "parent_v85": "/mnt/data/v86_work/population_geometry_v85",
    "out_dir": "/mnt/data/v86_work/real_subset",
    "subset": true,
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
    "robust_frontier": 240,
    "parent_replay": 8
  },
  "robust_status_counts": {
    "slsqp_candidate": 78,
    "retained_feasible_candidate": 2
  },
  "max_nominal_replay_error": 6.894710670446447e-11,
  "max_gram_error": 2.2719570968930627e-15,
  "max_ball_bracket_gap": 1.9981064414142935e-08,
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
216   0               ball   0.0003  gain_repaired    0.057619
                                     nominal          0.057525
                                     robust           0.057579
                             0.0010  gain_repaired    0.060480
                                     nominal          0.059928
                                     robust           0.060064
                             0.0030  gain_repaired    0.070021
                                     nominal          0.067023
                                     robust           0.066743
                             0.0100  gain_repaired    0.106553
                                     nominal          0.094916
                                     robust           0.087014
                             0.0300  gain_repaired    0.211593
                                     nominal          0.203127
                                     robust           0.136914
                      block  0.0003  gain_repaired    0.056587
                                     nominal          0.056558
                                     robust           0.056583
                             0.0010  gain_repaired    0.056864
                                     nominal          0.056749
                                     robust           0.056830
                             0.0030  gain_repaired    0.058185
                                     nominal          0.057735
                                     robust           0.057797
                             0.0100  gain_repaired    0.065251
                                     nominal          0.063446
                                     robust           0.061769
                             0.0300  gain_repaired    0.088727
                                     nominal          0.083640
                                     robust           0.075517
1269  0               ball   0.0003  gain_repaired    0.074449
                                     nominal          0.074213
                                     robust           0.074234
                             0.0010  gain_repaired    0.082490
                                     nominal          0.080720
                                     robust           0.080332
                             0.0030  gain_repaired    0.108625
                                     nominal          0.101017
                                     robust           0.095142
                             0.0100  gain_repaired    0.203045
                                     nominal          0.185039
                                     robust           0.134351
                             0.0300  gain_repaired    0.491157
                                     nominal          0.742641
                                     robust           0.215083
                      block  0.0003  gain_repaired    0.071570
                                     nominal          0.071532
                                     robust           0.071561
                             0.0010  gain_repaired    0.071858
                                     nominal          0.071693
                                     robust           0.071786
                             0.0030  gain_repaired    0.073128
                                     nominal          0.072367
                                     robust           0.072626
                             0.0100  gain_repaired    0.079792
                                     nominal          0.076275
                                     robust           0.076869
                             0.0300  gain_repaired    0.102109
                                     nominal          0.091735
                                     robust           0.091582
