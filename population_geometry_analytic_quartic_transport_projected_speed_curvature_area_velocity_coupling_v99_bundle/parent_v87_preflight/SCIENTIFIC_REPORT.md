# v87 Adversarial minimax mobility

{
  "classification": "FINITE_RADIAL_STATIC_LOCAL_ADVERSARIAL_EXCHANGE_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v86": "population_geometry_v86",
    "out_dir": "population_geometry_v87",
    "subset": false,
    "self_test": false,
    "steps": 12
  },
  "parent_v84_manifest": "db0ab4df0f545de8bb9bcbd5393083ed8509eefd84ca94a8b6dc957e47312116",
  "parent_v86_manifest": "912f77d7fc39e453780a014c9d8896d6b013cf96d3906237fb48e7b376982a4c",
  "rows": {
    "robust_frontier": 2400,
    "exchange_history": 4149,
    "adversarial_scenarios": 7349,
    "parent_replay": 1600
  },
  "status_counts": {
    "exchange_improved": 800
  },
  "max_replay_error": 9.936496070395151e-15,
  "max_oracle_gap": 4.720562740700984e-08,
  "min_gain_margin": -2.4474866577861576e-13,
  "limitations": [
    "Additive Euclidean ball only; block model deferred.",
    "Fixed states, radial resolution, projected regular orthogonal odd field.",
    "Nominal unit forcing, perturbed forcing not renormalized.",
    "Nonconvex local epigraph exchange; no global minimax certificate.",
    "Full-ball trust-region primal/dual estimates in float64, not interval certificates.",
    "Near-active cuts are sampled historical witnesses, not proof of multiple exact maximizers."
  ]
}

## Median refined ratios
Q     target_channel  error   strategy     
216   0               0.0003  gain_repaired    0.057031
                              minimax          0.056932
                              robust           0.056936
                      0.0010  gain_repaired    0.058684
                              minimax          0.057891
                              robust           0.057898
                      0.0030  gain_repaired    0.065985
                              minimax          0.061863
                              robust           0.061912
                      0.0100  gain_repaired    0.090633
                              minimax          0.073744
                              robust           0.074239
                      0.0300  gain_repaired    0.149240
                              minimax          0.099277
                              robust           0.099922
      1               0.0003  gain_repaired    0.325014
                              minimax          0.323938
                              robust           0.324125
                      0.0010  gain_repaired    0.338124
                              minimax          0.328747
                              robust           0.329443
                      0.0030  gain_repaired    0.402962
                              minimax          0.354125
                              robust           0.355535
                      0.0100  gain_repaired    0.683627
                              minimax          0.412534
                              robust           0.417761
                      0.0300  gain_repaired    1.135059
                              minimax          0.504928
                              robust           0.518416
1269  0               0.0003  gain_repaired    0.073933
                              minimax          0.073694
                              robust           0.073708
                      0.0010  gain_repaired    0.078304
                              minimax          0.076368
                              robust           0.076376
                      0.0030  gain_repaired    0.095768
                              minimax          0.085084
                              robust           0.085415
                      0.0100  gain_repaired    0.149488
                              minimax          0.105624
                              robust           0.106094
                      0.0300  gain_repaired    0.242192
                              minimax          0.144658
                              robust           0.147709
      1               0.0003  gain_repaired    0.552103
                              minimax          0.551273
                              robust           0.551561
                      0.0010  gain_repaired    0.563022
                              minimax          0.555876
                              robust           0.557417
                      0.0030  gain_repaired    0.626793
                              minimax          0.579203
                              robust           0.583713
                      0.0100  gain_repaired    0.879384
                              minimax          0.663979
                              robust           0.680383
                      0.0300  gain_repaired    1.288008
                              minimax          0.796144
                              robust           0.988008

## Independent physical checks
{
  "rows": 14,
  "max_physical_error": 7.493323075655188e-11,
  "max_absolute_leakage_error": 4.3897482870924875e-11,
  "max_slice_gain_scaled_error": 6.943339405757001e-11,
  "scope": "sampled target 0 at 1 percent and exceptional target 1 at 3 percent; nominal and adversarial witnesses only"
}
