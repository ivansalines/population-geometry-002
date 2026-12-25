# v86 Perturbation-aware compensation

{
  "classification": "FINITE_RADIAL_STATIC_PERTURBATION_AWARE_FEASIBLE_DESIGN_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v85": "population_geometry_v85",
    "out_dir": "/mnt/data/v86_work/synthetic",
    "subset": false,
    "self_test": true,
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
  "parent_v84_manifest": "13e0e51df48f832d7eba12cbfc094895ab85ea28557258035663055c1e1a4420",
  "parent_v85_manifest": null,
  "rows": {
    "robust_frontier": 60,
    "parent_replay": 2
  },
  "robust_status_counts": {
    "slsqp_candidate": 20
  },
  "max_nominal_replay_error": 5.884528975208525e-13,
  "max_gram_error": 1.986105042440841e-15,
  "max_ball_bracket_gap": 1.9112186722125557e-08,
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
Q  target_channel  model  error   strategy     
0  0               ball   0.0003  gain_repaired    0.133480
                                  nominal          0.133392
                                  robust           0.133466
                          0.0010  gain_repaired    0.135634
                                  nominal          0.135250
                                  robust           0.135478
                          0.0030  gain_repaired    0.142498
                                  nominal          0.140698
                                  robust           0.141218
                          0.0100  gain_repaired    0.170865
                                  nominal          0.161566
                                  robust           0.160540
                          0.0300  gain_repaired    0.259480
                                  nominal          0.244140
                                  robust           0.212513
                   block  0.0003  gain_repaired    0.132711
                                  nominal          0.132689
                                  robust           0.132708
                          0.0010  gain_repaired    0.132985
                                  nominal          0.132908
                                  robust           0.132964
                          0.0030  gain_repaired    0.133932
                                  nominal          0.133685
                                  robust           0.133838
                          0.0100  gain_repaired    0.138804
                                  nominal          0.137898
                                  robust           0.138086
                          0.0300  gain_repaired    0.158533
                                  nominal          0.156239
                                  robust           0.154578

## Independent physical checks
{
  "rows": 4,
  "max_physical_error": 5.874833393992379e-12,
  "max_absolute_leakage_error": 6.058406554210194e-11,
  "max_slice_gain_scaled_error": 8.673689513100056e-13,
  "scope": "sampled target 0, 1 percent disturbance, nominal and adversarial witnesses only"
}
