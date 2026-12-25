# v85 Cooperative source ablation and robustness

{
  "classification": "FINITE_RADIAL_STATIC_COOPERATIVE_ABLATION_ROBUSTNESS_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "out_dir": "population_geometry_v85",
    "subset": false,
    "self_test": false,
    "all_regions_recovery": false
  },
  "parent_manifest": "db0ab4df0f545de8bb9bcbd5393083ed8509eefd84ca94a8b6dc957e47312116",
  "rows": {
    "replay": 8640,
    "ablation": 21600,
    "recovery": 6720,
    "network": 51840,
    "robustness": 30240,
    "radii": 12960,
    "factor_checks": 720
  },
  "max_bank_scaled_replay_error": 1.5934509397049436e-10,
  "max_relative_replay_error": 6.61838713607801e-06,
  "max_gram_reconstruction_error": 1.9306232095722826e-13,
  "recovery_status_counts": {
    "numerically_resolved": 5045,
    "infeasible_capacity": 1148,
    "bound_loose": 527
  },
  "environment": {
    "python": "3.13.18",
    "numpy": "2.4.1"
  },
  "limitations": [
    "Static regular orthogonal odd response only; six modes at four fixed compact source centers; all 400 outputs in archived Grams for real data.",
    "Gram factor reconstructed from CSV in float64; QR factors were not archived. Small eigenvalues and ratios near zero may be numerically unresolved.",
    "Frozen ablation does not renormalize; recovery uses unit source norm and original joint absolute slice gain floor.",
    "Box upper bound uses maximum numerator over 16 vertices and projection-based lower denominator; vertex ratio is only a sampled lower estimate of worst case. Ball bound uses operator norms. Bounds are mathematical inequalities evaluated in floating point, not interval certificates.",
    "Recovery is a feasible candidate with optimizer diagnostic, not global certificate. Default recovery only for whole-optimized parent rows.",
    "No nonlinear feedback or time dynamics. Independent solve is optional separate script."
  ]
}

## Median frozen global leakage by retained source count
Q     target_channel  min_efficiency  kept_count
216   0               0.1             1             1.148818
                                      2             0.659863
                                      3             0.722823
                                      4             0.006296
                      0.5             1             1.354436
                                      2             0.554261
                                      3             0.269461
                                      4             0.115827
      1               0.1             1             0.450643
                                      2             0.417345
                                      3             0.335797
                                      4             0.124722
                      0.5             1             0.834101
                                      2             0.753330
                                      3             0.651497
                                      4             0.575551
      2               0.1             1             1.606660
                                      2             1.267164
                                      3             1.102708
                                      4             0.287500
                      0.5             1             2.009911
                                      2             1.395860
                                      3             1.254402
                                      4             1.116821
      3               0.1             1             1.553620
                                      2             0.896845
                                      3             0.812722
                                      4             0.515412
                      0.5             1             1.852950
                                      2             1.635173
                                      3             1.306052
                                      4             1.080222
      4               0.1             1             1.688848
                                      2             0.876029
                                      3             0.772407
                                      4             0.631303
                      0.5             1             4.401164
                                      2             1.559935
                                      3             1.294312
                                      4             1.049436
      5               0.1             1             2.023286
                                      2             1.749223
                                      3             1.276986
                                      4             0.934871
                      0.5             1             3.156506
                                      2             1.476216
                                      3             1.170333
                                      4             1.045572
1269  0               0.1             1             0.537610
                                      2             0.425984
                                      3             0.262054
                                      4             0.008176
                      0.5             1             2.017914
                                      2             0.509563
                                      3             0.397668
                                      4             0.149053
      1               0.1             1             0.662273
                                      2             0.602167
                                      3             0.437406
                                      4             0.208165
                      0.5             1             1.522837
                                      2             1.472058
                                      3             1.075729
                                      4             0.925368
      2               0.1             1             1.329426
                                      2             1.110892
                                      3             1.242274
                                      4             0.496612
                      0.5             1             1.657999
                                      2             1.511017
                                      3             1.307040
                                      4             1.121988
      3               0.1             1             1.178843
                                      2             0.938601
                                      3             0.898365
                                      4             0.708449
                      0.5             1             1.555301
                                      2             1.504465
                                      3             1.273304
                                      4             1.078771
      4               0.1             1             2.226635
                                      2             1.040439
                                      3             0.876768
                                      4             0.789007
                      0.5             1             2.028134
                                      2             1.579436
                                      3             1.402509
                                      4             1.133185
      5               0.1             1             1.249521
                                      2             1.115532
                                      3             1.013540
                                      4             0.939718
                      0.5             1             1.788109
                                      2             1.402450
                                      3             1.271436
                                      4             1.160152

## Independent physical checks
{
  "rows": 50,
  "max_physical_error": 7.822444045020429e-11,
  "max_absolute_leakage_error": 4.799452918424763e-10,
  "scope": "sampled target 0 only, fixed states"
}
