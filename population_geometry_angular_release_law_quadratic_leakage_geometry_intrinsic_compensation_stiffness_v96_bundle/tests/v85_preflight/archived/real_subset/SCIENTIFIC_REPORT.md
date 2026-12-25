# v85 Cooperative source ablation and robustness

{
  "classification": "FINITE_RADIAL_STATIC_COOPERATIVE_ABLATION_ROBUSTNESS_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v84": "/mnt/data/v85_work/population_geometry_v84",
    "out_dir": "/mnt/data/v85_work/population_geometry_cooperative_source_ablation_compensation_network_robustness_v85_bundle/preflight/real_subset",
    "subset": true,
    "self_test": false,
    "all_regions_recovery": false
  },
  "parent_manifest": "db0ab4df0f545de8bb9bcbd5393083ed8509eefd84ca94a8b6dc957e47312116",
  "rows": {
    "replay": 288,
    "ablation": 720,
    "recovery": 224,
    "network": 1728,
    "robustness": 1008,
    "radii": 432,
    "factor_checks": 24
  },
  "max_bank_scaled_replay_error": 3.277379488540745e-11,
  "max_relative_replay_error": 5.661510355225485e-07,
  "max_gram_reconstruction_error": 1.5433959345872019e-13,
  "recovery_status_counts": {
    "numerically_resolved": 191,
    "infeasible_capacity": 26,
    "bound_loose": 7
  },
  "environment": {
    "python": "3.13.5",
    "numpy": "2.3.5"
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
216   0               0.1             1             1.150478
                                      2             0.666776
                                      3             0.727290
                                      4             0.006198
                      0.5             1             1.577244
                                      2             0.578293
                                      3             0.269207
                                      4             0.113024
1269  0               0.1             1             0.524130
                                      2             0.425347
                                      3             0.261973
                                      4             0.007559
                      0.5             1             2.215319
                                      2             0.543458
                                      3             0.389345
                                      4             0.145811
