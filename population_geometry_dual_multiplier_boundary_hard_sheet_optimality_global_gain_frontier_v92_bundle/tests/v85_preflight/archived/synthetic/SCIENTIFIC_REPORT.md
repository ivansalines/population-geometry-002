# v85 Cooperative source ablation and robustness

{
  "classification": "FINITE_RADIAL_STATIC_COOPERATIVE_ABLATION_ROBUSTNESS_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "out_dir": "/mnt/data/v85_work/population_geometry_cooperative_source_ablation_compensation_network_robustness_v85_bundle/preflight/synthetic",
    "subset": false,
    "self_test": true,
    "all_regions_recovery": false
  },
  "parent_manifest": "13e0e51df48f832d7eba12cbfc094895ab85ea28557258035663055c1e1a4420",
  "rows": {
    "replay": 72,
    "ablation": 180,
    "recovery": 56,
    "network": 432,
    "robustness": 252,
    "radii": 108,
    "factor_checks": 6
  },
  "max_bank_scaled_replay_error": 1.506102354319278e-11,
  "max_relative_replay_error": 8.515708528770659e-08,
  "max_gram_reconstruction_error": 5.061677143276027e-14,
  "recovery_status_counts": {
    "numerically_resolved": 52,
    "infeasible_capacity": 4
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
Q  target_channel  min_efficiency  kept_count
0  0               0.1             1             1.930464
                                   2             1.533742
                                   3             0.378040
                                   4             0.021259
                   0.5             1             0.449691
                                   2             0.319002
                                   3             0.283872
                                   4             0.243062

## Independent physical checks
{
  "rows": 10,
  "max_physical_error": 6.242490103407959e-11,
  "max_absolute_leakage_error": 9.681546941919805e-08,
  "scope": "sampled target 0 only, fixed states"
}
