# v88 Dense perturbation continuation

{
  "classification": "FINITE_RADIAL_STATIC_LOCAL_OPTIMIZER_CONTINUATION_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v87": "population_geometry_v87",
    "out_dir": "population_geometry_dense_perturbation_continuation_crest_deformation_sign_reversal_v88_bundle/preflight/synthetic",
    "profile": "focused",
    "steps": 4,
    "self_test": true,
    "radii": null
  },
  "parent_v84_manifest": "13e0e51df48f832d7eba12cbfc094895ab85ea28557258035663055c1e1a4420",
  "parent_v87_manifest": "c47ca3dd3bd635d596530abd2c8008dd5860c75e127a0f8ef7020cb0bc902a80",
  "versions": {
    "python": "3.12.16",
    "numpy": "2.3.5",
    "scipy": "1.17.0",
    "pandas": "2.2.3"
  },
  "trajectories": 1,
  "radius_grid": [
    0,
    0.004,
    0.01,
    0.03,
    0.04,
    0.08,
    0.1
  ],
  "rows": {
    "continuation": 21,
    "branch_comparison": 7,
    "fixed_source": 7,
    "sign_events": 662,
    "exchange_history": 75,
    "adversarial_scenarios": 135,
    "parent_replay": 1
  },
  "max_parent_replay_error": 4.9509008004378074e-14,
  "max_oracle_gap": 1.960522087729455e-08,
  "unresolved_brackets": 0,
  "min_gain_margin": -3.558264793923627e-14,
  "maximum_network_closure_error": 1.3792566328570823e-15,
  "fixed_gain_failure_count": 6,
  "deadband_reinversions_by_branch": {
    "backward": 44,
    "forward": 28,
    "independent": 28
  },
  "deadband_source_reinversions_by_branch": {
    "forward": 1,
    "backward": 1,
    "independent": 1
  },
  "maximum_forward_backward_angle": 0.4071924954304625,
  "disjoint_forward_backward_brackets": 6,
  "limitations": [
    "Fixed static projected regular orthogonal odd field; no dynamical or physical hysteresis claim.",
    "Nominal source unit norm; additive Euclidean perturbation, no post-perturbation renormalization.",
    "Branches are local warm-start optimizer continuations, not certified continuous solution branches or global minimax solutions.",
    "Independent reset uses the same fixed seed bank at every radius, selects best seed before exchange; not exhaustive multistart optimization.",
    "Trust-region primal/dual upper/lower estimates use float64; large gaps are explicitly flagged, not certificates.",
    "Oriented witness changes can reflect near-degenerate maximizers or oracle selection; no forced sign alignment.",
    "Crossing brackets are samples, not proof of roots, and deadband events may span multiple points.",
    "Fixed-source comparator uses a single archived positive-radius witness direction, not a fully reoptimized adversary; frozen source may violate gain floor.",
    "Signed pair terms are Gram cross terms of the static transfer, not physical pairwise dynamical interactions.",
    "Default focused profile chooses 12 trajectories (including v87 reversal cases and controls); all profile covers all 160."
  ]
}

## Selected local estimates by branch and radius
branch       error
backward     0.000    0.021564
             0.004    0.026906
             0.010    0.040629
             0.030    0.078619
             0.040    0.096950
             0.080    0.156939
             0.100    0.179129
forward      0.000    0.021564
             0.004    0.026906
             0.010    0.040626
             0.030    0.078621
             0.040    0.096950
             0.080    0.157320
             0.100    0.180065
independent  0.000    0.021564
             0.004    0.026910
             0.010    0.040624
             0.030    0.078614
             0.040    0.097145
             0.080    0.157232
             0.100    0.179391

## Independent checks
{
  "rows": 4,
  "max_physical_error": 1.9654495031190264e-10,
  "max_absolute_leakage_error": 6.992372653114032e-11,
  "max_signed_slice_scaled_error": 1.0894911546489045e-11,
  "scope": "independent branch, nominal and adversarial witness, selected real or synthetic radii; all six signed slice outputs"
}
