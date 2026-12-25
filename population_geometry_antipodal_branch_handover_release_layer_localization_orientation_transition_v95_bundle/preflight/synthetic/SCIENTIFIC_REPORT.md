# v95 Set-valued handover and signed regular continuation

{
  "classification": "FINITE_STATIC_SET_VALUED_HARD_SHEET_HANDOVER_DIAGNOSTIC",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v94": "population_geometry_v94",
    "out_dir": "./population_geometry_antipodal_branch_handover_release_layer_localization_orientation_transition_v95_bundle/preflight/synthetic",
    "ratio_tol": 5e-07,
    "nodes": 240,
    "skip_global": false,
    "self_test": true
  },
  "parent_v84_manifest": "13e0e51df48f832d7eba12cbfc094895ab85ea28557258035663055c1e1a4420",
  "parent_v94_manifest": "9d08a7c795b159259ade4bb14985418ad9cc2e0c699a9ee033ddb406ebcc45d9",
  "versions": {
    "python": "3.12.16",
    "scipy": "1.17.0",
    "numpy": "2.3.5",
    "pandas": "2.2.3"
  },
  "rows": {
    "handover": 36,
    "branch_vectors": 108,
    "bias_split": 7,
    "release_brackets": 3,
    "global_frontier": 15,
    "dual_interval_trials": 15,
    "gap_scaling": 3,
    "parent_replay": 1,
    "failed_points": 0
  },
  "local_classes": {
    "interior": 19,
    "formal_negative": 11,
    "boundary_deadband": 6
  },
  "global_status_counts": {
    "resolved_numeric_bracket": 15
  },
  "max_hard_pair_split": 6.9111383282915995e-15,
  "max_regular_residual": 9.203442287801523e-13,
  "max_bias_split_error": 4.712891318522927e-17,
  "limitations": [
    "Static finite frozen radial transfer; not a time trajectory or physical switching certificate.",
    "Hard-sheet adversarial maximum is set-valued for a simple positive top eigenspace with nonzero radius room. A single oracle witness is a tie-break, not proof of branch selection.",
    "Signed continuation with negative multiplier excess is formal, not trust-region admissible. Positive excess and source second-order condition provide a local candidate, not global minimax certification.",
    "Numerically located sign brackets use floating-point arithmetic and sampled offsets; other crossings/tangencies cannot be excluded. Global minimax numerical bounds only at selected probes, not directed-rounded. Separation detection bracket depends on numerical precision; competitive is not proved equal.",
    "Bias experiment tests fixed hard witnesses for a normalized source displaced along the gain-oriented top axis; gain not held fixed and these are not newly optimized sources.",
    "Objective gap fits are local branch comparisons only, conditional on positive excess and resolvable separation. No universality assertion."
  ]
}

## Independent checks
{
  "rows": 12,
  "max_physical_error": 2.0948882807971e-10,
  "max_absolute_leakage_error": 1.000177718424311e-11,
  "max_signed_slice_scaled_error": 1.4043775082114798e-11,
  "radii": [
    0.0946905320882797
  ],
  "scope": "nominal and both exact hard witnesses at zero offset, positive-excess regular roots at +.0001 and +.002, global oracle witnesses at -.0005 and +.002; all six signed slices"
}
