# v95 Set-valued handover and signed regular continuation

{
  "classification": "FINITE_STATIC_SET_VALUED_HARD_SHEET_HANDOVER_DIAGNOSTIC",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v94": "population_geometry_v94",
    "out_dir": "population_geometry_v95",
    "ratio_tol": 5e-07,
    "nodes": 240,
    "skip_global": false,
    "self_test": false
  },
  "parent_v84_manifest": "db0ab4df0f545de8bb9bcbd5393083ed8509eefd84ca94a8b6dc957e47312116",
  "parent_v94_manifest": "d516a929c01410bbc040a0c64f52230fef7004bf8f2ad4702b35584a7da35e5c",
  "versions": {
    "python": "3.13.18",
    "scipy": "1.17.1",
    "numpy": "2.4.1",
    "pandas": "3.0.3"
  },
  "rows": {
    "handover": 339,
    "branch_vectors": 1017,
    "bias_split": 28,
    "release_brackets": 12,
    "global_frontier": 68,
    "dual_interval_trials": 68,
    "gap_scaling": 12,
    "parent_replay": 4,
    "failed_points": 0
  },
  "local_classes": {
    "interior": 224,
    "formal_negative": 98,
    "boundary_deadband": 17
  },
  "global_status_counts": {
    "resolved_numeric_bracket": 68
  },
  "max_hard_pair_split": 1.2212453270876722e-15,
  "max_regular_residual": 7.224656267220325e-11,
  "max_bias_split_error": 2.1949005943523075e-17,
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
  "rows": 48,
  "max_physical_error": 1.1201949748109864e-10,
  "max_absolute_leakage_error": 7.736578044870157e-11,
  "max_signed_slice_scaled_error": 1.972407151011343e-09,
  "radii": [
    0.0592649167776107,
    0.0621983069181442,
    0.0758403080701828,
    0.0759002202749252
  ],
  "scope": "nominal and both exact hard witnesses at zero offset, positive-excess regular roots at +.0001 and +.002, global oracle witnesses at -.0005 and +.002; all six signed slices"
}
