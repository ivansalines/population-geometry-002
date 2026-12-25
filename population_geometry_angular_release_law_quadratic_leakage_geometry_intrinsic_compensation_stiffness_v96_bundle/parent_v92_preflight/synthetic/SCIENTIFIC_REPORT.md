# v92 Dual multiplier boundary and global numerical gain frontier

{
  "classification": "FINITE_STATIC_GLOBAL_DUAL_INTERVAL_NUMERICAL_BRACKET_DIAGNOSTIC",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v91": "population_geometry_v91",
    "out_dir": "preflight/synthetic",
    "profile": "focused",
    "radii": null,
    "frontier_radii": [
      0.0003,
      0.004,
      0.01,
      0.03,
      0.04,
      0.06,
      0.1
    ],
    "floors": [
      0.05,
      0.1,
      0.2,
      0.3,
      0.35,
      0.4,
      0.425,
      0.45,
      0.475,
      0.5,
      0.525,
      0.55,
      0.575,
      0.6,
      0.65,
      0.7,
      0.8,
      0.9
    ],
    "ratio_tol": 2e-06,
    "nodes": 160,
    "refine": 4,
    "self_test": true
  },
  "parent_v84_manifest": "13e0e51df48f832d7eba12cbfc094895ab85ea28557258035663055c1e1a4420",
  "parent_v91_manifest": "8040c3810973cacf44469b471d98337305a72d7a7d6683a2fd9dcabaa0cb8345",
  "versions": {
    "python": "3.12.16",
    "scipy": "1.17.0",
    "numpy": "2.3.5",
    "pandas": "2.2.3"
  },
  "rows": {
    "global_frontier": 120,
    "dual_interval_trials": 772,
    "parent_replay": 55,
    "multiplier_transition": 3
  },
  "status_counts": {
    "resolved_numeric_bracket": 120
  },
  "parent_status_counts": {
    "resolved_numeric_bracket": 55
  },
  "extended_status_counts": {
    "resolved_numeric_bracket": 65
  },
  "multiplier_counts": {
    "boundary_near": 63,
    "interior": 57
  },
  "boundary_status_counts": {
    "boundary_mix_admissible": 62,
    "boundary_room_closed_or_undefined": 49,
    "boundary_mix_released": 9
  },
  "boundary_compatibility_counts": {
    "boundary_feasible_at_probe": 63,
    "boundary_excluded_q_at_probe": 57
  },
  "hard_candidate_relation_counts": {
    "sheet_candidate_global_competitive": 63,
    "not_available": 49,
    "sheet_candidate_disjointly_beaten": 8
  },
  "resolved_numeric_brackets": 120,
  "max_parent_replay_error": 4.471151227036785e-11,
  "max_resolved_global_gap": 4.173859434686289e-06,
  "median_global_gap": 2.0160911311795093e-06,
  "max_global_gap": 4.173859434686289e-06,
  "min_uniform_target_norm": 0.01183864632508852,
  "min_gain_margin": -2.2093438190040615e-14,
  "parent_candidate_improvement_count": 2,
  "parent_disjoint_improvement_count": 2,
  "parent_boundary_count": 53,
  "extended_interior_count": 55,
  "transition_count": 3,
  "limitations": [
    "Static frozen radial transfer only; no physical time evolution or dynamical stability claim.",
    "Exact trust-region reduction and analytic interval inequalities in real arithmetic; implementation is float64 with conservative numerical cushions, NOT an interval-arithmetic certificate.",
    "The global ratio bracket requires a strictly positive target-norm lower bound over the feasible gain set. Unresolved target positivity is reported separately.",
    "Interval search may stop at a node budget or ratio sign ambiguity; these cells are explicitly not classified as globally resolved.",
    "Boundary/interior multiplier labels are numerical primal/dual diagnostics and tolerances, not exact degeneracy or a topological assertion.",
    "Four selected measured reference banks; extended high-floor frontier sampled at selected inherited radii.",
    "Zero radius is outside this multiplier-boundary audit."
  ]
}

## Independent checks
{
  "rows": 8,
  "max_physical_error": 1.9338002517021947e-10,
  "max_absolute_leakage_error": 6.3841987252288845e-12,
  "max_signed_slice_scaled_error": 1.9416903338665335e-11,
  "scope": "final feasible source, nominal and ball oracle witness at 4%; parent offsets 0/.02 and extended floors .5/.8; all six signed slices"
}
