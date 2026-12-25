# v92 Dual multiplier boundary and global numerical gain frontier

{
  "classification": "FINITE_STATIC_GLOBAL_DUAL_INTERVAL_NUMERICAL_BRACKET_DIAGNOSTIC",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v91": "population_geometry_v91",
    "out_dir": "population_geometry_v92",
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
    "self_test": false
  },
  "parent_v84_manifest": "db0ab4df0f545de8bb9bcbd5393083ed8509eefd84ca94a8b6dc957e47312116",
  "parent_v91_manifest": "48fd2271de72225db293ad95ba078e16adcb602e749a981e4e4332190f869bbd",
  "versions": {
    "python": "3.13.18",
    "scipy": "1.17.1",
    "numpy": "2.4.1",
    "pandas": "3.0.3"
  },
  "rows": {
    "global_frontier": 3288,
    "dual_interval_trials": 13348,
    "parent_replay": 2684,
    "multiplier_transition": 26
  },
  "status_counts": {
    "resolved_numeric_bracket": 3142,
    "unresolved_global_gap": 146
  },
  "parent_status_counts": {
    "resolved_numeric_bracket": 2542,
    "unresolved_global_gap": 142
  },
  "extended_status_counts": {
    "resolved_numeric_bracket": 600,
    "unresolved_global_gap": 4
  },
  "multiplier_counts": {
    "boundary_near": 2896,
    "interior": 392
  },
  "boundary_status_counts": {
    "boundary_mix_admissible": 2881,
    "gain_outside_boundary_sheet": 165,
    "boundary_mix_released": 125,
    "boundary_room_closed_or_undefined": 117
  },
  "boundary_compatibility_counts": {
    "boundary_feasible_at_probe": 2696,
    "boundary_excluded_q_at_probe": 227,
    "boundary_probe_unresolved": 200,
    "boundary_excluded_gain_at_probe": 165
  },
  "hard_candidate_relation_counts": {
    "sheet_candidate_global_competitive": 2786,
    "not_available": 284,
    "sheet_candidate_unresolved": 110,
    "sheet_candidate_disjointly_beaten": 108
  },
  "resolved_numeric_brackets": 3142,
  "max_parent_replay_error": 7.431087967191274e-10,
  "max_resolved_global_gap": 8.259299671298237e-06,
  "median_global_gap": 2.0150381636191428e-06,
  "max_global_gap": 5.0271367266291334e-05,
  "min_uniform_target_norm": 3.525006382732204e-05,
  "min_gain_margin": -2.220446049250313e-14,
  "parent_candidate_improvement_count": 0,
  "parent_disjoint_improvement_count": 0,
  "parent_boundary_count": 2684,
  "extended_interior_count": 392,
  "transition_count": 26,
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
  "rows": 16,
  "max_physical_error": 1.175053163856339e-10,
  "max_absolute_leakage_error": 6.346545511348722e-11,
  "max_signed_slice_scaled_error": 6.955201528951237e-10,
  "scope": "final feasible source, nominal and ball oracle witness at 4%; parent offsets 0/.02 and extended floors .5/.8; all six signed slices"
}
