# v89 Active-set release and fixed-source antipodal audit

{
  "classification": "FINITE_RADIAL_STATIC_ACTIVE_SET_AND_SAME_SOURCE_OPPOSITE_WITNESS_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v88": "population_geometry_v88",
    "out_dir": "population_geometry_active_set_release_antipodal_adversary_compensation_geometry_discrimination_v89_bundle/preflight/synthetic",
    "profile": "focused",
    "steps": 4,
    "cap_steps": 60,
    "radii": null,
    "floors": null,
    "self_test": true
  },
  "parent_v84_manifest": "13e0e51df48f832d7eba12cbfc094895ab85ea28557258035663055c1e1a4420",
  "parent_v88_manifest": "b2eaad475b44db03009ee85864cc97d9a377a2d3c7cb51784bb3e54dcb850b1d",
  "versions": {
    "python": "3.12.16",
    "scipy": "1.17.0",
    "numpy": "2.3.5",
    "pandas": "2.2.3"
  },
  "banks": 1,
  "radii": [
    0,
    0.004,
    0.012,
    0.04,
    0.062,
    0.1
  ],
  "floors": [
    0.1,
    0.3,
    0.5
  ],
  "rows": {
    "surface": 18,
    "floor_paths": 36,
    "sign_events": 23,
    "active_transitions": 5,
    "floor_summary": 3,
    "parent_replay": 6,
    "exchange_history": 106,
    "adversarial_scenarios": 346
  },
  "max_parent_replay_error": 2.609024107869118e-15,
  "min_gain_margin": -8.340550472496489e-15,
  "maximum_network_closure_error": 1.056271232426338e-15,
  "max_oracle_gap": 1.9897386210887547e-08,
  "unresolved_brackets": 0,
  "active_count": 14,
  "same_source_opposite_near_1e3": 5,
  "same_source_opposite_near_1e6": 0,
  "opposite_ratio_exceeds_upper_tolerance": 0,
  "max_up_down_source_angle": 0.15687920529608923,
  "max_up_down_relative_upper_difference": 0.00024147866040076377,
  "negative_price_estimates_gt_1e_6": 0,
  "limitations": [
    "Static frozen-state radial transfer; no physical hysteresis or nonlinear evolution.",
    "Local two-direction efficiency-floor continuation with common reference seeds; finite candidate selection is not a global minimax certificate.",
    "Active/slack labels are numerical primal slack, not proven KKT activity or multiplier; price differences are finite differences of retained estimates.",
    "Opposite cap witnesses are evaluated at exactly the retained source; local feasible lower estimates, not an upper bound on the opposite cap or proof of its infeasibility.",
    "Near-antipodal pairs within tolerance are numerical near-maximizers, not proof of exact degeneracy.",
    "Quadratic eigenspace and trust KKT readouts at the retained witness ratio are float64 diagnostics; gauge of individual eigenvectors not physically meaningful.",
    "Cross-source Gram terms describe signed norm contributions, not dynamical energy transfer.",
    "All sign and active-state events are sampled brackets; no continuity or certified root inference.",
    "Four selected reference banks by default; optional paired and v88 profiles."
  ]
}

                active_count  reinversions  same_source_opposite_near_1e3  same_source_opposite_near_1e6
min_efficiency                                                                                          
0.1                        2             1                              5                              0
0.3                        6             0                              0                              0
0.5                        6             0                              0                              0

## Independent checks
{
  "rows": 6,
  "max_physical_error": 1.9523446056554015e-10,
  "max_absolute_leakage_error": 6.377121053446899e-12,
  "max_signed_slice_scaled_error": 1.936470522528407e-11,
  "scope": "retained source, nominal, full-ball witness and opposite candidate, selected 4% cells; all six signed slices"
}
