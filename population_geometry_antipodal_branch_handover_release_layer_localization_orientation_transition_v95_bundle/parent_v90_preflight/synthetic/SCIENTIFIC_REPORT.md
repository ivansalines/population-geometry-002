# v90 Simple-eigenspace hard case and local gain-release envelope

{
  "classification": "FINITE_STATIC_SIMPLE_EIGENSPACE_HARD_CASE_AND_LOCAL_GAIN_RELEASE_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v89": "population_geometry_v89",
    "out_dir": "preflight/synthetic",
    "profile": "focused",
    "steps": 8,
    "radii": null,
    "offsets": [
      -0.02,
      -0.01,
      -0.005,
      -0.002,
      -0.001,
      -0.0005,
      0,
      0.0005,
      0.001,
      0.002,
      0.005,
      0.01,
      0.02,
      0.05,
      0.1
    ],
    "low_floor": 0.01,
    "self_test": true
  },
  "parent_v84_manifest": "13e0e51df48f832d7eba12cbfc094895ab85ea28557258035663055c1e1a4420",
  "parent_v89_manifest": "6df5eaeaba4e3411856ab2555d92ca0ce5ec1849cf39ef4a6e76abdd4885f82a",
  "versions": {
    "python": "3.12.16",
    "scipy": "1.17.0",
    "numpy": "2.3.5",
    "pandas": "2.2.3"
  },
  "banks": 1,
  "rows": {
    "hardcase_replay": 18,
    "parent_replay": 18,
    "envelope": 107,
    "envelope_summary": 6,
    "exchange_history": 975,
    "adversarial_scenarios": 3577
  },
  "max_parent_replay_error": 4.1189274213593314e-14,
  "positive_radius_cells": 15,
  "two_branch_room": 5,
  "valid_analytic_pairs": 5,
  "near_pairs_1e3": 5,
  "near_pairs_1e6": 0,
  "near_non_antipodal_1e3": 1,
  "near_non_antipodal_1e6": 0,
  "balanced_roots": 5,
  "v89_near_but_v90_not_near": 0,
  "baseline_censored_sectors": 1,
  "baseline_disjoint_improvement_sectors": 0,
  "min_gain_margin": -9.819922652809511e-14,
  "finite_local_exponents": 5,
  "negative_price_estimates_gt_1e_6": 0,
  "limitations": [
    "Frozen-state static radial transfer; no nonlinear dynamics or physical hysteresis.",
    "Float64 simple top-eigenspace reconstruction, not proof of exact eigenvalue degeneracy or hard case.",
    "The analytical pair is evaluated at identical source c; a balanced scalar root can equalize the mean quadratic value without eliminating top linear coupling.",
    "No pair from this construction does not exclude other near-worst perturbations.",
    "Ball oracle bounds are inherited float64 diagnostics; no interval-certified arithmetic.",
    "Envelope uses local adversarial exchange at a 1% minimum floor, not globally unconstrained minimax.",
    "Capacity is the feasible signed gain of the retained low-floor candidate, not a certified optimal release threshold.",
    "Finite differences and fits are sampled diagnostics, not derivative certificates or universal power laws.",
    "Four selected measured banks, not the whole population."
  ]
}

## Independent checks
{
  "rows": 4,
  "max_physical_error": 1.9339457575232297e-10,
  "max_absolute_leakage_error": 6.370057259452722e-12,
  "max_signed_slice_scaled_error": 1.936424255450157e-11,
  "scope": "retained source, nominal and feasible analytic branches at selected 4% cells; all six signed slices; nominal alone if no analytic pair"
}
