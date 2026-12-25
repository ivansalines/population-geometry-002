# v90 Simple-eigenspace hard case and local gain-release envelope

{
  "classification": "FINITE_STATIC_SIMPLE_EIGENSPACE_HARD_CASE_AND_LOCAL_GAIN_RELEASE_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v89": "population_geometry_v89",
    "out_dir": "population_geometry_v90",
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
    "self_test": false
  },
  "parent_v84_manifest": "db0ab4df0f545de8bb9bcbd5393083ed8509eefd84ca94a8b6dc957e47312116",
  "parent_v89_manifest": "090d6c62387f29427843b89e42f8586c2a9f127106e3e312520c9975a61fe783",
  "versions": {
    "python": "3.13.18",
    "scipy": "1.17.1",
    "numpy": "2.4.1",
    "pandas": "3.0.3"
  },
  "banks": 4,
  "rows": {
    "hardcase_replay": 4216,
    "parent_replay": 4216,
    "envelope": 4685,
    "envelope_summary": 248,
    "exchange_history": 33388,
    "adversarial_scenarios": 148073
  },
  "max_parent_replay_error": 1.522795800568133e-08,
  "positive_radius_cells": 4148,
  "two_branch_room": 3519,
  "valid_analytic_pairs": 3519,
  "near_pairs_1e3": 2917,
  "near_pairs_1e6": 2884,
  "near_non_antipodal_1e3": 1458,
  "near_non_antipodal_1e6": 1425,
  "balanced_roots": 3215,
  "v89_near_but_v90_not_near": 0,
  "baseline_censored_sectors": 2,
  "baseline_disjoint_improvement_sectors": 0,
  "min_gain_margin": -4.992117830227016e-13,
  "finite_local_exponents": 246,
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
  "rows": 18,
  "max_physical_error": 1.0902423524389558e-10,
  "max_absolute_leakage_error": 6.278377817636738e-11,
  "max_signed_slice_scaled_error": 9.262459053747316e-10,
  "scope": "retained source, nominal and feasible analytic branches at selected 4% cells; all six signed slices; nominal alone if no analytic pair"
}
