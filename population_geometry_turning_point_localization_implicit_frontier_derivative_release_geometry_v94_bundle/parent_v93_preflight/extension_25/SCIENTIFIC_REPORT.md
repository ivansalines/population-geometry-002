# v93 Turning gain frontier and adaptive numerical sign resolution

{
  "classification": "FINITE_STATIC_TURNING_FRONTIER_LOCAL_RELEASE_ADAPTIVE_NUMERICAL_DIAGNOSTIC",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v92": "population_geometry_v92",
    "out_dir": "preflight/extension_25",
    "radii": [
      0.25
    ],
    "floors": [
      0.05,
      0.15,
      0.35,
      0.5,
      0.7
    ],
    "scale_radii": [
      0.25
    ],
    "ratio_tol": 2e-06,
    "nodes": 160,
    "refine": 2,
    "mix_refine": 5,
    "self_test": true,
    "skip_retry": true
  },
  "effective_radii": [
    0.25
  ],
  "parent_v84_manifest": "13e0e51df48f832d7eba12cbfc094895ab85ea28557258035663055c1e1a4420",
  "parent_v92_manifest": "0a4d24d2fbaa00ac6e1ee583e27eba0cad7a7e5c4cbf4a8ddabe5a82ef2b2ae2",
  "versions": {
    "python": "3.12.16",
    "scipy": "1.17.0",
    "numpy": "2.3.5",
    "pandas": "2.2.3"
  },
  "rows": {
    "coverage": 4,
    "parent_transition": 3,
    "global_frontier": 5,
    "dual_interval_trials": 5,
    "multiplier_transition": 0,
    "local_sheet": 5,
    "turning_secants": 0,
    "sampled_peak_candidates": 0,
    "release_scaling": 0,
    "release_fits": 0,
    "adaptive_retry": 0,
    "parent_replay": 0,
    "failed_cells": 0
  },
  "status_counts": {
    "resolved_numeric_bracket": 5
  },
  "stage_counts": {
    "0": 5
  },
  "retry_status_counts": {},
  "retry_real_ambiguous": 0,
  "retry_real_resolved": 0,
  "retry_disjoint_count": 0,
  "transition_counts": {},
  "turning_counts": {},
  "max_global_gap": 3.8130371591282852e-06,
  "min_gain_margin": -8.881784197001252e-16,
  "limitations": [
    "Static frozen radial transfer only; no physical time evolution or dynamical stability claim.",
    "Exact trust-region reduction and analytic interval inequalities in real arithmetic; implementation is float64 with conservative numerical cushions, NOT an interval-arithmetic certificate.",
    "The global ratio bracket requires a strictly positive target-norm lower bound over the feasible gain set. Unresolved target positivity is reported separately.",
    "Adaptive sign thresholds retain the v92 numerical bound cushions; no directed rounding or rigorous interval certificate.",
    "Unresolved or inconsistent cells stay explicit. Retained source multiplier is a numerical diagnostic, not exact global branch identity.",
    "Probe compatibility depends on a stated finite ratio offset, and differs from the local mixture criterion at a moving-sheet root.",
    "Turning points are sampled secant/interval comparisons, not continuous extrema certificates.",
    "Release exponent fits are descriptive and conditional on a resolved local crossing and numerical interior samples.",
    "Frozen transfer, four selected reference banks; extension past 10% is an additive-ball counterfactual, not a dynamic trajectory."
  ]
}

## Independent checks
{
  "rows": 4,
  "max_physical_error": 2.0082858496322952e-10,
  "max_absolute_leakage_error": 5.874356556745397e-12,
  "max_signed_slice_scaled_error": 1.4997985333773232e-11,
  "radii": [
    0.25
  ],
  "scope": "final feasible source, nominal and ball oracle witness; dense base floors .5/.8 at 4% and 12% when present, otherwise available base samples; all six signed slices"
}
