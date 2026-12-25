# v93 Turning gain frontier and adaptive numerical sign resolution

{
  "classification": "FINITE_STATIC_TURNING_FRONTIER_LOCAL_RELEASE_ADAPTIVE_NUMERICAL_DIAGNOSTIC",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v92": "population_geometry_v92",
    "out_dir": "preflight/synthetic",
    "radii": null,
    "floors": [
      0.05,
      0.1,
      0.15,
      0.2,
      0.25,
      0.3,
      0.35,
      0.4,
      0.45,
      0.5,
      0.55,
      0.6,
      0.65,
      0.7,
      0.8,
      0.9
    ],
    "scale_radii": null,
    "ratio_tol": 2e-06,
    "nodes": 160,
    "refine": 7,
    "mix_refine": 14,
    "self_test": true,
    "skip_retry": false
  },
  "effective_radii": [
    0.04,
    0.06,
    0.1,
    0.12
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
    "coverage": 16,
    "parent_transition": 3,
    "global_frontier": 111,
    "dual_interval_trials": 535,
    "multiplier_transition": 16,
    "local_sheet": 166,
    "turning_secants": 12,
    "sampled_peak_candidates": 4,
    "release_scaling": 14,
    "release_fits": 4,
    "adaptive_retry": 1,
    "parent_replay": 1,
    "failed_cells": 0
  },
  "status_counts": {
    "resolved_numeric_bracket": 111
  },
  "stage_counts": {
    "0": 111
  },
  "retry_status_counts": {
    "resolved_numeric_bracket": 1
  },
  "retry_real_ambiguous": 0,
  "retry_real_resolved": 0,
  "retry_disjoint_count": 0,
  "transition_counts": {
    "probe_base": 4,
    "probe_tight": 4,
    "probe_wide": 4,
    "local_mix": 4
  },
  "turning_counts": {
    "falling": 8,
    "rising": 4
  },
  "max_global_gap": 3.924336123894978e-06,
  "min_gain_margin": -1.8318679906315083e-14,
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
  "rows": 8,
  "max_physical_error": 1.9337955255014703e-10,
  "max_absolute_leakage_error": 5.72442093726977e-12,
  "max_signed_slice_scaled_error": 1.1076096647309838e-11,
  "radii": [
    0.04,
    0.12
  ],
  "scope": "final feasible source, nominal and ball oracle witness; dense base floors .5/.8 at 4% and 12% when present, otherwise available base samples; all six signed slices"
}
