# v93 Turning gain frontier and adaptive numerical sign resolution

{
  "classification": "FINITE_STATIC_TURNING_FRONTIER_LOCAL_RELEASE_ADAPTIVE_NUMERICAL_DIAGNOSTIC",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v92": "population_geometry_v92",
    "out_dir": "population_geometry_v93",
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
    "self_test": false,
    "skip_retry": false
  },
  "effective_radii": [
    0.004,
    0.01,
    0.03,
    0.035,
    0.04,
    0.0425,
    0.045,
    0.0475,
    0.05,
    0.0525,
    0.055,
    0.0575,
    0.06,
    0.0625,
    0.065,
    0.0675,
    0.07,
    0.0725,
    0.075,
    0.0775,
    0.08,
    0.0825,
    0.085,
    0.0875,
    0.09,
    0.0925,
    0.095,
    0.0975,
    0.1,
    0.105,
    0.11,
    0.115,
    0.12,
    0.13,
    0.14,
    0.15,
    0.16,
    0.18,
    0.2,
    0.225,
    0.25
  ],
  "parent_v84_manifest": "db0ab4df0f545de8bb9bcbd5393083ed8509eefd84ca94a8b6dc957e47312116",
  "parent_v92_manifest": "dec5aeaaab77e0d608ebfed7216b0cd1395f670378657906eb4d4893baafc8d5",
  "versions": {
    "python": "3.13.18",
    "scipy": "1.17.1",
    "numpy": "2.4.1",
    "pandas": "3.0.3"
  },
  "rows": {
    "coverage": 656,
    "parent_transition": 26,
    "global_frontier": 4298,
    "dual_interval_trials": 30669,
    "multiplier_transition": 656,
    "local_sheet": 6449,
    "turning_secants": 640,
    "sampled_peak_candidates": 70,
    "release_scaling": 280,
    "release_fits": 80,
    "adaptive_retry": 146,
    "parent_replay": 146,
    "failed_cells": 0
  },
  "status_counts": {
    "resolved_numeric_bracket": 4298
  },
  "stage_counts": {
    "0": 4151,
    "1": 128,
    "2": 19
  },
  "retry_status_counts": {
    "resolved_numeric_bracket": 146
  },
  "retry_real_ambiguous": 146,
  "retry_real_resolved": 146,
  "retry_disjoint_count": 0,
  "transition_counts": {
    "probe_base": 164,
    "probe_tight": 164,
    "probe_wide": 164,
    "local_mix": 164
  },
  "turning_counts": {
    "falling": 340,
    "rising": 200,
    "overlap": 100
  },
  "max_global_gap": 1.042633174064278e-05,
  "min_gain_margin": -2.225997164373439e-14,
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
  "rows": 16,
  "max_physical_error": 1.2692094336332835e-10,
  "max_absolute_leakage_error": 7.046163652546511e-11,
  "max_signed_slice_scaled_error": 1.7033782518261274e-09,
  "radii": [
    0.04,
    0.12
  ],
  "scope": "final feasible source, nominal and ball oracle witness; dense base floors .5/.8 at 4% and 12% when present, otherwise available base samples; all six signed slices"
}
