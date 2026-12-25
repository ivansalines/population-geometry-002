# v91 Projected hard-sheet curvature and compensation stiffness

{
  "classification": "FINITE_STATIC_SPECTRAL_HARD_SHEET_PROJECTED_CURVATURE_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v90": "population_geometry_v90",
    "out_dir": "preflight/synthetic",
    "profile": "focused",
    "radii": null,
    "offsets": [
      0.000125,
      0.00025,
      0.0005,
      0.001,
      0.002,
      0.005,
      0.01,
      0.02
    ],
    "self_test": true
  },
  "parent_v84_manifest": "13e0e51df48f832d7eba12cbfc094895ab85ea28557258035663055c1e1a4420",
  "parent_v90_manifest": "0aed84e6cbc903637374560a5e999e9584202cd399cbe8edbb1253b11b17be36",
  "versions": {
    "python": "3.12.16",
    "scipy": "1.17.0",
    "numpy": "2.3.5",
    "pandas": "2.2.3"
  },
  "rows": {
    "curvature_sectors": 6,
    "sheet_continuation": 55,
    "projected_modes": 110,
    "parent_replay": 6,
    "unresolved_continuation": 0,
    "ambient_cusp_probes": 30,
    "parent_path_geometry": 95
  },
  "status_counts": {
    "spectral_resolved": 5,
    "zero_radius_empirical_only": 1
  },
  "max_parent_replay_error": 2.97012414662845e-12,
  "spectral_resolved": 5,
  "median_abs_parent_capacity_error": 2.27637002905845e-06,
  "max_abs_parent_capacity_error": 1.396271676090688e-05,
  "median_parent_source_angle": 0.000565733765517262,
  "median_abs_empirical_K_relative_error": 0.3122158983113745,
  "median_abs_empirical_angle_slope_relative_error": 0.42110258733932987,
  "median_abs_continuation_K_relative_error": 0.015741988067240704,
  "smallest_offset_median_abs_K_relative_error": 0.0015179530731595158,
  "median_abs_cusp_slope_relative_error": 0.0004124463309202668,
  "oracle_bracket_consistent_count": 55,
  "valid_pair_count": 55,
  "positive_delta_oracle_resolved_count": 40,
  "max_pair_ratio_split": 2.5590640717609858e-14,
  "max_abs_root_vs_oracle_lower": 5.5706939061650473e-11,
  "max_abs_root_vs_oracle_upper": 1.8417362121492253e-08,
  "min_gain_margin": -1.6653345369377348e-16,
  "limitations": [
    "Static frozen radial transfer only; no physical time evolution or dynamical stability claim.",
    "The free spectral construction assumes positive radius, finite nonzero ratio and simple separated extreme eigenspaces; unresolved cases are reported, not forced.",
    "The curvature is the local hard-sheet prediction (top coupling zero), not an ambient Hessian of a potentially nonsmooth maximum.",
    "The constrained spectral continuation imposes the same top-orthogonality sheet and positive branch room; failure to construct it does not rule out other optima or branches.",
    "Independent ball oracle reproduction is float64, not interval certification; compare feasible source estimates and brackets, not proven global constrained optima.",
    "At e=0 the adversarial hard sheet is undefined; report empirical fits only.",
    "The empirical v90 coefficient is a finite-offset through-origin quadratic fit, not a derivative. Parent capacity discrepancies are separately recorded.",
    "Four selected measured reference banks; no population-wide assertion."
  ]
}

## Independent checks
{
  "rows": 9,
  "max_physical_error": 1.944250129245261e-10,
  "max_absolute_leakage_error": 2.1397481009266528e-11,
  "max_signed_slice_scaled_error": 1.9416774763948298e-11,
  "scope": "spectral sheet source, nominal and feasible analytic branches at selected 4% cells, offsets 0/.001/.02; all six signed slices; nominal alone if no analytic pair"
}
