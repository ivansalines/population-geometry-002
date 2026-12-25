# v91 Projected hard-sheet curvature and compensation stiffness

{
  "classification": "FINITE_STATIC_SPECTRAL_HARD_SHEET_PROJECTED_CURVATURE_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v90": "population_geometry_v90",
    "out_dir": "population_geometry_v91",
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
    "self_test": false
  },
  "parent_v84_manifest": "db0ab4df0f545de8bb9bcbd5393083ed8509eefd84ca94a8b6dc957e47312116",
  "parent_v90_manifest": "11ad58e193368813dead6bf0331802c2815ec77532c809bae7b3b69bfbbdd59d",
  "versions": {
    "python": "3.13.18",
    "scipy": "1.17.1",
    "numpy": "2.4.1",
    "pandas": "3.0.3"
  },
  "rows": {
    "curvature_sectors": 248,
    "sheet_continuation": 2684,
    "projected_modes": 5368,
    "parent_replay": 248,
    "unresolved_continuation": 0,
    "ambient_cusp_probes": 1464,
    "parent_path_geometry": 4629
  },
  "status_counts": {
    "spectral_resolved": 244,
    "zero_radius_empirical_only": 4
  },
  "max_parent_replay_error": 1.708858299309668e-08,
  "spectral_resolved": 244,
  "median_abs_parent_capacity_error": 4.1749934524826227e-07,
  "max_abs_parent_capacity_error": 2.6190428337458105e-06,
  "median_parent_source_angle": 0.00029523719374459,
  "median_abs_empirical_K_relative_error": 0.038408500824452275,
  "median_abs_empirical_angle_slope_relative_error": 0.019639754467588894,
  "median_abs_continuation_K_relative_error": 0.0032633867910615236,
  "smallest_offset_median_abs_K_relative_error": 0.0002588947625712306,
  "median_abs_cusp_slope_relative_error": 0.0006513520596966694,
  "oracle_bracket_consistent_count": 2684,
  "valid_pair_count": 2684,
  "positive_delta_oracle_resolved_count": 1952,
  "max_pair_ratio_split": 1.0327849686575519e-13,
  "max_abs_root_vs_oracle_lower": 7.84007192500269e-10,
  "max_abs_root_vs_oracle_upper": 1.999954679643423e-08,
  "min_gain_margin": -3.497202527569243e-15,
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
  "rows": 18,
  "max_physical_error": 6.346570589072381e-11,
  "max_absolute_leakage_error": 3.9804715079583275e-11,
  "max_signed_slice_scaled_error": 3.723860680456444e-10,
  "scope": "spectral sheet source, nominal and feasible analytic branches at selected 4% cells, offsets 0/.001/.02; all six signed slices; nominal alone if no analytic pair"
}
