# v94 Implicit release frontier and turning point localization

{
  "classification": "FINITE_STATIC_IMPLICIT_LOCAL_RELEASE_TURNING_DIAGNOSTIC",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v93": "population_geometry_v93",
    "out_dir": "preflight/synthetic",
    "turn_tol": 2e-09,
    "skip_global": false,
    "self_test": true
  },
  "parent_v84_manifest": "13e0e51df48f832d7eba12cbfc094895ab85ea28557258035663055c1e1a4420",
  "parent_v93_manifest": "ea3126fa3b0eca235ac2ca56da77b9c509e11cc695e461b48f5bde724e949e57",
  "versions": {
    "python": "3.12.16",
    "scipy": "1.17.0",
    "numpy": "2.3.5",
    "pandas": "2.2.3"
  },
  "rows": {
    "turning_witnesses": 2,
    "implicit_frontier": 5,
    "turning_points": 1,
    "turning_zoom": 11,
    "stencil_checks": 18,
    "partial_checks": 9,
    "parent_replay": 4,
    "global_frontier": 7,
    "dual_interval_trials": 23,
    "failed_points": 0
  },
  "turning_counts": {
    "minimum": 1
  },
  "turning_status_counts": {
    "numerically_localized": 1
  },
  "global_status_counts": {
    "resolved_numeric_bracket": 7
  },
  "max_archive_interval_distance": 0.0,
  "max_root_residual": 4.678549214709449e-15,
  "max_branch_ratio_error": 2.9282132274488504e-14,
  "max_source_stationarity_error": 6.605356711395351e-16,
  "limitations": [
    "Static frozen radial additive Euclidean ball transfer for the four selected v93 banks.",
    "The implicit curve describes local simple-top hard-sheet release, not continuous global optimality or dynamic stability.",
    "Analytic derivatives of the finite matrix problem; eigensolutions, Newton solves and sign brackets are float64, not directed-rounded interval certificates.",
    "Top and bottom eigenvalues must be simple, the secular shift positive and the local sheet have positive radius room. Interior eigenvalue clusters are not individually differentiated.",
    "Turning roots are localized in observed adjacent derivative sign-change brackets; additional roots between tested coordinates are not excluded by a proof.",
    "Independent stencils and two adversarial endpoints validate the finite problem; global leakage oracle checks near the turning points are separately sampled."
  ]
}

## Independent checks
{
  "rows": 8,
  "max_physical_error": 2.0948941650389658e-10,
  "max_absolute_leakage_error": 1.0011713680313505e-11,
  "max_signed_slice_scaled_error": 1.404594439312106e-11,
  "radii": [
    0.0946905320882797
  ],
  "scope": "nominal and both gain-oriented antipodal hard witnesses at localized turning roots; independent global oracle witnesses at gain offsets +/- .002 when present; all six signed slices"
}
