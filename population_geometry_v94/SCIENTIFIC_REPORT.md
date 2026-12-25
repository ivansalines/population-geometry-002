# v94 Implicit release frontier and turning point localization

{
  "classification": "FINITE_STATIC_IMPLICIT_LOCAL_RELEASE_TURNING_DIAGNOSTIC",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v93": "population_geometry_v93",
    "out_dir": "population_geometry_v94",
    "turn_tol": 2e-09,
    "skip_global": false,
    "self_test": false
  },
  "parent_v84_manifest": "db0ab4df0f545de8bb9bcbd5393083ed8509eefd84ca94a8b6dc957e47312116",
  "parent_v93_manifest": "aed93659b5888203aea013079e59cae174517ddd6647677cdee5ee787d9b2d50",
  "versions": {
    "python": "3.13.18",
    "scipy": "1.17.1",
    "numpy": "2.4.1",
    "pandas": "3.0.3"
  },
  "rows": {
    "turning_witnesses": 8,
    "implicit_frontier": 168,
    "turning_points": 4,
    "turning_zoom": 44,
    "stencil_checks": 120,
    "partial_checks": 36,
    "parent_replay": 164,
    "global_frontier": 28,
    "dual_interval_trials": 165,
    "failed_points": 0
  },
  "turning_counts": {
    "maximum": 4
  },
  "turning_status_counts": {
    "numerically_localized": 4
  },
  "global_status_counts": {
    "resolved_numeric_bracket": 28
  },
  "max_archive_interval_distance": 0.0,
  "max_root_residual": 4.78089789979208e-15,
  "max_branch_ratio_error": 2.5224267119483557e-13,
  "max_source_stationarity_error": 3.532973927652947e-16,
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
  "rows": 32,
  "max_physical_error": 1.1202218853053931e-10,
  "max_absolute_leakage_error": 7.712597227538254e-11,
  "max_signed_slice_scaled_error": 1.9718586095733544e-09,
  "radii": [
    0.0592649167776107,
    0.0621983069181442,
    0.0758403080701828,
    0.0759002202749252
  ],
  "scope": "nominal and both gain-oriented antipodal hard witnesses at localized turning roots; independent global oracle witnesses at gain offsets +/- .002 when present; all six signed slices"
}
