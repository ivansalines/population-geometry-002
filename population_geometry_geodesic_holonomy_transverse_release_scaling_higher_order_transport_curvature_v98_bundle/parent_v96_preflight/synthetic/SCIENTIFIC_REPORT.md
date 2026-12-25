# v96 Angular stiffness

{
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v95": "population_geometry_v95",
    "self_test": true,
    "out_dir": "preflight/synthetic"
  },
  "classification": "FINITE_STATIC_ONE_SIDED_ANGULAR_STIFFNESS",
  "parent_v84": "13e0e51df48f832d7eba12cbfc094895ab85ea28557258035663055c1e1a4420",
  "parent_v95": "c3f461d33f2438af9d62a03146da9f2ab16633480c49332b3869095245a8a89c",
  "versions": {
    "python": "3.12.16",
    "scipy": "1.17.0",
    "numpy": "2.3.5",
    "pandas": "2.2.3"
  },
  "rows": {
    "stiffness": 1,
    "tangents": 5,
    "continuation": 24,
    "vectors": 6,
    "stencils": 6,
    "parent_replay": 7,
    "failed_points": 0
  },
  "consistent": 1,
  "limitations": [
    "Local stationary branches at fixed radius. Global uniqueness and dynamics remain open.",
    "Float64, no interval certification. Stable gap assumes exact constraints.",
    "K depends on angular reference and metric. Orthogonal invariance tested numerically."
  ]
}

 Q     group   experiment  geometry  target_delta             observable    z  target_channel  K_theta  K_fixed                    status
 0 synthetic frozen_trace reference         0.036 regular_orthogonal_odd 10.0               0  0.01435 6.692398 consistent_positive_local

## Independent checks
{
  "rows": 12,
  "max_physical_error": 2.0753419894156404e-10,
  "max_absolute_leakage_error": 1.0000972272550257e-11,
  "max_signed_slice_scaled_error": 1.404367347155799e-11,
  "radii": [
    0.0946905320882797
  ],
  "scope": "nominal and perturbed fields for hard aligned and regular witnesses at +.0001, +.0005 and +.002; all six signed slices"
}
