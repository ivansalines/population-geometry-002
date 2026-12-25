# v96 Angular stiffness

{
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v95": "population_geometry_v95",
    "self_test": false,
    "out_dir": "population_geometry_v96"
  },
  "classification": "FINITE_STATIC_ONE_SIDED_ANGULAR_STIFFNESS",
  "parent_v84": "db0ab4df0f545de8bb9bcbd5393083ed8509eefd84ca94a8b6dc957e47312116",
  "parent_v95": "fa67fffdbf4ab5da72e41a56e9e0a38c4409448c09d52f8d609882602fada236",
  "versions": {
    "python": "3.13.18",
    "scipy": "1.17.1",
    "numpy": "2.4.1",
    "pandas": "3.0.3"
  },
  "rows": {
    "stiffness": 4,
    "tangents": 20,
    "continuation": 96,
    "vectors": 24,
    "stencils": 24,
    "parent_replay": 65,
    "failed_points": 0
  },
  "consistent": 4,
  "limitations": [
    "Local stationary branches at fixed radius. Global uniqueness and dynamics remain open.",
    "Float64, no interval certification. Stable gap assumes exact constraints.",
    "K depends on angular reference and metric. Orthogonal invariance tested numerically."
  ]
}

   Q group   experiment  geometry  target_delta             observable    z  target_channel  K_theta  K_fixed                    status
 216  base frozen_trace reference         0.006 regular_orthogonal_odd 10.0               1 0.458116 0.865527 consistent_positive_local
 216  base frozen_trace reference         0.006 regular_orthogonal_odd 14.0               1 0.610932 1.415579 consistent_positive_local
1269  base frozen_trace reference         0.006 regular_orthogonal_odd 14.0               1 0.295212 1.538020 consistent_positive_local
1269  base frozen_trace reference         0.009 regular_orthogonal_odd 14.0               1 0.297752 1.542508 consistent_positive_local

## Independent checks
{
  "rows": 48,
  "max_physical_error": 1.1188292753431743e-10,
  "max_absolute_leakage_error": 7.806355561967848e-11,
  "max_signed_slice_scaled_error": 1.9740615299557364e-09,
  "radii": [
    0.0592649167776107,
    0.0621983069181442,
    0.0758403080701828,
    0.0759002202749252
  ],
  "scope": "nominal and perturbed fields for hard aligned and regular witnesses at +.0001, +.0005 and +.002; all six signed slices"
}
