# V70 higher-order compensation

{
  "classification": "FINITE_SHELL_HIGHER_DUAL_JET_COMMON_SOURCE_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v66": "population_geometry_v66",
    "parent_v67": "population_geometry_v67",
    "parent_v68": "population_geometry_v68",
    "parent_v69": "population_geometry_v69",
    "out_dir": "population_geometry_v70",
    "q": [
      216,
      1269
    ],
    "cases": [
      "close90",
      "close75",
      "close60",
      "close50",
      "close40",
      "close25",
      "base",
      "axial2"
    ],
    "shell_lengths": [
      40.0,
      50.0
    ],
    "deltas": [
      0.01,
      0.003,
      0.001,
      0.0003,
      0.0001,
      3e-05,
      1e-05,
      1e-06
    ],
    "self_test": false
  },
  "parent_v69": "c1e51c3c8759f57ef73f1951053f08b3cd3451e2f2989c9ab912ce341e44618e",
  "rows": {
    "fold_jets": 32,
    "jet_coefficients": 128,
    "source_constraints": 288,
    "source_coefficients": 2268,
    "transport_response": 4608,
    "jet_validation": 2048,
    "scaling_fits": 576
  },
  "environment": {
    "python": "3.13.18",
    "numpy": "2.4.1",
    "scipy": "1.17.1"
  },
  "limitations": [
    "Finite shell, fixed multiplier; coordinate-local Taylor jets, not global nonlinear stability.",
    "Common deterministic physical forcing is an analytic probe bank relative to the exterior face, not a uniquely prescribed experimental perturbation.",
    "Source projection uses finite-dimensional bank; joint compensation is constructed, not spontaneous.",
    "Resolution proxy is heuristic, not certified; unresolved points excluded from fits.",
    "No claim that all coefficients of a dark source vanish or that a high-order bound persists away from fold."
  ]
}

## Resolved fit summary

                  resolved_points            measured_exponent                    
                              min median max               min    median       max
Q    source                                                                       
216  joint_k1                   8    8.0   8         -0.011498 -0.000134  0.006934
     joint_k2                   8    8.0   8          0.481129  0.500204  0.518823
     joint_k3                   4    4.0   5          0.970185  1.000000  1.030838
     joint_k4                   1    2.0   2               NaN       NaN       NaN
     reference_k0               8    8.0   8         -0.501193 -0.500124 -0.499051
     reference_k1               8    8.0   8         -0.137727 -0.000134  0.085477
     reference_k2               8    8.0   8         -0.167832  0.484174  0.519338
     reference_k3               4    4.0   8         -0.505975  0.976834  1.030838
     reference_k4               1    2.0   8         -0.500431  0.477981  1.545257
1269 joint_k1                   8    8.0   8         -0.004955 -0.000126  0.003681
     joint_k2                   8    8.0   8          0.479829  0.498618  0.512313
     joint_k3                   4    6.0   7          0.955851  1.000037  1.048396
     joint_k4                   2    3.0   3          1.426615  1.565892  1.573733
     reference_k0               8    8.0   8         -0.502809 -0.500183 -0.497625
     reference_k1               8    8.0   8         -0.136757 -0.000126  0.077883
     reference_k2               8    8.0   8         -0.450241  0.486364  0.513514
     reference_k3               6    6.0   8         -0.533633  0.980874  1.021587
     reference_k4               2    3.0   8         -0.500067  1.435170  1.573733
