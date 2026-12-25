# v83 mobility frontier

{
  "classification": "FINITE_RADIAL_STATIC_RESTRICTED_BANK_MOBILITY_FRONTIER_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v82": "/mnt/data/v83_work/population_geometry_v82",
    "out_dir": "/mnt/data/v83_work/preliminary_real",
    "levels": [
      0.01,
      0.025,
      0.05,
      0.1,
      0.125,
      0.2,
      0.3,
      0.5,
      0.75,
      0.9,
      1.0
    ],
    "subset": true,
    "self_test": false
  },
  "parent_v82_manifest": "afeeeae220c26793afa516a591d151693391376ceeae7be95f75617ec501235f",
  "rows": {
    "frontier": 2376,
    "spectra": 1296,
    "nullspaces": 864,
    "unconstrained": 864,
    "parent_replay": 360,
    "matched_parent": 216,
    "nullspace_overlap": 864,
    "mesh_comparison": 792
  },
  "optimizer_status_counts": {
    "numerically_resolved": 1565,
    "bound_loose": 811
  },
  "monotonicity": {
    "min_difference": -9.992007221626409e-16,
    "violations_gt_1e_8": 0
  },
  "environment": {
    "python": "3.13.5",
    "numpy": "2.3.5",
    "scipy": "1.17.0"
  },
  "limitations": [
    "Six fixed source modes per axial center; no cross-center or nonlinear optimization.",
    "Frontier uses normalized slice target efficiency, even for tail/whole objective.",
    "Finite Gram eigendecomposition; tiny negative eigenvalues clipped; lower estimates are floating-point diagnostics, not interval certificates.",
    "Unconstrained quotient restricted to resolved total Gram support at four cutoffs.",
    "No new physical solves in this script; optional independent replay script. Matched parent comparison skips efficiencies below 1e-6; parent fallback is flagged.",
    "Fixed radial resolution; static fixed trace and multiplier."
  ]
}

## Median objective leakage by region and threshold
Q     observable              region  min_efficiency
216   regular_orthogonal_odd  slice   0.010              0.036238
                                      0.025              0.046378
                                      0.050              0.123293
                                      0.100              0.270397
                                      0.125              0.344160
                                      0.200              0.519522
                                      0.300              0.829506
                                      0.500              1.443567
                                      0.750              2.897887
                                      0.900              6.683091
                                      1.000             31.473741
                              tail    0.010              0.176191
                                      0.025              0.176191
                                      0.050              0.245418
                                      0.100              0.427508
                                      0.125              0.506526
                                      0.200              0.701419
                                      0.300              0.884279
                                      0.500              1.117829
                                      0.750              1.612562
                                      0.900              2.670456
                                      1.000              7.860118
                              whole   0.010              0.283651
                                      0.025              0.283651
                                      0.050              0.339674
                                      0.100              0.474812
                                      0.125              0.552483
                                      0.200              0.744303
                                      0.300              0.919524
                                      0.500              1.115260
                                      0.750              1.566501
                                      0.900              2.421872
                                      1.000              6.212225
1269  regular_orthogonal_odd  slice   0.010              0.045815
                                      0.025              0.109315
                                      0.050              0.215084
                                      0.100              0.419651
                                      0.125              0.503824
                                      0.200              0.682360
                                      0.300              0.906038
                                      0.500              1.334554
                                      0.750              2.658738
                                      0.900              5.257657
                                      1.000             17.598497
                              tail    0.010              0.201511
                                      0.025              0.230889
                                      0.050              0.420750
                                      0.100              0.628992
                                      0.125              0.697753
                                      0.200              0.843416
                                      0.300              0.966646
                                      0.500              1.131317
                                      0.750              1.569935
                                      0.900              2.289723
                                      1.000              5.171533
                              whole   0.010              0.383900
                                      0.025              0.400579
                                      0.050              0.513754
                                      0.100              0.713280
                                      0.125              0.778402
                                      0.200              0.913366
                                      0.300              1.012256
                                      0.500              1.177007
                                      0.750              1.563403
                                      0.900              2.145040
                                      1.000              4.303341
