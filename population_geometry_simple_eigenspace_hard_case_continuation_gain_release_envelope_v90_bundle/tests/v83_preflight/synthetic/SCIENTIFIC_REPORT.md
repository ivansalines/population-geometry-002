# v83 mobility frontier

{
  "classification": "FINITE_RADIAL_STATIC_RESTRICTED_BANK_MOBILITY_FRONTIER_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v82": "population_geometry_v82",
    "out_dir": "/mnt/data/v83_work/population_geometry_selective_mobility_frontier_complement_nullspace_geometry_v83_bundle/preflight/synthetic",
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
    "self_test": true
  },
  "parent_v82_manifest": "518964b3bc61c416cf90daa55a385227ee5f906f623f41e501d9d114137c9234",
  "rows": {
    "frontier": 594,
    "spectra": 324,
    "nullspaces": 216,
    "unconstrained": 216,
    "parent_replay": 90,
    "matched_parent": 54,
    "nullspace_overlap": 216,
    "mesh_comparison": 198
  },
  "optimizer_status_counts": {
    "numerically_resolved": 423,
    "bound_loose": 171
  },
  "monotonicity": {
    "min_difference": -2.2810087152436154e-12,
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
Q  observable              region  min_efficiency
0  regular_orthogonal_odd  slice   0.010              0.000041
                                   0.025              0.001297
                                   0.050              0.041635
                                   0.100              0.792872
                                   0.125              1.719841
                                   0.200              3.643537
                                   0.300              5.595841
                                   0.500             20.267891
                                   0.750             52.664536
                                   0.900             68.013695
                                   1.000             86.937475
                           tail    0.010              0.263514
                                   0.025              0.264056
                                   0.050              0.264496
                                   0.100              0.886414
                                   0.125              1.638891
                                   0.200              3.247443
                                   0.300              4.952820
                                   0.500             16.562389
                                   0.750             41.838481
                                   0.900             54.381685
                                   1.000             70.218026
                           whole   0.010              0.299288
                                   0.025              0.299485
                                   0.050              0.299565
                                   0.100              0.928433
                                   0.125              1.653562
                                   0.200              3.214045
                                   0.300              4.875040
                                   0.500             16.360325
                                   0.750             40.238037
                                   0.900             51.852348
                                   1.000             66.285134

## Independent physical solves
{
  "max_physical_error": 4.384198579423101e-11,
  "max_visible_vector_relative_error": 1.4969703857657168e-05,
  "scope": "Sampled direct solves, not full frontier verification"
}
