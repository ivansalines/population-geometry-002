# v84 joint source cooperation

{
  "classification": "FINITE_RADIAL_STATIC_JOINT_SOURCE_COOPERATION_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v82": "population_geometry_v82",
    "parent_v83": "population_geometry_v83",
    "out_dir": "preflight/synthetic",
    "q": [
      216,
      1269
    ],
    "cases": [
      "close90",
      "base"
    ],
    "deltas": [
      0.036,
      0.018,
      0.009,
      0.006
    ],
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
    "verify": true,
    "self_test": true
  },
  "rows": {
    "folds": 2,
    "branch_checks": 144,
    "source_metric": 2,
    "parent_replay": 9,
    "bank_matrices": 432,
    "gram_matrices": 16200,
    "frontier": 594,
    "single_frontier": 2376,
    "cancellation": 3564,
    "spectra": 1296,
    "nullspaces": 360,
    "nullspace_overlap": 288,
    "independent_checks": 36,
    "mesh_comparison": 198
  },
  "optimizer_status_counts": {
    "numerically_resolved": 327,
    "bound_loose": 233,
    "single_fallback": 27,
    "higher_threshold_fallback": 7
  },
  "monotonicity_violations_gt_1e_8": 0,
  "max_physical_error": 2.322685893826259e-10,
  "max_parent_replay": 1.3775458395913183e-14,
  "max_cancellation_closure": 2.1732517286891412e-15,
  "max_independent_bank_scaled_error": 6.431447839935393e-11,
  "limitations": [
    "Static fixed states, trace, multiplier; regular orthogonal odd only.",
    "Four disjoint compact bumps with six radial modes each. Euclidean weighted forcing norm, checked orthonormal.",
    "Common tail z>8.5 and common planes z=10,14; not the source-relative v83 tail except center 8.",
    "QR factors evaluated from full radial fields, not reconstructed from separate Grams.",
    "Joint and single compared at same absolute slice gain using joint maximum; no single is feasible above its capacity.",
    "Optimizer lower estimates are floating-point diagnostics; sampled direct solves only. Feasible higher-threshold/single-source candidates retained when better; fallback status and raw objective archived.",
    "Fixed radial resolution; reference/coarse axial checks."
  ]
}

## Median objective leakage and improvement
                                   objective_leakage  cooperation_improvement
Q group     region min_efficiency                                            
0 synthetic slice  0.010                    0.000071                 1.000000
                   0.025                    0.001242                 1.958425
                   0.050                    0.020633                 1.784541
                   0.100                    0.070300                 2.616198
                   0.125                    0.702304                 1.800742
                   0.200                    3.169308                 1.228231
                   0.300                    5.140639                 1.207330
                   0.500                   12.922807                 1.686173
                   0.750                   45.428763                 1.564599
                   0.900                   64.857553                14.748502
                   1.000                  194.159472                      NaN
            tail   0.010                    0.004682                23.040233
                   0.025                    0.013971                 7.362399
                   0.050                    0.043939                 2.362625
                   0.100                    0.078093                 2.437633
                   0.125                    0.784539                 1.761220
                   0.200                    3.136832                 1.215385
                   0.300                    5.068718                 1.210347
                   0.500                   12.453973                 1.695352
                   0.750                   44.348796                 1.518854
                   0.900                   63.288608                14.761492
                   1.000                  185.240783                      NaN
            whole  0.010                    0.015854                14.755885
                   0.025                    0.038531                 6.414795
                   0.050                    0.068026                 3.272116
                   0.100                    0.118813                 2.060809
                   0.125                    0.641457                 1.879638
                   0.200                    2.511726                 1.359176
                   0.300                    4.489255                 1.298269
                   0.500                    9.626512                 1.508996
                   0.750                   39.697897                 2.039007
                   0.900                   57.193672                16.495561
                   1.000                  140.438242                      NaN
