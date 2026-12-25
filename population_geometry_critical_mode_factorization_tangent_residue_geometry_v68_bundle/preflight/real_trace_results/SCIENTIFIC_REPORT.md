# V68 critical residue geometry

{
  "classification": "FINITE_SHELL_CRITICAL_MODE_RESIDUE_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "/mnt/data/population_geometry_boundary_tail_scaling_intrinsic_spectral_subspace_persistence_v58_sendback.zip",
    "parent_v66": "/mnt/data/population_geometry_all_order_transparent_boundary_convergence_radius_v66_sendback.zip",
    "parent_v67": "/mnt/data/v68_work/population_geometry_v67",
    "out_dir": "/mnt/data/v68_work/real_preflight",
    "q": [
      216
    ],
    "cases": [
      "close90"
    ],
    "shell_lengths": [
      40.0
    ],
    "deltas": [
      0.001,
      1e-05
    ],
    "self_test": false
  },
  "parent_v67": "1d174f41da83b66f992c47e22fe3030b454eaa98441bce2930c9fdfd618a75ac",
  "parent_v66": "0341b7baf0492428aa75ecb068f635113ec4245a93cd9ba3b96b0fb42dc5f746",
  "parent_v58": "cdd18e37820875d2cfb7751773f071bdc7fb53b6e0afe4b05dd26f941f4fb445",
  "environment": {
    "python": "3.13.5",
    "numpy": "2.3.5",
    "scipy": "1.17.0"
  },
  "rows": {
    "fold_replay": 1,
    "mode_geometry": 4,
    "source_response": 28,
    "probe_rank": 4
  },
  "valid_source_rows": 28,
  "max_reconstruction_relative_error": 6.392399675919795e-11,
  "limitations": [
    "Finite weighted radial discretization and matched-linear finite exterior at fixed multiplier; not global constrained dynamics.",
    "Generalized symmetric eigenpair, not full Euclidean singular spectrum; rank tests apply to the stated probe bank.",
    "Deflation identity follows from self-adjointness in H; numerical residuals and bounded regular gain test its implementation, not independent proof of a continuum pole.",
    "Dark sources are deliberately projected; fold-dark is fixed at the fold, moving-dark changes with the state. Paired-dark omitted when cancellation source is too small.",
    "No claim that all complex singularities or all perturbations have been sampled; no interval certification."
  ]
}

## Source-wise numerical ranges (valid rows only)

                  full_gain             regular_gain           reconstruction_relative_error               residue_error          
                        min         max          min       max                           min           max           min       max
Q   source                                                                                                                        
216 amplitude     23.576361  235.789845     1.106102  1.146632                  2.259062e-13  3.768243e-13      0.003556  0.036284
    bulk_probe     1.001813    1.163217     1.000064  1.000068                  4.106177e-12  6.392400e-11      0.003165  0.031646
    fold_dark      1.195559    1.206350     1.212562  1.223116                  5.101964e-12  4.704034e-11      0.003852  0.038705
    moving_dark    1.211279    1.224520     1.211279  1.224520                  1.398841e-12  2.172689e-12      0.003852  0.038749
    paired_dark    1.227739    1.239249     1.227739  1.239249                  2.079269e-12  4.381611e-12      0.003902  0.039215
    radial_probe   7.309944   73.258178     1.212169  1.225076                  5.652967e-13  1.248322e-12      0.003854  0.038767
    translation   23.751182  237.499664     1.108729  1.149779                  2.379876e-13  3.637718e-13      0.003565  0.036384
