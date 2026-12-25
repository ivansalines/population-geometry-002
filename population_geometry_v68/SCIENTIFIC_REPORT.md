# V68 critical residue geometry

{
  "classification": "FINITE_SHELL_CRITICAL_MODE_RESIDUE_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v66": "population_geometry_v66",
    "parent_v67": "population_geometry_v67",
    "out_dir": "population_geometry_v68",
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
      0.001,
      0.0001,
      1e-05,
      1e-06
    ],
    "self_test": false
  },
  "parent_v67": "1d174f41da83b66f992c47e22fe3030b454eaa98441bce2930c9fdfd618a75ac",
  "parent_v66": "0341b7baf0492428aa75ecb068f635113ec4245a93cd9ba3b96b0fb42dc5f746",
  "parent_v58": "cdd18e37820875d2cfb7751773f071bdc7fb53b6e0afe4b05dd26f941f4fb445",
  "environment": {
    "python": "3.13.18",
    "numpy": "2.4.1",
    "scipy": "1.17.1"
  },
  "rows": {
    "fold_replay": 32,
    "mode_geometry": 320,
    "source_response": 2240,
    "probe_rank": 320
  },
  "valid_source_rows": 2240,
  "max_reconstruction_relative_error": 9.221291635052352e-10,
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
Q    source                                                                                                                       
216  amplitude     7.337184  745.575066     1.066587  1.195679                  2.125816e-14  4.468975e-12      0.001126  0.119717
     bulk_probe    1.000047    2.169624     1.000036  1.000078                  1.541514e-12  6.557858e-11      0.001001  0.100245
     fold_dark     1.183179    1.239367     1.200407  1.254001                  7.645507e-12  9.221292e-10      0.001219  0.125693
     moving_dark   1.196695    1.258222     1.196695  1.258222                  1.489986e-12  2.338001e-11      0.001219  0.126116
     paired_dark   1.206934    1.250274     1.206934  1.250274                  1.896731e-13  6.375459e-11      0.001228  0.125112
     radial_probe  2.386340  231.412784     1.197962  1.258301                  2.269840e-13  8.417201e-12      0.001219  0.126124
     translation   7.355786  750.989772     1.067169  1.199476                  2.325211e-14  4.972565e-12      0.001127  0.120027
1269 amplitude     8.284273  861.392157     1.142089  1.295348                  5.251942e-14  4.521528e-12      0.000872  0.092153
     bulk_probe    1.000054    3.128615     1.000051  1.000111                  2.225776e-12  2.364875e-10      0.000722  0.076487
     fold_dark     1.221532    1.314501     1.222616  1.315302                  2.292385e-12  4.162721e-10      0.000893  0.098088
     moving_dark   1.217148    1.320778     1.217148  1.320778                  2.064118e-13  8.905721e-12      0.000893  0.097752
     paired_dark   1.313903    1.369530     1.313903  1.369530                  1.748136e-13  3.623468e-11      0.000970  0.101173
     radial_probe  3.084519  310.348554     1.203989  1.310051                  4.979907e-14  1.038219e-11      0.000884  0.096812
     translation   8.311409  867.672237     1.140524  1.294622                  4.622126e-14  4.164476e-12      0.000871  0.092102
