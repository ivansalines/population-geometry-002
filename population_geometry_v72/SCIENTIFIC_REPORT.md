# V72 discretization jets and crossover

{
  "classification": "FINITE_RADIAL_AXIAL_DISCRETIZATION_JET_SIGNED_CROSSOVER_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v71": "population_geometry_v71",
    "out_dir": "population_geometry_v72",
    "q": [
      216,
      1269
    ],
    "cases": [
      "close90",
      "base"
    ],
    "holdout_h8": false,
    "self_test": false,
    "synthetic_output": null
  },
  "parent_v71": "8479d3eaa19c43e97526b1ec8e14d3e919efe4d0a0710aa098a219c3017348ef",
  "rows": {
    "folds": 12,
    "whitener": 1296,
    "jet_entries": 1728,
    "jet_comparison": 8,
    "block_spectrum": 384,
    "holdout": 0,
    "source_coefficients": 1152,
    "source_transport": 84,
    "crossover_design": 64,
    "crossover_response": 4480,
    "crossover_extrema": 128,
    "crossover_fits": 8
  },
  "environment": {
    "python": "3.13.18",
    "numpy": "2.4.1",
    "scipy": "1.17.1"
  },
  "limitations": [
    "Three-grid quadratic interpolation is not independent validation; optional h8 holdout only measures matrix and source transport.",
    "Finite radial operator, fixed trace/multiplier and exterior length.",
    "Gauge aligned signed t and row-normalized jets are coordinate-dependent diagnostics.",
    "Controlled contamination deliberately designed locally at h4, not a held-out transport test.",
    "Pole only, no regular inverse or nonlinear finite-forcing response. Resolution floor heuristic.",
    "Minima sampled, roots bracketed and log-linearly estimated, not certified."
  ]
}

## Jet comparison
   Q   group   experiment convention  E0_norm  E2_norm  E4_norm  coarse_fine_E2_difference  richardson_pair_difference  projector_contraction  interpolation_residual
 216 close90 frozen_trace   signed_t 3.768380 0.001996 0.000002                   0.000002                5.447588e-07               4.009554            5.044839e-16
 216 close90 frozen_trace  unit_rows 2.000000 0.001402 0.000002                   0.000002                4.397479e-07               4.009554            1.846238e-16
 216    base frozen_trace   signed_t 3.782867 0.001995 0.000002                   0.000002                5.463615e-07               3.999235            3.457431e-16
 216    base frozen_trace  unit_rows 2.000000 0.001412 0.000002                   0.000002                4.413912e-07               3.999235            2.341644e-16
1269 close90 frozen_trace   signed_t 2.162460 0.001570 0.000002                   0.000002                4.040868e-07               4.010410            3.124935e-16
1269 close90 frozen_trace  unit_rows 2.000000 0.001373 0.000003                   0.000003                7.230962e-07               4.010410            2.830631e-16
1269    base frozen_trace   signed_t 2.151050 0.001564 0.000002                   0.000002                3.942705e-07               4.011384            3.238667e-16
1269    base frozen_trace  unit_rows 2.000000 0.001320 0.000003                   0.000003                7.207630e-07               4.011384            2.167867e-16

## Crossover fits
   Q   group   experiment  branch  usable_minima  expected_exponent  measured_exponent
 216 close90 frozen_trace      -1              2                0.5                NaN
 216 close90 frozen_trace       1              2                0.5                NaN
 216    base frozen_trace      -1              2                0.5                NaN
 216    base frozen_trace       1              2                0.5                NaN
1269 close90 frozen_trace      -1              3                0.5           0.500313
1269 close90 frozen_trace       1              3                0.5           0.500041
1269    base frozen_trace      -1              3                0.5           0.500288
1269    base frozen_trace       1              3                0.5           0.500055
