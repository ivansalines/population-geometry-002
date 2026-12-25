# V76 Center and width scaling

{
  "classification": "FINITE_RADIAL_FROZEN_TRACE_CENTER_WIDTH_PARITY_SCALING_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v74": "population_geometry_v74",
    "parent_v75": "population_geometry_v75",
    "out_dir": "population_geometry_v76",
    "q": [
      216,
      1269
    ],
    "cases": [
      "close90",
      "base"
    ],
    "self_test": false,
    "synthetic_output": null
  },
  "parent_v75": "00b7ec90eef3d7636d2442df5e84bb146d5bd574ab30d86a12dab6dbf43f44ce",
  "parent_v74": "85e7024ea6f9817d0a070ce4617aab1dac68e4ebf9d45a165d1ba201999bbc04",
  "rows": {
    "folds": 4,
    "coefficients": 32,
    "coincidence": 36,
    "derivative_stencil": 216,
    "tangent_checks": 72,
    "sensitivity": 36,
    "root_checks": 24,
    "scaling_fits": 36,
    "parent_comparison": 28
  },
  "environment": {
    "python": "3.13.18",
    "numpy": "2.4.1",
    "scipy": "1.17.1"
  },
  "limitations": [
    "Finite radial and axial h/4 shell; fixed trace/multiplier.",
    "Coincidence uses two adjustable source coefficients. Derivatives hold injection fixed.",
    "Numerical uncertainty proxies are not interval certificates; root FD proxy uses central slope.",
    "Taylor truncation and stencil agreement are diagnostics; no dynamical memory."
  ]
}

## Scaling
   Q   group   experiment observable  max_delta  resolved_levels  exponent  expected_exponent
 216 close90 frozen_trace     center      0.036                3  2.095849                2.0
 216 close90 frozen_trace     center      0.018                1       NaN                2.0
 216 close90 frozen_trace     center      0.009                0       NaN                2.0
 216 close90 frozen_trace  halfwidth      0.036                5  1.575559                1.5
 216 close90 frozen_trace  halfwidth      0.018                3  1.551037                1.5
 216 close90 frozen_trace  halfwidth      0.009                1       NaN                1.5
 216 close90 frozen_trace  dominance      0.036                3 -0.491520               -0.5
 216 close90 frozen_trace  dominance      0.018                1       NaN               -0.5
 216 close90 frozen_trace  dominance      0.009                0       NaN               -0.5
 216    base frozen_trace     center      0.036                1       NaN                2.0
 216    base frozen_trace     center      0.018                0       NaN                2.0
 216    base frozen_trace     center      0.009                0       NaN                2.0
 216    base frozen_trace  halfwidth      0.036                3  1.632254                1.5
 216    base frozen_trace  halfwidth      0.018                1       NaN                1.5
 216    base frozen_trace  halfwidth      0.009                0       NaN                1.5
 216    base frozen_trace  dominance      0.036                1       NaN               -0.5
 216    base frozen_trace  dominance      0.018                0       NaN               -0.5
 216    base frozen_trace  dominance      0.009                0       NaN               -0.5
1269 close90 frozen_trace     center      0.036                5  2.008402                2.0
1269 close90 frozen_trace     center      0.018                3  2.005906                2.0
1269 close90 frozen_trace     center      0.009                1       NaN                2.0
1269 close90 frozen_trace  halfwidth      0.036                7  1.515526                1.5
1269 close90 frozen_trace  halfwidth      0.018                5  1.509990                1.5
1269 close90 frozen_trace  halfwidth      0.009                3  1.506574                1.5
1269 close90 frozen_trace  dominance      0.036                5 -0.485208               -0.5
1269 close90 frozen_trace  dominance      0.018                3 -0.489769               -0.5
1269 close90 frozen_trace  dominance      0.009                1       NaN               -0.5
1269    base frozen_trace     center      0.036                5  1.994560                2.0
1269    base frozen_trace     center      0.018                3  1.996070                2.0
1269    base frozen_trace     center      0.009                1       NaN                2.0
1269    base frozen_trace  halfwidth      0.036                6  1.509359                1.5
1269    base frozen_trace  halfwidth      0.018                4  1.506464                1.5
1269    base frozen_trace  halfwidth      0.009                2       NaN                1.5
1269    base frozen_trace  dominance      0.036                5 -0.483710               -0.5
1269    base frozen_trace  dominance      0.018                3 -0.488410               -0.5
1269    base frozen_trace  dominance      0.009                1       NaN               -0.5

## Prefactors
   Q   group   experiment   fold_p       m4       a5       a6  center_prefactor  halfwidth_prefactor  dominance_prefactor  lambda_slope_prediction  affine_replay_error  parent_jet_error  chart_inverse_error  max_jet_residual
 216 close90 frozen_trace 1.003773 0.001356 0.500000 0.883265         -0.441632            -0.250000             0.566082                 3.826689         1.669530e-14      1.150535e-14         6.206335e-17      4.013197e-12
 216    base frozen_trace 1.003788 0.001554 1.057934 2.038161         -1.019081            -0.528967             0.519063                 2.527311         8.219940e-15      1.220424e-15         6.206335e-17      4.879782e-12
1269 close90 frozen_trace 1.002374 0.018092 0.981516 1.282009         -0.641005            -0.490758             0.765608                -0.519897         9.895934e-15      1.265099e-15         8.326673e-17      2.614968e-12
1269    base frozen_trace 1.002576 0.019454 0.977196 1.112782         -0.556391            -0.488598             0.878156                -0.746643         6.122463e-15      1.016119e-15         0.000000e+00      8.008975e-12
