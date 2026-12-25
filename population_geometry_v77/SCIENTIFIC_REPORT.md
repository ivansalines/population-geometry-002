# V77 Higher-order center and width corrections

{
  "classification": "FINITE_RADIAL_FROZEN_TRACE_CENTER_WIDTH_HIGHER_ORDER_SHAPE_CORRECTION_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v74": "population_geometry_v74",
    "parent_v75": "population_geometry_v75",
    "parent_v76": "population_geometry_v76",
    "out_dir": "population_geometry_v77",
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
  "parent_v76": "8d810545274d176b1d7de1357fda67e00e6771456679087fbfc73b2a2e8dd427",
  "parent_v75": "00b7ec90eef3d7636d2442df5e84bb146d5bd574ab30d86a12dab6dbf43f44ce",
  "parent_v74": "85e7024ea6f9817d0a070ce4617aab1dac68e4ebf9d45a165d1ba201999bbc04",
  "rows": {
    "folds": 4,
    "coefficients": 40,
    "coincidence": 52,
    "derivative_stencil": 312,
    "tangent_checks": 104,
    "sensitivity": 52,
    "root_checks": 24,
    "scaling_fits": 36,
    "parent_comparison": 28,
    "correction_coefficients": 4,
    "shape_corrections": 104,
    "correction_fits": 24,
    "v76_replay": 36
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
    "Taylor truncation and stencil agreement are diagnostics; no dynamical memory.",
    "Ideal constrained series neglects measured low-order leakage; full jet9 prediction retains it. Correction fits require resolved departure from leading law."
  ]
}

## Scaling
   Q   group   experiment observable  max_delta  resolved_levels  exponent  expected_exponent
 216 close90 frozen_trace     center      0.036                5  2.086613                2.0
 216 close90 frozen_trace     center      0.018                2       NaN                2.0
 216 close90 frozen_trace     center      0.009                0       NaN                2.0
 216 close90 frozen_trace  halfwidth      0.036                7  1.576489                1.5
 216 close90 frozen_trace  halfwidth      0.018                4  1.550083                1.5
 216 close90 frozen_trace  halfwidth      0.009                1       NaN                1.5
 216 close90 frozen_trace  dominance      0.036                5 -0.492277               -0.5
 216 close90 frozen_trace  dominance      0.018                2       NaN               -0.5
 216 close90 frozen_trace  dominance      0.009                0       NaN               -0.5
 216    base frozen_trace     center      0.036                2       NaN                2.0
 216    base frozen_trace     center      0.018                0       NaN                2.0
 216    base frozen_trace     center      0.009                0       NaN                2.0
 216    base frozen_trace  halfwidth      0.036                4  1.630097                1.5
 216    base frozen_trace  halfwidth      0.018                1       NaN                1.5
 216    base frozen_trace  halfwidth      0.009                0       NaN                1.5
 216    base frozen_trace  dominance      0.036                2       NaN               -0.5
 216    base frozen_trace  dominance      0.018                0       NaN               -0.5
 216    base frozen_trace  dominance      0.009                0       NaN               -0.5
1269 close90 frozen_trace     center      0.036                8  2.007815                2.0
1269 close90 frozen_trace     center      0.018                5  2.005329                2.0
1269 close90 frozen_trace     center      0.009                2       NaN                2.0
1269 close90 frozen_trace  halfwidth      0.036               11  1.515789                1.5
1269 close90 frozen_trace  halfwidth      0.018                8  1.510262                1.5
1269 close90 frozen_trace  halfwidth      0.009                5  1.506653                1.5
1269 close90 frozen_trace  dominance      0.036                8 -0.486234               -0.5
1269 close90 frozen_trace  dominance      0.018                5 -0.490677               -0.5
1269 close90 frozen_trace  dominance      0.009                2       NaN               -0.5
1269    base frozen_trace     center      0.036                7  1.994697                2.0
1269    base frozen_trace     center      0.018                4  1.996757                2.0
1269    base frozen_trace     center      0.009                1       NaN                2.0
1269    base frozen_trace  halfwidth      0.036               10  1.508483                1.5
1269    base frozen_trace  halfwidth      0.018                7  1.505749                1.5
1269    base frozen_trace  halfwidth      0.009                4  1.503903                1.5
1269    base frozen_trace  dominance      0.036                7 -0.483672               -0.5
1269    base frozen_trace  dominance      0.018                4 -0.489131               -0.5
1269    base frozen_trace  dominance      0.009                1       NaN               -0.5

## Correction coefficients
   Q   group   experiment        C0        C1        T0        T1        b6        b7       a5       a6       a7        a8  center_direct_correction  center_even_denominator_correction  center_mixed_correction  width_direct_correction  width_even_denominator_correction  normalized_constraint_leakage
 216 close90 frozen_trace -0.441632 -1.533072 -0.250000 -0.953267 -1.190337 -1.913344 0.500000 0.883265 1.013781  1.010734                 -0.505367                           -0.788537                -0.239168                -0.506890                          -0.446376                   3.078108e-08
 216    base frozen_trace -1.019081 -4.518937 -0.528967 -2.550908 -1.627373 -2.673728 1.057934 2.038161 2.519337  2.648288                 -1.324144                           -2.487636                -0.707157                -1.259668                          -1.291240                   2.132677e-08
1269 close90 frozen_trace -0.641005 -0.324416 -0.490758 -0.622215 -0.621779  0.510288 0.981516 1.282009 0.328999 -0.296430                  0.148215                           -0.597845                 0.125214                -0.164500                          -0.457715                   2.685871e-09
1269    base frozen_trace -0.556391  0.110189 -0.488598 -0.307208 -0.279474  0.729616 0.977196 1.112782 0.204765 -0.330380                  0.165190                           -0.233245                 0.178245                -0.102383                          -0.204826                   2.255551e-09

## Correction fits
   Q   group   experiment observable  max_delta  correction_resolved_levels  analytic_slope  fitted_slope_fixed_intercept  free_slope  free_intercept_offset  holdout_normalized_rmse  relative_slope_error
 216 close90 frozen_trace     center      0.036                           1       -1.533072                           NaN         NaN                    NaN                      NaN                   NaN
 216 close90 frozen_trace     center      0.024                           0       -1.533072                           NaN         NaN                    NaN                      NaN                   NaN
 216 close90 frozen_trace     center      0.012                           0       -1.533072                           NaN         NaN                    NaN                      NaN                   NaN
 216 close90 frozen_trace  halfwidth      0.036                           3       -0.953267                     -1.039541   -1.122876               0.002567                      NaN              0.090504
 216 close90 frozen_trace  halfwidth      0.024                           1       -0.953267                           NaN         NaN                    NaN                      NaN                   NaN
 216 close90 frozen_trace  halfwidth      0.012                           0       -0.953267                           NaN         NaN                    NaN                      NaN                   NaN
 216    base frozen_trace     center      0.036                           0       -4.518937                           NaN         NaN                    NaN                      NaN                   NaN
 216    base frozen_trace     center      0.024                           0       -4.518937                           NaN         NaN                    NaN                      NaN                   NaN
 216    base frozen_trace     center      0.012                           0       -4.518937                           NaN         NaN                    NaN                      NaN                   NaN
 216    base frozen_trace  halfwidth      0.036                           0       -2.550908                           NaN         NaN                    NaN                      NaN                   NaN
 216    base frozen_trace  halfwidth      0.024                           0       -2.550908                           NaN         NaN                    NaN                      NaN                   NaN
 216    base frozen_trace  halfwidth      0.012                           0       -2.550908                           NaN         NaN                    NaN                      NaN                   NaN
1269 close90 frozen_trace     center      0.036                           1       -0.324416                           NaN         NaN                    NaN                      NaN                   NaN
1269 close90 frozen_trace     center      0.024                           0       -0.324416                           NaN         NaN                    NaN                      NaN                   NaN
1269 close90 frozen_trace     center      0.012                           0       -0.324416                           NaN         NaN                    NaN                      NaN                   NaN
1269 close90 frozen_trace  halfwidth      0.036                           4       -0.622215                     -0.614445   -0.607337              -0.000204                 0.000076              0.012487
1269 close90 frozen_trace  halfwidth      0.024                           2       -0.622215                     -0.616930         NaN                    NaN                      NaN              0.008493
1269 close90 frozen_trace  halfwidth      0.012                           0       -0.622215                           NaN         NaN                    NaN                      NaN                   NaN
1269    base frozen_trace     center      0.036                           0        0.110189                           NaN         NaN                    NaN                      NaN                   NaN
1269    base frozen_trace     center      0.024                           0        0.110189                           NaN         NaN                    NaN                      NaN                   NaN
1269    base frozen_trace     center      0.012                           0        0.110189                           NaN         NaN                    NaN                      NaN                   NaN
1269    base frozen_trace  halfwidth      0.036                           3       -0.307208                     -0.288426   -0.270998              -0.000537                      NaN              0.061139
1269    base frozen_trace  halfwidth      0.024                           1       -0.307208                           NaN         NaN                    NaN                      NaN                   NaN
1269    base frozen_trace  halfwidth      0.012                           0       -0.307208                           NaN         NaN                    NaN                      NaN                   NaN
